#!/usr/bin/env python3
"""Estimate diversity and plot the SFS from haploid all-sites VCFs."""

import argparse
import gzip
import math
import multiprocessing
import shutil
import signal
import subprocess
import sys
from collections import Counter
from pathlib import Path

if __package__:
    from .deletion_tajima_d import MAX_HAPLOTYPES, block_statistics, expected, pairwise
else:
    from deletion_tajima_d import MAX_HAPLOTYPES, block_statistics, expected, pairwise

BASES = set("ACGT")
NUCLEOTIDES = BASES | {"N"}
DIGITS = "0123456789"
CALLED_MASK = str.maketrans(DIGITS, "c" * len(DIGITS))
ANCESTRAL_HEADER = ["chrom", "pos", "ancestral", "derived"]
QC_KEYS = ("vcf_sites", "sites_with_sv_calls", "sites_with_unknown_calls",
           "low_call_sites", "multiallelic_sites", "unpolarized_sites")


def tajima_d(pi_sum, theta_sum, segregating, n):
    if n < 4 or not segregating:
        return None
    a1, _ = expected(n, 0)
    a2 = math.fsum(1 / k**2 for k in range(1, n))
    b1 = (n + 1) / (3 * (n - 1))
    b2 = 2 * (n * n + n + 3) / (9 * n * (n - 1))
    e1 = (b1 - 1 / a1) / a1
    e2 = (b2 - (n + 2) / (n * a1) + a2 / a1**2) / (a1**2 + a2)
    variance = e1 * segregating + e2 * segregating * (segregating - 1)
    return (pi_sum - theta_sum) / math.sqrt(variance)


def open_text(path):
    return gzip.open(path, "rt") if path.suffix in {".gz", ".bgz"} else path.open()


def parse_polarization(line, where):
    fields = line.split()
    if len(fields) != 4:
        raise ValueError(f"{where}: expected four fields")
    chrom, pos, ancestral, derived = fields
    try:
        position = int(pos)
    except ValueError:
        raise ValueError(f"{where}: position is not an integer") from None
    ancestral, derived = ancestral.upper(), derived.upper()
    if (position < 1 or ancestral not in BASES
            or derived not in BASES | {"."} or ancestral == derived):
        raise ValueError(f"{where}: invalid polarization")
    return chrom, position, ancestral, derived


def check_ancestral_header(handle, path):
    if handle.readline().split() != ANCESTRAL_HEADER:
        raise ValueError(f"{path}: expected header chrom pos ancestral derived")


def read_ancestral(path):
    """Yield validated (chrom, pos, ancestral, derived) rows in file order."""
    with open_text(path) as handle:
        check_ancestral_header(handle, path)
        previous = None
        finished = set()
        for number, line in enumerate(handle, 2):
            if not line.strip():
                continue
            row = chrom, position, _, _ = parse_polarization(line, f"{path}:{number}")
            if previous is not None and chrom != previous[0]:
                finished.add(previous[0])
                if chrom in finished:
                    raise ValueError(f"{path}:{number}: rows for contig {chrom} are not contiguous")
            elif previous is not None and position <= previous[1]:
                raise ValueError(f"{path}:{number}: positions must increase within each contig")
            previous = chrom, position
            yield row


def unsorted_vcf(chrom, pos):
    return ValueError(f"{chrom}:{pos}: --ancestral requires VCFs sorted by contig and position")


class AncestralStates:
    """Polarizations streamed from a table sorted in the same order as the VCF.

    Memory use is constant: the table is merged against the VCF records as
    they are read instead of being loaded into a dictionary. Lookups must
    arrive in sorted VCF order. Any table row for a VCF contig that the merge
    could not reach (because contigs are ordered differently) is an error.
    """

    def __init__(self, path):
        self.path = path
        self._rows = read_ancestral(path)
        self._row = next(self._rows, None)
        self._last = None
        self._done = set()
        self._reached = set()

    def _advance(self, chrom=None, pos=None):
        row = self._row
        while row is not None:
            if row[0] in self._done:
                if row[0] not in self._reached:
                    raise ValueError(f"{self.path}: rows for {row[0]} were never reached; "
                                     "list only VCF contigs, in the same order as the VCF")
            elif not (row[0] == chrom and row[1] < pos):
                break
            row = next(self._rows, None)
        self._row = row

    def get(self, key):
        chrom, pos = key
        if self._last is not None:
            if chrom != self._last[0]:
                self._done.add(self._last[0])
                if chrom in self._done:
                    raise unsorted_vcf(chrom, pos)
            elif pos <= self._last[1]:
                raise unsorted_vcf(chrom, pos)
        self._last = key
        self._advance(chrom, pos)
        row = self._row
        if row is not None and row[0] == chrom:
            self._reached.add(chrom)
            if row[1] == pos:
                return row[2:]
        return None

    def finish(self):
        """Validate the rest of the table once the VCF is exhausted."""
        if self._last is not None:
            self._done.add(self._last[0])
        self._advance()
        while self._row is not None:
            self._row = next(self._rows, None)
            self._advance()


class IndexedAncestralStates:
    """Polarizations fetched one contig at a time from a bgzip+tabix table.

    Each contig's rows are streamed from `tabix TABLE CONTIG`, so workers
    processing different contigs read only their own part of one shared table.
    """

    def __init__(self, path):
        self.path = path
        self._tabix = shutil.which("tabix")
        if self._tabix is None:
            raise ValueError("tabix is required to read an indexed --ancestral table")
        with open_text(path) as handle:
            check_ancestral_header(handle, path)
        self._process = None
        self._rows = iter(())
        self._row = None
        self._last = None
        self._done = set()

    def _contig_rows(self, chrom):
        self._process = subprocess.Popen([self._tabix, str(self.path), chrom], text=True,
                                         stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        previous = 0
        for number, line in enumerate(self._process.stdout, 1):
            if not line.strip():
                continue
            row = parse_polarization(line, f"{self.path} ({chrom} row {number})")
            if row[0] != chrom or row[1] <= previous:
                raise ValueError(f"{self.path} ({chrom} row {number}): "
                                 "positions must increase within each contig")
            previous = row[1]
            yield row

    def _close(self):
        process, self._process = self._process, None
        if process is None:
            return
        process.stdout.close()
        code = process.wait()
        # We stop reading once the VCF contig ends, which may kill tabix with SIGPIPE.
        if code not in (0, -signal.SIGPIPE):
            raise ValueError(f"tabix failed on {self.path}: {process.stderr.read().strip()}")
        process.stderr.close()

    def get(self, key):
        chrom, pos = key
        if self._last is None or chrom != self._last[0]:
            if self._last is not None:
                self._done.add(self._last[0])
            if chrom in self._done:
                raise unsorted_vcf(chrom, pos)
            self._close()
            self._rows = self._contig_rows(chrom)
            self._row = next(self._rows, None)
        elif pos <= self._last[1]:
            raise unsorted_vcf(chrom, pos)
        self._last = key
        row = self._row
        while row is not None and row[1] < pos:
            row = next(self._rows, None)
        self._row = row
        return row[2:] if row is not None and row[1] == pos else None

    def finish(self):
        self._close()


def has_tabix_index(path):
    return any(Path(f"{path}{suffix}").exists() for suffix in (".tbi", ".csi"))


def open_ancestral(path):
    return IndexedAncestralStates(path) if has_tabix_index(path) else AncestralStates(path)


def genotype_counts(fmt, genotypes, alleles, samples, want_mask=False):
    """Count haploid calls in one record's sample columns.

    Returns (Counter of called alleles, dot calls, N calls, mask or None),
    where the mask has one character per sample: "c" for called, "." or "N".
    ARGprep records (FORMAT=GT, one character per genotype) are counted with
    C-level string operations; anything else uses the general parser.
    """
    if (fmt == "GT" and len(alleles) <= len(DIGITS)
            and len(genotypes) == 2 * samples - 1
            and genotypes[1::2] == "\t" * (samples - 1)):
        calls = genotypes[::2]
        counts = Counter()
        for index, allele in enumerate(alleles):
            copies = calls.count(DIGITS[index])
            if copies:
                counts[allele] += copies
        deleted = calls.count(".")
        unknown = calls.count("N")
        if sum(counts.values()) + deleted + unknown == samples:
            unknown += counts.pop("N", 0)
            mask = None
            if want_mask:
                table = CALLED_MASK if "N" not in alleles else str.maketrans(
                    {DIGITS[i]: "N" if a == "N" else "c" for i, a in enumerate(alleles)})
                mask = calls.translate(table)
            return counts, deleted, unknown, mask
        # Otherwise an unexpected character is present: let the general parser report it.

    fields = genotypes.split("\t")
    if len(fields) != samples:
        raise ValueError("expected one genotype column per sample")
    gt_index = fmt.split(":").index("GT")
    counts = Counter()
    mask = []
    for sample in fields:
        gt = sample.split(":")[gt_index]
        if gt in {".", "N"}:
            call = gt
        elif gt.isascii() and gt.isdecimal():
            call = alleles[int(gt)]
        else:
            raise ValueError("expected a haploid GT")
        counts[call] += 1
        mask.append(call if call in {".", "N"} else "c")
    deleted = counts.pop(".", 0)
    unknown = counts.pop("N", 0)
    return counts, deleted, unknown, "".join(mask) if want_mask else None


def vcf_samples(path):
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#CHROM\t"):
                return line.rstrip("\r\n").split("\t")[9:]
            if not line.startswith("#"):
                break
    raise ValueError(f"{path}: missing #CHROM header line")


def read_vcf(path, *, deletion_block=False):
    signature = None
    previous = 0
    samples = 0
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#"):
                if line.startswith("#CHROM\t"):
                    samples = len(line.rstrip("\r\n").split("\t")) - 9
                continue
            fields = line.rstrip("\r\n").split("\t", 9)
            if samples < 1 or len(fields) != 10:
                raise ValueError(f"{path}: expected VCF records with sample genotypes")
            if fields[6] not in {"PASS", "."}:
                continue
            chrom, pos, _, ref, alt = fields[:5]
            alleles = [ref.upper()] + ([] if alt == "." else alt.upper().split(","))
            if any(base not in NUCLEOTIDES for base in alleles):
                raise ValueError(f"{chrom}:{pos}: expected single-nucleotide alleles")
            try:
                counts, deleted, unknown, mask = genotype_counts(
                    fields[8], fields[9], alleles, samples, deletion_block)
            except (IndexError, ValueError) as exc:
                raise ValueError(f"{chrom}:{pos}: invalid haploid GT ({exc})") from exc
            position = int(pos)
            if deletion_block:
                if signature is None:
                    signature = chrom, mask
                if signature != (chrom, mask):
                    raise ValueError(f"{chrom}:{pos}: expected one contig and identical carrier and N masks")
                if position <= previous:
                    raise ValueError(f"{chrom}:{pos}: expected unique, increasing positions")
                previous = position
                if len(counts) > 2:
                    raise ValueError(f"{chrom}:{pos}: expected biallelic or invariant sites")
            yield (chrom, position), counts, deleted, unknown


def tally(path, states, *, deletion_block=False):
    """Return additive per-file counts: coverage, variants, spectrum, qc, contigs."""
    coverage = Counter()
    variants = Counter()
    spectrum = Counter()
    qc = Counter(dict.fromkeys(QC_KEYS, 0))
    contigs = set()
    for key, counts, deleted, unknown in read_vcf(path, deletion_block=deletion_block):
        contigs.add(key[0])
        qc["vcf_sites"] += 1
        qc["sites_with_sv_calls"] += bool(deleted)
        qc["sites_with_unknown_calls"] += bool(unknown)
        called = sum(counts.values())
        if called < 2 or len(counts) > 2:
            qc["low_call_sites" if called < 2 else "multiallelic_sites"] += 1
            continue
        coverage[called, deleted] += 1
        minor = min(counts.values()) if len(counts) == 2 else 0
        if minor:
            variants[called, minor] += 1
        if states is None:
            spectrum[called, minor] += 1
            continue
        polarization = states.get(key)
        if polarization is None:
            qc["unpolarized_sites"] += 1
            continue
        ancestral, derived = polarization
        if counts.keys() - {ancestral, derived}:
            raise ValueError(f"{key[0]}:{key[1]}: observed alleles disagree with polarization")
        spectrum[called, counts[derived]] += 1
    return coverage, variants, spectrum, qc, contigs


def finalize(coverage, variants, qc, *, deletion_block=False):
    sites = sum(coverage.values())
    if not sites:
        raise ValueError("no invariant or biallelic sites with at least two calls")
    segregating = sum(variants.values())
    if deletion_block:
        # The shared reader has verified that the same samples are called
        # and the same carriers are absent throughout this one block.
        ((called, deleted),) = coverage
        minor_counts = {k: count for (_, k), count in variants.items()}
        minor_counts[0] = sites - segregating
        stats = block_statistics(called, deleted, minor_counts)
        stats.update(mean_called=float(called), **qc)
        return stats
    pi_sum = math.fsum(count * pairwise(n, k) for (n, k), count in variants.items())
    # Equation (16) renormalization, summed across site-specific null spectra.
    denominators = [(count, *expected(n, deleted)) for (n, deleted), count in coverage.items()]
    pi = pi_sum / math.fsum(count * pair for count, _, pair in denominators)
    theta = segregating / math.fsum(count * seg for count, seg, _ in denominators)
    mean_called = sum(n * count for (n, _), count in coverage.items()) / sites
    if any(deleted for _, deleted in coverage):
        d, method = None, "unavailable_sv_conditioned"
    else:
        d = tajima_d(pi_sum, theta * sites, segregating, round(mean_called))
        method = "mean_called_approximation" if len(coverage) > 1 else "classical"
    return dict(analyzed_sites=sites, segregating_sites=segregating, pi=pi, theta_w=theta,
                pi_minus_theta_w=pi - theta, tajima_d=d, tajima_d_method=method,
                mean_called=mean_called, **qc)


def summarize(path, states, *, deletion_block=False):
    coverage, variants, spectrum, qc, _ = tally(path, states, deletion_block=deletion_block)
    if states is not None:
        states.finish()
    return finalize(coverage, variants, qc, deletion_block=deletion_block), spectrum


def _tally_worker(task):
    path, ancestral, deletion_block = task
    states = IndexedAncestralStates(ancestral) if ancestral is not None else None
    result = tally(path, states, deletion_block=deletion_block)
    if states is not None:
        states.finish()
    return path, result


def summarize_files(paths, ancestral=None, *, jobs=1, deletion_block=False):
    """Sum per-file counts over VCFs that cover disjoint contigs, optionally in parallel."""
    if jobs < 1:
        raise ValueError("--jobs must be at least 1")
    if deletion_block and len(paths) != 1:
        raise ValueError("--deletion-block takes exactly one VCF")
    if len({p.resolve() for p in paths}) != len(paths):
        raise ValueError("the same VCF was given more than once")
    samples = vcf_samples(paths[0])
    for path in paths[1:]:
        if vcf_samples(path) != samples:
            raise ValueError(f"{path}: sample columns differ from {paths[0]}")

    parallel = jobs > 1 and len(paths) > 1
    if parallel and ancestral is not None and not has_tabix_index(ancestral):
        raise ValueError("--jobs with --ancestral needs a bgzip-compressed, tab-separated table "
                         "indexed with: tabix -s1 -b2 -e2 -S1 TABLE.gz")
    if parallel:
        tasks = [(path, ancestral, deletion_block) for path in paths]
        with multiprocessing.get_context("fork").Pool(min(jobs, len(paths))) as pool:
            results = list(pool.imap_unordered(_tally_worker, tasks))
    else:
        states = open_ancestral(ancestral) if ancestral is not None else None
        results = [(path, tally(path, states, deletion_block=deletion_block)) for path in paths]
        if states is not None:
            states.finish()

    coverage, variants, spectrum, qc = Counter(), Counter(), Counter(), Counter()
    owner = {}
    for path, (cov, var, spec, counts, contigs) in sorted(results):
        for contig in contigs:
            if contig in owner:
                raise ValueError(f"contig {contig} appears in both {owner[contig]} and {path}")
            owner[contig] = path
        for total, part in zip((coverage, variants, spectrum, qc), (cov, var, spec, counts)):
            total.update(part)
    stats = finalize(coverage, variants, qc, deletion_block=deletion_block)
    stats["vcf_files"] = len(paths)
    return stats, spectrum


def project(spectrum, target, folded):
    bins = [0.0] * (1 + (target // 2 if folded else target))
    for (called, copies), count in spectrum.items():
        if called < target:
            continue
        denominator = math.comb(called, target)
        for k in range(max(0, target - called + copies), min(copies, target) + 1):
            weight = math.comb(copies, k) * math.comb(called - copies, target - k)
            bins[min(k, target - k) if folded else k] += count * (weight / denominator)
    return bins


def write_plot(path, bins, target, folded):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    figure = Figure(figsize=(7, 4), layout="constrained")
    FigureCanvasAgg(figure)
    axis = figure.subplots()
    # The TSV also includes the monomorphic bins.
    stop = len(bins) if folded else target
    axis.bar(range(1, stop), bins[1:stop])
    axis.set(xlabel="Minor allele count" if folded else "Derived allele count",
             ylabel="Expected number of sites",
             title=f'{"Folded" if folded else "Unfolded"} SFS (n={target})')
    with path.open("xb") as handle:
        figure.savefig(handle, format="png", dpi=150)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("vcf", type=Path, nargs="+",
                        help="One or more plain or gzip all-sites VCFs (for example, ARGprep's one file "
                             "per contig) with identical sample columns and no contig in two files. "
                             "All samples are used, including REF. Results are pooled across files.")
    parser.add_argument("--out-prefix", required=True)
    parser.add_argument("-n", type=int, help="SFS projection size (default: minimum eligible call count)")
    parser.add_argument("--jobs", type=int, default=1,
                        help="Process up to this many VCFs in parallel; request as many CPUs "
                             "from SLURM (default: 1)")
    parser.add_argument("--ancestral", type=Path,
                        help="Unfold with a plain or gzip table headed chrom pos ancestral derived "
                             "(1-based POS), sorted in the same contig and position order as the VCFs. "
                             "With --jobs > 1, the table must be bgzip-compressed, tab-separated and "
                             "indexed with tabix -s1 -b2 -e2 -S1. "
                             "Unlisted sites are excluded from the unfolded SFS.")
    parser.add_argument("--deletion-block", action="store_true",
                        help="Calculate analytic Tajima's D for a VCF sliced to one known, "
                             "completely linked deletion. Requires fixed carrier and N masks "
                             f"and at most {MAX_HAPLOTYPES} haplotypes after excluding Ns.")
    args = parser.parse_args()
    print('WARNING: this analysis assumes every GT "." is structural absence and applies a deletion model. '
          'ARGprep also encodes unknown bases, absent alignments, and quality masks as ".". '
          'An explicit "N" call is ordinary missingness.', file=sys.stderr)
    if args.deletion_block:
        print("The deletion-block null assumes a single-origin neutral deletion, "
              "constant population size, and no recombination within the block.", file=sys.stderr)
    try:
        stats_path, sfs_path, plot_path = [Path(args.out_prefix + suffix)
                                          for suffix in (".stats.tsv", ".sfs.tsv", ".sfs.png")]
        for path in (stats_path, sfs_path, plot_path):
            if path.exists() or path.is_symlink():
                raise ValueError(f"output already exists: {path}")
        stats, spectrum = summarize_files(args.vcf, args.ancestral, jobs=args.jobs,
                                          deletion_block=args.deletion_block)
        if not spectrum:
            raise ValueError("no sites eligible for the SFS")
        target = args.n if args.n is not None else min(n for n, _ in spectrum)
        used = sum(count for (n, _), count in spectrum.items() if n >= target)
        if target < 2 or not used:
            raise ValueError("-n must be at least 2 and no larger than the maximum eligible called count")
        folded = args.ancestral is None
        bins = project(spectrum, target, folded)
        stats.update(sfs_n=target, sfs_sites=used, sfs_sites_below_n=sum(spectrum.values()) - used,
                     sfs_folded=str(folded).lower())
        write_plot(plot_path, bins, target, folded)
        with stats_path.open("x") as handle:
            handle.write("metric\tvalue\n")
            for key, value in stats.items():
                handle.write(f'{key}\t{"NA" if value is None else value}\n')
        with sfs_path.open("x") as handle:
            label = "minor_allele_count" if folded else "derived_allele_count"
            handle.write(f"{label}\texpected_sites\n")
            for k, value in enumerate(bins):
                handle.write(f"{k}\t{value:.15g}\n")
    except (OSError, ValueError, ArithmeticError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
