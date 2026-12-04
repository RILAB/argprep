#!/usr/bin/env python3
"""Estimate diversity in windows and plot the SFS from haploid all-sites VCFs or aligned FASTAs.

pi, Watterson's theta and Tajima's D follow pixy (Korunes and Samuk 2021;
Bailey et al. 2025, pixy >= 2.2.2): every missing call, including dots from
alignment gaps, is ordinary missing data.
"""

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

import numpy as np

BASES = set("ACGT")
NUCLEOTIDES = BASES | {"N"}
DIGITS = "0123456789"
ANCESTRAL_HEADER = ["chrom", "pos", "ancestral", "derived"]
QC_KEYS = ("vcf_sites", "sites_with_sv_calls", "sites_with_unknown_calls",
           "low_call_sites", "multiallelic_sites", "unpolarized_sites")
WINDOW_STATS = ("analyzed_sites", "segregating_sites", "pi", "theta_w", "pi_minus_theta_w",
                "tajima_d", "mean_called")
WINDOW_QC = QC_KEYS[:-1]
WINDOW_COLUMNS = ("chrom", "start", "end") + WINDOW_STATS + WINDOW_QC


def harmonic(n, power=1):
    """sum_{i=1}^{n-1} 1/i^power."""
    return math.fsum(1 / i**power for i in range(1, n))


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



def genotype_counts(fmt, genotypes, alleles, samples):
    """Count haploid calls in one record's sample columns.

    Returns (Counter of called alleles, dot calls, N calls). Both kinds of
    missing call are missing data; they are counted apart only for the QC
    columns. With a GT:MC FORMAT, `.:N` (unknown or masked) counts as N and any
    other dot (`.:G` gap, `.:U` unaligned, bare `.`) as a dot. ARGprep records
    (FORMAT=GT or GT:MC, one character per genotype once the causes are folded
    in) are counted with C-level string operations; anything else uses the
    general parser.
    """
    fast = genotypes
    if fmt == "GT:MC":
        # A leftover ":" (e.g. an invalid cause) fails the shape check below and
        # reaches the general parser, which reports it.
        fast = genotypes.replace(".:G", ".").replace(".:U", ".").replace(".:N", "N")
    if (fmt in {"GT", "GT:MC"} and len(alleles) <= len(DIGITS)
            and len(fast) == 2 * samples - 1
            and fast[1::2] == "\t" * (samples - 1)):
        calls = fast[::2]
        counts = Counter()
        for index, allele in enumerate(alleles):
            copies = calls.count(DIGITS[index])
            if copies:
                counts[allele] += copies
        deleted = calls.count(".")
        unknown = calls.count("N")
        if sum(counts.values()) + deleted + unknown == samples:
            unknown += counts.pop("N", 0)
            return counts, deleted, unknown
        # Otherwise an unexpected character is present: let the general parser report it.

    fields = genotypes.split("\t")
    if len(fields) != samples:
        raise ValueError("expected one genotype column per sample")
    tags = fmt.split(":")
    gt_index = tags.index("GT")
    cause_index = tags.index("MC") if "MC" in tags else None
    counts = Counter()
    for sample in fields:
        sample_fields = sample.split(":")
        gt = sample_fields[gt_index]
        if gt == ".":
            cause = (sample_fields[cause_index] if cause_index is not None
                     and cause_index < len(sample_fields) else ".") or "."
            if cause not in {"G", "U", "N", "."}:
                raise ValueError(f"invalid missing-call cause {cause!r}")
            call = "N" if cause == "N" else "."
        elif gt == "N":
            call = "N"
        elif gt.isascii() and gt.isdecimal():
            call = alleles[int(gt)]
        else:
            raise ValueError("expected a haploid GT")
        counts[call] += 1
    deleted = counts.pop(".", 0)
    unknown = counts.pop("N", 0)
    return counts, deleted, unknown


def vcf_samples(path):
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#CHROM\t"):
                return line.rstrip("\r\n").split("\t")[9:]
            if not line.startswith("#"):
                break
    raise ValueError(f"{path}: missing #CHROM header line")



FASTA_SUFFIXES = {".fa", ".fasta", ".fna", ".fas", ".aln"}


def fasta_contig(path):
    """Contig name for a FASTA: the file name without compression and FASTA suffixes."""
    name = path.name
    for suffixes in ({".gz", ".bgz"}, FASTA_SUFFIXES):
        stem, dot, suffix = name.rpartition(".")
        if dot and "." + suffix.lower() in suffixes:
            name = stem
    return name


def read_fasta_alignment(path):
    """Return (sample names, uint8 array of shape (samples, columns)), uppercased."""
    names, chunks = [], []
    with open_text(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                names.append(line[1:].split(maxsplit=1)[0] if line[1:].strip() else "")
                chunks.append([])
            elif not names:
                raise ValueError(f"{path}: sequence data before the first FASTA header")
            else:
                chunks[-1].append(line)
    if not names:
        raise ValueError(f"{path}: no FASTA records")
    if "" in names or len(set(names)) != len(names):
        raise ValueError(f"{path}: FASTA sample names must be non-empty and unique")
    sequences = ["".join(chunk).upper() for chunk in chunks]
    if len({len(seq) for seq in sequences}) != 1:
        raise ValueError(f"{path}: aligned FASTA sequences must all have the same length")
    try:
        data = np.frombuffer("".join(sequences).encode("ascii"), dtype=np.uint8)
    except UnicodeEncodeError as exc:
        raise ValueError(f"{path}: FASTA sequences must be ASCII") from exc
    return names, data.reshape(len(names), len(sequences[0]))


def fasta_samples(path):
    """Sample names of an aligned FASTA, in file order."""
    names = []
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                names.append(line[1:].split(maxsplit=1)[0] if line[1:].strip() else "")
    if not names:
        raise ValueError(f"{path}: no FASTA records")
    return names



def read_fasta(path):
    """Yield the same per-site records as `read_vcf`, one per alignment column.

    Positions are 1-based column numbers; the contig is named after the file.
    A/C/G/T are calls; "-" is counted as a dot and anything else (N, ?, IUPAC)
    as N, and both are missing data.
    """
    _, data = read_fasta_alignment(path)
    chrom = fasta_contig(path)
    samples = data.shape[0]
    columns = np.ascontiguousarray(data.T)
    for index in range(columns.shape[0]):
        column = columns[index].tobytes().decode("ascii")
        counts = Counter()
        for base in "ACGT":
            copies = column.count(base)
            if copies:
                counts[base] = copies
        deleted = column.count("-")
        unknown = samples - deleted - sum(counts.values())
        yield (chrom, index + 1), counts, deleted, unknown


def read_vcf(path):
    """Yield (chrom, pos), allele Counter, dot calls and N calls per record."""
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
                counts, deleted, unknown = genotype_counts(fields[8], fields[9], alleles, samples)
            except (IndexError, ValueError) as exc:
                raise ValueError(f"{chrom}:{pos}: invalid haploid GT ({exc})") from exc
            yield (chrom, int(pos)), counts, deleted, unknown


class Counts:
    """Pixy-style tallies for one window.

    Analyzed sites are invariant or biallelic sites with at least two calls.
    `diffs` and `comps` are pairwise differences and comparisons summed over
    sites; `site_pi` sums each site's own pi and `site_theta` sums 1/a_n over
    segregating sites, n being the site's call count.
    """

    def __init__(self):
        self.sites = self.segregating = self.called = 0
        self.diffs = self.comps = 0
        self.site_pi = self.site_theta = 0.0
        self.qc = Counter(dict.fromkeys(QC_KEYS, 0))

    def add(self, called, minor, deleted, unknown, skip):
        self.qc["vcf_sites"] += 1
        self.qc["sites_with_sv_calls"] += bool(deleted)
        self.qc["sites_with_unknown_calls"] += bool(unknown)
        if skip:
            self.qc[skip] += 1
            return
        self.sites += 1
        self.called += called
        comps = called * (called - 1) // 2
        self.comps += comps
        if minor:
            diffs = minor * (called - minor)
            self.segregating += 1
            self.diffs += diffs
            self.site_pi += diffs / comps
            self.site_theta += 1 / harmonic(called)


def classify(counts):
    """Return (called, minor count, reason the site is skipped or None)."""
    called = sum(counts.values())
    if called < 2:
        return called, 0, "low_call_sites"
    if len(counts) > 2:
        return called, 0, "multiallelic_sites"
    return called, min(counts.values()) if len(counts) == 2 else 0, None


def tajima_sd(n, segregating):
    """Standard deviation of pi - theta_W (Tajima 1989), as pixy computes it."""
    a1, a2 = harmonic(n), harmonic(n, 2)
    b1 = (n + 1) / (3 * (n - 1))
    b2 = 2 * (n * n + n + 3) / (9 * n * (n - 1))
    c1 = b1 - 1 / a1
    c2 = b2 - (n + 2) / (a1 * n) + a2 / a1**2
    e1, e2 = c1 / a1, c2 / (a1**2 + a2)
    return math.sqrt(e1 * segregating + e2 * segregating * (segregating - 1))


def diversity_stats(counts):
    """Per-base pi, theta_W and Tajima's D for one window, or None if it is empty.

    As in pixy (>= 2.2.2): pi is summed differences over summed comparisons;
    theta_W is the mean over sites of each site's 1/a_n if segregating; D is
    (sum of site pi - sum of site theta_W) over Tajima's standard deviation
    for the window's rounded mean call count.
    """
    sites = counts.sites
    if not sites:
        return None
    pi = counts.diffs / counts.comps
    theta = counts.site_theta / sites
    mean_called = counts.called / sites
    d = None
    n = round(mean_called)
    if counts.segregating and n >= 2:
        sd = tajima_sd(n, counts.segregating)
        if sd > 0:
            d = (counts.site_pi - counts.site_theta) / sd
    return dict(analyzed_sites=sites, segregating_sites=counts.segregating, pi=pi,
                theta_w=theta, pi_minus_theta_w=pi - theta, tajima_d=d,
                mean_called=mean_called)


def window_row(key, size, counts):
    chrom, index = key
    row = dict(chrom=chrom, start=index * size + 1, end=(index + 1) * size)
    stats = diversity_stats(counts) or {}
    row.update({column: stats.get(column) for column in WINDOW_STATS})
    row.update({column: counts.qc[column] for column in WINDOW_QC})
    return row


def unsorted_window_vcf(chrom, pos):
    return ValueError(f"{chrom}:{pos}: --window requires VCFs sorted by contig and position")


def tally(path, states, *, window, fasta=False):
    """Return (spectrum, contigs in order, window rows, unpolarized sites) for one input."""
    unpolarized = 0
    spectrum = Counter()
    contigs = []
    rows = []
    current = win = last = None
    records = read_fasta(path) if fasta else read_vcf(path)
    for key, counts, deleted, unknown in records:
        chrom, pos = key
        if not contigs or contigs[-1] != chrom:
            if chrom in contigs:
                raise unsorted_window_vcf(chrom, pos)
            contigs.append(chrom)
        called, minor, skip = classify(counts)
        if last is not None and chrom == last[0] and pos <= last[1]:
            raise unsorted_window_vcf(chrom, pos)
        last = key
        window_key = chrom, (pos - 1) // window
        if window_key != current:
            if win is not None:
                rows.append(window_row(current, window, win))
            win = Counts()
            current = window_key
        win.add(called, minor, deleted, unknown, skip)
        if skip:
            continue
        if states is None:
            spectrum[called, minor] += 1
            continue
        polarization = states.get(key)
        if polarization is None:
            unpolarized += 1
            continue
        ancestral, derived = polarization
        if counts.keys() - {ancestral, derived}:
            raise ValueError(f"{key[0]}:{key[1]}: observed alleles disagree with polarization")
        spectrum[called, counts[derived]] += 1
    if win is not None:
        rows.append(window_row(current, window, win))
    return spectrum, list(dict.fromkeys(contigs)), rows, unpolarized


def _tally_worker(task):
    index, path, ancestral, window, fasta = task
    states = IndexedAncestralStates(ancestral) if ancestral is not None else None
    result = tally(path, states, window=window, fasta=fasta)
    if states is not None:
        states.finish()
    return index, path, result


def summarize_files(paths, ancestral=None, *, jobs=1, window=None, fasta=False):
    """Process VCFs (or aligned FASTAs) that cover disjoint contigs, optionally in parallel.

    Returns (summary, spectrum, window rows); rows follow the order of `paths`.
    """
    if jobs < 1:
        raise ValueError("--jobs must be at least 1")
    if window is None or window < 1:
        raise ValueError("--window must be given and at least 1")
    if fasta and ancestral is not None:
        raise ValueError("--ancestral is not supported with --fasta")
    if len({p.resolve() for p in paths}) != len(paths):
        raise ValueError("the same input file was given more than once")
    read_samples = fasta_samples if fasta else vcf_samples
    samples = read_samples(paths[0])
    for path in paths[1:]:
        if read_samples(path) != samples:
            raise ValueError(f"{path}: sample names differ from {paths[0]}")

    parallel = jobs > 1 and len(paths) > 1
    if parallel and ancestral is not None and not has_tabix_index(ancestral):
        raise ValueError("--jobs with --ancestral needs a bgzip-compressed, tab-separated table "
                         "indexed with: tabix -s1 -b2 -e2 -S1 TABLE.gz")
    if parallel:
        tasks = [(index, path, ancestral, window, fasta) for index, path in enumerate(paths)]
        with multiprocessing.get_context("fork").Pool(min(jobs, len(paths))) as pool:
            results = list(pool.imap_unordered(_tally_worker, tasks))
    else:
        states = open_ancestral(ancestral) if ancestral is not None else None
        results = [(index, path, tally(path, states, window=window, fasta=fasta))
                   for index, path in enumerate(paths)]
        if states is not None:
            states.finish()

    spectrum = Counter()
    rows = []
    owner = {}
    unpolarized = 0
    for _, path, (spec, contigs, window_rows, unpolar) in sorted(results, key=lambda r: r[0]):
        for contig in contigs:
            if contig in owner:
                raise ValueError(f"contig {contig} appears in both {owner[contig]} and {path}")
            owner[contig] = path
        spectrum.update(spec)
        rows.extend(window_rows)
        unpolarized += unpolar
    summary = dict(input_files=len(paths), unpolarized_sites=unpolarized)
    return summary, spectrum, rows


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


def write_table(path, header, rows):
    with path.open("x") as handle:
        handle.write("\t".join(header) + "\n")
        for row in rows:
            handle.write("\t".join("NA" if value is None else str(value) for value in row) + "\n")



def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("inputs", type=Path, nargs="+", metavar="INPUT",
                        help="One or more plain or gzip all-sites VCFs (for example, ARGprep's one file "
                             "per contig) with identical sample columns and no contig in two files, "
                             "or aligned FASTAs with --fasta. All samples are used, including REF.")
    parser.add_argument("--fasta", action="store_true",
                        help="Inputs are aligned FASTAs (plain or gzip), one contig per file, named "
                             "after the file. Each column is a site and --window counts columns. "
                             "A/C/G/T are calls; anything else ('-', N, ?, IUPAC) is missing. "
                             "Sample names must match across files.")
    parser.add_argument("--out-prefix", required=True)
    parser.add_argument("--window", type=int, metavar="BP", required=True,
                        help="Report every statistic in non-overlapping windows of this many bp "
                             "(1-based, aligned to position 1) in PREFIX.windows.tsv. "
                             "Requires sorted VCFs.")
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
    args = parser.parse_args()
    try:
        paths = {suffix: Path(args.out_prefix + suffix) for suffix in
                 (".windows.tsv", ".sfs.tsv", ".sfs_info.tsv", ".sfs.png")}
        for path in paths.values():
            if path.exists() or path.is_symlink():
                raise ValueError(f"output already exists: {path}")
        summary, spectrum, rows = summarize_files(args.inputs, args.ancestral, jobs=args.jobs,
                                                  window=args.window, fasta=args.fasta)
        if not spectrum:
            raise ValueError("no sites eligible for the SFS")
        target = args.n if args.n is not None else min(n for n, _ in spectrum)
        used = sum(count for (n, _), count in spectrum.items() if n >= target)
        if target < 2 or not used:
            raise ValueError("-n must be at least 2 and no larger than the maximum eligible called count")
        folded = args.ancestral is None
        bins = project(spectrum, target, folded)
        info = dict(sfs_n=target, sfs_sites=used, sfs_sites_below_n=sum(spectrum.values()) - used,
                    sfs_folded=str(folded).lower(), unpolarized_sites=summary["unpolarized_sites"],
                    input_files=summary["input_files"])
        write_plot(paths[".sfs.png"], bins, target, folded)
        label = "minor_allele_count" if folded else "derived_allele_count"
        write_table(paths[".sfs.tsv"], (label, "expected_sites"),
                    [(k, f"{value:.15g}") for k, value in enumerate(bins)])
        write_table(paths[".sfs_info.tsv"], ("metric", "value"), info.items())
        write_table(paths[".windows.tsv"], WINDOW_COLUMNS,
                    [[row[c] for c in WINDOW_COLUMNS] for row in rows])
    except (OSError, ValueError, ArithmeticError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
