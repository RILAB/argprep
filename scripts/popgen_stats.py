#!/usr/bin/env python3
"""Estimate diversity in windows and plot the SFS from haploid all-sites VCFs or aligned FASTAs."""

import argparse
import gzip
import math
import multiprocessing
import shutil
import signal
import subprocess
import sys
from collections import Counter, deque
from pathlib import Path

import numpy as np

if __package__:
    from .deletion_sfs import expected, pairwise
    from .deletion_window import MAX_WINDOW_HAPLOTYPES, block_statistics, deletion_window
    from .ferretti_variance import tajima_d as ferretti_tajima_d
    from .linked_deletion import (GeneticMap, LinkageModel, absent_expected,
                                  estimate_cover_rate, harmonic)
else:
    from deletion_sfs import expected, pairwise
    from deletion_window import MAX_WINDOW_HAPLOTYPES, block_statistics, deletion_window
    from ferretti_variance import tajima_d as ferretti_tajima_d
    from linked_deletion import (GeneticMap, LinkageModel, absent_expected,
                                 estimate_cover_rate, harmonic)

BASES = set("ACGT")
NUCLEOTIDES = BASES | {"N"}
DIGITS = "0123456789"
CALLED_MASK = str.maketrans(DIGITS, "c" * len(DIGITS))
ANCESTRAL_HEADER = ["chrom", "pos", "ancestral", "derived"]
QC_KEYS = ("vcf_sites", "sites_with_sv_calls", "sites_with_unknown_calls",
           "low_call_sites", "multiallelic_sites", "unpolarized_sites")
WINDOW_STATS = ("analyzed_sites", "segregating_sites", "pi", "theta_w", "pi_minus_theta_w",
                "tajima_d", "tajima_d_method", "mean_called")
WINDOW_QC = QC_KEYS[:-1]
WINDOW_COLUMNS = ("chrom", "start", "end") + WINDOW_STATS + WINDOW_QC
MAX_TRACKED_PATTERNS = 100_000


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


def genotype_counts(fmt, genotypes, alleles, samples, want_mask=False, *, unaligned_as_missing=False):
    """Count haploid calls in one record's sample columns.

    Returns (Counter of called alleles, dot calls, N calls, mask or None),
    where the mask has one character per sample: "c" for called, "." or "N".
    ARGprep records (FORMAT=GT or GT:MC, one character per genotype once the
    missing-call causes are folded in) are counted with C-level string
    operations; anything else uses the general parser.
    """
    fast = genotypes
    if fmt == "GT:MC":
        # Fold each cause into one character: "." enters the deletion model, "N"
        # is ordinary missingness. A leftover ":" (e.g. an invalid cause) fails
        # the shape check below and reaches the general parser, which reports it.
        if unaligned_as_missing:
            fast = (genotypes.replace(".:G", "\0").replace(".:U", "N").replace(".:N", "N")
                    .replace(".", "N").replace("\0", "."))
        else:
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
            if unaligned_as_missing and deleted and fmt == "GT":
                # Legacy GT-only records do not identify the cause of a dot.
                unknown += deleted
                deleted = 0
                calls = calls.replace(".", "N")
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
    tags = fmt.split(":")
    gt_index = tags.index("GT")
    cause_index = tags.index("MC") if "MC" in tags else None
    counts = Counter()
    mask = []
    for sample in fields:
        sample_fields = sample.split(":")
        gt = sample_fields[gt_index]
        if gt == ".":
            cause = (sample_fields[cause_index] if cause_index is not None
                     and cause_index < len(sample_fields) else ".") or "."
            if cause not in {"G", "U", "N", "."}:
                raise ValueError(f"invalid missing-call cause {cause!r}")
            call = "N" if cause == "N" or (cause != "G" and unaligned_as_missing) else "."
        elif gt == "N":
            call = "N"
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


def check_deletion_block(records):
    """Pass records through, checking they form one deletion block."""
    signature = None
    previous = 0
    for record in records:
        (chrom, position), counts, _, _, mask = record
        if signature is None:
            signature = chrom, mask
        if signature != (chrom, mask):
            raise ValueError(f"{chrom}:{position}: expected one contig and identical carrier and N masks")
        if position <= previous:
            raise ValueError(f"{chrom}:{position}: expected unique, increasing positions")
        previous = position
        if len(counts) > 2:
            raise ValueError(f"{chrom}:{position}: expected biallelic or invariant sites")
        yield record


FASTA_SUFFIXES = {".fa", ".fasta", ".fna", ".fas", ".aln"}
# FASTA characters: A/C/G/T are calls, "-" is a dot (structural absence), and
# anything else (N, ?, IUPAC codes) is ordinary missingness.
FASTA_MASK = bytes(ord("c") if chr(b) in BASES else ord(".") if chr(b) == "-" else ord("N")
                   for b in range(256))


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
    """
    _, data = read_fasta_alignment(path)
    chrom = fasta_contig(path)
    samples = data.shape[0]
    columns = np.ascontiguousarray(data.T)
    masks = np.ascontiguousarray(np.frombuffer(FASTA_MASK, dtype=np.uint8)[data].T)
    for index in range(columns.shape[0]):
        column = columns[index].tobytes().decode("ascii")
        mask = masks[index].tobytes().decode("ascii")
        counts = Counter()
        for base in "ACGT":
            copies = column.count(base)
            if copies:
                counts[base] = copies
        deleted = mask.count(".")
        unknown = samples - deleted - sum(counts.values())
        yield (chrom, index + 1), counts, deleted, unknown, mask


def read_vcf(path, *, deletion_block=False, unaligned_as_missing=False):
    """Yield (chrom, pos), allele Counter, dot calls, N calls and the call mask per record."""
    if deletion_block:
        yield from check_deletion_block(read_vcf(path, unaligned_as_missing=unaligned_as_missing))
        return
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
                    fields[8], fields[9], alleles, samples, True,
                    unaligned_as_missing=unaligned_as_missing)
            except (IndexError, ValueError) as exc:
                raise ValueError(f"{chrom}:{pos}: invalid haploid GT ({exc})") from exc
            yield (chrom, int(pos)), counts, deleted, unknown, mask


class Counts:
    """Tallies for one set of sites: a window, or a deletion block.

    `patterns` counts analyzed sites by call mask ("c", "N" or "." per sample),
    which is what the variance of Tajima's D needs. It becomes None once more
    than MAX_TRACKED_PATTERNS distinct masks are seen, or if not tracked.
    """

    def __init__(self, *, track_patterns=True):
        self.coverage = Counter()
        self.variants = Counter()
        self.qc = Counter(dict.fromkeys(QC_KEYS, 0))
        self.patterns = Counter() if track_patterns else None
        # Linkage model only: summed per-site expectations (g, q) and the number
        # of sites still waiting for the next deletion to the right.
        self.seg_expected = 0.0
        self.pair_expected = 0.0
        self.pending = 0
        self.closed = False

    def add(self, called, minor, deleted, unknown, mask, skip):
        self.qc["vcf_sites"] += 1
        self.qc["sites_with_sv_calls"] += bool(deleted)
        self.qc["sites_with_unknown_calls"] += bool(unknown)
        if skip:
            self.qc[skip] += 1
            return
        self.coverage[called, deleted] += 1
        if minor:
            self.variants[called, minor] += 1
        if self.patterns is not None:
            self.patterns[mask] += 1
            if len(self.patterns) > MAX_TRACKED_PATTERNS:
                self.patterns = None


def classify(counts):
    """Return (called, minor count, reason the site is skipped or None)."""
    called = sum(counts.values())
    if called < 2:
        return called, 0, "low_call_sites"
    if len(counts) > 2:
        return called, 0, "multiallelic_sites"
    return called, min(counts.values()) if len(counts) == 2 else 0, None


LINKAGE_METHODS = {"classical", "ferretti_2012", "ferretti_2012_sampled_pairs"}


def diversity_stats(counts, linkage=False):
    """Per-base pi, theta_W, and Tajima's D for one window, or None if it is empty.

    By default, sites in a window are taken to share one genealogy, so a window
    with dots is analyzed conditionally on its deletions at every site. With
    `linkage`, each site was instead conditioned on its nearest deletion at its
    map distance (see linked_deletion.py), and D uses the Ferretti et al. (2012)
    variance with the corrected theta_W.
    """
    coverage, variants = counts.coverage, counts.variants
    sites = sum(coverage.values())
    if not sites:
        return None
    segregating = sum(variants.values())
    pi_sum = math.fsum(count * pairwise(n, k) for (n, k), count in variants.items())
    mean_called = sum(n * count for (n, _), count in coverage.items()) / sites
    if linkage:
        big_g, big_q = counts.seg_expected, counts.pair_expected
        if linkage == "absence":
            # Sites also had no other deletion over them: estimate the cover rate
            # from this window's share of sites without dots, then add each
            # site's first-order decrement, which depends only on its call count.
            no_dots = sum(count for (_, deleted), count in coverage.items() if not deleted)
            visible = round(sum((n + deleted) * count
                                for (n, deleted), count in coverage.items()) / sites)
            cover_rate = estimate_cover_rate(no_dots / sites, visible)
            for (n, _), count in coverage.items():
                g_abs, q_abs = absent_expected(n, round(cover_rate, 6))
                big_g += count * (g_abs - harmonic(n))
                big_q += count * (q_abs - 1.0)
        pi = pi_sum / big_q
        theta = segregating / big_g
        if counts.patterns is None:
            d, method = None, "unavailable_too_many_missing_patterns"
        else:
            d, method = ferretti_tajima_d(sites * (pi - theta), segregating, counts.patterns,
                                          theta=theta if segregating else None)
            if method in LINKAGE_METHODS:
                method = "linkage_" + method
        return dict(analyzed_sites=sites, segregating_sites=segregating, pi=pi, theta_w=theta,
                    pi_minus_theta_w=pi - theta, tajima_d=d, tajima_d_method=method,
                    mean_called=mean_called)
    # Equation (16) renormalization, summed across site-specific null spectra.
    denominators = [(count, *expected(n, deleted)) for (n, deleted), count in coverage.items()]
    pi = pi_sum / math.fsum(count * pair for count, _, pair in denominators)
    theta = segregating / math.fsum(count * seg for count, seg, _ in denominators)
    has_dots = any(deleted for _, deleted in coverage)
    if counts.patterns is None:
        d, method = None, "unavailable_too_many_missing_patterns"
    elif has_dots:
        window_pi, window_theta, d, method = deletion_window(
            counts.patterns, pi_sum, segregating)
        if window_pi is not None:
            pi, theta = window_pi, window_theta
    else:
        # The contrast is L*(pi_hat - theta_W_hat) in Ferretti et al. (2012), eq. 6.
        d, method = ferretti_tajima_d(pi_sum - theta * sites, segregating, counts.patterns)
    return dict(analyzed_sites=sites, segregating_sites=segregating, pi=pi, theta_w=theta,
                pi_minus_theta_w=pi - theta, tajima_d=d, tajima_d_method=method,
                mean_called=mean_called)


def window_row(key, size, counts, linkage=False):
    chrom, index = key
    row = dict(chrom=chrom, start=index * size + 1, end=(index + 1) * size)
    stats = diversity_stats(counts, linkage) or dict(tajima_d_method="no_sites")
    row.update({column: stats.get(column) for column in WINDOW_STATS})
    row.update({column: counts.qc[column] for column in WINDOW_QC})
    return row


class LinkedWindows:
    """Windows whose sites are conditioned on their nearest deletion by map distance.

    A site without dots needs the nearest deletion on each side, so it waits
    until the next site with dots arrives, or until it is farther from the
    current position than the decay table reaches (any later deletion is then
    irrelevant). Windows are reported once closed and fully resolved.
    """

    def __init__(self, model, size):
        self.model, self.size = model, size
        self.open = deque()  # (window key, Counts)
        self.rows = []
        self.pending = deque()  # (Counts, cM, mask)
        self.left = None  # (cM, mask) of the last site with dots
        self.chrom = None

    def _resolve(self, right, limit=None):
        while self.pending:
            counts, cm, mask = self.pending[0]
            if limit is not None and self.model.rho(cm, limit) < self.model.rho_max:
                break
            self.pending.popleft()
            seg, pair = self.model.site(cm, mask, self.left, right)
            counts.seg_expected += seg
            counts.pair_expected += pair
            counts.pending -= 1

    def _flush(self):
        while self.open and self.open[0][1].closed and not self.open[0][1].pending:
            key, counts = self.open.popleft()
            self.rows.append(window_row(key, self.size, counts,
                                        linkage="absence" if self.model.absence else True))

    def new_window(self, key):
        if self.open:
            self.open[-1][1].closed = True
        counts = Counts()
        self.open.append((key, counts))
        self._flush()
        return counts

    def add_site(self, counts, chrom, pos, called, deleted, mask, skip):
        if chrom != self.chrom:
            self._resolve(None)
            self.left, self.chrom = None, chrom
            self.model.map.check(chrom)
        cm = self.model.map.cm(chrom, pos)
        if deleted:
            right = (cm, mask)
            self._resolve(right)
            self.left = right
            if not skip:
                seg, pair = expected(called, deleted)
                counts.seg_expected += seg
                counts.pair_expected += pair
        else:
            # Sites too far left of here for any later deletion to matter.
            self._resolve(None, limit=cm)
            if not skip:
                self.pending.append((counts, cm, mask))
                counts.pending += 1
        self._flush()

    def finish(self):
        self._resolve(None)
        if self.open:
            self.open[-1][1].closed = True
        self._flush()
        return self.rows


def unsorted_window_vcf(chrom, pos):
    return ValueError(f"{chrom}:{pos}: --window requires VCFs sorted by contig and position")


def tally(path, states, *, deletion_block=False, window=None, unaligned_as_missing=False,
          fasta=False, linkage=None):
    """Return (block counts or None, spectrum, contigs in order, window rows) for one input."""
    block = Counts(track_patterns=False) if deletion_block else None
    unpolarized = 0
    spectrum = Counter()
    contigs = []
    rows = []
    current = win = last = None
    linked = LinkedWindows(linkage, window) if linkage is not None and window else None
    if fasta:
        records = read_fasta(path)
        if deletion_block:
            records = check_deletion_block(records)
    else:
        records = read_vcf(path, deletion_block=deletion_block,
                           unaligned_as_missing=unaligned_as_missing)
    for key, counts, deleted, unknown, mask in records:
        chrom, pos = key
        if not contigs or contigs[-1] != chrom:
            if chrom in contigs and window:
                raise unsorted_window_vcf(chrom, pos)
            contigs.append(chrom)
        called, minor, skip = classify(counts)
        if window:
            if last is not None and chrom == last[0] and pos <= last[1]:
                raise unsorted_window_vcf(chrom, pos)
            last = key
            window_key = chrom, (pos - 1) // window
            if window_key != current:
                if linked is not None:
                    win = linked.new_window(window_key)
                else:
                    if win is not None:
                        rows.append(window_row(current, window, win))
                    win = Counts()
                current = window_key
            win.add(called, minor, deleted, unknown, mask, skip)
            if linked is not None:
                linked.add_site(win, chrom, pos, called, deleted, mask, skip)
        if block is not None:
            block.add(called, minor, deleted, unknown, mask, skip)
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
    if linked is not None:
        rows = linked.finish()
    elif win is not None:
        rows.append(window_row(current, window, win))
    return block, spectrum, list(dict.fromkeys(contigs)), rows, unpolarized


def block_summary(block):
    """Statistics for a VCF sliced to one deletion block."""
    sites = sum(block.coverage.values())
    if not sites:
        raise ValueError("no invariant or biallelic sites with at least two calls")
    # The reader has verified that the same samples are called and the same
    # carriers are absent throughout this one block.
    ((called, deleted),) = block.coverage
    segregating = sum(block.variants.values())
    minor_counts = {k: count for (_, k), count in block.variants.items()}
    minor_counts[0] = sites - segregating
    stats = block_statistics(called, deleted, minor_counts)
    stats.update(mean_called=float(called), **{k: block.qc[k] for k in WINDOW_QC})
    return stats


def _tally_worker(task):
    index, path, ancestral, deletion_block, window, unaligned_as_missing, fasta, linkage = task
    states = IndexedAncestralStates(ancestral) if ancestral is not None else None
    result = tally(path, states, deletion_block=deletion_block, window=window,
                   unaligned_as_missing=unaligned_as_missing, fasta=fasta, linkage=linkage)
    if states is not None:
        states.finish()
    return index, path, result


def summarize_files(paths, ancestral=None, *, jobs=1, deletion_block=False, window=None,
                    unaligned_as_missing=False, fasta=False, genetic_map=None, ne=None,
                    absence=True):
    """Process VCFs (or aligned FASTAs) that cover disjoint contigs, optionally in parallel.

    Returns (summary, spectrum, window rows); rows follow the order of `paths`.
    The summary holds run information (and the block statistics with
    `deletion_block`).
    """
    if jobs < 1:
        raise ValueError("--jobs must be at least 1")
    if deletion_block:
        if len(paths) != 1 or window:
            raise ValueError("--deletion-block takes exactly one input file and no --window")
    elif window is None or window < 1:
        raise ValueError("--window must be given and at least 1")
    if fasta and ancestral is not None:
        raise ValueError("--ancestral is not supported with --fasta")
    if fasta and unaligned_as_missing:
        raise ValueError("--unaligned-as-missing does not apply to --fasta; '-' is always a deletion")
    if len({p.resolve() for p in paths}) != len(paths):
        raise ValueError("the same input file was given more than once")
    read_samples = fasta_samples if fasta else vcf_samples
    samples = read_samples(paths[0])
    for path in paths[1:]:
        if read_samples(path) != samples:
            raise ValueError(f"{path}: sample names differ from {paths[0]}")
    linkage = None
    if genetic_map is not None:
        if deletion_block:
            raise ValueError("a genetic map does not apply to --deletion-block")
        if ne is None:
            raise ValueError("--ne is required with --genetic-map or --cm-per-mb")
        linkage = LinkageModel(genetic_map, ne, len(samples), absence=absence)
    elif ne is not None:
        raise ValueError("--ne needs --genetic-map or --cm-per-mb")

    parallel = jobs > 1 and len(paths) > 1
    if parallel and ancestral is not None and not has_tabix_index(ancestral):
        raise ValueError("--jobs with --ancestral needs a bgzip-compressed, tab-separated table "
                         "indexed with: tabix -s1 -b2 -e2 -S1 TABLE.gz")
    if parallel:
        tasks = [(index, path, ancestral, deletion_block, window, unaligned_as_missing, fasta,
                  linkage)
                 for index, path in enumerate(paths)]
        with multiprocessing.get_context("fork").Pool(min(jobs, len(paths))) as pool:
            results = list(pool.imap_unordered(_tally_worker, tasks))
    else:
        states = open_ancestral(ancestral) if ancestral is not None else None
        results = [(index, path, tally(path, states, deletion_block=deletion_block, window=window,
                                       unaligned_as_missing=unaligned_as_missing, fasta=fasta,
                                       linkage=linkage))
                   for index, path in enumerate(paths)]
        if states is not None:
            states.finish()

    spectrum = Counter()
    rows = []
    owner = {}
    unpolarized = 0
    block = None
    for _, path, (block, spec, contigs, window_rows, unpolar) in sorted(results, key=lambda r: r[0]):
        for contig in contigs:
            if contig in owner:
                raise ValueError(f"contig {contig} appears in both {owner[contig]} and {path}")
            owner[contig] = path
        spectrum.update(spec)
        rows.extend(window_rows)
        unpolarized += unpolar
    summary = block_summary(block) if deletion_block else {}
    summary.update(input_files=len(paths), unpolarized_sites=unpolarized)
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
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path, nargs="+", metavar="INPUT",
                        help="One or more plain or gzip all-sites VCFs (for example, ARGprep's one file "
                             "per contig) with identical sample columns and no contig in two files, "
                             "or aligned FASTAs with --fasta. All samples are used, including REF.")
    parser.add_argument("--fasta", action="store_true",
                        help="Inputs are aligned FASTAs (plain or gzip), one contig per file, named "
                             "after the file. Each column is a site and --window counts columns. "
                             "A/C/G/T are calls, '-' is a deletion, anything else (N, ?, IUPAC) is "
                             "ordinary missingness. Sample names must match across files.")
    parser.add_argument("--out-prefix", required=True)
    parser.add_argument("--window", type=int, metavar="BP",
                        help="Required except with --deletion-block. Report every statistic in "
                             "non-overlapping windows of this many bp (1-based, aligned to "
                             "position 1) in PREFIX.windows.tsv. Requires sorted VCFs.")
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
                        help="Instead of windows, calculate statistics for one VCF sliced to a single "
                             "known, completely linked deletion, written to PREFIX.stats.tsv. "
                             "Requires fixed carrier and N masks and at most "
                             f"{MAX_WINDOW_HAPLOTYPES} haplotypes after excluding Ns.")
    parser.add_argument("--unaligned-as-missing", action="store_true",
                        help="Treat unaligned calls and unannotated dots as ordinary missingness. "
                             "By default they are grouped with alignment gaps. "
                             "Unknown and masked calls are always ordinary missingness.")
    linkage_group = parser.add_mutually_exclusive_group()
    linkage_group.add_argument("--genetic-map", type=Path, metavar="TABLE",
                               help="Condition each site on its nearest deletion with linkage that "
                                    "decays with genetic distance, instead of assuming each window "
                                    "is one non-recombining genealogy. TABLE (plain or gzip) has "
                                    "whitespace-separated chrom, position (bp) and cumulative cM. "
                                    "Requires --ne. See docs/popgen_stats.md.")
    linkage_group.add_argument("--cm-per-mb", type=float, metavar="RATE",
                               help="As --genetic-map, with one constant recombination rate in cM/Mb.")
    parser.add_argument("--ne", type=float,
                        help="Diploid effective population size for converting genetic distance "
                             "to rho = 4 Ne r (with --genetic-map or --cm-per-mb).")
    args = parser.parse_args()
    if args.window is None and not args.deletion_block:
        parser.error("--window is required (or use --deletion-block)")
    if args.fasta:
        print('In FASTA input, "-" enters the deletion model; N, ? and IUPAC codes are ordinary '
              'missingness.', file=sys.stderr)
    elif args.unaligned_as_missing:
        print("Only annotated alignment gaps enter the deletion model. Unaligned calls and "
              "unannotated dots are ordinary missingness.", file=sys.stderr)
    else:
        print("WARNING: alignment gaps, unaligned calls, and unannotated dots enter the deletion model. "
              "Legacy VCFs have unannotated dots for all missing-call causes. "
              "Use --unaligned-as-missing to treat unaligned calls and unannotated dots as ordinary missingness.",
              file=sys.stderr)
    if args.deletion_block:
        print("The deletion-block null assumes a single-origin neutral deletion, "
              "constant population size, and no recombination within the block.", file=sys.stderr)
    try:
        paths = {suffix: Path(args.out_prefix + suffix) for suffix in
                 (".windows.tsv", ".stats.tsv", ".sfs.tsv", ".sfs_info.tsv", ".sfs.png")}
        main_output = ".stats.tsv" if args.deletion_block else ".windows.tsv"
        outputs = [paths[s] for s in (main_output, ".sfs.tsv", ".sfs_info.tsv", ".sfs.png")]
        for path in outputs:
            if path.exists() or path.is_symlink():
                raise ValueError(f"output already exists: {path}")
        genetic_map = None
        if args.genetic_map is not None or args.cm_per_mb is not None:
            genetic_map = GeneticMap(args.genetic_map, args.cm_per_mb)
        summary, spectrum, rows = summarize_files(args.inputs, args.ancestral, jobs=args.jobs,
                                                  deletion_block=args.deletion_block,
                                                  window=args.window,
                                                  unaligned_as_missing=args.unaligned_as_missing,
                                                  fasta=args.fasta, genetic_map=genetic_map,
                                                  ne=args.ne)
        if not spectrum:
            raise ValueError("no sites eligible for the SFS")
        target = args.n if args.n is not None else min(n for n, _ in spectrum)
        used = sum(count for (n, _), count in spectrum.items() if n >= target)
        if target < 2 or not used:
            raise ValueError("-n must be at least 2 and no larger than the maximum eligible called count")
        folded = args.ancestral is None
        bins = project(spectrum, target, folded)
        info = dict(sfs_n=target, sfs_sites=used, sfs_sites_below_n=sum(spectrum.values()) - used,
                    sfs_folded=str(folded).lower(), unpolarized_sites=summary.pop("unpolarized_sites"),
                    input_files=summary.pop("input_files"))
        write_plot(paths[".sfs.png"], bins, target, folded)
        label = "minor_allele_count" if folded else "derived_allele_count"
        write_table(paths[".sfs.tsv"], (label, "expected_sites"),
                    [(k, f"{value:.15g}") for k, value in enumerate(bins)])
        write_table(paths[".sfs_info.tsv"], ("metric", "value"), info.items())
        if args.deletion_block:
            write_table(paths[".stats.tsv"], ("metric", "value"), summary.items())
        else:
            write_table(paths[".windows.tsv"], WINDOW_COLUMNS,
                        [[row[c] for c in WINDOW_COLUMNS] for row in rows])
    except (OSError, ValueError, ArithmeticError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
