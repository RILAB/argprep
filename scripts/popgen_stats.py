#!/usr/bin/env python3
"""Estimate diversity and plot the SFS from a haploid all-sites VCF."""

import argparse
import gzip
import math
import sys
from collections import Counter
from functools import lru_cache
from pathlib import Path

BASES = set("ACGT")
NUCLEOTIDES = BASES | {"N"}


def pairwise(n, k):
    return 2 * k * (n - k) / (n * (n - 1))


@lru_cache(maxsize=4096)
def expected(called, deleted):
    """Expected segregating sites and pairwise diversity per unit theta."""
    if not deleted:
        return math.fsum(1 / k for k in range(1, called)), 1.0
    # Ramos-Onsins et al. (2026), eqs. 6 and 10. The deletion-count
    # beta terms cancel when the strictly disjoint and enclosing terms are added.
    total = called + deleted
    tail = 1 / total
    beta_next = None
    spectrum = []
    for k in range(total - 1, 0, -1):
        tail += 1 / k
        remaining = total - k
        beta = 2 * (total * tail / (remaining + 1) - 1) / remaining
        if k < called:
            spectrum.append((k, 1 / k - deleted * (beta - beta_next) / 2))
        beta_next = beta
    return (math.fsum(value for _, value in spectrum),
            math.fsum(value * pairwise(called, k) for k, value in spectrum))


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


def read_ancestral(path):
    states = {}
    with path.open() as handle:
        if handle.readline().split() != ["chrom", "pos", "ancestral", "derived"]:
            raise ValueError(f"{path}: expected header chrom pos ancestral derived")
        for number, line in enumerate(handle, 2):
            if not line.strip():
                continue
            fields = line.split()
            if len(fields) != 4:
                raise ValueError(f"{path}:{number}: expected four fields")
            chrom, pos, ancestral, derived = fields
            key = chrom, int(pos)
            ancestral, derived = ancestral.upper(), derived.upper()
            if (key in states or key[1] < 1 or ancestral not in BASES
                    or derived not in BASES | {"."} or ancestral == derived):
                raise ValueError(f"{path}:{number}: invalid or duplicate polarization")
            states[key] = ancestral, derived
    return states


def read_vcf(path):
    opener = gzip.open if path.suffix in {".gz", ".bgz"} else open
    with opener(path, "rt") as handle:
        samples = 0
        for line in handle:
            if line.startswith("##"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if line.startswith("#CHROM\t"):
                samples = len(fields) - 9
                continue
            if samples < 1 or len(fields) != 9 + samples:
                raise ValueError(f"{path}: expected VCF records with sample genotypes")
            if fields[6] not in {"PASS", "."}:
                continue
            chrom, pos, _, ref, alt = fields[:5]
            alleles = [ref.upper()] + ([] if alt == "." else alt.upper().split(","))
            if any(base not in NUCLEOTIDES for base in alleles):
                raise ValueError(f"{chrom}:{pos}: expected single-nucleotide alleles")
            try:
                gt_index = fields[8].split(":").index("GT")
                counts = Counter()
                for sample in fields[9:]:
                    gt = sample.split(":")[gt_index]
                    if gt in {".", "N"}:
                        counts[gt] += 1
                    elif gt.isascii() and gt.isdecimal():
                        counts[alleles[int(gt)]] += 1
                    else:
                        raise ValueError("expected a haploid GT")
            except (IndexError, ValueError) as exc:
                raise ValueError(f"{chrom}:{pos}: invalid haploid GT") from exc
            deleted = counts.pop(".", 0)
            unknown = counts.pop("N", 0)
            yield (chrom, int(pos)), counts, deleted, unknown


def summarize(path, states):
    coverage = Counter()
    variants = Counter()
    spectrum = Counter()
    qc = Counter(dict(vcf_sites=0, sites_with_sv_calls=0, sites_with_unknown_calls=0,
                      low_call_sites=0, multiallelic_sites=0, unpolarized_sites=0))
    for key, counts, deleted, unknown in read_vcf(path):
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
        elif key in states:
            ancestral, derived = states[key]
            if counts.keys() - {ancestral, derived}:
                raise ValueError(f"{key[0]}:{key[1]}: observed alleles disagree with polarization")
            spectrum[called, counts[derived]] += 1
        else:
            qc["unpolarized_sites"] += 1

    sites = sum(coverage.values())
    if not sites:
        raise ValueError("no invariant or biallelic sites with at least two calls")
    segregating = sum(variants.values())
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
    stats = dict(analyzed_sites=sites, segregating_sites=segregating, pi=pi, theta_w=theta,
                 pi_minus_theta_w=pi - theta, tajima_d=d, tajima_d_method=method,
                 mean_called=mean_called, **qc)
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
    parser.add_argument("vcf", type=Path, help="Plain or gzip all-sites VCF. Includes all samples, including REF.")
    parser.add_argument("--out-prefix", required=True)
    parser.add_argument("-n", type=int, help="SFS projection size (default: minimum eligible call count)")
    parser.add_argument("--ancestral", type=Path,
                        help="Unfold with a table headed chrom pos ancestral derived (1-based POS). "
                             "Unlisted sites are excluded from the unfolded SFS.")
    args = parser.parse_args()
    print('WARNING: this analysis assumes every GT "." is structural absence and applies a deletion model. '
          'ARGprep also encodes unknown bases, absent alignments, and quality masks as ".". '
          'An explicit "N" call is ordinary missingness.', file=sys.stderr)
    try:
        stats_path, sfs_path, plot_path = [Path(args.out_prefix + suffix)
                                          for suffix in (".stats.tsv", ".sfs.tsv", ".sfs.png")]
        for path in (stats_path, sfs_path, plot_path):
            if path.exists() or path.is_symlink():
                raise ValueError(f"output already exists: {path}")
        states = read_ancestral(args.ancestral) if args.ancestral else None
        stats, spectrum = summarize(args.vcf, states)
        if not spectrum:
            raise ValueError("no sites eligible for the SFS")
        target = args.n if args.n is not None else min(n for n, _ in spectrum)
        used = sum(count for (n, _), count in spectrum.items() if n >= target)
        if target < 2 or not used:
            raise ValueError("-n must be at least 2 and no larger than the maximum eligible called count")
        folded = states is None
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
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
