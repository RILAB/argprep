#!/usr/bin/env python3
"""Analytic Tajima's D for a single completely linked deletion block."""

import argparse
import gzip
import math
import sys
from collections import Counter
from functools import cache
from pathlib import Path

if __package__:
    from .popgen_stats import BASES, expected, pairwise
else:
    from popgen_stats import BASES, expected, pairwise


MAX_HAPLOTYPES = 18


def variance_coefficients(called, deleted):
    """Return a, b, g, h with Var(contrast)=a*theta+b*theta²,
    E[S]=g*theta and E[S*(S-1)]=h*theta², for locus-wide theta.

    A partition state tracks carrier and surviving descendants of each lineage.
    The focal branch length F weights the genealogy by the probability of a
    single-origin deletion on the specified carrier set. For each reward X,
    integrate E[X], E[X²], E[F*X], E[F*X²] over coalescent histories. This is
    a direct recursion for the conditional branch moments underlying
    Klassmann & Ferretti (2018), DOI 10.1016/j.tpb.2017.12.002.
    """
    if called < 2 or deleted < 1 or called + deleted > MAX_HAPLOTYPES:
        raise ValueError(f"requires at least two called haplotypes, one carrier and at most {MAX_HAPLOTYPES} total")
    seg, pi = expected(called, deleted)
    weights = {k: pairwise(called, k) / pi - 1 / seg for k in range(1, called)}
    if called < 4:
        # All segregating sites have the same pairwise weight in these samples.
        weights = dict.fromkeys(weights, 0.0)

    @cache
    def moments(state):
        if len(state) == 1:
            return 0.0, ((0.0,) * 4,) * 3
        mergers = Counter()
        for i, (left_carriers, left_survivors) in enumerate(state):
            for j in range(i + 1, len(state)):
                right_carriers, right_survivors = state[j]
                joined = left_carriers + right_carriers, left_survivors + right_survivors
                rest = state[:i] + state[i + 1:j] + state[j + 1:]
                mergers[tuple(sorted((*rest, joined)))] += 1
        rate = math.comb(len(state), 2)
        mean_f = 0.0
        means = [[0.0] * 4 for _ in range(3)]
        for child, multiplicity in mergers.items():
            child_f, child_moments = moments(child)
            probability = multiplicity / rate
            mean_f += probability * child_f
            for averages, values in zip(means, child_moments):
                for j, value in enumerate(values):
                    averages[j] += probability * value

        # Exponential holding time is independent of the choice of merger.
        m1, m2, m3 = 1 / rate, 2 / rate**2, 6 / rate**3
        f = int((deleted, 0) in state)
        branch_weights = [weights[k] for _, k in state if k in weights]
        rewards = sum(branch_weights), sum(w * w for w in branch_weights), len(branch_weights)
        result = []
        for x, (ex, ex2, efx, efx2) in zip(rewards, means):
            result.append((
                ex + x * m1,
                ex2 + 2 * x * m1 * ex + x**2 * m2,
                efx + (f * ex + x * mean_f) * m1 + f * x * m2,
                efx2 + (2 * x * efx + f * ex2) * m1
                + (x**2 * mean_f + 2 * f * x * ex) * m2 + f * x**2 * m3,
            ))
        return mean_f + f * m1, tuple(result)

    initial = ((0, 1),) * called + ((1, 0),) * deleted
    focal, (contrast, squared_weights, segregating) = moments(initial)
    moments.cache_clear()
    conditional_mean = contrast[2] / focal
    # Mutations are Poisson on the surviving subtree at rate theta/2.
    a = squared_weights[2] / (2 * focal)
    b = max(0.0, contrast[3] / focal - conditional_mean**2) / 4
    g = segregating[2] / (2 * focal)
    h = segregating[3] / (4 * focal)
    if not math.isclose(g, seg, rel_tol=1e-11) or abs(conditional_mean) > 1e-11:
        raise ArithmeticError("conditional branch moments disagree with deletion SFS")
    return a, b, g, h


def read_block(path):
    """Read a sorted all-sites VCF already sliced to a single deletion block."""
    opener = gzip.open if path.suffix in {".gz", ".bgz"} else open
    samples = None
    signature = None
    spectrum = Counter()
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if line.startswith("#CHROM\t"):
                samples = fields[9:]
                continue
            if not samples or len(fields) != 9 + len(samples):
                raise ValueError("expected VCF records with sample genotypes")
            chrom, pos, _, ref, alt, _, filt, _, fmt, *genotypes = fields
            if filt not in {"PASS", "."}:
                continue
            pos = int(pos)
            alleles = [ref] + ([] if alt == "." else alt.split(","))
            if any(base not in BASES | {"N"} for base in alleles):
                raise ValueError(f"{chrom}:{pos}: expected single-nucleotide alleles")
            try:
                index = fmt.split(":").index("GT")
                calls = []
                for sample in genotypes:
                    gt = sample.split(":")[index]
                    if gt in {".", "N"}:
                        calls.append(gt)
                    elif gt.isascii() and gt.isdecimal():
                        calls.append(alleles[int(gt)])
                    else:
                        raise ValueError("expected a haploid GT")
            except (ValueError, IndexError) as exc:
                raise ValueError(f"{chrom}:{pos}: invalid haploid GT") from exc
            mask = tuple(gt if gt in {".", "N"} else "called" for gt in calls)
            if signature is None:
                signature = chrom, mask
                previous = 0
            if signature != (chrom, mask):
                raise ValueError(f"{chrom}:{pos}: expected one contig and identical carrier and N masks")
            if pos <= previous:
                raise ValueError(f"{chrom}:{pos}: expected unique, increasing positions")
            previous = pos
            counts = Counter(gt for gt in calls if gt in BASES)
            if len(counts) > 2:
                raise ValueError(f"{chrom}:{pos}: expected biallelic or invariant sites")
            spectrum[min(counts.values()) if len(counts) == 2 else 0] += 1
    if signature is None:
        raise ValueError("no passing sites in input VCF")
    _, mask = signature
    return mask.count("called"), mask.count("."), spectrum


def block_statistics(called, deleted, spectrum):
    a, b, g, h = variance_coefficients(called, deleted)
    _, pi_factor = expected(called, deleted)
    sites = sum(spectrum.values())
    segregating = sites - spectrum.get(0, 0)
    pi = math.fsum(count * pairwise(called, k) for k, count in spectrum.items()) / pi_factor
    theta = segregating / g
    # The factorial moment estimates theta squared without squaring theta_hat.
    theta_squared = segregating * (segregating - 1) / h
    variance = a * theta + b * theta_squared
    return dict(analyzed_sites=sites, called_haplotypes=called, deletion_carriers=deleted,
                segregating_sites=segregating, pi=pi / sites, theta_w=theta / sites,
                pi_minus_theta_w=(pi - theta) / sites,
                tajima_d=(pi - theta) / math.sqrt(variance) if variance > 0 else None,
                tajima_d_method="analytic_single_deletion",
                contrast_null_sd=math.sqrt(variance) / sites)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("vcf", type=Path,
                        help="All-sites haploid VCF sliced to one deletion block. Includes REF when present.")
    args = parser.parse_args()
    print('WARNING: this analysis assumes "." calls are carriers of one neutral, single-origin '
          'deletion. ARGprep also encodes other missing calls as ".". '
          'The null assumes constant population size and no recombination within the block.',
          file=sys.stderr)
    try:
        stats = block_statistics(*read_block(args.vcf))
    except (ValueError, OSError, ArithmeticError) as exc:
        parser.error(str(exc))
    print("metric\tvalue")
    for name, value in stats.items():
        print(f'{name}\t{"NA" if value is None else value}')


if __name__ == "__main__":
    main()
