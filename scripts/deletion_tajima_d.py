"""Analytic deletion-conditioned moments for the population-genetics CLI."""

import math
from collections import Counter
from functools import cache, lru_cache

MAX_HAPLOTYPES = 18


def pairwise(n, k):
    return 2 * k * (n - k) / (n * (n - 1))


@lru_cache(maxsize=4096)
def expected(called, deleted):
    """Expected segregating sites and pairwise diversity per unit theta."""
    if not deleted:
        return math.fsum(1 / k for k in range(1, called)), 1.0
    # Ramos-Onsins et al. (2026), eqs. 6 and 10. The deletion-count beta
    # terms cancel when the strictly disjoint and enclosing terms are added.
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
    """Read minor counts from a sorted VCF sliced to a single deletion block."""
    from .popgen_stats import read_vcf

    spectrum = Counter()
    for _, counts, deleted, _ in read_vcf(path, deletion_block=True):
        called = sum(counts.values())
        spectrum[min(counts.values()) if len(counts) == 2 else 0] += 1
    if not spectrum:
        raise ValueError("no passing sites in input VCF")
    return called, deleted, spectrum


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
