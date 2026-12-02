"""Tajima's D for a window containing one deletion, conditioned on that deletion.

Model: no recombination within the window, a neutral deletion that arose once on
the branch subtending exactly its carriers, and infinite-sites SNPs at rate
theta/2 per site per unit branch length. Conditioning on the deletion weights
each genealogy by F, the length of the carriers' branch (E_del[Y] = E[F Y]/E[F]).
Because all sites share one tree, the deletion conditions every site in the
window: sites inside it (carriers are ".") and sites outside it (all called).

For a site of type t (inside or outside) with n_t called haplotypes, let
p_t(i) = 2i(n_t - i)/(n_t(n_t - 1)). Per unit theta, its expected segregating
indicator is g_t = E_del[G_t]/2 and its expected pairwise difference is
q_t = E_del[P_t]/2, where G_t and P_t sum branch lengths weighted by 1 and by
p_t(i) over branches with 0 < i < n_t called descendants. With
G = sum_x g_x, Q = sum_x q_x and L sites, the estimators are theta_W = S/G and
pi = Pi/Q (Pi is the summed pairwise difference), and the contrast is
U = L*(pi - theta_W) = sum over SNPs of w_x(i), with w_x(i) = L*(p_x(i)/Q - 1/G).
By the law of total variance,

    Var(U) = theta * (1/2) sum_x E_del[sum_e l_e w_x(i_e)^2]
             + theta^2 * (1/4) Var_del(sum_x sum_e l_e w_x(i_e)),

and E_del[S(S-1)] = theta^2 * (1/4) E_del[(sum_x G_x)^2], which gives the
moment estimate of theta^2. Sums over x include x = y, as in Ferretti et al.
(2012). The moments come from an exact recursion over coalescent states. Each
lineage records its numbers of carriers and non-carriers; histories in which a
lineage holds some but not all carriers together with non-carriers have F = 0
and are pruned.
"""

import math
from collections import Counter
from functools import lru_cache

import numpy as np

# The recursion takes about 40-90 s and under 2 GB at 40 haplotypes.
MAX_WINDOW_HAPLOTYPES = 40
# Reward order: inside (segregating, p, p^2), then outside (segregating, p, p^2).
SEG_IN, P_IN, PP_IN, SEG_OUT, P_OUT, PP_OUT = range(6)


@lru_cache(maxsize=16)
def window_moments(total, deleted):
    """Return (E_del[R], E_del[R R^T]) for the six branch-length rewards R.

    `total` haplotypes are called outside the deletion; `deleted` of them carry it.
    """
    if deleted < 1 or total - deleted < 2:
        raise ValueError("requires at least one carrier and two non-carriers")
    n_in, n_out = total - deleted, total

    @lru_cache(maxsize=None)
    def rate_rewards(carriers, others):
        r = np.zeros(6)
        if 0 < others < n_in:
            p = 2 * others * (n_in - others) / (n_in * (n_in - 1))
            r[SEG_IN:PP_IN + 1] = 1, p, p * p
        size = carriers + others
        if 0 < size < n_out:
            p = 2 * size * (n_out - size) / (n_out * (n_out - 1))
            r[SEG_OUT:PP_OUT + 1] = 1, p, p * p
        return r

    zero = (0.0, np.zeros(6), np.zeros(6), np.zeros((6, 6)), np.zeros((6, 6)))

    @lru_cache(maxsize=None)
    def moments(state):
        """(E[F], E[X], E[F X], E[X X^T], E[F X X^T]) from this state to the root.

        `state` is a sorted tuple of ((carriers, others), multiplicity).
        """
        lineages = sum(m for _, m in state)
        if lineages == 1:
            return zero
        if any(0 < a < deleted and b > 0 for (a, b), _ in state):
            return zero  # the carriers can no longer form a clade, so F = 0
        rate = lineages * (lineages - 1) / 2
        ef = 0.0
        ex, efx = np.zeros(6), np.zeros(6)
        exx, efxx = np.zeros((6, 6)), np.zeros((6, 6))
        multiplicity = dict(state)
        types = list(multiplicity)
        for position, left in enumerate(types):
            for right in types[position:]:
                if left == right:
                    ways = multiplicity[left] * (multiplicity[left] - 1) / 2
                else:
                    ways = multiplicity[left] * multiplicity[right]
                if not ways:
                    continue
                child = Counter(multiplicity)
                child[left] -= 1
                child[right] -= 1
                child[left[0] + right[0], left[1] + right[1]] += 1
                c_ef, c_ex, c_efx, c_exx, c_efxx = moments(
                    tuple(sorted((k, v) for k, v in child.items() if v)))
                weight = ways / rate
                ef += weight * c_ef
                ex += weight * c_ex
                efx += weight * c_efx
                exx += weight * c_exx
                efxx += weight * c_efxx
        # The exponential holding time T is independent of which pair merges:
        # E[T^j] = j!/rate^j. Expand (F' + fT)(X' + xT)(X' + xT)^T.
        m1, m2, m3 = 1 / rate, 2 / rate**2, 6 / rate**3
        f = 1.0 if (deleted, 0) in multiplicity else 0.0
        x = sum(m * rate_rewards(*t) for t, m in state)
        xx = np.outer(x, x)
        cross = np.outer(x, ex) + np.outer(ex, x)
        return (ef + f * m1,
                ex + m1 * x,
                efx + m1 * (f * ex + ef * x) + m2 * f * x,
                exx + m1 * cross + m2 * xx,
                efxx + m1 * (f * exx + np.outer(x, efx) + np.outer(efx, x))
                + m2 * (f * cross + ef * xx) + m3 * f * xx)

    initial = tuple(sorted([((1, 0), deleted), ((0, 1), total - deleted)]))
    ef, _, efx, _, efxx = moments(initial)
    moments.cache_clear()
    return efx / ef, efxx / ef


def window_statistics(total, deleted, inside, outside, pairwise_sum, segregating,
                      *, with_sd=False):
    """Return (pi, theta_W, D) per base for a window with one deletion.

    With `with_sd`, also return the null standard deviation of pi - theta_W.

    `inside` and `outside` count analyzed sites with and without the carriers' dots;
    `pairwise_sum` is the summed pairwise difference over SNPs, each at its own n.
    """
    mean, second = window_moments(total, deleted)
    g = np.array([inside * mean[SEG_IN], outside * mean[SEG_OUT]]) / 2
    q = np.array([inside * mean[P_IN], outside * mean[P_OUT]]) / 2
    sites = inside + outside
    big_g, big_q = g.sum(), q.sum()
    pi, theta = pairwise_sum / big_q, segregating / big_g
    contrast = sites * (pi - theta)
    if not segregating:
        return (pi, theta, None, None) if with_sd else (pi, theta, None)
    # Coefficients of sum_x sum_e l_e w_x(i_e) on the six rewards.
    c = sites * np.array([-inside / big_g, inside / big_q, 0, -outside / big_g, outside / big_q, 0])
    if not math.isclose(c @ mean, 0, abs_tol=1e-9 * sites):
        raise ArithmeticError("deletion-window contrast does not have mean zero")
    terms = []
    for count, pp, p, seg in [(inside, PP_IN, P_IN, SEG_IN), (outside, PP_OUT, P_OUT, SEG_OUT)]:
        terms += [count * mean[pp] / big_q**2, -2 * count * mean[p] / (big_q * big_g),
                  count * mean[seg] / big_g**2]
    single = sites**2 / 2 * math.fsum(terms)
    pair = c @ second @ c / 4
    e = np.array([inside, 0, 0, outside, 0, 0])
    theta_squared = segregating * (segregating - 1) / (e @ second @ e / 4)
    variance = theta * single + theta_squared * pair
    # When every SNP weight is zero (e.g. three called haplotypes inside the
    # deletion), the variance is zero up to cancellation error and D is 0/0.
    scale = (theta * sites**2 / 2 * math.fsum(map(abs, terms))
             + theta_squared * np.abs(c) @ np.abs(second) @ np.abs(c) / 4)
    d = contrast / math.sqrt(variance) if variance > 1e-9 * scale else None
    if with_sd:
        return pi, theta, d, math.sqrt(max(variance, 0.0)) / sites
    return pi, theta, d


def block_statistics(called, deleted, minor_counts):
    """Statistics for a VCF slice lying entirely inside one deletion.

    `minor_counts` maps minor-allele count (0 for invariant) to number of sites;
    every site has the same `called` non-carriers and `deleted` carriers.
    """
    total = called + deleted
    if called < 2 or deleted < 1 or total > MAX_WINDOW_HAPLOTYPES:
        raise ValueError("requires at least two called haplotypes, one carrier and at most "
                         f"{MAX_WINDOW_HAPLOTYPES} in total")
    sites = sum(minor_counts.values())
    segregating = sites - minor_counts.get(0, 0)
    pairwise_sum = math.fsum(count * 2 * k * (called - k) / (called * (called - 1))
                             for k, count in minor_counts.items() if k)
    pi, theta, d, sd = window_statistics(total, deleted, sites, 0, pairwise_sum, segregating,
                                         with_sd=True)
    return dict(analyzed_sites=sites, called_haplotypes=called, deletion_carriers=deleted,
                segregating_sites=segregating, pi=pi, theta_w=theta, pi_minus_theta_w=pi - theta,
                tajima_d=d, tajima_d_method="analytic_single_deletion",
                contrast_null_sd=sd)


def single_deletion_window(patterns, pairwise_sum, segregating):
    """Classify a window's sites and compute deletion-conditioned statistics.

    `patterns` counts analyzed sites by mask ("c" called, "N", "." deleted).
    Samples that are N at every site are dropped. Returns (pi, theta, D, method),
    with pi and theta None when the model does not apply.
    """
    masks = list(patterns)
    width = len(masks[0])
    dropped = {k for k in range(width) if all(m[k] == "N" for m in masks)}
    keep = [k for k in range(width) if k not in dropped]
    carrier_sets = set()
    for mask in masks:
        kept = [mask[k] for k in keep]
        if "N" in kept:
            return None, None, None, "unavailable_sv_with_missing_n"
        dots = frozenset(k for k in keep if mask[k] == ".")
        if dots:
            carrier_sets.add(dots)
    if len(carrier_sets) != 1:
        return None, None, None, "unavailable_multiple_deletions"
    (carriers,) = carrier_sets
    total, deleted = len(keep), len(carriers)
    if total > MAX_WINDOW_HAPLOTYPES:
        return None, None, None, "unavailable_too_many_haplotypes"
    inside = sum(count for mask, count in patterns.items() if "." in mask)
    outside = sum(patterns.values()) - inside
    pi, theta, d = window_statistics(total, deleted, inside, outside, pairwise_sum, segregating)
    return pi, theta, d, ("analytic_single_deletion_window" if segregating
                          else "no_segregating_sites")
