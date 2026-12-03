"""Tajima's D for a window with deletions, conditioned on those deletions.

Model: no recombination within the window, so all sites share one genealogy;
each deletion is neutral and arose once, on the branch subtending exactly its
carriers; SNPs follow infinite sites at rate theta/2 per site per unit branch
length; and `N` calls are missing independently of the genealogy. Each distinct
set of dot carriers in a window is one deletion. The carrier sets must be nested
or disjoint, as clades of one tree are. A set that is the union of other
observed sets is ambiguous (it may be where two deletions overlap, not a third
event), so such windows are not analyzed. Deletions arise independently given the
tree, each with probability proportional to its branch length F_k, so
conditioning on all of them weights each genealogy by prod_k F_k:
E_del[Y] = E[prod F Y]/E[prod F]. This conditions every site in the window,
including sites outside every deletion.

Sites fall into types t by their set of called haplotypes (n_t of them). Let
p_t(i) = 2i(n_t - i)/(n_t(n_t - 1)). Per unit theta, a type-t site's expected
segregating indicator is g_t = E_del[G_t]/2 and its expected pairwise
difference is q_t = E_del[P_t]/2, where G_t and P_t sum branch lengths weighted
by 1 and by p_t(i) over branches with 0 < i < n_t called descendants. With
G = sum_x g_x, Q = sum_x q_x and L sites, the estimators are theta_W = S/G and
pi = Pi/Q (Pi is the summed pairwise difference), and the contrast is
U = L*(pi - theta_W) = sum over SNPs of w_x(i), with w_x(i) = L*(p_x(i)/Q - 1/G).
By the law of total variance,

    Var(U) = theta * (1/2) sum_x E_del[sum_e l_e w_x(i_e)^2]
             + theta^2 * (1/4) Var_del(sum_x sum_e l_e w_x(i_e)),

and E_del[S(S-1)] = theta^2 * (1/4) E_del[(sum_x G_x)^2], which gives the
moment estimate of theta^2. Sums over x include x = y, as in Ferretti et al.
(2012); with no deletions this is their exact variance.

The moments come from an exact recursion over coalescent states. Samples with
the same deletion memberships and the same called site types form a cell, and
each lineage records its count in every cell. A history in which a lineage holds
some but not all carriers of a deletion together with non-carriers has F_k = 0
and is pruned. States are enumerated level by level (by number of lineages);
moments are then accumulated from the root back to the leaves with sparse
transition matrices, keeping only two levels of moments in memory.
"""

import math
from functools import lru_cache
from itertools import combinations

import numpy as np
from scipy import sparse

MAX_WINDOW_HAPLOTYPES = 40
MAX_WINDOW_DELETIONS = 4
MAX_SITE_TYPES = 8
# Abandon a window whose recursion would visit more coalescent states, or whose
# transition matrices and moment arrays are estimated to need more memory, than this.
MAX_STATES = 3_000_000
MAX_BYTES = 2 * 1024**3
SEG, PAIR, PAIR2 = range(3)  # per-type first-moment rewards: indicator, p, p^2


class TooComplex(Exception):
    """The recursion for this window would exceed its state or memory budget."""


def _subsets(mask):
    """All submasks of a bitmask, including 0 and the mask itself."""
    sub = mask
    while True:
        yield sub
        if not sub:
            return
        sub = (sub - 1) & mask


@lru_cache(maxsize=256)
def conditioned_moments(cells, deletions, types, max_states=MAX_STATES, max_bytes=MAX_BYTES):
    """Moments of branch-length rewards conditioned on the deletions.

    `cells` gives the number of haplotypes in each cell; `deletions` and `types`
    are tuples of cell-index tuples (carriers of each deletion; haplotypes
    called at each site type). Returns (mean, second): `mean[3t + r]` is
    E_del[R] for reward r in (SEG, PAIR, PAIR2) at type t, and
    `second[2a + r, 2b + s]` is E_del[R_a,r R_b,s] for r, s in (SEG, PAIR).
    Returns None if the recursion would visit more than `max_states` states or
    is estimated to need more than `max_bytes`.
    """
    try:
        return _conditioned_moments(cells, deletions, types, max_states, max_bytes)
    except TooComplex:
        return None


def _conditioned_moments(cells, deletions, types, max_states, max_bytes=MAX_BYTES):
    total = sum(cells)
    n_types, n_del = len(types), len(deletions)
    called = [sum(cells[c] for c in t) for t in types]
    dims = 3 * n_types
    second_index = [3 * t + r for t in range(n_types) for r in (SEG, PAIR)]
    carriers = [sum(cells[c] for c in d) for d in deletions]
    # Bytes per state for the moment arrays: about four copies of
    # (E[F_S], E[F_S X], E[F_S X X^T]) are live while a level is processed.
    state_bytes = 4 * 8 * (1 << n_del) * (1 + dims + (2 * n_types) ** 2)

    @lru_cache(maxsize=None)
    def lineage_info(vector):
        """(dead, active-deletion bitmask, reward vector) for one lineage."""
        size = sum(vector)
        active = 0
        for k, cell_ids in enumerate(deletions):
            inside = sum(vector[c] for c in cell_ids)
            if 0 < inside < carriers[k] and size > inside:
                return True, 0, None
            if inside == carriers[k] == size:
                active |= 1 << k
        reward = np.zeros(dims)
        for t, cell_ids in enumerate(types):
            i = sum(vector[c] for c in cell_ids)
            n = called[t]
            if 0 < i < n:
                p = 2 * i * (n - i) / (n * (n - 1))
                reward[3 * t:3 * t + 3] = 1, p, p * p
        return False, active, reward

    @lru_cache(maxsize=None)
    def merge(left, right):
        return tuple(a + b for a, b in zip(left, right))

    width = len(cells)
    units = [tuple(int(j == c) for j in range(width)) for c in range(width)]
    initial = tuple(sorted((units[c], m) for c, m in enumerate(cells) if m))
    levels = {total: [initial]}
    transitions = {}
    visited = 1
    transition_bytes = widest = 0
    for lineages in range(total, 1, -1):
        index = {}
        indptr, children, ways_list = [0], [], []
        for state in levels[lineages]:
            for a, (va, ma) in enumerate(state):
                for b in range(a, len(state)):
                    vb, mb = state[b]
                    ways = ma * (ma - 1) // 2 if a == b else ma * mb
                    if not ways:
                        continue
                    merged = merge(va, vb)
                    if lineage_info(merged)[0]:
                        continue
                    counts = dict(state)
                    counts[va] -= 1
                    counts[vb] -= 1
                    counts[merged] = counts.get(merged, 0) + 1
                    child = tuple(sorted((v, m) for v, m in counts.items() if m))
                    position = index.get(child)
                    if position is None:
                        position = index[child] = len(index)
                    children.append(position)
                    ways_list.append(ways)
            indptr.append(len(children))
        visited += len(index)
        transition_bytes += 12 * len(children) + 8 * len(indptr)
        widest = max(widest, len(index), len(levels[lineages]))
        if visited > max_states or transition_bytes + 2 * widest * state_bytes > max_bytes:
            raise TooComplex
        rate = lineages * (lineages - 1) / 2
        transitions[lineages] = sparse.csr_matrix(
            (np.asarray(ways_list, dtype=float) / rate, np.asarray(children, dtype=np.int64),
             np.asarray(indptr, dtype=np.int64)), shape=(len(levels[lineages]), len(index)))
        levels[lineages - 1] = list(index)

    subsets = 1 << n_del
    d2 = len(second_index)
    # Moments from each state to the root: E[F_S], E[F_S X], E[F_S X X^T] for
    # every subset S of deletions (F_S = prod_{k in S} F_k). Level 1 is the root.
    ef = np.zeros((1, subsets))
    ef[0, 0] = 1.0
    efx = np.zeros((1, subsets, dims))
    efxx = np.zeros((1, subsets, d2, d2))
    for lineages in range(2, total + 1):
        states = levels.pop(lineages)
        matrix = transitions.pop(lineages)
        n = len(states)
        bar_f = matrix @ ef
        bar_fx = (matrix @ efx.reshape(efx.shape[0], -1)).reshape(n, subsets, dims)
        bar_fxx = (matrix @ efxx.reshape(efxx.shape[0], -1)).reshape(n, subsets, d2, d2)
        x = np.zeros((n, dims))
        active = np.zeros(n, dtype=np.int64)
        for s, state in enumerate(states):
            for vector, m in state:
                _, act, reward = lineage_info(vector)
                x[s] += m * reward
                active[s] |= act
        rate = lineages * (lineages - 1) / 2
        # E[T^j] = j!/rate^j for the exponential holding time T.
        mu = [math.factorial(j) / rate**j for j in range(n_del + 3)]
        x2 = x[:, second_index]
        xx = np.einsum("si,sj->sij", x2, x2)
        ef = np.zeros((n, subsets))
        efx = np.zeros((n, subsets, dims))
        efxx = np.zeros((n, subsets, d2, d2))
        # Expand prod_{k in S}(F'_k + f_k T) (X' + x T)(X' + x T)^T, where f_k = 1
        # only while the carriers of deletion k form exactly one lineage.
        for full in range(subsets):
            for used in _subsets(full):
                applies = (active & used) == used
                if not applies.any():
                    continue
                rest = full ^ used
                u = bin(used).count("1")
                w = applies.astype(float)
                bf, bfx, bfxx = bar_f[:, rest], bar_fx[:, rest], bar_fxx[:, rest]
                cross = np.einsum("si,sj->sij", x2, bfx[:, second_index])
                ef[:, full] += w * bf * mu[u]
                efx[:, full] += w[:, None] * (bfx * mu[u] + (bf * mu[u + 1])[:, None] * x)
                efxx[:, full] += w[:, None, None] * (
                    bfxx * mu[u] + (cross + cross.transpose(0, 2, 1)) * mu[u + 1]
                    + (bf * mu[u + 2])[:, None, None] * xx)
    everything = subsets - 1
    weight = ef[0, everything]
    return efx[0, everything] / weight, efxx[0, everything] / weight


def conditioned_statistics(mean, second, type_sites, pairwise_sum, segregating, *, with_sd=False):
    """Return (pi, theta_W, D) per base from conditioned moments.

    `type_sites[t]` counts analyzed sites of type t; `pairwise_sum` is the summed
    pairwise difference over SNPs, each at its own call count. With `with_sd`,
    also return the null standard deviation of pi - theta_W.
    """
    type_sites = np.asarray(type_sites, dtype=float)
    seg, pair, pair2 = mean[SEG::3], mean[PAIR::3], mean[PAIR2::3]
    sites = type_sites.sum()
    big_g = float(type_sites @ seg) / 2
    big_q = float(type_sites @ pair) / 2
    pi, theta = pairwise_sum / big_q, segregating / big_g
    if not segregating:
        return (pi, theta, None, None) if with_sd else (pi, theta, None)
    contrast = sites * (pi - theta)
    # Coefficients of sum_x sum_e l_e w_x(i_e) on the (SEG, PAIR) rewards; their
    # mean is zero by construction of G and Q.
    c = np.ravel(np.column_stack([-type_sites / big_g, type_sites / big_q])) * sites
    terms = np.concatenate([type_sites * pair2 / big_q**2,
                            -2 * type_sites * pair / (big_q * big_g),
                            type_sites * seg / big_g**2])
    single = sites**2 / 2 * math.fsum(terms)
    pair_term = c @ second @ c / 4
    e = np.ravel(np.column_stack([type_sites, np.zeros_like(type_sites)]))
    theta_squared = segregating * (segregating - 1) / (e @ second @ e / 4)
    variance = theta * single + theta_squared * pair_term
    # When every SNP weight is zero (e.g. three called haplotypes inside a
    # deletion), the variance is zero up to cancellation error and D is 0/0.
    scale = (theta * sites**2 / 2 * math.fsum(map(abs, terms))
             + theta_squared * np.abs(c) @ np.abs(second) @ np.abs(c) / 4)
    d = contrast / math.sqrt(variance) if variance > 1e-9 * scale else None
    if with_sd:
        return pi, theta, d, math.sqrt(max(variance, 0.0)) / sites
    return pi, theta, d


def single_deletion_moments(total, deleted):
    """Conditioned moments for one deletion; site types are (inside, outside)."""
    if deleted < 1 or total - deleted < 2:
        raise ValueError("requires at least one carrier and two non-carriers")
    # Cell 0 holds the carriers, cell 1 the non-carriers.
    return conditioned_moments((deleted, total - deleted), ((0,),), ((1,), (0, 1)))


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
    mean, second = single_deletion_moments(total, deleted)
    pi, theta, d, sd = conditioned_statistics(mean, second, [sites, 0], pairwise_sum,
                                              segregating, with_sd=True)
    return dict(analyzed_sites=sites, called_haplotypes=called, deletion_carriers=deleted,
                segregating_sites=segregating, pi=pi, theta_w=theta, pi_minus_theta_w=pi - theta,
                tajima_d=d, tajima_d_method="analytic_single_deletion",
                contrast_null_sd=sd)


def window_structure(patterns):
    """Describe a window's deletions and site types, or return an NA method label.

    `patterns` counts analyzed sites by mask ("c" called, "N", "." deleted).
    Samples that are N at every site are dropped. Returns
    (cells, deletions, types, type_sites) for `conditioned_moments`.
    """
    masks = list(patterns)
    width = len(masks[0])
    keep = [k for k in range(width) if any(m[k] != "N" for m in masks)]
    if len(keep) > MAX_WINDOW_HAPLOTYPES:
        return "unavailable_too_many_haplotypes"
    deletion_sets = set()
    type_sites = {}
    for mask, count in patterns.items():
        dots = frozenset(k for k in keep if mask[k] == ".")
        if dots:
            deletion_sets.add(dots)
        site_called = frozenset(k for k in keep if mask[k] == "c")
        type_sites[site_called] = type_sites.get(site_called, 0) + count
    for first, second in combinations(deletion_sets, 2):
        if first & second and not (first <= second or second <= first):
            return "unavailable_incompatible_deletions"
    for dots in deletion_sets:
        parts = [other for other in deletion_sets if other < dots]
        if parts and frozenset().union(*parts) == dots:
            return "unavailable_ambiguous_deletions"
    if len(deletion_sets) > MAX_WINDOW_DELETIONS or len(type_sites) > MAX_SITE_TYPES:
        return "unavailable_too_complex"
    deletions = sorted(deletion_sets, key=lambda s: (len(s), sorted(s)))
    types = sorted(type_sites, key=lambda s: (len(s), sorted(s)))
    signature = {k: (tuple(k in d for d in deletions), tuple(k in t for t in types))
                 for k in keep}
    cell_keys = sorted(set(signature.values()))
    cells = tuple(sum(1 for k in keep if signature[k] == key) for key in cell_keys)
    cell_deletions = tuple(tuple(c for c, key in enumerate(cell_keys) if key[0][i])
                           for i in range(len(deletions)))
    cell_types = tuple(tuple(c for c, key in enumerate(cell_keys) if key[1][j])
                       for j in range(len(types)))
    return cells, cell_deletions, cell_types, [type_sites[t] for t in types]


def deletion_window(patterns, pairwise_sum, segregating):
    """Deletion-conditioned (pi, theta_W, D, method) for a window with dots.

    pi and theta_W are None when the model does not apply.
    """
    structure = window_structure(patterns)
    if isinstance(structure, str):
        return None, None, None, structure
    cells, deletions, types, type_sites = structure
    moments = conditioned_moments(cells, deletions, types)
    if moments is None:
        return None, None, None, "unavailable_too_complex"
    pi, theta, d = conditioned_statistics(*moments, type_sites, pairwise_sum, segregating)
    return pi, theta, d, "analytic_deletion_window" if segregating else "no_segregating_sites"
