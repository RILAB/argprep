"""Tajima's D with missing data: exact variance of Ferretti, Raineri & Ramos-Onsins (2012).

Notation follows the paper (Genetics 191:1397, DOI 10.1534/genetics.112.139949).
Each analyzed site x has n_x called haplotypes. With p_n(i) = 2i(n-i)/(n(n-1))
and K = L / sum_x a_{n_x}, the per-SNP weight of the D contrast is
w_x(i) = i*Omega^D_{i,n_x} = p_{n_x}(i) - K (eq. 6), so that
U = sum over SNPs of w_x(i) = L*(pi_hat - theta_W_hat). Its variance (eq. 8) is

    Var(U) = theta * sum_x sum_i w_x(i)^2 / i
             + theta^2 * sum_{x,y} sum_{i,j} w_x(i) w_y(j) Cov(xi_i(x), xi_j(y)) / theta^2,

with Cov = P_ij(n_x, n_y, n_xy) - theta^2/(ij) (eq. 9), where n_xy is the number
of haplotypes called at both sites. P_ij is obtained by projecting Fu's (1995)
complete-sample pair probabilities P^S_kl, P^E_kl (eqs. 13-15) for the
n_x + n_y - n_xy haplotypes called at either site onto the two called subsets
(eqs. 10-12). theta and theta^2 are the Watterson and moment estimates (eqs. 5, 16).

As in eq. 16, the pair sums include x = y. With no missing data this makes D
identical to Tajima's (1989) statistic for a non-recombining locus.

The projection is computed directly rather than by transcribing eqs. 11-12:
for a nested (shared) or disjoint (exclusive) pair of carrier sets of sizes
k and l drawn uniformly over the union, count derived alleles among the
haplotypes called at x and at y.
"""

import math
from functools import lru_cache

import numpy as np

# Above this many distinct missing-data patterns in one set of sites, the pair
# sum is estimated from randomly sampled site pairs (Ferretti et al. 2012,
# Discussion) instead of enumerated exactly.
MAX_EXACT_PATTERNS = 2000
SAMPLED_PAIRS = 200_000


@lru_cache(maxsize=None)
def harmonic(n):
    """a_n = sum_{i=1}^{n-1} 1/i."""
    return math.fsum(1 / i for i in range(1, n))


def fu_beta(n, i):
    """beta_n(i) of Fu (1995), eq. 15."""
    return 2 * n / ((n - i + 1) * (n - i)) * (harmonic(n + 1) - harmonic(i)) - 2 / (n - i)


@lru_cache(maxsize=None)
def pair_probabilities_complete(n):
    """P^S_kl / theta^2 and P^E_kl / theta^2 for n complete sequences (eqs. 13-14).

    Arrays are indexed [k, l] for k, l in 0..n (rows/columns 0 and n are zero).
    """
    shared = np.zeros((n + 1, n + 1))
    exclusive = np.zeros((n + 1, n + 1))
    beta = [0.0] + [fu_beta(n, i) for i in range(1, n)] + [0.0]
    a_n = harmonic(n)
    for k in range(1, n):
        for l in range(1, n):
            if k == l:
                shared[k, l] = beta[k]
            else:
                m = min(k, l)
                shared[k, l] = (beta[m] - beta[m + 1]) / 2
            if k + l < n:
                exclusive[k, l] = 1 / (k * l) - (beta[k] - beta[k + 1] + beta[l] - beta[l + 1]) / 2
            elif k + l == n:
                exclusive[k, l] = ((a_n - harmonic(k)) / (n - k) + (a_n - harmonic(l)) / (n - l)
                                   - (beta[k] + beta[l]) / 2)
    return shared, exclusive


_LOG_FACTORIAL = np.zeros(1)


def _log_comb(n, k):
    """log C(n, k) elementwise; -inf where the coefficient is zero."""
    global _LOG_FACTORIAL
    n, k = np.broadcast_arrays(np.asarray(n), np.asarray(k))
    top = int(n.max(initial=0))
    if top >= len(_LOG_FACTORIAL):
        _LOG_FACTORIAL = np.concatenate(([0.0], np.cumsum(np.log(np.arange(1, top + 1)))))
    valid = (k >= 0) & (k <= n)
    out = np.full(n.shape, -np.inf)
    nv, kv = n[valid], k[valid]
    out[valid] = _LOG_FACTORIAL[nv] - _LOG_FACTORIAL[kv] - _LOG_FACTORIAL[nv - kv]
    return out


def _hypergeometric(population, successes, draws, observed):
    """P(observed successes) when drawing without replacement; broadcasts."""
    return np.exp(_log_comb(successes, observed)
                  + _log_comb(population - successes, draws - observed)
                  - _log_comb(population, draws))


@lru_cache(maxsize=None)
def pair_probabilities(nx, ny, nxy):
    """P_ij(n_x, n_y, n_xy) / theta^2 as an (nx+1, ny+1) array (eqs. 10-14)."""
    only_x, both, only_y = nx - nxy, nxy, ny - nxy
    total = nx + ny - nxy
    shared, exclusive = pair_probabilities_complete(total)
    u = np.arange(nx + 1)[:, None]
    v = np.arange(ny + 1)[None, :]

    def subset_counts(m):
        """J[u, v]: a random m-subset of the union has u called at x and v at y."""
        return np.exp(_log_comb(only_x, m - v) + _log_comb(both, u + v - m)
                      + _log_comb(only_y, m - u) - _log_comb(total, m))

    subsets = [subset_counts(m) for m in range(total + 1)]
    result = np.zeros((nx + 1, ny + 1))
    i_idx = np.arange(nx + 1)
    j_idx = np.arange(ny + 1)
    for k in range(1, total):
        # Same branch: identical carrier sets.
        result += shared[k, k] * subsets[k]
        # x-carriers (size k) nested inside y-carriers (size l > k): add l-k more
        # haplotypes to the y set; v of the first k are called at y.
        ls = np.arange(k + 1, total)
        if len(ls):
            extra = _hypergeometric(total - k, ny - v.T[None], (ls - k)[:, None, None],
                                    j_idx[None, None, :] - v.T[None])
            result += subsets[k] @ np.tensordot(shared[k, ls], extra, axes=1)
        # Disjoint carrier sets: y-carriers drawn from the other total-k haplotypes.
        ls = np.arange(1, total - k + 1)
        if len(ls):
            disjoint = _hypergeometric(total - k, ny - v.T[None], ls[:, None, None],
                                       j_idx[None, None, :])
            result += subsets[k] @ np.tensordot(exclusive[k, ls], disjoint, axes=1)
    for l in range(1, total):
        ks = np.arange(l + 1, total)
        if not len(ks):
            continue
        # y-carriers (size l) nested inside x-carriers (size k > l): the inner
        # set has u called at x and j called at y; the outer set adds k-l more.
        extra = _hypergeometric(total - l, nx - u[None], (ks - l)[:, None, None],
                                i_idx[None, None, :] - u[None])
        outer = np.tensordot(shared[ks, l], extra, axes=1)  # [u, i]
        result += outer.T @ subsets[l]
    return result


@lru_cache(maxsize=None)
def pair_sums(nx, ny, nxy):
    """Sums over i, j of f(i) g(j) Cov(xi_i(x), xi_j(y)) / theta^2 for f, g in {p, 1}.

    Returns (S_pp, S_p1, S_1p, S_11).
    """
    probabilities = pair_probabilities(nx, ny, nxy)
    i = np.arange(1, nx)[:, None]
    j = np.arange(1, ny)[None, :]
    cov = probabilities[1:nx, 1:ny] - 1 / (i * j)
    px = 2 * i * (nx - i) / (nx * (nx - 1))
    py = 2 * j * (ny - j) / (ny * (ny - 1))
    return (float((px * py * cov).sum()), float((px * cov).sum()),
            float((cov * py).sum()), float(cov.sum()))


@lru_cache(maxsize=None)
def single_site_sums(n):
    """(sum_i p_n(i)^2 / i, a_n); note sum_i p_n(i) / i = 1."""
    i = np.arange(1, n)
    p = 2 * i * (n - i) / (n * (n - 1))
    return float((p * p / i).sum()), harmonic(n)


def pattern_pairs(patterns, *, max_exact=MAX_EXACT_PATTERNS, samples=SAMPLED_PAIRS, seed=0):
    """Weighted counts of (n_x, n_y, n_xy) over ordered site pairs, x = y included.

    `patterns` maps a called-sample mask (a string with "c" for called) to the
    number of sites with that mask. Returns (triples, weights, sampled).
    """
    masks = list(patterns)
    width = len(masks[0])
    counts = np.array([patterns[m] for m in masks], dtype=float)
    called = np.frombuffer("".join(masks).encode("ascii"), dtype=np.uint8).reshape(
        len(masks), width) == ord("c")
    sizes = called.sum(axis=1)
    base = width + 1
    histogram = np.zeros(base**3)
    if len(masks) <= max_exact:
        called_int = called.astype(np.int32)
        # Accumulate (n_x, n_y, n_xy) pair weights block by block to bound memory.
        for start in range(0, len(masks), 512):
            rows = slice(start, start + 512)
            overlap = called_int[rows] @ called_int.T
            index = (sizes[rows, None] * base + sizes[None, :]) * base + overlap
            weight = counts[rows, None] * counts[None, :]
            histogram += np.bincount(index.ravel(), weights=weight.ravel(), minlength=base**3)
        sampled = False
    else:
        total = counts.sum()
        rng = np.random.default_rng(seed)
        first = rng.choice(len(masks), size=samples, p=counts / total)
        second = rng.choice(len(masks), size=samples, p=counts / total)
        overlap = (called[first] & called[second]).sum(axis=1)
        index = (sizes[first] * base + sizes[second]) * base + overlap
        histogram += np.bincount(index, minlength=base**3) * (total * total / samples)
        sampled = True
    nonzero = np.flatnonzero(histogram)
    triples = [(int(i // base**2), int(i // base % base), int(i % base)) for i in nonzero]
    return triples, histogram[nonzero], sampled


def variance_terms(patterns, **pair_options):
    """Return (sum_x a_{n_x}, A, B, C, sampled) for a set of sites.

    Var(U) = theta*A + theta^2*B, and E[S(S-1)] = theta^2*((sum a)^2 + C).
    `patterns` counts sites by called-sample mask; every mask needs >= 2 calls.
    """
    sites = sum(patterns.values())
    per_size = {}
    for mask, count in patterns.items():
        n = mask.count("c")
        per_size[n] = per_size.get(n, 0) + count
    sum_a = math.fsum(count * harmonic(n) for n, count in per_size.items())
    k = sites / sum_a
    single = math.fsum(count * (q2 - 2 * k + k * k * a_n)
                       for n, count in per_size.items()
                       for q2, a_n in [single_site_sums(n)])
    triples, weights, sampled = pattern_pairs(patterns, **pair_options)
    pair_total = covariance_total = 0.0
    for (nx, ny, nxy), weight in zip(triples, weights):
        spp, sp1, s1p, s11 = pair_sums(nx, ny, nxy)
        pair_total += weight * (spp - k * (sp1 + s1p) + k * k * s11)
        covariance_total += weight * s11
    return sum_a, single, pair_total, covariance_total, sampled


def tajima_d(contrast, segregating, patterns, theta=None):
    """Return (D, method) for the contrast U = L*(pi_hat - theta_W_hat).

    `patterns` counts analyzed sites by called-sample mask; all must have >= 2 calls.
    With `theta`, the variance uses that estimate of theta instead of Watterson's
    S / sum_x a_{n_x}, and scales the moment estimate of theta^2 by the same
    ratio squared (used when theta_W is corrected for linked deletions).
    """
    if not segregating or not patterns:
        return None, "no_segregating_sites" if patterns else "no_sites"
    sizes = {mask.count("c") for mask in patterns}
    # Var(U) vanishes exactly when every SNP weight p_n(i) - K is zero (for
    # example, three calls at every site); D is then 0/0.
    sites = sum(patterns.values())
    k = sites / math.fsum(count * harmonic(mask.count("c")) for mask, count in patterns.items())
    if all(abs(2 * i * (n - i) / (n * (n - 1)) - k) < 1e-12 for n in sizes for i in range(1, n)):
        method = "classical" if len(patterns) == 1 else "ferretti_2012"
        return None, method
    if len(patterns) == 1:
        # Tajima (1989) constants; identical to the general formula below.
        (n,) = sizes
        a1 = harmonic(n)
        a2 = math.fsum(1 / i**2 for i in range(1, n))
        c1 = (n + 1) / (3 * (n - 1)) - 1 / a1
        c2 = 2 * (n * n + n + 3) / (9 * n * (n - 1)) - (n + 2) / (a1 * n) + a2 / a1**2
        if theta is None:
            variance = (c1 / a1 * segregating
                        + c2 / (a1**2 + a2) * segregating * (segregating - 1))
        else:
            # Same as above with theta = S/a1 and theta^2 = S(S-1)/(a1^2 + a2), rescaled.
            scale = theta / (segregating / a1)
            variance = (c1 * theta
                        + c2 * segregating * (segregating - 1) / (a1**2 + a2) * scale**2)
        method = "classical"
    else:
        sum_a, single, pair_total, covariance_total, sampled = variance_terms(patterns)
        watterson = segregating / sum_a
        theta_squared = segregating * (segregating - 1) / (sum_a**2 + covariance_total)
        if theta is None:
            theta = watterson
        else:
            theta_squared *= (theta / watterson) ** 2
        variance = theta * single + theta_squared * pair_total
        method = "ferretti_2012_sampled_pairs" if sampled else "ferretti_2012"
    if not variance > 0:
        return None, method
    return contrast / math.sqrt(variance), method
