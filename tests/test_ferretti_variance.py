import math

import msprime
import numpy as np
import pytest

from scripts import ferretti_variance as fv


@pytest.mark.parametrize("n", range(4, 16))
def test_complete_data_reduces_to_tajima_constants(n):
    a1 = fv.harmonic(n)
    a2 = math.fsum(1 / i**2 for i in range(1, n))
    b1 = (n + 1) / (3 * (n - 1))
    b2 = 2 * (n * n + n + 3) / (9 * n * (n - 1))
    c1 = b1 - 1 / a1
    c2 = b2 - (n + 2) / (a1 * n) + a2 / a1**2
    q2, _ = fv.single_site_sums(n)
    spp, sp1, s1p, s11 = fv.pair_sums(n, n, n)
    k = 1 / a1
    assert q2 - 1 / a1 == pytest.approx(c1, rel=1e-10)
    assert spp - k * (sp1 + s1p) + k * k * s11 == pytest.approx(c2, rel=1e-9)
    # sum_ij sigma_ij = a2, the theta^2 coefficient of Var(S) (Fu 1995).
    assert s11 == pytest.approx(a2, rel=1e-10)


@pytest.mark.parametrize("nx,nxy", [(6, 3), (8, 5), (7, 1)])
def test_matches_file_s1_special_case(nx, nxy):
    """Ferretti et al. (2012) File S1, eq. SI-5: n_y = n_xy."""
    shared, exclusive = fv.pair_probabilities_complete(nx)
    full = shared + exclusive
    got = fv.pair_probabilities(nx, nxy, nxy)
    for i in range(1, nx):
        for j in range(1, nxy):
            want = math.fsum(full[i, l] * math.comb(nx - nxy, l - j) * math.comb(nxy, j)
                             / math.comb(nx, l) for l in range(j, nx - nxy + j + 1) if l < nx)
            assert got[i, j] == pytest.approx(want, rel=1e-10, abs=1e-13)


def coalescent_trees(samples, replicates, seed):
    for ts in msprime.sim_ancestry(samples, ploidy=1, population_size=1,
                                   num_replicates=replicates, random_seed=seed):
        tree = ts.first()
        yield [(set(tree.samples(node)), tree.branch_length(node))
               for node in tree.nodes() if node != tree.root]


def test_pair_probabilities_against_coalescent_trees():
    x, y = {0, 1, 2, 3}, {2, 3, 4, 5, 6}
    predicted = fv.pair_probabilities(len(x), len(y), len(x & y))[1:4, 1:5]
    products = []
    for branches in coalescent_trees(7, 20_000, 11):
        lx, ly = np.zeros(5), np.zeros(6)
        for leaves, length in branches:
            lx[len(leaves & x)] += length
            ly[len(leaves & y)] += length
        # P_ij / theta^2 = E[L_i(x) L_j(y)] / 4 with mutation rate theta/2.
        products.append(np.outer(lx[1:4], ly[1:5]) / 4)
    products = np.asarray(products)
    error = products.std(axis=0, ddof=1) / math.sqrt(len(products))
    assert np.all(np.abs(products.mean(axis=0) - predicted) < 5 * error)


def test_window_variance_terms_against_coalescent_trees():
    patterns = {"cccccc": 3, "ccccNN": 2, "NNcccc": 1, "cNcNcc": 2}
    sum_a, single, pair_total, covariance_total, sampled = fv.variance_terms(patterns)
    assert not sampled
    sites = sum(patterns.values())
    k = sites / sum_a
    called = {mask: {i for i, ch in enumerate(mask) if ch == "c"} for mask in patterns}
    first, contrast, segregating = [], [], []
    for branches in coalescent_trees(6, 20_000, 5):
        a = b = g = 0.0
        for mask, count in patterns.items():
            n = len(called[mask])
            for leaves, length in branches:
                i = len(leaves & called[mask])
                if 0 < i < n:
                    w = 2 * i * (n - i) / (n * (n - 1)) - k
                    a += count * length * w
                    b += count * length * w * w
                    g += count * length
        first.append(b)
        contrast.append(a)
        segregating.append(g)
    first, contrast, segregating = map(np.asarray, (first, contrast, segregating))
    reps = len(first)
    # Var(U) = theta * E[sum l w^2]/2 + theta^2 * Var(sum l w)/4 (law of total variance).
    assert single == pytest.approx(first.mean() / 2, rel=5 * first.std() / first.mean() / math.sqrt(reps))
    var_a = contrast.var(ddof=1) / 4
    se_a = (contrast**2 / 4).std() / math.sqrt(reps)
    assert abs(pair_total - var_a) < 5 * se_a
    var_g = segregating.var(ddof=1) / 4
    se_g = ((segregating - segregating.mean())**2 / 4).std() / math.sqrt(reps)
    assert abs(covariance_total - var_g) < 5 * se_g


def test_sampled_pairs_approximate_exact_sum():
    rng = np.random.default_rng(3)
    patterns = {}
    while len(patterns) < 60:
        mask = "".join(rng.choice(["c", "N"], p=[0.8, 0.2], size=12))
        if mask.count("c") >= 2:
            patterns[mask] = int(rng.integers(1, 5))
    exact = fv.variance_terms(patterns)
    sampled = fv.variance_terms(patterns, max_exact=10, samples=200_000)
    assert sampled[4] and not exact[4]
    assert sampled[2] == pytest.approx(exact[2], rel=0.03)
    assert sampled[3] == pytest.approx(exact[3], rel=0.03)


def test_tajima_d_labels():
    assert fv.tajima_d(1.0, 0, {"cccc": 5}) == (None, "no_segregating_sites")
    d, method = fv.tajima_d(-0.5, 2, {"cccccc": 10})
    assert method == "classical" and d is not None
    assert fv.tajima_d(-0.5, 2, {"cccccc": 10, "ccccNN": 3})[1] == "ferretti_2012"


@pytest.mark.parametrize("n,segregating", [(4, 3), (10, 7), (25, 12)])
def test_classical_shortcut_matches_general_variance(n, segregating):
    patterns = {"c" * n: 40}
    contrast = 0.7
    d, method = fv.tajima_d(contrast, segregating, patterns)
    sum_a, single, pair_total, covariance_total, _ = fv.variance_terms(patterns)
    theta = segregating / sum_a
    theta_squared = segregating * (segregating - 1) / (sum_a**2 + covariance_total)
    assert method == "classical"
    assert d == pytest.approx(contrast / math.sqrt(theta * single + theta_squared * pair_total),
                              rel=1e-9)


@pytest.mark.parametrize("patterns", [{"ccc": 10}, {"cccN": 4, "cNcc": 3, "Nccc": 5}])
def test_three_calls_everywhere_gives_undefined_d(patterns):
    """Every SNP weight is zero, so D is 0/0 rather than a rounding artefact."""
    d, _ = fv.tajima_d(1e-16, 3, patterns)
    assert d is None
