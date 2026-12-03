import math

import msprime
import numpy as np
import pytest

from scripts import ferretti_variance as fv
from scripts.deletion_sfs import expected, pairwise
from scripts.deletion_window import (PAIR, SEG, conditioned_moments, conditioned_statistics,
                                     deletion_window, single_deletion_moments, window_structure)
from scripts.popgen_stats import summarize_files


@pytest.mark.parametrize("total,deleted", [(4, 1), (6, 2), (9, 3), (12, 5)])
def test_inside_sites_match_deletion_sfs(total, deleted):
    """Two independent derivations of the deletion-interior expectations agree."""
    mean, _ = single_deletion_moments(total, deleted)
    seg, pair = expected(total - deleted, deleted)
    assert mean[SEG] / 2 == pytest.approx(seg, rel=1e-10)
    assert mean[PAIR] / 2 == pytest.approx(pair, rel=1e-10)


def conditioned_tree_moments(total, deletions, types, replicates, seed):
    """Monte Carlo E_del of the rewards, weighting each tree by prod_k F_k.

    `deletions` and `types` are lists of sample sets (carriers; called samples).
    Returns (estimate, standard error) for the first and second moments, in the
    layout of `conditioned_moments`.
    """
    second_index = [3 * t + r for t in range(len(types)) for r in (SEG, PAIR)]
    weights, rewards = [], []
    for ts in msprime.sim_ancestry(total, ploidy=1, population_size=1,
                                   num_replicates=replicates, random_seed=seed):
        tree = ts.first()
        f = np.zeros(len(deletions))
        r = np.zeros(3 * len(types))
        for node in tree.nodes():
            if node == tree.root:
                continue
            leaves = set(tree.samples(node))
            length = tree.branch_length(node)
            for k, carriers in enumerate(deletions):
                if leaves == carriers:
                    f[k] += length
            for t, called in enumerate(types):
                i, n = len(leaves & called), len(called)
                if 0 < i < n:
                    p = 2 * i * (n - i) / (n * (n - 1))
                    r[3 * t:3 * t + 3] += length * np.array([1, p, p * p])
        weights.append(f.prod())
        rewards.append(r)
    weights, rewards = np.asarray(weights), np.asarray(rewards)
    pairs = rewards[:, second_index]
    products = np.einsum("ri,rj->rij", pairs, pairs).reshape(len(weights), -1)
    out = []
    for values in (rewards, products):
        estimate = np.average(values, weights=weights, axis=0)
        residual = weights[:, None] * (values - estimate)
        error = residual.std(axis=0, ddof=1) / (math.sqrt(len(weights)) * weights.mean())
        out.append((estimate, error))
    return out


def structure_for(total, deletions, types):
    """Cells and cell-index tuples for sample-set deletions and types."""
    signature = {s: (tuple(s in d for d in deletions), tuple(s in t for t in types))
                 for s in range(total)}
    keys = sorted(set(signature.values()))
    cells = tuple(sum(1 for s in range(total) if signature[s] == key) for key in keys)
    cell_del = tuple(tuple(c for c, key in enumerate(keys) if key[0][i])
                     for i in range(len(deletions)))
    cell_types = tuple(tuple(c for c, key in enumerate(keys) if key[1][j])
                       for j in range(len(types)))
    return cells, cell_del, cell_types


@pytest.mark.parametrize("name,total,deletions,types", [
    ("single", 6, [{0, 1}], [{2, 3, 4, 5}, set(range(6))]),
    ("nested", 6, [{0}, {0, 1, 2}], [{1, 2, 3, 4, 5}, {3, 4, 5}, set(range(6))]),
    ("disjoint", 6, [{0, 1}, {2, 3}], [{2, 3, 4, 5}, {0, 1, 4, 5}, set(range(6))]),
    ("deletion_and_n", 6, [{0, 1}], [{2, 3, 4}, set(range(6)), {0, 1, 2, 3, 5}]),
])
def test_moments_against_deletion_conditioned_trees(name, total, deletions, types):
    predicted = conditioned_moments(*structure_for(total, deletions, types))
    simulated = conditioned_tree_moments(total, deletions, types, 30_000, 8)
    for (estimate, error), value in zip(simulated, (predicted[0], predicted[1].ravel())):
        assert np.all(np.abs(estimate - value) < 5 * error + 1e-12), name


def test_without_deletions_matches_ferretti():
    patterns = {"cccccc": 3, "ccccNN": 2, "NNcccc": 1, "cNcNcc": 2}
    cells, deletions, types, type_sites = window_structure(patterns)
    assert deletions == ()
    mean, second = conditioned_moments(cells, deletions, types)
    pairwise_sum, segregating, sites = 2.5, 4, sum(patterns.values())
    pi, theta, d = conditioned_statistics(mean, second, type_sites, pairwise_sum, segregating)
    sum_a = fv.variance_terms(patterns)[0]
    want, method = fv.tajima_d(pairwise_sum - segregating / sum_a * sites, segregating, patterns)
    assert method == "ferretti_2012"
    assert (pi, theta, d) == pytest.approx((pairwise_sum / sites, segregating / sum_a, want),
                                           rel=1e-10)


def test_window_classification():
    one = {"..ccc": 5, "ccccc": 7}
    assert deletion_window(one, 1.0, 2)[3] == "analytic_deletion_window"
    assert deletion_window(one, 0.0, 0)[3] == "no_segregating_sites"
    assert deletion_window({"..ccc": 5, ".cccc": 2}, 1.0, 2)[3] == "analytic_deletion_window"
    assert deletion_window({"..ccc": 5, "cc.cc": 2}, 1.0, 2)[3] == "analytic_deletion_window"
    assert deletion_window({"..ccc": 5, "cccNc": 2}, 1.0, 2)[3] == "analytic_deletion_window"
    assert deletion_window({"..ccc": 5, "c..cc": 2}, 1.0, 2)[3] == \
        "unavailable_incompatible_deletions"
    # Masks A, B and A|B: the union may be where two deletions overlap.
    assert deletion_window({".cccc": 3, "c.ccc": 3, "..ccc": 2}, 1.0, 2)[3] == \
        "unavailable_ambiguous_deletions"
    # A nested mask with no separate complement mask is not ambiguous.
    assert deletion_window({".cccc": 3, "..ccc": 2}, 1.0, 2)[3] == "analytic_deletion_window"
    many = {"." * k + "c" * (8 - k): 1 for k in range(1, 6)}
    assert deletion_window(many, 1.0, 2)[3] == "unavailable_too_complex"
    # A sample that is N throughout the window is simply not part of the sample.
    dropped = deletion_window({"..cccN": 5, "cccccN": 7}, 1.0, 2)
    assert dropped == deletion_window(one, 1.0, 2)


def test_state_and_memory_budgets_give_none():
    cells, deletions, types = structure_for(8, [{0, 1}], [{2, 3, 4, 5, 6, 7}, set(range(8))])
    assert conditioned_moments(cells, deletions, types, max_states=10) is None
    assert conditioned_moments(cells, deletions, types, max_bytes=10_000) is None
    assert conditioned_moments(cells, deletions, types) is not None


@pytest.mark.parametrize("total,deletions,types,sites", [
    (6, [{0}, {0, 1, 2}], [{1, 2, 3, 4, 5}, {3, 4, 5}, set(range(6))], [3, 5, 9]),
    (6, [{0, 1}, {2, 3}], [{2, 3, 4, 5}, {0, 1, 4, 5}, set(range(6))], [2, 1, 7]),
])
def test_contrast_has_mean_zero(total, deletions, types, sites):
    mean, _ = conditioned_moments(*structure_for(total, deletions, types))
    sites = np.asarray(sites, dtype=float)
    big_g = sites @ mean[SEG::3] / 2
    big_q = sites @ mean[PAIR::3] / 2
    # E_del[U] / theta = sum_t L_t (q_t / Q - g_t / G) * L = 0.
    assert sites @ (mean[PAIR::3] / 2 / big_q - mean[SEG::3] / 2 / big_g) == \
        pytest.approx(0, abs=1e-12)


def vcf_text(records):
    lines = ["##fileformat=VCFv4.2",
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\td\te\tf"]
    for pos, alt, gts in records:
        lines.append(f"chr1\t{pos}\t.\tA\t{alt}\t.\tPASS\t.\tGT\t" + "\t".join(gts))
    return "\n".join(lines) + "\n"


def test_window_rows_use_deletion_model(tmp_path):
    vcf = tmp_path / "w.vcf"
    vcf.write_text(vcf_text([
        (1, "C", "011000"), (2, ".", "000000"), (3, "C", "..0101"), (4, ".", "..0000"),
        (5, "C", "000001"), (6, ".", "000000"),
    ]))
    _, _, rows = summarize_files([vcf], window=10)
    (row,) = rows
    assert row["tajima_d_method"] == "analytic_deletion_window"
    pairwise_sum = pairwise(6, 2) + pairwise(4, 2) + pairwise(6, 1)
    mean, second = single_deletion_moments(6, 2)
    pi, theta, d = conditioned_statistics(mean, second, [2, 4], pairwise_sum, 3)
    assert (row["pi"], row["theta_w"], row["tajima_d"]) == pytest.approx((pi, theta, d))
