import math

import msprime
import numpy as np
import pytest

from scripts.deletion_sfs import expected, pairwise
from scripts.deletion_window import (P_IN, SEG_IN, single_deletion_window, window_moments,
                                     window_statistics)
from scripts.popgen_stats import summarize_files


@pytest.mark.parametrize("total,deleted", [(4, 1), (6, 2), (9, 3), (12, 5)])
def test_inside_sites_match_deletion_sfs(total, deleted):
    """Two independent derivations of the deletion-interior expectations agree."""
    mean, _ = window_moments(total, deleted)
    seg, pair = expected(total - deleted, deleted)
    assert mean[SEG_IN] / 2 == pytest.approx(seg, rel=1e-10)
    assert mean[P_IN] / 2 == pytest.approx(pair, rel=1e-10)


def test_moments_against_deletion_conditioned_trees():
    total, carriers = 6, {0, 1}
    n_in, n_out = total - len(carriers), total
    mean, second = window_moments(total, len(carriers))
    focal, rewards = [], []
    for ts in msprime.sim_ancestry(total, ploidy=1, population_size=1, num_replicates=30_000,
                                   random_seed=8):
        tree = ts.first()
        f, r = 0.0, np.zeros(6)
        for node in tree.nodes():
            if node == tree.root:
                continue
            leaves = set(tree.samples(node))
            length = tree.branch_length(node)
            if leaves == carriers:
                f += length
            others = len(leaves - carriers)
            if 0 < others < n_in:
                p = 2 * others * (n_in - others) / (n_in * (n_in - 1))
                r[0:3] += length * np.array([1, p, p * p])
            if 0 < len(leaves) < n_out:
                p = 2 * len(leaves) * (n_out - len(leaves)) / (n_out * (n_out - 1))
                r[3:6] += length * np.array([1, p, p * p])
        focal.append(f)
        rewards.append(r)
    focal, rewards = np.asarray(focal), np.asarray(rewards)
    products = np.einsum("ri,rj->rij", rewards, rewards).reshape(len(focal), -1)
    for values, predicted in [(rewards, mean), (products, second.ravel())]:
        estimate = np.average(values, weights=focal, axis=0)
        residual = focal[:, None] * (values - estimate)
        error = residual.std(axis=0, ddof=1) / (math.sqrt(len(focal)) * focal.mean())
        assert np.all(np.abs(estimate - predicted) < 5 * error + 1e-12)


def test_window_classification():
    one = {"..ccc": 5, "ccccc": 7}
    assert single_deletion_window(one, 1.0, 2)[3] == "analytic_single_deletion_window"
    assert single_deletion_window(one, 0.0, 0)[3] == "no_segregating_sites"
    assert single_deletion_window({"..ccc": 5, "c..cc": 2}, 1.0, 2)[3] == "unavailable_multiple_deletions"
    assert single_deletion_window({"..ccc": 5, "cccNc": 2}, 1.0, 2)[3] == "unavailable_sv_with_missing_n"
    # A sample that is N throughout the window is simply not part of the sample.
    dropped = single_deletion_window({"..cccN": 5, "cccccN": 7}, 1.0, 2)
    assert dropped == single_deletion_window(one, 1.0, 2)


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
    assert row["tajima_d_method"] == "analytic_single_deletion_window"
    pairwise_sum = pairwise(6, 2) + pairwise(4, 2) + pairwise(6, 1)
    pi, theta, d = window_statistics(6, 2, 2, 4, pairwise_sum, 3)
    assert (row["pi"], row["theta_w"], row["tajima_d"]) == pytest.approx((pi, theta, d))
