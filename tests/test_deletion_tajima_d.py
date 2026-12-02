from collections import Counter

import msprime
import numpy as np
import pytest

from scripts.deletion_tajima_d import block_statistics, read_block, variance_coefficients
from scripts.popgen_stats import expected, pairwise


@pytest.mark.parametrize("called,deleted", [(3, 1), (4, 2)])
def test_analytic_moments_against_simulated_trees(called, deleted):
    a, b, g, h = variance_coefficients(called, deleted)
    seg, pi = expected(called, deleted)
    size = 100
    carriers = set(range(deleted))
    rows = []
    for ts in msprime.sim_ancestry(
        samples=called + deleted, ploidy=1, population_size=size, sequence_length=1,
        recombination_rate=0, num_replicates=12_000, random_seed=1593 + deleted,
    ):
        tree = ts.first()
        focal = total = contrast = squared = 0.0
        for node in tree.nodes():
            if node == tree.root:
                continue
            leaves = set(tree.samples(node))
            length = tree.branch_length(node) / size
            if leaves == carriers:
                focal += length
            copies = len(leaves - carriers)
            if 0 < copies < called:
                w = pairwise(called, copies) / pi - 1 / seg
                total += length
                contrast += w * length
                squared += w*w * length
        # Weight by focal branch length to condition on a rare neutral
        # deletion on the specified carrier set.
        rows.append((focal, contrast / 2, squared / 2, contrast**2 / 4,
                     total / 2, total**2 / 4))

    data = np.asarray(rows)
    focal = data[:, 0]
    values = data[:, 1:]
    estimates = np.average(values, weights=focal, axis=0)
    residuals = focal[:, None] * (values - estimates)
    errors = residuals.std(axis=0, ddof=1) / (np.sqrt(len(data)) * focal.mean())
    np.testing.assert_array_less(np.abs(estimates - [0, a, b, g, h]), 5 * errors + 1e-12)


def test_block_statistics_keeps_ref(tmp_path):
    path = tmp_path / "block.vcf"
    path.write_text(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\tREF\n"
        "chr1\t1\t.\tA\tC\t.\tPASS\t.\tGT\t.\t1\t1\t0\n"
        "chr1\t2\t.\tA\t.\t.\tPASS\t.\tGT\t.\t0\t0\t0\n"
    )
    called, deleted, spectrum = read_block(path)
    assert (called, deleted, spectrum) == (3, 1, Counter({0: 1, 1: 1}))
    # At three surviving haplotypes, every polymorphism has the same
    # pairwise weight. The corrected contrast is identically zero.
    assert block_statistics(called, deleted, spectrum)["tajima_d"] is None

    path.write_text(path.read_text() + "chr1\t3\t.\tA\t.\t.\tPASS\t.\tGT\t0\t.\t0\t0\n")
    with pytest.raises(ValueError, match="identical carrier and N masks"):
        read_block(path)


def test_d_is_finite_for_informative_block():
    stats = block_statistics(4, 2, Counter({0: 50, 1: 3, 2: 2}))
    assert np.isfinite(stats["tajima_d"])
