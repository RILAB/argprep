from collections import Counter

import numpy as np
import pytest

from scripts.deletion_window import MAX_WINDOW_HAPLOTYPES, block_statistics
from scripts.popgen_stats import summarize_files


def test_block_statistics_keeps_ref(tmp_path):
    path = tmp_path / "block.vcf"
    path.write_text(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\tREF\n"
        "chr1\t1\t.\tA\tC\t.\tPASS\t.\tGT\t.\t1\t1\t0\n"
        "chr1\t2\t.\tA\t.\t.\tPASS\t.\tGT\t.\t0\t0\t0\n"
    )
    stats, spectrum, rows = summarize_files([path], deletion_block=True)
    assert rows == []
    assert {k: stats[k] for k in ("called_haplotypes", "deletion_carriers",
                                  "analyzed_sites", "segregating_sites", "input_files")} == {
        "called_haplotypes": 3, "deletion_carriers": 1,
        "analyzed_sites": 2, "segregating_sites": 1, "input_files": 1}
    assert spectrum == Counter({(3, 0): 1, (3, 1): 1})
    # At three surviving haplotypes, every polymorphism has the same pairwise
    # weight, so pi equals theta_W and the contrast vanishes.
    assert stats["pi_minus_theta_w"] == pytest.approx(0, abs=1e-12)
    assert stats["tajima_d"] is None
    assert stats["tajima_d_method"] == "analytic_single_deletion"

    path.write_text(path.read_text() + "chr1\t3\t.\tA\t.\t.\tPASS\t.\tGT\t0\t.\t0\t0\n")
    with pytest.raises(ValueError, match="identical carrier and N masks"):
        summarize_files([path], deletion_block=True)


# Values from the earlier, independently derived 18-haplotype block code
# (Ramos-Onsins et al. 2026 variance coefficients), kept as regression targets.
@pytest.mark.parametrize("called,deleted,spectrum,pi,theta,d,sd", [
    (4, 2, {0: 50, 1: 3, 2: 2}, 0.06342494714587738, 0.06114961271911945,
     0.34477632546571507, 0.006599450886555108),
    (6, 3, {0: 80, 1: 4, 2: 1, 3: 2}, 0.04383890844618858, 0.04408395068670312,
     -0.03119478736373096, 0.007855230351704236),
])
def test_block_matches_previous_derivation(called, deleted, spectrum, pi, theta, d, sd):
    stats = block_statistics(called, deleted, Counter(spectrum))
    assert stats["pi"] == pytest.approx(pi, rel=1e-9)
    assert stats["theta_w"] == pytest.approx(theta, rel=1e-9)
    assert stats["tajima_d"] == pytest.approx(d, rel=1e-7)
    assert stats["contrast_null_sd"] == pytest.approx(sd, rel=1e-7)
    assert np.isfinite(stats["tajima_d"])


def test_block_size_limits():
    with pytest.raises(ValueError, match="at most"):
        block_statistics(MAX_WINDOW_HAPLOTYPES, 1, {0: 5, 1: 1})
    with pytest.raises(ValueError, match="at least two called"):
        block_statistics(1, 1, {0: 5})


def test_block_uses_missing_call_causes(tmp_path):
    """Gap and unaligned dots are carriers by default; .:N is ordinary missingness."""
    path = tmp_path / "block.vcf"
    path.write_text(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\td\te\tf\n"
        "chr1\t1\t.\tA\tC\t.\tPASS\t.\tGT:MC\t.:G\t.:U\t1\t1\t0\t.:N\n"
        "chr1\t2\t.\tA\tC\t.\tPASS\t.\tGT:MC\t.:G\t.:U\t0\t1\t0\t.:N\n"
        "chr1\t3\t.\tA\t.\t.\tPASS\t.\tGT:MC\t.:G\t.:U\t0\t0\t0\t.:N\n"
    )
    stats, spectrum, _ = summarize_files([path], deletion_block=True)
    assert (stats["called_haplotypes"], stats["deletion_carriers"]) == (3, 2)
    assert stats["tajima_d_method"] == "analytic_single_deletion"
    assert spectrum == Counter({(3, 1): 2, (3, 0): 1})

    # With unaligned calls as missingness, only the gap is a deletion.
    stats, _, _ = summarize_files([path], deletion_block=True, unaligned_as_missing=True)
    assert (stats["called_haplotypes"], stats["deletion_carriers"]) == (3, 1)
