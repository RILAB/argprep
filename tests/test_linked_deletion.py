import gzip
import itertools
import math
import subprocess
import sys
from pathlib import Path

import pytest

from scripts.deletion_sfs import expected
from scripts.deletion_window import PAIR, SEG, conditioned_moments
from scripts.ferretti_variance import tajima_d as ferretti_tajima_d
from scripts.linked_deletion import (DecayTable, GeneticMap, LinkageModel, harmonic,
                                     linked_expected)
from scripts.popgen_stats import summarize_files

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "popgen_stats.py"
WHOLE = 10**9


def vcf_text(samples, records):
    lines = ["##fileformat=VCFv4.2",
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples)]
    for chrom, pos, ref, alt, gts in records:
        lines.append(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t" + "\t".join(gts))
    return "\n".join(lines) + "\n"


# One deletion with carriers {a, b} at positions 3-4; everything else called.
ONE_DELETION = [
    ("chr1", 1, "A", "C", "00011"),
    ("chr1", 2, "A", "C", "01000"),
    ("chr1", 3, "A", "C", "..011"),
    ("chr1", 4, "A", ".", "..000"),
    ("chr1", 5, "A", "C", "11000"),
]


@pytest.mark.parametrize("total, carriers", [(4, 1), (5, 2), (6, 3), (7, 2), (8, 5)])
def test_linked_expected_matches_recursion(total, carriers):
    for cc, co in itertools.product(range(carriers + 1), range(total - carriers + 1)):
        if cc + co < 2:
            continue
        cells = (cc, carriers - cc, co, total - carriers - co)
        ids = [i for i, c in enumerate(cells) if c]
        index = {old: new for new, old in enumerate(ids)}
        deletion = tuple(index[i] for i in (0, 1) if cells[i])
        called = tuple(index[i] for i in (0, 2) if cells[i])
        mean, _ = conditioned_moments(tuple(cells[i] for i in ids), (deletion,), (called,))
        assert linked_expected(total, carriers, cc, co) == pytest.approx(
            (mean[SEG] / 2, mean[PAIR] / 2), abs=1e-12)


def write_decay(path, rows):
    with gzip.open(path, "wt") as handle:
        handle.write("# test\nhaplotypes\tcarriers\trho\tf_seg\tf_pair\n")
        for row in rows:
            handle.write("\t".join(map(str, row)) + "\n")


def test_decay_table_interpolates_and_vanishes_beyond_range(tmp_path):
    path = tmp_path / "decay.tsv.gz"
    write_decay(path, [(3, d, rho, f, f * f) for d in (1, 2)
                       for rho, f in ((0, 1.0), (0.1, 0.8), (10, 0.2), (100, 0.0))])
    table = DecayTable(path)
    assert table.haplotypes() == [3]
    assert table(3, 1, 0) == (1.0, 1.0)
    assert table(3, 1, 0.05) == pytest.approx((0.9, 0.82))  # linear below the first rho
    assert table(3, 2, 1.0) == pytest.approx((0.5, 0.34))  # halfway in log(rho)
    assert table(3, 2, 100) == (0.0, 0.0)
    with pytest.raises(ValueError, match="no linkage-decay table for 4"):
        table(4, 1, 1.0)


def test_genetic_map_interpolates_and_extrapolates(tmp_path):
    path = tmp_path / "map.txt"
    path.write_text("chrom pos cM\nchr1 100 1.0\nchr1 200 2.0\nchr1 300 4.0\n")
    gmap = GeneticMap(path)
    assert gmap.cm("chr1", 150) == pytest.approx(1.5)
    assert gmap.cm("chr1", 250) == pytest.approx(3.0)
    # Outside the map, the contig's average rate (3 cM over 200 bp).
    assert gmap.cm("chr1", 0) == pytest.approx(1.0 - 1.5)
    assert gmap.cm("chr1", 400) == pytest.approx(5.5)
    with pytest.raises(ValueError, match="not in the genetic map"):
        gmap.check("chr2")
    assert GeneticMap(cm_per_mb=2.0).cm("any", 500_000) == pytest.approx(1.0)


@pytest.mark.parametrize("text, message", [
    ("chr1 100 1.0\n", "at least two map points"),
    ("chr1 100 2.0\nchr1 200 1.0\n", "must not decrease"),
    ("chr1 200 1.0\nchr1 100 2.0\n", "must increase"),
])
def test_genetic_map_errors(tmp_path, text, message):
    path = tmp_path / "map.txt"
    path.write_text(text)
    with pytest.raises(ValueError, match=message):
        GeneticMap(path)


def test_linkage_model_without_neighbours_is_unconditioned():
    model = LinkageModel(GeneticMap(cm_per_mb=1.0), ne=1000, haplotypes=5)
    assert model.site(0.0, "ccccN", None, None) == (harmonic(4), 1.0)


def test_no_deletions_matches_ferretti(tmp_path):
    path = tmp_path / "plain.vcf"
    path.write_text(vcf_text("abcde", [r[:4] + (r[4].replace(".", "N"),) for r in ONE_DELETION]))
    _, _, (plain,) = summarize_files([path], window=WHOLE)
    _, _, (linked,) = summarize_files([path], window=WHOLE, genetic_map=GeneticMap(cm_per_mb=0),
                                      ne=1)
    for column in ("pi", "theta_w", "tajima_d"):
        assert linked[column] == pytest.approx(plain[column])
    assert plain["tajima_d_method"] == "ferretti_2012"
    assert linked["tajima_d_method"] == "linkage_ferretti_2012"


def test_full_linkage_matches_window_model(tmp_path):
    path = tmp_path / "one.vcf"
    path.write_text(vcf_text("abcde", ONE_DELETION))
    _, _, (window,) = summarize_files([path], window=WHOLE)
    _, _, (linked,) = summarize_files([path], window=WHOLE, genetic_map=GeneticMap(cm_per_mb=0),
                                      ne=1)
    assert window["tajima_d_method"] == "analytic_deletion_window"
    assert linked["pi"] == pytest.approx(window["pi"])
    assert linked["theta_w"] == pytest.approx(window["theta_w"])
    # D uses the Ferretti et al. (2012) variance with the corrected theta_W.
    patterns = {"ccccc": 3, "..ccc": 2}
    contrast = 5 * (linked["pi"] - linked["theta_w"])
    d, method = ferretti_tajima_d(contrast, 4, patterns, theta=linked["theta_w"])
    assert (linked["tajima_d"], linked["tajima_d_method"]) == (pytest.approx(d),
                                                               "linkage_" + method)


def test_free_recombination_matches_per_site_correction(tmp_path):
    path = tmp_path / "one.vcf"
    path.write_text(vcf_text("abcde", ONE_DELETION))
    _, _, (linked,) = summarize_files([path], window=WHOLE,
                                      genetic_map=GeneticMap(cm_per_mb=1e9), ne=1e6)
    seg_in, pair_in = expected(3, 2)
    big_g = 3 * harmonic(5) + 2 * seg_in
    big_q = 3 * 1.0 + 2 * pair_in
    # Positions 1 and 5: 2 of 5; position 2: 1 of 5; position 3: 1 of 3 called.
    pi_sum = 2 * (2 * 2 * 3 / 20) + 2 * 1 * 4 / 20 + 2 * 1 * 2 / 6
    assert linked["theta_w"] == pytest.approx(4 / big_g)
    assert linked["pi"] == pytest.approx(pi_sum / big_q)


def test_sites_wait_for_a_deletion_in_a_later_window(tmp_path):
    path = tmp_path / "one.vcf"
    path.write_text(vcf_text("abcde", ONE_DELETION))
    _, _, rows = summarize_files([path], window=2, genetic_map=GeneticMap(cm_per_mb=0), ne=1)
    assert [r["start"] for r in rows] == [1, 3, 5]
    # Positions 1-2 are conditioned on the deletion at 3-4, to their right.
    g, _ = linked_expected(5, 2, 2, 3)
    assert rows[0]["theta_w"] == pytest.approx(2 / (2 * g))
    assert not math.isclose(rows[0]["theta_w"], 2 / (2 * harmonic(5)))


@pytest.mark.parametrize("extra, message", [
    (["--ne", "100"], "--ne needs --genetic-map or --cm-per-mb"),
    (["--cm-per-mb", "1"], "--ne is required"),
    (["--cm-per-mb", "1", "--genetic-map", "x"], "not allowed with argument"),
])
def test_cli_linkage_option_errors(tmp_path, extra, message):
    path = tmp_path / "one.vcf"
    path.write_text(vcf_text("abcde", ONE_DELETION))
    proc = subprocess.run([sys.executable, str(SCRIPT), str(path), "--window", "10",
                           "--out-prefix", str(tmp_path / "out"), *extra],
                          capture_output=True, text=True)
    assert proc.returncode != 0
    assert message in proc.stderr
