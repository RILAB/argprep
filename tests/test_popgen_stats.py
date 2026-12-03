import gzip
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path

import msprime
import pytest

from scripts.ferretti_variance import variance_terms
from scripts.popgen_stats import (WINDOW_STATS, expected, genotype_counts, project,
                                  summarize_files)

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "popgen_stats.py"
needs_htslib = pytest.mark.skipif(not (shutil.which("tabix") and shutil.which("bgzip")),
                                  reason="tabix and bgzip are required")


WHOLE = 10**9  # one window per contig


def single_window(path, ancestral=None):
    """Statistics for a one-contig VCF analyzed as a single window."""
    _, spectrum, (row,) = summarize_files([path], ancestral, window=WHOLE)
    return row, spectrum


def vcf_text(samples, records):
    """records: (chrom, pos, ref, alt, filter, genotypes)."""
    lines = ["##fileformat=VCFv4.2",
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples)]
    for chrom, pos, ref, alt, flt, gts in records:
        lines.append(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t{flt}\t.\tGT\t" + "\t".join(gts))
    return "\n".join(lines) + "\n"


def test_deletion_null():
    assert expected(3, 1) == pytest.approx((47 / 36, 47 / 54))
    assert expected(3, 0) == pytest.approx((1.5, 1))


def test_projection():
    assert project({(4, 2): 1}, 3, True) == [0, 1]
    assert project({(4, 3): 1, (2, 1): 1}, 3, False) == [0, 0, 0.75, 0.25]


@pytest.mark.parametrize("strict,deleted,unknown,mask", [
    (False, 3, 1, "c..N."),
    (True, 1, 3, "c.NNN"),
])
def test_vcf_missing_call_causes(strict, deleted, unknown, mask):
    assert genotype_counts(
        "GT:MC", "0\t.:G\t.:U\t.:N\t.", ["A"], 5, True,
        unaligned_as_missing=strict,
    ) == (Counter(A=1), deleted, unknown, mask)
    assert genotype_counts(
        "GT", "0\t.\tN", ["A"], 3, True, unaligned_as_missing=strict,
    ) == (Counter(A=1), int(not strict), 1 + int(strict), "cNN" if strict else "c.N")


@pytest.mark.parametrize("strict", [False, True])
@pytest.mark.parametrize("alleles,calls", [
    (["A", "C"], ["0", "1", ".:G", ".:U", ".:N", ".", "N", "1"]),
    (["A"], [".:G", ".:G", "0", ".:N", "0", "0", "0", "0"]),
    (["N", "A"], ["0", "1", ".:U", ".:G", "1", "1", "0", "."]),
])
def test_fast_missing_cause_path_matches_general_parser(strict, alleles, calls):
    fast = genotype_counts("GT:MC", "\t".join(calls), alleles, len(calls), True,
                           unaligned_as_missing=strict)
    general = genotype_counts("GT:MC:DP", "\t".join(f"{c}:5" if ":" in c else f"{c}::5"
                                                     for c in calls),
                              alleles, len(calls), True, unaligned_as_missing=strict)
    assert fast == general


def test_invalid_missing_cause_is_reported():
    with pytest.raises(ValueError, match="invalid missing-call cause"):
        genotype_counts("GT:MC", "0\t.:X", ["A"], 2, True)


def test_unaligned_as_missing_changes_window_model(tmp_path):
    path = tmp_path / "unaligned.vcf"
    path.write_text(vcf_text("abcde", [
        ("chr1", 1, "A", "C", "PASS", ("0", "0", "1", "1", ".:U")),
        ("chr1", 2, "A", ".", "PASS", "00000"),
    ]).replace("\tGT\t0\t0\t1\t1\t.:U", "\tGT:MC\t0\t0\t1\t1\t.:U"))
    _, default_sfs, (default,) = summarize_files([path], window=WHOLE)
    _, strict_sfs, (strict,) = summarize_files([path], window=WHOLE, unaligned_as_missing=True)
    assert default_sfs == strict_sfs
    assert default["tajima_d_method"] == "analytic_deletion_window"
    assert strict["tajima_d_method"] == "ferretti_2012"


def test_missing_data_estimates_match_hand_calculation(tmp_path):
    path = tmp_path / "missing.vcf"
    path.write_text(vcf_text("abcd", [
        ("chr1", 1, "A", "C", "PASS", "0001"),    # n=4, k=1
        ("chr1", 2, "A", ".", "PASS", "000N"),    # n=3, invariant
        ("chr1", 3, "A", "C", ".", "0011"),       # n=4, k=2
        ("chr1", 4, "A", "C", "LowQual", "0101"), # filtered out
        ("chr1", 5, "A", ".", "PASS", "0NNN"),    # one call
        ("chr1", 6, "A", "C,G", "PASS", "012N"),  # multiallelic
    ]))
    stats, spectrum = single_window(path)
    a4, a3 = 1 + 1 / 2 + 1 / 3, 1 + 1 / 2
    assert stats["analyzed_sites"] == 3
    assert stats["segregating_sites"] == 2
    assert stats["pi"] == pytest.approx((2 * 3 / 12 + 2 * 4 / 12) / 3)
    assert stats["theta_w"] == pytest.approx(2 / (2 * a4 + a3))
    assert stats["mean_called"] == pytest.approx(11 / 3)
    # Call counts vary, so D uses the exact Ferretti et al. (2012) variance.
    assert stats["tajima_d_method"] == "ferretti_2012"
    sum_a, single, pair_total, covariance_total, _ = variance_terms(
        {"cccc": 2, "cccN": 1})
    theta, segregating = 2 / sum_a, 2
    theta_squared = segregating * (segregating - 1) / (sum_a**2 + covariance_total)
    contrast = (2 * 3 / 12 + 2 * 4 / 12) - segregating * 3 / sum_a
    assert stats["tajima_d"] == pytest.approx(
        contrast / (theta * single + theta_squared * pair_total) ** 0.5)
    assert (stats["vcf_sites"], stats["low_call_sites"], stats["multiallelic_sites"],
            stats["sites_with_unknown_calls"], stats["sites_with_sv_calls"]) == (5, 1, 1, 3, 0)
    assert spectrum == Counter({(4, 1): 1, (3, 0): 1, (4, 2): 1})


def test_classical_statistics_match_tskit(tmp_path):
    ts = msprime.sim_ancestry(10, ploidy=1, sequence_length=1000, population_size=10_000,
                              random_seed=7)
    ts = msprime.sim_mutations(ts, rate=1e-6, model=msprime.BinaryMutationModel(),
                               discrete_genome=False, random_seed=7)
    assert ts.num_sites >= 10 and ts.num_mutations == ts.num_sites
    length = 1000
    genotypes = ts.genotype_matrix()
    records = [("chr1", i + 1, "A", "C", "PASS", [str(g) for g in row])
               for i, row in enumerate(genotypes)]
    records += [("chr1", pos, "A", ".", "PASS", ["0"] * 10)
                for pos in range(ts.num_sites + 1, length + 1)]
    path = tmp_path / "sim.vcf"
    path.write_text(vcf_text([f"s{i}" for i in range(10)], records))

    stats, _ = single_window(path)
    a1 = sum(1 / k for k in range(1, 10))
    assert stats["tajima_d_method"] == "classical"
    assert stats["pi"] * length == pytest.approx(ts.diversity(mode="site", span_normalise=False))
    assert stats["theta_w"] * length == pytest.approx(
        ts.segregating_sites(mode="site", span_normalise=False) / a1)
    assert stats["tajima_d"] == pytest.approx(ts.Tajimas_D(mode="site"))


POLARIZED_VCF = [
    ("chr1", 1, "A", "C", "PASS", "001"),  # derived C in 1
    ("chr1", 2, "A", ".", "PASS", "000"),  # invariant ancestral
    ("chr1", 3, "A", "C", "PASS", "011"),  # not in table
    ("chr2", 5, "A", "C", "PASS", "111"),  # fixed derived
    ("chr2", 6, "G", "T", "PASS", "011"),  # ancestral T, derived G in 1
]
TABLE_ROWS = ["chr1 1 A C", "chr1 2 A .", "chr1 10 A G", "chr2 5 A C", "chr2 6 T G"]


def write_table(path, rows):
    with gzip.open(path, "wt") as handle:
        handle.write("chrom pos ancestral derived\n" + "\n".join(rows) + "\n")
    return path


def test_ancestral_table_is_streamed_and_unfolds(tmp_path):
    vcf = tmp_path / "pol.vcf"
    vcf.write_text(vcf_text("abc", POLARIZED_VCF))
    table = write_table(tmp_path / "states.tsv.gz", TABLE_ROWS)
    stats, spectrum, _ = summarize_files([vcf], table, window=WHOLE)
    assert spectrum == Counter({(3, 1): 2, (3, 0): 1, (3, 3): 1})
    assert stats["unpolarized_sites"] == 1


@pytest.mark.parametrize("rows,records,message", [
    # Contig order differs from the VCF, so chr1 rows are never reached.
    (TABLE_ROWS[3:] + TABLE_ROWS[:3], POLARIZED_VCF, "never reached"),
    (["chr1 2 A .", "chr1 1 A C"], POLARIZED_VCF, "positions must increase"),
    (["chr1 1 A C", "chr2 5 A C", "chr1 2 A ."], POLARIZED_VCF, "not contiguous"),
    (["chr1 1 A G"], POLARIZED_VCF, "disagree with polarization"),
    (["chr1 x A G"], POLARIZED_VCF, "not an integer"),
    (TABLE_ROWS, [POLARIZED_VCF[1], POLARIZED_VCF[0]], "VCFs sorted"),
])
def test_ancestral_order_errors(tmp_path, rows, records, message):
    vcf = tmp_path / "pol.vcf"
    vcf.write_text(vcf_text("abc", records))
    table = write_table(tmp_path / "states.tsv.gz", rows)
    with pytest.raises(ValueError, match=message):
        summarize_files([vcf], table, window=WHOLE)


def test_cli_writes_outputs_and_refuses_to_overwrite(tmp_path):
    vcf = tmp_path / "pol.vcf.gz"
    with gzip.open(vcf, "wt") as handle:
        handle.write(vcf_text("abc", POLARIZED_VCF))
    table = write_table(tmp_path / "states.tsv.gz", TABLE_ROWS)
    prefix = tmp_path / "out"
    command = [sys.executable, str(SCRIPT), str(vcf), "--out-prefix", str(prefix),
               "-n", "2", "--ancestral", str(table), "--window", "2"]

    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    info = dict(line.split("\t") for line in
                (tmp_path / "out.sfs_info.tsv").read_text().splitlines()[1:])
    assert (info["sfs_n"], info["sfs_sites"], info["sfs_folded"]) == ("2", "4", "false")
    assert (info["unpolarized_sites"], info["input_files"]) == ("1", "1")
    assert not (tmp_path / "out.stats.tsv").exists()
    sfs = [line.split("\t") for line in (tmp_path / "out.sfs.tsv").read_text().splitlines()]
    assert sfs[0] == ["derived_allele_count", "expected_sites"]
    assert [float(v) for _, v in sfs[1:]] == pytest.approx([5 / 3, 4 / 3, 1])
    assert (tmp_path / "out.sfs.png").stat().st_size > 0
    windows = [line.split("\t") for line in (tmp_path / "out.windows.tsv").read_text().splitlines()]
    assert windows[0][:4] == ["chrom", "start", "end", "analyzed_sites"]
    assert [row[:3] for row in windows[1:]] == [
        ["chr1", "1", "2"], ["chr1", "3", "4"], ["chr2", "5", "6"]]

    rerun = subprocess.run(command, capture_output=True, text=True)
    assert rerun.returncode == 2
    assert "already exists" in rerun.stderr

    no_window = subprocess.run(command[:-2], capture_output=True, text=True)
    assert no_window.returncode == 2
    assert "--window is required" in no_window.stderr


@pytest.mark.parametrize("alleles,calls", [
    (["A", "C"], "0101N.0"),
    (["A"], "000N..0"),
    (["N", "A"], "0011..1"),        # N allele counts as unknown, masked as N
    (["A", "C", "G", "T"], "0123.N3"),
])
def test_fast_genotype_path_matches_general_parser(alleles, calls):
    fast = genotype_counts("GT", "\t".join(calls), alleles, len(calls), True)
    general = genotype_counts("GT:DP", "\t".join(f"{c}:5" for c in calls), alleles, len(calls), True)
    assert fast == general


@pytest.mark.parametrize("genotypes,message", [
    ("0\t2", "list index out of range"),
    ("0\t0/1", "haploid"),
    ("0\tx", "haploid"),
    ("0\t1\t0", "one genotype column per sample"),
])
def test_genotype_errors_fall_through_to_general_parser(genotypes, message):
    with pytest.raises((ValueError, IndexError), match=message):
        genotype_counts("GT", genotypes, ["A", "C"], 2)


def split_by_contig(tmp_path, records, samples="abc"):
    paths = []
    for contig in dict.fromkeys(r[0] for r in records):
        path = tmp_path / f"{contig}.vcf"
        path.write_text(vcf_text(samples, [r for r in records if r[0] == contig]))
        paths.append(path)
    return paths


def test_multiple_files_match_single_file_result(tmp_path):
    whole = tmp_path / "all.vcf"
    whole.write_text(vcf_text("abc", POLARIZED_VCF))
    paths = split_by_contig(tmp_path, POLARIZED_VCF)
    expected_summary, expected_spectrum, expected_rows = summarize_files([whole], window=2)
    assert expected_summary == {"input_files": 1, "unpolarized_sites": 0}
    for jobs in (1, 2):
        summary, spectrum, rows = summarize_files(paths, jobs=jobs, window=2)
        assert spectrum == expected_spectrum
        assert summary == {"input_files": 2, "unpolarized_sites": 0}
        assert rows == expected_rows


@needs_htslib
def test_parallel_ancestral_uses_tabix_index(tmp_path):
    paths = split_by_contig(tmp_path, POLARIZED_VCF)
    plain = write_table(tmp_path / "plain.tsv.gz", TABLE_ROWS)
    with pytest.raises(ValueError, match="tabix -s1 -b2 -e2 -S1"):
        summarize_files(paths, plain, jobs=2, window=WHOLE)

    table = tmp_path / "states.tsv"
    table.write_text("\t".join(["chrom", "pos", "ancestral", "derived"]) + "\n"
                     + "\n".join(r.replace(" ", "\t") for r in TABLE_ROWS) + "\n")
    subprocess.run(["bgzip", str(table)], check=True)
    subprocess.run(["tabix", "-s1", "-b2", "-e2", "-S1", f"{table}.gz"], check=True)
    whole = tmp_path / "all.vcf"
    whole.write_text(vcf_text("abc", POLARIZED_VCF))
    _, expected_spectrum, _ = summarize_files([whole], plain, window=WHOLE)
    for jobs in (1, 2):
        stats, spectrum, _ = summarize_files(paths, Path(f"{table}.gz"), jobs=jobs, window=WHOLE)
        assert spectrum == expected_spectrum
        assert stats["unpolarized_sites"] == 1


def test_multiple_file_errors(tmp_path):
    paths = split_by_contig(tmp_path, POLARIZED_VCF)
    with pytest.raises(ValueError, match="--window must be given"):
        summarize_files(paths)
    with pytest.raises(ValueError, match="more than once"):
        summarize_files([paths[0], paths[0]], window=WHOLE)
    with pytest.raises(ValueError, match="exactly one input file"):
        summarize_files(paths, deletion_block=True)
    with pytest.raises(ValueError, match="exactly one input file"):
        summarize_files(paths[:1], deletion_block=True, window=WHOLE)
    clash = tmp_path / "clash.vcf"
    clash.write_text(vcf_text("abc", POLARIZED_VCF[:1]))
    with pytest.raises(ValueError, match="contig chr1 appears in both"):
        summarize_files(paths + [clash], jobs=2, window=WHOLE)
    other = tmp_path / "other.vcf"
    other.write_text(vcf_text("abd", [("chr3", 1, "A", ".", "PASS", "000")]))
    with pytest.raises(ValueError, match="sample names differ"):
        summarize_files(paths + [other], window=WHOLE)


WINDOWED_VCF = [
    ("chr1", 1, "A", "C", "PASS", "0011N"),
    ("chr1", 2, "A", ".", "PASS", "0000N"),
    ("chr1", 3, "A", "C", "PASS", "01N11"),
    ("chr1", 4, "A", "C", "PASS", "00001"),
    ("chr1", 5, "A", ".", "PASS", "000NN"),
    ("chr1", 6, "A", "C", "PASS", "10110"),
    ("chr1", 7, "A", ".", "PASS", "00000"),
    ("chr2", 2, "A", "C", "PASS", "01.00"),
    ("chr2", 3, "A", ".", "PASS", "0000N"),
]


def test_window_rows_match_separate_single_windows(tmp_path):
    vcf = tmp_path / "all.vcf"
    vcf.write_text(vcf_text("abcde", WINDOWED_VCF))
    _, _, rows = summarize_files([vcf], window=3)
    assert [(r["chrom"], r["start"], r["end"]) for r in rows] == [
        ("chr1", 1, 3), ("chr1", 4, 6), ("chr1", 7, 9), ("chr2", 1, 3)]
    groups = [WINDOWED_VCF[0:3], WINDOWED_VCF[3:6], WINDOWED_VCF[6:7], WINDOWED_VCF[7:9]]
    for index, (row, records) in enumerate(zip(rows, groups)):
        part = tmp_path / f"part{index}.vcf"
        part.write_text(vcf_text("abcde", records))
        expected_stats, _ = single_window(part)
        for column in WINDOW_STATS:
            want = expected_stats[column]
            if isinstance(want, float):
                want = pytest.approx(want)
            assert row[column] == want, (index, column)
        assert row["vcf_sites"] == len(records)
    assert rows[1]["tajima_d_method"] == "ferretti_2012"
    assert rows[2]["tajima_d_method"] == "no_segregating_sites"
    # A deletion plus an N that is not uniform across the window.
    assert rows[3]["tajima_d_method"] == "analytic_deletion_window"


def test_window_requires_sorted_vcf(tmp_path):
    vcf = tmp_path / "unsorted.vcf"
    vcf.write_text(vcf_text("abcde", [WINDOWED_VCF[1], WINDOWED_VCF[0]]))
    with pytest.raises(ValueError, match="--window requires VCFs sorted"):
        summarize_files([vcf], window=3)
