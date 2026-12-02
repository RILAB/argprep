import gzip
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path

import msprime
import pytest

from scripts.popgen_stats import (AncestralStates, expected, genotype_counts, project,
                                  summarize, summarize_files)

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "popgen_stats.py"
needs_htslib = pytest.mark.skipif(not (shutil.which("tabix") and shutil.which("bgzip")),
                                  reason="tabix and bgzip are required")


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
    stats, spectrum = summarize(path, None)
    a4, a3 = 1 + 1 / 2 + 1 / 3, 1 + 1 / 2
    assert stats["analyzed_sites"] == 3
    assert stats["segregating_sites"] == 2
    assert stats["pi"] == pytest.approx((2 * 3 / 12 + 2 * 4 / 12) / 3)
    assert stats["theta_w"] == pytest.approx(2 / (2 * a4 + a3))
    assert stats["mean_called"] == pytest.approx(11 / 3)
    assert stats["tajima_d_method"] == "mean_called_approximation"
    assert stats["tajima_d"] is not None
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

    stats, _ = summarize(path, None)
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
    stats, spectrum = summarize(vcf, AncestralStates(table))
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
        summarize(vcf, AncestralStates(table))


def test_cli_writes_outputs_and_refuses_to_overwrite(tmp_path):
    vcf = tmp_path / "pol.vcf.gz"
    with gzip.open(vcf, "wt") as handle:
        handle.write(vcf_text("abc", POLARIZED_VCF))
    table = write_table(tmp_path / "states.tsv.gz", TABLE_ROWS)
    prefix = tmp_path / "out"
    command = [sys.executable, str(SCRIPT), str(vcf), "--out-prefix", str(prefix),
               "-n", "2", "--ancestral", str(table)]

    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    stats = dict(line.split("\t") for line in
                 (tmp_path / "out.stats.tsv").read_text().splitlines()[1:])
    assert (stats["sfs_n"], stats["sfs_sites"], stats["sfs_folded"]) == ("2", "4", "false")
    sfs = [line.split("\t") for line in (tmp_path / "out.sfs.tsv").read_text().splitlines()]
    assert sfs[0] == ["derived_allele_count", "expected_sites"]
    assert [float(v) for _, v in sfs[1:]] == pytest.approx([5 / 3, 4 / 3, 1])
    assert (tmp_path / "out.sfs.png").stat().st_size > 0

    rerun = subprocess.run(command, capture_output=True, text=True)
    assert rerun.returncode == 2
    assert "already exists" in rerun.stderr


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


def test_multiple_files_pool_to_single_file_result(tmp_path):
    whole = tmp_path / "all.vcf"
    whole.write_text(vcf_text("abc", POLARIZED_VCF))
    paths = split_by_contig(tmp_path, POLARIZED_VCF)
    expected_stats, expected_spectrum = summarize(whole, None)
    for jobs in (1, 2):
        stats, spectrum = summarize_files(paths, jobs=jobs)
        assert spectrum == expected_spectrum
        assert stats.pop("vcf_files") == 2
        assert stats == expected_stats


@needs_htslib
def test_parallel_ancestral_uses_tabix_index(tmp_path):
    paths = split_by_contig(tmp_path, POLARIZED_VCF)
    plain = write_table(tmp_path / "plain.tsv.gz", TABLE_ROWS)
    with pytest.raises(ValueError, match="tabix -s1 -b2 -e2 -S1"):
        summarize_files(paths, plain, jobs=2)

    table = tmp_path / "states.tsv"
    table.write_text("\t".join(["chrom", "pos", "ancestral", "derived"]) + "\n"
                     + "\n".join(r.replace(" ", "\t") for r in TABLE_ROWS) + "\n")
    subprocess.run(["bgzip", str(table)], check=True)
    subprocess.run(["tabix", "-s1", "-b2", "-e2", "-S1", f"{table}.gz"], check=True)
    whole = tmp_path / "all.vcf"
    whole.write_text(vcf_text("abc", POLARIZED_VCF))
    _, expected_spectrum = summarize(whole, AncestralStates(plain))
    for jobs in (1, 2):
        stats, spectrum = summarize_files(paths, Path(f"{table}.gz"), jobs=jobs)
        assert spectrum == expected_spectrum
        assert stats["unpolarized_sites"] == 1


def test_multiple_file_errors(tmp_path):
    paths = split_by_contig(tmp_path, POLARIZED_VCF)
    with pytest.raises(ValueError, match="more than once"):
        summarize_files([paths[0], paths[0]])
    with pytest.raises(ValueError, match="exactly one VCF"):
        summarize_files(paths, deletion_block=True)
    clash = tmp_path / "clash.vcf"
    clash.write_text(vcf_text("abc", POLARIZED_VCF[:1]))
    with pytest.raises(ValueError, match="contig chr1 appears in both"):
        summarize_files(paths + [clash], jobs=2)
    other = tmp_path / "other.vcf"
    other.write_text(vcf_text("abd", [("chr3", 1, "A", ".", "PASS", "000")]))
    with pytest.raises(ValueError, match="sample columns differ"):
        summarize_files(paths + [other])
