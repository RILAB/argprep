import gzip
import subprocess
import sys
from pathlib import Path

import pytest

from scripts.popgen_stats import fasta_contig, read_fasta, summarize_files

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "popgen_stats.py"
SAMPLES = "abcde"
# One genotype string per site (REF A, ALT C); "." a deletion, "N" missing.
SITES = ["0011N", "0000N", "01N11", "00001", "..0NN", "..110", "00000",
         "..010", "10110", "0.0N0"]
BASE = {"0": "A", "1": "C", ".": "-", "N": "N"}


def write_vcf(path, sites=SITES, chrom="chr1"):
    lines = ["##fileformat=VCFv4.2",
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(SAMPLES)]
    for pos, gts in enumerate(sites, start=1):
        alt = "C" if "1" in gts else "."
        lines.append(f"{chrom}\t{pos}\t.\tA\t{alt}\t.\tPASS\t.\tGT\t" + "\t".join(gts))
    path.write_text("\n".join(lines) + "\n")
    return path


def write_fasta(path, sites=SITES, opener=open):
    with opener(path, "wt") as handle:
        for index, name in enumerate(SAMPLES):
            sequence = "".join(BASE[gts[index]] for gts in sites)
            # Wrap lines and add a description to exercise the parser.
            handle.write(f">{name} sample {index}\n{sequence[:4]}\n{sequence[4:]}\n")
    return path


@pytest.mark.parametrize("window", [3, 4, 100])
def test_fasta_matches_equivalent_vcf(tmp_path, window):
    vcf = write_vcf(tmp_path / "chr1.vcf")
    fasta = write_fasta(tmp_path / "chr1.fa")
    from_vcf = summarize_files([vcf], window=window)
    from_fasta = summarize_files([fasta], window=window, fasta=True)
    assert from_fasta == from_vcf
    methods = {row["tajima_d_method"] for row in from_fasta[2]}
    assert methods & {"analytic_deletion_window", "ferretti_2012", "classical"}


def test_fasta_deletion_block_matches_vcf(tmp_path):
    sites = ["..011", "..001", "..000", "..111"]
    vcf = write_vcf(tmp_path / "chr1.vcf", sites)
    fasta = write_fasta(tmp_path / "chr1.fa", sites)
    assert (summarize_files([fasta], deletion_block=True, fasta=True)
            == summarize_files([vcf], deletion_block=True))


def test_fasta_characters_and_gzip(tmp_path):
    path = tmp_path / "region.fasta.gz"
    with gzip.open(path, "wt") as handle:
        handle.write(">s1\nacgT-\n>s2\nRYN?a\n>s3\nACGTA\n")
    records = list(read_fasta(path))
    assert [key for key, *_ in records] == [("region", i) for i in range(1, 6)]
    counts, deleted, unknown, mask = records[4][1:]
    assert (dict(counts), deleted, unknown, mask) == ({"A": 2}, 1, 0, ".cc")
    # Lowercase bases are calls; IUPAC codes and ? are ordinary missingness.
    assert [r[4] for r in records[:4]] == ["cNc", "cNc", "cNc", "cNc"]


@pytest.mark.parametrize("name,contig", [
    ("chr1.fa", "chr1"), ("chr1.fa.gz", "chr1"), ("w.1-500.fasta", "w.1-500"),
    ("aln.FNA.bgz", "aln"), ("plain", "plain"),
])
def test_fasta_contig_names(name, contig):
    assert fasta_contig(Path(name)) == contig


@pytest.mark.parametrize("text,message", [
    (">a\nACGT\n>b\nACG\n", "same length"),
    (">a\nACGT\n>a\nACGT\n", "unique"),
    ("ACGT\n>a\nACGT\n", "before the first FASTA header"),
])
def test_fasta_format_errors(tmp_path, text, message):
    path = tmp_path / "bad.fa"
    path.write_text(text)
    with pytest.raises(ValueError, match=message):
        summarize_files([path], window=10, fasta=True)


def test_fasta_option_errors(tmp_path):
    first = write_fasta(tmp_path / "chr1.fa")
    other = tmp_path / "chr2.fa"
    other.write_text(">a\nAC\n>b\nAC\n>c\nAC\n>d\nAC\n>x\nAC\n")
    with pytest.raises(ValueError, match="sample names differ"):
        summarize_files([first, other], window=10, fasta=True)
    with pytest.raises(ValueError, match="--ancestral is not supported"):
        summarize_files([first], tmp_path / "states.tsv", window=10, fasta=True)
    with pytest.raises(ValueError, match="does not apply"):
        summarize_files([first], window=10, fasta=True, unaligned_as_missing=True)


def test_parallel_fastas_match_serial(tmp_path):
    paths = [write_fasta(tmp_path / "chr1.fa"), write_fasta(tmp_path / "chr2.fa", SITES[::-1])]
    serial = summarize_files(paths, window=4, fasta=True)
    parallel = summarize_files(paths, window=4, fasta=True, jobs=2)
    assert parallel == serial
    assert [row["chrom"] for row in serial[2]] == ["chr1"] * 3 + ["chr2"] * 3


def test_cli_fasta(tmp_path):
    fasta = write_fasta(tmp_path / "chr1.fa")
    prefix = tmp_path / "out"
    result = subprocess.run([sys.executable, str(SCRIPT), str(fasta), "--fasta", "--window", "5",
                             "--out-prefix", str(prefix)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    rows = (tmp_path / "out.windows.tsv").read_text().splitlines()
    assert [row.split("\t")[:3] for row in rows[1:]] == [["chr1", "1", "5"], ["chr1", "6", "10"]]
    info = dict(line.split("\t") for line in (tmp_path / "out.sfs_info.tsv").read_text().splitlines()[1:])
    assert (info["input_files"], info["sfs_folded"]) == ("1", "true")
