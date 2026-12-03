import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from scripts.window_to_fasta import parse_vcf

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "window_to_fasta.py"
HEADER = ("##fileformat=VCFv4.2\n"
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\n")


def test_parse_vcf_reads_gt_subfield_and_marks_gaps(tmp_path):
    vcf = tmp_path / "w.vcf"
    vcf.write_text(HEADER +
        "chr1\t1\t.\tA\tC\t.\tPASS\t.\tGT\t0\t1\t0\n"
        "chr1\t2\t.\tA\tC\t.\tPASS\t.\tGT:MC\t1\t.:G\t.:U\n"
        "chr1\t3\t.\tA\t.\t.\tPASS\t.\tMC:GT\t:0\tN:.\tG:.\n"
        "chr1\t4\t.\tA\t.\t.\tPASS\t.\tGT\t0\t.\t0\n"
        "chr2\t2\t.\tA\tC\t.\tPASS\t.\tGT\t0\t1\t0\n")
    samples, records = parse_vcf(vcf, "chr1", 1, 4)
    assert samples == ["a", "b", "c"]
    # Only an annotated alignment gap becomes "-"; unaligned, unknown, and
    # unannotated (legacy) dots stay missing.
    assert [gts for _, _, _, gts in records] == [
        ["0", "1", "0"], ["1", "-", "."], ["0", ".", "-"], ["0", ".", "0"]]


def _run(tmp_path, *extra):
    reference = tmp_path / "ref.fa"
    reference.write_text(">chr1\nACGTA\n")
    subprocess.run(["samtools", "faidx", str(reference)], check=True)
    vcf = tmp_path / "combined.chr1.all_sites.vcf"
    # Positions 4 and 5 are absent from the VCF, i.e. masked by the workflow.
    vcf.write_text(HEADER +
        "chr1\t1\t.\tA\t.\t.\tPASS\t.\tGT\t0\t0\t0\n"
        "chr1\t2\t.\tC\tT\t.\tPASS\t.\tGT:MC\t1\t.:G\t.:U\n"
        "chr1\t3\t.\tG\t.\t.\tPASS\t.\tGT:MC\t0\t.:N\t0\n")
    out = tmp_path / "w.fa"
    proc = subprocess.run([sys.executable, str(SCRIPT), "--vcf", str(vcf),
                           "--reference", str(reference), "--contig", "chr1", "--start", "1",
                           "--end", "5", "--out", str(out), *extra],
                          check=True, capture_output=True, text=True)
    lines = out.read_text().splitlines()
    return dict(zip(lines[0::2], lines[1::2])), proc.stderr


EXPECTED = {">REF chr1:1-5": "ACGTA", ">a": "ATGNN", ">b": "A-NNN", ">c": "ANGNN"}


@pytest.mark.skipif(not shutil.which("samtools"), reason="samtools is required")
def test_masked_positions_are_n_for_every_sample(tmp_path):
    # Gaps stay "-", other missing calls are N, and masked positions (absent
    # from the VCF) are N for every sample, never the reference base.
    seqs, _ = _run(tmp_path)
    assert seqs == EXPECTED


@pytest.mark.skipif(not shutil.which("samtools"), reason="samtools is required")
def test_bed_dir_is_accepted_and_ignored(tmp_path):
    seqs, stderr = _run(tmp_path, "--bed-dir", str(tmp_path))
    assert seqs == EXPECTED
    assert "ignored" in stderr
