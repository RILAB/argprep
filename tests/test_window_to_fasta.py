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


@pytest.mark.skipif(not shutil.which("samtools"), reason="samtools is required")
def test_gaps_survive_missing_bed(tmp_path):
    reference = tmp_path / "ref.fa"
    reference.write_text(">chr1\nACGTA\n")
    subprocess.run(["samtools", "faidx", str(reference)], check=True)
    vcf = tmp_path / "combined.chr1.all_sites.vcf"
    vcf.write_text(HEADER +
        "chr1\t1\t.\tA\t.\t.\tPASS\t.\tGT\t0\t0\t0\n"
        "chr1\t2\t.\tC\tT\t.\tPASS\t.\tGT:MC\t1\t.:G\t.:U\n"
        "chr1\t3\t.\tG\t.\t.\tPASS\t.\tGT:MC\t0\t.:N\t0\n")
    # The missing BEDs cover every missing call, including the gap, and an
    # unretained position (4) where sample a is missing.
    beds = {"a": "chr1\t3\t4\ta\n", "b": "chr1\t1\t3\tb\n", "c": "chr1\t1\t2\tc\n"}
    for sample, text in beds.items():
        (tmp_path / f"combined.chr1.{sample}.missing.bed").write_text(text)
    out = tmp_path / "w.fa"
    subprocess.run([sys.executable, str(SCRIPT), "--vcf", str(vcf), "--bed-dir", str(tmp_path),
                    "--reference", str(reference), "--contig", "chr1", "--start", "1",
                    "--end", "5", "--out", str(out)], check=True, capture_output=True)
    lines = out.read_text().splitlines()
    assert dict(zip(lines[0::2], lines[1::2])) == {
        ">REF chr1:1-5": "ACGTA", ">a": "ATGNA", ">b": "A-NTA", ">c": "ANGTA"}
