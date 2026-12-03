#!/usr/bin/env python3
"""Standalone (non-workflow) helper: build a reference-anchored FASTA alignment
for a single window from combined.<contig>.all_sites.vcf.

Every sample starts as N; only positions retained in the all-sites VCF are
filled in. Positions the workflow masked (absent from the VCF) stay N for every
sample, so the FASTA never shows a base the pipeline did not call.

Usage:
    python scripts/window_to_fasta.py \\
        --vcf results/sites/combined.<contig>.all_sites.vcf \\
        --reference /path/to/reference.fa \\
        --contig <contig> --start <start> --end <end> \\
        --out window.fa
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


def fetch_reference(reference: Path, contig: str, start: int, end: int) -> str:
    region = f"{contig}:{start}-{end}"
    out = subprocess.run(
        ["samtools", "faidx", str(reference), region],
        check=True, capture_output=True, text=True,
    ).stdout
    seq = "".join(line.strip() for line in out.splitlines()[1:]).upper()
    expected = end - start + 1
    if len(seq) != expected:
        sys.exit(f"reference length {len(seq)} != expected {expected}")
    return seq


def parse_vcf(vcf: Path, contig: str, start: int, end: int):
    samples: list[str] = []
    records: list[tuple[int, str, list[str], list[str]]] = []
    with open(vcf) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                continue
            parts = line.rstrip("\n").split("\t")
            if parts[0] != contig:
                continue
            pos = int(parts[1])
            if pos < start or pos > end:
                continue
            ref, alts = parts[3], parts[4].split(",")
            # FORMAT is GT, or GT:MC when a call is missing (MC gives its cause:
            # G alignment gap, U unaligned, N unknown or masked). A gap becomes
            # "-"; any other missing call stays ".".
            tags = parts[8].split(":")
            gt_index = tags.index("GT")
            mc_index = tags.index("MC") if "MC" in tags else None
            gts = []
            for field in parts[9:]:
                values = field.split(":")
                gt = values[gt_index]
                if (gt == "." and mc_index is not None and mc_index < len(values)
                        and values[mc_index] == "G"):
                    gt = "-"
                gts.append(gt)
            records.append((pos, ref, alts, gts))
    return samples, records


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", type=Path, required=True)
    ap.add_argument("--bed-dir", type=Path,
                    help="Deprecated and ignored: masked and missing positions now come from the VCF")
    ap.add_argument("--reference", type=Path, required=True)
    ap.add_argument("--contig", required=True)
    ap.add_argument("--start", type=int, required=True, help="1-based inclusive")
    ap.add_argument("--end", type=int, required=True, help="1-based inclusive")
    ap.add_argument("--bed-prefix", help="Deprecated and ignored")
    ap.add_argument("--ref-name", default="REF", help="Name used for the reference sequence header")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    ref_seq = fetch_reference(args.reference, args.contig, args.start, args.end)
    samples, records = parse_vcf(args.vcf, args.contig, args.start, args.end)
    print(f"window length: {len(ref_seq)} bp; samples: {len(samples)}; retained sites: {len(records)}", file=sys.stderr)

    if args.bed_dir is not None or args.bed_prefix is not None:
        print("note: --bed-dir/--bed-prefix are ignored; positions absent from the "
              "all-sites VCF are written as N", file=sys.stderr)

    # The all-sites VCF and mask.bed tile the contig, so a position without a
    # VCF record was masked: no sample has a trustworthy call there.
    width = len(ref_seq)
    out_seqs: dict[str, bytearray] = {s: bytearray(b"N" * width) for s in samples}

    for pos, ref, alts, gts in records:
        idx = pos - args.start
        alleles = [ref] + alts
        for s, gt in zip(samples, gts):
            if gt == "-":
                out_seqs[s][idx] = ord("-")
                continue
            if gt == ".":
                out_seqs[s][idx] = ord("N")
                continue
            try:
                ai = int(gt)
            except ValueError:
                out_seqs[s][idx] = ord("N")
                continue
            if ai < 0 or ai >= len(alleles):
                out_seqs[s][idx] = ord("N")
                continue
            allele = alleles[ai]
            # all-sites VCF emits single-base alleles (indels are masked)
            out_seqs[s][idx] = ord(allele[0].upper())

    with open(args.out, "w") as fh:
        fh.write(f">{args.ref_name} {args.contig}:{args.start}-{args.end}\n")
        s = ref_seq
        for i in range(0, len(s), 80):
            fh.write(s[i:i + 80] + "\n")
        for name in samples:
            fh.write(f">{name}\n")
            t = out_seqs[name].decode("ascii")
            for i in range(0, len(t), 80):
                fh.write(t[i:i + 80] + "\n")
    print(f"wrote {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
