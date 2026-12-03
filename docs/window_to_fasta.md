# `window_to_fasta.py`

[Back to the main README](../README.md).

[window_to_fasta.py](../scripts/window_to_fasta.py) builds a reference-anchored
multi-FASTA for a single window, so you can eyeball a region as sequence rather than as
a variant table:

```bash
python scripts/window_to_fasta.py \
  --vcf results/sites/combined.<contig>.all_sites.vcf \
  --reference /path/to/reference.fa \
  --contig <contig> --start <start> --end <end> \
  --out window.fa
```

`--start`/`--end` are 1-based inclusive. Output is the reference sequence followed by one
sequence per sample. Every sample starts as `N`, and only positions retained in the
all-sites VCF are filled in, from the sample's `GT` (read by its `FORMAT` position): the
called allele, `-` for an alignment gap (`.:G`), and `N` for any other missing call (`.:U`,
`.:N`, or a dot without `MC`). A position the workflow masked has no VCF record, so it is
`N` for every sample; the FASTA never shows a base the pipeline did not call. `--bed-dir`
and `--bed-prefix` are still accepted for older command lines but are ignored.

It requires `all_sites.vcf` rather than the variant-only VCF: only the all-sites file
records invariant positions that were positively called as matching the reference. In
the variant-only VCF, "called, matches reference" and "masked" look the same.

**Indels are only partly represented.** Every output sequence is exactly the window
length, because the whole pipeline works in reference coordinates:

- An **insertion** in a sample consumes no reference position, so the inserted bases are
  dropped and leave no trace in the FASTA.
- A **deletion** in a sample appears as `-` only at sites retained in `all_sites.vcf`.
  With `max_missing_count: 0`, every site where any sample has a gap is masked, so no
  `-` appears; deleted positions at masked sites are `N`.

An `N` can therefore mean the workflow masked the position, the sample never aligned
there, the base was `N`/ambiguous in the MAF or fell below `quality_min`, or the sample
carries a deletion at a masked site. Recovering every deletion means going back to the MAF (see [`maf_to_fasta.py`](maf_to_fasta.md)). Treat the
output as a reference-anchored substitution view, not as a true alignment.

The window is held in memory once per sample, so this is intended for kilobase-scale
windows, not whole chromosomes.
