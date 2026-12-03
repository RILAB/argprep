# Helper scripts

These are standalone utilities that are **not** part of the Snakemake workflow. No rule
invokes them, they are not run by `snakemake`, and their outputs are not part of the
pipeline's deliverables. Run them by hand against a completed run's outputs.

- [window_to_fasta.py](#window_to_fastapy) — reference-anchored window FASTA from the all-sites VCF
- [maf_to_fasta.py](#maf_to_fastapy) — gapped multiple alignment for a window, from the MAFs
- [simulate_msprime_indels.py](#simulate_msprime_indelspy) — msprime test-data simulator

Windowed diversity statistics, Tajima's D and the SFS from the all-sites VCFs, or from the
FASTAs these helpers write (`--fasta`), come from `popgen_stats.py`, described in the main [README](../README.md#population-genetic-statistics-and-the-sfs-beta).
The workflow's own scripts (`split_maf_by_contig.py`, `maf_to_sites.py`, `summary_report.py`, the MAF-QC scripts and `common.py`) are described in the main [README](../README.md).

## `window_to_fasta.py`

[window_to_fasta.py](window_to_fasta.py) builds a reference-anchored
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
carries a deletion at a masked site. Recovering every deletion means going back to the MAF (see `maf_to_fasta.py` below). Treat the
output as a reference-anchored substitution view, not as a true alignment.

The window is held in memory once per sample, so this is intended for kilobase-scale
windows, not whole chromosomes.

## `maf_to_fasta.py`

[maf_to_fasta.py](maf_to_fasta.py) builds a **gapped multiple alignment**
for a window by going back to the MAFs, so indels survive: a deletion becomes a gap
column and an insertion adds columns that every other sample pads with gaps. This is the
thing `window_to_fasta.py` deliberately is not. It reads the per-contig MAF chunks the
workflow already writes under `results/maf_by_contig/`, so it does not need the
`all_sites.vcf`:

```bash
python scripts/maf_to_fasta.py \
  --maf-chunk-root results/maf_by_contig \
  --reference-fasta /path/to/reference.fa \
  --contig <contig> --start <start> --end <end> \
  --out window.fa
```

`--start`/`--end` are 1-based inclusive and default to the whole contig. Pass
`--maf-dir` instead of `--maf-chunk-root` to read whole-genome per-sample MAFs directly
(`<sample>.maf` / `.maf.gz`), and `--quality-bed-dir` / `--quality-min` to apply the same
per-sample quality masking the workflow uses. `--max-columns` caps the alignment width.

The merge is **reference-anchored**: each reference base gets one anchor column, and the
pairwise alignments are related to each other only through it. Four consequences are
worth stating outright.

- **Insertion homology is asserted, not established.** Insertions are left-anchored to
  the preceding reference base and left-aligned within that anchor's columns, padded on
  the right to the widest insertion any sample carries there. Two samples inserting at
  the same anchor therefore share columns, but the pairwise MAFs cannot show that they
  are the same event. An insertion preceding the window's first base anchors outside the
  window and is dropped. Leading insertions at a block boundary are retained when
  their preceding reference coordinate lies inside the window.
- **Conflicting blocks degrade to `N`.** Where two alignment blocks cover one reference
  position with different calls, the anchor becomes `N`, matching the `?` that
  `maf_to_sites.py` assigns. The analogous rule for insertions is that conflicting
  sequences at one anchor become a run of `N` as long as the longer of the two.
  This includes an insertion conflicting with explicit absence in another block
  spanning that slot. A block ending or starting at the slot does not establish absence.
- **By default it does not agree with the VCF.** It applies no missingness threshold and
  does not know which sites the workflow masked, so it can show a base where
  `mask.bed` masked the site. Pass `--mask-bed results/sites/combined.<contig>.mask.bed`
  to reconcile them: masked reference positions render as `N` for every sample, and
  insertions anchored there are dropped.
- **Width can blow up.** An insertion-rich region across many samples can make a 10 kb
  window far wider than 10 kb, and memory is columns × samples. `--max-columns` (default
  5,000,000) rejects reference spans above the cap before loading sample alignments,
  and checks the insertion-expanded width before rendering rows. It is a width limit,
  not a memory guarantee: input parsing, stored projections, and sample count still
  consume memory. Use an explicit small window for large genomes.

Characters mean: `A`/`C`/`G`/`T` a called base; `-` a gap, meaning either a deletion in
that sample or padding beside another sample's insertion; `N` no information — the sample
never aligned there, the MAF base was ambiguous, it fell below `--quality-min`, blocks
conflicted, or `--mask-bed` masked the position. Unlike `window_to_fasta.py`, which shows
deletions as `-` only at retained sites, `N` here never stands for a deletion.

## `simulate_msprime_indels.py`

The repository includes [simulate_msprime_indels.py](simulate_msprime_indels.py) for generating haploid test datasets with msprime SNP variation plus branch-based indels on the tree sequence. Note that these simulations are not intended to be evolutionarily accurate, but simply to give a reasonable example data.

Example:

```bash
python scripts/simulate_msprime_indels.py \
  --sequence-length 1000000 \
  --num-samples 8 \
  --theta 0.01 \
  --rho 0.01 \
  --ne 10000 \
  --indel-rate 1e-8 \
  --indel-lambda 0.001 \
  --seed 8675309 \
  --out-prefix example_data/example
```

Outputs:

- `<prefix>.reference.fa`
- `<prefix>.samples.fa`
- `<prefix>.indels.tsv`
- `<prefix>.summary.tsv`
- `<prefix>.maf/`

Summary fields include:

- `seed`
- `sequence_length`
- `reference_bp_with_indel_in_ge1_sample`
- `total_snps`
- `snps_without_overlapping_indel`
