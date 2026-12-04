# Configuration

[Back to the main README](../README.md).

Copy the portable template and edit its input paths:

```bash
cp options.example.yaml options.yaml
```

The workflow requires `--configfile` and will fail if it is omitted.

## Required keys

- `maf_dir`: directory containing `*.maf` or `*.maf.gz`
- `reference_fasta`: reference FASTA path. Plain (`.fa`, `.fasta`) and gzip- or bgzip-compressed (`.fa.gz`) references are both accepted; compression is detected from the file contents, not the extension. A compressed reference is decompressed once into `<results_dir>/refs/reference_sites.fa` (and indexed there), so expect that directory to hold a full uncompressed copy of the genome; a plain reference is symlinked instead.

**Input ploidy.** ARGprep treats each MAF as a single haplotype. For diploid individuals with haplotype-resolved assemblies, split the two haplotypes and align each to the reference separately (for example `indA_hap1.maf`, `indA_hap2.maf`), so that each haplotype is a sample. One workflow that produces compatible per-sample MAFs with AnchorWave is [anchorwave-snakemake](https://github.com/mufernando/anchorwave-snakemake); use its whole-genome `<target>.maf` output.

## Optional path keys

- `results_dir`: output directory (default: `results`)

## Optional controls (defaults shown)

- `max_missing_count` - no default; see [missingness thresholds](#missingness-thresholds)
- `max_missing_fraction` - no default; see [missingness thresholds](#missingness-thresholds)
- `mask_indel_adjacent_snps: false` - when `true`, mask SNPs immediately flanking an indel in any sample (see [NOTES.md](../NOTES.md) for exact semantics)
- `allow_multiallelic_snps: true` - retain sites with more than two alleles
- `add_ref: false` - append a synthetic `REF` sample (genotype `0`) to both VCFs
- `emit_argweaver_sites: false` - when `true`, also emit a per-contig ARGweaver `.sites` file (see [Preparing inputs for ARG inference](arg_inference.md))
- `summary_window_bp: 100000` - window size in bp for binned per-contig plots in `summary.html` (this does not affect the per-MAF tables)
- `quality_bed_dir` / `quality_min` - no default; optional per-sample assembly-quality masking (see [below](#per-sample-assembly-quality-masking))
- `max_local_divergence` - no default; optional masking of locally divergent (likely misaligned) samples, with `local_divergence_window_bp: 10000` and `local_divergence_min_bases: 100` (see [below](#per-sample-local-divergence-masking))

## SLURM resource overrides (for the `direct_maf_sites` rule)

- `maf_mem_mb: 48000`
- `maf_time: "24:00:00"`

## SLURM profile keys (required when using `--profile profiles/slurm`)

- `slurm_account`
- `slurm_partition`

## Advanced overrides

- `contigs`: restrict the run to specific contigs instead of using the automatic shared-contig behavior
- `samples`: restrict the run to specific sample basenames instead of using all `*.maf` / `*.maf.gz` files in `maf_dir`

## Contig and sample selection

- If `samples` is omitted, samples are auto-discovered from `*.maf` and `*.maf.gz` directly in `maf_dir` (non-recursive — nested subdirectories are ignored). Point `maf_dir` at a directory containing only your input MAFs; avoid parent directories that also hold example data or other `.maf` files.
- If both `<sample>.maf` and `<sample>.maf.gz` exist, `<sample>.maf` is used.
- If `contigs` is omitted, the workflow uses the intersection of contigs present in all selected MAFs.
- Requested contigs are matched to reference `.fai` contigs with normalization (for example `chr01` can map to `1` when unambiguous).
- Contig names are normalized before matching, so MAFs (or reference FASTAs) that differ only in casing, a leading `chr`, or an assembly/genome prefix are treated as the same contig. An assembly prefix is stripped only when it precedes a `chr` token, so `chr2`, `Zm-B73v5.chr2`, and `Zx-TIL25.chr2` all resolve to contig `2`. Accession-style names such as `NC_050096.1` (where `.1` is a version suffix, not a prefix) are left intact. All MAFs must still be aligned to the same reference genome — normalization only reconciles cosmetic naming differences, it does not make coordinates from different references comparable.
- Every explicitly configured `contigs` entry must match exactly or resolve through one unambiguous normalized alias; otherwise the workflow fails and lists the unresolved names.
- During automatic discovery, unmatched or ambiguous contigs are skipped with a warning, and the workflow fails if no contigs remain.

Example CLI override:

```bash
snakemake -j 8 --configfile options.yaml --config samples='["sampleA","sampleB"]' contigs='["chr1","chr2"]'
```

## Missingness thresholds

- `max_missing_count` is an absolute number of missing samples allowed at a retained site.
- `max_missing_fraction` is a fraction of samples allowed to be missing.
- If both are set, the workflow uses the stricter threshold.
- The fraction is converted to a count with downward truncation. For example, with 10 samples, `0.15` allows `1` missing sample.
- **If neither is set, the default is 0 - any site where even one sample is unaligned or missing is masked.** Set one of these options explicitly if you want to retain sites with partial coverage.
- A sample counts as missing at a site if it has no alignment block covering that position, carries a gap (`-`), an `N`, or any other non-ACGT character. To drop every site overlapped by a deletion in any sample, set `max_missing_count: 0` (the default) — gaps always contribute to the missing-sample count.

## Repeat masking and sequence case

- **Soft masking is ignored.** Reference and query sequences are upper-cased before calling, so lowercase repeat-masked bases are called exactly like uppercase ones. A soft-masked reference (the default distribution format for most released genomes, including B73 v5) will therefore have its repeat content genotyped, not excluded.
- Hard masking is honored, because it is indistinguishable from missing data: `N` is non-ACGT and counts toward the missing-sample thresholds above.
- If you want repeats excluded from ARG inference, ARGprep will not do it for you as a side effect of soft masking. Either supply a hard-masked reference, or pass repeat intervals through `quality_bed_dir` / `quality_min`.

Adjacent-SNP masking is documented in detail in [NOTES.md](../NOTES.md).

## Per-sample assembly-quality masking

- Disabled by default. Enable it by setting both `quality_bed_dir` and `quality_min`; setting only one is an error.
- `quality_bed_dir` is a directory of per-sample BED files named `<sample>.bed` or `<sample>.bed.gz`, in each sample's **own genome coordinates** (not reference coordinates). Samples without a matching file are simply left unmasked.
- Each BED row is `chrom start end score` (whitespace-separated, 0-based half-open, `score` a 0-1 quality value). `track`/`browser`/comment lines and rows with fewer than four fields are ignored. Only intervals you want to flag need to be listed; positions not covered by any row are treated as passing.
- `chrom` must match the sample's own sequence names as they appear in that sample's MAF query rows. Both `+` and `-` strand alignments are handled (BED coordinates are always forward-strand).
- Any aligned base whose score is **below** `quality_min` is treated as missing, exactly as if it were an `N`. It therefore counts toward the `max_missing_*` thresholds and appears in that sample's `*.missing.bed`.

## Per-sample local-divergence masking

Whole-genome aligners sometimes place a stretch of non-homologous sequence against the reference. Such a stretch looks like a run of SNPs: random sequence differs from the reference at about 75% of positions, while real diversity within a species is usually a few percent. One such sample can push a window's π to implausible values. The genome-wide identity in the MAF QC report does not catch it, because it averages over the whole assembly.

- Disabled by default. Enable it by setting `max_local_divergence` to a fraction in (0, 1], for example `0.15`.
- Each contig is cut into non-overlapping windows of `local_divergence_window_bp` bp (default 10,000), starting at position 1. In each window, a sample's divergence is the fraction of its A/C/G/T calls, at reference A/C/G/T positions, that differ from the reference. The count covers every aligned position, before any site filtering.
- If that fraction is **above** `max_local_divergence`, every aligned base and gap of that sample in that window is treated as missing and written as `.:N`. Its gaps therefore no longer count as deletions. Positions where the sample was unaligned stay unaligned.
- Windows where the sample has fewer than `local_divergence_min_bases` (default 100) compared bases are not evaluated.
- Masked calls count toward the `max_missing_*` thresholds and appear in that sample's `*.missing.bed`. Each contig's `site_summary.tsv` gains `divergence_masked_sample_windows` and `divergence_masked_calls`, and the log lists each masked sample's counts.
- Choose the threshold with your data in mind: it must sit well above the divergence you expect between real haplotypes and your reference, including in diverse regions.

## Reference sample

- `add_ref: true` appends a synthetic `REF` sample (genotype `0` at every retained site) to both final VCFs.
