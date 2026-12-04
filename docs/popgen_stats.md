# Population-genetic statistics and the SFS (beta)

[Back to the main README](../README.md).

> **Beta:** the output columns may still change after review and user feedback.

[`scripts/popgen_stats.py`](../scripts/popgen_stats.py) computes windowed
$\hat\pi$, $\hat\theta_W$ and Tajima's $D$, plus the SFS. Its input is a plain or
gzip-compressed haploid all-sites VCF, or an aligned FASTA (`--fasta`, below).
The estimators are those of
[pixy](https://doi.org/10.1111/1755-0998.13326) (Korunes and Samuk 2021), with
$\hat\theta_W$ and $D$ as corrected in pixy 2.2.2
([Bailey et al. 2025](https://doi.org/10.1111/1755-0998.14104)). Every missing call is
missing data, including the dots that alignment gaps leave in carriers of a
deletion. See [methods](popgen_methods.md) for the formulas and the known bias
from treating deletions this way.

`--window BP` is required. The command writes these files:

| File | Contents |
|---|---|
| `PREFIX.windows.tsv` | One row per non-overlapping window: sites, $S$, $\hat\pi$, $\hat\theta_W$, $\hat\pi-\hat\theta_W$, Tajima's $D$, mean calls, and QC counts |
| `PREFIX.sfs.tsv` | The projected SFS |
| `PREFIX.sfs.png` | A plot of the SFS |
| `PREFIX.sfs_info.tsv` | Projection size, sites used, folding, unpolarized sites, number of input files |

All sample columns take part, including a synthetic `REF` when present. Use
the all-sites file, so that invariant sites count toward the per-base
denominators.

```bash
python scripts/popgen_stats.py results/sites/combined.chr1.all_sites.vcf \
  --out-prefix chr1 -n 20 --window 10000
# All contigs, processing up to 8 per-contig VCFs at once
# (request 8 CPUs, e.g. srun -c 8 or #SBATCH --cpus-per-task=8).
python scripts/popgen_stats.py results/sites/combined.*.all_sites.vcf \
  --out-prefix genome -n 20 --jobs 8 --window 10000
# An aligned FASTA, e.g. from maf_to_fasta.py
python scripts/popgen_stats.py window.fa --fasta --out-prefix window --window 1000
```

## Which sites count

A site is analyzed if it has at least two calls and at most two alleles. Sites
that fail are counted in the window's `low_call_sites` or `multiallelic_sites`
QC columns. Two other QC columns count sites with at least one missing call:
`sites_with_sv_calls` counts dots (`.:G` alignment gap, `.:U` unaligned, or a
dot with no `MC`), and `sites_with_unknown_calls` counts `N`s (`.:N` or an
explicit `N`). The two kinds are treated identically in the statistics.

## FASTA input

With `--fasta`, each input is an aligned FASTA holding one contig, plain or
gzip, with every sequence the same length.
- The contig is named after the file: `chr1.fa.gz` is `chr1`.
- Every sequence is a sample, and sample names must match across files.
- Each alignment column is a site, so `--window` counts columns.
- `A/C/G/T`, in either case, are calls. Everything else (`-`, `N`, `?`, IUPAC
  codes) is missing.
- `--ancestral` does not apply, so the SFS is folded.

FASTA and VCF inputs give identical results for the same calls. If the
alignment comes from `maf_to_fasta.py`, pass it `--mask-bed`, so that masked
positions are `N` for every sample and drop out. That masking is not checked
against the VCF.

## The SFS

Use `-n N` to project the SFS to `N` called haplotypes; by default the smallest
eligible call count is used. Projection and polarization affect only the SFS.

The SFS is folded by default. To unfold it, pass `--ancestral states.tsv`:
- The table may be plain or gzip, with columns `chrom pos ancestral derived` and
  1-based positions.
- It must be sorted in the same contig and position order as the VCF. It is
  streamed, not loaded into memory.
- With `--jobs` greater than 1, the table must instead be tab-separated,
  bgzip-compressed, and indexed with `tabix -s1 -b2 -e2 -S1 states.tsv.gz`, so
  that each worker reads only its own contigs.

## Several inputs

Several VCFs may be given at once. Their windows are listed in input order and
their sites are pooled into one SFS. They must have identical sample columns and
must not share contigs.
