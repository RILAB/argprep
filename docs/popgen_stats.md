# Population-genetic statistics and the SFS (beta)

[Back to the main README](../README.md).

> **Beta (v1.13):** the statistical methods, output columns, and method labels may change after review and user feedback.

Use [`scripts/popgen_stats.py`](../scripts/popgen_stats.py) with a plain or
gzip-compressed haploid all-sites VCF, or with an aligned FASTA (`--fasta`, below). `--window BP` is required: the command
writes `PREFIX.windows.tsv` (sites, $S$, $\hat\pi$, $\hat\theta_W$, $\hat\pi-\hat\theta_W$, Tajima's $D$
and its method, mean calls, and QC counts for each non-overlapping window),
`PREFIX.sfs.tsv`, `PREFIX.sfs.png`, and `PREFIX.sfs_info.tsv` (projection size,
sites used, folding, unpolarized sites, number of input files). The CLI reports
window-level statistics.
All sample columns, including a synthetic `REF` when present, participate. Use
the all-sites file so invariant sites contribute to the per-base denominators.

```bash
python scripts/popgen_stats.py results/sites/combined.chr1.all_sites.vcf \
  --out-prefix chr1 -n 20 --window 10000
# All contigs, processing up to 8 per-contig VCFs at once
# (request 8 CPUs, e.g. srun -c 8 or #SBATCH --cpus-per-task=8).
python scripts/popgen_stats.py results/sites/combined.*.all_sites.vcf \
  --out-prefix genome -n 20 --jobs 8 --window 10000
python scripts/popgen_stats.py deletion_block.all_sites.vcf \
  --out-prefix deletion_block --deletion-block -n 4
# An aligned FASTA, e.g. from maf_to_fasta.py
python scripts/popgen_stats.py window.fa --fasta --out-prefix window --window 1000
```

With `--fasta`, each input is an aligned FASTA (plain or gzip; every sequence
the same length) holding one contig, named after the file (`chr1.fa.gz` is
`chr1`). Every sequence is a sample, and names must match across files. Each
alignment column is a site, so `--window` counts columns. `A/C/G/T` (either
case) are calls, `-` is structural absence and enters the deletion model, and
anything else (`N`, `?`, IUPAC codes) is ordinary missingness. In a
`maf_to_fasta.py` alignment, `-` also pads the samples that lack another
sample's insertion; that absence is treated as a deletion too. `--ancestral` and
`--unaligned-as-missing` do not apply, so the SFS is folded. FASTA and VCF
inputs give identical results for the same calls. With `maf_to_fasta.py`, pass `--mask-bed` so masked positions are `N` for
every sample and drop out (not checked against the VCF).

Missing calls are classified with the VCF `MC` field. By default, alignment
gaps (`.:G`), unaligned positions (`.:U`), and dots without `MC` (VCFs written
before the field existed, where every missing cause is a dot) are structural
absence and enter the deletion model; unknown or masked bases (`.:N`) and
explicit `N` genotypes are ordinary missingness. `--unaligned-as-missing`
keeps only `.:G` as structural absence and treats `.:U` and dots without `MC`
as ordinary missingness. The CLI prints which rule is in use. Regenerate
older VCFs from the MAFs to recover call causes, since unannotated dots carry
no information about their origin. Use
`--deletion-block` only after verifying that the input is sliced to one known,
neutral, single-origin deletion with the same carriers and `N` mask throughout.
It writes its statistics to `PREFIX.stats.tsv` instead of windows and supports
at most 40 haplotypes after dropping the uniformly `N`-masked samples,
including deletion carriers in that limit.

Use `-n N` to project the SFS to `N` called haplotypes. If omitted, the smallest
eligible call count is used. The SFS is folded by default. To unfold it, pass
`--ancestral states.tsv` (plain or gzip) with columns `chrom pos ancestral derived`
and 1-based positions, sorted in the same contig and position order as the VCF
(the table is streamed, not loaded into memory). With `--jobs` greater than 1,
the table must instead be tab-separated, bgzip-compressed, and indexed with
`tabix -s1 -b2 -e2 -S1 states.tsv.gz`, so each worker reads only its own
contigs. Projection and polarization affect only the SFS.

Several VCFs may be given at once; their windows are listed in input order and
their sites are pooled into one SFS. They must have identical sample columns
and must not share contigs. `--deletion-block` takes exactly one VCF.

Tajima's $D$ uses the exact variance of Ferretti et al. (2012) for missing (`N`)
data, which reduces to classical $D$ when every site has the same calls. In a
window with dots, each distinct carrier set is taken to be one deletion, and $D$,
$\hat\pi$, and $\hat\theta_W$ are computed conditionally on all of them at every site of the
window, with `N`s as ordinary missing data. Carrier sets must be nested or
disjoint, no carrier set may be the union of others (it could be two
overlapping deletions), and the window must have at most 40 haplotypes, 4
deletions, and 8 distinct called-sample patterns; otherwise $D$ is `NA`, with the
reason in `tajima_d_method`, and $\hat\pi$ and $\hat\theta_W$ fall back to per-site
corrections that are not conditioned on the window's deletions.

### Deletions with recombination (`--genetic-map` / `--cm-per-mb`)

The window model above assumes that every site in a window shares one
genealogy with its deletions. Where linkage disequilibrium decays within a
window, as in maize and teosinte, that over-corrects sites far from a
deletion. With `--genetic-map TABLE` or `--cm-per-mb RATE`, plus `--ne`, each
site is instead conditioned only on its own deletion, or on the nearest one at
its genetic distance:

- a site with dots uses the fully linked spectrum inside its deletion, as in
  the per-site correction;
- any other site uses the spectrum of a site linked to the nearest site with
  dots (left or right, by genetic distance, across window edges), interpolated
  between full linkage and no linkage with a decay factor that depends on
  $\rho = 4N_e r$;
- Tajima's $D$ is $\hat\pi-\hat\theta_W$ (both corrected) over the Ferretti et al.
  (2012) variance for missing data, with the corrected $\hat\theta_W$. That variance
  assumes no recombination and no deletions, as for classical $D$ and pixy, so
  $D$ is available in every window with segregating sites. Its method is
  `linkage_ferretti_2012` (or `linkage_classical`, `linkage_ferretti_2012_sampled_pairs`).

`TABLE` (plain or gzip) has whitespace-separated `chrom`, position in bp and
cumulative cM, one map point per line, sorted by position; a header line is
skipped. Positions between map points are interpolated, and positions beyond
the ends are extrapolated at the contig's average rate. Every contig must be
in the map. `--cm-per-mb` uses one rate everywhere. `--ne` is the diploid
effective population size that converts genetic distance to $\rho$; it is not
estimated. The decay factors are precomputed by simulation for 3 to 64
haplotypes ([`scripts/data/linkage_decay.tsv.gz`](../scripts/data/linkage_decay.tsv.gz),
built by [`scripts/linked_deletion.py`](../scripts/linked_deletion.py)).
This mode is new and has not been checked against simulated data with
recombination; see [population-genetic methods](popgen_methods.md#deletions-with-recombination).

The deletion correction builds on the conditional spectrum in the
[Ramos-Onsins et al. (2026) preprint](https://doi.org/10.64898/2026.02.26.708357).
See [population-genetic methods](popgen_methods.md) for the derivation of
the window-level variance and details of the other corrections.
