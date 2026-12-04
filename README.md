# ARGprep Pipeline

ARGprep is a Snakemake workflow that turns per-sample AnchorWave MAF alignments
against a shared reference into per-contig, ARG-ready site data: an all-sites
VCF, a variant-only VCF, and a BED mask of every position it did not call.
Written with the aid of [Codex](https://openai.com/codex/) and [Claude](https://claude.ai/).

![ARGprep overview: per-sample AnchorWave MAFs are projected onto reference coordinates, every site is called and filtered, and per-contig all-sites VCFs, variant VCFs, and BED masks are produced for ARG inference](docs/graphical_abstract.png)

If you use this please cite:

Ross-Ibarra, J. 2026. ARGprep: A pipeline to prepare pairwise whole-genome alignments for ancestral recombination graph estimation. [doi: 10.5281/zenodo.19655050](https://doi.org/10.5281/zenodo.19655050)

If you need pairwise variant discovery (SNPs, large indels, inversions) rather
than ARG-ready all-sites output, [wgatools](https://github.com/wjwei-handsome/wgatools)
may suit you better; see [WGATOOLS_COMPARISON.md](WGATOOLS_COMPARISON.md).

> **Which version to use:** for production runs, use the newest stable tag on
> the [GitHub Releases page](https://github.com/RILAB/argprep/releases). See
> [changelog.md](changelog.md) for what changed in each version, and report
> problems through [GitHub issues](https://github.com/RILAB/argprep/issues).

## Quick start

ARGprep is supported on Linux x86-64 with Python 3.11. Create the conda
environment (on a shared cluster, do this in a compute allocation), or use the
[Docker/Singularity setup](container_setup.md):

```bash
conda env create -f argprep.yml
conda activate argprep
```

Try it on the bundled simulated example (outputs land in `example_results/`):

```bash
snakemake -j 4 --configfile example_data/options.yaml
```

For your own data, copy the template, set `maf_dir` and `reference_fasta`, and run:

```bash
cp options.example.yaml options.yaml
snakemake -j 8 --configfile options.yaml                      # local or interactive job
sbatch profiles/slurm/run-controller.sbatch options.yaml      # SLURM (recommended on clusters)
```

On a shared cluster, never run `snakemake` on a login node: building the DAG
already reads the MAFs. Before the full run, you can check alignment quality
with the `maf_qc` target (see the [MAF QC guide](docs/maf_qc.md)).

## Things to know before you run

- **Each MAF is one haploid sample.** For haplotype-resolved diploids, align
  each haplotype separately.
- **By default any missing sample masks a site.** Set `max_missing_count` or
  `max_missing_fraction` to keep partially covered sites.
- **Soft-masked repeats are called, not excluded.** Use a hard-masked
  reference or per-sample quality BEDs if you want them out.
- **All MAFs must be aligned to the same reference.** Contig names are
  normalized (`chr2`, `Zm-B73v5.chr2` and `2` match), but coordinates are not.

All options, defaults and these rules in full: [docs/configuration.md](docs/configuration.md).
SLURM setup, preemptable queues and resource overrides: [docs/running.md](docs/running.md).

## Outputs

Under `results/` (or `results_dir`), per contig:

- `sites/combined.<contig>.all_sites.vcf`: every retained site, invariant and variant
- `sites/combined.<contig>.vcf`: variant sites only
- `sites/combined.<contig>.mask.bed`: every position that was not retained
- `summary.html`: a run report with genome-wide and per-sample summaries

Each sample has a single haploid `GT`. Missing calls also record their cause in
`MC`: `.:G` alignment gap, `.:U` unaligned, `.:N` unknown or masked base. The
retained sites and the mask together cover each contig exactly. Full file list,
VCF fields and the `site_summary.tsv` metrics: [docs/outputs.md](docs/outputs.md).

## Using the outputs

- **ARG inference:** the variant VCF feeds Relate (via `RelateFileFormats`) and
  SINGER directly, and `emit_argweaver_sites: true` writes ARGweaver `.sites`
  files. See [docs/arg_inference.md](docs/arg_inference.md), including how
  Relate handles missing calls.
- **Diversity statistics (beta):** `scripts/popgen_stats.py` computes windowed
  $\hat\pi$, $\hat\theta_W$, Tajima's $D$ and the SFS from the all-sites VCFs.
  It uses the estimators of pixy
  ([Korunes and Samuk 2021](https://doi.org/10.1111/1755-0998.13326); with
  $\hat\theta_W$ and $D$ as corrected by
  [Bailey et al. 2025](https://doi.org/10.1111/1755-0998.14104)), and every
  missing call, including alignment gaps, is missing data.
  - Treating polymorphic deletions as missing data is known to bias these
    estimators
    ([Ramos-Onsins et al. 2026](https://doi.org/10.64898/2026.02.26.708357);
    see also [Ferretti et al. 2012](https://doi.org/10.1534/genetics.112.139949)).
  - In our simulations, $\hat\pi$ and $\hat\theta_W$ were a few percent low (up
    to about 9% for $\hat\theta_W$), and Tajima's $D$ was barely affected.
  - See [docs/popgen_stats.md](docs/popgen_stats.md) and the
    [methods](docs/popgen_methods.md). The methods page also covers the
    archived deletion-aware correction.

## Companion scripts

Standalone tools, not run by the workflow ([index](scripts/README.md)):

| Script | Purpose | Guide |
|---|---|---|
| `popgen_stats.py` | Windowed diversity, Tajima's $D$ and SFS (beta) | [docs/popgen_stats.md](docs/popgen_stats.md) |
| `maf_to_fasta.py` | Gapped multiple alignment for a window, from the MAFs | [docs/maf_to_fasta.md](docs/maf_to_fasta.md) |
| `simulate_msprime_indels.py` | Simulated test data with SNPs and indels | [docs/simulate_msprime_indels.md](docs/simulate_msprime_indels.md) |

## More documentation

- [Configuration](docs/configuration.md), [running](docs/running.md) and [outputs](docs/outputs.md)
- [MAF QC](docs/maf_qc.md): alignment-quality checks before the main run
- [Implementation notes](NOTES.md): edge-case semantics such as indel-adjacent masking
- [Changelog](changelog.md)

## Testing

```bash
pytest -q
```
