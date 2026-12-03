# Scripts

The workflow's own scripts (`split_maf_by_contig.py`, `maf_to_sites.py`,
`summary_report.py`, the MAF-QC scripts and `common.py`) are run by Snakemake;
see the [main README](../README.md).

The companion scripts below are **not** part of the workflow. No rule invokes
them; run them by hand on a finished run's outputs. Each has its own guide:

| Script | What it does | Guide |
|---|---|---|
| [`popgen_stats.py`](popgen_stats.py) | Windowed $\hat\pi$, $\hat\theta_W$, Tajima's $D$ and the SFS from all-sites VCFs or aligned FASTAs (beta) | [docs/popgen_stats.md](../docs/popgen_stats.md) |
| [`window_to_fasta.py`](window_to_fasta.py) | Reference-anchored FASTA for one window, from the all-sites VCF | [docs/window_to_fasta.md](../docs/window_to_fasta.md) |
| [`maf_to_fasta.py`](maf_to_fasta.py) | Gapped multiple alignment for a window, from the MAFs | [docs/maf_to_fasta.md](../docs/maf_to_fasta.md) |
| [`simulate_msprime_indels.py`](simulate_msprime_indels.py) | msprime test-data simulator (SNPs plus indels) | [docs/simulate_msprime_indels.md](../docs/simulate_msprime_indels.md) |
