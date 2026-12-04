# Missing-call example

This eight-base reference has five haploid samples. Four align across the
reference. `sample_e` has one alignment gap, one aligned `N`, and one reference
position between alignment blocks. The example permits one missing call per
site, so all eight sites appear in the all-sites VCF.

From the repository root in the ARGprep environment, run:

```bash
snakemake --cores 1 --configfile example_data/missing_calls/options.yaml
results=example_results/missing_calls
vcf="$results/sites/combined.chr1.all_sites.vcf"
awk -F '\t' '!/^#/ && $NF ~ /^\.:/ {print $2, $9, $NF}' "$vcf"
```

The last sample column is `sample_e`. The three annotated calls should be:

```text
2 GT:MC .:G
3 GT:MC .:N
5 GT:MC .:U
```

Compute windowed statistics from the same VCF:

```bash
python scripts/popgen_stats.py "$vcf" --window 4 -n 4 --out-prefix "$results/stats"
```

All three causes of a missing call are treated as missing data, as in pixy.
`sites_with_sv_calls` counts the gap (`.:G`) and the unaligned call (`.:U`), and
`sites_with_unknown_calls` counts the aligned `N` (`.:N`). Use a fresh output
prefix to rerun the command.
