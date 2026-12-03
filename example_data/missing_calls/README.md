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

Run the two analysis modes on the same VCF:

```bash
python scripts/popgen_stats.py "$vcf" --window 4 -n 4 \
  --out-prefix "$results/default"
python scripts/popgen_stats.py "$vcf" --window 4 -n 4 \
  --unaligned-as-missing --out-prefix "$results/unaligned_missing"
diff -u "$results/default.sfs.tsv" "$results/unaligned_missing.sfs.tsv"
```

The first window (positions 1–4) contains the gap and the aligned `N`, so
its statistics agree across modes. The second window (positions 5–8)
contains the unaligned call only. It uses deletion-conditioned Tajima's D
by default and Ferretti's ordinary-missingness method with the flag.
Both runs retain eight analyzed sites and have identical folded SFS tables.
Use fresh output prefixes to rerun the statistics commands.
