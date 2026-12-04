# Deletion-correction validation (archived)

Simulation and checking scripts behind `docs/absence_explainer.pdf` and
`docs/popgen_derivations.pdf`. They use the deletion-aware `popgen_stats.py`
API (`summarize_files(..., genetic_map=, ne=, absence=)`) and
`scripts/linked_deletion.py`, which exist only at the git tag
`deletion-correction-archive`. Run them from a checkout of that tag.

- `simulate_validation.py`: msprime all-sites VCF with SNPs and neutral deletions.
- `validate_absence.py`, `summarize_absence.py`: estimator variants vs truth.
- `pixy_d.py`: pixy-style pi, theta_W and D on masked vs full simulated data.
- `truth_check.sh`: full-data pi at dotted vs undotted sites.
- `flank_decay.py`, `time_decay.py`, `check_closed_form.py`: linkage-decay checks.
