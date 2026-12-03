# Running the workflow

[Back to the main README](../README.md).

## Environment

ARGprep needs conda and the environment defined in `argprep.yml`. The supported
environment is Linux x86-64 with Python 3.11. Dependency ranges in `argprep.yml`
admit compatible updates while excluding untested major versions. Containers are
the most portable option when that environment is not available; see
[container setup](../container_setup.md).

```bash
conda env create -f argprep.yml
conda activate argprep
```

To update an existing environment to the dependency ranges tested by the
current checkout:

```bash
conda env update -n argprep -f argprep.yml --prune
```

Environment creation and updates perform a dependency solve. On a shared HPC
cluster, run that solve in a compute allocation and keep the environment and
package cache on group storage rather than a quota-limited home directory.

## Running

Local (laptop, workstation, or an interactive job on a compute node):

```bash
snakemake -j 8 --configfile options.yaml
```

> **Shared clusters (e.g. UC Davis Farm):** do not run `snakemake` on a login/head
> node. Building the DAG already reads the MAF files, and a Snakemake controller
> there competes with other users and is killed when your session ends. Use the
> SLURM controller job below, or run inside an interactive `srun`/`salloc` session.

SLURM (recommended, and the standard way to run on a cluster — submit the
controller as its own job):

```bash
mkdir -p logs/slurm
sbatch profiles/slurm/run-controller.sbatch options.yaml
# watch progress:
tail -f logs/slurm/controller-<jobid>.out
```

This runs the long-lived Snakemake controller as a SLURM job on a
**non-preemptable** partition and lets it submit the per-rule jobs. The
controller must outlive every rule job, so it should never run on a preemptable
queue. The wrapper always passes `--rerun-incomplete`.
Submit from the activated `argprep` conda environment, or set
`ARGPREP_CONDA_ENV=argprep` so the wrapper can activate it for the controller
job.

The two cluster-specific values in `run-controller.sbatch` are
`--partition=high` and `--account=jrigrp` (the UCD farm defaults). Override them
for another cluster without editing the file — `sbatch` CLI flags win over the
`#SBATCH` lines:

```bash
sbatch --partition=<your-nonpreemptable> --account=<your-acct> \
       profiles/slurm/run-controller.sbatch options.yaml
```

## Running rule jobs on a preemptable queue

Set `slurm_partition: low` (or your cluster's preemptable partition) in your
config file to send the per-rule jobs to the cheap queue. Preemption is handled
safely: `profiles/slurm/config.yaml` wires in `profiles/slurm/status-sacct.sh`,
which maps a `PREEMPTED` job to *running* rather than *failed*. A preempted job
is auto-requeued by SLURM (requires `PreemptMode=REQUEUE`, the farm `low`
default) and reruns the rule from scratch; the controller waits for it instead
of aborting the run. The same status command also makes genuinely failed jobs
(TIMEOUT, OOM, NODE_FAIL, scancel) fail cleanly instead of hanging.

If you launch the controller yourself instead of using the wrapper, do so from
inside an interactive allocation on a compute node (not a login node), on a
non-preemptable partition. It is then still vulnerable to being killed when the
allocation ends:

```bash
snakemake --profile profiles/slurm --configfile options.yaml --rerun-incomplete
```

When using the SLURM profile, set `slurm_account` and `slurm_partition` in your config file. Slurm defaults for other resources are defined in `profiles/slurm/config.yaml`. Parsing the MAFs is the most computationally expensive step in the pipeline, and direct-maf rule resources can be overridden in `options.yaml` (`maf_mem_mb`, `maf_time`). Site calling is single-threaded, so each per-contig job requests one core.

## Check alignment quality first (`maf_qc`)

Before the expensive per-contig run, use the optional QC target to inspect
alignment coverage, identity, indels, structural breakpoints, assembly quality,
and cross-sample outliers:

```bash
sbatch profiles/slurm/run-controller.sbatch options.yaml maf_qc
# inspect results/maf_stats/maf_stats.html, then start the main run separately:
sbatch profiles/slurm/run-controller.sbatch options.yaml
```

The full metric definitions, strict validation rules, outputs, flagging behavior,
configuration table, and standalone commands are in the dedicated
[MAF QC guide](maf_qc.md).

## Try it on the bundled example

`example_data/` ships with a small simulated dataset (`example.maf/`,
`example.reference.fa`) and a matching lightweight, site-neutral
`options.yaml`. From the repo root:

```bash
snakemake -j 4 --configfile example_data/options.yaml
```

Outputs land in `example_results/`. To regenerate the example data from scratch, see [`simulate_msprime_indels.py`](simulate_msprime_indels.md).
