#!/bin/bash
# Usage: run_validation.sh THETA_DEL TAG ; runs from repo root paths relative to .review_tmp/rec
set -euo pipefail
TD=$1; TAG=$2
NE=10000; N=20; L=500000; THETA=0.01; MEANLEN=200
mkdir -p sim/$TAG
run_one() {
  rho=$1; rep=$2
  cmmb=$(python -c "print($rho*1e8/(4*$NE))")
  base=sim/$TAG/rho${rho}_rep${rep}
  python simulate_validation.py $base.vcf $N $L $THETA $rho $TD $MEANLEN $NE $((rep*100+7)) > $base.sim.log
  python ../../scripts/popgen_stats.py $base.vcf --window 10000 --out-prefix $base.default > /dev/null 2>&1
  python ../../scripts/popgen_stats.py $base.vcf --window 10000 --out-prefix $base.linkage --cm-per-mb $cmmb --ne $NE > /dev/null 2>&1
  python ../chr10/pixy_windows.py $base.vcf 10000 $base.pixy.tsv --biallelic
  rm -f $base.vcf
}
export -f run_one; export TD TAG NE N L THETA MEANLEN
for rho in 0 0.001 0.01 0.05; do for rep in 1 2 3 4 5 6 7 8; do echo "$rho $rep"; done; done | \
  xargs -P ${SLURM_CPUS_PER_TASK:-4} -n 2 bash -c 'run_one "$0" "$1"'
