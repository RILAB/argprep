#!/bin/bash
# Single-tree (rho=0) replicates: full-data pi at sites with vs without dots.
set -euo pipefail
TD=$1; TAG=$2; REPS=$3; RHO=${4:-0}
mkdir -p sim/$TAG
one() { python simulate_validation.py sim/$TAG/r$1.vcf 20 100000 0.01 $RHO $TD 200 10000 $(( $1 * 7 + 3 )) > /dev/null; rm -f sim/$TAG/r$1.vcf; }
export -f one; export TD TAG RHO
seq 1 $REPS | xargs -P ${SLURM_CPUS_PER_TASK:-4} -I{} bash -c 'one {}'
python - "$TAG" <<'PY'
import glob, sys, math
rows = [list(map(float, open(f).read().split("\n")[1].split("\t"))) for f in glob.glob(f"sim/{sys.argv[1]}/*.truth.tsv")]
def stat(i, j):
    vals = [r[j] / r[i] / 0.01 for r in rows if r[i] > 0]
    m = sum(vals) / len(vals); se = math.sqrt(sum((v - m) ** 2 for v in vals) / (len(vals) - 1) / len(vals))
    return m, se, len(vals)
tot = [ (r[2] + r[3]) / (r[0] + r[1]) / 0.01 for r in rows]
m = sum(tot)/len(tot); se = math.sqrt(sum((v-m)**2 for v in tot)/(len(tot)-1)/len(tot))
print(f"{sys.argv[1]}: all sites pi/theta {m:.3f} ± {se:.3f}; dotted sites {stat(0, 2)[0]:.3f} ± {stat(0, 2)[1]:.3f}; "
      f"undotted sites {stat(1, 3)[0]:.3f} ± {stat(1, 3)[1]:.3f}; mean fraction dotted {sum(r[0]/(r[0]+r[1]) for r in rows)/len(rows):.3f}; reps {len(rows)}")
PY
