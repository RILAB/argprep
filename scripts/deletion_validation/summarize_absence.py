import csv, glob, math, sys
from collections import defaultdict
rows = [r for f in glob.glob(sys.argv[1]) if not f.endswith(".truth.tsv") for r in csv.DictReader(open(f), delimiter="\t")]
agg = defaultdict(lambda: defaultdict(list))
for r in rows:
    for k in ("pi_ratio", "theta_ratio", "mean_D"):
        agg[(float(r["rho"]), r["variant"])][k].append(float(r[k]))
print("rho\tvariant\treps\tpi/theta (se)\ttheta_W/theta (se)\tmean D (se)")
for key in sorted(agg):
    cells = []
    for k in ("pi_ratio", "theta_ratio", "mean_D"):
        v = [x for x in agg[key][k] if not math.isnan(x)]
        m = sum(v) / len(v) if v else math.nan
        se = math.sqrt(sum((x - m) ** 2 for x in v) / (len(v) - 1) / len(v)) if len(v) > 1 else math.nan
        cells.append(f"{m:.3f} ({se:.3f})")
    print(f"{key[0]}\t{key[1]}\t{len(agg[key]['pi_ratio'])}\t" + "\t".join(cells))
