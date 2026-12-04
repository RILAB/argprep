"""Mean ratio of each estimator to the true theta, by rho, with SE over replicates."""
import csv, glob, math, re, sys
from collections import defaultdict
tag, theta = sys.argv[1], float(sys.argv[2])
def num(v):
    try: return float(v)
    except (TypeError, ValueError): return math.nan
res = defaultdict(lambda: defaultdict(list))  # (rho, est, stat) -> rep -> values
for path in glob.glob(f"sim/{tag}/*.default.windows.tsv"):
    m = re.search(r"rho([0-9.e-]+)_rep(\d+)", path); rho, rep = m.group(1), m.group(2)
    base = path[: -len(".default.windows.tsv")]
    tables = {"default": f"{base}.default.windows.tsv", "linkage": f"{base}.linkage.windows.tsv"}
    for est, f in tables.items():
        for r in csv.DictReader(open(f), delimiter="\t"):
            res[(rho, est, "pi")][rep].append(num(r["pi"]) / theta)
            res[(rho, est, "theta_w")][rep].append(num(r["theta_w"]) / theta)
            res[(rho, est, "D")][rep].append(num(r["tajima_d"]))
    for r in csv.DictReader(open(f"{base}.pixy.tsv"), delimiter="\t"):
        res[(rho, "pixy", "pi")][rep].append(num(r["pixy_pi"]) / theta)
        res[(rho, "pixy", "theta_w")][rep].append(num(r["pixy_theta_w"]) / theta)
        res[(rho, "pixy", "D")][rep].append(num(r["pixy_tajima_d"]))
print("rho\testimator\tstat\tmean\tse_over_reps\treps\twindows_with_value")
for (rho, est, stat) in sorted(res, key=lambda k: (float(k[0]), k[1], k[2])):
    reps = res[(rho, est, stat)]
    means = [sum(v for v in vals if not math.isnan(v)) / max(1, sum(not math.isnan(v) for v in vals))
             for vals in reps.values()]
    n = sum(sum(not math.isnan(v) for v in vals) for vals in reps.values())
    mu = sum(means) / len(means)
    se = math.sqrt(sum((x - mu) ** 2 for x in means) / (len(means) - 1) / len(means)) if len(means) > 1 else math.nan
    print(f"{rho}\t{est}\t{stat}\t{mu:.4f}\t{se:.4f}\t{len(means)}\t{n}")
