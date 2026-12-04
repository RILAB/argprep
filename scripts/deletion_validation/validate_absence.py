"""Compare estimator variants on simulated VCFs (pi/theta and theta_W/theta).

Usage: validate_absence.py OUT_TSV RHO REP [THETA_DEL]
Simulates one 500 kb replicate (N=20, theta=0.01), then runs popgen_stats
variants through summarize_files. Writes one row per variant with the mean
over 10 kb windows.
"""
import math
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.linked_deletion import GeneticMap  # noqa: E402
from scripts.popgen_stats import summarize_files  # noqa: E402

out, rho, rep = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
theta_del = sys.argv[4] if len(sys.argv) > 4 else "0.0005"
mean_len = sys.argv[5] if len(sys.argv) > 5 else "200"
NE, THETA = 10000, 0.01
vcf = Path(out).with_suffix(".vcf")
subprocess.run([sys.executable, str(Path(__file__).with_name("simulate_validation.py")), str(vcf),
                "20", "500000", str(THETA), str(rho), theta_del, mean_len, str(NE), str(rep * 100 + 7)],
               check=True, stdout=subprocess.DEVNULL)
cm_per_mb = rho * 1e8 / (4 * NE)
variants = {
    "default": dict(),
    "linkage": dict(genetic_map=GeneticMap(cm_per_mb=cm_per_mb), ne=NE, absence=False),
    "linkage_absence": dict(genetic_map=GeneticMap(cm_per_mb=cm_per_mb), ne=NE, absence=True),
    "persite": dict(genetic_map=GeneticMap(cm_per_mb=1e6), ne=NE, absence=False),
    "persite_absence": dict(genetic_map=GeneticMap(cm_per_mb=1e6), ne=NE, absence=True),
}
with open(out, "w") as fh:
    fh.write("rho\trep\tvariant\tpi_ratio\ttheta_ratio\tmean_D\twindows\n")
    for name, kwargs in variants.items():
        _, _, rows = summarize_files([vcf], window=10000, **kwargs)
        pis = [r["pi"] / THETA for r in rows if r["pi"] is not None]
        ths = [r["theta_w"] / THETA for r in rows if r["theta_w"] is not None]
        ds = [r["tajima_d"] for r in rows if r["tajima_d"] is not None]
        fh.write(f"{rho}\t{rep}\t{name}\t{sum(pis)/len(pis):.5f}\t{sum(ths)/len(ths):.5f}\t"
                 f"{(sum(ds)/len(ds)) if ds else math.nan:.4f}\t{len(rows)}\n")
vcf.unlink()
