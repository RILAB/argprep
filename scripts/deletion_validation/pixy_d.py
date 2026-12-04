"""Pixy-style pi, theta_W, D on the abs5 simulations (same seeds), masked and unmasked.

Usage: pixy_d.py RHO REP OUTDIR. Rebuilds the replicate validate_absence.py used
(N=20, 500 kb, theta=0.01, theta_del=0.02, mean length 5, Ne=1e4, seed rep*100+7),
plus a control with theta_del=0 (same genealogy and SNPs, nothing masked).
"""
import csv, math, subprocess, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
rho, rep, outdir = sys.argv[1], int(sys.argv[2]), Path(sys.argv[3])
with open(outdir / f"r{rho}_{rep}.tsv", "w") as out:
    out.write("rho\trep\tdata\tpi_ratio\ttheta_ratio\tmean_D\twindows_D\n")
    for label, tdel in (("masked", "0.02"), ("full", "0")):
        vcf = outdir / f"r{rho}_{rep}_{label}.vcf"
        subprocess.run([sys.executable, str(HERE / "simulate_validation.py"), str(vcf), "20", "500000",
                        "0.01", rho, tdel, "5", "10000", str(rep * 100 + 7)], check=True, stdout=subprocess.DEVNULL)
        tsv = vcf.with_suffix(".pixy.tsv")
        subprocess.run([sys.executable, str(HERE / "pixy_windows.py"), str(vcf), "10000", str(tsv)], check=True)
        rows = list(csv.DictReader(open(tsv), delimiter="\t"))
        pis = [float(r["pixy_pi"]) / 0.01 for r in rows]
        ths = [float(r["pixy_theta_w"]) / 0.01 for r in rows]
        ds = [float(r["pixy_tajima_d"]) for r in rows if not math.isnan(float(r["pixy_tajima_d"]))]
        out.write(f"{rho}\t{rep}\t{label}\t{sum(pis)/len(pis):.5f}\t{sum(ths)/len(ths):.5f}\t{sum(ds)/len(ds):.4f}\t{len(ds)}\n")
        vcf.unlink(); Path(str(vcf) + ".truth.tsv").unlink(missing_ok=True)
