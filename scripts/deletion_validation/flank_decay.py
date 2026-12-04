"""How fast does conditioning on a deletion fade at a linked, fully called site?

Two-locus coalescent (msprime, haploid, pair coalescence rate 1). Locus A
(position 0) carries the deletion: each replicate is weighted by the total
length of branches with exactly d descendants at A (the conditioning weight
F of the window model, by exchangeability over carrier sets). Locus B sits
at scaled recombination distance rho = 4 N r x (per-lineage rate rho / 2).
Reports g = E_del[G]/2 and q = E_del[P]/2 at B, per unit theta, with Monte
Carlo standard errors (ratio estimator), against the exact rho = 0 value
from the recursion and the unconditioned values (g = a_N, q = 1).

Usage: flank_decay.py N D REPS OUT_TSV
"""

import math
import sys
from pathlib import Path

import msprime
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.deletion_window import PAIR, SEG, single_deletion_moments  # noqa: E402

RHOS = [0.0, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0]


def tree_arrays(tree, n):
    nodes = [u for u in tree.nodes() if u != tree.root]
    length = np.array([tree.branch_length(u) for u in nodes])
    count = np.array([tree.num_samples(u) for u in nodes])
    return length, count


def run(n, d, rho, reps, seed):
    pw = 2 * np.arange(1, n) * (n - np.arange(1, n)) / (n * (n - 1))  # p_n(i), i = 1..n-1
    w_all, g_all, q_all = np.empty(reps), np.empty(reps), np.empty(reps)
    sims = msprime.sim_ancestry(samples=n, ploidy=1, population_size=1, sequence_length=1,
                                recombination_rate=rho / 2, discrete_genome=False,
                                num_replicates=reps, random_seed=seed)
    for r, ts in enumerate(sims):
        la, ca = tree_arrays(ts.first(), n)
        lb, cb = tree_arrays(ts.last(), n)
        w_all[r] = la[ca == d].sum()
        g_all[r] = lb.sum()
        q_all[r] = (lb * pw[cb - 1]).sum()
    out = []
    for x in (g_all, q_all):
        ratio = (w_all * x).sum() / w_all.sum()
        # Delta-method SE of a ratio of means.
        resid = w_all * (x - ratio)
        se = math.sqrt(resid.var(ddof=1) / reps) / w_all.mean()
        out += [ratio / 2, se / 2]
    return out


def main(n, d, reps, out):
    n, d, reps = int(n), int(d), int(reps)
    mean, _ = single_deletion_moments(n, d)
    exact_g, exact_q = mean[3 + SEG] / 2, mean[3 + PAIR] / 2  # type 1 = all called (outside)
    a_n = math.fsum(1 / i for i in range(1, n))
    with open(out, "w") as fh:
        fh.write("N\td\trho\tg\tg_se\tq\tq_se\tg_exact_rho0\tq_exact_rho0\tg_unconditioned\t"
                 "q_unconditioned\tg_frac_remaining\tq_frac_remaining\n")
        for k, rho in enumerate(RHOS):
            g, g_se, q, q_se = run(n, d, rho, reps, seed=1000 + k)
            fg = (g - a_n) / (exact_g - a_n)
            fq = (q - 1) / (exact_q - 1)
            fh.write(f"{n}\t{d}\t{rho}\t{g:.6f}\t{g_se:.6f}\t{q:.6f}\t{q_se:.6f}\t{exact_g:.6f}\t"
                     f"{exact_q:.6f}\t{a_n:.6f}\t1\t{fg:.3f}\t{fq:.3f}\n")
            print(f"N={n} d={d} rho={rho}: g={g:.4f}±{g_se:.4f} q={q:.4f}±{q_se:.4f} "
                  f"(rho0 exact g={exact_g:.4f} q={exact_q:.4f}; uncond g={a_n:.4f} q=1) "
                  f"remaining g {fg:.2f} q {fq:.2f}", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:5])
