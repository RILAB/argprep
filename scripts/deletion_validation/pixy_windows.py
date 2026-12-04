"""Pixy-style (v2.2.x, master) windowed pi, Watterson's theta and Tajima's D.

Reimplemented from pixy/calc.py (calc_pi, calc_watterson_theta,
calc_tajima_d, calc_tajima_d_stdev, _tajima_constants) for haploid calls.
Every missing call (any '.', whatever its MC cause) is missing data; there is
no structural-variant correction. Windows are aligned to position 1, as in
popgen_stats.py.
"""

import gzip
import math
import sys
from collections import defaultdict


def harmonic(n, power=1):
    return math.fsum(1 / i**power for i in range(1, n))


def tajima_sd(n, s):
    a1, a2 = harmonic(n), harmonic(n, 2)
    b1 = (n + 1) / (3 * (n - 1))
    b2 = 2 * (n * n + n + 3) / (9 * n * (n - 1))
    c1 = b1 - 1 / a1
    c2 = b2 - (n + 2) / (a1 * n) + a2 / a1**2
    e1, e2 = c1 / a1, c2 / (a1**2 + a2)
    return math.sqrt(e1 * s + e2 * s * (s - 1))


def main(path, window, out, biallelic_only=False):
    acc = defaultdict(lambda: [0.0, 0.0, 0.0, 0.0, 0, 0, 0])
    # diffs, comps, raw_pi (sum of per-site pi), raw_theta, num_sites, allele_total, mutations
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            fields = line.rstrip("\n").split("\t")
            counts = defaultdict(int)
            for call in fields[9:]:
                gt = call.split(":", 1)[0]
                if gt != ".":
                    counts[gt] += 1
            n = sum(counts.values())
            if n == 0 or (biallelic_only and len(counts) > 2):
                continue
            a = acc[(int(fields[1]) - 1) // window]
            comps = n * (n - 1) / 2
            diffs = (n * n - sum(c * c for c in counts.values())) / 2
            a[0] += diffs
            a[1] += comps
            if comps:
                a[2] += diffs / comps
            k = len(counts)
            if k > 1:
                a[3] += (k - 1) / harmonic(n)
                a[6] += k - 1
            a[4] += 1
            a[5] += n
    with open(out, "w") as fh:
        fh.write("start\tend\tpixy_sites\tpixy_pi\tpixy_theta_w\tpixy_tajima_d\tpixy_mean_n\n")
        for index in sorted(acc):
            diffs, comps, raw_pi, raw_theta, sites, total, s = acc[index]
            pi = diffs / comps if comps else float("nan")
            theta = raw_theta / sites
            n = int(round(total / sites))
            d = float("nan")
            if s > 0 and n >= 2:
                sd = tajima_sd(n, s)
                if sd > 0:
                    d = (raw_pi - raw_theta) / sd
            fh.write(f"{index * window + 1}\t{(index + 1) * window}\t{sites}\t{pi}\t{theta}\t{d}\t{total / sites}\n")


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), sys.argv[3], biallelic_only="--biallelic" in sys.argv[4:])
