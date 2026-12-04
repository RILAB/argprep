"""Expected SFS at a site linked to one deletion, with recombination.

A site outside a deletion, but linked to it, has a spectrum that depends on
the deletion: the deletion's carriers form a clade of the tree at the deletion
locus, and at recombination distance 0 also at the site. With complete linkage
the expected spectrum is the "flanking" spectrum of Ferretti et al. (2018,
eq. 13), whose five components (strictly nested, co-occurring, enclosing,
complementary, strictly disjoint) also fix how many carriers and non-carriers
lie below each branch. Thinning those branches to the samples called at the
site gives its expected segregating length and pairwise difference.

With recombination the conditioning fades. Between the exact values at full
linkage and the unconditioned values (a_n and 1), the expectation is
interpolated with a decay factor f(rho) estimated by two-locus coalescent
simulation (see `simulate_decay`), where rho = 4 Ne r is the scaled
recombination distance between the site and the deletion.

Units: per unit theta, g = E[sum of segregating branch length]/2 and
q = E[sum of branch length * p_n(i)]/2, so unconditioned g = a_n and q = 1.
"""

import argparse
import bisect
import gzip
import math
from functools import lru_cache
from pathlib import Path

import numpy as np


def harmonic(n):
    return math.fsum(1 / i for i in range(1, n))


@lru_cache(maxsize=None)
def _beta(n):
    """Fu's beta_n(i) for i = 1..n (index 0 unused), with beta_n(n) = 0."""
    a = [0.0] * (n + 2)
    for i in range(2, n + 2):
        a[i] = a[i - 1] + 1 / (i - 1)
    beta = [0.0] * (n + 2)
    for i in range(1, n):
        beta[i] = 2 * n / ((n - i + 1) * (n - i)) * (a[n + 1] - a[i]) - 2 / (n - i)
    return beta


@lru_cache(maxsize=None)
def branch_classes(total, carriers):
    """Expected branch length per unit theta by (carrier, non-carrier) descendants.

    Full sample of `total` haplotypes, `carriers` of which carry a deletion that
    is completely linked to the site. Returns {(j, h): value} with value =
    E[length of branches with j carrier and h non-carrier descendants] / 2.
    """
    n, l = total, carriers
    if not 1 <= l <= n - 1:
        raise ValueError("need 1 <= carriers <= total - 1")
    beta = _beta(n)
    a_n = harmonic(n)
    out = {}

    def add(key, value):
        out[key] = out.get(key, 0.0) + value

    for k in range(1, n):
        if k < l:  # strictly nested: below the carrier clade
            add((k, 0), l * (beta[k] - beta[k + 1]) / 2)
        if k == l:  # co-occurring: the carrier clade's own branch
            add((l, 0), l * beta[l])
        if k > l:  # enclosing: all carriers and k - l non-carriers
            add((l, k - l), l * (beta[l] - beta[l + 1]) / 2)
        if k == n - l:  # complementary: exactly the non-carriers
            add((0, n - l), l * ((a_n - harmonic(k)) / (n - k) + (a_n - harmonic(l)) / (n - l)
                                 - (beta[k] + beta[l]) / 2))
        if k + l < n:  # strictly disjoint: non-carriers only
            add((0, k), 1 / k - l * (beta[k] - beta[k + 1] + beta[l] - beta[l + 1]) / 2)
    return out


def _hypergeom(population, successes, draws):
    """P(X = x) for x = 0..draws when drawing without replacement."""
    x = np.arange(draws + 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        out = np.array([math.comb(successes, i) * math.comb(population - successes, draws - i)
                        for i in x], dtype=float)
    return out / math.comb(population, draws)


@lru_cache(maxsize=None)
def linked_expected(total, carriers, called_carriers, called_others):
    """(g, q) at full linkage for a site with the given called carriers and non-carriers."""
    called = called_carriers + called_others
    if called < 2:
        raise ValueError("need at least two called haplotypes")
    g = q = 0.0
    for (j, h), value in branch_classes(total, carriers).items():
        pa = _hypergeom(carriers, j, called_carriers)
        pb = _hypergeom(total - carriers, h, called_others)
        joint = np.convolve(pa, pb)  # distribution of called descendants a + b
        i = np.arange(len(joint))
        inner = (i > 0) & (i < called)
        g += value * joint[inner].sum()
        q += value * (joint[inner] * 2 * i[inner] * (called - i[inner])
                      / (called * (called - 1))).sum()
    return g, q



@lru_cache(maxsize=1 << 14)
def absent_expected(called, cover_rate):
    """(g, q) for a site with `called` haplotypes and no deletion over it.

    Deletions covering a site arise at `cover_rate` per unit branch length
    (lambda). A site without dots had none on the tree of its called samples,
    which weights the genealogy by exp(-lambda L), L the total branch length.
    That tilt keeps the topology and speeds up the epoch with k lineages from
    rate C(k,2) to C(k,2) + lambda k, so with Griffiths' expected number of
    lineages at level k that subtend i samples,
    E[length with i descendants] = sum_k k C(n-i-1, k-2) / C(n-1, k-1) / (C(k,2) + lambda k).
    At lambda = 0 this is 2/i, so (g, q) = (a_n, 1).
    """
    n, lam = called, cover_rate
    g = q = 0.0
    for i in range(1, n):
        length = math.fsum(k * math.comb(n - i - 1, k - 2) / math.comb(n - 1, k - 1)
                           / (k * (k - 1) / 2 + lam * k)
                           for k in range(2, n - i + 2))
        g += length / 2
        q += length / 2 * 2 * i * (n - i) / (n * (n - 1))
    return g, q


def no_dot_probability(haplotypes, cover_rate):
    """P(no deletion covers a site) = E[exp(-lambda L)] for `haplotypes` lineages."""
    return math.prod((k * (k - 1) / 2) / (k * (k - 1) / 2 + cover_rate * k)
                     for k in range(2, haplotypes + 1))


def estimate_cover_rate(no_dot_fraction, haplotypes, upper=100.0):
    """Solve no_dot_probability(haplotypes, lambda) = no_dot_fraction for lambda."""
    if haplotypes < 2 or no_dot_fraction >= 1:
        return 0.0
    if no_dot_fraction <= no_dot_probability(haplotypes, upper):
        return upper
    lo, hi = 0.0, upper
    for _ in range(100):
        mid = (lo + hi) / 2
        if no_dot_probability(haplotypes, mid) > no_dot_fraction:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


DEFAULT_RHOS = tuple([0.0] + [float(x) for x in np.logspace(-2, math.log10(300), 22)])


def _isotonic_decreasing(values):
    """Least-squares non-increasing fit (pool-adjacent-violators), clipped to [0, 1]."""
    blocks = []  # (mean, size)
    for v in np.clip(values, 0.0, 1.0):
        blocks.append([v, 1])
        while len(blocks) > 1 and blocks[-2][0] < blocks[-1][0]:
            m2, s2 = blocks.pop()
            m1, s1 = blocks.pop()
            blocks.append([(m1 * s1 + m2 * s2) / (s1 + s2), s1 + s2])
    return np.concatenate([[m] * s for m, s in blocks])


def simulate_decay(total, rhos=DEFAULT_RHOS, reps=20000, seed=1):
    """Decay factors f_seg[d, k], f_pair[d, k] for d = 1..total-1 at rhos[k].

    Coalescent with recombination (haploid, pair coalescence rate 1) along a
    sequence whose coordinate is the scaled recombination distance rho = 4 Ne r
    from the deletion locus at position 0 (per-lineage rate rho/2 per unit).
    Each replicate gives the trees at every rho at once. It is weighted by the
    length of branches with d descendants at the deletion locus. The linked
    site's moments are the exact full-linkage values plus the weighted mean of
    (site - deletion locus), a control variate that is exact at rho = 0. f is
    the fraction of the full-linkage excess over the unconditioned value that
    remains, made non-increasing in rho and clipped to [0, 1].
    """
    import msprime  # only needed to build the table

    n = total
    rhos = np.asarray(rhos, dtype=float)
    if rhos[0] != 0 or np.any(np.diff(rhos) <= 0):
        raise ValueError("rhos must start at 0 and increase")
    count = np.arange(1, n)
    pair = 2 * count * (n - count) / (n * (n - 1))
    a_n = harmonic(n)
    exact = np.array([linked_expected(n, d, d, n - d) for d in range(1, n)])  # (n-1, 2)
    eps = 1e-9
    length = rhos[-1] + 1.0
    edges = [0.0]
    for x in rhos:
        if x > edges[-1]:
            edges.append(float(x))
        edges.append(float(x) + eps)
    edges.append(length)
    starts = {x: i for i, x in enumerate(edges[:-1])}
    columns = [starts[float(x)] for x in rhos]
    weights = np.zeros(n - 1)
    sums = np.zeros((len(rhos), n - 1, 2))
    sims = msprime.sim_ancestry(samples=n, ploidy=1, population_size=1, sequence_length=length,
                                recombination_rate=0.5, discrete_genome=False,
                                num_replicates=reps, random_seed=seed)
    for ts in sims:
        afs = ts.allele_frequency_spectrum(mode="branch", polarised=True, windows=edges)
        at = afs[columns, 1:n]  # (len(rhos), n-1)
        w = at[0]  # weights for every d at the deletion locus
        diff_seg = at.sum(axis=1) - at[0].sum()
        diff_pair = (at - at[0]) @ pair
        weights += w
        sums[:, :, 0] += diff_seg[:, None] * w[None, :]
        sums[:, :, 1] += diff_pair[:, None] * w[None, :]
    estimate = exact[None, :, :] + sums / weights[None, :, None] / 2
    excess = exact - np.array([a_n, 1.0])
    with np.errstate(divide="ignore", invalid="ignore"):
        f = np.where(excess[None] != 0, (estimate - [a_n, 1.0]) / excess[None], 0.0)
    f = np.transpose(f, (2, 1, 0))  # (2, n-1, len(rhos))
    for which in range(2):
        for d in range(n - 1):
            f[which, d] = _isotonic_decreasing(f[which, d])
    return rhos, f[0], f[1]


TABLE_PATH = Path(__file__).resolve().parent / "data" / "linkage_decay.tsv.gz"
TABLE_COLUMNS = ("haplotypes", "carriers", "rho", "f_seg", "f_pair")


def _build_one(task):
    total, reps, seed = task
    rhos, f_seg, f_pair = simulate_decay(total, reps=reps, seed=seed)
    return total, rhos, f_seg, f_pair


def build_table(path, n_min, n_max, reps, jobs):
    """Simulate decay factors for n_min..n_max haplotypes and write them as TSV (gzip)."""
    import multiprocessing

    tasks = [(n, reps, 1000 + n) for n in range(n_max, n_min - 1, -1)]
    with multiprocessing.get_context("fork").Pool(jobs) as pool:
        results = sorted(pool.imap_unordered(_build_one, tasks), key=lambda r: r[0])
    with gzip.open(path, "wt") as out:
        out.write(f"# Linkage decay of deletion conditioning; {reps} replicates per haplotype count.\n")
        out.write("\t".join(TABLE_COLUMNS) + "\n")
        for total, rhos, f_seg, f_pair in results:
            for d in range(1, total):
                for k, rho in enumerate(rhos):
                    out.write(f"{total}\t{d}\t{rho:.6g}\t{f_seg[d - 1, k]:.4f}\t{f_pair[d - 1, k]:.4f}\n")


class DecayTable:
    """Decay factors f(rho) by haplotype and carrier count, read from the shipped table."""

    def __init__(self, path=TABLE_PATH):
        rows = {}
        with gzip.open(path, "rt") as handle:
            for line in handle:
                if line.startswith("#") or line.startswith(TABLE_COLUMNS[0]):
                    continue
                total, carriers, rho, f_seg, f_pair = line.split("\t")
                rows.setdefault(int(total), []).append(
                    (int(carriers), float(rho), float(f_seg), float(f_pair)))
        self.tables = {}
        for total, entries in rows.items():
            rhos = np.array(sorted({rho for _, rho, _, _ in entries}))
            seg = np.zeros((total - 1, len(rhos)))
            pair = np.zeros((total - 1, len(rhos)))
            index = {rho: k for k, rho in enumerate(rhos)}
            for carriers, rho, f_seg, f_pair in entries:
                seg[carriers - 1, index[rho]] = f_seg
                pair[carriers - 1, index[rho]] = f_pair
            self.tables[total] = (rhos, seg, pair)

    def haplotypes(self):
        return sorted(self.tables)

    def __call__(self, total, carriers, rho):
        """(f_seg, f_pair) at scaled distance rho; 0 beyond the simulated range."""
        if total not in self.tables:
            raise ValueError(f"no linkage-decay table for {total} haplotypes "
                             f"(available: {min(self.tables)}-{max(self.tables)})")
        rhos, seg, pair = self.tables[total]
        if rho >= rhos[-1]:
            return 0.0, 0.0
        # Interpolate in log(rho) above the first positive grid point, linearly below it.
        x = np.log(rhos[1:])
        if rho <= rhos[1]:
            t = rho / rhos[1]
            return ((1 - t) * seg[carriers - 1, 0] + t * seg[carriers - 1, 1],
                    (1 - t) * pair[carriers - 1, 0] + t * pair[carriers - 1, 1])
        lr = math.log(rho)
        return (float(np.interp(lr, x, seg[carriers - 1, 1:])),
                float(np.interp(lr, x, pair[carriers - 1, 1:])))



class GeneticMap:
    """Position -> cM, from a map table (chrom, bp, cM) or a constant rate in cM/Mb.

    Between map points the position is interpolated linearly; beyond the first
    or last point of a contig it is extrapolated at that contig's average rate.
    """

    def __init__(self, path=None, cm_per_mb=None):
        if (path is None) == (cm_per_mb is None):
            raise ValueError("give exactly one of a genetic map or a constant cM/Mb rate")
        if cm_per_mb is not None and not cm_per_mb >= 0:
            raise ValueError("--cm-per-mb must be non-negative")
        self.rate = None if cm_per_mb is None else cm_per_mb / 1e6
        self.maps = {}
        if path is not None:
            self._read(path)

    def _read(self, path):
        opener = gzip.open if str(path).endswith(".gz") else open
        points = {}
        with opener(path, "rt") as handle:
            for number, line in enumerate(handle, 1):
                fields = line.split()
                if not fields or fields[0].startswith("#"):
                    continue
                if len(fields) < 3:
                    raise ValueError(f"{path}:{number}: expected chrom, position (bp), cM")
                try:
                    pos, cm = int(fields[1]), float(fields[2])
                except ValueError:
                    if number == 1 or not points:
                        continue  # header
                    raise ValueError(f"{path}:{number}: expected chrom, position (bp), cM") from None
                points.setdefault(fields[0], []).append((pos, cm))
        for chrom, rows in points.items():
            positions = [r[0] for r in rows]
            cms = [r[1] for r in rows]
            if len(rows) < 2:
                raise ValueError(f"{path}: contig {chrom} needs at least two map points")
            if any(b <= a for a, b in zip(positions, positions[1:])):
                raise ValueError(f"{path}: positions for {chrom} must increase")
            if any(b < a for a, b in zip(cms, cms[1:])):
                raise ValueError(f"{path}: cM for {chrom} must not decrease")
            rate = (cms[-1] - cms[0]) / (positions[-1] - positions[0])
            self.maps[chrom] = (positions, cms, rate)

    def check(self, chrom):
        if self.rate is None and chrom not in self.maps:
            raise ValueError(f"contig {chrom} is not in the genetic map")

    def cm(self, chrom, pos):
        if self.rate is not None:
            return pos * self.rate
        positions, cms, rate = self.maps[chrom]
        if pos <= positions[0]:
            return cms[0] - (positions[0] - pos) * rate
        if pos >= positions[-1]:
            return cms[-1] + (pos - positions[-1]) * rate
        i = bisect.bisect_right(positions, pos)
        x0, x1, y0, y1 = positions[i - 1], positions[i], cms[i - 1], cms[i]
        return y0 + (y1 - y0) * (pos - x0) / (x1 - x0)


@lru_cache(maxsize=1 << 16)
def _bits(mask, char):
    """Integer bitmask of the positions of `char` in a call mask."""
    return int(mask.translate({ord(c): "1" if c == char else "0" for c in "c.N"}), 2)


class LinkageModel:
    """Expected (g, q) for a site conditioned on its nearest deletion, by map distance."""

    def __init__(self, genetic_map, ne, haplotypes, table=None, absence=True):
        if not ne > 0:
            raise ValueError("--ne must be positive")
        self.map = genetic_map
        self.absence = absence
        self.ne = ne
        self.haplotypes = haplotypes
        self.table = table if table is not None else DecayTable()
        if haplotypes not in self.table.tables:
            available = self.table.haplotypes()
            raise ValueError(f"no linkage-decay table for {haplotypes} haplotypes "
                             f"(available: {available[0]}-{available[-1]}); build one with "
                             "scripts/linked_deletion.py --n-min N --n-max N")
        self.rho_max = float(self.table.tables[haplotypes][0][-1])

    def rho(self, cm_a, cm_b):
        """Scaled recombination distance 4 Ne r, with r in Morgans."""
        return 4 * self.ne * abs(cm_a - cm_b) / 100

    def site(self, cm, mask, left, right):
        """(g, q) for a site without dots; `left`/`right` are (cM, dot mask) or None."""
        called = mask.count("c")
        a_n = harmonic(called)
        best = None
        for neighbour in (left, right):
            if neighbour is not None:
                rho = self.rho(cm, neighbour[0])
                if best is None or rho < best[0]:
                    best = (rho, neighbour[1])
        if best is None:
            return a_n, 1.0
        rho, dot_mask = best
        carriers_bits = _bits(dot_mask, ".")
        carriers = carriers_bits.bit_count()
        total = self.haplotypes
        if not 1 <= carriers <= total - 1:
            return a_n, 1.0
        f_seg, f_pair = self.table(total, carriers, rho)
        if f_seg == 0 and f_pair == 0:
            return a_n, 1.0
        called_carriers = (_bits(mask, "c") & carriers_bits).bit_count()
        g0, q0 = linked_expected(total, carriers, called_carriers, called - called_carriers)
        return a_n + f_seg * (g0 - a_n), 1.0 + f_pair * (q0 - 1.0)


def main():
    parser = argparse.ArgumentParser(description="Build the linkage-decay table by simulation.")
    parser.add_argument("--out", type=Path, default=TABLE_PATH)
    parser.add_argument("--n-min", type=int, default=3)
    parser.add_argument("--n-max", type=int, default=64)
    parser.add_argument("--reps", type=int, default=100_000)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    build_table(args.out, args.n_min, args.n_max, args.reps, args.jobs)


if __name__ == "__main__":
    main()
