"""Simulate all-sites VCFs with recombination, SNPs and neutral deletions.

Usage: simulate_validation.py OUT_VCF N LENGTH THETA RHO THETA_DEL MEAN_DEL_LEN NE SEED

Haploid samples from a diploid population of size NE (msprime ploidy=1 with
population_size = 2 NE, so pair coalescence time is in units of 2 NE
generations). THETA, RHO and THETA_DEL are per bp, scaled as 4 NE x rate.
SNPs: binary mutations at rate THETA/(4 NE). Deletions: mutations at rate
THETA_DEL/(4 NE) on the same trees; the carriers (samples below the branch at
the deletion's start) lack sequence for a geometric length with mean
MEAN_DEL_LEN, written as '.' (overlapping deletions merge). Prints the
fraction of calls and of sites with dots.
"""

import sys

import msprime
import numpy as np


def main(out, n, length, theta, rho, theta_del, mean_len, ne, seed):
    n, length, ne, seed = int(n), int(length), float(ne), int(seed)
    theta, rho, theta_del, mean_len = map(float, (theta, rho, theta_del, mean_len))
    ts = msprime.sim_ancestry(samples=n, ploidy=1, population_size=2 * ne,
                              sequence_length=length, recombination_rate=rho / (4 * ne),
                              random_seed=seed)
    geno = np.zeros((length, n), dtype=np.uint8)  # 0 ref, 1 alt, 2 deleted
    snps = msprime.sim_mutations(ts, rate=theta / (4 * ne), model=msprime.BinaryMutationModel(),
                                 random_seed=seed + 1)
    for var in snps.variants():
        geno[int(var.site.position)] = var.genotypes.astype(np.uint8)
    dels = msprime.sim_mutations(ts, rate=theta_del / (4 * ne),
                                 model=msprime.BinaryMutationModel(), random_seed=seed + 2)
    rng = np.random.default_rng(seed + 3)
    events = 0
    for var in dels.variants():
        carriers = var.genotypes.astype(bool)
        if not carriers.any() or carriers.all():
            continue
        start = int(var.site.position)
        stop = min(length, start + int(rng.geometric(1 / mean_len)))
        block = geno[start:stop]
        block[:, carriers] = 2
        events += 1
    chars = np.array(["0", "1", "."])
    with open(out, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                 + "\t".join(f"s{i}" for i in range(n)) + "\n")
        text = chars[geno]
        for pos in range(length):
            row = text[pos]
            alt = "C" if (geno[pos] == 1).any() else "."
            fh.write(f"sim\t{pos + 1}\t.\tA\t{alt}\t.\tPASS\t.\tGT\t" + "\t".join(row) + "\n")
    dotted = (geno == 2)
    # Full-data diversity (before masking) at sites with and without dots.
    alt = np.zeros(length)
    for var in snps.variants():
        alt[int(var.site.position)] = var.genotypes.sum()
    site_pi = 2 * alt * (n - alt) / (n * (n - 1))
    has_dot = dotted.any(axis=1)
    with open(out + ".truth.tsv", "w") as fh:
        fh.write("sites_dotted\tsites_undotted\tpi_sum_dotted\tpi_sum_undotted\n")
        fh.write(f"{has_dot.sum()}\t{(~has_dot).sum()}\t{site_pi[has_dot].sum()}\t{site_pi[~has_dot].sum()}\n")
    print(f"{out}: trees {ts.num_trees}, SNP sites {snps.num_sites}, deletion events {events}, "
          f"calls deleted {dotted.mean():.4f}, sites with dots {dotted.any(axis=1).mean():.4f}")


if __name__ == "__main__":
    main(*sys.argv[1:10])
