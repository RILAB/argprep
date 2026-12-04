# Population-genetic methods

[Back to the main README](../README.md) · [Using `popgen_stats.py`](popgen_stats.md)

## Estimators

`popgen_stats.py` follows pixy (Korunes and Samuk 2021) and its corrected
$\hat\theta_W$ and Tajima's $D$ (Bailey et al. 2025; pixy 2.2.2 and later). Every
missing call is missing data. The formulas below are for a window with $L$
analyzed sites (invariant or biallelic, at least two calls). Site $i$ has $n_i$
calls, of which $k_i$ carry the minor allele, and $a_n=\sum_{j=1}^{n-1}1/j$.

- **Nucleotide diversity** is pairwise differences over pairwise comparisons,
  each summed over the window:
  $$\hat\pi=\frac{\sum_i k_i(n_i-k_i)}{\sum_i \binom{n_i}{2}}.$$
- **Watterson's $\theta$** is the mean of each site's own estimate:
  $$\hat\theta_W=\frac{1}{L}\sum_{i\,\text{segregating}}\frac{1}{a_{n_i}}.$$
- **Tajima's $D$** is
  $$D=\frac{\sum_i \pi_i-\sum_{i\,\text{seg.}}1/a_{n_i}}{\sqrt{e_1S+e_2S(S-1)}},$$
  where $\pi_i=k_i(n_i-k_i)/\binom{n_i}{2}$ is the per-site diversity and $S$ is
  the number of segregating sites. The constants $e_1, e_2$ are Tajima's (1989),
  evaluated at $n$, the window's mean call count rounded to an integer. $D$ is
  `NA` when there are no segregating sites.

With no missing data these reduce to the classical estimators; the tests check
them against `tskit`.

## Known bias from deletions

Treating deletions as missing data biases these estimators. In carriers of a
polymorphic deletion, the deleted sequence appears as missing calls, and that
missingness depends on the genealogy. Pixy's estimators assume missingness that
is independent of the genealogy, so their expectations shift.
[Ramos-Onsins et al. (2026)](https://doi.org/10.64898/2026.02.26.708357) describe
this bias for neutral polymorphic structural variants. Ferretti et al. (2012)
give the general missing-data theory behind it.

We measured the size of the bias in msprime simulations. Each run had 20
haplotypes, recombination, and neutral deletions that left at least one missing
call at about 30% of sites. We compared pixy-style estimates on the masked data
with the same estimates on the unmasked data (same trees and SNPs).

| Statistic | Change from masking |
|---|---|
| $\hat\pi$ | about 5% low |
| $\hat\theta_W$ | about 9% low |
| Mean Tajima's $D$ | about 0.02 lower |

A deletion-aware correction removed most of the bias in those simulations. It
failed on real maize/teosinte data, however: there most sites carry dots, and
most of the dots do not behave like neutral deletions on a single tree. The
pipeline therefore reports pixy's estimators.

## The deletion-aware correction (archived)

The correction code is preserved at git tag `deletion-correction-archive`:
- the conditional-spectrum correction of Ramos-Onsins et al. (2026);
- the window-level deletion model;
- the linkage-decay and "absence" extensions;
- their tests and simulation scripts.

The mathematics and the evaluation stay in the repository:
- [`popgen_derivations.pdf`](popgen_derivations.pdf) (source:
  [`popgen_derivations.tex`](popgen_derivations.tex)): the derivations and an
  application to maize/teosinte chromosome 10;
- [`absence_explainer.pdf`](absence_explainer.pdf) (source:
  [`absence_explainer.tex`](absence_explainer.tex)): why sites without dots
  matter, the simulation results, and why the correction breaks on real data.

To build on it, check out the tag: `git checkout deletion-correction-archive`.

## References

- Bailey N, Stevison L, Samuk K (2025) Correcting for bias in estimates of
  $\theta_W$ and Tajima's $D$ from missing data in next-generation sequencing.
  *Mol Ecol Resour* 25:e14104. <https://doi.org/10.1111/1755-0998.14104>
- Ferretti L, Raineri E, Ramos-Onsins S (2012) Neutrality tests for sequences
  with missing data. *Genetics* 191:1397–1401.
  <https://doi.org/10.1534/genetics.112.139949>
- Korunes KL, Samuk K (2021) pixy: Unbiased estimation of nucleotide diversity
  and divergence in the presence of missing data. *Mol Ecol Resour*
  21:1359–1368. <https://doi.org/10.1111/1755-0998.13326>
- Ramos-Onsins SE, Ross-Ibarra J, Cáceres M, Ferretti L (2026) Bias in
  diversity estimators and neutrality tests induced by neutral polymorphic
  structural variants. bioRxiv. <https://doi.org/10.64898/2026.02.26.708357>
- Tajima F (1989) Statistical method for testing the neutral mutation
  hypothesis by DNA polymorphism. *Genetics* 123:585–595.
