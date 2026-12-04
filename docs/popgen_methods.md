# Population-genetic methods

These methods are implemented in [`scripts/popgen_stats.py`](../scripts/popgen_stats.py).
See the [`popgen_stats.py` guide](popgen_stats.md) for command examples and input requirements.

## Missing calls: deletions and `N`

Every missing call is either a *dot* (structural absence, which enters the
deletion model) or an `N` (ordinary missingness, independent of the genealogy).
ARGprep writes a missing call as `GT=.` with its cause in the `MC` field:
`.:G` for a gap inside an alignment block, `.:U` for a position no alignment
covers, and `.:N` for an unknown or quality-masked base. Records with no
missing call keep `FORMAT=GT`. By default `.:G`, `.:U`, and dots without `MC`
(VCFs written before the field existed) are dots, and `.:N` and a literal `N`
genotype are `N`. With `--unaligned-as-missing`, only `.:G` is a dot, and
`.:U` and dots without `MC` become `N`. With `--fasta`, `-` is a dot and any
character other than `A/C/G/T` is `N`. Below, "dots" and "carriers" refer to
calls classified as dots.

The flag changes the statistical treatment of retained calls. The upstream
site filters and the observed SFS are the same in both modes. To distinguish
the causes of missing calls in older VCFs, regenerate them from the MAFs.

## Diversity corrections

At each analyzed position $x$, let $n_x$ be the
number of called haplotypes and $d_x$ the number of dots. Let $s_x$ and $q_x$ be
the expected segregating-site indicator and the expected pairwise difference
per unit mutation rate. For $d_x=0$, $s_x=\sum_{j=1}^{n_x-1}1/j$ and $q_x=1$.
For $d_x>0$, the expectations are obtained from the deletion-interior SFS.
If $S$ is the number of segregating sites and $P$ is the sum of observed
pairwise differences, the reported per-base estimates are
$\hat\theta_W=S/\sum_x s_x$ and $\hat\pi=P/\sum_x q_x$.
Positions with fewer than two calls or more than two observed alleles are
excluded. All statistics are reported per window (see [Windows](#windows)).
The ordinary-missingness estimators follow
[Ferretti et al. (2012)](https://doi.org/10.1534/genetics.112.139949), and the
deletion correction uses the conditional spectrum and renormalization in
[Ramos-Onsins et al. (2026), equations 10 and 16](https://doi.org/10.64898/2026.02.26.708357).
These per-site corrections are used for windows without dots and for dotted
windows the deletion model cannot handle; in other windows with dots, both
estimators use the window-level conditioning described below. **Adjacent windows
can therefore use different corrections even when both report numeric
$\hat\pi$ and $\hat\theta_W$**: a dotted window whose $D$ is `NA` (any
`unavailable_*` method) reports the per-site estimates, not deletion-conditioned
ones. Check `tajima_d_method` before comparing windows.

## Tajima's $D$ with missing data

For sites without dots, Tajima's $D$ uses the exact variance of
[Ferretti et al. (2012)](https://doi.org/10.1534/genetics.112.139949) under the
standard neutral model without recombination, with missingness taken as given.
Write $p_n(i)=2i(n-i)/(n(n-1))$, $a_n=\sum_{j=1}^{n-1}1/j$, and
$K=L/\sum_x a_{n_x}$ for $L$ analyzed sites. A SNP with $i$ copies of either
allele among $n_x$ calls has weight $w_x(i)=p_{n_x}(i)-K$ (their equation 6),
and the contrast $U=\sum_{\rm SNPs}w_x(i)=L(\hat\pi-\hat\theta_W)$. The weight is
symmetric in $i\leftrightarrow n_x-i$, so polarization does not matter. Then

$$
\operatorname{Var}(U)=\theta\sum_x\sum_i\frac{w_x(i)^2}{i}
+\theta^2\sum_{x,y}\sum_{i,j}w_x(i)\,w_y(j)\,
\frac{\operatorname{Cov}(\xi_i(x),\xi_j(y))}{\theta^2}
$$

(their equation 8). The covariance (equations 9–15) depends on the pair only
through $(n_x,n_y,n_{xy})$, where $n_{xy}$ counts haplotypes called at both
sites. It projects Fu's (1995) pair probabilities for the $n_x+n_y-n_{xy}$
haplotypes called at either site onto the two called subsets. The code computes
that projection directly, by drawing nested (shared) or disjoint (exclusive)
carrier sets over the union, instead of transcribing equations 11–12; tests
check it against their File S1 equation SI-5, against Fu's identities, and
against simulated coalescent trees. $\theta$ is Watterson's estimate and
$\theta^2=S(S-1)/((\sum_x a_{n_x})^2+\sum_{x,y}\sum_{i,j}{\rm Cov}/\theta^2)$
(equation 16). As in equation 16, the pair sums include $x=y$; with no missing
data, $D$ then equals Tajima's (1989) statistic exactly, and the method is
reported as `classical` (computed from Tajima's closed-form constants). When
every SNP weight is zero, as with exactly three calls at every site, $D$ is
`NA`.

The pair sum runs over distinct called-sample patterns. With more than 2,000
patterns in one set of sites it is estimated from 200,000 random site pairs, as
suggested in the paper's Discussion, and the method is reported as
`ferretti_2012_sampled_pairs`. If more than 100,000 patterns occur in one
window, its $D$ is `NA` (`unavailable_too_many_missing_patterns`).

## Tajima's $D$ in a window with deletions

For one fully linked deletion, the expected spectrum inside the deleted
interval follows equation 10 of
[Ramos-Onsins et al. (2026), *Bias in diversity estimators and neutrality tests induced by neutral polymorphic structural variants*](https://doi.org/10.64898/2026.02.26.708357).
ARGprep extends this conditioning across the window and derives the null
variance of the corrected contrast below.

Within a window, all sites are taken to share one genealogy. Each distinct set
of dot carriers in the window is taken to be one neutral, single-origin
deletion, which arose on the branch subtending exactly its carriers. The
carrier sets must therefore be nested or disjoint, as clades of one tree are;
otherwise the window reports `unavailable_incompatible_deletions`. A dot mask
records who lacks sequence at a site, not how many events caused it: a carrier
set that is the union of other observed carrier sets (for example $A$, $B$ and
$A\cup B$) may be where two deletions overlap rather than a third deletion, so
such windows report `unavailable_ambiguous_deletions`. This check detects
unions of observed carrier sets. Distinct deletion events with identical
carriers are grouped as one inferred event, even if they occur in separate
intervals. Given the tree, deletions arise independently with probability
proportional to their branch lengths $F_k$, so conditioning on all of them weights each genealogy by
$\prod_k F_k$: $E_{\rm del}[Y]=E[\prod_k F_k\,Y]/E[\prod_k F_k]$. This
conditions *every* site in the window, not only the deleted ones. `N` calls are
treated as missing independently of the genealogy, as in Ferretti et al.

Sites fall into types $t$ by their set of called haplotypes ($n_t$ of them; a
site inside a deletion has its carriers uncalled, and `N`s are uncalled too).
Let $G_t$ and $P_t$ be the branch lengths weighted by 1 and by $p_{n_t}(i)$ over
branches with $0<i<n_t$ called descendants, and let $g_t=E_{\rm del}[G_t]/2$
and $q_t=E_{\rm del}[P_t]/2$. With $G=\sum_x g_x$ and $Q=\sum_x q_x$, the window
reports $\hat\theta_W=S/G$ and $\hat\pi=P/Q$, so both are unbiased under the
conditioned model. **In such windows, sites outside every deletion therefore
use deletion-conditioned expectations too, unlike the per-site corrections
above.** The contrast is $U=L(\hat\pi-\hat\theta_W)$, with SNP weights
$w_x(i)=L(p_{n_x}(i)/Q-1/G)$, and by the law of total variance

$$
\operatorname{Var}(U)=\frac{\theta}{2}\sum_x E_{\rm del}\Big[\sum_e\ell_e w_x(i_e)^2\Big]
+\frac{\theta^2}{4}\operatorname{Var}_{\rm del}\Big(\sum_x\sum_e\ell_e w_x(i_e)\Big),
$$

with $\theta^2$ estimated from $E_{\rm del}[S(S-1)]=\tfrac{\theta^2}{4}E_{\rm del}[(\sum_x G_x)^2]$
(pair sums include $x=y$, as above). With no deletions this is exactly the
Ferretti et al. variance, which the tests check.

The moments come from an exact recursion over coalescent states. Samples with
the same deletion memberships and the same called site types form a cell, and
each lineage records how many haplotypes it holds from every cell. At a state
with $m$ lineages, the exponential waiting time $T$ has $E[T^j]=j!/\binom{m}{2}^j$;
the code expands $\prod_{k\in S}(F_k'+f_kT)\,(X'+xT)(X'+xT)^{\mathsf T}$ for every
subset $S$ of deletions, where primes denote lengths from later states and
$f_k=1$ while the carriers of deletion $k$ form exactly one lineage. Histories
in which a lineage holds some but not all carriers of a deletion together with
non-carriers have $F_k=0$ and are pruned. States are enumerated level by level,
and moments are accumulated from the root back with sparse transition matrices,
so only two levels of moments are held in memory. Results are cached by window
structure. Tests check the moments against coalescent simulations for one,
nested, and disjoint deletions and for a deletion with `N`s.

Samples that are `N` at every site of the window are dropped. Limits: at most
40 haplotypes (`unavailable_too_many_haplotypes`), and at most 4 deletions,
8 site types, and 3 million coalescent states. The recursion also stops if
the estimated memory for transition matrices and moment arrays exceeds 2 GiB.
These complexity limits produce `unavailable_too_complex`. Total memory per
worker can exceed the estimate because state enumeration and other objects
also use memory. With `--jobs`, budget for the workers running concurrently.
Scattered `N`s split samples into many cells and can exhaust the state budget
quickly. Measured on one Farm core at 40 haplotypes, one deletion takes 8–19 s
and under 0.4 GB. Two nested or disjoint
deletions, or one deletion plus one sample with scattered `N`s, take about
10–65 s and up to 1.3 GB; one deletion plus two samples with scattered `N`s
exceeds the budget after about 140 s and 2.5 GB. A window structure that
exceeds the budget is also cached, so it is paid once per distinct structure.
A window lying entirely inside one deletion is the deletion-block case below.

## Deletions with recombination

With `--genetic-map` or `--cm-per-mb` (and `--ne`), `popgen_stats.py` drops the
assumption that a window shares one genealogy. Each site is corrected on its
own, using only its expected spectrum, so $\hat\pi = \Pi/\sum_x q_x$ and
$\hat\theta_W = S/\sum_x g_x$ with per-site $g_x$ (expected segregating length per
unit $\theta$) and $q_x$ (expected pairwise difference per unit $\theta$).

- **Sites with dots** use the deletion-interior spectrum, as in the per-site
  correction. A crossover between a carrier and a non-carrier is not possible
  inside the deleted sequence, so the carriers stay a clade there whatever the
  recombination rate; this spectrum needs no linkage term.
- **Other sites** are conditioned on the nearest site with dots, to the left or
  right, by genetic distance. Its dot set $C$ ($d$ of the $N$ haplotypes) is
  taken to be one deletion at scaled distance $\rho = 4N_e r$, with $r$ in
  Morgans. At full linkage the expected spectrum is the flanking spectrum of
  Ferretti et al. (2018, eq. 13). Its five components fix how many carriers
  and non-carriers lie below each branch, so it is thinned exactly to the
  samples called at the site (hypergeometric draws among carriers and among
  non-carriers). This agrees with the window recursion to $10^{-12}$ (tests).
  With recombination,
  $$g_x(\rho) = a_{n_x} + f_{\rm seg}(\rho; N, d)\,\bigl(g_x(0) - a_{n_x}\bigr),\qquad
    q_x(\rho) = 1 + f_{\rm pair}(\rho; N, d)\,\bigl(q_x(0) - 1\bigr),$$
  where $f$ is the fraction of the full-linkage excess that remains at
  distance $\rho$. No closed form for $f$ is known (Ferretti et al. 2018 treat
  only complete linkage). It is estimated from 100,000 coalescent simulations
  with recombination for each $N$. Each simulation is weighted by the length of
  branches with $d$ descendants at the deletion locus, the same conditioning
  weight as in the window model. A control variate makes the estimate exact at
  $\rho=0$, and $f$ is then constrained to be non-increasing in $[0,1]$. $f=1$
  at $\rho=0$, and $f=0$ beyond the simulated range ($\rho=300$). The table is
  interpolated in $\log\rho$.
- **Tajima's $D$** is $L(\hat\pi-\hat\theta_W)$ over the Ferretti et al. (2012)
  standard deviation for the window's missing-data patterns (dots counted as
  missing). $\theta$ in that variance is the corrected $\hat\theta_W$, and the moment
  estimate of $\theta^2$ is scaled by the same ratio squared.

Approximations, not yet checked against simulations with recombination:

- **Nearest deletion only.** Only the nearest deletion conditions a site, even
  when several are close.
- **Decay factor from fully called sites.** $f$ is estimated for a fully called
  site and applied to sites with `N`s.
- **Variance for $D$.** The variance assumes a single non-recombining tree
  without deletions. Recombination within a window makes it too large, as for
  classical $D$. Ignoring the deletion conditioning in the variance has an
  effect that has not been measured.

## Windows

`--window BP` reports every per-site statistic (sites, $S$, $\hat\pi$,
$\hat\theta_W$, $\hat\pi-\hat\theta_W$, $D$ and its method, mean calls, and QC counts)
for non-overlapping windows aligned to position 1, in `PREFIX.windows.tsv`.
Each window is evaluated on its own sites, so the no-recombination assumption
behind D's variance applies within a window rather than across a chromosome.
Windows are listed only when they contain at least one VCF record; the `end`
column is the nominal window end even past the end of a contig.

## Analytic Tajima's $D$ for a deletion block

`--deletion-block` treats one VCF, sliced to a single known deletion, as one
window in which every site is inside the deletion: the same carriers are dots
and the same samples are called (or uniformly `N`) throughout. It uses the
recursion above with no outside sites. Write $n$ and $d$ for the called and
carrier counts. For a SNP in $k$ of the $n$ surviving haplotypes, the weight is
$w_k=L(p_n(k)/Q-1/G)$, and on each genealogy, with $\ell_e$ the branch length
and $k_e$ the number of surviving descendants over branches with $0<k_e<n$,
$A=\sum_e\ell_e w_{k_e}$ and $B=\sum_e\ell_e w_{k_e}^2$. Then

$$
\operatorname{Var}_{\rm del}(U)=a\theta+b\theta^2,\qquad
a=\tfrac12 E_{\rm del}[B],\quad b=\tfrac14\operatorname{Var}_{\rm del}(A).
$$

At a state with $m$ lineages the recursion integrates the exponential waiting
time $T$ using $E[T^j]=j!/\binom{m}{2}^{j}$, expanding $(F'+fT)(X'+xT)^j$, where
primes denote lengths from subsequent states and $f$ and $x$ are the current
per-unit-time rewards; this gives the conditional moments without simulating
genealogies. $D_{\rm del}=U/\sqrt{a\,\hat\theta+b\,\widehat{\theta^2}}$, with
$\hat\theta=S/G$ and $\widehat{\theta^2}=S(S-1)/h$, $h=E_{\rm del}[G_{\rm tree}^2]/4$.
It is reported as `analytic_single_deletion`, with the null standard deviation
of $\hat\pi-\hat\theta_W$ in `contrast_null_sd`, and `NA` when the
denominator is zero. The limit is 40 haplotypes including carriers. Tests check
the result against an earlier, separately derived implementation and the
moments against simulated genealogies. The null assumes constant population
size and no recombination. The conditional second moments are related to the
third moments of the unconditioned SFS; see
[Klassmann and Ferretti (2018)](https://doi.org/10.1016/j.tpb.2017.12.002).

## SFS projection

`-n N` projects each eligible site with $n_x\ge N$ to
$N$ haplotypes by adding the hypergeometric probability of each projected
allele count to its bin. The projection affects only the SFS. If `-n` is
omitted, the smallest eligible call count is used. The SFS is folded by
default. To unfold it, provide `--ancestral states.tsv` (plain or gzip) with
the header `chrom pos ancestral derived` and 1-based VCF positions. The table
is streamed alongside the VCF rather than loaded into memory, so it must be
sorted in the VCF's order: contigs in the same order, each contig's rows
contiguous, and positions increasing. List only contigs present in the VCF;
rows the merge cannot reach are reported as an error rather than ignored.
If the table is bgzip-compressed and tabix-indexed, rows are instead fetched
one contig at a time, which is required when VCFs are processed in parallel.
Sites absent from the table are omitted from the unfolded spectrum, and `.`
may be used in the derived column for invariant ancestral sites. The TSV includes
monomorphic bins. The PNG displays only the polymorphic bins. Both show
the projected observed spectrum. The SV correction applies to the diversity
estimates. See [Gutenkunst et al. (2009)](https://doi.org/10.1371/journal.pgen.1000695)
and the [dadi projection documentation](https://dadi.readthedocs.io/en/stable/user-guide/manipulating-spectra/#projection).
