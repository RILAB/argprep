# Population-genetic methods

These methods are implemented in [`scripts/popgen_stats.py`](../scripts/popgen_stats.py).
See the [main README](../README.md#population-genetic-statistics-and-the-sfs) for command examples and input requirements.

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
excluded. All statistics are reported per window (see [Windows](#windows));
there is no genome-wide pooled summary. The ordinary-missingness estimators follow
[Ferretti et al. (2012)](https://doi.org/10.1534/genetics.112.139949), and the
deletion correction uses the conditional spectrum and renormalization in
[Ramos-Onsins et al. (2026), equations 10 and 16](https://doi.org/10.64898/2026.02.26.708357).
These per-site corrections are used for windows without dots and for dotted
windows outside the single-deletion model; in a window with one deletion, both
estimators use the window-level conditioning described below.

## Tajima's D with missing data

For sites without dots, Tajima's D uses the exact variance of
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
reported as `classical`.

The pair sum runs over distinct called-sample patterns. With more than 2,000
patterns in one set of sites it is estimated from 200,000 random site pairs, as
suggested in the paper's Discussion, and the method is reported as
`ferretti_2012_sampled_pairs`. If more than 100,000 patterns occur in one
window, its D is `NA` (`unavailable_too_many_missing_patterns`).

## Tajima's D in a window with one deletion

Within a window, all sites are taken to share one genealogy. If every dotted
site in the window has the same carrier set, that deletion conditions the tree
for *every* site in the window, not only the deleted ones: each genealogy is
weighted by $F$, the length of the branch subtending exactly the carriers, as
in the deletion-block analysis. For each site type $t$ (inside the deletion,
where the $d$ carriers are dots and $n_t=M-d$ haplotypes are called; or outside,
where all $M$ are called), let $G_t$ and $P_t$ be the branch lengths weighted by
1 and by $p_{n_t}(i)$ over branches with $0<i<n_t$ called descendants, and let
$g_t=E_{\rm del}[G_t]/2$ and $q_t=E_{\rm del}[P_t]/2$. With $G=\sum_x g_x$ and
$Q=\sum_x q_x$, the window reports $\hat\theta_W=S/G$ and $\hat\pi=P/Q$, so
both are unbiased under the conditioned model. **In such windows, outside sites
therefore use deletion-conditioned expectations too, unlike the per-site
corrections above.** The contrast is $U=L(\hat\pi-\hat\theta_W)$, with SNP weights
$w_x(i)=L(p_{n_x}(i)/Q-1/G)$, and by the law of total variance

$$
\operatorname{Var}(U)=\frac{\theta}{2}\sum_x E_{\rm del}\Big[\sum_e\ell_e w_x(i_e)^2\Big]
+\frac{\theta^2}{4}\operatorname{Var}_{\rm del}\Big(\sum_x\sum_e\ell_e w_x(i_e)\Big),
$$

with $\theta^2$ estimated from $E_{\rm del}[S(S-1)]=\tfrac{\theta^2}{4}E_{\rm del}[(\sum_x G_x)^2]$
(pair sums include $x=y$, as above). The moments come from the same kind of
exact recursion as the deletion block, extended to six rewards and their cross
moments. Histories in which a lineage holds some but not all carriers together
with non-carriers have $F=0$ and are pruned. This makes the recursion fast up to
about 30 haplotypes. At 40 haplotypes it takes about 40–90 s and under 2 GB per
distinct (haplotypes, carriers) pair, and the results are cached. Windows with
more than 40 haplotypes report `unavailable_too_many_haplotypes`.

Samples that are `N` at every site of the window are dropped. A window with a
deletion and any other `N` reports `unavailable_sv_with_missing_n`, and one
with dots on more than one carrier set reports `unavailable_multiple_deletions`.
A window lying entirely inside the deletion is the deletion-block case below.

## Windows

`--window BP` reports every per-site statistic (sites, $S$, $\hat\pi$,
$\hat\theta_W$, their difference, D and its method, mean calls, and QC counts)
for non-overlapping windows aligned to position 1, in `PREFIX.windows.tsv`.
Each window is evaluated on its own sites, so the no-recombination assumption
behind D's variance applies within a window rather than across a chromosome.
Windows are listed only when they contain at least one VCF record; the `end`
column is the nominal window end even past the end of a contig.

## Analytic Tajima's D for a deletion block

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
