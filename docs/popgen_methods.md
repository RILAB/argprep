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
excluded in the default mode. The ordinary-missingness estimators follow
[Ferretti et al. (2012)](https://doi.org/10.1534/genetics.112.139949), and the
deletion correction uses the conditional spectrum and renormalization in
[Ramos-Onsins et al. (2026), equations 10 and 16](https://doi.org/10.64898/2026.02.26.708357).

For input without dots, the default mode uses classical Tajima's D at a
constant call count and a rounded mean-call-count normalization when call
counts vary. The latter is an approximation in the spirit of
[Bailey et al. (2025)](https://doi.org/10.1111/1755-0998.14104).
The default mode reports `NA` for standardized D when analyzed sites have dots.

## Analytic Tajima's D for a deletion block

Write $n$ and $d$ for the
fixed sample counts, and $s$ and $q$ for the corresponding SFS expectations.
For a SNP in $k$ of the $n$ surviving haplotypes, assign weight
$w_k=2k(n-k)/(n(n-1)q)-1/s$. The sum of these weights over observed SNPs is
the locus-wide contrast $U=L(\hat\pi-\hat\theta_W)$, where $L$ is the number
of analyzed sites.

On the full coalescent tree, let $F$ be the length of the branch subtending
exactly the deletion carriers, zero if that branch is absent. Under the
single-mutation infinite-sites model, conditioning on that deletion gives
$E_{\rm del}[Y]=E[F Y]/E[F]$. For each branch $e$, let $\ell_e$ be its length
and $k_e$ its number of surviving descendants. Sum over branches with
$0<k_e<n$ and define $A=\sum_e\ell_e w_{k_e}$,
$B=\sum_e\ell_e w_{k_e}^2$, and $G=\sum_e\ell_e$.
Mutations occur conditionally on the tree at rate $\theta/2$ per unit of
branch length, where $\theta$ is scaled for the whole locus. The law of
total variance gives

$$
\operatorname{Var}_{\rm del}(U)=a\theta+b\theta^2,\qquad
a=\tfrac12 E_{\rm del}[B],\quad b=\tfrac14\operatorname{Var}_{\rm del}(A).
$$

The code averages over all pair mergers recursively. At a state with $m$
lineages it integrates the exponential waiting time $T$ using
$E[T^j]=j!/\binom{m}{2}^{j}$. For each reward $X\in\{A,B,G\}$ it expands
$(F'+fT)(X'+xT)^j$ for $j=1,2$, where primes denote lengths from subsequent
states and $f$ and $x$ are the current per-unit-time rewards. This computes
the conditional moments without simulating genealogies.
Since $E_{\rm del}[S]=g\theta$ and $E_{\rm del}[S(S-1)]=h\theta^2$, with
$g=E_{\rm del}[G]/2$ and $h=E_{\rm del}[G^2]/4$, the implementation uses

$$
D_{\rm del} =
\frac{U}{\sqrt{a\,S/g + b\,S(S-1)/h}}.
$$

It reports `NA` when this denominator is zero. The standard null assumes
constant population size and no recombination. The conditional second
moments are related to the third moments of the unconditioned SFS.
See [Klassmann and Ferretti (2018)](https://doi.org/10.1016/j.tpb.2017.12.002).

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
