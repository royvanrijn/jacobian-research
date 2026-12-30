# Sharpness of the half-support bounds for small zeros

We show that the [bounds at half support](HECKE_DYADIC_LOGARITHMS.md#bounds-at-half-support)
are sharp even when one uses the restricted densities at **every**
fixed level. These examples are point processes. They give no
counterexample for actual twists.

Use the conventions of [the zero density note, (3)](HECKE_DYADIC_ZEROS.md#conclusions),
abbreviated Z(3). A configuration consists of $b$ forced copies
at zero, $b=0,1$, and pairs $\pm x_j$ in the scaled coordinate
$x=L\gamma/(2\pi)$. Write $Z(f)$ for the sum over all copies and
\[
 Q(a)=\prod_j\frac{a^2+4\pi^2 x_j^2}{4a^2+4\pi^2 x_j^2},
 \qquad V=\log L,\qquad a=e^{-\epsilon\sqrt V}.
\]

**Theorem.** For either $b$ there is a sequence of configurations
with simple positive points, exactly $b$ copies at zero and a
uniform deterministic bound on every unit interval count. They
satisfy Z(3) with total Fourier support $\sum_i|u_i|\le1/2$ at
every fixed level. For every fixed $\epsilon>0$ the same sequence
attains the following limits as $L\to\infty$.

| $b$ | $\Pr(\exists j\colon 0<2\pi x_j<a)$ | $\mathbb E\, Q(a)$ |
|---|---|---|
| 0 | $1$ | $13/64$ |
| 1 | $3/4$ | $7/16$ |

The construction uses a lattice of spacing two. The alternating
part of its multiplicities first appears at frequency $1/4$.
We correlate its sign with the choice between the even and odd
parts of a Fourier projection. The resulting errors in the
conditional cumulants change sign and require bandwidth at
least $1/4$ each. Within total support strictly below $1/2$,
at most one error can occur, so averaging the sign removes it.

[Lagarias–Rodgers, Theorem 1.8(i)](https://arxiv.org/pdf/1907.03391v3#page=7)
give lattice processes imitating the translation-invariant sine
process on a frequency box. Here the target is either orthogonal
symmetry, and the number of pairs approaching the origin matters.
We use the parity decomposition of cumulants as in
[Hughes–Rudnick, §3 and Theorem 7](https://arxiv.org/pdf/math/0206289v1#page=8).
We give the finite calculation, including the range for tests of
different bandwidths, to account for the discrete sampling.

## A random lattice with the prescribed parity

Take $N=2M+1$ odd tending to infinity with $L$. On the cyclic group
of $2N$ sites use counting measure, reflection $J:m\mapsto -m$ and
the projection $P$ onto Fourier modes $-M,\ldots,M$. In particular
\[
 P(m,n)=\frac1{2N}\sum_{j=-M}^M e^{2\pi i j(m-n)/(2N)}.
\]
Choose an auxiliary fair sign $s$. In the parity-$s$ subspace
of $J$ take the projection $P_s$ obtained by restricting $P$.
Use one orthonormal basis vector $(e_m+s e_{-m})/\sqrt2$ per
two-point orbit, $1\le m<N$, and include $e_0,e_N$ only for
$s=+1$. Here $e_m$ denotes the coordinate vector at site $m$.

Choose a random subset of these basis indices with inclusion
indicators $I_m$ by the projection determinantal law. Explicitly,
if $U$ has orthonormal columns spanning the image of $P_s$ in this
basis, a subset $A$ of size $\operatorname{rank}P_s$ has probability
$|\det U_A|^2$ using its row minor. Cauchy–Binet gives
\[
 \mathbb E_s\prod_m z_m^{I_m}
     =\det(U^*\operatorname{diag}(z_m)U)
     =\det(1+(\operatorname{diag}(z_m)-1)P_s),
\]
so the mass is one and each inclusion probability is the corresponding
diagonal entry. Set missing endpoint indicators to zero and extend
$I_m$ by reflection and period $2N$ to $\mathbb Z$. The notation
$\mathbb E_s$ here conditions on $s$.

Put $A_s=(-1)^b s/2$, $c_s=(1-s)/2$. At each $2m$ place
\[
 n_m=\frac32+A_s(-1)^m+c_s\,1_{N\mid m}
                      +(1+1_{N\mid m})I_m                       \tag{1}
\]
copies. We have $n_m=n_{-m}$ and $1\le n_m\le4$ since $c_s=1$
excludes endpoint occupation. At zero, for $s=+1$,
$I_0$ is Bernoulli with parameter $P(0,0)=1/2$. For $s=-1$ it
vanishes. Thus $n_0=b+2R$ with the following distribution.

| $b$ | $R$ | probabilities in the same order |
|---|---|---|
| 0 | $1,2$ | $3/4,1/4$ |
| 1 | $0,1$ | $1/4,3/4$ |

## The restricted moments

Let $f_i$ be real even Schwartz functions with Fourier support in
$[-\sigma_i,\sigma_i]$, using $\widehat f(u)=\int f(x)e^{-2\pi iux}\,dx$.
For now assume $\sum_i\sigma_i<1/2$. We compute the mixed moments of
$Z(f_i)=\sum_m n_m f_i(2m)$. Periodize $f_i$ at length $4N$ and
write $g_i$ for the resulting function, also viewed on the sites
$2m$ of one period. Its Fourier coefficients are
\[
         g_{i,k}=(4N)^{-1}\widehat f_i(k/(4N)).
\]
Use this trigonometric expansion even when two modes have equal
values on the grid.

For a single test $f$, the random term of (1) contributes
$2\sum_{m=0}^N I_m g(2m)$. Its conditional mean is
\[
 \operatorname{Tr}(Pg)+s\operatorname{Tr}(JPg)
   =\tfrac14\widehat f(0)+\tfrac s2(g(0)+g(2N)).
\]
Indeed $P(m,m)=1/2$ and $P(m,-m)=1_{N\mid m}/2$ by the geometric
sum. Poisson summation gives $\sum_m f(2m)=\widehat f(0)/2$
and $g(0)+g(2N)=\sum_l f(2Nl)=f(0)+o(1)$. The complete mean is
therefore
\[
 \mathbb E_s Z(f)=\widehat f(0)+\tfrac12\sum_l f(2Nl)
                             + A_s\sum_m(-1)^m f(2m).             \tag{2}
\]
The last sum vanishes for $\sigma<1/4$ by Poisson summation.

For a sublist of size $r\ge2$ write $G=\sum_i t_i g_i$, with
independent formal variables $t_i$. The mixed cumulant is the
coefficient of $\prod_i t_i$ in the conditional log moment
generating function. The deterministic terms of (1) drop out.
Using the determinant above, its generating series through degree
$r$ is given, apart from linear terms, by
\[
 \sum_{\ell=1}^r\frac{(-1)^{\ell-1}}{\ell}
   \operatorname{Tr}\left(\frac{1+sJ}{2}
                      \big((e^{2G}-1)P\big)^\ell\right).          \tag{3}
\]
Here the trace is on the full cycle, since the even multipliers
and $P$ commute with $J$.

### The reflected trace

Suppose the bandwidth sum on this sublist is $<1/4$. For each
choice of Fourier indices $k_i$ we have $\sum |k_i|<N$.
In a term of (3) the indices are grouped into $\ell$ nonempty
ordered blocks. In the Fourier basis, the block sums shift a
starting mode $j$ in $[-M,M]$, with a projection at each block
boundary. The trace with $J$ requires the final mode to equal
$-j$ modulo $2N$. Writing $K=\sum k_i$, we have $2j+K=0$
as an integer since $|2j|+|K|<2N$.

There is exactly one path if $K$ is even, and none otherwise.
Indeed for $j=-K/2$ the intermediate mode after a prefix is
half the difference of the prefix and remaining sums, hence
of modulus $<N/2$. This works for every grouping. The reflected
coefficient at these indices thus contains the common factor
\[
 [t_1\cdots t_r]\,\log(1+(e^{2\sum_i t_i}-1))=0 .
\]
This proves vanishing of the reflected part in the stated range.

### The ordinary trace

Now $\sum|k_i|<2N$. The ordinary trace requires $K=0$ modulo
$2N$, hence $K=0$. Each block sum has modulus $<N$, since both
the total positive and total negative magnitudes are $<N$.
Two modes in $[-M,M]$ differing by that block sum modulo $2N$
must differ by it as integers. Consequently every ordinary trace
in the coefficient agrees with the trace for the projection on
the same modes on the **continuous** circle, with normalized
Lebesgue measure. Formula (3) takes half this cumulant, with
each test multiplied by two.

For completeness the continuous projection gives the following
moment identity. Take $N$ circle points $z_j$ with joint density
$|\det(z_j^{i-1})|^2/N!$ against product normalized measure.
Expanding the two determinants and integrating shows that the
expectation of $\prod_j h(z_j)$ is the determinant of multiplication
by $h$ compressed to the $N$ modes. Translating all modes by
$-M$ leaves the determinant unchanged. For $p_k(z)=\sum_j z_j^k$
and two lists of $N$ formal variables $x,y$ one has
\[
 \mathbb E\exp\left(\sum_{k\ge1}
    \frac{p_k(x)p_k(z)+p_k(y)p_{-k}(z)}k\right)
       =\exp\left(\sum_{k\ge1}\frac{p_k(x)p_k(y)}k\right).         \tag{4}
\]
Indeed the integrand is the product over $i,j$ of
$(1-x_i z_j)^{-1}(1-y_i\bar z_j)^{-1}$. By the Cauchy determinant
identity, multiplying by the density gives the product of the
two Cauchy determinants divided by $N!$ and the Vandermondes
in $x,y$. Integrating the determinant expansions pairs the
geometric series, giving $\det((1-x_i y_j)^{-1})$ divided by
these Vandermondes. A second use of the identity gives (4).

Through degree $N$ in each list separately, the first $N$ power
sums can be compared as independent indeterminates since their
Jacobian is a nonzero constant times the Vandermonde. Thus in
this range the logarithm in the trace variables $p_k(x)/k$,
$p_k(y)/k$ has only quadratic terms with opposite-index covariance
$k$. This covers all contributing nonzero modes above because
the positive and negative degrees are each $<N$. The zero mode
is deterministic. Hence for $r\ge3$ the ordinary part of (3)
vanishes. For $r=2$ it is
\[
 2\sum_{k\ne0}|k|g_{1,k}g_{2,-k}
       \ \longrightarrow\
            4\int_0^\infty u\,\widehat f_1(u)\widehat f_2(u)\,du.
\]

### Averaging the auxiliary sign

In the expansion of a conditional moment as a sum over partitions
of products of cumulants, every term involving $s$ comes from a
block of bandwidth sum at least $1/4$, by (2) and the reflected
calculation. Two such blocks cannot occur. Each such contribution
is linear in $s$ and hence cancels exactly on averaging. The
surviving moments converge to the Gaussian moments with means
$\widehat f_i(0)+f_i(0)/2$ and the covariance just computed.
These are exactly the restricted raw orthogonal moments for
either parity by [Z(11) and the Haar calculation](HECKE_DYADIC_ZEROS.md#the-diagonal-and-the-orthogonal-kernels).

## Separating the pairs

Keep $b$ copies at zero and replace the $R$ remaining central
pairs by $\pm j/L$ for $1\le j\le R$. At each positive site
$2m$ move the copies to $2m+j/L$, $1\le j\le n_m$, and reflect
to the negative axis. All positive points are now distinct for
large $L$. The bounded site counts and Schwartz decay make each
test sum change by $O_f(1/L)$, uniformly. The raw moment limits
therefore persist. Subtract the $b$ forced copies, divide by
two and invert on partitions for distinct pair indices. Merging
tests on a diagonal increases bandwidth by at most their sum.
As in the proof of Z(3), Fourier series on boxes inside the
support region, then dilation to the boundary, give the result
for all the stated tests. Uniform continuity in Schwartz seminorms
follows from the deterministic unit count bound.

Finally $1/L=o(a)$, so exactly $R$ pairs are in the indicated
window eventually. Each of these gives a factor $1/4+o(1)$ in
$Q(a)$. The sum of the deficits of all other factors is
$O(a^2\sum_{m\ge1}m^{-2})$. The table follows by averaging
$4^{-R}$ and $1_{R>0}$. These processes can also be taken
independent of any auxiliary random data. The construction
leaves the arithmetic estimate for the actual twists open.
