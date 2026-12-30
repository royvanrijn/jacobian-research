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

## Reflection and the three-quarter test

The obstruction persists for ordinary and inverse coefficients satisfying
smooth reflection. It can occur strictly inside the missing band. We use
additive indices $j$ with size $j/H$, in place of $\log n/L$. This
models convolution and reflection. It supplies neither an Euler product
over primes nor an interval character average.

**Proposition (Reflected coefficient models).**
There are two even models with the half-support statistics above, exact polynomial
reciprocity and the smooth moment bounds of
[balanced reflection (1)](HECKE_DYADIC_BALANCE.md). Their Gaussian subtraction gives the
same limiting two- and four-factor diagonals as the twists. For the normalized
test $f_\sigma(x)=(\sin(\pi\sigma x)/(\pi\sigma x))^2$ at $\sigma=3/4$,
the limiting excess of $\mathbb E Z(f_\sigma)$ over $11/6$ is $8/9$
in the first model and $8/27$ in the second. In the second model the
entire excess comes from frequency $2/3$, with none at $1/2$.

### Cyclic coefficients

Keep $N,P_s,I_m,c_s$ as above. In the first model take $H=4N$
and (1) with $b=0$, before separating the pairs. In the second
take $H=3N$ and
\[
 n_m=1+A(-1)^m+c_s1_{N\mid m}+(1+1_{N\mid m})I_m.
\]
Here $A=0$ for $s=-1$ and $A$ is an independent fair sign
conditional on $s=+1$. Use sites $Hm/(2N)$ on the line. In either
case $0\le n_m\le4$, $n_0$ is even and the total multiplicity in
one period is $H+1$ since $2\operatorname{rank}P_s=N+s$.
Put $\zeta_m=e^{\pi i m/N}$ and define
\[
 B(q)=\prod_{m\bmod 2N}(1-\zeta_m q)^{n_m},\qquad
 p_j=\sum_{m\bmod 2N} n_m\zeta_m^j,\qquad
 \log B(q)=-\sum_{j\ge1}p_j q^j/j .
\]
Conjugate roots pair and the multiplicity at $1$ is even, so
$B(q)=q^{H+1}B(1/q)$. All $p_j$ are real. For $j>0$,
\[
 \mathbb E p_j=e_j+H1_{2N\mid j},\qquad e_j=1_{2\mid j}.           \tag{5}
\]
Indeed the conditional mean of the occupation term is
$N1_{2N\mid j}+s e_j$ by the trace calculation preceding (2).
The endpoint correction adds $(1-s)e_j$ and the alternating
term averages to zero.

In products with $\sum_i j_i<2N$ the $p_{j_i}$ have exactly
the moments of independent real Gaussians indexed by $j$, of
mean $e_j$ and variance $j$ (repeated indices use the same variable).
Apply (3) to the individual cosines of indices $j_i$. The ordinary
trace calculation gives covariance $j1_{j=k}$ and no higher
cumulants. Each reflected cumulant of order at least two costs
index sum at least $N$ and is linear in $s$. Each alternating
mean costs at least $N$ too. At most one such term can occur in
the moment expansion and it averages to zero.

For even Schwartz $f$ the periodic sum is
\[
 Z(f)=\frac{H+1}{H}\widehat f(0)
                 +\frac2H\sum_{j>0}p_j\widehat f(j/H).
\]
Thus the same Gaussian moments as above follow by Riemann sums
at total bandwidth below $1/2$, and the unit count bound again
permits dilation to the boundary. For $f_\sigma$ the formula holds
by the absolutely convergent periodization and the finite Fourier
series with coefficients from
$\widehat f_\sigma(u)=\sigma^{-1}(1-|u|/\sigma)_+$.
By (5) the extra term below bandwidth one is
$2\widehat f_\sigma(2N/H)$, giving the asserted excesses.
An independent Gaussian variable preserves both discrepancies on
conditioning on any fixed interval of positive mass.

### Smooth moments

Let $\lambda_j,\mu_j$ be the coefficients of $B,1/B$ respectively.
For fixed $r$ write
\[
 T_H(\Phi)=\sum_{\mathbf i,\mathbf j\ge0}
    \Phi(\mathbf i/H,\mathbf j/H)\prod_{\ell=1}^r\mu_{i_\ell}\lambda_{j_\ell}
\]
for smooth tests in a fixed compact box, with inverse coordinates
$u_\ell$ and ordinary coordinates $v_\ell$. Reflection in any
ordinary coordinate $v\mapsto 1+1/H-v$ is exact by reciprocity.
We show $\|T_H(\Phi)\|_p\ll_{p,r,\mathrm{box}}\|\Phi\|_{C^d}$ for
some $d$ and every fixed $1\le p<\infty$. This permits replacing
$1+1/H$ by $1$ at cost $O_{L^p}(H^{-1})$ for each fixed test.

Set $B_z=B(e^{-z/H})$ and $Y(t)=\log|B_{1+it}/B_1|$.
Moving the real part from $1$ to $a\in[1,H]$ costs $O(a)$
uniformly in height. Indeed for $\rho=e^{-a/H}$ the derivative
of each log modulus is
\[
 \frac1{2H}\left(\frac{1-\rho^2}{|1-\rho e^{i\theta}|^2}-1\right),
 \qquad \theta=\pi m/N-t/H .
\]
The positive kernel is $\ll (H/a)(1+(H\theta/a)^2)^{-1}$
for angles reduced to $[-\pi,\pi]$. Its sum is $O(H)$ by the
grid spacing and bounded multiplicities.

Take a smooth real cutoff $\psi$ equal to one near zero and
supported in $(-1/8,1/8)$. Then
\[
 Y(t)=\sum_{j\ge1}\frac{p_j}{j}e^{-aj/H}
           (1-\cos(jt/H))\psi(aj/H)+O(a).                       \tag{6}
\]
For the discarded part set $\Delta=a/H$ and
$h(y)=1_{y>0}e^{-y}(1-\psi(y))/y$, extended by zero at zero.
Poisson summation for this Schwartz function bounds
$\sum_j\Delta h(j\Delta)e^{ij\theta}$ by
$O((1+\mathrm{dist}(\theta,2\pi\mathbb Z)/\Delta)^{-2})$.
Summing on either translated grid costs $O(1+H\Delta)=O(a)$.

The sum in (6) has Gaussian moments through order $2\lfloor a\rfloor$
since the total index is at most $H/4$. Its absolute mean and
variance are $O(\log(2+|t|))$ by
$1-\cos y\ll\min(1,y^2)$, splitting at $H/(1+|t|)$.
For any $K>0$ and $a\ge C_K\log(2+|t|)$ the probability that
the sum exceeds $a$ in modulus is $\le e^{-Ka}$. Indeed its
$2\lfloor a\rfloor$ norm is
$O(\log(2+|t|)+\sqrt{a\log(2+|t|)})$, so take $C_K$ sufficiently
large and use Markov. At $a=H$ the sum is empty. Hence $|Y(t)|$
is deterministically $O(H)$ and integrating the tails in (6)
gives $\mathbb E e^{p|Y(t)|}\ll_p(2+|t|)^{C_p}$.
Invert $\Phi$ as in
[balanced reflection](HECKE_DYADIC_BALANCE.md#mellin-inversion-and-reflection)
on lines of real part one. In the product of $r$ ratios the
normalizations by $B_1$ cancel. Hölder gives polynomial moment
growth in the heights, absorbed by integrating by parts sufficiently
many times in the test. This proves the claimed bound.

### Gaussian subtraction and balanced products

Form the coefficients of $B$ and $1/B$ first by exponentiating
the formal log series with indeterminates $p_j$. On these polynomials
let $\mathbb E$ use the cyclic traces and $\mathcal D$ use the
independent Gaussians. In particular no cyclic relation is imposed
before applying $\mathcal D$. By the Gaussian exponential formula,
\[
 \mathcal D\prod_{i=1}^r\frac{B(y_i)}{B(x_i)}
 =\frac{\prod_{i,j}(1-x_i y_j)}
        {\prod_i(1-x_i^2)\prod_{i<j}(1-x_i x_j)(1-y_i y_j)}.      \tag{7}
\]
Indeed for $d_k=\sum_i(x_i^k-y_i^k)$ the logarithm on the right
is $\sum_{k\ge1}(e_k d_k+d_k^2/2)/k$. This series for the
ratios agrees with the actual expectation in total degree $<2N$.
On substituting $x_i=e^{-s_i/H}$ and $y_i=e^{-t_i/H}$,
the limits at $r=1,2$ are
\[
 \frac{s_1+t_1}{2s_1},\qquad
 \frac{\prod_{i,j}(s_i+t_j)}{4s_1s_2(s_1+s_2)(t_1+t_2)} .
\]
These are the [two-factor](HECKE_DYADIC_SIGNED.md#the-two-diagonal-calculations)
and [four-factor](HECKE_DYADIC_BALANCE.md#signed-consequences-with-the-diagonal-removed)
diagonals, also after smooth inversion. On scaled lines of real
part one each denominator factor is $\gg H^{-1}$ and each numerator
factor is $\le |s_i+t_j|/H$, giving uniform polynomial domination.

Write $\mathcal C=\mathbb E-\mathcal D$. For $r=1$ the original
diagonal in (7) vanishes off $v=0,1/H$. On a fixed compact patch
of $v-u>1/2$ reflection puts the total size strictly below $1/2$
for large $H$. Thus the full expectation there is exactly the
reflected Gaussian diagonal. In particular $\mathcal C T_H$
vanishes there if $u+v<1$ as well.

For a smooth $F$ supported in $(a_0,b_0)\subset(1/2,1)$ take
the cutoffs of the [balanced products](HECKE_DYADIC_SIGNED.md#a-reduction-to-two-and-four-factors).
Use additive convolution, replacing every $x_n$ by $j/H$ and
the nondiagonal average by $\mathcal C$ on the coefficient
product, with no other weights than the stated tests and cutoffs.
Call the resulting sums $Q_{2,H},Q_{4,H}$. For large $H$ one has
\[
 -2(2Q_{2,H}-Q_{4,H})
   =\frac2H\sum_{j>0} F(j/H)(\mathbb E p_j-e_j)
   =2F(2N/H).                                                    \tag{8}
\]
Indeed with $T_j=(j/H)\lambda_j$ and $M$ the truncated inverse,
$J=\mu*T$ has $J_j=-p_j/H$ for $j>0$.
Through size $b_0$ one has $J=2M*T-M*M*\lambda*T$ since
$(1-M*\lambda)^{*2}$ vanishes there, writing $1$ for the
convolution unit. The omitted short complements combine as in
the balanced products proof to give $\mathcal C T_H$ on
$G(u)(u+v)F(u+v)$, zero by the preceding paragraph. These
convolution identities hold before either expectation is applied.
The [smooth shortening](HECKE_DYADIC_BALANCE.md#shortening-the-factors-in-the-remaining-one-level-test)
also preserves (8) up to $O(H^{-1})$. On each reflected piece the
ordinary coordinate stays separated from zero and, for $r=2$,
from the other ordinary coordinate on both sides of reflection.
By (7) the four-factor diagonal is confined to $|v_1-v_2|\le2/H$.

Thus a smooth bump around $2/3$ with value one there gives
$2Q_{2,H}-Q_{4,H}=-1$ in the second model. The first model
gives zero on every such open patch, while retaining its edge
term in the triangular test.

One can also test the [two- and three-factor combination (7)](HECKE_DYADIC_TRIANGLE.md#a-reduction-with-at-most-three-factors)
directly. Use the same additive convention, omitting the arithmetic
kernel restriction for which this model has no analogue. At fixed
$0<\epsilon<1/64$ its $\mathcal C$ value is
\[
                  -F_\epsilon(2N/H)+O_\epsilon(H^{-1}),
\]
so the two limits are $-4/9$ and $-4/27$. Indeed before folding,
the coefficient identity in that proof applies to the two formal
series, giving $-H^{-1}\sum_j F_\epsilon(j/H)(\mathbb E p_j-e_j)$.
Folding changes only an ordinary index bounded away from zero
on both sides. The Gaussian term there vanishes by (7), and
the true mean changes by $O_\epsilon(H^{-1})$ by smooth reflection.

The limiting obstruction also holds with simple points and no
central copies. Set $L=H$ and split the sites by distinct offsets
of size $O(H^{-3})$ in the scaled coordinate, preserving reflection
and period. At zero use opposite offsets, and at $H/2$ retain a
single fixed point if its multiplicity is odd. Reciprocity persists.
Each phase changes by $O(H^{-4})$, so on $\Re z=1$ the relative
change in $B_z$ is $O(H^{-2})$ since each factor has modulus
$\gg H^{-1}$. The same inversion thus preserves every fixed smooth
coefficient statistic up to $O_{L^p}(H^{-2})$. The traces change
by $O(H^{-2})$ for $j=O(H)$, which preserves the limiting excesses.
In the first model every sample still has a pair within the
shrinking window of the theorem.
