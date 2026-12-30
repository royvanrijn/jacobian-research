# Determining the orthogonal zero law from frequencies below one half

Use $S(x)=\sin(\pi x)/(\pi x)$, $S(0)=1$, $b=0,1$ and $w=(-1)^b$.
Let $\Xi_b$ be the determinantal point process on $(0,\infty)$ with
projection kernel
\[
                        K_b(x,y)=S(x-y)+wS(x+y).
\]
For a locally finite counting measure $\xi$ on $[0,\infty)$ put
\[
              Z_\xi=b\delta_0+\sum_{x\in\xi}(\delta_x+\delta_{-x}).
\]
We allow multiplicities and additional pairs at zero. Use
$\widehat f(u)=\int f(x)e^{-2\pi iux}\,dx$ and call the real even
Schwartz functions with Fourier support compactly contained in
$(-1/2,1/2)$ the test class $\mathcal B$.

**Theorem (Determination at half bandwidth).**
Almost surely for $\xi=\Xi_b$, the following holds simultaneously
for **every** locally finite counting measure $\eta$ on $[0,\infty)$
of polynomial growth:
\[
      Z_\eta(f)=Z_\xi(f)\quad(f\in\mathcal B)
                       \quad\Longrightarrow\quad \eta=\xi.       \tag{1}
\]
The two measures in the comparison use the same $b$.
The [converse construction](#sharpness-even-for-joint-laws-of-raw-statistics)
shows that every smaller fixed bandwidth fails, even for simple
processes that agree pathwise on every permitted statistic.

The proof uses the symmetry of the zeros. The low frequencies
determine a normalized entire function up to a multiple and
possibly an additive constant. In odd sign parity removes the
constant. In even sign we prove that the model entire function
has both positive maxima and negative minima arbitrarily close
to zero. Adding any nonzero constant would violate the
real-zero property at one of these extrema.

## Consequence for interval twists

Use the notation of [the zero density note](HECKE_DYADIC_ZEROS.md#conclusions)
and prefix its equations with Z. Take $E=[1,-1,1,-9,-8]$, fixed
$\delta=\pm1$ and $D=\delta P$ for a uniform product $P$ of $k$
distinct primes in $[X,2X]$, $k\to\infty$ and $k=X^{o(1)}$.
Write $L=2k\log X$, $w=W(E_D)$ and $\mathbb E_b$ for conditioning
on $w=(-1)^b$. Let $\xi_D$ be the nonnegative pair process of
Z(3), so $Z_{\xi_D}(f)=Z_L(f)$ includes all central copies.

**Corollary (A box criterion for all levels).**
Assume [elliptic RH (E)](HECKE_DYADIC_ZEROS.md#inputs-and-comparison).
For each sign the following are equivalent.

1. Z(3) holds without any Fourier restriction at every fixed level.
2. For every $m\ge1$ and $f_1,\ldots,f_m\in\mathcal B$,
   \[
     \mathbb E_b\prod_i Z_L(f_i)
               \longrightarrow \mathbb E\prod_i Z_{\Xi_b}(f_i). \tag{2}
   \]
3. The [distinct-prime identity (5)](HECKE_DYADIC_FOURIER.md#which-signed-prime-sums-are-missing)
   holds for lists in $\mathcal B$ of every fixed length.

Thus only primes $p<X^k$ are needed in this arithmetic criterion.
The bound is on **each** frequency, with no bound on their sum.
The known theorem has $\sum_i |u_i|\le1/2$. In particular the
mixed moments of tests of individual bandwidths $0.4$ and $0.3$
are still required. The right sides are the full orthogonal
moments, which need not be Gaussian.

It matters that (2) uses **raw products**, allowing repeats of
the same index. The [smooth countermodels](HECKE_DYADIC_FOURIER.md#what-the-restricted-laws-cannot-determine)
match even the factorial moments in this box. Recovering a raw
product from factorial moments merges arguments on diagonals,
which can take a test outside the box.

**Proof of the corollary from (1).**
Use the [431 specialization](HECKE_DYADIC_FOURIER.md) of Z(8)–Z(9)
and the large sieve proof of Z(3), with Taylor supplying the fixed
symmetric-square input. Thus (E) is the only direct December input.
Unrestricted factorial moments imply (2) by partitions. Equivalence
of (2) and the prime criterion follows from the formal logarithm
argument in the proof of the distinct-prime identity. Removing the
deterministic mean and the quadratic factor is invertible using
sublists alone, so there is no bandwidth increase in that step.

Conversely, Z(8) bounds all moments of
$\int(1+x^2)^{-1}\,d\xi_D(x)$ uniformly. The laws are tight for
vague convergence of counting measures on the closed half-line
by the resulting compact interval count bounds. Every subsequential
limit is almost surely of polynomial growth, by truncation of
the same integral. Products of Schwartz sums pass to the limit
in expectation by cutting off the tails and using higher moments
for uniform integrability. This applies also to ordered distinct
tuples, since one can invert on partitions with restriction to
the appropriate diagonals, without requiring simplicity.

All finite vectors of the model test sums are moment determinate.
Indeed for nonnegative bounded integrable $g$ on the half-line,
\[
   \mathbb E\exp(\Xi_b(g))
      \le \exp\left(2\int_0^\infty(e^{g(x)}-1)\,dx\right)
\]
by product expansion and Hadamard's inequality. Apply this to
linear combinations of absolute values. Thus (2) identifies the
joint law of a countable dense list of test sums. Take dense
lists on a compact exhaustion of the open frequency interval in
the smooth test topology. Equality on the list implies equality
on $\mathcal B$ for measures of polynomial growth. Couple any
subsequential limit to the model by conditioning both on this
common list, using regular conditional distributions on the
standard Borel spaces of counting measures. Equation (1) gives
equality almost surely in the coupling. This identifies every
subsequential law, and the moment bounds give the unrestricted
densities.

## Comparison and determinantal facts

[Lagarias–Rodgers, Theorem 1.8](https://arxiv.org/pdf/1907.03391v3)
treat band-limited factorial correlations of the translation-invariant
sine process and lattice processes. [Ghosh–Lebowitz, Theorem 1.4](https://arxiv.org/pdf/1707.04328v1)
recover the restriction to a bounded domain from its complement
for random measures with a gap in their structure function. Our
gap concerns the Fourier transform of the **difference** of two
realizations, with no agreement assumed outside a bounded set.
[Najnudel–Nikeghbali, Theorem 1.2](https://arxiv.org/pdf/2202.04284v2)
relate convergence of zero processes and random holomorphic functions
for vertical zeta statistics. Here the paired product needs no
principal value, and we must prove uniqueness from a proper
frequency interval.

The projection realization of $K=K_b$ by parity restriction of
the full-line sine projection is given in
[the Fourier note](HECKE_DYADIC_FOURIER.md#what-the-restricted-laws-cannot-determine).
We use [Hough–Krishnapur–Peres–Virág, Theorems 7 and 22](https://arxiv.org/pdf/math/0503110v2)
for existence and the Bernoulli representation of counts on
bounded intervals. For any of the projections $P$ below we have
for a real test $g$
\[
 \operatorname{Var}_P\sum g(x)
      =\frac12\iint_{(0,\infty)^2}|g(x)-g(y)|^2 |P(x,y)|^2\,dx\,dy . \tag{3}
\]
This follows from the first two correlations and $P^2=P$,
first for bounded compact tests and then by truncation for the
bounded integrable tests used here. On a bounded interval $I$,
writing $N(I)$ for the count, the Bernoulli product gives
\[
             |\mathbb E_P(-1)^{N(I)}|
             \le \exp(-2\operatorname{Var}_P N(I)),             \tag{4}
\]
since $|1-2p|\le e^{-2p(1-p)}$.


When summing over $j$ ordered distinct points $\mathbf x$, integrate
against $\rho_j(\mathbf x)=\det K(\mathbf x,\mathbf x)$ and use
for the remaining process the projection $K-Q$, where $Q$ projects
onto the span of the $j$ sections $K(\cdot,x_i)$. Indeed off the
zero set of the determinant the Gram matrix is invertible, and
the Schur complement gives all remaining correlations as
$\rho_{j+l}/\rho_j$. These determine the reduced Palm law by
product expansion on bounded sets, absolutely convergent since
the diagonal is at most 2. This also proves the integration
rule, first for local products and then by measure uniqueness.
The model is simple and has no point at zero. Almost surely
$N((0,R])/R\to1$ since the mean is $R+O(1)$ and the variance
at most the mean. Apply Chebyshev and Borel–Cantelli at the
squares, then use monotonicity.

## The paired product

For any counting measure of linear growth $N([0,R])=O(1+R)$ set
\[
           G_\xi(z)=(z/i)^b\prod_{y\in\xi}\frac{y^2-z^2}{y^2+1}.
\]
It converges locally uniformly, has only real zeros, takes value
one at $i$ and is positive on the positive imaginary axis.
We claim that almost surely for the model
\[
             \log G_\xi(it)=\pi t+(1/2+o(1))\log t
                         \qquad(t\to\infty).                     \tag{5}
\]
For $z=s+ia$ with $a\ge1/2$ write
\[
 f_z(y)=\tfrac12\log
       \frac{((y-s)^2+a^2)((y+s)^2+a^2)}{(1+y^2)^2},
 \qquad
 \widehat f_z(u)=
 \frac{e^{-2\pi |u|}-e^{-2\pi a|u|}\cos(2\pi su)}{|u|}.
\]
The transform follows by differentiation of the logarithms
or Fourier inversion, with value $2\pi(a-1)$ at zero. Thus
\[
 \mathbb E\log|G_\xi(z)|
  =b\log|z|+\pi(a-1)+\tfrac w2\int_0^1\widehat f_z(u)\,du
  =\pi(a-1)+\tfrac12\log|z|+O(1).
\]
Indeed the integral to infinity is $f_z(0)/2=\log|z|$ and
the discarded tail is bounded. By (3), $|K(x,y)|\ll|x-y|^{-1}$
and Plancherel on the line applied to differences of $f_z$,
\[
 \operatorname{Var}\log|G_\xi(z)|
   \ll\int_{\mathbb R}|u|\,|\widehat f_z(u)|^2\,du
   \ll \log(2+|z|).                                               \tag{6}
\]
For the last bound split at $(2+|z|)^{-1}$ and 1, using
$|\widehat f_z|\ll 1+|z|$ near zero. For $z=it$, differentiation
in $\log t$ gives a test with transform $2\pi t e^{-2\pi t|u|}$,
so the centered derivative has bounded second moment. Differentiation
is legitimate by the locally uniform integrable tails in $y$.
At $\log t=j^2$ the centered error divided by $j^2$ tends to
zero almost surely by (6) and Borel–Cantelli. Over the next
$2j+1$ units of log time the integral of the absolute centered
derivative has second moment $O(j^2)$ by Cauchy–Schwarz. The
same argument bounds the increments by $o(j^2)$ almost surely.
This proves (5).

## Small extrema of both signs

Here take $b=0$. [Soshnikov, Theorem 1](https://arxiv.org/pdf/math/0506286v2)
proves a Poisson limit for extreme gaps under translation-invariant
kernel hypotheses. We need a parity refinement and a bound on the
product at the gaps for a reflected kernel. We give the estimates.

Fix $1/4<\alpha<1/3$, $d=R^{-\alpha}$, and count pairs
$x,x+h$ with $R\le x\le2R$, $0<h<d$. The Gram matrix in the
basis $K_x,(K_{x+h}-K_x)/h$ is
$\operatorname{diag}(1,\pi^2/3)+O(h+1/R)$, uniformly by Taylor
expansion of $S$ and the derivative bounds on the reflected
term. Thus $\rho_2(x,x+h)=(\pi^2/3+o(1))h^2$, and the expected
count $M\sim\pi^2 Rd^3/9$ diverges. Both basis functions are
$O((1+|y-x|)^{-1})$ at $y$, so the rank-two Palm deletion satisfies
\[
                         Q(y,y)\ll(1+|y-x|)^{-2}.                \tag{7}
\]

For an interval $I=(a,c)$ of length $l\ge2$ in the half-line,
the count variance is at least $c_0\log l-O(1)$ for some $c_0>0$.
In (3) take $x=c-u$, $y=c+v$ with $0<u,v<l/2$. Use
$|A+B|^2\ge |A|^2/2-|B|^2$. The main contribution is bounded
below by a constant times $\int_0^{l/2}r S(r)^2\,dr$, and
the reflected square costs $O(1)$ since $x+y\gg l$. Under a
Palm deletion of rank at most four, the variance drops by
at most four. Indeed the compression $A$ of the kernel to $I$
changes to $A-\Delta\ge0$, with $\Delta\ge0$ of trace at most
four. In $\operatorname{tr}(A-A^2)$ use
$\operatorname{tr}(\Delta(2A-\Delta))\ge0$. Thus by (4) the
count parity becomes uniform as $l\to\infty$ even after these
deletions.

In particular the number of pairs of each parity of $N((0,x))$
has expectation $(1/2+o(1))M$ and variance $o(M^2)$. For the
second assertion consider two pairs with left endpoints $x<x'$.
For $x'-x\ge\sqrt R$ the joint parity probabilities are
$1/4+o(1)$ under four-point conditioning. Apply (4) to the
two initial intervals and to their difference, accounting for
the fixed points by deterministic signs. The integrated second
moment here is at most $(1/4+o(1))M^2$ including both orders,
since the Gram determinant is at most the product of the two
pair determinants. The same bound on the determinant for closer
disjoint pairs gives $O(M^2/\sqrt R)$. Pairs sharing exactly
one point cost $O(Md)$ by $\rho_3\le2\rho_2$ with the other
point within $2d$ of the pair. Identical pairs cost $M$.
The expected count of nonconsecutive pairs is also $O(Md)$.

Under two-point conditioning, **including** the points $x,x+h$
in the product, the mean of $\log|G_\xi(x+i)|$ is
$\tfrac12\log R+O(1)$ and its variance $O(\log R)$, uniformly.
Indeed, writing $f=f_{x+i}$,
$|f(y)-f(x)|\ll 1+\log(1+|y-x|)$ by the logarithmic formula.
In $f(x)+f(x+h)-\int f(y)Q(y,y)\,dy$ the constant $f(x)$
cancels by rank, leaving $O(1)$ by (7). For the variance use
$|K-Q|^2\le2|K|^2+2|Q|^2$ in (3). The additional integral is
$O(1)$ by subtracting $f(x)$, using (7) and $Q^2=Q$.

Fix $0<\epsilon<2\alpha-1/2$. All but an expected $o(M)$
of the pairs satisfy both
\[
 |G_\xi(x+i)|\le R^{1/2+\epsilon},\qquad
 h\sum_{s\in\xi,\ s<x}\left(
   \frac1{\sqrt{1+(s-x)^2}}+\frac1{\sqrt{1+(s+x)^2}}
                  \right)\le 1 .
\]
Use Chebyshev for the first bound and the intensity at most
two for the second, whose left side has conditional mean
$O(d\log R)$. For consecutive pairs satisfying the bounds,
compare factors at $y\in[x,x+h]$ and $x+i$. The two endpoints
cost $O(h^2)$ together. For $s>x+h$ the ratio is at most one
since $s^2-y^2\le s^2-x^2$. For $s<x$ bound the two linear
factors separately by $1+h/\sqrt{1+(s\pm x)^2}$ after division.
Consequently
\[
              \max_{[x,x+h]} |G_\xi|
                 \ll R^{1/2+\epsilon-2\alpha}=o(1).
\]
The sign on the interior is $(-1)^{1+N((0,x))}$. With
probability tending to one both signs occur among these gaps
by the two variance bounds and Markov's inequality. Taking a
subsequence with summable failure probabilities proves the
claimed almost sure existence of positive maxima and negative
minima approaching zero.

## Uniqueness from the open interval

Fix a model realization with the almost sure properties above.
Let $\eta$ satisfy the hypothesis of (1). Testing at scale $R$
with $f(x/R)$ for a nonnegative $f\in\mathcal B$ at least one
on $[-1,1]$ gives linear growth for $\eta$. Such an $f$ is
obtained by squaring and dilating a real band-limited Schwartz
function nonzero at zero. In fact $N_\eta([0,R])/R\to1$.
For any even Schwartz $f$ with compact Fourier support the scaled
sums divided by $R$ agree eventually and converge to $\int f$
by the model density. Approximation by smooth Fourier truncation
extends this to all even Schwartz tests by linear growth, and
smooth upper and lower bounds for the interval give the assertion.

On the positive imaginary axis
\[
  \frac{d}{dt}\log\frac{G_\eta(it)}{G_\xi(it)}
    =(Z_\eta-Z_\xi)\left(\frac{t}{t^2+x^2}\right)
    =O(e^{-\pi t}).                                               \tag{8}
\]
Indeed cut the transform $\pi e^{-2\pi t|u|}$ smoothly to one
times itself through $|u|=1/2-2/t$ and to zero beyond $1/2-1/t$
using a fixed rescaled transition. The retained inverse is
$O_t((1+x^2)^{-1})$ even with the cusp at zero. Multiply by
$\psi(\varepsilon x)$ for even $\psi\in\mathcal B$ with
$\psi(0)=1$ and let $\varepsilon\downarrow0$ to use (1)'s
hypothesis by dominated convergence. The discarded inverse is
$O(e^{-\pi t}t^{-1}(1+|x|/t)^{-2})$ by the $L^1$ bounds for
the tail and its second derivative. Linear growth proves (8).

Integration to infinity gives $c>0$ with
$G_\eta(it)/G_\xi(it)=c+O(e^{-\pi t})$. Hence
$H=G_\eta-cG_\xi$ satisfies $|H(\pm it)|\le t^{1/2+o(1)}$
by (5) and parity. Both products have exponential type at
most $\pi$ since $|G(z)|\le G(i|z|)$. Also for either product
\[
        \limsup_{t\to\infty}t^{-1}\log|G(t)|
              \le \int_0^\infty \log|1-s^{-2}|\,ds=0 .
\]
For positive ordinates use $(y^2+1)^{-1}\le y^{-2}$ and
rescale $s=y/t$. Truncate the logarithm from below at its
singularity at one and drop the negative tail beyond a fixed
large cutoff. Density one gives the integral on each remaining
compact subinterval of $(0,\infty)$. Below $\epsilon$, dyadic
summation with the linear count bound and a fixed first positive
ordinate costs $O(\epsilon(1+|\log\epsilon|))$ in the limsup.
Zeros at zero cost $O(\log t)$ before division. Remove the
truncations. The primitive
$(s-1)\log|s-1|+(s+1)\log(s+1)-2s\log s$ gives the evaluation.

Thus $H$ has zero exponential type. Indeed in each quadrant
apply Phragmén–Lindelöf after multiplication by an exponential
of a linear function of modulus factor
$e^{-\epsilon(|\Re z|+|\Im z|)}$ there, then let $\epsilon$
decrease to zero. Divide $H$ by $(1+z)^{3/4}$ on the right
half-plane and by $(1-z)^{3/4}$ on the left. Both quotients
are bounded on the imaginary axis and hence throughout their
half-planes. To see the endpoint assertion, on a half-disk of
radius $R$ the log modulus has upper bound $o(R)$ on the arc,
whose harmonic measure at fixed $z$ is $O_z(1/R)$ by odd
reflection of the arc data across the diameter and the Poisson
formula. Let $R\to\infty$. Cauchy's estimates now make $H$
constant.

For $b=1$ the constant vanishes by oddness. For $b=0$ it
is real. Every real paired product satisfies
$(G')^2-GG''\ge0$ on the real axis by logarithmic differentiation,
strictly off its zeros when it has zeros. At a positive maximum
of $G_\xi$ between consecutive zeros, $G_\eta'=0$ and
$G_\eta''=cG_\xi''<0$, forcing $G_\eta\ge0$. At a negative
minimum we get $G_\eta\le0$. The small extrema force the
constant to be both nonnegative and nonpositive. This proves
$H=0$ and (1) by equality of the zero multisets.

## Sharpness even for joint laws of raw statistics

**Theorem (Smaller bandwidths).**
For every $0<a<1/2$ and
either parity there is a different law of a simple process
$\eta$ on $(0,\infty)$ coupled to $\xi=\Xi_b$ such that almost
surely
\[
      Z_\eta(f)=Z_\xi(f)\quad
      \text{for all Schwartz }f\text{ with }
                          \operatorname{supp}\widehat f\subset[-a,a].
                                                                    \tag{9}
\]
The perturbation can move every point by at most any prescribed
positive amount, with displacements tending to zero. Local
counts still have all exponential moments. Thus the threshold
in (1) is sharp as a determination statement, even with access
to all joint moments in a smaller fixed box. This says nothing
about obstructions specific to arithmetic measures.

For comparison, [Kolountzakis–Lev, Theorem 2.1](https://arxiv.org/pdf/1505.06833v2)
give Kargaev's small perturbations of the integer lattice with a
Fourier gap $(-a,a)$, $a<1/2$, for the difference of counting
measures, by differentiating their (2.1). We perturb the random
paired products themselves.

**Proof.** Almost surely
\[
               N((0,R])=R+O_\xi(\log(2+R)).                      \tag{10}
\]
Indeed the variance is $O(\log(2+R))$ by (3), integrating
$|K(x,y)|^2\ll(1+|x-y|)^{-2}$ across $R$. By the Bernoulli
representation the centered log moment generating function at
$\pm1$ is at most a constant times the variance. For one
Bernoulli variable use $e^u\le1+u+C u^2$ for $|u|\le1$ on
the centered variable. Exponential Markov with a sufficiently
large multiple of $\log(2+R)$ and Borel–Cantelli at the integers
give (10) by monotonicity. Also almost surely, for some random
$\kappa>0$, the disks about each $\pm x$, $x\in\xi$, of radii
$\kappa(1+x)^{-3}$ are disjoint, avoid zero, and avoid all
vertical lines of integer real part. Indeed on $[n,n+2]$
the expected number of pairs within $10n^{-3}$ or points
within $10n^{-3}$ of an integer is $O(n^{-3})$ by bounded
correlations. Deal with finitely many remaining distances by
simplicity and absolute continuity. Decrease $\kappa$ to be
below both $1/4$ and the desired bound on displacement.

Put $P(z)=i^b G_\xi(z)$, real on the real axis. Uniformly
for $z=s+it$ of large modulus, outside the disks,
\[
           \log|P(z)|\ge\pi|t|-O_\xi(\log^2(2+|z|)).             \tag{11}
\]
For $|t|\ge1$, compare $\xi(f_z)$ (using $|t|$ for the
imaginary part) with $\int_0^\infty f_z(y)\,dy=\pi(|t|-1)$.
By (10) the error is bounded by a constant times
$\int_0^\infty\log(2+y)|f_z'(y)|\,dy$. Up to $2|z|+2$ use
the three separate derivatives bounded by constant multiples
of $(1+|y-s|)^{-1}$, $(1+|y+s|)^{-1}$ and $(1+y)^{-1}$.
Further out the leading terms cancel and the derivative is
$O((1+|z|)^2/y^3)$. This proves (11) there. For $|t|<1$
compare with $s+i$. The linear factors at distance more than
one in real part lose $O((s\pm x)^{-2})$ each in the logarithm,
a total $O_\xi(\log(2+|s|))$ by (10) on unit intervals.
There are $O_\xi(\log(2+|s|))$ closer factors, each losing
$O_\xi(\log(2+|s|))$ by the disk exclusion. This proves (11).

Choose $\sigma>0$ with $2\sigma\sum_{j\ge1}j^{-2}=\tau<\pi-2\pi a$
and set
\[
          h(z)=z^b\prod_{j\ge1}
                \left(\frac{\sin(\sigma z/j^2)}{\sigma z/j^2}\right)^2.
\]
The product converges locally uniformly. It is positive on the
positive real axis except at a fixed countable set, almost surely
avoiding all the points of $\xi$ there. Moreover
\[
                |h(z)|\ll (1+|z|)^b
                         \exp(\tau|t|-c_\sigma\sqrt{|z|}).
\]
Use $|\sin u/u|\le e^{|\Im u|}\min(1,1/|u|)$ and save at least
a factor two on each $j\le\sqrt{\sigma|z|/2}$. Thus $h/P$ is
bounded off the disks, with the origin removable. Choose a
positive random $\epsilon$ so small that $|\epsilon h/P|<1/2$
there. All choices can be made measurably by first admissible
dyadic sizes, taking suprema by continuity on compact sets
and using a countable exhaustion.

By Rouché, $P+\epsilon h$ has exactly one zero in each disk.
It is real by conjugation and simple by the count. The origin
keeps multiplicity $b$ and there are no other zeros. Parity
is unchanged. Let $\eta$ be the positive zeros, measurable for
example by isolation in the ordered disks. Its first point
is strictly larger than that of $\xi$ since $P$ is positive
up to the first point and $h$ is nonnegative there and positive
at that point. The laws are different. Counts on bounded
intervals are dominated by the model counts on enlarged
intervals, so have exponential moments of every order.

Finally integrate $f$ times the difference of the two logarithmic
derivatives around $[-n,n]+i[-n,n]$ for large integers $n$.
Integrating by parts on this contour gives
\[
           -\oint f'(z)\log(1+\epsilon h(z)/P(z))\,dz .
\]
The branch near one is single valued there. The expression
tends to zero since $|f'(s+it)|\ll_f e^{2\pi a|t|}$ by Fourier
inversion, while (11) gives exponential decay in $|t|$ at
rate $\pi-\tau>2\pi a$ and the remaining square-root saving
dominates both the log-squared loss and the contour length.
By residues and Schwartz decay on the line this proves (9).
