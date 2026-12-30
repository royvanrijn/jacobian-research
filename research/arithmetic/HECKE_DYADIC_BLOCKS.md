# A one-sided test for the full half-bandwidth box

Use the notation of [the rigidity theorem](HECKE_DYADIC_RIGIDITY.md).
For the twists of $[1,-1,1,-9,-8]$ by $D=\delta P$ take $\delta$
fixed and $P$ a uniform product of $k$ distinct primes in $[X,2X]$,
$k\to\infty$, $k=X^{o(1)}$, $L=2k\log X$. Work separately at each
root sign $w=(-1)^b$. Assume [elliptic RH (E)](HECKE_DYADIC_ZEROS.md#inputs-and-comparison).
This is the only direct December input to the criterion.

Write $\mathcal B$ for real even Schwartz tests of Fourier support
compact in $(-1/2,1/2)$. Define
\[
  Y(f)=Z(f)-\mu(f),\qquad \mu(f)=\widehat f(0)+f(0)/2,\qquad
  V(f,h)=4\int_0^\infty u\,\widehat f(u)\widehat h(u)\,du .
\]
Here $Z$ counts both members of each zero pair and all central
copies. A star denotes the orthogonal model at the same sign.
Use the probabilists' Hermite polynomials
$e^{tx-t^2/2}=\sum_{j\ge0}H_j(x)t^j/j!$.

Choose **one** nonzero nonnegative $g\in\mathcal B$ and normalize
$V(g,g)=1$. Its bandwidth can be arbitrarily small, by taking a
square and dilating before normalization. Let $f$ run through
$\mathcal B$ with $V(f,f)=1$, $V(f,g)=0$. Write $C_X(j,2m;f)$
for [the left side of (5)](HECKE_DYADIC_FOURIER.md#which-signed-prime-sums-are-missing)
with $j$ copies of $g$ and $2m$ copies of $f$. Explicitly, with
$p_i$ distinct outside the fixed exceptional set,
\[
 C_X=\sum_{\mathbf p}\mathbb E_b\chi_D(\prod_i p_i)
          \prod_{i\le j}a_{p_i}(g)
          \prod_{j<i\le j+2m}a_{p_i}(f),\qquad
 a_p(f)=-\frac{2\lambda_p\log p}{L\sqrt p}\widehat f(\log p/L).
\]
Its target is
$C_*(j,2m;f)=\mathbb E_* H_j(Y(g))H_{2m}(Y(f))$.

**Theorem (Sparse blocks of upper bounds).**
The unrestricted orthogonal densities at every level are equivalent
to the following estimates. For each fixed $m\ge0$ and $f$ as above
there are a constant $c>0$ and arbitrarily large even $N$ such that
for every integer $10^{-14}N\le j\le N$,
\[
 \limsup_{X\to\infty}\big(C_X(j,2m;f)-C_*(j,2m;f)\big)
                         \le \sqrt{j!}\, e^{-c\sqrt N}.          \tag{1}
\]
For $m=0$ there is no $f$ dependence. The blocks and $c$ may
depend on $m,f,b$. The constants delimiting the blocks are chosen
for a simple proof.

Thus there is no need to evaluate any given finite set of missing
moments separately. Only upper bounds are required, with no bound
on the gaps between blocks. All but a fixed even number of factors
are copies of the same low-frequency test. Both parities of $j$
enter. Orders are fixed when taking the arithmetic limit.
**Estimate (1) is open.** In particular large moments of shrinking
bandwidth do not supply it for a fixed $g$.

## Why blocks work

An even moment estimate at the top controls the tails. On a
shorter interval of Fourier arguments of order $\sqrt N$ this
allows a finite Hermite expansion. Positivity on the real axis
bounds all negative errors in that expansion by the positive
errors and a small remainder. We use both the original measure
and its weighting by the nonnegative zero sum $Z(g)$. This
recovers a Fourier estimate on a half-line-supported measure.
The logarithmic integral in the Paley–Wiener theorem diverges
even on arbitrarily sparse intervals of fixed relative width.

For comparison, [Bhowmik–Ray–Sen, Theorems 1.2 and 2.2](https://arxiv.org/pdf/1605.09616v1)
state the half-line logarithmic integral criterion and an open-set
uniqueness theorem with decreasing radial decay parameter. We need
no monotonicity of the decay across the gaps. We include the
half-line argument for finite measures.

### A moment lemma

Let $\nu,\nu_*$ be finite positive measures supported on
$[-d,\infty)$, $d>0$, with moments of every order. Assume
\[
         \log\left(1+\int e^{t|x|}\,d\nu_*(x)\right)=o(t^2)
                                     \qquad(t\to\infty).          \tag{2}
\]
If for some $c>0$ on arbitrarily large even blocks as in (1)
\[
      \int H_j\,d(\nu-\nu_*)\le \sqrt{j!}\,e^{-c\sqrt N}
                        \quad(10^{-14}N\le j\le N),               \tag{3}
\]
then $\nu=\nu_*$.

First take the even $j$ estimates. The same estimates, up to a
smaller $c$, hold for the two measures multiplied by $x+d$, for
even $j$ between $10^{-13}N$ and $N-2$. Indeed
$(x+d)H_j=H_{j+1}+dH_j+jH_{j-1}$ has nonnegative coefficients
in this basis. Condition (2) also persists. Write $\lambda,\lambda_*$
for either pair. Use $M=N-2$ for both, and keep the even estimates
for $10^{-12}M\le j\le M$.

All roots of $H_j$ are real of modulus $\le2\sqrt j$ by its
three-term recurrence. It is the characteristic polynomial
of the symmetric tridiagonal matrix with zero diagonal and
off-diagonal entries $\sqrt1,\ldots,\sqrt{j-1}$, so the row
sum bound suffices. For all sufficiently large $M$ in the blocks,
\[
           \int |x|^M\,d(\lambda+\lambda_*)\le(20\sqrt M)^M.     \tag{4}
\]
Indeed (2) and $u^M\le(M/(et))^M e^{tu}$ for $u\ge0$, with
$t=\sqrt M$, give the starred bound with $\sqrt M$ in place
of $20\sqrt M$. Hence $\int |H_M|\,d\lambda_*\le(4\sqrt M)^M$
for large $M$. Use the upper estimate at $M$ and note that
$H_M(x)\ge(|x|/2)^M$ for $|x|\ge4\sqrt M$, whereas inside
it has modulus at most $(6\sqrt M)^M$. Fixed measure masses
are absorbed by the constants. This proves (4).

Take $5\cdot10^{-5}\sqrt M\le t\le10^{-4}\sqrt M$. Set
\[
 P_z(x)=\sum_{0\le j\le M,\ j\ {\rm even}} H_j(x)z^j/j!.
\]
For $z=t,it$, integration of $P_z$ against either measure
differs from integration of $e^{-z^2/2}\cosh(zx)$ **restricted
to** $|x|\le100\sqrt M$ by $O(e^{-M})$. In that region use
the Taylor remainder on $|z|=.01\sqrt M$ for the generating
function. The maximum is $\le e^{1.001M}$ and the radius ratio
at most $.01$. Outside the region use
\[
        |P_z(x)|\le
        \left(\frac{|x|}{100\sqrt M}\right)^M
                      e^{102t\sqrt M}
\]
by the root bound, then (4).

Put $d_j=\int H_j\,d(\lambda-\lambda_*)$. On the real axis
the truncated arithmetic integral is bounded below by
$-O(e^{-M})$ by positivity, while the starred integral is
at most $e^{-t^2/2+o(M)}+O(e^{-M})$ by (2). Therefore
\[
 e^{-t^2/2}\sum_{j\le M,\ j\ {\rm even}} |d_j|\,t^j/j!
 \ \le\
 2e^{-t^2/2}\sum_{j\le M,\ j\ {\rm even}} (d_j)_+\,t^j/j!
       + e^{-t^2+o(M)}+O(e^{-M}).                                \tag{5}
\]
The right side is $O(e^{-c_1\sqrt M})$ for some $c_1>0$.
In the tested range use (3) and Cauchy–Schwarz,
$\sum_{j\le M} t^j/\sqrt{j!}\le\sqrt{M+1}\,e^{t^2/2}$.
Below the range (4) and Hölder give
$|d_j|\ll(23\sqrt M)^j$ for large $M$. With $\beta=10^{-12}$
the unnormalized contribution is at most
\[
   O\big((M+1)\exp(\beta M\log(.0023e/\beta))\big).
\]
Here $\beta\log(.0023e/\beta)<3\cdot10^{-11}$, whereas
$t^2/(2M)\ge1.25\cdot10^{-9}$.

Taking $z=it$ and restoring the excluded tail of the cosine
integral by (4), we get
\[
   \left|\int\cos(tx)\,d(\lambda-\lambda_*)\right|
                                  \ll e^{-c_1\sqrt M}.            \tag{6}
\]
Apply this for both weights. For $\Delta=\nu-\nu_*$ we now
control the real part of $\int e^{itx}x\,d\Delta$ by subtraction.
Its imaginary part is minus the derivative of
$\int\cos(tx)\,d\Delta$. On the middle half of the same interval
that derivative is $O(e^{-c_1\sqrt M/2})$ by a difference quotient
of step $e^{-c_1\sqrt M/2}$ and the bounded second derivative.

The Fourier integral of $x\,d\Delta$ with phase $+itx$,
multiplied by $e^{itd}$, extends to a bounded holomorphic
function on the upper half-plane, continuous up to the boundary.
If nonzero it has finite integral of the negative part of its
boundary log modulus against $dt/(1+t^2)$. Indeed map a point
where it is nonzero to the center of the disk, apply the
sub-mean inequality for the log modulus on concentric circles
and Fatou to a constant upper bound minus that log modulus.
The boundary weight obtained is comparable to $(1+t^2)^{-1}$.
But each of our middle intervals contributes at least a constant,
and we may choose infinitely many disjoint ones. Thus $x\,d\Delta=0$
by Fourier uniqueness. Equation (6) rules out a remaining atom
at zero, proving the lemma.

## Applying the lemma

First verify (2) for the model law of $Y(g)$, even after
weighting by any fixed nonnegative polynomial in finitely many
test sums. On a unit interval $[l,l+1]$ in the positive
half-line the kernel $S(x-y)+wS(x+y)$ is a Gram kernel
from the parity combinations of $e^{\pm 2\pi iux}$ for
$|u|\le1/2$, with the normalization $1/\sqrt2$. Taylor
expand the exponentials in $x-l$ to degree $r-1$. The feature
operator has a rank at most $r$ approximation with
Hilbert–Schmidt error $\ll C^r/r!$, uniformly in $l$. Thus
the $(r+1)$st compression eigenvalue is $O(C^{2r}/(r!)^2)$
by the variational principle. By the [Bernoulli count
representation](HECKE_DYADIC_RIGIDITY.md#comparison-and-determinantal-facts)
the log moment generating function of the count at $t>2$ is
$O(t^2/\log t)$. Indeed split the sum of
$\log(1+(e^t-1)\lambda_i)$ at $\lceil 3t/\log t\rceil$,
using Stirling for the tail. Jensen with the summable interval
suprema of $|g|$ gives (2) including both signs of each pair
and the bounded deterministic term. All polynomial weights
in question have finite second moments, so Cauchy–Schwarz
gives the weighted assertion.

Take a subsequential zero law as in the
[proof of the box criterion](HECKE_DYADIC_RIGIDITY.md#consequence-for-interval-twists).
Tightness and uniform integrability at all fixed orders follow
there from (E). Along this subsequence the distinct-prime
coefficient $C_X$ converges to
\[
                 \mathbb E H_j(Y(g))H_{2m}(Y(f)).              \tag{7}
\]
Indeed the linear terms in the formal logarithm are the centered
sums up to vanishing errors, the mixed quadratic term is zero
in the limit by orthogonality, and the two pure quadratic
coefficients are $-1/2$. This is precisely the argument of
[the distinct-prime identity](HECKE_DYADIC_FOURIER.md#which-signed-prime-sums-are-missing)
with repeats of the tests but distinct primes. It also proves
necessity of (1).

For sufficiency use (1) with $m=0$. Since $Y(g)\ge-\mu(g)$,
the lemma with $d=\mu(g)$ identifies its law with the model.
For any $m\ge1$ choose $C_m$ so that $H_{2m}(x)+C_m\ge0$
on the line. Apply the lemma to the laws of $Y(g)$ weighted
by $H_{2m}(Y(f))+C_m$. The added constants cancel from (3)
because the unweighted laws already coincide. Hence for all
$f,m$ the even conditional moments of $Y(f)$ given $Y(g)$
agree with the model, in the sense of equality of weighted
measures.

### Recovering the signs of the statistics

Decompose each test into its projection on $g$ and its
$V$-orthogonal remainder. By polarization all joint moments
of even total degree in the remainders agree, including after
multiplication by any power of $Y(g)$. Hence the joint laws
agree after randomizing by one common fair sign on **all**
remainder statistics while leaving $Y(g)$ fixed. Indeed the
symmetrized model is moment determinate on each finite list
by (2) and the same bounds for other tests. Use a countable
dense list as in the box criterion.

To remove the randomization include in the list
$h_l(x)=h(x-l)+h(x+l)$, $l\ge1$ integral, with $h\in\mathcal B$
nonnegative and at least one on $[-1,1]$. Such an $h$ is obtained
by squaring and dilating. Every possible realization obeys
$Y(h_l)\ge-\mu(h_l)$ with $\sup_l\mu(h_l)<\infty$.
Reflection of the remainders would give
\[
                 2V(h_l,g)Y(g)-Y(h_l),\qquad |V(h_l,g)|\ll1.
\]
For the model this violates at least one of the lower bounds
almost surely. Indeed the unit interval counts are almost surely
unbounded. For each fixed $r$, the number of ordered distinct
$r$-tuples in $[l,l+1)$ has mean tending to a positive constant.
After translation the limiting kernel is $S(x-y)$ and its Gram
determinant is positive at distinct points by independence of
the corresponding exponentials. Second moments are uniformly
bounded by the factorial moment bounds. Covariances between two
such counts tend uniformly to zero as the interval separation
grows, by the determinant expansion and decay of cross entries.
Thus the average of these tuple counts over the first $J$ intervals
converges in mean square to that positive constant. The event
that all counts vanish has probability zero. Intersect over $r$.

Consequently the model symmetrization assigns exactly half its
mass to the set satisfying all the lower bounds. The arithmetic
limit itself assigns that set mass one. Equality after randomization
forces its reflected law to assign it zero mass. Restricting to
that set recovers equality of the original laws. The half-bandwidth
theorem now identifies every subsequential zero law, proving
sufficiency.
