# The Fourier support problem for twists by interval products

Take $E=[1,-1,1,-9,-8]$, fixed $\delta=\pm1$ and
$D=\delta\prod_{q\in J}q$ for a uniform $k$-subset of the primes
in $[X,2X]$, with $k\to\infty$ and $k=X^{o(1)}$. Put
$L=2k\log X$. Condition on either root sign $w=(-1)^b$ and write
$\mathbb E_b$ for this expectation. Use the normalization, set
$\Sigma$, and [elliptic RH (E)](HECKE_DYADIC_ZEROS.md#inputs-and-comparison)
of the zero density note. Equation numbers prefixed by Z refer to
that note. We treat (E) as an external assumption.

Write $\mathcal K_N(B)$ for [Z(3)](HECKE_DYADIC_ZEROS.md#conclusions)
through every level $1\le n\le N$, for coordinatewise even Schwartz
tests of total Fourier support $\sum_i|u_i|\le B$. The parameter
$B=\infty$ allows all such tests. We prove three facts about the gap
between the known $\mathcal K_N(1/2)$ and $\mathcal K_N(\infty)$.

* A signed estimate at **positive real shifts only** is necessary and
  sufficient at each support. The exact support is read from the
  exponential rate in a common integer shift. For unrestricted support
  there is also a criterion using bounded ratios with one denominator
  shift. Neither missing estimate is assumed in the other results.
* For **each sign**, termwise absolute values in the one-prime average
  give exponential growth for each test with compact Fourier support
  reaching past $1/2$, for density one of the subset sizes in growing
  blocks. The exponent is sharp. The signed average for the same
  test is bounded under (E).
* Even smooth simple point processes can have all the known restricted
  densities and the right central multiplicity while failing at
  **every** larger support. These examples concern the inference
  from restricted laws alone.

The arithmetic question for $B>1/2$ remains open. The reductions
use (E) through Z(7)–Z(9) and the large sieve proof of Z(3).
The absolute lower and upper bounds and the smooth examples are
**unconditional**. No rank converse is needed.

For this curve the [invariants](HECKE_DYADIC_GOLDFELD.md#the-parity-weights)
give multiplicative reduction at 431. Hence
[Taylor, Theorem B(2), p. 3](https://virtualmath1.stanford.edu/~rltaylor/twugkfin.pdf#page=3)
applies over $\mathbb Q$ with $m=2$, giving holomorphy and
nonvanishing at $s=2$ in classical normalization. This supplies
exactly (S) of the zero density note. In particular even the
known $\mathcal K_N(1/2)$ here needs only (E) from the December
announcements as a direct input. The elliptic preprint itself
uses the Dedekind preprint.

## Comparison with previous work

[Fiorilli–Parks–Södergren, Theorem 1.10 and Lemmas 4.1–4.2](https://arxiv.org/pdf/1405.5110v1)
reach support below one for the one-level statistic under RH and
elliptic curve RH, averaging with a smooth weight over squarefree
integers prime to the conductor. After squarefree inversion their
inner sum runs over all nonzero integers with a dilated weight.
The interval-product condition would remain inside that sum, so
the Fourier transform of their smooth weight does not give the
required Poisson estimate here.

[Mason–Snaith, §5.1, Conjecture 5.1 and Theorem 5.11](https://arxiv.org/pdf/1509.05250v2)
use a complex-shift ratios conjecture over positive fundamental
discriminants of even root sign and RH for a density formula.
We seek just limiting statistics for a different average. We do
not use their ratios conjecture or differentiate an asymptotic.

## An exact test at real shifts

Keep both signs of each zero ordinate and all central zeros in
$Z_L$, as in Z(7). On the model side add $b$ copies of zero to
the pairs $\pm x$ from the process on $(0,\infty)$ with kernel
\[
 K_b(x,y)=S(x-y)+wS(x+y),\qquad S(x)=\sin(\pi x)/(\pi x).
\]
Use $S(0)=1$. Denote the resulting sum by $Z_*$ and model
expectation by $\mathbb E_*$. For existence see
[the projection construction](#what-the-restricted-laws-cannot-determine)
below. Equivalently all polynomial expectations here are finite
partition sums of integrals of the determinants in Z(3).

For $t>0$ define
\[
 f_t(x)=\frac{2t}{t^2+4\pi^2x^2},\qquad
 \widehat f_t(u)=e^{-t|u|},\qquad
 H_D(t)=\frac{2}{L}\frac{\Lambda'_D}{\Lambda_D}(1+t/L)=Z_L(f_t),
 \qquad H_*(t)=Z_*(f_t).
\]
Here $\Lambda_D$ is the completed elliptic function centered at one.
Indeed by (E), order one as in Z(7), and the functional equation,
after extracting the central power the paired product has factors
$1+z^2/\gamma^2$ at $1+z$ for $\gamma>0$. It converges locally
uniformly since $\sum_{\gamma>0}\gamma^{-2}<\infty$, and evenness
makes the remaining linear exponential constant. Logarithmic
differentiation gives the displayed normalization, including $2/t$
per central copy.

**Theorem (Real shifts and total support).**
Fix a sequence of the families above and $0<B\le\infty$.
For integers $m\ge1$ put
\[
 d_n(m,\beta)=\limsup_{X\to\infty}
 \left|\mathbb E_b\prod_{i=1}^n H_D(m+\beta_i)
         -\mathbb E_*\prod_{i=1}^n H_*(m+\beta_i)\right|.
\]
Then $\mathcal K_N(B)$ is equivalent to
\[
            \limsup_{m\to\infty} d_n(m,\beta)^{1/m}\le e^{-B}
                   \qquad(1\le n\le N).                         \tag{1}
\]
It suffices to check $\beta_i=i+n a_i$ for all fixed integers
$a_i\ge0$. Necessity holds for any fixed nonnegative real offsets.
In particular the shifts tested may all be distinct. The outer
limit is taken **after** the family limsup. No error uniform in
the offsets is required.

At level one the target is explicit,
\[
              \mathbb E_* H_*(t)=1+\frac{1-we^{-t}}t .            \tag{2}
\]
Indeed the pair intensity is $1+wS(2x)$ and
$\widehat{S(2\,\cdot)}=\tfrac12 1_{[-1,1]}$ almost everywhere.
Add $2b/t$ at the origin. Thus for the present family Z(3) gives
an error of exponential base at most $e^{-1/2}$ in (1). Reaching
support one requires base at most $e^{-1}$. Beyond one even the
$-we^{-t}/t$ in (2) matters.

### Proof of the support criterion

Work with raw moment measures of the signed ordinates, that is,
the counting measures on the whole line raised to tensor
powers, with repeated indices allowed. Their discrepancies are
arithmetic minus model. Vanishing of those discrepancies on the
given tests through level $N$ is equivalent to $\mathcal K_N(B)$.
For even tests one can remove the $b$ forced copies by expanding
the tensor power, then divide by two per coordinate. Pass between
raw and distinct pair moments by partitions and Möbius inversion
as in the proof of Z(3). Identifying variables adds their Fourier
frequencies, and setting a coordinate to zero integrates out its
frequency. Neither increases total support.

Write $\|F\|_w=\sup_x |F(x)|\prod_i(1+x_i^2)$. The discrepancies
are bounded uniformly in this norm by Z(8) and the bounded
determinant densities (Hadamard's inequality gives $2^n$).
Moreover, the measures weighted by $\prod_i(1+x_i^2)^{-1}$
are tight. Indeed the count on each unit interval about $v$
has every fixed moment norm $O_p(1+\log(2+|v|))$ by the translated
test proof of Z(8). For the model use the factorial densities.
Sum the weighted bounds and use Hölder in products with one
coordinate outside a large box. Along any subsequence extract a
further subsequence with weak limits of the weighted measures
at every required level. Write $T$ for a resulting discrepancy
functional at level $n$ on continuous tests of finite weighted norm.

For a quadrant function $G(v)$, $v_i\ge0$, write
$\mathcal I G=\mathcal F^{-1}[G(|u_1|,\ldots,|u_n|)]$.
For smooth functions with exponential decay including derivatives,
$\|\mathcal I G\|_w$ is bounded by a constant times the sum of
the $L^1$ norms of the mixed derivatives up to twice in each
variable on the quadrant and its coordinate faces (include the
value at the vertex). Indeed integrate by parts twice in each
selected coordinate. The even extension has no jump, and its
second derivative contributes twice the first inward derivative
times a delta mass on the face. Iterating proves the bound.

Suppose first that $\mathcal K_N(B)$ holds. Take $0<B'<B$.
Cut the transform $\exp(-\sum_i(m+\beta_i)|u_i|)$ smoothly
and evenly to total support strictly below $B$, keeping it
unchanged for $\sum |u_i|\le B'$. The retained inverse transform
is killed by $T$. To see this despite the corners on the axes,
multiply it by $\psi(\epsilon x)$ for a coordinatewise even
Schwartz function with compact Fourier support and $\psi(0)=1$.
Convolution gives smooth transforms still inside the region
for small $\epsilon$. Use dominated convergence for the finite
weighted measures. By the derivative estimate the discarded part
has weighted norm $O((1+m)^{2n}e^{-mB'})$, with the offsets and
cutoff fixed. This bound holds for every subsequential limit,
hence for $d_n$. Let $B'$ increase to $B$.

Conversely fix $T$ and one of the indicated offset tuples. For
$s=\sum v_i$ define a distribution on $[0,1]$ by
\[
 R_\beta(g)=T\big(\mathcal I[e^{-\beta\cdot v-s}g(e^{-s})]\big).
\]
The derivative bound gives continuity in $C^{2n}([0,1])$. Its
moment at $y^j$ is bounded in modulus by $d_n(j+1,\beta)$.
Thus (1) puts its support in $[0,e^{-B}]$. Here are details valid
also for signed distributions. The Cauchy transform
$R_\beta((z-y)^{-1})$ has Laurent coefficients at infinity equal
to the moments by convergence in $C^{2n}$ for $|z|>1$. The
series extends it holomorphically to $|z|>e^{-B}$, agreeing with
the transform above and below the real axis there by uniqueness.
For a smooth test supported compactly in $(e^{-B},\infty)$,
integrate the lower minus upper values at distance $\eta>0$
against the test and divide by $2\pi i$. The result tends to zero
by continuation, and to the distribution applied to the test
because convolution with $\eta/(\pi(y^2+\eta^2))$ converges in
$C^{2n}$. This includes the possible endpoint at $1$.

It follows that $T$ annihilates the inverse even transforms of
\[
 e^{-\sum_i i v_i}\,\chi(s)\,P(e^{-n v_1},\ldots,e^{-n v_n})     \tag{3}
\]
for every polynomial $P$ and smooth cutoff $\chi$ on the half-line
supported compactly below $B$. Indeed use the offsets for each
monomial with $g(y)=\chi(-\log y)/y$, zero near $y=0$.
Choose $\chi=1$ on the support in $s$ of a desired transform
strictly inside the region. On a closed box $0\le v_i\le C$
containing the cutoff, divide the desired transform by the fixed
exponential in (3) and change variables to $y_i=e^{-nv_i}$.
This gives a smooth function on a box away from zero. Approximate
in $C^{2n}$ by polynomials, for example by smooth extension to
a larger periodic box, Fourier truncation and Taylor approximation
of each of the finitely many exponentials. The derivative estimate
gives convergence after multiplication by the cutoff and even
reflection. Hence $T$ kills the desired test. Dilation covers
the closed boundary and smooth Fourier truncation covers $B=\infty$.
Since this holds for all subsequential limits, it proves (1).

## A bounded ratios version for all levels

**Corollary (A single denominator shift).**
Let $A$ be any countable subset of $(0,1)$ with an accumulation
point there. Define
\[
 R_D(a)=a^{-b}\frac{\Lambda_D(1+a/L)}{\Lambda_D(1+1/L)},\qquad
 h_a(x)=\frac{a^2+4\pi^2 x^2}{1+4\pi^2 x^2}.
\]
The unrestricted laws at every level are equivalent to the following
limits for every finite list $a_1,\ldots,a_\ell\in A$, allowing
repetitions. Put $g(x)=1-\prod_i h_{a_i}(x)$. Then the test is
\[
 \mathbb E_b\prod_i R_D(a_i)\longrightarrow
 \sum_{j\ge0}\frac{(-1)^j}{j!}
   \int_{(0,\infty)^j}\prod_{i=1}^j g(x_i)
             \det[K_b(x_i,x_l)]_{i,l=1}^j\,dx .                 \tag{4}
\]
The empty term is one. All arithmetic probes lie in $[0,1]$.
No error rate or complex uniformity is required.

**Proof.** By the same paired product $R_D(a)=\prod_j h_a(x_j)$,
using the pair indices in Z(3), even at extra central pairs. The
series converges absolutely by the bound $2^j$ and integrability of
$g$. It is the model expectation by product expansion. Given the
unrestricted densities, truncate $g$ by a smooth even cutoff between
zero and one. For each fixed truncation the alternating partial sums
of the product expansion bound the arithmetic expectation from
above and below by the Bonferroni inequalities. Their limits follow
from the factorial densities. Let the truncation radius tend to
infinity, using the weighted tail estimate above to bound the
expected change in the product by $O_\ell(\log(2+R)/R)$ for a
cutoff equal to one on $[-R,R]$. This proves necessity.

Conversely put $u(x)=(1+4\pi^2 x^2)^{-1}$ and consider the
random finite measures $\nu_D=\sum_j u(x_j)\delta_{u(x_j)}$ on
$[0,1]$. Their masses have bounded moments of each order by Z(8),
so their laws are tight since the underlying space is compact.
For a limit measure the logarithm of each probe is given by the
continuous functional
\[
             \int\frac{\log(1-(1-a^2)y)}{y}\,d\nu(y)
\]
with its limiting value in the integrand at $y=0$. These functionals
separate finite measures. Their values determine the analytic
function of $1-a^2$ on the unit disk by uniqueness, hence all
power moments by Taylor expansion and the measure by polynomial
approximation. The map to the sequence of exponentiated values has
a measurable inverse on its image, since on each compact mass ball
it is a continuous injection into the countable cube. By polynomial
approximation on finite cubes, (4) determines the joint law of
the sequence as the model law. Thus every subsequential limit of
the random measures has the model law. To recover a raw pair moment
integrate $F(x(y_1),\ldots,x(y_n))/\prod_i y_i$ against the tensor
power, where $x(y)$ is the nonnegative inverse of $u$. This test
extends continuously by zero at any zero coordinate by rapid decay.
Uniform integrability follows from the mass bounds of higher order.
Partition inversion proves the claim.

## Which signed prime sums are missing

There is a direct arithmetic form of the unrestricted question.
Take even Schwartz functions $f_i$ of arbitrary **finite**
bandwidths. Write
\[
 a_{i,p}=-\frac{2\lambda_p\log p}{L\sqrt p}\widehat f_i(\log p/L),
 \quad \mu_i=\widehat f_i(0)+f_i(0)/2,\quad
 V_{ij}=4\int_0^\infty u\,\widehat f_i(u)\widehat f_j(u)\,du .
\]
All prime sums below exclude $\Sigma$. Use formal variables $v_i$
with $v_i^2=0$ and take $[v_1\cdots v_n]$ to mean extraction of
the multilinear coefficient.

**Proposition (Distinct primes).**
The unrestricted laws at all levels are equivalent to
\[
 \sum_{p_1,\ldots,p_n\ {\rm distinct}}
       \prod_i a_{i,p_i}\ \mathbb E_b\chi_D(p_1\cdots p_n)
 \longrightarrow
 [v_1\cdots v_n]\,
 \mathbb E_*\exp\left(
       \sum_i v_i(Z_*(f_i)-\mu_i)-\sum_{i<j}v_i v_j V_{ij}\right)  \tag{5}
\]
for all these lists. At level one this reads
\[
       \sum_p a_{1,p}\mathbb E_b\chi_D(p)
               \longrightarrow -w\int_1^\infty\widehat f_1(u)\,du .\tag{6}
\]
In particular a proof by discarding all nonsquares at all supports
would give a wrong answer for each sign.

**Proof.** The left side of (5) is the corresponding coefficient
in the expected product over $p$ of
$1+\chi_D(p)\sum_i v_i a_{i,p}$. Take the formal logarithm before
expectation. The linear part is $\sum_i v_i A_L(f_i)$. The quadratic
part tends uniformly to $-\sum_{i<j}v_iv_j V_{ij}$ by the prime
measure in Z(11), since omitting the primes of $D$ costs
$O_f(k(\log X)^2/(XL^2))$. Higher coefficients vanish in the
limit by $\max_{i,p}|a_{i,p}|\ll_f 1/L$ and bounded sums of
squares. Exponentiate back using the bounded moment norms of the
linear part from Z(8)–Z(9). The same equations replace $A_L(f_i)$
by $Z_L(f_i)-\mu_i$ in every fixed product. The common quadratic
factor is invertible, so (5) for every sublist is equivalent to
convergence of raw zero moments. Partition inversion and the
Schwartz approximation in the proof of Z(3), with Fourier
truncation first, give the equivalence. The one-point intensity
calculation of (2) gives (6) by subtracting $\mu_1$.

## The sharp cost of taking absolute values

Let $j$ vary in place of $k$, put $L_j=2j\log X$ and write
$\mathbb E_{b,j}$ for the conditional average. For a fixed even
Schwartz function with smooth compactly supported transform and
$\sigma=\sup\operatorname{supp}\widehat f>1/2$, set
\[
 B_{b,j}=\frac2{L_j}\sum_{p\notin\Sigma}
 \frac{|\lambda_p|\log p}{\sqrt p}
 |\widehat f(\log p/L_j)|\ |\mathbb E_{b,j}\chi_D(p)|.
\]
Here the absolute value is taken **after** exact averaging over
the subsets of the indicated sign.

**Theorem (Absolute prime sums).**
For each sign and each $\epsilon>0$ the upper
bound in
\[
 X^{j(\sigma-1/2-\epsilon)}\le B_{b,j}
                      \le X^{j(\sigma-1/2+\epsilon)}              \tag{7}
\]
holds eventually for every $j\to\infty$, $j=X^{o(1)}$. In each
block $k\le j<k+R$ with $R$ fixed, at most **three** indices
eventually fail the lower bound. Consequently both bounds hold
for a proportion tending to one in any integer intervals
$[J,J+H)$ with $J,H\to\infty$, $J+H=X^{o(1)}$. Under (E), the signed
sum on the left of (6) is $O_f(1)$ for every such sequence of $j$, by Z(8)–Z(9).

### Transfer between subset sizes

We first determine the sign. The invariants above give
multiplicative reduction at 431 and good reduction elsewhere,
hence conductor 431. For the fundamental discriminant $d=D$
or $4D$ prime to 431, the twist sign is
$W(E)\chi_d(-431)$ by
[Mason–Snaith, (4.32)–(4.38)](https://arxiv.org/pdf/1509.05250v2).
Since $431\equiv3\bmod4$, this is $W(E)(P/431)$ for either
$\delta$, where $P=|D|$. Put $\eta(q)=(q/431)$,
$\tau=w W(E)$ and $\pi_{b,j}=\Pr_j((P/431)=\tau)$.
Both labels have asymptotic probability $1/2$ by fixed-modulus
equidistribution and sampling with replacement at cost
$O(j^2/M)=o(1)$, where $M$ counts the interval primes.

For the upper bound put $Y=\exp(\sigma L_j)$, $N=(2X)^j$
and $A=\pi_{b,j}\binom Mj=X^{j(1-o(1))}$. The last estimate
uses $M\sim X/\log X$ and $\log j=o(\log X)$. Give the $A$
distinct odd squarefree products of the chosen sign weight $1/A$
and all other integers weight zero. At an odd prime $p$ their
sum against the primitive real character $(\cdot/p)$ is
$(\delta/p)\mathbb E_{b,j}\chi_D(p)$, also if some products
contain $p$. Apply
[Heath-Brown, Corollary 2, p. 238](https://matwbn.icm.edu.pl/ksiazki/aa/aa72/aa7234.pdf#page=4)
with ceilings on $Y,N$. A pair of these products multiplies to
a square only on the diagonal. Thus for any fixed $\nu>0$
\[
 \sum_{p\le Y,\ p\notin\Sigma}|\mathbb E_{b,j}\chi_D(p)|^2
               \ll_\nu (YN)^\nu (Y+N)/A .
\]
The remaining coefficients in $B_{b,j}$ have bounded squared sum
by Hasse and the ordinary prime number theorem. Apply Cauchy–Schwarz
and take $\nu$ sufficiently small in terms of $\epsilon,\sigma$,
using $2\sigma>1$, to prove the upper bound.

For the lower bound, at $p>2X$ put
\[
 z_i(p)=M^{-1/2}\sum_{X\le q\le 2X,\ q\ {\rm prime}}
                 \eta(q)^i(q/p),\qquad i=0,1.
\]
Let $r_j(z)$ be the elementary symmetric polynomial of degree $j$
in $M$ signs with sum $\sqrt M z$, divided by $\binom Mj^{1/2}$.
Then
\[
  \mathbb E_{b,j}\chi_D(p)
  =\frac{(\delta/p)}{2\pi_{b,j}\sqrt{\binom Mj}}\,
           \big(r_j(z_0)+\tau r_j(z_1)\big).                     \tag{8}
\]
Logarithmic differentiation of
$\prod_q(1+v e_q)$ for $e_q=\pm1$ gives
$(1-v^2)\partial_v\prod_q(1+v e_q)=(\sqrt M z-Mv)\prod_q(1+v e_q)$.
Consequently $r_0=1$, $r_1=z$, and
\[
 z r_l=a_l r_{l+1}+a_{l-1}r_{l-1},\qquad
 a_l=\sqrt{(l+1)(1-l/M)} .                                      \tag{9}
\]
This also defines the polynomials at all real arguments. On
$|z|\le C$, iterating backwards for $1\le l\le k$ gives
$\max(|r_k|,|r_{k+1}|)\ge C_1^{-k}$ since $a_{l-1}\gg\sqrt l$
and $a_l/a_{l-1}=O(1)$, with $C_1$ depending only on $C$.

Choose any four distinct offsets $0\le d_1<\cdots<d_4<R$.
Use (9) to express the four values
\[
           r_{k+d_l}(z_0)+\tau r_{k+d_l}(z_1),\qquad 1\le l\le4,
\]
as a matrix times the column of the two consecutive values at
$k,k+1$ for each of $z_0,z_1$. Its entries are polynomials of
bounded degree and bounded coefficients for fixed $R$. Write $Q$
for its determinant. The largest absolute coefficient of $Q$ is
at least $c_R k^{-C_R}$. To see this, evaluate at
$z_i=\sqrt k(t_i+t_i^{-1})$ for $t_0=2,t_1=3$. For each fixed
offset the transfer coefficients converge to those of the
recurrence
\[
             y_{d+1}=(t_i+t_i^{-1})y_d-y_{d-1}
\]
because $a_{k+d}/\sqrt k\to1$. Changing the two initial values to
the coefficients of $t_i^d,t_i^{-d}$ is invertible. Apart from
the nonzero sign factors, the limiting matrix in that basis is
$[s^{d_l}]$ with four distinct positive nodes $2,1/2,3,1/3$.
A nonzero real polynomial with at most four monomials cannot vanish
at all four nodes by Descartes' rule of signs. Thus the determinant
there is bounded away from zero, proving the coefficient estimate
by the fixed degree bound.

### Finding primes where the transfer is invertible

Fix a closed interval $I=[a,c]$ of positive length inside an open
interval where $|\widehat f|$ is bounded below, with
$a>\max(1/2,\sigma-\epsilon/2)$. Use primes with
$\log p/L_k\in I$ and weights $\omega_p=(\log p)/(L_kp)$.
Here $p>2X$ and for all offsets under consideration the transform
at $\log p/L_{k+d_l}$ stays bounded away from zero for large $X$.
By the prime measures preceding Z(9),
\[
 \sum_p\omega_p\longrightarrow |I|,\qquad
 \sum_p\omega_p\lambda_p^2\longrightarrow |I|.                  \tag{10}
\]

Under the weights $\omega_p$ normalized to probabilities,
$(z_0,z_1)$ converges to two independent standard real normals.
Indeed expand any fixed mixed moment of degree $m\ge1$.
For each product of $m$ interval primes with nontrivial squarefree
part $d$, the character on these $p$ is $(d/p)$. Distinct such
$d$ yield distinct primitive quadratic characters $\chi_d^*$ of
conductors at most $Q_0=4(2X)^m$, using fundamental discriminants
$d$ or $4d$. These agree with $(d/p)$ here since $p>2X$ is odd.

Use [Sedunova, Proposition 1.6, p. 103](https://www.numdam.org/item/10.5802/pmb.24.pdf)
for Vaughan's mean value estimate over primitive characters.
For $y\ge e^{aL_k}$ we have $Q_0\le y^{1/10}$ eventually since $m$
is fixed. The terms $Q_0^2 y^{1/2}$, $Q_0^{3/2}y^{2/3}$ and $Q_0y^{5/6}$
are all $O(y)$. Dropping the conductor weights $q/\varphi(q)\ge1$
and removing higher prime powers at cost $O(Q_0^2\sqrt y\log^2 y)$
gives
\[
 \sum_d\left|\sum_{p\le y}(\log p)\chi_d^*(p)\right|
                  \ll y\log^3 y .
\]
Partial summation with $1/(L_k y)$ up to $e^{cL_k}$ therefore gives
$\sum_d|\sum_{\log p/L_k\in I}\omega_p\chi_d^*(p)|\ll_I L_k^3$,
where a separate lower endpoint prime costs at most
$O_I(Q_0^2 e^{-aL_k})$. For fixed $d$ with
$r\ge1$ prime factors the moment expansion has at most
$O_m(M^{(m-r)/2})$ tuples giving that squarefree part. Leave one
occurrence of each prime of $d$ and pair all other positions.
After division by $M^{m/2}$ the total nonsquare error is thus
$O_{m,I}(M^{-1/2}L_k^3)=o(1)$ as $k=X^{o(1)}$.
Square products give exactly
the terms obtained by replacing $(q/p)$ with independent uniform
signs. In that model singleton factors vanish, tuples with fewer
than $m/2$ distinct primes contribute $o(1)$ and the pairings
give the Gaussian moments with limiting covariance the identity,
since $M^{-1}\sum_q\eta(q)\to0$. Moment determinacy of the
Gaussian, applied to linear combinations, proves the assertion.

Normalize $Q$ by its largest absolute coefficient. Outside a set
of arbitrarily small $\omega$-mass, both $z_i$ lie in a fixed box
and the normalized polynomial has modulus at least a fixed
$\kappa>0$ for large $X$. Indeed first choose the box by tightness.
If no such threshold worked, extract a subsequence with thresholds
decreasing to zero on which the normalized polynomials converge
coefficientwise to a nonzero polynomial. Convergence is uniform on
the box, and the limiting Gaussian gives its zero set measure zero
by Fubini. The weak convergence bound on each closed sublevel set
and then a decreasing limit give a contradiction. By (10) and
$|\lambda_p|\le2$, taking the discarded mass below $|I|/8$
leaves $\sum \omega_p|\lambda_p|\gg |I|$. No independence between
$\lambda_p$ and $(z_0,z_1)$ has been assumed.

On these primes the inverse matrix has norm at most
$O_R(k^{C_R})$ by cofactors, allowing dependence on the fixed box
and threshold. The backwards estimate therefore gives
\[
 \max_l |r_{k+d_l}(z_0)+\tau r_{k+d_l}(z_1)|
              \gg_R k^{-C_R} C_1^{-k}.
\]
Sum with weights $\omega_p|\lambda_p|$ and take one of the four
offsets with at least a quarter of the resulting lower bound.
For that $j=k+d_l$, use (8), $\sqrt p\ge X^{ak}$,
$L_k/L_j\to1$ and $\binom Mj\le X^j$ for large $X$ to get
\[
        B_{b,j}\gg_{R,f,I} X^{ak-j/2} k^{-C_R} C_1^{-k}.
\]
This implies the lower bound in (7). No four indices can fail,
since for fixed $R$ there are only finitely many choices of
offsets. To pass to growing blocks, tile by blocks of a large
**fixed** length $R$. The conclusion applies uniformly to their
starting points by the sequential formulation, since any sequence
of exceptions would itself have starting points tending to infinity
in the subpower range. The limiting upper fraction of failures is
at most $3/R$. Now let $R\to\infty$.

## What the restricted laws cannot determine

[Lagarias–Rodgers, Theorem 1.8(i)](https://arxiv.org/pdf/1907.03391v3)
construct lattice processes agreeing with the translation invariant
sine process on a bandwidth interval. Here one can keep smooth
correlation densities and treat both orthogonal parities directly.

**Proposition (Smooth processes with the same restricted densities).**
For either $b$ there is a simple process on the positive half-line
whose factorial densities agree with those of $K_b$ when tested
at every order with coordinatewise even Schwartz functions supported
in Fourier space in the **box** $|u_i|\le1/2$. It has uniformly
bounded moments of all fixed orders of unit interval counts.
After reflection and adjoining $b$ forced copies at the origin
it has exactly the prescribed central multiplicity. For every
$B>1/2$ it fails the one-level law for some even Schwartz test of bandwidth
strictly between $1/2$ and $B$.

**Proof.** The Fourier projection onto $[-1/2,1/2]$ on the line
commutes with reflection. Restrict to even or odd functions and
identify with the half-line by normalized extension of parity
$w$. The kernel becomes $K_b$, so the operator $K$ is an orthogonal
projection. Its compression to a bounded interval is trace class
since the Fourier restriction following extension from that
interval has square-integrable kernel and the compression is the
product of its adjoint with itself.

Choose a real even Schwartz function $g$ with smooth nonnegative
transform supported on $3/2\le |u|\le2$, positive in the interior.
Put $h=1+\epsilon g>0$ with $\epsilon>0$ sufficiently small.
Then $K g K=0$, where $g$ acts by multiplication. Indeed on the
full line the frequency differences in the projection lie in
$[-1,1]$ and $g$ preserves parity. Consequently
$\sqrt h\,K\sqrt h$ is also a self-adjoint projection with locally
trace-class compressions. Both projections define simple
determinantal processes by
[Hough–Krishnapur–Peres–Virág, Theorem 22](https://arxiv.org/pdf/math/0503110v2).
The perturbed densities are $\prod_i h(x_i)\det[K_b(x_i,x_j)]$.
The bounded diagonal gives the local moment assertion by Hadamard
and partitions.

The unperturbed determinant extends evenly in each variable and
has individual bandwidth at most one. In each permutation term
a variable occurs in two slots of bandwidth at most $1/2$ each,
also when they belong to the same entry. This follows directly by
writing $S$ as the integral of the exponentials on $[-1/2,1/2]$.
Reflect to the full space and expand the perturbation. In every
nonconstant term, one coordinate carries $g$. For a test in the
given box the integral in that coordinate vanishes by Fourier
support, including equality at the endpoints by continuity.
But at level one the change in the even extension of the intensity
has transform
\[
       \epsilon\left(\widehat g(u)
          +\frac w2\int_{u-1}^{u+1}\widehat g(v)\,dv\right),
\]
nonzero for every $1/2<u<3/2$. A smooth even bump there and at
its reflection, inside the proposed larger bandwidth, separates
the laws. This proves the proposition.

In particular the level-one error for this model in (1) has
exponential base **exactly** $e^{-1/2}$. The proof of the criterion
needs only the local moment estimates and the paired convention
when $H$ is defined by the zero sum. A smaller base would give
some strictly larger support by (1). Thus even knowing this bound
at real shifts with all fixed offsets does not by itself improve it.

## Status

The argument gives reductions and obstructions, with no deduction
of unrestricted statistics for the actual twists. In particular
(7) concerns the size **before summing with signs across primes**.
It provides no lower bound for the signed error in (6). The first
remaining arithmetic estimate is (6) even for a bump strictly
between $1/2$ and one, where the proposed main term is zero.
Independent review should check the two limits in (1), the
conditional sign in (8) and the use of fixed offsets before
passing to growing blocks in (7).

For the first missing signed estimate, [the reflection and balanced
product argument](HECKE_DYADIC_SIGNED.md) evaluates the contribution
from a single long coefficient. It also gives lower bounds at
separated frequencies in odd sign and, with the additional strong
BSD hypothesis, an asymptotic on moving bands of exponential width.
