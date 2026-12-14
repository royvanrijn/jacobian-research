# Fixed prime comparisons for the third moment and the process

The [Gaussian comparison (16)](HEIMRATH_INERT_SHORT_INTERVALS.md#comparing-just-one-varying-prime-on-each-side)
uses primes much larger than a mean spacing. Here the prime pairs
can be listed once, independently of the sample size. One may take
the limit in the integer sample first, with only **finitely many fixed
multipliers**. The estimates work for every fixed negative discriminant,
genus and class in [Heimrath's setting](HEIMRATH_POISSON_QUADRATIC_FORMS.md).
They leave a signed correlation estimate open.

## A deterministic list of pairs

Fix a proper genus \(R\) of primitive positive definite integral binary
quadratic forms of discriminant \(\Delta<0\), possibly nonfundamental.
Let \(b\) indicate the positive integers represented by \(R\) or by one
fixed class in \(R\), extended by zero at nonpositive arguments. Put
\(L=\log X\), \(\rho=b(\Delta)/\sqrt L\) using the Bernays constant,
and \(s=1/\rho\). Use integer \(X\) throughout.
Set
\[
 W=8\prod_{\substack{\ell\mid\Delta\\\ell>2\ {\rm prime}}}\ell .
\]
Fix an odd prime \(r\nmid W\) inert in the underlying quadratic field.
Such primes exist by the prime number theorem in fixed progressions
since the nonprincipal quadratic character has conductor dividing \(W\).
List in increasing order
\[
 p_n\equiv r^{-1}\pmod W,\quad p_n\ne r,
 \qquad \ell_n\equiv1\pmod W
\]
among primes, and set
\[
             d_n=r p_n,\qquad q_n=\ell_{rn}.
\]
Thus \(p_n\) is inert, \(q_n\) is split and \(d_n,q_n\equiv1\bmod W\).
By the fixed-modulus case of
[Green, Proposition 4.2 (4.4)](sources/green-roth-primes-2005.pdf)
and partial summation, both prime lists have \(n\)-th term asymptotic
to \(\varphi(W)n\log n\). In particular
\[
 q_n/d_n\longrightarrow1,\qquad
 A_Y=\sum_{p_n\le Y}1/p_n\sim(\log\log Y)/\varphi(W).
\]
For sums of two squares take \(W=8,\ r=3\). The list uses \(3p_n\)
with \(p_n\equiv3\bmod8\), \(p_n>3\), and every third prime
\(1\bmod8\).

For a fixed finite union \(U\) of bounded half-open intervals of
length in total \(\tau>0\), put \(I=sU\cap\mathbb Z\),
\(Y_X(t)=\sum_{j\in I}b(t+j)\). Write \(\mathbb E\) for the uniform
average over \(1\le t\le X\) and \(M_k=\mathbb E(Y_X)_k\).
For a fixed function \(g\) on the nonnegative integers of at most
polynomial growth use
\[
 \begin{split}
 F(n)&=\sum_{j\in I}g\left(\sum_{i\in I,\ i\ne j}b(n+i-j)\right),\\
 T_d&=\frac dX\sum_{m\le X/d} b(m)F(dm),\\
 J_{X,n}&=\frac{\min(q_n,d_n)}{X}
      \sum_{m\le X/\max(q_n,d_n)}b(m)\big(F(q_nm)-F(d_nm)\big),\\
 D_X&=\mathbb E[Y_X g(Y_X-1)]-\tau\mathbb E g(Y_X).
 \end{split}                                                     \tag{1}
\]
The integrand of the first expectation in \(D_X\) is zero at \(Y_X=0\).

**Theorem (fixed prime comparison).** Put
\(Z(X)=\exp(\sqrt{\log L})\). For every \(\epsilon>0\),
\[
 \sum_{\substack{p_n\le Z(X)\\|J_{X,n}-D_X|>\epsilon}}\frac1{p_n}
                         \ll_{\epsilon,U,g,\Delta,r}1 .           \tag{2}
\]
Consequently
\[
 \lim_{Y\to\infty}\limsup_{X\to\infty}
     \frac1{A_Y}\sum_{p_n\le Y}\frac{|J_{X,n}-D_X|^2}{p_n}=0 .    \tag{3}
\]
The same mean square tends to zero for **every** \(Y=Y(X)\to\infty\)
with \(Y\le Z(X)\). One can restrict either assertion about means
to any sublist of divergent reciprocal mass, with its own normalization.
No limit for an individual fixed pair is asserted.

## Short intervals with small inert labels

First use the genus indicator \(b_R\). For every prime
\(\ell\equiv1\bmod W\), \(b_R(\ell m)=b_R(m)\).
Indeed at primes dividing \(2\Delta\), \(\ell\) is a local unit square,
so scale the two coordinates. Elsewhere the local value test is either
unrestricted or even valuation at an inert prime, and \(\ell\) is split.
Use the [integral local-to-genus criterion](HEIMRATH_CORRELATION_BRIDGES.md#local-membership-and-its-rough-component)
and [Heimrath, Propositions 5.5 and 5.6](https://arxiv.org/pdf/2611.32160v1).

Take any subset \(\mathcal D\) of the \(d_n\) with \(p_n\le Z(X)\),
and put \(A=\sum_{\mathcal D}1/d\), \(\delta=\rho A\),
\[
 C(m)=\sum_{\substack{d\in\mathcal D\\d\mid m}} b_R(m/d)
 \quad(m>0),
\]
zero elsewhere. This is an indicator, disjoint from \(b_R\), since the
odd valuations at inert primes outside \(W\) recover precisely the two
primes of the label. It is invariant under every prime \(1\bmod W\).

**Lemma (small inert labels).** If \(A\to\infty\), \(1\le h\le C_0s\)
is integral and \(h\delta\to\infty\), then
\[
         (h\delta)^{-1}\sum_{j=1}^h C(t+j)\longrightarrow1
                \quad\text{in every fixed finite }L^k .           \tag{4}
\]

We use the [short-interval proof (2)–(9)](HEIMRATH_INERT_SHORT_INTERVALS.md#sieve-estimates-with-arbitrary-label-restrictions)
with the following verifications. Its previous argument excluding a
shared variable prime by size does not apply here.

* Its (2) follows with \(u\) supported on primes \(1\bmod W\) by
  applying [Bernays for the genus](HEIMRATH_POISSON_QUADRATIC_FORMS.md#bernays-counting-and-the-classgenus-comparison)
  at \(v/(ud)\) and summing. The log of \(d\) is \(O_r(\sqrt{\log L})\),
  so the same relative errors \(O(L^{-1/4})\) for \(u=1\) and
  \(O(L^{-1/10})\) for \(\log u\le3L^{9/10}\) hold. Also
  \(A\ll_r\log L\).
* For its (3), partition the \(k\) sites according to equality of
  their variable primes \(p_n\). Drop the fixed divisibilities by \(r\).
  In a block with common \(p\), the label congruences are either
  inconsistent or prescribe just **one** class modulo \(p\). For
  distinct blocks these moduli and \(u\) are coprime. Away from the
  block primes, \(r\), and \(2\Delta\), the same valuation-one upper
  sieve at inert primes applies. The progression length contributes
  \(N/u\) times the product of \(1/p\) over **blocks**.
  Omitting at most \(k+1\) additional primes costs a bounded factor.
  For \(j\) blocks the sum of the reciprocal products is at most
  \((rA)^j\ll_{k,r} A^k\) since \(A\ge1\) eventually. There are finitely
  many partitions and \(X^{o(1)}\) prime lists, so the sieve remainders
  are absorbed throughout that proof's range of \(N,u\) and shifts.
  This proves its (3) and hence its moment bound (4).
* In every extraction pool use primes \(1\bmod W\) in place of
  primes \(1\bmod4\). By [Williams, Theorem 1](sources/williams-mertens-ap-1974.pdf)
  the reciprocal masses still have orders \(\log l_j\) and \(\log L\).
  The cofactor factorization is exact by the invariance above. The
  polynomials in (7) and (8) use only domination by \(C\), the
  preceding sieve including forced divisors, and the same ranges
  of the pool parameters. The bounds on coefficients, grids and
  exceptional frequencies are unchanged. In (9) use the
  \(\varphi(W)\) characters modulo the **fixed** \(W\). The region in
  [Khale, Theorem 1.1 (1.2)](sources/khale-dirichlet-zero-free-2210.06457v1.pdf)
  applies for \(W\ge3\) and heights at least ten, hence gives the same
  margin \(\gg_W L^{-7/10}\). The pole of the principal character
  stays outside the rectangle. The [mean value inputs](sources/matomaki-radziwill-2007.04290v1.pdf)
  (29) and Lemmas 3.1 and 4.1 use the same coefficient and spacing
  bounds. Thus (5)–(9) of that proof and its final Plancherel argument
  apply with these choices, proving (4).

## Comparing the two centers

For \(d=1,d_n,q_n\) in (2) the following estimate controls even short
end pieces. If \(J\subset[1,X/d]\) is an interval of integers and
\(V_m=\sum_{0<|h|\le C_1s} b_R(dm+h)\), then for every fixed
nonnegative integer \(k\)
\[
 \frac d{\rho X}\sum_{m\in J} b_R(m)(1+V_m)^k
                    \ll_{k,C_1,\Delta,r} d|J|/X+X^{-1/2}.        \tag{5}
\]
Expand and group repeated shifts. For \(j\) distinct nonzero shifts
the [upper sieve with a fixed coordinate](HEIMRATH_POISSON_MOMENTS.md#upper-bounds-at-every-fixed-order)
uses the forms \(m,dm+h_1,\ldots,dm+h_j\). Omit primes dividing
\(d\), at most two, and use the same collision factor for the
differences of \(0,h_1,\ldots,h_j\). All remaining slopes are units.
Use the level based on \(X\) even for a short \(J\), so the bound is
\(O(|J|\rho^{j+1}J_{j+1}+X^{1/10})\) with the divisor product
\(J_{j+1}\) of that sieve. Its sum over these shifts is \(O(s^j)\).
This proves (5) since \(d\ll_r Z(X)\). In particular all \(T_d\)
and \(J_{X,n}\) are bounded, also for the class by domination.

For the genus write \(Y_X,F,T_d\) with \(b=b_R\). For the inert side,
if either sign of \(T_{d_n}-\tau\mathbb E g(Y_X)\) beyond a fixed
tolerance had unbounded reciprocal mass, take that subset along a
sequence with \(A\to\infty\). By \(C b_R=0\) and (4),
\[
 \frac1A\sum_{d\in\mathcal D}\frac{T_d}{d}
 =\mathbb E\left[g(Y_X)\frac1A\sum_{j\in I} C(t+j)\right]+o(1)
 =\tau\mathbb E g(Y_X)+o(1).
\]
Use (4) on each component and Cauchy–Schwarz with the window moment
bounds. Translation costs only a polynomial in \(s\) divided by \(XA\)
at the endpoints. This contradicts the choice of sign.

For \(q=q_n\) on the split side put \(v_q=T_q-T_1\) and
\(B=\sum v_q^2/q\). Then
\[
 B=X^{-1}\sum_{m\le X}b_R(m)F(m)
                  \sum_q v_q(\mathbf1_{q\mid m}-1/q).
\]
The mean square of the inner sum against \(b_R\) is at most
\(\rho(B+o(1))\), since Bernays at \(X/q,X/(qq')\) gives independent
divisibility main terms at distinct primes and total relative error
\(O(L^{-1/4}(1+\log L)^2)\) using bounded \(v_q\).
By (5) the corresponding mean of \(b_R F^2\) is \(O(1/\rho)\).
Hence \(B^2\ll B+o(1)\). Also
\(T_1=\mathbb E[Y_Xg(Y_X-1)]+o(1)\) by shifting the anchor.
Since \(q_n\asymp_r p_n\) with constants allowed to depend on \(W\),
both exceptional mass estimates hold with weights \(1/p_n\).

Finally (5) at both multipliers gives
\[
 |J_{X,n}-(T_{q_n}-T_{d_n})|
       \ll 1-\min(q_n,d_n)/\max(q_n,d_n)+X^{-1/2}.                \tag{6}
\]
Indeed \(|F(dm)|\ll s(1+V_m)^k\) for suitable \(C_1,k\).
The larger multiplier loses only a normalization factor, and the
smaller one loses a terminal interval of the indicated relative length
up to integer rounding. Thus only finitely many indices can contribute
a fixed error from (6) for sufficiently large \(X\). This proves (2)
for the genus. The estimate on short end pieces removes the need
for a power of \(L\) in the relative matching accuracy.

## Passing to a class

For any class in \(R\), the [Bernays exceptional set](HEIMRATH_POISSON_QUADRATIC_FORMS.md#bernays-counting-and-the-classgenus-comparison)
has size \(O(X\rho L^{-\theta})\) up to \(2X\) for some fixed
\(\theta>0\). Thus the probability that a usual window sees a
disagreement is \(O(L^{-\theta})\), and the moment bounds give
\(o(1)\) change in \(D_X\).

For \(T_d\), shift back to starts \(t\), and put
\[
 V_{d}(t)=\sum_{\substack{j\in I\\d\mid t+j}} b_R((t+j)/d).
\]
This has bounded moments of every fixed order uniformly for
\(d\ll_r Z(X)\). It is bounded by the count on a window of radius
\(O_U(s)\) about \(\lfloor t/d\rfloor\), each such center arising at
most \(d\) times. Apply the window bounds at \(X/d\) with comparable
spacing, treating center zero by the trivial bound.
The probability that either the ordinary window or the cofactor
window sees a class disagreement is \(O(L^{-\theta})\), by the same
count at \(2X\) and at \(2X/d\). Off this event all shifted summands
agree. On it their total absolute contribution at \(t\), including
normalization by \(d\), is at most \(O(d V_d(t)(1+Y_X(t))^k)\) with
genus counts. Cauchy–Schwarz and the moment bounds give a mean error
\(O(d L^{-\theta/2})=o(1)\) uniformly. Endpoint errors are
\(O(d(1+s)^{O_g(1)}/X)\). This transfers the estimates for \(T_d\).
Use (6) for the class as well to conclude (2). Boundedness and
splitting at any fixed tolerance now give (3) and its stated variants.

## Remaining cancellation tests

**Corollary (third moment and voids).** Use either of the following
tests in (1). In each case the indicated conclusion is equivalent to
\[
 \liminf_{Y\to\infty}\limsup_{X\to\infty}
    \left|\frac{1}{A_Y}\sum_{p_n\le Y}\frac{J_{X,n}}{p_n}\right|=0. \tag{7}
\]
In fact the outer limit exists and equals \(\limsup_X |D_X|\)
by (3), Cauchy–Schwarz and the reverse triangle inequality.

* For \(U=(0,\tau]\), \(g(z)=(z)_2+\tau z\), the conclusion is
  \(M_3\to\tau^3\). Indeed \(D_X=M_3-\tau^2 M_1\) by exact
  cancellation of \(M_2\), and \(M_1\to\tau\).
* For \(g(z)=\mathbf1_{\{z=0\}}\), impose (7) on every finite rational
  union \(U\) with \(0<|U|<1\). The conclusion is convergence to the
  unit Poisson process, equivalently joint independent unit exponential
  limits for every fixed block of consecutive gaps at represented
  starts. Here \(D_X=\Pr(Y_X=1)-\tau\Pr(Y_X=0)\), so use the
  [small-union criterion (15)](HEIMRATH_GAUSSIAN_PRIME_MULTIPLIERS.md#a-bounded-test-for-poisson-statistics-and-gaps).
  The use of asymptotic mean spacing in both tests is harmless.
  Changing to the exact spacing changes \(o(s)\) integer sites at
  the finitely many boundaries. Their expected count is \(o(1)\),
  and higher moment bounds give the same unanchored limits.

A sufficient fixed-pair target is \(J_{X,n}\to0\) as \(X\to\infty\)
for each index of **any** sublist of divergent reciprocal mass.
No uniform rate in the index is needed. Conversely, a failure of the
desired limit gives a common sequence of \(X\)'s along which *all*
but a set of indices of finite reciprocal mass exhibit a discrepancy.
Indeed extract a subsequence on which \(D_X\) and each \(J_{X,n}\)
converge, with limiting \(|D_X|\) positive. Apply (2) first to any
finite initial segment with tolerance one third of this limiting
magnitude, then let the segment grow. Outside a set of finite mass,
the limiting \(J_{X,n}\) have the same sign as the limiting \(D_X\)
and at least half its magnitude.

The estimates do not show (7). The two arguments in (1) can differ
by at least \(m\) even though their ratio tends to one as \(n\)
grows. The [prime-square test for Erdős #675](ERDOS_675_SCALED_POSITIVE_RETURNS.md)
instead dilates prescribed offsets while keeping a common translation.
The window averages above do not give that test.

## Testing unions of one prescribed total length

**Theorem (one total length).** Fix a genus or class as above and
a single rational \(a>0\), for example \(a=1/2\). Either one of the
following tests is equivalent to convergence to the unit Poisson
process. In each test take **every** bounded finite union \(U\) of
half-open intervals with rational endpoints and total length exactly
\(a\), in units of the mean spacing.
\[
\begin{aligned}
 \Pr(Y_X(U)=0)&\longrightarrow e^{-a},                         &&\text{(8)}\\
 \Pr(Y_X(U)=1)-a\Pr(Y_X(U)=0)&\longrightarrow0.               &&\text{(9)}
\end{aligned}
\]
Only the total length is fixed. The number of components and their
separations are unrestricted. A single interval law would not give
this hypothesis. Neither test requires a convergence rate.

**Proof.** Necessity follows by convergence of counts on continuity
sets. For sufficiency, take any subsequential limit \(\Xi\), using
[tightness, simplicity and Lebesgue intensity](HEIMRATH_POISSON_MOMENTS.md#joint-poisson-laws-point-processes-and-gaps).
It has no point at any fixed endpoint almost surely. Thus the chosen
test holds exactly for the limiting counts. The remaining limits in
the proof are taken **after** passage to this point process.

For a finite rational union \(I\) of length \(T\), select length
\(b\) from \(I\), where \(0<b<T\) is rational. Subdivide into \(m\)
cells of equal length respecting the component boundaries, and
choose exactly \(mb/T\) cells uniformly without replacement, independently
of \(\Xi\). Take \(m\) through suitable multiples. Almost surely the
\(N=\Xi(I)\) points eventually occupy distinct cells. For any specified
\(j\) of them, the probability of including just those points is
\[
 \binom{m-N}{mb/T-j}\big/\binom m{mb/T}
       \longrightarrow (b/T)^j(1-b/T)^{N-j}.
\]
Thus the selected count has limiting conditional law
\(\operatorname{Bin}(N,b/T)\). One can average any bounded test of
this count together with counts on a fixed disjoint set by bounded
convergence. Every selection has the required exact length.

First take \(I=I_T\) an interval of integer length \(T>a\) and select
\(b=a\). Put \(R_T=\Xi(I_T)/T\), so \(\mathbb E R_T=1\). As
\(T\to\infty\), the conditional probabilities of zero and one from
the binomial law differ from \(e^{-aR_T}\) and \(aR_T e^{-aR_T}\)
by \(o(1)\) in mean. Indeed the binomial formulas converge uniformly
for bounded \(R_T\), and \(\Pr(R_T>K)\le1/K\). Under (8) this gives
\[
 \mathbb E\big[e^{-aR_T}-e^{-a}+ae^{-a}(R_T-1)\big]\to0.
\]
Under (9) it gives
\[
 \mathbb E\big[(R_T-1)(e^{-a}-e^{-aR_T})\big]\to0.
\]
Each integrand is nonnegative, vanishes only at \(1\), and is bounded
away from zero outside every neighborhood of \(1\) on \([0,\infty)\).
Hence \(R_T\to1\) in probability in either case.

Next fix any finite rational union \(V\) of length \(0<v<a\).
Take \(I_T\) disjoint from \(V\) and now select \(b=a-v\) in it.
The two conditional probabilities converge in mean to \(e^{-b}\)
and \(be^{-b}\), by the same binomial formulas and the concentration
just proved. Write \(p_j=\Pr(\Xi(V)=j)\). For the union of \(V\)
with the selected cells, the limiting probabilities are therefore
\(e^{-b}p_0\) and \(e^{-b}(p_1+bp_0)\). This calculation uses no
independence between \(\Xi(V)\) and \(\Xi(I_T)\). It yields
\(p_0=e^{-v}\) under (8), or \(p_1=vp_0\) under (9).

In the void case take any finite rational union \(W\) of length
\(w>0\). Select length \(uw\) in \(W\) by the same construction
for rational \(0<u<\min(1,a/w)\). The last paragraph gives
\(\mathbb E(1-u)^{\Xi(W)}=e^{-uw}\). Analyticity of the probability
generating function on the open unit disk gives the Poisson law,
in particular the void probability, for all such \(W\). Apply
[the finite-union void criterion (P.6)](HEIMRATH_PALM_TRANSFER.md#a-criterion-using-voids-in-finite-unions).
In the singleton case use [the small-union criterion (15)](HEIMRATH_GAUSSIAN_PRIME_MULTIPLIERS.md#a-bounded-test-for-poisson-statistics-and-gaps)
with cap \(a\). Thus every subsequential limit is unit Poisson. This
proves sufficiency.

**Arithmetic consequence.** In (7) for \(g(z)=\mathbf1_{\{z=0\}}\)
it suffices to take just the unions of length \(1/2\). Indeed for
each fixed union of that length the limiting error in (7) is the
limsup of the absolute discrepancy in (9), by (3). Conversely
process convergence gives (9) and hence (7) there. The order of
limits in (7) is unchanged. The cancellation itself remains open.
