# Selective Gaussian resampling of planar fibers

Fix \(0<\rho<1\). Let \(f(u,v)\) be the indicator vector of a
balanced ordinary planar partition, and set
\(a_m(u)=\int f(u,v)h_m(v)\,d\gamma(v)\), where the \(h_m\)
are normalized Gaussian Hermites. Let \(n(u)\) be any
measurable unit vector in a finite-dimensional auxiliary
Gaussian block. The ordinary partition
\[
                      F(u,z)=f(u,n(u)\cdot z)
\]
has the same masses as \(f\), because \(n(u)\cdot Z\) is
standard Gaussian for every \(u\). Conditional on \(u,u'\),
the two modified fiber coordinates have correlation
\(\rho n(u)\cdot n(u')\). Therefore
\[
 S_\rho(F)=\sum_{m\ge0}\rho^m
   \iint M_\rho(u,u')\,a_m(u)\cdot a_m(u')
                   (n(u)\cdot n(u'))^m\,d\gamma(u)d\gamma(u').  \tag{SR1}
\]
Absolute convergence follows from Cauchy–Schwarz and
\(\sum_m|a_m(u)|^2=1\) almost everywhere. The original
partition is the constant-direction choice.

For a finite base split \(E_1,\ldots,E_s\), define
\(C^{(m)}_{ij}=\langle 1_{E_i}a_m,T_\rho(1_{E_j}a_m)\rangle\).
The full selection of common auxiliary directions depends
on one positive semidefinite matrix \(G\) with diagonal one.
The exact objective of this class is
\(\sum_m\rho^m\sum_{ij}C^{(m)}_{ij}G_{ij}^{\,m}\).
Every such \(G\) is realizable by taking its Gram vectors.
The matrices \(C^{(m)}\) are positive semidefinite by OU
positivity, although their off-diagonal entries can be
negative. All Hermite orders use the same \(G\).

## Strict two-piece tests for every interior cross rate

Write \(H_E(s)=\iint_{E\times E^c}M_\rho(u,u')\,
\langle f(u,\cdot),T_s f(u',\cdot)\rangle\,d\gamma(u)d\gamma(u')\);
the operator in this formula acts on the fiber coordinate
and allows negative \(s\). If the two regions use fixed
directions of inner product \(c\), the exact gain is
\[
                        2[H_E(\rho c)-H_E(\rho)].              \tag{SR2}
\]
If \(f\) maximizes stability and both \(E,E^c\) contain
positive-measure sets of essentially nonconstant fibers,
then
\[
                    H_E(s)<H_E(\rho)\qquad(-\rho<s<\rho).     \tag{SR3}
\]
Indeed use two nonparallel directions in an auxiliary
plane. This gives a partition in dimension three with
no nonzero invariant direction. To prove that, suppose
\((\tau,w)\) is invariant under translations by every
multiple \(t\). If \(\tau\ne0\), Fubini in \(t,u,z\) gives,
for almost every active \(u\) and almost every \(t\),
\[
 f(u,n(u)\cdot z)
    =f(u+\tau t,n(u+\tau t)\cdot z+t\,n(u+\tau t)\cdot w)
                     \quad\text{for almost every }z.
\]
If the two directions are nonparallel, their projections
are independent coordinates in the linear algebra sense.
The identity forces the original fiber to be constant,
by the surjective linear change of variables and Fubini.
For any active \(u\) in the full-measure set, the map
\(t\mapsto u+\tau t\) is onto. The other direction occurs
on a positive-measure set of targets. This contradicts
invariance. For \(\tau=0\), Fubini over the shift parameter
forces \(w\) orthogonal to the direction of almost every
nonconstant fiber. The two directions span the auxiliary
plane, so \(w=0\). Gaussian and Lebesgue null sets coincide,
as needed for the translation argument. Dimension reduction
therefore rules out equality in (SR2). Theorem 1.9
applies at every \(0<\rho<1\) and every prescribed
positive volume vector, with at most \(k-1\) active
dimensions for \(k\) cells in ambient dimension at
least \(k-1\). In particular the planar optimum is
also the optimum in every higher dimension.

The proof also gives strictness in (SR1) when the directions
of the nonconstant fibers span their auxiliary block and
are nonparallel on two sets of positive measure. A
nonparallel span of \(d\) directions forces active
dimension \(d+1\).

For comparison the infinitesimal test with
\(n(u)=(\cos(\epsilon\psi(u)),\sin(\epsilon\psi(u)))\) and
bounded measurable \(\psi\) is
\[
 -\left.\frac{d^2}{d\epsilon^2}S_\rho(F)\right|_{\epsilon=0}
 =\iint M_\rho(u,u')K_\rho(u,u')
                 (\psi(u)-\psi(u'))^2\,d\gamma(u)d\gamma(u'),
 \quad
 K_\rho=\sum_{m\ge1}m\rho^m a_m(u)\cdot a_m(u').               \tag{SR4}
\]
The bound \(\sup_m m\rho^m<\infty\) permits differentiation
at zero by Cauchy–Schwarz, using
\(|\cos^m(\epsilon d)-1|\le m\epsilon^2d^2/2\).

## Conditioning the rotation on auxiliary radius

Write \(z=(R\cos\theta,R\sin\theta)\) in the auxiliary
plane and use \(F(u,z)=f(u,R\cos(\theta+\alpha(u,R)))\).
For a measurable angle field \(\alpha\), this preserves
the Gaussian law conditional on \(u,R\). Thus the masses
stay balanced. Write
\[
 b_m(u,R)=\int e^{-im\theta} f(u,R\cos\theta)\,d\sigma(\theta),
 \qquad d\mu(R)=R e^{-R^2/2}\,dR.
\]
These coefficients are real by angular reflection.
With auxiliary radial pair weight
\[
 D_\rho(R,S)=\frac{\exp[-\rho^2(R^2+S^2)/(2(1-\rho^2))]}
                   {1-\rho^2},\qquad \kappa=\frac{\rho RS}{1-\rho^2},
\]
the exact stability is
\[
 \iint M_\rho(u,u')D_\rho(R,S)
   \sum_{m\in\mathbb Z} I_{|m|}(\kappa)\,
   b_m(u,R)\cdot b_m(u',S)
   \cos\!\big(m(\alpha(u,R)-\alpha(u',S))\big)\,
      d\gamma(u)d\gamma(u')d\mu(R)d\mu(S).                     \tag{SR5}
\]
Indeed \(I_m\) are the Fourier coefficients of the
angular pair factor \(e^{\kappa\cos(\theta-\theta')}\).
Since \(I_m\le I_0\) and the slice Fourier sequences
have squared norm one, Cauchy–Schwarz bounds the
absolute sum by \(I_0\). The radial kernel
\(D_\rho I_0\) integrates to one, so the expansion
interchanges with all four outer variables. For a turn
by \(\alpha_0\) on a set of \((u,R)\) and zero elsewhere,
each cross term in degree \(m\) is multiplied by
\(\cos(m\alpha_0)\), while the within-region terms
stay unchanged. The resulting cuts use the realized
angular fibers and can be supported at bounded \(R\).

Suppose \(f(u,v)\) has full planar active rank.
For any ordinary balanced \(F(u,v,w)\) agreeing with
\(f(u,v)\) almost everywhere outside \(|w|\le R_0\),
any invariant direction \((\tau,a,b)\) of \(F\)
projects to an invariant direction \((\tau,a)\) of \(f\).
For each shift \(t\), integrate its invariance relation
over any interval of \(w\) far enough out that both
\(w\) and \(w+tb\) lie outside the slab. The resulting
relation for \(f\) holds almost everywhere in \(u,v\)
for that \(t\). Hence \(\tau=a=0\). If \(b\ne0\),
translation invariance in \(w\) forces \(F\) independent
of \(w\) almost everywhere, and exterior agreement
gives \(F=f\). Consequently any genuine compact
auxiliary change has full active rank three.

There is also a uniform loss over this class at fixed
change probability. Fix a compact band
\([l,r]\subset(0,1)\), an auxiliary cutoff \(R_0<\infty\),
and a minimum change probability \(\delta>0\). Among
planar balanced maximizers \(f\) and balanced lifts \(F\)
on three dimensions agreeing outside \(|w|\le R_0\)
and changing at least \(\delta\) Gaussian mass, the
stability gap is bounded below by a positive constant.
Otherwise a sequence of gaps would tend to zero.
Pass to a rate limit and take weak \(L^2\) limits of
\(f,F\) in their respective fixed dimensions. The
ordinary optimal value is continuous in the rate:
the Hermite multiplier norm varies by at most
\(|\rho-\rho'|\sup_{m\ge1} m r^{m-1}\).
Compactness of \(T_\rho\) at the limiting rate gives
continuity of the energies under these weak limits.
Thus both limiting fractional partitions are
maximizers. Strict positive definiteness on the
fixed-mass class forces them to be ordinary, by
the [fractional split argument](GAUSSIAN_SPECTRAL_DIMENSION_REDUCTION.md#optimization-and-volume-repair).
Their squared norms remain one, giving strong \(L^2\)
convergence. Exterior agreement and the minimum
change probability pass to the limits. The compact
auxiliary rank argument gives a contradiction.
This gap controls compact lifts uniformly without
a smoothness hypothesis on the cuts.

In particular let \(f\) be an actual maximizer.
Dimension reduction then gives strict loss for
any genuine balanced compact auxiliary change.
This applies to the bounded-radius phase fields
in (SR5). Full active rank for ordinary balanced
three-cell maximizers is the known first-moment
rank result in the [global maximizer analysis](THREE_CELL_GLOBAL_OBSTRUCTIONS.md).
The compact support and marginal preservation are
checked on the actual competitor, including at a
nonsimplex right contact.

## A certified separation from all infinitesimal and reflection tests on one axis

Use \(u>0\) and \(u<0\) as base regions, and
\(\rho=9/10\). On the first base region take the even fiber
\(g(v)\) that assigns labels \(0,1,2\) in increasing
order to the three equiprobable bands of \(|v|\). On the
second take the even fiber \(h(v)\) which assigns labels
to the twelve equiprobable bands of \(|v|\) by the word
\[
                           222001111200.
\]
Both fibers have balanced masses. Each planar selective
reflection in \(v\) leaves the partition unchanged.
Let \(J(s)=\langle g,T_s h\rangle\). A directed replay
verifies \(J(9/10)<3/10\) and \(J'(9/10)>2/5\). On the
same side of zero, \(K_\rho\) is strictly positive by the
differentiated Hermite-square expansion. Across the two
sides, \(K_\rho=\rho J'(\rho)>0\). Thus every bounded
infinitesimal angle test in (SR4) has nonpositive energy
response, strict for angles varying on positive measure.
Nevertheless \(J(0)=1/3\) and the orthogonal auxiliary
switch in (SR2) gains
\[
       \frac{\arccos(\rho)}{\pi}(1/3-J(\rho))>47/10000 .
\]
The prefactor is twice \(\Pr(U>0,U'<0)\).
For a compact variant, keep the same orthogonal turn
on \(u<0,\ R\le4\) and use zero angle elsewhere. This
changes the untruncated lift on mass at most
\(\tfrac12\Pr(R>4)=\tfrac12 e^{-8}\).
Changing a partition on mass \(\delta\) changes stability
by at most \(2\delta\), by the union bound on the two
observations. The resulting bounded-radius lift still
gains more than \(48/10000\).
This gives a finite resampling improvement within the
compact auxiliary class. The source partition has full
planar active rank: any invariant \((\tau,a)\) induces
invariance of \(g(v)\) under every shift \(ta\) by using
the \(u>0\) region away from its boundary, so \(a=0\).
A nonzero \(\tau\) then forces \(g=h\) across the cut.
The example requires no stationarity hypothesis.

The gain is checked by one-dimensional quadrature.
With \(t\) uniform on \([0,1]\), use
\(x=\Phi^{-1}((1+t)/2)\) for the corresponding \(|v|\).
Integrate the conditional probability of the target
band on each of 200 panels of each bin, using interval
quantile endpoints and the exact panel masses. Bound
the final upper tail by its whole panel mass.
Every proposed quantile bracket is verified by evaluating
the univariate Gaussian CDF in Arb. The derivative of the
bivariate Gaussian CDF at finite limits is its joint
density, by the Gaussian heat equation
\(\partial_s\varphi_s=\partial_v\partial_w\varphi_s\).
Hence the derivative of an absolute rectangle is twice
the four-corner difference of
\(\varphi_s(x,y)-\varphi_s(x,-y)\); the infinite corner
terms vanish. This supplies the slope without
differentiating a numerical quadrature.

## A limitation of fixed-axis tests

For any nonnegative measurable \(b(u)\), consider the
fibers with a middle interval \([-b(u),b(u)]\) and the
same two ordered exterior labels. Such a partition is
balanced if the average middle mass is \(1/3\). For any
two halfwidths \(a,b\), the same-label pairing \(W_{a,b}\)
satisfies
\[
 W'_{a,b}(s)=4\varphi_s(a,b)-2\varphi_s(a,-b)>0
 \qquad (s\ge0),
\]
since the same-sign density dominates the opposite-sign
density. This follows by the same corner differentiation,
using the two jump vectors of squared norm two and
inner product minus one. For \(s\ge0\),
\[
 W_{a,b}(s)-W_{a,b}(-s)
   =2\int_{v>a,w>b}(\varphi_s(v,w)-\varphi_{-s}(v,w))\,dv\,dw
   \ge0 .
\]
The even middle pairing cancels. Hence each fiber pair
has its largest value at cross rate \(\rho\) among
\([-\rho,\rho]\). All selective rotations of this
axis lose whenever two nonparallel directions are used
on sets of nonconstant fibers. For example, take \(u<0\)
and \(u>0\) to have middle masses \(1/6\) and \(1/2\),
respectively. This is an ordinary nonsimplex example
that passes the full finite tests for this axis. An
unrestricted rigidity proof needs information from the
available axes jointly, or from the score equations and
conditional support.

## The two perpendicular axes

Take the middle cell to be the centered Gaussian disk of
mass \(1/3\), and split its exterior into the two signs of
\(v\). This is a balanced nonsimplex partition passing every
selective rotation test (SR1) on both perpendicular axes.
For \(v\) as the fiber coordinate it has the centered
intervals and ordered tails considered above.
For \(u\) as the fiber coordinate, a slice at \(v\) consists
of a centered interval and the one exterior label given by
the sign of \(v\). If the two exterior labels coincide, the
pairing is \(1-p-q+2J(s)\); if they differ it is \(J(s)\),
where \(p,q\) are the two interval masses and \(J(s)\) is
their joint probability. Centered intervals have even
\(J(s)\) and derivative
\(2(\varphi_s(a,b)-\varphi_s(a,-b))\ge0\) for \(s\ge0\)
at halfwidths \(a,b\). Hence the original rate \(\rho\)
maximizes each fiber pairing on this second axis as well.
A global rigidity argument needs an all-axis implication
or constraints beyond these two directions.

## An all-axis obstruction to infinitesimal rotations

The disk-and-split-exterior example passes the
infinitesimal rotation test on **every** axis at
all \(3/4\le\rho<1\). On the same rates it also passes
every finite rotation with \(\rho n(u)\cdot n(u')\ge3/4\)
almost everywhere. The infinitesimal conclusion applies to bounded measurable
angle fields, and in the second
case arbitrary finite-dimensional common direction
fields.

By reflection and relabeling, on a nonvertical axis
the disk remains \(u^2+v^2\le R_0^2\) and its exterior
is split by the sign of \(v+k u\), with \(0\le k<\infty\).
At a fixed \(u\) put \(b=\sqrt{(R_0^2-u^2)_+}\) and
\(B=\max(b,k|u|)\). The middle indicator \(M\) is the
centered interval of halfwidth \(b\); the difference
\(D\) of the other indicators is
\[
  D(v)=\operatorname{sgn}(v)1_{\{|v|>B\}}
      +\operatorname{sgn}(u)1_{\{b<|v|\le B\}} .
\]
The two terms are respectively odd and even. Use
primes for the analogous quantities on a second
fiber. Their agreement at fiber cross rate \(s\)
is an additive constant in \(s\), plus
\(3\langle M,T_sM'\rangle/2 + \langle D,T_sD'\rangle/2\).
Odd-even terms vanish by simultaneous reflection.
Define \(\varphi_s\) to be the bivariate Gaussian
density at correlation \(s\), and set
\[
 \begin{split}
 \Delta(x,y)&=\varphi_s(x,y)-\varphi_s(x,-y),\qquad
 A=\Delta(b,b'),\\
 L_1&=\Delta(b,B'),\qquad L_2=\Delta(B,b'),\qquad
 C=\varphi_s(B,B').
 \end{split}
\]
All these differences are nonnegative for \(s\ge0\).
The corner derivative of the middle pairing is
\(2A\). That of the odd pairing is
\(2(\varphi_s(B,B')+\varphi_s(B,-B'))\), since both
jumps have the same sign. The even pairing gives
\(2\operatorname{sgn}(uu')(A-L_1-L_2+\Delta(B,B'))\).
If either annulus is empty, the even term vanishes
and the other derivatives yield strict positivity.
This includes both empty annuli and \(k=0\).
With opposite signs and both annuli nonempty
the combined derivative is
\[
              2A+2\varphi_s(B,-B')+L_1+L_2>0.
\]
With the same sign and both annuli nonempty it is
\[
                           4A+2C-L_1-L_2.                   \tag{SR6}
\]

In (SR6) interchange the slices if needed to
ensure \(|u|\ge|u'|\), so \(b\le b'\le B'\le B\).
For \(s\ge3/4\), the Gaussian ratio satisfies
\[
 \log\frac{\varphi_s(B,b')}{C}
   =\frac{(B'-b')(B'+b'-2sB)}{2(1-s^2)}
   \le \frac{b'^2(1-s)}{2(1+s)(2s-1)}
   \le \frac17 .
\]
For the middle inequality first put \(B=B'\) to
maximize the numerator, then complete the quadratic
square in \(B'\). The last inequality uses \(R_0^2<1\).
Consequently \(L_2<2C\).

If \(b=0\), then \(L_1=0\) and this proves positivity.
Otherwise \(b'>0\). Put \(t=B'/b'\). The Gaussian
ratio and \(1-e^{-t x}\le t(1-e^{-x})\) for \(t\ge1\)
give
\[
 \frac{L_1}{A}\le
 t\exp\!\left[-\frac{(t-1)(t+1-2s)b'^2}{2(1-s^2)}\right].
                                                                  \tag{SR7}
\]
Thus \(t\le4\) suffices. For \(t>4\), the ordering
\(2sB\ge(3/2)B'>B'+b'\) gives the sharper \(L_2<C\).
If also \(b'\le R_0/2\), the two fibers are inside
the disk and \(B/B'=|u|/|u'|\le2/\sqrt3\), whereas
\(b/B'<1/4\). It follows that \(B+b\le2sB'\), hence
\(\varphi_s(b,B')\le C\) by comparing the conditional
normal distances from \(sB'\). This gives \(L_1\le C\).
If \(b'>R_0/2\), then \(b'^2>1/6\) since
\(R_0^2=2\int_1^{3/2} x^{-1}\,dx>2/3\).
The logarithmic derivative in \(t\) of the right
side of (SR7) is
\[
                      \frac1t-\frac{(t-s)b'^2}{1-s^2}<0
                      \qquad(t\ge4,\ s\ge3/4).
\]
Its value before taking the logarithm is at most
four at \(t=4\), so \(L_1\le4A\) in this last case.
All cases prove \(H'(s)>0\) for \(3/4\le s<1\)
at finite \(k\). The omitted vertical axis uses
two-label absolute-interval fibers as in the
perpendicular test, with nonnegative derivative.
Therefore \(K_\rho=\rho H'(\rho)\) is nonnegative
on every axis and (SR4) gives the infinitesimal
obstruction. Integration over \(3/4\le s\le\rho\)
gives the restricted finite comparison.

## Failure of pairwise finite comparison on oblique axes

The disk example's nonnegative derivative near
the original rate does not extend to an optimal
cross pairing over the entire interval.
For any fixed \(0<\rho<1\) choose
\(u>R_0>u'>0\) with \(u'/u>\rho\). Let
\(b'=\sqrt{R_0^2-u'^2}\) and take \(k\) large.
The first fiber is pure exterior with one transition
at \(-ku\). In the second fiber the transition at
\(-ku'\) precedes the middle interval.
Their jump vectors give the cross-rate derivative
\[
       H'(s)=2\varphi_s(ku,ku')
                       -\varphi_s(ku,b')+\varphi_s(ku,-b').
                                                                  \tag{SR8}
\]
On \(0\le s\le\rho\), the positive term is bounded
by a constant times
\(\exp[-k^2(u^2+(u'-\rho u)^2)/2]\).
Indeed its exponent comes from
\(u^2+(u'-su)^2/(1-s^2)\).
The negative difference has integral at least a
positive constant times \(k^{-1}\exp(-k^2u^2/2)\)
over \(1/k\le s\le2/k\), contained in \([0,\rho]\)
for large \(k\). On that interval the density
difference is exactly
\[
 \frac{\exp[-(k^2u^2+b'^2)/(2(1-s^2))]}{\pi\sqrt{1-s^2}}
             \sinh\!\left(\frac{s k u b'}{1-s^2}\right);
\]
the additional exponent remains bounded and the
hyperbolic sine is bounded below by
\(\sinh(u b')>0\). The integral of (SR8) is
therefore negative for sufficiently large \(k\).
This gives a true pointwise gain \(H(0)>H(\rho)\)
on oblique fiber pairs. The integrated gain from
any actual cut also includes the other crossing
pairs. Its sign remains open for this example.

## A stationary six-sector fixture

An antipodal six-sector partition gives a source with
interface stationarity that the compact lift improves.
Order the labels as \(0,1,2\) along the \(v\) fibers for
\(u>0\), with jumps at \(v=\pm u/\sqrt3\), and extend
antipodally to \(u<0\). Its six equal sectors repeat the
three labels. Reflection across each interface exchanges
its two incident labels, giving equality of the two scores
along the interface. Selectively reflect \(v\) on \(u<0\).
The cross-region pairing changes from \(W_{a,b}(-\rho)\)
to \(W_{a,b}(\rho)\), which is strictly larger for the
finite halfwidths of these fibers. Same-region pairings
are unchanged. By continuity an auxiliary angle slightly
below \(\pi\) still gives a strict gain, and truncating
the rotation outside a sufficiently large auxiliary
radius keeps the gain by the changed-mass bound.
This tests the construction on a stationary geometry
already covered by the conical classification.

## Numerical probe of full oblique cuts

At eleven axes from two to 88 degrees, four correlations
\(.60,.786,.90,.95\), and seven choices of cross factor, the
finite numerical search found pair gains and retained no
positive integrated cut beyond floating-point noise.
It uses exact fiber jump locations, 420 retained Hermite
degrees, piecewise Gaussian quadrature, and spectral and
random cut proposals. The omitted conditional Hermite
pair difference is at most \(2\rho^{421}\).
The base quadrature and the cut search are exploratory.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/explore_three_cell_oblique_disk_resampling.py

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_conditional_fiber_rotation.py
~~~

[Heilman–Tarter, Theorem 1.9](https://doi.org/10.1017/fms.2021.56)
