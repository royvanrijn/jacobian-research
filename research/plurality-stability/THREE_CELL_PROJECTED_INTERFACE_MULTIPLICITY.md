# Projected interface multiplicity at a Gaussian three-cell maximizer

Let \(A\) be an actual ordinary balanced planar maximizer at
\(0<r<1\). Put \(\sigma=\sqrt{1-r^2}\), and use orthonormal coordinates
\((s,u)\) about the Gaussian origin. On each regular interface with
tag \(e=(i,j)\), write \(d_e=\mathbf e_i-\mathbf e_j\) with one fixed
orientation for each tag, and let \(a_e\) be the magnitude of the
normal pair-score derivative. Let \(d\nu=\phi_2\,d\mathcal H^1\).

Suppose a bounded strip \(s\in I,\ |u-a_0|\le a\), contained in
\(B_R\), has at least \(m\) regular transverse crossings on almost
every \(s\)-fiber. Let \(L=|I|\), \(b=\sigma/\sqrt r\), and define
\[
  H(v)=\int\phi(z)(1-|z|/v)_+\,dz,\qquad
  \beta=\frac{1-r}{2(1+r)}.
\]
Then
\[
    \frac{m}{2\sqrt r}\exp(-2ra^2/\sigma^2-\beta R^2)
        H(L/b)\le 1. \tag{FM1}
\]
If one can select the same multiset of \(m\) pair tags on almost
every fiber, \(\frac{m}{2}\) in (FM1) can be replaced by
\(\big|\sum_{j=1}^m\epsilon_{e_j}d_{e_j}\big|^2/(2m)\) for any
tag signs \(\epsilon_e\in\{\pm1\}\) for which all selected signed
tag inner products are nonnegative. For \(m=2\) it is at least
\(3/2\), or \(2\) when the tags agree.

In particular, for \(r\ge9/10\), \(R\le3\), \(a\le\sigma/5\)
and \(L\ge8\sigma/\sqrt r\), no such strip can have three
crossings per fiber with arbitrary tags or two with persistent
fixed tags. The two same-tag crossings are excluded already
at \(L\ge3\sigma/\sqrt r\). This removes any embedded
binary loop fitting the same-tag condition and any two-sided
lens whose two fixed-tag sides have this common projection.
The tests use only the selected crossings and require no radial or global graph representation.

## Projected speed and the extra-coordinate quadratic form

The extra-coordinate second variation gives
\[
 r\sum_{e,f}\iint M_r(x,y)\langle d_e,d_f\rangle
           v_e(x)v_f(y)\,d\nu_e(x)d\nu_f(y)
       \le \sum_e\int a_e v_e^2\,d\nu_e.  \tag{FM2}
\]
It is the speed \(v_e(x)x_3\) on the cylindrical extension in
three dimensions, whose extra-coordinate mean is zero and
Gaussian noise factor is \(r\). Dimension reduction gives global
maximality of the extension, so (FM2) applies with no balance
constraints on \(v_e\). The same statement with compactly
supported bounded measurable speeds on regular interfaces
follows by approximation along the regular arcs. Work first
with supports away from their endpoints. The local terms have
bounded density \(a_e\le2r\phi(0)/\sigma\), by the conditional
normal derivative against a contrast with values in \([-1,1]\).
The joint Gaussian kernel is bounded on the bounded support and
the interface has finite arclength there, so \(L^2\) approximation
passes through the quadratic form. The points where the projection
is singular are irrelevant by coarea. One may measurably select
a given number of transverse crossings by their normal order
on each fiber.

On the selected crossings use a speed with factor
\[
 |ds/d\mathcal H^1|\exp(|x|^2/[2(1+r)]) .
\]
Multiply this speed by one coefficient for its pair tag.
The absolute projection Jacobian makes each selected crossing
contribute one to the pushforward on the \(s\) line after
factoring the Gaussian exponent. The second projection factor
on the local term is bounded by one. The joint planar density
factors exactly as
\[
 M_r(x,y)\phi_2(x)\phi_2(y)
  =\frac{\exp[-(|x|^2+|y|^2)/(2(1+r))]}
         {(2\pi)^2\sigma^2}
       \exp[-r|x-y|^2/(2\sigma^2)] .
\]
The remaining integrand on the local term therefore has
density at most \((2\pi)^{-1}\exp(\beta R^2)\) before
multiplication by \(a_e\).

For fixed tags choose the signs as above. Sum the positive
tag pairings, bound the transverse factor below by
\(\exp(-2ra^2/\sigma^2)\), and let \(K(s,t)=
\exp[-(s-t)^2/(2b^2)]\). The resulting kernel coefficient
is \(|\sum_j\epsilon_{e_j}d_{e_j}|^2\iint_{I^2}K\), while the
local term is bounded using \(mL\). The integral of \(K\)
is \(L b\sqrt{2\pi}H(L/b)\). Substituting these into (FM2)
gives the claimed coefficient. For two distinct tags the two
signs make their dot product \(+1\).

For changing tags, test the two speed families with tag
coefficients \(\langle w,d_e\rangle\), where \(w\) runs through
an orthonormal basis of the centered label plane. Summing the
inequalities squares the tag pairings. Thus the local term is
bounded using \(2mL\) and all cross terms are nonnegative.
Write \(n_e(s)\) for the crossing count of tag \(e\) on the
selected set. The summed kernel pairing after bounding the
transverse factor is
\[
 \iint K(s,t)\left[m^2+3\sum_e n_e(s)n_e(t)\right]ds\,dt.
\]
The scalar Gaussian convolution kernel \(K\) is positive
semidefinite. Since \(\sum_e n_e(s)=m1_I(s)\), the sum of
the three quadratic forms is at least
\(m^2\langle 1_I,K1_I\rangle/3\), by Cauchy--Schwarz in the
kernel seminorm. The numerator is consequently at least
\(2m^2\langle1_I,K1_I\rangle\). This proves (FM1).
[Extra-coordinate stability (G1)](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#translation-equations-on-an-unconstrained-space-of-speeds)
· [Conjugated kernel (EI3)](THREE_CELL_EXTERIOR_INDEX_AND_DILATION_CHAIN.md#the-critical-measure-for-compactness)

For the stated numerical consequences,
\(H(v)\ge1-\sqrt{2/\pi}/v>1-(4/5)/v\).
The factor \(r^{-1/2}\exp(-2r/25-9(1-r)/(2(1+r)))\) is
increasing on \([.9,1]\), because the derivative of its
logarithm is \(9/(1+r)^2-1/(2r)-2/25>0\). At \(r=.9\) its
negative exponent has magnitude \(9/125+9/38<31/100\), so
the exponential exceeds \(1-.31+.31^2/2-.31^3/6>.73\).
Also \(1/\sqrt{.9}>20/19\).
The lower bounds \((3/2)(20/19)(.73)(.9)>1\) and
\(2(20/19)(.73)(11/15)>1\) prove the two exclusions.

## A sharper estimate for two graph sheets

Suppose there are two regular graph sheets \(u=u_j(s)\), \(s\in I\),
with fixed tags, slope bounded by \(\Lambda\) in absolute value,
\(|s|\le R_s\), \(|u_j(s)|\le R_n\), and
\(|u_1(s)-u_2(s)|\le D\). The tags may agree. Put
\(c=|\langle d_1,d_2\rangle|\), so \(c\in\{1,2\}\).
For \(\varepsilon>0\), define
\[
 \begin{split}
 \mathcal R_0 &=\pi^2/L^2-1/2+R_s^2/4,\\
 \Delta(t)&=(1-r)\mathcal R_0+
      \frac{rt}{2}\left(1+\frac{1-r}{1+r}R_s^2\right).
 \end{split}
\]
A necessary condition is
\[
 e^{-\beta R_n^2}
 \left[
  1-\Delta(\Lambda^2)
  +\frac c2 e^{-r(1+\varepsilon)D^2/(2\sigma^2)}
          \bigl(1-\Delta((1+1/\varepsilon)\Lambda^2)\bigr)_+
 \right]\le1 .                                               \tag{FM3}
\]
The self term can also be replaced by its positive part.

This estimate conjugates only the normal Gaussian factor.
Use projected speed as in the preceding proof, replacing the
full exponential factor by \(\exp(u_j(s)^2/[2(1+r)])\),
and multiplying by a common nonnegative tangent cutoff \(g(s)\).
Choose the fixed signs to make both cross terms positive.
The tangent weight now stays the exact scalar joint Gaussian
\(\pi_r(s,t)\). The local terms cost at most
\(2a_{\max}\phi(0)e^{\beta R_n^2}\|g\|_{L^2(\gamma_1)}^2\).
The diagonal transverse differences satisfy
\(|u_j(s)-u_j(t)|^2\le\Lambda^2(s-t)^2\); the cross differences
satisfy
\[
 |u_1(s)-u_2(t)|^2
       \le (1+\varepsilon)D^2+(1+1/\varepsilon)\Lambda^2(s-t)^2 .
\]
For \(t_0\ge0\), the common tangent pairing obeys
\[
 \iint \pi_r(s,t)g(s)g(t)
       e^{-rt_0(s-t)^2/(2\sigma^2)}ds\,dt
 \ge
 \left[1-(1-r)\frac{\int|g'|^2d\gamma_1}{\int g^2d\gamma_1}
       -\frac{rt_0}{2}\left(1+\frac{1-r}{1+r}R_s^2\right)\right]
       \|g\|_{L^2(\gamma_1)}^2.
\]
Indeed \(1-r^n\le n(1-r)\) on Hermite degree \(n\), costing
the displayed Sobolev term. Use \(1-e^{-x}\le x\) and
\(2g(s)g(t)\le g(s)^2+g(t)^2\) for the second loss;
the conditional second moment of \((s-t)\) is
\(\sigma^2+(1-r)^2s^2\). The pairing is also nonnegative.
On \(I=(s_-,s_-+L)\) take
\(g(s)=\exp(s^2/4)\sin(\pi(s-s_-)/L)\), extended by zero.
If \(f\) denotes the sine, the quotient above is
\(\int |f'|^2/\int f^2-1/2+\int s^2 f^2/(4\int f^2)\),
by integration by parts. It is at most \(\mathcal R_0\).
The sum of the two diagonal weights is \(4\) and of the two
cross weights \(2c\). Cancelling the factor \(r/(2\pi\sigma)\)
against the upper bound \(a_{\max}=2r\phi(0)/\sigma\) in
the local term gives (FM3).

For example, (FM3) excludes two graph sheets if
\[
 r\ge .95,\quad R_s\le3,\quad R_n\le .5,\quad L\ge 5/2,\quad
 \Lambda\le1/20,\quad D\le\sigma .
\]
Take \(\varepsilon=1/5\). Using \(\pi<22/7\) and
\((1-r)/(1+r)\le1/39\), the two losses are less than
\(.17\) and \(.18\), respectively.
The two normal factors are at least \(1-1/312\) and
\(1-.6+.6^2/2-.6^3/6=.544\). Thus the left side in (FM3)
exceeds \((1-1/312)(.83+.544\cdot.82/2)>1\).

## Perforated and tapered interface-count tests

For a measurable subset \(E\), suppose the selected
regular transverse crossings above \(s\in E\) all lie in
\[
 |u-u_0(s)|\le a(s),\qquad |(s,u)|\le R(s).
\]
Here the functions \(a,R\) are nonnegative and bounded on the
observation interval. There are \(m(s)\) selected crossings above
\(s\), with nonnegative bounded integer \(m(s)\). Set \(m=0\) elsewhere.
This permits holes and varying multiplicity. Suppose that \(u_0\)
is \(\Lambda\)-Lipschitz. For any \(\varepsilon>0\), put
\[
 \kappa=1+(1+1/\varepsilon)\Lambda^2,\quad
 b=\frac{\sigma}{\sqrt{r\kappa}},\quad
 w(s)=\exp[-r(1+\varepsilon)a(s)^2/\sigma^2],\quad
 A(s)=\exp[\beta R(s)^2].
\]
Write \(J_b\) for convolution by the one-dimensional Gaussian density
of standard deviation \(b\) on Lebesgue space. Then for every bounded
nonnegative tangent test \(g\) with bounded support,
\[
 \frac{\chi}{2\sqrt{r\kappa}}
       \langle wm g,J_b(wm g)\rangle
       \le \int A(s)m(s)g(s)^2\,ds ,                          \tag{FM4}
\]
where \(\chi=1\) always, and \(\chi=3/2\) if the chosen crossings
use at most two pair tags in the entire observation interval.
For a straight strip one can take \(\kappa=1\) and omit the
\(1+\varepsilon\) in the exponent defining \(w\).

To prove the tapered kernel bound, use
\[
 (u-v)^2\le
  2(1+\varepsilon)(a(s)^2+a(t)^2)
       +(1+1/\varepsilon)\Lambda^2(s-t)^2.
\]
Use the conjugated projected speeds from (FM1) multiplied by
\(g(s)\). The local cost on the right of (FM2) is bounded by the local
factor \(A(s)m(s)g(s)^2\) times the same constant. The kernel
comparison just displayed replaces the old transverse lower
bound by \(w(s)w(t)\) and changes the normalized tangent
density to standard deviation \(b\).

For arbitrary tags apply the squared-tag trace test in (FM1).
Let \(n_e(s)\) be the number of selected crossings of tag \(e\).
After retaining \(w(s)w(t)g(s)g(t)\), the sum of the three
label-specific quadratic forms is at least one third of the
quadratic form of their sum, since \(J_b\) is positive
semidefinite. This gives \(\chi=1\) even when \(m\) varies.
For two tags, choose their signs so their inner product is
\(+1\). Their lengths equal \(\sqrt2\), so both signed tag
vectors have projection \(\sqrt{3/2}\) on their bisector.
All pairings before the kernel bound are nonnegative. After
the bound, the bisector component gives the stated factor
\(3/2\) and the perpendicular component has nonnegative
\(J_b\) energy. The argument allows arbitrary interchanges
and mixtures of the two tags between fibers.

Equivalently the compressed positive kernel
\[
  \frac{\chi}{2\sqrt{r\kappa}}\,
        B J_b B,\qquad B(s)=w(s)\sqrt{m(s)/A(s)},               \tag{FM5}
\]
has operator norm at most one on \(L^2(ds)\), where \(B\)
acts by multiplication. Substitute \(h=\sqrt{Am}\,g\) on
\(\{m>0\}\) in (FM4). Density gives all nonnegative \(h\) in
the space. For general \(h\) the quadratic pairing can only
increase after replacing \(h\) by \(|h|\), because the
compressed kernel is pointwise nonnegative. This justifies
using a numerically proposed test direction after verifying a
strict Rayleigh bound. The Gaussian kernel and the actual
count function stay in the same comparison.

## Automatic tag control for transient labels

Suppose a label \(k\) is absent at both normal sides of a
straight observation strip, but is present strictly between
them on each regular fiber with \(s\in E\subset I\). Select
one entry and one exit of label \(k\) on each such fiber. Both
selected tags involve \(k\). The tags satisfy the improved
two-tag case even if they change arbitrarily between fibers.
The other labels outside the strip need no fixed order.
Additional interface crossings within the strip are allowed.

Let \(L=|I|\), \(p=|I\setminus E|/L\), \(b=\sigma/\sqrt r\),
and suppose the strip is contained in \(B_R\) with constant
half-width \(a\). Apply (FM4) with \(m=2\,1_E\) and \(g=1_E\).
Since \(J_b1_I\le1\) pointwise,
\[
 \langle1_E,J_b1_E\rangle
   \ge \langle1_I,J_b1_I\rangle-2|I\setminus E|
   =L\bigl(H(L/b)-2p\bigr).
\]
Consequently the following is necessary:
\[
 \frac{3}{2\sqrt r}\exp(-2ra^2/\sigma^2-\beta R^2)
      \frac{H(L/b)-2p}{1-p}\le1.                              \tag{FM6}
\]
This excludes a long thin spectator excursion or a lens with
a fixed middle label even when its surface tags switch and
the middle label is absent on some sections.

In particular, \(r\ge.9,\ R\le3,\ a\le\sigma/5,\ L\ge8b\)
and \(p\le1/32\) are incompatible with this configuration.
Indeed the monotonicity check in (FM1) bounds the negative
exponent at \(r=.9\) by \(v=9/125+9/38\).
The exponential exceeds \(1-v+v^2/2-v^3/6>.7339\).
Since \(1/\sqrt{.9}>20/19\) and \(H(8)>.9\), the left side
in (FM6) exceeds
\[
            \frac32\frac{20}{19}(.7339)\frac{134}{155}>1 .
\]
When a thin collar already has two pure normal sides that
exclude the spectator, this is a geometric exclusion
without score or pressure control.

## Exclusion in a widening cone

The taper in (FM4) can replace a constant width bound entirely.
For example, consider the centered cone strip
\[
  0<s<5b,\qquad |u|\le s/17,\qquad b=\sigma/\sqrt r .
\]
For \(r\ge.9\) a distinguished label absent at both normal sides
cannot occur inside this strip on at least \(31/32\) of the fibers.
This uses the actual aperture \(1/17\), with no separate
noise-scale width condition at the outer end.

For the proof use \(m=2\,1_E\) as before, and use
\(R(s)^2\le 25b^2(1+1/289)\). After scaling \(x=s/b\), the
weight becomes \(w(bx)=\exp(-x^2/289)\). On the full interval
\(I\), bound \(w(bx)w(by)\ge 1-(x^2+y^2)/289\). The conditional
Gaussian tangent row on the interval is at most one, so
\[
 \langle w1_I,J_b(w1_I)\rangle
       \ge |I|\left(H(5)-\frac{50}{867}\right).
\]
Removing holes costs at most \(2|I\setminus E|\) as before,
since \(w\le1\). The analogue of (FM6) has numerator
\(H(5)-50/867-2p\).
The remaining rate factor is bounded below by
\[
 r^{-1/2}\exp[-C(1-r)^2/r],\qquad C=\tfrac{25}{2}(1+1/289).
\]
Its minimum over \([.9,1]\) is at an endpoint, since the
derivative of its logarithm times \(r^2\) is
\(C(1-r^2)-r/2\), which is strictly decreasing. At \(r=.9\)
its negative exponent has magnitude below \(.14\), and at
\(r=1\) the factor is one. On the full band it therefore
exceeds \((20/19)(.86)\). The resulting lower bound
\[
 \frac32\frac{20}{19}(.86)
 \frac{\,1-(4/5)/5-50/867-2/32\,}{1-1/32}>1
\]
proves the exclusion. The same calculation gives a translated
window in normalized tangent coordinates: for \(r\ge.95\),
\(b<s<6b\), \(|u|\le s/17\), and \(p\le1/25\), use \(86/867\)
instead of \(50/867\) and \(C=18(1+1/289)\) in the two bounds.
The rate factor then exceeds \((40/39)(.952)\), and
\[
 \frac32\frac{40}{39}(.952)
 \frac{\,1-(4/5)/5-86/867-2/25\,}{1-1/25}>1 .
\]

## Finite changes of tag sets

For two arbitrary selected crossings on each \(E\)-fiber,
suppose \(I\) has at most \(N\) internal cuts so that each
open subinterval allows at most two tag types on its selected
fibers. The permitted tag types can be different between
subintervals. Apply (FM4) separately to the pieces and add,
which has the effect of discarding all the interactions
between different pieces. In the exact tangent kernel,
each internal cut deletes at most
\[
 2\int_{s<c<t} \phi_b(s-t)\,ds\,dt=2b\phi(0)
\]
of ordered kernel mass. Bounding the holes as before proves
the necessary condition
\[
 \frac{3}{2\sqrt r}\exp(-2ra^2/\sigma^2-\beta R^2)
    \frac{H(L/b)-2p-2Nb\phi(0)/L}{1-p}\le1.                    \tag{FM7}
\]
At \(r\ge .9,\ R\le3,\ a\le\sigma/5,\ L\ge8(N+1)b\)
this excludes \(p\le1/32\) by the same rational lower test
as in (FM6). At \(r\ge .95\) it already excludes one internal
cut when \(L\ge8b,\ p\le1/100\) and the same bounds on \(a,R\)
hold. For the latter test use \(v=.08(.95)+9/78\),
\(1-v+v^2/2-v^3/6>.8257\), \(1/\sqrt{.95}>40/39\), and
\[
        \frac32\frac{40}{39}(.8257)\frac{.78}{.99}>1.
\]
The cost in (FM7) depends on the number of switches of the
allowed set of pair tags. Arbitrary switches within one
allowed two-tag set incur no cut cost.

A connected open spectator component projects onto an interval.
If its two boundary crossings stay in the strip and the spectator
is absent on both normal sides, this gives full occupancy on
almost every regular fiber of that interval. Both crossings
carry tags involving the spectator even when the adjoining
labels vary.

## Scope and replay

These comparisons apply to actual balanced maximizers, with
no sign hypothesis on the correlation derivative. They exclude
extended thin lenses with arbitrary switches between the two
tags of a transient label. Short or thick lenses remain open,
as does entry of arbitrary maximizers into a resolved collar.

The checker verifies the numerical corollaries in exact rational
arithmetic. The coarea, kernel and stability steps are analytic.

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_projected_interface_multiplicity.py
~~~

[Margin checker](check_three_cell_projected_interface_multiplicity.py)
