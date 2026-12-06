# Reciprocal angular impurity at a maximizing core

This is a necessary condition on actual planar Gaussian
noise-stability maximizers at any \(0<r<1\). It retains the
individual angular gap lengths of a dominant label about
any fixed center. Multiple small gaps cost quadratically
more at a given radial impurity. No exterior chart, companion
radius condition, or right-contact slope is assumed.
The conclusion concerns actual score winners with cylinder
stability, and does not apply to the independently aligned
arc extremizers.

Orient all active interfaces incident to label \(i\) outward
from that label. Set \(d=1-r^2\), denote the Gaussian-relative
Mehler kernel by \(M_r\), and use uniform bounds
\[
 L=\frac{r}{\sqrt d}\sqrt{\frac{2}{\pi}},\qquad
 H=\frac{4r^2\phi(1)}{d}
\]
on the gradient and Hessian of each pair score difference.
They follow from conditional Gaussian differentiation and
the bounds on the signed indicator contrast \([-1,1]\).

Fix a center \(q\) and a radius \(R\) on which label \(i\)
has width \(0<p_i(q,R)<1\). Let \(J_c(R)\) be the number of
connected open angular components of the complement of the
strict \(i\)-winner arcs between two \(i\)-arcs, and let
\(\ell_\alpha(R)\) be their lengths in radians. A change
between the other two labels inside such a component does
not split it. For almost every radius the angular
score contrasts have finitely many zeros and the active
crossings at the endpoints are regular and transverse.
Indeed pair contrasts are analytic, and a positive-measure
set of circles with an identically vanishing contrast
would contradict its planar null zero set. The regular
interface coarea formula discards singular boundary points
and exceptional radii. Use the actual winner partition,
with ties on a Gaussian null set.

At a regular endpoint \(x=q+R e_\theta\) incident to \(j\),
write \(W_{ij}=U_i-U_j-\beta_i+\beta_j\), and orient the
angular coordinate into its non-\(i\) gap. Then \(W_{ij}\)
vanishes at this endpoint, its derivative into the gap is
negative, and \(W_{ij}\ge0\) at the gap's other endpoint,
even if that endpoint is incident to \(k\). The chain
rule gives \(|\partial_\theta^2 W_{ij}|\le R L+R^2H\).
Taylor's upper bound at the other endpoint consequently
gives
\[
     a(x)|N(x)\cdot e_\theta^\perp|
                 \le \frac{L+RH}{2}\ell_\alpha(R)=:A(x).
                                                               \tag{RIa}
\]
It is the length of the actual gap at this endpoint,
with no relaxation to the sum of all gap lengths.

## Full radial operator on reciprocal endpoint weights

Write \(u=x-q\), \(b=r/(1+r)\), and let
\(d\mu(x)=|N\cdot e_\theta^\perp|d\nu_e(x)\)
on the active interfaces incident to \(i\). Choose any
nonnegative speed \(f(x)=\zeta(x)|N\cdot e_\theta^\perp|\)
supported on regular endpoints from the selected circles.
It needs no volume constraint in the linear auxiliary
Hermite block. The ordinary cylinder stability inequality
(G1) holds for bounded measurable speeds by the approximation
stated there. Its interaction incidence product is \(2\)
for the same opposing label and \(1\) for the other. It
can therefore be bounded below by the scalar kernel
\(M_r(x,y)\) when \(\zeta\ge0\). Equation (RIa) gives
\[
  \int A(x)\zeta(x)^2d\mu(x)
    \ge r\iint M_r(x,y)\zeta(x)\zeta(y)d\mu(x)d\mu(y).           \tag{RIb}
\]

The exact factorization for \(x=q+u,\ y=q+v\) is
\[
       M_r(x,y)= e^{b|q|^2}e^{bq\cdot u+bq\cdot v}M_r(u,v).
\]
Average the weighted scalar endpoint measure over common
rotations about its shifted origin before taking its
quadratic energy. This can only decrease the energy,
because the Gaussian-relative Mehler kernel is positive
definite and rotation-invariant about zero. For compact
measures, positive definiteness follows directly by
expanding \(e^{(r/d)u\cdot v}\) into rank-one monomials.
Equivalently each angular Fourier coefficient has a
positive rank-one Bessel expansion. Rotation averaging
therefore retains the radial kernel
\[
 {\cal K}_r(R,S)=\frac{e^{-r^2(R^2+S^2)/(2d)}}{d}
                                  I_0(rRS/d) .
\]
For a compact radial test \(h\ge0\), use
\(\zeta=h(R)e^{bq\cdot u}/A(x)\), first on sets
where all terms are bounded and \(A>0\). Let \(d{\cal M}_q\)
be the endpoint-radius pushforward of
\(e^{b|q|^2+2bq\cdot u}A^{-1}d\mu\).
Coarea gives
\[
 d{\cal M}_q(R)=\frac{2}{L+RH}
 \sum_{\text{endpoints }x=q+u}
  \frac{\phi_2(q+u)e^{b|q|^2+2bq\cdot u}}{\ell_\alpha(R)}\,dR .
\]
For bounded truncations (RIb) gives the radial operator bound
\[
    r \iint {\cal K}_r(R,S)h(R)h(S)
                  d{\cal M}_q(R)d{\cal M}_q(S)
               \ \le\ \int h^2d{\cal M}_q .                   \tag{RIc}
\]
The bound extends by monotone exhaustion to all nonnegative
radial tests of finite right-hand side. On compact radii,
local finiteness of this reciprocal measure also follows
from the constant test and the strictly positive kernel
minimum, so there is no hidden finiteness assumption in the
exhaustion. Since the kernel is nonnegative, taking the
absolute value of a signed test can only increase its
quadratic energy while preserving its \(L^2\) norm.
Thus (RIc) also holds for all real tests for which it is defined.
On binary radii with a fixed pair \(i,j\), the same proof
using only those radii replaces \(r\) on the left by \(2r\).
At such an endpoint either of its incident \(i\)- and
\(j\)-arc lengths may be used in (RIa); use the smaller of the two.

For \(q=0\) every gap gives two equal angular weights. Cauchy--Schwarz
and \(\sum_\alpha\ell_\alpha=2\pi(1-p_i(0,R))\) give the width-only
lower measure
\[
 d{\cal M}_0(R)\ge
 \frac{2\phi_2(R)}{\pi(L+RH)}
              \frac{J_c(R)^2}{1-p_i(0,R)}\,dR                 \tag{RId}
\]
on mixed radii, and the measure is zero on pure radii.
The same bound for any \(q\) multiplies the right side by
\(\exp[-\tau(|q|^2/2+|q|R)]\), with
\(\tau=(1-r)/(1+r)\). In fact
\(\phi_2(q+u)e^{b|q|^2+2bq\cdot u}=
\phi_2(R)e^{-\tau(|q|^2/2+q\cdot u)}\).
The translation cost is mild as \(r\) approaches one.

In particular, let
\[
       v_n(R)=d^{-1/2}e^{-r^2R^2/(2d)}
                             \frac{(r/(2d))^nR^{2n}}{n!}.
\]
The Bessel expansion gives \({\cal K}_r=\sum_{n\ge0}v_n\otimes v_n\).
For every finite choice of indices, (RIc) implies
\[
              r\left[ \int v_m v_n\,d{\cal M}_q \right]_{mn}
                                      \preceq I .             \tag{RIe}
\]
One may replace \(d{\cal M}_q\) by any of the lower measures
above because the moment Gram depends monotonically on the
measure in positive-semidefinite order. The degree-zero term
alone gives a global scalar reciprocal bound, including the
weight \(e^{-r^2R^2/d}\), with no choice of a compact radial
cutoff required. The measure test is separate from AS and the
width-only aligned objective.

## A directed finite region and a core screen

Take the physical radial interval \(I=[.4,.5]\) and
\(r\in[.892,.920]\). For \(l=.4,\ u=.5\), a uniform lower on
\({\cal K}_r\) over \(I^2\) is
\[
 K_{\min}=
  d^{-1}\exp\left[\frac{r l^2}{1+r}
      -\frac{r(u-l)^2}{2d}\right] e^{-a_+} I_0(a_+),
     \qquad a_+=ru^2/d .
\]
This follows from rewriting the exponent with
\(-r(R-S)^2/(2d)\) and using monotonic decrease of
\(e^{-a}I_0(a)\). The latter follows from its
nonnegative angular integral representation.
The directed scalar replay over 280 rate slabs gives
\[
       r  K_{\min}\frac{2\phi_2(u)|I|}{\pi(L+uH)}>.00454 .
\]
The constant test on any mixed subset \(E\subset I\) in
(RIc) now yields
\[
         \int_E\frac{J_c(R)^2}{1-p_i(0,R)}\,dR
                               <\frac{.1}{.0045}.             \tag{RIf}
\]
Therefore every balanced width law with \(.996\le p_i<1\)
almost everywhere throughout \(I\) is excluded from actual
maximality. This applies to every actual angular realization
with no restriction on the other radii. More generally
it caps the mixed subset length when the minority width
is uniformly bounded there. The binary pair restriction
doubles the constant, and \(J_c\ge2\) quadruples the
width-only demand. This is stronger than an upper on
ordinary mean impurity alone. The law may realize arbitrarily
small positive mean impurity using fully pure rings, which
are outside the constraint's mixed radial measure.

The preceding width law can be attained with \(p_i=.997\)
and a single spectator of width .003 on \(I\), and
constant widths on its complement chosen by ordinary
balance. Those exterior widths are between .25 and .4.
In particular its \(4/3\)-companion radii are not nearly
pure, so this is a measured region excluded without the
companion hypothesis of OG5. This example does not claim
separation from every value comparison in the coverage chart.

A quantitative onset consequence is that if a pure core ends
at radius \(R_0\) and the label is mixed almost everywhere in
\((R_0,R_0+\delta)\), then its complementary width can't be
\(O(R-R_0)\) throughout this interval, since the reciprocal
integral would diverge. More generally, Cauchy--Schwarz in
(RIf) forces a lower bound proportional to the squared
length of any measurable mixed subset on its integrated
total minority width. This does not yet bound the extent
of a perfectly pure core, nor assert that every nearly pure
candidate has a mixed interval of positive measured length.


## A binary core with a positive inner minority

Put \(\sigma=\sqrt{1-r^2}\) and fix distinct labels \(i,j,k\).
Suppose the actual winner \(k\) is absent in \(B_{.85\sigma}\),
and \(j\) has positive mass inside \(B_{.5\sigma}\).
For \(I=[.5\sigma,.8\sigma]\), every actual maximizer then satisfies
\[
  \frac1{|I|}\int_I p_j(0,R)\,dR
     \ \ge\ \frac{.6 e^{-.64}}{\pi^2(2\phi(0)+3.2\phi(1))}
     \ >\ .02038 .                                              \tag{RIg}
\]
This holds for every \(0<r<1\). The left side is a single
linear radial width measurement.

By the [persistent-minority consequence of the closed-loop exclusion](THREE_CELL_CURVATURE_SHORT_INTERFACE_EXCLUSION.md#non-strict-circles-and-a-persistent-minority),
there is a strict \(j\) win on every circle in \(I\). A strict
\(j\)-winner component cannot cross a circle without \(j\) width.
Such a confinement would give a compact regular binary boundary
inside \(B_{.85\sigma}\), including tangencies to the comparison
circle. The same proof accounts for dormant ties.

Write \(a=|I|^{-1}\int_I p_j(0,R)dR\) and let \(x\) be the fraction
of radii in \(I\) that are pure \(j\). If \(a>1/2\) the required
bound already holds. Otherwise the mixed radii have measure
\(|I|(1-x)\) and integrated \(j\) width \(|I|(a-x)\).
Cauchy–Schwarz bounds the integral of the reciprocal on the mixed
part below by \(|I|(1-x)^2/(a-x)\), which is at least \(|I|/a\)
since \(x(1-2a+ax)\ge0\). There is no pure \(i\) part.

Apply (RIc) with the binary factor \(2r\) on the mixed radii
and use the constant test. One can discard all higher Bessel
terms and use \(I_0\ge1\). Here
\[
 L+.8\sigma H\le
       (r/\sigma)(2\phi(0)+3.2\phi(1)).
\]
The kernel and endpoint density lower factors together
supply \(\sigma^{-2}(2\pi)^{-1}e^{-.32(1+r^2)}
\ge \sigma^{-2}(2\pi)^{-1}e^{-.64}\). Combining with (RId),
the interval length \(.3\sigma\), and the reciprocal integral
bound gives \(1\ge .6e^{-.64}/[\pi^2(2\phi(0)+3.2\phi(1))a]\).
The directed constants give (RIg).
Third-label clearance may be supplied by an actual winner
test, such as (KC3) in its stated range. The estimate does
not supply clearance or force a minority win inside the
smaller disk.

[Directed constants](check_three_cell_reciprocal_angular_impurity.py).

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_reciprocal_angular_impurity.py
~~~
