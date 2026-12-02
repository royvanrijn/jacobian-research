# Explicit local junction and comparison constants

The compact change comparison around the Euclidean tripod
has a quadratic deficit with an explicit constant. It gives
a quantitative noise-scale comparison when an exterior
tripod can be pinned, and an explicit conditional Gaussian
cutoff for defects of bounded noise-scale support. Pairwise
transversality and rank-two transversality have different
local requirements.

## A rank-one triple tie passes the small-ball test

Let \(b=1/8\) and choose \(a\) by
\(\Phi(a)-\Phi(b)=1/6\). In Euclidean coordinates \((x,y)\),
take \(A_3=\{0<x<b\}\cup\{x>a\}\), \(A_1\) its reflection
across \(x=0\), and \(A_2\) the complement. The sets are
cylindrical in \(y\). With \(P_i=G*1_{A_i}\), one has
\(P_i(0)=1/3\) and the gradients are \(0,\pm g\,\mathbf e_x\),
where
\[
   g=\phi(0)-\phi(b)+\phi(a)>33/100 .
\]
Indeed \(a<3/5\), and \(\phi(3/5)>33/100\).
Every pair contrast has Hessian norm at most
\(4\phi(1)<1\), by differentiating the Gaussian kernel
against its input bounded in \([-1,1]\). Thus for
\(|x|\le1/8\) the assigned extreme label is the winner
and beats either other label by at least \(|x|/5\).
The label \(A_2\) is absent inside the ball but ties at
its center. The score Jacobian has rank one.

In fact the partition strictly minimizes the relative
Gaussian cut against every nonzero change in
\(B_{1/8}\) with the exterior fixed. If the changed area
is \(m\), the region in this ball with \(|x|\le t\)
has area at most \(4(1/8)t\). Integrating the layer
bound gives \(2L\ge(2/5)m^2\) for the score regret.
For the self-interaction \(Q\), the three squared
\(L^1\) norms of the indicator changes sum to at most
\(2m^2\). Hence \(Q\le m^2/\pi\) and \(2L-Q>0\).
The example concerns a triple score tie on a specified
window. It makes no claim about compact changes on
larger windows or about rank-one genuine three-arm
junctions. In particular a small-ball test certifying
all pair gradients cannot certify rank two on its own.

### A genuine rank-one junction can minimize on a fixed local window

A genuine cusp example also follows from the same
one-direction gradient estimate. Fix \(s=1/100\).
Outside \(B_s\) prescribe label two on \(\{|y|\ge c\}\)
and split the remaining strip into labels one and three
according to the sign of \(x\), for \(9/10\le c\le21/20\).
Inside \(B_s\) let \(U_c\) minimize the unit Gaussian cut
with this exterior. There is a parameter \(c\) for which
the origin is a genuine triple junction of \(U_c\), all
three pair gradients are distinct, and the score
Jacobian has rank one.

For existence, maximize relative agreement first over
simplex-valued profiles on the ball. The kernel is
continuous on the ball square and the exterior score
is a bounded linear term. Weak-star compactness
gives a maximizer. A profile with two positive
components on a set of positive area admits a
two-sided transfer there. The strictly positive
Gaussian Fourier multiplier makes the average
interaction of the two signs strictly positive, so
the maximizer is ordinary. Such a maximizer assigns
a winning score almost everywhere.

Every candidate with this exterior has each of the
three ordered pair derivatives in the \(x\) direction
at least \(1/5\) throughout \(B_s\), ordering the
labels from left to right. At the center of the
unmodified horizontal-strip model the two adjacent
pair derivatives equal
\(\phi(0)(1-2\overline\Phi(c))>6/25\).
Moving within the ball changes a contrast derivative
by at most \(s\) since its Hessian has norm below one.
Changing the labels on the ball alters it by at most
\(2|B_s|\|\partial_x G\|_\infty\le s^2\).
Consequently the sublevel set \(\{|P_i-P_j|\le t\}\)
has area at most \(4st/(1/5)\) in the ball for each
pair, by slicing in \(x\). For any transfer from a
winning label, sum over the three unordered pairs
and integrate the resulting linear sublevel bound.
This gives \(2L\ge m^2/(60s)\), where \(m\)
is the changed area. Since \(Q\le m^2/\pi\),
the local minimizer is unique.

Changing \(c\) changes the exterior scores uniformly
on \(B_s\), since the moving exterior stripes have
Gaussian mass there tending to zero. Compactness
and uniqueness give weak-star continuity of \(U_c\)
on the ball and hence continuity of its central
scores. Its reflection symmetries follow from
uniqueness: reflecting \(x\) swaps labels one and
three, and reflecting \(y\) fixes all three. At the
two ends of the parameter interval the central label
two score lies on opposite sides of \(1/3\), since
it is within \(s^2/2\) of \(2\overline\Phi(c)\).
Thus there is a triple score tie for some \(c\).
At that parameter all \(y\) derivatives vanish,
and the pair gradients are distinct by the uniform
\(x\)-derivative bound. The second \(y\) derivative
of the label two score minus either extreme score
is positive. It is within \(s^2\) of
\(3c\phi(c)>1/2\), the value for the unmodified model.
Therefore label two wins strictly at \((0,y)\)
for all sufficiently small nonzero \(y\).
At \((x,0)\) the two extreme labels win on
opposite sides of zero. This proves that the
rank-one tie is genuine. The fixed exterior is part
of the example, and the minimization is on \(B_s\).

## Explicit tripod coercivity with a fixed exterior

Let \(Y\) denote the Euclidean regular tripod, and
let \(B\) be an ordinary partition equal to \(Y\)
outside a disk of radius \(R\ge1\) centered at the
vertex. Write \(m=|\{B\ne Y\}|\) and \(\mathcal J\)
for the relative cut in (P5). Then
\[
 \mathcal J(B)\ \ge\ \kappa_R m^2,\qquad
 \kappa_R=\frac{\exp(-6R^2)}{6400\pi R^2}.                  \tag{QJ1}
\]
The bound quantifies the three nonnegative costs in the
existing Euclidean fiber proof. Use coordinates \((s,x)\)
where \(s>0,x=0\) is the ray between \(A\) and \(B\),
and call their third label \(M\). Use the fiber
thresholds \(a_s,b_s\), width \(m_s=b_s-a_s\),
center \(c_s=(a_s+b_s)/2\), and centered rearrangement
\(U^*\) of (J11)--(J13).
[Euclidean fiber comparison](EUCLIDEAN_THREE_CELL_JUNCTION.md#strict-comparison-by-fiber-rearrangement)

Let \(\delta_A(s),\delta_B(s)\) be the \(L^1(dx)\)
deviations of the two outer labels from their halfline
fibers at the mass-matching thresholds \(a_s,b_s\).
On a fiber at \(s\in[-R,R]\), changes occur in
\([-w_s,w_s]\) with \(w_s=\sqrt{R^2-s^2}\).
A mass-matching threshold lies between the smaller of the original
threshold and \(-w_s\), and the larger of that threshold and \(w_s\).
Indeed the corresponding lower and upper halfline indicators bound
the changed fiber pointwise, with the order reversed for a right
halfline. The original thresholds have magnitude \(\sqrt3(-s)_+\).
Thus \(|a_s|,|b_s|\le\sqrt3 R\), and \(\delta_A,\delta_B\le4w_s\)
by the triangle inequality and mass matching.

For comparison use unchanged fibers \(t\in[R,R+1/10]\),
where both thresholds are zero. At the normal translation that aligns
the two mass-matching thresholds, the excess in (J12) is precisely
\(\delta_A(s)\), respectively \(\delta_B(s)\).
The excess is \(2\)-Lipschitz in the translation.
It is at least half the deviation when the translation varies
by at most one quarter of the deviation. The magnitude of every
such translation is at most \((1+\sqrt3)R\).
On both intervals the product of the normal and tangential
densities is bounded below by
\[
  k_R=\frac{1}{2\pi}\exp(-6R^2),
  \qquad (1+\sqrt3)^2+(21/10)^2<12.
\]
Keeping one order of the pairs and the factor \(1/2\) for the
sum of binary disagreements, the contribution of (J12) is at least
\[
 \frac{k_R}{80}\int_{-R}^R(\delta_A^2+\delta_B^2)\,ds .
\]
For the same comparison fibers, (J13) is
\(F(m_s/2-c_s)+F(m_s/2+c_s)-2F(m_s/2)\).
Since \(F''=2\phi\), this is at least \(2\phi(\sqrt3 R)c_s^2\).
The resulting contribution is at least
\((k_R/10)\int_{-R}^R c_s^2\,ds\).

For the centered rearrangement, restrict to \(D=\{x>0\}\)
and write \(g(s,x)=-s-x/\sqrt3\). The reference third
indicator on \(D\) is \(1_{\{g>0\}}\). Let \(E\) be the
third-label discrepancy on \(D\) and \(m_+=|E|\).
By the calibration in (J10) its cost is at least the
nonnegative slack for its binary indicator against
\(\operatorname{sgn}(g(p)-g(q))\), integrated with kernel
\(2G(p-q)+G(p-\sigma q)\). Here \(\sigma q\) is reflection
in the pair line. For \(p\in E\) take \(q\) in the unchanged
strip \(-R-1/10\le s_q\le-R\), with \(g(q)\) strictly between
\(g(p)\) and zero and \(|g(q)|\le 1/10\). The slack is two.
The allowed \(q\) have area \((\sqrt3/10)\min(1/10,|g(p)|)\).
Both normal coordinates are in \([0,(6/5)\sqrt3 R]\)
and \(|s_p-s_q|\le(21/10)R\), so the kernel is at least \(k_R\).
The set \(E\) lies in a rectangle of area \(2\sqrt3R^2\),
and the portion of the rectangle where \(|g|<t\) has area
at most \(4\sqrt3Rt\). With \(t=\min(1/10,m_+/(8\sqrt3 R))\),
this yields
\[
 \int_E\min(|g|,1/10)\,dp
 \ge \frac{m_+ t}{2}\ge\frac{m_+^2}{40\sqrt3 R^2}.
\]
Thus the scalar calibration contributes at least
\(k_R m_+^2/(200R^2)\).

The total label defect is at most
\(\int_{-R}^R(\delta_A+\delta_B+2|c_s|)\,ds+2m_+\).
Indeed, compare successively with the halfline fibers
at \(a_s,b_s\), with their centered version, and with \(Y\).
Cauchy--Schwarz bounds the square of this sum by
\(8R\int(\delta_A^2+\delta_B^2)+32R\int c_s^2+16m_+^2\).
The three contributions dominate \(k_R m^2/(3200 R^2)\),
which proves (QJ1).
[Calibration criterion](https://arxiv.org/pdf/1905.00623)
[One-dimensional rearrangement, through the Riesz inequality](https://arxiv.org/pdf/math/0506336)

## Pinning a noise-scale model without enumeration

Let \(u\) be an ordinary Euclidean unit-kernel profile
whose cut gain under any change in \(B_R\) is at most
\(\varepsilon\), and let \(Y\) be a translated or rotated
tripod with apex at the center of that ball. Define
\[
  \tau_R=\iint_{x\in B_R,\ y\notin B_R}
                  G(y-x)\mathbf1_{\{u(y)\ne Y(y)\}}\,dx\,dy.
\]
Use the comparator which replaces \(u\) by \(Y\) on the
ball. Change its exterior and the exterior of \(u\) to
\(Y\) in the relative cut. The only added terms are
interactions across the ball boundary. The product of
the two label-difference vectors is bounded in absolute
value by two, and there are two orders. Thus (QJ1) gives
\[
  |\{u\ne Y\}\cap B_R|
       \le \sqrt{(\varepsilon+4\tau_R)/\kappa_R}.             \tag{QJ2}
\]
For a checked annulus of width \(L\) outside \(B_R\),
the exterior discrepancy is bounded by the changed
area in the annulus plus
\(\pi R^2\exp(-L^2/2)\). This is an analytical
replacement for an exhaustive microscopic model
test when a tripod exterior can be checked with that
accuracy. The small prefactor \(\kappa_R\) is a cost of
this particular exterior pinning argument.

For example, at \(R=5\), a width-20 annulus leaves a Gaussian
tail charge below \(5\cdot10^{-85}\). Ambient annular mismatch
at most \(4\cdot10^{-79}\) and cut gain at most \(10^{-78}\)
then suffice to make the interior mismatch at most \(1/2000\).
The annular mismatch budget shows where this particular route
to a fitted rank-two chart is costly.

## A quantitative rank-two check for a fitted tripod

For the unweighted Euclidean scores at the vertex of a
regular tripod, the label gradients are
\(\sqrt3/(2\sqrt{2\pi})\) times the unit bisectors.
The Jacobian with rows \(\nabla(P_1^Y-P_2^Y)\) and
\(\nabla(P_2^Y-P_3^Y)\) has smallest singular value
\(3/(4\sqrt\pi)\). Suppose that at a triple tie of
the candidate, its adjusted scores differ componentwise
from the tripod scores by at most \(10^{-4}\), and
the two gradient contrasts differ by at most \(10^{-2}\)
each in Euclidean norm. Then the candidate Jacobian has
smallest singular value greater than \(1/3\).

In fact at the tie the spread of the tripod scores is
at most \(2\cdot10^{-4}\). In a tripod sector at distance
\(l\) from its apex, one of the two pair lines has inward
distance at least \(\sqrt3l/2\). The Euclidean margin in
(P5), with \(c_*>1/200\), then places the tie within
\(1/20\) of the apex. The contrast Hessians have norm
less than one. The Jacobian loses at most
\(\sqrt2/20+\sqrt2/100\) in operator norm relative to
the vertex Jacobian, proving the bound. This is a
two-row singular-value test.

For example, at a triple tie of unit Gaussian Euclidean
scores adjusted by prices of absolute value at most
\(10^{-5}\), it is sufficient that the label mismatch
with some tripod in the radius-five ball about the tie
be at most \(1/2000\). Each unadjusted score error is
at most \(m/(2\pi)+\exp(-25/2)\), and its gradient
error is at most \(m/(2\pi)+6\exp(-25/2)\).
These follow by splitting the convolution at radius five
and applying the two-dimensional Gaussian radial
moments. Together with the price error they meet the
preceding cutoffs. The tripod need not initially be
centered at the tie, and its rotation is arbitrary.
The needed mismatch can come from (QJ2) if an annulus
can be pinned. In noise coordinates for the Gaussian
maximizers, the conditional mean and variance errors
from (MR1) must fit inside the same score and gradient
tolerances.
[Approximate minimality for Gaussian maximizers](THREE_CELL_NEAR_ONE_MULTISCALE_RIGIDITY.md#transfer-to-actual-gaussian-maximizers)

## Explicit radii from local transversality

In Gaussian noise coordinates the norm of every
pair-contrast Hessian is below two. In fact the bound
\(4\phi(1)\) for the unit Gaussian must be multiplied
by \((er/\sigma)^2\le1\). Each individual score
has noise-coordinate gradient norm below one.
At a strictly binary tie, let \(\Delta>0\) be the
adjusted spectator gap and let \(\gamma>0\) be a lower
bound on the scaled pair gradient. With tangent
coordinate \(s\) and normal coordinate \(t\), put
\[
 b_{\rm line}=\min(\Delta/8,\gamma/16).
\]
On the square \(|s|,|t|\le b_{\rm line}\) the
spectator stays below the competing pair, and the
pair difference has positive normal derivative
at least \(\gamma/2\). At \(t=0\) the value of the
difference has magnitude at most \(s^2\), by the
Hessian bound and its zero tangential derivative at
the tie. The values at \(t=\pm b_{\rm line}\) have
opposite signs. The active tie is therefore a
unique normal graph with
\[
 |t(s)|\le 2s^2/\gamma,\qquad
 |t'(s)|\le 8|s|/\gamma .
\]
This is a local chart aligned to its own tie normal.

At a triple tie satisfying the fitted-tripod rank-two
test, take the two score differences as coordinates.
Their derivative at the tie has inverse norm
at most three. On the noise ball of radius \(1/100\)
the norm of the derivative change is at most
\(2\sqrt2/100\). The fixed-Jacobian inverse map
is a contraction of that ball into itself for
targets of norm at most \(1/400\).
Consequently the score-coordinate chart is injective
on the source ball and covers the target ball.
The winner regions within those score coordinates
give the three incident interfaces.

For example, the explicit pairwise estimate gives
\(\gamma=9\cdot10^{-10}\) on \(B_{3000}\) if
\(r\ge1-5\cdot10^{-74}\) and the coarse label
distance is at most \(10^{-8}\).
The pairwise noise tolerance comes from the
recoloring gain and mass-repair constants, with a
polynomial dependence on the physical radius after
canceling the local Gaussian density. The fitted
rank-two condition, coarse distance assumption and
synchronization of these local charts are separate
inputs. The cutoff here certifies the pairwise chart
conditionally, while (QJ3) certifies an exact
comparison on its bounded-support class.
[Quantitative pairwise transversality](THREE_CELL_NEAR_ONE_QUANTITATIVE_TRANSVERSALITY.md)
[Multiscale alignment](THREE_CELL_NEAR_ONE_MULTISCALE_RIGIDITY.md#dyadic-flux-comparison)

## An explicit Gaussian cutoff for bounded noise-scale defects

Let \(e=\sqrt{2(1-r)}\) and \(R\ge1\). If a planar
ordinary partition \(A\) agrees with the central simplex
outside \(B_{Re}\), then
\[
 e^2\le\frac{\exp(-6R^2)}{80\,000\,000\,R^5}
 \quad\Longrightarrow\quad
 S_r(T)-S_r(A)
 \ge \frac{\kappa_R}{8\pi}\,
             \frac{|\{A\ne T\}|^2}{e^2}.                  \tag{QJ3}
\]
Balance is unnecessary. In particular
\(r\ge1-1.5\cdot10^{-11}\) suffices for radius \(R=1\)
in noise units. To prove the bound, divide the
deficit by \(e^2\) in noise coordinates as in (P9).
Its weight is \(G(y-x)\phi_a(e(x+y)/2)\),
with \(a^2=1-e^2/4\). Put \(c_0=1/(2\pi)\).
For \(|x|\le R\) and \(y=x+z\), with \(e\le1/2\),
\[
 \begin{split}
 \big|\phi_a(e(x+y)/2)-c_0\big|
   &\le c_0e^2(1+2R^2+|z|^2),\\
 \big|\nabla_x\phi_a(e(x+y)/2)\big|
   &\le c_0e^2(2R+|z|).
 \end{split}
\]
The derivative is at fixed \(y\). Using
\(\mathbb E|Z|<2\), \(\mathbb E|Z|^3<4\),
the error in a pair score gradient relative to
the Euclidean score multiplied by \(c_0\) is
bounded by \(14c_0e^2R^2\). The error vanishes
on the pair line by reflection, so the resulting
regret satisfies
\(|L_e-c_0 L_0|\le2800c_0e^2R^3L_0\).
This uses the margin \(c_*\min(t,1)\ge t/(200R)\)
at inward normal distance \(t\le R\).

On \(B_R^2\) directly use \(|x+y|\le2R\) to bound the
self-interaction error by \(6c_0^2 e^2 R^2m^2\),
where \(m=|\{A(e\,\cdot)\ne Y\}|\). Indeed the
sum of the squared indicator-change \(L^1\) norms
is at most \(2m^2\). With \(Q_0\le2c_0 m^2\)
and \(2L_0=\mathcal J+Q_0\),
\[
  2L_e-Q_e
  \ge (c_0-2800c_0e^2R^3)\mathcal J
        -5606c_0^2e^2R^3m^2 .
\]
The displayed cutoff makes the coefficient of \(\mathcal J\)
at least \(c_0/2\) and the error at most
\(c_0\kappa_R m^2/4\). Apply (QJ1) and return to
physical coordinates. This quantifies (P9) for its
bounded-support class.

## Explicit core coercivity and the quadratic cutoff term

Let \(f\) be the clipped inner speed used in (R6),
orthogonal to the rotation, and \(b\) its standard
constant projection. Use the energy \(E(f)\) from
(R4), the sum of the standard and sign squared
differences with their \(1/2\) normalization. For
\(r\ge3/4\),
\[
 \mathfrak q_r(f)
  \ \ge\ \frac{E(f)+e\|f\|_\nu^2}{32}
                    -19e\|b\|_\nu^2 .                     \tag{QJ4}
\]
The row identity (S17) writes the form as \(E/r\)
minus a potential on the standard component. Its
pointwise coefficient is \((1-r)a_r/r^2\le3e/4\),
since (S15) bounds \(a_r/r\le 5\phi(0)/(2\sigma)<1/\sigma\).
For \(f-b\) the gap (S37) is at least \(4e/25\)
on its squared norm. Take \(1/10\) of the row
identity bound and \(9/10\) of the gap to get
\((E+e\|f-b\|_\nu^2)/16\).
Restoring \(b\) changes no squared-difference term.
Its potential cross term and square cost at most
\(e\|f-b\|_\nu^2/32+(75/4)e\|b\|_\nu^2\).
Use the orthogonality of the projection to obtain (QJ4).
[Interface gap and row identities](SIMPLEX_INTERFACE_SYMMETRY.md)
[Core comparison (R6)](THREE_CELL_NEAR_ONE_EXACT.md#cutoff-rotation-gauge-and-balance)

The pure quadratic cutoff contribution in (R12)
admits the bound \(15(E_C+E_O)/R^2\).
Choose \(\chi=\cos\vartheta,\psi=\sin\vartheta\)
with \(|\vartheta'|\le2/R\) on the transition.
For \(s\in[R/2,6R]\) and \(eR\le1/3\),
\(\mathbb E[(S'-s)^2\mid S=s]\le 2e^2\).
The normal pair density at the origin is below \(1/(5e)\).
The squared difference of the two cutoff coefficients
is bounded by \(4(s-t)^2/R^2\).
With \(2|g(s)g(t)|\le g(s)^2+g(t)^2\),
this gives \(8e/(5R^2)\) times the sum of graph
squared norms on the annulus. If the shifted
tangential Gaussian weights are within a factor two
and each clipped height has magnitude at most \(1/2\),
then the inner and outer terms in (R13) satisfy
\(e\sum_k\int g_k^2d\gamma_1\le 6E_C+9E_O\).
For the inner term use \(2/\phi(0)<6\).
For the outer term use
\(|\Phi(u)-1/2|\ge |u|/3\) on that height interval.
This proves the stated coefficient for the quadratic
term. The relative density and separated-pair
remainders of (R12) still require their own bounds.
[Annular comparison (R12)](THREE_CELL_NEAR_ONE_EXACT.md#localizing-the-comparison-in-the-graph-annulus)

## Explicit exterior coercivity

For \(R\ge500\), \(eR\le1/3\), and tube aperture
at most \(1/16\), the exterior estimate in (R7) holds
with
\[
                     N_r(O)-N_r(T)\ge E_O/256.            \tag{QJ5}
\]
Here \(E_O\) has exactly the terms specified in (R7),
including both binary merges and the regret reserve
\(e^2R^2 L_O\). We give constants in the exterior proof.
[Definition of the exterior energy](THREE_CELL_NEAR_ONE_EXACT.md#the-clipped-competitors-and-their-energies)
[Tube comparisons (CT1)--(CT10)](THREE_CELL_EXTERIOR_TUBES.md)

**Binary coercivity.** In (CT1) one can take \(c=1/25\).
On an interval of length at most \(\sigma\), the
Mehler density relative to the product marginals is
at least \(\exp(-1/2)/\sigma\).
For a longer interval keep its more massive
one-sided part, of mass at least \(d/2\),
and reflect if necessary. If this subinterval is short,
apply the previous bound. If it is long with left
endpoint \(a\) satisfying \(a\sigma\ge1\), the initial
block of length \(\sigma\) retains a fraction at least
\(1-\exp(-1)\) of its mass and has the same density bound.
Otherwise restrict the first endpoint to the first
two units, retaining a fraction at least \(1-\exp(-2)\).
For such an endpoint \(x\),
\(0\le (1-r)x/\sigma\le 6/5\) using \(e\le1/2\).
The interval contains a segment of length \(\sigma\)
within distance \(\sigma\) of \(x\). Its conditional
probability is at least \(\Phi(11/5)-\Phi(6/5)\).
Each case gives the claimed constant.

The negative diagonal cost in (CT2) is at most
\((3/2)e\,p(s)^2\). For \(u\ge0\), use the exact
derivative in (R12) to bound its absolute value by
\(4\phi(0)(1-r)(\phi(0)-\phi(u))/\sigma\).
One has
\(\phi(0)-\phi(u)\le4\phi(0)(\Phi(u)-1/2)^2\).
Indeed the derivative of
\(e^{-u^2/2}-4\Phi(u)(1-\Phi(u))\) has the sign of
\(4\phi(0)(2\Phi(u)-1)-u\). The derivative of the
latter expression decreases from \(4/\pi-1\) to \(-1\).
Thus the first function increases and then decreases
to zero. Reflection covers negative \(u\).
The bound \(4/(\pi a)\le3/2\) gives the claimed
diagonal cost, where \(a=\sigma/e\).

In (CT3) the sign expectation on \(s\ge R\)
is at least \(eR/5\). On pairs with profile
difference at most \(e\), Cauchy--Schwarz bounds the
right side by \(\sqrt{e\mathcal B V}\). The other
pairs cost at most \(\mathcal B/2\).
Consequently
\(\mathcal B\ge eV\min(R^2/100,R/5)\).
For \(R\ge500\), the binary graph deficit is therefore
at least \(\mathcal B/50+eV/2\). This last inequality
retains a portion of the profile energy after paying the
negative diagonal term.

**Merges and reserve.** On each tube let \(L_H\) be its
halfspace-reference regret, \(V_j,\mathcal B_j,W_j\)
the squared profile, profile energy, and
\(q_R\)-weighted sorting slack for merge \(j=0,1\),
and \(M=\int q_R(s)m(s)d\gamma_1(s)\) its weighted
third-label mass. The two merges averaged as in (CT5)--(CT6)
give a deficit at least
\[
 (\mathcal B_0+\mathcal B_1)/100
 +e(V_0+V_1)/4+ W_0+W_1+M .
\]
The compression estimate in (CT10), using the explicit
binary diagonal bound, gives a deficit at least
\(2(1-\lambda_1(R))L_H-(3/4)e(V_0+V_1)\).
Here \(1-\lambda_1(R)\ge e^2R^2/32\) by the displayed
formula in (CT10) and \(eR\le1/3\). Take weight \(1/8\)
on compression and \(7/8\) on the merge bound.
The resulting coefficients on the profile energy,
\(e(V_0+V_1)\), \(W_0+W_1+M\), and \(e^2R^2L_H\)
are respectively at least \(7/800,1/8,7/8,1/128\).

**Changes of reference and mixed interactions.** In
(CT7), \(q_0(s)/q_R(s)\le \exp(-R^2/(4\sigma^2))\)
for \(r\ge7/8\). Let \(\overline L_s\) be the
average of the two merged regrets in the fiber.
The absolute linear error in twice the regret is at
most \(4\exp(-R^2/(4\sigma^2))\sum_i J_i\), with
\(J_i=\int q_R(s)(\overline L_s+m(s))d\gamma_1(s)\).
The unweighted simplex regret \(L_O\) is at most
twice the sum of the halfspace-reference regrets,
since incident transfers have the relative error
\(q_0\) and a spectator transfer has halfspace
regret at least \(1/2\).

In (CT8) the slice constant can be taken to be \(120\).
For the part of an incident transfer with \(|t|\le\sigma\),
use \(\phi(t)\ge1/3\),
\(|B_r(t)|\ge\min(|t|/\sigma,1)/3\), and
\(\int |t|dt\ge l^2/4\) on any set of length \(l\).
The squared conjugated defect integral on that part
is at most \(36\sigma\overline L_s\).
On the far incident and spectator parts use
Cauchy--Schwarz on the interval of length \(2\eta s\),
with \(\eta=1/16\). Their squared bounds are at
most \(s\overline L_s\) and \(sm(s)/4\).
The sum of the three contributions gives (CT8)
with the stated constant. The kernel separation
exponent \(a\) in (CT9) can be taken to be \(1/3\)
since \(r(1-\sqrt2/16)^2/2>1/3\).
Also
\[
 q_R(s)\ge \frac{\exp(-s^2/(2\sigma^2))}{12(1+s/\sigma)}.
\]
Integrating the standard Gaussian over the interval
from \(x=s/\sigma\) to \(x+1/(1+x)\) proves this.
The auxiliary integral in (CT9) is then bounded by
\(420\sigma^2 \exp(-R^2/(12\sigma^2))\), since
\(\int_0^\infty(1+t)^2e^{-t^2/12}\,dt<35\).
Summing the off-diagonal pairs of rays costs at most
twice the sum of the squared one-ray bounds.
The mixed interaction and reference errors together
are at most \(18000 \exp(-R^2/(12\sigma^2))\sum_i J_i\).

The sorted regret satisfies \(L_s^*\le5p(s)^2/\sigma\)
by integration over the threshold strip for
\(|g(s)|\le1\) and by \(|p|\ge1/5\) otherwise.
Thus \(J_i\le (W_0+W_1)/2+M+5(V_0+V_1)/(2\sigma)\).
For the parameters of (QJ5),
\(18000\exp(-R^2/(12\sigma^2))\le e\sigma/100\),
for example using \(\exp(-x)\le2/x^2\).
Absorb these errors in the squared-profile and
weighted slack terms. The regret reserve is at least
\(e^2R^2 L_O/256\), and every other coefficient
also exceeds \(1/256\). This proves (QJ5).

At \(R=500\) the coefficient \(15/R^2\) of the
quadratic annular cutoff is \(0.00006\). Thus the
leading annular penalty is smaller than the explicit
exterior and core coercivity constants. The
bounded-chart relative errors and the model
approximation still need a quantitative budget for
actual maximizing partitions. The conditional cutoff
in (QJ3) instead applies to a whole defect supported
on a fixed noise-scale ball. Its dominant small
factor is the Gaussian weight \(\exp(-6R^2)\) in
the pinned fiber comparison.

[The directed scalar checker](check_three_cell_quantitative_junction.py)
verifies the numerical margins and the stated choices of constants.
Replay it with `.venv/bin/python research/plurality-stability/check_three_cell_quantitative_junction.py`.
