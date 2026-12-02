# Finite tests for the near-one three-cell chart

This gives a constructive proof route from the local Euclidean
classifications to a computable threshold for the bounded chart in
(R14). No finite search is executed here. The cost of the searches
below is not bounded. Write \(G\) for the standard planar Gaussian
density and \(\mathcal M\) for the one-label partitions, translated
binary halfplanes, and translated regular tripods with arbitrary
labels and orientations. On any fixed ball their restrictions are
compact and have computable finite \(L^1\) nets. In fact a tripod
whose apex lies outside twice the ball radius restricts to a
halfplane or a constant, since two rays at angle \(120^\circ\)
cannot both meet the ball. A rotation or translation changes the
labels only in strips about the finitely many rays or lines, so
a finite parameter net gives an explicit volume error. For
fractional profiles the distance used here is the sum of the
indicator-coordinate \(L^1\) differences.

## The microscopic test

Fix a comparison ball \(B_R\) and a positive tolerance \(\epsilon\).
There are computable \(K,\eta>0\) such that any simplex-valued
profile whose unit-Gaussian relative cut cannot be improved by
more than \(\eta\) by any replacement supported in \(B_K\)
comes within \(\epsilon\) of \(\mathcal M\) on \(B_R\).

At stage \(n\), on \([-2n,2n]^2\) take a square grid of rational
side at most \(h_n\), aligned with \([-n,n]^2\). Enumerate all
rational arrays of simplex-valued cell averages, on a rational
quantization mesh \(q_n\). Test all replacements by such arrays
on the inner square, permitting the known additive tolerance.
For pairs with both endpoints in the outer square, approximate
the kernel by its value at the centers of the grid cells.
The cut difference before this replacement changes by at most
\(C n^4 h_n\), using the uniform gradient bound of \(G\).
With the constant kernel the cell averages give the product
integral exactly. Changing each cell average by at most
\(C q_n\) costs at most \(C n^4 q_n\). Pairs with one endpoint
in the replacement and one outside the outer box have total
Gaussian kernel mass at most \(C n^2 e^{-n^2/2}\).
Thus the finite test retains any true admissible profile's
quantized array after adding these explicit errors. Choose
\(h_n,q_n\) with \(n^4(h_n+q_n)\to0\), actual almost-minimality
error at most \(2^{-n}\), and numerical errors tending to zero.

Retain only arrays whose distance to \(\mathcal M\) on \(B_R\)
is at least \(\epsilon\) minus an error tending to zero.
The test uses the finite model net. For an ordinary model \(M\),
the distance of a fractional profile \(u\) is
\(2\int_{B_R}(1-u_{M(x)}(x))\,dx\). Passing to grid averages
changes this quantity only in cells that meet the model boundary
or the boundary of the ball. Their area is \(O_R(h_n)\), uniformly
in the parameters of the model. Quantization and the model net
provide the remaining explicit slack.

If arrays survive at arbitrarily late stages, extend by a constant
and pass to a weak-star subsequence on every bounded set.
For any fixed compact replacement by a simplex-valued profile,
approximate that replacement by grid averages and quantization.
The change region may be taken to be a fixed square strictly
inside the tested square, with its grid boundary error tending
to zero. Outside the fixed square use the candidate array.
Weak-star limits pass in the relative energy because on bounded
pairs the Gaussian kernel is the uniform limit of finite sums of
products of one-variable functions. The discarded interaction
tails tend to zero uniformly once the replacement support is fixed.
Thus the limit \(u\) minimizes the Gaussian relative cut against
all compact fractional replacements.

If \(u\) is nonordinary, there is a bounded set of positive measure
where two components are bounded below by the same positive number.
Choose a nonzero bounded, compactly supported transfer \(v\) between
them of small enough size that both \(u+v\) and \(u-v\) are feasible.
The sum of their cut changes is
\(-2\sum_i\langle v_i,G*v_i\rangle<0\), by the strictly
positive Gaussian Fourier multiplier. This contradicts
minimality. A weak-star convergent simplex-valued sequence with
ordinary limit converges strongly in label \(L^1\) on every
bounded set. The one-phase case is constant, the two-phase case
is the planar Gaussian halfplane classification used in (P6), and
the three-phase case is the [Euclidean Gaussian classification](EUCLIDEAN_THREE_CELL_JUNCTION.md#strict-comparison-by-fiber-rearrangement).
This contradicts the limiting model distance. Hence the finite
enumeration terminates and returns \(K,\eta\).

## The mesoscopic test

The [direct mesoscopic fit](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md)
now gives explicit comparison radii, area tolerances and kernel lengths
for the model identification below. It extracts a low-jump boundary
trace and then uses Gaussian-cut coercivity. Its explicit transfer
(MF8) applies at bounded centers of an actual maximizer after coarse
localization. The finite tests below also retain smoothed-score quantities
and other geometry needed later in the chart.

For an ordinary partition \(f\) and \(0<\delta\le1\), let
\[
 J_\delta(f;B_R)=\delta^{-1}\iint_{\{x\in B_R\ {\rm or}\ y\in B_R\}}
     G_\delta(y-x)1_{\{f(x)\ne f(y)\}}\,dx\,dy,\qquad
 G_\delta(h)=\delta^{-2}G(h/\delta).
\]
Say a profile is \(\eta\)-minimal on \(B_K\) if its cut minus the cut of any replacement supported in \(B_K\),
with normalization \(\delta^{-1}\), is at most \(\eta\). For any fixed ball \(B_R\)
and tolerance \(\epsilon>0\), there are computable
\(K,\eta_0,\delta_0>0\) such that every \(\eta\)-minimal
profile at \(0\le\eta\le\eta_0,0<\delta\le\delta_0\) lies
within \(\epsilon\) of \(\mathcal M\) on \(B_R\). The conclusion
holds uniformly down to arbitrarily small \(\delta\). It does not
use quadrature at a fraction of the potentially unknown \(\delta\).

**Uniform coarse approximation.** Filling \(B_b\subset B_K\) by a
single label leaves only crossing pairs. At each displacement \(h\),
the total crossing area is at most \(2\pi b |h|\) by translation
of the disk indicator. Thus
\[
               J_\delta(f;B_b)\le2\pi b\,\mathbb E|Z|+\eta.
\]
Use any fixed computable Lipschitz probability bump supported
in the unit ball, for instance a suitably rescaled product of
triangular densities, and write its dilate as \(\zeta_t\).
The unit-window translation estimate from (P2) on \(B_b\)
and the fill bound give
\(\|f-\zeta_\delta*f\|_{L^1(B_b)}\le C_b\delta\) and
\(\|\nabla(\zeta_\delta*f)\|_{L^1(B_b)}\le C_b\).
Here and below local \(L^1\) norms sum the three indicator
coordinates. To check the second estimate, subtract \(f(x)\)
in the derivative integral using the zero integral of each
bump derivative. The Euclidean Gaussian density is bounded
below on the unit displacement ball, giving both inequalities
with explicit constants depending on the fill bound, the
bump, and \(b\). As a consequence
\(\|f-\zeta_t*f\|_{L^1(B_b)}\le C'_b t\) whenever
\(0<\delta\le t\le1\), using the above estimate twice and
the ordinary smooth translation bound on \(B_{b+1}\).
Also, on any fixed finite box the cell averages at mesh \(h\)
change \(f\) in \(L^1\) by at most \(C_b(\delta+h)\):
compare with \(\zeta_\delta*f\) and apply the cell Poincaré
inequality to the latter. Assigning the majority label instead
of the fractional cell average never increases the error for an
ordinary \(f\). If its averaging probabilities in one cell
are \(p_i\), the majority error per unit cell area is
\(2(1-\max_i p_i)\le2(1-\sum_i p_i^2)\), the averaging
error. Thus ordinary grids give strong approximations uniformly
for \(\delta\) below the stage mesh.

**Frozen lower tests.** Fix finitely many smooth computable
functions \(\psi_i(x,z)\) of bounded support, with
\(|\psi_i|\le1\), whose spatial supports are compactly inside \(B_a\).
For small \(\delta\) both endpoints of any tested difference
lie inside the ball. In midpoint coordinates
\[
 \Lambda_\psi(f):=-\tfrac12\sum_i\iint
 f_i(x)\,z\cdot\nabla_x\psi_i(x,z)G(z)\,dx\,dz
 \le J_\delta(f;B_a)+C_\psi\delta^2.
\]
Indeed the signed quotient paired against \(\psi_i\) is bounded
above by the absolute difference quotient. Shifting that signed
quotient onto the test and Taylor expanding bounds its difference
from \(\Lambda_\psi\) by the displayed error, using the third
spatial derivative bound and finite \(z\) support.
These tests are fixed at each stage. The fill bound also gives
a separate finite ceiling for each \(\Lambda_\psi\).
An effective dense family is obtained by rational polynomials
times computable smooth cutoffs on rational boxes, with strict
sup-norm bound, checked by uniform polynomial and cutoff
estimates. Such tests approximate smooth compact functions in
\(C^1\) on compact sets by first allowing strict slack in their
sup-norm bound. The support boxes can exhaust each domain
\(B_a\times\mathbb R^2\).

**Frozen upper tests.** Let \(a<b,\ u>0\) be rational and let
\(V\) be a fixed rational polygonal partition. Glue its labels
inside \(B_t\) to \(f\) outside, \(t\in(a,b)\).
The possible increased cut over \(V\) comes only from crossing
pairs with their exterior endpoint relabelled. For a fixed
pair \((x,y)\), the set of allowable \(t\) has length at most
\(|x-y|\). Restricting the exterior endpoint to
\(B_{b+u}\setminus B_a\) therefore bounds the normalized
averaged error by
\[
 \frac{2\mathbb E|Z|}{b-a}\,
 |\,\{f\ne V\}\cap(B_{b+u}\setminus B_a)\,|.
\]
For \(y\) outside \(B_{b+u}\), the other endpoint is in \(B_b\)
and separation is at least \(u\). This part is at most
\(2\pi b^2 \delta^{-1}e^{-u^2/(2\delta^2)}\).
Choose a radius attaining no more than the averaged error.
The contribution of \(V\) on \(B_t\) is bounded by that on
\(B_b\). For short displacements \(|h|\le u/2\), the union of
the two possible midpoint balls and their intervening segments
lies inside \(B_{b+u}\). Integration of the directional
distributional derivatives of its indicators bounds the short
cut by \(\sqrt{2/\pi}\mathcal P(V;B_{b+u})\), after integrating
Gaussian directions. The remaining displacement tail is at
most \(2\pi b^2\delta^{-1}e^{-u^2/(8\delta^2)}\).
By monotonicity in the observation ball and almost minimality,
\[
 \begin{split}
 J_\delta(f;B_a)\le{}&
 \sqrt{2/\pi}\,\mathcal P(V;B_{b+u})
 +\frac{2\mathbb E|Z|}{b-a}
       |\,\{f\ne V\}\cap(B_{b+u}\setminus B_a)\,|\\
 &+4\pi b^2\delta^{-1}e^{-u^2/(8\delta^2)}+\eta .
 \end{split}
\]
All terms except the stated Gaussian term and \(\eta\) are
frozen at a stage. Enclose the Gaussian term uniformly for
\(\delta\) below the stage's chosen cutoff.

**Implementing and terminating the test.** At stage \(n\)
enumerate an ordinary grid on a sufficiently large box.
Include the first \(n\) fixed tests of each kind with a
slack tending to zero. For lower/upper comparisons use
the frozen lower functional in place of \(J_\delta\) and
include its separate fill ceiling. Include also a growing
family of the frozen bump inequalities at rational scales
\(t_j\downarrow0\) on every fixed rational ball. Choose the grid
mesh and upper bounds on \(\delta,\eta\) after the first \(n\)
tests so that the approximation and test errors are below
the slack. The ordinary grid approximation above gives
necessity for every actual profile with sufficiently small
\(\delta,\eta\). All frozen integrals are computable by their
explicit formulas and bounded supports. Require in addition
model distance at least \(\epsilon\) minus the finite net and
approximation slack.

If candidates survive indefinitely, the frozen smoothing
inequalities give strong \(L^1_{\rm loc}\) precompactness.
At each fixed \(t_j>0\) the smoothings are uniformly bounded
and Lipschitz on each ball, and their approximation errors
tend to zero uniformly along surviving stages as \(j\to\infty\).
A diagonal subsequence converges to an ordinary \(f\). All
frozen tests hold without slack for this limit. First it is
locally BV, by the ceilings on the lower tests: take a test
of the form \(\psi_i(x,z)=\varphi(x)\chi(z)\), where the bounded
compact \(\chi\) has first Gaussian moment in a given axis
direction, to bound each distributional coordinate derivative.
Then the supremum of the \(\Lambda_\psi(f)\) on \(B_a\) is
exactly \(\sqrt{2/\pi}\mathcal P(f;B_a)\) by the polar
decomposition of the directional distributional derivatives
and approximation of their signs. The pointwise dual bound
uses \(|\psi_i|\le1\) for each \(i\) separately.

For any locally BV \(V\) agreeing with \(f\) outside a ball
\(B_{r_0}\), take \(r_0<a<b\) and \(u>0\), and approximate
\(V\) in \(B_{b+2u}\) by rational polygonal partitions in
label \(L^1\) and total isotropic perimeter. This is the
polyhedral density theorem of [Braides, Conti and Garroni,
Theorem 2.1 and Corollary 2.4](https://arxiv.org/pdf/2105.14530).
A polygonal approximation may be extended outside the
comparison domain without changing the new labels on \(B_{b+u}\).
There are finitely many segments on a smaller compact region,
so arbitrarily small generic rational vertex perturbations
preserve the approximation. The mismatch term on the annulus
tends to zero, and the perimeter in \(B_{b+u}\) is bounded
from above by the approximating perimeter in \(B_{b+2u}\).
Let \(b+2u\downarrow a\) to obtain the comparison of
\(\mathcal P(f;B_a)\) with \(\mathcal P(V;\overline{B_a})\)
at rational \(a>r_0\). Increasing such rational \(a\) to any
larger radius gives the comparison on the larger open ball
by continuity from below. This avoids any assumption that
a rational sphere has zero perimeter mass. The frozen
comparisons thus give ordinary free-volume local perimeter
minimality.

For such a minimizer every nonempty phase has infinite area
without a further hypothesis. Write \(v(R)=|A_i\cap B_R|\).
Recolor label \(i\) into any fixed other label \(j\) in \(B_R\).
This deletes their interface inside the ball and adds at most
\(v'(R)\) across the circle for almost every \(R\).
Hence \(P_{ij}(B_R)\le v'(R)\), and ordinary planar perimeter
satisfies \(P(A_i\cap B_R)\le3v'(R)\). Planar isoperimetry
gives \(v'\ge c\sqrt v\) once \(v>0\), so \(v(R)\) diverges.
The [Novaga–Paolini–Tortorelli classification, Theorems
4.2 and 4.5](https://arxiv.org/pdf/2312.13709) applies to the
nonempty phases of this full-plane minimizer, since its comparisons
include all compact volume-preserving ones. The one-, two-, and
three-infinite-phase cases give precisely \(\mathcal M\).
This contradicts the positive limiting model distance, proving
termination. The finite procedure is a computable modulus,
not a power bound or a numerical demonstration of runtime.

## Transfer to actual Gaussian maximizers

Take aligned planar balanced Gaussian maximizers with coarse
label error small enough to keep two independent volume repair
columns for every fixed compact window in \(B_M\).
For a uniform construction the bumps can be picked from
finitely many fixed disjoint patches on two open reference
rays, chosen so some pair of patches stays a fixed positive
distance from the window. Their independence and quantitative
inverse bounds follow from the bulk mass derivatives and the
coarse \(L^1\) control. This is the volume repair in (P6).

Let \(x_*\in B_M\), and scale positions as \(x_*+\ell u\), with
\(e\le\ell\) and \(\delta=e/\ell\). The rescaled joint cut
after division by \(e\ell\) has weight \(\delta^{-1}G_\delta(v-u)\)
times
\[
              w_\ell((u+v)/2)
                =\phi_a(x_*+\ell(u+v)/2).
\]
For a replacement in \(B_K\) the physical volume error is
\(O_K(\ell^2)\). Take \(\ell\) sufficiently small for the
window and the remote bumps to be separated. Smooth repair of
the mass error costs \(O_{K,M}(e\ell^2)\) in physical cut.
Indeed the two parameters of size \(O_K(\ell^2)\) are controlled
by the inverse volume matrix and uniform second mass
derivatives of the compact flows. The pullback derivative
bound by a widened kernel gives absolute first derivatives
\(O_M(N_{2e}(A))=O_M(e)\) on these flows. The mixed effect
with the original change is at most \(C_{K,M}\ell^2e^{-c/e^2}\)
by physical separation. Thus the original profile is
\(O_{K,M}(\ell)\)-minimal for the weighted local cut.

For completeness flatten the midpoint weight with the same
uniform rate. A fill comparison bounds the weighted baseline
local energy by a constant depending on \(K,M\).
On pairs with \(|u-v|\le1\) in the rescaled coordinates and
one endpoint in \(B_K\), the midpoint factor is bounded
below. The normalized tail from \(|u-v|>1\) is
\(O_K(\delta^{-1}e^{-1/(2\delta^2)})=O_K(1)\).
Therefore the unweighted baseline energy is bounded.
If an unweighted replacement energy exceeds this bound
there is nothing to prove for its comparison. Otherwise,
on pairs meeting \(B_K\),
\[
 |w_\ell((u+v)/2)-w_\ell(0)|
                      \le C_M\ell(K+|v-u|).
\]
The term with \(K\) is bounded by the bounded baseline and
replacement energies. The remaining weighted pair integral
after division by \(\delta\) is at most
\(2|B_K|\mathbb E|Z|\), since \(v-u=\delta Z\) and
one endpoint belongs to \(B_K\). Divide by the uniformly
positive \(w_\ell(0)\). This yields unweighted
\(O_{K,M}(\ell)\)-minimality. When \(\ell=e\), the
microscopic statement applies by the same argument with
\(\delta=1\). Fractional replacements in that statement
follow by fine ordinary approximations by cell proportions,
since at fixed kernel and bounded change region the relative
energy is weakly continuous after a Gaussian tail cutoff.
The footprint and repair bounds remain the same for those
ordinary approximants.

Thus the microscopic test applies at all bounded centers
for sufficiently small effective \(e\). If its mesoscopic
counterpart returns \((K,\delta_0,\eta_0)\), it simultaneously
applies at all bounded centers and all scales satisfying
\(e/\delta_0\le\ell\le\ell_0\), for \(\ell_0\) a
computably small positive constant. Its conclusion is
relative label area error at most a prescribed constant
times \(\ell^2\) on the desired fixed multiple of this scale.

### An explicit noise-length replacement bound

Here is a bound at a fixed microscopic radius. Let \(x_*\in
B_M\) and make an ordinary replacement on \(B_R\) in
noise coordinates. Select the two remote correcting flow
directions above with support at physical distance at least
\(b>0\) from the changed ball. Write \(C_{\rm rep}\) for an
upper bound in \(|t|\le C_{\rm rep}R^2e^2\) on the norm of
the correcting parameters. It can be fixed from a lower
singular-value bound for the \(2\times2\) volume matrix
and an upper bound for its second derivatives on a small
parameter box. The two volume changes are each bounded
by the Gaussian mass \(R^2e^2/2\) of the physical ball.
Write \(C_{\rm flow}\) for a bound in
\(\lvert\partial_t N_r\rvert\le C_{\rm flow}N_{1-2e^2}(A)\)
on that parameter box in a unit direction. It is obtained
by the widened-kernel ratio in (P4)--(P6), using the
\(C^2\) flow bounds and the radii of the fixed supports.
All these bounds use fixed bump shapes and strict
volume-column invertibility near the simplex. The
rotation-chain estimate gives \(N_{1-2e^2}(A)\le3e\).

If \(d_u\) denotes the vector change from the original
microscopic indicators \(u\), then for small \(e\)
\[
 \mathcal G(u,d_u)\le 2\pi e^{M^2} R^2\left[
    \left(3C_{\rm flow}C_{\rm rep}
                +2\pi(R+1)\right)e
    +2\exp\left(-\frac{b^2}{8e^2}\right)\right].               \tag{MR1}
\]
To see this, compare the gain in noise coordinates with
the actual gain after division by \(e^2\). On pairs with
at least one endpoint in \(B_R\), the absolute change
in agreement is at most one. Replacing the midpoint
density by \(\phi_a(x_*)\) costs at most
\(2\pi R^2(R+1)e\), since
\(\|\nabla\phi_a\|_\infty\le1\) for the applicable
\(a^2=1-e^2/4\) and \(\mathbb E|Z|/2<1\).
This integral includes the whole Gaussian displacement
tail. The signed bilinear interaction of the two label
changes before division by \(e^2\) has absolute value at
most \(4\Pr(X\text{ in the changed ball},\,Y\text{ in the
remote support})\), since the difference vectors have
norm at most \(\sqrt2\). The conditional Gaussian tail
bounds this by \(2R^2 e^2\exp(-b^2/(8e^2))\) once
\((1-r)|X|\le b/2\) on the changed ball. The repaired
competitor is balanced, so internal gain is bounded by
these errors and the absolute remote-flow cost
\(3C_{\rm flow} C_{\rm rep}R^2e^3\). Use
\(\phi_a(x_*)\ge (2\pi)^{-1}e^{-M^2}\) and divide.
For a fractional replacement, approximate its proportions
by ordinary labels cell by cell inside the same ball.
On bounded pair sets the continuous Gaussian kernel is
uniformly approximable by finite sums of products, and
the normalized interaction with the complement of a
growing ball is uniformly bounded by its Gaussian tail.
The weak approximation therefore preserves the gain
limit and the uniform bound. This proves (MR1) for
fractional replacements as well.

The quantitative purification tests (EL13)--(EL14)
can be imposed in a finite noise-scale test with the
same gain tolerance, enlarged by the cell-average errors.
[Purification bounds](THREE_CELL_NEAR_ONE_EFFECTIVE_LOCALIZATION.md#purification-on-a-finite-noise-scale-window)

## Effective preparation for the stress estimates

The effective \(O(e)\) score-price and phase-density estimates
from (EL6) and (P6) apply with fixed coarse closeness. Fix
a physical ball slightly larger than the one required for
(R14), and a prescribed small tangent tolerance \(b_0>0\).
All constants below can depend on that fixed ball. Choose
a positive depth fraction \(c_d\) small compared with the
opening angles and the relative cut lengths selected below.
Choose a model distance tolerance so small that the following
geometric errors are all below a chosen small fraction of
\(c_d\).

* A model approximation within \(\xi s^2\) in label area on
  \(B_{16s}(z)\), with physical scales translated to noise
  units, implies winner-set distance \(C\sqrt{\xi}s\) on
  \(B_{8s}(z)\), up to a fixed multiple of one noise length.
  Indeed any actual winner further from its model cell
  gives a pure defect ball by (P6), while a constant, halfplane
  or sector has uniformly positive area fraction in each ball
  at its own points. The latter fact rules out a model point
  lying too far from the actual cell. The upper scale is taken
  smaller than the fixed \(r_0\) in (P6), and the starting
  noise radius is large enough that the radii of the defect
  balls exceed \(R_0e\) in physical units.
* At a triple center the three density conditions force any
  sufficiently accurate model to be a tripod with apex within
  \(C\sqrt{\xi}s\) of the center. Indeed each model label
  meets a small ball about the center. For three regular
  sectors the maximum distance to their respective closures
  is bounded below by an absolute multiple of distance to
  the apex, by planar scaling and compactness of directions.
  A constant or binary model would have a missing label. In
  a ball that has only two actual winners and whose center
  is their tie, the same reasoning forces a near halfplane
  through the center, after restricting to a smaller
  comparison ball. If a third model phase met the smaller
  ball it would have a uniformly positive area there.
* At consecutive centered scales with radii of ratio at most
  two, the oriented model halfplane normals, or the three
  labeled tripod normals, differ by \(O(\sqrt{\xi})\), with a
  fixed geometric constant. To check this for halfplanes,
  in the overlapping inner annulus take a cross section on
  the bisector of the mismatch wedge. If the angle is at
  least \(C\sqrt{\xi}\), that cross section contains points at
  depths larger than the allowed errors but with different
  labels. Small offsets of the two axes are absorbed by the
  same choice of \(C\). For tripods use the same test next to
  the corresponding positive ray, with the opening angles
  \(120^\circ\) ensuring the two other possible boundaries
  cannot enter that small angular neighborhood. If the angle
  is bounded away from zero, the same contradiction follows
  by testing an interior sector between discrepant rays.
  Equivalently, the finite family of three rays has an
  explicit overlap separation on the unit annulus outside
  any prescribed angular tolerance. These properties use the
  labels and recover the oriented normals, not just lines.

Fix a large finite starting noise radius \(H\), so that the
Gaussian depth tails in (WS3)--(WS5) and the above starting
phase-density radii meet the desired tolerances. Apply the
mesoscopic test with comparison ball \(B_{16}\) and the
chosen small model error \(\xi\). Shrink its \(\delta_0\)
so that \(R_{\rm m}=\delta_0^{-1}\) is much larger than \(H\)
and \(R_0\). Fix a finite connecting radius
\(R_{\rm c}\gg R_{\rm m}/c_d\) to absorb the smaller binary
comparison balls near a centered tripod cut. Apply the
microscopic test on a ball much larger than \(R_{\rm c}\),
with sufficiently small absolute label error. This gives
the same physical-scale template conclusions for
\(H\le s\le R_{\rm c}\) in noise units, since labels are
close to the fixed microscopic model on the whole
larger noise ball. In particular there is overlap with
the mesoscopic range \(s\ge R_{\rm m}\).

The microscopic comparison gives local \(C^1\) score
closeness to the model on the desired fixed inner noise
windows. The exact conditional mean there is
\(\rho w-e x_*/2\) and its Gaussian standard deviation is
\(a=\sqrt{(1+\rho)/2}\). On each fixed ball the kernel and
its fixed scaled derivatives depend Lipschitz-continuously
on these parameters. The derivatives add only Gaussian
polynomials. A finite source cutoff and the small absolute
label-error tolerance give the required quantitative score
closeness. Taking the microscopic comparison ball larger
than the inner one affords whatever Gaussian tail tolerance
is needed. Hence an actual triple has a microscopic model
tripod, with its vertex within a small error of the actual
center. The absence of any phase in the other two types
would contradict the three adjusted-scores tie and small
prices. For a tripod model the reference margin gives
\(\max_i U_i-\min_i U_i\ge c\min(1,|w-p|)\), and its
two-score Jacobian at the apex has a strictly positive
smallest singular value. This follows from reference
reflection margins and the explicit noncollinear
centroids. Thus the triple is unique on any fixed smaller
micro observation ball where the scores and first
derivatives are sufficiently close. At any pair tie whose
third label is absent on a large fixed noise window,
the reference model is binary on the smaller window.
The two present labels tie at a point close to its
halfplane, by the explicit monotone halfplane score.
The true pair normal is close to its normal there, by
derivative control. These statements also hold for
microscopic pair ties near a triple model, with the
corresponding outward ray. At ties away from the apex
the reference normal derivative is bounded below.
At ties in a small apex ball this follows directly from
the pair derivative of the simplex score at the apex.

Choose the top physical scale \(\ell_0\) small enough for
the mesoscopic comparison, the phase density upper radius,
and the stress error estimates below. Choose the fixed
coarse distance threshold in (EL5) so small that the
winner-set distance on the physical ball is far smaller
than \(\ell_0\) times any of the prescribed angle tolerances.
This is computable by the effective estimate
\(O_M(\sqrt d+e)\) after (EL6). The coarse test returns a
threshold for that fixed \(d\). At the final step take \(e\)
sufficiently small for all those comparisons and
\(\ell_0/e\gg R_{\rm c}\). No required fixed tolerance is
chosen after using that final small-\(e\) assertion.

The fixed-circle winding argument before (P8) now produces
a triple \(p\) within a prescribed small fraction of
\(\ell_0\) about the origin. Every triple in the physical
ball lies there by the winner-set distance and the
three-sector geometry. If two triples are at distance at
most \(R_{\rm c}e\), microscopic score comparison on the
chosen larger ball centered at one excludes the other.
If their separation \(\ell\) is larger, it lies in
\([e R_{\rm m},\ell_0]\). At that mesoscopic scale a model
tripod centered close to the first must also have its
apex close to the second, by the density of all three
actual phases. They are at unit rescaled distance,
a contradiction. This makes the bounded junction
uniqueness effective.

## Dyadic flux comparison

Use the mollified stress tensor in (WS1)--(WS5).
Let the orientation of a transverse cut point from label \(j\)
to label \(i\). For any two cuts of scale comparable to \(s\)
whose corresponding endpoints can be joined in the same
respective phases at depths at least \(c_ds\), the flux
difference is at most
\[
  C\big(es+e|\beta|s^2+|\beta|s+s e^{-c s^2}\big).
\]
The bound is the divergence integral (WS2) plus the
two deep-joining-segment integrals (WS3). Here \(s\)
is in noise units. If necessary triangulate the oriented
geometric polygon. All terms are bounded in a ball of
radius \(Cs\). The coefficients are uniform on the bounded
physical region. Along a chain of radii increasing by
factors between \(1\) and \(2\), use dyadic radii apart
from its final endpoint, so summation from \(H\) to \(s\)
gives an error at most
\[
                   C(\ell_0+\ell_0^2+e^{-c' H^2}),
\]
by \(|\beta|\le B e\) and \(es\le\ell_0\).
The estimate also applies to a finite number of last joins
of comparable radii with the ratio bounded by a fixed
geometric constant. Making \(\ell_0\) smaller and \(H\)
larger gives any prescribed flux tolerance.

At a microscopic model halfplane the starting cut, of
fixed large half-length proportional to \(H\), has flux
\(\phi_1(x_*)\sqrt{2/\pi}\,J^\top n\) up to the
microscopic error and a Gaussian tail. Here \(n\)
is the model normal into label \(i\), and \(\phi_1\) is
the planar standard Gaussian density as in (WS5).
This follows from (WS5) and the model's offsets
relative to the tie, which are small in noise units.
To quantify the stress error on fixed noise balls,
truncate the \(z\) integral in (WS1). On its bounded part,
the local \(L^1\) difference of the profiles controls
the integrated difference at both endpoints, by
translation of the integration variable. The tails
are bounded by explicit Gaussian polynomial moments.
The change in the bounded-region midpoint density is
\(O_H(e)\), and the pressure contribution is \(O_H(e)\).
Convolution by the fixed stress bump converts the
local \(L^1\) estimate to a uniform one on the cut.
This is the effective version of the argument before
(WS5). It also applies on a canonical cut at radius \(H\)
on the microscopic tripod, because that model agrees
with the incident binary halfplane throughout the
\(cH\)-neighborhood of the cut and all remaining
interaction is a Gaussian tail. The flux constant
is uniformly bounded below in magnitude on the
physical region, since \(\phi_1\) is positive there.
Thus small relative flux error controls the oriented
normal error. Comparing centers a physical distance
\(O(\ell_0)\) apart changes this density factor by
\(O_M(\ell_0)\).

### Ties near the central junction

For each scale \(s\in[H,\ell_0/e]\) use the
\(p\)-centered tripod approximation, with its apex
near the center. For the pair \(i,j\) define the
canonical cut centered a distance \(s\) along the
corresponding outward ray, offset by the model apex,
with endpoints at \(\pm \eta s\) in the model normal
direction, for a small fixed \(\eta>0\). Its endpoints
have phase depth at least a constant times \(s\).
Consecutive dyadic cuts can be joined by straight
segments on the appropriate phase sides. Indeed the
tripod orientations at neighboring scales are close.
Viewed in the smaller model, both corresponding
endpoints are in the same convex sector at depth
at least \(c_ds\) from its boundary. Distance to the
sector's complement is the minimum of its two
linear half-space margins, hence it preserves this
lower bound on the segment. The actual winner-set
error is less than a fixed fraction of this depth.
Apply the flux estimate to the chain starting at
the microscopic tripod. Its canonical flux at any
eligible scale is close to that of the oriented
microscopic tripod pair.

Now take an actual pair tie \(x\) with
\(R_{\rm c}e<|x-p|\le\ell_0/4\), and put
\(s=|x-p|/e\). Relative winner-set closeness to the
\(p\)-centered tripod at scale \(s\) places \(x\)
within a small fraction of \(s\) of the outward
ray of this pair. The third label is omitted
in \(B_{c s}(x)\) in noise units for a uniform
small \(c>0\), by distinct positive rays and the
known position relative to the pair. Enlarge
\(R_{\rm c}\) when selecting the microscopic
comparison window so that \(cs\) exceeds the
initial binary cut window even at its minimum.

Compare local binary models centered at \(x\) on
scales \(H\le t\le c's\), choosing \(c'<c/32\).
The third phase is absent in their smaller
comparison balls. The model halfplanes have offsets
at most a small fraction of \(t\), and oriented
normals close on overlaps. Start with the small
microscopic halfplane cut at \(x\), then take
transverse cuts within these models on dyadic
scales. The joining segments lie at depth at least
\(c_d t\) by convexity of the model halfplanes and
the winner-set estimates. At the final scale
\(t\asymp c's\), its oriented model halfplane must
be close to the binary restriction of the
\(p\)-centered model, since they agree with the
actual labels on their common comparison ball
and are single separating lines there. The small
constants in the template approximation were
chosen relative to this fixed \(c'\).
The final cut endpoints and those of the canonical
\(p\)-cut at radius \(s\) lie at fixed positive
depths, as fractions of \(s\), on the same two
sides of the \(p\)-centered model ray. The joining
segments are deep by convexity as above.
The total flux error shows that the true oriented
pair normal at \(x\) is within the desired small
angle of the corresponding microscopic \(p\) normal.
For \(|x-p|\le R_{\rm c}e\), this follows directly
from the chosen large microscopic model at \(p\)
and quantitative score derivative comparison.
Thus the angle conclusion holds uniformly for all
active ties near \(p\).

It remains to identify that microscopic orientation
with the macroscopic simplex. Suppose its unit
inward normal \(n_*\) for a pair differs from the
reference \(n\) by at least the prescribed target
\(b_0\). The unit vector
\(v=(n_*-n)/|n_*-n|\) has \(v\cdot n_*\ge b_0/2\)
and \(v\cdot n\le-b_0/2\).
A short segment parallel to \(v\) crossing the
reference ray a fixed fraction of \(\ell_0\)
away from the central region has opposite
reference winner labels at its endpoints, in the
order positive to negative for the pair
difference. Choose the segment length to be
a small fixed fraction of that radial distance.
The coarse winner-set estimates preserve the
endpoint labels, with their distance to the
reference wall bounded below by the length
times \(b_0/2\). The third phase is absent
throughout this segment. Each zero of the
actual pair score difference is an active tie
and has strictly positive directional derivative
along \(v\), since the normal errors above were
chosen smaller than \(b_0/4\).
A positive-to-negative crossing is impossible
under this condition. Thus the microscopic
central normals agree with the reference
within the prescribed tolerance.

### Ties on the remaining bounded open rays

If \(|x-p|\ge\ell_0/4\), the coarse
winner-set estimate places \(x\) close to
one positive reference ray and excludes the
third phase on a physical neighborhood of
radius \(c\ell_0\) about \(x\), with a fixed
small \(c\). Choose a common top physical
scale \(c'\ell_0\) within this neighborhood.
All actual active ties \(y\) on this pair
within a small fixed fraction of the
top ball have binary model approximations
on each dyadic scale in the smaller
neighborhood, starting with their own
microscopic halfplane. Construct the binary
cut chains as in the foregoing argument.
The last cuts centered at \(x\) and at \(y\)
have endpoints that can be joined in the
same corresponding phase halfplanes of
one common top model, because their centers
are close relative to the top radius,
they are within small offsets of that wall,
and the two top models agree on an overlap
containing the cut neighborhoods. The same
deep-segment reasoning bounds the flux
differences, and the microscopic normals
at all such \(y\) agree up to the prescribed
small error with that at \(x\). The reference
ray passes through the smaller comparison
ball by the coarse distance estimate.
Apply the positive-to-negative crossing
test there if the common normal were far
from the reference one. This proves
uniform bounded normal alignment at every
active tie, including those away from the
central microscopic window.

## Graphs and the final relative comparison

The unique triple and its three initial
graphs follow from the quantitative
microscopic inverse map. Farther from the
vertex but still within the bounded
central region, use the centered template
at each distance from \(p\). Its orientation
too is close to the aligned reference:
otherwise apply the same crossing test to
its ray, using its own strict endpoint
labels from the template approximation
and the already established uniform true
normal alignment. Thus every small normal
segment about the corresponding
\(p\)-centered reference ray, with length a
fixed fraction of its outward distance
and endpoints well outside the template
error, has the two incident labels at its
endpoints and no third label. On the outer
bounded open rays use the fixed reference
winner-set confinement to choose the same
segments there. Every zero along each such
segment is active and crosses strictly in
the positive reference normal direction.
There is exactly one crossing. These
graphs glue to the central three branches
by uniqueness on their overlaps.
The true normal comparison gives a
uniform slope bound as small as desired,
and integrating from the common vertex
gives the corresponding height bound on
each fixed chart. Shrinking the tolerances
and coarse distance makes the shift of
\(p\) as small as required. All these
choices are made for the fixed bounded
graph rectangles and their slightly larger
neighborhoods.

Use the effective exterior (P17)--(P18),
as in (EL6), to get exact confinement in
the chosen narrow cone tubes. The exterior
seeds can be imposed by the effective
(P6) distance estimate at fixed coarse
\(d\). This only enlarges the initial
bounded graph ball. In (R1)--(R14) the
coercivity inputs are the explicit
simplex spectral bound (S37), the
binary interval compression and drift
estimates (CT1)--(CT10), and the
relative remainder and anchored estimates.
Choose the single large cutoff radius
\(R\) so the IMS error \(C/R^2\) and
the Gaussian tail \(\gamma_1([R,\infty))\)
leave positive coefficients in (R14).
Then choose the chart and junction
tolerances sufficiently small. In
(R1)--(R14) the remaining terms come
from the chart and annular Lipschitz
and height bounds, bounded-chart
Gaussian integrals, ratios of nearby
Gaussian weights, small powers of
\(e\), and explicitly separated
Gaussian tails. Their proofs give
effective upper bounds after fixing
\(R\). In particular (R1), (R4)--(R6)
and (R10) cost
\(O_R(\delta_{\rm chart}+\delta_{\rm chart}^2)\)
in the inner energy coefficient. The
annular Taylor terms cost
\(O_R(\delta_{\rm chart}^2)\),
in addition to the stated
\(C/R^2\) and Gaussian errors.
The rotation-gauge adjustment is bounded
by the original chart tolerance via its
uniform moment derivative. Therefore
(R14) has two strictly positive
coefficients once the chosen finite
tests and small-\(e\) requirements hold.
This supplies a computable threshold
in principle for the previously
qualitative near-one theorem. It does
not supply a numerical value for that
threshold, a useful runtime guarantee,
or an auxiliary bound (EL7) before the
final rigidity conclusion.
