# Extremizers of the independently aligned-arc comparison

Write \(d\nu(R)=R e^{-R^2/2}\,dR\) and let \(U_r(p)\) be the
stability of the three separately centered arcs of widths
\(p(R)\in\Delta_3\) at each radius. The ordinary width constraints
are \(\int p_i\,d\nu=1/3\). For \(0<r<1\) the supremum of
\(U_r\) is attained. If \(r\in[.88,1)\), every maximizing
width law has a representative continuous on \(0<R<\infty\),
and no label has purely zero-or-one widths. The maximizing
widths obey a priced pointwise concave response equation.
There is an explicit uniform Hölder bound on each compact
physical annulus throughout \([.892,.920]\). Each extremizer on this band
extends analytically to the origin and has finitely many active-support
changes on compact annuli. Maximizing sequences at an interior rate
are strongly precompact in the width norm.

This reduces the search for an adverse aligned-arc maximizer
to continuous and quantitatively equicontinuous widths. A
global upper bound for these maximizers bounds the aligned
relaxation and hence every ordinary angular realization.
Determining the sign of that bound remains open in the
unrestricted middle correlation range.

[Aligned-arc comparison, Heilman, Appendix A](https://arxiv.org/html/2608.00333v1#A1)
· [Exact paired representation (AP1)](THREE_CELL_SHARP_ALIGNED_PAIR.md)
· [Radial mixing exclusion (RAR1)](THREE_CELL_RADIAL_AGREEMENT_ROTATION.md).

## Separate concavity and attainment

For \(a>0\), let
\(L_a(v,w)=[F_a(v+w)-F_a(v-w)]/2\) be the conditional
pairing of centered arcs, with the normalization of (AP1).
For \(a=0\) it is the product \(vw\). When \(0<v,w<1\),
\[
 \partial_{vv} L_a(v,w)
 =\frac{e^{a\cos\pi(v+w)}-e^{a\cos\pi(v-w)}}{2 I_0(a)}<0 .
                                                               \tag{AR1}
\]
Indeed the difference of the two cosines is
\(-2\sin(\pi v)\sin(\pi w)\). Thus \(L_a\) is separately
concave on the closed width square, including the boundary.

For a maximizing sequence, denote its three arc indicators
in the plane by \(g_i^n\). They have a subsequence converging
weakly in \(L^2(\gamma_2)\) to three functions \(G_i\).
The limits are in \([0,1]\), are even in angle and have
nonincreasing representatives on the angular half-circle
at almost every radius. These conditions define a convex
norm-closed class and hence a weakly closed class. To see the
norm closure of monotonicity, take a subsequence converging
almost everywhere and apply Fubini to ordered pairs of angles
on each half-circle. On a full-measure set of angles the
resulting inequality holds for almost every ordered pair,
which gives a nonincreasing representative there. For example
the superlevel sets, at rational levels, coincide almost
everywhere with initial intervals. Angular averaging is
linear, so \(\sum_i\int G_i(R,\theta)d\sigma(\theta)=1\)
at almost every radius and the three masses are \(1/3\).
Compactness of \(T_r\) in the plane follows from its finite-dimensional
Hermite levels and eigenvalues \(r^n\) tending to zero. It gives
\(\sum_i\langle g_i^n,T_rg_i^n\rangle\longrightarrow
\sum_i\langle G_i,T_rG_i\rangle\).

At each radius the layer indicators \(1_{\{G_i>v\}}\) are
centered arcs for almost every layer \(v\in[0,1]\).
Replace their width distribution by its mean
\(\bar p_i(R)=\int G_i(R,\theta)d\sigma(\theta)\).
At a radial pair, the pairing of the fractional functions
is the average of \(L_a\) of the two layer widths, with the
layers integrated independently. Apply (AR1) first in
one width and then in the other. The averaging replacement
can only increase the conditional pairing. Integration shows
\(U_r(\bar p)\ge\sum_i\langle G_i,T_rG_i\rangle\), proving
attainment with the exact ordinary width constraints.

## The priced response

Fix a width law \(p\) and use \(g_i^p\) for its centered
arc indicators. In pointwise radius and width variables put
\[
 V_i(R,w)=2T_rg_i^p\bigl(R\cos(\pi w),R\sin(\pi w)\bigr),
 \qquad
 {\cal A}_i(R,w)=\int_0^w V_i(R,v)\,dv .
\]
Equivalently \(V_i\) is twice the integral of
\(\partial_1 L_a(w,p_i(S))\) against the radial transition
kernel at \(R\). Reflection about the arc center gives the
same score at the two moving endpoints. The exact quadratic
expansion for any other balanced width law \(q\) is
\[
 U_r(q)-U_r(p)=
 \int\sum_i[{\cal A}_i(R,q_i(R))-{\cal A}_i(R,p_i(R))]d\nu(R)
 +\sum_i\langle g_i^q-g_i^p,T_r(g_i^q-g_i^p)\rangle .
                                                               \tag{AR2}
\]
The last term is nonnegative, by positivity of the OU operator.
Thus a width law maximizing the first integral's new-width term
under exact balance gives an ascent step from \(p\).

If \(p\) maximizes \(U_r\), the width derivative along every
balanced segment \(p+\epsilon(q-p)\) is nonpositive.
Differentiation under the radial integral uses \(0\le V_i\le2\).
Consequently \(p\) is an optimizer of the linear objective
\(\int\sum_i V_i(R,p_i(R))q_i(R)d\nu(R)\) among balanced width
laws \(q\). The supremum of the same linear objective for
variable prescribed masses is a finite concave function
on the label simplex. A supporting plane at its interior
point \((1/3,1/3,1/3)\) supplies constant prices \(\beta_i\).
Equivalently, almost everywhere \(p_i(R)>0\) only for labels
attaining the maximum of \(V_i(R,p_i(R))-\beta_i\).
This follows by maximizing the priced linear objective
over the pointwise simplex, with a measurable choice of
the least index on ties. Conversely the first-order equations
at radius \(R\), together with (AR1), make \(p(R)\) a maximizer of
\[
       \sum_i[{\cal A}_i(R,w_i)-\beta_i w_i],
       \qquad w\in\Delta_3 .                                 \tag{AR3}
\]
For these first-order prices the range of \(\beta_i\) is at most two:
every label has positive mass somewhere and each \(V_i\) lies in
\([0,2]\). Subtracting the common mean gives \(|\beta_i|\le4/3\).

For each label with \(0<p_i(S)<1\) on a set of positive radial
measure, \({\cal A}_i(R,\cdot)\) is strictly concave for every
\(R>0\) by (AR1) and strict positivity of the radial kernel.
If one such label exists, at least two exist because the
widths sum to one. In that case the objective in (AR3) is
strictly concave on the label simplex: two coordinate values
determine the third. It is continuous jointly in \(R,w\)
by Gaussian smoothing. Thus its unique maximizing width vector
gives a continuous representative of \(p(R)\). A coordinate
that is zero or one almost everywhere in this representative
would have to be constant zero or one by continuity, in
contradiction with balance. If all labels were purely zero
or one in the original law, (RAR1) with zero mixing would
exclude \(p\) from being a maximizer on \(r\in[.88,1)\).
This proves the stated continuity and excludes pure labels.

### Entry at the origin

Let \(I_0\) be the labels maximizing the constant score
\(2T_rg_i^p(0)-\beta_i\), and let \(\Delta>0\) be the gap
to the largest score outside \(I_0\) if there is such a label.
For \(L_r=r\sqrt{2/\pi}/\sqrt{1-r^2}\), on
\(0<R<\Delta/(2L_r)\) the width vector is supported on \(I_0\).
Indeed the adjusted scores in (AR3) differ from their origin
values by at most \(L_r R\), uniformly in the trial widths,
so every active label belongs to \(I_0\) there. A unique
highest adjusted score gives a pure core of explicit radius.
An exact two-label origin tie with a strict third-score gap
gives a binary width core of the same form.

## A uniform modulus on compact annuli

Let \(0<R_-<R_+<\infty\), use \(r\in[.892,.920]\) and define
\[
 d_*=1-.920^2,\qquad
 c_*=\frac{R_-}{200}\exp\!\left(-\frac{(R_++3)^2}{2d_*}\right),
 \qquad L_*=\frac{.920}{\sqrt{d_*}}\sqrt{\frac2\pi}.
\]
The pointwise normal curvature of each response score is
\[
 -\partial_w V_i(R,w)
 \ \ge\ \sin(\pi w)\int
       \frac{2a}{d}e^{-r^2(R^2+S^2)/(2d)-a}
                        \sin(\pi p_i(S))\,d\nu(S),
 \qquad d=1-r^2,\quad a=\frac{rRS}{d}.
\]
Use the exact formula in (AR1) and the minimum derivative
of the angular exponential over the cosine interval. At
a maximizing profile the mixing \(M=\int\sum_i p_i(1-p_i)d\nu\)
exceeds \(17/200\) by (RAR1). A single label contributes at
most the sum of the others, pointwise. Hence two labels each
contribute more than \(17/800\). The radial probability outside
\([1/8,3]\) is below \(1/50\), and the integrand is at most
\(1/4\). Using \(\sin(\pi w)\ge2w(1-w)\), both labels
have integral of \(\sin(\pi p_i)\) on that source interval
greater than \(1/32\). On that interval and on the observation
annulus the prefactor in the displayed estimate times
\(1/32\) is bounded below by \(c_*\), by taking the upper
bound \((R_++3)^2/(2d_*)\) on the negative exponent.

For \(R,R'\) in the observation annulus let
\(\delta=p(R)-p(R')\). Comparing the two concave response
inequalities with the other radius's width vector gives
\[
 \sum_i\delta_i
       [V_i(R,p_i(R'))-V_i(R,p_i(R))]
       \le L_*|R-R'|\|\delta\|_1 .
\]
The common prices cancel exactly. The right side uses the
gradient bound on \(2T_rg_i^p\) from the conditional Gaussian
kernel and \(0\le g_i^p\le1\); the sharp one-coordinate
bound on \(\mathbb E[Zg_i^p]\) is \(\phi(0)\).
The integral of \(\sin(\pi w)\) over an interval of
length \(x\) in \([0,1]\) is at least \(2x^2/\pi\),
by its minimum at an endpoint and
\((1-\cos(\pi x))/\pi\ge2x^2/\pi\).
The two selected labels therefore contribute at least
\((2c_*/\pi)\sum_{\mathrm{selected}}|\delta_i|^3\)
to the left side. Since \(\sum_i\delta_i=0\), their
absolute deviations sum to at least \(\|\delta\|_1/2\).
The width comparison follows:
\[
       \|p(R)-p(R')\|_1
             \le 4\sqrt{\pi L_*/c_*}\,|R-R'|^{1/2}.          \tag{AR4}
\]
The variational inequalities hold everywhere for the continuous
representative. The exact local kernel moments in the curvature
row can replace the uniform \(c_*\) where those moments are
available. The bound controls the variation of widths near
the origin only after fixing a positive lower observation
radius; the explicit constant degenerates as \(R_-\downarrow0\).

## Compactness of maximizing profiles

At one fixed rate, consider the centered indicator arcs \(g_i^n\) of
any balanced maximizing sequence. Along a weakly convergent
subsequence, let \(G_i\) denote the fractional limits and \(W_{i,R}\)
the widths of their superlevel arcs at a uniformly random layer.
Let \(q_i(R)=\mathbb E W_{i,R}\). The compactness and layer argument
in (AR1) yields the correct balance for \(q\). In the pairwise Jensen
inequality, average the source layer first:
\[
 {\mathbb E}L_a(W_{i,R},W_{i,S})
 \le {\mathbb E}L_a(W_{i,R},q_i(S))
 \le L_a(q_i(R),q_i(S)).
\]
If \(G_i\) is fractional on positive Gaussian measure, there is a
positive radial measure set \(E\) on which \(W_{i,R}\) has a
nonconstant law. On \(E\), \(q_i(R)\) lies strictly inside \([0,1]\).
The second Jensen step is then strict on \(E\times E\) by (AR1).
The radial joint density is positive on this set, so its integrated
gain would exceed the supremum. Thus all \(G_i\) are indicator arcs.
Equal \(L^2\) norms turn weak convergence into strong convergence of
the arcs, and angular averaging gives strong \(L^2(d\nu)\)
convergence of the widths. The same proof applies when the rates
converge to an interior rate. Indeed the operator norm of the
difference of the OU operators tends to zero by the Hermite
eigenvalues, uniformly on compact interior bands.

## Response at the origin

Let \(p\) be an attained maximizing profile on the band of (AR4).
The response scores \(V_i(R,w)\) are real analytic in both variables
on a neighborhood of each compact rectangle in the real variables.
This follows directly by complexifying the conditional Gaussian
kernel in the observation point and using local dominated
holomorphic integration against bounded \(g_i^p\). Reflection
about the common arc axis gives
\[
 V_i(R,w)=V_i(0,0)+R a_i\cos(\pi w)+O_r(R^2),\qquad
 a_i=\frac{2r}{\pi d^2}\int S e^{-r^2S^2/(2d)}
                                  \sin(\pi p_i(S))\,d\nu(S)>0.
\]
Here \(d=1-r^2\). Positivity uses that each label mixes on a
positive set, as shown in (AR3). This expansion is uniform over
\(0\le w\le1\), by the conditional Gaussian derivative formula
or local compact real analyticity.

Let \(I_0\) be the highest adjusted origin scores. The strict gap
to any other label removes that label on a sufficiently small
interval by the existing origin entry. On the simplex face of
\(I_0\), subtract the common origin constant from the pointwise
objective and divide by \(R\). Its uniform limit is
\(\sum_{i\in I_0}a_i\sin(\pi w_i)/\pi\). Thus \(p(R)\) tends
to its unique maximizer as \(R\downarrow0\). One active label
gives its vertex. Two active labels give exact limiting widths
\(1/2,1/2\), because the two sines are then identical. For three
active labels, the boundary cannot maximize: if only one
label is active a transfer from it to an empty label increases
the first-order payoff, and if exactly two are active the
best two-label solution has widths \(1/2,1/2\) and adjusted
marginals zero, below the positive marginal of the empty label.
The three limiting widths lie in \((0,1/2)\) because the
\(a_i\cos(\pi w_i)\) agree and at least one width is at most \(1/3\).
For a two- or three-label limit, those active widths remain positive
near zero, and the analytic implicit function theorem applied to
the divided scores produces an analytic profile on the supported
face extending through zero. The diagonal derivatives of the
divided scores there are \(-\pi a_i\sin(\pi w_i)<0\).

## Finite support changes and pure transition shape

At any \(R_0>0\) with at least two active widths, those
coordinates stay positive near \(R_0\) by continuity. There are
only two possible active sets there, the two-label face and its
full extension if a third width vanishes at \(R_0\). The
equal-marginal equations extend each applicable case
analytically through \(R_0\) by the implicit function theorem.
On the three-label plane, the diagonal curvature at \(R_0\)
may vanish in the new label but is strictly negative in the
two original labels, so the restriction is nonsingular.
If the third adjusted score is strictly smaller at \(R_0\),
only the two-label face occurs nearby. The signs of the finite
analytic coordinate and inactive-score tests cannot switch
infinitely often at \(R_0\), including tests identically zero.

Suppose instead \(p(R_0)=e_i\). Set
\[
 B_j(R)=V_j(R,0)-\beta_j-V_i(R,1)+\beta_i,\qquad j\ne i.
\]
The response is pure \(e_i\) exactly when \(\max_j B_j\le0\),
by (AR3). Each \(B_j\) is analytic. Reflection makes each
score even about \(w=0\) or \(w=1\). The exact kernel derivatives
in (AR1), or the difference of the two exponentials in the
display before (AR4), give
\(\alpha_j(R)=-\partial_w^2V_j(R,0)/2>0\) for \(j\ne i\)
and \(\alpha_i(R)=\partial_w^2V_i(R,1)/2>0\).
For example at zero the derivative of
\(e^{a\cos\pi(w+q)}-e^{a\cos\pi(w-q)}\)
is \(-2a\pi\sin(\pi q)e^{a\cos(\pi q)}<0\) for mixed source widths.
At one the analogous derivative is strictly positive.
Let \(t_j=p_j(R)\) and \(s=\sum_{j\ne i}t_j=1-p_i(R)\).
For active \(j\ne i\), equality of adjusted scores gives
\[
 B_j(R)=\alpha_i(R)s^2+\alpha_j(R)t_j^2+O(s^4).
\]
For an inactive \(j\) the upper inequality
\(B_j(R)\le\alpha_i(R)s^2+O(s^4)\) follows from the same
score comparison. This proves \(s^2\) comparable to
\(\max_j(B_j(R))_+\) and each active \(j\) has strictly positive
\(B_j(R)\) comparable to this maximum, on a sufficiently
small punctured neighborhood of \(R_0\).

On either side of \(R_0\), the signs of the \(B_j\) are fixed
for all sufficiently close radii. If any \(B_j\) is positive,
let \(m\) be the smallest order of vanishing of the positive
\(B_j\) there. Only labels with this order can be active
on the punctured side by the comparability just proved.
Put \(u=|R-R_0|^{1/2}\) and write their widths as \(t_j=u^m x_j\).
For every possible nonempty active set \(J\), the response
equalities divide by \(u^{2m}\) to analytic equations through
\(u=0\), because the score Taylor series are even in the
endpoint deviations. The bounded \(x_j\) have a positive sum
bounded away from zero. At \(u=0\), the equations become
\[
 b_j=\alpha_i(R_0)\biggl(\sum_{k\in J}x_k\biggr)^2
                  +\alpha_j(R_0)x_j^2,\qquad j\in J,
\]
with fixed \(b_j>0\). On the nonnegative orthant the map
on the right is strictly monotone: pair the difference
at \(x,y\) with \(x-y\) and use strict increase of \(v^2\)
for \(v\ge0\), term by term. There is at most one nonnegative
solution for each possible \(J\). Its Jacobian is the positive
rank-one all-ones matrix with coefficient
\(2\alpha_i(R_0)\sum x_j\), plus the diagonal with entries
\(2\alpha_j(R_0)x_j\). As \(|J|\le2\), this is positive
definite even when one limiting coordinate is zero.
Thus any \(J\) occurring arbitrarily close to \(R_0\) extends
to an analytic branch in \(u\). More precisely, every sequence
with that support has a subsequential normalized limit,
the limit must be the unique nonnegative solution above,
and hence the sequence eventually lies in the IFT neighborhood.
Its positivity and inactive-score tests are analytic in \(u\),
so they have constant signs for small positive \(u\).
If no \(B_j\) is positive, the whole side is pure.
The active support therefore switches only finitely often on
a compact annulus, with an analytic profile on each branch
and a convergent expansion in \(\sqrt{|R-R_0|}\) at pure
transition points. In particular its total variation on
each compact annulus is finite.

The identity theorem also excludes all nonconstant maximizing
profiles that assume a single fixed interior width vector \(w\)
at infinitely many radii accumulating in \((0,\infty)\).
The equal-adjusted-score equations evaluated at the fixed
\(w\) would extend to every radius. By response uniqueness,
\(p\equiv w\), and balance then gives \(w=(1/3,1/3,1/3)\).


[Uniform pure-support count](THREE_CELL_ALIGNED_PURE_SUPPORT_COUNT.md).
The endpoint-score derivatives admit an explicit Jensen bound on
the number of pure switch radii in any bounded interval. On
\([.892,.920]\) there are at most 330 such radii up to radius 3.

## One locally certified finite response

A bounded Krawczyk test uses the finite midpoint model with
20 equally weighted survival nodes \(y_j=(2j+1)/40\), physical
radii \(R_j=\sqrt{-2\log y_j}\), and rate \(r=.920\).
It fixes ordinary balance in the midpoint rule and fixes
the two labelled radial observations of labels 1 and 3 to
\((.211992,-.107733;.100846,-.052398)\), using the exact D900
polynomials at these nodes. These are exact inputs of this finite
model, close to the numerical low-ray test. The midpoint model
does not enclose the continuum profile equations.

The model has a strict constrained local maximizer in the box of
radius \(10^{-8}\) around the supplied rational point, in the
independent active widths and six dual prices. The exact KKT
equations of the supplied face have a unique root in that box.
Its aligned gain relative to the exact Gaussian simplex value
is below \(-.0119\). The test covers one root box.

For the proof use one reference label per node and a matrix \(E\)
whose columns add to an active width and subtract from that
reference width. Put \(p=p_{\rm fix}+Ex\) and write \(Ap=b\)
for the six quota and probe equations. The tested equations are
\[
  F(x,\lambda)=
  \begin{pmatrix}E^{\mathsf T}\nabla U(p)+(AE)^{\mathsf T}\lambda\ Ap-b\end{pmatrix}
  =0 .
\]
In this model \(U\) is the paired circular objective evaluated
on every midpoint pair against the raw planar angular kernel.
With \(k(\theta)=d^{-1}\exp[-\kappa(R^2+S^2)/2+
rRS\cos\theta/d]\), the two second derivatives of a paired term
are
\[
 L_{pp}=\tfrac12[k(\pi(p+q))-k(\pi(p-q))],\qquad
 L_{pq}=\tfrac12[k(\pi(p+q))+k(\pi(p-q))].
\]
The replay builds the Jacobian on the full box with these
formulas. Its center residual uses the first 100 harmonics and
bounds the Bessel tail by the positive generating function at
argument \(e\).

Take the exact dyadic midpoint \(R\) of the inverse of the
enclosed Jacobian at the center \(z_0\). The directed bounds are
\(\|RF(z_0)\|_\infty<8\cdot10^{-16}\) and
\(\sup_z\|I-RF'(z)\|_\infty<2\cdot10^{-5}\) on the box.
Thus \(z\mapsto z-RF(z)\) maps it strictly into itself and is
contractive. This also proves \(R\) is nonsingular. The checked
strict inactive inequalities and negative Hessian on the exact
null space of \(AE\) yield a strict local maximum. Indeed a
variation on the active face has the negative quadratic loss,
and a variation toward inactive labels has a linear loss by
strict complementarity. The linear loss absorbs the mixed
quadratic errors for sufficiently small variations.

A complete use of interval Newton on actual extremizers would
need a uniform enclosure of the continuum response and a cover
of all possible supports and price boxes. The one-root proof
gives neither of these global conclusions.

[Directed finite root replay](check_three_cell_aligned_finite_root.py)
· [Rational root box](three_cell_aligned_finite_root.json).

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_aligned_finite_root.py
~~~
