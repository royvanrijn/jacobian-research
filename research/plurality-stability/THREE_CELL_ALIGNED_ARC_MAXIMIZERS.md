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
physical annulus throughout \([.892,.920]\).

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
