# A uniform radial band test with arbitrary angular assignments

Let \(A\) be an ordinary measurable balanced planar three-cell partition,
\(T\) a centered regular tripod, and put
\[
 .9335\le r<1,\quad h=\sqrt{1-r^2},\quad
 P_i(x)=\Pr_\theta[A(hx\theta)=i],\qquad
 \eta_A=\mathbb E[1_A(hZ)]-\mathbf1/3 ,
\]
where \(\theta\) is uniform on the unit circle and \(Z\) is standard
planar Gaussian. In this note the argument of \(P\) is **scaled**.

**Band theorem.** There is an absolute \(\epsilon>0\) such that
\[
 |\eta_A|\le\epsilon,\qquad
 \int_n^{n+1}(.21-\min_i P_i(x))_+\,dx\le\epsilon
 \quad(1\le n\le17/h,\ n\text{ integer})                       \tag{1}
\]
imply \(S_r(A)<S_r(T)\) unless \(A\) is a regular tripod up to
symmetries and null sets. In fact there is an absolute integer
\(M\) such that for \(n\ge M\) in (1) it suffices to have
\(\int_n^{n+1}P_i(x)dx\ge .205\) separately for each label.

There is no angular hypothesis. A whole circle may be monochromatic,
and every circle may have many components. The central disk enters
only through the score. For example, on any three radial pieces of
equal mass for both radial laws, take cyclic permutations of
\((.50,.27,.23)\) with any angular placement. This meets (1) with
zero errors. See [OWC4](THREE_CELL_ORIGIN_WIDTH.md) for simultaneous
splitting. In particular there is a fixed positive tolerance on
\(\sup_x|P(x)-\mathbf1/3|\) alone, using essential supremum.

The theorem also gives a neighborhood in ordinary Gaussian measure.
For some absolute \(c>0\), disagreement with one tripod at most
\(c h^2\) suffices. Indeed the score error is at most \(\sqrt2 c\)
by the density ratio, and the band integral is at most
\(e^{18^2/2}c\) by the radial density on the tested bands.
The constants here are existential. General entry into (1) is open.

The proof keeps the actual angular cost of pairs of slices during a
translation. The linear response to the translation depends to first
order only on circular widths. In particular, different labels can
move through the same angle. The main estimate is (6) below. We use
the circle case of [Christ and Iliopoulou, Theorem 1.1](https://arxiv.org/abs/1808.08368)
via [PN2](THREE_CELL_POLYNOMIAL_NEIGHBORHOOD.md) for self comparisons.
The [aligned arc bound in Heilman, Corollary A.3](https://arxiv.org/pdf/2608.00333v1)
compares given fractions. A translation introduces angular weights
for which we use a separate argument.

## AT1. Retaining the angular cost after subtracting one

Use \(R=hx,\ S=hy,\ a=rxy,\ \chi=\min(1,x)\) and
\[
 d\nu=x e^{-x^2/2}dx,\quad d\mu=R e^{-R^2/2}dR,\quad
 d\omega=h^2 I_0(a)d\nu(x)d\nu(y),\quad
 k=(e^{a\theta\cdot\varphi}-1)/I_0(a).
\]
Here \(I_j\) are modified Bessel functions and the marginals of
\(\omega\) are \(\mu\). Angular integration always uses probability
measure. The kernel \(k\) is positive semidefinite by the exponential
series, although it changes sign. For two slices \(F,G\) written
as basis vectors, put
\[
 \mathcal P_a(F,G)=\tfrac12\left(V_a(F)+V_a(G)+
                  \|F-G\|_k^2\right).
\]
The norm squared means the quadratic pairing, and \(V_a\) is the
sum of the PN2 self deficits against arcs of matching masses.
Subtracting the constant does not affect those deficits. Write
\(z_F=\int F-\mathbf1/3\), and use \(z(x)\) for a partition's
width deviations. In [AWC1](THREE_CELL_ANNULAR_WIDTH.md) notation,
let \(H_x=H(z(x),z(x))\) at the current \(a\), and
\(B_x=H_x-|z(x)|^2/I_0(a)\). With \(N=1-S_r\), set
\[
 E=N(A)-N(T)+h^2|\eta_A|^2,\quad J=\int x|z|^2d\nu .
\]
Polarizing the agreement for \(k\) gives the exact identity
\[
             \iint\mathcal P_a\,d\omega=E+\iint B_x\,d\omega . \tag{2}
\]
All estimates through AT3 apply also to unbalanced partitions.
Implicit constants are independent of \(r\).

We give two consequences:
* Under the [OWC1 floors](THREE_CELL_ORIGIN_WIDTH.md) alone
  (\(1/6\) for \(h\le R<10.4\), \(1/5\) for \(10.4\le R<16\)),
  \[
       E\ge .037h^2 J,\qquad \iint\mathcal P_a\,d\omega\lesssim E. \tag{3}
  \]
* Along any sequence of competitive partitions satisfying (1) with
  errors tending to zero, including the stated relaxation for a
  sufficiently large fixed \(M\),
  \[
                   J=o(1),\qquad\iint\mathcal P_a\,d\omega=o(h^2).
                                                                    \tag{4}
  \]

Here are the details. Let \(L\) be the row in OWC2 (4), and put
\(D_L=h^2\int L(x)|z|^2d\nu\). Besides \(L>.08rx\), we have
\(L(x)\gtrsim e^{.68^2(rx)^2/2}\) for all sufficiently large \(x\).
Indeed for \(t=rx\) and \(y\ge1\) the leading integral is
\[
 \int_1^\infty e^{.68ty}(1-f(y)/f(x))d\nu(y),\qquad f(y)=1+.03y^2 .
\]
After completing the square and dividing by
\(.68t\sqrt{2\pi}\exp(.68^2t^2/2)\) this is
\(1-(.68r)^2+o(1)\) uniformly, by integrating the polynomial
against the shifted normal. The remaining \(P_2^*\) terms have
exponent at most \(.5ty\), the constant terms have bounded integral,
and \(y<1\) costs at most \(O(e^{2t})\).

If \(x\ge1\) and every fraction is at least \(1/6\), OWC1 (3)
gives \(B_x\le(e^{a/2}-1)|z(x)|^2/I_0(a)\). For \(x<1\)
use \(e^a-1\) instead. The integrals in \(y\) of these numerators
without the width factor against \(\nu\) are \(O(L(x))\) by
the preceding growth and their linear behavior at zero.
For an exceptional \(x\ge1\) use \(H_x\lesssim(1+\sqrt a)^{-1}\):
the self agreement of each arc is at most its mass, and the
tripod disagreement at this pair is bounded by a constant times
the mean absolute angular step. This step is \(O((1+\sqrt a)^{-1})\)
by the quadratic cosine bounds. Its conditional average at \(x\)
is \(O(1/x)\) since \(y=|(rx+U,V)|\) for standard independent
normals and \(\Pr(y<x/2)\) decays exponentially in \(x^2\).
Consequently
\[
 \iint B_xd\omega\lesssim D_L+
       \int_{x\ge1,\ \min P_i<1/6}d\mu/x .
\]
On \(R\ge16\) the last integral costs at most \(900\) times the
tail term \(\int_{R\ge16}p^2d\mu/x\), \(p=(.2-\min P_i)_+\).
OWC2–OWC3 retain half of \(D_L\) and six times this tail term
under the floors, giving (3).

## AT2. Averaging the outer cutoff

For (4) put \(Q_*=\int_{1\le x,\ R\le17}p^2d\mu/x\).
We claim
\[
 D_L+\iint\mathcal P_a\,d\omega\lesssim E_++Q_* .                \tag{5}
\]
Repeat OWC3 with the far cutoff \(t\in[16,17]\) in physical
units, using \(.65t\) for the comparable lower radius.
Off the far and exceptional pairs of OWC3 the positive residual
over its model is zero unless an outer endpoint fails \(1/6\).
On such pairs it is at most \(C/(1+\sqrt a)\).
Indeed the aligned gain is at most the tripod disagreement,
and the negative part of the model is bounded by
\(C e^{.68a}/I_0(a)\). Averaging at the deficient endpoint
therefore costs at most \(C Q_*\).

On the far pairs retain the proof of
[AWC3–AWC4](THREE_CELL_ANNULAR_WIDTH.md) through its drift
estimate. All lower bounds using \(R\ge16\) still apply.
The quadratic costs with \(.65t\le R<t\) arising from (6)
there and completing the square are bounded by \(C Q_*\), keeping
\(1/\sqrt a\le 1/(.77x)\). The remaining negative drift from
below the cutoff is charged at most
\[
 1.4\iint_{\{.65t\le R<t\le S\}}p(R)^2d\omega .
\]
Average \(t\) uniformly on \([16,17]\). The available length is
at most \((S-R)_+\), of conditional mean at most
\(h\,\mathbb E|(U,V)|\lesssim1/x\) for \(R\le17\).
Thus the averaged cost is \(O(Q_*)\). The noncomparable far
exception in OWC3 still costs at most .001 times the tail at
\(t\). This leaves
\[
 E\ge D_L/2+6\int_{R\ge17}p^2d\mu/x-O(Q_*).
\]
Together with (2) and the self bound this proves (5).

On any tested band with \(n\ge M\), a fraction below .2 differs
from its band mean by at least .005 under the relaxed hypothesis.
On the square of this band \(d\omega\gtrsim h^2 n\,dx\,dy\),
by \(I_0(a)\gtrsim e^a/\sqrt a\), \(|x-y|\le1\) and
\((1-r)xy\le18^2\). The constant harmonic of \(k\) is bounded
below there. Thus the contribution of the band to \(Q_*\) is
at most \(C/n\) times the integral of \(\mathcal P_a\) on its
square, by Jensen. The finitely many earlier bands cost \(o(h^2)\).
Choose \(M\) large enough to absorb this sum in (5).
Competitiveness gives \(E_+\le h^2|\eta_A|^2\), proving (4).

## AT3. A weighted two-circle estimate

Fix any oriented labeled \(T\) with axes \(a_i\), and set
\(u_i(F)=\int\theta F_i(\theta)\),
\(g_F=\sum_i(s_*-a_i\cdot u_i(F))\), \(s_*=\sin(\pi/3)/\pi\).
This is the loss in linear scores relative to \(T\). In particular
\(\|F-T\|_1^2\lesssim g_F\) by filling closest to the rays.
For a scalar angular weight \(w\) define
\[
 D_w(F,G)=\iint w(\theta,\varphi)k(\theta,\varphi)
                     1_{F(\theta)\ne G(\varphi)},\qquad
 \tau=\min(a,1)/\sqrt{1+a}.
\]
Let \(\Delta D_w=D_w(F,G)-D_w(T,T)\). For
\(w=l\cdot\theta+m\cdot\varphi,\ |l|+|m|\le1\), let
\(\ell_w(z_F,z_G)\) be the differential at the tripod pair
obtained by moving the three rays on each circle to produce the
indicated changes of masses. It is well defined since rotating
either tripod keeps the weighted integral zero by threefold symmetry.
Then
\[
 \begin{split}
 |\Delta D_w-\ell_w|&\lesssim \mathcal P_a+\tau(g_F+g_G),
                              &&w\text{ linear as above},\\
 |\Delta D_w|&\lesssim \mathcal P_a+\tau\sqrt{g_F+g_G},
                              &&\|w\|_{C^2}\le1.              \tag{6}
 \end{split}
\]
The norm uses angular derivatives. We prove both bounds, in
particular their uniformity when the kernel narrows.

**Concentrated kernels.** Take \(a\) above a sufficiently large
absolute constant, and \(s=a^{-1/2}\). In absolute value \(D_w\)
for bounded weights is at most \(C(s+\mathcal P_a)\).
Indeed restore the constant \(1/I_0(a)\), polarize the full
pairing, and use that the self disagreement of the comparison
arcs is \(O(s)\), as in AT1. The restored constant in the
difference norm costs \(O(1/I_0)\).

Write the cut as half the sum of the three scalar absolute
differences of indicators. For one label take two arcs with
endpoints near those of its reference sector. Use signed angular
endpoint coordinates, in turns. At coincident arcs the derivative
in any one endpoint is \(O(s)\), also after one common endpoint
differentiation (varying both copies together). To verify this,
the first derivative up to sign and the factor \(1/2\) is
\[
 \int k(0,t) w(e,e+t)(1-2\,1_I(e+t))dt
\]
for the first arc endpoint \(e\), with variables interchanged
for the second. Near zero the step is odd, so subtract the weight
at zero, using \(\int |t|\,|k(0,t)|dt=O(s)\) in signed turns.
The opposite endpoint stays a fixed distance away, with exponentially
small kernel. Under common motions the same subtraction applies
to the differentiated weight and only the opposite step can move
in these coordinates. For general nearby arcs all second derivatives
are \(O(1/s)\), by the kernel supremum and the \(L^1\) norm of
its derivative. Thus \(|\ell_w|\lesssim s(|z_F|+|z_G|)\).
These estimates and the crude bound already prove (6) if
\(g_F+g_G\) is above a small fixed threshold or
\(\mathcal P_a\ge c_0 s\) for a fixed sufficiently small \(c_0>0\).

In the remaining case each label has mass near \(1/3\).
For each indicator \(f\) choose a matching arc \(I\) by
[PN2](THREE_CELL_POLYNOMIAL_NEIGHBORHOOD.md). More precisely,
the self deficit for the unnormalized kernel \(e^{a(\cos-1)}\)
is \(e^{-a}I_0(a)V_a(f)\lesssim s V_a(f)\), hence below
\(10^{-24}/a\) by choice of \(c_0\).
The semicircle adjustment and the two estimates with coefficients
.005 and .0018 in PN2 give, for \(e=f-1_I\),
\[
 \int |e|\min(1,d/s)\lesssim V_a(f),\qquad
 \|e\|_1^2\lesssim s V_a(f).
\]
Here \(d\) is distance to the corresponding endpoint on each
of the original semicircles, on each of which \(e\) has zero
integral. The second bound follows by filling nearest the two
endpoints and \(\|e\|_1\le45\cdot10^{-5}s\).
Replacing either indicator in the scalar cut by its arc thus
costs \(O(V_a(f))\): the coefficient of the change has supremum
\(O(1)\) and Lipschitz constant \(O(1/s)\), so subtract its
value at each endpoint. The same subtraction shows that first
moments change by \(O(V_a(f))\).

The arc endpoints are near their reference endpoints by the
\(L^1\) bounds. Write \(v,v'\) for the two vectors of endpoint
increments of a given label. Then
\[
 |v|^2+|v'|^2\lesssim g_F+g_G+s\mathcal P_a,\qquad
                    |v-v'|^2/s\lesssim\mathcal P_a .
\]
For the latter bound the squared \(k\)-norm of the arc difference
is \(O(\mathcal P_a)\) by the triangle inequality and
\(\|k\|_\infty\lesssim1/s\). Each endpoint strip of length \(d\)
contributes at least \(c\min(d^2/s,d)\) for the full normalized
kernel by integrating at separations at most \(s\). The interaction
of the two strips and the subtracted constant together cost at
most \(C e^{-c a}|v-v'|^2\) by their fixed separation. This
proves the bound since \(\mathcal P_a<c_0 s\), decreasing \(c_0\)
if needed.

Taylor expand first on the diagonal \((v,v)\), then in the
second arc to \((v,v')\). The remainder after the linear terms
at zero is bounded by
\(C(s|v|^2+s|v||v'-v|+|v'-v|^2/s)\) by the derivative bounds.
This proves the second estimate of (6), using bounded regret.
For the first, the separate arc differentials must agree in
sum with the partition differential to the stated precision.
For each circle the derivative under a center shift of one
reference arc has the form \(c\,a_i^\perp\) dotted with a fixed
vector (or a linear combination of such terms for \(l,m\)),
with coefficients \(O(s)\). This follows by rotations and
reflection about the reference axis, since the weight is linear.
The width differential has the form of a common vector dotted
with \(a_i\). Compare these increments with those of a genuine
ray motion realizing the same widths, chosen with zero mean
ray displacement, hence of size \(O(|z|)\). The sum of the
three first moments for the matching arcs is \(O(\mathcal P_a)\),
and for the genuine motion it is zero. Expanding
\(\sin(\pi p)a_i/\pi\) with the axis rotated by the center
increment and mass \(p\), the width terms cancel in the difference.
Thus the sum of the center increment differences times
\(a_i^\perp\) is \(O(\mathcal P_a+g_F+g_G)\), since the
center coefficient is \(2\pi s_*\). This proves the first bound.

**Bounded concentrations.** On a fixed bounded range of \(a\),
\(k\) and its first derivatives are \(O(\tau)\).
Expand the scalar cuts directly around the reference. The bilinear
error is \(O(\tau\|F-T\|_1\|G-T\|_1)\). For each label split the
circle at its sector axis and antipode, assigning the integral of
its signed change on each half to the endpoint there as an outward
increment. The error against a Lipschitz coefficient of constant
\(O(\tau)\) is \(O(\tau g_F)\) or \(O(\tau g_G)\). Indeed at a
changed angle the distance to the corresponding endpoint of
either changed label is bounded by a constant times the linear
score loss, by the simple zeros at the shared boundary and
compactness elsewhere. This also applies to the first moments
with constant \(O(1)\). The same first moment argument now
identifies the linear differential, proving (6) including \(a=0\).

## AT4. Choosing one frame

For a partition \(C\) satisfying the OWC1 floors use (3) and put
\(m_0=\int z\,d\mu\). For any physical cutoff \(H\ge2\) there
is a labeled orientation with
\[
 G_*=\int_{R\le H}\chi g\,d\mu
        \lesssim (h^{-2}+H/h) E+|m_0|^2 .                    \tag{7}
\]
Indeed the constant and first harmonics of \(k\) control
\(\iint\min(1,a)|f(x)-f(y)|^2d\omega\) for \(f=u\) by (3),
and for \(f=z\) on \(x,y\ge1/2\) since \(1-1/I_0\) is then
bounded below. For \(z\) on the full square one may directly
use [PN4 (7)](THREE_CELL_POLYNOMIAL_NEIGHBORHOOD.md).
By the weighted variance proof of
[OR3 (4)](THREE_CELL_ANGULAR_REVERSALS.md), which applies to
any bounded vector function, both variances about the respective
\(\mu\)-means with weight \(\chi\) are \(O(E/h^2)\).

On \((1+x)/2\le y\le3(1+x)\), of conditional probability at
least .1, the PN2 proof as used in AT3 gives
\[
 V_a(f)\gtrsim \frac{\chi}{1+x}
       \big(\sin(\pi p)/\pi-|u_i|\big)
\]
for each mass \(p\in[1/6,2/3]\). Indeed for large \(a\) either
\(V_a\gtrsim1/\sqrt a\) or the first moment error is \(O(V_a)\).
For bounded \(a\) use PN2 (3). Outside that mass range the
deficit in parentheses is \(O(|z|^2)\).
Integrate and use \(1+x\le1+H/h\) on the retained range.
Thus the integral there with weight \(\chi\) of
\[
 |z|^2+\sum_i(\sin(\pi P_i)/\pi-|u_i|)+|u-\textstyle\int u\,d\mu|^2
\]
is bounded by the right side of (7). The retained weight has
mass bounded below. Select a radius with at most a constant
times this bound, fit the three zero-sum moments to an equilateral
frame by the length and Gram argument of PN3, and integrate the
squared deviations in that frame. As in PN3 the linear terms
in the expansion of \(\sum_i\sin^2(\pi P_i)\) cancel. This
gives (7).

## AT5. Finding a center and repairing the shifted widths

Suppose the theorem fails. Take competitive nontripods with
errors tending to zero and the fixed \(M\) from AT2. Use
subsequences as needed. On every bounded scaled disk,
\(A(h\,\cdot)\) approaches one regular tripod in local measure,
after orienting it. Indeed (4) gives convergence of widths to
thirds on every compact subinterval of \(x>0\).
On its square \(d\omega/h^2\) has density bounded below and
the first harmonic and PN2 imply vanishing variance of the
angular moments and lengths tending in measure to \(s_*\).
On nested intervals containing \([1,2]\) their means therefore
approach the same equilateral frame, using the zero sum. The
linear regret bound in AT3 gives the assertion, including the
origin by small area. Consequently the Gaussian probabilities
\(F(v)=\mathbb E[1_A(h(v+Z))]\) and their first derivatives
approach those of the tripod uniformly on compact sets by
Gaussian tails. The derivative at zero of the tripod map has
both singular values above .42 by PN5. As in PN5, contraction
using its inverse on the zero-sum plane gives
\[
 q=hv,\quad F(v)=\mathbf1/3,\quad u=|q|=o(h).
\]
Indeed on a small fixed ball the contraction factor is below
\(1/2\) and the residual at zero tends to zero.

Write \(B(X)=A(q+X)\), so \(\eta_B=0\). On each circle
\(h\le R<16\) where \(B\) fails its OWC1 floor, replace the
slice by the winning labels of the **original raw scores**
\(T_r1_A(q+X)\), breaking ties by index. Call the result \(C\).
Let \(D\) denote the set of replaced radii,
\(\Delta=\mu(D),\ d=\nu(D)\), using scaled variables in the
second measure. We claim \(C\) meets the floors and
\[
 \begin{split}
 N(A)&\ge N(C^{-q})+c\Delta,\qquad C^{-q}(X)=C(X-q),\\
 d&=o(1),\qquad h^2d\le\Delta,\qquad
 |\eta_C|\le\sqrt2 d,\qquad |m_0|\lesssim u+\Delta .           \tag{8}
 \end{split}
\]
Here \(c>0\) is absolute along the sequence. For bounded scaled
radii \(x\ge1\) the winning fractions tend uniformly to thirds,
and mislabeling a fraction at least \(1/3-1/5\) relative to the
tripod costs a fixed positive average score by the reflected
contrast bound in [RDC1](THREE_CELL_RADIAL_DEFECT.md) and
uniform convergence. Local convergence of \(B\) also gives
\(d=o(1)\) by truncation, and \(\Delta=o(1)\) will follow
below.

For clarity consider any sequence of tested circles with
\(x_0\to\infty,\ hx_0\le16\). Then \(h\to0\).
On \(I=[x_0-L,x_0+L]\) for any fixed \(L\ge3\), the actual
mean pair disagreement for the full normalized angular kernel
is \(o(1)\) under uniform averaging of the two radii on \(I\).
Indeed \(d\omega\gtrsim_L h^2x_0\,dx\,dy\) there, and the
disagreement is \(O(1/x_0+\mathcal P_a)\) by AT3 and (4).
Since the angular density dominates \(c_L x_0\) on shifts
of magnitude at most \(L/x_0\), this also holds for uniform
angular shifts in that interval.

It follows that the slices on \(I\) approach a common measurable
profile \(F_0(\theta)\) in mean \(L^1\), and this profile changes
by \(o(1)\) in mean \(L^1\) under those shifts. For the first
assertion compare two independently chosen radii at the same
angle through a third with the same random shifted angle.
Choose a typical radius as reference and apply the triangle
inequality again for the second assertion. One may use the
same \(F_0\) for all fixed \(L\) by choosing it at \(L=3\)
and comparing on the common subinterval. By the band hypothesis
on a complete unit band in that subinterval (choose one below
\(x_0\)), each fraction of \(F_0\) is at least \(.205-o(1)\).
This reasoning uses the original \(A\).

The score vector on the circle at \(q+hx_0\theta\) differs from
\(F_0(\theta)\) by \(o(1)\) in angular \(L^1\). Indeed in scaled
coordinates the conditional normal has center
\(rx_0\theta+rq/h=x_0\theta+o(1)\) uniformly. Within distance
\(L/4\) of \(x_0\theta\) its polar density is \(O(x_0)\),
the radial argument belongs to \(I\) and the angular shift in
radians is at most \(L/x_0\). Use the two mean estimates and
then let \(L\) tend to infinity for the Gaussian tail. The same
local profile describes \(B\) in mean on
\([x_0-1,x_0+1]\). To see this, translate that annulus by
\(q/h=o(1)\). The polar Jacobian ratio is bounded and the image
lies in \(I\), controlling the original slice error. For the
change of \(F_0\) itself compare both directions through a
uniform auxiliary direction within \(1/x_0\) of the original.
Each comparison is controlled by the averaged shift estimate
with \(L=3\), since the translated angular maps at fixed radius
have inverse Jacobian bounded by two and move by \(o(1/x_0)\).

Thus the score winners have fractions at least \(.205-o(1)\).
A failed floor forces disagreement with \(F_0\) on at least
\(.005-o(1)\) of the circle, with mean score improvement at
least \(.005-o(1)\). This proves the required uniform assertions
by the bounded and divergent alternatives. It also shows that
the failed radii have length \(o(1)\) on each such unit scaled
band uniformly at diverging radii. Hence \(\Delta=o(1)\):
on bounded scaled intervals use local convergence, and on
the rest sum the uniform length bound times \(h\sup_R R e^{-R^2/2}\)
over at most \(16/h+2\) bands.

The linear improvement is integrated with the shifted density,
uniformly \(1+o(1)\) relative to the original on \(R\le16\).
The quadratic Mehler term is nonnegative. This proves the first
line of (8). The other bounds follow from the density ratio,
the raw tie, and balance of \(A\), using total variation
\(O(u)\) for translation of the marginal.

## AT6. The signed translation and conclusion

For \(C\) let \(E,J\) be as in AT1. If \(u=0\), (3) and (8)
give the conclusion at once since \(h^2|\eta_C|^2=o(\Delta)\)
(with zero cost for \(\Delta=0\)). Otherwise put
\(H=u^{-1/4}\), use the orientation in (7), and write
\[
 b=h/(1+r),\quad Wv=\sum_i a_i v_i/\sqrt3,\quad
 m_q=\int(1_C-1_T)d\gamma_q,\quad
 d\gamma_q(X)=e^{-q\cdot X-u^2/2}d\gamma_2(X),\quad
 \mathcal B=E+hu^2+\Delta .
\]
We prove the translation formula
\[
 \begin{split}
 N(C^{-q})-N(T^{-q})={}&N(C)-N(T)+4\phi_0 b q\cdot W m_q\\
 &+O_{\rm loc}+o(\mathcal B),\\
 |O_{\rm loc}|&\le .02h^2 J+.033bu^2,\qquad
 \phi_0=1/\sqrt{2\pi}.                                      \tag{9}
 \end{split}
\]

The joint density multiplier is
\(\exp[-u^2/(1+r)]\exp(w)\) with
\(w=-q\cdot(R\theta+S\varphi)/(1+r)\).
Work first without the constant prefactor. Truncating either
physical radius at \(H\) in the following expansions costs
\(o(hu^2)\) by Gaussian marginal tails, also for the tilted
law, since \(u=o(h)\). This includes the linear differentials:
the normalized angular kernels have bounded absolute integrals
at each endpoint and the width increments are bounded.

Apply (6) to \(w\) for the kernel with one subtracted, and to
\(e^w-1-w\), of angular \(C^2\) norm \(O(u^2(R+S)^2)\)
on the truncated square. The cost beyond the linear width
differential is at most
\[
 C\big[uH E+uh G_*+hu^2\sqrt{G_*}\big]=o(\mathcal B).
\]
Indeed for \(j=1,2\),
\(\mathbb E[(R+S)^j\tau\mid x]\lesssim h^j(1+x)^{j-1}\chi\).
For \(x\le1\) use \(\tau\le a\) and bounded conditional moments.
For \(x>1\) split at \(y=x/2\), using the normal tail below
and \(\tau\lesssim1/x\) above. Use Cauchy–Schwarz for the
square root term and the bounded second moment of \(h+R\).
For the little-oh estimate (7)–(8) give
\(uh G_*\lesssim (u/h+uH)E+uh(u+\Delta)^2=o(\mathcal B)\).
Use \(hu^2\sqrt{G_*}\le\sqrt{uh G_*}\sqrt{hu^3}\).

Restore the constant kernel, of measure \(h^2d\nu d\nu\) times
angular probabilities. In the linear term the error beyond
the differential is \(O(uh^3|\eta_C|)\), since the bilinear
term factors into a first moment of \(1_C-1_T\) and its
\(\nu\)-mean, and the first variation against \(T\) depends
only on the widths by the zero sum. This is \(o(\mathcal B)\)
by (8). The higher terms cost at most
\[
 C u^2 h^4\int_{R\le H}(1+x^2)\sqrt g\,d\nu
       \lesssim u^2h^3\sqrt{G_*}=o(\mathcal B)
\]
apart from tails, by the density ratio and
\(\int(1+x^2)^2d\nu/\chi<\infty\).

The integrated linear differential for the full kernel is
\[
 4\phi_0 b\,q\cdot W\int H_0(rx)z(x)d\mu ,
\]
where \(H_0\) denotes \(H\) of [PN5](THREE_CELL_POLYNOMIAL_NEIGHBORHOOD.md).
Indeed at each ray the cut variation for a transfer from \(i\)
to \(j\) is twice the old minus new score, summed using symmetry
of the two radial variables. The zero-shift contrast vanishes
there, so differentiating the marginal gives zero. The conditional
mean argument shifts by \(-bq\), and the gradient of the old
minus new contrast is \(2\phi_0 H_0(rx)(a_i-a_j)/\sqrt3\).
This also computes the differential by integrating the pair
derivatives, justified by the absolute endpoint bounds above.
Replacing \(H_0\) by one costs \(O_{\rm loc}\) by PN5 (13),
using \(1-H_0(rx)\le e^{-r^2x^2/2}/4\) and
\(\|W\|=1/\sqrt2\).

Replacing \(m_0\) by \(m_q\) costs \(O(bu^2\sqrt{G_*})\)
apart from tails: use the angular disagreement bound and
Cauchy–Schwarz against \((1+R)e^{uR}/\sqrt\chi\) in the radial
law. Finally the constant prefactor changes the baseline by
\(O(u^2(E+h^2|\eta_C|^2))\) and the main linear term by
\(O(bu^3)\), both negligible. This proves (9).

The balance calculation [PN5 (14)](THREE_CELL_POLYNOMIAL_NEIGHBORHOOD.md)
gives
\[
 N(T^{-q})-N(T)+4\phi_0 b q\cdot Wm_q
                  \ge .21bu^2-O(bu\Delta)
\]
by using \(B\) first, then (8). Combining (3), (8) and (9),
\[
 N(A)-N(T)\ge E-.02h^2J+.177bu^2+c\Delta-o(\mathcal B).
\]
This is strictly positive for nonzero \(\mathcal B\) eventually.
If \(E=\Delta=u=0\), then \(J=0\) and equality forces a common
tripod by OWC1. This contradicts the proposed sequence and proves
the band theorem.

The comparison uses balance only in the translation argument.
It gives no numerical value of \(\epsilon\) or \(M\). To remove
(1) one must still control a raw score imbalance or a loss of
width on a band. The proof does not show that either is small
for an unrestricted maximizer.
