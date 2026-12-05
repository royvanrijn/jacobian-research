# Finite cut and conical entry from the dilation energy

Let \(A\) be an actual ordinary balanced planar three-cell maximizing
partition at \(0<r<1\). Write \(t=|x|\), let \(N_e\) be the regular
unit normal on tag \(e\), \(b_e(x)=x\cdot N_e(x)\), and let \(a_e>0\)
be the magnitude of the stationary pair-score gradient. Use
\[
 {\cal A}_b=\sum_e\int a_e b_e^2\,d\nu_e,\qquad
 {\cal W}=\sum_e\int a_e^{-1}\,d\nu_e<1/r.
\]
Here \(d\nu_e=\phi_2\,d\mathcal H^1|_{\Sigma_e}\).
The reciprocal-gradient bound is (IB1). The dilation energy is
the explicit volume integral (G24).

## A conical copy of one finite cut

At a fixed radius \(c>0\), let \(B_c\) be the conical partition
obtained by extending the exterior circular trace of \(A\) on
\(|x|=c\) along every ray. This is an ordinary partition and
need not be balanced. Then
\[
 d(A,B_c)\le
 \frac{\max(1,e^{c^2/2}-1)}{c^2}\sqrt{{\cal A}_b{\cal W}} .
                                                               \tag{DC1}
\]
In particular at the Gaussian median radius \(c=\sqrt{2\log2}\),
the prefactor is \(1/(2\log2)\).

To prove (DC1), telescope the label along almost every radial
line, from the anchor \(c\). Each radial jump at \(t<c\) can
charge the radial probability \(1-e^{-t^2/2}\), and each jump
at \(t>c\) can charge the radial probability \(e^{-t^2/2}\).
A jump precisely at the anchor is charged on the inner side,
since the trace was taken from the exterior. Sum over radial
lines by coarea. Their angular projection Jacobian on the
interface is \(|N_e\cdot e_t|/t=|b_e|/t^2\), giving
\[
 d(A,B_c)\le\sum_e\int
        \frac{|b_e|}{t^2}
       \begin{cases} e^{t^2/2}-1,&t\le c,\\1,&t>c\end{cases}
           d\nu_e .
\]
The inner factor divided by \(t^2\) is increasing and the
outer factor divided by \(t^2\) is decreasing. Cauchy–Schwarz
with the reciprocal-gradient weight proves the assertion.
One can justify the radial slicing on compact punctured annuli
by the BV slicing formula, and then exhaust the punctured plane.
The \(L^1\) exterior trace on the smooth anchor circle is the
one-sided trace of the radial slices for almost every angle.
The finite-perimeter bound and the weighted dilation integral
justify the integrals also when the mismatch support is unbounded.

For \(A\) balanced, a conical copy with exactly three consecutive
positive arcs of widths \(p_i\) is within its total positive quota
error of a centered regular simplex. This quota error is at most
\(d(A,B_c)\). Indeed fix an endpoint and move the other two
endpoints to widths \(1/3\), preserving cyclic order.
The cost is at most the sum of the absolute deviations of two of
the three quotas. Choose the fixed endpoint that omits the largest
deviation in absolute value. Since three centered deviations sum
to zero, their largest absolute value equals their total positive
sum, proving the bound. Thus
\[
 d(A,\operatorname{Orb}T)\le2d(A,B_c)
\]
whenever the anchor cut has that three-arc order. For
\(c\in[1,\sqrt2]\) the prefactor in (DC1) is at most one.
On \([.90,.91]\) any such cut gives entry to the strict
\(4\cdot10^{-4}\) basin if \({\cal A}_b\le3.6\cdot10^{-8}\).
The strict reciprocal bound supplies the strictness at the stated
input endpoint.

## Sharp angular one-mode extraction for arbitrary nearby quotas

Let \(B\) be any cone partition with circular label sets \(E_i\)
and circular masses \(p_i\le1/2\). Put \(a_i=2\pi p_i\).
The integrated angular kernel in its stability is
\[
 k_r(z)=(1-r^2)\left[\frac1{1-r^2z^2}
     +\frac{rz\arccos(-rz)}{(1-r^2z^2)^{3/2}}\right],\qquad -1\le z\le1 .
\]
Indeed the radial integral after scaling the radii is
\(4(1-r^2)\int_{x,y>0}xy\,e^{-x^2-y^2+2rzxy}\,dxdy\).
Differentiate the Gaussian quadrant normalization
\(\int_{x,y>0}e^{-x^2-y^2+2cxy}\,dxdy
=\arccos(-c)/(2\sqrt{1-c^2})\), with \(c=rz\).
The kernel has positive first and second \(z\)-derivatives
by its exponential integral representation.

Let \(B^p\) be a cone with consecutive arcs of the same widths.
Write \(q_i=\sin(\pi p_i)/\pi\) and
\(m_i=\int_{E_i}e^{i\theta}\,d\theta/(2\pi)\).
Then
\[
 S_r(B^p)-S_r(B)\ge
       \sum_i\Lambda_r(p_i)(q_i^2-|m_i|^2),\qquad
 \Lambda_r(p)=
 \frac{\frac{2}{a^2}\int_0^a t k_r(\cos t)\,dt-k_r(-1)}
      {1+\frac{2}{a^2}\int_0^a t\cos t\,dt},\qquad a=2\pi p.
                                                               \tag{DC2}
\]
Each label can be compared independently, since the total
stability is a sum of same-label contributions.

For the proof for one set \(E\) of mass \(p\), write
\(F(t)=\mu(E\cap(E+t))\), \(d(t)=p-F(t)\), under circular
probability \(\mu\), and \(H(t)=\int_0^t d(u)\,du\).
The mismatch \(d(t)=\mu(E\triangle(E+t))/2\) is subadditive.
Integrating \(d(t)\le d(u)+d(t-u)\) gives \(td(t)\le2H(t)\),
so \(H(t)/t^2\) is nonincreasing. Also \(d\le p\) and
\(H(\pi)=\pi p(1-p)\) by the mean. For the matching arc,
\(H_I(t)=t^2/(4\pi)\) up to \(a\), and \(pt-\pi p^2\)
after \(a\). Hence \(G=H-H_I\ge0\), by the mean and
the upper bound on \(d\) on the tail, and by the decreasing
\(H/t^2\) on the head. In fact \(G/t^2\) is nonincreasing
on \((0,a]\), and \(G'=d-p\le0\) on \([a,\pi]\).

Write \(W(t)=k_r'(\cos t)\), a decreasing function of \(t\),
and \(\beta(dt)=\sin t\,dt\). For the template
\(G_0(t)=\min((t/a)^2,1)\), let \(\Lambda\) be the
\(\beta G_0\)-weighted mean of \(W\). On the head,
\(G-G(a)G_0=t^2 u(t)\) with \(u\ge0\) decreasing.
The weighted covariance inequality for the two decreasing
functions \(u,W\), with weight \(t^2\,d\beta\), shows this
piece has mean weight at least the head mean of \(W\),
which is at least \(\Lambda\). On the tail,
\(G(a)G_0-G=G(a)-G\) is nonnegative increasing, so its
mean weight is at most the tail mean of \(W\), which is
at most \(\Lambda\). These comparisons hold with zero
pieces by interpreting them as integral inequalities.
They imply \(\int W G\,d\beta\ge\Lambda\int G\,d\beta\).
Integrating by parts, the angular energy gap is the
first integral divided by \(\pi\), and the gap for
\(\cos t\) is the second integral divided by \(\pi\),
namely \(q^2-|m|^2\). The formula for \(\Lambda\) follows
from integrating the template by parts. This proves (DC2)
for all the stated quotas without requiring equal widths.

## Matching the three offsets

Take the equal-mass arc \(I_i\) centered in the direction
of \(m_i\), with any direction if \(m_i=0\). Write
\(s_i=\mu(E_i\triangle I_i)/2\) and \(S=\sum_i s_i\).
The sharp one-dimensional bathtub calculation gives
\[
 q_i-|m_i|\ge 2q_i(1-\cos(\pi s_i)).                         \tag{DC3}
\]
Indeed choose the removed mass \(s_i\) from the two
inner strips closest to the arc endpoints, and choose
the added mass from the adjacent outer strips. Integrate
the cosine over these four strips, each with angular
width \(\pi s_i\) on a given side of the corresponding
boundary. This yields the displayed loss, and any other
choices have at least this loss by monotonicity of cosine
with angular distance from the arc center.

If \(|p_i-1/3|\le1/27400\) and \(S\le3/100\), then
\[
 \inf_{\text{rotation and cyclic order}} d(B,B^p)\le2S.
                                                               \tag{DC4}
\]
For each pair \(i,j\), \(o_{ij}=\mu(I_i\cap I_j)\le s_i+s_j\)
by the disjointness of \(E_i,E_j\). Hence center distances
are at least \(\pi(p_i+p_j)-2\pi(s_i+s_j)>\pi/2\).
The containment case gives overlap \(\min(p_i,p_j)\)
and is already ruled out by the same upper bound.
The three successive center gaps \(g_j\) in circular order
therefore lie in \((\pi/2,\pi)\), and the fitted arcs
have no common triple overlap. The desired adjacent center
gaps of consecutive arcs of those widths are
\(d_j=\pi(p_j+p_{j+1})\) in that circular order.
The overlap sum is exactly
\[
              P=(2\pi)^{-1}\sum_j(d_j-g_j)_+\le S.
\]
For the last inequality, at almost every overlap point
at least one of the two arc memberships is missing in
its own actual set. The three overlaps are disjoint up
to null sets, so the total missing memberships pay \(P\).
The actual and desired triples of centers differ by
three phases whose successive differences are \(g_j-d_j\).
Rotate the desired triple by the median of those phases.
The sum of absolute shifts then equals their range,
\(\max_j |g_j-d_j|\). Since three successive deviations
sum to zero, this maximum is their total positive sum,
namely \(2\pi P\). The arc mismatch charged by these shifts
is at most \(P\), and the starting assignment is within
\(S\) of the three overlapping arcs in the summed
indicator distance divided by two. This yields (DC4).

## A three-arc trace from coarse proximity

Suppose \(r\in[.90,.91]\) and
\(d(A,T)\le77/2000=.0385\) for the labeled centered simplex.
Then some radius in \([1,\sqrt2]\) has three consecutive arcs.
In fact the score-winner trace at radius one has this form.

Write \(h=\sqrt{1-r^2}\), and use
\(c_-=(.90)/\sqrt{1-.90^2}\), \(c_+=(.91)/\sqrt{1-.91^2}\)
as lower and upper bounds on \(r/h\).
The quota endpoint bounds (PE2) and (PE6) give
\[
 \operatorname{osc}\beta\le
        \frac{5}{4\pi}\arccos r-\frac{1-r}{2}<.14 .
\]
They also give \(U_i>1/4\) on the winning set of any label \(i\).
For \(|x|=1\), the Gaussian-relative Mehler kernel has supremum
\(e^{1/2}/h^2<9.6\). The mass that leaves label \(i\) equals
the mass gained by that label, and the sum of the three gained
masses is \(d(A,T)\). Each gain is at most \(d(A,T)/2\),
because it can come only from the other two labels.
Consequently the error in any single label score is at most
\(9.6d(A,T)/2\), and the error in a pair score is at most
\(9.6d(A,T)\).
For a unit direction \(v\perp x\), the supremum of
\(|\partial_v M_r(x,y)|\) is at most \(h^{-3}\).
Center the kernel at \(x/r\) and use
\(\sup_t |t|e^{-t^2/2}=e^{-1/2}\).
Thus the pair derivative error is at most \(2d(A,T)h^{-3}\).

Around a reference ray take the window \(|t|\le t_0=9/25\)
on the circle, where \(x=su+tn\), \(u\) is the outward
tangent, \(n\) the upper-label normal, and \(s>0\). Put
\(s_0=\sqrt{1-t_0^2}\). The reference spectator cone lies
in the nonpositive longitudinal halfplane, so its score
is at most \(\overline\Phi(c_-s_0)\). The actual spectator
score is below \(1/4\), since
\(\overline\Phi(c_-s_0)+9.6(.0385)/2<1/4\).
It cannot win in the window.

The reference adjacent pair contrast is the smoothed function
\(\operatorname{sgn}(y_n)1_{\{y_u>-|y_n|/\sqrt3\}}\).
For each fixed source \(y_u\) this function is nondecreasing
in \(y_n\), and on \(y_u>0\) it is the binary sign.
Consequently its smoothed normal derivative is at least
\(2(r/h)\phi(rt/h)\Phi(rs/h)\). For fixed \(y_n\),
the longitudinal derivative of the smoothed function has absolute
value at most \((r/h)\phi(rs/h)\), since the longitudinal threshold
is nonpositive. In the positive angular direction \(v=-t u+sn\)
the resulting reference derivative is at least
\[
  2s_0c_-\phi(c_-t_0)\Phi(c_-s_0)-t_0c_+\phi(c_-s_0).
\]
Here \(a\phi(at_0)\) increases through \(a=c_+\), since \(c_+t_0<1\).
The directed constants show that after the pair derivative error,
the margin remains greater than \(1/250\).

Off the three windows the reference label has inward normal
distances at least \(t_0\) from both supporting lines and
at least \(\sqrt3/2\) from one of them. Its conditional
score beats either rival by at least
\[
              2\Phi(c_-t_0)-1-\overline\Phi(c_-\sqrt3/2).
\]
Apply the Gaussian halfspace bound to the rival and the union
bound to the inequalities defining the reference cone.
The directed comparison gives a margin greater than
\(K_* d(A,T)+P_*\), with the sharper bounds
\(K_*=e^{1/2}/(1-.91^2)\) and
\(P_*=5\arccos(.90)/(4\pi)-.09/2\) on the kernel supremum and price oscillation.
Therefore the actual strict winners are the reference pure
labels off the windows, including their end sections. Each
window contains exactly one active pair crossing by strict
angular monotonicity. The inequalities persist on nearby
circles by compactness and smoothness of the scores. One can
thus choose a radius just above one that is also a regular
radius for the BV traces used in (DC1).
[Quota endpoint estimates](THREE_CELL_ORDINARY_OUTWARD_LIMIT.md#price-bounds-from-the-quota-endpoints)

## Explicit chart-free conditional entry on \([.90,.91]\)

For every balanced planar maximizer on this band,
\[
                     {\cal A}_b\le 23\cdot10^{-10}
              \quad\Longrightarrow\quad A\in\operatorname{Orb}T . \tag{DC5}
\]
Use the median angular trace \(B\) from (DC1) and set
\(\kappa=1/27400\). Then \(d(A,B)<\kappa\) since
\(\sqrt{23\cdot10^{-10}/.90}/(2\log2)<\kappa\).
In particular \(|p_i-1/3|<\kappa\). The total positive
quota error is at most \(\kappa\).
Rebalancing a consecutive cone of those widths costs
at most \(\kappa\), by the finite-cut argument in (DC1).

For a consecutive arc of mass \(p\), its exact stability has
second derivative \(2k_r(\cos(2\pi p))\) with respect to \(p\).
Differentiate its triangular agreement profile to see this.
On the stated quota cube it is at most \(2k_r(0)\le .38\).
The linear terms cancel about \(p=1/3\), and
\(\sum_i(p_i-1/3)^2\le2\kappa^2\).
Consequently the width cost and the endpoint mismatch bound give
\[
                   S_r(B^p)-S_r(B)\le 2\kappa + .38\kappa^2 ,
\]
using \(S_r(A)\ge S_r(T)\).

A directed enclosure of (DC2) gives
\(\Lambda_r(p_i)>.402\) on this whole band and quota cube.
For all possible \(s_i\le p_i\), (DC3) gives
\(q_i^2-|m_i|^2\ge .67s_i^2\). Use
\(1-\cos x\ge x^2/2-x^4/24\) and
\(\sin^2(\pi p_i)>.7498\) on the quota cube.
This coarse bound implies \(S<3/100\).
For \(s_i\le3/100\), put \(z=\pi s_i\).
The sharper coefficient then follows from
\[
 q_i^2-|m_i|^2\ge 4q_i^2\cos(z)(1-\cos z)\ge1.49s_i^2 .
\]
Indeed \(4\cos z(1-\cos z)
\ge 2z^2(1-z^2/2)(1-z^2/12)\) on this range.
Combine (DC1), (DC2), and (DC4) to get
\[
 d(A,\operatorname{Orb}T)
    \le 2\kappa+2\sqrt{\frac{3(2\kappa+.38\kappa^2)}{.402(1.49)}}
    < .0385 .
\]
The three-arc trace just proved now supplies a pivot in
\([1,\sqrt2]\) for (DC1). With this pivot, the distance is at
most \(2\sqrt{23\cdot10^{-10}/.90}<.000102\).
This is strictly inside the verified \(4\cdot10^{-4}\) basin on
the full band. Thus all maximizers in the stated dilation range
are the simplex. To establish unconditional coverage by this route
one must derive the dilation bound for arbitrary maximizers or
exclude the complement of the range separately.
[Strict local basin on \([.90,.91]\)](THREE_CELL_LARGER_WINNER_BASIN.md)

The [directed scalar replay](check_three_cell_dilation_conical_entry.py)
uses 100-bit Arb balls, 128 compact rate slabs, and 2048 right
endpoint panels in \(u=t/a\). Monotonicity of \(k_r(\cos(au))\)
in both \(a,u\) puts the minimum of each weighted \(2u\,du\)
term at the upper quota and right panel endpoint. Every rate is
enclosed throughout its slab.

## A volume probe for the dilation cap

The cap in (DC5) can be tested using a polynomial of two
standard Gaussian vectors. Let \(X,Y\) be the original
planar correlated Gaussian pair. Put
\[
 Z=\frac{X+Y}{\sqrt{2(1+r)}},\qquad
 W=\frac{X-Y}{\sqrt{2(1-r)}},\qquad
 U=|Z|^2,\quad V=|W|^2,\quad C=Z\cdot W .
\]
Then \(Z,W\) are independent. At an actual maximizer the
dilation energy is exactly
\[
 {\cal A}_b=\mathbb E\left[1_{\{A(X)=A(Y)\}}
 \left\{
   \frac{r^2}{2(1-r^2)}
        \big[(1+r)U+(1-r)V-2C^2\big]
   +\frac r4(U^2-V^2)-\frac{3r}{2}(U-V)
 \right\}\right].                                               \tag{DC6}
\]
To derive it, apply the divergence identity (G24) with
the field \(x\). For a kernel summand, set
\(L_x=x\cdot\nabla_x\log M_r(x,y)\).
Then
\[
 L_x=\frac{r x\cdot y-r^2|x|^2}{1-r^2},\qquad
 x\cdot\nabla L_x=L_x-\frac{r^2|x|^2}{1-r^2}.
\]
Thus the volume integrand of (G24), divided by the pair density, is
\(r^2|x|^2/(1-r^2)-(3-|x|^2)L_x-L_x^2\).
Under the midpoint and difference change of coordinates,
\[
 |X|^2=\frac{(1+r)U+(1-r)V}{2}+hC,\qquad
 L_X=\frac r2(U-V)-\frac{r^2}{h}C .
\]
Swapping \(X,Y\) reverses \(C\) and leaves \(U,V\) fixed.
Average the two integrands to obtain (DC6).
The polynomial is integrable against the joint Gaussian
density, so this step uses the same Gaussian exhaustion
as (G24). The probe uses the same agreement function as
the stability and correlation derivative. An upper
estimate for it on arbitrary actual maximizers is still
needed to cover the full correlation band by (DC5).
[Volume divergence identity](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#a-uniform-gap-from-conical-geometry)
