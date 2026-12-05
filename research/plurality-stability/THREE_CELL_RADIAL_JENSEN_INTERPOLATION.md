# Positive radial interpolation for aligned arc comparisons

A finite radial comparison can retain the exact angle kernel and a
single three-label width vector at each node. Separate concavity of
the angular pairing lets us average arbitrary widths against
nonnegative interpolation weights. The resulting comparison keeps
all three Gaussian quotas and has an explicit error of second order
in the radial mesh width. The same discretization applies to each
individual stability bound used to restrict actual maximizers.

At \(r\in[.949996,.950004]\), the method proves a strict exclusion
specified by weighted width means around the supplied adverse
48-annulus profile. The widths within each averaging interval can
oscillate arbitrarily. Widths outside the radial cutoff are unrestricted.

## Positive interpolation and separate concavity

Use \(x=\sqrt t\), \(d\mu(x)=2x e^{-x^2}\,dx\), and uniform
angular probability measure \(d\sigma(\theta)\). Put
\(d=1-r^2\), \(\kappa=r^2/d\), and \(q=2r/d\). The polar
Mehler density relative to \(d\mu(x)d\mu(y)d\sigma(\theta)\) is
\[
 K(x,y,\theta)=d^{-1}
       \exp\big(-\kappa(x^2+y^2)+qxy\cos\theta\big).
\]
Choose a finite mesh of \([0,T]\) of maximum length \(h\).
On each mesh interval use the two affine endpoint weights.
Regard the endpoint copies from different intervals as separate
nodes even if the radii agree. Let \(\psi_a\) be these nonnegative
weights extended by zero off their intervals and include
\(\psi_\infty=1_{(T,\infty)}\). The weights sum to one almost
everywhere. Set \(\omega_a=\int\psi_a\,d\mu\) and let \(x_a\)
be the endpoint attached to node \(a\). Define the angular
node kernels \(k_{ab}(\theta)=K(x_a,x_b,\theta)\), setting
\(k_{\infty,b}=k_{a,\infty}=0\). The interpolated density is
\(\widehat K=\sum_{ab}\psi_a(x)\psi_b(y)k_{ab}(\theta)\).

For an even angular kernel \(k\) that increases with \(\cos\theta\),
the pairing \(L_k(u,v)\) of two centered arcs of widths \(u,v\)
has the primitive representation
\[
 L_k(u,v)=\frac{F(u+v)-F(u-v)}2,\qquad
 F''(s)=k(\pi s),\quad F(0)=F'(0)=0.
\]
Both factors use normalized angular measure. This is the same
two-arc identity as in the
[sharp pair comparison](THREE_CELL_SHARP_ALIGNED_PAIR.md).
Since
\(\cos(\pi(u+v))-\cos(\pi(u-v))=-2\sin(\pi u)\sin(\pi v)\le0\),
\(L_k\) is concave in each argument separately.
For \(k\ge0\), its mixed derivative belongs to \([0,k(0)]\).

For every balanced width profile \(p\), define the finite widths
\(u_a=\omega_a^{-1}\int\psi_a p\,d\mu\).
They lie in the same three-label simplex and satisfy
\(\sum_a\omega_a u_a=(1,1,1)/3\) exactly.
Successive Jensen inequalities in \(x,y\) show that the
stability for \(\widehat K\) is at most
\[
 {\cal S}(u)=\sum_i {\cal S}_i(u),\qquad
 {\cal S}_i(u)=\sum_{ab}\omega_a\omega_b L_{k_{ab}}(u_{a,i},u_{b,i}).
 \tag{JI1}
\]
The individual inequalities hold with the same \(u_a\).
The arcs can overlap between labels. Their total same-label
overlap at any angular shift is bounded by
\(\sum_i\min(p_i(x),p_i(y))\le1\).
Consequently an \(L^1\) kernel error \(E\) gives
\[
 S_r^{\rm arc}(p)\le {\cal S}(u)+E,\qquad
 S_{r,i}^{\rm arc}(p)\le {\cal S}_i(u)+E .
 \tag{JI2}
\]
Circular rearrangement supplies the same upper bounds for actual
partitions of these widths.

## Explicit kernel error

On a mesh interval \([l,u]\), the error of linear interpolation
is dominated pointwise by the Dirichlet Green integral of the
absolute second derivative. For \(s\in[l,u]\), the integral of the
Green kernel against the linear density \(x\,dx\) is
\((s-l)(u-s)(s+l+u)/6\), obtained by solving the corresponding
second-order Dirichlet equation. Dividing by \(s\) gives a maximum
at most \((u-l)^2/6\). To check this, put \(v=s-l\) and \(b=u-l\).
The expression is
\(v(b-v)/2+v(b-v)(b-2v)/(6s)\). If \(v\le b/2\), use \(v/s\le1\)
in the second term. If \(v\ge b/2\), discard it.
The factor \(e^{-x^2}/e^{-s^2}\) is at most \(e^{2Th}\).
Thus the \(L^1(d\mu)\) interpolation error on each interval is
at most \(g\int|f''|\,d\mu\), where \(g=h^2 e^{2Th}/6\).

For the tensor interpolation, the two single-coordinate errors
and their product are bounded by \(g\) times each pure second
derivative and \(g^2\) times the mixed fourth derivative in \(L^1\).
This follows by applying the two Green integrals in succession.
Under the true joint density \(K\), write \(A=\partial_x\log K\),
\(B=\partial_y\log K\) and \(C=q\cos\theta\).
Both \(A\) and \(B\) have normalized marginal distributions
\(A/\sqrt{2\kappa},B/\sqrt{2\kappa}\sim N(0,1)\).
For \(A\), condition on the first Gaussian sample \(X\) and take
the component of the Gaussian residual of the second sample in the
direction of \(X\). The other equality is symmetric.
Therefore the pure second-derivative \(L^1\) bound is exactly
\(8\kappa\phi(1)\), using \(\mathbb E|Z^2-1|=4\phi(1)\).
For the mixed derivative use
\[
 \frac{\partial_x^2\partial_y^2 K}{K}
   =(A^2-2\kappa)(B^2-2\kappa)+4ABC+2C^2 .
\]
Cauchy–Schwarz and \(|C|\le q\) bound its absolute expectation by
\(8\kappa^2+8\kappa q+2q^2=2(2\kappa+q)^2\).
Outside the retained square the true density has total mass at
most \(2e^{-T^2}\), by the two Gaussian radial marginals. Thus
\[
 E=2e^{-T^2}+16g\kappa\phi(1)+2g^2(2\kappa+q)^2              \tag{JI3}
\]
is an explicit error for (JI2).

A zero-angle bound also follows from the same interpolation
inequality, omitting the angular integral. The density
\(K(x,y,0)d\mu(x)d\mu(y)\) is \(4\pi xy/\sqrt d\) times the
two-dimensional centered Gaussian density with variances \(1/2\)
and correlation \(r\), restricted to the positive quadrant.
In the full Gaussian law at this angle, the normalized score
derivatives \(A,B\) again have standard normal marginals.
The inequalities \(\|xy\|_2<1\),
\(\|Z^2-1\|_4=60^{1/4}\) and \(\|Z\|_4=3^{1/4}\)
give the mixed fourth-derivative bound
\(4\pi(32\kappa^2+16\kappa q+2q^2)/\sqrt d\).
For a pure second derivative, use
\(\|xy\|_2\le\sqrt3/2\), yielding \(4\pi\sqrt6\kappa/\sqrt d\).
With the exact quadrant integral at zero angle, this gives
\[
 J_0:=\sum_{ab}\omega_a\omega_b k_{ab}(0)
 \le 1+\frac{r\arccos(-r)}{\sqrt d}
     + \frac{8g\pi\sqrt6\kappa}{\sqrt d}
     + \frac{4g^2\pi}{\sqrt d}(32\kappa^2+16\kappa q+2q^2).
 \tag{JI4}
\]
The untruncated exact integral at zero angle is \(J_r(1)\)
from the [split calculation](THREE_CELL_FIXED_AXIS_SPLIT.md).

## Finite outer certificates

An actual maximizer must satisfy the individual stability floors
from [the per-label energy comparison](THREE_CELL_RADIAL_FLUX_IMPURITY.md).
By (JI2) these remain necessary for \({\cal S}_i(u)\) after
subtracting \(E\) from each floor. The radial quadratic test (RI8)
also transports directly. Its norm term decreases under the
averages by Jensen, and the radial pairing of \(p_i-1/3\) with
itself using \(\widehat K\) is exactly the nodal radial quadratic.
The replacement costs at most \(4E/9\).
Linear probes can be approximated in \(L^1(d\mu)\) by their
interpolated averages. The weighted nodal probe
\(\sum_a u_a\int\psi_a(x)\varphi(x)\,d\mu(x)\) then has a
uniform error tending to zero under compact refinement and
exhaustion.

The approximation also has a converse useful for finite searches.
For any nodal assignment \(u_a\) with the quotas, set
\(p(x)=\sum_a\psi_a(x)u_a\), which has exactly the same quotas and
interpolated probe. Separate concavity now gives
\[
 S_{r,i}^{\rm arc}(p)\ge{\cal S}_i(u)-\Lambda_{\cal P},
 \qquad
 \Lambda_{\cal P}=\iint\!\int\!
 \sum_{a,b}\psi_a(x)\psi_b(y)|K(x,y,\theta)-k_{ab}(\theta)|
                  \,d\sigma(\theta)d\mu(x)d\mu(y).
\]
The same bound with a single error applies to the sum of the label
energies. For fixed \(T\), the retained-square term in
\(\Lambda_{\cal P}\) tends to zero by uniform continuity, and the
omitted conditional mass is at most \(2e^{-T^2}\).
Thus the finite outer model converges as the
mesh is refined and exhausted. In particular the aligned
stabilities are weakly upper semicontinuous in bounded width
profiles. To see it, first use the continuous finite upper bounds
in (JI2), then reconstruct the node averages of a fixed profile.
That reconstruction converges strongly in \(L^1\) by approximation
by continuous widths, and the two bounds recover the exact value.

On a box of node widths, bound \(F(u+v)\) above by its secant and
retain \(-F(u-v)\) in the upper comparison. This gives concave
upper bounds for the objective and each individual stability.
Supporting tangents to \(F\) then give valid affine upper bounds
within the box. Volume and probe prices can maximize those
affine bounds over the shared node simplexes. The error of these
width secants and tangents vanishes under refinement.
This supplies a finite verification route on an outer projection
region with a strict aligned gap. Its use through a middle band
requires the sign of the constrained outer comparison on that
band.

## Transporting angular compatibility through the averaging

The node widths may be close even when many of the original
pairs lie outside the sharp cap regime. The Jensen slack pays
for this loss, so a finite outer bound can still charge an
explicit angular penalty from the node means alone.

For a node kernel \(k(\theta)=A e^{a\cos\theta}\), \(A\ge0\), let
\(U,V\) be the random width vectors of the two independently sampled
radii under their respective normalized basis weights. Put
\(u=\mathbb EU\), \(v=\mathbb EV\). Choose \(0<m\le1/3\) and
\(0<c\le m/18\) for which
\[
  \min_i\{u_i,v_i\}\ge m,\qquad
  \operatorname{osc}(u-v)\le c/2 .
\]
Define
\[
\begin{aligned}
 \tau&=\min(m/2,c/8),\\
 J&=\frac{A}{2}(\tau-\tau^2/2)e^{a\cos(\pi c/2)}
      \bigl(1-e^{-2a\sin(\pi m/2)\sin(\pi m)}\bigr),\\
 H&=\frac{A}{12}
    \bigl(e^{a\cos(2\pi c)}-e^{a\cos(4\pi c)}\bigr).
\end{aligned}
\]
For the actual circle partitions at the sampled radii, their expected
agreement with this node kernel is at most
\[
 \sum_i L_k(u_i,v_i)
       -\frac12\min(H,3J/38)\,|u-v|^2 .                     \tag{JI6}
\]
There are no restrictions on the width oscillations inside the node
weights. Multiplication by \(\omega_a\omega_b\) and summation over
the nodes give a valid finite upper bound after adding \(E\) from
(JI3). Use zero deduction on pairs without a certified \(m,c\).
The unchanged upper bounds (JI2) still impose the individual
stability floors. In a box search one can use fixed \(m,c\) and lower
enclose the coefficient throughout each box.

To prove (JI6), let
\(D=|u-v|\) and
\(W=\mathbb E|U-u|^2+\mathbb E|V-v|^2\).
The second derivative of \(L_k\) in its first width at \((x,y)\) is
\[
 -\frac{A}{2}e^{a\cos(\pi(x-y))}
      \bigl(1-e^{-2a\sin(\pi x)\sin(\pi y)}\bigr).
\]
In Taylor's formula from \((u_i,v_i)\) to \((U_i,v_i)\), the part
\(0\le s\le\tau\) of the interpolation path has
\(m/2\le u_i+s(U_i-u_i)\le1-m/2\).
Since \(u-v\) has sum zero, \(|u_i-v_i|\le c/3\), so the
difference in the two widths on this path is at most \(c/2\).
The remainder after \(s=\tau\) has the favorable sign.
The Taylor integral on this first segment therefore pays at least
\(J\mathbb E(U_i-u_i)^2\) of Jensen slack when the second width
has already been averaged. The opposite order pays at least
\(J\mathbb E(V_i-v_i)^2\).
The other Jensen step in each order has nonnegative slack by
separate concavity. Averaging the two bounds and summing gives a total
Jensen slack of at least \(JW/2\).

Let \(G\) be the event that
\(\max(|U-u|_\infty,|V-v|_\infty)\le c/8\).
On \(G\), \(\operatorname{osc}(U-V)\le c\) and both width floors
are at least \(m-c/8\ge17c\). Apply
[(CA1)](THREE_CELL_CAP_ACTION.md) with \(b=\theta=1/3\)
and all cap radii in \([c,2c]\). Its layer-cake deduction is
at least \(H |U-V|^2\). Outside \(G\) use the ordinary
aligned-arc bound. Markov's inequality gives
\(\mathbb P(G^c)\le64W/c^2\). Since \(D^2\le c^2/6\) for the
centered three-vector \(u-v\), the inequality
\(D^2\le2|U-V|^2+2|(U-V)-(u-v)|^2\) on \(G\) gives
\[
 \mathbb E[|U-V|^2 1_G]\ge\frac{D^2}{2}-\frac{19}{3}W .
\]
Here the expectation of the squared centered difference is \(W\)
by independence. Retain the fraction of the cap coefficient equal
to \(\min(H,3J/38)\). The negative term in \(W\) is then absorbed
by \(JW/2\), leaving exactly (JI6).

The preceding use of Markov's inequality can be sharpened
when the means are very close. Suppose a cap argument gives loss
\(H|U-V|^2\) whenever both width vectors lie within \(\epsilon>0\)
in maximum norm of their own means. Retain the same Jensen
coefficient \(J\), independent of this choice of cap interval.
For \(D>0\), put \(B=D^2/\epsilon^2+2D/\epsilon\).
The deduction in (JI6) can be replaced by
\[
             \min\bigl(H,J/(2B)\bigr)D^2 .                   \tag{JI7}
\]
To see this, set \(\zeta=U-V-(u-v)\) and let \(G\) be the
event of the two \(\epsilon\)-bounds. Then
\(\mathbb E\zeta=0\),
\(\mathbb E|\zeta|^2=W\), and \(\mathbb P(G^c)\le W/\epsilon^2\).
Consequently
\[
 \mathbb E[|U-V|^2 1_G]\ge
      D^2(1-\mathbb P(G^c))-2D\sqrt{W\mathbb P(G^c)}
      \ge D^2-BW .
\]
Use the fraction of \(H\) in (JI7) and absorb \(BW\) by the
Jensen slack. The deduction at \(D=0\) is zero.
In particular (JI7) uses the **full** coefficient \(H\) if
\(B\le J/(2H)\) when \(H>0\).

For node means tending to the balanced widths, apply
[(AC1)](THREE_CELL_SHARP_CAP_COMPATIBILITY.md) on any fixed cap
range \([c_-,c_+]\subset(0,1/3)\).
For means sufficiently close to \((1,1,1)/3\) one positive
\(\epsilon\) works on the whole cap range. For a fixed node
kernel with \(Aa>0\), the Jensen coefficient \(J\) can be
kept fixed and positive in that neighborhood. Thus the
whole cap coefficient passes to the means once \(D\) is small
enough. Sending the cap endpoints to \(0,1/3\) gives the
limiting coefficient
\(A(e^a-e^{-a/2})/12\), the exact quadratic compatibility
loss of the consecutive-arc comparison. The limiting
statement is for the finite interpolated kernel. The additive
kernel error in (JI3) still has to be paid when using it for
an absolute comparison with the true kernel.

## A finite entry test for the relative local comparison

The same Jensen slack lets node means detect entry into a
radial \(L^2\) basin. For a fixed local comparison radius
\(\varepsilon>0\) in **squared** radial \(L^2\), choose a window
\([l,T_0]\) with \(l>0\) and
\(\frac23\mu([l,T_0]^c)<\varepsilon/3\).
Include its endpoints in the radial mesh and take \(T>T_0\).
Let \(\mathcal A\) be the nodes with supports in \([l,T_0]\)
and \(\Omega=\sum_{a\in\mathcal A}\omega_a\).
Fix a compact correlation band in \((0,1)\). For all positive
node kernels on \(\mathcal A^2\), the Jensen coefficient \(J\)
in (JI6) has a common lower bound \(J_*>0\) whenever the node
means are sufficiently close to \(b=(1,1,1)/3\).
For example choose \(m=1/4,\ c=1/100\) in (JI6) and use the
minimum of the kernel scale \(A\) and exponent \(a\) over the
fixed correlation band and \([l,T_0]^2\).

Let \(W_a=\omega_a^{-1}\int\psi_a(x)|p(x)-u_a|^2\,d\mu(x)\).
The proof of (JI6), retaining only the Jensen slack on
\(\mathcal A^2\), gives
\[
 S_r(A)\le {\cal S}(u)+E-J_*\Omega
                                   \sum_{a\in\mathcal A}\omega_a W_a.
\]
The two ordered contributions \(W_a,W_b\) cancel the factor
\(1/2\) in the pair slack. Also \({\cal S}(b)\le S_r(T)+E\).
Thus if \(S_r(A)\ge S_r(T)\),
\[
 \int|p-b|^2\,d\mu
 \le \frac23\mu([l,T_0]^c)
    +\sum_{a\in\mathcal A}\omega_a|u_a-b|^2
    +\frac{2E+{\cal S}(u)-{\cal S}(b)}{J_*\Omega}.             \tag{JI8}
\]
The moment decomposition uses the node means exactly and
the true width squared distance is at most \(2/3\) outside the
window. All constants in (JI8) refer to the same candidate.

Choose \(T\) and then \(h\) so \(2E<J_*\Omega\varepsilon/3\).
By continuity of the finite comparison in its widths and the
correlation, sufficiently small deviations of **all** node
means, including the tail mean, make the other two variable
terms total less than \(\varepsilon/3\) after accounting for
the displayed error. This gives a finite neighborhood of the
constant node means in which every at-least-simplex
competitor enters the squared radial \(L^2\) basin.
The strict relative comparison must then be used inside the
basin. This avoids asking the absolute finite comparison to
certify a uniform deficit all the way to the constant widths.
In particular, at any fixed positive rate, a sequence with
weakly constant radial widths and stability at least the
simplex value has strongly constant radial widths in the
limit. The entry calculation alone supplies no outer cover.

## Exclusion by nodal width means near .95

Take \(p^*\) from the balanced 48-annulus
[shifted-midpoint input](three_cell_shifted_midpoint_trial.json).
Choose \(T=7/2\), any mesh of maximum length \(1/250\)
including the finite breakpoints of \(p^*\), and duplicate the
endpoint copies as above. Write \(u^*_a\) for the value of \(p^*\)
on the support of \(\psi_a\). Any balanced width profile satisfying
\[
    \max_i|u_{a,i}-u^*_{a,i}|\le 1/150
                  \qquad\text{for all finite nodes }a
 \tag{JI5}
\]
is strictly suboptimal throughout \([.949996,.950004]\).
In particular (JI5) permits arbitrary width variation inside the
averaging intervals and above the cutoff.

At \(r=.95\), the directed bounds from (JI3)–(JI4) are
\(E<.00011\) and \(J_0<9.7\).
The template has exact aligned gain less than \(-.001343\)
from the directed phase expansion of the
[linked midpoint replay](THREE_CELL_SHIFTED_MIDPOINT.md).
It is constant on each basis-weight support, so
\({\cal S}(u^*)\le S_r^{\rm arc}(p^*)+E\).

Let \(g_i(x)\) be the width derivative of the exact paired stability
at \(p^*\). Use volume prices
\(\lambda=(.0341,-.0172,-.0169)\).
The score checker proves
\(\int\operatorname{osc}_i(g_i(x)-\lambda_i)\,d\mu(x)<.0258\).
It uses the polar series through degree 330, with exact
half-integer gamma panel masses. Since
\(\partial_p a_m(p)=\cos(m\pi p)\), the absolute score coefficient
in each polar degree is at most two, and the difference of two
label scores at most four times the radial coefficient.
The residual tail uses \(b_n\le (1-r^2)(n+1)r^n\).
The retained row on each compact interval is enclosed by
the positive polar powers and the fixed signed score coefficients.

Put \(\eta=1/150\) and \(d_a=u_a-u^*_a\).
The lift \(\sum_{a\ne\infty}\psi_a(x)d_a\) has centered label sum,
maximum coordinate at most \(\eta\), and \(L^1\) label norm at most
\(2\eta\). The derivative of an arc overlap with respect to its
width at fixed shift belongs to \([0,1]\) almost everywhere.
Thus replacing the exact kernel by \(\widehat K\) in the linear
term costs at most \(4\eta E\). The linear term itself is bounded
by \(.0258\eta+e^{-T^2}\operatorname{osc}\lambda\), since the
volume price cancels up to the omitted tail node.
The quadratic remainder in \({\cal S}\) is at most \(2\eta^2J_0\).
Indeed the pure second derivatives of each arc pairing are
nonpositive and the mixed derivative is bounded by \(k_{ab}(0)\).
For centered three-vectors bounded by \(\eta\) in each
coordinate, the squared norm is at most \(2\eta^2\).
Combining these bounds with (JI2) gives the checked upper
on the gain at .95 of
\[
  -.001343+2E+\eta(.0258+4E)+e^{-T^2}\operatorname{osc}\lambda
                          +2\eta^2J_0.
\]
The derivative of the difference from simplex of the exact
aligned stability has absolute value at most \(2/[3(1-u)]\)
for \(r\le u<1\), by the nonnegative Hermite series of both
energies and their mass \(2/3\) beyond the constant.
Transport over the stated band leaves a strict deficit
greater than \(1/40000\).

[Directed interpolation and score checker](check_three_cell_radial_jensen_interpolation.py)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_radial_jensen_interpolation.py
