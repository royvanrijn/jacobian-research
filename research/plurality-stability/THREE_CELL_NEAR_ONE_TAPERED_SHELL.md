# Tapered annular gluing for the near-one comparison

The exact binary cut permits a gradual division of the
annular graph between a pinned fit and a central replacement.
A collar of length \(L\) then charges \(H^2/L\) for mismatch
height \(H\). The pressure-driven term in (WP5) can remain
in \(H\) while the gluing estimate reduces its cost.
The longer good shell below gives unrestricted three-cell
Gaussian simplex optimality and uniqueness for
\[
                   1-\tfrac12\,10^{-1636}\le\rho<1 .
                                                               \tag{TG1}
\]
The exact reflected score estimate in (TG6)–(TG8) extends this
interval to \(1-\tfrac12\,10^{-1632}\le\rho<1\). The sharp
asymptotic balanced low-influence voting bound holds throughout
the larger interval.

[Previous numerical composition](THREE_CELL_NEAR_ONE_LAUNCH_FORCE_MARGIN.md)
· [Weighted shell and pinning, WP2–WP5](THREE_CELL_NEAR_ONE_WEIGHTED_TRIPOD_PINNING.md)

## An exact split of the binary increment

Let \(F\) be even and convex, with \(F(0)=0\) and derivative
Lipschitz constant \(2\phi(0)\). This includes
\(\int_J\phi(z)(|c+z|-|z|)\,dz\) as a function of \(c\)
for any symmetric interval \(J\). Its distributional
second derivative is \(2\phi(c)1_{\{-c\in J\}}\).
Let \(g_s,g_t\) be graph heights with \(|g_s|,|g_t|\le H\).
Put \(a=\chi_s g_s-\chi_t g_t\),
\(b=(1-\chi_s)g_s-(1-\chi_t)g_t\), and \(c=g_s-g_t\).
For \(p=(\chi_s+\chi_t)/2\) and
\(\epsilon=(\chi_s-\chi_t)(g_s+g_t)/2\), convexity gives
\[
\begin{split}
 F(a)+F(b)
 &\le p F(c+\epsilon/p)+(1-p)F(c-\epsilon/(1-p))\\
 &\le F(c)+\phi(0)\epsilon^2/[p(1-p)] .
\end{split}
\tag{TG2}
\]
The two first derivatives in the last step cancel. When
\(p\) is zero or one the conclusion holds with zero error.

Take \(\chi_s=\cos^2\theta_s\), where \(\theta_s\)
increases linearly from zero to \(\pi/2\) on an interval
of length \(L\) and is constant outside. Since
\[
 (\chi_s-\chi_t)^2
 \le 4p(1-p)\sin^2(\theta_s-\theta_t),
\]
the pair error in (TG2) is at most
\(4\phi(0)H^2(\theta_s-\theta_t)^2\).
The numerator is
\(\sin^2(\theta_s+\theta_t)\sin^2(\theta_s-\theta_t)\)
and the denominator \(4p(1-p)\) is
\(1-\cos^2(\theta_s+\theta_t)\cos^2(\theta_s-\theta_t)\).
Integrate against the tangential Gaussian kernel. For
each displacement \(z\), the fundamental theorem of calculus
and Cauchy–Schwarz give
\(\int|\theta_{s+z}-\theta_s|^2\,ds\le z^2\int|\theta'|^2\).
The unit Gaussian second moment is one. The one-arm error
is therefore at most \(\pi^2\phi(0)H^2/L\).
No bound on the derivative of \(g\) enters this estimate.

## Two ordinary replacements in a common shell

Use the fitted regular tripod \(Y\) from (WP5), apex \(v\),
and candidate \(u\) in noise coordinates. Let the good
shell centered on \(p\) have middle radius \(s_*\in[R/4,2R]\)
and half-width \(W_{\rm sh}\). Assume \(|v-p|\le s_*/8\),
the three reference phases agree with \(u\) outside strips
of half-width \(0<H<R/32\) about the three outgoing portions
of the reference rays in that shell,
and the actual interfaces there are binary graphs in
the outgoing ray coordinates of \(Y\).
Choose \(D\ge1\) and \(L>8(D+H+1)\) with
\(L+10(D+H+1)<W_{\rm sh}\) and
\(1000(L+W_{\rm sh}+D+H+1)<R\).

For each ray, center its tangent taper at the intersection
of the ray with radius \(s_*\) about \(p\).
On its graph put height \(\chi_s g_s\) in \(U\) and
height \((1-\chi_s)g_s\) in \(V\). On the inner side
use \(U=u\), \(V=Y\), and on the outer side use \(U=Y\),
\(V=u\). Off the three taper rectangles, use the hard
circle \(s_*\) to choose between these two pure rules.
The rectangles have tangent interval enlarged at
both ends by \(3(D+H+1)\), and normal half-width
\(H+3(D+1)\). They belong to the good shell and are
separated by more than \(D\). The radius on a
defective fiber differs from that on the
reference ray by at most \(H\). The tangential
radial derivative on the reference ray there
exceeds \(1/2\), since \(|v-p|\le s_*/8\) and the
radius is in the good shell. The hard choice
therefore agrees with the pure taper choice
where the labels differ near the tangent sides.
On the normal sides all four partitions agree.

Let \(J_W(U)\) be the weighted relative cut of \(U\)
against \(Y\) and \(G_W(u,V)\) the weighted cut decrease
from \(u\) to \(V\), using ordered pairs with kernel
\(G(x-y)w((x+y)/2)\), where
\(w(z)=\exp(-\nu\cdot z-\eta|z|^2)\), \(\eta>0\).
All coordinates in this kernel are measured from \(v\).
Both \(U\ne Y\) and \(V\ne u\) are supported in
\(B_{3R}(v)\) and have the same area \(m\). On
each tapered fiber their lengths are both \(\chi_s |g_s|\).
The inner region contributes the same area to both.

Suppose \(\sup w\le2\) and put
\[
 B=(|\nu|+\eta(H+D))(H+D)\le\tfrac12,\qquad
 A_{\rm gl}=24H^2/L+48BH(L+2D).
\]
Then the gluing bound is
\[
             J_W(U)\le G_W(u,V)+A_{\rm gl}
                                     +8m e^{-D^2/2}.          \tag{TG3}
\]
Expand \(J_W(U)-G_W(u,V)\) using the four disagreements
\(q_U+q_V-q_u-q_Y\). For \(|x-y|>D\), the absolute value
of \(q_U-q_Y\) is bounded by the sum of the two change-set
indicators for \(U\ne Y\), and similarly for \(q_V-q_u\).
Both sets have area \(m\), the weight is at most two,
and the planar Gaussian tail at \(D\) is \(e^{-D^2/2}\).

For \(|x-y|\le D\), identical pure choices of both
points cancel pointwise. Different pure choices can
contribute only if both endpoints are defective. If
they lie on opposite sides under the hard circle,
both radii are within \(D\) of \(s_*\). Each defective
point then has tangent coordinate within \(2(D+H)\)
of its taper midpoint and is treated in its taper
rectangle. Different taper rectangles cannot interact
at displacement at most \(D\). If at least one endpoint
uses a nonconstant taper value on a defective fiber,
both points are represented in that same rectangle.
Thus every contributing near pair has the corresponding
binary representation and tangent coordinates within
the taper interval enlarged by \(D\). Extending the
normal integration there to the full lines is valid
because the four binary disagreement terms also
cancel outside the support of those changed strips
and their \(D\)-neighborhoods.

On an arm the midpoint factor splits into a tangential
factor bounded by two and a normal factor. The latter
differs from one by at most \(2B\) where the four-term
defect is nonzero, since there both normal coordinates
have magnitude at most \(H+D\). At fixed tangent
coordinates and normal displacement, changing a binary
threshold changes disagreement on a strip of length
at most the height change. Apply this at both endpoints
to \(q_U-q_u\) and \(q_V-q_Y\). Their combined integral
in the normal midpoint is at most \(4H\) in absolute
variation. Integrating the flattening error over the
tangent length \(L+2D\) gives \(16BH(L+2D)\) per arm.
After flattening the normal factor, integration in
the normal midpoint of the unweighted disagreement
gives \(|g_s-g_t+z|\), where \(z\) is the normal
displacement. For the near-pair restriction
\(|z|\le \sqrt{D^2-(s-t)^2}\), this is exactly the
convex function of (TG2) after subtracting the value
at zero. The tangential factor is bounded by two.
Since \(6\pi^2\phi(0)<24\), (TG3) follows.

## Weighted pinning and the complete scalar composition

Return to an actual balanced planar Gaussian maximizer
\(u\). The physical change set for \(V\) lies in a ball
of radius \(3eR\le10^{-17}\). With physical apex
\(v_{\rm phys}\in B_{1/2}\), the ratio of the original
marginal density at any point to the midpoint Gaussian
density at \(v_{\rm phys}\) is at most two.
The volume repair (UR1), divided by the microscopic area
and this midpoint density, and optimality give
\(G_W(u,V)\le 2\cdot10^{19}em\). This is the same
normalization as (WP3).

Use the weight bound \(|\nu|Q+\eta Q^2\le1/4\) on the
support ball \(B_Q(v)\) as in (WP2). Its layer-cake term
is at least \(3J/4\) because
\(\inf_{B_Q}w\ge e^{-1/4}\ge 3/4\). Its proof bounds the
loss beyond \(3J/4-4|\nu|m\) by
\([20000(|\nu|+2\eta Q)+20\eta]L_{\rm reg}\), where
\(L_{\rm reg}\) is the score regret. Retain the component
bounds in the proof of (WP1). Sorting costs
\(3.6\cdot10^6 QJ\). Centering costs \(4\cdot32400Q^2J\),
and the width costs \(2\cdot11880Q^2J\).
The positive-ray term costs
\(8(80+5\cdot11880Q^2)J\). Thus
\[
 L_{\rm reg}\le (628560Q^2+3.6\cdot10^6Q+640)J.
\]
Use the absorption test
\[
 (628560Q^2+3.6\cdot10^6Q+640)
       [20000(|\nu|+2\eta Q)+20\eta]\le\tfrac12 .               \tag{TG5}
\]
It gives the same conclusion (WP2).
Insert (TG3) and (QJ6) for the pinned \(U\).
With \(m\le15000R^{3/2}\sqrt{\mathcal J(U)}\), this gives
\[
 \sqrt{\mathcal J(U)}
 \le 2\sqrt{A_{\rm gl}}
   +60000R^{3/2}\bigl(2\cdot10^{19}e+4|\nu|+8e^{-D^2/2}\bigr).
                                                               \tag{TG4}
\]
Indeed the quadratic inequality for
\(\sqrt{\mathcal J(U)}\) has linear coefficient equal to
the second term on the right, and constant \(4A_{\rm gl}\).
On the required central disks \(U=u\), so the off-center
pose estimate below (BW3) applies to that same pinned cut.

Keep the launch and chart radii \(R=(401/100)10^{469}\)
and \(10^{469}\) from (NT13), and take \(e\le10^{-818}\).
For \(10^{-1023}<e\le10^{-818}\), the coarse proof of (AA1)
gives mismatch at most \(3.1\cdot10^{-276}\).
Enlarge only the far binary patch length to \(10^{-62}\).
Its phase-depth and orientation tests in (AA1) retain the
density floor \(10^{-128}\) on \(B_{24.1}\) and depth
\(4\cdot10^{-6}\) times the patch length. The same binary
fits use the enlarged top scale \(\ell_f/(4096e)\).
The checked maximum physical scale and sum of the
force transport errors still fit the original budgets.
The small central binary and ternary patches, initial
seed and force normalization from (NT13) retain their
original sizes. Thus the same physical chart and
common rotation tolerance are available once the
microscopic fit has been obtained.

Select only intervals contained in \([R/4,13R/50]\).
On that range the radial graph coordinates remain
monotone with derivative in \([0.99,1.01]\).
In fact the launch graph bias in the normal coordinate
from \(p\) is at most \(3\alpha R\), so its radial
derivative formula in (GS1) gives these bounds.
Use (AF2) centered at tangential coordinate \(13R/50\)
with half-radius \(R/50\). Its cutoff support
\([11R/50,3R/10]\) lies in the binary launch collar.
The energy square \([6R/25,7R/25]^2\) contains the
inverse images of the entire selected radial range
on each ray. Recenter (AF5) at the graph point at
\(13R/50\). The binary collar gives the same
score derivative residual \(3e+4R q_R\) as in (GS1),
with \(q_R=\exp[-R^2/(2\cdot10^{12})]\).
Consequently (AF2) bounds the energy per ray by
\[
 40\Lambda^2/R+\tfrac{12}{25}e\Lambda R
             +\tfrac{16}{25}\Lambda R^2 q_R\le E ,
\]
where \(E\) is the original budget of (GS1).

In the shell selection replace \(10^5\) by \(10^{130}\),
and use half-width \(W_{\rm sh}=10^{129}\).
The binary measurement scale \(B=2\cdot10^4\),
displacement cutoff \(d=1000\), \(q=e^{-500000}\)
and the straight cuts do not change. There are at least
\(R/(800\cdot10^{130})\) disjoint intervals of length
\(4\cdot10^{130}\) in the selected radial range.
Even allowing the \(60E\) total energy used in (GS1),
the chosen inverse-image squares on the three arms
have energy at most \(48000\cdot10^{130} E/R\).
For each radius within the longer shell, its full
\(B\)-neighborhood lies in the same square by
\(1+W_{\rm sh}+1.01B<2\cdot10^{130}\).
Thus the same local estimates (BW2)–(BW3) apply with
this \(E_{\rm loc}\). The phase-side joins and all
force and torque regions stay in the original range
of (NC1), whose arc geometry applies from \(R/4\).
The join lengths are still at most \(16R\) with the
same lower phase depth. The use of a reference circle
in this smaller measured range preserves (AF16):
the concurrency uses its forces and moments directly,
and the upper bounds for the transport lengths and
lever arms use only the upper bound \(2R\) on that radius.

Use the force and moment rows of (WP4) with this common
local energy bound. Verify the tests used in (NC1) and
(AF16) directly, using \(A\ge1/200\) for the common reference
force magnitude. They give \(V_*<A/100\),
\(a_M<AR/100\), and \((3\Delta+\delta_F)/A<1/300\).
The normalization and angular estimate then put the
fitted directions within \(3/100\) of the launch rays.
For the two reference cut lines, the smallest singular
value exceeds \(A/2\), and (NC1) gives
\[
 |v-p|/R\le 3\left[a_M/(AR)+3\cdot10^{-6}+2V_*/A\right]
                      <1/1000 .
\]
This passes the apex and order tests for (AF16).
The explicit bound there is less than \(10^{12}Z_*\),
and \(H=10^{12}Z_*<R/32\).
The entire changed set lies in \(B_{13R/50}(p)\),
since the taper rectangles are within the selected shell
and all other changes lie inside its middle radius.
It therefore lies in \(B_Q(v)\), \(Q=21R/80\).
Use this smaller radius in (TG5), and keep \(3R\)
in (QJ6) and the volume repair.

On each shell circle (GS2) gives exactly one corresponding
transition in each of the three outgoing ray neighborhoods.
The labels between those transitions agree with the reference
cyclic order. Thus the defect strips used in (TG3) concern
the outgoing ray intersections. The tangent coordinate of
each transition differs from the reference intersection by
at most \(2H\), by the normal height bound \(H\) and the
reference ray radial derivative lower bound \(1/2\).
The center of each taper rectangle is within \(3H\) of the
actual crossing at \(s_*\). In the launch coordinates the
actual crossing has height at most \(\alpha R\) and tangent
coordinate in \([6R/25,7R/25]\), by the inner-shell calculation.
The whole rectangle therefore stays strictly within the
original tangent range \([R/5,21R/5]\) and normal half-width
\(R/32\), since its two dimensions are both smaller than
\(R/1000\).
The launch collars remain binary Lipschitz graphs
with slope at most \(10^{-12}\). The fitted orientation
differs from the launch orientation by less than
\(1/10\) radians, using the last row of (WP4), the
lower bound on the force magnitude and the angle
estimate before (AF16). Each launch graph is therefore
transverse to the new normal throughout the taper
rectangle. The strip bound and cyclic label agreement
give the endpoints on opposite sides in that direction.
This yields the required graph in the fitted ray
coordinates. The strip bounds at flux-admissible radii
extend to the whole shell by continuity of the graph.

Use \(L=10^{128}\), \(D=1000\) in (TG3).
The pivot bound from (GS5) can use
\(|p_0|\le 2\cdot10^7\sqrt{d}\) in its phase-density
case because \((2\cdot10^7)^2>320/(9\cdot10^{-13})\).
The scalar bound also includes the case \(|p_0|<16e\).
The ledger uses \(\eta\le e^2\),
\(|\nu|\le(100/99)e(|p_0|+eR/8)\) since \(a^2\ge99/100\),
and \(R^{3/2}<3\cdot10^{704}\).
It checks the weight variation, the absorption bound
(TG5) and \(\sqrt{\mathcal J(U)}<17h\) from (TG4) with
\(h=3\cdot10^{-54}\), by two rational bounds on
the terms in (TG4). As in (NT13), this supplies
the common fitted orientation and mismatch less
than \(10^{-33}\) on the radius-\(10^8\) observation
disks. The inherited chart transfer, exterior
confinement (CF2) and (CF5), and final (R23)
comparison complete (TG1). Every scale and estimate
after the good-shell replacement uses the same
input tolerances. The smaller-noise composition
applies for \(e\le10^{-1023}\). Dimension reduction
and the balanced voting transfer are the same
as in (NT13).

The absorption coefficient in (TG5) is less than
\(0.499\) at \(e=10^{-818}\). With these same scales,
the next decade requires a stronger weighted pinning
estimate or a smaller support radius.


## Sharper weighted pinning and the larger composed interval

The factor \(20000\) in (TG5) can be replaced by \(60\). With the
same launch radius and a longer taper, the complete comparison gives
unrestricted optimality and uniqueness of the regular balanced
three-cell simplex in every dimension \(d\ge2\) for
\[
                       1-\tfrac12\,10^{-1632}\le \rho<1 .
                       \tag{TG6}
\]
The low-influence balanced voting transfer applies throughout this
interval with the same hypotheses as in (TG1).

Let \(Y\) denote the comparison tripod, \(U\) the compactly
perturbed partition, \(d=1_U-1_Y\), and \(L_{\rm reg}\) the
Euclidean simplex score regret. Fix a transfer from \(i\) to \(j\)
and use normal and tangential coordinates \((t,s)\) with \(t\ge0\)
in \(Y_i\). Then \(s\ge-t/\sqrt3\). Reflect the kernel in the
pair line and restrict its normal integral to target coordinate
\(u\ge t\). On that range the tangential Gaussian probability
of \(Y_i\) is at least \(1/2\), since \(s\ge-u/\sqrt3\).
Integrating the difference of the two normal densities from
\(t\) to infinity gives the regret floor
\(\frac12[\Phi(2t)-1/2]\). In particular,
\[
 \ell_{ij}(t,s)\ge \frac{43}{200}\min(4t/3,1).
 \tag{TG7}
\]
Use concavity of \(\Phi\) on the positive half-line and
\(\Phi(3/2)-1/2>43/100\). The latter follows by integrating the
degree-five Taylor lower bound for \(\exp(-x^2/2)\) in the variable
\(x^2/2\), with \(\phi(0)>199/500\).

For each unordered pair \(e\), let \(F_e\) be the indicator of
transfers in either direction across that pair. Split it at
normal depth \(H=3/4\). Write \(L_{e,s}\) and \(L_{e,d}\) for the
thin and deep loss and \(\alpha_0=43/200\).
If the thin portion of a fiber has length \(a\), its integral of
absolute normal depth is at least \(a^2/4\), by filling an
interval centered at the pair line. By (TG7) this bounds the squared
fiber-length integral by \(4H L_{e,s}/\alpha_0\).
Let \(K\) be the planar Gaussian kernel of covariance \(3I/2\).
The normal factor of \(K\) is bounded by \(1/\sqrt{3\pi}<1/3\).
Tangential \(L^2\) contraction bounds the squared \(K\)-energy norm
of the thin part by \(4H L_{e,s}/(3\alpha_0)\).
Planar \(L^2\) contraction bounds the squared \(K\)-energy norm of
the deep part by \(L_{e,d}/\alpha_0\).
Cauchy–Schwarz after adding the two energy norms gives
\[
   \langle F_e,K*F_e\rangle
   \le \frac{1+4H/3}{\alpha_0}(L_{e,s}+L_{e,d}).
\]

In the layer-cake comparison, use
\(|d(x)\cdot d(y)|\le \sum_i |d_i(x)||d_i(y)|\) to bound the
quadratic correction. The pointwise bound
\(|z|G(z)\le(8/5)K(z)\) follows by maximizing the ratio in \(|z|\).
For each label \(i\), \(|d_i|=\sum_{e\ni i}F_e\).
Apply convolution by the Gaussian square root of \(K\) to each
\(F_e\). The sum of the three squared sums of incident values
is at most four times the sum of their squares, by the
two terms at each vertex and two vertices per edge. Consequently
\[
 \iint |x-y|G(x-y)|d(x)\cdot d(y)|\,dx\,dy
 \le \frac{2560}{43}L_{\rm reg}<60 L_{\rm reg}.
 \tag{TG8}
\]
The estimate covers transfers to the spectator label. The linear
part of (WP2) and the score-regret conversion in (TG5) still apply.

To compose (TG6), use the same \(R=(401/100)10^{469}\) and
\(Q=21R/80\). At \(e=10^{-816}\) the coarse bound is
\(d\le3.1\cdot10^{-275}\), with \(\sqrt d<5.57\cdot10^{-138}\).
The far binary patch length is \(10^{-61}\). Its phase-depth and
orientation bounds hold with the same density floor.
In the selection of the good shell use intervals of length
\(4\cdot10^{136}\) and half-width \(W_{\rm sh}=10^{135}\).
The disjoint interval count \(R/(800\cdot10^{136})\) and local
energy budget \(48000\cdot10^{136}E/R\) follow as before on
\([R/4,13R/50]\). The taper length is \(10^{134}\).
The arm and taper inclusion estimates give the same support
radius \(Q\). The larger shell meets the same separation bounds.
The checker verifies the modified absorption bound with left side
below \(0.499\), the launch and force bounds, and
\(\sqrt{\mathcal J(U)}<51\cdot10^{-54}\).
The physical chart and exterior conditions thus hold with the
same tolerances as in (TG1), and (R23) concludes the proof.
For noise lengths below \(10^{-1023}\) the previously composed
interval applies. The decade checks and remaining inequalities
on the intervening range have the same monotonicity as in (TG1).

~~~sh
python3 research/plurality-stability/check_three_cell_near_one_tapered_shell.py
~~~

[Exact scalar checker](check_three_cell_near_one_tapered_shell.py)
· [Coarse packing and physical patches](THREE_CELL_NEAR_ONE_AREA_ALIGNMENT.md)
· [Common shell selection, GS1](THREE_CELL_NEAR_ONE_GOOD_SHELL.md)
· [Gaussian volume repair, UR1](THREE_CELL_NEAR_ONE_UNIFORM_VOLUME_REPAIR.md)
· [Final relative comparison, R23](THREE_CELL_NEAR_ONE_EXPLICIT_BINARY_COMPARISON.md)
