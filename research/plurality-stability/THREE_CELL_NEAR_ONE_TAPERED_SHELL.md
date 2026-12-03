# Tapered annular gluing for the near-one comparison

The exact binary cut permits a gradual division of the
annular graph between a pinned fit and a central replacement.
A collar of length \(L\) then charges \(H^2/L\) for mismatch
height \(H\). The pressure-driven term in (WP5) can remain
in \(H\) while the gluing estimate reduces its cost.
The longer good shell below gives unrestricted three-cell
Gaussian simplex optimality and uniqueness for
\[
                   1-\tfrac12\,10^{-1698}\le\rho<1 .
                                                               \tag{TG1}
\]
The sharp asymptotic balanced low-influence voting bound
holds throughout this interval.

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
shell centered on \(p\) have middle radius \(s_*\in[R,2R]\)
and half-width \(W_{\rm sh}\). Assume \(|v-p|\le R/8\),
the three reference phases agree with \(u\) outside strips
of half-width \(H\le1\) about the three outgoing portions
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
exceeds \(1/2\), since \(|v-p|\le R/8\) and the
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

Under the hypotheses of (WP2), insert (TG3) and the
coercivity (QJ6) for the pinned \(U\).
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
and \(10^{469}\) from (NT13), and take \(e\le10^{-849}\).
For \(10^{-1023}<e\le10^{-849}\), the coarse proof of (AA1)
gives mismatch at most \(10^{-291}\). The physical
patches and their orientations, the initial seed
and force normalization in (NT13), and the smaller
physical chart guard still pass at this larger noise length.

In (GS1), use \(10^{55}\) in place of its selection
parameter \(L=10^5\), and \(W_{\rm sh}=10^{54}\)
instead of \(W=10^4\). The binary measurement scale
\(B=2\cdot10^4\), displacement cutoff \(d=1000\),
\(q=e^{-500000}\) and the straight cuts do not change.
There are at least \(R/(8\cdot10^{55})\) disjoint intervals
available for (GS1). Each arm's inverse-image square
on the selected interval has energy at most
\(480\cdot10^{55} E/R\).
For every radius within the longer shell, the full
\(B\)-neighborhood still lies in the same square by
\(1+W_{\rm sh}+1.01B<2\cdot10^{55}\).
Thus the same local estimates (BW2)–(BW3) apply with
this \(E_{\rm loc}\). The phase-side joins and all
force and torque regions stay in the original range
of (NC1), with join length at most \(16R\) and
the same lower phase depth. The bound (WP5)
uses these inputs and the common local energy bound.
It gives \(H<2\cdot10^{-30}\) and \(|v-p|\le R/8\).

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
coordinate in \([0.9R,2.1R]\), by (GS1).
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

Use \(L=10^{53}\), \(D=1000\) in (TG3).
The ledger uses \(\eta\le e^2\),
\(|\nu|\le 2e(|p_0|+ eR/8)\) with \(p_0\) the
physical pivot, and \(R^{3/2}<3\cdot10^{704}\).
It checks the two hypotheses of (WP2) and
\(\sqrt{\mathcal J(U)}<17h\) from (TG4) with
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

With this gluing step, the inherited far physical
patch requirement is the first failing guard
when using the same scales at \(e=10^{-848}\).
It compares coarse mismatch with the Gaussian
mass of that binary patch.

~~~sh
python3 research/plurality-stability/check_three_cell_near_one_tapered_shell.py
~~~

[Exact scalar checker](check_three_cell_near_one_tapered_shell.py)
· [Coarse packing and physical patches](THREE_CELL_NEAR_ONE_AREA_ALIGNMENT.md)
· [Common shell selection, GS1](THREE_CELL_NEAR_ONE_GOOD_SHELL.md)
· [Gaussian volume repair, UR1](THREE_CELL_NEAR_ONE_UNIFORM_VOLUME_REPAIR.md)
· [Final relative comparison, R23](THREE_CELL_NEAR_ONE_EXPLICIT_BINARY_COMPARISON.md)
