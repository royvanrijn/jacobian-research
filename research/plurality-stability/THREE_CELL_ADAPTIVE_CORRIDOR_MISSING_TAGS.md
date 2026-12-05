# Adaptive surface cost of missing tags in thin corridors

Let \(T\) be a centered labeled planar regular simplex, \(0<r<1\)
and \(h=\sqrt{1-r^2}\). Write
\[
 B_i=-r^{-1}\nabla T_r1_{T_i},\qquad G_{ij}=B_i-B_j,\qquad
 W_r(A;T;D)=\sum_{i<j}\int_{\Sigma_{ij}(A)\cap D}
                                 |G_{ij}|\,d\nu_{ij},
\]
where \(d\nu_{ij}=\phi_2\,d\mathcal H^1\).
At an actual right contact, the
[adaptive surface comparison (WC1)–(WC3)](THREE_CELL_WEIGHTED_PERIMETER_CONTACT.md)
gives \(W_r(A;T;\mathbb R^2)\le S'_r(T)\).

Fix \(R\ge1\) and \(0<\alpha<\pi/2\), and put
\[
 \eta_R=e^{-3R^2/4}\Phi(-R/2)^2,\qquad \eta=\min\{\eta_R,1-\cos\alpha\},\qquad b\le h\eta/16 .
\]
For each selected simplex ray \(e\), use its outward tangent \(u_e\)
and normal \(n_e\) from reference label \(i\) to \(j\). Choose disjoint
open rectangles
\[
 C_e=\{tu_e+zn_e:t\in I_e,\ -b<z<b\},\qquad I_e\subset(0,Rh).
\]
Assume the label traces of \(A\) at \(z=-b,b\) are \(i,j\),
respectively. Let \(C\) be the union of the rectangles. On almost every section outside the projection of bad arcs there is
exactly one forward primary crossing. Mark as bad every spectator
interface and every \(i,j\) arc whose oriented normal differs from
\(n_e\) by angle at least \(\alpha\). Write \(D_e\) for the marked
pieces, \(E_e\) for their projection onto the \(t\)-axis, and
\(\mu=\sum_e\mathcal H^1_\gamma(D_e)\), using the arclength weight
\(\phi_2\). Define
\[
 \begin{split}
 \mathcal B&=\sum_e\int_{C_e\cap\{t\notin E_e\}}
                         |z|1_{\{A\ne T\}}\,d\gamma_2,\\
 \Delta&=W_r(T;T;C^c)-W_r(A;T;C^c).
 \end{split}
\]
For every finite-perimeter right-contact maximizer with these traces,
\[
 \boxed{\quad
     \frac{\phi(0)\eta}{4h}\,\mu
                 \le \Delta+\frac{16}{h^3}\mathcal B .
       \quad}                                               \tag{ACM1}
\]
The right side keeps the signed exterior deficit. The estimate
charges all bad arclength together, independently of the number,
lengths or nesting of the lenses and cycles in it.
The proof also applies to an ordinary finite-perimeter partition
satisfying the same total adaptive surface bound.

If \(A=T\) outside \(C\) and off the bad sections inside it,
then \(A=T\) almost everywhere. In this case additional boundaries
on the ends of the rectangles have nonnegative cost, so
\(\Delta\le0\).

## The gap for a change of tag

On a fixed ray write \(u=u_e\), \(n=n_e\). The conditional Gaussian
row integrals of the three reference rays at \(tu\) are
\[
 s_0=\frac{\phi(0)}h\Phi(rt/h),\qquad
 s_1=\frac{\phi(0)}h e^{-3(rt/h)^2/8}\Phi(-rt/(2h)),
\]
with \(s_0\) on this ray and \(s_1\) on each other ray.
This is the conditional integral of the Gaussian density along a
half-line, resolving its mean into the tangent and normal components.
The three \(120^\circ\) reference normals in the formula
[for \(B_i\) in (WC2)](THREE_CELL_WEIGHTED_PERIMETER_CONTACT.md#the-simplex-weight-and-its-equality-case)
then give
\[
 G_{ij}(tu)=g(t)n,\quad g(t)=2s_0+s_1,\qquad
 |G_{ik}(tu)|=|G_{kj}(tu)|
                  =\sqrt{(g(t)/2)^2+27s_1^2/4}.
\]
Indeed the other two directed differences each have normal component
\(g(t)/2\) in the \(i\to k\to j\) ordering and opposite tangential
components of magnitude \(3\sqrt3\,s_1/2\).
Consequently both spectator weights exceed \(g(t)/2\) by at least
\[
                         \frac{\phi(0)\eta_R}{h}.            \tag{ACM2}
\]
To see this, rationalize the square-root difference. Its denominator
is at most \(4.5\phi(0)/h\) because \(s_0,s_1\le\phi(0)/h\),
and \(s_1^2\ge(\phi(0)/h)^2\eta_R\).

For every pair the conditional Gaussian derivative formula gives
\[
       |G_{ij}|\le h^{-1},\qquad
       |\partial_z G_{ij}|\le\sqrt2\,h^{-2},\qquad
       |\partial_z^2(G_{ij}\cdot n)|\le\sqrt6\,h^{-3}.
\]
For the first two bounds take any unit direction in the vector
component and use the square moments of \(Z\cdot v\) and
\((Z\cdot v)(Z\cdot n)-v\cdot n\) for standard Gaussian \(Z\).
For the last use the third probabilists' Hermite polynomial in
\(Z\cdot n\). In each case \(|1_{T_i}-1_{T_j}|\le1\) and \(r\le1\).
Thus the loss in (ACM2), after moving both terms to height \(z\),
is at most \(3\sqrt2 b/(2h^2)\). The chosen aperture gives
\[
       |G_{ik}(tu+zn)|,\ |G_{kj}(tu+zn)|
             \ge \tfrac12|G_{ij}(tu+zn)\cdot n|
                                   +\frac{\phi(0)\eta_R}{2h}.
                                                               \tag{ACM3}
\]
It also preserves \(G_{ij}\cdot n\ge\phi(0)/(2h)\), since
\(g(t)\ge\phi(0)/h\).

## Calibration of the full oriented arclength

Put \(g_z=G_{ij}(tu+zn)\cdot n\) and use the vector potentials
\(P_i=(g_z/2)n,\ P_j=-(g_z/2)n,\ P_k=0\).
For a boundary with normal \(N\) from \(a\) to \(a'\), subtract
\((P_a-P_{a'})\cdot N\) from its cost \(|G_{aa'}|\).
The remainder is nonnegative. On a spectator boundary it is
at least \(\phi(0)\eta_R/(2h)\) by (ACM3), since
\(|P_a-P_{a'}|\le g_z/2\).
On a primary \(i,j\) boundary it is at least \(g_z(1-N\cdot n)\),
which pays at least \(\phi(0)(1-\cos\alpha)/(2h)\) on a bad arc.
These bounds concern the full arclength, including near-vertical
pieces with arbitrarily small projection onto the horizontal axis.

The projected potentials still telescope. For fixed \(t\), put
\(q(z)=\phi(z)g_z\) and \(p_i=q/2,\ p_j=-q/2,\ p_k=0\).
By oriented slicing, the sum of the boundary potentials on the
section is
\[
 p_i(-b)-p_j(b)+\int_{-b}^b p'_{A(t,z)}(z)\,dz ,
\]
where the endpoint labels are the given traces.
On the reference section this equals \(q(0)\), exactly its
adaptive boundary weight after taking out the factor \(\phi(t)\).
The difference of the derivative terms is bounded below by
\(-\int |q'(z)|1_{\{A(t,z)\ne T(t,z)\}}\,dz\).
Reflection gives \(q'(0)=0\), and the three derivative bounds
above and \(|\phi''|\le2\phi(0)\) give
\(|q''(z)|\le8\phi(0)/h^3\).
Hence \(|q'(z)|\le16h^{-3}|z|\phi(z)\).
These calculations apply to almost every section by the slicing
theorem for functions of bounded variation.

Integrating over the rectangles and using the exterior deficit gives
\[
 \frac{\phi(0)\eta}{2h}\mu
 \le \Delta+\frac{16}{h^3}
             \sum_e\int_{C_e}|z|1_{\{A\ne T\}}\,d\gamma_2 .
\]
On a section through \(E_e\) the entire transverse displacement
moment is at most \(\phi(0)b^2\).
By coarea the weighted horizontal projection of the marked arcs
has length at most \(2\mathcal H^1_\gamma(D_e)/\phi(0)\).
This also holds for pieces with zero normal component, whose
projection is null. Thus the total bad-section cost is at most
\(32b^2\mu/h^3\).
Because \(b/h\le\eta/16\) and \(\eta\le1/4\), this is at most
\(\phi(0)\eta\mu/(4h)\). Absorb it to obtain (ACM1).
On a good section crossing at \(z_*(t)\), its displacement moment
is exactly \(\phi(0)-\phi(z_*(t))\), so the remaining cost is
quadratic in the displacement of clean binary graphs.

The Gaussian density has a positive minimum on each bounded
rectangle, so (ACM1) bounds the sum of the ordinary bad arclengths.
The [aggregate graph construction](THREE_CELL_AGGREGATE_TAGGED_GRAPH.md#a-scale-free-graph-selection-from-weighted-perimeter)
turns this sum into a bound for the lost tags of a slope-controlled
graph. If \(q_0=\inf_C\phi_2\), (AT4) gives lost length at most
\(240\mu/q_0\) plus an arbitrarily small allowance, under its
rectangle and graph-entry conditions. The [truncated-arm bound (ARL6)](THREE_CELL_RIGHT_CONTACT_ARCLENGTH_RIGIDITY.md#right-contact-bound-with-a-missing-tagged-length)
quantifies how much such a loss a local simplex basin can absorb.
The graph splices, exterior deficit and clean displacement still
need control. The strictly positive charge in (ACM3) is the
part lost by using only the unsigned tag interaction, as demonstrated
by the [thin spectator lens counterexample](THREE_CELL_THIN_SPECTATOR_SURFACE_OBSTRUCTION.md).

## An explicit noise-scale aperture

At \(R=2\), \(\eta_2=e^{-3}\Phi(-1)^2>1/1200\).
With \(\alpha=\arctan(1/8)\) one also has
\(1-\cos\alpha>1/1200\), so \(b\le h/19200\) suffices on
disjoint corridors of longitudinal length up to \(2h\).
For the tail bound use
\(\Phi(-1)\ge\int_1^{3/2}\phi(t)dt+\int_{3/2}^2\phi(t)dt
\ge [\phi(5/4)+\phi(7/4)]/2>0.134\), by midpoint Jensen on
the two intervals since \(\phi\) is convex for \(t\ge1\).
Also \(e^{-3}>0.049\), which gives the claimed strict rational
lower bound on \(\eta_2\).
