# Couple cyclic defect and the two physical radial heads

Let \(f=1_A\) be an ordinary balanced planar three-partition.
Choose the simultaneous spatial \(120^\circ\) rotation and
label shift fixing a labeled simplex \(T\). Let \(P\) be the
orthogonal average over the resulting group of order three,
\(H=f-Pf\), and \(B=S_r(H)=\|T_{\sqrt r}H\|_2^2\).
Use \(t=|x|^2/2\), the radial probability \(d\nu(t)=e^{-t}dt\),
and \(p_*=(1,1,1)/3\). Write \(z(t)\) for the circular widths of
\(A\) minus \(p_*\). Since \(Pf\) has circular widths \(p_*\)
at every radius, \(z\) is the circular mean of the same \(H\).
In particular \(\int z\,d\nu=0\).

[Conditional cyclic trace](THREE_CELL_CYCLIC_RADIAL_TRACE.md)
· [Physical D875 and D900 probes](THREE_CELL_D875_D900_ADVERSE_OVERLAP.md)

## A shared radial energy ellipsoid

Use the orthonormal Laguerres \(L_j\) in \(L^2(\nu)\), with the
sign convention of the physical D875 and D900 probes. Let
\(\varphi_i=\sum_{j=1}^{48}a_{ij}L_j\), \(i\in\{875,900\}\),
where \(a_{ij}=2^{-24}d_{ij}r_i^j\) and \(d_{ij}\) are the
retained integer witness directions at \(r_{875}=7/8\) and
\(r_{900}=9/10\). The vectors
\(\beta_i=\int \varphi_i z\,d\nu\) are the actual two moments.
The functions \(L_j(|x|^2/2)\) are radial Hermite eigenfunctions
of degree \(2j\). Consequently
\[
  g_i=T_{\sqrt r}^{-1}\varphi_i=\sum_j a_{ij}r^{-j}L_j,\qquad
  G_{ik}(r)=\langle g_i,g_k\rangle_\nu
           =\sum_j a_{ij}a_{kj} r^{-2j}.
\]
The two probes are linearly independent. For instance, the
two-by-two determinant is positive by the exact rational check
at \(r=221/250\), which proves independence at every \(r>0\).

Put
\[
 C(r,\beta)=\sum_{\ell=1}^3
 \begin{pmatrix}\beta_{875,\ell}&\beta_{900,\ell}\end{pmatrix}
 G(r)^{-1}
 \begin{pmatrix}\beta_{875,\ell}\\\beta_{900,\ell}\end{pmatrix}.
\]
The smoothing of the circular mean of \(H\) is its radial
orthogonal component. Projecting it on the span of the \(g_i\)
shows
\[
 \boxed{
 C(r,\beta)=
 \frac{|\beta_{900}|^2}{G_{900,900}}
 +\frac{\left|\beta_{875}
       -\tfrac{G_{875,900}}{G_{900,900}}\beta_{900}\right|^2}
       {G_{875,875}-G_{875,900}^2/G_{900,900}}
 \ \le\ S_r(z)\ \le\ B .
 }\tag{CH1}
\]
The identity used in the projection is
\(\langle T_{\sqrt r}H_\ell,g_i\rangle=\beta_{i,\ell}\).
The same formula leaves the reserve \(B-C(r,\beta)\) for
both the unmeasured radial directions and all the nonradial
directions of the single partition.

The diagonal \(G_{900,900}(r)\) is decreasing in \(r\).
The exact rational value at \(221/250\) lies below \(571/500\).
Thus \(|\beta_{900}|^2<(571/500) B\) for \(r\ge221/250\)
when \(B>0\), with both sides zero at \(B=0\).
At \(r=.905\) the corresponding diagonal is below \(.962787\).
The regression coefficient and Schur complement at that rate
are approximately \(.917896\) and \(.023314\), so a change
of direction between the two heads can use a significant part
of the common energy budget.

For an adverse profile on \([.884,.888]\), the existing D900
comparison in the sharp lower row gives
\[
 (1-.89891)\int D_{.884}|z|^2\,d\nu
     \le .64|\beta_{900}|^2\le .64(571/500)B .
 \tag{CH2}
\]
An actual partition with \(S_r(f)\ge S_r(T)\) has an adverse
width profile, because circular rearrangement bounds its
stability by the aligned-arc envelope. The corresponding AP4
inequality can be used in the same way with its signed row.
The energy ellipsoid (CH1) and the AP4 moment ellipse constrain
different quadratic forms of the same two head vectors.

## Exact radial feasibility from the categorical trace

On a physical orbit let the labels in order be \(j_0,j_1,j_2\)
in \(\mathbb Z/3\mathbb Z\). The transported labels defining
\(Pf\) are \(j_s-s\) at its representative. At a fixed radius
use \(m_2\) for the fraction of orbits with physical label
multiset of type \(2+1\), \(m_0\) for the fraction with all
three physical labels equal, and \(m_-\) for the fraction
with distinct physical labels of opposite cyclic orientation.
The remaining orbits have positive cyclic orientation.
For the first type the transported multiset has type \(2+1\).
For the second and third types it has three distinct labels.
The remaining orbits have constant transported label.
If \(M(t)\) is the circular mean of \(|H|^2\), then
\[
 M=\frac49m_2+\frac23(m_0+m_-),\quad
 z(t)\in m_2(t)\,{\cal P}_2+m_0(t)\,{\cal P}_3,\qquad
 {\cal P}_2=\operatorname{conv}\{(e_i-e_j)/3:i\ne j\},\quad
 {\cal P}_3=\Delta_3-p_* .                                    \tag{CH3}
\]
This follows by averaging the physical histogram of each
orbit. The \({\cal P}_2\) vertices correspond to the repeated
and absent labels, and \({\cal P}_3\) to the all-equal label.
Both cyclic orientations with distinct physical labels give
the centered histogram zero. Conversely any point in the
indicated sum can be obtained from those orbit types by
splitting the angular fundamental wedge into portions with
the specified categorical labels. Measurable pointwise
coefficients can be chosen by triangulating the fixed finite
list of vertices and choosing the first feasible simplex of
coefficients. The construction works for almost every
radius and preserves ordinary balance if \(\int z\,d\nu=0\).

In particular, for centered label vectors
\(\lambda_0,\lambda_{875},\lambda_{900}\) and
\[
 v(t)=\lambda_0+\varphi_{875}(t)\lambda_{875}
                  +\varphi_{900}(t)\lambda_{900},
\]
the exact radial support inequalities are
\[
 \sum_i\lambda_i\cdot\beta_i
 \le \int\left[
    \frac{m_2}{3}(\max_\ell v_\ell-\min_\ell v_\ell)
            +m_0\max_\ell v_\ell\right]d\nu(t),
 \qquad i\in\{875,900\}.                                      \tag{CH4}
\]
For given measurable type fractions these inequalities,
over all three prices, characterize feasibility of the
centered radial balance and both heads. Indeed the feasible
triple of integrals of \(z,\varphi_{875}z,\varphi_{900}z\)
is compact convex. The bounded pointwise selection set is
weak-star compact in \(L^\infty\), and all three probes are
integrable. Its support is the integral of the pointwise
support in (CH3). Separation then gives the characterization.
This claim concerns only radial data. The arrangement
realizing those data must also pass the energy and
maximality tests.

When only \(p\) is given, write \(u=\max_i p_i-1/3\) and
\(v=1/3-\min_i p_i\). The least possible categorical trace is
\[
                 \min M=\frac23\max\{u+v,2v\}.
 \tag{CH5}
\]
The two inequalities follow by testing every categorical
vertex. For sharpness, take \(m_-=0\) and order \(p\).
On the edge where \(p_{\min}=0\), interpolate between the
two type-\(2+1\) vertices when the middle coordinate is at
least \(1/3\), and between the ordered type-\(2+1\) vertex
and the all-equal vertex otherwise. Interpolate from the
center to that boundary point. This gives exactly the
stated two affine pieces. Also \(|z|\le\sqrt{3/2}\,M\).
it holds separately on every categorical vertex and the
norm is convex.

## Put the two exact heads into the radial feature comparison

Use the feature \(\Phi_x=M_{\sqrt r}(x,\cdot)\) of the Gaussian
relative Mehler kernel and the continuous \(V_r(R)\) of (CG6).
For the kernel in the label plane,
\[
 T_{\sqrt r}H=\int (I-P)\big((\Phi_x-\Phi_0)H(x)\big)\,d\gamma_2(x).
\]
Balance justifies subtracting \(\Phi_0\). Denote by \(Q\)
the projection onto the span of \(g_{875},g_{900}\) in each
centered radial label direction. It is contained in the
orthogonal complement of \(P\). If
\(\xi(R)=(\varphi_i(R^2/2)-\varphi_i(0))_i\), orthogonal
projection of this feature gives the exact remaining
diagonal
\[
 U_r(R)^2= V_r(R)^2-\xi(R)^{\mathsf T}G(r)^{-1}\xi(R)\ge0 .
\]
Indeed the projection onto \(Q\) of
\((\Phi_x-\Phi_0)w\), for a centered label vector \(w\),
has squared norm \(|w|^2\xi^{\mathsf T}G^{-1}\xi\).
the squared norm of its \(I-P\) projection is
\(|w|^2V_r(R)^2\) by (CG6). Thus, with
\(L_1(t)=\frac{4\sqrt2}{9}m_2(t)+\sqrt{2/3}\,[m_0(t)+m_-(t)]\),
\[
 \sqrt{B-C(r,\beta)}
 \ \le\ \int U_r(R)L_1(R^2/2)\,d\nu_R(R),\qquad
 d\nu_R(R)=R e^{-R^2/2}\,dR .
 \tag{CH6}
\]
The circular mean \(L_1(t)\) of \(|H|\) is
on a type-\(2+1\) transported orbit two deviations have
norm \(\sqrt2/3\) and one has norm \(2\sqrt2/3\), and on a
three-distinct transported orbit all have norm \(\sqrt{2/3}\).
Projection onto \(Q\) in the same feature identity gives
\(\sqrt C\le\int(\xi^{\mathsf T}G^{-1}\xi)^{1/2}|z|\,d\nu_R\).
This last bound also follows directly from the radial
projection formula and ordinary balance. The signed
version (CH4) retains more directional information.

Finally, on \([.90,.91]\) the tail beyond \(R=8\) in (CG6)
is smaller than \(1.9\cdot10^{-7}\), including the factor
\(\sqrt2\). Indeed for \(R\ge8\), \(r\in[.90,.91]\),
\[
 V_r(R)^2\le
 \frac{\tfrac23+\tfrac43e^{-.90\cdot64/(1+.90)}}{1-.91^2}
       e^{rR^2/(1+r)} .
\]
Use the exact formula in (CG6), bound its two positive
terms other than the diagonal by \(4/3\), and drop the
negative term. With \(M\le2/3\) the integral is elementary
after multiplication by \(d\nu_R\). In conjunction with
(CG7), every balanced competitive partition on that band
with \(b=\sqrt B\ge1.08\cdot10^{-5}\) satisfies
\[
       \sqrt2\int_{.30<R<8}V_r(R)M(R^2/2)\,d\nu_R(R)>.23 b .
 \tag{CH7}
\]
The combined constraints identify the trace in a bounded
annulus and allocate the measured two-head energy separately.
They give no complete sign comparison on the remaining
moment profiles.

## Charge these same heads in an ordinary three-way competitor

Use the single sector permutation with angular multiplier
\(k=-2\) in (PG5). The original radial complex component is
\(h_0=z_1+\omega z_2+\omega^2z_3\) and belongs to the nonzero
group character \(b=1\). Its multiplier term with \(n=1\)
reappears in angular frequency \(-2\) with weight
\(w_*=27/(4\pi^2)\), alongside the \(m=3\) and \(m=-4\)
terms of (PG6). In particular
\[
 {\cal L}=S_r(T)-S_r(Pf)\ \ge\
 w_*\left[
   \sum_{\ell=1}^3\langle z_\ell,K_{r,2} z_\ell\rangle
     +\sum_{j\ge0}\left(
           \frac{3+j}{1+j} b_{3,j}+\frac{4+j}{1+j} b_{-4,j}
                  \right)\right].
\]
The real label normalization is the same in all three
terms, since the radial label field is centered. These
terms can be added because they arise from the same
triplet parameter and the same original polar powers.

The first term also has a two-head Gram bound. The radial
orthonormal eigenfunctions of \(K_{r,2}\) in the \(t\)
coordinate are \(t L_j^{(2)}(t)/\sqrt{(j+1)(j+2)}\),
with eigenvalues \(r^{2j+2}\). These follow by multiplying
the associated Laguerre polynomials by the angular
exponential \(e^{2i\theta}\), giving pure Hermite degree
\(2j+2\), and using their Gaussian radial orthogonality.
By ordinary balance we may replace each testing probe
\(\varphi_i\) by \(\widetilde\varphi_i=\varphi_i-\varphi_i(0)\).
The latter is divisible by \(t\). If its quotient has
associated Laguerre coefficients \(q_{ij}\), put
\[
 G^{(2)}_{ik}(r)=\sum_{j=0}^{47}
             q_{ij}q_{kj}(j+1)(j+2)\,r^{-2(j+1)} .
\]
This is again a finite Gram. Let \(C^{(2)}(r,\beta)\)
be the expression defining \(C(r,\beta)\) with
\(G^{(2)}(r)\) in place of \(G(r)\).
Projection in the smoothed \(K_{r,2}\) norm, using the
same radial \(z\), gives
\(\sum_\ell\langle z_\ell,K_{r,2}z_\ell\rangle\ge C^{(2)}\).
At \(r=.905\) the shifted Gram has entries approximately
\(4.981649,5.683794,6.537594\). Uniformly over
\([.884,.91]\) it satisfies \(G^{(2)}(r)\prec 8G(r)\).
The checker uses 104 exact rational slabs, verifying
\(G^{(2)}(\ell)\prec8G(u)\) at each pair of endpoints
\(\ell,u\). Both Grams decrease in positive semidefinite
order as \(r\) increases. Thus the original two-head
energy is partly charged in the same angular competitor. This gives
\[
 \boxed{
 w_*\sum_{j\ge0}\left[
     \frac{3+j}{1+j} b_{3,j}+\frac{4+j}{1+j} b_{-4,j}\right]
     \le {\cal L}-w_* C^{(2)}(r,\beta)
     \le B-\frac{w_*}{8} C(r,\beta) .
 }\tag{CH8}
\]
The final inequality requires competitive stability
\(S_r(f)\ge S_r(T)\).
One can impose the exact shifted Gram charge along with
the original Gram and the categorical support. For example,
when \(C=B\) this lowers the budget for the two indicated
polar blocks by more than \(8.5\%\). Bounds obtained from
other permutation families constrain the same \({\cal L}\)
individually.

[Three-way ordinary purifications (PG5–PG6)](THREE_CELL_THREE_WAY_CYCLIC_PURIFICATIONS.md)

    .venv/bin/python -B research/plurality-stability/check_three_cell_cyclic_radial_head.py

[Exact head Gram and directed tail](check_three_cell_cyclic_radial_head.py)
· [Cyclic purification](THREE_CELL_CYCLIC_PURIFICATION_GAIN.md)
