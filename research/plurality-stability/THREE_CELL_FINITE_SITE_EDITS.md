# Finite point transfers and edits on small planar sets

Fix \(0<r<1\) and a balanced planar Gaussian three-cell global
maximizer \(A\). Let \(f\) be its vector of indicators,
\(U=T_r f\), and \(V_i=U_i-\beta_i\) its adjusted winner scores.
Use the same notation on a cylinder over \(A\). For another ordinary
partition \(P\), write \(m=\Pr(P\ne A)\) and
\[
 L=\int (V_{A(x)}(x)-V_{P(x,z)}(x))\,d\gamma_2(x)d\gamma_d(z),
 \qquad
 S^\beta(P)=S_r(P)-2\sum_i\beta_i\gamma_{2+d}(P_i).
\]
Here \(z\) is an optional block of \(d\) extra Gaussian coordinates.

**Finite-site exclusion.** For each finite \(R\) there are
\(\epsilon,c>0\), depending on \(A,r,R\), such that
\[
              S^\beta(A)-S^\beta(P)\ \ge\ c(L+m^2).            \tag{FS1}
\]
The hypothesis is that, up to null sets, edits occur only over
\(x\in\overline B_R\) in a countable union of planar disks whose
radii sum to at most \(\epsilon\). The constants work for all
finite \(d\ge0\). For balanced \(P\) the price terms cancel.

In particular, one can use four shrinking disks for each of the
three pairs simultaneously, with arbitrary switches preserving
masses and first moments. At a fixed maximizer the comparison is
strict for every positive changed mass. A convex-hull intersection
witness alone does not give a profitable edit by this localization.
The estimate leaves open transfers extending over substantial
lengths of the interfaces or going out to infinity.

The delicate sites are maximal ties where a losing label touches a
winning one with equal score gradient. There the score loss and the
quadratic interaction of a small patch can both have order \(m^2\).
A simultaneous infinitesimal dilation gives the strict margin in (FS3).

## Costs at critical ties

Write \(\phi_2\) for the planar Gaussian density,
\(\sigma^2=1-r^2\) and \(M_r\) for the Mehler kernel relative to
Gaussian measure. Consider points \(p\) where two distinct labels
tie for the maximum of \(V\) and have equal gradients. Only the
following transfers can approach such an equality from a label
occurring arbitrarily near \(p\). Occupation is up to null sets.

* A neighborhood is filled by label \(i\). One or both other labels
  \(j\) can be tied at \(p\).
* A neighborhood has a regular wall between two labels. The
  equal-gradient transfer goes from one of them, \(i\), to the
  missing label \(j\).

Indeed if both tied strict winners accumulate, their distinct
gradients follow from [the regular arc and triple analysis, G20](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions).
If just two winners accumulate, the implicit function theorem for
their contrast gives the regular wall and its two occupied sides.
In the pure case the gradient of every maximal contrast vanishes
at the contact by the local minimum property. For each indicated
transfer,
\[
 d_{pj}=e_j-e_i,\qquad
 H_{pj}=D^2(V_i-V_j)(p)\succ0 .
\]
This follows from [the interior ellipse test, FC4](THREE_CELL_FIRST_CONTACT_VARIATIONS.md#point-transfers-at-a-dormant-interior-score-tie)
or [the wall test, CC1](THREE_CELL_CENTRAL_INTERFACE_COMPACTNESS.md#inserting-a-missing-label-next-to-a-regular-wall).
Both Hessian tests apply at every radius for \(0<r<1\). For a fixed
ordered transfer \(i\to j\), intersect the closed set of maximal
ties with equal gradients with the closure of the strict winner
set of \(i\). Each point of this closed intersection is an isolated
zero of the gradient difference by invertibility of \(H_{pj}\).
Thus the intersection is finite on every compact set. Taking the
union over ordered transfers accounts for all needed sites. This
argument makes no Hessian assertion about the difference between
two absent labels at a pure site.

Fix any finite set of such sites, indexing the indicated transfers
by \(l=(p,j)\). Write \(p_l=p,\ d_l=d_{pj},\ H_l=H_{pj}\).
Let \(D_p\) be the tangent half-plane of the source cell at a wall
and the entire plane at a pure site. For nonnegative masses \(u_l\)
put
\[
 C_p(u)=\inf\ \phi_2(p)\sum_{l:p_l=p}
          \int_{E_l} y^\top H_l y\,dy,\qquad C(u)=\sum_p C_p(u),
\]
where the \(E_l\subset D_p\) at that site are bounded, measurable,
disjoint, and \(\phi_2(p)|E_l|=u_l\) in Lebesgue area. Scaling by
\(\sqrt t\) gives \(C(tu)=t^2C(u)\). For just one target, filling
sublevels of the quadratic form gives
\[
 C_p(u)=\frac{\sqrt{\det H_l}}{2\pi\phi_2(p)}u_l^2
\]
in the pure case and twice this amount at a wall. Indeed a full
sublevel of height \(h\) has area \(\pi h/\sqrt{\det H_l}\)
and average value \(h/2\). A half-plane through zero bisects
both the area and the integral. The joint infimum retains
disjointness if both targets occur at a pure site.

For each site take smooth coordinates \(x=\psi_p(y)\) satisfying
\(\psi_p(0)=p\), \(D\psi_p(0)=I\) and
\(d\gamma_2(\psi_p(y))=\phi_2(p)\,dy\), carrying \(D_p\) locally
onto the source side. In orthonormal coordinates \(x=p+(s,w)\)
with wall \(w=h(s)\), \(h(0)=h'(0)=0\), take the inverse of
\[
     (s,w)\ \longmapsto
     \left(s,\int_{h(s)}^w\frac{\phi_2(p+(s,v))}{\phi_2(p)}\,dv\right).
\]
Use \(h=0\) at a pure site. Transferring the patches
\(\psi_p(\sqrt t E_l)\) has exact masses \(tu_l\) for small positive
\(t\). Twice their adjusted score loss divided by \(t^2\) converges
to the cost of the chosen sets by Taylor expansion. Their quadratic
interaction divided by \(t^2\) converges, by continuity, to
\[
          M(u)=\sum_{l,k}u_lu_k(d_l\cdot d_k)M_r(p_l,p_k).
\]

## A strict point inequality from dilation

Use [the translation equations and dilation identity, G1–G6](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#translation-equations-on-an-unconstrained-space-of-speeds).
On a regular interface \(e=(i,j)\) orient \(N\) from \(i\) into
\(j\), with incidence \(d_e=e_i-e_j\) for outward motion of \(i\).
Write \(d\nu=\phi_2\,d\mathcal H^1\) on the tagged interface union,
\(a=|\nabla(U_i-U_j)|\), and set
\[
 \begin{split}
 \mathcal M g&=\int d_e g\,d\nu,\qquad
 W_g(x)=\int M_r(x,y)d_{e(y)}g(y)\,d\nu(y),\\
 Q_0(g)&=\|g\|_a^2-\int g(x)d_{e(x)}\cdot W_g(x)\,d\nu(x),
 \qquad \|g\|_a^2=\int ag^2\,d\nu .
 \end{split}
\]
For \(g\in L^2(a\,d\nu)\) with \(\mathcal M g=-\sum_l u_l d_l\),
\[
 C(u)-M(u)\ \ge\ 2\sum_l u_l d_l\cdot W_g(p_l)-Q_0(g).          \tag{FS2}
\]
First take a smooth speed compactly supported on regular interface
interiors away from the finite sites. Move each patch of interface
by signed normal distance \(tg\) and separately perform the point
insertions above. The first-order masses cancel. Two additional
regular bumps away from the sites on a spanning tree correct the
\(O(t^2)\) mass errors exactly by the implicit function theorem,
since their fluxes span the centered label plane. Such patches
exist by [complete adjacency](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#complete-adjacency).

For the resulting indicator change \(e'\), the gain is exactly
\(2\int V\cdot e'\,d\gamma_2+\langle e',T_r e'\rangle\).
On the regular patches the linear term contributes
\(-t^2\|g\|_a^2+o(t^2)\), since the normal derivative of
\(V_i-V_j\) is \(-a\) at zero distance. The regular signed changes
divided by \(t\), as Gaussian measures, converge weakly to
\(d_e g\,d\nu\), and the point changes to \(\sum_l u_l d_l\delta_{p_l}\).
All have uniformly bounded total variation on a fixed compact set
after this normalization. Thus the continuous Mehler interaction
has the corresponding limit, including the displayed mixed term.
Maximality and taking the infimum of point costs give (FS2).

The form is continuous by (G1) and the [weighted-space extension](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#negative-index-and-the-higher-hermite-blocks-at-a-maximizer).
The flux and each evaluation \(W_g(p_l)\) are continuous by
[the global reciprocal bound, IB1](THREE_CELL_GLOBAL_INTERFACE_BOUNDS.md#a-global-matrix-bound-on-volume-flux),
since \(M_r(p_l,\cdot)\) is bounded. Approximate by compact regular
speeds avoiding the sites, which have zero surface measure, and
restore their exact flux by the same two bumps. This proves (FS2)
in the stated space.

For translations \(s_v=v\cdot N\) and dilation \(b=x\cdot N\),
at **every** observation \(x\) we have
\[
 W_{s_v}(x)=-r^{-1}(v\cdot\nabla)U(x),\qquad
 W_b(x)=-x\cdot\nabla U(x)-\sigma^2 r^{-2}\Delta U(x).
\]
Indeed translating the source by \(tv\) subtracts \(tv\) from
the conditional mean, and dilation by \(1+t\) divides both the
mean and standard deviation by \(1+t\). Differentiating the
conditional density in its variance gives half its Laplacian in
the mean. The derivatives equal the displayed boundary integrals
by divergence, first on compact cutoffs and then by Gaussian decay
and [polynomial length growth](THREE_CELL_GLOBAL_INTERFACE_BOUNDS.md#polynomial-growth-of-the-network).
In particular these speeds have finite weighted norm.

Take the translation \(s\) with flux \(-\sum_l u_l d_l\), and
\(h=b-w\) where \(w\) is the translation with the flux of \(b\).
These choices exist by [full rank and the balanced dilation](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#balanced-dilation-at-an-endpoint-tie).
At a transfer site the gradient of \(d_l\cdot U\) vanishes and
its Laplacian is \(-\operatorname{tr}H_l\). Hence for \(g=s+\alpha h\)
the point pairing in (FS2), before the factor two, equals
\[
 \alpha B,\qquad B=\frac{\sigma^2}{r^2}\sum_l u_l\operatorname{tr}H_l .
\]
By (G2) the polarized form satisfies
\(Q_0(s,g)=-\kappa\langle s,g\rangle_a\), where
\(\kappa=(1-r)/r\), and \(Q_0(h)\ge0\) by balanced stability.
Thus the right side of (FS2) is
\[
 \kappa\|s\|_a^2+2\alpha(B+\kappa\langle s,h\rangle_a)-\alpha^2Q_0(h).
\]
At \(\alpha=0\) this recovers the translation term of
[FC6](THREE_CELL_FIRST_CONTACT_VARIATIONS.md#point-transfers-at-a-dormant-interior-score-tie).
Bound \(2\alpha\langle s,h\rangle_a\) below by
\(-\|s\|_a^2/2-2\alpha^2\|h\|_a^2\). Taking
\(\alpha=B/D\), \(D=1+Q_0(h)+2\kappa\|h\|_a^2\), gives
\[
 \boxed{C(u)-M(u)\ \ge
           \tfrac12\kappa\|s\|_a^2+B^2/D .}                    \tag{FS3}
\]
In particular the margin over the interaction is strictly positive
for every nonzero \(u\ge0\), even when the flux is already zero.
On this fixed finite list it bounds a positive constant times
\((\sum_l u_l)^2\).

## From patches to arbitrary edits

First work in the plane, allowing the masses of \(P\) to vary.
For the indicator change \(e'\), the priced deficit is exactly
\(2L-\langle e',T_r e'\rangle\). Use all critical sites in
\(\overline B_R\) described above. Choose disjoint neighborhoods
of radius
\(\delta\) in the coordinates there. Split \(e'=e_c+e_o\), putting
into \(e_c\) just the indicated transfers in those neighborhoods.
Write \(u_l\) for their Gaussian masses, \(m_c=\sum_l u_l\),
and \(L_c\) for their contribution to \(L\). The other edits have
mass \(m_o\) and loss \(L_o\).

By the coordinates and uniform Taylor expansion on the finite list,
\[
  2L_c\ge (1-O(\delta))C(u),\qquad
  \langle e_c,T_r e_c\rangle=M(u)+O(\delta)m_c^2 .
\]
For the first bound the actual sets in the coordinates are admissible
in the infimum, and positive definiteness absorbs the cubic errors.
For the second use the bounded kernel derivatives on a compact set.
Since \(M(u)\le C_1m_c^2\), (FS3) gives constants \(c_1,c_2>0\)
with \(C(u)-M(u)\ge c_1 C(u)+c_2m_c^2\). Choose and fix \(\delta\)
small enough to obtain
\[
 2L_c-\langle e_c,T_r e_c\rangle \ \ge\ c_3(L_c+m_c^2)        \tag{FS4}
\]
for some \(c_3>0\), by retaining a small fraction of \(2L_c\)
before applying its lower bound. If the list is empty, both sides
are zero.

For every remaining transfer from \(i\) to \(j\), consider the
compact closure of possible source positions in \(\overline B_R\),
using strict winners and deleting the open neighborhoods where
that ordered transfer is in \(e_c\). Every zero of \(V_i-V_j\)
on this closure has nonzero gradient. Indeed an equal-gradient
maximal tie approached by strict winners of \(i\) was included
in the list for this transfer. Thus on finitely many rectangles
covering the zeros there is a directional derivative bounded away
from zero, with direction fixed on each rectangle. Outside the
rectangles the score gap on the compact remainder is positive.

On each line in the selected direction in one rectangle, the
region with gap in \([0,t]\) has length at most \(C t\). The
projection of the covering disks onto the perpendicular axis has
length at most \(2\epsilon\). Summing over rectangles and ordered
pairs and using bounded Gaussian density gives
\[
 \gamma_2(\text{other edits with gap at most } t)
                   \le C_\delta\epsilon t,\qquad t>0 .
\]
For \(t\) above the fixed positive gap on the remainder use the
total disk area bound \(\pi\epsilon^2\), with \(\epsilon\le1\).
Taking \(t=m_o/(2C_\delta\epsilon)\) if \(m_o>0\) gives
\(m_o^2\le4C_\delta\epsilon L_o\). Ties of the original labels
have Gaussian measure zero, so the use of strict winners costs
nothing.

The interaction terms involving \(e_o\) have absolute value at
most \(C_R(m_o^2+m_o m_c)\) by kernel boundedness. Absorb the
mixed term first against half the \(m_c^2\) term of (FS4) and
a constant times \(m_o^2\). Now choose \(\epsilon\) small enough
that \(L_o\) pays for all these \(m_o^2\) terms, leaving at least
\(L_o\) from \(2L_o\). This proves (FS1) in the plane.

Finally the product Mehler operator satisfies
\[
     T_r^{(2)}\otimes T_r^{(d)}\ \preceq\ T_r^{(2)}\otimes I
\]
by the nonnegative Hermite eigenvalues \(r^n\le1\). Hence the
priced deficit is at least the mean planar priced deficit over
the \(z\)-slices, since \(A\) is independent of \(z\). Every slice
outside a null set satisfies the same disk restriction. Apply the
planar estimate and Jensen's inequality to the changed masses
to conclude (FS1).
