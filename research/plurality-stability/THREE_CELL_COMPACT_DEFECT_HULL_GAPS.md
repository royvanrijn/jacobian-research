# The hull of a compact simplex discrepancy must bridge a gap

Let \(A\) be an actual balanced planar three-cell Gaussian
noise-stability maximizer at \(0<r<1\), agreeing outside a compact
set with the centered regular simplex \(T\). Suppose it differs
from \(T\) on positive Gaussian measure. Write \(D\) for the
closure of the open set of strict-winner points with a different
reference label, after removing the reference rays. Let
\(C=\operatorname{conv}(D)\).

The support \(D\) cannot be convex, and \(C\) cannot be strictly
convex. In fact, if any sector center ray crosses the interior of
\(C\), its outer endpoint in \(C\) is interior to an exposed line
segment of \(C\) and has positive distance from \(D\). At least
one of the three center rays has this property. Any supporting
line of \(C\) that misses the origin meets \(D\) in only finitely
many points.

These restrictions apply to an isolated compact right-contact tie.
They use the actual winner rule, including the exclusion of an
open dormant score tie inside a pure cell.

## A transverse supporting line cannot touch a defect on a center ray

Use the balanced simplex sector centers \(w_1,w_2,w_3\) of unit
length, so \(w_1+w_2+w_3=0\). Write \(V_i=T_r1_{A_i}-\beta_i\) for
the adjusted scores. For \(i,j\) the two labels other than \(k\),
the full equality \(V_i=V_j\) holds on the line \(L_{ij}\) through
\(0\) parallel to \(w_k\). In fact all pair pressures vanish by
the compact exterior. Each sector loses positive Gaussian mass:
otherwise balance makes it agree almost everywhere with its
corresponding cell, and one-simplex-cell rigidity identifies the
entire partition.
[Exact score lines and mass loss in each reference sector](THREE_CELL_COMPACT_SIMPLEX_DISCREPANCY.md#every-label-must-receive-a-bounded-discrepancy)

Suppose \(p=t w_k\) with \(t>0\) belongs to \(D\) and
\(D\subset\{x:n\cdot(x-p)\le0\}\) for a nonzero outward vector
\(n\). Then
\[
                              n\cdot w_k=0.                 \tag{HG1}
\]
Indeed \(p\) lies in the interior of reference sector \(T_k\).
In the exterior open half of a sufficiently small ball about
\(p\) the ordinary label is \(k\) almost everywhere. By continuity
\(V_k\ge V_i,V_j\) throughout that open half-ball. Label \(k\)
strictly wins at points arbitrarily close to \(p\), since the
distinct analytic pair contrasts have null equality sets.
At least one wrong label also strictly wins arbitrarily close
to \(p\) by the definition of \(D\).

If both wrong labels approach \(p\), it is a genuine triple.
All pair gradients there are nonzero. For \(\ell=i,j\) the
function \(V_k-V_\ell\) is zero at \(p\) and nonnegative on the
exterior side. Its gradient at \(p\) is therefore a positive
multiple of \(n\), as can be seen by testing every direction
with positive normal component. It follows that the nonzero
gradient of \(V_i-V_j\) is also parallel to \(n\). The full
line equality on \(L_{ij}\) makes this gradient perpendicular
to \(w_k\). This proves (HG1) in the genuine case.

If only one wrong label, say \(i\), approaches \(p\), the
strict winner of \(j\) misses a neighborhood. A regular \(k,i\)
wall accumulates at \(p\) by the analytic jump stratification.
The finite-accumulation gradient bound (G20) gives
\(\nabla(V_k-V_i)(p)\ne0\), again a positive multiple of \(n\)
by the exterior inequality. If \(n\cdot w_k\ne0\), follow
\(L_{ij}\) from \(p\) in the inward direction. On a short open
segment there \(V_i=V_j>V_k\). The label \(j\) has no strict wins
in the neighborhood, so the ordinary label is \(i\) almost
everywhere in a small ball about every point of the segment.
The segment is a nonisolated dormant tie in a pure \(i\)-ball,
contrary to the point-transfer test (FC4). This completes the
proof of (HG1).
[Regular pair and triple gradients, G20](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)
[Dormant interior tie isolation, FC4](THREE_CELL_FIRST_CONTACT_VARIATIONS.md#point-transfers-at-a-dormant-interior-score-tie)

## A forced gap in the hull boundary

The interior of \(C\) meets each open reference sector because
\(D\) contains positive Gaussian mass of losses in each sector.
The complement of the three positive center rays and the origin
has three connected components. Each is the open angle between
two consecutive center rays and meets only two reference sectors.
Thus the open connected set \(\operatorname{int} C\) must meet a
positive center ray. The same argument covers the case
\(0\in\operatorname{int} C\).

For every such ray take its outer endpoint \(p=t w_k\) in \(C\).
If \(n\) is a supporting outward normal at \(p\), an earlier
point of that ray in the interior satisfies the strict supporting
inequality, giving \(n\cdot w_k>0\). By (HG1), \(p\notin D\).
Write \(F\) for the exposed face at this support. Since \(D\) is
compact and \(C=\operatorname{conv}(D)\), the face equals the
convex hull of \(D\) on its supporting line. In particular its
endpoints belong to \(D\). Thus \(F\) is a nontrivial segment
and \(p\) lies strictly between its endpoints. Compactness
leaves an open subinterval about \(p\) disjoint from \(D\):
\[
 \{t w_k:t>0\}\cap\operatorname{int} C\ne\varnothing
 \quad\Longrightarrow\quad
 \text{the outer endpoint lies in an exposed gap of \(D\).}   \tag{HG2}
\]
This rules out \(D=C\) and every strictly convex hull, including
hulls whose boundaries have corners. If the germ at zero is the
antipodal simplex, \(D\) contains a disk about the origin and
(HG2) applies on all three center rays.
[The two exact central germs](THREE_CELL_COMPACT_DEFECT_CENTRAL_TRIPOD.md#exact-germ-and-uniform-radius)

To see why any supporting line \(L\) missing \(0\) has only
finitely many contacts with \(D\), first recall that a whole
affine line of \(i,j\) score equality must be their reference
line. The proof uses only equality on the line and the compact
exterior: along a nonreference direction one of the two ends
has a nonzero limiting pair contrast, while a parallel offset
has zero limit along the forward end only at offset zero.
[Full-line limit test for straight interfaces](THREE_CELL_COMPACT_DEFECT_CENTRAL_TRIPOD.md#other-straight-active-segments-lie-on-their-reference-lines)
Consequently none of the three analytic pair contrasts vanishes
identically on \(L\). Every point of \(D\cap L\) away from the
reference rays lies in an open reference sector. Its correct
label approaches from the exterior of the support and a wrong
label approaches by definition of \(D\). It is therefore a
zero of one of the three pair contrasts. Such zeros are finite
on the compact portion of \(L\) containing \(D\cap L\).
The finitely many intersections with the reference rays add
only finitely many possible contacts. In (HG2) the entire
exposed face is consequently supported by finitely many
actual defect contacts.

## Forward supports and the two sides of an exposed face

Write \(\tau_k=-w_k\) for the forward reference ray direction
for the pair other than \(k\), and put \(a_k=\max_D x\cdot\tau_k\).
For any positive \(a_k\), in coordinates \((s,v)\) along and
perpendicular to \(\tau_k\), the face at \(s=a_k\) has at least
one actual contact in each closed half \(v\ge0,v\le0\). In
particular \(a_k\tau_k\) belongs to \(C\), even when it is absent
from \(D\).

In fact for \(s>0\) the reference slice consists of exactly
the two incident labels, one on each side of \(v=0\). Any
changed label on one half contributes a nonzero pair-contrast
defect with a fixed sign, and the sign is opposite on the
other half. By the transverse centered-Gaussian projection
identity (CD1), almost every changing slice with \(s>0\)
therefore has positive change measure on both halves.
Take such slices arbitrarily close to \(a_k\), which exist
because disagreement at strict winners is open and its
closure reaches the supporting line. Compactness yields
contacts in both closed halves. Their segment in \(C\) gives
the asserted axial point.

At least two \(a_k\) are positive. More quantitatively, if
\(\gamma_2(T_k\setminus A_k)\ge\epsilon>0\) for every label,
then for every distinct \(i,j\),
\[
             a_i+a_j\ge \sqrt{-\tfrac12\log(1-\epsilon)} .
                                                               \tag{HG3}
\]
Indeed \(w_k=-(w_i+w_j)\) for the remaining label \(k\), so
\(D\subset\{x:w_k\cdot x\le a_i+a_j\}\).
In \(T_k\), \(w_k\cdot x\ge |x|/2\). Thus the lost \(k\) mass
lies in the disk of radius \(2(a_i+a_j)\), and the Gaussian
mass of this disk is \(1-e^{-2(a_i+a_j)^2}\). The sum is
positive since the lost mass is positive. In particular the
second largest forward support is at least half the right
side of (HG3). For nonsimplex compact ties the mass parameter
\(\epsilon\) can be chosen uniformly on a compact positive
correlation band, by the compact-band one-cell separation.
[Uniform lost mass at a compact tie](THREE_CELL_COMPACT_SIMPLEX_DISCREPANCY.md#every-label-must-receive-a-bounded-discrepancy)

## Matching even contact orders on opposite sides of a forward face

Suppose \(a_k>0\) and the forward supporting line \(s=a_k\)
has no contact at \(v=0\). There are finitely many contact
points and there are some with each strict transverse sign.
At a contact \(p=(a_k,v_p)\), write \(x=s-a_k\) and \(t=v-v_p\).
The reference label \(\ell\) is constant in a small box about
\(p\) because \(v_p\ne0\). For every wrong label \(b\) whose
strict region approaches \(p\), the contrast \(V_\ell-V_b\)
has a nonzero gradient at \(p\), in the positive \(x\) direction.
This follows from regularity as in (HG1), using the true
reference label for \(x>0\). Thus its local equality is a real
analytic graph \(x=u_b(t)\). On the outside half-ball the
ordinary label is \(\ell\), so \(u_b(t)\le0\). The graph
cannot be identically zero because the full line \(s=a_k\)
cannot be a pair equality. Hence the leading term in each
\(u_b\) is \(-c_b t^{m_b}\), with \(c_b>0\) and even \(m_b\ge2\).
Nonapproaching labels are absent in a sufficiently small box.

Define \(m(p)=\max_b m_b\) and
\(c(p)=\min_{b:m_b=m(p)}c_b\). Up to null sets, for a slice
\(s=a_k-\delta\) near the face the changes in the box are the
points \(t\) with \(-\delta<\max_b u_b(t)\). This follows
from strict increase of \(V_\ell-V_b\) in \(x\) for the
approaching labels, and absence of the others. The maximum
of the finitely many roots has leading term
\(-c(p)|t|^{m(p)}\) on both sides. Thus the \(\gamma_{\sigma^2}\)-
weighted transverse change measure in that box is asymptotic
to
\[
      2 g_\sigma(v_p)c(p)^{-1/m(p)}\delta^{1/m(p)},
      \qquad \sigma^2=1-r^2,                                \tag{HG4}
\]
where \(g_\sigma\) is the centered one-dimensional Gaussian
density with standard deviation \(\sigma\). To see this,
bound each of the two leading root expansions between the
same limiting monomial times \(1-\eta\) and \(1+\eta\).
Solve those monomial inequalities in \(t\) and let
\(\eta\downarrow0\), with the density tending uniformly
to its value at \(v_p\) over the shrinking intervals.

For sufficiently small \(\delta\), all changes in that
slice lie in disjoint boxes around the finitely many contacts,
by compactness. The absolute pair-contrast defect on a changed
point is either one or two. Thus its weighted mass on each
transverse half is comparable to
\(\delta^{1/m_\pm}\), where \(m_\pm\) is the largest \(m(p)\) on
the corresponding side. The projection identity makes these
two masses equal for almost every slice, and therefore
\[
                              m_+=m_-.                      \tag{HG5}
\]
This necessary order matching concerns a forward face with
no actual axial contact. In the unique axial case the
reflected-cap description applies instead.
[Unique forward exposed cap](THREE_CELL_FORWARD_EXPOSED_CAP.md)

The gap assertion still permits hulls with exposed segments
and complicated networks behind them. Excluding those
networks would require further restrictions on actual
maximizers.
