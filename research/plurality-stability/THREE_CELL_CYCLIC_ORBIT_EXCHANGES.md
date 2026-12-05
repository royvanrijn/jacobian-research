# Finite cyclic orbit exchanges at three-cell Gaussian maximizers

Fix \(0<r<1\) and an ordinary balanced planar three-cell Gaussian
maximizer \(A\). Let \(R\) rotate by \(120^\circ\), let
\(\omega=e^{2\pi i/3}\), and encode the label as \(u(x)\in\{1,\omega,\omega^2\}\).
Use the complex Gaussian inner product \(\langle f,g\rangle=\int\bar f g\,d\gamma\)
and write \(Q(g)=\langle g,T_rg\rangle\), also for vector-valued \(g\) with
the sum over components. The same-label identity gives
\[
 S_r(A)=\frac13+\frac23 Q(u).
\]
The three physical rotation characters are
\[
 u_k(x)=\frac13\sum_{j=0}^2\omega^{-kj}u(R^jx),\qquad k=0,1,2.
\]
They satisfy \(u_k(Rx)=\omega^ku_k(x)\). Their ranges are mutually
orthogonal for both the ordinary \(L^2(\gamma)\) inner product and
the \(T_r\) quadratic form. For the positive orientation in the
cyclic-projection criterion (CDE2), its squared defect is
\(\frac23[Q(u_0)+Q(u_2)]\). The negative orientation interchanges
indices 1 and 2.
[Cyclic dilation entry](THREE_CELL_CYCLIC_DILATION_ENTRY.md)

## OE1. Exact orbit types and rotation cuts

The ordered labels on each \(R\)-orbit have one of four types.
Write \(E_0\) for the all-equal type, \(E_+\) and \(E_-\) for
the all-distinct types in the positive and negative order,
and \(D\) for the two-equal type. The four sets are invariant under \(R\).
On \(E_0,E_+,E_-\) respectively only \(u_0,u_1,u_2\) is nonzero
and it has modulus one. On \(D\), all three squared moduli are \(1/3\).
For the last statement, the orbit has the form \((a,a,b)\) up to
cyclic position, and \(|2a+b|^2=|b-a|^2=3\) for distinct roots.

Set \(V=(u_1,\bar u_2)\). For every \(R\)-invariant measurable \(E\),
put \(V_E=1_EV\) and
\[
 C_E=\langle V_E,T_r V_{E^c}\rangle.
\]
Replacing \(u(x)\) by \(u(R^jx)\) on \(E\), for \(j=1,2\), preserves
ordinary label masses. This map is a measure-preserving bijection
on \(E\) and acts as the identity on the complement. It fixes \(u_0\)
and multiplies \(V_E\) by \(\omega^j\).
The self energies remain unchanged, so maximality in both comparisons gives
\[
  \operatorname{Re}C_E\ \ge\ {|\operatorname{Im}C_E|\over\sqrt3}.
                                                            \tag{OE1}
\]
Indeed the two gains in \(Q\) are
\(2\operatorname{Re}[(\omega^{-j}-1)C_E]\).
Equivalently, if \(\psi(x)\) is the sum of components of
\(\overline{V(x)}\,T_rV(x)\), then
\[
 \operatorname{Re}\int_E\psi\,d\gamma-
 \frac1{\sqrt3}\left|\operatorname{Im}\int_E\psi\,d\gamma\right|
 \ \ge\ Q(V_E).
\]
The right side may be bounded below using any finite Hermite head
of the same orbit-restricted assignment.

## OE2. Coexistence of opposite orientations needs mixed orbits

Write \(U_+=1_{E_+}u_1\), \(U_-=1_{E_-}u_2\), \(D_k=1_Du_k\),
and \(Q_\pm=Q(U_\pm)\). On \(E_-\), replace \(u\) by \(\zeta\bar u\)
for \(\zeta\in\{1,\omega,\omega^2\}\). The orbit has all three labels,
so this operation is exactly balanced. It is ordinary and moves
\(U_-\) from sector 2 to \(\zeta\bar U_-\) in sector 1 without
changing its self energy. Orthogonality and maximality give
\[
 \max_{\zeta\in\{1,\omega,\omega^2\}}
 \operatorname{Re}\langle\zeta\bar U_-,T_r(U_++D_1)\rangle
       \le \operatorname{Re}\langle U_-,T_rD_2\rangle.        \tag{OE2}
\]
The same calculation holds on every invariant subset of \(E_-\),
with the unaltered part of \(U_-\) included in the original
sector 2 cross term.

The maximum of the real parts of a complex number after the three
phase rotations is at least half its modulus. Cauchy--Schwarz
for \(Q\) and the triangle inequality therefore give
\[
 |\langle\bar U_-,T_rU_+\rangle|
 \le\sqrt{Q_-}\bigl(2\sqrt{Q(D_2)}+\sqrt{Q(D_1)}\bigr).
\]
Both \(D_1,D_2\) have global Gaussian mean zero, and
\(\|D_k\|_2^2=\gamma(D)/3\). Thus \(Q(D_k)\le r\gamma(D)/3\).
Conjugating the pure positive type instead gives the symmetric
bound and proves
\[
 |\langle\bar U_-,T_rU_+\rangle|
       \le\sqrt{3r\,\gamma(D)\min(Q_+,Q_-)}.                 \tag{OE3}
\]

Put \(a_\pm=\|\Pi_1U_\pm\|_2\). The positive rotation sector in
the complex degree-one chaos is one-dimensional, so the modulus
of the degree-one pairing of \(\bar U_-\) with \(U_+\) is
\(a_-a_+\). Hermite orthogonality and Cauchy--Schwarz on the
other degrees give
\[
 |\langle\bar U_-,T_rU_+\rangle|
 \ge\Bigl[
  r a_-a_+
    -\sqrt{(Q_--r a_-^2)(Q_+-r a_+^2)}
 \Bigr]_+.                                                 \tag{OE4}
\]
In particular suppose \(Q_\pm>0\) and
\(r a_\pm^2\ge \vartheta Q_\pm\) for \(1/2<\vartheta\le1\).
Then
\[
  \gamma(D)\ \ge\frac{(2\vartheta-1)^2}{3r}\max(Q_+,Q_-).
                                                               \tag{OE5}
\]
For \(\vartheta=3/4\), the coefficient is \(1/(12r)\).
These are necessary conditions for actual maximality throughout
every interior correlation band.

## OE3. Three-arm tangents in the absence of mixed orbits

Suppose now that \(\gamma(D)=0\). Multiply \(u\) on \(E_+\) and
\(E_-\) by independently chosen phases \(\omega^a,\omega^b\).
All nine resulting partitions are ordinary balanced maximizers.
Balance holds separately on every modified orbit and the energy
is unchanged by rotation-character orthogonality. These variants
leave the three orbit types unchanged. Also (OE2) implies that
moving all \(E_-\) to the positive character by any of the three
conjugations preserves maximality: the right side is zero, the
three left sides sum to zero, and hence each is zero.

At any genuine noncollinear triple for any of the nine variants,
the three open tangent sectors have one common orbit type.
Here the orbit type of a direction refers to the limiting angular
label pattern at \(x,Rx,R^2x\), away from the finite set of
score tangent directions. Stationary score regularity gives each
rotated partition at most three angular label intervals at any
point. A noncollinear genuine triple has exactly three, each
of angle strictly less than \(\pi\). Every other nonconstant
angular pattern consists of two half-planes. If exactly two
strict winners accumulate at the point, exclude the third
from a small neighborhood and use an accumulating binary
jump arc from the local finite analytic stratification.
Its pair gradient at the point is nonzero by (G20), and the
first-order pair gap determines both half-planes. If three
strict winners accumulate and their gradients are collinear,
(G20) gives distinct gradients and the two extreme gradients
win the two half-planes. Directions on the dividing line do
not enter the angular overlay.
[Regular interfaces and isolated junctions](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)

To see the assertion, fix a triple point of the selected variant
and overlay the angular patterns from its three rotated locations.
The labels on a direction in the overlay are either all equal
or all distinct, since any violating open angular interval
persists on a small open sector and contradicts \(\gamma(D)=0\).
The adjacent tuples at each overlay boundary differ in at least
two positions. Each of the three component partitions has at most
three angular jumps, giving at most four overlay sectors.

With three overlay sectors suppose two have different types.
Choose phases to merge their labels and leave the third label
different. This is possible even if the third sector shares the
type of one of the merging pair, since the original three labels
are distinct and a common phase preserves distinctness. If all
three types differ, one may merge either chosen pair and use the
available phases to keep the third label different. The resulting
binary angular pattern contains a sector exceeding \(\pi\), since
the unmerged original sector had angle less than \(\pi\). This
contradicts the binary tangent rule.

With four overlay sectors, number them \(A,B,C,D'\) cyclically so
their original labels are \(0,0,1,2\). The type of \(A\) differs
from that of \(B\), since a type and the first label determine
the full tuple. The combined angle of \(C,D'\) exceeds \(\pi\).
If those two types differ, choose phases merging their labels.
The new common label must occupy the whole circle by the tangent
rule. At least one of \(A,B\) shares the type of \(C\) or \(D'\),
and its originally different label prevents this. Hence \(C,D'\)
have one type \(s\). If the type of \(A\) differs from \(s\),
choose phases merging the opposite sectors \(A,C\). The sector
\(D'\) cannot share the merged label. The sector \(B\) cannot
share it if its type is \(s\), and its phase can be chosen to
keep it different if it has the remaining third type. These
phase choices are available even if the unchanged type 0 is
the remaining type: one uses the common phase freedom of the
other two types to select the merged label. Thus \(A,C\) give
two disconnected angular intervals with the same label, again
impossible. If the type of \(A\) is \(s\), then the type of \(B\)
differs from \(s\). The same contradiction is obtained by
merging \(B,D'\), since \(A,C\) both stay different. This
excludes four overlay sectors.

The same orbit type in fact holds on an ordinary neighborhood
of such a triple, up to null sets. All three rotated points
have three distinct tangent labels of positive openings, since
one common orbit type makes each component a permutation of
the original tangent labels. In particular all three triples
have noncollinear gradients. Each tangent ray is therefore the
tangent of a single local analytic separating arc for each of
the three copies. If these three arcs differ, choose a narrow
wedge between the distinct arcs at a sufficiently small radius.
Only a nonempty proper subset of the three coordinates has
switched labels there. Between two distinct tuples of one
fixed type, every such partial switch produces a two-equal
tuple. For the all-equal type this follows by counting the two
labels, and for either pure type it follows because the full
switch moves all three cyclic labels by the same nontrivial
cycle. The wedge would give \(\gamma(D)>0\).
Thus the three separating arcs coincide exactly, and the
neighborhood has one orbit type. In particular a genuine
noncollinear triple at a nonzero \(x\) entails genuine
noncollinear triples also at \(Rx\) and \(R^2x\).

At the origin, the common type of a noncollinear genuine triple
must be one of \(E_+,E_-\), and each opening is \(120^\circ\).
In the monochromatic type each tangent label interval would be
invariant under \(R\), which is impossible for a nonempty proper
angular interval. In either all-distinct type, \(R\) cyclically
permutes the three nonempty intervals, so they have equal lengths.

## OE4. Entry without a bound on the opposite orientation

On \([.90,.91]\) suppose \(\gamma(D)=0\) and
\[
                       Q(u_0)\le 3.84\cdot10^{-14}.         \tag{OE6}
\]
Then \(A\) is the simplex. By the three conjugations in OE3,
each completed assignment is an ordinary maximizer with only
sectors 0 and 1. Its squared noncyclic defect is
\((2/3)Q(u_0)\le (1.6\cdot10^{-7})^2\), so the cyclic
dilation entry theorem makes each completion a centered simplex.
In particular \(E_0\) is null. The three completions agree
pointwise on \(E_+\) and have all distinct labels on \(E_-\).
If both sets have positive measure these two patterns cannot
occur for three positively oriented centered simplexes. Their
agreement on a positive-measure set puts the three angular phase
shifts, after choosing lifts modulo \(2\pi\), in one interval of
length strictly less than \(120^\circ\). The three shifted
angles then meet at most two of the three reference sectors
at any common angle. This contradicts the distinctness on
\(E_-\). Thus at most one pure orientation occurs, and \(A\)
is one of the completed simplexes or its global conjugate.

One sufficient condition for (OE6) is
\(\gamma(E_0)\le4.6\cdot10^{-14}\). Indeed without \(D\),
\(u_0\) has zero mean by balance and zero degree-one projection
by rotation invariance, so \(Q(u_0)\le r^2\gamma(E_0)\).
This entry allows arbitrarily large individual \(Q_+\) and
\(Q_-\) in its hypotheses.

## OE5. Obstruction to an exterior-independent repair of \(E_0\)

One possible next comparison would replace the all-equal
orbit sector by a pure cyclic assignment, using only the
self energy on its support. The following construction rules
out that comparison. It applies uniformly on \([.90,.91]\).

Let \(E\) consist of three radial annuli with left radii
\(3,6,9\) and the same small, positive Gaussian mass \(\epsilon\)
per annulus. Give the annuli the three distinct constant labels,
and omit the complement from the restricted stability. This is
a balanced assignment on \(E\).
Every pure cyclic assignment on \(E\) has circular widths \(1/3\).
For this restricted same-label energy, the circular
rearrangement comparison in (CL2) bounds the pure cyclic
assignment by the restriction of the centered simplex to \(E\).
Even this simplex restriction has strictly smaller energy than
the annular constant assignment for all sufficiently small
\(\epsilon\), uniformly on the band.

For the proof divide both restricted energies by
\(\epsilon^2\) and let \(\epsilon\) decrease to zero.
The kernel integrals on each annulus pair tend uniformly to
the Gaussian radial coefficients evaluated at their left
radii \(R_i=3i\). This follows by continuity on compact radius
and correlation intervals. Write \(d=1-r^2\) and
\[
 B_{ij}=\frac{rR_iR_j-r^2(R_i^2+R_j^2)/2}{d}.
\]
An off-diagonal annulus pair contributes nothing to the
constant assignment and at most \(d^{-1}e^{B_{ij}}\) to the
simplex, by bounding \(\cos\theta\le1\) in the angular kernel.
Among the distinct pairs \(B_{23}\) is largest. Indeed
\(B_{13}<B_{23}\) by increasing the smaller radius, and
\(B_{23}-B_{12}=36r(1-r)/d>0\). Also
\[
     B_{33}-B_{23}=\frac{9r(3-5r/2)}d>27 .
\]
Thus all six ordered off-diagonal terms cost at most
\(36 e^{-27}e^{B_{33}}\), since \(6/d<36\).
All three diagonal comparison terms are nonnegative.
The \(3,3\) diagonal contributes at least
\[
    \frac{e^{-1/2}}{4\pi (2\pi/3) rR_3^2}e^{B_{33}}
           >\frac{e^{B_{33}}}{7776}.
\]
To see this retain only positive relative angles
\(\theta\in[1/(2\sqrt a),1/\sqrt a]\), where \(a=rR_3^2/d>1\).
There the constant assignment's angular agreement exceeds the
simplex's by \(\theta/(2\pi/3)\), and \(e^{a\cos\theta}\ge
e^{a-1/2}\). The folded angular measure is \(d\theta/\pi\).
The stated constant follows by interval length and
the crude bounds \(e^{-1/2}>1/2,\ \pi<4,\ 2\pi/3<3,\ r<1\).
Since \(36 e^{-27}<36\cdot2^{-27}<1/7776\), the strict gap survives positive
sufficiently small \(\epsilon\). This comparison concerns
restricted energy only. It leaves open a replacement using
interactions with the actual cells outside \(E\).

These are restrictions on tangent patterns and on both orientation
energies. They allow all-equal orbits on a set of positive measure
and do not bound the full cyclic projection defect by the CDE entry
radius. In particular (OE3) becomes vacuous when the opposite
orientation is absent or its complex overlap is small. A
middle-band exclusion would require a further condition on the
energies of the all-equal and two-equal types or an argument making
some opposite-orientation overlap compulsory.

The [common-price seam comparison](THREE_CELL_CYCLIC_MONO_PURE_GLUING.md)
proves simplex rigidity for radial all-equal support and excludes
rotation-invariant type seams under its stated regularity conditions.
