# Six-component exclusion for a compact antipodal germ

Fix \(0<r<1\). Let \(A\) be an actual balanced planar
Gaussian noise-stability maximizer agreeing outside a bounded
set with a centered regular simplex \(T\). Suppose its central
germ is the antipode of \(T\). Then the strict winners of \(A\)
have at least six connected components. If there are exactly
six, the jump graph consists of the origin, one trivalent
junction on each of the six reference half-rays, the six radial
arms joining these junctions to the origin or to infinity, and
one compact analytic arc in each closed \(60^\circ\) chamber.
A compact arc can touch a chamber boundary tangentially at
an interior point. The six compact arcs form a closed circuit
separating the antipodal assignment from the reference assignment.

The six-component case entails a collision between a projected
endpoint and a projected interior critical point. More precisely,
for at least one reference line projection, the longitudinal
tangent vanishes at an endpoint of a compact arc and at an
interior point of a compact arc with the same projected value.
In particular, nonzero longitudinal endpoint tangents in all
three reference line projections exclude the six-component case.
The junctions may have collinear score gradients. No condition
is imposed on the six vertex radii or the size of the compact
discrepancy.

## The six-component network

Use the strict winners of the actual Gaussian scores \(U_i\).
Write \(w_i\) for the unit sector center of \(T_i\). The two
reference pair lines incident to winner \(i\) prevent a strict
component of \(i\) from leaving any open sector of those lines.
Indeed the two incident pair contrasts vanish on their full
lines. Compact agreement supplies an unbounded component in
\(T_i\) since \(i\) wins strictly along a distant neighborhood
of its center ray. The antipodal germ supplies a bounded
component in \(-T_i\). Thus there are at least six components.
If there are just six, label \(i\) occurs only within
\(T_i\cup(-T_i)\) up to null sets, for each \(i\). In any
open \(60^\circ\) chamber the two permitted assignments are
\(T\) and its antipode, denoted \(T^{-}\).
[Full reference pair lines and bounded receiving components](THREE_CELL_COMPACT_SIMPLEX_DISCREPANCY.md#every-label-must-receive-a-bounded-discrepancy)

Let \(G\) be the closure of the actual jump arcs and compactify
the plane by adding the exterior vertex at infinity. The
regularity and local finiteness in (G20) make this a finite
embedded graph with valence three or four at each finite
genuine triple. Away from a genuine triple, the actual regular
pair arc continues. The compact agreement means the only
unbounded portions are the three straight exterior arms, so
the vertex at infinity has valence three. One can insert a
degree-two vertex in each closed regular edge with no vertices.
The antipodal germ and the exterior signs force a genuine
triple on every open reference half-ray, in addition to the one
at the origin.
[Regular and collinear triple junctions, G20](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)
[The six half-ray junctions of an antipodal germ](THREE_CELL_COMPACT_DEFECT_CENTRAL_TRIPOD.md#genuine-triple-points-on-the-reference-lines)

Every open face of the graph contains a strict winner, by
the nullity of the analytic pair ties. One strict-winner
component cannot meet two faces. Hence its number \(F\) of
faces is at most six in this case. If \(C\) is the number of
graph components and \(n_j\) the number of valence-\(j\)
vertices, Euler's formula gives
\[
                     F=1+C+\frac{n_3+2n_4}{2}.           \tag{APC1}
\]
The lower bounds \(C\ge1\) and \(n_3+n_4\ge8\) force
\(F=6\), \(C=1\), \(n_3=8\), \(n_4=0\). In particular each
open half-ray contains exactly one genuine triple.
[The compactification and graph face formula](THREE_CELL_CONNECTED_NETWORK_TOPOLOGY.md#finite-subgraphs-and-proper-rays)

There is no genuine triple in the chamber interiors.
Along an open half-ray, the sign of the spectator score
relative to the tied pair changes at its unique genuine
triple, so one radial arm ends there. In each of the two
neighboring chambers, the strict label near the inward
portion of the half-ray differs from the strict label near
the outward portion. Hence one of the two remaining arms
enters each chamber, by local jump stratification. A compact
arc cannot cross into the neighboring chamber at a regular
point of the spoke, because one of its two labels is forbidden
there. It may touch the spoke tangentially and return to the
same chamber. An interval on the spoke is impossible because
the tag of the compact arc has a different reference line.
The origin has only its radial germs, and the compact arcs
do not escape to infinity. Every chamber therefore contains
one compact arc between its two endpoint vertices. An
additional closed arc would contradict the connectedness of
\(G\).

The interiors of two compact arcs in adjacent closed chambers
cannot touch at the same point. This would bring all three
labels to that point and give another genuine triple. Thus
the six compact arcs make a simple closed curve even when a
single arc touches a spoke. Across a radial arm both incident
chambers use the same choice between \(T\) and \(T^{-}\).
It follows that the bounded side of the closed curve is the
compact discrepancy, up to null sets.

## The jump of an analytic part of a projected mass

Put \(\sigma^2=1-r^2\). Let \(D\) be the discrepancy of
\(A\) from \(T\). In a reference pair line's orthonormal
coordinates \((s,v)\), orient \(v>0\) toward the side where
the reference projection of the first label of the pair is
larger. On \(D\) the change of the pair contrast from \(T\)
to \(T^{-}\) has sign \(-\operatorname{sgn}(v)\). Its
magnitude is two when the spectator's reference projection
lies strictly between the other two projections and one
otherwise. These cases have weights
\[
 q(s,v)=1+\mathbb 1_{\{|v|>\sqrt3|s|\}} .
\]
This follows by writing the three reference linear
projections, up to the longitudinal sign and relabeling, as
\(s,-s/2+\sqrt3 v/2,-s/2-\sqrt3 v/2\). The exact transverse
slice constraints reduce to
\[
 \int_{v>0}q(s,v)1_D(s,v)\phi_\sigma(v)\,dv
   =\int_{v>0}q(s,v)1_D(s,-v)\phi_\sigma(v)\,dv
                        \qquad\text{for almost every }s. \tag{APC2}
\]
Here \(\phi_\sigma\) is the centered scalar Gaussian density
of variance \(\sigma^2\). One can subtract mirror-matched
chambers on both sides of this identity.
[Exact weighted slice constraints, CD1](THREE_CELL_COMPACT_SIMPLEX_DISCREPANCY.md#every-label-must-receive-a-bounded-discrepancy)

For a projected coordinate \(s_0\ne0\), expand the chamber
contributions in (APC2) in convergent one-sided Puiseux
series. Keep the integer-power terms, writing them in signed
powers of \(s-s_0\) on both sides. The integer-part jump is the
analytic germ on the right minus the resulting analytic germ
on the left. Internal projection critical points of a regular
arc give zero integer-part jump. To prove this, use a regular
analytic parameter \(z\) in which \(s-s_0=\epsilon z^m\),
where \(\epsilon=1\) or \(-1\). Such a parameter exists by
taking a real analytic root of the nonzero factor in the
first nonvanishing Taylor term. On a chamber \(q\) is constant.
The contribution is evaluated by taking the Gaussian
primitive at the transverse coordinate \(v(z)\). If \(m\)
is odd, the analytic-function terms with degrees divisible
by \(m\) give the same germ in signed powers of \(s-s_0\)
on both sides. If \(m\) is even, the two roots occur on one
side only. Their difference keeps only odd powers of
\(|s-s_0|^{1/m}\), so none is an integer power.

These expansions can be added because there are finitely
many chamber arcs and finitely many critical points over
\(s_0\). An arc cannot have constant longitudinal coordinate
on an open segment, since the only straight active segments
of a compact defect are on the reference pair lines. Every
arc extends analytically through its endpoints by the
nonvanishing pair gradients in (G20). Finiteness therefore
follows from analyticity on compact parameter arcs. One can
derive each local contribution by restricting the slice to
small disjoint neighborhoods of its boundary intersections
at \(s_0\), including the spoke endpoints. Endpoints of the
neighborhoods can be chosen off the remaining boundaries.
Unchanged intervals and ordinary crossings contribute
analytic functions on both sides, which have zero jump.
The same is true at an interior point where an arc touches
its chamber's spoke. The touch has even order because the
regular analytic arc stays on one side. Its tangent is along
the spoke and so its longitudinal projection is nonzero
along all three reference directions. The label near the
spoke is unchanged on the two sides of the touch. The local
integral from spoke to arc is therefore analytic through its
projected coordinate, using the constant weight in that
chamber.
[Straight active segments and their reference lines](THREE_CELL_COMPACT_DEFECT_CENTRAL_TRIPOD.md#other-straight-active-segments-lie-on-their-reference-lines)

For a chamber endpoint \(p\), write the bounding reference
spoke as \(v=b(s)\) near \(p\) and the compact arc as
\(v=c(s)\). We use this comparison only when \(s_0\ne0\)
and the spoke is a graph in \(s\). First suppose the arc is
also a graph for this projection. The integer-part jump from this endpoint is, up to one common sign, the Gaussian
integral from the spoke to the arc in the direction into
the chamber, with the chamber's \(q\)-weight. In the
chamber above \(b\) this is the analytic germ
\[
                    q\int_{b(s)}^{c(s)}\phi_\sigma(v)\,dv,
                                                               \tag{APC3}
\]
and the order of the limits is reversed for a chamber
below \(b\). To check the jump, suppose \(D\) is present
adjacent to the spoke for \(s<s_0\) and absent adjacent
to it for \(s>s_0\). If the arc extends to the left it
bounds the \(D\)-portion from the spoke on the left,
with no such interval on the right. If it extends to
the right it bounds the removed interval from the spoke
on the right, with the whole collar present on the left.
In both cases the jump is minus the stated signed germ.
If the order along the spoke is reversed the sign is
plus. Thus the sign is the same for mirrored endpoints.

The signed arc displacement from the spoke has odd order
at each junction. In the spoke's own coordinates the third
label's contrast against either of the two tied labels is
the same function on the spoke. It changes sign at the
junction and so has an odd-order zero. If the arc is transverse
to the spoke, their contact has order one. Otherwise the projection along the spoke is
regular on the arc, and the transverse derivative of the
pair contrast is nonzero by (G20). Writing the pair contrast
as its restriction to the spoke plus the transverse
coordinate times an analytic nonzero factor shows that its
off-spoke root has the same odd order. Changing to any
projection regular on the arc and the spoke changes the
longitudinal parameter by an analytic local diffeomorphism
and the signed transverse displacement by a nonzero factor.
It therefore preserves odd order.

Suppose now that no endpoint with a zero projected tangent
shares its projected value with an interior critical point
of a compact arc. This condition is used only at a comparison
with a critical endpoint. At any of the comparisons below,
there are either two reflected endpoints, one in each
half-plane, or two incidences of one vertex. The absence
of additional vertices at that value is checked each time.
If an endpoint has a zero projected tangent, its longitudinal
displacement has order \(m\ge2\) in a regular parameter
starting at the endpoint. Its transverse displacement from
the spoke has order one in that parameter, since the spoke
has nonzero longitudinal projection. The endpoint contribution
apart from the analytic collar terms is one-sided and has
leading exponent \(1/m\) in the projected coordinate.
This is the same slice calculation as (APC3), using the
one-sided inverse Puiseux series instead of an analytic
inverse. All interior contributions are analytic through
this value by the no-collision condition.

A single critical incidence cannot satisfy the projected
equality. Its leading noninteger power cannot cancel
against the other incidence, which would have only
integer powers. Two incidences at one vertex cannot
both be critical for these projections. Their tangent
lines would coincide and force collinear score gradients,
so the radial arm at that vertex would also have a
critical tangent. But its direction is a reference
half-ray and has nonzero projection. Thus comparisons
of two incidences at one vertex have ordinary
analytic projected graphs.

If the two incidences are at reflected endpoints and
both are critical, their one-sided contributions must
occur on the same side of \(s_0\), since otherwise
the leading noninteger power on each side would
remain uncanceled. On the opposite side the analytic
background terms agree, and hence agree as analytic
germs. On the active side the two full primitive
germs then agree, with the same bounding spoke and
weight. This identifies the two actual arc germs by
strict monotonicity of the Gaussian primitive.

## Identifying reflected arcs

Index the reference half-rays by \(j\bmod 6\) in order
around the origin and let \(p_j\), \(R_j>0\), and \(B_j\)
denote the vertex, its radius, and the arc from \(p_j\)
to \(p_{j+1}\). Let \(J_j\) be reflection in the reference
line through \(p_j\). Suppose
\[
                    2R_j\notin\{R_{j-1},R_{j+1}\}.       \tag{APC4}
\]
Project on this line with positive orientation toward \(p_j\).
The only other positive vertex projections are
\(R_{j-1}/2,R_{j+1}/2\), so the vertex \(p_j\) is isolated
at \(s_0=R_j\). At its two incident chamber endpoints,
folding the negative side puts both on the same spoke
\(v=0\) and gives the same \(q\)-weight. The endpoint comparison above
makes both incidences regular for this projection. By (APC2) and (APC3) the
Gaussian primitive germs are equal, so the arc graphs
agree as analytic germs. Their odd-order contact with the
spoke puts both incidences on the same actual side of
\(s_0\) after reflection. Analytic continuation identifies the
entire arcs. Equality on an open subarc persists at any regular continuation point
for both arcs by the analytic graph representation. If one
arc met a bordering spoke at an endpoint while the other
touched it at an interior point, their common analytic germ
would have both odd and even contact order there. This is
impossible. The matched arcs therefore have the same other
endpoint after reflection, and \(R_{j-1}=R_{j+1}\).

The two adjacent chamber discrepancies now agree under
reflection. In the open chamber the two assignments under
comparison have identical binary jump curves. Their agreement
indicator extends locally constantly through each regular
jump, since both switch between \(T\) and \(T^{-}\) there.
It is constant throughout the chamber and equals one near
the origin. Subtract these two chambers in (APC2). The next
two endpoints,
\(p_{j-1}\) and \(p_{j+1}\), project to the same
positive coordinate \(R_{j-1}/2\). All other remaining
vertex projections are negative. Compare their projected
contributions by the preceding endpoint analysis on the
common reflected bounding spoke. This identifies the next two
arcs and gives \(R_{j-2}=R_{j+2}\). In particular
\[
        J_jB_j=B_{j-1},\qquad
        J_jB_{j+1}=B_{j-2}\qquad\text{under (APC4)}.       \tag{APC5}
\]

Take the largest radius at \(j=0\). Then (APC4) holds
and the six radii are of the form
\((R,P,Q,c,Q,P)\). If \(c\ne Q/2\), the opposite
vertex \(p_3\) is isolated at its projection \(-c\)
after subtracting the first four matched chambers.
The same-vertex comparison applies to the final two
arcs. They are reflections across \(J_0\), giving full symmetry
of \(D\).

## The radii where isolation fails

It remains to consider \(c=Q/2\). If \(P=c\),
(APC4) holds at \(j=2\). Its second conclusion in
(APC5) gives \(R=Q\). There are then three alternating
largest vertices \(0,2,4\), and (APC4) holds at all
three. The final two arcs agree across \(J_0\):
indeed \(B_2=J_2B_1\) and \(B_3=J_4B_4=J_4J_0B_1\)
by the first matching at \(2,4\) and the second
at \(0\). Since \(J_4J_0=J_0J_2\), this gives
\(B_3=J_0B_2\).

If \(P\ne c\), (APC4) must fail at \(j=2\), since
its two adjacent radii differ. As \(c=Q/2\), this
gives \(P=2Q\). The same argument at \(j=1\), using
\(R\ge P>Q\), gives \(R=2P\). Thus the only remaining
pattern is \((8c,4c,2c,c,2c,4c)\).

In this pattern the projection of \(p_3\) onto
either of the other two reference lines is isolated
from the other vertex projections when orienting
those lines toward \(p_2\) and \(p_4\), respectively.
It is \(c/2\) in both, whereas the other positive
projections are \(2c\). The two remaining arc
germs at \(p_3\) can now be compared by the two
oblique versions of (APC2). Use \(u,v\) centered
at \(p_3\), with \(u\) longitudinal outward along
its own half-ray and the positive \(v\) side toward
\(p_2\). Set \(a=1/2\), \(b=\sqrt3/2\), and \(s_0=c/2\).
For projection sign \(\epsilon\in\{+1,-1\}\),
write \(L_\epsilon(C)\) for the signed Gaussian
primitive difference from the spoke to the arc
\(C\) in the positive \(v\) direction. The arc
is a graph for both oblique projections by the
same-vertex endpoint analysis above, so these
are analytic germs. The normal coordinate of the
spoke is \(-\epsilon\sqrt3s\), and at fixed \(s\)
its normal displacement to the arc is \(2v\).
The chamber toward the positive oblique projection
has \(q=1\) there and the other has \(q=2\). For
the negative projection these weights are reversed.
Writing \(C_+,C_-\) for the arcs on the positive
and negative \(v\) sides, their two integer-part
jump equations are
\[
                 L_+(C_+)=2L_+(C_-),\qquad
                 2L_-(C_+)=L_-(C_-).                       \tag{APC6}
\]

If either arc is tangent to the spoke, the triple is
collinear and both are tangent to the spoke. This
follows because at a noncollinear triple the three
linear winner angles are strictly between zero and
\(\pi\). In the collinear case both arcs have graphs
\(v=f_\pm(u)\) with slopes \(m_\pm=f'_\pm(0)=0\).
Otherwise use \(u=g_\pm(v)\), and write
\(\nu_\pm=g_\pm'(0)\). The derivative of each signed
primitive, up to a common positive density factor
and the factor two, is \(1/(a\nu_\pm+\epsilon b)\).
Thus (APC6) gives
\[
              a\nu_- -2a\nu_+=b,\qquad
             2a\nu_- -a\nu_+=b.
\]
Hence \(\nu_+=-1/\sqrt3,\ \nu_-=1/\sqrt3\).
The two arc graphs also exist as \(v=f_\pm(u)\)
in this case, with slopes \(m_+=-\sqrt3,m_-=\sqrt3\).
For either slope pair the oblique germs now read
\[
 \begin{split}
 L_\epsilon(f)(s)
     &=\Phi_\sigma(-\epsilon\sqrt3s+2f(u))-
                         \Phi_\sigma(-\epsilon\sqrt3s),\\
 s&=s_0+a u+\epsilon b f(u),\qquad f(0)=0 ,
 \end{split}                                                \tag{APC7}
\]
with \(L_\epsilon(C_\pm)=L_\epsilon(f_\pm)\).

Every higher-order coefficient is determined by
the lower ones and (APC6). Indeed, changing \(f\)
by \(d u^n+O(u^{n+1})\) at order \(n\ge2\) while
keeping its slope \(m\) changes the coefficient
of \((s-s_0)^n\) in \(L_\pm(f)\) by
\(\phi_\sigma(\mp\sqrt3s_0)d/(a\pm bm)^{n+1}\).
This follows by subtracting the two inverse equations
for \(u\), then Taylor expanding \(f(u)\).
If both slopes are zero, the resulting matrix is
\(a^{-n-1}\begin{pmatrix}1&-2\\2&-1\end{pmatrix}\),
which is invertible. The identically zero pair solves
(APC6) with these slopes, so uniqueness of all higher
coefficients would place both curves on the spoke.
This contradicts their presence in the open chambers.
At the other slopes the matrix for (APC6), after
canceling the common density, is
\[
 \begin{pmatrix}
 (-2a)^{-n-1}&-2(4a)^{-n-1}\\
 2(4a)^{-n-1}&-(-2a)^{-n-1}
 \end{pmatrix}.
\]
Its determinant is \(4(4a)^{-2n-2}-(-2a)^{-2n-2}\),
which is nonzero. Reflection of the two germs in
their own line takes \((f_+,f_-)\) to
\((-f_-,-f_+)\). Since \(\Phi_\sigma(-x)=1-\Phi_\sigma(x)\),
this exchanges the two equations in (APC6) up to
sign and preserves the first slopes. Inductive
uniqueness of the Taylor coefficients and analyticity
therefore give \(f_+(u)=-f_-(u)\).
The same analytic continuation as above matches
the final two entire arcs across \(J_0\).

In each radius pattern \(D\) is reflection invariant
across \(J_0\). This reflection exchanges the same
pair of labels in both \(T\) and \(T^{-}\).
Since the choice between them is determined by \(D\),
the spectator cell of \(A\) is symmetric about \(J_0\).
The spectator bisector rigidity forces \(A=T\),
contradicting the antipodal germ.
[Spectator bisector rigidity, CD5](THREE_CELL_COMPACT_SIMPLEX_DISCREPANCY.md#a-spectator-bisector-forces-the-simplex)
