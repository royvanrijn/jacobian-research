# Three weighted projections determine an isolated triple junction

Let \(A\) be an actual balanced planar three-cell Gaussian
noise-stability maximizer at \(0<r<1\), agreeing with a centered
regular simplex \(T\) outside a disk. Assume that its interfaces
form a finite analytic network whose finite vertices are trivalent
genuine triple points. Closed regular edges without vertices are
allowed. A triple is transverse if the differentials of two
independent pair-score contrasts are linearly independent.

Index a pair by its missing label. Let \(v_i\) point along the
forward reference ray for pair \(i\), let \(J\) be counterclockwise
rotation by a right angle, and put \(n_i=Jv_i\), \(L_i=\mathbb Rv_i\).
The \(v_i\) are separated by \(120^\circ\).
Call a triple \(p\) isolated under the three projections if, for
each \(i\), no other vertex has projection \(p\cdot v_i\), and
none of the three incident tangents at \(p\) is perpendicular
to \(v_i\). Other regular edges may have projection tangencies at
those same values.

Such a vertex is transverse, and its incident tangent lines are
parallel to their respective reference pair lines. The three arcs have analytic
equations near \(p\) of the form
\[
      p+u v_e+h_e(u)n_e,\qquad h_e(0)=h'_e(0)=0,\qquad
                          h_e''(0)=\frac{p\cdot n_e}{1-r^2}.
                                                             \tag{IJ1}
\]
All three graph germs are uniquely determined by \(p\). The
active outgoing half-arcs point either along all \(v_e\) or
along all \(-v_e\). This choice gives the local labelling.
A curved edge joining two such endpoints attains its largest
distance from its own reference line in its interior. If it is
a regular graph over that line, its graph curvature has both
signs.

If every junction lies on one reference line, is isolated
under the three projections, and every edge has at least one
junction endpoint, the partition is the simplex. This last
conclusion allows multiple junctions on the line in its
hypotheses.

## The projection identities at a triple

Write \(\sigma^2=1-r^2\), let \(g\) be the centered scalar
Gaussian density of variance \(\sigma^2\), and set
\(G(z)=\int_0^z g(t)\,dt\).
Compact exterior agreement and analyticity give the three
full reference score equalities and zero pair pressures.
Deconvolution along \(L_i\) gives
\[
         \int_{\mathbb R} f_i(sv_i+zn_i)g(z)\,dz=0
                 \quad\text{for almost every }s ,
\]
where \(f_i\) is the difference of the two cell indicators
on pair \(i\). Choose the three signs of \(f_i\) cyclically,
so their label vectors \(d_i\) sum to zero and
\(d_i\cdot d_e=2\) for \(i=e\), \(-1\) otherwise.
[Weighted slice identity CD1](THREE_CELL_COMPACT_SIMPLEX_DISCREPANCY.md#every-label-must-receive-a-bounded-discrepancy)

Fix \(i\). Put \(s_0=p\cdot v_i\) and \(z_0=p\cdot n_i\).
By the incident transversality assumption the wall of pair
\(e\) has a local transverse graph \(z=\eta_{i,e}(s)\)
with an analytic continuation across \(s_0\). Orient all
three arcs out of \(p\) and take their normals to be \(J\)
times their outgoing unit tangents. The resulting three
incidences in cyclic order agree with the chosen \(d_e\)
up to one common sign. To differentiate the slice contrast
in \(s\), take its distributional interface derivative and
integrate against \(g(z)\). On each incident arc its graph
contribution is a common overall sign times
\[
       (d_i\cdot d_e)\,\operatorname{sgn}(s'_e)\,
                    g(\eta_{i,e}(s))\,\eta'_{i,e}(s),
\]
on the side where the outgoing arc exists. Here \(s'_e\)
is its outgoing longitudinal derivative at \(p\). Indeed a
jump oriented by that normal contributes minus the normal's
longitudinal component times the label incidence. Dividing
by the absolute longitudinal derivative in the area formula
gives the displayed sign. The regular parts of the slice
integral in a compact longitudinal window are controlled
by a compact source region, since every exterior wall is
a reference ray with nonzero longitudinal projection.

In a longitudinal primitive of the projected derivative,
the difference of the analytic germs on the right and the
left from the three incident arcs is therefore, up to the
common sign,
\[
                2G(\eta_{i,i}(s))-\sum_{e\ne i}G(\eta_{i,e}(s)).
                                                             \tag{IJ2}
\]
The constant in this difference is fixed to zero at \(s_0\).
The sign \(s'_e\) cancels the choice of right versus left.

For clarity, a regular projection tangency elsewhere does
not affect this difference of integer-power germs. Around
such a tangency choose a local real analytic parameter \(u\)
with \(s-s_0=\pm u^m\), \(m\ge2\). The pushed-forward derivative
is locally the pushforward of an analytic derivative
\(B'(u)\,du\), with the sign from the chosen edge orientation
included in \(B\). For even \(m\), its nonconstant primitive
terms on the active side are proportional to
\(B(|s-s_0|^{1/m})-B(-|s-s_0|^{1/m})\). These have only odd
numerators in their fractional powers, hence no integer
powers. For odd \(m\) there is one inverse branch and each
integer-power term extends with the same analytic germ
across \(s_0\). Regular crossings also have a common
analytic germ. There are only finitely many relevant
points on the analytic network. In fact a constant projection
on an arc would be a straight segment perpendicular to
\(v_i\), whereas a straight active arc can lie only on its
own reference line. Analyticity on the compact edges and
extension across their regular pair-score endpoints then exclude
an accumulation of projection critical points. There are no
other vertices at this projected value by hypothesis.
Thus the vanishing projected derivative makes (IJ2)
identically zero as a germ, for all three \(i\).
[Straight arcs lie on their reference lines](THREE_CELL_COMPACT_DEFECT_CENTRAL_TRIPOD.md#other-straight-active-segments-lie-on-their-reference-lines)

## The tangent lines and curvature

At a genuine triple all three pair gradients are nonzero, by
(G20). If the triple is collinear in score gradients, all three
unoriented tangent lines coincide. In that case choose a common
unit tangent \(v\) and parametrize the incident curves by
\(p+uv+h_e(u)Jv\), where \(h_e(0)=h'_e(0)=0\).
The projection assumption gives \(a_i=v_i\cdot v\ne0\).
Inductively suppose that the three \(h_e\) have identical
derivatives through order \(m-1\), \(m\ge2\). The dependence
of the order-\(m\) transverse graph term on \(h_e^{(m)}(0)\)
is a factor \(a_i^{-(m+1)}\) common to the three curves.
This follows by inverting their common first longitudinal
derivative \(a_i\) at the junction and resolving the orthogonal
projections. All lower-order contributions in (IJ2) cancel.
Thus each \(m\)-th derivative is the mean of the other two,
and the derivatives are all equal. Analyticity would make all
three incident curves germs of the same regular curve. Only
two distinct outgoing edges fit on one regular curve, contrary
to trivalence. Thus the triple is transverse.

Differentiate (IJ2) once at \(s_0\), where every graph has
height \(z_0\). The slope of the matching pair is the
arithmetic mean of the other two slopes in that projection.
These three slopes are distinct by transversality of the
score gradients. On the circle of unoriented line
directions the cut perpendicular to \(v_i\) thus orders
the matching tangent as the median. For three distinct
directions, cuts in the same gap between consecutive
directions give the same median. The three projection
cuts prescribe distinct median tags, so they lie in three
different gaps. Equivalently the tangents interlace the
cuts, one tangent in each of the three intervals between
successive cuts. The median for the cut perpendicular to
\(v_i\) lies in the interval centered at \(v_i\).
Consequently each tangent has a deviation
\(\delta_e\in(-\pi/6,\pi/6)\) from its own reference line
as an unoriented line.

Put \(x_e=\tan\delta_e\). In each projection the other two
reference lines occur at relative deviations \(\pi/3\)
and \(-\pi/3\), using the unoriented angles. The mean
slope equation becomes
\[
        2x_i
          =\frac{4x_{e_+}}{1-\sqrt3x_{e_+}}
            +\frac{4x_{e_-}}{1+\sqrt3x_{e_-}} .              \tag{IJ3}
\]
The two coefficients on the right exceed two. If the
three entries have mixed signs, choose an entry whose
strict sign occurs only once. Its equation equates it
to an expression of the opposite weak sign. If all
entries have the same weak sign and one vanishes, its
equation forces the other two to vanish. If all have
the same strict sign, apply the equation at an entry
of least absolute value for a contradiction. Thus all
\(x_e\) vanish, proving tangent alignment. At a
transverse score triple each winning tangent sector is
the intersection of two strict linear half-planes and
has opening less than \(\pi\). Choosing one outgoing
ray per aligned line subject to this restriction gives
the two alternating reference tripods.

For the second derivatives let \(a_{ie}=v_i\cdot v_e\),
so \(a_{ii}=1\) and \(a_{ie}=-1/2\) otherwise.
In the analytic continuation (IJ1), the deviation of
the transverse graph from its tangent line at
\(s_0+s\) is \(h_e(u)/a_{ie}\), where
\(s=a_{ie}u+(v_i\cdot n_e)h_e(u)\). This follows by
resolving the two orthogonal projections and using
\(a_{ie}^2+(v_i\cdot n_e)^2=1\). Its second
derivative is \(a_{ie}^{-3}h_e''(0)\). In (IJ2) the
tangent slopes are \(0,\sqrt3,-\sqrt3\) and
\(G''(z_0)/G'(z_0)=-z_0/\sigma^2\). Writing
\(c_e=h_e''(0)\) gives
\[
                   2c_i+8\sum_{e\ne i}c_e
                                  +6\,p\cdot n_i/\sigma^2=0.
\]
Summing over \(i\) yields \(\sum_e c_e=0\), since
\(\sum_i n_i=0\). Substitution gives (IJ1).

At each order \(m\ge2\), the dependence of the coefficient
of \(s^m\) on the three unknown \(m\)-th graph derivatives
is, after a common normalization, the matrix with
diagonal two and off-diagonal \(-(-2)^{m+1}\).
Indeed, if the lower derivatives are fixed, the
variation at that order in the transverse graph is
\(a_{ie}^{-(m+1)}\) times the new derivative term.
In (IJ2) it is multiplied by the common factor
\(G'(z_0)\), and all other terms depend only on the
previous derivatives. The matrix eigenvalues are
\(2-2(-2)^{m+1}\) on constants and
\(2+(-2)^{m+1}\) on the centered space. Both are
nonzero for \(m\ge2\). Thus induction determines all
jets by the position \(p\). The graphs are analytic,
so equality of jets gives equality of germs.

A curved pair edge cannot meet its own line \(L_e\)
at an active regular point or a transverse endpoint:
the pair contrast vanishes on that line and its
gradient is nonzero at the contact, so its local
zero curve there is exactly the line. Such an edge
thus stays on one side of \(L_e\). If it joins two
isolated vertices, its signed distance from \(L_e\)
has derivative zero at either end and its second
derivative has the sign of the distance, by (IJ1).
After taking the positive distance, both endpoints
are strict local minima relative to the edge, so its
maximum occurs in the interior. If the entire edge is
a regular graph over the reference line, use that line's
coordinate to parametrize it. The second derivative of
the positive distance is strictly positive at both
endpoints, while its first derivative changes from
positive just inside the left endpoint to negative just
inside the right endpoint. The second derivative is
therefore negative somewhere in between. This gives
both signs of graph curvature.

## Junctions confined to a reference line

Let \(R\) be the reflection in the reference line
containing every junction, and permute the two
incident reference labels by \(\pi\). The maximizer
\(B=R\pi A\) has the same exterior reference
simplex, the same finite junction set, and satisfies
the same isolation hypotheses. At each junction
the two possible alternating labelled tripods are
unchanged by this geometric reflection together
with its label permutation. The uniqueness of the
graph germs gives agreement of \(A\) and \(B\)
near every junction.

Take an edge issuing from such a junction. By
analytic continuation of the pair contrast of \(B\)
along the regular analytic edge of \(A\), this
contrast is identically zero on it. The initial
part is an actual pair interface of \(B\).
It cannot stop being an actual pair interface at
an interior point of the edge. The nonvanishing
of the active pair gradient at finite accumulation
points continues the pair wall wherever the third
label stays absent locally. Thus at a first
stopping point the third strict winner also
approaches, making it a genuine triple. The
junction set of \(B\) is the same as that of \(A\),
which has no junction in the open edge.
This continues equality of the
interfaces and of the side labels on the whole
edge. Applying the argument in both directions
and using the agreed labels on the exterior gives
\(A=B\) modulo null sets. The spectator of \(R\)
is then reflection invariant. The spectator
bisector rigidity for compact discrepancies gives
\(A=T\).
[Spectator bisector rigidity CD5](THREE_CELL_COMPACT_SIMPLEX_DISCREPANCY.md#a-spectator-bisector-forces-the-simplex)
[Nonvanishing of the active pair gradient at finite endpoints](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)
