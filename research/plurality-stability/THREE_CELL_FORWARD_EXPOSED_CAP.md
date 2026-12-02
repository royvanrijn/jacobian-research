# Forward exposed caps of compact simplex discrepancies

Let \(A\) be an actual balanced planar Gaussian noise-stability
maximizer at \(0<r<1\), agreeing outside a compact set with
a centered regular simplex \(T\). Let \(D\) be the closure of
the set of strict-winner points with a different reference label,
taking the reference rays out before forming the closure.
Fix a reference pair \(i,j\), write \(k\) for its spectator,
and use coordinates \(s,v\) along and normal to the forward
reference ray. The forward unit vector is \(\tau=-w_k\), where
\(w_k\) is the center direction of \(T_k\). Choose the normal
so that \(v>0\) is the \(T_i\) side of this ray.

Suppose
\[
              a=\max_{x\in D}x\cdot\tau>0
\]
and the exposed support point in this direction is unique.
Then it is \(p=a\tau\), a genuine triple junction. On a whole
terminal interval \((a-\eta,a)\), the changes on the transverse
slices are exactly the assignments of label \(k\) in
\[
                        -w(s)<v<w(s)
\]
in place of the reference \(i,j\) split, up to null sets.
The half-width \(w(s)\) is positive on that interval,
extends analytically across \(a\), and satisfies \(w(a)=0\).
In particular the convex hull of \(D\) has a corner at \(p\).
At each positive forward support value the exposed face is
therefore either a nontrivial segment or a singleton corner
on its reference ray. A nontrivial compact discrepancy
cannot have a strictly convex \(C^1\) convex hull.

This uses the longitudinal forward normal \(-w_k\) of the
\(i,j\) ray. The opposite support direction \(+w_k\) is a
normal pointing into the spectator sector. The unique-point
test at the largest center projection in those opposite
directions instead gives a four-arm junction in the interior
of the spectator's reference sector.
[Outermost center projections and four-arm contact](THREE_CELL_OUTERMOST_COMPACT_DEFECT.md)

## Localization and the active wall

Exterior agreement gives zero centered prices and the full
score equality \(U_i=U_j\) on the \(s\)-axis. Put
\(\sigma^2=1-r^2\). The change in the pair contrast has zero
integral on almost every longitudinal slice against the
centered transverse Gaussian density \(g_\sigma(v)\).
Here the pair contrast is \(1_{A_i}-1_{A_j}\), with the
corresponding reference contrast subtracted.
[Full score lines and deconvolution, CD1](THREE_CELL_COMPACT_SIMPLEX_DISCREPANCY.md#every-label-must-receive-a-bounded-discrepancy)

For any neighborhood of the unique support point, all
changes with \(s\) sufficiently close to \(a\) lie in that
neighborhood. This follows from compactness of \(D\). The
half-plane \(s>0\) misses the reference spectator \(T_k\).
If the support point were off the forward reference ray,
it would lie in the interior of \(T_i\) or \(T_j\). In
the first case every change near it has negative pair
contrast relative to the reference, and in the second
case every change has positive contrast. The changes
occur on a positive-measure set of slices arbitrarily
close to \(a\), by the definition of \(D\) as a closure
of an open discrepancy set. Either one-sign contrast
would violate (CD1). Thus the support point is \(p=a\tau\).

Just beyond \(p\) on the forward ray the ordinary cells
agree with the reference pair split. A regular actual pair
wall therefore accumulates at \(p\). More explicitly, on
the forward exterior \(U_i=U_j\ge U_k\), with equality to
the spectator at most at isolated \(s\), by analyticity
and the known forward tail sign. The normal derivative of
\(U_i-U_j\) along the ray is also analytic and nonzero
on the far tail, so its zeros are isolated. The reference
line is a regular actual wall at the strict pair wins
where that derivative is nonzero. Its contrast gradient
is nonzero at the finite accumulation point by (G20).
Since the contrast vanishes on the whole line,
the normal derivative at \(p\) is nonzero. Its sign is
positive in the chosen orientation, by the reference order
just beyond \(p\). Shrinking the neighborhood, the sign
of \(U_i-U_j\) is therefore the sign of \(v\). Hence the
only local changes are to the spectator.
[Regular pair gradients at finite accumulations, G20](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)
[Actual pair walls on the full reference score lines](THREE_CELL_COMPACT_DEFECT_CENTRAL_TRIPOD.md#genuine-triple-points-on-the-reference-lines)

Both reference pair labels approach \(p\) from \(s>a\).
The discrepancy approaches \(p\) from the other side and
uses only spectator transfers, so the spectator also
approaches \(p\) through strict wins. Thus \(p\) is a
genuine triple junction.

## Equality of the two cap halves

Let \(h(s)=U_i(s,0)-U_k(s,0)=U_j(s,0)-U_k(s,0)\).
For \(v>0\) put \(G_+=U_i-U_k\), and for \(v<0\) put
\(G_-=U_j-U_k\), using their analytic definitions on both
sides when taking derivatives. Since there is no discrepancy
on \(s>a\), continuity gives \(G_+(a,v)\ge0\) for \(v>0\)
near zero and \(G_-(a,v)\ge0\) for \(v<0\).
Together with \(h(a)=0\) this gives
\[
         b_+=\partial_v G_+(p)\ge0,\qquad
         b_-=-\partial_v G_-(p)\ge0,\qquad
         b_++b_-=\partial_v(U_i-U_j)(p)>0 .
\]

At least one derivative is therefore strict. Suppose, for
example, \(b_->0\) and \(b_+=0\). On the strict side
\(G_-(s,v)\ge h(s)+c|v|\) in a fixed sufficiently small
box, for some \(c>0\). If \(h(s)\ge0\), there is no removed
mass on that side. Since all changes are to \(k\), the
weighted projection identity would then forbid removed
mass on the other side as well.

The remaining possibility has \(h(s)<0\) on slices carrying
a change arbitrarily close to \(a\). The removed mass on
the strict side is bounded above by a constant times
\(|h(s)|/c\) using the displayed lower bound. On the weak
side, shrink the box to make \(|\partial_v G_+|\le\zeta\)
for any fixed \(\zeta>0\). For sufficiently small \(|h(s)|\),
the interval \(0<v<|h(s)|/(2\zeta)\) is inside the box
and has \(G_+(s,v)<0\). The spectator strictly wins there,
because \(U_i>U_j\) on that side. Thus the removed mass
on the weak side is at least a fixed positive constant
times \(|h(s)|/(2\zeta)\), using the Gaussian density
near \(v=0\). Choose \(\zeta\) small enough to violate
equality of the removed masses. The boxes can be shrunk
before choosing the near-terminal slices, since uniqueness
of exposure localizes all changes in each such box.
The other weak-derivative case interchanges the two sides.
This proves \(b_+,b_->0\).

Now \(G_+(s,v)\) increases in \(v\) and \(G_-(s,-v)\)
increases in \(v\) for \(v\ge0\) in a small box. When
\(h(s)<0\), the two roots define positive analytic
half-widths \(w_+(s),w_-(s)\) by the implicit function
theorem. There are no changes when \(h(s)\ge0\).
Analyticity of \(h\) and the presence of changes arbitrarily
near \(a\) therefore give \(h(s)<0\) on a whole terminal
interval. On it (CD1) says
\[
                  \int_0^{w_+(s)}g_\sigma(v)\,dv
                    =\int_0^{w_-(s)}g_\sigma(v)\,dv .
\]
Strict positivity of the density gives \(w_+=w_-\),
first almost everywhere and then throughout by analyticity.
This proves the asserted reflection of the cap.

The common half-width satisfies
\(w(s)=-h(s)/b_++o(|h(s)|)=-h(s)/b_-+o(|h(s)|)\),
so \(b_+=b_-\) and \(\partial_v U_k(p)=0\).
The order of \(w\) at its endpoint equals the order of the
sign change of \(h\), which is odd. The cap may thus end
in a transverse triple or in an odd-order collinear cusp.
In either case \(w(s)\le C(a-s)\) near \(a\).
Elsewhere compactness bounds \(|v|/(a-s)\).
Consequently \(D\), and hence its convex hull, lies in
the backward cone \(|v|\le C(a-s)\). The support point
has an open interval of outward normals and is a corner.
For a nonempty discrepancy at least one forward axis
has positive support because the three forward axes span
the plane and sum to zero. This proves the convex-hull
exclusion.

The reflected cap gives analytic continuation of pair
equalities along its two regular arms. If one reflects
the \(i,k\) arc across the reference line, \(U_j-U_k\)
vanishes along its reflection, by analytic continuation
from the cap. Along the portion where \(j,k\) strictly
beat \(i\) and their contrast gradient is nonzero, that
reflection is still the actual \(j,k\) arc. To use this
for a global reflection statement requires control where
the reflected arm reaches a further tie, and control of
the other interface components.


## Centrally symmetric convex hulls

Suppose the convex hull of \(D\) is centrally symmetric
about the origin. Set \(M=\max_{x\in D}\max_k w_k\cdot x\).
If there is a unique support point \(p\) in a center
direction \(w_k\) attaining \(M\), the opposite support
face is the singleton \(\{-p\}\) in direction \(-w_k\).
Its support value is also \(M>0\). The forward cap result
therefore makes \(-p\) a corner.

On the other hand, the two-sided contact at \(p\) from
the outermost center-projection theorem gives nearby
discrepancy points of the form
\[
                 p+t e-c|t|^m w_k,\qquad t>0\ \text{or}\ t<0,
\]
where \(e\) is tangent to the supporting line, \(m\ge2\)
is even, and \(c>0\) can be chosen strictly between the
leading coefficients of the two boundary graphs of the
middle winner. Those points lie strictly between the
graphs for small nonzero \(t\). Any vector with nonzero
tangential component has strictly higher projection at
some such point than at \(p\), since the signed linear
term in \(t\) dominates the order-\(m\) term on the
appropriate side. Thus \(p\) has only the outward normal
ray generated by \(w_k\). Central symmetry of the convex
hull sends supporting normal rays at \(p\) to supporting
normal rays at \(-p\), contradicting the corner.
In particular a centrally symmetric strictly convex
defect hull about the origin is impossible.
[Two-sided matched contact terms](THREE_CELL_OUTERMOST_COMPACT_DEFECT.md#matched-first-terms-of-the-slice-lengths)


## The exposed faces of a reflection discrepancy

Keep a reference pair \(i,j\), let \(R\) reflect through
its full reference line, and let \(\pi\) interchange \(i,j\).
Define \(B=R\pi A\), and let \(D_R\) be the closure of the
open set where the strict winners of \(A\) and \(B\) disagree.
The reflection and label interchange preserve the reference
exterior, so \(D_R\) is compact. If \(D_R\) is nonempty,
then both of its longitudinal extrema are attained at
more than one point. Equivalently, the convex hull of
\(D_R\) has a nontrivial exposed segment at both ends of
the direction along the reference line.

Indeed, write \(f_A=1_{A_i}-1_{A_j}\), so
\(f_B(s,v)=-f_A(s,-v)\). The weighted projection of
\(f_A-f_B\) vanishes on almost every longitudinal slice
by (CD1). The set \(D_R\) is invariant under the
spatial reflection \(R\), since disagreement at \(x\)
is equivalent to disagreement at \(Rx\).
If its maximum longitudinal support point is unique,
it is on the mirror, say \(p=(a,0)\). The minimum case
is identical after reversing the direction of \(s\).
Exposed point uniqueness localizes all disagreement
for \(s\) near \(a\) in arbitrarily small symmetric
boxes around \(p\). The two partitions agree almost
everywhere on the side \(s>a\).

If a pair label, say \(j\), is absent as a strict winner
near \(p\), then \(f_A(s,v)\ge0\) and \(f_A(s,-v)\ge0\)
almost everywhere inside a symmetric box there.
Their sum \(f_A-f_B\) vanishes outside the box for
\(s\) near \(a\), so its zero weighted projection
forces that sum to vanish almost everywhere inside
as well. Both partitions are then spectator there.
If the absent label is \(i\), the sum is nonpositive
and the same argument applies. These cases contradict
\(p\in D_R\).

If the spectator \(k\) is absent near \(p\), then in
the exterior side of the box reflection-interchange
agreement means the two pair labels exchange across
the reference line. The full \(i,j\) score equality
holds on this line, and its normal derivative is a
nonzero analytic function of the longitudinal variable
because of the reference tail. Thus actual regular
pair walls from the exterior side accumulate at
\(p\), and (G20) makes the pair gradient nonzero there.
The sign of the pair contrast is then constant on each
open half of a small box, with opposite signs on
opposite halves. This gives local agreement of \(A,B\),
also a contradiction.

It follows that \(p\) is a genuine triple. The pair
gradient is nonzero by (G20) and the genuine junction
description. Orient \(v\) to make
\(\partial_v(U_i-U_j)(p)>0\). In a small box only
\(i\) or \(k\) can win on the positive side, and only
\(j\) or \(k\) on the negative side. The normal slope
of \(U_k\) lies between those of \(U_i,U_j\) at \(p\).
Otherwise, on one side of the mirror at \(s=a\), the
spectator would strictly beat both pair labels at
points arbitrarily close to \(p\), while their reflected
points would have a strict pair winner. Such disagreement
is open and would extend past the maximal support value.

The weighted projection equality now gives equality of the
weighted spectator amounts on the two halves of the box.
Indeed for \(v>0\) the even contrast difference there is
\[
       f_A(s,v)+f_A(s,-v)
                  =1_{A_k}(s,-v)-1_{A_k}(s,v),
\]
and the contrast difference vanishes outside the box for
near-terminal slices. At least one of the two pair-spectator
normal slopes is strict. If the other vanishes, the
upper and lower width estimates for the cap apply to the
spectator amounts in this box. There are slices arbitrarily
close to \(a\) with \(h(s)<0\), since a strict spectator
win occurs arbitrarily near \(p\), and \(h(s)\ge0\) would
rule out spectator wins on the strict side and hence on
both sides by the projected equality. On the slices
with \(h(s)<0\), the strict side has width \(O(|h(s)|)\)
while the weak side contains an interval of length
\(|h(s)|/(2\zeta)\) for arbitrarily small fixed \(\zeta>0\).
Equal weighted amounts exclude this possibility. Thus the
normal slopes strictly straddle the spectator slope.
Monotonicity and the projected equality now give equal
spectator half-widths wherever \(h(s)<0\), and no
spectator on either side when \(h(s)\ge0\).
This again gives reflection-interchange agreement in
a whole neighborhood of \(p\), contradicting its
membership in \(D_R\).

For a nonsimplex compact maximizer, \(D_R\) is nonempty
for each of the three reference reflections. Otherwise
the spectator cell would be reflection invariant and
bisected by the reference line, forcing the simplex by
the spectator-bisector criterion. Thus the two exposed
segments are required for each nontrivial reference-axis
reflection discrepancy.
[Spectator bisector rigidity, CD5](THREE_CELL_COMPACT_SIMPLEX_DISCREPANCY.md#a-spectator-bisector-forces-the-simplex)
