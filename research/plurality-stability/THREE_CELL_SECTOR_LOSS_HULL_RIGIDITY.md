# Sector loss hulls at a compact simplex contact

Let \(A\) be an actual balanced planar three-cell Gaussian
noise-stability maximizer at \(0<r<1\), equal to the centered
regular simplex \(T\) outside a bounded set. For each label
\(k\), let \(D_k\) be the closure in the plane of the strict
loss set inside the open reference sector \(T_k\). A strict
loss is a point at which another label strictly wins.
Set \(C_k=\operatorname{conv}D_k\). These three compact hulls
retain the source label of each discrepancy. Their geometry
can therefore be constrained even when the hull of the total
discrepancy already has flat faces.

At a nonsimplex tie approached from the right by simplex-optimal
correlations, at least two of the three hulls \(C_k\) have
nontrivial exposed line segments. In the simplex-germ case,
the faces of two hulls contain a common interval on their
shared reference ray. In the antipodal-germ case, every
sector has a face that bridges a gap in its own loss set.
In particular, two strictly convex sector loss hulls exclude
a nonsimplex compact right contact.

## An exposed gap after a loss at the sector center

Let \(w_k\) be the unit center of \(T_k\), and let \(i,j\)
be the other labels. The score equality \(U_i=U_j\) holds
on the full line through \(w_k\). All three contrasts are
nonidentically zero, and their analytic tie sets have
Lebesgue measure zero. Each sector loses positive mass
when \(A\ne T\), by single-simplex-cell rigidity.
[Full score lines and sector losses](THREE_CELL_COMPACT_SIMPLEX_DISCREPANCY.md#every-label-must-receive-a-bounded-discrepancy)

If \(p=t w_k\in D_k\) with \(t>0\) and \(n\) is a supporting
outward normal of \(C_k\) at \(p\), then
\[
                             n\cdot w_k=0.                  \tag{SLH1}
\]
Indeed, the half-ball on the exterior side of that support
is inside \(T_k\) for a sufficiently small ball. It contains
no strict loss, and label \(k\) wins there almost everywhere.
The proof of the transverse support obstruction (HG1) now
applies using just this half-ball. In the genuine triple
case both gradients against \(k\) are parallel to \(n\).
Their nonzero difference is also normal to the full
\(i/j\) score line. If only one wrong label approaches,
a transverse support would instead give an open interval
of the \(i/j\) score line inside a pure wrong-label region.
The dormant-tie exclusion rules this out. No loss from
another reference sector enters either argument.
[Transverse support obstruction and its local hypotheses](THREE_CELL_COMPACT_DEFECT_HULL_GAPS.md#a-transverse-supporting-line-cannot-touch-a-defect-on-a-center-ray)

Suppose the open center ray of \(T_k\) meets
\(\operatorname{int} C_k\). At its outer endpoint \(p\) in
\(C_k\), every support has \(n\cdot w_k>0\) by comparison with
an earlier interior point. Hence \(p\notin D_k\) by (SLH1).
The exposed face is the convex hull of its contacts with
\(D_k\), since \(D_k\) is compact. Since \(p\) is not a contact,
it is interior to an exposed segment of \(C_k\), and a
neighborhood of \(p\) on that segment is disjoint from \(D_k\).
In particular,
\[
 \{tw_k:t>0\}\cap\operatorname{int} C_k\ne\varnothing
 \quad\Longrightarrow\quad
 C_k\text{ has an exposed face bridging a gap in }D_k.
                                                               \tag{SLH2}
\]
A strict loss at a point of the positive center ray is
sufficient for the hypothesis, as it persists on an open
ball inside \(T_k\).

## A common exposed face on a forward ray

On the forward reference ray shared by \(T_i,T_j\), suppose
the third label \(k\) strictly wins along an open interval
\(I\). At every point of \(I\), the same strict winner
persists on a ball that meets both reference sectors.
Consequently \(I\subset D_i\cap D_j\). The line of the ray
supports both reference sectors and hence both loss hulls.
In particular \(I\) lies in an exposed face of each hull:
\[
 k\text{ strictly wins on }I
  \quad\Longrightarrow\quad
 I\subset (C_i\cap L_{ij})\cap(C_j\cap L_{ij})
              \subset C_i\cap C_j .                          \tag{SLH3}
\]
Here both face inclusions also hold with \(D_i,D_j\) in place
of the hulls.

Now take a nonsimplex right contact. The exact central germ
is either the reference simplex or its antipode. An
antipodal germ gives a strict loss on each of the three
positive center rays, so (SLH2) gives a gap in each hull.
With the simplex germ, a strict spectator interval occurs
on at least one of the three active forward rays by the
finite-arm comparison. Apply (SLH3) to that interval. Both
cases yield the two-hull conclusion.
[Central germs and the forced spectator interval at a right contact](THREE_CELL_COMPACT_DEFECT_CENTRAL_TRIPOD.md#genuine-triple-points-on-the-reference-lines)

## Convex loss sets confine all excursions to one ray

Suppose instead that the loss sets \(D_k\) themselves are
convex. By (SLH2), none has an interior point on its positive
center ray. The interior of \(D_k\) is a nonempty convex
subset of \(T_k\), so it lies entirely on one side of that
ray. The whole \(D_k\) lies in the corresponding closed half
of \(\overline{T_k}\), by density of the interior in a compact
convex set of positive area. This selects one of the two
neighboring forward rays for every reference sector.

A strict spectator interval requires both adjacent sectors
to select their common ray. Indeed its neighborhood contains
an open strict loss in each adjacent sector on the side of
its center ray facing that common boundary. No two distinct
forward rays can both have this property, because they share
an incident sector. No positive center ray can contain a
strict loss, by (SLH2). The antipodal germ is thus excluded.
The loss set in a sector lies in the closed angle between
its center ray and its selected forward ray. These are
subsets of the three angles between consecutive center rays.
At a right contact a mutual selection occurs, so all losses
lie in at most two of these three angles. On each of the two
other forward rays the incident pair beats the spectator
except at isolated zeros and forms an actual interface up
to surface-null sets, by the nonvanishing normal derivative
argument on the full reference lines.
[Actual pair interfaces on positive score stretches](THREE_CELL_COMPACT_DEFECT_CENTRAL_TRIPOD.md#genuine-triple-points-on-the-reference-lines)

## A noncompact test when the exact score lines survive

Suppose now only that a balanced planar maximizer has the
three exact centered reference score lines for its adjusted
scores. Use the same definition of the closed sector losses
\(D_k\), without assuming they are bounded. The local
half-ball proof of (SLH1) still applies to supports of
\(D_k\) itself.

In particular, if \(D_k\) is convex and the positive center
ray meets \(\operatorname{int}D_k\), then the entire positive
center ray is in \(\operatorname{int}D_k\). Its intersection
with that interior is an interval. At any finite positive
endpoint \(p\) of the interval, closedness gives \(p\in D_k\),
and convexity gives a supporting normal \(n\). Comparison
with an interior point of the ray gives \(n\cdot w_k\ne0\),
contradicting (SLH1). Thus
\[
 \text{a convex }D_k\text{ has a strict loss on its positive center ray}
 \quad\Longrightarrow\quad
 \text{label }k\text{ never strictly wins on that ray}.        \tag{SLH4}
\]
Indeed an open neighborhood of any strict correct win is
disjoint from the closed loss set.

The central germ argument uses only the three exact
centered lines and the gradient separation at a maximal
tie, so it again gives a simplex or antipodal germ. In the
simplex-germ case there is no strict loss on any positive
center ray with a convex \(D_k\), because it has a strict
correct win near zero. Hence, if all three \(D_k\) are
convex, each occupies one closed half of its sector. The
mutual-selection argument gives at most one forward ray
on which a spectator strictly wins. The other two are
actual pair interfaces, by analyticity along the full
score lines and the same regular-interface argument used
in the compact case. At a nonsimplex right contact the
finite-arm comparison forces a mutual selection, so all
losses lie in at most two angles between successive
sector centers even with no assumption of boundedness.

In the antipodal-germ case each positive center ray has
strict losses near zero. If \(D_k\) is convex, the whole
positive ray then lies in its interior. Moreover \(w_k\)
is a recession direction of \(D_k\). For \(x\in D_k\) and
\(t>0\), the convex combinations
\((1-t/n)x+(t/n)n w_k\) belong to \(D_k\) for all integers
\(n>t\) and converge to \(x+t w_k\). Translating a ball
about an interior center point therefore gives a
fixed-width open strip about the outgoing center ray on
which label \(k\) has no strict wins. This rules out a
convex \(D_k\) in the antipodal branch whenever the correct
label returns arbitrarily far along its center ray.
[From the three exact lines to an exact central germ](THREE_CELL_COMPACT_DEFECT_CENTRAL_TRIPOD.md#exact-germ-and-uniform-radius)

If all three \(D_k\) are convex in the antipodal branch,
on each positive center ray the nonincident reference
label \(k\) never strictly wins. The other two adjusted
scores agree there. Their common advantage over \(k\)
is analytic and positive near the origin, so it is
positive except at isolated zeros on the ray. Thus all
three reverse reference rays are actual interfaces, with
their antipodal germ orientations by the nonvanishing
normal derivative argument. These are three arbitrarily
long centered simplex arms in the antipodal orientation.
The finite-arm inequality excludes this branch at a
nonsimplex right contact.
[Centered finite-arm comparison](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md#arcs-close-to-the-origin-and-endpoint-implications)
