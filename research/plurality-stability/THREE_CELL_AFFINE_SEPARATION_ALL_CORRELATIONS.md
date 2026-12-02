# Affine separation gives connected cells at every positive correlation

Let \(A\) be an actual balanced planar three-cell Gaussian
noise-stability maximizer at \(0<r<1\). If an affine line
separates two labels, it passes through the Gaussian origin.
The remaining label is an epigraph with finite continuous
height, and all three strict-winner sets are connected.

This removes the correlation threshold from the finite-height
part of the affine-separation theorem. In the switch matrix
proof it suffices to compare the sums of the rows in the
Gaussian reversible weight. Alternation of the incidences
then controls the total contribution of the separating line.
[Affine separation, the limiting slices, and the switch matrix](THREE_CELL_AFFINE_SEPARATION_RIGIDITY.md)

## The summed contribution of the separating line

Use the notation of (ASR4)–(ASR8). The fixed separating
line is \(x=c\), with label \(2\) to its left and label
\(1\) to its right whenever the base labels occur.
Write \(\sigma=\sqrt{1-r^2}\) and let \(p_\sigma\) be the
centered Gaussian density of standard deviation \(\sigma\).
For either vertical limit, \(J\) denotes the moving
switches other than the fixed line. At a switch \(j\), the
offset is \(b_j\), the incidence is \(d_j\), and
\(w_j=\phi_1(b_j)\). Put
\[
 E=\sum_{j,\ell\in J}w_j\widehat K_{j\ell},
 \qquad
 D=\sum_{j\in J}w_j D_j^{\rm row}.
\]
The row sums \(D_j^{\rm row}\) are strictly positive,
and all these sums converge absolutely by the polynomial
counting bound and Gaussian decay in the switch matrix proof.
If \(J\ne\varnothing\), both \(D,E\) are positive.
With no fixed axis contribution one has \(D\le E\).

When the fixed axis is present, its incidence is
\(d_0=e_2-e_1\). Detailed balance gives
\[
  D\le E+C,\qquad
  C=\phi_1(c)\sum_{j\in J}(d_j\cdot d_0)p_\sigma(b_j-rc).
                                                               \tag{SA1}
\]
Indeed \(w_jp_\sigma(c-rb_j)=\phi_1(c)p_\sigma(b_j-rc)\),
and the sum of interactions within \(J\) is bounded
by its absolute sum \(E\).

On each side, read the moving switches outward from
\(c\). When the fixed axis is present, the successive
signs of \(d_j\cdot d_0\) alternate, starting with
\(-1\). The first outward base-to-\(3\) switch has
incidence \(e_1-e_3\) on the right and \(e_3-e_2\) on the
left, consistent with increasing horizontal coordinate
in both incidences. Both dot products with \(d_0\)
are \(-1\). The next outward switch reverses the
incidence.

Here are the endpoint signs at \(c\). The two limiting
contrasts \(V_3-V_i\) have a common value there by the
pair equality on the fixed line. If this value is
negative, both limiting sides start with their base
label and the axis is present. If it is positive, the
axis is absent. If it is zero in the upper limit,
(ASR4) makes the finite-height contrast negative at
\(c\), so the axis is present. On each side where the
limiting label starts with \(3\), the added moving
switch at \(c\) represents the initial base-to-\(3\)
transition. Its dot product is \(-1\), so it belongs
at the beginning of that side's list. A side starting
with its base label needs no added switch. In the
lower limit, if the common value is zero, (ASR4)
makes the finite-height contrast positive at \(c\)
and the axis is absent.
[Switch orientations at \(c\) and the horizontal score derivatives](THREE_CELL_AFFINE_SEPARATION_RIGIDITY.md#the-one-dimensional-switch-matrix)

Pair each negative term with the next positive one
on the same side, leaving a possible final negative
term. The resulting intervals are disjoint, including
for an infinite list by absolute convergence. On
the side pointing away from \(rc\), the density
\(p_\sigma(s-rc)\) decreases outward, so the paired
differences are nonpositive. On the other side it
increases only while traveling from \(c\) to \(rc\).
The sum of positive paired differences is at most
its positive variation on that segment. Thus
\[
        C\le\phi_1(c)[p_\sigma(0)-p_\sigma((1-r)c)].
                                                               \tag{SA2}
\]
If \(c=0\), it decreases on both sides and \(C\le0\).

If \(C>0\), there is a positive paired difference.
Its first node \(b_*\) lies between \(c\) and \(rc\),
since a pair starting beyond \(rc\) would have
nonpositive difference. Consequently \(|b_*|\le |c|\).
The diagonal term at this node gives
\[
        E\ge2\phi_1(b_*)p_\sigma((1-r)b_*)
          \ge2\phi_1(c)p_\sigma((1-r)c).
                                                               \tag{SA3}
\]
By balance, both horizontal half-planes have Gaussian
mass at least \(1/3\), so \(|c|\le\Phi^{-1}(2/3)<1\).
Equations (SA2)–(SA3) give
\[
 \frac{C}{E}\le
   \frac12\left(\exp\!\left[\frac{(1-r)c^2}{2(1+r)}\right]-1\right)
                    <\frac{1-r}{2},
                                                               \tag{SA4}
\]
where \(e^t-1\le t e^{1/2}\) for \(0\le t\le1/2\)
and \(e^{1/2}<2\).

## The finite comparison and the rigidity conclusion

In every case \(D/E<1/r\), by (SA1) and (SA4).
Finite exhaustion of \(J\) therefore gives a nonempty
finite \(J_0\) with
\[
 \frac{\sum_{j,\ell\in J_0}w_j\widehat K_{j\ell}}
      {\sum_{j\in J_0}w_jD_j^{\rm row}}>r.
                                                               \tag{SA5}
\]
This is (ASR8) using the summed comparison. The finite
Rayleigh quotient exceeds \(r\), whereas the transient-width
supersolution (ASR7) bounds the largest eigenvalue by
\(r(1+\delta)/(1-\delta)^2\) for arbitrarily small
\(\delta>0\). The contradiction makes \(J\) empty
for both vertical limits. The original finite-height
argument now centers the line, makes every height
finite and continuous, and gives connectedness at
the stated full range of correlations.
[Finite-matrix supersolution (ASR7)](THREE_CELL_AFFINE_SEPARATION_RIGIDITY.md#the-finite-matrix-contradiction)
[Finite heights and centered separation](THREE_CELL_AFFINE_SEPARATION_RIGIDITY.md#finite-heights-and-centered-separation)

In particular, the existing affine-separated classifications
using a convex cell or a semialgebraic jump network apply
at every positive correlation. An affine-separated right
contact with either property is the simplex.
[Convex-cell consequences](THREE_CELL_EXCLUSIVE_STRAIGHT_ARC_RIGIDITY.md#convex-cells)
[Connected semialgebraic maximizers](THREE_CELL_SEMIALGEBRAIC_NETWORK_RIGIDITY.md)
