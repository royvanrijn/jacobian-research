# A bounded chart from local tripods of one orientation

In the pose-relative pinning comparison, change the observation
center and keep the original tripod's orientation and correspondence between phases and labels. The translation
selected by the local seed can change. This still fixes the
oriented normal of each incident pair, which is the information
needed for the chart transfer. The number of junctions is
controlled by degree without a common apex in all the test disks.

## Local score jets and uniqueness of the junction

Retain the geometric and mesoscopic hypotheses in (BC1) and the
shortened physical chart, with
\(S_{\rm ch}=10^{1146},\ D=10^{1151},\
b_{\rm ch}=10^{1152}\) in noise coordinates about the designated
actual triple \(p\). Replace (LC2) by
\[
  \inf_{v} |\{u\ne Y_v\}\cap B_{10^8}(x)|\le 10^{-33}
      \quad\text{for all }B_{10^8}(x)\subset B_{b_{\rm ch}}(p),
                                                               \tag{OL1}
\]
where the tripods \(Y_v\) have a fixed common orientation and
their apex \(v\) can depend on \(x\).
The off-center pose-relative rigidity estimate following (BW3)
gives (OL1) as soon as
\(1460 (10^8)^2\sqrt{\mathcal J}\le10^{-33}\)
for the pinned partition that agrees with \(u\) on this chart.
[Off-center pose-relative rigidity](THREE_CELL_NEAR_ONE_AFFINE_TORQUE.md#gaussian-weighted-slope-error-and-force-on-an-arm)
· [Local pose comparison](THREE_CELL_NEAR_ONE_POSE_RELATIVE_RIGIDITY.md)
The tangential observation interval and the seed cell both
shift, but the exterior tripod's tangential and normal axes
and its three labels stay fixed. Its width seed in the original
axis coordinate \(s\) still gives \(\min(d_0,-s)\), and its center
seed gives the other translation coordinate. Hence the fitted
tripods preserve the same orientation and incident labels.
The normal sections of a shifted observation disk have length
at most \(2\cdot10^8\), as in the original estimate. Here
\(\mathcal J\) is the Euclidean ordered relative cut of the pinned
partition, with the normalization of (WP3) and (QJ10).
There is no factor depending on \(b_{\rm ch}\).

At each active pair tie in \(B_{3D}(p)\), apply (JD3a) using
its local disk within the chart. The adjustment by score
prices and the Gaussian-law comparison still give score and
gradient error less than \(2\cdot10^{-33}\). The reference
margin and the normal estimate following (JD3a) show that
its gradient is nonzero and the oriented pair normal is
within \(2.6\cdot10^{-27}\) of the normal determined by
the common orientation. This comparison does not require
the local apex to be the same at different ties. At every
triple the two score differences against label three
therefore have linearly independent gradients. Their
oriented determinant has the same sign at every triple,
since the two model directions have angle \(60^\circ\).

Take the mesoscopic model at radius \(2D\) about \(p\).
It is a regular tripod, and its apex \(q\) is at distance
at most \(4\alpha D\) from \(p\), by the winner-set
inclusion and the actual triple at \(p\). The model
bisectors \(v_i\) are unit vectors. Write
\(L_i(x)=v_i\cdot(x-q)\), and let \(F_i\) be the actual
adjusted scores with their label mean subtracted.
On \(\partial B_{2D}(p)\) the range of the \(L_i\)
is at least \(|x-q|/\sqrt2\), since their sum is zero
and their squared sum is \(3|x-q|^2/2\).
Any actual winner \(j\) is within \(2\alpha D\) of its own
model sector, so \(\max_i L_i-L_j\le2\sqrt3\alpha D\).
For a lowest model score \(k\) this gives \(L_j>L_k\);
it also shows that \(k\) cannot be an actual winner.
In particular \(F_j>F_k\). Pointwise this difference
keeps the straight homotopy from \(F\) to \(L\) away
from zero on the boundary. The centered label-space
map \(L\) has degree of magnitude one on the disk.
The isolated actual triples in the disk all have the
same Jacobian sign, so there is exactly one, namely \(p\).
For any competing triple farther away, the mesoscopic
separation argument of (BC1), at the separation scale
between the two triples, applies unchanged.
[Bounded chart and triple separation](THREE_CELL_NEAR_ONE_NUMERIC_BOUNDED_CHART.md#transfer-from-the-central-tripod)
· [Local score estimates](THREE_CELL_NEAR_ONE_BOUNDED_JUNCTION.md)

## Calibrate the central cuts with local fits

Take the \(p\)-tripod mesoscopic model at scale \(D\).
For each pair choose an actual tie \(x\) on the normal
segment of half-length \(D/10\) across its model arm
at tangent coordinate \(D\). It exists by strict labels
at the endpoints and absence of the spectator. The
winner-set bounds put \(x\) within \(\alpha D\) of that line
and leave the spectator absent throughout \(B_{D/16}(x)\).

In the radius-\(10^8\) fit at \(x\), the model has only
the two incident labels in \(B_{4H}(x)\), \(H=10^7\).
Indeed the spectator is absent in the actual radius-\(10^8\)
disk; any model spectator point in \(B_{4H}(x)\) would
put a tangent sector of radius four and area at least
\(16\pi/3\) inside the fit disk. Both incident model labels
are present by (JD1) at \(x\), so the fitted model is a
binary halfplane there. The score comparison puts \(x\)
within one noise unit of that halfplane's supporting
line, with normal given by the fixed orientation. Let
\(x_*\) be its foot and take the short normal cut of
half-length \(H\) centered at \(x_*\). The actual profile
in \(B_{3H}(x_*)\) matches the fitted halfplane up to
area \(10^{-33}\). Formula (RF2) thus calibrates this
cut to the common oriented normal.

Extend the same line cut to half-length \(D/100\).
For this, the actual pair equality in the binary
square of half-width \(D/32\) about \(x\), in the fitted
normal frame, has all oriented normals within
\(2.6\cdot10^{-27}\) of that normal. The local graph
through \(x\) continues in both tangential directions
with slope at most \(6\cdot10^{-27}\), since the entire
square is within the binary disk and its height stays
strictly between the normal sides. Every zero along
a normal segment in the square is upward, so the
continued graph is the only one there and the two
sides have the prescribed labels. This also follows
directly by continuing the implicit graph to the
edge of its projected interval: a finite interior
endpoint is still a nondegenerate active zero.
At appended coordinates \(H\le |t|\le D/100\)
the distance to the graph is at least
\((|t|-1)/\sqrt{1+(6\cdot10^{-27})^2}\), since \(x_*-x\)
is parallel to the cut normal and has length at most one.
The distance to the square sides is at least
\(D/32-|t|-1\). Both bounds exceed \(|t|/2\).
Thus the cut in this range has actual phase depth
at least \(|t|/2\). The extra stress costs at most
\[
        (8192/H)\exp(-H^2/64)+(2D/25)|\beta|
\]
in the local midpoint density units, by the proof of (RF1).
The endpoint depths are at least \(D/200\).
They are in their corresponding \(D\)-model sectors
with depth at least \(D/200-\alpha D\), by reverse
winner-set inclusion. Join to the canonical model cut
through the corresponding convex sectors. The joined
model depths are at least \(D/200-\alpha D\) and their
actual depths at least \(D/200-2\alpha D>D/800\).
The total join length is below \(12D\), and the region
fits the same (RF1) comparison window. The common
physical midpoint-density ratios and the existing
dyadic force bounds apply.

These calibrated canonical model cuts replace the
central cuts in (BC1). Beyond distance \(D\), its
mesoscopic and binary cut chains apply as stated.
The descending crossing identifies the central family
of directions and the outer normals with those of
the centered reference at tolerance \(\theta\).
The graph construction on physical \(B_{24}\), the
post-gauge tolerance, and exterior confinement are
therefore unchanged. The only modified noise test for
this chart is the shorter RF2 cut and its extension,
instead of the RF2 calibration using the full large
microscopic observation radius.
[Short physical chart](THREE_CELL_NEAR_ONE_SHORT_PHYSICAL_CHART.md)

## Launch at the new tolerance

Take \(0<e\le10^{-2070}\). Equation (PSR4) gives
\(d\le10^{-744}\). The same price estimate as in
(WP5), with cutoff 4000, gives \(|\beta|/e\le10^{-353}\);
the actual physical triple is at distance at most
\(10^{-364}\) from the Gaussian center by (GS5).
Keep \(R_{\rm a}=10^{1174}\), \(\Lambda=10^{-12}\)
and the short starting cut \(H=10^4\) in (SC2),
but use strip target \(h=10^{-55}\).
The sufficient quadratic radius guard
\(e R_{\rm a}^2\le10^{-35}\Lambda\) in (CB3) can be
replaced by the explicit short-cut force inequality
of (SC2). In that inequality the terms are
\(720\theta H^2\), \(10^5eR_{\rm a}\), the indicated
tails, and \(20eH^2+4He\); each is checked directly.
The physical size guards in (MF8), (JD4) and (JD5),
and (BP2) for the shortened support still hold.
In the slope estimate (AF5), the only quadratic
noise-size term is \(O(e^2 R_{\rm a})\), bounded by
\(e\) from \(eR_{\rm a}\le10^{-20}\).
The sharper force error bound (WP5), rather than
the uncentered (NC2), is used for the shell.

The weighted pinning proof (WP2)–(WP3) gives
\(\sqrt{\mathcal J}<17\cdot10^{-55}\).
Multiplication by \(1460(10^8)^2\) gives the
required error \(10^{-33}\) in (OL1).
The shortened bounded chart and (R23) thus give
unrestricted balanced three-cell optimality and
uniqueness for
\[
                    \rho\ge1-\tfrac12\,10^{-4140}.
                                                               \tag{OL2}
\]

[Weighted pinning and shell bounds](THREE_CELL_NEAR_ONE_WEIGHTED_TRIPOD_PINNING.md)
· [Final relative comparison](THREE_CELL_NEAR_ONE_EXPLICIT_BINARY_COMPARISON.md)
· [Exact scalar replay](check_three_cell_near_one_oriented_local_chart.py)
