# Common binary graph collars at a right contact

The signed cut residual bounds the number of long interface branches
with an incorrectly oriented normal. A common annulus avoiding
those branches contains all three correctly oriented binary graphs.
Its existence uses the patchwise curvature estimate and the
phase clearing at a larger scale.

[Signed regret and phase clearing (LR1)–(LR2)](THREE_CELL_REGRET_PHASE_CLEARING_AND_CUTS.md)
· [Nearby oriented normals and outgoing graph pieces (LC1), (LC3), (LC7)–(LC8)](THREE_CELL_LOCAL_CURVATURE_FROM_STABILITY.md)
· [Affine graph estimates (AF2)–(AF5)](THREE_CELL_NEAR_ONE_AFFINE_TORQUE.md)
· [Normal taper (GT1)](THREE_CELL_GRAPH_FREE_BINARY_TAPER.md)

Use the notation of (LR1) and (LC8). Let \(A\) be an actual balanced
planar maximizer with \(S'_r(A)\le S'_r(T)\), where \(T\) is the
fixed centered labeled simplex used for the regret. Take
\[
 \sigma=\sqrt{1-r^2}\le10^{-120},\qquad
 \ell=\max\{L_1^{1/3}+\sigma\sqrt{24\log(1/\sigma)},\sigma^{1/3}\}
        \le 10^{-21},\qquad R=5\cdot10^6\ell.
\]
Choose \(5\cdot10^{11}\le K\le10^{19}\), set \(w=4R+2\ell\), and take
\[
                    b=\sigma^{11/12}/3000 .
\]
There exists \(s_0\in[K\ell,2K\ell]\) such that in every one of the
three reference ray coordinates the actual interface in
\[
                |s-s_0|<b,\qquad |t|<w                       \tag{CB1}
\]
is a single analytic graph with the prescribed tag and orientation,
of slope less than \(11/100\). The two sides have their respective
reference labels. Thus the same interval of centered equilateral
triangle crosscuts carries three complete binary graphs.

### Phase and curvature geometry

In the larger boxes \(s\in[K\ell,2K\ell]\), \(|t|\le w\),
the proof of (LR2) gives spectator clearing through every
\(B_{R+\sigma}(q)\) about a tie. Indeed the spectator is contained in
the opposite tangential half-plane so that after the \(3R\) margin
of (LR1) its distance is still greater than \(\ell\). All relevant
centers with their \(3R\) margins have norm below \(1/2\), since
\(2K\ell\le.02\). Along the normal sides and in a neighborhood of each,
(LR1) clears the two labels other than the prescribed pure phase, since
the opposite incident reference phase is at distance greater than
\(3R+\ell\). Hence neither active wall nor triple junction can end
a binary branch in the interior, by the continuation in (LC1).
Only the regular active ties enter the argument.

Orient \(N(q)\) into the same phase as the reference unit normal \(n\).
Call a tie bad if \(|N(q)-n|\ge1/10\). By (LC3) in the binary
ball about a bad tie \(q\), any two regular points along an initial
branch of arclength \(b\) that have arclength separation at most
\(\sigma\) have normal difference bounded by
\(\epsilon_N=(2\cdot10^{15}\sigma/R^2)^{1/4}<3\sigma^{1/12}\).
Divide an initial piece into at most \(b/\sigma+1\) such steps.
The resulting difference from \(N(q)\) is at most
\(1/1000+3\sigma^{1/12}<1/500\). The arc stays inside the admissible
ball because \(b<R/8\) and \(R\ge8\sigma\). As in (LC7), its
tangent projection has derivative greater than \(99/100\) in the
forward orientation, prohibiting a return before length \(b\).
It has no other means of termination before that length. All its
points therefore have \(|N-n|>1/20\).

### Ordered-pair cost of a long bad branch

Write \(\alpha\) for the threshold defining a bad tie, initially
\(1/10\). The test below needs the deviation
\(\delta=|N(y)-n|\ge\alpha/2\) at its center \(y\) on the branch,
and \(\epsilon_N\le\alpha/1000\). Both bounds hold here.
They will also hold under the smaller-slope guards below.

Use (LC3) in the coordinates at \(y\) with normal \(N(y)\).
Every active tie in the square of half-width \(\sigma/2\) has
normal within \(\epsilon_N\) of \(N(y)\). Indeed the square is
within distance \(\sigma\) of \(y\), and lies in the inner
comparison ball \(B_{R/2-\sigma}(q)\) about the initial bad tie,
since \(b<R/8\) and \(R\ge8\sigma\). The graph through \(y\) has
slope at most \(2\epsilon_N\) up to each tangent side of the
square. The slope bound prevents an exit at a normal side, while
(LC1) gives continuation at any interior endpoint. Any other
active crossing of the same normal fiber would have the same
orientation, which contradicts alternation because there are only
two phases. The square is therefore exactly binary above and
below that graph, whose heights have magnitude at most
\(\epsilon_N\sigma\).

Choose the displacement \(z=Y-X\) with length between
\(\sigma/4\) and \(\sigma/2\) and angle at most \(\delta/4\)
from \(v=(N(y)-n)/\delta\). Since \(N(y)\cdot v=\delta/2\)
and \(n\cdot v=-\delta/2\), this gives
\[
             N(y)\cdot z\ge \delta|z|/4,\qquad
             n\cdot z\le-\delta|z|/4 .
\]
Choose the two endpoints' midpoint within tangential distance
\(\sigma/4\) and normal distance \(\delta\sigma/64\) of \(y\)
in the coordinates with normal \(N(y)\). The endpoints belong
to the local square. Their normal projections about \(y\) have
opposite signs and magnitude at least \(\delta\sigma/64>
\epsilon_N\sigma\). They therefore carry opposite actual labels,
in the reverse order of the reference normal projection. The reference cutoffs in (NCW2) have disjoint support. If the
matching term is active, it has the wrong sign. If a different
term is active, its contrast factor is at most \(1/2\).
In both cases the signed residual is at least \(1/2\).

The midpoint rectangle has area \(\delta\sigma^2/64\), and the
displacement sector has area \(3\delta\sigma^2/64\).
The change from the midpoint and displacement to the two
endpoints has absolute Jacobian one. For each such ordered
pair the joint density exceeds \(1/(64\sigma^2)\).
Indeed the endpoints lie in \(B_{1/2}\) and
\(|Y-rX|\le\sigma/2+(1-r)/2\le.52\sigma\).
The density bound follows from
\((2\pi)^2<40\) and
\(\exp[-(1/8+.52^2/2)]>.73\).
Counting both endpoint orders, each test therefore charges more
than \(3\delta^2\sigma^2/2^{18}\), hence more than
\(2\cdot10^{-6}\alpha^2\sigma^2\), to \(\mathcal E\).

Along the arclength \(b\) piece, take test centers spaced
\(\sigma\) in arclength. The tangent projection bound gives
separation greater than \(99\sigma/100\), so their midpoint
rectangles are disjoint: each lies within \(.26\sigma\) of its
center. Since \(b/\sigma\ge2\), there are at least \(b/(2\sigma)\)
of the tests. The total cost per bad starting tie is greater than
\[
          10^{-6}\alpha^2\sigma b.                             \tag{CB2}
\]
All endpoint tangent coordinates of these tests lie within \(2b\)
of the starting tie's tangent coordinate.

### Simultaneous longitudinal selection

For each ray pick a maximal \(5b\)-separated set of tangent
coordinates of bad ties in \([K\ell,2K\ell]\). The set is finite by
the bounded interval, and its \(5b\)-neighborhood covers every bad
coordinate there. Choose a tie for each selected coordinate.
The endpoint supports of tests from distinct chosen ties of one ray
are disjoint because each has tangent extent at most \(2b\).
Together (CB2) and (LR1) bound the number \(N\) per ray by
\[
                       N b\le1.1\cdot10^8\alpha^{-2}\ell .
\]
Remove the closed \(6b\)-neighborhoods of all selected coordinates
of all three rays, and the \(b\)-neighborhoods of the two ends of the
original tangent interval. The excluded length is at most
\(3.96\cdot10^9\alpha^{-2}\ell+2b<K\ell\). Any remaining \(s_0\) gives
an entire interval \((s_0-b,s_0+b)\) with no bad active tie.

Every regular active tie in (CB1) now has \(N\cdot n>199/200\)
and tangential normal projection of magnitude less than \(1/10\).
Its graph continues throughout the chosen interval, since that slope
bound gives a limit at any interior tangent endpoint, the pure
lateral neighborhoods forbid normal escape, and there is no interior
termination of an active binary tie. The continuation is unique by
(LC1). At almost every transverse section there must be a crossing
between the prescribed pure sides. Every crossing has the positive
orientation, so the signed crossing number one forces exactly one.
Any additional graph would also give a crossing at such a section.
There is therefore one full graph per ray with slope
less than \((1/10)/(199/200)<11/100\).

### Circular shell version and small slopes

The selection can instead use the radii \(|q|\) of bad ties in
\([K\ell,2K\ell]\). Every active interface there belongs to one of
the three outgoing strips. Indeed any point of a reference phase
with distance greater than \(3R+\ell\) to its two adjacent
reference rays has the two other labels cleared by (LR1).
Since the annulus lies far outside \(B_{10w}\), the strips
are disjoint and only the outgoing rays can meet them.
Near each stripped tie its tangent coordinate is at least
\(|q|-w\), so the binary ball and lateral purity arguments
continue to apply.

The cost (CB2) and the uniqueness of its selected test supports
still hold with radial buffers since \(x\mapsto |x|\) is
1-Lipschitz. Thus one obtains a whole common circular shell
\(s_0-b<|x|<s_0+b\) with all three strips free of bad ties.
The actual outgoing tangent has positive radial projection
throughout each strip, since its angle to the reference tangent
is bounded by the normal deviation and \(|t|/s\le w/(K\ell-w)\).
Therefore every graph extends to both radial edges of the shell,
and there is exactly one correctly oriented transition per ray
on each circle, by the pure phases and the signed crossing number.
There is no claim that the resulting three graphs align to one
tripod within a small absolute noise-coordinate tolerance.

For a prescribed threshold \(\alpha\in[1/200,1/10]\), the same
proof works with bad ties defined by \(|N-n|\ge\alpha\),
\(K\ge5\cdot10^9\alpha^{-2}\), and \(\ell\le1/(100K)\).
The arc normal variation stays below \(1/500\le\alpha/2\),
and \(\epsilon_N\le\alpha/1000\) holds throughout this range.
Thus (CB2) gives the same excluded-length estimate
\(3.96\cdot10^9\alpha^{-2}\ell+2b<K\ell\).
The tangent slope in the reference ray coordinates is at most
\(\alpha/(1-\alpha^2/2)\). In particular \(\alpha=1/200\)
gives slope less than \(1/100\), as used in the inverse-radius
affine estimates in (AF1)–(AF5) and their successors.

### Local affine error at the three common cuts

Take \(\alpha=1/200\) in the circular version. Put
\(e=\sqrt{2(1-r)}\) and \(R_0=b/(16e)>10^5\).
At the crossing \(q\) of radius \(s_0\) on each arm use noise
coordinates based at \(q\) in the reference ray directions.
The actual graph extends for \(|s|\le4R_0\) with Lipschitz constant
\(\Lambda\le1/100\) and \(f(0)=0\), since that portion stays within
distance \(b/2\) of \(q\). Every ball of radius \(R_0\) around
an evaluated graph point with \(|s|\le2R_0\) is represented by
the same binary graph. Indeed the physical distance from \(q\)
is then below \(b/4\), the ball stays in the common circular shell
and the ray's binary ball, and graph uniqueness holds on the
portion of the shell that it meets. Extend the graph outside
\([-4R_0,4R_0]\) by constant values. With \(d=R_0\),
(AF5) at physical center \(q\) bounds the derivative forcing by
\[
          \epsilon_1\le e+2(R_0+1)e^{-R_0^2/2}.
\]
Here \(|q|\le.02\), \(\Lambda\le.01\), and
\(\sup_{|s|\le2R_0}|f(s)|\le2R_0\Lambda\).

For (AF2), \(eR_0^2=b^2/(256e)\le\sigma^{5/6}/(256\cdot3000^2)\).
Also \(R_0^2(R_0+1)e^{-R_0^2/2}<1\) because \(R_0>10^5\).
Thus the slope energy is \(E_{R_0}\le1/R_0\).
The \(k_*\) of (AF3) exceeds \(1/8\) for the stated slope bound,
so for \(1\le M\le R_0-1/4\) there is an affine line through
the central crossing with height error at most
\[
                        13 M^{3/2}/\sqrt{R_0}.               \tag{CB3}
\]
For \(M=R_0^{1/6}\) this goes to zero like \(13R_0^{-1/4}\)
on a growing microscopic observation interval, simultaneously
for the three arms. It gives intrinsically fitted binary
sections for a force and torque calibration. The fitted
lines here have individual poses.

### A common tripod on a thinner shell

A regular tripod can interpolate three simultaneous crossings
without first estimating each extrapolated line offset. Retain the
right-contact and \(\ell\) hypotheses, now with any
\(0<\alpha\le1/10\) and with
\[
 K\ge5\cdot10^9\alpha^{-2},\qquad \ell\le1/(100K),\qquad
 \sigma\le\min\{10^{-120},(\alpha/10^6)^{12}\},\qquad
 b_\alpha=\alpha\sigma^{11/12}/30 .
\]
Repeat the circular selection with \(b_\alpha\) in place of \(b\).
In the initial branch argument its angular variation is at most
\(\alpha/10+3\sigma^{1/12}<\alpha/2\), and
\(b_\alpha/\sigma\ge10^6/30\). The normal boxes in the pair
tests use \(\epsilon_N\le3\sigma^{1/12}\le3\alpha/10^6\).
The midpoint and displacement test therefore applies with
\(\delta\ge\alpha/2\), giving the charge in (CB2) and the same
excluded-length and slope bounds. Some \(s_0\in[K\ell,2K\ell]\)
has three full binary
graphs on \(s_0-b_\alpha<|x|<s_0+b_\alpha\).

Let \(t_i\) be the three outgoing reference ray directions and
\(n_i=Jt_i\) their quarter-turned normals. The three actual
crossings \(q_i\) at radius \(s_0\) have coordinates
\(q_i=x_i t_i+y_i n_i\) with \(x_i\ge s_0/2\) and
\(|y_i|\le w\). Put \(X=\sum_i x_i\) and \(Y_0=\sum_i y_i\).
Rotate all the normals by
\(\vartheta=\arctan(Y_0/X)\), writing \(n_i'=Jt_i'\) for the
rotated normals. Then
\[
 \sum_i n_i'\cdot q_i=Y_0\cos\vartheta-X\sin\vartheta=0.
\]
Write \(c_i=n_i'\cdot q_i\) and set
\(p=(2/3)\sum_i c_i n_i'\).
The identities \(n_i'\cdot n_j'=-1/2\) for distinct indices
give \(n_i'\cdot p=c_i\). Also
\(|\vartheta|\le2w/s_0\), \(|c_i|\le3w\), and \(|p|\le6w\).
Since \(w/s_0<.0041\alpha^2\), the angles satisfy
\(|\vartheta|<\alpha/100\), the apex satisfies \(|p|<s_0/8\),
and each \(q_i-p\) points along the outgoing direction \(t_i'\).
The resulting regular tripod \(Y\) has all three specified
crossings with the original cyclic labels.

In noise coordinates based on \(e=\sqrt{2(1-r)}\), let \(W>0\)
and assume
\[
                       eW\le b_\alpha/2,\qquad
                       H=3\alpha W\le1/10 .                  \tag{CB4}
\]
For an actual crossing at radius within \(eW\) of \(s_0\), its
tangential position on the original ray differs from that of
\(q_i\) by at most \(2eW\). Indeed, along its graph the radial
derivative in the outgoing tangent variable exceeds \(1/2\),
using the slope \(\alpha/(1-\alpha^2/2)\) and
\(|t|/s\le w/(K\ell-w)\). Its signed normal distance to the
new reference line is bounded by
\[
 2eW\big(|\sin\vartheta|+\alpha/(1-\alpha^2/2)\big)<eH .
\]
The three actual and the three comparison crossings have
the same cyclic order and corresponding tags on each circle.
The signed distance to the new reference line is monotone
along the intervening short circle arc, since both crossings
are in the outgoing neighborhood of the original direction.
Thus all misassignments in the shell lie in the three
outgoing strips of normal half-width \(H\) in noise coordinates,
and each strip uses only its two incident labels.

For (GT4), use shell midpoint \(s_0/e\), shell half-width \(W\),
and take its radius parameter \(R_{\rm sh}=s_0/e\).
Choose \(D\ge1\) and \(L>8(D+H+1)\) with
\(L+10(D+H+1)<W\). The large radius guard follows from
\(L+W+D+H+1<2W\) and \(1000b_\alpha<s_0\).
The Gaussian midpoint weight divided by its density at
the physical apex \(p\) has parameters
\[
       \nu=2ep/(1+r),\qquad \eta=e^2/(1+r),\qquad
       \sup w_{\rm mid}=\exp(|p|^2/(1+r))\le2 .
\]
In particular its flattening parameter in (GT4) satisfies
\(B\le2|p|eW+(eW)^2\le |p|b_\alpha+b_\alpha^2/4<1/2\).
Consequently the finite tapered-shell comparison (GT4) applies
to the actual candidate and this pose of the comparison
tripod under the displayed guards. The interpolation does
not estimate any tails outside the shell, or give the centered
support and centroid gauge of the exterior comparisons.

### Lower launch scales

The artificial floor \(\sigma^{1/3}\) in the preceding selection
can be reduced. In (CB4) take
\[
  \ell=\max\{L_1^{1/3}+\sigma\sqrt{24\log(1/\sigma)},\,
                                  \sigma^{2/5}\},\qquad
  \epsilon=(80\sigma/\ell^2)^{1/4},\qquad
  b_\alpha=\alpha\sigma/(100\epsilon).
                                                               \tag{CB5}
\]
Require \(\sigma\le\min\{10^{-120},(\alpha/(3\cdot10^4))^{20}\}\)
and keep the same guard \(\ell\le1/(100K)\).
The proof of (LR1) and phase clearing uses only lower bounds on
\(\ell\) by its regret and Gaussian tail terms, so it applies with
this choice. In the circular selection (LC3) gives the bound
\(\epsilon\le3\sigma^{1/20}\le\alpha/10^4\).
The accumulated change over the branch of length \(b_\alpha\)
is at most \(\alpha/100+\epsilon<\alpha/2\), and
\(b_\alpha/\sigma\ge100\). Also \(b_\alpha<\ell/8\) since
\(b_\alpha/\ell=\alpha\sigma^{3/4}/(100\,80^{1/4}\sqrt{\ell})\)
and \(\ell\ge\sigma^{2/5}\).
These inequalities give all the branch, pair-test and packing
guards of (CB4) with the new \(b_\alpha\). They also give the
longitudinal version (CB1) with this same \(b_\alpha\) and
slope at most \(\alpha/(1-\alpha^2/2)\), by selecting the bad
tangent coordinates in place of the bad radii.
The interpolation and finite weighted taper continue to apply
under \(eW\le b_\alpha/2\) and \(3\alpha W\le1/10\).
For a fixed \(\alpha\), its available shell half-width in
noise units tends to infinity as \(\sigma\) tends to zero.

For pinning at a noise-coordinate radius \(Q\le3s_0/e\),
the factor \((|\nu|+2\eta Q)Q^2\) in (WP2) is at most
\(126s_0^3/e\). Indeed \(|p|\le s_0/8\),
\(|\nu|\le 2e|p|\) and \(\eta\le e^2\).
Consequently it is at most
\[
                 4032K^3(L_1/\sigma+\sigma^{1/5}).
\]
Here \(\sigma\sqrt{24\log(1/\sigma)}\le\sigma^{2/5}\),
\(\ell^3\le4(L_1+\sigma^{6/5})\), \(s_0\le2K\ell\), and
\(e\ge\sigma\). In particular the artificial launch floor
does not by itself obstruct this curvature guard. A quantitative
bound on \(L_1/\sigma\), and the rest of the weighted pinning
and quota estimates, are still needed.

[Weighted pinning (WP2)](THREE_CELL_NEAR_ONE_WEIGHTED_TRIPOD_PINNING.md)

### Scope

The common observation collar has physical tangent length
\(2b=\sigma^{11/12}/1500\), which is at least
\(\sigma^{-1/12}/2200\) in the noise coordinates based on
\(e=\sqrt{2(1-r)}\).
The isolated clean sections of (LR2) and the separate local
graph pieces of (LC8) are replaced here by a full common interval
of clean sections with a slope bound in the fixed simplex frame.
The search annulus permits \(K=5\cdot10^9\alpha^{-2}\) under the
explicit guard on the coarse scale \(\ell\). The common pose
in (CB4) fits the crossings on a narrower shell without
extrapolating the individual affine poses of (CB3).
Using (GT4) here still leaves its gluing cost, Gaussian
weight and quota errors to be absorbed in the central and
exterior comparison. This result gives a finite fitted shell,
while (XT1) has a separate hypothesis about the whole exterior
relative to a centered reference.
