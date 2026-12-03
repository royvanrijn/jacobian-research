# Area-based alignment for the short Gaussian chart

Let \(e=\sqrt{2(1-\rho)}\). Balanced three-cell Gaussian simplex
optimality and uniqueness hold in every admissible dimension for
\[
             1-\tfrac12\,10^{-1770}\le \rho<1.                   \tag{AA1}
\]
Mismatch area determines normal alignment and permits shorter binary force calibration. The argument supplies the chart required by (R18)–(R23) for actual maximizers, with a post-gauge tolerance of \(6\cdot10^{-9}\).

At the noise and annular caps of (R23), the directed core budget
has positive root \(6.4230868901\ldots\cdot10^{-9}\). The smaller
chart tolerance used here keeps both comparison coefficients above
\(1/512\).
[Directed comparison budget](check_three_cell_explicit_binary_comparison.py)

[Previous near-one composition (ST2)](THREE_CELL_NEAR_ONE_SHARP_WEIGHTED_BLEND_PACKING.md) · [Final relative comparison](THREE_CELL_NEAR_ONE_EXPLICIT_BINARY_COMPARISON.md) · [Short physical chart (SP1)](THREE_CELL_NEAR_ONE_SHORT_PHYSICAL_CHART.md)

## Detect the orientation in area

Let \(D=B_L(0)\subset\mathbb R^2\), let \(u,n\) be unit normals with
angle \(\vartheta\in[0,\pi]\), and set
\(H_u=\{u\cdot x\ge0\}\), \(H_{n,a}=\{n\cdot x\ge a\}\). Then
\[
          |(H_u\triangle H_{n,a})\cap D|
                 \ \ge\ L^2\min(\vartheta,\pi/2)
                 \qquad(a\in\mathbb R).                         \tag{AA2}
\]
Indeed, each disk section at \(t=n\cdot x\) is symmetric in the remaining
coordinate. If \(u\cdot n\ge0\), its fraction \(q(t)\) in \(H_u\) is at
least \(1/2\) for \(t\ge0\) and at most \(1/2\) for \(t\le0\).
The threshold zero therefore minimizes mismatch, even among choices
constant on each section. The two centered halfplanes disagree on
two sectors of angle \(\vartheta\).
If \(u\cdot n<0\), the two inequalities for \(q\) reverse. The
disagreement of the empty set with \(H_u\) is half the disk area.
The change due to \(H_{n,a}\) is the sectional integral of \(1-2q\)
over \(t\ge a\). It is nonnegative for \(a\ge0\). For \(a<0\) use that
its integral over the full disk is zero and subtract the nonpositive
integral over \(t<a\).

Suppose a binary window contains the square of half-width \(L\) about
an actual tie \(x\) in the \(u\) frame. If all active normals in this
square are within \(\eta=10^{-14}\) of \(u\), the score equality is a
unique graph across the square of slope at most \(2\eta\). The implicit
graph through the tie continues to both tangent sides since its height
stays within \(2\eta L<L\). On each normal segment all zeroes are
upward, which excludes a second zero and identifies both sides.
Integration of the graph height bounds the mismatch with the centered
\(u\)-halfplane in \(B_L(x)\) by \(4\eta L^2\).
A binary reference partition on this disk is an \(n\)-halfplane of
some offset. If \(|u-n|\ge\theta/10\) for \(\theta=6\cdot10^{-12}\),
(AA2) gives an actual-to-reference area mismatch of at least
\((\theta/10-4\eta)L^2\), since \(\vartheta\ge |u-n|\).
This comparison is independent of the reference offset.

## Physical patches and normal alignment

Let \(d=\gamma_2(A\ne T)\) after centering and aligning \(T\).
In the following assume \(d\le10^{-309}\).
Keep \(\ell_c=10^{-100}\) for the ternary mesoscopic windows of (BC1).
For outer binary patches use a second length
\(\ell_f=10^{-70}\). Put \(d_j=4\cdot10^{-6}\ell_j\) for \(j=c,f\).
Use the two-sided coarse winner-set test in (SP1) at depth \(d_c\)
on \(B_{2.01}\) and at depth \(d_f\) on \(B_{24.01}\).
The corresponding phase-density tests use \(B_{2.1}\) and \(B_{24.1}\),
where the Gaussian densities are above \(10^{-2}\) and \(10^{-128}\).
In both tests \(d\) lies strictly below the density floor times
\(c_{\rm den}d_j^2\), with \(c_{\rm den}=9\cdot10^{-13}\).
The microscopic radius conditions in (JD1) hold for each test.
The winding test at radius \(\ell_c/2\) produces an actual triple \(p\),
and all actual triples in the physical chart lie within \(2d_c\) of
the origin. For the latter conclusion, the global test first puts
them in \(B_{2d_f}\subset B_{2.01}\).

The central transfer of (OL1) uses \(\ell_c\) and supplies a common
orientation within \(\eta\) for each pair at ties within physical
distance \(\ell_c\) of \(p\). Keep the same mesoscopic triples and
uniqueness argument, with the smaller binary collar sizes below.
For each reference arm choose the perpendicular segment of
half-length \(\ell_c/100\) at outgoing coordinate \(\ell_c/2\).
Its endpoints have opposite strict labels by the depth-\(d_c\) test,
and there is no spectator on the segment or in its
\(\ell_c/10^4\)-neighborhood. Thus it has an actual pair tie \(x\).
Every tie in its binary square of half-width \(L=\ell_c/20000\)
uses the same central orientation. Formula (AA2) on the disk inscribed in this square
forces that orientation to differ from the reference by less than
\(\theta/10\).

Now take any tie \(x\) with \(|x-p|\ge\ell_c/2\).
If \(|x|\le1\), use the depth \(d_c\) and length \(\ell_c\).
If \(|x|>1\), use \(d_f,\ell_f\); in particular \(|x-p|>\ell_f/2\).
Write \(\ell\) and \(d_*\) for the chosen length and depth.
The reference halfspace conditions give normal distance at most
\(d_*\) and outgoing coordinate above \(.49\ell\) for the
corresponding arm, just as in (BC1). All local points for the smaller
patch lie in \(B_{2.01}\). For the larger patch at a main chart tie
in \(B_{24}\), they lie in \(B_{24.01}\). The reference spectator
is absent on \(B_{\ell/8}(x)\), and the actual binary chain there
can use top scale \(t=\ell/(4096e)\) at \(x\) and at every tie
in \(B_{\ell/10^4}(x)\). The last comparison of equal-scale cuts
has actual joining depth at least
\[
               t(1/10-\alpha_b)-2d_*/e>t/20,
                   \qquad \alpha_b=1/100.
\]
Only binary fits enter these outer chains, so the ternary
physical normalization bound remains tied to \(\ell_c\).
The force calculation below puts all their oriented normals
within \(\eta\) of \(u=n_x\). Apply (AA2) on \(B_{\ell/20000}(x)\).
For either patch the mismatch lower bound from (AA2), times its
density floor, exceeds \(10^{-309}\) if \(|u-n|\ge\theta/10\).
This identifies the reference normal throughout the chart, with
total error at most \(\theta\).

In the graph continuation of (SP1), the common depth \(d_f\)
replaces \(d_0\). It remains much smaller than the normal gaps
used at macroscopic tangent radii, and the junction is within
\(2d_c\). The continued rays to coordinate 23 stay in \(B_{24}\).
The same annular rectangles, label identifications and
rotation gauge then supply (SP1) with post-gauge tolerance
\(6\cdot10^{-9}\). Auxiliary exterior confinement still follows
from (CF2) and (CF5), because \(d<10^{-119}\) and \(e\ll10^{-35}\).

## Shorter binary supports and force calibration

In (FB1)–(FB2) take \(\xi_b=8\cdot10^{-17}\),
\(\alpha_b=1/100\), \(S_b=10^{52}\).
As before, use \(\epsilon=\xi_b/16\) with rescaling by \(4t\).
At \(t=S_b\), \(\delta=1/(4S_b)=10^{-6}\lambda\) for
\(\lambda=\epsilon^2/10^{12}\). The tail test follows from
\(\exp(-v)\le100!/v^{100}\) with \(v=w^2/(2\delta^2)\).
The fit error \(8\cdot10^{-17}\) is strictly below
\(c_{\rm den}\alpha_b^2\). All depth and support geometry of (FB2)
continues to hold.

In (SC1), the support prefactor \(10^{150}\) may be reduced to
\(10^{137}\). Indeed its first estimate with \(L=6\),
\(e\le U^{-1}\), \(g=9\cdot10^{-10}\), and \(\exp(72)<10^{32}\)
has exact coefficient
\[
        \frac{65536(22/7)10^{32}}{g^2}
                      \left(4\cdot10^7+\frac{2\cdot10^{47}}{g^2}\right)
              <10^{121}.
\]
Thus \(\theta_6^4<10^{121}/U\) is already below the
required \(\varepsilon^4/(10^{16}T_b^4)\).
The proof of (SC1), including the cut-budget exclusion of a second
track, applies unchanged.

For the bounded chart, calibrate the binary starting cut at
\(H_b=10^4\). Take graph slope at most \(4\cdot10^{-27}\)
through half-width \(10S_b\). The right side in (RF2) is
less than \(4\cdot10^{-16}\), using the initial mismatch
\(18(2\cdot10^{-27})H_b^2\).
The short nested cuts before \(S_b\) have joining depth at least
\(r/20\). Hence their tail sum uses
\(r\exp(-r^2/6400)\) at \(r\ge H_b\), rather than using
\(r/20000\) down to the first cut.
All joins using \(r/20000\) have \(r\ge S_b\).
The bounds at \(H_b\) and at \(S_b\) from
\(\exp(-v)\le100!/v^{100}\) decay as \(r^{-199}\) afterward.
The geometric sums and single joins are bounded as in (BC1),
now with \(100\ell_f\), \(100\ell_f^2\) bounding the physical
linear and quadratic sums. These bounds rule out any accumulation
proportional to the number of scales.

Use \(S_{\rm ch}=10^{463}\), \(D=10^{468}\),
\(b_{\rm ch}=10^{469}\). The reduced (SC1) support for
the chart starting graph is less than \(S_{\rm ch}\).
The central cut of (OL1) keeps half-length \(10^7\).
Its calibration error is below \(2\cdot10^{-31}\), including
the extension to \(D/100\). The two central and binary
normal calibrations, the (RF1) errors, and the
normalizations at amplitude greater than \(1/3\), yield
all common-orientation errors below \(10^{-14}\).
The score-jet, degree, and separation arguments of (OL1)
require its same \(10^{-33}\) local pose-fit mismatch.

For the microscopic annular launch, keep \(\Lambda=10^{-12}\),
\(\alpha=10^{-20}\), \(\xi=10^{-54}\), and \(H=10^4\), but
use binary seed parameter \(\theta_{\rm seed}=10^{-31}\) in
(CB4) and take \(R_{\rm a}=(13/10)\,10^{480}\).
Here \(B=S_b\), and (SC1) supplies slope at most
\(2\theta_{\rm seed}\) through half-width \(4B\).
The launch collar is binary on \(B_{R_{\rm a}/20}\) by (FB2).
Thus the seed graph needs \(4U<R_{\rm a}/20\);
the sufficient \(R_{\rm a}\ge10^6U\) in (CB3) is not
needed once this support inclusion and the separate constraint
\(R_{\rm a}/10^4\ge100B\) have been checked.
They both hold. The short-cut force budget replacing the
last quadratic noise guard in (CB3) is strictly below
\(10^{-20}\), with leading term
\(720\theta_{\rm seed}H^2=7.2\cdot10^{-21}\).
Therefore the anchored graphs and normal directions in (CB4)
remain valid.

## Compose the noise interval

Use (ST2) for \(e\le10^{-1023}\). For
\(10^{-1023}<e\le10^{-885}\), obtain the initial
\(d<10^{-8}\) by (UR4) followed by (PSR3), with
\(M=24,\xi=10^{-74},s=10^{-210}\).
The scalar input inequalities of (UR3)–(UR4), including
the (MF1) length cap, hold at \(e=10^{-885}\).
Here the repaired partition has mismatch at most \(2b\)
and a perimeter upper deficit \(E_{\rm per}\) satisfying
\(10^7E_{\rm per}<(10^{-8}-2b)^2\); the quadratic
perimeter theorem (PSR3) suffices for the stated entrance.

For the decade index \(10^{-(n+1)}<e\le10^{-n}\),
the proof (ST0)–(ST1) applies to \(885\le n<1023\).
Its ternary smoothing, phase-density packing, weighted perimeter
expectation and translation repair bounds remain valid. For the (MF8) size test, the ratio of the
linear size coefficient to the local tolerance is largest at the
first decade and strictly below one there.
In particular \(625(n+1)\le n^2\),
\((5(n+1))^{200}<10^n\), and
\(((n+2)/(n+1))^{200}<10\) give the weighted clock estimates,
and the Young term is at most \(10^{133}\sqrt e\).
Therefore
\[
                     d\le 3\cdot10^{133}\sqrt e
                        \le 10^{-309},
             \qquad  \sqrt d < 3.1\cdot10^{-155}.
\]
This is the coarse input for both physical patches.
Apply (GS5) with \(\sqrt d<3.1\cdot10^{-155}\)
to the selected triple and use the original cutoff \(80\) in
(CF4) for the centered score prices. On this cutoff the first
pullback derivative multiplier is bounded by
\(4\cdot60+5+60\cdot80^2<4\cdot10^5\), by bounding its two
divergences, the midpoint term and the difference term separately.
Its spatial Lipschitz bound is \(12000+402+3000\cdot80^2\).
The discarded tail is at most \(819200\exp(-800)\).
The proof retains the \(e\)-factor in the resulting price bound.

The weighted pinning and shell bounds (WP3)–(WP5) hold with
\(R_{\rm a}=(13/10)\,10^{480}\) and strip width
\(h=3\cdot10^{-54}\). The weighted good-shell budget is less
than \(3h/5\), using the (GS5) pivot and the (CF4) price
rather than the coarse \(O(e)\) price bound. The square root
of the pinned Euclidean cut is below \(17h\).
Then \(1460(10^8)^2\,17h<10^{-33}\) supplies (OL1) at
each center of the required local disk. The remaining windows
and Gaussian input guards are checked for the selected scales
at the maximal noise length. The dependence in each test is
monotone as \(e\) decreases, including the physical products
\(e(\ell/e)\) when a top scale is physical.

This gives the chart just proved, and (SP1), (R23) and their
strict equality case apply to the actual maximizer. The same
dimension reduction and equality argument as (ST2) establishes
(AA1). The corresponding discrete balanced low-influence
three-candidate conclusion holds over this enlarged interval
by the existing Gaussian-to-discrete transfer.

The local theorem (LW6) is independently available on
\([9/10,19/20]\) with its stated mismatch hypotheses.
The estimates here compare actual maximizers with the simplex
only on the interval in (AA1). There is still a gap between
these correlation ranges, independently of local comparison
within the (LW6) band.

## Reproduction

From the repository root run

```sh
python3 research/plurality-stability/check_three_cell_near_one_area_alignment.py
```

The checker uses rational arithmetic for the modified scale, error,
and comparison guards. Its two output lines record the composed
noise bound and the good-shell fraction.
