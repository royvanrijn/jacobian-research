# Coarea control of the packed centers and a shorter near-one launch

The balanced regular three-cell simplex uniquely maximizes Gaussian
noise stability in every admissible dimension for
\[
                        1-\tfrac12\,10^{-382}\le r<1 .
\]
Write \(e=\sqrt{2(1-r)}\). The proof below covers
\(10^{-368}<e\le10^{-191}\). The preceding near-one theorem covers
smaller \(e\).

## Bound the packed weight using one preliminary rounding

Use the unpriced gradient-clock entrance through \(e=10^{-191}\).
In the second packing retain \(\ell=8\cdot10^{-50}\),
\(S_0=9\cdot10^{45}\), \(\xi=6\cdot10^{-7}\), and
\(\alpha=1/10\). The separated centers and their blend disks
are those used for (QP1). Write \(W=\sum_j\phi^{(2)}(c_j)\).
For the clock weight integral of (PSR4) it suffices to retain the
uniform bound \(3\cdot10^6\) for its expectation. On the required
decades \(191\le n\le367\), \(4\sqrt{n+1}<77\), so the central
part, with expected perimeter at most two, is bounded by
\(2W_{\rm per}(77)<2\cdot78\cdot130\). The Gaussian tail bound
from (PSR4) costs less than one on all these decades.
The original Markov shares and exact balancing translation
therefore still give a balanced \(B\) with
\[
 \Delta=d(A,B)\le5\cdot10^{13}e,\qquad
 E_B\le1.25\cdot10^{50}e\max(1,W).
 \tag{SL191.1}
\]
The rough count \(W\le1+1.25\cdot10^{101}d\) first gives
\(d(A,\operatorname{Orb}T)<2\cdot10^{-33}\) by the same
pre-Young estimate. In particular this first balanced choice
has \(E_B<3.126\cdot10^{-73}\) and
\(\mathcal T_\gamma(B)\le8401E_B<2.627\cdot10^{-69}\).
Use its centroid frame throughout the packed-weight argument.

Take \(a_*=10^{-30}\). If two retained centers lie in \(B_{a_*}\),
their separation \(s\) lies in \([\ell,2a_*]\).
Apply (TI1) with observation radius \(2s\) about the first
center. The required disk of radius \(6s\) has Gaussian
density above \(.13\). The tilt-to-perimeter flux bound of
(DPV3) gives comparison coefficient at most \(64\), since the
ordinary tilt divided by \(2s\) is at most \(8401E_B/(.13\cdot2s)<1\).
Thus the ordinary mismatch of the actual partition and the fitted
tripod on \(B_{2s}\), divided by \(s^2\), is at most
\[
 64\,2^{3/2}\sqrt{\frac{8401E_B}{.13s}}
                 +\frac{\Delta}{.13s^2}<\xi .
 \tag{SL191.2}
\]
Both terms decrease with \(s\). Every label has a winner within
\(4(n+1)e\) of each center. A disk of radius \(\alpha s\)
at any of these witnesses lies within \(B_{2s}\) and meets
the (DP2) physical and noise guards. It contains at least
\((\alpha s)^2/16384>\xi s^2\) ordinary area of that label.
Therefore both centers are within \(2\alpha s\) of all three
fitted sectors. Each is within \(4\alpha s\) of the common
apex, giving the impossible \(s\le8\alpha s\).
There is at most one center in \(B_{a_*}\).

For \(|c_j|>a_*\), use the same local disk \(B_t(c_j)\),
\(t=\ell/16\), and the same sector area estimate as in (QP1).
Let \(i,k\) be the highest and lowest reference scores at \(c_j\)
and \(u\) their unit pair normal into \(i\). Then
\(u\cdot x\ge.86a_*-t>a_*/16\) on this disk.
The disk contains at least
\((.65/2)t^2\phi^{(2)}(c_j)-\Delta_j\) rounded mass of label \(k\).
For its reversed-pair comparison use the central \(i\)-prism
with tangential coordinate in \([1/4,1/2]\) and \(u\)-coordinate
in \([0,a_*/32]\). Its reference Gaussian mass exceeds
\(a_*/1000\). The pointwise score-regret slicing in (DPV2)
gives \(d(B,T)\le2\sqrt{(12/5)8400E_B}<a_*/2000\).
The prism retains at least \(a_*/2000\) of rounded label \(i\).
The local disks are disjoint, so (TI2) gives
\[
 W_{\rm outer}\le
 \frac{2000\,\mathcal T_\gamma(B)/a_*+\Delta}{(.65/2)t^2}.
\]
The remaining single center has weight less than \(1/4\).
Using (SL191.1) with the same intrinsic \(W\) in this inequality
gives \(W\le1/4+\lambda(1+W)+b\), where
\(\lambda<.003\) and \(b<10^{-74}\).
Hence \(W<1\). This estimate uses the coarea fit to exclude a
second central center, and the larger central prism for every
other one.

Choose the refined clock anew. It has
\(E_B\le1.25\cdot10^{50}e\), \(\Delta\le5\cdot10^{13}e\),
\(d<1.2\cdot10^{-67}\), and \(\sqrt d<3.5\cdot10^{-34}\).
The common-clock pressure proof (QP2)–(QP3) gives
\(\|\beta\|_2<2\cdot10^{56}e^2\) with the same truncation
range and moment coefficients. The dyadic pivot and inverted
exterior seed estimates apply at the new upper noise bound.
For the dyadic proof the normalized mismatch at
\(R_{\min}=10^{17}\sqrt e\) remains below \(4\cdot10^{-20}\).
The large-radius phase witnesses, reciprocal scale sum and
score-regret anchor retain their bounds.
The physical pivot is at most \(10^{31}\sqrt e\), enclosed
uniformly by \(3.163\cdot10^{-65}\).
Each inverted exterior test has positive margin at \(e=10^{-191}\).
Their weighted repair and pure-ball propagation are unchanged.

## Shorten the calibrated binary cut and its support

Set the short cut half-length \(H=65\), the first mesoscopic
binary onset \(S_b=10^{32}\), and the anchored graph radius
\(R_b=2\cdot10^{40}\), all in noise coordinates.
Use (QS1) with half-width \(4R_b\). It gives support \(U<7\cdot10^{119}\)
and slope at most \(2\cdot10^{-6}\) in the actual-tie normal
frame. Use this slope directly in (AF5), with agreement depth
\(R_b\). The forcing is below \(10^{-188}\), and (AF2) gives
\(\sqrt{E_{R_b}}<7\cdot10^{-26}\).
For the anchored area estimate take \(M=3H=195\).
The same anchored slope and height calculation as before
bounds the ordinary mismatch on \(B_{3H}\) by
\[
 6H\,[4\sqrt M+M(8\sqrt{4M+1}+50)]\,\sqrt{E_{R_b}}
                          <1.5\cdot10^{-18}.
\]
The shorter cut thus gives the same area tolerance used in
(JD5) and (RF2). The area terms in their force bounds are at
most \(40\cdot1.5\cdot10^{-18}\) and
\(100\cdot1.5\cdot10^{-18}\), respectively.

For the concentric steps below \(S_b\) use the actual-tie
normal. The short contour is extended first to scale \(10H\),
then by doubled scales, taking shorter terminal steps as needed.
The joins are segments of this same normal line. A point on a
join outside cut half-length \(h\) has depth at least \(h/2\):
inside its \(h/2\)-ball the anchored graph displacement from
the line through the tie is at most \(2\cdot10^{-6}h/2\)
in the tangential window under consideration. All such
neighborhoods stay in the rough graph window, since the
last concentric cut can have half-length \(S_b\ll R_b\).
Consequently the weighted prefactors of the concentric depth
tails before the (JD4) or (RF1) multiplier sum to at most
\(100H\exp(-H^2/64)\). Indeed the first step contributes
at most \(10H\exp(-H^2/64)\), and doubling thereafter has
a Gaussian upper majorant with ratio less than \(1/2\).
At the first fitted cut use the long concentric cut of
half-length \(S_b\), as in the previous across-cut comparison.
Its join has depth \(>S_b/20\). All later model joins have
their original depth bounds, and their tail at this new
\(S_b\) remains smaller than \(10^{-195}\) before the
force multiplier. These checks use
\(\exp(-x)\le66!/x^{66}\) for the short tail and the
existing factorial estimate for the long one.

The (WT1) binary transfer keeps \(K=20\), \(\xi_b=10^{-6}\)
and \(\alpha_b=.129\). Its seam at \(S_b\) still passes.
For the physical transfer split the center bounds by branch.
On the far branch \(M=15\) retains coefficient \(1+67\cdot16\).
All near and launch binary centers lie in \(B_{.51}\).
The same small-price form of (MF8) there has multiplier
\(1+67(1+.51)<103\).
The three maximal physical scales are
\(4\ell_f/4096,\ 4\ell_c/1024,\ 4eR/10^4\).
Use the appropriate coefficient with each scale.

## Compose the launch, pinning and final chart

Take \(\ell_c=4\cdot10^{-26}\) and
\(\ell_f=3.1\cdot10^{-26}\) for the physical patches.
The central depth is \(4\cdot10^{-6}\ell_c\). Use loose far
depth \(5\cdot10^{-10}\) in the preliminary phase exclusion.
The larger loose depth is only used to ensure the spectator
is absent in the far binary observation. The tight inverted-pair
test, its binary observation disk, and both orientation tests
retain their former bounds. In particular the far force joins
use \(d_f=1.2\cdot10^{-30}\) for the pair interface.
The near and far normal tests and the bounded observation
buffers use the same center switch and densities.

The centered ternary onset is \(S_c=10^{98}\). Use arm radius
\(10^{128}\), observation radius \(10^{129}\), and binary
chart support \(7.1\cdot10^{119}\). At the annular launch take
\[
         R=5\cdot10^{129},\qquad
         \alpha_{\rm launch}=2\cdot10^{-15},\qquad
         \xi_{\rm launch}=2\cdot10^{-34}.
\]
The coarea fit (TC5) holds at both required onsets, including
the stronger \(16eR\) launch fit. The smaller model tolerance
condition \(\xi_{\rm launch}<\alpha_{\rm launch}^2/16384\)
and the descending-crossing depth condition
\(\alpha_{\rm launch}<10^{-12}/400\) both hold.
The absolute launch force error remains below \(10^{-16}\)
using the shorter calibrated cut. The mixed-join depth remains
above \(R/(2\cdot10^5)\).
Thus the original small-slope annular graphs, exact crossings
and short taper compose with the shorter launch radius.
The observation disk with its fixed probe buffer fits in \(B_{R/4}\).

With defect radius \(Q=21R/80\), the factor
\(\sqrt{8\cdot10^6Q^3}\) in (QJ6) is below
\(1.4\cdot10^{197}\). The existing three-ridge midpoint bound
(QW2), exact pressure-adjusted repair, and through-crossing
taper then give the same cut target \(51\cdot10^{-54}\).
The linear pinning coefficient divided by this target is
below \(1/2\), with directed replay reporting about \(0.00358\).
The relative annular error is below \(10^{-75}\) times the
squared target, and the shell height is below \(10^{-97}\).
Both final relative comparison coefficients exceed \(0.0019\).
Together with exterior confinement this excludes every
nonsimplex maximizer throughout the added interval. The
dimension reduction and balanced voting consequence retain
their established scope under the new rate bound.

[Quadratic-pressure comparison](THREE_CELL_NEAR_ONE_QUADRATIC_PRESSURE_230.md)
· [Dyadic pivot and exterior seeds](THREE_CELL_NEAR_ONE_DYADIC_PIVOT.md)
· [Across-cut binary force paths](THREE_CELL_NEAR_ONE_ACROSS_BINARY_CUT.md)
· [Directed checker](check_three_cell_near_one_short_launch_191.py)
