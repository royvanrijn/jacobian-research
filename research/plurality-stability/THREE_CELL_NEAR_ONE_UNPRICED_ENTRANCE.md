# Unpriced coarse entrance and weighted score rounding

The estimates below give unrestricted balanced three-cell Gaussian
simplex optimality and uniqueness in every dimension at least two for
\[
                        1-\tfrac12\,10^{-976}\le \rho<1.
\]
Write \(e=\sqrt{2(1-\rho)}\). The new comparison covers
\(10^{-530}<e\le10^{-488}\); the factored binary support result
already covers the smaller noise lengths. The first coarse
localization below applies to actual maximizers without an
assumption of simplex proximity.

## Phase density before coarse localization

Fix an actual balanced planar maximizer \(A\). Let \(x_0\in B_M\)
be a point where its label \(i\) wins for the actual stationary
prices. Keep the unweighted planar measure convention for area and
use noise coordinates centered at \(x_0\). We claim
\[
 |A_i\cap B_s(x_0)|\ge s^2/16384,\qquad
 4e\le s,\quad s(M+2)\le10^{-23},\quad e(M+2)\le10^{-33},
\]
where the displayed ball and area are in physical coordinates.
The result applies to each label at a multiple score tie.

For the centered prices, differentiate the fixed volume directions
of (UR1) at \(A\), in the centered label basis. Their mass derivative
has inverse norm at most four, with no coarse alignment assumption.
The (UR2) bound on the derivative of the Gaussian pair density at
the identity gives an upper bound \(3\cdot10^{16}e\) for the cut
derivative in each unit parameter direction. Here
\(N_{1-2e^2}(A)\le3e\) by the same rotation chain and maximality,
and the derivative multiplier is at most \(10^6\cdot10^{10}\)
against this widened pair density. Stationarity gives
\(D S_\rho=2\beta\cdot D\boldsymbol\gamma\). Taking the
supremum over parameter directions and using the volume inverse
thus gives \(\|\beta\|_2\le6\cdot10^{16}e\).
A score winner therefore has raw score greater than \(1/4\),
by centering the prices and summing the adjusted scores.
The same conditional Gaussian estimate in (JD1) gives
\(V(4)\ge1/8\) in noise coordinates.

In the notation of (JD1), write \(E=A_i^{(e)}\cap B_r\),
\(V(r)=|E|\), and
\(L(r)=\int_{E\times(A_i^{(e)}\setminus B_r)}K\),
where \(K(x,y)=G(y-x)W((x+y)/2)\) is the normalized
Gaussian pair kernel. For \(j\ne i\), recolor \(E\) into
label \(j\). The unpriced ordered cut change in these coordinates is
\(2[L(r)-\int_{E\times A_j^{(e)}}K]\).
Repair its masses by (UR1). The changed Gaussian mass is at
most \(2e^2\phi_a^{(2)}(x_0)V(r)\), since the ratio of
the marginal density to the centered midpoint density is at
most two on the physical change ball. The repair costs at most
\(10^{19}e\) times that mass. After dividing by
\(e^2\phi_a^{(2)}(x_0)\), maximality gives
\[
        \int_{E\times A_j^{(e)}}K\le L(r)+10^{19}e V(r).
\]
The two recolorings therefore give
\(P_K(E)\le3L(r)+2\cdot10^{19}e V(r)\), in the notation
\(P_K(E)=\int_{E\times E^c}K\).

The disk lower bound (DP1) depends only on the kernel weight
on the small physical ball. It still gives
\(P_K(E)>.83\min(V(r),\sqrt{V(r)})\).
The positive term \(2\cdot10^{19}e V(r)\) is at most
\(\min(V(r),\sqrt{V(r)})/3600\).
For \(V(r)\le1\) use \(e\le10^{-33}\);
for \(V(r)>1\) use \(e\sqrt{V(r)}\le
\sqrt\pi\,er\le10^{-23}\).
The averaging estimate for \(L(r)\) in (JD1) and the
stronger propagation (DP2) therefore apply with exactly
their old constants. This proves the claimed density
with the smaller physical radius guard. Neither the unpriced
repair directions nor this comparison uses a reference
partition's closeness to \(A\).

## First packing and ordinary balanced rounding

Write \(10^{-(n+1)}<e\le10^{-n}\), \(368\le n\le530\).
Put \(M=10(n+1)\), \(L=4(n+1)\), \(\alpha=1/100\),
\(\xi=10^{-9}\), \(S_0=10^{95}\) and \(\ell_0=10^{-71}\).
In this subsection use the **unpriced** Gaussian transfer
(UR3) with the sharp ternary smoothing of (DP3), at physical
observation scale \(16t\) for \(eS_0\le t\le\ell_0\).
The fixed \(\ell_0\) gives a transfer tolerance below
\(\lambda=(\xi/256)^2/(2\cdot10^{20})\).
The original sharp smoothing proof uses the bound
\(\delta\le t_{\rm trace}/100\), its explicit smaller-seam
Gaussian tail test, and the same bounded model radius \(2053\);
the checker verifies these and the physical scale guards
over the new decades. Thus the same three model types
are available, with area error \(\xi t^2\).
The unconditional phase density just proved gives the
same proximity of actual winner points to model cells,
using \(\xi<\alpha^2/16384\) and its smaller radius guard.
In particular the test radius \(\alpha t\) is at least
\(4e\), and \((M+4)\alpha\ell_0<10^{-23}\).

Use the same Gaussian-smoothed masses \(u_i=T_{\sqrt\rho}1_{A_i}\)
and clipped clocks as in (PSR2). Follow its packing proof:
if all three masses exceed \(e^4\), there is an actual winner
of each label within \(eL\) of the scaled observation.
As in (PSR2), two such centers cannot have separation
in \([eS_0,\ell_0]\): both would be within \(4\alpha t\)
of the same model apex at their separation scale \(t\).
A maximal \(\ell_0\)-separated set covers the blended
centers by \(a=eS_0\) disks.

For the weighted count, take any labeled centered regular
simplex \(T\). The mismatch to it is at most one with no
other input. At most one selected center lies in
\(B_{\ell_0/4}\). At any other selected center some
reference sector stays at distance at least \(\ell_0/8\).
The nearby winner of its label gives a disk of radius
\(\ell_0/32\) disjoint from that reference sector and
contained in the \(\ell_0/16\) disk about the selected
center, since \(eL<\ell_0/100\).
These disks are pairwise disjoint and their test radii
are allowed by the unconditional phase density.
On each the Gaussian density is at least half the density
at the respective selected center, by the physical scale
guard. Thus the weighted count has exactly the (ST0)
proof with density \(1/16384\) and \(d\le1\).
In the original observation coordinates the triple-score
region inside \(B_M\) has mass at most
\[
                 4a^2(1+10^9/\ell_0^2)<8\cdot10^{341}e^2 .
\]
The remaining mass beyond \(B_M\) is at most \(e^3\)
as in (PSR2).

For the common clock realization \(B_0\), let
\(\Delta=d(A,B_0)\), and let \(P_*=\mathcal P_\gamma(T)\).
The proof of (PSR2)–(PSR3), using (CSP1) and the pointwise
clock perimeter comparison, gives
\[
 \mathbb E\Delta\le5e,\qquad
 \mathbb E[\mathcal P_\gamma(B_0)-P_*]\le10^{344}e.
\]
Indeed the triple contribution is at most \(40/e\) times
its mass. The other costs are bounded by \(10e+8e^4P_*\).
This estimate does not need the translation repair.

Condition on \(\Delta\le1/12\), an event of probability at
least \(1-60e\), and use the square mass repair (EL4).
The conditional mean of \(\Delta\) is at most \(10e\),
and that of the unbalanced perimeter excess is at most
\(3\cdot10^{344}e\), since the discarded excess is at
least \(-P_*>-1\).
For every good outcome the repair gives an ordinary
balanced \(B\) with \(d(A,B)\le2\Delta\) and perimeter
cost at most \(34\sqrt\Delta\). The quadratic perimeter
bound (PSR3) and Jensen therefore give
\[
 d(A,\operatorname{Orb}T)
       \le20e+\sqrt{10^7(3\cdot10^{344}e+108\sqrt e)}
       <10^{-8}.
\]
This averages the deterministic distance upper bound
on each good event; no measurable choice of the repairing
squares is needed. It establishes coarse localization
for \(10^{-530}<e\le10^{-368}\). Below this interval the
factored binary support theorem already supplies it.

## Second packing with a larger physical patch

Now \(d=d(A,\operatorname{Orb}T)\le10^{-8}\) is available
before applying any coarse-aligned input.
For \(488\le n\le530\) use the (DP3) argument again
with \(\xi=6\cdot10^{-9}<\alpha^2/16384\),
\(S_0=10^{92}\), and \(\ell_0=10^{-63}\).
Use (MF8) only at this stage, with its original
coarse-aligned price coefficient \(4.56\cdot10^{10}\).
The larger fixed physical \(\ell_0\) still satisfies the
transfer inequality. The new \(\lambda\), seam width and
kernel guards are checked by the same sharp smoothing
calculation as in the first packing. The phase density
proximity test is unchanged. Keeping the factor \(d\) in
the weighted count now bounds the blend mass by
\[
                  4\cdot10^{184}e^2(1+10^{135}d)+e^3.
\]
Use the (PSR5) nonnegative clock perimeter variable.
Its expectation is at most
\(10^{187}e(1+10^{135}d)\), since its extra
\(200\mathbb E\Delta\) costs at most \(1000e\).

Use the weighted common realization and translation
repair of (PSR4) at this stage. The squared clock bound
\((n+1)/16\le ((23/10)n/200)^2\) and the polynomial
ratio test are valid starting at \(n=488\).
Hence all weighted clock expectations and simultaneous
Markov thresholds in (PSR4) hold with the new perimeter
budget. The exact balancing translation costs
\(2400\cdot10^{n/100}e\), which is at most \(10^{187}e\)
on this range. Thus the repaired \(B\) satisfies
\[
 \mathcal P_\gamma(B)-P_*\le10^{188}e(1+10^{135}d),
          \qquad d(A,B)\le10^5e^{99/100}.
\]
By (PSR3),
\(d\le10^{98}\sqrt e\,\sqrt{1+10^{135}d}\).
Separate the square root and use Young's inequality on
\(10^{98+135/2}\sqrt{ed}\). This yields
\[
               d\le 2\cdot10^{98}\sqrt e+10^{331}e .
\]
At \(e\le10^{-488}\) it gives
\(d<2.01\cdot10^{-146}\) and \(\sqrt d<1.42\cdot10^{-73}\).

## Close the shorter launch and bounded chart

Use the factored binary support and anchored seed with
the old rough graph radius \(10^{55}\), slope \(10^{-3}\),
and short half-length \(10^4\). The support is still
less than \(3\cdot10^{322}\).
At the larger noise length, (AF5) yields forcing
less than \(10^{-484}\), and the calibrated area
mismatch stays below \(1.6\cdot10^{-18}\).
Keep \(S_{\rm ch}=10^{324}\), outgoing-arm scale
\(10^{329}\), and observation radius \(10^{330}\).

For the annular launch take \(R=(401/100)10^{330}\).
Keep its previous slope \(10^{-12}\) and proximity
\(\alpha=10^{-20}\), but take ternary tolerance
\(\xi=10^{-46}<\alpha^2/16384\).
The stronger density (DP2) therefore supplies the
same two-sided proximity \(\alpha R\) as in (CB3).
Its proof uses \(\xi\) in the phase-density test
and the two mesoscopic guards. These guards hold at
\(R\ge10^{320}\) and \(2eR\le10^{-147}\), as checked directly
with \(\lambda=(\xi/256)^2/(2\cdot10^{20})\).
The inherited short calibrated force comparisons use
the same depth margins and the factored support bound.
All observation disks lie inside \(B_{R/4}\).
The old joint launch geometry and the through-crossing
shell therefore apply.

Use \(\ell_c=(11/10)10^{-62}\) and
\(\ell_f=5\cdot10^{-41}\) in the bounded chart.
Retain the near-far switch at \(1/2\), the Gaussian
density floors \(.13\) and \(10^{-44}\), and the
same exterior and chart buffers.
For the near ternary fits use \(\xi_c=3.2\cdot10^{-14}\)
and \(\alpha_c=2.3\cdot10^{-5}\), with
\(S_0=10^{203}\).
All centers in the near ternary test and its auxiliary
windows lie in \(B_{.51}\). In the small-price version
of (MF8) use this physical bound \(M=.51\), so its
tolerance coefficient is \(1+67(1+.51)\).
The proof of that small-price version still applies:
the normalized quadratic repair coefficient is at most
\(.15\pi^2/(M+2)^2\), and with the negligible linear
price term the total is below one.
The scale guard and the depth and orientation-area
tests pass at the new \(d\).
Use \(\xi_c<\alpha_c^2/16384\) for the near depth tests.

For the binary mesoscopic fits use \(\xi_b=4\cdot10^{-11}\)
and \(\alpha_b=.01\), with \(S_b=10^{52}\).
The same (FB1) noise and tail bounds allow this
tolerance; (DP2) gives \(\xi_b<\alpha_b^2/16384\).
The full far physical size bound is verified with
the original larger physical center bound \(M=100\).
At the mixed comparison of a canonical near ternary
cut at scale \(s\) and the binary cut at \(t=s/1024\),
the two model errors are \(\alpha_c s\) and
\(\alpha_b t\). Use their actual two-model depth
bound from the deep join lemma:
\[
             t/10-2\alpha_c s-\alpha_b t>s/25000 .
\]
This replaces the \(s/20000\) guard on this join.
The \(r/25000\) Gaussian tail series in the long-cut
ledger remains below its original tolerance.
Co-centered deep joins keep their original bound, and
all other binary joins and chart continuation conditions
are unchanged. The physical buffer checks include the
enlarged patch lengths.

The translation-price and pivot bounds apply with
the new \(d\), using the fixed clipped tail bound
throughout \(10^{-530}<e\le10^{-488}\). Keep the
\(10^8\) shell step, \(10^7\) shell half-width, taper
\(10^6\), and displacement cutoff \(1000\).
The through-crossing fit, quadratic tangential
pinning and priced quadratic repair give the inherited
microscopic tolerance: at \(Q=21R/80\) the (QJ6)
mass factor is below \(0.97\cdot10^{499}\sqrt J\),
the repair absorbs less than \(J/4\), and the
linear coefficient for \(\sqrt J\) is below \(1/500\)
of \(51\cdot10^{-54}\).
The squared annular budget divided by the squared
target is below \(10^{-220}\).
The final relative chart and exterior comparison
therefore gives the same core coefficient above
\(0.00201255\) and exterior coefficient above
\(0.00191650\). Its strict equality case, dimension
reduction, and the balanced low-influence voting
transfer apply over the stated range.

The new packing guards hold throughout the integer
decades selected above. The downstream noise guards
are checked at the largest noise length, with the
fixed clipped price tail bound on the added range.
The physical sizes in the final chart are held fixed,
including the products of noise length with their
noise-coordinate representations.

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_near_one_unpriced_entrance.py
~~~

[Composed checker](check_three_cell_near_one_unpriced_entrance.py)
· [Coarse and weighted packing checker](check_three_cell_near_one_coarse_bypass.py)
· [Uniform unpriced repair and transfer, UR1–UR3](THREE_CELL_NEAR_ONE_UNIFORM_VOLUME_REPAIR.md)
· [Disk density and weighted packing, DP1–DP3](THREE_CELL_NEAR_ONE_DENSITY_PACKING.md)
· [Three-score region, weighted clocks and quadratic perimeter stability, PSR2–PSR5](THREE_CELL_NEAR_ONE_PACKED_SCORE_ROUNDING.md)
· [Deep joins and initial phase density, JD1–JD5](THREE_CELL_NEAR_ONE_BOUNDED_JUNCTION.md)
· [Ternary mesoscopic fit and transfer, MF1 and MF8](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md)
· [Binary mesoscopic fit, FB1–FB2](THREE_CELL_NEAR_ONE_FAST_BINARY_FIT.md)
· [Earlier factored support cutoff](THREE_CELL_NEAR_ONE_FACTORED_BINARY_SUPPORT.md)
· [Translation pressure, anchored seed, and earlier chart](THREE_CELL_NEAR_ONE_TRANSLATED_PRESSURE.md)
