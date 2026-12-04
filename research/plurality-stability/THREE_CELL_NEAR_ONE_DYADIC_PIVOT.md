# Nested tilt fits and exterior inverted pairs

Let \(A\) be an actual balanced planar Gaussian noise-stability
maximizer, \(e=\sqrt{2(1-r)}\le10^{-211}\). Assume a balanced
rounding \(B\) has
\[
 \Delta=d(A,B)\le5\cdot10^{13}e,\qquad
 E_B=P_\gamma(B)-P_\gamma(T)\le1.25\cdot10^{50}e .
 \tag{DPV1}
\]
Use the centroid frame of \(B\) for the centered simplex \(T\).
The conclusions below are bounds for this comparison and its
geometric inputs. A composed interval also needs the quantitative
clock and final chart conditions on its proposed rate range.

## One orientation and the physical pivot

With the notation of (TI4), the linear reference score regret
\(L=c-\sum_i c_i\cdot b_i\) of \(B\) satisfies \(L\le8400E_B\).
The pointwise regret is nonnegative because \(T\) maximizes
the reference scores. At a mismatch outside the three strips
\(|d_{ij}\cdot x|\le t\), the regret is at least \(t\).
Each strip has Gaussian mass at most \(\sqrt{2/\pi}\,t\).
Consequently \(d(B,T)\le L/t+(12/5)t\).
Optimizing \(t>0\), including the limit if \(L=0\), gives
\[
                 d(A,T)\le3.3\cdot10^{27}\sqrt e .
 \tag{DPV2}
\]

Suppose the actual triple \(p\) obeys \(|p|\le10^{-27}\), as
can be supplied by a coarse phase-depth test. Set \(R_0=1/10\)
and \(R_{\min}=10^{17}\sqrt e\). On each disk \(B_R(p)\) with
\(R_{\min}\le R\le R_0\) use the local tilt fit (TI1) for
the *same* rounded partition \(B\). The orientation is then
fixed across all the disks. The Gaussian density on
\(B_{3R}(p)\) is above \(\phi_0=.13\). The local flux identity
\(\int_{\partial B_{3R}}F\cdot n=P(B_{3R})-\mathcal T(B_{3R})\)
implies
\[
 P(B_{3R})/R\le\mathcal T(B_{3R})/R+6\pi/\sqrt3 .
\]
The usual exhaustion through almost-everywhere radii gives the
bound even if the boundary carries interface measure. Since
\(\mathcal T(B_{3R})/R\le8401 E_B/(\phi_0 R)\le1\),
the coefficient in (TI1) is below 64. There is a translated
tripod \(Y_{a_R}\) such that
\[
 |\{A\ne Y_{a_R}\}\cap B_R(p)|
 \le D_R:=64R^{3/2}\sqrt{8401E_B/\phi_0}+\Delta/\phi_0 .
 \tag{DPV3}
\]
Throughout the stated range \(D_R/R^2<4\cdot10^{-20}\), by
evaluation at \(R_{\min}\) and \(e=10^{-211}\).

Each model label meets \(B_{R/16}(p)\) in positive measure.
For \(R\le10^{-23}\) apply the phase-density estimate (DP2)
at the actual triple, using \(s=R/16\) within its physical
radius and noise guards. The measure per phase in that disk
is at least \(R^2/(256\cdot16384)>D_R\).
For \(R\ge10^{-23}\), it contains \(B_{R/32}(0)\) by the
coarse pivot bound. Each reference phase has ordinary area
\(\pi(R/32)^2/3\) in the latter disk. The ordinary mismatch
of \(A\) and \(T\) there is at most \(d(A,T)/\phi_0\).
At the smallest radius in this case, (DPV2) ensures the
remaining area of each label exceeds \(D_R\).
Since the range of the three tripod scores at \(p\) is at
least \(|a_R-p|/\sqrt2\), the presence of the least-scoring
label within \(R/16\) gives \(|a_R-p|< R/8\).

For two tripods of the same orientation with vertices \(a,b\)
in \(B_{R/8}(p)\), one pair normal satisfies
\(|d_{ij}\cdot(a-b)|\ge|a-b|/\sqrt2\).
Use the slab in the tangential coordinate from \(R/4\) to
\(3R/8\) on this pair's outgoing ray, with normal coordinate
between the two offsets. There is no spectator on this slab.
In fact the two incident inward spectator normals give
coordinate at least \(\sqrt3 R/8-R/16-R/8>0\),
including the largest vertex displacement and normal coordinate.
The slab lies in \(B_{R/2}(p)\). The two tripods assign
different labels on it, so their mismatch area is at least
\(R|a-b|/12\). This estimate applies to consecutive dyadic
fitting disks with \(R_j=R_0/2^j\) and, at the largest disk,
to \(Y_{a_{R_0}}\) and the reference simplex.

Stop at the last \(R_j\ge R_{\min}\). By the strip comparison
and (DPV3),
\[
 \begin{split}
 |p|\le{}& R_{\min}/4
       +12\,d(A,T)/(\phi_0 R_0)
       +36\,\Delta/(\phi_0 R_{\min})\\
 &+12\cdot64\left[1+\frac{1+2^{-3/2}}{1-2^{-1/2}}\right]
                         \sqrt{8401E_B R_0/\phi_0}.
 \end{split}
\]
The geometric sums bound the square-root and reciprocal radius
contributions. The right side is below \(10^{31}\sqrt e\)
under (DPV1)–(DPV2). This improves the physical pivot input
without changing the common Gaussian midpoint.

## Exterior seeds directly from inverted pairs

Use the original off-ray tubes and exterior seed balls of the
weighted exterior proof. Its local phase density estimates use
coarse alignment to construct the correcting directions and a
price bound \(\|\beta\|_2<10^{-20}e\). Assume those two conditions,
which follow in the quadratic-pressure comparison once its
clock inputs are available. The density proof on far test
balls uses the retained local density factor in (VN7).
It then applies independently of the global label mismatch
used in the original purity test.

For the compact seeds inside radius 12 use \(s=10^{-16}\)
and density floor \(\phi_s=10^{-33}\).
For the remote seeds with \(12\le|x|\le18.31\), use
\(s=5\cdot10^{-4}\), \(\phi_s=2\cdot10^{-74}\).
At the points tested in either case the reference normal depth
exceeds \(2s\). This includes the smallest depth of the seed
balls of radius \(1.01\), because \(69/(4\sqrt{290})-1.01>2s\).
If a wrong label \(k\) wins at \(x\) instead of the reference
label \(i\), phase density implies actual label \(k\) mass at
least \(\phi_s s^2/16384\) on \(B_s(x)\).
Subtracting \(\Delta\) leaves at least \(\phi_s s^2/32768\)
of rounded label \(k\) there. Throughout that ball the
reference \(ik\) score gap is at least \(s\).
Compare with the central \(i\) prism along the outgoing
\(ik\) ray, of tangential coordinates \([1/4,1/2]\)
and normal coordinates in \([0,s/2]\). The reference
mass is at least \(.13s/8\), of which at least \(.13s/16\)
remains rounded label \(i\) by (DPV2).
The two pieces give reversed pairs. By (TI2) this would require
\(\mathcal T_\gamma(B)\ge .13\phi_s s^3/(16\cdot32768)\).
That lower bound exceeds \(8401E_B\) in both cases
throughout \(e\le10^{-211}\).
Thus the seed labels are pure, and the original Gaussian
ball retention argument gives the unbounded confinement.
The inversion test uses the rounded tilt in place of
charging the full seed mismatch to a global distance threshold.

[Inversion and coarea fit](THREE_CELL_TILT_INVERSION_COMPARISON.md)
· [Phase-density and exterior seed geometry](THREE_CELL_WEIGHTED_EXTERIOR_SEED.md)
· [Quadratic translation pressure](THREE_CELL_NEAR_ONE_QUADRATIC_PRESSURE_230.md)
