# Local coercivity modulo tripod translation

Fix an orientation of the Euclidean unit-kernel regular tripod \(Y\), write \(U\) for an ordinary finite-area modification of \(Y\), and let \(\mathcal J(U)\) be the relative cut. For \(M\ge1\) there is a translated tripod \(Y_p\), in the same orientation, such that
\[
                  |\{U\ne Y_p\}\cap B_M|
                      \le 1460 M^2\sqrt{\mathcal J_M(U)}
                      \le 1460 M^2\sqrt{\mathcal J(U)} .
\]
Here \(\mathcal J_M(U)\) is a sum of the sorting, centering, and width slacks (QJ9)–(QJ12) integrated on tangential fiber pairs in \([-M-1/4,M+1/4]^2\) with tangential separation at most \(1/2\), as defined below. The normal integrations in those slacks use the full fibers. The bound is independent of the radius of the exterior agreement.

## An absolute sorting estimate

Let \(f\) be a binary function differing in finite \(L^1\) area from the left halfline \(H_0=1_{\{x<0\}}\), and suppose \(\int(f-H_0)=0\). Set \(\sigma=1/\sqrt2\) and let \(E(f)\) be the one-dimensional relative ordered disagreement against \(H_0\) with displacement density \(\phi_\sigma\). Then
\[
 E(f)=4\int_{x<y}\phi_\sigma(y-x)(1-f(x)) f(y)\,dx\,dy,\qquad
             \min(\|f-H_0\|_1^2,1)\le45 E(f).
\]
For \(h>0\), the signed integral of \(f(x)-f(x+h)\) is \(h\) by comparison with the halfline. Subtract this from its disagreement and include both signs of \(h\) to obtain the first formula.

Partition the line into cells of length \(1/2\) with masses \(w_j\) normalized by cell length. Since the normal kernel is at least \(\phi_\sigma(1)>1/5\) on adjacent cells, \(E(f)\ge(1/5)\sum_j(1-w_j)w_{j+1}\). If \(E(f)<1/20\), the occupancies cannot cross upward from below \(1/2\). The tails have \(w_j\to1\) and \(w_j\to0\) on the left and right respectively. Take \(j_0\) as the first cell with \(w_j<1/2\). Outside the two cells \(j_0-1,j_0\), the total defect from the appropriate pure labels is at most \(\sum_j(1-w_j)w_{j+1}\le5E(f)\). On the two crossing cells choose a halfline \(H_a\) with their combined mass. Its wrong-side sets inside those cells have equal measure \(b/2\), where \(b\) is the local mismatch. Their ordered product gives \(E(f)\ge b^2/5\), since their separation is at most one. Thus \(\|f-H_a\|_1\le5E(f)+\sqrt{5E(f)}\). Since the total signed difference from \(H_0\) is zero, \(|a|\le\|f-H_a\|_1\). This yields \(\|f-H_0\|_1^2\le45 E(f)\) when \(E(f)<1/20\). For larger energy the truncated inequality follows from \(1\le20E(f)\). For a right halfline reflect or complement.

Truncation is needed for a support-independent statement. The left profile \(1_{(-\infty,-d)\cup(0,d)}\) has \(\|f-H_0\|_1=2d\), while its sole inversion rectangle \((-d,0)\times(0,d)\) gives \(E(f)\le4\sigma\phi(0)\).

In (J12), translate each outer-label fiber to align its mass-matching line at the origin. Write \(h_0\) for the displacement aligning the two original thresholds, \(\alpha=|h_0|\), and \(z=h-h_0\). The pointwise slack is nonnegative. For \(\alpha\le2\), the density ratio is
\[
 \frac{\phi(z+h_0)}{\phi_\sigma(z)}
             =\sigma\exp\!\left(-h_0^2+\tfrac12(z-h_0)^2\right)
             \ge \sigma e^{-4}.
\]
The cross \(\phi_\sigma\) disagreement of the normalized fibers minus the halfline reference cost is at least the average \(\tfrac12(E(f_s)+E(f_t))\). In fact the cross cost minus the average of the two self costs equals \(\langle f_s-f_t,\phi_\sigma*(f_s-f_t)\rangle\ge0\), by the Gaussian multiplier on \(L^2\). The identity is a finite relative identity by subtracting the common halfline terms. The halfline reference for the cross pair after aligning is the same \(F_\sigma(0)\). For a tangential edge \(0\le s-t\le1/2\), it follows that its sorting slack \(S_i\) for outer label \(i\) satisfies
\[
 S_i\ge\frac{\phi(1/2)\sigma e^{-4}}{90}
      \left(\min(\delta_i(s)^2,1)+\min(\delta_i(t)^2,1)\right).
\]
The coefficient is greater than \(1/20000\). For \(\alpha>2\), the jump argument in (QJ12) gives \(\alpha\le300(C+W)\), so the sum of the two truncated squares is at most \(2<\alpha\le300(C+W)\). Thus for every edge and both outer labels,
\[
 \min(\delta_i(s)^2,1)+\min(\delta_i(t)^2,1)
                      \le 20000 S_i+300(C+W).
\]

## One local seed accounts for the two translations

Use length-\(\ell=1/4\) cells \(I_1,\ldots,I_N\) starting at \(-M\) and covering \([-M,M]\), with \(N=\lceil 8M\rceil\le9M\). Include \(I_0=[-M-\ell,-M]\). Define the edge set as adjacent-cell rectangles \(I_j\times I_{j-1}\), \(1\le j\le N\), together with the half-squares of each \(I_j^2\) given by \(s>t\), \(1\le j\le N\). Define \(J_S\) and \(J_{CW}\) as the integrals of \(S_A+S_B\) and \(C+W\) over that set. Thus \(\mathcal J_M(U)=J_S+J_{CW}\le \mathcal J(U)\) by the slack decomposition in (QJ10). In each same-cell half-square the combined \(s\) and \(t\) integrals of a one-fiber function have total weight \(\ell\). Therefore
\[
 \int_{-M}^M\sum_{i=A,B}\min(\delta_i(s)^2,1)\,ds
                         \le 4(20000J_S+600J_{CW}).
\]
Replacing by the two sorted threshold half-lines and their complementary interval changes the label set inside \(B_M\) by area at most
\[
       1132 M^{3/2}\sqrt{J_S}+196 M^{3/2}\sqrt{J_{CW}}.
\]
Indeed each normal fiber is clipped at length at most \(2M\), so use \(\min(\delta_i,2M)\le2M\min(\delta_i,1)\) and Cauchy–Schwarz on the interval and the two labels.

Choose a fixed \(t_0\in I_0\) for which \(\int_{I_1}(C+W)(s,t_0)\,ds\) is at most its average over \(I_0\). Put \(c_0=c_{t_0}\) and \(d_0=D_{t_0}\), with the width coordinate \(D_s\) from (QJ8). Starting from \(t_0\), average independent points in successive cells. If a nonnegative fiber function vanishes at the seed and increases at most by an edge cost with square bounded by \(K(C+W)\), then its squared norm on \([-M,M]\) is at most
\[
                        180 M^2 K J_{CW}.
\]
The fixed first endpoint uses the Fubini bound in choosing the seed. At cell \(j\), a chain of \(j\) increments costs at most \(j\) times the sum of their squares by Cauchy–Schwarz. Averaging the edges and summing cells gives \(N(N+1)/(2\ell)\le180 M^2\). The same statement holds if the metric distance from the seed is bounded by the sum of edge distances.

For centering use the metric \(\min(|c_s-c_t|,2M)\) and (QJ11). Its square is at most \(2M\Psi(c_s-c_t)\le180M(C+W)\). The center mismatch within \(B_M\) on each fiber has length at most twice the distance \(\min(|c_s-c_0|,2M)\). Cauchy–Schwarz and the chain bound give total center area at most \(510 M^2\sqrt{J_{CW}}\).

For the width use \(f(s)=|D_s-\min(d_0,-s)|\), which vanishes at \(t_0\). The contraction proof in (QJ8) works with \(d_0\) because \(\min(\min(d_0,-t),-s)=\min(d_0,-s)\) for \(t\le s\). Hence its positive increment is bounded by \(d=|D_s-\min(D_t,-s)|\). Put \(P=\max(1,M/\sqrt3)\le M\) and \(f_P=\min(f,P)\). Its positive increment is at most \(\min(d,P)\), whose square is at most \(P W/(3k)\) by (QJ9). Since \(k>1/32\), the chain gives \(\int_{-M}^M f_P^2\le1920 M^3 J_{CW}\). On each central fiber, changing the width to its reference value alters the centered third interval by length at most \(2\min(\sqrt3 f,M)\le2\sqrt3 f_P\) within \(B_M\). The total width area is at most \(215M^2\sqrt{J_{CW}}\).

The resulting thresholds are \(c_0\pm\sqrt3(-s-d_0)_+\), so the final model is the tripod with apex \((-d_0,c_0)\) in \((s,x)\) coordinates. Add the three areas and apply Cauchy–Schwarz to \(J_S,J_{CW}\). Since \(M^{3/2}\le M^2\) and \(1132^2+(196+510+215)^2<1460^2\), this proves the estimate.

## Use of a central pose fit

If every actual phase inside \(B_b\) has area larger than
the mismatch bound and \(b\le M\), all three fitted sectors
meet \(B_b\). For any apex \(p\), at least one of the three
sectors is at distance at least \(\sqrt3|p|/2\) from the
center of that disk. Indeed one sector lies at angles at least
\(\pi/3\) from the direction \(-p\), and the minimum distance
follows by projecting onto its bounding directions.
Thus \(|p|\le2b/\sqrt3\). For \(M=5\) and \(b=\sqrt3/2\),
it suffices that each phase there has area \(>1/2000\) and
\[
                      \mathcal J_5(U)<1/(73\,000\,000)^2.
\]
Then the model fit has mismatch \(<1/2000\) and \(|p|\le1\),
the geometric inputs of the fitted Gaussian triple-tie test.
This deals with the microscopic topology once the local cut
slack and phase occupancy are supplied.
[The fitted triple-tie theorem](THREE_CELL_NEAR_ONE_VOLUME_NEUTRAL_JUNCTION.md#a-unique-nondegenerate-tie-from-a-volume-neutral-fit)

For a larger occupancy disk \(B_b\), one can instead fit on
\(B_M\) with \(M\ge5+2b/\sqrt3\). Recenter the noise coordinates
at the fitted apex \(p\); the radius-five model window then
lies in \(B_M\). In the Gaussian rescaling its physical center
is \(x_0+ep\). The fitted-junction hypothesis uses the noise
bound at this new center. This retains the free apex in the
local comparison.

If \(U\) is the pinned interior in the distributed correction
theorem, (DR1) and the relative comparison bound above it give
\(\mathcal J_M(U)\le(100/81)T^2/\kappa_R\).
For \(1\le M\le R\) this supplies
\[
   \inf_p |\{u\ne Y_p\}\cap B_M|
       \le \frac{14600}{9}M^2\sqrt{8\cdot10^6}\,R^{3/2}T.
\]
This uses the pose freedom on the central window. The
outside pair comparisons in the cut bound still require the
original exterior reference fit and the two repair collars.
[Distributed correction](THREE_CELL_NEAR_ONE_DISTRIBUTED_REPAIR.md)
[Neighboring-fiber slacks](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md#polynomial-coercivity-by-neighboring-fibers)
[Directed scalar checks](check_three_cell_distributed_repair.py)
