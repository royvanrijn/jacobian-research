# Angular-compatible width basins at correlations \(0.96\) and \(0.97\)

For a balanced planar Gaussian three-cell partition, write \(t=|x|^2/2\),
\(d\nu(t)=e^{-t}dt\), and \(z(t)=p(t)-(1/3,1/3,1/3)\), where \(p\) denotes
the circular label widths. At \(r=24/25\), the simplex is strictly more
stable unless the partition is a simplex, provided
\[
 \nu\{0\le t\le4:\max_i|z_i(t)|>1/200\}\le10^{-10}.          \tag{CB1}
\]
Slices outside \(t\le4\) are unrestricted. Circular fragmentation is
allowed. A sufficient condition for (CB1) is
\(\int |z|^2\,d\nu\le1/(4\cdot10^{14})\).

[Sharp cap comparison](THREE_CELL_CAP_ACTION.md)
· [Sparse core comparison](THREE_CELL_SPARSE_CORE_WIDTH_BASIN.md)
· [Directed checker](check_three_cell_high_rate_compatible_core_basin.py)

## Compatible angular reserve on the core

Write \(d=1-r^2\), \(W=d^{-1}e^{-r^2(t+s)/d}\),
\(a=2r\sqrt{ts}/d\), \(B=\{t\le4:\max_i|z_i(t)|>1/200\}\) and
\(G=[0,4]\setminus B\). Keep the globally valid paired-arc
comparison (AP1) off \(G^2\). For two radii in \(G\),
\(\operatorname{osc}(p-q)\le4/200\) and \(\min_i q_i\ge1/3-1/200\).
For a cap half-angle \(u\) in turns, (CA1) therefore supplies an
agreement loss of at least \(|p-q|^2/12\) on
\[
 [4/(600\beta),\, (1/3-1/200)/(2L)]
\]
with its parameters
\(\beta\in\{.47,.44,.33,.23,.16,.14,.13\}\) and
\(\theta=\min(2/5,(1-\beta)/2)\). The rational interval union
covers \([.015,.054]\). Integrating its cap layers gives an
additional loss of at least
\[
  \frac{|p-q|^2}{12}\big(e^{a c_1}-e^{a c_2}\big),
\]
where \(c_1\) rounds \(\cos(2\pi\cdot.015)\) down and \(c_2\)
rounds \(\cos(2\pi\cdot.054)\) up, with \(0<c_2<c_1\).
Thus the pairwise Taylor coefficients on \(G^2\) are
\[
 \begin{split}
 k_T(a)&=\tfrac12\left(e^{ac}+\sum_j m_j e^{-a b_j}\right)+Q(a),\\
 d_T(a)&=\tfrac12\left(e^{ac}-\sum_j m_j e^{-a b_j}\right)+Q(a),\\
 Q(a)&=\tfrac16(e^{a c_1}-e^{a c_2}).
 \end{split}                                                \tag{CB2}
\]
Here \(c,m_j,b_j\) are the width-Taylor constants from the sparse core
comparison for width \(1/200\). The extra reserve occurs in both
coefficients because it multiplies \(-|z(t)-z(s)|^2\): the paired expression
is \(k_T z(t)\cdot z(s)-d_T(|z(t)|^2+|z(s)|^2)/2\).
Use the mixed pairing and diagonal defined by (SCB1) with these
coefficients. The result bounds the stability of the actual partition.

## Directed comparison and the exceptional set

For the unmasked core \(C=[0,4]\), keep the positive diagonal
coefficients through degree \(160\). Both the AP and the new core
diagonal coefficients are positive in every nonconstant degree:
the latter follows from \(c>\max b_j\) and \(c_1>c_2>0\).
The replay uses the same Gaussian moments, angular diagonal secants,
balance projection, and AP tail as in the sparse core comparison.
It verifies the positivity of all 160 retained pairing differences
\(k_T-k_{\rm AP}\). With Gaussian degree \(248\) and angular frequency
\(124\) in the signed AP matrix, the normalized leading comparison,
including its positive AP and core tails, is below \(999/1000\).

For the sparse row loss, the absolute value of the derivative of
\(d_{\rm AP}\) is at most \(e^a\). Indeed its angular overlap profile
\(3(1-3u)_+-2(1-2u)_+\), \(0\le u\le1/2\), has absolute value at
most one. In \(d_T\) the reflected terms have total weight one,
all \(b_j<1\), and \(c,c_1,c_2<1\), so its derivative has absolute value
at most \(4e^a/3\). The two factors vanish at zero. Consequently
\(|d_T-d_{\rm AP}|\le(5/2)a e^a\), and the (SCB1) diagonal differs
from its full-core lower row by a relative amount below
\(1.710\cdot10^{-6}\) on \(G\). Outside \(C\) the AP row applies
unchanged.

To bound the sparse feature charge (SCB2), let \(d_C\) be the
full-core lower row, \(I=\int d\nu/d_C\), and take the feature mean
in the positive probability measure \(d\nu/(I d_C)\).
The AP overlap is at most \(4/3\) times the radial Mehler overlap.
Hence its feature mean squared is bounded by \(4/3\) times the sum
of the squared radial Laguerre means, including the constant and
with the positive radial tail bounded as in the AP comparison.
The local correction contributes the squared norm of its \(160\)
means. The resulting total squared feature mean is below \(4.229\).
As in (SCB2), integrating the AP diagonal and the constant mean
term over \(B\) costs less than \(0.000278519\).

The two Taylor moment profiles in \(k_T\) and \(k_{\rm AP}\)
have coefficient magnitudes bounded by \(1+1/6\) and \(4/3\)
respectively, so the omitted coefficient differences have
absolute value at most three. The relative core tail on the
masked lower row is below \(0.000021247\).
The spectral coefficient \(999/1000\) divided by \(1-\eta\),
where \(\eta\) is the relative diagonal loss, plus the sparse and
tail charges, is below \(0.999302\).

The net gain is consequently negative for any nonzero balanced
\(z\) satisfying (CB1). When \(z=0\) almost everywhere, the
[equal-width equality argument](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)
gives the regular simplex, up to orthogonal transformations,
relabelling, and null sets. The strict relative margin also
extends the same occupancy result to an open rate neighborhood
of \(24/25\) by the uniform kernel continuity argument from the
sparse-core comparison. This result does not quantify that
neighborhood or force arbitrary maximizing candidates to enter (CB1).

## Replay

Run from the canonical checkout:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_high_rate_compatible_core_basin.py

## Combined cap and two-mode extraction at \(0.97\)

The same occupancy conclusion (CB1) holds at \(r=97/100\) after
strengthening (CB2) by extracting the first two angular modes.
This comparison treats arbitrary actual slices, including fragmented
ones. An aligned-arc comparison alone cannot handle a neighborhood
of constant widths at this rate. [Aligned obstruction](THREE_CELL_LOCAL_ALIGNED_OBSTRUCTION.md).

Let \(\Delta_m\) be the aligned-arc pairing minus the genuine
pairing at harmonic \(m\). On the width cube in (CB1),
[GAC20–GAC21](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#gac8-optimized-monotone-angular-remainder)
give \(\Delta_2\ge-\Delta_1\).
Indeed if \(c_-,c_+\) bound all \(\cos(\pi p_i),\cos(\pi q_i)\)
then \(K\le(c_+/c_-)(1-c_-^2)<1\), checked by directed cosines.
The following direct estimate for its first-mode term is useful:
\[
 \Delta_1\ge\Gamma_{\rm sharp}(p,q)\ge |p-q|^2/25.
\]
To see this, write \(\alpha_i=\sin(\pi p_i)/\pi\),
\(\alpha'_i=\sin(\pi q_i)/\pi\), and let \(a_-\le a_+\)
bound the six arc norms. At balanced widths their value is
\(a_*=\sqrt3/(2\pi)\).
For \(s=3a_*^2/2\) and \(d_A=\max(a_*^2-a_-^2,a_+^2-a_*^2)\),
the two [DG34 Gram matrices](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md#proposition-dg8-sharp-first-moment-penalty-near-balanced-profiles)
lie between \((s-4d_A)I\) and \((s+4d_A)I\) on the label plane.
The diagonal changes have magnitude at most \(d_A\), and
each off-diagonal change has magnitude at most \(3d_A/2\).
Consequently the positive definite matching matrix \(X\) in (DG34), which
solves \(XG(\alpha)X=G(\alpha')\), and its inverse are each at
operator distance less than \(1/3\) from \(I\):
the checker verifies \(\sqrt{(s+4d_A)/(s-4d_A)}<4/3\).
The three coefficients \(\lambda_i\) in (DG34) are positive,
since at \(I\) they are one and their changes are bounded by
\(3\|X-I\|_{\rm op}\) and \(3\|X^{-1}-I\|_{\rm op}\).
Thus \(\Gamma_{\rm sharp}\) is the saturated matching deficit.

Let \(u_i,v_i\) be the unit directions of optimal saturated vectors.
The closure constraints and Cauchy–Schwarz give
\[
 \Gamma_{\rm sharp}
 =\tfrac12\sum_i\alpha_i\alpha'_i|u_i-v_i|^2
 \ge \frac{|\sum_i(\alpha_i-\alpha'_i)u_i|^2}
           {2\sum_i\alpha'_i/\alpha_i}.
\]
Put \(R=a_+/a_-\) and \(D=2R(R-1)\).
The off-diagonal entries of the unit Gram of the \(u_i\) differ
from \(-1/2\) by at most \(R(R-1)\), by the cosine rule
\(u_i\cdot u_j=(\alpha_k^2-\alpha_i^2-\alpha_j^2)/(2\alpha_i\alpha_j)\).
Thus the unit Gram differs in norm by at most \(D\) from the
equilateral unit Gram. Since \(p-q\) has zero sum and by the
mean-value theorem applied to \(\sin(\pi x)/\pi\),
\[
 \left|\sum_i(\alpha_i-\alpha'_i)u_i\right|
 \ge \left(\tfrac12\sqrt{3/2-D}
        -\max(|c_+-1/2|,|c_--1/2|)\sqrt{3/2+D}\right)|p-q|.
\]
The replay verifies the parenthesized quantity is positive
and its square divided by \(6R\) exceeds \(1/25\).

With \(\beta=1/4\), the extracted angular polynomial
\[
 P(z)=ae^{-\beta a}(1+\beta a)z
       +(a^2/4)e^{-\beta a}(2z^2-1)
\]
therefore contributes at least \(ae^{-\beta a}|p-q|^2/25\).
The remainder \(e^{az}-P(z)\) is nondecreasing by (GAC21)
and still pays the cap loss on the interval used in (CB2).
Subtract the extracted polynomial difference
\(P(c_1)-P(c_2)\) when using the cap reserve for the remainder.
Consequently in (CB2) replace \(Q(a)\) by
\[
 Q'(a)=\tfrac16(e^{a c_1}-e^{a c_2})
             +A a e^{-\beta a}+B a^2e^{-\beta a},
 \qquad
 A=2/25-(c_1-c_2)/6,\quad
 B=-(\beta(c_1-c_2)+(c_1^2-c_2^2)/2)/6.
\]
Both the compatible cap and harmonic reserves charge only
their own extraction budget. The odd polar diagonal coefficients
are positive since the harmonic contributions have nonnegative
signs when \(A>0\), \(B<0\). At even \(n\ge2\) the adverse
harmonic contribution is at most
\(A n\beta^{n-1}+|B|n(n-1)\beta^{n-2}\).
Relative to \(c^n\) the two terms decrease for \(n\ge2\),
because their successive ratios are at most \(3\beta/c<1\).
The replay checks the bound at \(n=2\) is less than
\((c^2-(\max_j b_j)^2)/2\); the reflected reserve
relative to \(c^n\) only improves thereafter.
The omitted correction coefficients have absolute values at
most three, using \(|A|\le .08, |B|\le 1/80\) and
\(\sup_n n\beta^{n-1}=1\), \(\sup_{n\ge2}n(n-1)\beta^{n-2}=2\).
The derivative bound for \(d_T-d_{\rm AP}\) in (CB2)
still holds with \(5e^a/2\): the added harmonic derivative
has absolute value at most
\[
 e^a\left[A(1+\beta/[e(1+\beta)])
   +|B|\big(2/[e(1+\beta)]+4\beta/[e^2(1+\beta)^2]\big)\right]
 <e^a/6.
\]

For the directed point comparison use Gaussian degree \(306\),
angular frequency \(111\), and local polar degree \(210\).
Use the same panel and reciprocal-mean bounds as at \(24/25\).
The directed Gram and spectral pivots exceed
\(2.7159\cdot10^{-227}\) and \(2.7093\cdot10^{-227}\), respectively.
The comparison bounds the unmasked relative coefficient by \(.99965\). The actual masked diagonal loss
is below \(2.728\cdot10^{-6}\), the exceptional covariance
charge is below \(.000308711\), and the masked Taylor tail
contributes below \(8.204\cdot10^{-7}\).
The total relative coefficient is below \(.999963\).
This gives strict stability comparison for every nonzero
balanced \(z\) satisfying (CB1). The equal-width equality
argument and open-neighborhood conclusion are as above.


Run the independent fixed-rate replay from the canonical checkout:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_combined_phase_cap_core_basin.py

[Directed combined checker](check_three_cell_combined_phase_cap_core_basin.py)
