# The mixed equal-third and half-binary palette through .920

Let \(p(R)\) be a balanced circular width law. At almost every
physical radius, the three widths are either equal thirds or a permutation
of \((0,1/2,1/2)\). The half-binary radii form a measurable set \(B\);
their missing label can be any measurable function of radius. There is
no condition on the angular assignment or on the radial support of any
label. Throughout \([.892,.920]\), for the lower row \(D_*\) of each
closed correlation slab,
\[
                 S_r(T)-S_r^{\rm arc}(p)
          \ge \frac{1}{2000}\int_B D_*\,d\nu.                 \tag{MHP1}
\]
At \(r=.920\), the stronger bound is \((3/2000)\int_B D_*\,d
u\).
Strict circular rearrangement in the equal-width case gives the usual
simplex equality characterization. The same strict comparison holds
for every ordinary angular realization when \(\nu(B)>0\).

## A monotone row and a weighted modal upper bound

Keep \(K_C,D_r\) in
[the mixed width comparison (MW1)](THREE_CELL_MIXED_WIDTH_PALETTE.md).
In particular, put \(h_i=1_B(1_{\{J=i\}}-1/3)\), where \(J\) is
the missing label on \(B\). These functions have ordinary mean zero
by balance and \(\sum_i h_i^2=(2/3)1_B\). For the proof it suffices to
bound
\[
 S_r^{\rm arc}(p)-S_r(T)
       \le \sum_i\langle h_i,K_Ch_i\rangle
                    -\frac32\sum_i\int D_r h_i^2\,d\nu .
\]
The two-angle comparison leading to (MW1) applies to the actual same
width law. No label block is independently maximized here.

The function \(D_r(R)\) is increasing in \(rR/\sqrt{1-r^2}\).
To see this, write \(D_r(R)\) as the expectation of \(j(\Theta/\pi)\),
where \(\Theta=|\arg(se_1+Z)|\in[0,\pi]\), \(Z\) is standard planar
Gaussian, \(s=rR/\sqrt{1-r^2}\), and \(j\) is the piecewise linear
density in (MW2). Differentiate in \(s\) using
\(\partial_s\Theta=-\sin\Theta/|se_1+Z|\); the off-origin gradient
is locally integrable, so convolution justifies the derivative.
In polar coordinates with radial coordinate \(v>0\), its sign comes
from the integral over \(v\) of
\[
 \frac56\int_{0}^{2\pi/3}\sin\theta e^{sv\cos\theta}\,d\theta
    -\frac23\int_{2\pi/3}^{\pi}\sin\theta e^{sv\cos\theta}\,d\theta
\]
with a positive radial factor. The bracket is at least
\((11/12)e^{-sv/2}\) because the cosine is respectively above
and below \(-1/2\). This proves the claimed monotonicity on all radii.

On radial panels \([j/200,(j+1)/200]\) within \([0,4]\), write
\(D_*(R)=R\,d_j\). For \(j\ge24\), take the first 230 nonconstant
terms of the nonnegative series (MW4) at the left endpoint and
divide by the right endpoint. The row monotonicity just proved means that
this is a lower bound throughout the panel. For the innermost 24 panels,
use the existing termwise endpoint method of
[the earlier modal comparison (MP1)](THREE_CELL_MIXED_WIDTH_MODAL_CERTIFICATE.md),
retaining its linear lower row near zero. For \(R\ge4\) use the
same positive series truncated at the point \(R=4\).

For
\[
 F(R)=\bigl(249/200-(157/1000)R^2\bigr)e^{-(7/10)R^2},
\]
the directed spectral bound at .920 is
\[
 \frac23\langle h,K_Ch\rangle
 \ \le\ \frac{219}{250}\int D_*h^2\,d\nu
         +\frac{17}{40}\left(\int h F\,d\nu\right)^2           \tag{MHP2}
\]
for every ordinarily centered scalar field. Use the same positive
half-arc exponential mixture, unitary change of measure, bilinear
interpolation and centered hat-space Gram as in (MP1). The checker
replays the matrix comparison with dyadic errors, a radial cutoff of 24,
and the displayed new rank column. For that column the profile to be
interpolated is \((A-BR^2)e^{-cR^2}\), \(A=249/200,B=157/1000\),
\(c=7/10+\tau/2\) in the notation of (MP1).
Its absolute second derivative is at most \(2Ac+8B\):
\(|(e^{-cR^2})''|\le2c\) and
\(|(R^2e^{-cR^2})''|\le 2+10/e+16/e^2<8\).
The bounded rank profile also gives the stated normal-tail estimate.
The full interpolation and directed matrix error are included in
the printed operator cap, rather than in the finite matrix alone.

## A modal cap in seven physical label directions

Let \(M_i=\int h_i F\,d\nu\), so \(M\in\mathbf1^\perp\).
Use the orthonormal basis \(u=(2,-1,-1)/\sqrt6\),
\(v=(0,1,-1)/\sqrt2\) and directions
\(\eta_j=u\cos(j\pi/18)+v\sin(j\pi/18)\) for \(0\le j\le6\).
Their permutations form a net of angular radius \(\pi/36\) in the
label plane. For every one of the directions, the replay proves
\[
 (\eta_j\cdot M)^2\ \le\ .286\int D_*\sum_i h_i^2\,d\nu     \tag{MHP3}
\]
when \(\eta_j\cdot M\ge0\). Hence their permutation net implies
the common squared cap \(.286/\cos^2(\pi/36)<.28819\).
The full direction set is used on the same label assignment.

Here are the support tests. For any proposed price \(\beta\) with
\(\sum_i\beta_i=0\), ordinary centered balance gives
\[
 2\lambda\eta_j\cdot M -\frac23 c\int_B D_*\,d\nu
 \le \int\max\{0,\ \max_i(2\lambda\eta_{j,i}F+\beta_i
                                      -\tfrac23 c D_*)\}\,d\nu .
\]
Use \(c=.286\) and compare the nonnegative upper envelope to
\(\lambda^2\) for \(0\le\lambda\le .60\). No larger \(\lambda\) is
needed: the maximizing \(\lambda\), if the dot product is positive,
is \(\eta_j\cdot M\). Subtracting the constant .62 from \(F\) leaves
this dot product the same and bounds it by
\(\sqrt{2/3}\max(A-.62,.62+B/(.7e))<.60\).
For \(0\le\lambda\le.02\), subtract \(A\) from \(F\) and take zero
adjusted prices. The envelope is zero, using
\(|F(R)-A|\le(A(7/10)+B)R^2\) and the linear lower row for \(R\le.3\),
and the directed lower row and bounds on \(F\) on the other panels.
For the remaining \(\lambda\), keep one centered rational price on
each closed interval of width .004. Bound \(F\) above and below by its
endpoint or critical-point values. The proof of coverage checks the
upper expression at both ends against the tangent line to \(\lambda^2\)
at their midpoint, with the same price. Convexity of the expression
pays all intermediate values. The minimization used to propose prices
does not enter the validity of the tests.

## Seven directed additions to the old rate cover

On a closed rate slab \([\ell,u]\), evaluate the monotone lower
row at \(\ell\). The rank checker can freeze the positive paired
kernel \(K_C\) at \(u\). This is a quadratic-form upper bound
because the half-arc angular expansion is a sum of the fixed
nonnegative angular projectors with correlation powers \(r^n\).
The label centering uses the lower row of the slab in both
comparisons. The following table gives the caps used in
(MHP2) and (MHP3). The rank coefficient is always \(17/40\).

| Closed rate slab | Operator complement cap | Directional cap |
| --- | ---: | ---: |
| \([.892,.8985]\) | .858 | .313 |
| \([.9028,.908]\) | .864 | .310 |
| \([.908,.913]\) | .870 | .300 |
| \([.913,.916]\) | .873 | .295 |
| \([.916,.918]\) | .8745 | .291 |
| \([.918,.9194]\) | .876 | .288 |
| \([.9194,.920]\) | .877 | .286 |
| \(\{.920\}\) | .876 | .286 |

The older modal comparison (MP1)–(MP2) covers the interposed closed
interval \([.8985,.9028]\) with margin \(37/15000\) relative to its
lower row. On every new slab the operator complement cap plus \(17/40\) times the directional
cap divided by \(\cos^2(\pi/36)\) is less than \(1-1/2000\).
The stronger point reserve at .920 follows from the same combination,
since \(.876+(17/40)\cdot .28819<1-.0015\). These comparisons
together yield (MHP1).

For robustness, suppose a balanced ordinary partition
has integrated width total variation \(\delta\) from a two-palette
template, allowing the template to be initially unbalanced.
The missing-label masses within the same \(B\) can be balanced at
cost at most \(\delta\) in integrated width total variation by the
repair in the [earlier modal comparison](THREE_CELL_MIXED_WIDTH_MODAL_CERTIFICATE.md).
A radial recoloring then changes at most \(2\delta\) of ordinary
Gaussian label mass. The simplex comparison for the original
partition is strict whenever \(4\delta<\int_B D_*\,d\nu/2000\).
The same reasoning uses the stronger reserve at the .920 point.


An attained exactly balanced example uses ten equal-survival panels.
Reading from survival zero to one, its missing labels are
\(1,1,\ast,2,2,\ast,3,3,\ast,\ast\), with \(\ast\) the equal
palette. The ordered first D900 head lies in
\((.03665,.03667)\times(.05460,.05461)\), outside both named first
rectangles and the far corner. Its TT1 gate exceeds \(1.11\) and
its three TE1 covariance-adjusted gates all exceed \(.55\). The
checker verifies ordinary mass balance, the measured head and these
gate bounds. This comparison therefore also certifies a mixed example
outside those gates, with arbitrary angular realization.

[Directed mixed-width continuation](check_three_cell_mixed_width_point_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_mixed_width_point_0920.py
~~~

Use the point option for the stronger reserve at .920, or the case
option with a zero-based index to replay an individual slab.
