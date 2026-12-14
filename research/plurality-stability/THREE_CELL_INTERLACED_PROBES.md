# Interlaced radial probes in the three-cell comparison

A nonconstant competitor through .92 needs coherent contributions
from both odd and even Laguerre indices, with energy outside every
pair of indices. Both [DP3–DP4](THREE_CELL_DISK_POLYNOMIAL.md)
formal spectra are excluded. At three indices the radial tests can
pass together with every separate signed test below on angular
harmonics one and two. A shared-width inequality excludes this third
formal example. Exclusion of an entire Bernstein row remains open.

Use the balanced planar widths \(p(t)\), \(z=p-\mathbf1/3\),
\(B=|z|^2\), \(d\nu=e^{-t}dt\), \(h=\min(1,\sqrt t)\),
\(E=\int hB\,d\nu\), \(v_j=\int L_j z\,d\nu\), \(g_j=|v_j|^2\)
and aligned gain \(X_r\) of DP1. Widths can be arbitrary measurable
functions in the simplex subject to balance. An actual partition's
gain is at most \(X_r\). Equal widths are covered by the rigidity
step in [SH2](THREE_CELL_SPECTRAL_HEADS.md).

## Exclusion of sparse radial heads

**IP1.** With the two 27-entry integer lists in the
[directed checker](check_three_cell_interlaced_probes.py), define
\[
 P=\tfrac1{1000}\sum_{i=1}^{27}\mathrm{ODD}_i v_{2i-1},\qquad
 Q=\tfrac1{1000}\sum_{i=1}^{27}\mathrm{EVEN}_i v_{2i},\qquad
 R=\sum_{j=1}^{54}g_j.
\]
Every profile with \(E>0\) satisfies
\[
 X_r<2P\cdot Q-a(|P|^2+|Q|^2)-bR-\epsilon E.                      \tag{1}
\]

| Correlation | \(a\) | \(b\) | \(\epsilon\) |
| --- | ---: | ---: | ---: |
| [.9025,.92] | .20 | .004 | .0003 |
| [.92,.925] | .05 | .001 | .00014 |

Consequently at competition both vectors are nonzero and the cosine
of their angle exceeds \(a\). These are the radial contributions
to Hermite degrees congruent to two and zero modulo four respectively.
The dot product sees the signs in one common labeling.

**IP2.** On the first band, for every \(i\ne j\) between 1 and 54,
\[
 X_r+\epsilon E < R-1.07g_i,\qquad
 X_r+\epsilon E <16R-16.002(g_i+g_j).                             \tag{2}
\]
In particular competition forces at least three nonzero coefficients
in this head regardless of higher radial or angular degrees. These
are necessary tests on the circular means. No domination of ordinary
Hermite weights by aligned weights degree by degree is needed.

## Ordering the two radii separately in each polar order

Start with [DO2, equation (3)](THREE_CELL_DISK_ORIENTATION.md#the-radial-inequality-and-its-signed-form).
The maximum of \(B(t),B(s)\) can pay the value at either radius.
In the product law \(\mu_n\otimes\mu_n\) pay at the smaller radius
through order 6 and the larger for orders 7 to 72. Pay the average
subsequently. If \(S_n(t)=\mu_n([t,\infty))\), the density of the
smaller radius relative to \(\mu_n\) is \(2S_n(t)\), that of the
larger is \(2(1-S_n(t))\). Thus the signed energy matrix of
[AP7](THREE_CELL_SHARP_ALIGNED_PAIR.md#shared-finite-basis-and-a-signed-gram-bound)
is unchanged and its diagonal cost increases by the signed quantity
\[
 \sum_{n=1}^{72}\sigma_n D_n a_n(x)(2S_n(t)-1),\qquad
 \sigma_n=\begin{cases}1&n\le6\\-1&n>6,\end{cases}
 \quad x=r^2t/(1-r^2).
\]
Here \(D_n>0\) and \(a_n\) are the DO2 coefficients. The correction
can be negative locally. The small-radius choice for the low
orders and the reverse choice in higher orders favor profiles
where \(B(t)\) first falls and then rises, as for \(L_1^2\).
No such behavior is assumed.

Use slabs \([l,u]\) of length \(1/2000\) starting at .9025.
Write \(\alpha=l^2/(1-l^2),\ \beta=u^2/(1-u^2)\).
Refine the AP7 fine grid in \(\alpha t\) by tenths from 12 to 40.
For \(t\in[A,C]\) the base row uses its monotone lower bound at
\(\alpha A\) through 200 terms. Bound \(2S_n-1\) from below at
\(C,u\) for the first sign, and \(1-2S_n\) from below at \(A,l\)
for the second. For each lower multiplier take the smaller product
with the minimum and maximum of \(a_n\) on \([\alpha A,\beta C]\),
using the peak at \(n/2\) if present. At infinity use the limits.
On the first panel the first six corrections are nonnegative since
\(C/(1-u^2)<.01\) and the gamma shape is at least one.
For the remaining corrections use the upper bound on
\(a_n(\beta t)/\sqrt t\) at \(C\) as in DO3, since
\(\beta C<(n-1)/2\). The replay verifies the resulting lower row
\(w>.2h\) away from zero.

Use the AP7 basis \(\Phi\) with \(N=54\), angular cutoff 96,
centered reciprocal Gram \(G\) in \(d\nu/w\), and signed energy
matrix \(H\). Here \(G\) is the basis Gram, distinct from the
label Gram in DP1. The positive tail is below \(1-k-5\epsilon\)
for \(k=.997\). Put
\[
 K=kG-GHG,\qquad Z_{:j}=G_{:j}/u^j\quad(1\le j\le54),\qquad L=ZZ^\top.
\]
For label \(i\) let \(x_i=G^{-1}\int\Phi z_i\,d\nu\).
Then \(Z^\top x_i\) collects the ordinary radial moments of that
label, and \(x_i^\top Gx_i\le\int wz_i^2d\nu\). Hence
\(X_r+\epsilon E<-\sum_i x_i^\top K x_i\) when \(E>0\).

Write \(D\) for the two columns formed by applying the IP1
coefficients to \(Z\). For (1) the checker verifies positive
pivots of
\[
 K+D\begin{pmatrix}-a&1\\1&-a\end{pmatrix}D^\top-bL .
\]
For (2) put \(A=K+cL\) with \((c,f)=(1,.07),(16,.002)\).
The checker verifies \(A\succ0\) and forms \(Z^\top A^{-1}Z\)
once per choice. All principal blocks of size one for the first
choice and two for the second are strictly below \(I/(c+f)\).
By the Schur complement this permits subtracting \(c+f\) times
the sum of outer products of any selected columns of \(Z\)
from \(A\). Testing on each \(x_i\) and summing proves (2).

## What separate angular tests can see

**IP3.** Use the aligned SH2 weights \(U_n\), tripod weights
\(T_n\), and nonradial part \(Y_n=U_n-1_{2\mid n}g_{n/2}\)
with the subtraction omitted at odd degrees. Let
\(\gamma_m\) be Gamma\((1+m/2,1)\). For \(m=1,2\) and every real
polynomial \(f=\sum_{j=0}^k c_j L_j^{(m)}\),
\[
 |c_0|\sqrt{Y_m}\le
 \sqrt{T_m}\,\mathbb E_{\gamma_m}|f|
 +\sum_{j=1}^k |c_j|\sqrt{\binom{j+m}m Y_{m+2j}}.                 \tag{3}
\]
Indeed the normalized radial functions and vector coefficients are
\[
 V_{mj}(t)=t^{m/2}\sqrt{j!/(j+m)!}\,L_j^{(m)}(t),\qquad
 A_{mj}=\frac{\sqrt2}{m\pi}\int V_{mj}(t)
          (\sin(m\pi p_i(t)))_i\,d\nu .
\]
The squared norms sum to \(Y_n\) at \(m+2j=n,\ m>0\).
For \(m=1,2\) the sine vector has norm at most \(3/2\) by
[CR2](THREE_CELL_CROSS_ROTATION.md) and the
[second angular cap](THREE_CELL_SCALED_HERMITE_CHORD.md#a-uniform-second-degree-bound).
Both attain that value at equal widths. Consequently
\(\|\sum c_j\sqrt{\binom{j+m}m} A_{mj}\|\le\sqrt{T_m}\mathbb E|f|\).
Isolate \(j=0\), using \(|A_{m0}|^2=Y_m\), to obtain (3).

**IP4.** There is a formal point with exactly three nonzero radial
indices passing (3) for every polynomial through degree 320 in the
Hermite head, the DP3 relaxation including DP4, and the IP1–IP2
competition tests. It has SH2 row-16 objective above .0081.

In the DP1 label Gram take \(G_{\rm lab}=q vv^\top\), with
\(q=.006,\ v=(1,1/2,1/4,0,\ldots,0)\), and \(E=.008\).
For \(0\le j<160\) put
\[
 Y_{1+2j}=.3558\frac{(\binom{2j}j/4^j)^2}{j+1},\qquad
 Y_{2+2j}=\frac{.020}{\binom{j+2}2}.
\]
Add .054321 to \(Y_3\) and .055377 to \(Y_{12}\). To see (3),
the means of \(L_j^{(m)}\) under \(\gamma_m\) are
\((m/2)_j/j!\), with rising factorial, by integrating the
Laguerre generating function to get \((1-x)^{-m/2}\).
Before the two additions these choices just pay for constant
vectors of length \(\sqrt{Y_m}\) under the two gamma laws.
Explicitly, use \(|c_0|\le\mathbb E|f|+\sum_{j>0}|c_j|
|\mathbb E L_j^{(m)}|\) and \(Y_m\le T_m\).

The [directed replay](check_three_cell_interlaced_limit.py)
checks (1) at \(d=.92\) with the truncated gain, (2) at competition,
the DP3 scalar and rotation tests, DP4, and the stronger CR2 and MS1
rows described below. For the DP3 trace bound use
\(\operatorname{tr}G_{\rm lab}<E\). For the CR2 minimum energy
use the trial polynomial \(\sqrt q(L_1+L_2/2+L_3/4)\)
in one unit direction of the label plane, only as a linear moment
extension. The truncated gain exceeds .000599, giving the stated
row lower bound by the SH2 error estimate. This proves sharpness
of the count three within the indicated relaxation only.

## A shared width cost

**IP5.** The IP4 spectrum cannot come from a width profile. Write
\(D_1=T_1-U_1\). For every \(c>0\),
\[
 T_2-Y_2\le\frac{\sqrt3}{2}\int tB\,d\nu
 \le\frac{\sqrt3}{2}
 \left(\frac{cD_1}{.269}+\frac23(c^2+1)e^{-c^2}\right).            \tag{4}
\]
The IP4 loss exceeds .036 while at \(c=\sqrt{12}\) the bound
is below .026. Expand the second harmonic square at equal widths
and drop the nonnegative square of the change. The three first
variations cancel since \(\sum z_i=0\). Taylor's bound with
second derivative at most \(4\pi^2\) in magnitude gives the
first inequality. Use \(D_1\ge.269\int\sqrt t B\,d\nu\) from
CR2 up to \(c^2\), and \(B\le2/3\) thereafter.

The same argument allows signed combinations before paying for
the width change. Let \(e=(1,1,1)/\sqrt3\), take any finite real
array \(b_{mj}\) for \(m>0\), and set \(B_{mj}=b_{mj}e\). Write
\(A^*_{mj}\) for the corresponding tripod coefficient. For
nonnegative \(\lambda_n\) of finite support put
\[
 K_b(t)=\sum_{m\ge1}\frac{2m\pi}{\sqrt6}
    \left|\sum_j\lambda_{m+2j} b_{mj} V_{mj}(t)\right|.
\]
Then
\[
 \sum_n\lambda_n Y_n\ge
 \sum_{m,j}\lambda_{m+2j}(2B_{mj}\cdot A^*_{mj}-|B_{mj}|^2)
 -\int K_b(t) B(t)d\nu .
\]
Apply \(|A|^2\ge2B_{mj}\cdot A-|B_{mj}|^2\). Sum over \(j\)
first and use the Taylor remainder \((m\pi)^2B(t)/2\) on the
label sum of the sines. In particular one may charge the entire
integral by
\(sD_1/.269+uE+(2/3)\int(K_b-s\sqrt t-uh)_+d\nu\)
for any \(s,u\ge0\). This allows cancellation across degrees of
one harmonic and uses one width budget across harmonics.

## Numerical sensitivity of row 16

The [optimizer](check_three_cell_disk_row.py) extends DP3 in
successive steps. Use (1) at competition and for the truncated
gain at .92, and (2) at competition. Use CR2 in the form
\(D_1\ge3\operatorname{tr}(C^{-1}G_{\rm lab})/(2\pi^2)\),
with \(C\) the covariance of the first 160 ordinary Laguerres
under Gamma\((1/2,1)\). This follows by the same projection as
CR3. For \(a_j=\binom{2j}j/4^j\), expand
\(L_i=\sum_{j=0}^i a_{i-j}L_j^{(-1/2)}\) by generating functions.
The squared norms are \(a_j\) and centering removes \(j=0\).
Also impose the [MS1 debit](THREE_CELL_D900_STOPPING.md)
at .9025 with the actual squared physical moment, linear in
\(G_{\rm lab}\), using the remaining-domain hypothesis in SH2.

For (3) use \(f=1-cL_j^{(m)}\) through \(j=50\).
The resulting lower bound on \(Y_{m+2j}\) is
\((\sqrt{Y_m}-\sqrt{T_m}\mathbb E|f|)_+^2/(c^2\binom{m+j}m)\).
Use supporting tangents at the eight specified fractions of
\(\sqrt{T_m}\), selecting \(c\) on the geometric grid in the code.
Absolute means use 240-point quadrature. These estimates have
no directed quadrature or optimization guarantee.

| Cumulative tests | Estimated row-16 objective |
| --- | ---: |
| DP3 including DP4 | .01341556 |
| IP1–IP2 | .01339197 |
| Full CR2 and MS1 | .01334648 |
| First angular harmonic in (3) | .01305163 |
| Both in (3) | .01283789 |
| Also (4) on the stated grid | .01283789 |

The general combined tests in IP5 have yet to be optimized.
The surviving positive numerical value does not imply a realizable
profile. The unrestricted interval is unchanged.

Run from this directory with assertions enabled, python-flint,
NumPy and SciPy. Only the last command is a floating experiment.

~~~sh
python3 check_three_cell_interlaced_probes.py --workers 5
python3 check_three_cell_interlaced_limit.py
OPENBLAS_NUM_THREADS=1 python3 check_three_cell_disk_row.py
~~~
