# Joining the stage-66 and stage-74 endpoint comparisons

At \(\rho=197/250\), the strict adjusted endpoint comparison now
covers every nonconstant adverse profile with stage-74 modal
amplitude \(A_{74}\le2/25\). The low part uses the stage-66
raw-conditioned certificate and a directed comparison of the two
modal coordinates. The upper part uses the separate wide-cube
stage-74 certificate. The unrestricted endpoint remains open
for \(A_{74}>2/25\).

## A common angular charge

Let \(D_{66}\) and \(D_{74}\) be the fixed band-wide angular
deficits of the two endpoint comparisons. For every rate in the
reflected chord and every ordinary planar realization of the
widths, each term separately bounds the loss from angular
compatibility. Thus the chord may carry
\(D_*=\max(D_{66},D_{74})\) without counting either kernel
contribution twice. A profile adverse for \(X-D_*\) at the right
endpoint has \(X\ge0\), so its widths meet the live modal
estimates from the positive-reserve recurrence.
[Stage-66 raw-conditioned comparison](THREE_CELL_STAGE66_RAW_BINNED_ANGULAR_TERMINAL.md)
· [Stage-74 wide-cube comparison](THREE_CELL_STAGE74_WIDE_ANGULAR_TERMINAL.md)

## A directed coordinate comparison

Both stages refer to the same scaled physical radius \(y\) and
the same measure \(dn=2y e^{-(1-\rho^2)y^2}\,dy\).
Let \(W\) be the stage-74 row, \(\omega=W\,dn\), and write
\(z=p-p_*\). Each stage \(j\) uses a unit balanced mode with
signed numerator \(P_j(y)e^{-\rho^2 y^2}-c_j\). Hence its modal
vector \(M_j\) is the integral of this numerator times \(z\)
against \(dn\). Write \(A_j=|M_j|\).
In the stage-74 inner product, let \(\phi_{66}\) represent the
old functional after projecting off ordinary balance, and
\(\phi_{74}\) represent the stage-74 functional.
The two representatives need not have the same unit norm
in this metric. Their action on \(z\) gives the respective
\(M_j\), because \(z\) is ordinarily balanced.

Suppose \(0<A_{74}\le3/40\), put \(f=z/A_{74}\) and
\(e=M_{74}/A_{74}\).
The unpriced stage-74 completion gives a residual bound around
its balanced field \(g\). In the unmodified signed-shape
comparison, the first-tilt charge \(P_R+CR\), where \(R\)
is the first raw moment, is at most
\[
  5.41151+24(3/40)^2(71/40)=5.651135<61/10 .
\]
This uses the directed resolvent bound
\(R/A_{74}^2<71/40\). The remaining first-tilt shape is
therefore nonnegative, since its pointwise floor is \(61/10\).
The second-tilt term is already included in the certified
unpriced growth \(U\). For any adverse profile the resulting
bound gives
\[
    \|f-ge\|_{L^2(\omega)}^2\le U/\delta<(41/100)^2,
    \qquad \delta=879/1000 .
\]
Also \(\langle f,\phi_{74}\rangle=e\) and
\(\langle g,\phi_{74}\rangle=1\), by the normalized modal
equation and the metric completion. Thus
\(\langle f-ge,\phi_{74}\rangle=0\). Put \(D=\phi_{66}-\phi_{74}\).
The old modal amplitude satisfies
\[
 \frac{A_{66}}{A_{74}}
  =\left|\langle f,\phi_{66}\rangle\right|
  \le \left|1+\langle g,D\rangle\right|
              +\frac{41}{100}\|D\|_{L^2(\omega)}
  <\frac{997}{1000}.                                      \tag{MT1}
\]
The case \(A_{74}=0\) is excluded for a nonzero adverse defect
by complementary spectral coercivity in the same comparison.

For the directed check of (MT1), use the stage-74 stored moments
\[
 tt_k=\int y^k e^{-2\rho^2y^2}\frac{dn}{W},\qquad
 uu_k=\int y^k e^{-\rho^2y^2}\frac{dn}{W},\qquad
 ww=\int\frac{dn}{W}.
\]
The pairing of two polynomial numerators after balance
projection is the contraction against
\(tt_{i+j}-uu_i uu_j/ww\). Thus interval arithmetic on the two
modal polynomials and the stage-74 metric field gives the
bound without approximating the radius tail. The printed
upper bound on the right side before rounding to \(997/1000\)
is less than \(0.996309\).
[Coordinate transfer checker](check_three_cell_stage74_modal_transfer.py)

Equation (MT1) implies \(A_{66}<3/40\) for the low branch,
so the stage-66 comparison applies there. On
\(3/40\le A_{74}\le2/25\), the stage-74 comparison applies
directly. Both contradict nonconstant adversity for \(X-D_*\).
This joins the amplitude ranges despite the change of modal
coordinates. It does not by itself certify another correlation
interval, because the larger-amplitude branch still enters
the endpoint condition of the reflected chord.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage74_modal_transfer.py

The checker verifies the transfer on the two pinned fixtures.
Their live state reconstruction and terminal subcertificates
use the commands in the linked comparison notes.
