# Stage-66 raw-conditioned carried-angular comparison through amplitude 3/40

Fix \(r=197/250\), \(d=1-r^2\), and the actual stage-66 modal state
at lineage reserve \(1/200000\). The endpoint comparison tests zero
reserve for \(X_r(p)-D(p)\), using the same fixed angular functional
\(D\) that is valid throughout the reflected chord. It excludes every
nonconstant adverse profile of modal amplitude \(A\le3/40\).
The prior stage-66 comparison covers \(A\le127/2000\).
The new comparison covers the four closed amplitude intervals from
\(127/2000\) through \(3/40\). The higher-amplitude branch remains open.

[Prior stage-66 carried angular comparison](THREE_CELL_STAGE66_CARRIED_ANGULAR_TERMINAL.md)

## Raw-ratio prices

Put \(z=p-p_*\), \(f=z/A\), and write \(e\) for the unit modal direction.
Use \(d\omega=W\,dn\) from the stage-66 comparison, and let \(R\) denote
the first tilted raw moment of \(z\). The full adverse resolvent gives
\[
                     0\le \theta:=R/A^2<47/25 .
\]
Write \(\alpha=r/(2\pi)\), so the coefficient \(\tau_y\) of the
pointwise shape in (CA4) obeys \(\int\tau_y|f|^2\,d\omega=\alpha\theta\).

In the original signed-shape completion, the quadratic correction in
the raw moment is \(\alpha C R^2/A^2=\alpha C A^2\theta^2\), with
\(C=25\). Write \(P_R\) for the remaining raw coefficient and
\[
       B(x)=\max(F_0,c_2-c_3x-c_4x^2)
\]
for the pointwise lower shape, before subtracting any raw charge.
Keep \(U\) as the modal growth plus the enclosed second-tilt fee.
The two exact linear prices \(\lambda,\beta\) for the modal equation
and ordinary balance shift \(g\) to \(\widetilde g\) and add
\((\lambda^2+\beta^2w_w)/\delta\) to \(U\), as in the
stage-58 signed completion. Write \(\widetilde U\) for this total.

On a closed amplitude bin \([A_-,A_+]\) and a raw bin \([l,u]\),
fix any real raw price \(p_R\) for which the retained shape
remains nonnegative. Put
\[
 V_y(f)=\delta|f-\widetilde g(y)e|^2
       +\tau_y|f|^2\big[B(A_+|f|)-P_R-p_R\big].
\]
The shape is decreasing in its argument. Separating the raw price
from the actual raw moment gives the bound
\[
 \frac{X_r(p)-D(p)}{d A^2}
 \le \widetilde U-\int V_y(f)\,d\omega-\frac{D(p)}{dA^2}
                                  - \alpha\big[p_R\theta-C A_+^2\theta^2\big].
\]
The term in brackets is concave in \(\theta\).
It is therefore bounded below on \([l,u]\) by
\[
       \min\{p_R l-C A_+^2l^2,\ p_R u-C A_+^2u^2\}.
\]
This handles either sign of the raw price and retains the actual
raw-bin constraint. The affine price changes the same pointwise
objective that enters both the clipped scalar lower minimum and
the quadratic-growth bound. No part of the angular bonus is
allocated to a different raw-bin field or counted in the scalar
minimum.

## Complete directed cover

Each of the four amplitude intervals
\[
 [127/2000,17/250],\quad [17/250,71/1000],\quad
 [71/1000,73/1000],\quad [73/1000,3/40]
\]
has 16 adjacent exact raw intervals covering \([0,47/25]\).
For each rectangle the receipt gives the three rational prices.
The checker recomputes the signed coefficient, shape floor, raw
resolvent and second-tilt fee with directed arithmetic. It uses
the existing clipped quartic from (CA4)–(CA5) on \(0\le y\le6\)
and invokes the common-good angular comparison (CA7) only where
the scalar margin by itself is insufficient. The scalar minima
and the angular excess use the same price and the same relaxed
amplitude cap. Since \(D\) is independent of the raw bin and of
correlation, the comparison carries the same angular reserve
through the reflected chord.

The replay uses 8000 radial quadrature panels except in
\([73/1000,3/40]\times[47/50,423/400]\), which uses 30000.
It proves a normalized margin greater than \(12/100000\) on
the entire added amplitude range. Each row, overlap endpoint,
and exact preceding-state dependency is covered.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage66_raw_binned_angular.py --workers 4

The default replay matches the live stage-66 state, replays the
preceding comparison, and then checks the added rectangles.
The fixed-state mode checks the added rectangles on the pinned
fixture.

[Directed checker](check_three_cell_stage66_raw_binned_angular.py)

[Exact raw-binned receipt](three_cell_stage66_raw_binned_angular_verification.json)
