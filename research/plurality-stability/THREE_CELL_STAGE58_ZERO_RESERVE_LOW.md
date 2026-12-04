# Preserving balance and the modal equation in the zero-reserve terminal test

At \(r=197/250\), every nonconstant adverse width profile at the
actual stage-58 state has modal amplitude \(A>31/1000\) when the
terminal comparison is tested with zero reserve. The earlier live
recurrence keeps reserve \(1/200000\). Its candidate bounds apply here
by inclusion of the zero-reserve adverse cone.

The terminal checker retains the ordinary balance equation and the
modal equation during the low-amplitude minimization. Let \(d\omega=W\,d\nu\)
be the modal inner product measure. Let \(\varphi\) be the unit
balanced modal vector, \(b=1/W\) represent ordinary balance, and
\(\langle f,\varphi\rangle=e\) for the normalized width defect
\(f=z/A\) and its unit modal direction \(e\). Balance gives
\(\langle f,b\rangle=0\). The shifted field \(g\) from the residual
completion satisfies
\[
 \langle g,\varphi\rangle=1,\qquad
 \langle g,b\rangle=\langle\varphi,b\rangle=0.
\]
Write \(w_w=\|b\|_{L^2(\omega)}^2\), the same balance norm in the
modal spectrum.

The normalized low-amplitude objective has the lower bound
\(\int[\delta|f-ge|^2+s(x,A|f|)|f|^2]\,d\omega\)
before its separate residual growth and second-tilt fee.
Add the identically zero expression
\[
 -2\lambda \langle f\cdot e,\varphi\rangle
 -2\beta\langle f\cdot e,b\rangle+2\lambda.
\]
The two orthogonality equalities make the linear constant from
completing the square cancel \(2\lambda\) exactly. Thus the same
quadrature applies with shifted field
\[
 \widetilde g=g+\frac{\lambda\varphi+\beta b}{\delta},
 \qquad
 \text{extra charge}=\frac{\lambda^2+\beta^2w_w}{\delta}.
\]
This completion uses the full radial measure. Only afterward is
the nonnegative integrand restricted to the quadrature range.
No tail term from the Lagrange prices is discarded.

For \(A=0\), the complementary residual coercivity excludes every
nonzero defect directly. For \(A>0\), minimize radially using
\(\eta=|f|/|\widetilde g|\). When \(\widetilde g=0\) the local
minimum is zero. When \(\eta>2\), even the nonnegative shape
term omitted gives a cost at least that at \(\eta=0\).
The checker therefore uses 192 intervals in \([0,2]\),
the canonical joint signed shape bound, 6000 radial cells in
\([0,6]\), and a fully enclosed second-tilt fee. The finite
parameters are \(\lambda=197/1000\), \(\beta=-29/500\),
\(\delta=217/250\), \(F_1=243051/100000\), and target \(A=31/1000\).
The resulting margin is above \(0.00034\).

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage58_zero_reserve_low.py --workers 4

The default checker rebuilds the exact stage-58 state from the
previous nine gains, and separately verifies the joint angular
input. The available fixed-state mode verifies the last
comparison on the supplied fixture. The high-amplitude complement
and the unrestricted endpoint remain open.

[The verified nine-gain prefix](THREE_CELL_STAGE50_DIRECTIONAL_788.md)

[Conditional chord with zero right reserve](THREE_CELL_FIXED_ANCHOR_CONTINUATION_786.md)
