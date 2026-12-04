# The complete stage-37 gain at \(197/250\)

At \(r=197/250\), the actual stage-37 adverse profile state
admits the sine gain \(14/5\) with relative reserve \(1/200000\).
Twelve simultaneous projected tilted ellipses give the
low branch through \(A=997/5000\), with \(R<0.103048002\).

The exact high cover comprises 260 ordinary prices,
64 inherited signed prices, 20 analytic cells and 298
repaired signed cells. Among the repairs, 251 use the
scalar complementary bound, 26 use directed nodal-gap
interpolation and 21 use a full complementary residual
probe. The cover verifier checks all normalized rectangles
and every fixed dyadic price. The largest repaired
signed upper is below \(-0.00000416064\).

## Directional residual probes

Use the signed modal completion with the same balanced
widths in all terms. Let \(P\) project off ordinary
balance and the trial mode, let \(B\) be the finite
retained feature map, and put \(G=BPB^\top\). Write
\(\alpha=2-\tau-\varepsilon\), \(\beta=B\varphi\),
\(x=(\alpha I-G)^{-1}\beta\) and
\(g=\varphi+PB^\top x\). If \(a_i\) is the trial
coordinate of the \(i\)-th width deviation \(z_i\),
put \(w_i=z_i-a_i g\). The complementary operator on
\(\operatorname{ran}P\) is
\[
 L=\alpha I-PB^\top BP .
\]

For each fixed vector \(Y_i\) and \(0<\delta<\lambda_{\min}(L)\),
define \(S_\delta=(\alpha-\delta)I-G\). The signed upper
bound retains
\[
\begin{aligned}
 -\langle w_i,Lw_i\rangle
 \le{}&-\delta\|w_i\|^2
       -2Y_i^\top\!\left(Bz_i-a_i(\beta+Gx)\right)
       +Y_i^\top G S_\delta^{-1}Y_i .
\end{aligned}
\]
Indeed \(L-\delta I\) is positive and
\((L-\delta I)PB^\top=PB^\top S_\delta\). Complete
the square against \(PB^\top Y_i\) in the corresponding
positive quadratic form. The probe changes the angular
support by a linear field in the same widths and a
linear term in the same modal vector. The convex
five-vertex enclosure of a polar cell is preserved.

The probe cells use \(\delta=4/5\) and a directed lower
bound \(b>0\) on the smallest eigenvalue of \(S_\delta\).
For a dyadic proposed solve \(v\), put \(e=Y-S_\delta v\).
The correction is enclosed through
\[
 Y^\top S_\delta^{-1}Y\le
    2Y^\top v-v^\top S_\delta v+\|e\|^2/b,\qquad
 Y^\top G S_\delta^{-1}Y=(\alpha-\delta)
                  Y^\top S_\delta^{-1}Y-\|Y\|^2 .
\]
Thus the inverse proposals need only a checked
directed residual and spectral bound. For the other
branches the complementary constant is \(851/1000\).
All branches use first coefficient upper \(198581/100000\);
the scalar negative sine floor is \(517/1000\).
The full probe cells condition the floor on their local
same-profile raw and mean caps. The exact rounded
\(Y_i\) coefficients are part of the receipt.

On the two highest-margin hard children of parent 214,
the directed \(380\times54\) bounds with the retained
probes are below \(-0.03960221\) and \(-0.04071522\).
Setting those probes to zero at the same prices,
coercivity constant, local caps and mesh gives upper
bounds near \(+0.05292198\) and \(+0.05255811\).
This matched comparison isolates the contribution of
the anisotropic complementary witnesses.

The combined replay checks the first six gains and
matches the live stage-37 row before replaying this
gain. The complete endpoint comparison at \(197/250\)
remains open.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage37_directional_788.py --workers 4

The optional flag --fixed-late-only replays both complete
stage-37 branches on the exact frozen input.

[The sixth gain and the nodal-gap rule](THREE_CELL_EARLY_DIRECTIONAL_788.md#the-complete-sixth-gain-on-the-live-stage-30-state)
[General directional residual support](THREE_CELL_DIRECTIONAL_RESIDUAL_SINE.md)
