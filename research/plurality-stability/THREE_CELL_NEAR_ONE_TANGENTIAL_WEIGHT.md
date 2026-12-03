# Tangential decomposition of the midpoint weight

The regular balanced three-cell Gaussian simplex is the unique
noise-stability maximizer among balanced three-cell partitions,
up to orthogonal maps, relabelling and null sets, for
\[
                 1-\tfrac12\,10^{-1558}\le\rho<1
\]
in every dimension at least two. The proof uses the existing
near-one geometric comparison and a new comparison of midpoint
weights that applies to arbitrary compact perturbations of the
Euclidean tripod.

Let \(Y\) be the planar regular tripod with apex zero. Write \(J\)
for its ordered Euclidean relative cut against an ordinary \(U\) and
\(J_W\) for the corresponding cut with kernel
\(G(x-y)W((x+y)/2)\). Write \(m=|\{U\ne Y\}|\) and suppose this defect
is contained in \(B_Q\). For \(W(z)=\exp(-\nu\cdot z-\eta |z|^2)\),
\(\eta>0\), \(T\ge1\), put
\[
 L=Q+T/2,\qquad a=|\nu|L,\qquad b=\eta L^2.
\]
If \(\sup W\le2\) and \(a+b\le1/8\), then
\[
 J_W(U)\ \ge\ \tfrac34 J(U)-
 \bigl[2|\nu|+4\eta L+2(a+b)^2+8e^{-T^2/2}\bigr]m . \tag{TD1}
\]
There are no symmetry, orientation or graph hypotheses on \(U\).
This estimate replaces the absorption bound (TG5) with an error
proportional to the changed area.

## A single tangential weight

For one tripod ray, use its tangential and normal coordinates
\((s,x)\), with \(s>0\) on the ray. Let \(w\) be a bounded
nonnegative Lipschitz function of one variable, and weight the
kernel by \(w((s+t)/2)\), where \(s,t\) are the endpoint tangent
coordinates. For this kernel
\[
 J_w(U)\ge(\inf w) J(U)-\operatorname{Lip}(w)m. \tag{TD2}
\]
In fact the complete fiber rearrangement (J11)–(J13) of \(U\)
into \(U^*\) compares the sum of the two outer sorted half-line
costs and the third label's centered interval cost at each
tangential pair. The nonnegative slacks in that argument are
multiplied by \(w((s+t)/2)\), independent of both normal
coordinates. This gives
\(J_w(U)-J_w(U^*)\ge(\inf w)(J(U)-J(U^*))\).
The slice of \(U^*\) differs from its reference \(Y\) on precisely
the difference of the two lengths of the centered third intervals.
The new total mismatch is thus at most \(m\).

It remains to calibrate the reflected separated cluster \(U^*\).
Use \(D=\{x>0\}\), \(g(s,x)=-s-x/\sqrt3\), and the third
indicator \(b_3\) on \(D\). The reference indicator on \(D\) is
\(b_Y=1_{\{g>0\}}\). Let \(K^-,K^+\) denote the tangentially
weighted Gaussian kernels between two points of \(D\) on the same
and opposite reflected sides, respectively, and set
\(K_*=2K^-+K^+\) and \(P^+(p)=\int_D K^+(p,q)dq\).
The exact algebra of (J10) gives
\[
 J_w(U^*)=E_w+2\int_D
       \bigl[\int_D K_*(p,q)\operatorname{sgn}(g(p)-g(q))\,dq
                       -P^+(p)\bigr](b_3-b_Y)\,dp ,
\]
where \(E_w\) is the corresponding weighted pointwise
order-calibration slack. This slack is nonnegative and
\(E_w\ge(\inf w)E_1=(\inf w)J(U^*)\).

At \(p\) put \(c=g(p)\).
The bracket is minus twice the weighted contrast between the
third phase and the right outer phase of the tripod with apex
\((-c,0)\), evaluated at \(p\). This follows by writing the
right outer score as \(\int_DK^-(1-1_{\{g>c\}})\) and the third
score as \(\int_D(K^-+K^+)1_{\{g>c\}}\).
The unweighted contrast is zero because \(p\) lies on the
third/right ray of that translated tripod. Freezing the tangent
weight at \(w(s)\) therefore gives zero contrast. The change in
contrast on unfreezing is bounded by
\[
 \operatorname{Lip}(w)\,\mathbb E|Z|/2
 \le \operatorname{Lip}(w)/2
 \qquad(Z\sim N(0,1)).
\]
Indeed the label-contrast indicator has absolute value at most
one, and changing the tangent argument from \(s\) to \((s+t)/2\)
costs at most \(|t-s|/2\) times the Lipschitz constant.
Use \(2\int_D|b_3-b_Y|\le m\) in the preceding identity.
Combining with the fiber slack inequality proves (TD2).

## Three weights and the controlled Taylor error

Let \(\tau_j\) be the three outgoing unit rays of \(Y\).
They satisfy
\(\sum_j \tau_j\tau_j^{\mathsf T}=3I/2\).
Put \(c_L(s)=\min(L,\max(-L,s))\) and
\[
 w_j(s)=\tfrac13-\tfrac23(\nu\cdot\tau_j)c_L(s)
                      -\tfrac23\eta c_L(s)^2,\qquad
 \widetilde W(z)=\sum_j w_j(\tau_j\cdot z).
\]
Each weight lies between \(1/4\) and \(5/12\) because
\(a+b\le1/8\). The sum of their Lipschitz constants is at most
\(2|\nu|+4\eta L\).
On \(B_L\) the frame identity gives
\(\widetilde W(z)=1-\nu\cdot z-\eta |z|^2\).
Taylor's formula and \(e^{1/8}/2<1\) give
\(\sup_{B_L}|W-\widetilde W|\le(a+b)^2\).
Globally their difference is at most \(4\) by the sup bounds.

A pair can contribute to the relative cut only if an endpoint
is changed. If its displacement is at most \(T\), its midpoint
lies in \(B_L\). Thus the absolute error between \(J_W\) and
\(J_{\widetilde W}\) is at most
\(2m[(a+b)^2+4e^{-T^2/2}]\), using the planar Gaussian tail.
This is a full disagreement difference estimate and does not
replace it by the quadratic defect pairing or a score regret
bound. Apply (TD2) separately to the three weights and add
this remainder to obtain (TD1).

## Composed scalar cutoff

Take noise length \(0<e\le10^{-779}\). The previous (TG6) result
already covers the smaller noise lengths \(e\le10^{-816}\).
On the decade range covered by the weighted rounding
calculation (AA1), use \(d\le4\cdot10^{-256}\) and
\(\sqrt d\le (21/10)10^{-128}\), following from
\(d\le3\cdot10^{133}\sqrt e\).
Keep the central patch \(\ell_c=10^{-100}\), and use
\(\ell_f=3\cdot10^{-58}\) for the far binary patches.
The earlier proofs of (AA1), (NT13) and (TG6) still use
\(M=100\) in the analytic noise-window estimates.

For the phase-density part of the outer chart it suffices to
use density \(10^{-116}\) on \(B_{23.01}\). Indeed
\[
 (23.01)^2/2+37/20 < 116(23/10),\qquad
              2\pi<44/7<e^{37/20},\qquad e^{23/10}<10 .
\]
The two exponential claims follow from the positive Taylor
lower bound through degree six and the same Taylor upper bound
already used in (SP1), respectively.
Derive the two-sided phase depth on \(B_{23.002}\), prove the
normal alignment at ties in \(B_{23.001}\), and use this in
the continuation proof (JD6) stopped at \(s=23\) as in (SP1).
Every outer normal-alignment patch lies in the depth region
because \(16\ell_f+d_f<10^{-3}\). Both the (JD1) balls
of radius \(d_f\) and the (AA2) test disks are within \(B_{23.01}\).
The near test on \(B_{2.01}\) is unchanged, and gives
\(|p|\le2d_c\) for the unique triple candidate there once the
bounded-chart transfer is composed.

More explicitly, throughout that continuation an active pair
satisfies \(|n\cdot x|\le d_f\) in the reference coordinates,
so for \(s\le23\) the translated coordinates have
\(|t|\le d_f+|p|\). The far segment \(s=23\) up to
\(|t|\le4(d_f+|p|)\) lies in \(B_{23.001}\) as well.
Hence the continuation, including the unique-zero argument at
the far segment, stays within the new chart. Conversely each
active tie in \(B_{22.9}\) starts at \(s<23\) and its forward
graph remains in the same chart. The label tests at radius
\(2R_{\mathrm{final}}=18\) and the three required annular
rectangles inside \(B_{22.9}\) are unchanged. The exterior
confinement estimates (CF2) and (CF5) apply separately and do
not use normal alignment on the deleted outer collar.

Use the same launch radius \(R=(401/100)10^{469}\).
Take the good-shell selection length \(10^{230}\), shell
half-width \(10^{229}\), taper length \(10^{228}\) and
displacement cutoff \(D=1000\) in (TG3). The same shell counting
and flux estimates use \(E_{\rm loc}\le10^{-400}\).
They give \(H\le10^{12}Z_*\) with the same expressions as
in (TG6), and this height passes all geometric containment tests.
The taper and other defects in both \(U\ne Y\) and \(V\ne u\)
lie inside \(B_{13R/50}(p)\), as their tangent intervals are
in the selected shell and their nonpure heights at most \(H\).
The apex estimate \(|v-p|<R/1000\) places this ball inside
\(B_Q(v)\), \(Q=21R/80\). Only the volume-repair proof requires
the larger support bound \(3R\). In (TD1) use \(T=D\) and the
same normalized Gaussian parameters as (WP2).
Here \(\sup W\le2\) because \(\sup W=\exp(|\nu|^2/(4\eta))\)
and \(|\nu|^2/\eta=2|v_{\rm phys}|^2/a_{\rm phys}^2<2\).

Let \(A_{\rm gl}\) be the error in (TG3) and \(\varepsilon_w\)
the bracket in (TD1). Combining (TD1), (TG3) and (UR1) gives
\[
 \tfrac34 J(U)\le A_{\rm gl}+
             [2\cdot10^{19}e+8e^{-D^2/2}+\varepsilon_w]\,m .
\]
By (QJ6) at the actual defect radius \(Q\),
\(m\le\sqrt{8\cdot10^6Q^3}\sqrt J<0.97\cdot10^{707}\sqrt J\).
The scalar checker bounds the resulting linear coefficient of
\(\sqrt J\) by \(3/5\) of \(51\cdot10^{-54}\), and the square
root of \(4 A_{\rm gl}/3\) by \(2/5\) of the same target.
Thus \(\sqrt J<51\cdot10^{-54}\). The off-center pose estimate
following (BW3), used already in (TG6), gives the requisite
common model fit on radius-\(10^8\) observation disks because
\(1460\cdot10^{16} \cdot 51\cdot10^{-54}<10^{-33}\).
The inherited chart, exterior, and relative comparison steps
therefore apply at precisely their old input tolerances.
All updated scalar inequalities either have fixed physical
scales or improve for smaller noise lengths on this range.
The conversion \(\rho=1-e^2/2\) gives the stated interval.
Dimension reduction and the balanced voting transfer are the same
as in (TG6).


~~~sh
python3 research/plurality-stability/check_three_cell_near_one_tangential_weight.py
~~~

[Exact scalar checker](check_three_cell_near_one_tangential_weight.py)
· [Euclidean fiber comparison and scalar calibration (J10–J13)](EUCLIDEAN_THREE_CELL_JUNCTION.md#strict-comparison-by-fiber-rearrangement)
· [Tapered shell and previous near-one composition (TG3–TG6)](THREE_CELL_NEAR_ONE_TAPERED_SHELL.md)
· [Area alignment and physical patches (AA1–AA2)](THREE_CELL_NEAR_ONE_AREA_ALIGNMENT.md)
· [Short chart (SP1)](THREE_CELL_NEAR_ONE_SHORT_PHYSICAL_CHART.md)
· [Continuation and phase density (JD1, JD6)](THREE_CELL_NEAR_ONE_BOUNDED_JUNCTION.md)
· [Exterior confinement (CF2, CF5)](THREE_CELL_NEAR_ONE_EFFECTIVE_EXTERIOR.md)
· [Uniform repair (UR1)](THREE_CELL_NEAR_ONE_UNIFORM_VOLUME_REPAIR.md)
· [Euclidean pinning (QJ6)](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md)
· [Pose-relative fit after BW3](THREE_CELL_NEAR_ONE_AFFINE_TORQUE.md)
· [Final relative comparison (R23)](THREE_CELL_NEAR_ONE_EXPLICIT_BINARY_COMPARISON.md)
