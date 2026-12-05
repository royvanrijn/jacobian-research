# Adverse-profile transfer between the D875 and D900 moments

For a balanced width profile \(p\), write \(z=p-(1,1,1)/3\) and
let \(\beta_{875},\beta_{900}\) be the moments of \(z\) against the
two fixed physical probes from the sharp diagonal comparison. If a
nonconstant profile has nonnegative aligned-arc gain at some rate on
one of the indicated closed bands, then \(\beta_{900}\ne0\) and the
following bounds hold. Both probes stay fixed as the rate varies.

| Band | Sharp-row upper coefficient \(c\) with D900 and \(\tau=.64\) | Lower and upper bounds on \(\lVert\beta_{875}\rVert/\lVert\beta_{900}\rVert\) | Upper bound on \(\lVert\beta_{875}-.94\beta_{900}\rVert/\lVert\beta_{900}\rVert\) |
| --- | ---: | ---: | ---: |
| \([.884,.886]\) | .89392 | .72047, 1.17015 | .23015 |
| \([.884,.888]\) | .89891 | .70692, 1.17674 | .23673 |
| \([.884,.890]\) | .90399 | .69131, 1.18396 | .24869 |

The eligibility condition concerns the aligned-arc envelope itself and
allows all balanced measurable width profiles.
[Sharp diagonal upper bound](THREE_CELL_SHARP_ANGULAR_DIAGONAL.md)
· [Fixed D875 moment](THREE_CELL_D875_EXTERIOR_0881.md)

## Shared ordinary-balance Gram

Fix the left endpoint \(\ell=.884\) and right endpoint \(u\). Let \(D_\ell\)
be the sharp lower row and put \(J=\int D_\ell|z|^2\,d\nu\). For \(j=1,\ldots,48\)
let \(\Psi_j=u^j L_j\) and write
\(h_i=(\langle \Psi_j,z_i\rangle_\nu)_j\). Let \(G\) be the centered Gram
of \(\Psi\) in the reciprocal row weight \(D_\ell^{-1}d\nu\). The centering
uses ordinary Gaussian balance. For \(G\succ0\), the Hilbert-space
projection inequality gives
\[
  \sum_i h_i^{\mathsf T}G^{-1}h_i\le J.
\]
At every rate of the band, the radial energy is bounded by
\(\sum_i|h_i|^2+\varepsilon J\), where the directed radial tail verifies
the same \(\varepsilon\) throughout. The diagonal comparison subtracts
\(J\) and permits dropping its nonnegative phase-variance term. Thus
nonnegative gain requires
\[
  \sum_i h_i^{\mathsf T} M h_i\ge0,
  \qquad M=I-(1-\varepsilon)G^{-1}.
\]
This is a condition on the common Laguerre moment vectors. It retains
the full Gram instead of separately bounding the variance of a
projected probe.

Let \(a,b\) be the coefficient columns of the two physical probes in
this same upper-rate Laguerre basis. Then the label components of the
actual moments are \(a^{\mathsf T}h_i\) and \(b^{\mathsf T}h_i\).
The checker verifies the three positive matrix bounds
\[
\begin{aligned}
 aa^{\mathsf T}-c_lbb^{\mathsf T}-\mu_l M&\succ0,\\
 bb^{\mathsf T}-c_uaa^{\mathsf T}-\mu_u M&\succ0,\\
 bb^{\mathsf T}-c_e(a-.94b)(a-.94b)^{\mathsf T}-\mu_e M&\succ0
\end{aligned}
\]
with positive rational multipliers. Testing each on every \(h_i\) and
adding proves the bounds \(c_l\le|\beta_{875}|^2/|\beta_{900}|^2\le
1/c_u\) and the ellipse bound with squared radius \(1/c_e\).
The same checker verifies the radial upper estimate
\(B_r(p)-S_r(T)\le .64|\beta_{900}|^2-(1-c)J\). In particular zero
D900 moment cannot be adverse for nonconstant widths.

The ellipse retains label orientation as well as norm. For example
on the largest band the angle between the two nonzero moment vectors
is less than \(16^\circ\). It provides a way to transfer ordered
moment-cell comparisons across the change of probe. By itself it
supplies no sign for a nonzero moment. A complete comparison must also
cover the D900 moments that remain feasible under the transferred
constraints.

[Directed checker](check_three_cell_d875_d900_adverse_overlap.py)

## Sharper transfer using the signed aligned-pair comparison

The same two physical moments satisfy the stronger bounds below.
The radial cost in this table uses the **AP4 row**
\(\mathscr W_\ell=D_\ell+R_{\xi,\ell}\), not \(D_\ell\) alone.
With \(J_\xi=\int\mathscr W_\ell|z|^2\,d\nu\), the D900 compression gives
\[
  B_r(p)-S_r(T)\le \tfrac34|\beta_{900}|^2-(1-c)J_\xi .
\]

| Band | AP4 upper coefficient \(c\) | Lower and upper bounds on \(\lVert\beta_{875}\rVert/\lVert\beta_{900}\rVert\) | Upper bound on \(\lVert\beta_{875}-.94\beta_{900}\rVert/\lVert\beta_{900}\rVert\) |
| --- | ---: | ---: | ---: |
| \([.884,.886]\) | .87831 | .79524, 1.15325 | .21325 |
| \([.884,.888]\) | .88615 | .78701, 1.16165 | .22164 |
| \([.884,.890]\) | .89412 | .77771, 1.17103 | .23102 |

Use the AP4 finite basis of 48 radial Laguerres and 48 associated
Laguerre functions with the extra \(\sqrt t\) factor. Both are
scaled at the upper rate. Let \(G\) be their shared reciprocal-weight
Gram, centered using ordinary balance, and let \(E\) be the signed
finite energy from AP4. With \(h_i\) the moments in this basis, the
AP4 comparison and its directed tail give
\[
 B_r(p)-S_r(T)\le
 \sum_i h_i^{\mathsf T}E h_i-(1-\varepsilon)J_\xi,
 \qquad
 \sum_i h_i^{\mathsf T}G^{-1}h_i\le J_\xi .
\]
The lower rate bounds the negative even angular terms, while the
upper rate bounds the positive odd and radial terms. This fixes the
same \(E\) for the full band.

Let \(G=LL^{\mathsf T}\), and use \(\zeta_i=L^{-1}h_i\).
The adverse cone is
\(\sum_i\zeta_i^{\mathsf T}M_\xi\zeta_i\ge0\), where
\(M_\xi=L^{\mathsf T}EL-(1-\varepsilon)I\).
Pad each physical probe column with zeros in the associated
Laguerre coordinates and multiply it by \(L^{\mathsf T}\).
The three matrix tests from the ordinary diagonal comparison then
apply with these transformed probes and \(M_\xi\). The separate
radial bound follows from a positive matrix check on
\((c-\varepsilon)I-L^{\mathsf T}EL+\tfrac34 b b^{\mathsf T}\),
where \(b\) is the transformed D900 probe. The checker uses
directed Cholesky entries and checks every positive pivot.

For example, on \([.884,.890]\), an adverse profile with D900
moment norm above \(.02829\) lies in the D875 exterior region
\(\lVert\beta_{875}\rVert>.022\) of the left endpoint proof.
The interval comparison still needs an appropriate right
comparison on these profiles and a cover of the smaller moments.

[AP4 finite energy and tail](THREE_CELL_SHARP_ALIGNED_PAIR.md#directed-reduction-to-one-radial-probe)
· [Directed signed-pair checker](check_three_cell_ap4_d875_d900_overlap.py)
