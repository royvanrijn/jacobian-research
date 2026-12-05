# An explicit local obstruction to the joint two-mode extraction

At each \(199/200\le r<1\) there are balanced radial width profiles arbitrarily near \((1/3,1/3,1/3)\) for which the following upper comparison is strictly above the simplex. Extract any two nonnegative harmonics \(P(z)=\lambda z+\mu(2z^2-1)\), with \(P^{\prime}(z)\le a e^{az}\) for \(-1\le z\le1\). Optimize the extracted interaction jointly over the same ordinary coloring at every radius, and independently align the monotone remainder. The coefficients may depend measurably on the radial pair and the profile. The upper comparison may also relax the joint optimization. This conclusion concerns this upper comparison. The actual partitions used in the proof have negative local gain by (LO1)–(LO3).

Use \(d=1-r^2\), \(d\nu(t)=e^{-t}dt\), \(W=d^{-1}e^{-r^2(t+s)/d}\), and \(a=2r\sqrt{ts}/d\). Fix a centered unit label vector \(v\), and write \(z(t)=\epsilon v h_M(t)\) for the bounded balanced truncation of \(h(t)=t^{-1/2}-\sqrt\pi\) from (LO1). Choose the same cyclic order at all radii and the zero-sum endpoint shift gauge. In turns the three endpoint shifts \(s_i(t)\) solve \(s_i(t)-s_{i-1}(t)=z_i(t)\), \(\sum_i s_i(t)=0\). For small enough \(|\epsilon|\) the widths are all positive, so this gives an ordinary cyclic sequence of three consecutive arcs at every radius. Let \(c_i=(s_i+s_{i-1})/2\) be the corresponding center shifts. As in (LO1),
\[
 \sum_i(c_i(t)-c_i(s))^2=\frac{\epsilon^2}{12}(h_M(t)-h_M(s))^2.
\]
For either of the first two harmonics the loss of this coherent pairing relative to independent alignment, for label \(i\), is
\[
 \frac{\sin(m\pi p_i(t))\sin(m\pi p_i(s))}{m^2\pi^2}
 \big[1-\cos(2m\pi(c_i(t)-c_i(s)))\big],\qquad m=1,2.
\]
In both harmonics the sum over labels has quadratic coefficient \((h_M(t)-h_M(s))^2/8\). The two statements use the same centers at every radius. Since the joint optimizer can use this one ordinary partition, the sum of its losses is an upper bound on the loss deducted by the extracted comparison.

At \(z=1/4\) the derivative condition gives \(\lambda+\mu\le a e^{a/4}\). The cosine expansion is uniform in the measurable coefficients after weighting by this upper bound. In fact the width amplitudes are bounded and \(1-\cos u\le u^2/2\), so the amplitude-normalized integrand is dominated at each fixed rate and \(M\) by a constant times \(W a e^{a/4}\), which is integrable. Thus the limsup of the deducted loss divided by \(\epsilon^2\), even with coefficient choices depending on \(\epsilon\), is at most
\[
 \frac18\iint W a e^{a/4}(h_M(t)-h_M(s))^2\,d\nu(t)d\nu(s).
\]
For the limit \(M\to\infty\), the differences of the clipped \(h_M\) are bounded in magnitude by the differences of \(h\). Hence dominated convergence applies to this loss, as well as to the aligned form by the calculation in (LO1). In the loss substitute \(t=dx^2\), \(s=dy^2\). The constants in \(h\) cancel, and the factor \(x^2y^2(1/x-1/y)^2\) becomes \((x-y)^2\). The limiting upper loss is
\[
 L(r)=r\iint_{(0,\infty)^2}(x-y)^2 e^{-x^2-y^2+(r/2)xy}\,dx\,dy
     =r[Z(r/4)-(1-r/4)Z^{\prime}(r/4)],
\]
where \(Z\) is the quadrant integral from (LO2). The identity uses \(\iint(x^2+y^2)e^{-x^2-y^2+2qxy}=Z(q)+qZ^{\prime}(q)\), by integrating the divergences of \(x\) and \(y\) times the Gaussian integrand, and \(Z^{\prime}(q)=\iint2xy e^{-x^2-y^2+2qxy}\). The integral shows \(L(r)\le L(1)\). The directed checker bounds \(L(1)<.35332\), \(H_{199/200}(h)>.35806\), and verifies that the aligned coefficient \(H_r(h)\) increases for these rates. Thus the singular-direction gap exceeds \(.00474\). For each fixed rate, a sufficiently large bounded truncation preserves a positive coefficient. Sending \(\epsilon\) to zero proves the claim without any assertion about the sign of the actual noise stability under the full kernel beyond the existing local comparison.

[Aligned singular direction and coherent arc shifts (LO1)–(LO3)](THREE_CELL_LOCAL_ALIGNED_OBSTRUCTION.md)
· [Optimized two-mode extraction (GAC21)](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md)
· [Qualitative obstruction for every fixed polynomial degree (FM4)](THREE_CELL_HIGH_RATE_ANGULAR_MODE_OBSTRUCTION.md)
