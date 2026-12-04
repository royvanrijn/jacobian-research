# Fixed balanced transplants can reverse at arbitrarily close correlations

For every \(0<a<r<1\), there exist ordinary balanced planar partitions \(A,B\) and a disk \(B_R\) such that \(B=T\) inside \(B_R\), \(B=A\) outside \(B_R\), and
\[
                        S_a(B)>S_a(A),\qquad S_r(B)<S_r(A).
                                                               \tag{FT1}
\]
Here \(T\) is the centered regular simplex. Both partitions have exactly equal widths on every circle. Thus the same finite, balanced simplex transplant can improve an input at a known optimal anchor and lower its stability at any prescribed higher correlation, even when the two correlations are arbitrarily close. The example uses twists of the simplex. A transfer argument restricted to actual maximizers must use additional information such as the winner equations.

## A change in the radial orientation response

Fix \(\psi\in(0,2\pi/3)\), for instance \(\psi=\pi/3\). On each circle let \(B\) use the simplex cuts with angle zero for \(t<R\) and angle \(\psi\) for \(t>R\). Let \(u\) be a bounded real function supported in \((0,R)\), to be chosen, and obtain \(A_\varepsilon\) by rotating each interior circle by \(\varepsilon u(t)\) while leaving the exterior unchanged. Each slice remains an ordinary equal-width partition, so every label retains mass \(1/3\) and replacing the inside of \(A_\varepsilon\) by \(T\) gives exactly \(B\).

Let \(J_\kappa(\vartheta)\) be the total agreement of two three-sector equal-width angular profiles with relative rotation \(\vartheta\), under conditional angular noise density \(k_\kappa=e^{\kappa\cos\theta}/I_0(\kappa)\) relative to circular probability measure. Let \(d\mu(t)=t e^{-t^2/2}\,dt\). For a correlation \(s\), use \(V_s(t,dz)\) for the conditional source-radius law given that the observed radius is \(t\), and define
\[
 f_s(t)=\int_{z>R}-J'_{s t z/(1-s^2)}(\psi)\,V_s(t,dz),
                               \qquad t\ge0 .
\]
The angular pairing is even in relative rotation and strictly decreases for \(0<\vartheta<\pi\). This follows by convolving the sum of the three deterministic matched sector overlaps with the strictly radially decreasing circular kernel. Thus \(f_s(t)>0\) for \(t>0\). Pairs of two interior circles have zero first derivative at \(\varepsilon=0\) because their relative angle is then zero. For an interior–exterior pair the relative angle is \(-\psi+\varepsilon u(t)\), so differentiation gives
\[
            \left.\frac{d}{d\varepsilon} S_s(A_\varepsilon)
              \right|_{\varepsilon=0}=2\int_0^R u(t)f_s(t)\,d\mu(t).
                                                               \tag{FT2}
\]
One may use the deterministic overlap derivative, which is bounded on the circle, to justify differentiation under the integrals for bounded \(u\).
[Strict angular alignment and conditional kernels](THREE_CELL_RADIAL_UNTWISTING.md#alignment-on-a-pair-of-circles)

The two functions \(f_a,f_r\) are not proportional on \((0,R)\) for a sufficiently small positive \(R\). First, each \(f_s\) is real analytic in \(t>0\). In fact \(I_0\) cancels between \(V_s\) and \(J'_\kappa\), after writing \(J_\kappa\) as the convolution of the deterministic overlap with \(k_\kappa\). The resulting source integral has Gaussian factor \(z\exp[-(z^2+s^2t^2)/(2(1-s^2))]\) times an angular integral of \(\exp[(stz/(1-s^2))\cos\vartheta]\) against a bounded overlap derivative. The integral is analytic on complex compact sets by the Gaussian bound in \(z\). Second, for fixed \(\psi\in(0,2\pi/3)\) the deterministic overlap derivative is \(-3/(2\pi)\) in a neighborhood of \(\psi\). Conditional on a radius \(t\) tending to infinity, the source radius \(|s t e_1+\sqrt{1-s^2}Z|\) tends to infinity in probability. The angular kernel therefore tends to a point mass and
\[
                              \lim_{t\to\infty}f_s(t)=3/(2\pi).
\]
Proportionality on \((0,R)\) would therefore imply identical \(f_a,f_r\) by analyticity.

To see they differ, the first Fourier coefficient of the deterministic overlap is \(3\sin^2(\pi/3)/\pi^2=9/(4\pi^2)\). The normalized kernel has \(I_1(\kappa)/I_0(\kappa)=\kappa/2+O(\kappa^3)\) near zero and higher coefficients of order at least \(\kappa^2\). Consequently
\[
  f_s'(0)=\frac{9\sin\psi}{4\pi^2}\,
          \frac{s}{\sqrt{1-s^2}}
          \int_{R/\sqrt{1-s^2}}^\infty v^2e^{-v^2/2}\,dv.
\]
Here \(V_s(0,dz)\) has Rayleigh density \(z e^{-z^2/(2(1-s^2))}/(1-s^2)\). The formula also follows by differentiating the analytic integral at zero. As \(R\downarrow0\) the last integral tends to the same positive constant for \(s=a,r\). The prefactor \(s/\sqrt{1-s^2}\) strictly increases with \(s\), so the derivatives differ for sufficiently small \(R\).

Choose two disjoint interior intervals \(I,J\) with the averages \(\int_I f_r/\int_I f_a\) and \(\int_J f_r/\int_J f_a\) distinct, with all integrals taken against \(\mu\). This is possible by continuity and nonproportionality. Order the intervals so that the first ratio is larger. Then a bounded linear combination of their indicators has \(\int u f_a\,d\mu<0<\int u f_r\,d\mu\). Equation (FT2) implies (FT1) for all sufficiently small \(\varepsilon>0\) with this same \(u\). The construction is at fixed positive correlations and has no near-one or small-correlation limit hypothesis.

## A sufficient transfer condition for a fixed competitor

For any two fixed balanced ordinary partitions \(A,B\) in the plane, set \(g(x,y)=1_{\{B(x)=B(y)\}}-1_{\{A(x)=A(y)\}}\), \(\Delta_s=S_s(B)-S_s(A)\), and let \(d\nu_\pm=1_{\{g=\pm1\}}M_a\,d\gamma_2(x)d\gamma_2(y)\). The exact likelihood ratio is
\[
 L_{a,s}=\frac{M_s}{M_a}
     =\frac{1-a^2}{1-s^2}\exp\left[
       \left(\frac{s}{1-s^2}-\frac{a}{1-a^2}\right)
       \left(x\cdot y-\frac{a+s}{2(1+as)}(|x|^2+|y|^2)\right)\right].
\]
For \(s>a\) and any \(C>0\),
\[
 \Delta_s\ge C\Delta_a
        -\int(C-L_{a,s})_+\,d\nu_+
        -\int(L_{a,s}-C)_+\,d\nu_- .                         \tag{FT3}
\]
This follows by splitting \(L_{a,s}\) at \(C\) in its signed integral. It tests a fixed competitor using only the gain and loss pair supports and the two measurable crossing penalties.

There is also a band-wide matching formulation. Set \(V_\alpha(x,y)=x\cdot y-\alpha(|x|^2+|y|^2)\) and \(\alpha_s=(a+s)/(2(1+as))\). If \(\Delta_a>0\) and the loss measure \(\nu_-\) can be coupled to a submeasure of \(\nu_+\) with both \(V_{\alpha_a}\) and \(V_{\alpha_b}\) no larger at a loss pair than at its matched gain pair, then \(\Delta_s>0\) for every \(s\in[a,b]\). Indeed \(V_{\alpha_s}\) interpolates linearly between these two observables, so every matched loss can be paid by the gain at every rate. The unused gain mass has strictly positive likelihood. This gives a sufficient correlation-independent geometric test for an upper contact. Equation (FT1) shows why the geometric matching hypothesis matters.

## A balanced phase exchange that improves at every rate

Suppose an ordinary planar partition has one contiguous arc per label on almost every circle, with all widths positive. Divide the radii measurably into sets \(E,F\) of positive radial measure. Suppose the center angle of each matched label at \(s\in F\) minus its center angle at \(t\in E\) has a common direction and, in that direction, a representative in \([\eta,\pi-\eta]\) for some \(\eta>0\), for almost every cross pair. Rotate all the circles in \(F\) backwards through a fixed angle \(\zeta\in(0,\eta)\). This exactly preserves the three radial width profiles and all three total Gaussian masses. The same ordinary competitor has strictly greater stability for every positive correlation.

Indeed the angular pairing of two fixed arc widths under \(k_\kappa\) is strictly decreasing with their center separation on \((0,\pi)\) whenever both arcs are nonempty and proper. The deterministic overlap as a function of distance is even and nonincreasing, and strictly changes on a nonempty interval. Its Gaussian angular smoothing is strictly decreasing by the layer-cake representation over centered arcs and the strict decrease of \(k_\kappa\) on the half-circle. On a cross pair the finite rotation decreases the center separation of each matched label by \(\zeta\). Within either radial group every relative orientation is unchanged. The joint radial density is strictly positive, proving a strict gain at every correlation.
[Angular alignment for matched arc overlaps](THREE_CELL_RADIAL_UNTWISTING.md#alignment-on-a-pair-of-circles)

For example, consider consecutive arcs of the same cyclic label order and widths \(p_i(t)\) within \(\epsilon\) of \(1/3\), using phase \(\theta(t)\) at the first boundary. The offsets of the three centers from this phase are \(\pi p_1\), \(2\pi p_1+\pi p_2\), and \(2\pi-\pi p_3\). For any pair of slices the changes in the first and last offsets are at most \(2\pi\epsilon\) and in the middle offset at most \(4\pi\epsilon\), since the width sums equal one. Thus if \(\theta(s)-\theta(t)\) for \(s\in F,t\in E\) has representatives in \([\lambda,\pi-\lambda]\) with \(4\pi\epsilon<\lambda\), the criterion holds with \(\eta=\lambda-4\pi\epsilon\). The width condition permits unequal widths, with the common sign of all matched center displacements enforced by the phase separation.
