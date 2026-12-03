# Explicit relative comparison from the binary graph identity

Use the balanced stationary fitted chart and its clipping in (R7) and (R17), with cutoff radius \(R=9\), aperture \(1/16\) for exterior confinement, and angle cutoff derivative at most \(8/(5R)\). Retain the exact signed-strip representation through tangential radius one and the coarse distance \(\gamma_2(A\ne T)\le10^{-8}\) in the selected rotation gauge. Put \(e=\sqrt{2(1-\rho)}\), \(\delta=\max(|p|,\operatorname{Lip}(h_C))\), and use \(H,\Lambda\) for the annular height and slope bounds in (R17). Then
\[
 e\le10^{-4},\qquad \delta\le\frac{64}{10^{10}},
 \qquad H,\Lambda\le10^{-4}
 \quad\Longrightarrow\quad
 N_\rho(A)-N_\rho(T)\ge\frac{E_C+E_O}{512}.
 \tag{R23}
\]
The post-gauge tolerance and annular tolerance in this conditional comparison are explicit. The noise bound is \(\rho\ge1-5\cdot10^{-9}\). The chart and confinement hypotheses still apply. In particular (R23) alone does not extend an unrestricted correlation interval.
[Chart, exterior reserves, and anchoring conventions (R17)–(R22)](THREE_CELL_NEAR_ONE_WIDE_CHART.md)
· [Core and exterior energies (R7)](THREE_CELL_NEAR_ONE_EXACT.md)

## The core estimate with explicit constants

Write \(P=|p|\), \(L=\operatorname{Lip}(h_C)\), \(\sigma=e a\), and \(a^2=(1+\rho)/2\). For this estimate assume \(P,L\le\delta\le10^{-8}\). The clipped heights \(h_k\) start at zero and are constant after \(R_c=27\), so their absolute values are at most \(27\delta\). Extend them by zero to the negative half-line. Put
\[
 \mathcal D=e^{-1}\sum_k\mathcal D_\rho(h_k^0),\qquad
 G=e(P^2+\|h_C\|_\nu^2),\qquad
 Z=e^{-1}\sum_k\int_0^\infty e^{-r^2/(16e^2)}h_k(r)^2\,dr.
\]
Use the exact splitting preceding (R18), with the binary graph, spectator score, different-ray interaction, and translated reference terms. The quadratic parts sum to \(\rho\mathfrak q_\rho(f_C)\). We bound the possible loss beyond their quadratics by
\[
 \delta\left(9\mathcal D+27G+\tfrac14 Z\right).
 \tag{R24}
\]

### The binary rectangle

Let \(p_\rho\) denote the two-point scalar Gaussian density. In shifted tangential coordinates the factor due to \(p_\tau\) is
\[
 \exp[-(p_\tau(s+t)+p_\tau^2)/(1+\rho)].
\]
On pairs with different heights \(|s+t|\le2R_c+|s-t|\), and
\(|p_\tau(s-t)|\le eP/2+(P/(2e))(s-t)^2\).
The normal rectangle lies at absolute normal height at most \(P+27\delta\) and its difference coordinate has length at most \(L|s-t|\). Set
\[
 b=2L^2+2eP,\qquad
 \rho'=1-\frac{1-\rho}{1+b}.
\]
In the ratio \(p_\rho/p_{\rho'}\) the difference exponent gains
\(b(s-t)^2/(2e^2)\). The midpoint exponent loses at most
\(.032e^2 b(s+t)^2\). Use
\((s+t)^2\le8R_c^2+2(s-t)^2\). The gained coefficient absorbs both this extra difference contribution and the two difference contributions above, since
\[
 \frac b{2e^2}\ge\frac{L^2}{2e^2}
                      +\frac{.251P}{e}+.064e^2b .
\]
The density normalization ratio is at least \((1+b)^{-1/2}\).
The comparison \(\mathcal D_{\rho'}\ge\mathcal D_\rho/(1+b)\) follows on the scalar Hermite degrees from the finite geometric sum. Consequently the positive rectangle term is at least
\[
 2p_\rho(0,0)(1+b)^{-3/2}e^{-K}
       \mathcal D_\rho(h^0),
\quad
 K=.501(P+27\delta)^2+27.1P+.501P^2+.251eP
                   +.26e^2bR_c^2 .
\]
Use \(1-(1+b)^{-3/2}e^{-K}\le K+3b/2\le27.2\delta+400\delta^2\) and \(2p_\rho(0,0)\le .32/e\). Over the three rays the loss is at most \(9\delta\mathcal D\).

### The binary diagonal

Use \(G_\rho'(b_0)=-4\phi(b_0)[\Phi((1-\rho)b_0/\sigma)-1/2]\), as in (R18). For \(|b_0|\le28\delta\), its error beyond its linear term has absolute value at most \(.161e|b_0|^3\). This follows by using \(1-e^{-x^2/2}\le x^2/2\) both in \(\phi\) and under the integral for \(\Phi\). Thus the error in replacing \(G_\rho(p_n+h)-G_\rho(p_n)\) by its quadratic is at most
\[
 .161e(P+27\delta)^2(P|h|+h^2/2).
\]
On \([0,R_c]\) the shifted marginal density differs relatively from the unshifted density by at most \(30P\). On \([R_c,\infty)\) the same bound holds for the integrated tail ratio by \(\phi(x)/\overline\Phi(x)\le x+1\) at \(x\ge1\). This applies to both \(|h|\) and \(h^2\) because the height is constant on the tail.

The diagonal quadratic coefficient has absolute value at most \(.16e\). Hence its shift cost is at most
\[
 4.8eP\sum_k\int(h_k^2+2P|h_k|)\,d\gamma_1
 \le 4.8\delta\left(\frac1{\phi(0)}
             +\sqrt{\frac{3}{2\phi(0)}}\right) G .
\]
Here \(\int_0^\infty |h|d\gamma_1\le\|h\|_{\gamma_1}/\sqrt2\) and \(\nu=\phi(0)\gamma_1\) on this half-line. Use the same estimate, with the additional factor \(1+30P\), for the cubic derivative error. Together the binary diagonal costs at most \(23\delta G\).

### The spectator score

Put \(E(r)=\exp(-r^2/(9e^2))\). In the conditional Gaussian derivative formula for \(D_0=T_\rho d_k^0\), the spectator event forces the radial innovation to be at most the negative of a threshold bounded below by \((.999r/e-.001)_+\). Gaussian Cauchy–Schwarz, applied to the product of the radial and normal Hermites, gives at the translated radial argument
\[
 |\partial_r^j\partial_t^\ell D_0|\le
  \frac{1.001\sqrt{j!\ell!}}{e^{j+\ell}}E(r).
\]
Indeed \((.999x-.001)_+^2/4\ge (.999)^2 x^2/8-10^{-6}/4\). This estimate also holds between the two radial arguments in (R18). Use oddness in the normal coordinate, and \(b_p=(1-\rho)/\rho\le .501e^2\), to expand
\[
 D_p(r,t)=\partial_tD_0(r,0)(t-b_p p_n)+\mathcal R,\qquad
 |\mathcal R|\le E(r)\left[
    .502P(|t|+.501e^2P)
       +.41e^{-3}(|t|+.501e^2P)^3\right].
\]
The two terms are the mixed radial derivative error and the third-order normal error. The marginal density on the strip is at most \(\phi(0)^2\). Its absolute error from \(\phi(r)\phi(0)\) is at most
\(\phi(0)^2(Pr+400\delta^2)\), by the exponent difference and \(|t|+P\le28\delta\).

For summation over the three strips, weighted Cauchy–Schwarz gives
\[
 \sum_k\int E|h_k|\le4e\sqrt Z,\qquad
 \sum_k\int rE|h_k|\le6e^2\sqrt Z,
 \qquad
 \sum_k\int r^j E h_k^2\le
 \begin{cases}
 eZ,&j=0,\\
 2e^2Z,&j=1,\\
 8e^3Z,&j=2.
 \end{cases}
\]
The first two bounds use \(2/9-1/16=23/144\) in the Gaussian integrals. The last two use the suprema of \(x\) and \(x^2\) against \(\exp(-7x^2/144)\). Integrate the displayed error in the normal variable, use \((u+v)^3\le4(u^3+v^3)\) and \(|h_k|\le Lr\), and then use \(2\sqrt{GZ}\le G+Z\). Including the factor two in the spectator term of the exact splitting, the possible loss is bounded by
\[
                   (3eP+200\delta^2)(G+Z).
\]
For example, the quadratic-in-height contributions from the Taylor error and the marginal replacement are at most
\((.081eP+1.05L^2+.321eP+64.2\delta^2)Z\).
The linear-in-height terms are bounded by the same Cauchy–Schwarz estimates after using \(\sqrt e\,P\le\sqrt G\).

### Different rays and the translated reference

For different rays let \(x=\sqrt{r^2+s^2}/e\). Along the normal strips, the difference vector of the two points in noise units has length at least \((1-\sqrt2L)x\). Its logarithmic density derivative under interpolation of the perturbation has size at most \((\sqrt3+2L)Lx^2\). The midpoint derivative has size at most \(2P^2+eP x+(L/2)e^2x^2\), using \(|(r\tau_i+s\tau_j)/2|\le\sqrt{r^2+s^2}/2\) and \(a^{-2}\le1.001\). The joint planar density itself is at most \(.026e^{-2}\exp(-.49x^2)\). Absorb the polynomial factors using
\(\sup x^2 e^{-.24x^2}<1.54\) and \(\sup x e^{-.24x^2}<.88\). The kernel difference from the two unshifted rays is bounded by
\[
 .026e^{-2}\exp(-x^2/4)(2.7L+eP+2P^2).
\]
Integration in the two normal coordinates costs their strip lengths. The weighted estimate
\(\int_0^\infty e^{-r^2/(4e^2)}|h_k|\,dr
 \le e\sqrt{Z_k}\sqrt{\int_0^\infty e^{-7x^2/16}\,dx}\),
and \(\sum_{k\ne j}\sqrt{Z_kZ_j}\le2Z\), bound the entire ordered cross-strip loss by \(.19\delta Z\). The absolute label factor for distinct rays equals one.

For the translated reference, expand the independent midpoint density along the translation. A third directional derivative in direction \(p\) is bounded by \(12a^{-3}P^3\phi_{\sqrt2a,2}\), since \((x^3+3x)e^{-x^2/4}<6\). For each displacement \(ez\) the differing-label midpoint set is in three strips of widths at most \(e|z|\). Each strip of width \(w\) has \(\phi_{\sqrt2a,2}\)-mass at most \(w/(2\sqrt\pi a)\). Use \(\mathbb E|z|\le\sqrt2\) and Taylor's factor \(1/6\). The resulting remainder is at most \(3eP^3\le3\delta G\).
Combining the four bounds, \(e\le10^{-4}\) and \(\delta\le10^{-8}\) give (R24).

## Pressure, localization, and the final budget

Use the midpoint pressure bound (R21) and the two-probe anchoring estimate (R22). With \(R=9\), \(e\le10^{-4}\), and \(\delta\le10^{-8}\), their scalar coefficients imply
\[
 G+Z\le700900E_C+2\cdot10^{-10}E_O .
\]
For this estimate use
\(\tau_R\le \phi(R)(R+2+2/R)/R^2\).
Every term containing \(\exp(-c/e^2)\) is bounded with \(720e^{12}/c^6\) in the anchoring coefficients. For the displacement alone, the proof of (R16) gives
\(e|a_h+q|^2\le44e\|f_C\|_\nu^2+24D_+\), with
\(q_k=p\cdot n_k\), \(|q|^2=3P^2/2\), and \(D_+\le600E_+\).
Using \(\|h_C\|_\nu^2\le2\|f_C\|_\nu^2+3\phi(0)P^2/2\) gives
\(G\le31000 E_C+3e|a_h|^2\).
Insert the triple-tie bound for \(|a_h|^2\) in (R22) and the pressure
bound (R21), use the preceding bound on \(G+Z\), and absorb the coefficient
on \(G\). This gives \(G\le31001E_C+10^{-14}E_O\).

Keep the three coefficients of the row conversion (R4). The reflected energies cost at most \(2E/3\), since \(K_+\ge1.5N\) and \(K_-\ge1.5D\). Also \((1-\rho)c_\rho\le.2e\). The reflected kernel has row \(c_\rho\Phi(-\rho r/\sigma)\), while \(\nu\le\phi(0)^2\,dr\) and \(\Phi(-\rho r/\sigma)\le\tfrac12 e^{-r^2/(16e^2)}\). Thus its absolute quadratic form costs at most \(\phi(0)^3 Z/(2a)<.032 Z\). These estimates sum over the orthogonal standard and sign components. The conversion factor in (R4) is at most \(2\pi\), so
\[
  \mathcal D\le4.19 E_C+1.26G+.202Z.
\]
It follows that (R24) costs at most
\[
 \delta\bigl(37.71E_C+2.068(G+Z)+36.272G\bigr).
\]

All other parts of the radius-nine comparison use independent errors. The annular density and diagonal errors cost at most \(2400(H^2+\Lambda^2)+.9H^2\) in both coefficients. The quadratic partition of unity costs \(1.03/R^2\) in the core coefficient and \(2.6/R^2\) in the exterior squared merge profile coefficient. The estimates for these costs still hold at \(H,\Lambda\le10^{-4}\). In particular \(|\Phi(u)-1/2|\ge.9999\phi(0)|u|\) for \(|u|\le10^{-4}\), and the shifted tangential density ratio on the transition is below \(1.0001\). The separated-pair and off-window errors use the same geometric separation as (R17), since \(H<R/80\). The nonlinear volume error remains \(1250\delta^2G\), and the exterior linearized volume error remains \(840\overline\Phi(R)E_O\).

The directed ledger retains separate coefficients \(.00245,.05065,.9799,1/450\) for the exterior profile energy, the squared merge profiles, the sorting and third-label terms, and the regret term. Only the squared merge profiles incur the exterior quadratic cutoff. The smallest exterior coefficient after this cutoff is \(1/450\). At the stated parameters the remaining core coefficient exceeds \(0.00201254\), and the remaining exterior coefficient exceeds \(0.00217421\). Both exceed \(1/512\). The positive root of the core scalar budget at these noise and annular bounds is between \(6.42308\cdot10^{-9}\) and \(6.42309\cdot10^{-9}\). The theorem uses the smaller rational tolerance above. This proves (R23).
[Independent annular, volume, and separation estimates](THREE_CELL_NEAR_ONE_RELATIVE_ERROR_BUDGET.md)
· [Radius-nine cutoff and exterior coefficients](THREE_CELL_NEAR_ONE_WIDE_CHART.md#small-exterior-radius)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_explicit_binary_comparison.py
~~~

[Directed scalar ledger](check_three_cell_explicit_binary_comparison.py)
