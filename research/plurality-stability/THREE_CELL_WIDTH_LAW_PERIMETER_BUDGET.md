# A projected perimeter budget for joint width laws

Let \(A\) be an ordinary balanced planar three-cell Gaussian noise-stability maximizer at \(r\in(0,1)\). For physical radius \(R\), let \(p(R)\) be its three circular masses and let \(d\nu(R)=R e^{-R^2/2}\,dR\). On disjoint radial panels \(I_j=(a_j,b_j)\), let \(\mu_j\) be the law of \(p(R)\) conditional on \(R\in I_j\), \(V_j=\sum_i\operatorname{Var}_{\mu_j}(p_i)\), and let
\[
 c_j=\min_{a_j\le R\le b_j} R e^{-R^2/2},\qquad \ell_j=2c_j V_j.
\]
Use \(c_j=0\) at a panel abutting zero or infinity. The actual law satisfies
\[
 \sum_j\ell_j\le P_\gamma(A)<\sqrt{S'_r(A)}.                         \tag{WL1}
\]
If \(A\) is a right-contact maximizer, the last quantity is at most \(\sqrt{S'_r(T)}\). For any actual balanced maximizer, with no contact slope hypothesis,
\[
 S'_r(A)\le\frac23\sup_{n\ge1}n r^{n-1}.
                                                                         \tag{WL2}
\]
For \(r\le r_0<1\), this gives the uniform bound \(S'_r(A)\le 2/[3e r_0\log(1/r_0)]\) by continuous maximization at the endpoint \(r_0\).

For the rational width law in the [fixed-head .920 obstruction](THREE_CELL_D900_WIDTH_GRAPH_OBSTRUCTION_0920.md), exact directed evaluation gives
\[
 \sum_j\ell_j>4.99,\qquad
 \sum_{j:\,I_j\subset[.4,1.3]}\ell_j>3.16 .
\]
In particular this law cannot arise from any actual balanced maximizer at any \(0<r\le .99\), since (WL2) gives \(P_\gamma(A)<4.97\) on this whole band. Through .928 the latter bound is \(1.89\) for any actual balanced maximizer and \(1.105\) for right contacts. The condition concerns the panel laws of the widths, so it accommodates arbitrary reorderings of each prescribed law within its radial panel. This test does not apply to a profile merely having the same two global probe heads or the same panel means.

## Radial and angular coarea on the same panels

Use the planar interface measure \(d\nu_e=\phi_2\,d\mathcal H^1|_{\Sigma_e}\) and the profiles of the [polar perimeter formula](THREE_CELL_POLAR_PERIMETER_FLOW.md). On a compact annulus the circular masses are locally BV and Gaussian Gauss–Green gives
\[
 2\pi\,Dp_i
 =R_\#\bigl(R^{-1}e_R\cdot D1_{A_i}\bigr).
\]
Here \(R_\#\) denotes pushforward by the physical radius, and \(D1_{A_i}\) is the Euclidean distributional derivative. Taking total variation and summing gives the measure inequality
\[
 \frac12\sum_i R e^{-R^2/2}\,d|Dp_i|(R)
 \ \le\ R_\#\!\left(\sum_e|N_e\cdot e_R|\,d\nu_e\right).          \tag{WL3}
\]
Here \(N_e\) is the interface unit normal. Both labels adjacent to a regular wall count it once after the factor \(1/2\). Taking variation after pushforward permits cancellation in each label, so it gives a lower bound. This proof includes the singular part of \(Dp_i\), for example the contribution from a circular interface or a jump of the radial widths. It needs no absolute continuity of the profile.

For a real width \(p_i\in[0,1]\) on an open panel, \(2\sqrt{\operatorname{Var}_{\mu_j}(p_i)}\) is at most its essential oscillation, which is at most its total variation on the open panel. The variance bound follows by comparing with the midpoint of the essential range. Since the variance is at most \(1/4\), \(2\sqrt{\operatorname{Var}}\ge4\operatorname{Var}\). Thus the contribution of the right side of (WL3) on \(I_j\) is at least \(c_j\sum_i\sqrt{\operatorname{Var}_{\mu_j}(p_i)}\ge\ell_j\). The first inequality of (WL1) follows by summing disjoint panels. The strict perimeter estimate is [IB2](THREE_CELL_GLOBAL_INTERFACE_BOUNDS.md#global-matrix-bound-on-volume-flux). Each nonconstant Hermite derivative has multiplier \(n r^{n-1}\), which is nondecreasing in \(r\) for every integer \(n\ge1\). Their total weight is \(2/3\), yielding (WL2). The bound for \(r\le r_0\) uses the real optimizer \(n=1/\log(1/r_0)\) for \(n r_0^{n-1}\). The simplex derivative in the replay is the derivative of its standard exact stability formula.

One can retain angular perimeter on the same panels without charging it twice. With \(N(p)=0,2,3\) for one, two, or three positive entries, respectively, use
\[
 P_\gamma(A;\,a_j<|x|<b_j)
 \ge
 \sqrt{\ell_j^2+\left[
   \frac{\nu(I_j)}{2\pi b_j}\int N(p)\,d\mu_j(p)
 \right]^2}.                                                     \tag{WL4}
\]
Indeed \(|N_e\cdot e_\theta|\) projects the interfaces onto radii by coarea. A circular word with two labels has at least two jumps, while one with three has at least three. Multiplying by the radial Gaussian density gives the lower bound on the angular projected perimeter. The Euclidean norm of the pair of integrals of the two absolute normal components is at most the integral of the pointwise norm, by the triangle inequality. This gives (WL4), including arbitrary extra arcs. The angular term is taken as zero when \(b_j=\infty\).

## The same law controls signed weighted dilation probes

Write \(b_e(x)=x\cdot N_e(x)\), \(h(t)=(1-e^{-\kappa t})/(2t)\), \(\kappa=r^2/(1-r^2)\), and \(t=R^2/2\) as in the [weighted origin flux formulas](THREE_CELL_WEIGHTED_ORIGIN_FLUX_AND_INDEPENDENT_SHIFTS.md). For any \(v\) in the span of \(1,h\), let
\[
 \mathcal A_{v,v}=\sum_e\int a_e [v(t)b_e]^2\,d\nu_e.
\]
Here \(a_e\) is the positive normal score derivative. For the very same panel laws,
\[
 \mathcal A_{v,v}\ \ge\
   r\left(\sum_j\ell_j\inf_{R\in I_j}R|v(R^2/2)|\right)^2.      \tag{WL5}
\]
If the lower bound is nonzero, the inequality is strict. Indeed the sum in parentheses is at most \(\sum_e\int |v(t)b_e|\,d\nu_e\) by (WL3), and its square is at most \(\mathcal A_{v,v}\sum_e\int a_e^{-1}d\nu_e\). The last factor is strictly smaller than \(1/r\) by (IB1). The left hand side in (WL5) is the exact signed pair expectation (OF8). The ordinary dilation and the origin-weighted dilation use the same laws, slope and assignment as their signed pair tests. In particular
\[
 \mathcal A_{h,h} \le \frac{\kappa}{4}\,rS'_r(A).                \tag{WL6}
\]
To prove this notice that \(R^2h^2=(\kappa/2)(1-e^{-u})^2/u\), with \(u=\kappa R^2/2\). For \(u\ge0\), \(1-e^{-u}\le 2u/(2+u)\). For \(0\le u<2\), this follows from \(\log[(2+u)/(2-u)]\ge u\), whose derivative is equivalent to \(4/(4-u^2)\ge1\); for \(u\ge2\) it follows since the rational expression is at least one. Maximize \(4u/(2+u)^2\) to obtain the bound \(1/2\). Then integrate \(a_e(Rh)^2\) and use \(\sum_e\int a_e\,d\nu_e=rS'_r(A)\).

For the exact rational law, (WL5) yields \(\mathcal A_{1,1}>27.82\) and \(\mathcal A_{h,h}>12.13\) on the full band \([.892,.928]\), while (WL6) gives \(\mathcal A_{h,h}<5.10\) for every actual balanced maximizer there. The replay uses the left rate in \(\kappa\) to lower bound \(h\) and uses the right radius in each panel, since \(h\) decreases with \(R\) and increases with \(\kappa\). The upper bound uses the right rate in the nonnegative factors of (WL6) and in (WL2). This second contradiction ties the candidate width law to the same weighted dilation pair data as the origin flux, without requiring the right-contact derivative inequality.

## Reusable mean and price forms

For a width-law optimization, \(\sum_i\operatorname{Var}_{\mu_j}(p_i)=\int |p-q_j|^2\,d\mu_j-|\bar p_j-q_j|^2\), where \(\bar p_j\) is the panel mean and \(q_j\) is any fixed center. At fixed panel means \(q_j=\bar p_j\), the budget (WL1) becomes an affine constraint on the panel laws. A mean enclosure \(|\bar p_j-q_j|\le\delta_j\) also gives the necessary linear row
\[
   \sum_j2c_j\int |p-q_j|^2\,d\mu_j
      \le \sqrt{\overline{S'_r(A)}}+\sum_j2c_j\delta_j^2 .      \tag{WL7}
\]
Here \(\overline{S'_r(A)}\) is any available upper bound. This is compatible with a pointwise width support computation, using one nonnegative multiplier for the whole budget. A mean box also permits an affine secant overestimate of \(|\bar p_j|^2\), which gives a weaker affine row of the same kind. The upper direction on these mean-square terms is essential. The constraint cannot be imposed on a mathematical law independently at each radius without connecting the finite panels to the actual profile.

The radial projection also controls adjacent means. For a contiguous list of panels, take independent \(R_j\sim\nu|_{I_j}\). Their ordered neighboring intervals \([R_j,R_{j+1}]\) have disjoint interiors, and the total variation charges the endpoint change on each. Let \(c_{j,j+1}=\inf_{I_j\cup I_{j+1}}R e^{-R^2/2}\). Then (WL3) and Jensen give
\[
      \frac12\sum_j c_{j,j+1}|\bar p_{j+1}-\bar p_j|_1
             \le P_\gamma(A).                                  \tag{WL8}
\]
Almost surely no endpoint is an atom of a profile derivative, so the charge does not repeat an endpoint atom. The same proof with a weighted projection gives (WL8) with coefficient \(\inf_{I_j\cup I_{j+1}}R^2e^{-R^2/2}|v(R^2/2)|\) and right hand side \(\sqrt{\mathcal A_{v,v}/r}\). One can impose both the within-panel and adjacent constraints. Adding their left hand sides would use some of the same radial variation twice.

The exclusion is robust in measured panel laws. For the \(1\)-Wasserstein distance with \(\ell^1\) cost on the width simplex, the sum of variances changes by at most \(2W_1\) because it is \(\min_{q\in\Delta_3}\int|p-q|^2\,d\mu\) and the integrand is uniformly \(2\)-Lipschitz. Thus the rational law and every law whose weighted distance \(\sum_j4c_j W_1(\mu_j,\mu_j^{\rm rational})\) is at most \(.02\) violate (WL1) through .990. Through .928 the actual-maximizer exclusion permits a larger radius, for example \(3.10\). This is separate from the [angular variance extraction](THREE_CELL_ANGULAR_RADIAL_SPECTRAL_GAP.md), which treats the whole pricing relaxation mathematically rather than imposing geometric feasibility on the maximizing candidates.

## Second-order radial averaging for the full label assignment

Let \(f_i=1_{A_i}\), and on each panel \(I_j=(a_j,b_j)\) with \(0<a_j<b_j<\infty\) replace \(f_i(R,\theta)\) by its conditional radial mean for that same angle and panel. Denote the resulting assignment by \(\bar f\). Outside the selected panels set \(\bar f=f\), including both radial tails and any intervening unselected annuli. This preserves all ordinary Gaussian label masses and gives \(\bar f:\mathbb R^2\to\Delta_3\) pointwise. It keeps the common three-label angular assignment on each panel. Put
\[
 V_j^{\rm surf}=\sum_e\int_{\Sigma_e\cap\{R\in I_j\}}
                     |N_e\cdot e_R|\,d\nu_e,\qquad
 L_r=\frac{r}{\sqrt{2\pi(1-r^2)}}.
\]
Then
\[
 0\le S_r(f)-S_r(\bar f)
 \ \le\
 L_r\sum_j (b_j-a_j)\frac{\nu(I_j)}{c_j}V_j^{\rm surf}.       \tag{WL9}
\]
The lower sign uses actual maximality over balanced fractional assignments. The absolute-value version of the upper bound applies to any ordinary partition with the stated finite-perimeter quantities. Balanced fractional assignments are covered by the same optimum, by weak purification and compactness of \(T_r\) as in the [finite conditional competitor comparison](THREE_CELL_POSITIVE_DILATION_PAIR_CALIBRATION.md).

For the radial variation estimate, with \(\theta\) fixed let \(u=f_i(\cdot,\theta)\) and let \(R,R'\) be two independent samples from \(\nu|_{I_j}\). Jensen and one-dimensional BV slicing give
\[
 \mathbb E|u(R)-\mathbb Eu(R)|
 \le\mathbb E|u(R)-u(R')|
 \le\int_{I_j}2F_j(s)(1-F_j(s))\,d|Du|(s)
 \le\tfrac12 |Du|(I_j),
\]
where \(F_j\) is the conditional radial distribution function. In the first step there is equality for binary \(u\). For the second, integrate the variation on the segment between \(R\) and \(R'\). Angular projection of the two reduced boundaries at each wall has Jacobian \(|N_e\cdot e_R|/R\). Consequently
\[
 \frac12\sum_i\int |D_R f_i(\cdot,\theta)|(I_j)\,\frac{d\theta}{2\pi}
 =\sum_e\int_{\Sigma_e\cap\{R\in I_j\}}
               \frac{|N_e\cdot e_R|}{R e^{-R^2/2}}\,d\nu_e
 \le V_j^{\rm surf}/c_j.
\]
The factor \(1/2\) counts the two boundary labels once. Equivalently, on an ordinary label change the sum of the three indicator differences in absolute value is two. Combining with the Gini bound yields
\[
             \sum_i\|f_i-\bar f_i\|_{L^1(\{R\in I_j\},\gamma_2)}
             \le \frac{\nu(I_j)}{c_j}V_j^{\rm surf},
\]
with no additional factor of two.

Finally use self-adjointness to write the difference of stabilities as the pairing of \(f-\bar f\) with \(T_r(f+\bar f)\). The first factor has zero radial mean for each angle on the panel, so in each label score subtract its value at physical radius \((a_j+b_j)/2\) and the same angle. The directional derivative of \(T_r u\) for \(0\le u\le2\) is bounded by \(2L_r\): condition on a standard Gaussian sample and use that the positive first half-moment of a unit Gaussian coordinate is \(1/\sqrt{2\pi}\). Thus the subtracted score is bounded by \(L_r(b_j-a_j)\). Pair with the preceding \(L^1\) estimate to obtain (WL9). Since the tails were left unaveraged, the formula contains no tail error. Subsequent approximation of these tails needs its own bound.

If all panels lie in \([a,b]\subset(0,\infty)\) and their maximum length is \(\Delta\), the logarithmic derivative of \(R e^{-R^2/2}\) in absolute value is at most \(a^{-1}+b\). Therefore \(\nu(I_j)/c_j\le (b_j-a_j)e^{(a^{-1}+b)\Delta}\), and the right side of (WL9) is at most \(L_r e^{(a^{-1}+b)\Delta}\Delta^2P_\gamma(A)\). The variant with relative dilation control is
\[
 S_r(f)-S_r(\bar f)
 \le L_r \max_j\frac{(b_j-a_j)\nu(I_j)}{a_j c_j}\,
                  \sqrt{\mathcal A_{1,1}/r},
\]
since \(\sum_j a_j V_j^{\rm surf}\le\sqrt{\mathcal A_{1,1}/r}\) by the same reciprocal-gradient Cauchy–Schwarz step as (WL5). One may replace \(a_j\) there by any positive lower bound for \(R|v(R^2/2)|\) on the panel and use \(\mathcal A_{v,v}\) for the corresponding weighted dilation variant.

## Directed replay

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_width_law_perimeter_budget.py

The checker reads the existing canonical rational law with 77 panels and verifies its balance and probability constraints exactly. Its only numerical operations are directed Arb evaluations of the radial weights and the correlation ceilings. No correlation subdivision is needed for the stated bands. A complete moment region still requires upper prices over all admissible width laws satisfying these constraints, or a separate structural exclusion.

## Ordinary ring-supported purification

The fractional average in (WL9) can be replaced by an ordinary
partition constant in radius on each selected panel, with the same
panel quotas and at least the same stability. Every label on the
unselected radii stays fixed. One may also preserve any finite list
of continuous linear probes of the averaged indicators.

To see this, maximize stability over the simplex-valued angular
assignments on the chosen finite panels with those quota and probe
equalities. The feasible set is weakly compact in the product of
the angular \(L^2\) spaces, and its embedding into Gaussian
\(L^2\) with the fixed exterior is weakly continuous. The
Ornstein–Uhlenbeck operator is compact for \(r<1\), so the maximum
is attained. If some maximizer is fractional, two of its coordinates
are at least \(\varepsilon>0\) on a set of positive angular measure
in a panel. Split that nonatomic set into more pieces than the
number of linear constraints. Choose a nonzero bounded linear
combination of their indicators in the common kernel of the
constraints, transferring it between those two labels with both
signs and sufficiently small amplitude. The mean of the two new
stabilities is strictly larger than the old stability because
\(T_r\) is strictly positive on any nonzero Gaussian \(L^2\) function
for \(r>0\). This contradicts maximality.

If the radial derivatives of a fixed smooth linear probe \(\psi_i\)
are bounded by \(L_j\) on the panel \(I_j\), its total change before
purification is bounded by
\[
 \left|\sum_i\langle \psi_i,f_i-\bar f_i\rangle\right|
   \le \frac12\sum_j L_j\,\Delta R_j\,
                \frac{\nu(I_j)}{c_j}V^{\mathrm{surf}}_j .          \tag{WL10}
\]
Subtract the midpoint probe value on each ray and apply the label
\(L^1\) bound in the proof of (WL9). Retaining these linear probes
in the purification preserves this error bound. Actual Fourier
moments against fixed tests are linear and can be included.

The weighted sine of the circular width is a different statistic.
The new width is the conditional mean \(\bar p_{ji}\) throughout
\(I_j\). With a constant weight and a nonconstant width,
strict concavity of \(\sin(\pi p_i)\) already changes its integral.
For a smooth scalar response \(H(p_i)\) and a Lipschitz radial
weight \(w\), the absolute change on \(I_j\) is at most
\[
 \frac{\Delta R_j}{2}\operatorname{Lip}(w)
   \|H'\|_\infty\int_{I_j}|p_i-\bar p_{ji}|\,d\nu
 +\frac{\|w\|_\infty\|H''\|_\infty}{2}
                  \int_{I_j}|p_i-\bar p_{ji}|^2\,d\nu.
\]
Taylor expansion at the conditional mean and subtraction of the
midpoint weight in the linear term give this bound. This is the
width-variance debit needed when combining ring approximation with
the weighted angular prices.
