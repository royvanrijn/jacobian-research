# Radial co-occurrence of labels and an affine reflection comparison

Let \(A\) be a balanced planar Gaussian three-cell maximizer at \(0<r<1\). On the circle \(t=|x|^2/2\), let \(p_i(t)\) be its three circular masses, and set \(d\nu(t)=e^{-t}dt\). For each pair \(i,j\) define
\[
  \eta_{ij}=\int\min(p_i(t),p_j(t))\,d\nu(t).
\]
Every \(\eta_{ij}\) is positive. Directed bounds give \(\eta_{ij}>2.6\cdot10^{-6}\) on \([.892,.90]\) and \(\eta_{ij}>8.0\cdot10^{-7}\) on \([.90,.92]\). The conclusion permits arbitrary disconnected cells and arbitrary missing-label patterns.

## A balanced competitor at the original widths

Fix \(i,j\) and denote the remaining label by \(k\). Give the independent optimal centered circular arcs for \(i,j\) the same center, with the arc for \(k\) antipodal. Circular rearrangement gives the same scalar arc envelope \(S_r^{\rm arc}(p)\) for any such fixed choices of directions. At each radius the \(i,j\) arcs are nested. The \(k\) arc is disjoint from both because its width plus the larger of \(p_i,p_j\) is at most one. Keep the larger arc and the spectator arc. Replace the smaller arc by their circular complement, of equal mass \(\tau=\min(p_i,p_j)\). Select a fixed ordering to handle ties. The resulting ordinary partition \(B\) has all three original widths exactly and is invariant under reflection in the common axis.

For scalar indicators \(f,g\) of equal measure,
\[
 S_r(f)-S_r(g)=\langle f-g,T_r(f+g)\rangle
       \le 2\gamma(f\setminus g).
\]
Sum over the two affected labels, with their changes supported on the radii where that label is smaller. Then
\[
 S_r^{\rm arc}(p)-2\eta_{ij}\le S_r(B)\le S_r(A)
                       \le S_r^{\rm arc}(p).
 \tag{CO1}
\]
If \(\eta_{ij}=0\), all the independent circular rearrangements are simultaneously realized by the ordinary partition \(B\) itself. This forces \(B\) to be a maximizer. Its centroid matrix is collinear by reflection invariance, contrary to the full-rank theorem for planar balanced three-cell maximizers. Equivalently, the finite affine argument below would force \(B\) to be a one-dimensional cylinder, which in three positive balanced phases has all three circular masses positive on every sufficiently large radius. For the latter observation, select a bounded positive-measure subset of each one-dimensional cell, and project the uniform measure on a larger circle onto the axis. The result has a strictly positive density on all three sets. A single missing pair on almost every radius is therefore impossible.

The circular rearrangement input is Baernstein's two-function circle convolution rearrangement for a kernel decreasing in angular distance. Apply it separately to each label, at each pair of radii, with the angular Mehler kernel \(\exp[a\cos(\theta-\theta')]\) and the original two widths. [Baernstein, Convolution and rearrangement on circle](https://doi.org/10.1080/17476938908814351) · [Uniform full moment rank](GAUSSIAN_NEAR_MAXIMIZER_COMPACTNESS.md#uniform-full-moment-rank-for-three-cells)

## A measured first-harmonic restriction

For normalized circular measure \(d\sigma\), let \(a_\ell(t)=\int e_\theta 1_{A_\ell(t)}d\sigma(\theta)\), where \(e_\theta=(\cos\theta,\sin\theta)\). Put \(b_\ell(t)=\sin(\pi p_\ell(t))/\pi\), so \(|a_\ell(t)|\le b_\ell(t)\) and \(\sum_\ell a_\ell(t)=0\). Define
\[
 \chi(t)=\sqrt t\,e^{-rt/(1-r)},\quad
 U_\ell=\int\chi a_\ell\,d\nu,\quad B_\ell=\int\chi b_\ell\,d\nu,\quad
 K=\frac{2r}{(1-r^2)^2},\quad c_\chi=\|\chi\|_\infty.
\]
For \(a=2r\sqrt{ts}/(1-r^2)\), the function \(\exp(az)-ae^{-a}z\) is nondecreasing on \([-1,1]\). Apply circular rearrangement to it. The discarded first-harmonic loss of each label is nonnegative, and the polar factor satisfies
\[
 \frac{ae^{-a}}{1-r^2}
      \exp\!\left(-\frac{r^2}{1-r^2}(t+s)\right)
       \ge K\chi(t)\chi(s)
\]
by \(2\sqrt{ts}\le t+s\). Together with (CO1), this gives the simultaneous necessary inequalities
\[
        2\eta_{ij}\ge K\sum_{\ell=1}^3(B_\ell^2-|U_\ell|^2).
 \tag{CO2}
\]
These are computed from the same label data, with no free phases. More generally, any nonnegative radial weight \(\chi\) and constant \(K\) satisfying the displayed pointwise factor bound yield (CO2).

Let \(u_\ell=|U_\ell|\). Because \(p_i+p_j=1-p_k\), the sine Lipschitz bound and \(\sin(\pi x)\le\pi x\) for the smaller \(x=\min(p_i,p_j)\) give \(B_i+B_j-B_k\le2c_\chi\eta_{ij}\). As \(B_\ell\ge u_\ell\) and \(\sum U_\ell=0\),
\[
 \eta_{ij}\ \ge\
 \frac{K[(u_i+u_j)^2-u_k^2]}{2+4Kc_\chi(u_i+u_j)} .
 \tag{CO3}
\]
Indeed \(B_k^2\ge [(u_i+u_j)-2c_\chi\eta_{ij}]_+^2\ge (u_i+u_j)^2-4c_\chi\eta_{ij}(u_i+u_j)\), and use the \(k\)-term in (CO2). Thus a measured noncollinear tilted centroid triangle requires overlap of each label pair. The tilt weights should be kept explicit. The full ordinary centroid rank alone need not give a usable lower bound on this inner tilt.

## Finite affine comparison for a reflection-even partition

Let \(F\) be any balanced planar ordinary partition invariant under \(y\mapsto-y\), with no maximizing hypothesis. Denote the maximal balanced stability by \(S_r^*\), and let \(P_yF\) be its balanced fractional projection onto \(x\). Write \(M_y\) for the nonnegative directional derivative of its stability when only the \(y\)-correlation varies, at the common rate \(r\). In product Hermite coordinates with degrees \((m,n)\) in \((x,y)\), this derivative has weights \(n r^{m+n-1}\), so
\[
                  S_r(F)-S_r(P_yF)\le r M_y .
 \tag{CO4}
\]

For \(0<q<1\), put \(\sigma=\sqrt{1-q^2}\) and make the deterministic competitor \(G_q(x,y)=F(x,\sigma y+q)\). Reflection evenness allows replacing the sign of the shift by a common Rademacher variable in its pair stability and marginal label probabilities. Replace that Rademacher variable by an independent standard Gaussian. The resulting single \(y\)-coordinate law is standard Gaussian. The two \(y\)-coordinates have correlation \(r+(1-r)q^2\), while the \(x\)-correlation remains \(r\). Nonnegative Hermite weights imply a stability gain of at least \((1-r)q^2 M_y\) under this Gaussian reference law.

Here is a directed upper error for replacing the two shift variables in this comparison. For any test \(h\) valued in \([0,1]\), Gaussian smoothing by variance \(\sigma^2\) has \(j\)-th derivative bounded by \(\|H_j\|_{L^1(\gamma)}/(2\sigma^j)\). Subtract \(1/2\) from \(h\) and differentiate the Gaussian kernel to see this. For the comparison between \(\sigma Z+\lambda R\) and \(\sigma Z+\lambda Z'\), expand the smoothed test in the shift up to degree five. Degrees up to three match, and both fifth moments vanish. The fourth moments differ by \(2\). The sum of sixth absolute moments is \(16\). Hence their total variation is at most
\[
 C_4\,\frac{\lambda^4}{\sigma^4}
       +C_6\,\frac{\lambda^6}{\sigma^6},
 \quad C_4=\frac{\mathbb E|H_4(Z)|}{24},\qquad C_6=\frac8{\sqrt{720}}.
\]
For evaluating \(C_4\), the two positive roots of \(H_4\) are \(a=\sqrt{3-\sqrt6}\), \(b=\sqrt{3+\sqrt6}\), and \(\mathbb E|H_4(Z)|=4\sqrt6(a\phi(a)+b\phi(b))\), by the primitive \(-\phi H_3\). For the pair stability diagonalize the \(y\)-coordinates into independent normalized sum and difference. Only the sum coordinate is shifted, with \(\lambda=q\sqrt{2/(1+r)}\). The difference coordinate and the \(x\)-variables are unchanged in the two laws. For the marginal comparison use \(\lambda=q\).

The deterministic \(G_q\) has the same marginal label law as the Rademacher mixture, since \(F\) is even. Consequently the sum of its surplus label masses is at most the marginal total variation from the balanced Gaussian reference. Correct each surplus by relabelling ordinary measurable subsets of its cell and filling the deficit cells, which is possible by nonatomicity. The Gaussian label mismatch of this repair is exactly the total surplus. For two ordinary assignments \(f,g\) with mismatch \(\tau\), their stability difference has magnitude at most \(2\tau\), by the quadratic difference formula and the scores in \([0,2]\). Thus the repair loses at most twice the marginal total variation. This uses the deterministic competitor's quotas.

Putting \(s=q^2\) and \(L=2/(1+r)\), the result is
\[
 S_r^*-S_r(F)\ge (1-r)s M_y
      -C_4(2+L^2)\frac{s^2}{(1-s)^2}
      -C_6(2+L^3)\frac{s^3}{(1-s)^3}.
 \tag{CO5}
\]
This is also a profile-sensitive test using the projection \(P_yF\) of the explicit competitor. If the known one-dimensional gap \(S_r(T)-S_r(P_yF)\ge\Delta\) is used, then (CO4) gives \(rM_y\ge \Delta-[S_r^*-S_r(F)]\). Solve the resulting linear inequality in \(S_r^*-S_r(F)\). For \(F=B\) from (CO1), that deficit is at most \(2\eta_{ij}\).

Use \(\Delta=.02517,.01771\) on the two bands, from the [one-dimensional comparison](THREE_CELL_ONE_DIMENSIONAL_BAND.md). The directed tests take \(s=.0037,.0020\), respectively. The resulting lower bounds on the reflected competitor's gap exceed \(5.2795\cdot10^{-6}\) and \(1.6154\cdot10^{-6}\). This applies the one-dimensional gap only to the actual projection \(P_yF\).

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_radial_cooccurrence.py

## A finite affine proof of rank reduction

The same construction proves a general rank statement for positive correlations. Let \(F\) be an arbitrary balanced maximizing partition in any finite dimension, and suppose \(v\) is a unit direction such that every cell centroid has zero component along \(v\). Take \(y\) along \(v\) and use both deterministic affine competitors \(G_q,G_{-q}\). Their average stability is the common Rademacher mixture even when \(F\) is not reflection-even. The pair comparison to the increased \(y\)-correlation and its quartic error therefore still hold on average.

The individual marginal mass imbalances are now cubic. Write \(\phi_\sigma\) for the density of \(N(0,\sigma^2)\), and \(\bar\phi_q=(\phi_\sigma(\cdot-q)+\phi_\sigma(\cdot+q))/2\). Taylor's theorem for translation in \(L^1\) gives
\[
 \left\|\frac{\phi_\sigma(\cdot-q)-\phi_\sigma(\cdot+q)}2
           +q\phi_\sigma'\right\|_1
 \le \frac{q^3}{6\sigma^3}\mathbb E|H_3(Z)|.
\]
The heat equation in the variance parameter gives
\(\|\phi_\sigma'-\phi_1'\|_1\le q^2\mathbb E|H_3(Z)|/(2\sigma^3)\).
Thus each shifted density, minus \(\bar\phi_q\) and its signed first-order term \(\pm q\, y\phi_1(y)\), has \(L^1\) norm at most
\(2q^3\mathbb E|H_3(Z)|/(3\sigma^3)\). The first-order term contributes zero to every label mass by the hypothesis on centroids. By pushforward to labels and the marginal mixture comparison above, each deterministic competitor can be balanced at total surplus mass at most
\[
 \frac{q^3}{3\sigma^3}\mathbb E|H_3(Z)|
          +C_4 q^4/\sigma^4+C_6 q^6/\sigma^6 .
\]
If \(M_y>0\), the averaged quadratic gain dominates the cubic repairs for sufficiently small \(q>0\), contradicting maximality. Thus \(M_y=0\), and positivity of the Hermite coefficients implies that the cells are independent of \(v\) up to null sets. Applying this to a basis of the orthogonal complement of the centroid span gives the active-space reduction. This alternative finite-perturbation argument has the same rank-reduction scope as the existing theorem for positive correlations.
