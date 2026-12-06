# Signed binary contrast on the entire D900 corner triangle

Write \(\phi\) for the fixed physical D900 probe. For a balanced measurable radial width profile \(p\), use the same label order in
\[
  \int\phi p\,d\nu=(x,y-x,-y),\qquad d\nu(t)=e^{-t}dt.
\]
At \(r=.920\), the independently aligned-arc gain is strictly less than \(-.00283\) for every profile with
\[
  y\ge .205665625,\qquad 2x-y\ge .339946875.
\]
In particular every vertex of the [D900 far-corner triangle](THREE_CELL_D900_JOINT_MOMENT_0920.md) satisfies both conditions. On this entire triangle, the deficit is greater than \(.002045\) throughout \([.892,.920]\). This covers the full range of the second probe in that triangle and allows arbitrary measurable widths.

## The exact binary first harmonic

Use the binary contrast construction with aligned width-\(p_3\) arcs \(f_3\) and fixed antipodal centers for the arcs \(f_1,f_2\). The latter two arcs are disjoint at every radius. For \(H=f_1-f_2\) it gives
\[
 S_r^{\rm arc}(p)\le \frac16+\frac32 S_r(f_3)+\frac12 S_r(H).
\]
Choose a balanced annulus \(E=\{a\le t<b\}\) with \(e^{-b}=1/2000\) and \(e^{-a}=1/3+1/2000\). Put \(g=f_3-1_E\), \(s=1-2\,1_E\), \(e=|p_3-1_E|\), \(w=1-p_3\), and \(v=p_1-p_2\). Then \(w=1_{E^c}-se\) and \(|v|\le w\). The spectral costs of \(g,H\) use the row notation of the [binary cap](THREE_CELL_D900_BINARY_CAP.md). For \(H\), keep the actual contrast \(v\) in its first-frequency mass, counting both signs:
\[
\begin{aligned}
 \frac{2}{\pi^2}[\sin(\pi p_1)+\sin(\pi p_2)]^2
   &=\frac8{\pi^2}\sin^2(\pi w/2)\cos^2(\pi v/2),\\
 {\cal H}(t,w,v)&=V_{H,2}w+
       \frac8{\pi^2}(V_{H,1}-V_{H,2})\sin^2(\pi w/2)\cos^2(\pi v/2).
\end{aligned}
\]
The cost \({\cal G}(t,e)\) of the spectator defect is unchanged. The Gram bounds are taken in angular frequencies \(1\), \(0,2\), \(0\), \(1\), \(2\) for the five rows respectively. Frequency \(2\) dominates all greater frequencies by the positive angular Mehler kernel comparison in the binary cap proof. Both scalar zero-frequency inputs have ordinary mean zero. The omitted radial spectral tails of \(H\) and \(g\) are bounded by \(r^{2N+1}\) times their squared norms, with \(N=58\).

Set \(U=T_r1_E\), \(y_E=-\int\phi 1_E\,d\nu\), \(L=.205665625\), and \(V=.339946875\). Ordinary balance gives \(\int se\,d\nu=\int v\,d\nu=0\). For any \(\lambda,\xi\ge0\), \(\mu,\eta\in\mathbb R\), use the moment constraints \(\int s\phi e=y_E-y\) and \(\int\phi v=2x-y\) to obtain the upper bound
\[
\begin{split}
 \frac16+\frac32 S_r(1_E)-S_r(T)+\frac12\int {\cal H}(t,1_{E^c},0)d\nu
     +r^{2N+1}/3+\lambda(y_E-L)-\xi V\\
 +\int \max_{\substack{0\le e\le1,\ |v|\le w\\w=1_{E^c}-se}}
 \left\{s[3(U-U(a))-\lambda(\phi-\phi(a))+\mu]e
       +[\xi(\phi-\phi(a))+\eta]v
       +\frac32[{\cal G}(t,e)+r^{2N+1}e]
       +\frac12[{\cal H}(t,w,v)-{\cal H}(t,1_{E^c},0)]\right\}d\nu .
\end{split}
\]
The reference annulus changes the radial score and moment reference. The contrast price enforces the other two labels' first probe moment on the same triangle of widths. No second radial probe enters this bound.

## Directed support and interval join

For fixed \(t,e\) the inner maximization in \(v\) reduces to \(\max_{0\le v\le w} c v-B\sin^2(\pi v/2)\) with \(c,B\ge0\). The endpoints and the smaller stationary point \(\pi^{-1}\arcsin(2c/(\pi B))\) when admissible exhaust the maximum. To enclose the subsequent width maximum, put \(v=\alpha w\) with \(|\alpha|\le1\) and interpolate in \(e\) for each fixed \(\alpha\). In the product of \(\sin^2(\pi w/2)\) and \(\cos^2(\pi\alpha w/2)\), the absolute second derivative in \(e\) is at most \(3\pi^2/2\), by the product rule and \(|w'|=1\). This allows directed linear secants on the whole scalar width interval.

On each radial interval the widths use the same constraints and step weights. The only varying functions in the pressure are \(U,\phi\). A convex upper bound in the price coefficients is integrated along their linear interpolants, with the secant errors of these two functions added. For the survival score of a single radial threshold \(a\), write \(K=r^2/(1-r^2)\), \(q=a/(1-r^2)\), and let \(P\) be a Poisson variable of mean \(Kt\). The score is \(\mathbb E[\Pr(\operatorname{Pois}(q)\le P)]\), with second derivative \(K^2\mathbb E[\pi_{P+2}(q)-\pi_{P+1}(q)]\) for Poisson masses \(\pi_j\). The annular score is the difference of two survival scores. We bound each second derivative by the directly enclosed largest Poisson mass difference, with a decreasing Poisson tail after the checked degree. The polynomial price uses its exact derivative. The exterior \(t\ge36\) is bounded by the step-weight maxima, bounded scores and Cauchy–Schwarz for the polynomial in \(L^2(\nu)\). The integrated price tail is below \(6.08\cdot10^{-8}\).

The directed upper bound at .920 is below \(-.00283921\). At .892 the existing packet gives a deficit of at least \(.00278\) on the same triangle. On fixed profiles the aligned-arc stability is convex in \(r\), and the [simplex curvature bound](THREE_CELL_D900_JOINT_MOMENT_0920.md#the-same-profile-interval-join) gives \(S_r''(T)<7.5\). The deficit is therefore bounded below by the chord of its two endpoint bounds minus \(7.5(.920-.892)^2/8\), giving the stated uniform reserve.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_binary_annulus.py --full-left

[Directed replay](check_three_cell_d900_binary_annulus.py) · [Exact input](three_cell_d900_binary_annulus.json)

## Bounded look-ahead

At .920, sampled refits for this method with the spectator width alone gave positive upper prices. Retaining \(v\) lowered the sampled upper price below zero in the full triangle with the small exterior complement \(e^{-b}=1/2000\). The enclosure above verifies that the improvement survives continuous width and radial support, directed Gram tests and the infinite tails.

At .950, three bounded sampled refits with 82 Laguerre degrees and 170 iterations ended with positive prices from \(+.00567\) to \(+.01781\). The whole triangle had the highest of these prices. These runs stopped at their iteration limit. They supply neither a directed exclusion nor a positive trial for the actual aligned objective. Their spectral truncation scale is below \(.00022\), smaller than the sampled failures. The full aligned relaxation has a separate verified positive witness at .9613. [Aligned objective and angular repairs](THREE_CELL_HIGH_ALIGNED_HERMITE.md#d900-exterior-comparison-at-920)
