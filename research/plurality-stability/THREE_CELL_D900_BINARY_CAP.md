# A binary contrast bound near the outer D900 cap

For a balanced radial width profile \(p=(p_1,p_2,p_3)\), let \(\phi\) be the fixed physical D900 probe and \(y=-\min_i\int\phi p_i\,d\nu\), with \(d\nu(t)=e^{-t}dt\) and \(t=|X|^2/2\). The exact independently aligned-arc gain is strictly negative in each of the following regions.

| Correlations | Required \(y\) | Uniform deficit greater than |
| --- | ---: | ---: |
| \([.892,.920]\) | \(y\ge847/4000=.21175\) | \(.00351\) |
| \([.920,.950]\) | \(y\ge5299/25000=.21196\) | \(.000617\) |

The two other label widths may be arbitrary and the moment condition uses the original balanced profile. These regions are at the low end of the \(\phi\) moment of one label. The associated radial reference is \(E=\{t\ge b\}\), where \(b=\log 3\).

## The binary contrast and the defect use the same label width

Relabel so that \(y=-\int\phi p_3\,d\nu\). Choose the centered arc indicator \(f_3\) of width \(p_3\). Take the other two arcs with antipodal fixed centers. Their individual stabilities equal their respective aligned values, and they are disjoint at each radius since \(p_1+p_2\le1\). Put \(H=f_1-f_2\) and \(B=1-f_1-f_2\). Circular rearrangement gives \(S_r(B)\le S_r(f_3)\) because the circular widths of \(B\) are \(p_3\). The quadratic identity for \(H\) and \(f_1+f_2\) then yields
\[
 S_r^{\rm arc}(p) \le \frac16+\frac32 S_r(f_3)+\frac12 S_r(H).
\]
Here \(S_r(f)=\langle f,T_rf\rangle\) for scalar \(f\). The only condition on \(f_3\) used in this bound is that it realizes its aligned value. In particular there is no assumption of a simultaneous alignment of all three labels.

Write \(g=f_3-1_E\), \(\epsilon(t)=|p_3(t)-1_E(t)|\), and \(s(t)=1\) on \(E^c\), \(-1\) on \(E\). Then \(H\) and \(g\) both have Gaussian mean zero, their circle squared norms are \(1-p_3\) and \(\epsilon\), and \(\int s\epsilon\,d\nu=0\). Suppose positive radial weights \(V_H,V_g\) give \(S_r(f)\le\int V |f|^2\,d\gamma_2\) on mean-zero functions for \(V=V_H,V_g\). Let \(U=T_r1_E\), which is radial and increasing in \(t\), and set \(y_E=-\int\phi 1_E\,d\nu\). Expanding \(S_r(f_3)\) and using the circular norm of \(H\) gives the upper bound
\[
\begin{aligned}
 S_r^{\rm arc}(p)-S_r(T)
 \le {}&\frac16+\frac32 S_r(1_E)+\frac12\int_{E^c}V_H\,d\nu-S_r(T)\\
 &+\lambda(y_E-y)+\int\left[
   -3|U(t)-U(b)|+\frac32V_g(t)-\frac{s(t)}2V_H(t)
       +\mu s(t)-\lambda s(t)(\phi(t)-\phi(b))\right]_+d\nu(t)
\end{aligned}
\]
for every \(\lambda\ge0\), \(\mu\in\mathbb R\). Indeed, \(\int s(\phi-\phi(b))\epsilon\,d\nu=y_E-y\). The last upper integral uses \(0\le\epsilon\le1\). Thus the table can be checked at the lower endpoint of the allowed \(y\) window.

## Directed spectral and price checks

Use \(V=w+e\) for a positive step row \(w\) and \(e=r^{2N+1}\) with \(N=58\). In angular frequency \(m\), the radial Hermite eigenfunctions are \(t^{m/2}L_n^{(m)}(t)\sqrt{n!/(n+m)!}\) with eigenvalue \(r^{2n+m}\). The angular kernel in modes \(m\ge1\) is pointwise bounded above by the positive kernel in mode 1. This follows from \(I_{m+1}(a)/I_m(a)<1\) for \(a>0\). In the integral representation of \(I_m\) with weight \(e^{ax}(1-x^2)^{m-1/2}\) on \([-1,1]\), that ratio is the mean of \(x\), by differentiating \(a^{-m}I_m(a)\). Taking absolute values of radial components therefore reduces all nonzero modes to mode 1.

Retain \(1\le n\le N\) in mode 0, where mean zero removes the constant, and \(0\le n<N\) in mode 1. The omitted energy in either case is at most \(e\|f\|_2^2\). The reciprocal-\(w\) Gram of the retained eigenfunctions, scaled by the square roots of their eigenvalues, must be below the identity. Subtract the projection of the reciprocal-\(w\) constant in mode 0, using the ordinary zero mean. These are sufficient by the finite Gram inequality. The checker uses incomplete integer Gamma moments of the rows and tests all pivots in Arb.

The derivative of the radial survival score is nonnegative. With \(a=r^2t/(1-r^2)\), \(q=b/(1-r^2)\), it is
\[
 U'(t)=\frac{r^2}{1-r^2}\,e^{-a-q}
       \sum_{j\ge0}\frac{a^jq^{j+1}}{j!(j+1)!}.
\]
This follows from the Poisson mixture for the noncentral \(\chi^2_2\) survival function and successive integer Gamma probabilities. Lower Riemann sums of its positive head lower bound the score gaps. On each price panel this gives a piecewise affine lower score gap. The checker upper bounds the pressure by its endpoint secant with a second derivative correction for the D900 polynomial. Its positive part is integrated using the directed positive endpoint secant. Beyond \(t=36\), the Gaussian tail and Cauchy–Schwarz bound the absolute D900 price. For \(S_r(1_E)\), the Laguerre primitive gives all retained coefficients and Parseval gives the positive tail. All price settings and cutoffs in the replay are rational, except the exact panel boundary \(\log 3\).

The endpoint prices combined with correlation chords certify the full regions in the table. For each fixed width profile, the aligned value is convex in \(r>0\) by the nonnegative Hermite series of its three centered arc indicators. With \(d=1-u^2\), the upper curvature of \(S_r(T)\) for \(r\le u\) is
\[
 C=\frac{3}{2\pi^2}\left(d^{-1}+\frac{u\arccos(-u)}{d^{3/2}}\right).
\]
This follows by differentiating the simplex formula and discarding the nonnegative second derivative of \(\arccos(r/2)^2\) in its subtracted term. For each chord use the larger of its endpoint \(y\)-cutoffs. An endpoint bound improves by \(\lambda\) times the increase in that cutoff. Subtract \(C(u-l)^2 v(1-v)/2\) from the linear interpolation of the endpoint deficits and check the quadratic minimum for \(v\in[0,1]\).

[Directed replay](check_three_cell_d900_binary_cap.py)
· [Exact row and price inputs](three_cell_d900_binary_cap.json)
· [Physical D900 domain and original prices](THREE_CELL_D900_EXTERIOR_0892.md)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_binary_cap.py
