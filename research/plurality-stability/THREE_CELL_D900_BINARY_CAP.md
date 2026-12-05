# A binary contrast bound near the outer D900 cap

For a balanced radial width profile \(p=(p_1,p_2,p_3)\), let \(\phi\) be the fixed physical D900 probe and \(y=-\min_i\int\phi p_i\,d\nu\), with \(d\nu(t)=e^{-t}dt\) and \(t=|X|^2/2\). The exact independently aligned-arc gain is strictly negative in each of the following regions.

| Correlations | Required \(y\) | Uniform deficit greater than |
| --- | ---: | ---: |
| \([.892,.920]\) | \(y\ge4207/20000=.21035\) | \(.00117\) |
| \([.920,.950]\) | \(y\ge1059/5000=.21180\) | \(.00204\) |
| \([.950,.970]\) | \(y\ge21201/100000=.21201\) | \(.00536\) |
| \([.970,.975]\) | \(y\ge5301/25000=.21204\) | \(.00294\) |

The two other label widths may be arbitrary and the moment condition uses the original balanced profile. These regions are at the low end of the \(\phi\) moment of one label. The associated radial reference is \(E=\{t\ge b\}\), where \(b=\log 3\).

## The binary contrast and the defect use the same label width

Relabel so that \(y=-\int\phi p_3\,d\nu\). Choose the centered arc indicator \(f_3\) of width \(p_3\). Take the other two arcs with antipodal fixed centers. Their individual stabilities equal their respective aligned values, and they are disjoint at each radius since \(p_1+p_2\le1\). Put \(H=f_1-f_2\) and \(B=1-f_1-f_2\). Circular rearrangement gives \(S_r(B)\le S_r(f_3)\) because the circular widths of \(B\) are \(p_3\). The quadratic identity for \(H\) and \(f_1+f_2\) then yields
\[
 S_r^{\rm arc}(p) \le \frac16+\frac32 S_r(f_3)+\frac12 S_r(H).
\]
Here \(S_r(f)=\langle f,T_rf\rangle\) for scalar \(f\). The only condition on \(f_3\) used in this bound is that it realizes its aligned value. In particular there is no assumption of a simultaneous alignment of all three labels.

Write \(g=f_3-1_E\), \(\epsilon(t)=|p_3(t)-1_E(t)|\), and \(s(t)=1\) on \(E^c\), \(-1\) on \(E\). Then \(H\) and \(g\) both have Gaussian mean zero, their circle squared norms are \(1-p_3\) and \(\epsilon\), and \(\int s\epsilon\,d\nu=0\). Set \(U=T_r1_E\), a radial score increasing in \(t\), and
\(y_E=-\int\phi 1_E\,d\nu\).

### Separate the low angular frequencies before pricing widths

For \(H\), use a positive radial weight \(V_{H,1}\) in angular
frequency one and a weight \(V_{H,2}\le V_{H,1}\) in frequency zero
and every frequency at least two. Write \(w=1-p_3\) and count both
signs of each nonzero frequency. The first-frequency mass of \(H\)
on each circle is
\[
  \frac{2}{\pi^2}(\sin(\pi p_1)+\sin(\pi p_2))^2
       \le \frac{8}{\pi^2}\sin^2(\pi w/2).
\]
The two arcs used to define \(H\) are antipodally oriented. The
circular squared norm of \(H\) is \(w\), so its weighted cost is
bounded above by
\[
  {\cal H}(t,w)=V_{H,2}w+
       \frac8{\pi^2}(V_{H,1}-V_{H,2})\sin^2(\pi w/2).
\]

For \(g\), use separate positive radial weights \(V_{g,0},V_{g,1},V_{g,2}\)
for frequency zero, frequency one, and frequencies at least two.
The absolute defect on each circle is an indicator of an arc of
width \(\epsilon\). Its frequency-zero mass is \(\epsilon^2\), its
first-frequency mass is \(2\sin^2(\pi\epsilon)/\pi^2\), and its entire
squared norm is \(\epsilon\). Its weighted cost is therefore
\[
 {\cal G}(t,\epsilon)
   =V_{g,2}\epsilon+(V_{g,0}-V_{g,2})\epsilon^2+
      \frac2{\pi^2}(V_{g,1}-V_{g,2})\sin^2(\pi\epsilon).
\]
The differences of weights keep their signs. These formulas use the
same spectator width as the radial moment of the original profile.

Let \(w_0=1_{E^c}\), so \(w=w_0-s\epsilon\). Expanding \(S_r(f_3)\)
and adding the moment and balance prices gives the upper bound
\[
\begin{aligned}
 S_r^{\rm arc}(p)-S_r(T)
 \le {}&\frac16+\frac32 S_r(1_E)+\frac12\int{\cal H}(t,w_0)\,d\nu-S_r(T)
           +\lambda(y_E-y)\\
 &+\int\sup_{0\le e\le1}\left\{
       [-3|U(t)-U(b)|+\mu s-\lambda s(\phi(t)-\phi(b))]e
       +\frac32{\cal G}(t,e)
       +\frac12[{\cal H}(t,w_0-se)-{\cal H}(t,w_0)]
                         \right\}d\nu(t).
\end{aligned}
\]
Here \(\lambda\ge0\), \(\mu\in\mathbb R\),
\(\int s\epsilon\,d\nu=0\), and
\(\int s(\phi-\phi(b))\epsilon\,d\nu=y_E-y\).
Thus the price is largest at the lower endpoint of the allowed
\(y\)-window.

## Directed spectral and price checks

Use \(V=w+e\) for each positive step row \(w\), with spectral tail
\(e=r^{2N+1}\). In angular frequency \(m\), the radial Hermite
eigenfunctions are \(t^{m/2}L_n^{(m)}(t)\sqrt{n!/(n+m)!}\) with
eigenvalue \(r^{2n+m}\). The positive angular kernels decrease
pointwise with \(m\). Indeed, \(I_{m+1}(a)/I_m(a)\) is the mean of
\(x\) under the weight \(e^{ax}(1-x^2)^{m-1/2}\) on \([-1,1]\),
by differentiating \(a^{-m}I_m(a)\). Taking absolute values
of radial components reduces all frequencies at least two to the
frequency-two check.

Retain \(1\le n\le N\) in frequency zero and \(0\le n<N\) in each
of frequencies one and two. The omitted energy in each check is
at most \(e\|f\|_2^2\). The reciprocal-\(w\) Gram of the retained
eigenfunctions, scaled by the square roots of their eigenvalues,
must be below the identity. Subtract the projection of the
reciprocal-\(w\) constant in frequency zero, using the ordinary
zero mean of \(H\) and \(g\). These are sufficient by the finite
Gram inequality. The checker uses incomplete integer Gamma
moments and tests all pivots in Arb.

The radial survival score is given by the Poisson mixture of
integer Gamma survival probabilities. At observation \(t\), the
Poisson mean is \(x=r^2t/(1-r^2)\), and the Gamma threshold is
\(q=b/(1-r^2)\). The first derivative of the mixture with respect
to \(x\) is the expectation of the Poisson-\(q\) point mass at
\(K+1\), where \(K\) has Poisson mean \(x\). The second derivative
is the expectation of the difference of the point masses at
\(K+2\) and \(K+1\). Consequently \(|U''(t)|\le (r^2/(1-r^2))^2\).
A directed positive partial sum and the remaining Poisson mass
enclose the score at every radial node through \(t=5\). Beyond
that point the increasing score gives a constant lower score gap.
The checker retains the second derivative error when interpolating
the score on each panel.

The pointwise pressure as a function of \(e\) has a linear term,
a quadratic term, and terms in \(\sin^2(\pi e)\) and
\(\sin^2(\pi e/2)\). The checker maximizes it on a width mesh of
size \(1/160\) and pays the uniform second derivative interpolation
error. The support is convex as a function of the coefficient of
\(e\). At the radial endpoints add the second derivative correction
for the D900 polynomial and the survival score. Convex interpolation
of these endpoint supports integrates the upper price with exact
exponential panel weights. Beyond \(t=36\), the Gaussian tail and
Cauchy–Schwarz bound the absolute D900 price. For \(S_r(1_E)\) the
Laguerre primitive gives the retained coefficients and Parseval gives
the positive tail. All price settings and cutoffs in the replay are
rational, except the exact panel boundary \(\log 3\).

The endpoint prices combined with correlation chords certify the full regions in the table. For each fixed width profile, the aligned value is convex in \(r>0\) by the nonnegative Hermite series of its three centered arc indicators. With \(d=1-u^2\), the upper curvature of \(S_r(T)\) for \(r\le u\) is
\[
 C=\frac{3}{2\pi^2}\left(d^{-1}+\frac{u\arccos(-u)}{d^{3/2}}\right).
\]
This follows by differentiating the simplex formula and discarding the nonnegative second derivative of \(\arccos(r/2)^2\) in its subtracted term. For each chord use the larger of its endpoint \(y\)-cutoffs. An endpoint bound improves by \(\lambda\) times the increase in that cutoff. Subtract \(C(u-l)^2 v(1-v)/2\) from the linear interpolation of the endpoint deficits and check the quadratic minimum for \(v\in[0,1]\).

[Directed replay](check_three_cell_d900_binary_cap.py)
· [Exact row and price inputs](three_cell_d900_binary_cap.json)
· [Physical D900 domain and original prices](THREE_CELL_D900_EXTERIOR_0892.md)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_binary_cap.py
