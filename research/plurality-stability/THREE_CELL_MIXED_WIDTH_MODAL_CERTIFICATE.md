# Arbitrary mixed equal-third and half-binary radii by a weighted mode

Consider a balanced planar Gaussian partition whose circular widths
are either \((1/3,1/3,1/3)\) or a permutation of \((0,1/2,1/2)\)
on almost every radius. Let \(B\) use the second palette, and
let \(J\) be its missing label. The supports of \(B\) and its
three missing-label pieces are unrestricted.
The following comparison holds for every \(r\in[0.8985,0.9028]\),
with a complete cover by eleven closed rate slabs.

Use the notation of (MW1) and the radial probability
\(d\nu(R)=R e^{-R^2/2}\,dR\). In particular
\(h_i=1_B(1_{\{J=i\}}-1/3)\), each \(h_i\) is ordinary centered,
and \(\sum_i h_i^2=(2/3)1_B\).
The one-sided row \(D_r\) and pair kernel \(K_C\) are those
defined in (MW1). The comparison applies to both an actual
partition and its independently aligned angular envelope.

## A common lower row for both comparisons

Put \(s=r/\sqrt{1-r^2}\). The positive series (MW4) reads
\[
  D_r(R)=\sum_{m\ge1} c_m(sR)^m e^{-(sR)^2/2},
 \qquad
  c_m=\frac{2^{m/2}\Gamma(1+m/2)}{m!}\,\gamma_m\ge0 .
\]
On each interval \([R_-,R_+]\) of length \(1/200\) in \([0,4]\)
and rate slab \([\ell,u]\), define \(D_*(R)=R\,d_j\).
For \(d_j\) keep the first 130 positive terms after dividing by
\(R\). In each term \(c_m s(sR)^{m-1}e^{-(sR)^2/2}\) use
\(s_\ell\) in the first factor and the minimum of
\(t^{m-1}e^{-t^2/2}\) at \(t=s_\ell R_-\) and \(t=s_uR_+\).
The minimum is at an endpoint by unimodality.
On \(R\ge4\), use the constant lower bound from the axial projection
method of the canonical (MW1) checker. Thus \(0<D_*\le D_r\)
off the origin.

For the real scalar proxy
\[
 \psi(R)=-\frac{7723}{10000}
           +\frac{12809}{10000}e^{-311R^2/500}
\]
and any ordinary centered scalar field \(h\) the directed
operator replay verifies
\[
 \frac23\langle h,K_C h\rangle_\nu
 \ \le\ \frac{837}{1000}\int D_*h^2\,d\nu
             +\frac{43}{100}\langle h,\psi\rangle_\nu^2 .      \tag{MP1}
\]
For the actual width field it verifies
\[
  \sum_i\langle h_i,\psi\rangle_\nu^2
       \le \frac{28}{75}\sum_i\int D_*h_i^2\,d\nu .            \tag{MP2}
\]
The two comparisons use the same \(D_*\) and fixed \(\psi\).
No eigenfunction claim is needed for the proxy.

## Modal bound using the shared label assignment

The six centered unit directions \(\pm(2,-1,-1)/\sqrt6\) and
their distinct permutations have angular spacing \(\pi/3\).
A centered vector's squared norm is at most four thirds of the
largest squared projection on them. Merge the two labels with
coincident coordinates. If \(A\) carries the first coordinate and
\(E=B\setminus A\), then \(\nu(E)=2\nu(A)\).
Put \(\chi=1_A-\tfrac12 1_E\) and \(F=\psi+7723/10000\).
The directional fraction of the full width norm is exactly
\[
     \frac{\left(\int\chi F\,d\nu\right)^2}{\int_B D_*\,d\nu}.
\]
It suffices to bound this by \(7/25\). For every \(\lambda>0\)
and sign \(s\in\{-1,1\}\) check
\[
 2s\lambda\int\chi F\,d\nu-\frac7{25}\int_B D_*\,d\nu
                       \le \lambda^2.                       \tag{MP3}
\]
Taking \(s,\lambda\) equal to the sign and absolute magnitude of
\(\int\chi F\) gives the result.

For each test the price \(p\) is free since replacing \(F\) by
\(F-p\) costs nothing by the exact ordinary balance of \(\chi\).
Pointwise bound the integrand by the maximum of zero and
\[
     2s\lambda(F-p)-(7/25)D_*,
     \qquad -s\lambda(F-p)-(7/25)D_* .
\]
For \(\lambda\le3/100\) use \(p=F(0)\).
The replay verifies the pointwise upper bound zero, near the
origin using \(|F(R)-F(0)|\le(12809/10000)(311/500)R^2\)
and the linear positive row.
For \(\lambda\ge7/10\), using \(|\chi|\le1\) and the median radius,
\[
 \left|\int\chi F\,d\nu\right|
 \le\int|F-F(\sqrt{2\log 2})|\,d\nu
 =\frac{12809/10000}{1+2(311/500)}
       (1-2^{-2(311/500)})<7/20 .
\]
This proves (MP3) at large scales.

For intermediate scales use one dyadic price per rational
subinterval. The integrated upper bound is convex in \(\lambda\)
for that fixed price. Check at both endpoints that it is below
the tangent line to \(\lambda^2\) at the midpoint. This proves
(MP3) throughout the subinterval.
Use monotone endpoint bounds on \(F\), the cellwise lower row and
the exact radial panel masses. The exterior \(R\ge4\) is one
more panel. Failed tests split the interval into its two
children. A numerical price suggestion has no role in the
validity of the tests.

## Weighted operator bound with a rank witness

Write \(d=1-r^2\), \(\alpha=r^2/(2d)\), and \(\beta=r/d\).
The radial kernel has the expression
\[
 K_C(R,S)=d^{-1}e^{-\alpha(R^2+S^2)} F_C(\beta RS),\qquad
 F_C(\kappa)=\frac12\int_0^1(1-t)e^{\kappa\cos\pi t}\,dt .
\]
Fold to \(0\le t\le1/2\), where the positive and negative
exponential branch weights are \((1-t)/2\) and \(t/2\).
Divide this half interval at \(t_j=j^2/(2\cdot20^2)\).
In each cell linearly interpolate each power of
\(c=\cos\pi t\) between its endpoints.
The even density \(1/2\) and odd density \((1-2t)/2\) are
nonnegative, so convexity on \(c\ge0\) majorizes each power
moment. Integrating the two linear barycentric weights against
each exponential branch gives a finite positive mixture with
positive and negative exponents whose power coefficients
dominate those of \(F_C\). Its mass is \(1/4\). This gives
Loewner dominance through nonnegative rank-one terms, with
Hilbert–Schmidt convergence justified by the tail estimate.
The rate prefactor \(d^{-1}\) is bounded above in Loewner
order by \((1-u^2)^{-1}\), since the mixed kernel is positive
semidefinite.

In \(d\omega=d\nu/D_*\) change variables unitarily by
\(g=e^{-\tau R^2/2}D_*h\) and
\(d\omega_\tau=e^{\tau R^2}d\omega\),
where \(\tau=u/(1+u)\).
The compact exponents are
\[
 -(\alpha+\tau/2)(R-S)^2
    +\left(\frac r{1+r}-\tau-(1-c_k)\beta\right)RS.
\]
Use that canceled expression in ball arithmetic, keeping all
rates of a slab in one interval. The balance column becomes
\(e^{-\tau R^2/2}\), and the comparison rank column becomes
\(e^{-\tau R^2/2}\psi(R)\).

For the tail beyond \(L=21\), return to \(d\omega\).
The replay checks
\(d\omega\le6(1+R)e^{-R^2/2}dR\), including the exterior
constant-row region. For the squared kernel, including its
\(2/3\) factor, use the coefficient
\((6(1-u^2))^{-2}\) and the exponent bound
\(-2\alpha_\ell(R-S)^2+2\tau RS\).
Combining the density envelopes and completing the square
in \(S\) gives the squared operator tail bound
\[
 2(1-u^2)^{-2}
   \left(\sqrt{\pi/A}+1/A\right)
        \int_L^\infty(1+R)^2 e^{-qR^2}\,dR ,
 \quad A=2\alpha_\ell+\tfrac12,\quad
 q=A-(2\alpha_\ell+\tau)^2/A .
\]
This also proves the Hilbert–Schmidt convergence.
The rank-column tails use the radial tail probability since
\(D_*\) is constant there and \(\psi\) is bounded.

For the compact mesh of length \(\Delta=1/100\), the sum
of the two absolute pure second derivatives of one exponential
is at most
\[
 \frac{12}{5}\sigma_+
       \exp\big(-\sigma_-(R-S)^2/4\big),
 \qquad \sigma_-=2\alpha_\ell+\tau,\quad \sigma_+=2\alpha_u+\tau.
\]
Indeed for \(Q=(2\alpha+\tau)(R^2+S^2)-2c_k\beta RS\),
the squared affine factor in each derivative is at most
\((2\alpha+\tau)Q\). Use
\(\max(1,Q-1)e^{-Q/4}\le6/5\) and
\(Q\ge\sigma_-(R-S)^2\) on the nonnegative quadrant.
For each cell take the distance decreased by \(2\Delta\),
truncated at zero. Integrate the squared Gaussian envelope in
one coordinate, using
\(\sup_R(d\omega_\tau/dR)\le6(1+1/\sqrt{e(1-2\tau)})\).
Its unweighted integral is \(4\Delta+\sqrt{2\pi/\sigma_-}\).
Use the compact total mass in the other coordinate.
The coefficient \(\Delta^2/8\) comes from bilinear interpolation.
The rank columns use the explicit second derivatives of their
Gaussian factors.

Use the finite nodal hat Gram matrix as in (WC2).
Its weighted moments are exact expressions in the error
function and exponential primitive, split at every row cell edge.
Normalize the tridiagonal Gram by its bidiagonal Cholesky factor.
Add the negative rank-one term with the proxy column and
coefficient \(43/100\), and subtract a symmetric mixed
product of the balance column with a numerical gauge. The
latter vanishes on all ordinary centered inputs.
The finite matrix uses the binary64 Cholesky residual replay
and the directed errors for interpolation, tails, nodal entries
and rank columns. No eigenvector approximation proves (MP1).

## Consequence, robust width variation, and replay

Combining (MP1)–(MP2) in (MW1) bounds the comparison by
\[
  S_r(A)-S_r(T)
 \le -\frac32\left(1-\frac{837}{1000}
              -\frac{43}{100}\frac{28}{75}\right)
              \sum_i\int D_*h_i^2\,d\nu .
\]
The coefficient in parentheses is \(37/15000\),
and \(\sum_i D_*h_i^2=(2/3)D_*1_B\).
Thus the simplex advantage is at least
\((37/15000)\int_B D_*\,d\nu\).
If \(B\) is empty, the established equal-width angular comparison
supplies the regular simplex equality case.

This also gives a relative robustness bound for arbitrary
nearby ordinary width profiles. For an ordinary balanced partition
at integrated width total variation \(\delta\) from a two-palette
template, let \(B\) be that template's half-binary radial set.
The template may be unbalanced initially.
Repair the missing-label masses within the same \(B\):
their total variation from equal masses \(\nu(B)/3\) is at most
\(2\delta\). Changing the missing label at one radius changes
its half-binary profile by total variation \(1/2\), so the
repair increases the width discrepancy by at most another
\(\delta\). Recolor the actual partition to the repaired profile
within each radius, changing ordinary label probability at most
\(2\delta\). This changes the stability by at most \(4\delta\).
In particular strict comparison follows whenever
\(4\delta<(37/15000)\int_BD_*\,d\nu\).

From the canonical checkout

    OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/verify_three_cell_mixed_width_modal_band.py

The replay checks the scalar directional constraints and the
full matrix inequality throughout the recorded band.
