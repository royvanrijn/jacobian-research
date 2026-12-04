# Direct comparison for interior circular masses near correlation \(0.90\)

Let \(h=\sqrt{1-r^2}\). On \(r\in[0.8985,0.9028]\),
the regular simplex strictly improves every balanced ordinary planar
Gaussian partition whose three circular masses are at least \(1/4\)
almost everywhere outside \(B_{4\cdot10^{-6}h}\), unless the partition is a
simplex up to rotations, relabeling, and null sets. The angular sets
outside the disk may be arbitrary. The assignment inside the disk
may be arbitrary. The conclusion is a conditional comparison over a
continuous correlation band. The required circular mass bound for
arbitrary maximizing partitions remains open.

## A quadratic comparison of the aligned envelope

Use \(x=R/h\), \(d\nu=x e^{-x^2/2}\,dx\), and call the three circular
masses \(p(x)\). Write \(z=p-(1/3,1/3,1/3)\). In the core, replace
\(p\) by \((1/3,1/3,1/3)\) when defining \(z\) and its aligned
envelope \(\mathscr R_r[p]\). The aligned interaction of two masses
\(p_i(x),p_i(y)\) is
\[
  \frac{F_\kappa(\pi(p_i(x)+p_i(y)))-
        F_\kappa(\pi(p_i(x)-p_i(y)))}{2\pi^2},
  \qquad
  F_\kappa''(s)=e^{\kappa\cos s},\quad
  F_\kappa(0)=F_\kappa'(0)=0,\quad\kappa=rxy.
\]
See [(ER5)](THREE_CELL_NEAR_ONE_EQUAL_MASS_RADII.md#width-variation-concentrated-beyond-two-noise-lengths)
for the normalization and the construction of the envelope.

Each mass lies in \([1/4,1/2]\). In the positive curvature term
with \(u_i=z_i(x)+z_i(y)\), take a Taylor expansion from
\(2\pi/3\), and cancel the linear terms by \(\sum_i u_i=0\).
For \(u_i\ge0\), the Taylor curvature is at most \(e^{-\kappa/2}\).
For \(u_i<0\), at position \(\theta\in[0,1]\) on the Taylor
segment it is at most \(e^{-(1-\theta)\kappa/2}\).
Indeed cosine is convex on \([\pi/2,2\pi/3]\), and the
linear interpolation of its endpoint values along the segment
is bounded above by \(-(1-\theta)/2\).
A second chord bound for the exponential, integrated against
\(2(1-\theta)d\theta\), gives a factor at most
\(1/3+(2/3)e^{-\kappa/2}\). Since \(\sum_i u_i=0\),
\(\sum_{u_i<0}u_i^2\le(2/3)\sum_i u_i^2\), by Cauchy–Schwarz
on the at most two positive entries. Thus the sum of the
positive curvature terms is at most \(\|u\|^2P_r(x,y)/4\), where
\[
 P_r(x,y)=\frac29+\frac79 e^{-rxy/2}.
\]
In each negative term the argument has magnitude
\(v=\pi|z_i(x)-z_i(y)|\le\pi/4\). Using
\(\cos(v\theta)\ge1-v^2\theta^2/2\) and Jensen under
\(2(1-\theta)d\theta\) gives \(F_\kappa(v)\ge (v^2/2)e^{\alpha\kappa}\),
where \(\alpha=1-\pi^2/192\). This yields the two scalar kernels
\[
  N_r(x,y)=e^{\alpha rxy},\quad K_r=N_r+P_r,\qquad
  D_r(x)=\int (N_r-P_r)(x,y)\,d\nu(y).
\]
With all integrals over \((0,\infty)\), the exact positive radial
factor in Mehler's formula is \(h^2 d\nu(x)d\nu(y)\). Expanding the
sum and difference squares proves
\[
 \mathscr R_r[p]\le \frac{h^2}{2}\sum_i
 \left(\iint K_r(x,y)z_i(x)z_i(y)\,d\nu(x)d\nu(y)
          -\int D_r(x)z_i(x)^2\,d\nu(x)\right).
 \tag{WC1}
\]
The shared label sum is essential for the coefficient of \(P_r\).

## Directed centered operator bound

On a slab \([\ell,u]\), write \(a=\alpha\ell\), \(c=\ell/2\),
\(s=\sqrt{\pi/2}\) and \(A=1+a^2\). The increasing row \(D_r(x)\)
is bounded below by \(D_\ell(x)\). Its exact representation is
\[
 \frac{D_\ell(x)}{xe^{a^2x^2/2}}
   = as(1+\operatorname{erf}(ax/\sqrt2))+
        \frac79cs e^{-(a^2-c^2)x^2/2}\operatorname{erfc}(cx/\sqrt2).
\]
The two summands are increasing and decreasing in \(x\), respectively.
On each panel choose their lower endpoints in value and denote their
sum by \(d_j\). Beyond the compact range \([0,L]\) take \(d_j=as\).
Set \(\underline D(x)=xd_j e^{a^2x^2/2}\) on each panel, and use
\(d\omega=d\nu/\underline D =d_j^{-1}e^{-Ax^2/2}\,dx\).
The full measure is bounded by \((as)^{-1}e^{-Ax^2/2}\,dx\).
The balance probe in this Hilbert space is \(b_r(x)=e^{r^2x^2/2}\).
For \(g_i=\underline D z_i\),
\[
 \int \underline D\,z_i^2\,d\nu=\|g_i\|_\omega^2,\qquad
 \langle g_i,b_r\rangle_\omega=h^{-2}a_i^{\rm mass},
 \qquad
 a_i^{\rm mass}=h^2\int z_i(x)x e^{-h^2x^2/2}\,dx.
\]

The inequality verified on each slab is
\[
 \langle g,K_rg\rangle_\omega-2\langle g,b_r\rangle_\omega
                          \langle g,v\rangle_\omega
       \le \frac{3999}{4000}\|g\|_\omega^2 ,
 \qquad \|v\|_\omega<1.
 \tag{WC2}
\]
The vector \(v\) is fixed on each slab. Here are the enclosure steps.

1. Replace \(N_r\) by \(N_u\) in positive-semidefinite order.
   This follows from the power series with coefficients
   \((\alpha r)^j/j!\) multiplying the rank-one kernels \(x^jy^j\).
   The directed bounds below justify the passage to the integral
   operators by Hilbert–Schmidt convergence. Replace \(P_r\)
   by \(P_\ell\) with operator error at most
   \((7/18)(u-\ell)\int x^2d\omega(x)\), from its pointwise
   derivative bound and Cauchy–Schwarz.
2. Truncate the surrogate kernel \(N_u+P_\ell\) to \([0,L]^2\).
   Its square is bounded by \(4e^{2\alpha uxy}\).
   The two deleted strips and the global Gaussian upper bound on
   \(d\omega\) give a squared Hilbert–Schmidt error at most
   \[
    8(as)^{-2}\sqrt{2\pi/A}
        \frac{e^{-qL^2}}{2qL},\qquad q=A/2-2(\alpha u)^2/A>0 .
   \]
   This follows by completing the square in the second coordinate,
   extending that integration to the whole line, and integrating
   the Gaussian tail in the first coordinate.
3. On the compact interval use piecewise linear interpolation
   for the balance probe at \((\ell+u)/2\) and bilinear interpolation
   for the surrogate kernel. The pointwise interpolation error is
   at most the squared mesh length divided by eight times the
   enclosure of the second derivative, or the sum of the two pure
   second derivatives for the kernel. Use upper panel endpoints in
   \((x^2+y^2)((\alpha u)^2e^{\alpha uxy}+(7/9)c^2)\).
   Summing its squared bound times the two panel masses encloses
   the operator error. For \(b_r\), the rate error is bounded by
   \((u-\ell)/2\) times the norm of \(u x^2e^{u^2x^2/2}\).
   The tail and derivative integrals use \(A/2-u^2>0\). The
   first two integrations by parts for the fourth Gaussian moment
   give the corresponding tail bound in the checker.
4. The Gram matrix of the nodal hats is tridiagonal. Its entries
   are computed from the exact first three panel moments of
   \(d\omega\). After normalizing the hats to norm one, use the
   bidiagonal Cholesky recurrence in ball arithmetic. If its
   lower triangular factor is \(L_G\), the finite operator and
   balance column in orthonormal coordinates are
   \(L_G^{\mathsf T}CL_G\) and \(L_G^{\mathsf T}B\), where \(C,B\)
   are the interpolation data rescaled by the original hat norms.
   Entrywise ball radii propagate to a Frobenius or Euclidean
   norm error. The numerical gauge \(v\) is a vector of exact
   binary64 coordinates in this orthonormal basis. Subtract the
   two mixed products of this vector with the finite balance
   column. Replacing the true \(b_r\) by this column costs at
   most \(2\|v\|_\omega\) times the total balance error.
5. The proposed binary64 Cholesky factor of the finite upper
   comparison is replayed with entrywise binary64 product residuals
   and a norm correction \(100n^3 2^{-52}\) for dimension \(n\).
   The bounds \(|C_{\rm orth,ij}|,|B_{\rm orth,i}|,|v_i|<10\)
   and \(|L_{{\rm trial},ij}|<3\) are checked. The rank subtraction
   and symmetrization have a separate allowance
   \(2000n\,2^{-52}\). The factor and gauge proposals need no
   certified eigensolver. The residual check uses standard IEEE
   binary64 rounding for matrix products and subtractions.

Eleven closed slabs with adjacent endpoints cover
\([0.8985,0.9028]\), using \(L=32\) and 2,200 equal panels
per slab. The resulting operator bounds are below \(0.99954\).
The widths in the core are set to \(1/3\) only in the envelope.

Replay with

    OPENBLAS_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_width_cube_comparison.py

## The arbitrary central disk and strictness

Apply [(ER3)](THREE_CELL_NEAR_ONE_EQUAL_MASS_RADII.md#control-the-mixed-interaction-by-one-noise-scale-column)
and the variable-width construction above (ER4) there with
\(0<q_0\le4\cdot10^{-6}\). Write \(H^2=\sum_i\|g_i\|_\omega^2\).
The exterior–exterior comparison costs the envelope excess and
retains a gain \(h^2 E_G\). The central regret is at least
\(r m^2/(4q_0 h^2)\). The central quadratic term and the frozen
mixed term give \(h^{-2}\|a^{\rm mass}\|^2+6r q_0^2m^2/h^2\)
and \(-2a^{\rm mass}\cdot b_\nu\), respectively. The actual
nonconstant mixed error is bounded by
\(4mX\le740q_0m\sqrt{E_G+E_z}\). This uses the variable-width
anchor before applying Young's inequality in (ER4).
In particular, \(m\) denotes the Gaussian mismatch from the
chosen anchor simplex inside the core.

The rate range used here is in \([.89,.91]\).
Since \(\underline D(x)\ge as x\) and
\(\int rxy e^{-rxy}d\nu(y)\le rxs\), one has \(E_z\le3H^2\).
The global Gaussian bound on \(d\omega\) gives
\(\|1\|_\omega^2\le1/(a\sqrt A)<1\), and Cauchy–Schwarz
gives \(\|b_\nu\|\le H\).
The signed mass term in (WC2), when inserted in (WC1), has
magnitude at most \(\|a^{\rm mass}\|H\). Balance gives
\(\|a^{\rm mass}\|\le\sqrt2\,m\). Consequently the sum of this
signed term, the frozen mixed term, and the part of \(4mX\)
involving \(H\) is at most \((3\sqrt2+740q_0\sqrt3)mH
 \le (43/10)mH\). Write \(\epsilon=1/4000\).
Young's inequality gives
\[
 \tfrac{43}{10}mH\le \frac{2\epsilon}{5}h^2H^2+
              \frac{5(43/10)^2}{8\epsilon}\frac{m^2}{h^2},\qquad
 740 q_0m\sqrt{E_G}\le\frac12h^2 E_G+
                   \frac{740^2q_0^2}{2}\frac{m^2}{h^2}.
\]
The sum of the remaining positive central coefficients is at most
\(2+6 r q_0^2+5(43/10)^2/(8\epsilon)+(740^2/2)q_0^2\).
The central regret coefficient is at least \(.89/(4q_0)\),
which exceeds this sum by more than one for \(q_0\le4\cdot10^{-6}\).
Therefore
\[
 S_r(A)-S_r(T)\le
   -\frac{\epsilon}{10}h^2 H^2-\frac12h^2 E_G-\frac{m^2}{h^2}.
 \tag{WC3}
\]
Equality forces \(H=0\) and then all exterior circular masses
equal \(1/3\). The equal-mass anchor identity and \(E_G=m=0\)
identify the chosen simplex almost everywhere.

## A weighted exclusion allowing small exceptional sets of radii

For any radial profile, let \(\mathcal B\) be the set of radii
where some circular mass is below \(1/4\), excluding the core.
Define
\[
  \mathcal L_{\mathrm{bad}}
    = \int_{\mathcal B}
         \left(\int e^{rxy}\,d\nu(y)\right)\|z(x)\|^2\,d\nu(x).
\]
On pairs touching \(\mathcal B\), use \(e^{rxy}\) as a bound
for the positive curvature and zero for the negative gain.
Relative to the right side of (WC1), this increases the pair
bound by at most
\(\frac12e^{rxy}(\|z(x)\|^2+\|z(y)\|^2)\).
On a good radius \(\|z\|^2\le1/24\), by convexity over the
clipped simplex. On a bad radius \(\|z\|^2\ge1/96\),
since one coordinate differs from \(1/3\) by at least \(1/12\)
and the other two must cancel that difference. Therefore, for
a pair touching the bad set,
\[
 \|z(x)\|^2+\|z(y)\|^2\le
 5\left(1_{\mathcal B}(x)\|z(x)\|^2+
        1_{\mathcal B}(y)\|z(y)\|^2\right).
\]
This adds at most \(5h^2\mathcal L_{\mathrm{bad}}\) to (WC3).
In particular strict comparison still holds if
\(\mathcal L_{\mathrm{bad}}\le H^2/400000\). The definition of
\(H^2\) uses the lower row on the slab containing \(r\).
Every nonsimplex maximizer with stability at least the simplex
must violate this weighted condition. This shows which bad
radii a further localization argument needs to control.

[Score-level entrance test and obstruction to scalar proximity](THREE_CELL_WIDTH_CUBE_LOCALIZATION_BRIDGE.md)
