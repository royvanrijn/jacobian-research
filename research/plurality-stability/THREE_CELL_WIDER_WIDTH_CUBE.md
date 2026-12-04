# Widening the circular-mass comparison with a finite Taylor mixture

Fix a width floor \(m_0\in[1/6,1/4]\).
Use the notation of (WC1)–(WC3), including the scaled radius
\(x=R/\sqrt{1-r^2}\), the Rayleigh measure \(\nu\), and the convention
of substituting equal widths in the central disk for the comparison
envelope only. On the full interval \([8985/10000,9028/10000]\),
the width floor \(m_0=47/200\) strictly suffices unless the partition is
a regular simplex. The allowed arbitrary disk is
\(B_{9\cdot10^{-6}\sqrt{1-r^2}}\).
This proof sharpens the Taylor kernels in (WC1).
The conditional hypothesis is that all three circular masses are
at least \(m_0\) outside that disk. The angular sets are unrestricted.

## Exact curvature and its finite mixture

The normalized Taylor curvature of the sum arguments for a
coordinate with negative width change is at most
\[
 P_-(\kappa)=\int_0^1 2(1-t)
      e^{\kappa\cos(2\pi/3-(2\pi/3-2\pi m_0)t)}\,dt .
\]
This follows because the negative sum endpoint is at least
\(2\pi m_0\), and cosine is decreasing on the whole segment
between that endpoint and \(2\pi/3\).
For a positive width change, the sum angle is between \(2\pi/3\)
and \(4\pi/3\), using \(m_0\ge1/6\).
The curvature is then at most \(e^{-\kappa/2}\).
As in (WC1), the sum of squares of the negative coordinates is
at most \(2/3\) of the whole squared norm. Hence the positive
kernel can be taken to be \((2/3)P_-+(1/3)e^{-\kappa/2}\).
The normalized negative kernel is bounded below by
\[
 N_-(\kappa)=\int_0^1 2(1-t)
                 e^{\kappa\cos(\pi(1-3m_0)t)}\,dt ,
\]
since the absolute difference of any matched widths is at most
\(1-3m_0\).

Split the Taylor parameter into eight equal intervals.
On one such interval \([t_0,t_0+d]\), its weights on the left
and right endpoint of a linear interpolant under \(2(1-t)\,dt\)
are exactly
\[
 w_L=d(1-t_0-d/3),\qquad w_R=d(1-t_0-2d/3).
\]
For \(P_-\), the cosine is bounded above by its secant plus
\((2\pi/3-2\pi m_0)^2d^2/8\), by the second derivative interpolation
bound. Chord convexity for the exponential gives an upper mixture
over its endpoint values, using \(w_L,w_R\).
For \(N_-\), the cosine is concave on the argument range
\([0,\pi(1-3m_0)]\subset[0,\pi/2]\).
The lower chord and Jensen give one lower exponential term with
weight \(w_L+w_R\), at the weighted mean of the two cosine
endpoint values. This yields finite mixtures \(P^+,N^-\) with
coefficients of total mass one each. The proof of (WC1) applies
to \(P^+,N^-\) with the same prefactor and all original volume terms.

## Directed operator enclosure over one rate slab

For an exponential coefficient \(c\), the exact row of
\(e^{cxy}\) under \(\nu\) is
\[
 1+cxs\,e^{c^2x^2/2}\operatorname{erfc}(-cx/\sqrt2),
 \qquad s=\sqrt{\pi/2}.
\]
On a slab \([\ell,u]\), lower-bound the row of \(N^-\) at
\(\ell\). Upper-bound rows for negative \(P^+\) exponents at
\(\ell\) and for positive ones at \(u\). Let \(a\) be the largest
exponent coefficient of \(N^-_\ell\) and \(A=1+a^2\).
Divide this lower difference by \(xe^{a^2x^2/2}\).
Each signed term now has a product of an exponential with
nonpositive quadratic coefficient and a monotone complementary
error function. On every radial cell use the appropriate two
endpoints to obtain a scalar lower row \(d_j\).
The constants in all the full rows cancel because their weights
sum to one. Beyond the cutoff \(L\) keep the first positive
\(N^-\) term, lower-bounded at \(L\) after normalization,
and subtract the positive \(P^+\) exponents using their upper
decaying exponential at \(L\) and \(\operatorname{erfc}\le2\).
Drop the remaining nonnegative parts. The lower row is
\(\underline D(x)=xd_j e^{a^2x^2/2}\) and
\[
 d\omega=d\nu/\underline D=d_j^{-1}e^{-Ax^2/2}\,dx .
\]
The replay checks every \(d_j>1/2\), including the tail.

The operator of a positive exponential is increasing in positive
semidefinite order with rate through its rank-one power series.
Place \(N^-\) and positive \(P^+\) at \(u\).
Use the negative \(P^+\) exponent terms at \(\ell\), with error
at most
\((u-\ell)\sum_{c<0}w_c|c|\int x^2d\omega(x)\).
The two-strip operator tail has the same Hilbert–Schmidt estimate
as (WC2), with maximum coefficient \(\tau\) of the upper mixture
and density multiplier two. In particular
\(q=A/2-2\tau^2/A>0\) is checked.
These bounds also justify convergence of the power series as
operators.

## Gaussian rescaling of the compact Galerkin problem

Use the unitarily equivalent Hilbert space with
\(d\omega_\tau=e^{\tau x^2}d\omega\)
and multiply each function by \(e^{-\tau x^2/2}\).
The exponential kernels and balance probes become
\[
 E_c(x,y)=e^{-\tau(x^2+y^2)/2+cxy},\qquad
 b_\tau(r,x)=e^{(r^2-\tau)x^2/2}.
\]
The replay checks \(A-2\tau>0\), \(\tau>u^2\), and the assumed
coefficient bounds \(|c|\le\tau\).
This rescaling does not alter the rank gauge's norm.

Write \(Q=\tau(x^2+y^2)-2cxy\).
The squared numerator of the first kernel derivative satisfies
\((\tau x-cy)^2\le\tau Q\), and similarly at \(y\).
Consequently
\(\left|\partial_{xx}E_c\right|\le (6/5)\tau e^{-Q/4}\);
indeed \(\max(1,Q-1)e^{-Q/4}\le6/5\)
by maximizing the positive branch at \(Q=5\).
For the sum of both pure derivatives of both mixtures use
\((24/5)\tau e^{-\tau(x-y)^2/4}\).
On radial cells of length \(\Delta\), the exponent uses the
minimum separation, at least \((|x-y|-2\Delta)_+\).
The squared interpolation norm is bounded by the square of
\(\Delta^2 (24/5)\tau/8\) times
\[
       2\,\omega_\tau([0,L])
                   \bigl(4\Delta+\sqrt{2\pi/\tau}\bigr).
\]
This follows by integrating the squared Gaussian in one coordinate
using the density cap two, and then the other coordinate.
The analytic row-cell moments for the hats use \(A-2\tau\).

For the balance probe, its \(x\)-second derivative has absolute value
at most \(\tau-r^2\). The radial interpolation error is thus
at most \(\Delta^2(\tau-\ell^2)\sqrt{\omega_\tau([0,L])}/8\).
The full rate-dependent probe is enclosed by the linear
interpolation of its two endpoint probes, plus
\((u-\ell)^2/8\) times its \(r\)-second derivative norm.
In unrescaled coordinates this derivative is
\((x^2+r^2x^4)e^{r^2x^2/2}\).
Its squared norm is bounded by integrating
\(4(x^4+u^4x^8)e^{-(A/2-u^2)x^2}\) on the half-line.
The two Gaussian moments are exact. The omitted balance tail uses
the same estimate as (WC2).
Using the two endpoint columns rather than one midpoint column
keeps the slab interpolation cost quadratic.

The remaining nodal hats, Gram normalization, and binary64
residual replay follow (WC2). Each node exponential across a
uniform row can be computed by multiplying the previous ball by
its constant step exponential. The common numerical rank vector
is checked at both endpoint balance columns. The approximate
rate-interpolated matrices lie in the convex hull of these two
certified upper matrix bounds. The rate interpolation error,
the spatial probe error and the tail all use the same common rank
vector norm.

Finally, directed cellwise row guards give
\(\underline D(x)\ge(2u s/3)x\) on the entire half-line.
They imply \(E_z\le3H^2\), and the verifier also checks
\(\|1\|_\omega<1\) by integrating directly with the old measure.
The verified operator norms are below \(2499/2500\) on the full
band, using 29 closed adjacent slabs. Thus in (WC3) take
\(\epsilon=1/2500\). For \(q_0\le9\cdot10^{-6}\), the signed mass
and frozen mixed terms and the \(H\) part of the central mixed error
together cost at most
\((3\sqrt2+740q_0\sqrt3)mH < 4.3\,mH\).
Use Young with coefficient \((49/100)\epsilon h^2H^2\)
for that product and \(\tfrac12 h^2E_G\)
for the part \(740q_0 m\sqrt{E_G}\).
Their squared central coefficients, together with the existing
central quadratic terms, are bounded by
\[
 2+6r q_0^2+\frac{(43/10)^2}{(49/25)\epsilon}
                     +\frac{740^2q_0^2}{2}.
\]
This is at least one below the central regret coefficient
\(r/(4q_0)\), throughout the supported range.
The final effective comparison retains
\(\epsilon h^2H^2/100\), \(h^2E_G/2\), and \(m^2/h^2\).
Equality invokes the same equal-mass anchor identity.

## Replay

From the canonical checkout example:

    OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/check_three_cell_wider_width_cube.py \
      --low 0.8999 --high 0.9001 --width 47/200 --pieces 8 --panels 1900

The full band scan and scalar core guards are reproduced with

    .venv/bin/python -Bu research/plurality-stability/verify_three_cell_wider_width_cube_cover.py

Establishing the width floor or an alternative exclusion for arbitrary
maximizers on this band remains open.
