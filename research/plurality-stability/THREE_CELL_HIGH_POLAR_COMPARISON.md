# Polar comparison through correlation \(19/20\)

For \(91/100\le r\le19/20\), consider a balanced planar Gaussian
partition with three cyclically labelled arcs on almost every circle
outside the disk of radius \(\sqrt{1-r^2}/50\).
Suppose the three angular displacements from a centered regular
simplex, over all three rays and almost every exterior radius, admit
lifts in an interval of length \(53/100\) radians.
The partition on the central disk is arbitrary.
The regular simplex has strictly greater stability unless the
partition is a rotated simplex up to null sets.

Use the [wide polar comparison](THREE_CELL_WIDE_POLAR_COMPARISON.md)
with standardized central radius \(q_0=1/50\) and angular spread
\(W=53/100\). The expansion (WP1), the central regret (WP2), the
signed term \(-6 a\cdot b\), and the handling of the arbitrary
central assignment apply with these parameters. The needed change
is the directed upper bound for the two normalized radial operators.
Complete the square in the signed mass correction before bounding
its correlation dependence.

## A sharper interval bound for the mass correction

In a correlation slab let \(a_0,b_0\) be the proposed centers of the
finite panel components of the mass probes \(\mathfrak a,\mathfrak b\),
with Euclidean error bounds \(E_a,E_b\). The \(\nu\)-mass probe is
panel-constant. Write the remaining component of
\(\mathfrak a\) in its own orthogonal direction with length \(t\).
For a panel \([x_i,X_i]\), put \(\Delta_i=(X_i^2-x_i^2)/2\),
\(s=r^2\), and \(F_i(z)=\int_0^{\Delta_i}e^{zu}\,du\).
If the certified diagonal on that panel is
\(D_i=d_i e^{a^2 x_i^2/2}\), where \(a\) is the low endpoint
of the larger block of correlations, its squared contribution to
\(t\) is
\[
 t_i^2=\frac{1-r^2}{d_i}
 e^{(r^2-(1+a^2)/2)x_i^2}
 \left[F_i(2s-1)-\frac{F_i(s-1)^2}{F_i(-1)}\right].
\]
This follows by squaring the probe and subtracting the squared
projection onto the panel constant in \(L^2(\nu)\).
The bracket is \(F_i(-1)\) times the variance of \(e^{sU}\)
under \(e^{-u}\,du/F_i(-1)\) on \([0,\Delta_i]\).
For two values \(u\ge v\ge0\), the difference
\(e^{su}-e^{sv}\) increases in \(s\ge0\), as does its square.
The independent-pair variance formula therefore makes the bracket
nondecreasing. To bound the full \(t^2\) take the high slab endpoint
in the bracket and the exponential, and the low endpoint in
\(1-r^2\). The finite panel centers and their derivative enclosures
use the same formulas as in the wide polar proof.

Write the signed mass terms of \(C_1\) using an outward bound
\(-\gamma<0\) on their coefficient of
\(\mathfrak a\otimes\mathfrak a\) and put \(\beta=3/4\).
The resulting comparison is
\[
 -\gamma\big(\mathfrak a+\tfrac{\beta}{\gamma}\mathfrak b\big)^{\otimes2}
       +\tfrac{\beta^2}{\gamma}\mathfrak b^{\otimes2}.
\]
Let \(a_t=(a_0,t)\), \(b_*=(b_0,0)\), and \(v=a_t+\beta b_*/\gamma\).
For \(\eta=1/20\), the scalar inequality
\((u+w)^2\ge(1-\eta)u^2-(\eta^{-1}-1)w^2\) gives the upper
operator bound on the signed part
\[
 -(1-\eta)\gamma v^{\otimes2}
 +\tfrac{\beta^2}{\gamma}b_*^{\otimes2}
 +\left[
   \gamma(\eta^{-1}-1)(E_a+\beta E_b/\gamma)^2+
   \tfrac{\beta^2}{\gamma} E_b(2\|b_0\|+E_b)
   \right] I .
\]
Thus uncertainty in the negative probe enters quadratically.
The common component uses the same inequality directly on its
negative mass square, with error \(2(\eta^{-1}-1)E_a^2\).
Drop the nonpositive last diagonal in both finite matrices.
Their dependence on \(t\) is then affine, so it suffices to check
both endpoints between zero and the bound on \(t\).

## Directed cover

The larger rate blocks have endpoints
\(91/100,93/100,189/200,19/20\). Their panel kernels use the
endpoint formulas (WP1), the same eleven central panels and the
fixed rational exterior panels in the checker. For each block,
the checker verifies the relative row lower bound
\(D(x)\ge e^{a^2x^2/2}\min(x,1)/6250\) through \(x=140\).
Beyond that radius the continuous row bound remains
\(D(x)\ge e^{a^2x^2/2}/2\) by integrating \(y\in[ax-1,ax+1]\)
in (WP1). The ratio of the two comparison factors satisfies
\(\mathcal B/\mathcal A\le e^{-3axy/10}\), with the same tail
depth tests. In the Hilbert–Schmidt integral of the
wide comparison the radial Gaussian decay coefficient strictly
exceeds \(27/10000\). Taking that coefficient at radius \(140\)
bounds the tail operator norm by \(10^{-6}\).
The mass probes and central mixed probe have the corresponding
exponents at least \(.0115,.90,.89\), respectively.
The joint rank tail error is below \(10^{-6}\).
These estimates keep the full operator on the unbounded radial
space.

Every rate slab starts with width \(2/10000\), with both children
retained if its proposed factor does not pass.
For each finite matrix a binary64 Cholesky factor proposes the
spectral bound. The residual check includes an assembly norm
allowance \(10^{-8}\), using the outward scalar conversions and
the bounded products in the matrix construction, and the
\(100n^3 2^{-52}\) allowance for the factor product and residual.
The checker validates a finite spectral upper bound of \(.997\)
and a full mixed probe square below \(.0026\) in all three blocks.
Their combination with Young weight four and the two radial tail
errors is below \(.999\).
The central comparison keeps the original reserve \(m^2/100\).
As a result a positive mismatch or a nonconstant exterior
displacement in the centered rotation gauge has strictly positive
deficit.

[Directed replay](check_three_cell_high_polar_comparison.py)

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/check_three_cell_high_polar_comparison.py
~~~

## Nonlinear annular comparison near one

Consider the exact angular interpolation in (PH1) on an
annulus \([L,U]\), \(0<L<U\), in physical coordinates.
Write \(h=\sqrt{1-r^2}\), \(A=U-L\), and assume \(h\le A\).
Each interface is represented by a bounded measurable
angular displacement \(u_e(R)\). Let
\(M\) bound the oscillation of each \(u_e\) on the annulus.
The estimate applies to bounded measurable \(u_e\). Put
\[
           \Psi_\ell(v)=\min(v^2,\ell |v|),\qquad \ell=h/U.
\]
The favorable same-ray term in the integrated angular
Hessian, restricted to pairs in this annulus, is bounded below by
\[
 \frac{L^2e^{-1/2-U^2/(1+r)}}{120\pi^2 A(4A+MU)}
               h \sum_e\int_L^U |u_e-\overline u_e|^2\,dR .
\tag{AP1}
\]
Here \(\overline u_e\) is the uniform Lebesgue mean on the annulus.

In the notation of (PH1), write \(v=u_e(R)-u_e(S)\) and
\(\kappa=rRS/h^2\). The exact angle-integrated weight
times \(v^2\) is at least \(e^\kappa K_0 v^2\)
times \(\int_0^1(1-\tau)e^{-\kappa v^2\tau^2/2}\,d\tau\).
On \(0\le\tau\le\min(1/2,1/(\sqrt\kappa\,|v|))\),
the integrand is at least \(e^{-1/2}/2>3/10\).
The resulting integral is at least
\((3/20)\min(1,1/(\sqrt\kappa\,|v|))\).
Since \(\kappa\le U^2/h^2\), the numerator
\(v^2\min(1,1/(\sqrt\kappa\,|v|))\ge\Psi_\ell(v)\).
The angular normalization by \((2\pi)^2\) and
\(\lvert v_e\rvert^2=2\) in (PH1) give a same-ray
lower bound
\[
  \frac{3}{40\pi^2}\frac{L^2}{h^2}e^{-1/2-U^2/(1+r)}
       \iint_{\substack{R,S\in[L,U]\\ |R-S|\le h}}
                             \Psi_\ell(u_e(R)-u_e(S))\,dR\,dS .
\]
This uses \(e^\kappa K_0\ge L^2h^{-2}
e^{-1/2-U^2/(1+r)}\) on the indicated pairs.

For the scalar radial inequality, partition \([L,U]\) into
\(N=\lceil 2A/h\rceil\) intervals of equal length \(l=A/N\).
Then \(h/3\le l\le h/2\), and the points in adjacent cells
have separation at most \(h\). For any two endpoints
choose a chain through consecutive cells, using the
direct pair if both points belong to a single cell.
Split its increments into magnitudes \(\le\ell\) and
\(>\ell\), with sums \(G\) and \(B\).
The endpoint difference squared is bounded by
\[
 \min(M,G+B)^2\le2G^2+2MB
 \le 2(N+1+M/\ell)\sum_{\rm edges}\Psi_\ell(u_e(R)-u_e(S)).
\]
Average the endpoints independently uniformly on the
annulus and intermediate vertices independently
uniformly on their cells. For any one adjacent cell
pair, its normalized edge expectation is its product
integral divided by \(l^2\), and that edge appears
with probability at most one. For the direct pairs
the same argument uses within-cell integrals.
Thus, identifying \(\int|u_e-\bar u_e|^2\) as
\(A/2\) times the mean squared endpoint difference,
\[
  \int_L^U |u_e-\bar u_e|^2
  \le \frac{9A(4A+MU)}{h^3}
       \iint_{\substack{R,S\in[L,U]\\|R-S|\le h}}
                       \Psi_\ell(u_e(R)-u_e(S))\,dR\,dS .
\]
Combining the two bounds gives (AP1).

For angular displacement differences at most \(\pi/6\),
the adverse different-ray part of the Hessian is
dominated by \(K_0\). Its scalar pair weight involving
at least one radius \(\ge L\), before angular and
label factors, has total integral at most
\[
        2h^2e^{-L^2/(2h^2)} .
\]
Indeed \(K_0=(RS/h^2)\exp[-(R^2+S^2)/(2h^2)]\)
and a single endpoint constraint \(R\ge L\) gives
exactly \(h^2 e^{-L^2/(2h^2)}\).
Thus the nonlinear annular same-ray coercivity
retains its order \(h\) as \(r\) tends to one
without any assumed Lipschitz bound, and the
adversarial cross-ray energy far from the
vertex decays exponentially. The remaining terms are the common radial constants and the
centered vertex modes where the \(RS\) weight degenerates.

[Exact polar Hessian (PH1)](THREE_CELL_POLAR_INTERFACE_COMPARISON.md)
