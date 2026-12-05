# Quadratic radial interpolation for continuum width comparisons

The centered-arc energy has a finite upper comparison with a
radial error of third order in the mesh width, plus an explicit
angular monotonicity correction. A single label benefits from
a smaller error because its overlap is bounded by its own width.
The nodal means preserve Gaussian balance and allow arbitrary
variation within each radial cell.

At \(r=19/20\), with radial cutoff \(x=\sqrt t=7/2\), the directed
bounds below use the ordinary AP7 probe of that rate. There is
one extra variable for the omitted radial tail.

| Radial cells | Finite nodes | Total-energy error | Single-label error including the extra width-interpolation charge | AP7 transport error |
| ---: | ---: | ---: | ---: | ---: |
| 35 | 71 | .008459 | .000947 | .001396 |
| 50 | 101 | .002297 | .000242 | .001128 |
| 70 | 141 | .000732 | .000092 | .001058 |

The width-grid interpolation itself still has its ordinary
curvature charge, given below. With 70 cells the earlier absolute
linear-interpolation bound (JI3) is greater than .0222.
[Linear radial interpolation](THREE_CELL_RADIAL_JENSEN_INTERPOLATION.md)

## Positive radial weights and signed kernel controls

Use \(d=1-r^2,\ \kappa=r^2/d,\ q=2r/d\),
\(d\mu(x)=2x e^{-x^2}\,dx\), and the polar kernel
\[
 K(x,y,z)=d^{-1}e^{-\kappa(x^2+y^2)+qxyz},\qquad z=\cos\theta.
\]
Let \(I_2\) interpolate a radial function using the endpoints
and midpoint of each cell. On a cell with local coordinate
\(u\in[0,1]\), use the three Bernstein weights
\((1-u)^2,\,2u(1-u),\,u^2\).
The three coefficients of the interpolant are
\[
                 f_l,\quad 2 f_m-(f_l+f_u)/2,\quad f_u .
\]
Combine repeated endpoint weights across cells.
Write these weights as \(\psi_a\), their masses as
\(\omega_a=\int\psi_a\,d\mu\) and the corresponding linear
coefficient stencils as \(B_a\). The signed node kernels are
\(k_{ab}(z)=B_a^x B_b^y K(x,y,z)\).
For a width profile \(p\), set \(u_a=\int \psi_a p\,d\mu/\omega_a\),
including a tail indicator and its mean. These are legitimate
width vectors with exactly the original Gaussian quotas.
The tail has zero node kernel.

A signed control need not be nonnegative and nondecreasing
in \(z\). Replace it for the Jensen argument by
\[
 k_{ab}^{+}(z)=k_{ab}(z)+(-k_{ab}(-1))_+
                       +\int_{-1}^z(-k'_{ab}(v))_+\,dv.
\]
It is nonnegative, nondecreasing, and at least \(k_{ab}\).
Write \({\cal R}\) for an upper bound on the integral of the
difference, summed over \(\omega_a\omega_b\) and the angular law.
The same calculation below also gives a bound for the weighted
sum of the pointwise differences at \(z=1\).

By the arc primitive identity and separate concavity, the
true energy for the tensor interpolant is at most the energy
of its monotone majorants evaluated on the node means.
The upper comparison can then return to the signed
node kernels. For fixed means the total same-label overlap
at any angular shift is at most one, so the repair costs
at most \({\cal R}\), for either a total or an individual energy.
Thus the signed node energies plus the radial error and the
repair give valid outer bounds. Only the proof of Jensen
uses the monotone majorants.

## Third-order radial error

Let a cell have endpoints \(l,l+h\). For local variables
\(u=(x-l)/h,\ v=(s-l)/h\), the Peano kernel of \(I-I_2\) is
\[
 P(u,v)=\frac12\left((u-v)_+^2-
             4u(1-u)(1/2-v)_+^2-2u(u-1/2)(1-v)^2\right).
\]
Taylor expansion at the left endpoint gives the corresponding
integral against \(h^3 f'''(l+hv)\). For fixed \(v\) the sign of
\(P\) is the sign of \(u(u-1/2)(u-1)\) since the third divided
difference of the truncated quadratic is nonnegative.
One can obtain this sign by smoothing the positive point
mass that is its third derivative and then passing to the limit.
For \(0\le v\le1/2\), direct integration gives
\[
 M_0(v)=\int_0^1|P(u,v)|\,du=v^2/8-v^3/6,\qquad
 M_1(v)=\int_0^1u|P(u,v)|\,du=v^2/32-v^4/24.
\]
For \(v\ge1/2\), \(M_0\) is reflected and
\(M_1(v)=M_0(1-v)-M_1(1-v)\).
Thus \(M_0\le1/96\) and \(M_1(v)\le v/96\).
The latter inequality on the reflected half reduces to
\((1-2w)^2(1+3w-w^2)\ge0\) for \(w=1-v\).
Consequently the weighted cell integral against \(x\,dx\)
is bounded by the third derivative integral against \(s\,ds\)
times \(h^3/96\). Including the Gaussian exponential,
the resulting operator error is bounded in weighted \(L^1\) by
\[
                 g_3\int|f'''|\,d\mu,\qquad
                 g_3=h^3 e^{2Th}/96
\]
on \([0,T]\) for a mesh of maximum length \(h\).

Under the exact polar density,
\(A=\partial_x\log K=-2\kappa x+qyz\) and
\(B=\partial_y\log K\) are marginally \(N(0,2\kappa)\).
Indeed, condition on the first or the second Gaussian vector
respectively and use the residual in its radial direction.
In particular the conditional angular and second-radial
\(L^1\) norm of \(\partial_x^3K\) is the constant
\[
 C_3=(2\kappa)^{3/2}
         (8\phi(\sqrt3)+2\phi(0)),
\]
where \(\phi\) is the standard normal density.
The absolute third Hermite moment in this formula follows by
splitting its integral at \(0,\sqrt3\).
For a general total-energy comparison one may instead use
\(C_3\le(2\kappa)^{3/2}\sqrt6\).
The mixed sixth derivative has unconditional \(L^1\) norm
at most \(6(2\kappa+q)^3\).
In fact put \(C=qz\) and \(H_j\) for the probabilists'
Hermite polynomial scaled to variance \(2\kappa\).
Expanding the two-variable derivative gives the terms
\(H_3(A)H_3(B)\), \(9C H_2(A)H_2(B)\),
\(18C^2AB\), and \(6C^3\).
Cauchy–Schwarz and the marginal Hermite norms prove the
bound. Tensoring the two error operators and charging the
Gaussian probability outside the retained square gives
\[
 E_{\rm all}\le 2e^{-T^2}+2g_3 C_3+6g_3^2(2\kappa+q)^3 .
\]

For a single label the first-coordinate interpolation error
is multiplied by at most \(p(x)\), since this is an upper
bound for its angular overlap at all \(y,\theta\).
The pointwise Peano mass is
\(|u(u-1/2)(u-1)|/6\le1/(72\sqrt3)\).
Integrate the conditional derivative norm and use
\(\int p\,d\mu=1/3\). Do the same for the second
coordinate and pay the full mixed term. The single-label
radial error is therefore at most
\[
 E_{\rm label}=2e^{-T^2}+
          \frac{2 h^3 C_3}{216\sqrt3}+6g_3^2(2\kappa+q)^3 .  \tag{QRI1}
\]
The two first-coordinate terms use overlap only; they
impose no control on within-cell oscillation of \(p\).

## Certifying where the angular correction is needed

Consider a stencil pair with representative radii \(x,y\).
An active middle stencil in a cell of length \(h_x\) at \(x\)
has two endpoint ratios in either the value \(K\) or
the angular derivative \(\partial_z K=qxyK\).
Let \(\eta_x=h_x/(2x)\), and let
\(b_x=-2\kappa x+qyz\). The average ratio in that
coordinate, when the other radius is fixed, is bounded by
\[
  \frac{(1+\eta_x)e^{|b_x|h_x/2}
              +(1-\eta_x)e^{-|b_x|h_x/2}}{2}.
\]
The same bound for the value uses the smaller prefactor
\(\eta_x=0\). The suppressed factor \(e^{-\kappa h_x^2/4}\)
is at most one. A zero inactive radius makes the derivative
identically zero.
Fix \(\alpha<2\) with
\[
 (2-\alpha)^2>
                 \alpha^2(1-e^{-q h^2/4}).
\]
Take the intersection of the cosine intervals where each
active ratio is at most \(\alpha\). For each active \(x\)
this is the linear condition in \(z\)
\[
 |b_x|\le \frac2{h_x}\log
       \frac{\alpha+\sqrt{\alpha^2-1+\eta_x^2}}{1+\eta_x}.
\]
On that intersection the node kernel and its derivative
are nonnegative. For one active stencil the normalized
control is \(2-U_x\) where \(U_x\) is the average endpoint
ratio. For two active stencils its normalized value is
\((2-U_x)(2-U_y)\) plus a cross correction with magnitude
on the negative side at most
\(U_xU_y(1-e^{-q h_x h_y/4})\).
This follows from the factor \(e^{qz\,\Delta x\Delta y}\)
at the four corners. The chosen inequality for \(\alpha\)
pays this negative correction.

If the checked safe interval is \([\ell,u]\), bound the
negative derivative outside it by retaining the negative
coefficients of the signed stencil. For a kernel summand
\(-c K_{pq}(z)\), \(c>0\), its contribution to the integrated
repair is at most
\[
 c\left[K_{pq}(\ell)-K_{pq}(-1)
     +\frac{\arccos u}{\pi}\bigl(K_{pq}(1)-K_{pq}(u)\bigr)\right].
\]
The factor \(\arccos u/\pi\) is the largest angular tail
probability on that upper interval. If the safe interval
is empty use the full derivative integral.
With the angular factor replaced by one this also
bounds the maximum repair at \(z=1\).
The checker charges the negative baseline at \(z=-1\)
and evaluates these exponential endpoint differences.
Inactive pairs already have the required monotonicity.

For a subsequent width interpolation as in
[conditioned annular comparisons](THREE_CELL_CONDITIONED_PAIR_WIDTHS.md),
the pure width curvature of the repaired kernel is at most
\(k^+_{ab}(1)/2\). The additional variance charge from
repairing this curvature bound is at most one eighth
of the pointwise repair mass, using
\(\operatorname{Var}(p)\le1/4\). The table includes that
charge. The remaining usual width variance can use
the row of \(\max(0,k_{ab}(1))\).
The probe bound in the table applies the cubic
weighted error to its exact polynomial in \(\sqrt t\)
and bounds its omitted tail by Cauchy–Schwarz. For the
centered width of a single label the absolute multiplier
in that estimate is at most \(2/3\).


## Retaining the joint angular assignment

The same radial interpolation can retain all three angular labels
simultaneously. Write \(f_i(x,\theta)=1_{A_i}(x,\theta)\) and set
\[
 F_{ai}(\theta)=\frac{1}{\omega_a}
      \int\psi_a(x) f_i(x,\theta)\,d\mu(x).
\]
Include the radial tail as before. Each \(F_a\) is simplex-valued,
and the exact balance constraints are
\(\sum_a\omega_a\int F_{ai}\,d\sigma=1/3\).
Fubini gives the stencilled agreement energy exactly as
\[
 {\cal S}_{I}(F)=
 \sum_{a,b,i}\omega_a\omega_b
  \iint F_{ai}(\theta) k_{ab}(\cos(\theta-\xi))
     F_{bi}(\xi)\,d\sigma(\theta)d\sigma(\xi).
\]
Thus \(|S_r(A)-{\cal S}_{I}(F)|\le E_{\rm all}\)
before the monotonicity correction. This use of the signed controls
needs neither the correction nor independent arc alignment.

Let \(G_m\) be the matrix of angular Fourier coefficients of the
node kernels for \(m\in\mathbb Z\), conjugated by
\(\operatorname{diag}(\sqrt{\omega_a})\).
It is positive semidefinite. At the original stencil radii the
entries are
\[
 d^{-1}e^{-\kappa(x^2+y^2)} I_{|m|}(qxy)
\]
and the power series of \(I_{|m|}\) expresses this matrix as a
positive sum of rank-one matrices. Applying identical stencils
in the two coordinates is a congruence. The zero tail row
does not affect positivity.

For any \(\tau>0\), the generating series for \(I_{|m|}\) gives
\(I_{|m|}(z)\le \exp(z\cosh\tau-|m|\tau)\) for \(z\ge0\).
The sum of absolute coefficients of each stencil is at most
three. Using \(2xy\le x^2+y^2\) for the stencil radii in
\([0,T]\) gives
\[
 \operatorname{tr}G_m
 \le \frac9d
   \exp\bigl((q\cosh\tau-2\kappa)T^2-|m|\tau\bigr).
\]
The full weighted angular Parseval mass
\(\sum_{m,a,i}\omega_a|\widehat F_{ai}(m)|^2\) is at most one.
The sum of all discarded energies above order \(M\) is therefore
at most
\[
 E_{\rm ang}(M,\tau)=\frac9d
   \exp\bigl((q\cosh\tau-2\kappa)T^2-(M+1)\tau\bigr).
                                                        \tag{QRI2}
\]
For \(r=19/20,\ T=7/2,\ M=160,\ \tau=1/2\), the directed
bound is \(E_{\rm ang}<3\cdot10^{-15}\).

The retained angular objective is a positive quadratic form of
the joint Fourier moments with exact ordinary balance. Its support
function can be bounded by a priced assignment of the three
labels on each node circle. The same optimization covers all
fractional node circles. For finitely many probes, each such
circle can be rounded by splitting fine angular intervals into
ordinary label sets with the prescribed interval masses. Uniform
continuity of the probes gives convergence while preserving balance
exactly. This describes a compatible finite-feature upper comparison
with only the errors in QRI1 and QRI2 for the corresponding
single-label and angular controls. The total comparison uses
\(E_{\rm all}\) in place of QRI1. Excluding competitors still requires
controlling the maximum over this moment body and entering a
strict local basin.


For any reference simplex \(T\) on this same plane, averaging
in radius also preserves its label distance exactly:
\[
 \frac12\sum_{a,i}\omega_a\int|F_{ai}-1_{T_i}|\,d\sigma
 =\gamma\{A\ne T\}.
\]
Indeed \(1_{T_i}\) is constant in radius and takes only the
values zero and one, so the absolute value commutes with each
radial average. Include the tail row, even though its energy
is omitted. This supplies a linear distance functional for
every fixed pose in the full nodal model. It does not give a
pointwise bound on the original widths within individual cells.

[Directed error checker](check_three_cell_quadratic_radial_interpolation.py)

    .venv/bin/python -B research/plurality-stability/check_three_cell_quadratic_radial_interpolation.py
