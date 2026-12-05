# Radial agreement bounds and a uniform high-correlation mixing exclusion

For balanced planar three-cell Gaussian partitions, write \(p_i(R)\)
for the circular widths and put
\[
  M=1-\int_0^\infty\sum_i p_i(R)^2 R e^{-R^2/2}\,dR.
\]
Every profile with \(M\le 17/200\) is strictly suboptimal for every
\(\rho\in[.88,1)\). More precisely,
\[
           S_\rho(T)-S_\rho(A)>\frac{\arccos\rho}{250}.         \tag{RAR1}
\]
The same result holds for the sum of the three
independently aligned arc stabilities, even if those arcs
overlap. The proof uses a finite radial agreement comparison
on \([.88,.97]\) and a rotation chain to cover the rest of the
range. It requires no stationarity or endpoint hypothesis.

## Radial agreement with the exact Mehler kernel

Write \(d=1-r^2\) and \(\nu(dR)=R e^{-R^2/2}dR\). Averaging the
planar Mehler kernel over the angle between the two endpoints
gives the radial kernel against \(\nu\otimes\nu\):
\[
 M_r(R,S)=\frac1d \exp[-r^2(R^2+S^2)/(2d)] I_0(rRS/d).
\]
Here \(I_0(z)\) is the circular mean of \(\exp(z\cos\theta)\).
For a radial fractional assignment \(p_i\) with sum one and
ordinary means \(1/3\), its radial stability is the integral
of \(M_r(R,S)\sum_i p_i(R)p_i(S)\).
Approximate the kernel on \([0,T_0]^2\) by interpolation to the
endpoints and midpoint of each equal cell of width \(\ell\).
Use \(T_0=9/2\) in the replay. In each coordinate use the
nonnegative Bernstein weights \((1-u)^2,2u(1-u),u^2\) on the
normalized cell coordinate \(u\). The control stencil is the
two endpoint values and the middle control
\(2f_{\rm mid}-(f_{\rm left}+f_{\rm right})/2\).
Merge the endpoint weights of consecutive cells, and add an
exterior node with zero kernel row. If \(\psi_a\) is a node
weight, let \(\omega_a=\int \psi_a\,d\nu\) and put
\(p_{ai}=\int \psi_a p_i\,d\nu/\omega_a\). The interpolated
objective is
\[
 \sum_{a,b}\omega_a\omega_b K_{ab} F_{ab},
 \qquad F_{ab}=\sum_i p_{ai}p_{bi},
\]
where \(K\) is the Mehler kernel after applying both stencils.
The ranged variables satisfy \(0\le F_{ab}\le1\),
\(F_{aa}\ge1/3\), and \(\sum_b\omega_b F_{ab}=1/3\).
For \(a<b<c\), the same-label events for three independent
label draws of laws \(p_a,p_b,p_c\) satisfy
\(F_{ab}+F_{bc}-F_{ac}\le1\).
This is the same agreement argument as for the
[one-dimensional certificate](THREE_CELL_ONE_DIMENSIONAL_BAND.md).
The checker uses signed rational prices on the mass equations
and nonnegative rational prices on selected triangle inequalities.
It bounds the resulting residual objective by maximizing
each coefficient over its variable interval, so it requires
no numerical solver or unverified optimum.

## Cubic interpolation under the radial Gaussian measure

The normalized quadratic Peano kernel for the error \(f-If\)
at evaluation variable \(v\in[0,1]\) and derivative variable
\(u\in[0,1]\) is
\[
 {\cal K}(v,u)=\frac12\left((v-u)_+^2-
                     I_v[(v-u)_+^2]\right).
\]
Its sign in \(v\) is the sign of \(v(v-1/2)(v-1)\), by the
interpolation remainder for functions with nonnegative third
derivative, applied by smoothing the truncated square.
For \(u\le1/2\), interpolation exactness on the untruncated
square gives
\[
 {\cal K}(v,u)
  =\tfrac12\big[(1-2v)(1-v)u^2-(u-v)_+^2\big].
\]
Integration with the sign just described gives
\(\int_0^1|{\cal K}(v,u)|\,dv=u^2/8-u^3/6\) for \(u\le1/2\).
Reflecting both variables gives the formula at \(1-u\) when
\(u\ge1/2\). The absolute integral is therefore at most \(1/96\).
On the first radial cell the factor \(R\) in the Gaussian
density requires a different transport estimate:
\[
    \frac1u\int_0^1 v|{\cal K}(v,u)|\,dv \le \frac3{128}.
\]
Indeed for \(0<u\le1/2\), bounding \(v\le1\) gives
\(u/8-u^2/6\), whose maximum is \(3/128\).
For \(1/2\le u\le1\), the \(1/96\) estimate gives \(1/48\).
The zero endpoint follows by a limit.

Consequently the weighted absolute interpolation error in
one variable is bounded by the \(L^1(\nu)\) norm of the
third derivative with the following local multipliers:
\[
 g_0=\frac{3\ell^3}{128}e^{\ell^2/2},
 \qquad
 g_1=\frac{2\ell^3}{96}e^{T_0\ell}.
\]
On the first cell these follow by dividing the evaluation
density by the derivative density and applying the preceding
weighted estimate. On the other cells the factor \(R\)
changes by at most two and the exponential density ratio is
at most \(e^{T_0\ell}\).

The Gaussian score identities give derivative bounds for the
radial kernel with no truncated-tail singularity.
Fix the two endpoint angles and differentiate the full
planar Mehler density along the rays. The first log multiplier
at \(X\) is \(A=(r/h)(Z\cdot X/|X|)\), \(h=\sqrt d\), where
\(Y=rX+hZ\) and \(Z\) is independent standard Gaussian.
Thus its conditional law at each \(X\) is \(N(0,\kappa)\),
\(\kappa=r^2/d\), and the reverse multiplier \(B\) has the
same marginal law. The mixed log derivative is
\((r/d)\cos\theta\), with \(\theta\) the angle between the
endpoints, and each unmixed second log derivative is
\(-\kappa\). The absolute third derivative integrated against
product radial Gaussian measure is bounded by
\[
 C_3=\kappa^{3/2}[8\phi(\sqrt3)+2\phi(0)].
\]
This follows by averaging the absolute full derivative
and using the third Hermite polynomial of a standard
normal. Restricting the derivative variable to the first
cell multiplies the bound by \(1-e^{-\ell^2/2}\), since
the conditional multiplier law does not depend on \(X\).

For the mixed derivative of order \((3,3)\), the absolute
integral is at most \(6(\kappa+r/d)^3\). To see this,
write \(H_j\) for the probabilists' Hermite polynomials
scaled to variance \(\kappa\) and \(c=(r/d)\cos\theta\).
The mixed multiplier is
\[
 H_3(A)H_3(B)+9c H_2(A)H_2(B)+18c^2AB+6c^3 .
\]
Bound \(c\) in absolute value by \(r/d\) and apply
Cauchy–Schwarz with the two marginal normal laws.
Averaging over the relative angle can only reduce the
integrated absolute derivative.

Decompose the tensor interpolation error into the two
one-variable errors minus their product. Using the
local multipliers for each single error and their maximum
for the product bounds the stability correction by
\[
 2e^{-T_0^2/2}
 +2 C_3\big[g_1+g_0(1-e^{-\ell^2/2})\big]
 +6\max(g_0,g_1)^2(\kappa+r/d)^3 .                              \tag{RAR2}
\]
The first term is the Gaussian probability upper bound for
at least one radius outside the interpolation cutoff.
The same-label kernel lies in \([0,1]\), so the absolute
interpolation error suffices for arbitrary radial fractions.

## Direct and rotation-chain comparisons

The total squared indicator norm is one, for both ordinary
partitions and the independently aligned arcs. Radial
projection gives label widths \(p\); the complementary
norm is \(M\). Thus stability is at most the radial bound
plus \(r^2 M+(r-r^2)W_1\).
Use the [first nonradial weight bound](THREE_CELL_HIGH_RATE_JOINT_LOW_MIXING.md#the-first-nonradial-weight)
\[
 W_1\le U(M)=\frac{16}{\pi^2}M^2
               \left(1+\log\frac{2}{3M}\right),
\]
with \(U(0)=0\), which is increasing on \([0,2/3]\).
To check a slab \([l,u]\), evaluate all kernel comparisons
and the nonradial eigenvalues at \(u\), using Hermite
monotonicity, and the simplex value at \(l\).
The replay proves a strict deficit for each direct cap
and a disagreement-to-angle ratio greater than
\(2409/5000=.4818\) for \(M\le17/200\) on every slab.

| Rates | Direct mixing cap | Lower bound on the disagreement-to-angle ratio for \(M\le17/200\) |
|---|---:|---:|
| \([.88,.90]\) | .145 | .5812 |
| \([.90,.915]\) | .140 | .5817 |
| \([.915,.93]\) | .125 | .5598 |
| \([.93,.9425]\) | .114 | .5399 |
| \([.9425,.955]\) | .093 | .4925 |
| \([.955,.96125]\) | .090 | .4849 |
| \([.96125,.9675]\) | .088 | .4818 |
| \([.9675,.97]\) | .091 | .4959 |

For the rotation extension, let \(\theta=\arccos\rho\),
\(\theta_0=\arccos(.97)\) and suppose \(\rho>.97\).
Choose \(n=\lceil\theta_0/\theta\rceil\).
Then \(n\theta\in[\theta_0,2\theta_0]\) and
\(\cos(2\theta_0)=.8818>.88\). The entire anchor is
inside the directed cover. For independent Gaussian \(X,Y\),
the process \(X_j=\cos(j\theta)X+\sin(j\theta)Y\)
has pair correlation \(\cos((j-k)\theta)\).
For each label its binary disagreement between the two
endpoints is bounded by the sum of the \(n\) consecutive
binary disagreements. Summing and dividing by two proves
\[
  1-S_{\cos(n\theta)}(A)\le n(1-S_\rho(A)).
\]
This argument is valid also for the individual aligned arc
indicators because the sum of their masses is one.
It transfers the same disagreement-to-angle bound to
every \(\rho>.97\).

Finally the simplex disagreement-to-angle ratio is at
most \(3/(2\pi)\). Each reference boundary ray is half a
line. A Gaussian rotation path of angle at most \(\pi/2\)
crosses such a line at most once, almost surely, and its
probability of crossing the supporting line is \(\theta/\pi\)
by the bivariate Gaussian sign formula. Conditional on the
normal path crossing at its given time, the independent
tangential position has equally likely signs. The chance
of crossing the ray is thus \(\theta/(2\pi)\).
The union bound over the three rays proves the comparison.
Since \(2409/5000-3/(2\pi)>1/250\), this proves (RAR1).

[Directed replay](check_three_cell_radial_agreement_rotation.py) ·
[Rational agreement prices](three_cell_radial_agreement_rotation.json.xz)

    .venv/bin/python -B research/plurality-stability/check_three_cell_radial_agreement_rotation.py
