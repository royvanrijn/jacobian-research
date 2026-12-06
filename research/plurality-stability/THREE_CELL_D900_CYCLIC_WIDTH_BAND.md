# A cyclic width comparison throughout [.892, .995]

Let \(f_i=1_{A_i}\) be an ordinary balanced planar three-partition and
let \(p_i(t)\) be its circular widths in the radius coordinate
\(t=|x|^2/2\), with \(d\nu(t)=e^{-t}\,dt\). Take \(q(t)\) to be the
second MW1 reference's width profile, recorded under
outside_reference in the exact packet. Its two physical D900 head
pairs at .920 are near \((.21348063,.12121704)\) and
\((.07682745,.10326382)\). The reference belongs to the low positive
ray beyond the width cuts checked in MW1. [Exact reference and prior
scope](THREE_CELL_D900_TRANSPORT_WINNER_TUBE_0920.md).

For every \(r\in[223/250,199/200]=[.892,.995]\), every such partition
with
\[
             \|p-q\|_{L^2(\nu;\mathbb R^3)}\le \frac{49}{2000}
\]
has \(S_r(f)-S_r(T)<-57/100000\). Only the widths are constrained.
The comparison covers arbitrary angular assignments on the entire
width ball and does not assume stationarity. The alternative finite-predicate comparison below also covers widths at distance greater than .28 from the reference.

## Angular mass required by cyclic averages

For an integer \(k\ge2\), average \(f\) under rotations by
multiples of \(2\pi/k\), obtaining \(f^{(k)}\). Its values belong
to the lattice
\(\Lambda_k=\{x\in\Delta_3:kx_i\in\mathbb Z\}\).
The radial projection of \(f^{(k)}\) is \(p\). Hence
\[
 D_k(p):=\int\operatorname{dist}(p(t),\Lambda_k)^2\,d\nu(t)
       \le \|f^{(k)}-p\|_2^2.
 \tag{CB1}
\]
The right side is the mass in nonzero angular frequencies divisible
by \(k\). If the same angular component belongs to several divisibility
classes, its spectral weight must pay for all of them.

Write \(K=\{4,5,6,7,9\}\), \(\tau=r^3\), \(a=r-\tau\), and
\(b=r^2-\tau\). Choose nonnegative \(\lambda_k\) satisfying
\[
 \sum_{k\in J}\lambda_k\le
 \tau-r^{\operatorname{lcm}(J)}\qquad(\varnothing\ne J\subseteq K).
 \tag{CB2}
\]
A planar Hermite block of total degree \(m\) and nonzero angular
frequency \(\ell\) has \(\ell\le m\). Take
\(J=\{k\in K:k\mid \ell\}\). For nonempty \(J\), the common
multiple \(\ell\) is at least \(\operatorname{lcm}(J)\).
For empty \(J\) and \(m\ge3\), use \(r^m\le\tau\).
The degrees one and two use their exact rates. Consequently,
\[
 S_r(f)\le
 \langle p,T_r p\rangle+\tau(1-\|p\|_2^2)
      +aW_1(f)+bW_2^{\rm ang}(f)-\sum_{k\in K}\lambda_k D_k(p).
 \tag{CB3}
\]
Here \(T_r\) on radial fields is the Laguerre operator with
eigenvalues \(r^{2j}\). This accounts for a shared angular Parseval
mass. The divisibility condition allows every cyclic charge
simultaneously. [Polar Hermite expansion](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#gac6-positive-polar-features-with-an-explicit-compatibility-hierarchy).

For \(h(x)=\sin(\pi x)/\pi\), the magnitude of the \(\ell\)-th
angular coefficient of a set of width \(x\) is at most \(h(x)\).
Indeed the pushforward under \(\theta\mapsto\ell\theta\) has
density between zero and one and the same mass, and integrating
a projected cosine is maximized over its central arc.
Thus
\[
 W_1(f)\le B_1(p)=2\sum_i\left(\int\sqrt t\,h(p_i)\,d\nu\right)^2,\quad
 W_2^{\rm ang}(f)\le B_2(p)=\sum_i\left(\int t\,h(p_i)\,d\nu\right)^2.
 \tag{CB4}
\]
The factors follow by using \(\sqrt{2t}(\cos\theta,\sin\theta)\)
and \(t(\cos(2\theta),\sin(2\theta))\) as orthonormal bases.
[Sharp first angular moment cap](THREE_CELL_EXACT_ANGULAR_MOMENT_ENVELOPE.md).

## One upper bound shared by the whole width ball

Put \(\delta=p-q\) and \(\eta=\|\delta\|_2\). The radial
part of (CB3) has change bounded by
\[
 2\|(T_r-\tau)(q-{\bf1}/3)\|_2\eta+b\eta^2.
\]
Balance puts \(\delta\) in the centered subspace and its largest
radial eigenvalue is \(r^2\).

Let \(I_i=\int\sqrt t\,h(q_i)\,d\nu\) and
\(J_i=\int t\,h(q_i)\,d\nu\). The tangent inequality for the concave
\(h\) gives \(h(p_i)\le h(q_i)+\cos(\pi q_i)\delta_i\).
Its affine upper is nonnegative, so it remains an upper after
integration and squaring. For the weighted sum of the two cap
functionals in (CB4), the resulting linear derivative is
\[
 G_i(t)=\cos(\pi q_i(t))
       \left(4aI_i\sqrt t+2bJ_i t\right).
\]
Cauchy–Schwarz bounds the change in \(aB_1+bB_2\) by
\(\|G\|_2\eta+(2a+2b)\eta^2\), using
\(\int t\,d\nu=1\) and \(\int t^2\,d\nu=2\).

For each cyclic order, put \(d_k(t)=\operatorname{dist}(q(t),\Lambda_k)\).
The distance inequality gives
\[
 D_k(p)\ge D_k(q)-2\int d_k(t)|\delta(t)|\,d\nu.
\]
Summing the weights before applying Cauchy–Schwarz bounds the
increase in the negative cyclic terms by
\(2\eta\|\sum_k\lambda_kd_k\|_2\).

Apply these estimates to (CB3) and (CB4). The common upper
for \(S_r(f)-S_r(T)\) is
\[
\begin{aligned}
 &\langle q,T_rq\rangle+\tau(1-\|q\|_2^2)
 +aB_1(q)+bB_2(q)-\sum_k\lambda_kD_k(q)-S_r(T)\\
 &+\eta\left(2\|(T_r-\tau)(q-{\bf1}/3)\|_2+
       \|G\|_2+2\left\|\sum_k\lambda_kd_k\right\|_2\right)
 +(2a+3b)\eta^2. \tag{CB5}
\end{aligned}
\]
All estimates use the same radial profile. No upper bound on
an angular coefficient competes for extra copies of the unmeasured
mass.

## An alternative comparison using finitely many radial quantities

Let \(P_M^{\rm rad}\) be the radial projection through Hermite
degree \(2M\), and set \(D=\|q\|_2^2\). At each rate it also
suffices to require
\[
 \|P_M^{\rm rad}(p-q)\|_2\le 1/50,\qquad
 \|p\|_2^2\ge D-1/250,\qquad
 B_j(p)\le B_j(q)+1/100\quad(j=1,2),\qquad
 D_k(p)\ge (4/5)D_k(q)\quad(k\in K).                         \tag{CB6}
\]
The following choice of \(2M\) certifies a stability deficit
greater than \(1/10000\) for the whole region in (CB6).

| Closed correlation slab | Retained radial Hermite degree \(2M\) | Directed gain upper |
| --- | ---: | ---: |
| [.892,.920] | 40 | \(-.00125\) |
| [.920,.950] | 96 | \(-.000105\) |
| [.950,.980] | 128 | \(-.000230\) |
| [.980,.995] | 256 | \(-.00424\) |

To see this, put \(c=r^{2M+2}\) and write
\(E_{2j}(p)=\|P_{2j}p\|_2^2\) for the radial weights.
The radial part of (CB3) has upper
\[
 \tau+(c-\tau)\|p\|_2^2+\sum_{j=0}^M(r^{2j}-c)E_{2j}(p).
\]
Since \(c\le\tau\), use the lower norm bound in (CB6).
For the finite quadratic part the constant coefficient is fixed
by balance. Its increase from \(q\) is at most
\[
 \frac{2}{50}\left(\sum_{j=1}^M(r^{2j}-c)^2 E_{2j}(q)\right)^{1/2}
      +\frac{r^2-c}{50^2}.
\]
The remaining terms use the cap and cyclic comparisons in (CB6).
These inequalities do not require a radius bound on the unmeasured
radial coefficients.

### Explicit attainment outside the width ball

Work in the uniform radial survival variable \(y=e^{-t}\).
Leave \(q\) unchanged for \(0\le y<2^{-128}\).
On the remainder, divide each reference panel into \(2^{1200}\)
subintervals of equal length. Within each subinterval use the
reference width \(q\) on the first \(81/100\) proportion and then
the width \(e_i\) on proportion \((19/100)q_i\) for
\(i=1,2,3\), in label order. Denote the resulting width profile
by \(p\). This is a finite rational construction. Its mean on
each subinterval is exactly \(q\), so it preserves all Gaussian
masses. Consecutive arcs give an ordinary realization.

Replacing a width by a vertex increases the squared norm.
The integrands in (CB4) cannot increase, as \(h(e_i)=0\)
coordinatewise. For each \(k\), every vertex belongs to
\(\Lambda_k\), and each subinterval retains precisely \(81/100\)
of its original contribution to \(D_k(q)\). The untouched
tail keeps its entire contribution. Thus all three kinds of
inequalities in (CB6) follow.

On the changed region \(0\le t\le128\).
For \(1\le j\le128\), expansion of \(L_j(t)\) gives
\[
 |L_j'(t)|\le 2^{128}128^{127}.
\]
Indeed each coefficient after differentiation has magnitude
\(\binom ji/(i-1)!\), and the sum of the binomial coefficients
is at most \(2^{128}\). Multiplication by \(1/y\le2^{128}\)
bounds the derivative of \(L_j(-\log y)\) by \(2^{1152}\).
Its oscillation on each selected subinterval is at most
\(2^{-48}\). As the width differences average to zero there and
are bounded by one, each coefficient difference is at most
\(2^{-48}\) in absolute value after summing the subintervals.
The full degree-256 radial norm difference is at most
\(\sqrt{384}\,2^{-48}<1/50\). The norm above concerns the finite
projection only.

The squared distance of these widths from the reference is
\((19/100)\int_{y\ge2^{-128}}(1-|q|^2)\,dy\). This follows by
averaging \(|e_i-q|^2\) with probabilities \(q_i\).
The replay verifies the lower bound
\((19/100)(1-D-2^{-128})>(.28)^2\).
Consequently (CB6) excludes every angular realization of this
profile at every rate in the table, at width distance greater
than .28 from the reference.

## Directed replay

For \(k=4,5,6,7\) the checker takes \(\lambda_k=r^3-r^k\).
For \(k=9\) it takes \(3/4\) times the minimum of \(r^3-r^9\)
and \(r^3-\sum_{k=4}^7\lambda_k\). It checks (CB2) on every
rate slab. The nearest point in each lattice is obtained by rounding
down \(kq_i\) and then rounding up as many largest fractional
parts as needed to sum to \(k\). Rounding an entry farther than
its adjacent integers can be improved by redistributing a unit
to an entry rounded in the opposite direction. Among adjacent
roundings the squared cost of rounding up decreases with the
fractional part, giving the stated algorithm.

The profile is piecewise constant in radial survival coordinates.
Finite radial Hermite weights through degree 256 are evaluated
with directed Laguerre primitives. Its exact squared radial norm
minus the measured squared weights bounds the entire unseen mass.
The unseen energy is at most \(r^{258}\) times that mass, and its
contribution to the squared norm of the radial derivative is at
most \(\tau^2\) times the same mass. Incomplete gamma integrals
give the cap coefficients and the squared gradient norm.
[Directed radial primitive](check_three_cell_d900_antipodal_energy_0920.py).

The checker tests both comparisons on all 1030 closed slabs of width \(1/10000\).
The largest upper endpoint for (CB5) is below \(-0.00057217\).
At \(r=.940\), omitting the cyclic contributions from this
same upper formula gives a positive value above \(0.0005\).
That comparison of the two bounds does not assert feasibility
for a stronger relaxation without the cyclic cuts.

    .venv/bin/python -Bu research/plurality-stability/check_three_cell_d900_cyclic_width_band.py

[Directed replay](check_three_cell_d900_cyclic_width_band.py) ·
[Exact profile](three_cell_d900_transport_winner_tube_0920.json).
