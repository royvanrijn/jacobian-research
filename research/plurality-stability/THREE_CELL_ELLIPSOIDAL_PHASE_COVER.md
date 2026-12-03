# Stage-updated ellipsoid clipping for the radial comparison

An adverse width profile must lie in the residual ellipsoid of
the current radial form. A field separating that ellipsoid from
the label triangle gives an amplitude cap. Recomputing the
ellipsoid and its separating fields after each gain update is
substantially stronger than transporting a cap from the initial
row. The comparison below retains the corrected odd-degree
factors and the separate even phase gains.
[Residual ellipsoid](THREE_CELL_ELLIPSOIDAL_MODAL_CLIPPING.md)
· [Odd and even phase gains](THREE_CELL_JOINT_SHIFTED_PHASE_TILTS.md)

## A support inequality for each current row

Write \(H=L^2(W,dn)\) and use the necessary quadratic
condition of (EC1). Let \(\varphi\) be the current unit
balanced trial, \(P\) project off both \(\varphi\) and
the balance vector, and let \(C\) be the centered
finite feature map. For each test field \(w\) with three
label coordinates put
\[
 S_w=\int h_{\Delta_3-p_*}(w)\,W\,dn,\quad
 d_i=\langle w_i,\varphi\rangle_H,\quad
 Q_w=\sum_i \langle Pw_i,B^{-1}Pw_i\rangle_H .
\]
Here \(B=aI-PC C^{\mathsf T}P\) on the projected
subspace. For upper bounds \(e\ge\lambda-a\) and
\(b_*\ge\|PC C^{\mathsf T}\varphi\|_H\), and a lower
gap bound \(B\succeq\delta I\), the ellipsoid inequality gives
\[
 A\left[
    \sum_i v_i d_i-\frac{b_*}{\delta}
        \left(\sum_i\|Pw_i\|_H^2\right)^{1/2}
        -\sqrt{(e+b_*^2/\delta)Q_w}
   \right]\le S_w .
\]
Thus a positive directed lower bound on the bracket
gives a uniform cap for the amplitude in that label
direction interval. The code permutes the field
coordinates before testing the ordered directions.
This preserves both the support integral and the
quadratic residual cost.

For \(G_c=C^{\mathsf T}PC\), let \(M=aI-G_c\) and
\(h_i=C^{\mathsf T}Pw_i\). The finite dual expression is
\[
 Q_w=a^{-1}\left[\sum_i\|Pw_i\|_H^2
                         +\sum_i h_i^{\mathsf T}M^{-1}h_i\right].
\]
A dyadic trial \(g_i\) for the matrix inverse gives the
directed bound
\[
 h_i^{\mathsf T}M^{-1}h_i\le
   2h_i^{\mathsf T}g_i-g_i^{\mathsf T}Mg_i
   +\frac{\|h_i-Mg_i\|^2}{\delta}.
\]
The replay derives \(e,b_*,\delta\) from the current
centered radial Gram matrix. All inverse proposals are
checked through the displayed quadratic upper bound.

## Panel fields and the flat exterior

All test fields are constant on panels contained in \([0,8]\)
and zero outside. In scaled radial coordinates
\(dn=2y e^{-(1-\kappa)y^2}\,dy\) with \(\kappa=\rho^2\).
Consequently
\(\int_D y^j e^{-\kappa y^2}\,dn\)
is an incomplete gamma difference for every panel \(D\).
These same moments give the weighted panel masses
\[
 \int_D W\,dn=\frac14
     \sum_j q_j\int_D y^{j+1}e^{-\kappa y^2}\,dn
\]
when \(W=yQ(y)e^{-\kappa y^2}/4\).
The current row changes only the coefficients \(q_j\).
Ordinary panel masses for \(dn\) are enclosed by
monotonicity in \(\kappa\). The balance and modal
projections are orthogonal, so the exact two projected
overlaps can be subtracted from the field's squared norm.

The row outside \(y=10\) is the flat lower bound \(11/25\).
The Gram integrals, trial tail integrals, and priced
tilt bounds all use that same exterior.
[Flat radial row and trace tail](THREE_CELL_FLAT_ROW_SPECTRAL.md)

The initial bank consists of the retained ellipsoid
test fields. The procedure proposes fresh fields on 16
angular representatives at every third stage. For this
proposal it approximates projection onto the label
triangle in the current residual metric and retains
the two ordinary balance prices and two modal prices.
Only the resulting dyadic fields are used in the proof.
The retained receipt supplies them for replay. Thus
the feasibility argument uses no claim about the
accuracy of the numerical panel projection.

The amplitude cap is inserted before the signed clipping
and exact triangle bounds for the tilted moments.
Independently checked odd and even phase reserves then
change the next radial row and its Gram matrix.
The true angular rearrangement loss remains available
for the terminal comparison.

## Exact combined first-coefficient gain

Use independent circular arcs only for the upper comparison.
The first coefficient of their excess over the reference
simplex, normalized by \(C=\rho(1-\rho^2)/(2\pi)\), is
\(\lvert\mathbb E_{\mu_1}\sin(\pi p)\rvert^2-9/4\).
The first coefficient retained by the quadratic comparison is
\((5/4)|\mu|^2-(11/4)R\), where \(z=p-p_*\),
\(\mu=\mathbb E_{\mu_1}z\), and \(R=\mathbb E_{\mu_1}|z|^2\).
Indeed the first cosine moment in the difference term is
\(M_1=4/\pi^2\), and the sharp positive envelope gives
\(P_1=-3/(2\pi^2)\). The full available first-coefficient gain
relative to the quadratic comparison is therefore
\[
 F=\frac94-\left|\mathbb E_{\mu_1}\sin(\pi p)\right|^2
       -\frac{11}{4}R+\frac54|\mu|^2 .
\]
This replaces the entire previous first-coefficient gain. The
higher odd and even coefficients remain separate.

Let \(s_0=\sqrt3/2\), \(b=\pi/2\), and
\(c=9(s_0-\pi/6)\). For \(s\in[0,1]\),
\[
 \sin(\pi s)\le s_0+b(s-1/3)-c(s-1/3)^2 .
\]
The tangent remainder divided by \((s-1/3)^2\) is
\[
 \pi^2\int_0^1(1-t)\sin\big(\pi(1/3+t(s-1/3))\big)\,dt .
\]
For \(s\le1/3\), the integrand is increasing in \(s\),
so the minimum on this interval is its value at zero,
namely \(c\). On \([1/3,1]\) the integral is concave in
\(s\), and its endpoint values both exceed \(c\).

Write \(R_i=\mathbb E_{\mu_1}z_i^2\) and \(m=|\mu|\).
The vector of the three upper bounds
\(s_0+b\mu_i-cR_i\) is nonnegative, so it bounds the
squared sine-moment norm coordinatewise. Since
\(\sum_i z_i=0\), the raw second-moment matrix is supported
on the label plane. Its diagonal satisfies
\[
 \sum_i R_i^2\le R^2/2,\qquad
 \sum_i \mu_i R_i\ge -mR/\sqrt6 .
\]
For the first inequality, divide the raw matrix by its trace
and use convexity of the squared diagonal norm over its
rank-one decomposition. For a unit vector on the label
plane, \(\sum_i v_i^4=1/2\). The second inequality follows
from the first and \(\sum_i\mu_i=0\). Expanding the sine
bound yields
\[
 F\ge (a-\beta m-\gamma R)R-d m^2,\qquad
 a=2s_0c-\frac{11}{4},\quad
 \beta=\frac{2bc}{\sqrt6},\quad
 \gamma=\frac{c^2}{2},\quad d=b^2-\frac54 .
\]

Given directed caps \(R\le M\) and \(m\le m_*\), to establish
\(F\ge q(R-m^2)\), first fix \(m\). The difference
\[
 (a-\beta m-\gamma R-q)R+(q-d)m^2
\]
is concave in \(R\in[m^2,M]\). At \(R=m^2\) it is
nonnegative if
\(a-d-\beta m_*-\gamma m_*^2\ge0\).
At \(R=M\) it is a scalar quadratic in \(m\), whose minimum
on \([0,m_*]\) is checked at the endpoints and its
stationary point when the quadratic is convex. Directed
bisection in \(q\) gives the alternative first gain.
The verifier retains the larger of this and the previous
first gain, preserving the single allocation of the first
coefficient.

## A joint first tilted mean

The first tilt probe is
\(g=d\mu_1/(W\,dn)\). Modulo the balance vector this
equals the centered feature \(C_1/\sigma\), where
\(\sigma=\Gamma(3/2)\sqrt{k_1}\) and \(k_1\) is the
first retained rank-one coefficient. Put
\(\alpha=\langle g,\varphi\rangle_H\). Applying the
ellipsoid inequality to this linear functional gives
\[
 |\mu|\le A\left[
 |\alpha|+\frac{b_*}{\delta}\|Pg\|_H+
 \sqrt{(e+b_*^2/\delta)\langle Pg,B^{-1}Pg\rangle_H}
 \right].
\]
The bound holds for the whole centered label vector.
The same directed resolvent calculation supplies its
last term. Indeed
\(\|Pg\|_H^2=(G_c)_{11}/\sigma^2\) and
\(C^{\mathsf T}Pg=(G_c)_{\cdot1}/\sigma\).
The checker takes the minimum with its previous tilted
mean estimate before applying the first-coefficient gain.
This uses the ellipsoid already available to the amplitude
test.

## The high raw-moment range

For each label set \(d_i=\mathbb E_{\mu_1}p_i(1-p_i)\).
Then their sum is \(D=2/3-R\), and each \(d_i\le D/2\),
because it sums the two positive pair products incident
to that label. It follows that
\(\sum_i d_i^2\le D^2/2\).
The elementary sine inequality \(\sin(\pi x)\le4x(1-x)\)
on \([0,1]\) gives
\[
 |\mathbb E_{\mu_1}\sin(\pi p)|^2\le 8(2/3-R)^2 .
\]
For the scalar sine inequality, on \([0,1/2]\) the difference
\(4x(1-x)-\sin(\pi x)\) has increasing second derivative,
vanishes at each endpoint, has positive derivative at zero,
and has zero derivative at the right endpoint. Its derivative
therefore changes from positive to negative once inside the
interval. Reflection handles the other half.

On an interval of raw moments \(R\in[L,M]\), the quadratic
\[
 \frac94-8(2/3-R)^2-(11/4+q)R
\]
is concave. If it is nonnegative at the endpoints for
\(q\ge0\), then \(F\ge q(R-m^2)\) throughout this interval.
The final first gain takes the stronger of the previous
bound and these split comparisons. Each split uses the
quadratic sine envelope below \(L\) and the parabolic
bound above \(L\). Both account for the full first
coefficient once.

## Directed correlation comparison

The fresh ellipsoid checker covers \([18/25,1819/2500]\) in
24 adjoining slabs. The largest enclosed comparison norm is
\(1.996512161<1.999\). It also certifies the individual rate
\(73/100\), where the upper bound is \(1.967077358\).
At \(29/40\) the point comparison on its own terminates in
13 gain updates at \(1.950884942\).

Together with the established lower interval and dimension
reduction, this establishes unrestricted balanced three-cell
simplex optimality and uniqueness for every \(0<\rho\le1819/2500\).
The isolated \(73/100\) comparison is also unrestricted.
The angular equality case for constant widths gives the
regular simplex up to rotations, relabelling and null sets.

[Checker](check_three_cell_ellipsoidal_phase_tilts.py)
· [Retained receipt](three_cell_ellipsoidal_phase_tilts_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_ellipsoidal_phase_tilts.py --verify
~~~

## Parabolic continuation

The raw-moment split and joint tilted mean extend the direct
comparison through \([1819/2500,1497/2000]\) in 46 adjoining
slabs. The largest enclosed comparison norm is
\(1.997994666<1.999\). A fixed-field replay verifies each slab
using the retained rational probe fields, with the connected
cover checked at exact rational endpoints.

[Checker](check_three_cell_ellipsoidal_parabolic_first.py)
· [Retained continuation receipt](three_cell_ellipsoidal_parabolic_first_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_ellipsoidal_parabolic_first.py --verify --workers 6
~~~

## Directed comparisons near three quarters

With the joint first tilted mean and the raw-moment split, the
strict radial comparison holds on
\([7499/10000,15001/20000]\) and at \(94/125\).
The closed band uses two slabs meeting at \(3/4\).
The largest upper bound among the three retained cases is
\(1.996428823<1.999\). A separate point calculation at
\(3/4\) gives the upper bound \(1.990470302\).
These are direct global comparisons for balanced measurable
partitions and do not require a right-contact slope assumption.
The isolated rate \(94/125\) has no established interval to
its right in this calculation.

[Checker](check_three_cell_ellipsoidal_parabolic_first.py)
· [Retained higher-rate receipt](three_cell_ellipsoidal_parabolic_first_high_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_ellipsoidal_parabolic_first.py --verify research/plurality-stability/three_cell_ellipsoidal_parabolic_first_high_verification.json.xz --workers 3
~~~

## Directed interval cover

The [exact sine-moment gains](THREE_CELL_FIRST_SINE_MOMENTS.md)
supply an additional 31 rate slabs and points. Their
exact cover is \([1497/2000,7499/10000]\), \([15001/20000,15087/20000]\), \(151/200\).
The largest enclosed comparison norm is
\(1.998920913<1.999\).

The [coupled sine and higher-phase comparison](THREE_CELL_COUPLED_PHASE_GAINS.md)
gives the exact cover \([7543/10000,7601/10000]\).
The complete set of stage-updated receipts contains 151 slabs
and points. The exact union with the lower theorem establishes
global simplex optimality and simplex-unique equality throughout
\(0<\rho\le 7601/10000\) for balanced measurable Gaussian
three-cell partitions in every \(d\ge2\).


[Joint sine-moment checker](check_three_cell_ellipsoidal_sine_moments.py)
· [Retained sine-moment receipt](three_cell_ellipsoidal_sine_moments_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_ellipsoidal_sine_moments.py --verify --workers 4
~~~

## Voting consequence

At every fixed correlation in these proved intervals, a sequence
of balanced three-candidate voting rules with maximum voter
influence tending to zero has a limit superior for stability at
most the limiting stability of plurality. This follows from the
[Gaussian-to-discrete transfer, VT1](GAUSSIAN_DISCRETE_STABILITY_TRANSFER.md).
Deterministic plurality with a neutral tie-breaking rule is exactly
balanced, has maximum voter influence tending to zero and attains
the limiting value.
