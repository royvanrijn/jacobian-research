# A directed two-probe local comparison at correlation 0.95

At \(r=.95\), the aligned-arc gain is strictly negative for every
nonconstant balanced width profile satisfying
\[
 s=(|\beta_1|^2+|\beta_2|^2)^{1/2}\le1/10000 .
\]
Here \(\beta_1,\beta_2\) are the centered label moment vectors
against the two degree-100 Laguerre probes specified in the input.
This includes profiles that reach the faces of the width simplex.

## Two-probe radial and angular price

The degree-100 sharp-row radial comparison uses tau_1=.69,
tau_2=.126, c=.89848 and a finite coefficient .89789. The
reciprocal-weight Gram and omitted tail are verified first.

For each angular harmonic h_m=a_m(p_i)-a_m(1/3), use the phase
test d_m sum_j beta_ji Z_j, where d_m=cos(m pi/3) and Z_j are
the two rational step functions in the pressure input. Retain the
first 100 Gamma degrees and harmonics 1 to 36 in the variance.
For the first 16 degrees, apply weighted Cauchy--Schwarz to the
residual h_m-d_m sum_j beta_ji Z_j. The positive core and negative
outer weights have reciprocal normalization exactly one, as in
the one-probe price certificate. For each degree the negative
set starts at the larger of that degree threshold and the
common tail threshold. The two sets are disjoint. Writing \(w\)
for the signed weight, \(\int (1-w)^{-1}\,d\mu_n=1\) entails
\[
 \operatorname{Var}_{\mu_n}(u)\ge \int w |u|^2\,d\mu_n
\]
by Cauchy–Schwarz, applied to the mean of \(u\). In the unweighted
degrees take \(w=0\). [Weighted variance for phase pricing](THREE_CELL_RADIAL_ANGULAR_CHORDS.md)

Expand the squares and use two projected-moment identities and
ordinary balance. Write B for the 2-by-3 matrix of moments. The
resulting bound is

    X_r(p) <= tr(B^T Q B) + integral [ B:L(t,p) - C(t,p) ] dnu.

The exact 2-by-2 Q consists of the radial penalties, the two
moment-price rows, the covariance matrix of the retained step
tests, and the signed local residual-test cross moments. The
checker computes the step cross moments using Gamma survival
values. The column of L for label i has width response formed
by the radial and balance prices multiplying z_i and by the
signed Fourier step responses multiplying h_m(t,p_i). The common
cost C keeps the sharp-width diagonal minus c d_sh |z|^2 and the
signed squared-frequency costs. The latter appear with both signs.

## Joint support on a radial panel

Let v=min(sqrt(t),1), put y=v/s, and let bar C=C/v. The
normalized pointwise expression to bound is

    y (B/s):L - bar C y^2.

Choose an exact unit row e_1 in the two-dimensional probe space
parallel to the midpoint of the panel tangent response, and its
perpendicular e_2. The checker uses a nonnegative reference
lambda from that midpoint and a directed lower quadratic cost.
These choices impose no restriction on B or p.

Let P_i upper bound the Euclidean centered label norm of e_i^T L.
Let C_0>0 lower bound bar C, and take y_min as the panel lower
bound v_left/(1/10000). Put R_P=sqrt(P_1^2+P_2^2), and
x=C_0 y_min/R_P when R_P>0. If x>=1 this width contributes at
most zero. Otherwise set chi=1 for x<=1/2, and chi=4x(1-x) for
1/2<x<1. Then

    sup_{y>=y_min} [y ((B/s):L) - C_0 y^2]
    <= chi [P_1 |e_1^T B/s|+P_2 |e_2^T B/s|]^2/(4 C_0).

The clipping factor follows by maximizing a scalar quadratic
over y>=y_min. For a fixed cost the ratio of clipped to
unrestricted maximum is nondecreasing in the nonnegative
linear coefficient. Bound that coefficient by R_P when
evaluating the ratio.

For a=chi P_1^2/(4 C_0) and b=chi P_2^2/(4 C_0), take theta
as the nonnegative root of

    theta^2 + (lambda-a-b)theta - b lambda = 0.

Then a/(lambda+theta)+b/theta<=1, with the continuous
interpretation if theta=0. Weighted Cauchy--Schwarz bounds the
expression by tr((B/s)^T M(B/s)) with
M=lambda e_1 e_1^T+theta I. The panel checker takes the largest
theta needed over its full width range.

For small widths use the exact signed quadratic and cubic Taylor
terms of the centered Fourier responses and the exact cubic
coefficient of C. In each width band, C/|z|^2 has a strictly
positive lower coefficient, and P_i/|z| have directed upper
bounds. The clipping lower bound for x uses the lower width in
that band. Bins become finer at zero to retain the effect of
small s.

For larger widths, round dependently to grid widths of sum one.
Lower the cost and raise each projected response norm by its
interpolation error. The diagonal lattice retains harmonics through
80 within the first 100 polar degrees. Those omitted harmonics need
a correction because their individual signs can differ. The squared
amplitude has second derivative bounded by two, and balance of the
three widths cancels its first derivative at equal widths. Thus the
absolute sum of each omitted harmonic is bounded by the squared
width deviation. Maximizing the normalized Gaussian monomials gives
a total coefficient below \(9.712\cdot10^{-18}\), which the checker
subtracts from the lattice cost. For any fixed B/s the supremum of
the supporting quadratic over y>=y_min is convex in these three
scalar arguments. Hence the same panel matrix bounds the
interpolated support. Simplex faces are included.

Integrate the matrices under dnu/v using exact radial panel
masses. Beyond sqrt(t)=4, the fixed test steps vanish, and every
retained Gamma row is decreasing. The 2-by-2 polynomial tail
is integrated by Gaussian power recurrences. A quadratic
Young inequality adds the bounded angular response tail
while retaining the joint orientation of the two polynomial
pressures.

The executable verifies that Q plus the integrated matrix is
less than -I/250 in positive semidefinite order. Hence for s>0,
the aligned excess is strictly negative. For s=0 the radial
bound and sharp diagonal yield the same strictness directly.

## Replay

Run from the repository root.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d950_matrix_pressure.py

[Checker](check_three_cell_d950_matrix_pressure.py)
· [Pressure input](three_cell_d950_matrix_pressure.json)
· [Degree-100 radial input](three_cell_d950_rank_two.json)

The checker opens the two companion JSON inputs beside itself.
It verifies a positive pivot greater than \(.0156227\) after
reserving \(s^2/250\).
It uses the fine sharp angular diagonal and its reciprocal Gram,
the high-order Gaussian power recurrence, the physical Laguerre
probe normalization, and the signed small-width and dependent
rounding comparisons described in the existing radial-angular
price proof.

Global optimality at \(.95\) requires a comparison for the profiles
outside the displayed moment ball.
