# Finite triangle relaxation obstruction at .920

At \(r=23/25\), the degree-seven signed-head relaxation from
[angular-radial localization](THREE_CELL_D900_ANGULAR_RADIAL_LOCALIZATION_0920.md#a-finite-triangle-comparison-with-exact-angular-discretization)
has a feasible matrix with objective greater than \(2.9585\), above
the right-contact threshold \(2.77116\). The matrix obeys all finite
triangle inequalities, exact Gaussian balance, the range and diagonal
bounds, and the total variation bounds between the tested Bernstein
states. Its projected radial Gram lies inside the four-coordinate
low-positive D900 ray. The matrix violates both a four-state
three-label inequality and a positive-semidefinite angular Gram
inequality.

This is an obstruction to the specified finite relaxation. An
ordinary partition, a solution of all four-state inequalities, and
a right-contact maximizer do not follow from these data.

## Exact matrix and balance

Use 16 angular bins and degree-four Bernstein weights in the
square-root radial coordinate \(x=\sqrt t\). The endpoints are
\(0,1,2,63/20,49/10\). The 20 positive weights \(w_a\) on these
four intervals and the tail indicator sum to one. Write
\(p_a=\int w_a\,d\nu\), where \(d\nu(t)=e^{-t}dt\).
The 21 state indices, in increasing interval and Bernstein-index
order with the tail last, map to groups as follows.

\[
 (0,1,2,3,4,5,6,7,8,9,10,10,11,11,12,13,13,13,13,13,13).
\]

A function of a grouped state gives a function of each original state.
The [packet](three_cell_d900_triangle_obstruction_0920.json) supplies
1,582 integers for the symmetric array \(A_{ab,k}=A_{ba,-k}\),
divided by \(2^{34}\). The checker enumerates independent entries
lexicographically over the two groups and angle shift. The numerically
fitted entries only propose this exact input.

With \(\lambda_a=\sum_{g(c)=a}p_c\), set

\[
 \widehat F_{ab,k}
 =\frac{31}{32}A_{ab,k}
 +\frac1{32}\left[\frac13+\frac1{16}
                 \left(1_{\{k=0\}}-\frac1{16}\right)\right],
 \qquad
 r_a=\sum_b\lambda_b\overline{\widehat F}_{ab}-\frac13,
 \qquad
 \bar r=\sum_a\lambda_ar_a .
\]

An overline on \(\widehat F\) denotes the mean over the 16 shifts.
The replay uses \(F_{ab,k}=\widehat F_{ab,k}-r_a-r_b+\bar r\).
Its row means against \(\lambda\) equal \(1/3\) exactly since
\(\sum_b\lambda_b=1\). Arb bounds each entry correction in absolute
value by \(10^{-8}\). The checker tests triangles in the integer
array for \(\widehat F\) at all index and angle triples. The minimum
triangle slack after balance correction exceeds \(0.01900224\).
It also checks the range and the lower bound \(F_{aa,0}\ge1/3\).

For each pair \(i<j\) in the same interval with \(j-i\le3\), the
normalized Bernstein densities have a single crossing. In the
normalized interval coordinate \(u\), its odds are

\[
 \frac{u}{1-u}
   =\left(\frac{\binom4i p_j}{\binom4j p_i}\right)^{1/(j-i)}.
\]

Their total variation is the integral of the first density minus
the second below this crossing. The checker evaluates that integral
directly and bounds the largest absolute difference of the
corresponding matrix rows, including the balance correction. The
total variation slack exceeds \(0.02404\).

## Objective and the radial moment scope

For a degree-\(m\) Hermite radial factor of angular frequency \(\ell\),
use its degree-four Bernstein interpolant on each finite interval,
matching the five Chebyshev–Lobatto nodes, and set it to zero on the
tail. Apply the same interpolation to the two exact D900 probes
from the
[joint moment checker](check_three_cell_d900_joint_moment_0920.py).
For any interpolated probe with coefficients \(c_a\), define its
grouped moment multipliers \(v_g=\sum_{g(a)=g}p_ac_a\).
The finite coefficient for angular frequency \(\ell>0\) is
\[
  \frac{2\cos(2\pi\ell k/16)}{\operatorname{sinc}(\pi\ell/16)^2},
  \qquad \operatorname{sinc}(s)=\frac{\sin s}{s}.
\]
It counts the desired angular pairing together with its nonnegative
alias contributions for actual label fields. At angular frequency
zero the coefficient is one. The centered quadratic evaluation
subtracts \((\sum_gv_g)^2/3\) in that block. Cross evaluations subtract
the corresponding product of the two totals divided by three.
This uses exact zero-frequency conservation from independent
angular-bin jitter. The checker verifies \(Q_{\rm LP}>2.9585\)
for weights \((8-m)r^m\) on \(1\le m\le7\).
The contact threshold is
\(8(S_r(T)-1/3)-rS'_r(T)\), enclosed using the exact simplex formula.

For an actual partition and a scalar probe interpolation error
\(e(t)\), the centered radial probe vector changes by at most
\(\sqrt{2/3}\int |e|\,d\nu\). This follows by the integral triangle
inequality from \(|p(t)-\mathbf1/3|\le\sqrt{2/3}\). For the
signed head the analogous shared bound acts on the entire
coefficient vector before taking its squared norm, as in (AL7).
Both corrections enlarge the permitted relaxation or its upper
bound. The obstruction already has a strict positive excess
before applying any such correction. This conclusion requires no
floating-point estimate of a radial interpolation error.

The exact matrix gives a projected two-probe Gram with entries
approximately
\[
  G_{11}=.077238622,\qquad
  G_{22}=.001250952,\qquad G_{12}=.008366489.
\]
To locate it in the four-coordinate box, take \(y_1=.115\) and
\(x_1=(y_1+\sqrt{2G_{11}-3y_1^2})/2\), and set
\(u=(x_1,y_1-x_1,-y_1)\). Define \(J_0u\) by the cyclic
coordinate differences
\((u_3-u_2,u_1-u_3,u_2-u_1)/\sqrt3\). On the centered label plane
this vector is orthogonal to \(u\) and has norm \(|u|\). A
second vector with the specified Gram entries is
\[
 v=\frac{G_{12}}{G_{11}}u+
       \frac{\sqrt{G_{11}G_{22}-G_{12}^2}}{G_{11}}J_0u .
\]
The replay checks that \(x_2=v_1,\ y_2=-v_3\) give the coordinates
\((.226912399,.115;.024460068,.025524947)\) to the shown precision,
satisfying the first rectangle, \(x_2\ge0\), \(y_2\le.140\) and
\(y_2-(5/9)x_2\ge-.230\). These are coordinates representing
a projected Gram, with no assertion of a width law or partition
realizing the matrix.

## Constraints that reject the matrix

For any four endpoint states, four draws carrying only three labels
have at least one pair in agreement. This gives
\(\sum_{a<b}F_{ab}\ge1\) for the corresponding six pair entries.
On the four grouped state and shift pairs
\((1,0),(4,6),(13,0),(13,10)\), the displayed matrix violates the
inequality by more than \(0.17453\), with independent endpoints
also when a radial index repeats.

The discrete angular blocks of a genuine same-label kernel are
positive semidefinite. The integer vector
\((5,-44,-21,-12,-12,-12,-12,-12,-12,-12,-12,-12,-12,-12)\)
applied to the frequency-three block of the matrix instead gives
a quadratic form below \(-263.09\). The two failures identify
constraints absent from the triangle and total variation model.

In the floating-point grouped search, optimizing with all 348,782
distinct triangle rows produced a head value \(3.05095629\).
Adding the first 512 separated clique and centered-star rows
reduced this to \(3.04451229\). Adding 1,532 more such rows
reduced the upper to \(3.02560547\), while unadded clique and
star rows still had violations above \(0.10\). The experiment gives no
feasible matrix for the complete four-state relaxation.

## Replay

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_d900_triangle_obstruction_0920.py
~~~

[Checker](check_three_cell_d900_triangle_obstruction_0920.py)
· [Exact input](three_cell_d900_triangle_obstruction_0920.json).
