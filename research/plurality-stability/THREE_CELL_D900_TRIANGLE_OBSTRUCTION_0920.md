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


## Full four-state and angular PSD obstruction

A second exact matrix satisfies the complete four-state same-label
constraints and every discrete angular PSD block, as well as the
balance, triangle, range, diagonal and total variation rows above.
Its projected signed head is greater than \(2.98449\) at \(r=.920\),
with excess greater than \(0.21333\) over the contact threshold.
Thus those two strengthenings together leave a feasible adverse
matrix.

For four endpoints, represent the pair agreements by six entries
in lexicographic edge order. The convex hull of their possible
values with three labels is given by the six nonnegativity
inequalities, twelve triangle inequalities, four centered-star
inequalities and the three-label clique inequality. The star
at endpoint \(i\) reads
\[
  \sum_{j\ne i}F_{ij}-\sum_{\substack{j<k\\j,k\ne i}}F_{jk}\le1,
\]
and the clique inequality requires the sum over all six edges to
be at least one. The checker verifies the hull description exactly.
It enumerates the independent choices of six active constraints
from the 23 halfspaces by fraction-free integer elimination and
checks that the feasible vertices are the 14 permitted partitions
of four endpoints. The halfspaces give a bounded polytope because
nonnegativity and the triangles imply that each edge is at most
one.

Use the same 14 grouped radial states, with probability vector
\(\lambda\). The [second packet](three_cell_d900_psd_quartet_obstruction_0920.json)
gives the 945 independent dyadic entries of an even array
\(A_{ab,k}=A_{ba,k}=A_{ab,-k}\), with denominator \(2^{34}\).
Set \(P=I-\lambda\lambda^{\mathsf T}/|\lambda|^2\) and define
the balanced neutral array
\[
 H_{ab,k}=\frac13+\frac1{16}
  \left[P_{ab}+\mathbf1_{\{a=b\}}
    \left(\mathbf1_{\{k=0\}}-\frac1{16}\right)\right].
\]
The replay mixes \(99/100\) of \(A\) with \(1/100\) of \(H\)
and corrects the row balance by the same formula as above.
The exact correction has absolute value less than \(10^{-7}\)
at every entry. The checker exhausts the radial indices and
relative shifts for all triangles, stars and cliques of the
dyadic array. Repeated endpoint states are included. Each neutral
entry differs from \(1/3\) by at most \(1/8\), giving uniform
strict slack of at least \(1/4\) in these inequalities before
mixing. After the balance correction, the verified shape slack
exceeds \(.0024\), and the smallest tested total variation
slack exceeds \(.00198\).

The nine angular Fourier matrices are real by evenness, and
the matrices at the remaining frequencies are their conjugates.
The centered zero block has \(\lambda\) as an exact null
vector. A strictly positive principal submatrix obtained by
deleting one coordinate with positive \(\lambda_a\) therefore
proves positive semidefiniteness on the whole group space.
Directed Cholesky verifies this principal submatrix and the
eight complete nonzero blocks. The least verified pivot in any
block exceeds \(7.17\cdot10^{-6}\).

The projected Gram is represented by coordinates approximately
\((.2117755215,.113;.0188524279,.0381076082)\), inside the
same low-positive D900 region. The same coefficient and radial
transfer rules apply. The stated positive excess is already
present before any radial transfer charge.

There is still a failure of joint three-label realization.
Let \(C\) be the centered zero-frequency matrix, \(V\) the
matrix of the two grouped probe vectors and \(D=\operatorname{diag}
(\lambda)\). The replay proves a strictly positive weighted
Schur residual
\[
  \operatorname{tr}\left[D\left(C-CV
       (V^{\mathsf T}CV)^{-1}V^{\mathsf T}C\right)\right]
      >.00667 .
\]
An actual three-label radial field gives a centered Gram of
rank at most two. If the two probe columns have nonsingular
Gram, its Schur residual vanishes. The shared label-frame
constraints therefore reject the second matrix.
[Common three-label frame and angular alias budget](THREE_CELL_D900_ANGULAR_RADIAL_LOCALIZATION_0920.md#a-common-three-label-frame-and-an-angular-alias-budget).

The nonzero-frequency alias budget independently rejects this
matrix. Write
\[
  B_1=\Lambda^{1/2}\widehat F_1\Lambda^{1/2}/
             \operatorname{sinc}^2(\pi/16).
\]
On zero-based group indices \(1,2,4\), the replay verifies
that the principal submatrix of \(B_1\) minus \(.002I\) is
positive definite. Interlacing gives
\(\tau_2(B_1)>.002\), where \(\tau_2\) sums the eigenvalues
other than the two largest. For \(J=16\) and frequency one,
the alias factor in (AL10) is \(15^2-1=224\). The replay proves
\[
 \operatorname{tr}(\Lambda\widehat F_0)
   +2\bigl(\operatorname{tr}B_1+224\cdot .002\bigr)>1.7 .
\]
This violates (AL10) using this single sector and the zero
mode. [Shared angular alias budget (AL10)](THREE_CELL_D900_ANGULAR_RADIAL_LOCALIZATION_0920.md#charge-higher-angular-rank-to-the-shared-alias-mass).

The directed check reads the fixed dyadic packet and does not
require a conic solver.

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_d900_psd_quartet_obstruction_0920.py
~~~

[Checker](check_three_cell_d900_psd_quartet_obstruction_0920.py)
· [Exact input](three_cell_d900_psd_quartet_obstruction_0920.json).


## Rank-two obstruction with the full alias budget

A third exact matrix satisfies the preceding four-state and spatial
conditions, has rank at most two in every centered Fourier block,
and has a total de-aliased Parseval budget less than \(0.99667\).
Its signed head still exceeds the contact threshold by more than
\(0.20805\). The rank equalities and the angular alias inequalities
can therefore hold simultaneously in the low-positive physical
region while the signed objective remains adverse.

The [packet](three_cell_d900_rank_two_obstruction_0920.json) supplies
a \(14\times2\) factor \(U_\ell\) and a symmetric \(2\times2\)
matrix \(S_\ell\) in each of the nine frequency blocks. The entries
are dyadic with denominator \(2^{38}\). The checker subtracts the
exact \(\lambda\)-weighted mean from each column of \(U_0\).
It replaces each \(S_\ell\) by
\((999/1000)(S_\ell+2^{-30}I)\) and checks positive definiteness by
directed Cholesky. It forms the centered blocks
\(C_\ell=U_\ell S_\ell U_\ell^{\mathsf T}\), using the corrected
factors. This preserves rank at most two and makes \(C_0\lambda=0\)
exactly. Inverting the discrete Fourier transform after restoring
the constant \(1/3\) gives the finite kernel. The replay verifies
exact balance, the range bounds and the lower diagonal bound,
and checks all four-point hull inequalities with slack
\(>.00066\). The tested total variation rows have slack \(>.00365\).

For every \(1\le\ell\le7\), the rank tail \(\tau_2(B_\ell)\)
in (AL10) vanishes. The checker verifies the stronger total trace
bound
\[
  \frac13+\operatorname{tr}(\Lambda C_0)
    +\sum_{\ell=1}^{8}
       \frac{b_\ell\operatorname{tr}(\Lambda C_\ell)}
                    {\operatorname{sinc}^2(\pi\ell/16)}
       <.99667,\qquad
  b_\ell=\begin{cases}2&1\le\ell\le7,\\1&\ell=8.\end{cases}
\]
This covers all subsets of sectors entering (AL10), including
slack for the Nyquist mode. The radial Schur equality in (AL8)
holds by rank two and the nonsingular projected probe Gram.
The projected four-coordinate head is approximately
\((.2142616887,.113;.0194170811,.0313920076)\).
The replay encloses \(G_{11}>.06893\) and the signed head
\(>2.97920\).

The common label-simplex requirement in (AL8) rejects this matrix.
Let \(S_0=L_0L_0^{\mathsf T}\) be the Cholesky factorization after
the stated correction. The centered rows \(z_a=(U_0L_0)_a\) give
coordinates for the rank-two Gram \(C_0\).
Every realization of this Gram in the centered three-label plane
is an orthogonal image of these rows. The three coordinates in
any such label frame, up to relabelling, take the form
\[
  p_{ai}(\theta)=\frac13+\sqrt{\frac23}\,
       z_a\cdot
       \bigl(\cos(\theta+2\pi i/3),\sin(\theta+2\pi i/3)\bigr),
  \qquad 0\le\theta\le2\pi/3 .
\]
Reflection of a label frame adds only a relabelling, since the
three coordinate directions form a regular triangle. For the
first two radial states, all these coordinate functions have
derivatives of magnitude at most one. Divide the angle interval
into 256 equal parts. At each midpoint choose the smallest
directed upper for the six coordinate functions and add the
half-length of the part. The largest of the resulting bounds
is below \(-.02899\). Every frame therefore gives a negative
mass in one of the first two states. The two permissible
orientation arcs also have a strict gap by the geometric
criterion (AL12). The replay verifies that their center distance
modulo \(2\pi/3\) exceeds the sum of their radii by more than
\(0.20226\) radians. A shared measurable width law, which would
also have to satisfy (AL9), cannot realize this matrix.

The directed check reads the fixed dyadic packet and uses no
linear-program solver.

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_d900_rank_two_obstruction_0920.py
~~~

[Checker](check_three_cell_d900_rank_two_obstruction_0920.py)
· [Exact input](three_cell_d900_rank_two_obstruction_0920.json).
