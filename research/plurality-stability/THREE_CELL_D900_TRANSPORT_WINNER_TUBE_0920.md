# A joint transport and score-winner exclusion on the low positive D900 ray

Let \(f_i=1_{A_i}\) be a balanced ordinary planar partition, and let
\(P_N\) denote all Gaussian Hermite degrees through \(N\). Use one common
orthogonal frame for the labels. The labelled norm is the direct sum of
the three Gaussian \(L^2\) norms.

**MW1.** There is an explicit balanced ordinary partition \(g\) made of
consecutive arcs on 127 radial intervals, with the two physical D900 head
pairs at \(.920\) enclosed near
\[
 (.21048808537,.12264166574),\qquad (.10584501735,.08350156501).
\]
Throughout the closed rate interval \([223/250,23/25]=[.892,.920]\),
no balanced actual maximizer \(f\) admits a common rotation for which
\[
                     \|P_{128}(f-g)\|_2\le 3/50.
\]
A second explicit balanced reference \(g'\), on 187 radial intervals,
has physical pairs enclosed near
\[
 (.21348062618,.12121704373),\qquad (.07682745432,.10326381535).
\]
The same conclusion holds on the ball \(\|P_{128}(f-g')\|_2\le1/25\)
throughout the same rate interval. Neither ball imposes a restriction on
degrees above 128. Both concern joint angular and radial moment heads.
They do not cover all angular assignments over the stated radial heads. The exact
reference lies outside the central rectangle, the negative and upper
positive rays, the upper-left corner and the southern first rectangle.
The reference itself lies inside the
[previously excluded full-ray price corridor](THREE_CELL_D900_POSITIVE_CORRIDOR_0920.md)
at interpolation parameter \(2/25\). This is an attained test of the
joint transport certificate. The second reference lies beyond the
listed low-ray width cuts discussed below.

The [exact packet](three_cell_d900_transport_winner_tube_0920.json) records
the endpoints in the radial probability coordinate \(e^{-|x|^2/2}\), the
three widths on each interval and the initial arc angle in turns. The
cyclic label order is \(1,2,3\). A width may be zero. The rational panel
integrals give mass \(1/3\) for each label exactly.

## A uniform MP1 margin

Use \(J\) for the rotation by \(\pi/2\), \(w=e_1\) and
\(A_m=-a_w^*L_J\) in
[MP1–MP4](GAUSSIAN_MEASURE_PRESERVING_HERMITE_VARIATIONS.md).
For a head \(h\) through \(N=128\), write \(c_m=(1-r)r^m\) and set
\[
 B_r(h)=\sum_{m=1}^{N-1} c_m\,
          \operatorname{Re}\sum_i
                \langle h_{i,m+1}, A_mh_{i,m}\rangle.
\]
Its gradient at the reference has block
\(c_{m-1} A_{m-1}g_{m-1}+c_m A_m^*g_{m+1}\), with missing
terms zero. For \(K\ge\max_{m<N}c_m m\sqrt{m+1}\),
Cauchy–Schwarz and \(2ab\le a^2+b^2\) give \(|B_r(d)|\le K\|d\|_2^2\).
Consequently on the head ball of radius \(a=3/50\) the finite form has
lower bound
\[
 B_r(g)-a\|\nabla B_r(g)\|_2-Ka^2.
\]
The remaining MP1 contribution has absolute value at most
\[
 \left(\sup_{m\ge N}c_m m\sqrt{m+1}\right)
                 \left[1-\big(\|P_{N-1}g\|_2-a\big)^2\right].
\]
Indeed both tail factors in MP2 are bounded by the bracket, using
\(\|P_{N-1}f\|_2\ge\|P_{N-1}g\|_2-a>0\). The supremum over \(m\)
occurs at \(N\), by the successive ratio in MP2. On each replay slab
the scalar coefficient at \(N\) increases with \(r\), so use its right
endpoint. Subtracting the tail leaves a lower bound greater than
\(.0027518\) on the full stationarity expression throughout the band.
The second reference uses the same calculation at radius \(1/25\),
with minimum margin greater than \(.0098178\). MP1 excludes every
actual maximizer in either head ball.

For coefficient replay, take \(t=|x|^2/2\), and put
\(C_\pm=(a_x^*\pm i a_y^*)/\sqrt2\). The normalized Hermite basis
\(C_+^p C_-^q1/\sqrt{p!q!}\) has angular frequency \(p-q\). For \(p\ge q\)
it is
\[
 (-1)^q\sqrt{\frac{q!}{p!}}\,
         t^{(p-q)/2} L_q^{(p-q)}(t)e^{i(p-q)\theta}.
\]
The other frequencies are its conjugates. This formula follows by
applying the creation operators, or by comparing their exponential
generating function with the Laguerre generating function. The coefficient
integrals are finite sums of incomplete Gamma differences times exact
circle-arc integrals. In this basis \(L_J\) acts by \(i(p-q)\),
and \(a_x^*=(C_++C_-)/\sqrt2\) raises either index by one.
The replay bounds every coefficient with directed Arb, and checks
ordinary balance and the low positive-ray physical inequalities. It
uses 28 intervals of length \(.001\) and only the stated finite-head norm
condition on the variable partition.

## Score-winner rows on the same head

Let \(q\) be a real polynomial of degree \(d\), and set \(M=N-2d\ge0\).
If \(f\) is a score winner with prices \(\beta_i\), then
\[
 \begin{split}
 \sum_{m=0}^M r^m
    \big\langle \Pi_m(q^2 f_i), f_{i,m}-f_{j,m}\big\rangle
  -(\beta_i-\beta_j)\langle q^2,f_i\rangle
 \ \ge\ -r^{M+1}
  \sqrt{\langle q^4,f_i\rangle}\,
  \big\|(I-P_M)(f_i-f_j)\big\|_2 .
 \end{split}
 \tag{MW2}
\]
The untruncated inequality integrates the adjusted winner contrast
against \(q^2 f_i\ge0\). Cauchy–Schwarz gives the error since
\(\|q^2 f_i\|_2^2=\langle q^4,f_i\rangle\) for an ordinary label.
The contrast tail norm squared equals
\(2/3-\sum_{m=0}^M\|f_{i,m}-f_{j,m}\|_2^2\).
Every term on the finite left uses \(P_N f\) since multiplication by
\(q^2\) increases polynomial degree by at most \(2d\).
If \(4d\le N\) the quartic factor also uses this same head.
This allows signed score conditions, MP1, and spectra to use the same
coefficients rather than separately optimized score corrections.

The exact packet contains two degree-four probes, one for each direction
of the label pair \(1,2\). At the reference, with the price terms left
out, the full two score integrals have uniform uppers below \(-.02556\)
and \(-.09199\), respectively. Both score probe masses are positive.
The two opposite price differences therefore cannot satisfy MW2 at the
reference. The direct computation bounds the tails by \(.000350\) and
\(.000825\), using the conditional quartic factors and the total
contrast norm \(\sqrt{2/3}\). For the second reference, the corresponding
two label-2 and label-3 tests use squared degree-two polynomials.
Their score-integral uppers are below \(-.40587\) and \(-.43210\),
with tails below \(.000177\). These score checks concern the exact references. The
positive transport margins hold on the entire balls.

The same head also supports a trace test without a two-sided
commutator tail. For MP6 put
\(g_{\le N}=T_{\sqrt r}L_J P_N f\).
The positive term in MP6 is bounded below by
\[
    \big\| P_{N-1}(x-2\nabla)g_{\le N}\big\|_2^2.
\]
The projection cannot receive any contribution from source degrees
above \(N\). For the negative term use
\[
 \|T_{\sqrt r}L_J f\|_2^2
   \le \|g_{\le N}\|_2^2 +
         E_N\sup_{m>N} m^2 r^m
\]
with \(E_N=1-\|P_N f\|_2^2\). On a right contact,
\(rS'_r(f)\) is bounded below by the head slope plus
\((N+1)[S_r(T)-\sum_{m=0}^N r^m W_m(f)]\).
This gives a necessary one-sided finite trace inequality on the
same underlying assignment and retains the exact contact energy.

## Width-frontier and energy audit

The second reference is on the low positive D900 ray, in the first
rectangle with \(x_1>.209\), \(x_1<.227\), and \(.114<y_1<.124\). It is below
the [first](THREE_CELL_D900_OBSERVER_GATE_INCLUSION_0920.md) and
[second](THREE_CELL_D900_SOUTHERN_OBSERVER_0920.md) observer gates
by the stricter enclosures \(-.80466\) and \(-.25529\) for their affine
expressions. Its axial coordinate is below \(.056301\), so the
[signed middle](THREE_CELL_D900_SIGNED_MIDDLE_0920.md) and
[far southern caps](THREE_CELL_D900_FAR_SOUTHERN_CAP_0920.md) do not apply.
Its squared distance from the upper-right center is greater than
\(.0093709\), beyond the full-ray
[retained-residual ellipsoid](THREE_CELL_D900_POSITIVE_RADIAL_RESIDUAL_0920.md)
radius squared \(.0088\).
The squared-distance excess over the moving squared radius is greater
than \(.0033374\) for every interpolation fraction in the
[ordinary full-ray corridor](THREE_CELL_D900_POSITIVE_CORRIDOR_0920.md)
and greater than \(.0045525\) for the
[southern moving corridor](THREE_CELL_D900_SOUTHERN_DIRECTIONAL_0920.md).
These comparisons drop the directional guard and the first-head
conditions of the corridors when lower bounding the excess. The
remaining static southern and southeast regions are avoided by the
physical first pair.

This second test validates the joint-coefficient construction in a
region not covered by those width cuts. Its entire transport ball
also fails the ordinary energy floor. Indeed for \(f\) in the ball,
Gaussian balance makes \(P_0(f-g')=0\), and at \(r\le23/25\)
\[
 S_r(f)\le
 \frac13+
 \left[
 \left(\sum_{m=1}^{128} (23/25)^m W_m(g')\right)^{1/2}
 +\frac{\sqrt{23/25}}{25}
 \right]^2
 +\frac23(23/25)^{129}
 <.683<S_{223/250}(T).
\]
The triangle inequality for the weighted spectral norm bounds the
finite part, and the balanced Parseval mass controls the tail.
The first two transport balls therefore establish the finite tests
and tail controls. They do not establish that a contender with
energy at least the simplex value has been removed from the remaining
width frontier.

## Why an orientation-free common quadratic relaxation misses MP1

For fixed \(f\) the MP1 expression is linear in \(w\).
Write it as \(w\cdot v_f\), and write the Hessians MP3 as
\(w^{\mathsf T}H_fw\). Rotating \(f\) by \(R\in SO(2)\) acts by
\(v_f\mapsto Rv_f\) and \(H_f\mapsto RH_fR^{\mathsf T}\), since
rotation commutes with the noise operator and with \(J\).
These transformations also hold for a linear evaluation of the
expressions on a quadratic lift of the common coefficients. Haar
averaging sends the two quantities to zero and
\((\operatorname{tr}H_f/2)I\), respectively.

Thus in an orientation-free convex lift closed under rotations,
if the objective and radial constraints are rotation invariant and all
winner rows are imposed equivariantly, adding MP1 and the full MP3
matrix cannot improve the optimum beyond the MP6 trace row. Averaging
any feasible lift for the trace model gives a feasible lift for all
these transport rows with the same objective. This statement concerns
a convex quadratic lift. An actual partition cannot be replaced by
its rotational average. A way to keep the missing information is to
fix an oriented first-moment frame before lifting. The
[directed lower bound for full centroid rank](THREE_CELL_ONE_DIMENSIONAL_BAND.md#a-centroid-consequence-for-actual-maximizers)
applies on the entire band. A whole remaining width domain still
needs separation in such an oriented joint moment model.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/check_three_cell_d900_transport_winner_tube_0920.py

[Directed replay](check_three_cell_d900_transport_winner_tube_0920.py).
