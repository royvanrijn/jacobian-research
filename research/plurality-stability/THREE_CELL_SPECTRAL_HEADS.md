# The first two degrees and the remaining spectral test at .92

Let \(a=.9025,\ d=.92\). For any balanced measurable planar three-partition
write \(p_i(t)\) for its circular proportions at radius \(\sqrt{2t}\),
\(d\nu=e^{-t}dt\), and \(z=p-\mathbf1/3\). Center each label's arcs
independently on a fixed ray. The resulting three indicators need
not partition the plane. Write \(U_j\) for the sum of their squared
Hermite projection norms in degree \(j\), and \(T_j\) for the tripod
weights. Put \(F(x)=\sum_{j\ge1}U_jx^j,\ T(x)=\sum_{j\ge1}T_jx^j\).
Both have mass \(2/3\) at one. By [circular rearrangement](THREE_CELL_D900_STOPPING.md#the-same-profile-at-every-rate)
ordinary centered stability is at most \(F(x)\) for every positive
\(x\). This comparison concerns the summed curves. We do not assume
degreewise domination of the ordinary weights \(W_j\).

**SH1.** If the partition matches or beats the tripod anywhere on
\([a,d]\), then with \(D=T_1-U_1\) one has
\[
 U_1>.247,\qquad U_2<.167,\qquad U_2-T_2\le .98D.              \tag{1}
\]
The last inequality is strict for nonconstant widths. There is no
cutoff on physical moments, angular complexity or width excursions.

**SH2.** Any such nontripod must have a positive cumulative excess
above \(.09D\) in some degree from 3 to 256 and pass the interval
test below in at least one of 16 specified rows. Each row uses one
width law through degree 320. Excluding all rows for the remaining
profiles would suffice for the unrestricted comparison through .92
by [reduction of maximizers](GAUSSIAN_FIRST_CONTACT_SLOPE.md)
and [CRM2](THREE_CELL_RADIAL_MIXTURES.md). That step remains open.
SH3 gives an actual partition invalidating a blanket prefix bound.
SH4–SH5 exhibit and then exclude a formal obstruction using one
radial error in both parts of the second weight.

## A rotation bound for the aligned indicators

For \(v=\cos\theta\), triangle inequalities for symmetric differences
along three Gaussian rotations at angles \(0,\theta,2\theta\) give
\(2F(v)-F(2v^2-1)\le2/3\). Use \(X\cos u+Y\sin u\)
with independent standard Gaussian vectors and sum the three
individual indicator inequalities. Disjointness is unnecessary.

Here is a two-rotation certificate for \(U_1+.34U_2>.304\).
Use \(v=(.8907,.9588)\), \(q_i=2v_i^2-1\). On each of 140 equal
panels \([l,h]\) of \([a,d]\), take the two positive weights \(b_i\)
by linear interpolation at \(h\) of the six equally spaced rows in
the [checker's rotation test](check_three_cell_spectral_heads.py)
at scale \(10^{-8}\). Put
\[
 A=\min_{1\le n\le150}
 \frac{\mathbf1_{n=1}+.34\mathbf1_{n=2}+\sum_i b_i(2v_i^n-q_i^n)}
      {h^n}.
\]
The checker verifies \(0<A<b_2(v_2/h)^{150}\). Since \(0<q_i<v_i\)
and \(v_2>h\), the same lower bound \(A\) works at every higher
degree. Multiply by \(h^n U_n\) and sum. If there is competition
on this panel, monotonicity gives \(F(h)\ge T(l)\). Thus
\[
 U_1+.34U_2\ge A T(l)-\tfrac23(b_1+b_2)>.304
\]
by directed evaluation of the [tripod formula](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex).

## A joint inequality on the full triangle of widths

Put \(y=\sqrt t,\ v=\sqrt3/2,\ s_m=(\sin(m\pi p_i))_i\),
\(h_m=s_m-v\mathbf1\), \(\bar h_m=\sum_i h_{mi}/3\), and
\(c_m=h_m-\bar h_m\mathbf1\) for \(m=1,2\).
Both means are nonpositive. For \(m=1\) use concavity, and for
\(m=2\) use \(\sum_i\sin(2\pi p_i)=4\prod_i\sin(\pi p_i)\)
and the arithmetic-geometric mean inequality. The first two degrees
in polar coordinates give
\[
 U_1=\frac2{\pi^2}\left|\int y s_1\,d\nu\right|^2,\qquad
 U_2=\left|\int t z\,d\nu\right|^2+
       \frac1{4\pi^2}\left|\int t s_2\,d\nu\right|^2 .
\]
In particular \(T_1=9/(8\pi),\ T_2=9/(16\pi^2)\).
Set \(\mu=-\int y\bar h_1\,d\nu/(v\Gamma(3/2))\in[0,1]\).
The three entries of \(\int y s_1\,d\nu\) satisfy the triangle
inequalities by sine addition. Each is at most half their sum.
Consequently \(U_1\le(3/2)T_1(1-\mu)^2\). The rotation bound
and [JH3](THREE_CELL_JOINT_SECOND_HERMITE.md) give
\(U_1>.304-.34(.259)\), forcing \(\mu<.38\).

We prove \(K(U_1-T_1)+U_2-T_2\le0\) for **every** balanced width
law with \(\mu\le.38\), where \(K=.98\). Put
\[
 H_i=(z_i,c_{1i},c_{2i})^\top,\qquad
 L(y)=\begin{pmatrix}
 y^2-.47&0&0\\
 -.24&\sqrt{2K}\,y/\pi&0\\
 .05&0&y^2/(2\pi)
 \end{pmatrix}.
\]
In the expansion at equal widths the common part of the degree-one
square contributes \(KT_1\mu^2\), consuming \(\mu/2\) of its linear
loss \(2KT_1\mu\). The three constant shifts in the first column
integrate to zero by balance. The remaining positive terms are
\[
 \sum_i\left|\int L H_i\,d\nu\right|^2+
 3\left|\int \frac{t}{2\pi}\bar h_2\,d\nu\right|^2 .               \tag{2}
\]
The available loss is at least \(\int y J\,d\nu\), where
\[
 J=-2v\left[\frac{.81 K}{\pi^{3/2}}\sum_i h_{1i}
                  +\frac{y}{4\pi^2}\sum_i h_{2i}\right].
\]

The rational table in the checker defines symmetric positive definite
matrices \(M(y)\) and scalars \(u(y)>0\) by linear interpolation,
constant past 5. We verify
\[
 \sum_i H_i^\top M H_i+3u\bar h_2^2\le J,\qquad
 \int L M^{-1} L^\top\frac{d\nu}y\prec I,\qquad
 \int\frac{t^2}{4\pi^2u}\frac{d\nu}y<1.                            \tag{3}
\]
Pair each integral in (2) against a unit vector and apply
Cauchy–Schwarz with \(yM\) or \(yu\). The last two tests give a
common factor strictly below one multiplying the integral of the
first left side against \(y\,d\nu\). This proves the claimed sign,
strict if \(z\ne0\) on a set of positive measure. Solving together
with the rotation bound yields (1).

The checks of (3) work as follows.

* Sort the widths increasingly. Their deviations are exactly
  \(\lambda(-1/3,(1-3w)/6,(1+3w)/6)\) for
  \(0\le\lambda,w\le1\). At each knot divide the first slack by
  \(\lambda^2\) after canceling the zero linear sum. Expand the
  sines about \(m\pi/3\) through order 28. Each error after division
  by either \(\lambda\) or \(\lambda^2\) is at most
  \(\epsilon=10^{-11}>(4\pi/3)^{29}/29!\).
  Centering costs at most \(2\epsilon\) per entry. Exact and
  polynomial entries of \(H_i/\lambda\) have absolute value below
  8.5 by the sine derivative bound. With 27 products, matrix
  entries below 2 in magnitude, and \(u<1\), the total error
  including the mean square and linear sums is below
  \(4000\epsilon\). The check includes the continuous value at zero.
* The polynomial has bidegree at most \((54,56)\). Invert the
  two Bernstein evaluation matrices on equally spaced grids with
  ball arithmetic. Every coefficient exceeds the error bound at all
  20 knots. Interpolate the inequality in \(y\). Past 5 use
  \(\bar h_2\le0\).
* Upper bound the inverse of each interpolation by interpolating
  the inverses. For each fixed \(b\), the identity
  \(b^\top M^{-1}b=\sup_x(2b^\top x-x^\top Mx)\) proves this
  in quadratic form order. Integrate the coefficients with
  \(\int_{y\ge s} y^k\,d\nu/y=\Gamma((k+1)/2,s^2)\) and check
  positive pivots for the matrix slack and positivity for the scalar.

## The remaining degrees

For a competing nontripod, [IB92](THREE_CELL_D900_INNER_0920.md)
and [equal-width rigidity](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)
force physical first moment norm \(B>.001\).
[CR2–CR3](THREE_CELL_CROSS_ROTATION.md#a-radial-bound-for-the-first-weight)
use only the arc cap on the first weight, so they apply verbatim to
\(U_1\) and give \(D\ge.16859 B^2>1.68\cdot10^{-7}\).

For example, (1) now excludes every aligned difference of the form
\[
 F(x)-T(x)=x(1-x^2)(-D+\eta x)
     +\sum_{m\ge3,k\ge1}h_{mk}(x^{m+2k}-x^m),
 \qquad h_{mk}\ge0,\quad\sum h_{mk}<\infty .
\]
Indeed \(\eta=U_2-T_2\le.98D\) would make this strictly negative
throughout \(0<x<1\). The exclusion on \([a,d]\) needs no \(B>.04\)
hypothesis. For general profiles form the full cumulative differences
\(C_j=\sum_{i=1}^j(U_i-T_i)\). Then
\[
 \frac{F(r)-T(r)}{r(1-r)}=\sum_{j\ge1}r^{j-1} C_j,\qquad
 C_1=-D,\quad C_2\le-.02D,\quad |C_j|\le2/3.
\]
At a competitive rate the contribution through degree two is
at most \(-(1+.02a)D\). The tail past 256 is bounded by
\((2/3)d^{256}/(1-d)<.028D\). Consequently
\[
 \max_{3\le m\le256}\sum_{j=3}^m d^{j-1}C_j>.99D,\qquad
 \max_{3\le j\le256}C_j>.09D .
\]
The first follows by summation by parts with decreasing factors
\((r/d)^{j-1}\), the second by \(.09d^2/(1-d)<.99\).

For a test retaining the high degrees in every row, set
\(r=a+(d-a)s,\ 0\le s\le1\), and define
\[
 b_{mj}=\sum_{k=0}^{\min(m,j-1)}
 \frac{\binom mk}{\binom{16}k}\binom{j-1}k a^{j-1-k}(d-a)^k,
 \qquad r_m=a+(d-a)m/16 .
\]
For at least one \(m=1,\ldots,16\) we must have
\[
 \sum_{j=3}^{320} b_{mj} C_j >
 D-r_m C_2-.00014D\ \ge\ 1.0179D.                                \tag{4}
\]
To see this, truncate the full series at \(j=320\) and the binomial
expansion in \(s\) at \(k=16\). The uniform absolute error is at most
\[
 E=\frac{2}{3(1-d)}\left[d^{320}+
            \left(\frac{d-a}{1-a}\right)^{17}\right]<.00014D
\]
by summing \(\sum_{j>k}\binom{j-1}k a^{j-1-k}=(1-a)^{-1-k}\).
The resulting polynomial has degree-16 Bernstein coefficients
\(\sum_{j=1}^{320} b_{mj}C_j\) by the binomial factorial moments.
Some coefficient is at least \(-E\) since the basis is a partition
of unity. Row zero is impossible by [MS1](THREE_CELL_D900_STOPPING.md),
which gives \(F(a)-T(a)\le-.0015B^2\) in the remaining region,
and \(2E a(1-a)<.0015(.001)^2\). The exterior regions have
already been excluded by the same reduction. Now use \(b_{m1}=1\)
and \(b_{m2}=r_m\).

## Two limitations

**SH3.** A blanket upper bound on the [CRM3 prefixes](THREE_CELL_RADIAL_MIXTURES.md#a-necessary-spectral-condition-at-the-two-longer-targets)
fails even inside its moment domain. Take
\[
 p(t)=
 \begin{cases}
 (49,49,22)/120&t\le\log 5,\\
 (1,1,28)/30&t>\log 5.
 \end{cases}
\]
The masses of the two shells are \(4/5,1/5\). For each row
\((x,x,1-2x)\) use consecutive arcs with centers in turns
\((-x/2-1/6,x/2-1/6,1/3)\). These tile the circle and the labels
are balanced. With the [physical probes](THREE_CELL_D900_JOINT_MOMENT_0920.md)
the two moment vectors are multiples of \((1,1,-2)\), with
multipliers in \((.049,.050)\) and \((.108,.109)\), respectively.
Thus \(B>.04\) and the MS1 inequalities hold.
The ordinary prefix \(P_2=W_2-T_2\) lies in \((.033,.034)\),
above .023824. The aligned excess lies in \((.038,.039)\).
For the ordinary calculation multiply each angular summand
\(t\sin(2\pi p_i)/(2\pi)\) by the phase \(e^{4\pi i\,\mathrm{center}}\)
before integration and squaring its modulus. The aligned first weight
is below .164, so SH1 excludes this partition.

**SH4.** A different obstruction concerns formal spectra. Even imposing
the scalar inequalities (1), the rotation triangles, all [JAM4 (6)](THREE_CELL_JOINT_ANGULAR_MIXTURES.md)
tests and [FMP4](THREE_CELL_FIXED_MOMENT_095.md) on one abstract
sequence leaves room for a gain at .92. Put
\[
 c=.918,\quad e=.02,\quad w=.55,\quad v=wc,\quad h=.00018,\qquad
 H(x)=T(x)+e x(x-c)(1+vx+wx^2)(1-x^2)-h x^{50}(1-x^{50}).
\]
The first six changes are \(e(-c,1-cv,c,w-1+cv,0,-w)\).
All weights remain nonnegative by the even coefficient formula in
[FMP5](THREE_CELL_FIXED_MOMENT_095.md#why-all-the-odd-tests-still-leave-both-targets-open).
Their sum is \(2/3\), the loss at \(a\) exceeds .00009 and the gain
at \(d\) exceeds .000008. The degree-two increase is below \(.98ec\).
On \([-1,0]\) use \(ec(1-v)>25h\) to get \(H\ge T\).
On \([.999,1]\) use \(25h(.999)^{98}>e(1-c)(1+v+w)\) to get
\(H\le T\). Between zero and \(c\) the change is negative.
The checker verifies positive second angular derivative of
\(H(\cos\theta)\) on the open semicircle, adding the polynomial
derivatives to the analytic tripod expression in FMP5. Thus the
disagreement is increasing and concave with value zero at zero,
giving the triangle inequalities.

Use the same feasible three-shell moments as FMP5. The first weight
is below \(.95T_1\) and all higher odd weights are at least the
tripod's, so the FMP5 scaling argument gives every JAM4 (6) test.
Since \(H(-1)=-1/3\), use \(A=0\) in FMP4. The squared radial term
of its cap exceeds .0117, exceeding \(e(1-cv)\), while the angular
cap equals \(T_2\). This verifies compatibility only with the listed
inequalities. No partition or aligned profile realizing \(H\) is
asserted. In particular we have not imposed the actual projection
identities of that three-shell profile. Controlling those identities
for a common width law across the higher degrees is the missing step.

## A shared radial and angular penalty

**SH5.** We can exclude the SH4 example at its moments, both as an
ordinary spectrum and as an aligned spectrum, using a common radial
error. The following bounds hold for every balanced planar partition,
regardless of competitiveness. Use the same physical probes
\(\Phi=(\phi_1,\phi_2)^\top,\ \beta_j=\int\phi_j z\,d\nu\).
Set \(\Psi=\Phi(0)-\Phi(t)\), and let
\[
 P=\int\Psi\Psi^\top\,d\nu/t,\quad l=\int\Psi\,d\nu,\quad
 \lambda=P^{-1}l,\quad \rho=1-l^\top\lambda,\quad
 m=|\lambda_1\beta_1+\lambda_2\beta_2|,\quad
 c_*=\frac{3}{2\pi^2},\quad K_*=\frac{c_*}{c_*-\rho}.
\]
The checker gives \(.568<\lambda_1<.569,\ .720<\lambda_2<.721\),
\(0<\rho<.0166,\ K_*<1.123\). With \(A\) the ordinary antipodal
agreement probability, \(q=A(1-\log A)\) extended by zero,
\(\epsilon=\sqrt{3/8}\,q\), and
\(J=\int_{\max p_i>1/2}t\,d\nu\le1\), we have
\[
 \begin{split}
 W_2-T_2 &\le K_*(m+\sqrt{3\rho q/8})^2+
                2\sqrt{T_2}\epsilon+\epsilon^2,\\
 U_2-T_2 &\le K_*(m+\sqrt{\rho J/6})^2.                         \tag{5}
 \end{split}
\]

Indeed, put \(s^2=\int t|z|^2\,d\nu\). Balance and Cauchy–Schwarz
against the residual \(t-\lambda^\top\Psi\) give
\[
 \left|\int t z\,d\nu\right|\le m+\sqrt\rho\,s .
\]
This choice of projection uses exactly the weight needed for angular
loss. To compute it, let \(d_{ij}\) be the coefficients of \(\phi_i\)
in ordinary Laguerre degrees \(1\le j\le64\), and
\(a_{ik}=\sum_{j\ge k}d_{ij}\). Then \(l_i=a_{i1}\) and
\(P_{ij}=\sum_k a_{ik}a_{jk}/k\) by telescoping
\(L_{k-1}-L_k=tL_{k-1}^{(1)}/k\) and associated Laguerre
orthogonality with weight \(t\,d\nu\).

For ordinary indicators \(f\), use the [FMP4 decomposition](THREE_CELL_FIXED_MOMENT_095.md#coupling-even-weights-to-antipodal-agreement)
of their antipodal average as \((\mathbf1-h)/2+e_0\).
Here \(h\) is a fractional labeling and \(|e_0|\) equals
\(\sqrt{3/8}\) on coincidences and zero elsewhere.
Write \(\bar h,\bar e_0\) for the circular averages. Then
\((\bar h-\mathbf1/3)/2=\bar e_0-z\). Since the largest integral
of \(t\) over mass \(A\) is \(q\), the norm of \(\bar e_0\) in
\(L^2(t\,d\nu)\) is at most \(\sqrt{3q/8}\), and the angular
moment error from \(e_0\) has norm at most \(\epsilon\).

At each circle the doubled angle is uniform. Filling the largest
projections first and using [CR2](THREE_CELL_CROSS_ROTATION.md#a-radial-bound-for-the-first-weight)
bounds the squared angular norm of \(h/2\) by
\[
 \frac{\sum_i\sin^2(\pi\bar h_i)}{4\pi^2}
 \le T_2-c_*|(\bar h-\mathbf1/3)/2|^2 .
\]
Average with the probability measure \(t\,d\nu\) and apply Jensen.
The squared angular contribution is therefore at most
\(T_2-c_*(s-\sqrt{3q/8})_+^2+2\sqrt{T_2}\epsilon+\epsilon^2\).

For aligned arcs we can instead fold the double angles exactly.
If all \(p_i\le1/2\) use the probability vector \(u=\mathbf1-2p\).
If \(p_i>1/2\) use \(u=2p-e_i\) with \(e_i\) the corresponding
coordinate vector. In either case
\(\sin^2(2\pi p_j)=\sin^2(\pi u_j)\) for every \(j\). The norm
of \((u-\mathbf1/3)/2\) equals \(|z|\) in the first case and
\(|z-(e_i-\mathbf1/3)/2|\) in the second. The shift has squared
length \(1/6\). The same CR2 bound and reverse triangle inequality
in \(L^2(t\,d\nu)\) now give angular contribution at most
\(T_2-c_*(s-\sqrt{J/6})_+^2\).

Both estimates follow by completing the square, since for \(b\ge0\)
\[
 \sup_{s\ge0}\big[(m+\sqrt\rho\,s)^2-c_*(s-b)_+^2\big]
 =K_*(m+\sqrt\rho\,b)^2 .
\]
At the SH4 moments \(m<.0419\). The ordinary excess is below .002
at \(A=0\) and below .0095 for \(A\le.003\). The aligned excess
is below .0101 even with \(J=1\). All three bounds are smaller
than the SH4 increase \(e(1-cv)>.0107\). The ordinary and aligned
inequalities concern different spectra. Neither controls the
higher degrees in (4) by itself.

## Replay

Run the [checker](check_three_cell_spectral_heads.py) with assertions
enabled, NumPy and python-flint.

    python3 research/plurality-stability/check_three_cell_spectral_heads.py

It checks the continuum certificate, rotation bounds, two tail estimates
and both examples, including the shared projection in SH5. It uses the inherited JH3, IB92, CR3, MS1, FMP5
shell solve and rearrangement results without replaying them. This is
an internal computer-assisted argument.
