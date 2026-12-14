# A disk polynomial in the degree-320 test

The same signed linear combination of 160 radial coefficients works on
every slab from .9025 to .95. The direct bound below also prices the
gain. The row-16 relaxation still has positive rank-one examples.
Two complementary angular tests detect the missing information in
that example and in the 48-shell profile of [DO5](THREE_CELL_DISK_ORIENTATION.md).
No Bernstein row is excluded here.

Use the balanced planar widths \(p(t)\), \(z=p-\mathbf1/3\),
\(d\nu=e^{-t}dt\), \(h=\min(1,\sqrt t)\), \(E=\int h|z|^2d\nu\).
Use \(U_n,T_n,F,T\) of [SH1–SH2](THREE_CELL_SPECTRAL_HEADS.md)
for the independently aligned arcs and tripod. Set \(X_r=F(r)-T(r)\).
The ordinary orthonormal Laguerre polynomials have \(L_j(0)=1\).
Write
\[
 v_j=\int L_j z\,d\nu,\qquad G_{ij}=v_i\cdot v_j,\quad
 g_j=G_{jj},\quad P=\sum_{j=0}^{160}p_j L_j,\quad
 S=p_{1:160}^{\mathsf T}G p_{1:160}=\left|\int Pz\,d\nu\right|^2 .
\]
Here \(p_j\) in the polynomial denotes the [integer table divided
by \(10^{10}\)](check_three_cell_disk_polynomial.py), independent
of the widths. Balance gives \(v_0=0\). The radial subspace of
degree \(2j\) has basis \(L_j(t)\) by polar orthogonality. Angular
averaging preserves widths, hence \(g_j\le U_{2j}\). Each vector
has zero label sum, so \(G\succeq0\) has rank at most two.

## The proposed cutoff

**DP1.** A competitive nontripod on \([.9025,.92]\) with \(E>0\)
must have \(S>9\cdot10^{-6}E\) and \(\sum_{j=1}^{160} g_j>E/16000\).

For a replay of the supplied approximation put
\(s=[(.46-t)/.34]_0^1\) (clipped to the unit interval) and
\[
 W(t)=\frac1{100}\sum_{j=1}^6 m_j\sum_{k=j}^6
 \binom6k s^k(1-s)^{6-k},\qquad m=(4,7,8,53,20,8).
\]
The binomial tails increase in \(s\), so \(-W'\) is a probability
density on \([.12,.46]\). By Fubini, \(\int Wz\,d\nu\) is the
corresponding average of \(Z(c)=\int_0^c z\,d\nu\).
Projecting onto \(Z(.12)/|Z(.12)|\) gives more than
\(.014\sqrt{.2E}\) by [DO3](THREE_CELL_DISK_ORIENTATION.md).
The rational replay gives
\[
 \int (P-W)^2(1+t^{-1/2})\,d\nu < .0000105100 < .00325^2,\qquad
 \sum_{j=1}^{160}p_j^2<.143290.
\]
Use \(1/h\le1+t^{-1/2}\) and vector Cauchy–Schwarz to lose at most
\(.00325\sqrt E\). This leaves more than \(.003\sqrt E\). Apply
Cauchy–Schwarz to the coefficients for the second conclusion.

For details, integrate \(P^2\) by the moments
\(i!+\sqrt\pi(2i)!/(4^i i!)\). The multiplier of \(\sqrt\pi\) is
positive. Machin's identity with alternating bounds gives
\(\sqrt\pi<1.772453851\). With \(W_0\) the middle polynomial put
\(H=W_0^2-2W_0P\). Add the integrals of \(1-2P-H\) up to .12
and \(H\) up to .46, both from zero. For each polynomial \(R\)
integrated to \(x\), expand the exponential through order 60,
round the remaining square root outward at 30 decimals and add
\(3x^{61}\sum |R_i|x^i/61!\) since \(x+2\sqrt{x}<3\).

## Direct comparison with the gain

**DP2.** For every balanced planar width law,
\[
                 X_r \le S/\lambda-\delta E/2 .                    \tag{1}
\]
The inequality is strict if \(E>0\). The last column gives the
resulting necessary condition for competition.

| Rate | \(k\) | \(\delta\) | \(\lambda\) | \(\sqrt{S/E}\) |
| --- | ---: | ---: | ---: | ---: |
| [.9025,.92] | .90 | .098 | .24 | \(>.108\) |
| [.92,.95] | .993 | .0045 | .05 | \(>.010\) |

In the first band \(S>.01176E\), hence \(\sum g_j>.082E\).
This also rules out all profiles with a vanishing signed projection
and \(E>0\) throughout both bands. Constant widths are handled
separately by equal-width rigidity in SH2.

Use the [DO2–DO3 row construction and equation (4)](THREE_CELL_DISK_ORIENTATION.md#a-continuum-of-disk-tests)
with its slabs, meshes, polar switches and degree cutoffs. The
[directed replay](check_three_cell_disk_inverse.py) checks for the
new \(k,\delta\) that the [AP7](THREE_CELL_SHARP_ALIGNED_PAIR.md)
reciprocal tail is below \(1-k-\delta\) and that the same lower
row \(w\) satisfies \(w>h/2\) for \(t>0\). In the balanced scalar
space with squared norm \(\int wf^2d\nu\), let \(L\) be the AP7 moment
map, \(M=LL^*\), \(H\) its signed energy matrix and \(Q=kI-L^*HL\).
Then
\[
 X_r\le-\sum_i\langle z_i,Q z_i\rangle_w-\delta\int w|z|^2d\nu .
\]
The form \(kM-MHM\) has one negative pivot and no zero pivot.
On the orthogonal complement of the moment span \(Q=kI\).

Center \(P\) under \(d\nu/w\), writing \(\bar P\) for its mean.
The representer of \(\int Pf\,d\nu\) is \(\psi=(P-\bar P)/w\).
With \(b=L\psi\) the replay verifies
\[
 A=\langle\psi,Q^{-1}\psi\rangle_w
 =(\|\psi\|_w^2+b^{\mathsf T}(kI-HM)^{-1}H b)/k<-\lambda .
\]
This follows from the same inverse identity as DO3. The extra
integrals use \(\int t^{i/2}d\nu/w\) through \(i=640\), including
the square of the polynomial. All are enclosed before solving.
Subtract \((\int Pf\,d\nu)Q^{-1}\psi/A\) from \(f\).
The remainder is \(Q\)-orthogonal to a negative vector, so its
quadratic form is nonnegative by index one. Thus
\(\langle f,Qf\rangle_w\ge(\int Pf\,d\nu)^2/A\).
Summing over labels proves (1). This argument uses the coefficients
directly and needs no cutoff approximation on the narrower DO3 window.

## A spectral relaxation and its limitation

**DP3.** Put \(a=.9025,d=.92,\ D=T_1-U_1\) and
\(F_0(x)=\sum_{n=1}^{320}U_n x^n,\ R=\sum_{j=1}^{160}d^{2j}g_j\).
An SH2 competitor satisfies
\[
 0\le g_j\le\min(U_{2j},2E),\quad R\ge.499E,\qquad
 F_0(d)-T(d)\le R-.499E .                                        \tag{2}
\]
Indeed [SD2](THREE_CELL_SHARP_ANGULAR_DIAGONAL.md) and the
[exact variance decomposition](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md)
give the radial sum minus at least \(.5E\) at any rate in the band.
For the latter bound set \(\alpha=a^2/(1-a^2)\).
Check \(D_*(x)\ge\min(1,\sqrt{x/\alpha})/2\) by the first
term through \(x=.05\), then by monotonicity using the first
200 terms at the left of each .01 interval through 4.4. The right
side is constant thereafter. Use the AP7 estimate
\(|L_j(t)|\le e^{t/2}\) and orthogonality to bound
\(\int L_j^2d\nu/h\le1+\int_0^1(t^{-1/2}-1)dt=2\).
Thus the omitted radial tail costs at most
\(2d^{322}E/(1-d^2)<.001E\). Monotonicity of the radial sum gives
the competition condition even when the rate is unknown.

There is an exact redundancy in a diagonal-only model. Outside
\(j=14,47\) the coefficients satisfy \(p_j^2\ge.000292d^{2j}\).
Consequently (2) gives
\[
 \sum p_j^2 g_j\ge.000292(.499-2d^{28}-2d^{94})E>.000088E
 \quad(E>0).
\]
Thus the proposed norm-only check always passes. Even the DP1
signed test admits a rank-one lift of any such diagonal by aligning
the vectors with the signs of \(p_j\), if no other constraint sees
the off-diagonal entries. This says nothing about the true signs.

For a stronger model let \(C\) be the Gram of \(L_1,\ldots,L_{160}\)
after centering against \(d\nu/h\), with no division of the inner
product by total mass. Projection as in DP2 gives
\(\operatorname{tr}(C^{-1}G)\le E\). Retain this constraint and
positive semidefiniteness, relaxing rank. Use (2), nonnegative
\(U_n,E\), and the following additional inequalities.
\[
\begin{gathered}
 \sum U_n\le2/3,\quad U_1\ge.247,\quad U_2\le.167,\quad
 U_1+.34U_2\ge.304,\quad U_2-T_2\le\min(.98D,g_1),\\
 D\ge\max(.269E,1.68\cdot10^{-7}),\quad D\le8E+10^{-9},\quad
 F_0(a)\le T(a)-1.5\cdot10^{-9},\\
 2F_0(v)-F_0(2v^2-1)\le2/3,\qquad v=.71,.72,\ldots,.99 .
\end{gathered}                                                     \tag{3}
\]
These follow from SH1–SH2 including their exterior reductions,
the [second angular cap](THREE_CELL_JOINT_SECOND_HERMITE.md)
and [CR2](THREE_CELL_CROSS_ROTATION.md). Truncation drops nonnegative
rotation factors. For the upper bound on \(D\), expand the first
square of SH1 at equal widths, omit the quadratic gain and use
Taylor's lower bound on sine with second derivative at least
\(-\pi^2\) in the width variable. This gives
\(D\le\sqrt{3\pi}\int\sqrt t|z|^2d\nu/2\).
Use \(\sqrt t\le5h\) through 25 and \(\sqrt t\le t/5,\ |z|^2\le2/3\)
thereafter.

Use the row-16 objective \(J=\sum_{j=1}^{320}b_{16,j}C_j\)
in SH2 notation, before the \(.00014D\) allowance. The
[numerical optimizer](check_three_cell_disk_row.py) uses 112-point
Gauss–Legendre quadrature on \(\sqrt t\in[0,1]\) for the correction
to the ordinary Gram. Its master linear program adds rank-one
columns normalized to unit \(C^{-1}\)-cost. A least generalized
eigenvector prices the next column, stopping at pricing violation
below \(10^{-7}\). These are floating estimates, with no certified
optimality error.

| Constraints in addition to the base model | Estimated maximum \(J\) |
| --- | ---: |
| None | .0135392881 |
| \(S\ge9\cdot10^{-6}E\) | .0135392880 |
| \(S\ge.01176E\) | .0135392881 |
| Previous line and \(F_0(d)-T(d)\le S/.24-.049E\) | .0135385279 |
| Previous line and the DP4 tangents | .0134155647 |

The first solution already had \(S/E\) about .14225. The proposed
cut gave no discernible improvement, so no other row was optimized.

Here is a [directed obstruction](check_three_cell_disk_angular.py)
to all but the last line. Take \(E=.011,\ G=.0107 e_1 e_1^{\mathsf T}\)
and put the only nonzero head entries at degrees \(1,2,3,11,12\),
with respective numerators
\(355130,59893,74689,61852,54349\) over \(10^6\).
The trace test holds since \(C\succeq I\), by minimizing the
squared norm over constant shifts and using \(1/h\ge1\).
The checker verifies (2), (3), both signed thresholds and the
coupled gain constraint. It gets \(F_0(d)-T(d)>.00098\).
The SH2 truncation estimate gives \(J>.0133\), since the
cumulative differences still have magnitude at most \(2/3\).
This is a formal point of the specified relaxation only.

## Angular constraints

**DP4.** For all aligned profiles
\[
             U_5\ge3(\sqrt{U_1}-.9\sqrt{T_1})_+^2 .               \tag{4}
\]
The formal point has \(U_5=0\) while the right side exceeds .008.
To prove this, use the [JAM4](THREE_CELL_JOINT_ANGULAR_MIXTURES.md)
first harmonic \(M_f\) in the aligned frames. Its entries along
the rays are \(\int\sqrt{2t} f(t)\sin(\pi p_i(t))d\nu/\pi\).
For a signed test \(f\), the pointwise CR2 bound gives
\(\|M_f\|\le\sqrt{T_1}\,\mathbb E|f|\) under Gamma\((3/2,1)\).
Use \(f=1-L_2^{(1)}/3=t-t^2/6\).
Its absolute mean is \(7/8+2(5Q_{7/2}(6)/8-3Q_{5/2}(6)/2)<.9\)
with \(Q_s\) the unit-scale gamma survival. By polar orthogonality
\(\|M_{L_2^{(1)}}\|\le\sqrt{3U_5}\). Apply the triangle inequality.
The last numerical run uses tangents of the convex right side at
\(U_1/T_1=(i/1000)^2,\ 901\le i\le1000\).

Even (4) leaves a second formal point. Keep the DP3 values of
\(E,G\) and replace the head by
\[
 (U_1,U_2,U_3,U_5,U_{11},U_{12})=
 10^{-6}(355090,59892,69656,11000,23648,86784)
\]
with all other head entries zero. The same directed checks give
\(F_0(d)-T(d)>.00093\) and \(J>.0126\). The fifth weight now
exceeds the full right side of (4), hence also every tangent.
Neither spectrum is claimed to arise from a width law.

**DP5.** The following two-cut price makes the angular upper
bound strictly negative on the 48-shell DO5 profile at .92.
Use \(b_n,\mu_n\) of [DV1](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md),
and \(q_{nm}\) with the two signs combined for \(m>0\), zero for
absent modes. Put \(s_m=(\sin(m\pi p_i))_i\). Keep the exact
radial term and angular diagonal
\[
 B_r=\sum_{n\ge0} b_n\left[
 q_{n0}|\mathbb E_{\mu_n} z|^2+
 \sum_{m>0}\frac{q_{nm}}{(m\pi)^2}
 \left(\mathbb E_{\mu_n}|s_m|^2-\tfrac94 1_{3\nmid m}\right)\right].
\]
For any fixed bounded vector function \(u\),
\[
 X_r\le B_r-\sum_{n=1}^{240}\frac{b_n q_{n1}}{\pi^2}
 \operatorname{Cov}_{\mu_n}(u,2s_1-u),                            \tag{5}
\]
where covariance sums over labels. This just drops the variance
of \(s_1-u\) and all unpriced angular variances. It uses only one
linear functional of the first sine vector besides the diagonal.
Use the same labels at both cuts and take
\[
 u=\tfrac15(1,-1,-1)1_{e^{-t}>11/16}
     -\tfrac15(4,3,3)1_{e^{-t}>11/12}.
\]
On the [fixture](three_cell_aligned_pair_midpoint_obstruction.json)
the cuts follow shells 15 and 4. Directed gamma masses give
\(B_{.92}<.009060\) and a price above .00918, hence an upper
bound below \(-.000120\). For the omitted part of \(B_r\) use
\(4(1-r^2)\sum_{n>240}(n+1)r^n\) by the bound on \(b_n\) in
DO2 and the unit total cosine coefficients.
This tests (5) on one profile. Its diagonal and linear functional
still have to come from the same widths as the spectral head.
A uniform way of enforcing this remains open.

## Replay

Run from this directory with assertions enabled, python-flint,
NumPy and SciPy. Only the last command is a floating optimization.

~~~sh
python3 check_three_cell_disk_polynomial.py
python3 check_three_cell_disk_inverse.py --workers 5
python3 check_three_cell_disk_angular.py
OPENBLAS_NUM_THREADS=1 python3 check_three_cell_disk_row.py
~~~
