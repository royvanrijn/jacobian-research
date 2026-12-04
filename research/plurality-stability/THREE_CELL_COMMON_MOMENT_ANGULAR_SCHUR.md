# Large common moments are suboptimal

Use the label-common axis from [CM1](THREE_CELL_COMMON_MOMENT_SLICES.md),
with \(J=14,\ N=12\) in (DV6). For a balanced width profile let
\(s=e\cdot\int F_r(t,p(t))\,d\nu(t)\), where \(d\nu(t)=e^{-t}dt\).
The aligned-arc value is strictly below the simplex value whenever
the indicated lower bound on \(s\) holds.

| Correlations | Excluded common moment | Aligned-arc deficit exceeds |
| --- | ---: | ---: |
| \([197/250,4/5]\) | \(s\ge377/1000\) | \(0.000146\) |
| \([4/5,41/50]\) | \(s\ge81/200\) | \(0.000808\) |
| \([41/50,17/20]\) | \(s\ge56/125\) | \(0.000971\) |

The result excludes the entire indicated branch of the exact
aligned-arc objective. The complementary range of common moments
still requires a comparison. The proof uses the actual sine
coefficients of the widths in a single priced integral and does not
require a contraction in the directions perpendicular to \(e\).

[Common angular moment and exact axis](THREE_CELL_COMMON_MOMENT_SLICES.md)
· [Directed checker](check_three_cell_common_moment_angular_schur.py)

## Positive tilted rows for each angular mode

For \(d=1-r^2\), let \(T_r^{(m)}\) be the radial operator after
removing angular frequency \(m\) from the planar
Ornstein–Uhlenbeck operator. Its kernel relative to \(\nu\) is
\[
  \frac1d e^{-r^2(t+t')/d}I_m(2r\sqrt{tt'}/d),
\]
where \(I_m\) is the modified Bessel function. The kernel is
symmetric and nonnegative. For any positive radial \(g\) and
real radial \(w\), the pointwise square inequality gives
\[
 \langle w,T_r^{(m)}w\rangle
   \le \int w(t)^2\frac{T_r^{(m)}g(t)}{g(t)}\,d\nu(t).
                                                               \tag{AS1}
\]
Indeed use
\(2w(t)w(t')\le
w(t)^2g(t')/g(t)+w(t')^2g(t)/g(t')\) in the double integral.
The choices of \(g\) below have finite Gaussian integrals and
are positive for \(t>0\).

For the gauge \(g_m(t)=t^{m/2}(e^{-a t}+c)\), with \(a,c>0\),
its row quotient is
\[
 H_m(t)=\frac{r^m(1+a d)^{-m-1}
                           e^{-a r^2 t/(1+a d)}+c r^m}
                 {e^{-a t}+c}.                                  \tag{AS2}
\]
To see this apply \(T_r\) to \(e^{-a|x|^2/2}\)
times the holomorphic harmonic \((x_1+i x_2)^m/2^{m/2}\).
Completing the square in the conditional Gaussian gives weight
\((1+a d)^{-1}e^{-a r^2t/(1+a d)}\), mean \(r x/(1+a d)\) and
isotropic covariance \(d/(1+a d)\). Each positive centered
complex moment of that tilted Gaussian vanishes by rotation
invariance. The moment of the harmonic is therefore its value
at the tilted mean. The untilted term uses the ordinary Hermite
eigenvalue \(r^m\).

Write \(a_m(p_i)=\sin(m\pi p_i)/(m\pi)\) for each positive
angular frequency and \(M(t)=1-\sum_i p_i(t)^2\).
Parseval on each circle gives
\(2\sum_{m\ge1}\sum_i a_m(p_i)^2=M(t)\). In the aligned
planar stability the contribution of the positive angular levels is
\(2\sum_{m\ge1}\sum_i\langle a_m(p_i),T_r^{(m)}a_m(p_i)\rangle\).
Level \(m\) has operator norm \(r^m\), since its first Gaussian
Hermite degree is \(m\). Retain (AS1) for \(m\le18\), and use
operator norm at most \(r^{19}\) on the rest. The angular
contribution is at most
\[
 \int \left[r^{19}M(t)
       +2\sum_{m=1}^{18}(H_m(t)-r^{19})\sum_i a_m(p_i(t))^2\right]d\nu(t).
                                                               \tag{AS3}
\]
In particular this bound retains the exact nonlinear \(p_i\)
dependence in the first eighteen channels.

## A scalar price accounts for the radial head

Let \(W_{2j}\) be the \(j\)-th nonconstant radial Laguerre
energy summed over the three labels. Balance and Parseval give
\(\sum_{j\ge1}W_{2j}=2/3-\int M\,d\nu\). The radial contribution
to stability is \(1/3+\sum_{j\ge1} r^{2j}W_{2j}\).
Set \(R=r^8\), \(A=531/1000\), \(B=71/200\),
and \(\gamma=(r^2-R)/A^2\).
The joint radial bound [JRH1](THREE_CELL_JOINT_RADIAL_HEAD_COMPARISON.md#joint-support-of-the-radial-head)
gives \(A^2W_2+B^2W_4\le71/1000\). Its proof uses ordinary
balance for all width profiles and has no rate hypothesis.
The directed marginal caps are \(W_4<152889/10^6\) and
\(W_6<123865/10^6\).
Hence the radial contribution is at most \(K_r-R\int M\,d\nu\), where
\[
 K_r=\frac13+\frac23R+\gamma\frac{71}{1000}
       +(r^4-R-\gamma B^2)_+\frac{152889}{10^6}
       +(r^6-R)\frac{123865}{10^6}.                               \tag{AS4}
\]
The remaining radial levels have eigenvalues at most \(R\).
[Directed radial caps](check_three_cell_radial_purity_extension.py)
· [Joint radial head checker](check_three_cell_joint_radial_head.py)

Define the local function
\[
 L_r(t,p)=(r^{19}-R)M
        +2\sum_{m=1}^{18}(H_m(t)-r^{19})\sum_i a_m(p_i)^2.
\]
Combining (AS3) and (AS4), the aligned-arc value \(S_r^{\rm arc}(p)\)
is at most \(K_r+\int L_r\,d\nu\).
Use \(S_r(T)\) for the simplex value and \(f_r=e\cdot F_r\)
for the common response from (CM5).
For any scalar price \(\lambda>0\), this gives
\[
 s\le
 \underbrace{\int\max_{p\in\Delta_3}
            \{f_r(t,p)+\lambda L_r(t,p)\}\,d\nu(t)
               -\lambda(S_r(T)-K_r)}_{\mathcal U_r}
       +\lambda(S_r(T)-S_r^{\rm arc}(p)).                         \tag{AS5}
\]
The calculation needs only an upper enclosure of \(\mathcal U_r\).
It allows unrelated widths at different radii in that enclosure.

## Directed support bound

The checker uses the following parameters, with pairs denoting \((a,c)\)
in (AS2). The parameters and the common axis are fixed exactly.

| Band | First mode | Modes 2 to 18 | Price \(\lambda\) | Rate slab width |
| --- | --- | --- | ---: | ---: |
| \([197/250,4/5]\) | \((41/20,7/20)\) | \((9/4,1/24)\) | \(5/3\) | \(1/10000\) |
| \([4/5,41/50]\) | \((12/5,5/12)\) | \((2,1/18)\) | \(7/4\) | \(1/2000\) |
| \([41/50,17/20]\) | \((18/5,7/12)\) | \((12/5,1/15)\) | \(19/10\) | \(1/2000\) |

On the core set \(0\le u=\sqrt t\le7/2\), use panels of
length \(1/800\) in \(u\). Each panel and rate slab enclose
the finitely many coefficients of \(f_r\) by the extrema
of \(u^n e^{-r^2u^2/(1-r^2)}\), as in (CM5). An upper
bound on \(H_m(t)\) follows from the numerator of (AS2)
at the left radius and the denominator at the right.
Within the slab use upper rate powers and prefactors,
lower decay, the lower endpoint of \(r^8\) in the mixing
term, and the respective upper and lower endpoints
of \(r^{19}\) in its positive and negative terms.
Thus all frequency and mixing coefficients in
\(\lambda L_r\) have upper enclosures. Their multipliers
\(M\) and \(2\sum_i a_m^2\) are nonnegative.

On each panel the resulting width function is a sum of scalar
functions plus a constant. If each width is rounded to a neighbor
on the denominator-96 grid with its original mean and with the
sum constraint, each coordinate rounding variance is at most
\(1/(4\cdot96^2)\). The second-derivative bounds
\(\lvert a_m''\rvert\le m\pi\) and
\(\lvert(2a_m^2)''\rvert\le4\), and the quadratic mixing term,
give a Taylor allowance for the difference between the
original score and its rounded-grid average.
This average is at most the largest grid score. Symmetry of
the common response and of the other terms allows only sorted
grid triples. The checker uses Arb for coefficient enclosures
and signed outward dyadic arithmetic at scale \(2^{24}\)
to bound their dot products with the nodal values.
The checker verifies integer magnitude bounds before forming
the sums.

For \(u>7/2\), bound \(f_r\) by its common Taylor
majorant \(\sum_m |d_m(t)|m\pi|p-b|^2/2\) from (CM5),
using \(|p-b|^2\le2/3\). Integrate the positive radial
monomials against a Gaussian by incomplete gamma integrals.
For the angular tail of the support integral, the denominator
in (AS2) is at least \(c\), the exponential in its numerator
decreases, and \(a_m(p_i)^2\le(m\pi)^{-2}\).
These estimates bound the integrated tail by explicit
positive masses.

The 120, 40 and 60 rate slabs respectively give
\(\mathcal U_r<0.376755339886\), \(0.403584962930\) and
\(0.446153408683\). Inserting the corresponding common moment
threshold in (AS5) yields the listed stability deficits.
All comparisons concern the exact aligned-arc objective,
which bounds ordinary partitions of the given circular widths
by the circular rearrangement inequality.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_common_moment_angular_schur.py --workers 6

[Exact polar expansion](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md)
· [Aligned-arc comparison](THREE_CELL_RADIAL_ANGULAR_MODE_ISOLATION.md)
