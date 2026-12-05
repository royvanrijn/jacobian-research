# A shifted Gaussian width comparison from \(0.88\) to \(0.97\)

Let \(A\) be a balanced planar Gaussian three-cell partition,
with circular widths \(p(t)\), \(t=|x|^2/2\) and \(d\nu(t)=e^{-t}dt\).
Throughout each correlation band in the table, the stated lower
bound on all three widths almost everywhere suffices for strict
simplex optimality, with equality only at regular simplexes
up to orthogonal transformations, relabelling and null sets.

| Correlations \(r\) | Width floor \(m\) | Even Hermite modes in the proof |
|---|---:|---:|
| \([.88,.913]\) | \(.29\) | 18 |
| \([.913,.937]\) | \(.30\) | 18 |
| \([.937,.955]\) | \(.31\) | 20 |
| \([.955,.97]\) | \(.32\) | 24 |

This is a relative comparison and permits arbitrary angular
fragmentation. The width floor applies at every radius up to
null sets. Entry of arbitrary maximizers remains open.

[Sharp paired-arc comparison](THREE_CELL_SHARP_ALIGNED_PAIR.md)
· [Two-harmonic extraction](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#gac8-optimized-monotone-angular-remainder)
· [Directed checker](check_three_cell_shifted_gaussian_width_band.py)

## Saturated angular comparison on a width floor

For two angular slices of widths \(p,q\) with all entries
at least \(m>1/4\), put \(a_i=\sin(\pi p_i)/\pi\),
\(b_i=\sin(\pi q_i)/\pi\), and \(w_i=a_i b_i\).
The first angular moment deficit from independently aligned
arcs is bounded below by
\[
 \Gamma_m |p-q|^2,\qquad
 \Gamma_m=\frac{4\sin^4(\pi m)}{9\pi^2}
         \frac{1-\cos(\pi(1-3m))}{(1-3m)^2}.                 \tag{SG1}
\]
In fact the exact first-mode norm-and-closure relaxation is
saturated for these widths, as follows.

Let \(G(a)\) be the Gram matrix of a closing triangle with side
lengths \(a_i\), and let \(E=\mathbf1^\perp\). Its trace is
\(\sum_i a_i^2\). Its determinant on \(E\) is twelve times the
squared area of the triangle, since the norm-squared of each
two-column wedge equals four times the squared area.
With \(\theta_i=\pi p_i\), the angles of this triangle are
\(\theta_i\) and its circumradius is \(1/(2\pi)\).
Thus its determinant is \(3\pi^2\prod_i a_i^2\), and
\[
 \frac{(\operatorname{tr}G(a))^2}{\det_E G(a)}
 =\frac43\left(\sum_i\cot\theta_i\right)^2<\frac{16}{3}.
\]
The identity uses \(\sin\theta_i/(\sin\theta_j\sin\theta_k)
=\cot\theta_j+\cot\theta_k\). The cotangent is convex for
angles in \([\pi/4,\pi/2]\), and the maximum of its sum on
the angle triangle is two, attained at vertices with angles
\((\pi/4,\pi/4,\pi/2)\). The widths considered here are strictly
away from those vertices. Therefore the condition number of
\(G(a)\) on \(E\) is less than three, as is that of \(G(b)\).

The positive definite matching matrix \(X\) of
[(DG33)–(DG34)](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md#proposition-dg8-sharp-first-moment-penalty-near-balanced-profiles)
solves \(XG(a)X=G(b)\) on \(E\).
Consequently its condition number is bounded by the geometric
mean of the two Gram condition numbers, and is less than three.
Extend \(X,X^{-1}\) by zero on \(\mathbf1\).
The length multipliers in (DG32) are \(3X_{ii}-\operatorname{tr}X/2\)
and those of \(X^{-1}\). Since \(X_{ii}\ge2\lambda_{\min}(X)/3\),
all six multipliers are positive. The saturated closing triangles
therefore attain the optimum of the norm-and-closure relaxation.

Take these triangles from consecutive arcs of the same cyclic
order. Their oriented areas have the same sign, so the matrix
in the fixed-Gram Procrustes optimization has positive determinant.
Its optimal orthogonal matching is a rotation.
Writing \(\Delta_i\) for the labeled differences of center
phase before that common rotation, the optimum first-mode
pairing is \(|\sum_i w_i e^{\mathrm i\Delta_i}|\), with
\(\Delta_i-\Delta_j=\pm\pi(p_k-q_k)\) modulo \(2\pi\) for
the complementary label \(k\). Hence the exact deficit in
the relaxation is
\[
 \sum_i w_i-\left|\sum_i w_i e^{\mathrm i\Delta_i}\right|
 = \frac{2\sum_{i<j} w_i w_j[1-\cos(\pi(p_k-q_k))]}
   {\sum_i w_i+\left|\sum_i w_i e^{\mathrm i\Delta_i}\right|}.
\]
On \([m,1-2m]\subset[1/4,1/2]\) the squared sine is concave,
so \(\sum_i w_i\le9/(4\pi^2)\) by Jensen and Cauchy–Schwarz.
Each \(w_i\ge\sin^2(\pi m)/\pi^2\).
Also \(1-\cos(\pi u)\ge[1-\cos(\pi v)]u^2/v^2\) for
\(|u|\le v=1-3m\), since the ratio decreases on this interval.
These give (SG1) for the saturated deficit, hence for all
actual slices.

## Radial comparison with a shifted ground state

Write \(d=1-r^2\), \(W=d^{-1}e^{-r^2(t+s)/d}\),
\(a=2r\sqrt{ts}/d\), and \(z=p-(1/3,1/3,1/3)\).
For the Taylor negative remainder let
\[
 c=\frac{2(1-\cos(\pi v))}{\pi^2 v^2},\qquad M(a)=e^{ca}.
\]
The difference arguments in the exact centered-arc primitive have
magnitude at most \(v\). Taylor averaging against \(2(1-u)du\)
and Jensen for the exponential give the lower factor \(M(a)\).
The negative coordinates of the centered sum argument have at
most two thirds of its squared norm. On each negative Taylor
segment the cosine is bounded above by its chord between
\(2\pi m\) and \(2\pi/3\), since those angles lie in \([\pi/2,\pi]\).
The average Taylor position is \(1/3\); convexity of the exponential
then gives the upper factor
\[
 P(a)=\tfrac79 e^{-a/2}+\tfrac29 e^{a\cos(2\pi m)}.
\]
Positive sum coordinates have cosine at most \(-1/2\).
These factors are used in (EA3).

With \(c_-=\cos(\pi(1-2m))\), \(c_+=\cos(\pi m)\),
put \(\beta=c_+(1-c_-^2)/(4c_-)\).
The entries in the table have \(0<\beta<1\).
The two-mode tradeoff gives \(K(p,q)\le4\beta\), so
extracting the supporting polynomial at \(-\beta\)
pays at least \(\Gamma_m a e^{-\beta a}|p-q|^2\).
This is a separate deduction from the independently aligned
comparison. Define \(Q(a)=2\Gamma_m a e^{-\beta a}\),
\(k=(M+P)/2+Q\), \(d_0=(M-P)/2+Q\),
\[
 K(t,s)=Wk(a),\qquad D(t)=\int Wd_0(a)\,d\nu(s).
\]
The actual excess is at most \(\langle z,Kz\rangle-\int D|z|^2d\nu\).

For a single label coordinate put \(t=x^2\) and write
\[
 b=\frac{1-c^2}{d},\quad h=1-b,\quad
 g(t)=t^{-1/2}e^{bt},\quad z(t)=g(t)f(x).
\]
On all verified bands \(r<c<1\), hence \(h>0\) and balance is
\(\int_0^\infty f(x)e^{-hx^2}\,dx=0\).
The exact ground-state identity gives
\[
 \langle z,Kz\rangle-\int D z^2 d\nu
 =2\int (Kg-Dg)f^2 e^{-hx^2}\,dx
   -\frac12\iint K(t,s)g(t)g(s)(f(\sqrt t)-f(\sqrt s))^2\,
                           d\nu(t)d\nu(s).                 \tag{SG2}
\]
It follows by expanding the square. All terms are finite
for bounded \(z\); equivalently one can first justify it by
monotone integrability of the positive pairing and diagonal terms.
Since \(P(a)\ge e^{-ca}\) and \(Q(a)\ge0\), \(k(a)\ge
(e^{ca}+e^{-ca})/2\). After multiplying the radial measures
and the two factors \(g\), this lower Dirichlet form is
\[
 \frac1d\iint_{[0,\infty)^2} e^{-c^2(x^2+y^2)/d}
     (e^{2rcxy/d}+e^{-2rcxy/d})(f(x)-f(y))^2\,dx\,dy.
\]
The shift makes its Gaussian marginal \(e^{-h x^2}dx\),
exactly matching the balance measure. It is
\(2\sqrt\pi/(c\sqrt d)\) times the even Ornstein–Uhlenbeck
Dirichlet form at correlation \(r/c\) on that half Gaussian.
Thus, after the common factor \(2\sqrt\pi/\sqrt d\),
the negative spectral coefficients are
\[
                  \lambda_j=\frac{1-(r/c)^{2j}}{c},
                       \qquad j=1,2,\ldots .                 \tag{SG3}
\]

## Finite potential comparison

Use \(y=\sqrt h x\) and \(w=rx/\sqrt d\).
Define \(F_u(w)=e^{(u^2-1)w^2}\operatorname{erfc}(-uw)\)
and \(F_u^b(w)=e^{b x^2}F_u(w)\), where primes below mean
derivatives in \(u\). Direct Gaussian half-line integration gives
\[
 (We^{ua}g)(t)=\frac{\sqrt\pi}{c\sqrt d}F_{u/c}(w),\qquad
 \int We^{ua}\,d\nu(s)=e^{-w^2}
     +\frac{\sqrt\pi}{\sqrt d}\,urx F_u(w).
\]
Here the first formula denotes pairing in the second radial
coordinate. The constant \(e^{-w^2}\) cancels in \(Dg\).
The normalized potential \(V=\sqrt d(Kg-Dg)/\sqrt\pi\)
therefore equals
\[
 \begin{split}
 V={}&\tfrac12\!\left[\operatorname{erfc}(-w)/c
             -rc e^{(1-c^2)x^2}\operatorname{erfc}(-cw)\right]\\
 &+\tfrac12\sum_{(m_u,u)}m_u\big[F_{u/c}/c+ru F_u^b\big]\\
 &+2\Gamma_m\left[\frac{F'_{-\beta/c}}{c^2}
                 -r\big(F^b_{-\beta}-\beta(F^b_{-\beta})'\big)\right],
 \end{split}                                                \tag{SG4}
\]
where the two \((m_u,u)\) are the weights and exponents of \(P\).
The last identity differentiates the Gaussian kernel once in its
angular exponent, giving the factor \(a\).

In the probability half Gaussian \(2e^{-y^2}dy/\sqrt\pi\)
write \(f=f_H+f_T\), where \(f_H\) is the head of the first \(N\)
nonconstant even Hermites \(H_{2j}(y)/\sqrt{2^{2j}(2j)!}\).
Reserve \(\lambda_1/200\) from all negative eigenvalues,
and write \(\widetilde\lambda_j=\lambda_j-\lambda_1/200\)
and \(L=\widetilde\lambda_{N+1}\).
If \(V<L\), the exact scalar square completion gives
\[
 V(f_H+f_T)^2-L f_T^2\le
                     \frac{LV}{L-V}f_H^2 .
\]
This holds also for negative \(V\). It leaves just the \(N\)
dimensional head matrix of multiplication by \(LV/(L-V)\),
compared to the diagonal with entries \(\widetilde\lambda_j\).

The checker encloses \(V\) on radial cells in \(y\in[0,6]\)
and subintervals of the stated rate bands. At infinity it uses
\(\operatorname{erfc}(-w)\le2\) and monotone endpoint lower
bounds in the negative leading term. For the other terms it
keeps only the positive parts, using the decaying Gaussian
terms in (SG4) and monotonicity of \(w e^{-w^2}\) for \(w\ge1\).
The omitted angular-diagonal derivative is nonnegative before
its minus sign, since it differentiates a positive row
integral with factor \(a\).
Endpoint bounds at the right correlation enclose
\(\widetilde\lambda_j\) from below: its derivative has the sign
of \(1/200-j(r/c)^{2j-2}\), negative on the verified slabs
for \(1\le j\le N+1\).
The function \(LV/(L-V)\) increases in \(V\) and decreases in
\(L\), so a row upper bound and the lower endpoint \(L\) give its
upper bound on each cell. Integrate every polynomial product
exactly on each radial cell by incomplete Gaussian moments.
Directed positive pivots exceed \(0.0111\) throughout
the 40 adjoining slabs.

This preserves the reserved first-mode fraction in (SG2).
Changing back to \(t\), and adding the three label coordinates,
gives the explicit relative deficit
\[
 S_r(A)-S_r(T)
 \le -\frac{\sqrt\pi}{\sqrt{1-r^2}}\frac{\lambda_1}{200}
         \int\sqrt t\,e^{-bt}|p(t)-(1/3,1/3,1/3)|^2\,d\nu(t).
\]
At constant widths the equal-width equality argument forces
a regular simplex.

## Replay

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_shifted_gaussian_width_band.py

## An unrestricted central disk

The width floors above may be omitted on \(0\le t<x_0^2\),
where \(x_0=3/1000\) on \([.88,.937]\), \(2/1000\) on
\([.937,.955]\), and \(1/1000\) on \([.955,.97]\).
All three widths and the angular assignment are arbitrary
on that disk, and the same explicit relative deficit holds.

Write \(I=[0,x_0)\) in \(x=\sqrt t\). On the good-good pairs
keep \(k,d_0\) from (SG2). On \(I^2\) use the sharp paired-arc
factors \(k_{\rm AP},d_{\rm AP}\). On the mixed pairs use the
width Taylor decomposition with only one width vector below
the floor. The difference of any matched widths has absolute
value at most \(1-m\), so use the lower negative Taylor
factor \(M_I(a)=e^{c_I a}\), where
\[
 c_I=2(1-\cos(\pi(1-m)))/(\pi^2(1-m)^2).
\]
For positive sum arguments the Taylor curvature is at most
\(e^{a\cos(2\pi m)}\). For negative sum arguments the negative
excursion is at most \(2/3-m\). Divide the Taylor parameter
into 16 equal panels and use the cosine at the right endpoint
of each panel as an upper bound because the negative argument
moves from \(2\pi/3\) toward \(\pi m\).
Use the weights \((1-(j-1)/16)^2-(1-j/16)^2\) of
the measure \(2(1-u)du\).
Their weighted mean cosine exceeds \(\cos(2\pi m)\) for
all four floors, checked by directed arithmetic. Jensen
therefore gives that the negative-argument upper mixture is
at least the positive-argument factor. Combine these with
weights \(2/3,1/3\) to form \(P_I(a)\), because the negative
coordinates carry at most two thirds of the squared norm.
Thus the mixed factors are \(k_I=(M_I+P_I)/2\),
\(d_I=(M_I-P_I)/2\). The replay checks every exponent in \(P_I\)
has absolute value less than \(c_I\).

Normalize the ground-state potential as in (SG4).
For \(x\notin I\) use \(V_T=V\) from (SG4) as the reference
potential for all second radii; for \(x\in I\) use \(V_I\)
given by the exponential formulas in (SG4) with \(M_I,P_I\)
and zero phase term. Only second radii \(y\in I\) change
from these references. Both pairing factors have value one
at \(a=0\) and both diagonal factors have value zero. All
their derivatives in \(a\) are bounded in magnitude by
\(4e^a/3\). For the AP factors this follows from their
angular overlap profiles. For the other factors use their
exponential convex mixtures, \(2\Gamma_m\le1/4\), and
\(|\partial_a(a e^{-\beta a})|\le(1+\beta/[e(1+\beta)])e^a\).
It follows that each change in a factor is bounded by
\(3a e^a\). Put \(q=2r/d\), \(\kappa=r^2/d\).
Substituting in the two ground-state integrals over \(y\in I\)
gives the upper charges
\[
 C_K=\frac{6x_0^2}{d\sqrt{\pi e}}e^{2x_0^2/d},
 \qquad
 C_D=\frac{2q x_0^3}{\sqrt{\pi d}}\,
                     e^{q^2x_0^2/(4(\kappa-b))}.
\]
For the pairing use \(\int_0^{x_0} y\,dy=x_0^2/2\) and
\[
 \sup_{x\ge0} x e^{-\kappa x^2+qxx_0}
       \le \frac{1}{\sqrt{e\kappa}}e^{2x_0^2/d}.
\]
For the diagonal the factor \(x\) in \(a=qxy\) cancels
the reciprocal \(x\) in \(g(t)\), and completing the
square gives the displayed \(C_D\).

The ideal Gaussian Dirichlet minorant from (SG2) still
holds on all pairs with \(a\le6/25\). In fact
\(k_I\) and \(k_{\rm AP}\) both have nonnegative polar
coefficients; their constant terms are one and their
first coefficients exceed \((\cosh(6/25)-1)/(6/25)\).
The latter is an exact directed check and uses the AP
first coefficient \(5/(4\pi^2)\).
The secant slope of \(\cosh(ca)\) is increasing, so
both pairing factors dominate \(\cosh(ca)\) up to
\(a=6/25\). On all good-good pairs the earlier minorant
holds without restriction.
The omitted ideal Gaussian pairs lie in
\[
 \{x<x_0,\ y>Y\}\cup\{y<x_0,\ x>Y\},\qquad
                          Y=\frac{6}{25q x_0}>x_0 .
\]
Apply \((f(x)-f(y))^2\le2 f(x)^2+2 f(y)^2\).
The remaining conditional Gaussian in the ideal Dirichlet
form is the absolute value of a Gaussian with mean
\((r/c)x\) and variance \(d/(2c^2)\). The upper bound
on conditional omitted mass over the two rows is
\[
 \max\left\{
   \operatorname{erfc}\bigl(c(Y-rx_0/c)/\sqrt d\bigr),\
   \operatorname{erfc}\bigl(c(rY/c-x_0)/\sqrt d\bigr)
 \right\}.
\]
The first term bounds the exterior conditional probability
for \(x<x_0\); the second bounds the central conditional
probability for \(x>Y\). The lost normalized Dirichlet term
is at most \(2/c\) times this bound as an additional
potential charge.

Thus use \(V_T\) outside and \(V_I\) inside, add the three
uniform charges, and take the larger potential on any
enclosure cell meeting both cases. The same reserved
Hermite comparison with \(N=32\) then works on \(45\)
adjoining directed slabs. The smallest pivot exceeds
\(0.0112\). At \(r=.97\) this permits arbitrary central
mass \(1-e^{-10^{-6}}\) with width floor \(.32\) on
all other radii.

[Directed central-disk checker](check_three_cell_shifted_gaussian_width_center.py)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_shifted_gaussian_width_center.py

## Robustness to exceptional radii and an unrestricted exterior

There is a positive common exception allowance on each of the
four bands. The floor may fail on an additional arbitrary set
of radial mass below that allowance, outside the central disk
already omitted above. In particular the floor may be confined
to a bounded annulus if its outer radius is sufficiently large.
The proof gives the allowance in terms of the uniform local
width comparison. It does not specify a numerical outer radius.

The shifted relative inequality and the central-disk version
also give an upper bound for simplex-valued fractional angular
assignments. Indeed the arc rearrangement inequality holds by
maximizing one label at a time with the partner fixed. The
first-moment caps, closing sum and two-mode norm bounds hold for
fractional assignments as well. The rest of the argument uses
only their widths.

Fix one floor \(m\), let \(e\) be the radial mass of its
additional exceptional set, and suppose an actual partition \(A\)
is at least as stable as the simplex. Replace the three label
indicators on this set by the constant assignment \(b\),
obtaining \(\widetilde f\). The three resulting ordinary
Gaussian masses \(m_i'\) satisfy \(|m_i'-1/3|\le e\).
For \(e>0\), put \(\tau=e/(e+1/3-m)\) and form
\[
 f'=(1-\tau)\widetilde f+\tau v,\qquad
 v_i=1/3-\frac{1-\tau}{\tau}(m_i'-1/3).
\]
The three entries of \(v\) sum to one and are at least \(m\).
Thus \(f'\) is fractional and balanced exactly, and meets the
floor outside the permitted central disk. Its label \(L^1\)
distance from \(A\) is at most \(2(e+\tau)\). For \(e=0\)
simply take \(f'=1_A\).

Stability changes by at most this distance. In the quadratic
difference the test scores \(T_r(f_i'+1_{A_i})\) lie in
\([0,2]\), and the sum of the signed label differences vanishes
pointwise. Thus the absolute contribution is at most the sum
of the absolute label differences, integrated against Gaussian
measure. The directed width-floor reserve gives, for the widths
\(p'\) of \(f'\),
\[
 \int\sqrt t\,e^{-b_{\rm shift}t}|p'(t)-b|^2\,d\nu(t)
       \le 2(e+\tau)/C(r),
 \qquad
 C(r)=\frac{\sqrt\pi}{\sqrt{1-r^2}}\frac{\lambda_1}{200}.
\]
Here \(b_{\rm shift}=(1-c^2)/(1-r^2)\) is the ground-state shift.

Apply the [compact-band local width comparison](THREE_CELL_CONSECUTIVE_TWO_HARMONICS.md#from-bounded-concentrations-to-an-unrestricted-gaussian-exterior)
on its core \([L,U]\) with tolerance \(\delta\) and exception
mass \(\eta\). Let \(C_*>0\) lower-bound \(C(r)\) on the band,
and \(w_*>0\) lower-bound \(\sqrt t\,e^{-b_{\rm shift}t}\) on this compact
core and band. Since \(|p-p'|^2\le\sum_i|p_i-p_i'|\),
\[
 \int_L^U |p-b|^2\,d\nu
       \le 4(e+\tau)(1+1/(C_*w_*)).
\]
It suffices that this be at most \(\eta\delta^2\), by Markov's
inequality. In particular any
\[
 e\le
 \frac{\eta\delta^2}{4(1+1/(C_*w_*))(1+1/(1/3-m))}
\]
is permitted. Then the only competitive partition is a regular
simplex, up to its orbit. Taking the minimum of the four positive
allowances gives a common one on \([.88,.97]\).
