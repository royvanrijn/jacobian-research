# First-moment control of higher Hermite gains

Let \(T\) be the regular Gaussian three-sector simplex in
dimension \(d\ge2\), extended cylindrically, and let \(W_m(A)\)
be the sum over labels of their squared degree-\(m\) Hermite
norms. Write \(D_1(A)=W_1(T)-W_1(A)\). There is a finite
constant \(C\) such that
\[
             W_m(A)-W_m(T)\le C D_1(A)                       \tag{HM1}
\]
for every ordinary balanced three-cell partition if and only if
\(m\equiv1\pmod4\), for positive integers \(m\). The constants
for the allowed degrees can be chosen independently of \(d\).
In particular \(T\) uniquely maximizes \(W_1+W_5/3000\), up
to orthogonal maps, relabeling and null sets. The plain head
\(\sum_{m=1}^N W_m\) already fails at \(N=2\), and also fails
at \(N=5\) despite its favorable highest odd degree.
Positive-correlation stability uses the full convergent Hermite series.

## Regret from the first moment

Let \(B\) have rows \(b_i=\int_{A_i}x\,d\gamma\) and
put \(W=\|B\|_F^2\), \(F=9/(8\pi)=W_1(T)\). The last
equality follows by direct polar integration of each sector.
The rows of \(B\) sum to zero. Write \(p\) for the perimeter
of their triangle, counting a degenerate segment twice.
A planar support-function integral gives
\[
              W\le\mathbb E\max_i b_i\cdot X
                     =p/(2\sqrt{2\pi}).
\]
Indeed the angular integral of the support function equals
the perimeter, and the independent planar Gaussian radius
has mean \(\sqrt{\pi/2}\). The formula also holds by continuity
for a degenerate triangle. This is the elementary three-site
first-moment argument. [Khot–Naor on the three-cell propeller](https://cs.nyu.edu/~khot/papers/kernel.pdf#page=5)

If \(l_e\) are the three pairwise distances, then
\(\sum_e l_e^2=3W\) and \(p\le3\sqrt W\). Hence \(W\le F\)
and
\[
 \sum_{e<f}(l_e-l_f)^2=9W-p^2\le9(F-W).
\]
Because \((l_e+l_f)^2\le6W\), it follows that
\(\sum_e(l_e^2-W)^2\le18W(F-W)\), by the three-point
variance identity. Let \(P=I-\mathbf1\mathbf1^{\mathsf T}/3\).
A centered Gram matrix equals \(-PDP/2\), where \(D\) is
its matrix of squared distances. This identity gives
\[
 \|BB^{\mathsf T}-WP/2\|_F^2\le9W(F-W).
\]
Adding the orthogonal trace correction shows
\(\|BB^{\mathsf T}-FP/2\|_F^2\le9F(F-W)\).
Align the regular moment matrix \(B_*\) with \(B\) by a
singular value decomposition. Since
\((\sqrt\lambda-\sqrt{F/2})^2\le 2(\lambda-F/2)^2/F\),
the aligned matrices satisfy \(\|B-B_*\|_F^2\le18D_1(A)\).
For the corresponding aligned simplex \(T\) the linear
score regret is
\[
 L_1=F-\langle B_*,B\rangle
       =\tfrac12\big(D_1(A)+\|B-B_*\|_F^2\big)
       \le \tfrac{19}{2}D_1(A).                               \tag{HM2}
\]
Zero deficit forces zero regret and the winning simplex
labels almost everywhere. These estimates also work without
prescribed masses for the three labels.

## Controlling a finite projection of a transfer

Write \(e_i=1_{A_i}-1_{T_i}\) and let \(E_{ij}\) consist
of points with old label \(i\) and new label \(j\ne i\).
Use the unit normal \(n_{ij}=(b_i^*-b_j^*)/\ell\) where
\(\ell=3/\sqrt{8\pi}\). On \(E_{ij}\) write \(x=(t,y)\)
with \(t=x\cdot n_{ij}\ge0\), so its contribution to \(L_1\)
is \(\ell\int_{E_{ij}}t\,d\gamma\).

Let \(h_0,\dots,h_m\) be the normalized scalar Hermites and
put \(u_j=\sup_{0\le t\le1}|h_j(t)|\). On any measurable
set \(E\subset[0,\infty)\), the bound \(\phi(t)\le\phi(0)\)
shows that
\(\gamma_1(E\cap[0,1])^2\le2\phi(0)\int_E t\,d\gamma_1\).
Indeed the interval \([0,a]\) minimizes the first moment
among sets of the same mass for a density capped by \(\phi(0)\),
even if the density itself is allowed to vary. On \(t\ge1\),
Cauchy–Schwarz against \(t\) bounds the weighted integral of
\(|h_j|\), since \(\int_1^\infty h_j^2/t\,d\gamma_1\le1\).
Consequently
\[
 \int_E |h_j(t)|\,d\gamma_1
 \le (1+\sqrt{2\phi(0)}\,u_j)
              \left(\int_E t\,d\gamma_1\right)^{1/2}.
\]
Decompose a degree-\(m\) test \(\Psi_i-\Psi_j\) in
\(h_a(t)\) with coefficient functions of \(y\).
Their squared \(L^2\) norms sum to
\(\|\Psi_i-\Psi_j\|_2^2\). Apply the scalar bound on each
fiber and Cauchy–Schwarz in the other variables and in the
finite sum. This yields
\[
 \left|\int_{E_{ij}}(\Psi_i-\Psi_j)\,d\gamma\right|
 \le C_m\|\Psi_i-\Psi_j\|_2
                    \bigg(\int_{E_{ij}}t\,d\gamma\bigg)^{1/2},
 \quad C_m^2=\sum_{a=0}^m(1+\sqrt{2\phi(0)}\,u_a)^2.
\]
For a vector test with \(\sum_i\|\Psi_i\|_2^2=1\),
\(\sum_{i\ne j}\|\Psi_i-\Psi_j\|_2^2\le6\).
Summing and taking the supremum over such tests gives
\[
                 W_m(e)\le 6 C_m^2 L_1/\ell .                \tag{HM3}
\]

## Higher odd degrees with positive leading coefficient

Write \(n_{ij}=(b_i^*-b_j^*)/\ell\) as above. The
odd part of \(1_{T_i}\) is half the sum of the two centered
halfspace indicators at \(n_{ij},n_{ik}\).
This follows from
\(1_{T_i}(x)-1_{T_i}(-x)
 =1_{\{x\cdot n_{ij}>0\}}+1_{\{x\cdot n_{ik}>0\}}-1\).
For \(m=2j+1\), the degree-\(m\) projection of the scalar
halfspace is
\[
           b_m(t)=\frac{\phi(0)(-1)^j}{2^j j!\,m}\,
                                      \operatorname{He}_m(t).
\]
Here \(\operatorname{He}_m=\sqrt{m!}\,h_m\).
The coefficient follows by integrating the Gaussian
Hermite derivative over \(t>0\). The resulting simplex
pair score \(i\) minus \(j\) is
\[
   \frac12[2b_m(a)+b_m(b)-b_m(b-a)],\qquad
          a=x\cdot n_{ij},\quad b=x\cdot n_{ik}.              \tag{HM4}
\]
The three normals obey \(n_{jk}=n_{ik}-n_{ij}\).
On \(T_i\) both \(a,b\) are nonnegative.

For \(m\equiv1\pmod4\) and \(m>1\) the derivative of
\(b_m/\phi(0)\) has positive leading even degree. Let
\(-K_m\le0\) be a lower bound for its infimum.
The weight \(W_1+\varepsilon W_m\) replaces \(b_1(t)\)
in (HM4) by \(b_1(t)+\varepsilon b_m(t)\). Its derivative
is at least \((1-\varepsilon K_m)\phi(0)\). When \(a\ge0\),
each increment in (HM4) therefore bounds the corresponding
first-moment score increment by the factor
\(1-\varepsilon K_m\). The total linear regret for the
new score is at least \((1-\varepsilon K_m)L_1\).

The exact quadratic expansion around \(T\) now gives
\[
 \begin{split}
 &(W_1+\varepsilon W_m)(T)-(W_1+\varepsilon W_m)(A)\\
 &\hspace{10mm}\ge D_1(A)-\varepsilon(2K_m+6C_m^2/\ell)L_1\\
 &\hspace{10mm}\ge
 \left[1-\tfrac{19}{2}\varepsilon(2K_m+6C_m^2/\ell)\right]D_1(A).
 \end{split}                                                    \tag{HM5}
\]
This proves (HM1) in these degrees and strict optimality
for small enough positive \(\varepsilon\).
For \(m=1\) the assertion is immediate.

At degree five,
\(b_5(t)/\phi(0)=\operatorname{He}_5(t)/40\), whose derivative
is \((t^4-6t^2+3)/8\), at least \(-3/4\).
The first six normalized scalar Hermites have absolute
value at most one on \([0,1]\). For degree five use
\(0\le t^5-10t^3+15t\le15t-9t^3\le\sqrt{120}\) there.
For the lower degrees the explicit polynomials give the
bounds directly. Thus \(C_5^2\le24\) and \(\ell>1/2\),
giving the asserted strict comparison for \(\varepsilon=1/3000\).

## Finite signed combinations

Let \(\alpha=(\alpha_1,\ldots,\alpha_N)\) be finitely
supported with \(\alpha_N\ne0\) and \(N>1\).
The gain for \(\sum_m\alpha_m W_m\) satisfies a finite
upper linear bound as in (HM1) exactly when \(N\) is odd
and \(\alpha_N(-1)^{(N-1)/2}>0\).
For these weights the comparison permits arbitrary signs
at the lower degrees.

Indeed, the pair score of this multiplier is an
antisymmetric polynomial under reflection interchanging
\(i,j\), so it is divisible by \(a=x\cdot n_{ij}\).
Its quotient is a polynomial on the active two-plane.
In the favorable odd case its leading homogeneous part
is a positive multiple of
\[
  2 a^{N-1} + N\int_0^1 (b-t a)^{N-1}\,dt ,
  \qquad b=x\cdot n_{ik},
\]
by factoring the leading term of (HM4).
The two normals are independent and \(N-1\) is even,
so this homogeneous polynomial is positive outside the
origin. By homogeneity and compactness of the unit circle
the score quotient is bounded below. Thus the linear
regret of the signed multiplier is bounded below by
\(-C' L_1\) for a finite constant \(C'\).
Use (HM3) on the positive coefficients of its quadratic
transfer term and (HM2) to get the upper linear bound.
The far-radius tests below prove necessity.
In particular a favorable high odd stabilizing weight
allows a small perturbation of \(W_1\) in any prescribed
finite Hermite direction, if one may include a still
higher favorable odd degree.

## A balanced far-radius test excludes the remaining degrees

For any finite Hermite multiplier, suppose the polynomial
scores of \(T\) rank label \(j\) strictly above the true label
\(i\) at some interior point of \(T_i\).
A sufficiently small neighborhood has the same strict
score ordering. Reflection interchanging \(i,j\) and
preserving the other sector carries the neighborhood into
\(T_j\) and exchanges the score ordering.
Swap the two labels on equal-measure reflected
subsets. The first-variation gain is positive and linear
in their mass. The quadratic remainder is bounded in
absolute value by a constant times the squared mass for
subsets of these fixed compact neighborhoods, since the
finite multiplier has a continuous polynomial kernel.
Thus small ordinary balanced swaps strictly improve the
objective.

For even \(m\ge2\), the top homogeneous degree-\(m\)
parts of the three projected sector scores are pairwise
distinct. To see this, project onto harmonic two with
radial probe \(tL_{(m-2)/2}^{\,2}(t)\), where \(t=|x_{\rm act}|^2/2\).
The angular coefficient of a sector is proportional to
\(\sin(2\pi/3)\ne0\). Its radial integral is nonzero:
\(\int_0^\infty t L_a^{\,2}(t)e^{-t}dt=1\).
This follows by integrating the Laguerre generating series
to obtain \((1-z)^{-1}\). The highest homogeneous part
retains that harmonic, which differs between sectors
rotated by \(2\pi/3\).
Choose an angle where the top homogeneous scores have a
unique winner and where neither it nor its antipode is a
simplex tie. The polynomial winner is the same at the two
angles, since the top homogeneous degree is even.
The true sector labels are different there, so one angle
has a score inversion for all sufficiently large radii.
The inversion gap is at least a positive multiple of
\(R^m\) at radius \(R\).

For odd \(m\equiv3\pmod4\), (HM4) has negative leading
coefficient along every interior ray of \(T_i\) against
either competitor. Indeed \(2a^m+b^m-(b-a)^m>0\) when
\(a>0\). Here too a wrong score wins by a multiple of \(R^m\).
In both cases swap subsets near a large such point and its
reflected partner. If their total Gaussian mass is \(v\),
then \(W_m(A)-W_m(T)\ge c R^m v\) for small enough \(v\).
Meanwhile \(D_1(A)\le2L_1\le C Rv\) using the original
simplex alignment, with constants independent of \(R\).
The ratio diverges, proving failure of (HM1).

The same leading-term argument excludes any finite
multiplier with highest nonconstant degree even and
nonzero coefficient, and any with highest odd degree
whose weighted halfspace coefficient is negative.
It applies in particular to the plain heads with even
\(N\) or \(N\equiv3\pmod4\).
Even a favorable highest odd degree alone does not ensure
the score order. In the plain fifth-degree head, at distance
\(x\) along the positive bisector of one sector, its score
minus either other score equals
\[
 \frac{\sqrt6}{\sqrt\pi}
     \left(\frac{27x^5}{5120}-\frac{15x^3}{128}
                    +\frac{45x}{64}\right)
   +\frac{\sqrt3}{\pi}\left(-\frac{5x^4}{128}+\frac{3x^2}{8}\right).
\]
The odd terms are (HM4) with \(b_1+b_3+b_5\).
For the even terms use harmonics two and four and their
radial Laguerre factors, with angular coefficients
\(\sin(k\pi/3)/(k\pi)\).
At \(x=4\) the difference is
\(57\sqrt6/(80\sqrt\pi)-4\sqrt3/\pi<0\),
so a reflected balanced swap improves this head too.
