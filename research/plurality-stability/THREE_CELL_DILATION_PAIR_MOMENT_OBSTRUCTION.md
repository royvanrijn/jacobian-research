# Scalar and centered-affine probes do not bound DC6

For a balanced ordinary planar partition write
\(F(x,y)=\sum_i1_{A_i}(x)1_{A_i}(y)\). Denote the linear volume
probe in (DC6) by \(\mathscr D_r(F)\). At an actual maximizing
partition this is the dilation energy \(\mathcal A_b\).
The chart-free entry threshold on \([.90,.91]\) is \(2.5\cdot10^{-8}\)
by (DC7).
[Dilation probe and entry](THREE_CELL_DILATION_CONICAL_ENTRY.md)

There is one symmetric rotation-invariant kernel \(\widehat F\in[0,1]\)
with ordinary row balance \(1/3\) and angular mean \(1/3\) at **every
pair of positive radii**, such that the following hold.

* For every correlation \(q\in(0,1)\) and every common centered
  dilation, its agreement integral is exactly that of the regular
  simplex. Thus all scalar anchor inequalities, the value and
  slope conditions, and finite centered-dilation value tests can
  hold with equality simultaneously.
* \(\mathscr D_r(\widehat F)>6.9\cdot10^{-8}\) on the entire band
  \([.90,.91]\).
* A single explicit signed angular Gram test of \(\widehat F\) fails.
  Its conditional angular deficit also has the wrong sign on an
  open set of radii. These two obstructions use constraints on
  one common label assignment.

Here row balance is \(\int\widehat F(x,y)d\gamma_2(y)=1/3\) for
almost every \(x\). The construction is a witness for the indicated
pair-moment relaxation. The shared angular tests below reject it as
an ordinary partition.

## Preserving the tested statistics

Put \(a=|x|^2,\ b=|y|^2,\ c=x\cdot y\), and use
\(s=a+b,\ w=a-b\). Under independent standard planar Gaussians,
the density of \((a,b,c)\) is
\[
  \frac{e^{-s/2}}{4\pi\sqrt{ab-c^2}}
  \quad(a,b>0,\ |c|<\sqrt{ab}).
\]
Indeed \(a,b\) have exponential densities of rate \(1/2\), and the
angle cosine is distributed according to the arcsine law.

The common-rotation average of the simplex agreement is
\(F_*(a,b,c)=(1-3\arccos(c/\sqrt{ab})/(2\pi))_+\).
It has angular mean \(1/3\) for each pair of radii. Set
\[
 P(t)=(1-t^2)_+^4,\qquad
 \psi(a,b,c)=P(a-2)P(b-2)P\!\left(\frac{c-9/20}{9/20}\right),
 \quad L=\partial_a\partial_b(\partial_a-\partial_b)^2 .
\]
On the support of the derivatives of \(\psi\),
\(a,b\in[1,3]\) and \(c\in[0,9/10]\), strictly inside
\(|c|<\sqrt{ab}\). Define
\[
 \widehat F=F_*+\eta e^{s/2}\sqrt{ab-c^2}\,L\partial_c\psi,
 \qquad \eta=10^{-6}.                                         \tag{DP1}
\]
The perturbation vanishes off this box. The weak derivatives in
(DP1) are ordinary bounded functions, since each \(P\) is
\(C^3\) and at most three derivatives land on each \(a,b\) factor.
The kernel is symmetric. The elementary bounds
\(\|P'\|_\infty\le2,\ \|P''\|_\infty\le8,\ \|P'''\|_\infty<119\)
give \(|\widehat F-F_*|<.162\). For the second derivative use
\(P''=-8(1-t^2)^3+48t^2(1-t^2)^2\) inside the support.
For the third use \(P'''=(1-t^2)(144t-336t^3)\) and maximize the
two absolute monomials separately. On the box \(F_*\ge1/4\)
and \(F_*<.79\), which proves the range condition.

Multiplying the perturbation by the conditional angular density
cancels the square root in (DP1). The remaining integral at fixed
\(a,b\) is proportional to \(\int\partial_c L\psi\,dc=0\).
This gives exact radius-pair angular balance and hence ordinary
row balance. The local pair table with entries \(\widehat F/3\)
on its three diagonals and \((1-\widehat F)/6\) off the diagonal
even has uniform label marginals \(1/3\) at each pair of points.

To see the remaining cancellations, multiply (DP1) by the
independent Gaussian density. Every probe depending only on
\((s,c)\) annihilates the perturbation. For fixed \(s,c\),
\(\partial_a-\partial_b=2\partial_w\), so the integral of the
total derivative over \(w\) vanishes. The same holds for
probes affine in \(w\). The exact endpoint Mehler density
relative to independent Gaussians is
\[
 M_q=(1-q^2)^{-1}
       \exp\!\left(\frac{qc-q^2s/2}{1-q^2}\right).
\]
The pullback density of the same pair after a common centered
dilation also depends only on \((s,c)\), for every scale.
Thus (DP1) preserves all these agreements. The conical
reference is unchanged by the dilation and is balanced.
Differentiation of the exact agreement as a function of \(q\)
gives the exact equality of slopes.

## The DC6 probe sees the missing quadratic direction

Write \(d=1-r^2\). In (DC6),
\(U=(s+2c)/(2(1+r)),\ V=(s-2c)/(2(1-r))\) and
\(C^2=w^2/(4d)\). Thus the only non-scalar term in (DC6) is
\(-r^2 w^2/(4d^2)\). The reference has zero volume probe, since
its dilation derivative vanishes as a distribution. Indeed the
unsymmetrized volume integrand times \(M_r\) in (DC6) is
\(-\operatorname{div}_{\gamma_x}(M_r L_x x)\), paired with a
function independent of \(|x|\) at fixed angle and fixed \(y\).
Gaussian exhaustion justifies the integration by parts.

Integration by parts in \(c,a,b,w\) now gives
\[
 \mathscr D_r(\widehat F)
   =\frac{\eta r^7}{8\pi d^5}
            \int M_r(a,b,c)\,\psi(a,b,c)\,da\,db\,dc .
                                                               \tag{DP2}
\]
Indeed \(L(w^2M_r)=8\partial_a\partial_b M_r
=2r^4M_r/d^2\), and \(\partial_cM_r=(r/d)M_r\).
The four derivatives in \(L\) give no sign change under
integration by parts, and the fifth derivative in \(c\)
cancels the minus sign from the \(w^2\) coefficient. The
integrations are valid by weak differentiation of the
compactly supported factors, with no boundary terms.

The integral of \(P\) is \(256/315\). The product bump in
(DP2) has mass \((9/20)(256/315)^3\) and mean
\((a,b,c)=(2,2,9/20)\). Jensen gives a lower bound for its
integral against \(M_r\) by evaluating the exponential at this
mean. The factor \(r^7/d^6\) increases in the band, and the
exponent \(((9/20)r-2r^2)/d\) decreases there, by
differentiation. The two endpoints and the exact bump mass
give a directed lower bound exceeding \(6.9\cdot10^{-8}\)
uniformly.

## Shared angular tests detect the witness

Every kernel of the form \(\sum_i1_{A_i}\otimes1_{A_i}\), and
every average of such kernels, is positive semidefinite on
\(L^2(\gamma_2)\). For (DP1) choose the real test
\[
 u(x)=\sqrt a\,p(a)\cos(\arg x),\qquad
 p(a)=(a-2)+(a-2)^3-44 .
\]
Under the radial law weighted by \(\sqrt a\), the first three
moments of \(a\) are \(3,15,105\). Thus the Gaussian radial mean
of \(\sqrt a\,p(a)\) is zero. The reference angular kernel gives zero on this test
by radial independence. Averaging over the common angle
multiplies \(\sqrt{ab}p(a)p(b)\) by \(c/(2\sqrt{ab})\).
Moving \(L\partial_c\) onto \(c\,p(a)p(b)/2\) then yields
\[
 \langle u,\widehat F u\rangle
   =-\frac{\eta}{4\pi}\left(\int P(a-2)p'(a)\,da\right)
                      \left(\int P(a-2)p'''(a)\,da\right)
                      \left(\int P\!\left(\frac{c-9/20}{9/20}\right)\,dc\right)
   <0 .
\]
The product of the two second-derivative integrals vanishes
by oddness about \(a=2\). The other factors are positive.

For the conditional angular test, at \(a=b=2\) one has
\(L[P(a-2)P(b-2)]=-128\). For any positive \(\alpha\), the
conditional angle integral of \(\widehat F-F_*\) against
\(e^{\alpha c}\) at these two radii is strictly positive.
It has the sign of
\((-128)\int e^{\alpha c}\partial_cP((c-9/20)/(9/20))\,dc>0\).
This persists on a neighborhood of the radius pair. An
actual common assignment with all circular masses \(1/3\)
satisfies the opposite inequality by angular rearrangement.
In fact the exact conditional angular mean of (DP1) would
force equal widths in any realization. If \(z(a)\) is the
vector of widths centered at \(p_*\), that mean implies
\(z(a)\cdot z(b)=0\) almost everywhere. Integrating its square
gives \(\operatorname{tr}[(\int zz^{\mathsf T})^2]=0\), hence
\(z=0\) almost everywhere. The witness illustrates why a certificate needs angular
realization or joint score Gram constraints in addition to
isotropic value, slope and dilation probes.

The triangle inequalities also reject every compactly supported
perturbation of this type. In fact suppose a balanced range-bounded
kernel \(K\) agrees with \(F_*\) whenever either endpoint has
radius outside a fixed compact radial range. For a pair of angle
distance \(0<\theta<2\pi/3\), take a third point at an exterior
radius whose angle lies between the two. The triangle inequality
with the first pair subtracted gives \(K(x,y)\ge F_*(x,y)\), since
the reference is affine in angle distance there. Extend the
short arc beyond one endpoint by a positive angle keeping total
distance below \(2\pi/3\). A second exterior choice gives
\(K(x,y)\le F_*(x,y)\) by the triangle inequality with the
first pair added. Each choice uses a positive-measure set of
third points, so the argument holds for almost every pair.
For larger angle distances \(F_*=0\), and nonnegativity and
ordinary row balance now force equality there too. Thus the
range, row and scalar tests in the obstruction are genuinely
weaker than the triangle-strengthened relaxation.

## An exact mixed probe for actual assignments

Let \(\mathcal L=x_1\partial_2-x_2\partial_1\) and
\(\mathscr R_r(f)=\|\mathcal L T_{\sqrt r}f\|_2^2\), summed over
the labels. For an actual ordinary partition, using \(G=f(X)\cdot f(Y)\),
\[
 \mathscr D_r(F)+\mathscr R_r(f)
 =\mathbb E_r G\,\left[
       \frac r4(U^2-V^2)-\frac{r^2}{d}UV
       +\frac{r(2r-1)}{1-r}U+\frac{r(1+2r)}{1+r}V \right].       \tag{DP3}
\]
Differentiate \(\langle f,T_r(f\circ R_\theta)\rangle\)
twice at zero. Commutation with rotations and skew symmetry of
\(\mathcal L\) give minus \(\mathscr R_r\). In the pair density
the same derivative is
\(\mathbb E_r G[(r/d)^2(X\wedge Y)^2-(r/d)c]\).
Since \((X\wedge Y)^2=d(UV-C^2)\), adding the positive
rotational curvature to (DC6) cancels \(C^2\) and gives (DP3).
All differentiations are justified by Gaussian domination on
a neighborhood of zero. The right side uses only the
isotropic pair variables \((U,V)\). On the left the rotational
curvature is exactly
\(\sum_{n,m}m^2r^n W_{n,m}(f)\) in simultaneous Hermite
degree and circular-frequency coordinates, by Parseval. In
particular it is at least
\(rW_1(f)+4r^2(W_2(f)-W_2^{\rm rad}(f))\). In a shared
certificate it is the lower bound on this same angular
curvature that can upper bound the DC6 contribution at given
isotropic moments. The obstruction (DP1) keeps the right side
fixed and decreases the rotational curvature by exactly (DP2).

There is a one-score version of \(I_r(F)\), the right side of
(DP3). Let \(\mathcal W_s(F)=\mathbb E_s[G(|X|^2+|Y|^2)]\).
In \((s,c)\) pair coordinates, with \(s=a+b\) denoting the
sum of squared endpoint radii, the polynomial in (DP3) is
\[
 \frac{rs}{2}\,\partial_r\log M_r -s+\frac{s-2rc}{d}.
\]
For an actual stationary maximizer, ordinary centered
dilation stationarity gives
\[
 \mathbb E_r G\,\frac{|X|^2+|Y|^2-2r X\cdot Y}{d}
    =4S_r(f)-2\beta\cdot d_{\rm flux},\qquad
 (d_{\rm flux})_i=\int (2-|x|^2)f_i\,d\gamma_2 .
\]
This follows by differentiating the determinant and exponent
of the pulled-back Gaussian pair density at unit dilation
and equating the derivative to the stationary price term.
Thus on actual maximizers
\[
  I_r(F)=\frac r2\,\mathcal W'_r(F)-\mathcal W_r(F)
                          +4S_r(f)-2\beta\cdot d_{\rm flux}.
\]
The two probes \(S'_r\) and \(\mathcal W_r\) are related by
\(\mathcal W_r(F)=4S_r(f)+2rd S'_r(f)-2(1+r^2)\beta\cdot d_{\rm flux}\),
by substituting this stationarity equality into
\(\mathbb E_r G\,\partial_r\log M_r=S'_r(f)\).
These equalities use the stationary prices at \(r\) only.
Differentiating them as identities across rates would
require a separately justified family of stationary
assignments. In particular \(\mathcal W'_r(F)\) remains a
mixed correlation and radial-score probe at a fixed
candidate.

## Signed angular transfer at a right contact

Let \(t=1_T\) be any labeled rotation of the simplex and \(e=f-t\).
For a right contact assume \(S_r(f)=S_r(t)\) and \(S'_r(f)\le S'_r(t)\).
Write \(I_r(F)\) for the right side of (DP3) and put
\[
 \mathcal H_r=-\mathcal L^2 T_r-T_r+\tfrac12 r\,\partial_r T_r .
\]
Then the same assignment satisfies the finite-tail upper bound
\[
 \mathcal A_b
 \le I_r(F)-I_r(F_T)-2\langle e,\mathcal H_rt\rangle
       -\sum_{(n,m)\in E}r^n(m^2-1+n/2)\,W_{n,m}(e)
                                                               \tag{DP5}
\]
for any finite set \(E\) of simultaneous Hermite-degree and
circular-frequency indices of positive degree. The linear probe
uses explicit simplex scores; the last term can use whichever
head moments are already present.

To prove (DP5), write the change of rotational curvature as
the change of the quadratic form for \(\mathcal H_r\) plus the
change of \(S_r\) minus half \(r\) times the change of \(S'_r\).
The value change vanishes and the slope contribution is
nonnegative. Expanding the quadratic form gives its transfer
pairing and the diagonal form on \(e\). Its multiplier
\(m^2-1+n/2\) is nonnegative at all positive degrees: modes
with \(m=0\) have even degree \(n\ge2\), and \(|m|\ge1\) pays
the term \(-1\) itself. The constant degree of \(e\) vanishes
by balance. Dropping every unretained term in this form
therefore gives a lower bound for the change in rotational
curvature. Subtract it in (DP3), using
\(\mathscr D_r(F_T)=0\), to obtain (DP5).
Unlike an absolute angular moment truncation, this step incurs
no discarded unfavorable high-degree energy. An upper
bound on \(I_r(F)-I_r(F_T)-2\langle e,\mathcal H_rt\rangle\)
from the common label assignment and its balanced
competitor comparisons would turn it into a band certificate.

## One six-rotation Gram test

For an actual assignment define
\[
  C_r(\theta)=\langle f,T_r(f\circ R_\theta)\rangle,\qquad
  Q_3(F)=\frac{C_r(0)-2C_r(\pi/3)+2C_r(2\pi/3)-C_r(\pi)}6 .
\]
This is the normalized Gram direction \((1,-1,1,-1,1,-1)\)
of the six equal-angle rotated copies of \(T_{\sqrt r}f\).
Equivalently it is the sum of the nonnegative smoothed energies
of the circular frequencies \(m\equiv3\pmod 6\). The simplex
has zero energy at these frequencies. On a true right contact,
(DP5) can therefore subtract the additional term
\(\tfrac{19}{2}Q_3(F)\) by omitting those frequencies from its
finite head \(E\). Their multiplier in (DP5) is at least
\(3^2-1+3/2\), and their transfer energy equals their absolute
assignment energy.

The formula for \(Q_3\) defines a linear pair probe by
rotating the pair kernels. Applied to (DP1) it is strictly
negative throughout \([.90,.91]\). To check this directly,
let \(v=\sqrt{3/4}\sqrt{ab-c^2}\) and \(\kappa=r/d\).
After averaging the two signs of \(X\wedge Y\) and cancelling
the Gaussian density factors in (DP1), the integrand of the
perturbation of \(Q_3\) is
\[
 \frac{\eta e^{-r^2(a+b)/(2d)}}{24\pi d}\,
 L\partial_c\psi\,
 \left[2\sinh(\kappa c)-2\sinh(\kappa(c/2+v))
                         -2\sinh(\kappa(c/2-v))\right].
\]
The sum of the last two terms is even in \(v\), so the kernel
is entire in each one of the three scaled panel variables when
the other variables are real. Use the same transformations
\(a=2+u,\ b=2+v_0,\ c=(9/20)(1+w_0)\), all on \([-1,1]\).
The derivative in \(c\) cancels the last Jacobian. In each
variable, the polynomial factor has degree at most seven.
On the complex disk of radius two about zero in one
scaled variable, \(|a|,|b|\le4,\ |c|\le1.35\) and
\(|\exp(-r^2(a+b)/(2d))|\le1\). Each exponential term is
bounded by \(\exp(31)\), using
\(\kappa(1.35+\sqrt{16+1.35^2})<31\). For the differentiated
rate integrand, including \(d^{-1}\), the same bound is
multiplied by at most \(700\), obtained by differentiating
the exponent and the prefactor on these disks.

Tensor Gauss–Legendre quadrature of order \(40\) is exact
against the first \(73\) Taylor terms in each variable
after multiplication by the bump derivative. The remaining
Taylor tail is bounded by \(2^{-72}\exp(31)\) per
exponential term. Telescoping the tensor rule costs a factor
\(48\) from the sum of the masses of quadrature and integration.
The product bump derivative has absolute value at most
\(1200\) on the real cube using \(\|P'''\|_\infty<118\).
Thus the absolute quadrature error is at most
\[
 \frac{\eta}{4\pi(1-.91^2)}\,
             48\,(1200)\,2^{-72}e^{31}<1.65\cdot10^{-10}.
\]
The replay brackets every quadrature node by opposite
Legendre signs, determines its positive weight by directed
arithmetic, and combines the center values with the derivative
enclosures on 32 closed rate slabs. It gives the uniform
upper bound \(Q_3(\widehat F)<-1.37\cdot10^{-7}\).

## Joint finite constraints from radial rotations

For polynomial radial speeds \(g_i(a)\) put
\(\kappa=r/d\) and \(K_{\rm rot}=\kappa c-\kappa^2(ab-c^2)\).
At an actual maximizing partition there is a positive semidefinite
matrix on every finite family of speeds,
\[
 \left[\mathbb E_r G\,K_{\rm rot}\,
       (g_i(a)-g_i(b))(g_j(a)-g_j(b))\right]_{i,j}\succeq0 .
                                                               \tag{DP4}
\]
Indeed \(x\mapsto R_{t g(|x|^2)}x\) preserves the Gaussian measure
and all label masses. After transforming both endpoints, the
angular difference in the Mehler density changes by
\(t(g(a)-g(b))\). Its second derivative at zero has the
opposite sign to the diagonal of (DP4). Maximality for every
linear combination proves the matrix inequality. Derivatives
on a neighborhood of zero are bounded by polynomials times
the joint radial Gaussian majorant, which also covers unbounded
polynomial speeds. This supplies a maximality constraint on the
same signed curvature kernel as (DP3).

Both (DP3) and (DP4) admit shared finite-moment enclosures.
At fixed \(r\) set \(\alpha=r^2/(2d)\) and use tensors
\[
  V_{n,k,i}=\int e^{-\alpha|x|^2}|x|^{2k}x^{\otimes n}1_{A_i}(x)
                                                 \,d\gamma_2(x).
\]
In each term of the power series \(e^{\kappa c}\), the
independent-pair moment of
\(G e^{-\alpha(a+b)}a^k b^l c^n\) is
\(\sum_i\langle V_{n,k,i},V_{n,l,i}\rangle\).
Thus the probes can all use one shared Gram of actual moments.
For a finite head through \(N\), the absolute remainder in the
exponential is at most \(\theta^{-N-1}e^{\theta\kappa|c|}\)
for \(1<\theta<1/r\). A polynomial prefactor can be
majorized using \(0\le a,b\le s,\ |c|\le s/2\).
A term \(s^j\) in that majorant costs at most
\[
 \frac{\theta^{-N-1}}{d}\,\frac{2^j(j+1)!}{\chi^{j+2}},
 \qquad \chi=1+2\alpha-\theta\kappa=\frac{1-\theta r}{d}>0 .
\]
This follows from the \(\chi^2_4\) law for \(s\) under the
independent pair. These bounds specify one finite version of
the angular curvature constraint without independent surrogate
pair marginals.

The required estimate across the large-energy branch is still
open for actual maximizers. The band \([.90,.91]\) remains in the unrestricted gap.

[Directed numeric constants](check_three_cell_dilation_pair_moment_obstruction.py) ·
[Directed six-rotation test](check_three_cell_dilation_six_rotation.py)

    .venv/bin/python -B research/plurality-stability/check_three_cell_dilation_pair_moment_obstruction.py

    .venv/bin/python -B research/plurality-stability/check_three_cell_dilation_six_rotation.py
