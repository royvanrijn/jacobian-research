# Quantitative area control at a Euclidean tripod and nested Gaussian disks

All three-cell partitions are ordinary and measurable. For a regular
tripod \(Y\) and a partition \(U\) differing from \(Y\) on a set
of **ordinary area** \(M\) inside radius \(D\) about its vertex,
write
\[
 {\cal J}_\sigma(U)=\iint g_\sigma(y-x)
   (1_{Y(x)=Y(y)}-1_{U(x)=U(y)})\,dx\,dy ,
\]
where \(g_\sigma\) is the planar Gaussian density of coordinate
variance \(\sigma^2\). We prove, without volume constraints,
\[
 {\cal J}_\sigma(U)\ \ge\
 .00008\,\frac{\sigma M^2}{(D+.325\sigma)^3}.                 \tag{1}
\]
The three directions are essential to the argument. Each controls
violations of one pair's separating line. Together these detect every
wrong label even when signed area changes cancel.

For correlated standard planar Gaussians let \(S_r\) be agreement,
\(0<r<1,\ h=\sqrt{1-r^2}\), and \(T_p\) a translation of the
centered tripod \(T\) by a vector of length \(p\). QJA3 applies
(1) to nested truncations at **every** such correlation. In particular
the cost of an arbitrary change within radius \(L\) about the origin
is at most \(O(hL^5)\) for \(p,h\le L\le .30\), uniformly as \(L\to0\).

**Balanced application.** Assume
\[
 10^{-8}\le h\le .01,\qquad h^3\le p\le .003,\qquad
 b=.46,\quad B=b+h\sqrt{20\log(1/h)}.
\]
Let \(A\) be balanced and satisfy the
[exterior condition (1) of DAC](THREE_CELL_DISPLACED_CORE.md#statement).
Put
\[
 L=\max\{.05h,\ .065p^{2/5}-.45h\}.
\]
Then
\[
 \Pr\{L<|X|\le B,\ A(X)\ne T_p(X)\}\le .002hp^2
 \quad\Longrightarrow\quad S_r(T)-S_r(A)\ge .01hp^2.         \tag{2}
\]
This imposes no local conditions inside radius \(L\). One may
take the larger of this radius and the
[FAJ disk](THREE_CELL_FREE_ANNULI.md) for deficit \(.006hp^2\),
by choosing the corresponding theorem.

## QJA1. Two sources of slack in one direction

Work first at unit scale with vertex at zero. Use the
[Euclidean fiber comparison J10–J13](EUCLIDEAN_THREE_CELL_JUNCTION.md#strict-comparison-by-fiber-rearrangement).
In coordinates \((s,x)\) along and normal to the ray of labels
\(A,B\), the reference has \(A\) on the left and \(B\) on the right,
separated by a centered third interval of half-length
\((-\sqrt3 s)_+\). Write \(a_s,b_s\) for the signed thresholds
in J11. The left half-line ending at \(a_s\) has zero signed
difference from the actual \(A\) fiber, and similarly for the right
half-line starting at \(b_s\) for \(B\). Set
\[
 w_s=(b_s-a_s)/2\ge0,\quad c_s=(a_s+b_s)/2.
\]
Let \(D_{A,s}\) be the infimum of the length of symmetric difference
of the \(A\) fiber from any left half-line, and \(D_{B,s}\) the
analogous quantity for right half-lines. These are measurable by
using rational endpoints. Put
\[
 f(s)=|c_s|+D_{A,s}+D_{B,s}.
\]
It vanishes outside \([-D,D]\). It bounds the length of \(A\)
on \(x>0\) plus that of \(B\) on \(x<0\). Indeed the symmetric
difference at the signed threshold is at most twice the infimum
by moving any trial threshold by the signed mass error. Half of
that symmetric difference lies on each wrong side relative to the
signed threshold, in the sense of equal excess and missing lengths.
The thresholds themselves can add at most
\((a_s)_++(-b_s)_+\le |c_s|\).

For fibers at \(s,t\) write \(w=|w_s-w_t|,\ c=c_s-c_t\),
\(d_i=D_{i,s}-D_{i,t}\) and \(F(x)=\mathbb E|x+Z|\) for
\(Z\) standard normal with density \(\phi\). Put
\[
 G(w,v)=\tfrac12(F(w+v)+F(w-v))-F(w).
\]
The ordinary disagreement cost in excess of the rearranged fibers
(centered third interval of half-length \(w_s\) with the two
complementary tails) is at least
\[
 G(w,V),\qquad V=|f(s)-f(t)|/3 .                             \tag{3}
\]
Here and below the normal displacement has been integrated and
the tangential weight \(\phi(t-s)\) remains to be applied.

Indeed the third-label comparison is nonnegative by the
[one-dimensional Riesz inequality (1.2)](https://arxiv.org/pdf/math/0506336)
for finite fibers and the symmetric decreasing Gaussian.
For \(A\), the binary difference at normal shift \(z\) is at least
\(\max(|a_s-a_t+z|,|d_A|)\). The first bound is J12. The second
uses the translation invariance and unit Lipschitz constant of
distance to the half-lines in symmetric difference. Likewise for
\(B\). Ordinary cost is half the sum of binary costs. Dropping
the distance bounds gives \(G(w,c)\) as in J13. Keeping them,
use \(\max(|x|,|d|)=(|x+d|+|x-d|)/2\). The lower bound becomes
the average of
\[
 F(w_s-w_t-c\pm d_A),\quad F(w_s-w_t+c\pm d_B)
\]
over the four entries, minus \(F(w)\). Pairing equal signs by
convexity gives \(G(w,(d_A+d_B)/2)\). The larger of
\(|c|, |d_A+d_B|/2\) is at least \(V\), proving (3).

Large \(w\) can make (3) weak. Use now the slack of the
[calibration J10](EUCLIDEAN_THREE_CELL_JUNCTION.md#rigidity-from-one-exact-two-sided-separation)
for the rearranged partition. On the half-plane \(x>0\) its
third label is \(m(s,x)=1_{x<w_s}\), and the calibrated order
is given by \(g(s,x)=-s-x/\sqrt3\). After cancellation of the
potential by the divergence identity, the slack integrand is
\[
 [2\phi(x-y)+\phi(x+y)]
 (|m(s,x)-m(t,y)|-
 \operatorname{sgn}(g(s,x)-g(t,y))(m(s,x)-m(t,y))).
\]
This is nonnegative. For \(|s-t|\le .65\), assume \(w_s\ge w_t\)
by exchanging endpoints. Take \(w_t+1.5<x<w_s\) and
\(1.13<x-y<1.5\). Then \(y>w_t\) and \(g(s,x)<g(t,y)\).
These pairs contribute at least
\(4(.37)\phi(1.5)(w-1.5)_+\ge .15(w-1.5)_+\).
All comparisons use ordered pairs. Subtracting the reference
before integrating is legitimate as in J11–J13, since the changes
have finite area.

For \(v\ge0\), \(\partial_v G(w,v)=\int_{w-v}^{w+v}\phi(x)\,dx\).
Thus \(G\) decreases in \(w\ge0\), and
\[
 G(w,V)\ge G(1.5,(V-(w-1.5)_+)_+)
\]
by containment of the integration intervals after increasing the
half-length by \((w-1.5)_+\). For \(0\le v\le1\),
\(\partial_v^2G(1.5,v)\ge 2\phi(1.5)e^{-1/2}>.15\).
Convexity beyond one gives
\(G(1.5,v)\ge \xi v-\xi^2/.30\) for \(0\le\xi\le.15\), by
integrating the derivative bound up to \(\xi/.15\) or using the
quadratic minimum. The calibration pays for the lost length.
Consequently the two slacks together dominate
\[
             \eta(f(s)-f(t))/3-\eta^2/.30                   \tag{4}
\]
for every \(|\eta|\le.15\) on \(|s-t|\le .65\).

## QJA2. From directional prices to ordinary area

Every misclassified point violates at least one pair separation,
since a tripod cell is the intersection of its two winning half-planes.
Use a direction with \(\int f\ge M/3\), among the three choices.
Write \(v=t-s,\ u=(s+t)/2,\ W=D+.325\).
On \(|v|\le.65,\ |u|\le W\) take
\(\eta=kvu,\ k=.025M/W^3\), zero elsewhere. This is admissible
by \(M\le\pi D^2\). For each retained \(v\), the support of the
difference permits integration over all \(u\) in the linear term:
\[
 \int u(f(u-v/2)-f(u+v/2))\,du=v\int f.
\]
Integrating (4) and using the other nonnegative slacks gives
\[
 {\cal J}_1(U)\ge
 \left(\int_{-.65}^{.65}v^2\phi(v)\,dv\right)
 \left(kM/9-2k^2W^3/.90\right)
 \ge .00008 M^2/W^3 .
\]
This proves (1) by scaling both coordinates by \(\sigma\).

## QJA3. Pricing every concentric truncation

Suppose \(U=T_p\) outside radius \(L\) about zero, and let \(M\)
be the ordinary area of their disagreement. Set
\[
 \sigma=h/\sqrt r,\qquad C=1/(2\pi r),\qquad \lambda=1/(1+r).
\]
Here the kernel scale differs from FAJ1. Writing \(R=|x|, S=|y|\),
the joint density is exactly
\(C g_\sigma(y-x)\exp(-\lambda(R^2+S^2)/2)\).
We claim
\[
 \begin{split}
 S_r(U)-S_r(T_p)\le C\bigg[
 &\lambda(2L\sigma\sqrt{2/\pi}+2\sigma^2)M\\
 &-e^{-\lambda L^2}\frac{.00008\,\sigma M^2}
                      {(L+p+.325\sigma)^3}\bigg].            \tag{5}
 \end{split}
\]

For each \(a\ge0\) truncate \(U\) to \(T_p\) outside radius \(a\).
Integrate its Euclidean agreement change with density
\(2\lambda a e^{-\lambda a^2}\,da\). All terms are absolutely
integrable by the finite area of the change. Every truncation
has nonpositive gain, and for \(a\ge L\) use (1) with \(D=L+p\).
This gives the negative term in (5).

To bound the error take \(R\le S\), write \(u=e^{-\lambda R^2}\),
\(v=e^{-\lambda S^2}\), \(q=\sqrt{uv}\), and denote the pair
agreement changes by \(\Delta\) for both endpoints and
\(\Delta_x\) for changing only \(x\). The difference from the
integrated truncations is
\[
 q\Delta-v\Delta-(u-v)\Delta_x
     =(q-v)(\Delta-\Delta_x)-(u-q)\Delta_x .
\]
The two coefficients are bounded by \(\lambda|S^2-R^2|/2\).
The differences multiplying them are bounded in absolute value
by the change indicator at \(y\) and \(x\), respectively.
The same bound holds in reverse order. For each changed endpoint
\(x\), integrate
\(|S^2-R^2|\le 2|x\cdot(y-x)|+|y-x|^2\) against \(g_\sigma\).
This proves (5). In particular maximizing the quadratic for
\(h,p\le L\le .30\) gives the asserted \(O(hL^5)\) estimate.

## QJA4. Uniform annular comparison including short radii

Use [FAJ3](THREE_CELL_FREE_ANNULI.md#faj3-combining-exceptional-sets-with-the-exterior-flux)
with a single free disk. Its proof permits the actual
\(S_r(U)-S_r(T_p)\) for \(E_*\), where \(U=A\) inside and
\(U=T_p\) outside the disk. Since \(|m|\le\sqrt2 M/(2\pi)\),
it suffices to show
\[
 S_r(U)-S_r(T_p)+.17hpM \le .009hp^2.                        \tag{6}
\]
Indeed \(.75\sqrt2/(2\pi)<.17\), so the reserve in FAJ3 suffices.
Put \(q=p^{2/5}\), \(H=h/q\). Then \(p/q<.031\) and \(L<.01\).

**Nested disks.** When \(H\le .13\), write \(l=L/q=.065-.45H\).
By (5) the left side of (6), divided by \(h\), is at most
\[
 q\,a(H)M-\frac{.15\cdot .00008 M^2}{q^3 b(H)^3},\quad
 a(H)=.16\cdot .501(1.60l+2.01H)+.17\cdot .031,\quad
 b(H)=.096-.124H .
\]
Here \(r>.9999,\ .325\sigma\le .326h\).
Maximization costs \(q^5 a(H)^2 b(H)^3/(4\cdot.15\cdot.00008)\).
Use \(q^5=p^2\), and bound the increasing \(a\) at the right
and decreasing \(b(H)\) at the left of each interval of length
.01. The coefficient is below .009.

**Short disks.** For \(H\ge .13\) use \(L=.05h\),
\((L+p)/h<.30\). At a changed point \(x\) let \(i=T_p(x)\),
\(j=U(x)\), and let \(d(x)\) be its distance to the \(i,j\)
separating line. The conditional score of \(i\) minus that of
\(j\) under \(T_p\) is at least
\[
                    .28 d(x)/h-.41hp .
\]
To see this, first take the conditional normal with mean relative
to the vertex \(r(x-pe)\), for translation \(pe\). Measure the
normal coordinate positively into \(i\) and the tangential
coordinate along the common ray. At normal coordinates
\(\pm z,\ z>0\), the two reflected winning regions have the same
tangential cutoff \(-z/\sqrt3\). Its upper tail has probability
at least \(\Phi(-.30)\), independent of the normal coordinate.
The normal density difference at \(z,-z\) is nonnegative, so
the score difference is at least
\(\Phi(-.30)(2\Phi(rd(x)/h)-1)\ge .28d(x)/h\).
Restoring the mean shift \(-(1-r)pe\) changes the expectation
of a function bounded by one in absolute value by at most
\(2\phi(0)(1-r)p/h\), by integrating the absolute directional
derivative of the normal density.

The area where a change has \(d(x)\le t\) is at most \(12Lt\)
by the three strips, hence \(\int_{\{U\ne T_p\}}d(x)\,dx
\ge M^2/(24L)\). Expand stability in the changes of the label
basis vectors. The linear term is minus twice the integrated
score difference, with Gaussian density between .158 and .16
on the disk. The quadratic term is at most
\(2M^2/(4\pi^2h^2)\) by the maximum joint density. Thus the
left side of (6) is bounded by
\[
 .305hpM-.02 M^2/h^2\le .305^2 h^4p^2/(4\cdot .02)<.009hp^2 .
\]
This completes (2).

## Scope

Run [the directed checks](check_three_cell_junction_area.py)
with python-flint and assertions enabled for the scalar estimates.
The power gain in (5) uses the area penalty for the full disk only.
The discarded penalties on smaller truncations are available
simultaneously. The error still charges every changed label
linearly, even a coherent displacement along a long arm.
A bound for the annulus and exterior of general maximizers is
missing. Neither (1) nor (2) settles the unrestricted middle gap.
