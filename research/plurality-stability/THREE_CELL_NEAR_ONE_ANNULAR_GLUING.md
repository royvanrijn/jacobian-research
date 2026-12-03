# Averaged gluing for microscopic tripod comparisons

A sharp replacement at a variable radius charges only the two-endpoint
interaction of the defect across that radius. A thin annular defect
need not be described by graphs. The resulting bound controls the
central fit modulo a translated apex when combined with a
volume-preserving comparison.

## Averaging the mixed defect

Use the planar unit Gaussian kernel \(G\). For any ordinary profile
\(u\) and a reference tripod \(Y\) with apex zero, put
\(D=\{u\ne Y\}\), \(d=u-Y\) in indicator coordinates,
\(d_s=d\,1_{B_s}\), and \(U_s=Y+d_s\).
Write
\[
  I(s)=\int_{|x|\le s<|y|}G(x-y)1_D(x)1_D(y)\,dx\,dy .
\]
The agreement gain of replacing \(u\) by \(Y\) on \(B_s\) is
\[
 \mathcal J(U_s)-2\langle d_s,G*(d-d_s)\rangle
                      \ \ge\ \mathcal J(U_s)-4I(s).
 \tag{AG1}
\]
Indeed the self and linear reference terms sum to the relative cut
\(\mathcal J(U_s)\). Each changed label vector has norm \(\sqrt2\).
One can also retain only the positive part of the signed label
pairing wherever it is available.

Let \(R\ge1\), \(\mathcal A_R=B_{3R}\setminus B_{R/2}\),
\(D_R=D\cap\mathcal A_R\), and set
\[
 c_R(a,b)=\bigl(\min(2R,b)-\max(R,a)\bigr)_+,\qquad
 \tau_R=\frac{\pi R^2}{4}\exp(-R^2/8)
                     +4\pi R^2\exp(-R^2/2).
\]
There is a radius \(s\in[R,2R]\) with
\[
 \begin{split}
 I(s)&\le \frac{1}{2R}\iint_{D_R^2} G(x-y)
    \left|[\,|x|\,]_R^{2R}-[\,|y|\,]_R^{2R}\right|\,dx\,dy+\tau_R\\
 &\le \frac{1}{2R}\iint_{D_R^2}|x-y|G(x-y)\,dx\,dy+\tau_R ,
 \tag{AG2}
 \end{split}
\]
where the bracket clamps to \([R,2R]\).
For pairs with both endpoints in \(D_R\), average the indicator
\(|x|\le s<|y|\) in \(s\). The length of valid radii is
\(c_R(|x|,|y|)\). The sum of this length and its reversed length
is the absolute difference of the clamped radii. Interchanging
the pair endpoints yields the factor \(1/2\). The bound on pairs
with \(|x|<R/2\) uses \(|x-y|\ge R/2\) and integrates first in \(y\).
For \(|y|>3R\) one has \(|x-y|\ge R\) and \(|x|\le2R\).
These two tail bounds hold for each radius before averaging.
Continuity of \(I\) on this compact radius interval follows by dominated
convergence using the outer factor \(1_{B_{2R}}(x)\).

The distant pairs also satisfy the changed-area bound
\[
            I_{\mathrm{far}}(s)\le
                      m_s\bigl(\exp(-R^2/8)+\exp(-R^2/2)\bigr).
\]
Here one retains the restriction \(x\in D\cap B_s\) in
the two planar Gaussian tail estimates. Choose a radius
using the average of just the annular pairs. In (AG5)
or (AG7) one may then absorb four times this new tail
coefficient into the linear \(m_s\) error and use only
the annular contribution in \(\bar I\).


An estimate in terms of actual defect columns is also available.
Decompose \(D_R\) into any measurable disjoint pieces \(D_j\).
In any chosen orthogonal tangent-normal coordinates for piece \(j\),
let \(b_j(t)\) be its normal section length at tangent coordinate \(t\).
Then (AG2) gives
\[
 I(s)\le \frac{1}{2R}\sqrt{\frac{2}{\pi\exp(1)}}
                   \left(\sum_j\|b_j\|_{L^2(\mathbb R)}\right)^2+\tau_R .
 \tag{AG3}
\]
In fact \(|z|G(z)\le2\sqrt{2/\exp(1)}\,G_{\sqrt2}(z)\), with
\(G_{\sqrt2}=G*G\). Its bilinear form satisfies Cauchy–Schwarz
by this factorization. On a single piece, bound the normal density
by \(\phi_{\sqrt2}(0)=1/(2\sqrt\pi)\), and use the tangential
convolution norm one. The bound also applies when some defect columns
are arbitrarily wide. If a column \(L^2\) norm is infinite the displayed
estimate is interpreted with infinite right side.

## Thin annular defects

Suppose \(D_R\) lies in the union of the three two-sided strips
of half-width \(h\) about the supporting lines of \(Y\), with
\(0<h\le1\). Each strip meets \(B_{3R}\) in area at most \(12Rh\).
The normal marginal of \(|z|G(z)\) is
\(\phi(t)\mathbb E\sqrt{Z^2+t^2}\le\phi(t)\sqrt{1+t^2}\le\phi(0)\).
Consequently (AG2) improves to \(I(s)\le108\phi(0)h^2+\tau_R\)
for some \(s\in[R,2R]\).

For \(R\ge25\) one can use every radius in this interval and the
stronger bound
\[
                    I(s)\le 4h^2+\tau_R .
 \tag{AG4}
\]
To prove this, split the annular defect measurably among its three
lines. For pairs from one strip, extend the tangential integral to
the entire strip subject to the given inner and outer disk restrictions.
For normal coordinates \(v,w\in[-h,h]\), let
\(a=\sqrt{s^2-v^2}\), \(b=\sqrt{s^2-w^2}\) and \(c=b-a\).
The tangential integral is at most
\(2\int_0^\infty\overline\Phi(c+z)\,dz\), by extending the source
interval toward the left end for the right outer ray and toward the
right end for the left outer ray. The symmetry in \(v,w\) turns
this bound into \(F(c)=\mathbb E|Z+c|\) in the normal integral.
Since \(F(c)\le2\phi(0)+\phi(0)c^2\), and \(|c|\le h^2/s\),
one strip contributes at most \(4h^2\phi(0)^2(2+h^4/R^2)\).
Summing over the three strips gives \((6/\pi)(2+h^4/R^2)h^2\).

For different lines, if \(x\in\mathcal A_R\) has distance at most
\(h\) to its line, its normal distance from any point in another
strip measured using that other line is at least
\[
      \frac{\sqrt3}{2}\sqrt{R^2/4-h^2}-\frac32 h\ge R/5
\]
when \(R\ge8h\). Integrating the normal Gaussian first bounds its
convolution with either other strip by \(2h\phi(R/5)\).
The different-line contribution is at most \(144Rh^2\phi(R/5)\)
using the \(36Rh\) total area bound. The coefficient from both
contributions is below four at \(R=25,\ h\le1\), and decreases as
\(R\) grows with \(h\) fixed. The distant pairs still cost at most
\(\tau_R\).

The order \(h^2\) is needed even for a normal-strip defect.
In one positive ray use a rectangle
\([R-2,2R+2]\times[0,h]\) of transferred labels, leaving the
reference unchanged elsewhere. For each \(s\in[R,2R]\) and
\(R\ge25\), the two tangent intervals
\([s-1,s-1/2]\) and \([s+1/2,s+1]\), at all normal coordinates in
\([0,h]\), are inside and outside \(B_s\), respectively.
Their pair kernel is at least \(\exp(-5/2)/(2\pi)\).
Thus \(I(s)\ge h^2\exp(-5/2)/(8\pi)\) for all these radii.
The annular mismatch divided by \(R^2\) tends to zero with fixed
\(h\), while this lower bound stays positive. The profile is an
ordinary test for the fixed reference. It makes no claim about
maximality or about optimizing the comparison pose.

## Exact volume preservation and the central fit

Use the hypotheses of (DR1) in Gaussian noise coordinates except
take \(L\ge2400R\), so the same two repair collars work for each
replacement in \(B_s\), \(R\le s\le2R\). Write \(m_s=|D\cap B_s|\).
Let \(A_s\) be the displayed \(T\) in (DR1) with its \(4b\) term removed
and with \(s\) replacing \(R\) in the midpoint-density error.
One may use \(\eta=2\exp(-L^2/162)\) in \(A_s\) for all radii.
The changed-area bound (VN1), the exact expansion (AG1), and the
same two Gaussian-weighted repair tents yield
\[
       \mathcal J(U_s)\le 4I(s)+A_s m_s+Q_Lm_s^2 .
 \tag{AG5}
\]
All mass changes here are exact. The Euclidean-to-Gaussian
comparison uses (VN1) for the actual central change, before
the relative interaction is expanded. The repair costs compare
with the centrally replaced profile and use the same collar
assumptions as (DR1).

Set \(\kappa=(8\cdot10^6(2R)^3)^{-1}\).
Polynomial pinned coercivity gives
\(m_s\le\sqrt{\mathcal J(U_s)/\kappa}\).
Since \(Q_L\le\kappa/10\), let \(A=A_{2R}\) and solve the resulting
quadratic inequality. For the selected radius from (AG2), or
any radius with bound (AG4), writing \(\bar I\) for the respective
upper bound gives
\[
 \sqrt{\mathcal J(U_s)}\le
 \frac{A}{(9/5)\sqrt\kappa}
      +\sqrt{\frac{A^2}{((9/5)^2)\kappa}+\frac{40}{9}\bar I}
 \ \le\ \frac{10A}{9\sqrt\kappa}+\sqrt{\frac{40}{9}\bar I}.
 \tag{AG6}
\]
For \(1\le M_0\le R\) the local pose theorem multiplies this last
quantity by \(1460 M_0^2\) to bound the mismatch in \(B_{M_0}\)
from some translated tripod of the chosen orientation.
In the contribution from \(\bar I\) there is no further radius
penalty. The changed-area linear error retains its
\(\kappa^{-1/2}\) factor. A slab defect can also be handled by
(AG3) without assuming an absolute pointwise strip width.

For example, at \(x_0=0\) take \(R=25,\ M_0=5,\ L=60000\) and
\(e\le10^{-10}\). Assume \(h\le 2\cdot10^{-9}\) on the comparison
annulus and repair graph bounds \(H\le10^{-9},\,\Lambda\le10^{-12}\)
on its two separate collars. Equations (AG4)–(AG6) give central
mismatch less than \(0.00034\). If the three phases each occupy
more than \(1/2000\) of area in \(B_{\sqrt3/2}\), the fitted apex
has norm at most one. Under these hypotheses the existing
fitted-tripod test certifies one nearby nondegenerate triple tie.

[Exact repairs on two graphs](THREE_CELL_NEAR_ONE_DISTRIBUTED_REPAIR.md#comparison-with-prescribed-repair-patches)
[Changed-area flattening](THREE_CELL_NEAR_ONE_VOLUME_NEUTRAL_JUNCTION.md#the-changed-area-gaussian-error)
[Energy to pose fit](THREE_CELL_NEAR_ONE_POSE_RELATIVE_RIGIDITY.md#use-of-a-central-pose-fit)


## Score-level repairs on broad binary patches

There is a second way to make (AG5) exact in volume. It trades
the \(L^{-3}\) binary graph estimate for a cost proportional to
the noise length, and uses no fitted graph on the repair patches.
The central comparison keeps its own reference pose.

Assume that the physical center has \(|x_0|\le1/4\) and
the comparison radius \(s\) satisfies \((1+|x_0|)se\le1/100\) and
\(e\le1/128\). Use two distinct arms of the aligned coarse
Gaussian simplex. In physical tangent and normal coordinates
on each, take the rectangle \([2,3]\times[-1/8,1/8]\).
Assume just the two incident labels can win throughout their
rectangle and their signed adjusted score difference \(q\)
has opposite signs of magnitude at least \(1/4\) at the
two normal endpoints. These conditions involve the actual
winner scores, with centered score prices \(\beta\).

For every \(0<\zeta\le1/4\) and each fixed tangent coordinate,
the near-tie set \(0<q\le\zeta\) has length at least \(e\zeta\),
as does \(-\zeta\le q<0\). In fact
\(\left|\partial_tq\right|\le 1/e\), by differentiating the
conditional Gaussian kernel on an input bounded by one.
Starting at a zero before the first \(\zeta\)-crossing, take
the last such zero. The intervening interval has length at
least \(e\zeta\). Reversing the sign and direction gives the
other interval. Fubini gives each near-tie set Gaussian mass
at least \(\phi_1(4)e\zeta\), where \(\phi_1\) is the planar
density evaluated at distance four.

The central replacement on the physical disk of radius \(es\)
changes each leaf-label mass by at most
\(\phi_1(0)e^2m_s\), and the sum of absolute changes of all
labels is at most \(2\phi_1(0)e^2m_s\).
Use the same two independent label pairs as in the graph
repair. Choose \(\zeta=\exp(8)e m_s\), assuming it is at
most \(1/4\). The zero-mismatch case needs no repair. On each rectangle choose the transfer direction
that restores the corresponding leaf-label mass. The near-tie
set of the phase losing mass contains a measurable subset
of precisely the required mass. The two subsets are disjoint.
This constructs an ordinary competitor of exactly the
original Gaussian masses.

In normalized energy units, the price-adjusted linear cost
of the changes on both repair sets is at most
\(5\exp(8)e m_s^2\). Indeed the sum of their masses is at most
\(2\phi_1(0)e^2m_s\), and their adjusted regret is at most
\(\zeta\) on each changed point. The normalization ratio
\(\phi_1(0)/\phi_a(x_0)\) is at most \(1.05\).
The self term of the combined two repair changes is
nonnegative, by positivity of the Ornstein–Uhlenbeck
operator at \(\rho>0\). The price term contributed by the
repair is the opposite of the central price term, whose
magnitude in normalized units is at most
\(5\|\beta\|_\infty m_s\).

In the mixed term, the central change has physical area
\(e^2 m_s\), while the two repair sets have total physical
area at most \(2\exp(8)e^2m_s\).
They are separated by a physical distance of at least one.
The midpoint density divided by \(\phi_a(x_0)\)
is at most \(1.05\), so the mixed cost divided by
\(e^2\phi_a(x_0)\) is bounded by
\(4100\exp(-1/(2e^2))m_s^2\).
Combining this with maximality, (AG1), and (VN1), gives
\[
  \mathcal J(U_s)\le
     4I(s)+\bigl(8se|x_0|+14s^2e^2+5\|\beta\|_\infty\bigr)m_s
           +20000 e m_s^2 .
 \tag{AG7}
\]
Here \(5\exp(8)<15000\) and \(\exp(-1/(2e^2))\le e\)
in the stated range. If \(e\le(1.6\cdot10^{12}(2R)^3)^{-1}\),
the quadratic term is at most one tenth of the pinned coercivity.
Equation (AG6) then applies with \(A\) equal to the displayed
linear coefficient at \(s=2R\).

The broad-patch hypotheses follow from coarse localization
and the phase-density estimate (P6). For clarity, take its
constants \(c,r_0,R_0\) on the bounded physical region \(B_4\),
and fix \(r_*\le\min(r_0,1/32)\) with \(R_0e\le r_*\).
On the two rectangles the spectator has reference distance
greater than one. The balls \(B_{1/16}\) around their normal
endpoints are at reference distance at least \(1/16\) from
the other cells. A winner in either forbidden region would
by (P6) contribute at least \(\phi_1(4)c r_*^2\) in Gaussian
label mismatch to the aligned simplex. Thus coarse distance
less than this amount gives spectator exclusion and a pure
winner ball at each endpoint. The conditional Gaussian
leaves such a ball with probability at most
\(\exp(-1/(2048 e^2))\), since the mean drift is at most
\(1/32\) and the standard deviation is at most \(e\).
With \(\|\beta\|_\infty\le1/8\) this supplies the endpoint
margins. The phase-density and price estimates are the
existing ones. This argument reduces the repair-patch
requirement to coarse localization, leaving the useful
annular defect energy and the central phase occupancy
as separate fitting inputs.

[Phase density (P6)](THREE_CELL_NEAR_ONE.md#uniform-phase-density-and-two-label-blow-ups-on-open-rays)
[Effective prices (EL6) and (EL12)](THREE_CELL_NEAR_ONE_EFFECTIVE_LOCALIZATION.md#effective-score-bounds-and-the-remaining-noise-scale-condition)

At the centered comparison of the preceding example, the
score-level repair gives another sufficient budget. Keep
\(R=25,\ M_0=5,\ h\le2\cdot10^{-9}\), use the broad-patch
conditions above and take \(e\le10^{-18}\) and
\(\|\beta\|_\infty\le10^{-17}\).
Equations (AG4), (AG6) and (AG7) give central mismatch below
\(0.00032\). The apex and triple-tie conclusions require the
same central phase occupancy. These constants are checked
by directed scalar arithmetic.

[Scalar checks for the two central fit examples](check_three_cell_annular_gluing.py)


## A scale gain on a stationary binary graph

There is a scale-decay estimate once a genuine binary graph
is available. This gives a way to use the score equation beyond
the geometry of a hard annular cutoff. Let the Euclidean
halfplane graph have normal height \(f(t)\) on the entire
tangent line, with \(|f-c_0|\le H\le1\), and suppose its
unadjusted pair score at the graph has the bound
\[
 \left|\int \phi(s-t)\bigl(\Phi(f(s)-f(t))-1/2\bigr)\,dt\right|
   \le \epsilon,\qquad |s|\le2R .
 \tag{AG8}
\]
The left side is half the binary score difference. A bounded
graph extension from a collar can use (AG8) if the radius of
agreement, the price and the Gaussian-law error give the
required score residual in this interval.

Let \(w=f-c_0\), and use the symmetric kernel
\[
 k(s,t)=\phi(s-t)\int_0^1\phi(\lambda(f(s)-f(t)))\,d\lambda .
\]
The signed residual in (AG8) is
\(\int k(s,t)(w(s)-w(t))\,dt\).
Take the cutoff \(\chi=1\) in \([-R,R]\), vanishing outside
\([-2R,2R]\) and linear on the two connecting intervals.
Test with \(\chi^2 w\) and use
\[
 (w_s-w_t)(\chi_s^2w_s-\chi_t^2w_t)
   =(\chi_s w_s-\chi_t w_t)^2-w_sw_t(\chi_s-\chi_t)^2.
\]
The support length \(4R\), the bound \(k\le\phi(0)\phi(s-t)\),
and \(\int|\chi'|^2=2/R\) give
\[
 \iint_{[-R,R]^2}k(s,t)(f(s)-f(t))^2\,ds\,dt
                 \le 2\phi(0)H^2/R+8\epsilon HR .
 \tag{AG9}
\]
The cutoff term uses the Gaussian translation-difference
inequality with second moment one.

For \(M_0\ge1\) and \(R\ge M_0+1/4\), cover \([-M_0,M_0]\)
by \(N=\lceil8M_0\rceil\le9M_0\) intervals of length
\(\ell=1/4\) starting at \(-M_0\), and take \(c\) equal to
the mean on their union. The within-cell variance is
at most \(2\) times the sum of within-cell squared-difference
integrals. Between cells use the chain of neighboring means.
Cauchy–Schwarz bounds the sum of the squared differences
of the means by the chain-length factor \(N^2\).
More explicitly \(\ell\sum_j|m_j-c|^2
\le \ell N^2\sum_{j=2}^N|m_j-m_{j-1}|^2\), and each
difference squared is at most \(\ell^{-2}\) times its
adjacent-cell squared-difference integral.
All these pairs lie within \(|s-t|\le1/2\), where
\(k(s,t)\ge\phi(1/2)\phi(2H)\). Hence
\[
 \|f-c\|_{L^2([-M_0,M_0])}^2\le
 \frac{326M_0^2}{\phi(1/2)\phi(2H)}
             \left[2\phi(0)H^2/R+8\epsilon HR\right].
 \tag{AG10}
\]
In a fixed central observation interval the graph-height
variance modulo its constant pose therefore decays like
\(R^{-1}\) when the residual is negligible. The
corresponding binary area mismatch on bounded windows is
bounded by \(\sqrt{2M_0}\|f-c\|_2\).

For an actual Gaussian stationary pair, an explicit sufficient
value of \(\epsilon\) is available if the graph profile agrees
with the ordinary labels on a Euclidean \(d\)-neighborhood of
each evaluated graph point in noise coordinates. Write
\(|f|\le H\) after centering the normal coordinate. The normalized
conditional law has mean \(\rho(s,f(s))-e x_0/2\) and
standard deviation \(a=\sqrt{1-e^2/4}\).
For \(a\ge9/10\), the \(L^1\) difference from the unit kernel
centered at \((s,f(s))\) is at most the mean displacement plus
\(3(1-a)\). This follows by integrating the Gaussian mean
derivative in the displacement direction and the scale
derivative, whose \(L^1\) norms are bounded by one and three on
this interval of standard deviations. The input pair contrast
differs from that of the binary graph by at most two outside
the region of agreement. Since the graph is a score tie, this
gives (AG8) with
\[
  \epsilon=\|\beta\|_\infty+e|x_0|+e^2(2R+H+1)+\exp(-d^2/2).
\]
Here the price contribution uses half the price difference.
An intermediate choice of \(R\) balances the two quantities in
(AG9). If \(R=\sqrt{\phi(0)H/(4\epsilon)}\) is available, the
right side there is \(8\sqrt{\phi(0)\epsilon H^3}\).


The binary estimate requires a graph and bounded oscillation
on its longer comparison interval, and does not control
the junction or supply the absolute annular thickness
from relative mesoscopic proximity. The hard-cutoff example
in (AG4) quantifies the loss of such an implication for
general profiles. For actual maximizers, the remaining
decay step is to produce a small defect-column energy in
(AG3) at a usable annular scale, or a junction estimate
that propagates the fitted offsets of all three arms.


## Locating the fitted apex at an actual triple tie

When the comparison is centered at an already known triple
tie, the fitted apex is controlled by the three tie scores.
The Euclidean Gaussian scores of any oriented centered
regular tripod obey
\[
    \max_i(G*Y_i)(z)-\min_i(G*Y_i)(z)
                              \ge \tfrac15\min(|z|,1).
 \tag{AG11}
\]
To see this, choose the bisectors with largest and smallest
projection on \(z\). In the normal and tangential coordinates
\((t,s)\) of their common ray, \(t\ge\sqrt3|z|/2\) and
\(|s|\le t/\sqrt3\). The range of the three bisector projections
has this lower bound after dividing by \(\sqrt3\), because the
minimum width of the inscribed equilateral triangle is \(3/2\).
Reflection gives their score difference as
\[
 \int_0^\infty \Phi(s+v/\sqrt3)
                      [\phi(v-t)-\phi(v+t)]\,dv.
\]
Restrict to \(v\ge t\), where the cdf is at least \(1/2\).
The resulting lower bound is
\((\Phi(2t)-1/2)/2\).
Concavity for \(t\ge0\), the normal tail bound
\(\overline\Phi(2)\le\phi(2)/2\), and
\(t\ge\sqrt3|z|/2\) give (AG11).

Suppose the actual scores adjusted by \(\beta\) tie at
the physical center \(x_0\), take \(a\ge9/10\), and suppose its
noise-coordinate profile has mismatch \(m_0\) from \(Y_p\) in \(B_{M_0}\).
Comparing the model's Euclidean scores at zero to the actual
ones gives
\[
 \frac15\min(|p|,1)\le
   2\|\beta\|_\infty+m_0/\pi+2\exp(-M_0^2/2)
                    +e|x_0|/2+3e^2/4 .
 \tag{AG12}
\]
The two terms for profile error bound the pair contrast
difference using the maximum kernel density in the disk and
the planar Gaussian tail outside it. The last two terms
bound the \(L^1\) difference between the conditional Gaussian
at the center and the Euclidean unit kernel, as in the
binary score comparison above. Thus, for example, with
\(M_0=5\), \(m_0<1/2000\), \(\|\beta\|_\infty\le1/100\),
and \(e(1+|x_0|)\le10^{-6}\), the new fitted apex has
\(|p|<1\). This removes the separate occupancy test if an
actual tie is already known. Equations (AG6) and (AG12)
still require the small annular interaction estimate for
a prescribed comparison pose.


For the radius-eleven three-score jet tolerance in the fitted
chart, a sufficient annular budget from this comparison is
\(R=40\), \(h\le10^{-27}\), \(e\le10^{-37}\) and
\(\|\beta\|_\infty\le10^{-34}\) for \(|x_0|\le1/4\) and a known
tie at \(x_0\). Use (AG7) with its coarse patch conditions.
Then (AG6) gives \(m_0<10^{-21}\) on \(B_{11}\), and (AG12)
gives \(|p|<2\cdot10^{-21}\). This is a sufficient local
jet input for this window. It does not impose that accuracy
on other windows or prove a uniform R17 chart.
[The fitted chart tolerance](THREE_CELL_NEAR_ONE_WIDE_CHART.md)

## Central fitting using the uniform volume directions

The [uniform volume repair (UR1)](THREE_CELL_NEAR_ONE_UNIFORM_VOLUME_REPAIR.md#repair-after-a-compact-replacement)
yields a simpler quantitative comparison for a central window.
Its repair cost is linear in changed area. Polynomial pinned
coercivity absorbs that cost without any repair-patch geometry.

Let \(A\) be an actual balanced planar maximizer. In noise
coordinates at a physical center \(x_0\in B_M\) let \(u\) be its
profile, and let \(Y\) be a regular tripod with apex zero.
Suppose \(R\ge25\), \(2Re\le10^{-17}\), \(e(1+M)\le10^{-6}\),
and \(e\le10^{-8}\).
Define \(D,m_s,I(s),U_s\) as in (AG1).
For every \(s\in[R,2R]\),
\[
 \mathcal J(U_s)\le 4I(s)+e\left(2\cdot10^{19}
                          +32(M+1)(R+1)\right)m_s .
                                                         \tag{AG17}
\]
To prove this, take the ordinary competitor obtained by replacing
\(u\) by \(Y\) in \(B_s\) before restoring balance. By (UR1), its
Gaussian agreement gain is bounded by \(10^{19} e m_\gamma\),
where \(m_\gamma\) is the Gaussian area of the change in physical
coordinates. Put \(a^2=1-e^2/4\). On the changed ball
\[
 m_\gamma\le 2 e^2\phi_a^{(2)}(x_0)m_s.
\]
Indeed the marginal ratio
\(\phi_1^{(2)}(x_0+ex)/\phi_a^{(2)}(x_0)\) is at most 2 by
the size bounds above. The normalized weighted agreement
gain, after division by \(e^2\phi_a^{(2)}(x_0)\),
is therefore at most \(2\cdot10^{19} e m_s\).

For an endpoint \(x\) in the changed set, write
\(W(v)=\phi_a^{(2)}(x_0+ev)/\phi_a^{(2)}(x_0)\).
We have
\[
 |W(x)-1|\le2 e s(M+1),\qquad W(x)\le 2,\qquad
 W(x+z/2)=W(x)\exp(-P-Q)
\]
with \(|P|\le(2/3)e(M+1)|z|\) and \(0\le Q\le e^2|z|^2/6\).
As in (MF8), use
\(|\exp(-P-Q)-1|\le(|P|+Q)\exp(|P|)\) and the
bounds \(2,4\) on
\(\mathbb E[|Z|\exp(|Z|/10)]\) and
\(\mathbb E[|Z|^2\exp(|Z|/10)]\), respectively.
The absolute difference of weighted and unweighted normalized
agreement gains is at most
\[
  2m_s\sup_{x\in B_s}\mathbb E|W(x+Z/2)-1|
                     \le16 e(M+1)(s+1)m_s.
\]
Every pair with a changed agreement has an endpoint in the changed
set, which justifies the factor two. Now apply the exact expansion
(AG1) and use \(s+1\le 2(R+1)\). This proves (AG17).

Let \(h\le1\) be the strip half-width in (AG4) and write
\(B=2\cdot10^{19}+32(M+1)(R+1)\).
The polynomial pinned comparison has constant
\(\kappa=(8\cdot10^6(2R)^3)^{-1}\).
Solving \(J\le4I+eB\sqrt{J/\kappa}\) gives
\[
 \sqrt{\mathcal J(U_s)}
    \le 4h+8R\exp(-R^2/16)+8000 e B R^{3/2}.                 \tag{AG18}
\]
Here (AG4) and \(\tau_R\le4\pi R^2\exp(-R^2/8)\) bound the
first two terms. Let the observation disk \(B_b(p)\), \(b\ge1\),
lie inside \(B_R\) in these same noise coordinates. The
off-center [pose-relative comparison](THREE_CELL_NEAR_ONE_AFFINE_TORQUE.md#direct-local-force-and-torque-calibration-on-an-arc)
converts (AG18) into an area fit on \(B_b(p)\) to a tripod
of the same orientation as \(Y\), allowing a new translation.
The area mismatch is at most \(1460 b^2\) times the right side.

In particular, for a target area error \(0<m_*\le1\),
the following choices suffice:
\[
 \begin{split}
 R&\ge25,\qquad
 R^3\ge 10^9(1+b)^2/m_*,\qquad B_b(p)\subset B_R,\\
 h&\le m_*/[10^5(1+b)^2],\\
 e&\le m_*/[10^{30}(1+M)(1+R)^3(1+b)^2].
 \end{split}                                               \tag{AG19}
\]
For the middle term of (AG18) use
\(\exp(-R^2/16)\le512/R^4\).
The three terms after multiplying by \(1460 b^2\)
are bounded by \(0.0584m_*,0.006m_*,0.001m_*\), respectively,
under these choices. Hence the total is strictly below \(m_*\).
These conditions reduce the fine central fit to annular strip
control. They avoid the need to identify or estimate the prices on
two remote repair patches. An averaged interaction bound
from (AG2) or (AG3) can also be used in (AG18), replacing its
first two terms by twice the square root of that bound.
