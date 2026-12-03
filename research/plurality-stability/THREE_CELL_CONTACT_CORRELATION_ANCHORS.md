# Correlation anchors for simplex contacts

At a hypothetical right contact, the certified lower interval gives
necessary comparisons between exact simplex score losses. The best
bounds from a slope budget, a fixed Hermite head and the exact
disagreement mass can be computed without estimating a tail.
Lower and upper certified anchors constrain the same scalar mean
degree from opposite sides. A directed reflected-swap example
shows that integer degrees give a strict geometric gain over
continuous Jensen. These tests leave the comparison on distant
actual maximizers open.

## Cuts from the certified interval

Let \(A\) be an ordinary balanced partition at a simplex tie at
\(0<r<1\). Fix the same oriented simplex \(T\) at all correlations.
Write \(e_i=1_{A_i}-1_{T_i}\), let \(W_m=W_m(e)\), and let
\(L_s\) denote the score regret at \(s\). The exact identities are
\[
  D_s=2L_s-Q_s,\qquad Q_s=\sum_{m\ge1}s^mW_m,\qquad
  \sum_{m\ge1}W_m=2\delta,\qquad
  \delta=\gamma\{A(X)\ne T(X)\}.
\]
The Parseval identity uses ordinary one-label membership and
balance. A right contact is a tie approached by simplex-optimal
correlations from above. Its fixed-shape slope obeys
\(D'_r\ge0\), so \(Q_r=2L_r\) and \(rQ'_r\le2rL'_r\).
If \(A\) is nonsimplex, then
\(Q_a<2L_a\) at every proven simplex-unique anchor \(a\).
A certified anchor with optimality alone gives \(\le\).
[Exact regret identity](POSITIVE_CORRELATION_CONTINUATION.md) ·
[One-sided contact slopes](GAUSSIAN_FIRST_CONTACT_SLOPE.md)

For \(0<a<r\), use \(t=a/r\) and
\(\pi_m=r^mW_m/(2L_r)\). Then
\(\sum_m\pi_m=1\) and \(\sum_m m\pi_m\le rL'_r/L_r\).
Jensen gives the continuous cut
\(L_a>L_r t^{rL'_r/L_r}\) at a unique anchor. The convex polygon
through \((m,t^m)\), \(m=1,2,\ldots\), is its sharp integer
replacement. Each chord between consecutive degrees extends to
a lower bound on all integer degrees. Its slope is negative, so
\[
 L_a>
 t^k L_r+(t^{k+1}-t^k)(rL'_r-kL_r),\qquad k\ge1 .             \tag{AC1}
\]
The maximum of the chord extensions is the polygon at the
mean cap. A distribution on the two adjacent degrees around
that cap attains the bound with only probability and mean data.
It attains all lower-anchor bounds at once.

## Retaining the head and exact disagreement mass

Keep \(W_1,\ldots,W_{p-1}\), with \(p=3\) for the degree-two
head. Subtract their contributions from each constraint:
\[
 \begin{split}
 P&=2\delta-\sum_{m<p}W_m,\qquad
 B=2L_r-\sum_{m<p}r^mW_m,\\
 C&=2rL'_r-\sum_{m<p}mr^mW_m,\qquad
 U_a=2L_a-\sum_{m<p}a^mW_m.
 \end{split}                                                     \tag{AC2}
\]
For \(P>0\), feasibility requires \(0<B\le r^pP\).
The remaining tilted law now has
\[
 \sum_{m\ge p}\pi_m=1,\quad
 \mathbb E_\pi m\le C/B,\quad
 \mathbb E_\pi r^{-m}=P/B ,
 \qquad \pi_m=r^mW_m/B.
\]
Let \(I_z(x)\) be the piecewise-linear interpolation of \(z^m\) at
integers \(m\ge p\). Since \(I_{1/r}\) is increasing and convex,
\[
        \mathbb E_\pi m\le
        u=\min\{C/B,\ I_{1/r}^{-1}(P/B)\}.                      \tag{AC3}
\]
Thus every lower anchor satisfies \(U_a>B I_{a/r}(u)\), with
\(\ge\) at a weak anchor. This adds a second family of *linear*
cuts alongside the tail version of (AC1):
\[
 U_a>a^k P+\frac{a^{k+1}-a^k}{r^{k+1}-r^k}\,(B-r^kP),
                                      \qquad k\ge p.            \tag{AC4}
\]
To see this directly, use the increasing convex function
\(x\mapsto x^{\log a/\log r}\) on \(x=r^m\). Its consecutive
chords are lower bounds on the discrete support. Averaging
with weights \(W_m/P\) gives (AC4). The envelope uses the
two adjacent degrees bracketing \(B/P\); after tilting, their
mean is exactly \(I_{1/r}^{-1}(P/B)\). Consequently the larger
of the slope and Parseval bounds equals \(B I_{a/r}(u)\)
at every lower anchor.

The lower bound is jointly sharp as an infimum for any finite
set of lower anchors. When the Parseval cap determines \(u\),
the two-point law at \(u\) realizes all the minima. When the
slope cap determines \(u\) with \(p<u<I_{1/r}^{-1}(P/B)\),
use a sequence of laws with tilted mean exactly \(u\).
Take the adjacent-degree law at a mean \(v\in[p,u]\) and
mix with degree \(N>u\), using weight
\(\varepsilon=(u-v)/(N-v)\) at \(N\).
As \(v\) varies from \(u\) to \(p\), the exponential moment
varies continuously from \(I_{1/r}(u)<P/B\) to a value
above \(P/B\) for sufficiently large \(N\). Choose \(v=v_N\)
at equality. Then \(\varepsilon\le (P/B)r^N\) and \(v_N\to u\).
The anchor cost of the new atom is at most \((P/B)a^N\)
at any \(a<1\). Therefore the same sequence attains the
infima in the limit. Weak budgets at exact equality can
require an attainment check.

If \(u<p\), the remaining data are infeasible. If \(u=p\),
the only possible tilted law is concentrated at \(p\),
which requires \(B=r^pP\). If \(P=0\), the tail energies
vanish and only the retained head is tested. For the actual
transfer of a nonsimplex ordinary partition, \(P=0\) would
make every bounded \(e_i\) a finite-degree polynomial.
Such a polynomial is constant, and balance would force it
to vanish.

## One mean for lower and upper anchors

Let \(H=\sum_{m\ge p}m r^m W_m\) be the *actual* tail slope
mass, so \(pB\le H\le C\). For any certified anchor \(a\ne r\),
below or above \(r\), the constraints on the same variable
\(H\) are
\[
 \begin{split}
 U_a &>
 t^k B+(t^{k+1}-t^k)(H-kB),\qquad t=a/r,\quad k\ge p,\\
 P &\ge
 r^{-k}B+(r^{-(k+1)}-r^{-k})(H-kB),\qquad k\ge p .
 \end{split}                                                     \tag{AC5}
\]
Again use a weak inequality in the first line at any weak
anchor. This is equivalent to using
\(U_a>B I_{a/r}(\mu)\) and \(P\ge B I_{1/r}(\mu)\)
at a common \(\mu=H/B\). Lower anchors give lower bounds
on \(\mu\), and upper anchors give upper bounds on \(\mu\).
An upper anchor exists in the exact high-correlation
simplex interval. A numerical application needs a certified
value of that anchor.
[Exact near-one optimum](THREE_CELL_NEAR_ONE_EXACT.md)

For finitely many strict anchor budgets, this one-variable
feasibility test is exact for the nonnegative modal relaxation.
Necessity follows from the integer convex envelopes. For
sufficiency use the adjacent law at any common \(\mu\) if
\(P/B=I_{1/r}(\mu)\). If \(P/B>I_{1/r}(\mu)\) then
\(\mu>p\) is necessary. Use the same sequence as in the
lower-anchor proof, now with mean exactly \(\mu\). The extra
atom tends to zero in every anchor cost since its contribution
is at most \((P/B)a^N\), including at the upper anchors
\(r<a<1\). All finite strict budgets hold for large \(N\).
This also works for a compact anchor set contained in \((0,1)\)
with a positive uniform margin. The case \(a=1\) uses the
exact mismatch \(P\); the vanishing-cost argument does not
apply to that endpoint.

The executable filter uses exact rational interpolation and
keeps open interval endpoints for strict comparisons. The
individual row generator also supplies the second line of
(AC5) by using \(a=1\) for its algebraic coefficients. The
verification includes a rational example at \(r=3/4\) where
the lower anchor forces \(\mu>4\) and an upper anchor forces
\(\mu<7/2\). Both anchor budgets allow spectra separately.
The upper value \(7/8\) in that example is a synthetic input,
independent of any global optimality assertion at \(7/8\).
[Anchor cuts](three_cell_contact_anchor_cuts.py)

## Strict gain on actual score geometry

Take \(r=3/4\), \(a=69/100\), and the reflected pair
coordinates of (CT2). In the \(r\)-scaled coordinates
\(A=u_r x_{\rm normal}\), \(B_{\rm tan}=u_r x_{\rm ray}\),
where \(u_r=r/\sqrt{1-r^2}\), use the rectangle of half-width
\(10^{-6}\) centered at \((32/25,1)\).
The modified assignment exchanges any positive-measure
subset of this rectangle with its reflection across the
pair line. It is an ordinary balanced partition.

Write \(G_s\) for the pair score gap at \(s\). For each point
let \(u=G_a/G_r\) and \(v=rG'_r/G_r\). The checker gives
uniform intervals on the rectangle satisfying
\[
 1<v<2,\qquad u-t^v>10^{-4},\qquad
 u-\big[t+(t^2-t)(v-1)\big]<-10^{-4},
 \qquad t=23/25.
\]
The last two bounds hold for the independent interval boxes
of \(u,v\). The integrated ratios \(L_a/L_r,rL'_r/L_r\)
are \(G_r\)-weighted averages, so the two signs persist for
the exchange. The geometry therefore passes the continuous
score-only Jensen cut and fails its first integer cut.
This is a witness about the necessary score comparison on
an actual transfer. Its other necessary contact constraints
may also fail.

A second rectangle with the same half-width, now centered
at \((48/25,-49/200)\), has elasticity in \((1,2)\).
The degree-one normalized gap for \(a=69/100\) is
greater than \(10^{-4}\), while the gap for \(a=2/5\)
is less than \(-10^{-4}\). All integer cuts from \(69/100\)
therefore pass on the corresponding reflected exchanges.
The normalized degree-one gap divided by \(a\) also has
a positive limit as \(a\downarrow0\). To check this limit,
use \(G'_0=3\phi(0)x_{\rm normal}/2\) from the
first Hermite term of (CT2), so the pointwise limit is
\(G'_0/G_r-(2-v)/r\). The interval proof gives a strict
positive lower bound after averaging. Thus an interior
anchor excludes geometry satisfying both endpoint score
tests of the certified lower interval.

For the replay, each sector score is a bivariate Gaussian
cdf at correlation \(1/2\) by using its two inward normals.
The cdf at thresholds \((x,y)\) equals
\(\Phi(x)\Phi(y)\) plus the integral of the bivariate
density at \((x,y)\) over the correlation from \(0\) to \(1/2\).
Differentiate the Gaussian density in correlation and in
its two inputs to obtain this identity by integration.
The checker encloses the finite integral by interval panels,
and differentiates in the two threshold variables by
one-dimensional conditioning. No Hermite tail is evaluated.
[Pair score coordinates, CT2](THREE_CELL_CORRELATION_CONTACT.md#pointwise-score-growth) ·
[Directed checker](check_three_cell_contact_anchor_cuts.py) ·
[Receipt](three_cell_contact_anchor_cuts_verification.json)

## Keeping the anchors in the spatial moment problem

Keep the exact score features \(L_a,L_r,L'_r\), mismatch
\(\delta\), and head Hermite coefficient vectors in the same
balanced assignment body. The costs and mismatch are linear
features of that assignment. The known Hermite weights are
squares of its head coordinates, so a box in those coordinates
can use interval enclosures or linear square bounds. For such
a box, apply the individual affine cuts in (AC1), (AC4), and
(AC5) in their directed directions. A common \(H\) couples the
upper and lower anchors. No ranking or uniqueness of the
actual partition follows from feasibility of a scalar box.
[Finite spatial moment body](THREE_CELL_HERMITE_SEPARATION.md#finite-upper-bounds-for-the-common-moment-body)

One can also couple the score costs directly to the simplex
overlap in the same tail. In the unweighted tail Hilbert space,
let \(v_s=(s^m\Pi_m1_T)_{m\ge p}\) and
\(v'_r=(mr^m\Pi_m1_T)_{m\ge p}\).
Use \(v_1\) for the mismatch. The scalar products of the
omitted transfer with these known vectors are
\(-L_s\), \(-rL'_r\), and \(-\delta\), respectively, after
subtracting the corresponding head scalar products.
Writing these residuals as \(z_j\), the necessary Gram
condition is
\[
 \begin{pmatrix}P&z^{\mathsf T}\\ z&G\end{pmatrix}\succeq 0,
 \qquad G_{jk}=\langle v_j,v_k\rangle .
\]
For the value vectors \(G_{st}\) is the simplex stability
at \(st\) minus its retained Hermite head (including the
constant). Differentiate in the appropriate factors for
the slope vectors. Thus this condition uses the same
assignment and amounts as the anchor cuts. The known
transport equations and maximizer perimeter tail bounds
provide further restrictions on the modal profiles when
escape to very high Hermite degrees is too permissive.
[Transport constraints](GAUSSIAN_MEASURE_PRESERVING_HERMITE_VARIATIONS.md) ·
[Uniform maximizer Hermite tails](FINITE_REFLECTION_TEST_FOR_MAXIMIZERS.md)

## A finite signed test for a left contact

A certified upper anchor \(b>r\) also gives an analogue of
the signed test from the opposite side. At a left contact,
\(D_r=0,\ D'_r\le0\), and \(D_b\ge0\). For \(\eta,\lambda>0\),
\[
  (1+\lambda)D_r+\eta rD'_r-\lambda D_b\le0 .
\]
The transfer multipliers on this functional are
\(w_m=(1+\lambda+\eta m)r^m-\lambda b^m\).
They are negative for all sufficiently large \(m\).
Keep the positive terms and discard the positive deficit
contribution of the negative terms. As in the signed
right-contact test, a nonnegative finite lower certificate
suffices to exclude a nonsimplex left contact. Otherwise
equality of the discarded tail would again force the
transfer to be a bounded polynomial of mean zero.

The modified regret is
\((1+\lambda)L_r+\eta rL'_r-\lambda L_b\). For three cells
\(L'_r\ge0\) by (CT3). Over any fixed positive compact band
below \(b\), (CT3) bounds \(L_b/L_r\) by
\((u_b/u_r)^{5/4}\). Thus small \(\lambda>0\) keeps the
modified score positive relative to \(L_r\), even near a
simplex. The endpoint \(b=1\) is also possible with exact
Parseval, since \(D_1=0\) and \(L_1=\delta\). For this
endpoint a lower bound on the ordinary disagreement suffices
for a positive regret margin, as follows.

In (CT2), restricting to the integration range \(v\ge u_r a\)
gives the pair score lower bound
\((\Phi(2u_r a)-1/2)/2\), where \(a\) is the distance to
the pair line. At each point of a simplex sector the less
costly of the two pair distances is the distance to its
nearer ray. The \(\gamma_2\)-mass with this distance at most
\(h\) is at most \(3\phi(0)h\) by covering with three
half-strips, one along each ray. Filling the lowest distance
quantiles for a transfer of mass \(\delta\) therefore gives
\[
 L_r\ \ge\ J_r(\delta)=
 \tfrac12\int_0^\delta[\Phi(c z)-1/2]\,dz,\qquad
 c=2u_r/(3\phi(0)).
\]
The ratio \(J_r(\delta)/\delta\) increases. For
\(\delta\ge\delta_0\) it follows that
\(\lambda\delta\le L_r/2\) whenever
\(\lambda\le c\phi(c\delta_0)\delta_0/8\), by bounding
\(\Phi(c z)-1/2\) below by \(c z\,\phi(c\delta_0)\) up to
\(\delta_0\). At \(r=3/4\) and \(\delta_0=1/20\)
the directed checker verifies this bound for
\(\lambda=9/2000\). With \(\eta=1/3\), the last
positive multiplier is then degree \(26\). A strict
comparison on this stratum is still required.
[Signed contact test](THREE_CELL_SIGNED_CONTACT_TEST.md)

## The rightmost boundary includes equality failures

Let \(V(s)=\max_A S_s(A)\) over ordinary balanced planar
three-cell partitions. By dimension reduction it suffices to
study this value and its maximizers in the plane. Suppose there
is a correlation with a nonsimplex maximizer, including a tie
at which \(V(s)=S_s(T)\). The set \(\mathcal E\) of all such
correlations is confined to a compact interior band by the
certified initial interval and the exact near-one theorem.
It is closed there. Indeed, maximizing compactness gives a
strongly convergent subsequence of nonsimplex maximizers along
any convergent sequence \(s_n\in\mathcal E\). The limit also
maximizes at the limiting correlation. If it were a simplex,
uniform local strict comparison on the band would exclude the
nearby nonsimplex maximizers.

Consequently \(r_*=\max\mathcal E\) exists. For every \(s>r_*\)
the simplex is uniquely optimal. Continuity of \(V-S_s(T)\)
therefore gives \(V(r_*)=S_{r_*}(T)\). This continuity follows
from the uniform operator-norm continuity of \(T_s\) on
compact interior bands and the fixed indicator norm. Every
nonsimplex maximizer \(A\) at \(r_*\) obeys
\[
             D_{r_*}(A)=0,\qquad D'_{r_*}(A)\ge0.               \tag{AC6}
\]
If one such derivative is strictly positive, the same fixed
partition beats the simplex at every sufficiently close
correlation below \(r_*\). If strict failures do not accumulate
from below, every tied derivative is zero. Using only the set
of strict value failures can therefore miss the equality
endpoint required for uniqueness.
In particular every \(s>r_*\) is a strict upper anchor for
each fixed nonsimplex maximizer at \(r_*\). A proposed
correlation band \([l,u]\) can use any fixed \(s\in(u,1)\)
as an upper anchor in a certificate about this rightmost
contact. The comparison at \(s\) follows conditionally from
the definition of \(r_*\).

The same argument works on a compact interval \([a,b]\)
when the simplex is independently known to be uniquely
optimal at both \(a\) and \(b\). Restrict the failure set
\(\mathcal E\) to \([a,b]\). It is compact by the same uniform
local comparison and maximizing compactness, and any rightmost
failure is in \((a,b)\). It satisfies (AC6), with strict
upper anchors in \((r_*,b]\). Excluding all such contacts in
\((a,b)\) then proves optimality and uniqueness throughout
\([a,b]\). A certificate for this restricted failure set may
use the slope inequality in (AC6) and upper anchors up to \(b\).
A certificate without an independently established upper
endpoint can still exclude contacts in its band, while a
failure interval that continues beyond the band remains possible.

[Maximizer compactness and contact slopes](GAUSSIAN_FIRST_CONTACT_SLOPE.md#the-first-appearance-of-a-nonsimplex-maximizer) ·
[Uniform measurable local comparison](GAUSSIAN_SIMPLEX_DIMENSION_FREE_LOCAL_GROWTH.md) ·
[Exact near-one optimality](THREE_CELL_NEAR_ONE_EXACT.md)

## Simultaneous rotation and reflection cuts

Let \(a<r\) be a simplex-unique anchor and \(A\) a nonsimplex
right-contact maximizer. Fix \(k\ge1\), put \(t=a/r\) and
\(\xi=t^{k+1}-t^k<0\), and define the operator
\[
       K=T_a-(t^k-k\xi)T_r-\xi r\partial_rT_r.
\]
Let \(T^\epsilon\) be a reference simplex with chirality
\(\epsilon\in\{+,-\}\), where the negative reference reverses
the cyclic order of the labels. Write \(T^\epsilon_\theta\)
for its common rotation through \(\theta\), identifying
partitions with their label indicators. The slack in (AC1) is
\[
 H^\epsilon(\theta)=c-\langle 1_A-v,K(1_{T^\epsilon_\theta}-v)\rangle,
 \qquad
 c=S_a(T)-\tfrac13-(t^k-k\xi)(S_r(T)-\tfrac13)-\xi rS'_r(T),
 \qquad v=(1/3,1/3,1/3).
\]
At every angle \(H^\epsilon(\theta)>0\). Its mean is \(c\):
the average of the rotated reference is \(v\) at every
positive radius. More precisely, the three rotations through
successive multiples of \(2\pi/3\) sum pointwise to the
all-ones label vector. Hence
\[
     \sum_{j=0}^2 H^\epsilon(\theta+2\pi j/3)=3c.                \tag{AC7}
\]
For every real trigonometric test \(G\), averaging the product
and its three rotated copies shows that
\[
 \int H^\epsilon G\,\frac{d\theta}{2\pi}
 \le c\int\max_{j=0,1,2}G(\theta+2\pi j/3)\,\frac{d\theta}{2\pi}.
                                                               \tag{AC8}
\]
The lower bound uses the minimum. The proof weights the
three values of \(G\) by nonnegative numbers of sum \(3c\)
at each angle. In particular \(\widehat H^\epsilon_m=0\) for
nonzero multiples of three. For every other nonzero integer
\(m\), take a cosine of frequency \(|m|\) with the phase that
extracts \(|\widehat H^\epsilon_m|\). The three cosines occur
at phases separated by \(2\pi/3\); their maximum has average
\[
                   \frac3{2\pi}\int_{-\pi/3}^{\pi/3}\cos u\,du
                          =\frac{3\sqrt3}{2\pi}.
\]
Thus \(|\widehat H^\epsilon_m|<(3\sqrt3/(2\pi))c\). The strict
sign uses \(H^\epsilon>0\) and the cosine values being unequal
outside a null set. The constant is sharp under nonnegativity
and (AC7) alone, by assigning the full weight in each
three-angle orbit to the maximizing cosine.

The actual anchor operator gives a stronger bound coupling
both chiralities. Its Hermite multiplier in degree \(n\) is
\[
        r^n\big[t^n-t^k-\xi(n-k)\big]\ge0.
\]
The inequality follows from the integer convex chord, with
zeros exactly in degrees \(k,k+1\). Hence \(K\) is positive
semidefinite, bounded, and commutes with rotations. Write
\(\Pi_m^{\rm ang}=(2\pi)^{-1}\int e^{-im\theta}\mathcal R_\theta
\,d\theta\) for the rotation Fourier projection, where
\((\mathcal R_\theta f)(x)=f(R_{-\theta}x)\). Set
\[
      \tau_m=\|K^{1/2}\Pi_m^{\rm ang}(1_{T^+}-v)\|_2^2 .
\]
This is the same for either chirality, by the explicit
phases below. The centered value of \(K\) on the simplex
is \(c=\sum_{m\ne0}\tau_m\). At the right contact the
difference between that value and the centered value on
\(A\) is \(D_a(A)-\xi rD'_r(A)>0\), using (AC6) for the
rightmost boundary or the same slope inequality at any
right contact.

At a fixed \(m\) with \(\tau_m>0\), the two chiral
reference projections after \(K^{1/2}\) are orthogonal
in the complex Gaussian Hilbert space. Their label vectors
are proportional to \((e^{im\phi_j})_j\) and
\((e^{-im\phi_j})_j\) for \(\phi_j=2\pi j/3\), and
\(\sum_j e^{2im\phi_j}=0\) since \(3\nmid m\). Projections
with distinct \(m\) are also orthogonal. Bessel's
inequality with normalized reference projections gives
\[
 \sum_{\epsilon\in\{+,-\}}\ \sum_{\substack{m\ne0\\\tau_m>0}}
          \frac{|\widehat H^\epsilon_m|^2}{\tau_m}
       \ \le\ \langle 1_A-v,K(1_A-v)\rangle
       \ =\ c-D_a(A)+\xi rD'_r(A)
       \ <\ c .                                                \tag{AC9}
\]
The Fourier coefficient equals the negative Gaussian
bilinear pairing of \(1_A-v\) with
\(K\Pi_m^{\rm ang}(1_{T^\epsilon}-v)\). Its modulus is the
modulus of the Hilbert space pairing with the complex
conjugate of that vector. Conjugation permutes the
orthogonal family and does not change the estimate.
Terms with \(\tau_m=0\) give zero coefficients. Since
\(\tau_{-m}=\tau_m\) and \(H^\epsilon\) is real, (AC9)
implies \(|\widehat H^\epsilon_m|<\sqrt{c\tau_m/2}\le c/2\).
Every finite partial sum in (AC9) supplies a necessary
constraint. This bound uses the actual Gaussian
anchor energies beyond the three-angle identity.

The moments are linear in the same assignment used by
the spatial feasibility problem. In polar coordinates
\(x=(R,\alpha)\) with \(R>0\), define
\(b_m=\sin(\pi m/3)/(\pi m)\) for \(m\ne0\). The reference
projection is \(b_m e^{im(\epsilon\phi_j-\alpha)}\) in
label \(j\), by integrating the indicator of an interval
of length \(2\pi/3\). For \(0<s<1\) its image under
\(T_s\) is that expression multiplied by
\[
 B_m(s;R)=\frac{1}{1-s^2}\int_0^\infty
 e^{-s^2(R^2+u^2)/(2(1-s^2))}
 I_{|m|}\!\left(\frac{sRu}{1-s^2}\right)u e^{-u^2/2}\,du,
\]
where \(I_j\) is the modified Bessel function given by the
\(j\)-th Fourier coefficient of \(e^{z\cos\alpha}\).
Thus the coefficients in (AC9) use the explicit radial
factor
\(B_m(a;R)-(t^k-k\xi)B_m(r;R)-\xi r\partial_rB_m(r;R)\).
Differentiation is valid by Gaussian decay on each compact
interior correlation band. For instance at
\(r=3/4,\ a=69/100,\ k=1\), the exact operator is
\[
       K=T_{69/100}-\frac{621}{625}T_{3/4}
                       +\frac{69}{1250}\partial_rT_{3/4}.
\]
It annihilates degrees one and two. This particular cut
therefore requires additional angular moments of the
profile and cannot be evaluated from the centroid and
quadratic coordinates alone. The simultaneous rotation
constraints do not yet exclude a distant feasible
maximizer.
[Unique anchor through \(69/100\)](THREE_CELL_CONDITIONAL_CENTRAL_SHIFT_BOOTSTRAP.md) ·
[Spatial assignment coordinates](THREE_CELL_SIGNED_CONTACT_GEOMETRIC_FRONTIER.md)

## Discrete consequence of excluding rightmost contacts

Suppose no contact from (AC6) can occur. Then at each fixed
\(0<r<1\) the simplex is the unique balanced Gaussian
maximizer in every \(d\ge2\), by existence and dimension
reduction. Given \(\varepsilon>0\), Isaksson--Mossel,
Theorem 7.1, supplies \(D\) and \(\tau>0\) such that any
balanced rule \(f:[3]^n\to\Delta_3\) with all coordinate
degree-\(D\) influences at most \(\tau\) has an ordinary
Gaussian realization in dimension \(2n\) with the same
masses and stability at least \(S_r(f)-\varepsilon\).
Consequently
\[
 S_r(f)\le S_r(T)+\varepsilon
    =\lim_{m\to\infty}S_r(\operatorname{Plur}_{3,m})+\varepsilon .
\]
The two inputs are Theorem 7.1 and Lemma 7.3 of the same
paper. A bound on the ordinary influences implies the
degree-\(D\) bound. Plurality with uniform tie breaking is
balanced by label symmetry. Its influences tend to zero
because a ballot can change its outcome only when two
counts of the other voters are within a fixed integer
distance. That event tends to zero by the Gaussian limit
of every pair count difference. Tie breaking has no effect
on the limiting stability for the same reason. The discrete
claim concerns agreement after each vote is independently
retained with probability \(r\) and otherwise independently
resampled uniformly.
[Isaksson--Mossel, Theorem 7.1 and Lemma 7.3](https://arxiv.org/pdf/0903.3362)
