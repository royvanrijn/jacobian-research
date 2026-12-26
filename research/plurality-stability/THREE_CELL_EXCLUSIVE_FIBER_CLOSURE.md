# One pair with exclusive fibers forces the regular tripod

Let \(A\) be an ordinary balanced Gaussian three-cell global maximizer,
\(0<r<1\). On its active plane, suppose there is a direction in which
almost every parallel line meets at most one of labels 1 and 2 in
positive one-dimensional measure. Then \(A\) is the centered regular
tripod up to symmetries and null sets. In particular it suffices that
the normals of a single pair interface be parallel, allowing either
sign, almost everywhere on that interface.

The projection sets of the two labels need not be intervals and we
do not assume a finite height function. The main step tests a
boundary of a limiting vertical slice twice. Its transverse derivative
must support the small change in the slice at large finite heights.
But a translated energy estimate puts every boundary so close to
the origin that even the largest possible derivative is too small.

Use [dimension reduction and full rank](THREE_CELL_GLOBAL_OBSTRUCTIONS.md)
and the [unrestricted comparison](THREE_CELL_REFINED_WIDTHS.md) through
.9335. In what follows \(.9335\le r<1\). Write
\[
 h=\sqrt{1-r^2},\quad k=(1-r)/h,\quad \lambda=h/r,\quad
 \alpha=\arccos r,
\]
and write \(\phi,\Phi,\bar\Phi\) for the standard normal density, CDF
and upper tail, \(p_h\) for the normal density of standard deviation
\(h\).

## EF1. Shorter confinement of scalar switches, including binary words

Consider an ordinary stationary scalar partition \(B\) for the centered
prices \(\beta\) of \(A\), allowing absent labels. Require the translated
floor
\[
 S_r(B(q+\cdot))-2\beta\cdot\int B(q+x)\,d\gamma_1(x)
       \ge S_r(T)\qquad(q\in\mathbb R),
\]
where \(T\) is the regular tripod and we use indicator vectors.
Every switch of \(B\) lies in \((-2.76,2.76)\).

Here are the hypotheses needed from the
[scalar exterior comparison](THREE_CELL_SCALAR_EXTERIOR_GAP.md).
A constant word has no switches. Otherwise among present labels no
adjusted contrast vanishes identically, by injectivity of Gaussian
convolution, so stationarity and analyticity give a locally finite
word of intervals. The price estimates (SX1) are unconditional
by [PE2](THREE_CELL_ORDINARY_OUTWARD_LIMIT.md#price-bounds-from-the-quota-endpoints)
and [PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md#the-allowed-target-region).
When \(h\le1/2500\) the proof of (SX7) through the switch-free
interval argument already gives \(|b|\le.84\) for every switch \(b\).
That portion uses only the price bounds, the unshifted floor, local
finiteness and two top winners at each switch. It does not use three
positive masses. We do not apply the subsequent full-label exclusion
to a binary word.

Suppose \(h>1/2500\), so \(.0002<k<.186\). Put \(N=1-S_r(T)\),
\[
 s=\tfrac32(N-\alpha e^{-.431^2/(1+r)}/\pi)-(1-r)/3,\qquad
 M=3N-2\alpha/\pi-(1-r)/3 .
\]
These bound the price span and \(N-2\min_i\beta_i\), respectively.
Let
\[
 D=\max_{v\in\{1.1k,5k\}}\{v+\Phi^{-1}(3/2+s/2-\Phi(v))\}.
\]
As in (SX11), if \(y\in[1.1,5]\) is a switch with preceding
switch \(x\), then
\[
 \Phi(ky)+\Phi((ry-x)/h)\le 3/2+s/2 .
\]
Indeed the interval \((x,y)\) contributes to the left label, whose
probability is at most \((1+s)/2\) by the tie. The same test with
\(x=-\infty\) excludes a missing predecessor. The sum
\(\Phi(v)+\Phi(D-v)\) is smallest at an endpoint of the indicated
\(v\)-interval, hence \(y-x\le hD<1\). For the first switch at or
beyond 5 the test still holds with \(y\) decreased to 5. Thus if
there is any switch at or beyond 2.76, there is one in \([2.76,5]\).
Follow its predecessors through the first one at or below 1.1.
This gives a chain of full gaps with half its total length
\(L\ge .83\).

For \(a=rD/2\), let \(c\) solve
\(\Phi(c-a)+\Phi(c+a)=3/2\) and set \(C=2\bar\Phi(c)\).
On the chain the [two-tie interpolation](THREE_CELL_SCALAR_EXTERIOR_GAP.md#sharp-interpolation-on-a-segment-between-ties)
gives cost at least \(C\). Explicitly the cost for label \(i\) at
\(t\) is \(1-(T_r B)_i(t)+2(\beta_i-\min_j\beta_j)\).
At distance \(u\) beyond either end, the single-tie estimate (SX10)
gives cost at least \(\bar\Phi(u/\lambda)\). These inequalities apply
to every label, including an absent one. Center \(t=b+X\) at the chain
midpoint \(b\) with \(X\) standard normal and charge the label
\(B(rb+X)\), so the floor at \(q=rb\) bounds the integrated cost by
\(M\). Consequently
\[
 C(2\Phi(L)-1)+2\lambda\int_0^\infty
        \bar\Phi(u)\phi(L+\lambda u)\,du\le M.                  \tag{1}
\]
Retaining both tails avoids losing the ends of the chain.

The [directed scalar check](check_three_cell_exclusive_fiber_closure.py)
contradicts (1). When the first term at .83 alone does not suffice,
it verifies that the first term at 1.35 exceeds \(M\), and
\[
 C>1.35\lambda\phi(0)+\lambda^2/4 .
\]
Thus on \([.83,1.35]\) the left side increases. Differentiate and
divide by \(2\phi(L)\), using \(\phi(L+\lambda u)\le\phi(L)\)
and the integrals of \(\bar\Phi(u)\) and \(u\bar\Phi(u)\) over the
positive ray, respectively \(\phi(0)\) and \(1/4\). It remains to
check (1) at .83. We lower bound the integral by right endpoint
sums on \([0,4]\) of mesh .01. Reflection excludes negative switches
of the same magnitude.

For reproducibility the checker uses 1,452 consecutive closed
\(k\)-intervals. As in (SX12) the upper span and cap use \(N\) and
the exponential at the lower rate, and the subtracted angle and
\(1-r\) at the upper rate. The \(v\)-interval is enlarged to cover
the slab, \(D\) is bounded above at its endpoints, and the upper
rate bounds \(rD/2\) from above. Bisection only supplies a candidate
upper \(c\), verified by substitution. The integral uses the lower
\(\lambda\) in front and the upper one inside the density. The
certified cost surplus exceeds .00035 throughout these slabs.

## EF2. The two vertical limits cannot lose a phase across a switch

Take the exclusive fibers vertical. Conditional on the horizontal
variables, sorting the third cell into upper half-lines preserves all
masses and weakly improves every pair of fibers by the two-set Gaussian
inequality. Equality forces a common orientation on the nontrivial
fibers. See [the sorting proof](THREE_CELL_FIBER_EXCLUSIVITY_RIGIDITY.md#sorting-fibers-and-identifying-their-base-labels)
and [Mossel–Neeman, Theorems 1.1 and 1.3](https://arxiv.org/pdf/1210.4126).
Full rank excludes a partition depending only on the horizontal
coordinate. Thus we can use the representation
\[
 A_3=\{(x,y):y>H(x)\},\qquad
 A_i=\{(x,y):y<H(x),\ \ell(x)=i\}\quad(i=1,2)
\]
up to null sets, with \(H\) allowed both infinite values.
Write \(V_i=T_r1_{A_i}-\beta_i\). Both \(V_3-V_i\) strictly increase
vertically, since the corresponding source contrasts are nondecreasing
and nonconstant on a positive measure of fibers.

Let \(B^\tau\), for \(\tau=\pm1\), denote the limiting horizontal word
at vertical infinity in direction \(\tau\). On finite-height fibers
it has label 3 for \(+\) and the base label for \(-\). On constant
fibers it has the unchanged label. Both limits are stationary at the
same prices. Indeed the assignments in vertically translated windows
converge almost everywhere and their scores converge by dominated
convergence in the source windows translated by \(r\) times the
vertical displacement. The winner rule passes to the limit.
For any fixed horizontal translation, the same convergence and
[the translated floor TD8](THREE_CELL_TRANSLATION_DEGREE_AND_UNBOUNDEDNESS.md#the-energy-floor-for-limiting-exterior-chains)
give the hypothesis of EF1. In particular both words have finitely
many switches.

Suppose a word \(B^\tau\) has a switch of the indicator of label 3.
Choose one of smallest absolute coordinate, at \(b\ge0\) after
reflection. We shall use the limiting score of a base label \(i\)
on the side where finite-height fibers can change the limiting word.

* At the lower limit take the non-3 side, with label \(i\).
  The limiting adjusted \(3/i\) contrast vanishes at \(b\).
* At the upper limit take the side labeled 3. At \(b\) some base label
  ties with 3 in the limit. At every finite height it strictly beats
  3 there by vertical monotonicity. Hence near \(b\) at that height
  some base label wins almost everywhere. On the chosen side the
  lower word has one constant base label \(i\) locally, by its finite
  switch count and the nesting of the base sets. This is the only
  possible base winner there. Thus \(V_i(b,y)\ge V_3(b,y)\) for
  every finite \(y\) by continuity, and they agree in the upper limit.
  This also handles a simultaneous change of base label.

On a sufficiently short interval \(I\) on the chosen side, the
limiting contrast \(F(x)=(T_r(B^\tau_3-B^\tau_i))(x)-\beta_3+\beta_i\)
has \(\tau F>0\) except possibly at \(b\). Indeed the sign is weak
by stationarity and its zeros are isolated by analyticity and
injectivity. The only possible change there at finite heights is
between \(i\) and 3. Put \(m(t)\) equal to the length in \(I\) where
the slice at \(\tau t\) differs from its limit. This decreases to
zero. It is positive for every finite \(t\) by the strict shift at
\(b\) and continuity. These slice assertions can be taken almost
everywhere in \(t\), using the monotone graph representative.

As in [the transient-width comparison ASR4](THREE_CELL_AFFINE_SEPARATION_RIGIDITY.md#limiting-vertical-profiles-and-transient-widths),
every fiber change contributes with the same sign to
\(\tau[F(x)-(V_3-V_i)(x,\tau t)]\). Changes in \(I\) have coefficient
two. Retaining them alone gives the lower bound
\[
 2\inf_{x,s\in I}p_h(s-rx)\,\mathbb E m(rt+hZ),
\]
where \(Z\) is standard normal. If \(|F'(b)|<2p_h((1-r)b)\),
shrink \(I\) so \(|F(x)|\le A|x-b|\) with
\(0<A<K=2\inf_{x,s\in I}p_h(s-rx)\). The initial subinterval
of length \(K\mathbb E m(rt+hZ)/A\) then changes label, up to null
sets, for almost every large \(t\). This length tends to zero and
is at least \(K\Phi(kt)m(t)/A>m(t)\), a contradiction. Therefore
\[
                h|F'(b)|\ge 2\phi(kb).                         \tag{2}
\]

On the other hand, the source indicator of 3 is constant on
\((-b,b)\) by the choice of switch. If that constant is zero, use
the indicator itself, and if it is one use the complement. In either
case the absolute first moment of the indicator against
\(Z\) in the source coordinate \(rb+hZ\) is at most \(\phi(kb)\).
Indeed its positive and negative contributions separately have
magnitudes at most \(\phi(kb)\) and \(\phi((1+r)b/h)\).
For \(b=0\) just use the unrestricted bound \(\phi(0)\).
The base indicator has absolute first moment at most \(\phi(0)\).
Differentiating the smoothing kernel gives
\[
                h|F'(b)|\le r[\phi(kb)+\phi(0)] .
\]
Together with (2) this requires
\[
 k^2 b^2/2\ \ge\ \log(2/r-1)
   =\log(1+3k^2)-\log(1-k^2)\ \ge\ 4k^2-4k^4 .
\]
The last step uses the quadratic lower bounds for the two logarithmic
terms. Since \(k<.186\), this contradicts \(|b|<2.76\) from EF1.

## EF3. From exclusive fibers to rigidity

The lower word contains both base labels by balance, so it has no
label 3. The upper word contains label 3, hence is identically 3.
Thus almost every height is finite. In fact there is a finite
continuous representative everywhere. The continuous function
\(V_3-\max(V_1,V_2)\) is strictly increasing vertically and has
strictly opposite limiting signs at every \(x\), since the lower
base probabilities sum to one, the upper probability of 3 is one
and the price span is below .14 by (SX1). Its unique root depends
continuously on \(x\) by bracketing.

The lower word now lists all base switches. It has finitely many
by EF1. [Finite-switch rigidity](THREE_CELL_PROPER_SWITCH_HEIGHT_RIGIDITY.md#critical-height-accumulation-excludes-multiple-finite-switches)
makes the switch unique. [Affine-pair rigidity CL3](THREE_CELL_SEPARATED_COMMON_LEVEL.md)
then gives the tripod. If the normals of one interface pair are
parallel up to sign, [the directional translation argument](THREE_CELL_DIRECTIONAL_INTERFACE_SIGNS.md#ordered-fibers-and-a-pair-with-parallel-normals)
gives exclusive fibers in the perpendicular direction, so the same
conclusion holds.

Consequently any nonsimplex maximizer must have **each pair of labels
sharing a positive measure of fibers in every direction of the active
plane**. On each pair interface its essential normals must span the
plane. Forcing a pair with exclusive fibers in an arbitrary maximizer
remains open.

## Replay

Run from the repository root with Python, python-flint and assertions.

    .venv/bin/python research/plurality-stability/check_three_cell_scalar_exterior_gap.py
    .venv/bin/python research/plurality-stability/check_three_cell_exclusive_fiber_closure.py

The first check includes the small-noise constants of SX7. The
second checks the scalar estimates of EF1 and the final constant in
EF2. The vertical comparison and the listed structural inputs are
analytic arguments.
