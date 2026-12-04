# Widening the polar comparison basin to \(4\cdot10^{-4}\)

For \(r\in[.90,.91]\), an actual balanced planar Gaussian
noise-stability maximizer within \(4\cdot10^{-4}\) Gaussian label
distance of any centered regular simplex is that simplex
up to rotation, relabelling and null sets. In particular any
nonsimplex candidate in the weighted \(B_{12}\) comparison
has core mismatch strictly greater than
\(4\cdot10^{-4}-e^{-72}\) against its centroid-aligned simplex.

The wide polar comparison applies with joining radius
\(\sqrt{1-r^2}/20\) and angle-difference cap \(13/20\).
The four pure cones below and the subsequent binary
polarization establish its hypotheses.
[Directed angular comparison](THREE_CELL_WIDE_POLAR_COMPARISON.md)

## A sharper compact source mask

Write \(D_0=4\cdot10^{-4}\) and \(a=.90\).
For a balanced winner with mismatch \(D\le D_0\), incoming
masses are at most \(D/2\) by ordinary balance. The sharp
absolute posterior envelope \(\eta(R)\) at rate \(.91\)
and size \(D_0/2\) bounds the positive raw error of each
label throughout the band. It is increasing in \(R\).
The posterior calculation below proves both assertions via
the exact same-variance translated-disc boundary calculation
and Ornstein–Uhlenbeck post-processing of the likelihood
ratio. A signed pair score error is at most \(2\eta(R)\).
The centered winner price tolerance is at most \(16D_0\).

For each radius \(R\le17/5\) the checker bounds \(\eta(R)\)
by directed inversion of the null mass of the likelihood
disc. The null disc is centered at \(R/.91\) in unit
Gaussian units. If its radius is \(u\), the corresponding
alternative disc has standardized radius \(u/\sqrt{1-.91^2}\)
and center distance \(R\sqrt{1-.91^2}/.91\).
The planar disc probability is the positive Poisson mixture
\[
  \sum_{j\ge0}e^{-m}\frac{m^j}{j!} P(j+1,L),
   \qquad m=\tfrac12(\text{center distance})^2,\quad
          L=\tfrac12(\text{radius})^2
\]
with \(P\) the regularized lower incomplete gamma function.
Expanding the angular Gaussian exponential into even powers
and integrating the squared radius proves this formula.
The replay keeps terms \(j<60\) and bounds the rest by
the geometric majorant of the Poisson tail. A radius whose
lower null bound exceeds \(D_0/2\) is a valid upper radius in
the alternative. The code only accepts such upper radii
while bisecting. For example, the posterior at \(R=17/5\)
is bounded above by \(.260187430\).

For a reference phase with inward depths \(d_{\min}\le d_{\max}\),
its raw lead over either competitor is at least
\[
  2\Phi(a\,d_{\min}/\sqrt{1-a^2})-1-
       \overline\Phi(a\sqrt3\,R/(2\sqrt{1-a^2})).
\]
Indeed the phase is the intersection of its two supporting
halfplanes, each competing reference phase lies behind the
corresponding separating line, and \(d_{\max}\ge\sqrt3 R/2\).
A point is therefore strictly pure if the displayed bound is
larger than \(2\eta(R)+16D_0\). Use this on radial bins
of width \(1/40\) from \(R=1\) to \(R=17/5\).
Take the right endpoint for the posterior and the left
endpoint in the favorable far-side Gaussian tail. Over each
bin, bisection gives a sufficient inward depth at resolution
\(10^{-6}\). Replace the resulting thresholds by their running
maxima. Let \(H\) be the compact set of reference phase points
that pass these sufficient depth thresholds. Its intersection
with each circle is a centered interval of angles.

## Four propagated pure cones

In coordinates \((s,t)\) about a reference phase bisector let
\[
        K(a,c,b)=\{a s-c|t|\ge-b\}.
\]
In this definition \(a,c\) are the normal components of the
cone, distinct from the rate endpoints. Prove strict purity
on \(K\) outside radius \(17/5\) for each of the following cones,
in the indicated order:
\[
 (a,c,b)=
   (28/53,45/53,23/20),\quad
   (1040/1769,1431/1769,1),\quad
   (88/137,105/137,9/10),\quad
   (4060/5741,4059/5741,3/5).
\]
At a proposed first failure radius \(R\) of the current
cone \(K\), the known source set consists of \(H\), the
preceding cones at radii at least \(17/5\), and
\(K\cap\{17/5<|y|<R\}\). Including the old cones beyond \(R\)
uses their already established global purity. Circles meet
each of these source sets in centered angular intervals.
Thus the worst observation may be taken on the current angular
boundary at
\[
       x_R=(c\sqrt{R^2-b^2}-ab,\ a\sqrt{R^2-b^2}+cb).
\]
This follows from the translated Gaussian angular factor
\(e^{q\cos(\theta-\alpha)}\). Its integral on a centered interval
of angles decreases with the nonnegative observation angle
\(\alpha\le\pi\), by differentiating the endpoints.
The guards \((17/5)\min(a,c)>b\) ensure that each comparison
cone at radius at least \(17/5\) lies in the forward half-plane,
with no opposite angular interval.

The verifier gives conditional mass greater than \(.504\)
for each of the four known source sets, uniformly over all
\(R\ge17/5\) and all actual correlations in the band.
Thus the raw lead exceeds \(2(.504)-1=.008>16D_0\).
A first failure would still have the phase as strict
adjusted-score winner, a contradiction. The same proof covers
\(R=17/5\), where the newly propagated part of the source set
is empty. By continuity a failure has a smallest radius if
it exists. The last cone has asymptotic half-angle greater
than \(45^\circ\), because \(4060>4059>0\). It supplies the
strict phase purity needed in the larger winner geometry.

### Directed source integration

For \(R\in[17/5,12]\) the initial mesh has width \(1/125\)
in \(R\) and \(1/5000\) in the rate. Each failing rectangle
is bisected in \(R\) and both children retained.
The fixed mesh suffices for all four cones. The smallest directed mass numerators over \(10^{16}\) are
\[
  5129220769780989,\qquad
  5520194797018588,\qquad
  5177457323948678,\qquad
  5240651770595215 .
\]

The source abscissa is enclosed over each standardized
Gaussian panel of width \(1/192\) in \([-4,4]\); the omitted
Gaussian panels are discarded. At fixed source abscissa
bounds \([s_-,s_+]\), the compact mask gives admissible normal
intervals
\[
            |t|\le \min\bigl\{\sqrt{U_j^2-s_+^2},
                              2(.866025\,s_- -h_j)\bigr\},
\]
using radial right endpoint \(U_j\) and its monotone depth cap
\(h_j\). Require \(s_-\ge1\) and \(s_+\le U_j\).
This permits every smaller radial bin because the depth caps
are nondecreasing. Maximize over \(j\) by testing the two
indices at the crossing of the increasing radius constraint and
the decreasing depth constraint. The integer search uses
the squared radius constraint when the depth bound is positive.
All square-root endpoints are verified by integer squares.

For the previously known exterior cones, the normal interval
has shared lower cutoff \(\sqrt{((17/5)^2-s_-^2)_+}\) and upper
cutoffs \((a s_-+b)/c\). For the new cone use this same
lower cutoff and restrict its upper cutoff further by
\(\sqrt{R_{\min}^2-s_+^2}\). The exterior union uses the
largest of these upper cutoffs. The compact and exterior
intervals have disjoint interiors. At fixed abscissa bounds
the code converts each retained normal interval to independent
standardized Gaussian panels present for the whole input box.
One-dimensional panel probabilities are rounded down by Arb
to multiples of \(10^{-8}\), and products and sums are exact
integer numerators.

For \(R\ge12\) retain only the current cone in the exterior
of radius \(17/5\) below \(R\). Its nearest normal constraint has
mean margin at least \((1-r)b\), and its other constraint
has mean margin at least \(rR\min(a,c)\). The normal and
Rayleigh tails give probability at least
\[
 \Phi(.217b)-\overline\Phi(.90\min(a,c)\,12/.436)
             -e^{-(.217\,12)^2/2}
             -e^{-(.90\,12-17/5)^2/(2\cdot .436^2)}.
\]
The four bounds exceed \(.56483\), \(.55220\), \(.54372\) and \(.51810\), respectively. This verifies the comparison at arbitrary radius.

## Consequences of the pure phases

The fourth cone supplies the geometric input. Each label is
the strict winner at radius at least \(17/5\) whenever the angle
from its own reference bisector is at most \(\pi/4\).

Write \(a=.90\), \(b=.91\), and \(\sigma_u=\sqrt{1-u^2}\).
For price bounds use the forward strips from (BW1)–(BW2) with
tangential extent \(Z_0=.84\) and normal depth \(hD\),
where \(h=4.185\). Each strip has Gaussian mass at least
\(hD[\Phi(Z_0)-1/2]\phi(hD_0)>D/2\). Exact balance bounds
both incoming and outgoing mass for each label by \(D/2\),
so each incident reference label persists in its strip. Test
the two actual winner inequalities there, using the reference
pair's upper normal Lipschitz bound and its zero score gap on
the reference ray. This gives
\[
 \lvert\beta_i-\beta_j\rvert\le p(r)D,\qquad
 p(r)=h\sqrt{2/\pi}\frac r{\sigma_r}
     +\frac{\exp[(Z_0^2+(hD_0)^2)/2]}{\sigma_r^2}
     < P=15.61 .
\]
The final inequality holds at \(r=b\) and hence on the band.
Since the prices are centered, a winning label has raw score
at least \(1/3-2PD/3\).
Exact balance bounds the Gaussian measure of the incoming and
outgoing transfer sets of each label by \(D/2\).
Consequently its raw score error at radius \(R\) is bounded
in either sign by the posterior envelope
\[
 E(R,r;m)=\sup_{\gamma_2(E)\le m}
              \Pr[N(rx,\sigma_r^2 I_2)\in E],\quad
                 |x|=R,\qquad m=D/2.
\]
A pair score error is at most twice this quantity.
The elementary bound is
\(E(R,r;D/2)\le D e^{R^2/2}/(2\sigma_r^2)\), also bounded
above by the expression with \(\sigma_b\) in its denominator.
The sharper comparison needed below is
\[
 E(R,r;D/2)<.261 \qquad (R\le3.4).
 \tag{WG1}
\]

## One sharp posterior anchor

The posterior envelope is increasing in \(r\) at fixed \(R\).
An independent Ornstein–Uhlenbeck step on the source maps the
null standard Gaussian to itself and maps the alternative at a
larger rate to the alternative at the smaller rate, with the
observation \(x\) fixed. A randomized acceptance function with
null expectation at most \(m\) has no larger alternative
expectation than the top \(m\) likelihood region. This follows
by integrating its difference from the indicator of that region
against the likelihood ratio minus the boundary threshold.

At fixed \(r\), the likelihood ratio is decreasing in distance
from \(x/r\), so the optimal region is a disc with that center.
Let \(s=R/r\) and let \(u(s)\) be its unique radius giving
null mass \(m\). If \(F_\sigma(u,t)\) denotes the mass of a
radius-\(u\) disc at center distance \(t\) under a planar
\(N(0,\sigma^2 I_2)\) law, differentiating its boundary integrals
gives
\[
 -\frac{\partial_t F_\sigma(u,t)}{\partial_u F_\sigma(u,t)}
   = C(ut/\sigma^2),\qquad
 C(y)=-\frac{\int_0^{2\pi}\cos\theta\,e^{-y\cos\theta}\,d\theta}
               {\int_0^{2\pi}e^{-y\cos\theta}\,d\theta}\ge0 .
\]
The nonnegativity follows by pairing opposite angles.
The null mass condition gives \(u'(s)=C(us)\).
The source alternative sees center distance
\(\sigma_r^2 s\), so differentiation along the same radii gives
\[
 \frac{d}{ds}F_{\sigma_r}(u(s),\sigma_r^2 s)
  = \partial_u F_{\sigma_r}(u(s),\sigma_r^2 s)
               (1-\sigma_r^2)C(us)\ge0 .
\]
This proves monotonicity in \(R\); continuity covers \(R=0\).

It suffices for (WG1) to use the disc of radius \(27/50\)
at center distance \(3.4/.91\) under the null. The scalar replay
gives its null mass greater than \(0.00020033597>D_0/2\)
and its alternative mass less than \(0.260501\). The likelihood
ordering then bounds the optimal disc of size \(D_0/2\) by this
larger disc. Each disc probability is evaluated by expanding
the angular exponential into its even powers, giving the
noncentral Poisson mixture of gamma probabilities. The checker
retains terms \(0\) through \(64\) and bounds the remaining mass
by the geometric majorant of the Poisson tail.

## Full spectator halfspace

Use a pair coordinate \(z\) along the outgoing reference ray
for labels \(i,j\), and \(t\) perpendicular to it. Its reference
spectator \(k\) is the wedge \(z\le-|t|/\sqrt3\).
The same direct conditional calculation as in the original
spectator proof gives exclusion on \(|x|\le1,z\ge40D\).
In detail the reference spectator score at \((z,t)\) is at most
its value at \((z,0)\), by monotonicity of the distribution of
the absolute value of a translated standard Gaussian.
Its drop from \(1/3\) at \(z=40D\) is at least
\[
 40D\frac a{\sigma_a}
   \phi\!\left(\frac{40bD_0}{\sigma_b}+\frac1{\sqrt3}\right)
   \Pr(|Z|\le1).
\]
The margin over the raw score error
\(D e^{1/2}/(2\sigma_b^2)\) and the winner-price tolerance
\(2PD/3\) exceeds \(3.44D\).

On \(1\le R\le3.4,z\ge0\), the spectator reference wedge
lies behind at least one pair line at distance \(R/2\) or
greater. The score is at most
\(\overline\Phi(aR/(2\sigma_a))\). On the interval
\([1,2]\) use the left endpoint in this tail and the elementary
posterior bound at the right endpoint, leaving a margin
in excess of \(.169\) to the raw winner floor. On \([2,3.4]\)
use the tail at \(R=2\) and (WG1), leaving margin greater
than \(.048\).

For \(R\ge3.4\) and \(40D\le z\le3.1\), the absolute angle
from the outgoing \(ij\) ray lies between \(15^\circ\) and
\(90^\circ\), since \(3.1/3.4<\cos(\pi/12)\). This direction
is within \(45^\circ\) of the corresponding incident phase
bisector. The wider cone input supplies the pure incident
label throughout this portion of the slab.

Therefore the whole infinite slab \(40D\le z\le3.1\)
excludes the spectator. If \(k\) is excluded on
\(40D\le z\le Z\), \(Z\ge3.1\), then at the next observations
\(Z\le z\le Z+.01\) its score is at most
\[
 \Phi\!\left(\frac{40D_0-a(3.1)}{\sigma_a}\right)+
 \overline\Phi\!\left(\frac{(1-b)(3.1)-b(.01)}{\sigma_b}\right).
\]
For the lower escape event use \(r\ge a\), \(\sigma_r\le\sigma_a\)
and the negative numerator. For the upper escape event the
normalized threshold is increasing in \(Z\) and decreasing in
\(r\). Differentiation in \(r\) gives numerator
\(-((1-r)Z+.01)\) over \(\sigma_r^3\).
The displayed sum lies more than \(.071\) below the
raw winner floor. Iterate to prove spectator exclusion
throughout \(z\ge40D\).

## Exact angular mismatch cap

Let \(x\in T_i\) be a proposed winner of a different label \(j\).
In the pair coordinates for \(ij\), let \(l\in[0,2\pi/3]\)
be its angular distance into \(T_i\) from the outgoing ray.
Put \(\alpha=13/40\). We exclude all transfers with
\(l\ge\alpha\) for \(R\ge\delta\).

For \(\delta\le R\le.05\), first take
\(\alpha\le l\le\pi/3\), with \(z\ge0\) and
\(t\ge\sigma_r\sin\alpha/20\). In the reflected score
integral the tangential factor is at least
\(\Phi(u/(\sqrt3\sigma_r))\) for source depth \(u\ge0\).
The difference of the two normal densities obeys
\[
   p_{\sigma_r}(u-rt)-p_{\sigma_r}(u+rt)
   \ge 2p_{\sigma_r}(u)\frac{rut}{\sigma_r^2}
                           e^{-r^2t^2/(2\sigma_r^2)},
\]
by \(\sinh v\ge v\) for \(v\ge0\). Integration gives the
reference pair's origin normal derivative
\(3r/(2\sqrt{2\pi}\sigma_r)\) times
\(t e^{-r^2t^2/(2\sigma_r^2)}\). The latter increases up to
\(t=\sigma_r/r>.05\). The resulting lower bound is
\[
   \frac{3r\sin\alpha}{40\sqrt{2\pi}}
                       e^{-(r\sin\alpha/20)^2/2}.
\]
The score and price error is at most
\(D_0[p(r)+e^{.05^2/2}/\sigma_r^2]\). The ratio of the
lower bound to this error decreases with \(r\): after canceling
\(r\), its numerator is a decreasing exponential and its
denominator has the form
\(D_0(c_1/\sigma_r+c_2/(r\sigma_r^2))\) for positive
constants \(c_1,c_2\). The two denominator terms increase
on the band, since \(r(1-r^2)\) decreases there. At \(r=b\)
the directed margin exceeds \(1.2\cdot10^{-4}\).

For \(\pi/3<l\le2\pi/3\) in the same near region, the
normal depth is at least \(t_0=\sqrt3\sigma_b/40\).
Regardless of the sign of \(z\), the general reference
contrast bound is at least
\(g_a(t_0)=[\Phi(2at_0/\sigma_a)-1/2]/2\). The directed
margin over \(D_0[P+e^{.05^2/2}/\sigma_b^2]\) exceeds
\(.0062\).

At \(R\ge.05\), an angle \(l>\pi/3\) is impossible by
the spectator halfspace for the other boundary ray of \(T_i\).
Its projection on that ray is at least \(R/2>40D_0\), and
\(j\) is that ray's spectator. If \(\alpha\le l\le\pi/3\),
the transfer depth is at least \(R\sin\alpha\), and the forward
coordinate is at least \(R/2\). For \(.05\le R\le3.4\),
the forward contrast lower bound is
\[
 \Phi(aR/(2\sigma_a))
 \left[2\Phi(aR\sin\alpha/\sigma_a)-1\right].
\]
Compare it at each left endpoint of a width-\(.05\) interval
to the crude score and price error at the right endpoint.
Each margin exceeds \(.005\). Thus all compact transfers
are confined to the open \(\alpha\) neighborhood of their own
pair ray. For \(R\ge3.4\), the phase cores of angle width
\(\pi/2\) are pure by hypothesis, and each binary gap
contains no spectator by the proved halfspace exclusion.
Their angular half-width is only \(\pi/12<\alpha\).
The same angular restriction therefore holds for all
\(R\ge\delta\).

## Global binary polarization

For reflection across any line at angle
\(\theta\in[-\alpha,\alpha]\) from the \(ij\) ray,
order labels \(j,k,i\) from lower to higher.
At \(R\ge\delta\), the supports of \(i,j\) lie respectively
in \([-\alpha,2\pi/3+\alpha]\) and
\([-2\pi/3-\alpha,\alpha]\), read modulo \(2\pi\).
The interval \([\alpha,2\pi/3-\alpha]\) is pure \(i\), its
reflection in the \(ij\) ray is pure \(j\), and
\([-\alpha,\alpha]\) contains only \(i,j\).
Write the left and right angles of a reflected pair as
\(\theta-v,\theta+v\), \(v\in[0,\pi]\).
If the left label is \(i\), its unwrapped angle is at
least \(-\alpha\). The right angle therefore lies in
\([-\alpha,3\alpha]\). There is no reversal when it is in
the pure \(i\) part, since \(3\alpha<2\pi/3-\alpha\).
Any reversal in the remaining interval is binary.
If the right label is \(j\), reverse the angles and
exchange the labels to get the same implication.
These are all strict reversals.

For \(R<\delta\) both adjusted differences \(i-k\) and
\(k-j\) are strictly increasing along the reflection
normal pointing toward its positive half-plane. At the
origin their reference directional derivative is at least
the reference pair-gradient length times \(\cos(\pi/3+\alpha)\).
The reference Hessian bound \(b^2/\sigma_b^2\) and the
signed derivative error (BC4a) over \(B_{.022}\) leave
a directed margin above \(.130\). Thus a label may only
move upward in the order \(j,k,i\) on a reflected chord
wholly inside the central disk.

Every reversal is now binary \(i,j\). Swap the labels
on all such reflected orbits as in the global polar
chart proof. This preserves the three Gaussian masses.
The folded Mehler kernel difference is strictly positive
on the half-plane product. The interactions of two
swapped orbits are unchanged, and the change against
an unswapped orbit is nonnegative by its ordered
\(i-j\) difference. There is a strictly ordered set of
positive measure in the two pure phases near
\(\theta\pm60^\circ\) outside radius \(3.4\). Hence any
positive-mass reversal set would improve the objective
strictly, contradicting global maximality.

The normal derivative of the smoothed \(i-j\) contrast
at any point on the reflecting line is strictly positive:
reflect the signed integral across the line and use the
same positive-measure strict-order set. Hence on every
circle \(R\ge\delta\) the adjusted \(i-j\) contrast
is strictly increasing between \(-\alpha\) and \(\alpha\). There are opposite signs at the two
pure endpoints and no spectator between them, so there
is a unique binary switch there. The same argument for
each pair proves the requisite polar chart.

The wide angular comparison keeps the full
assignment inside \(B_\delta\). Its common rotation
has magnitude at most \(2\pi D_0/(3\mu([\delta,\infty)))<
1/1100\). The interpolation angle changes by this common
rotation, their differences retain the \(13/20\) cap,
and each individual displacement after this rotation is
less than \(\pi/6\) in absolute value. Thus the resultant
class lies in the stated wider angular comparison.

[Directed purity checker](check_three_cell_larger_winner_basin_lens.py)
· [Directed geometry constants](check_three_cell_larger_winner_basin_geometry.py)

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/check_three_cell_larger_winner_basin_lens.py
.venv/bin/python -Bu research/plurality-stability/check_three_cell_larger_winner_basin_geometry.py
~~~
