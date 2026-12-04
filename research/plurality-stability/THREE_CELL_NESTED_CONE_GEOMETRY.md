# Nested cone propagation up to correlation .95

Let \(r\in[.90,.95]\), let \(T\) be a centered three-sector
simplex, and let \(A\) be an ordinary balanced planar
Gaussian global maximizer with
\[
                        D=\gamma_2(A\ne T)\le1/20000.
\]
Every strict-winner cell of \(A\) is connected. There is one nondegenerate
triple junction, and each of the three proper interfaces is
a real analytic graph in the radial coordinate outside
\(B_{\delta_r}\), where \(\delta_r=\sqrt{1-r^2}/50\).
Each circle of radius at least \(\delta_r\) has one transition
per pair. The angular displacement of every transition
from its corresponding reference ray has absolute value
at most \(\pi/12\).
Thus the displacement differences needed in (PH2) are
bounded by \(\pi/6\) over the whole band. Combining this chart with the
[directed polar comparison](THREE_CELL_HIGH_POLAR_COMPARISON.md)
on \([.91,.95]\) shows that each such maximizer is a regular
simplex up to rotations, relabelling and null sets. The
[wider winner basin](THREE_CELL_LARGER_WINNER_BASIN.md)
gives the same implication on \([.90,.91]\) for
\(D\le1/2500\).

## Pressure and spectator halfspaces on the larger basin

Equation (BW2) gives the pair price differences
\(\lvert\beta_i-\beta_j\rvert\le26D\) throughout
\([.90,.95]\) for \(D\le1/1000\), hence on the enlarged
basin. A score winner has raw score at least
\(1/3-52D/3\), by centering the prices.
The signed error in any pair contrast on \(B_R\)
is at most \(B_r(R)=D e^{R^2/2}/(1-r^2)\).
The one-sided raw score error for a single label is at
most \(B_r(R)/2\), because exact balance bounds its
incoming mass by \(D/2\).

In outgoing pair coordinates \((z,t)\) the spectator
reference sector is \(z\le-|t|/\sqrt3\).
For \(z\ge60D\), use the same reference spectator
maximum at \(t=0\) as in the
[spectator proof](THREE_CELL_SPECTATOR_HALFSPACE.md).
On \(B_1\) the reference raw score drop from \(1/3\)
is at least
\[
 60D\,\frac{.90}{\sigma_{.90}}\,
 \phi\left(\frac{.95\cdot60 D_{\max}}{\sigma_{.95}}
                  +\frac1{\sqrt3}\right)\Pr(|Z|\le1),
 \qquad D_{\max}=1/20000 .
\]
This follows by integrating the conditional wedge
probability on \(|Z|\le1\).
The replay shows that the drop exceeds
\(52D/3+B_r(1)/2\).
On \(1\le |x|\le3.5\) use the reference raw score
cap \(\overline\Phi(.90/(2\sigma_{.90}))\).
Adding \(B_r(3.5)/2\) gives less than the same
score-winner floor for \(D=D_{\max}\).
Thus the spectator is excluded on \(B_{3.5}\)
for \(z\ge60D\).

For the pure ball seed use radius \(B=21/20\)
and centers \(R\omega\) with \(2.4\le R\le8/3\).
The unit direction \(\omega\) is at least \(30^\circ\)
inside both boundary rays of one reference sector.
On any such ball the smaller inward depth is at least
\(2.4/2-B\). For \(y\) in the ball with \(|y|\ge3\),
also
\[
 y\cdot\omega\ge\frac{|y|^2+R^2-B^2}{2R}
                   \ge\sqrt{|y|^2-B^2}
\]
by the ball inequality and arithmetic-geometric mean.
Thus the perpendicular component has magnitude at
most \(B\), and the smaller inward depth is at least
\((\sqrt{9-B^2}-\sqrt3 B)/2\).
If \(h\) is either of these depth floors and \(p\)
the corresponding radius floor, the reference phase
contrast is at least
\[
    1-2\overline\Phi(.90h/\sigma_{.90})
              -\overline\Phi(.90\sqrt3 p/(2\sigma_{.90})).
\]
For \(|y|\le3\) take \(p=2.4-B\); for the rest
take \(p=3\). Each lower bound exceeds \(26D+B_r(R')\)
at the applicable radius cap \(R'=3\) or \(8/3+B\).
So all these closed balls are pure. The earlier uniform
retention probability \(>.5025\) still gives strict
advantage after the larger price adjustment.
Their repeated outward propagation reaches all center radii
at least \(2.4\), since \(2.4/.90=8/3\).

For \(60D\le z\le3\) and \(|x|>3.5\), the absolute
angle from the outgoing pair ray exceeds \(30^\circ\)
because \(3/3.5<\sqrt3/2\), and is at most \(90^\circ\).
Those directions are eligible pure-ball center directions
for \(i\) or \(j\). The compact exclusion and these
balls give the full infinite spectator-free slab.
Advance the slab in steps of \(1/100\) using the
same conditional exit bound as in the spectator proof.
At initial outer coordinate \(Z_0=3\) the sum of exit
probabilities is bounded by
\[
 \overline\Phi\!\left(\frac{.90\cdot3-60D_{\max}}{\sigma_{.90}}\right)
   +\overline\Phi\!\left(\frac{(1-.95)\cdot3-.95/100}{\sigma_{.95}}\right)
     <1/3-52D_{\max}/3 .
\]
It decreases as \(Z_0\) increases. This proves spectator
exclusion for every \(z\ge60D\), with the enlarged \(D\).
In particular all triples are in \(B_{120D}\).

## Compact angular ordering at the noise-scale radius

The derivative error of a pair contrast is at most
\[
        2B_r(R)\bigl(|n\cdot x|+e^{-1/2}/\sigma_r\bigr)
          \qquad (|x|\le R,\ |n|=1).
\tag{GC1}
\]
This is (BC4a) at the actual rate.
The first reflected lower bound in the compact winner
chart excludes every transfer at depth at least \(.003\)
inside \(B_1\) or at least \(.06\) inside \(B_3\).
In each case \(\tfrac12[\Phi(2rt/\sigma_r)-1/2]\)
exceeds \(26D+B_r(R)\) at the specified depth and radius.
These bounds give the compact pure mask inside \(B_3\)
with phase-bisector depth at least \(.06\).

Let \(\eta=\pi/20\) and
\(\chi=\pi/3-\arcsin(4060/5741)<\pi/12\).
For \(R\in[.02,3]\), the compact depth bounds give
\(.003/.02<\sin\eta\) and \(.06/1<\sin\eta\).
Hence on each such circle the label support and pure
phase sectors are its reference sectors enlarged and
shrunk by \(\eta\), respectively.
Within each pair overlap \([-\eta,\eta]\) the spectator
is absent because \(z\ge R\cos\eta>60D\).
Every pair score zero there is a winning tie and
satisfies \(|t|<.06\).
Use the reference normal derivative lower bound
\((r/\sigma_r)\phi(rt/\sigma_r)\) at \(z\ge0\), valid
for \(r|t|/\sigma_r<1\), and the tangential derivative
upper bound \(r^2|t|/(\pi\sigma_r^2)\) in absolute value.
The angular unit direction is \(n_\varphi=(z/R)n-(t/R)\tau\).
Use \(z/R\ge\cos\eta\), \(|t|/R\le\sin\eta\) and
\(n_\varphi\cdot x=0\) in (GC1).
The actual angular derivative divided by \(R\) is
greater than \(.55\) at each such tie, by the replay.
Thus exactly one positive crossing exists in each
overlap.

At radii \(\delta_r\le R\le.02\), we need the angular
bound at the smaller joining circle itself.
The reference gradient at zero has normal magnitude
\(G_r=3r/(2\sqrt{2\pi}\sigma_r)\); its scalar Hessian
norm is at most \(H_r=r^2/\sigma_r^2\).
The reference pair contrast is zero on its full
supporting line. Thus at depth \(t\ge0\) in \(B_R\)
it is at least \((G_r-H_rR)t\), by integrating its
normal derivative from the line.
For an angle in the reference sector shrunk by
\(\chi\), both depths are at least \(R\sin\chi\).
Hence its pair leads are at least
\[
  \sin\chi\left(
       \frac{3(.90)}{100\sqrt{2\pi}}
                  -\frac{(.95)^2(.02)}{50\sigma_{.95}}\right)
                  >26D+B_r(.02).
\]
Here \(R\ge\delta_r=\sigma_r/50\) and \(G_r-H_rR>0\).
These shrunk sectors are strictly pure, so the three
overlaps of half-angle \(\chi\) contain all possible
ties. They are binary since \(\delta_r\cos\chi>60D\).
Their pair derivative in direction \(n_\varphi\)
is bounded below by \(G_r\cos\chi-H_r(.02)\)
minus (GC1). It exceeds one throughout the overlap.
This gives the single positive crossing and the
angle bound on every circle down to \(R=\delta_r\).

On \(B_{.02}\), the two contrasts \(i-k,k-j\)
have strictly positive derivative in the normal
to each reflection at angle \(|\theta|\le\chi\).
Their projected gradients at zero are at least
\(G_r\cos(5\pi/12)\), and subtracting the Hessian
cost \(H_r(.02)\) and (GC1) leaves margin greater
than \(.12\).
Thus the label increases in the order \(j,k,i\)
along each reflected central chord.
This central test is valid past \(B_{\delta_r}\)
and meets the compact support-and-crossing test outside
\(B_{.02}\).

For the actual two-score map \(F\) and the reference
Jacobian \(J_0\) at zero, the normalized distortion
\(\lVert I-J_0^{-1}DF\rVert\) is less than \(.22\)
on \(B_{.01}\), and \(|J_0^{-1}F(0)|<.003\).
The contraction and outward-ray criterion of the
compact winner chart hold at that radius, using
the same bounds. Thus there is one rank-two triple
and exactly the three initial arcs. Every triple
in the plane belongs to \(B_{120D}\subset B_{\delta_r}\)
by the spectator halfspace result, so there is no
other one.

## A continuous family of pure cones

Work in \((s,t)\) about the bisector of one phase.
For \(a^2+c^2=1\), \(a,c>0\), put
\[
                  K(a,c,b)=\{as-c|t|\ge-b\}.
\]
Inside the half-plane \(s\ge0\) on a radius-\(R\)
circle, its angular half-width is
\(\alpha+\arcsin(b/R)\), where \(a=\sin\alpha\).
All cones below have \(3a>b\) and \(3c>b\), so on
every radius at least three this is the whole
cone section.

Start with \((a,c,b)=(1/2,\sqrt3/2,21/20)\).
The pure-ball result already makes this entire
cone strict pure beyond radius three. In fact for
a point outside the central angular sector of
half-angle \(\pi/6\), take the orthogonal projection
onto its nearer sector ray. The distance is at most
\(21/20\), and the projected radius is at least
\(\sqrt{9-(21/20)^2}>2.4\). The union of the pure balls
contains this point. For points inside the central
sector the point itself can be used as the ball center.
The pure centers reach every radius at least \(2.4\)
because each interval \([2.4r^{-j},(8/3)r^{-j}]\)
overlaps the next one.

Let \(\phi_0=\arctan(4/3)\).
First increase \(b\) up to \(3\sin(\phi_0-\pi/6)\) at
fixed \(\alpha=\pi/6\). Then increase \(\alpha\) up to
\(\alpha_1=\arcsin(4060/5741)>\pi/4\) and put
\(b=3\sin(\phi_0-\alpha)\).
The cone regions on radii \(R\ge3\) are nested throughout.
For the second stage, differentiation of their angular
edge gives
\[
       1-\frac{3\cos(\phi_0-\alpha)}
                    {\sqrt{R^2-9\sin^2(\phi_0-\alpha)}}\ge0,
\]
strict for \(R>3\).
The widest \(R=3\) section has angle \(\phi_0\),
so its depth is at least \(3\sin(\pi/3-\phi_0)>.06\).
It is therefore strictly pure at every parameter.

Let \(H\) be the certified compact pure mask in \(B_3\)
at depth \(.06\).
For every parameter of both stages, and every observation
\(x\in K(a,c,b)\) with \(3\le|x|\le24\), the directed
test below gives
\[
 \Pr\bigl(rx+\sigma_r Z\in
         H\ \cup\ [K(a,c,b)\cap\{3\le |y|\le24\}]\bigr)>.505 .
\tag{GC2}
\]
The source region on each circle is a single angular
interval centered at the phase bisector or is empty.
Its conditional probability decreases with the
observation angle at fixed radius, because
the integrand's angular factor is
\(\exp(\kappa\cos(\theta-\varphi))\).
Integrating on a symmetric angular interval and
differentiating its two endpoints gives this assertion.
It suffices to check (GC2) at the angular edge of the
cone.

For \(6\le R\le24\) the same direct calculation used
below for the outer bound gives (GC2) without a finite
test. Count only the full cone between radii three and
24. At the near cone line the standardized mean margin
is at least \(.16\cdot.42\). The far-line error is
at most \(\overline\Phi(.90\cdot6/(2\sigma_{.90}))\).
The discarded radius below three has mass at most
\(\exp(-((.90\cdot6-3)/\sigma_{.90})^2/2)\).
The discarded radius above 24 has mass at most
\(\exp(-(.16\cdot24)^2/2)\) because \(R\le24\).
These three losses still leave conditional probability
above \(.52\). Only \(3\le R\le6\) needs the finite test.

To propagate purity, restrict first to this compact
annulus. Along the continuous cone family the set of
parameters with a failure of strict purity somewhere
in the current cone is closed by continuity of scores
and compactness. Its initial parameter is absent by
the pure balls. If a first failure occurs, every point
in the interior of its current cone in the compact
annulus already belonged to a preceding cone by continuity.
The exceptional angular and radial boundaries have
Lebesgue area zero. Thus every source in (GC2) is
pure almost everywhere at that first failure.
Its raw phase score exceeds \(.505\), leaving strict
margin after the price adjustment. This is a contradiction.

For \(R\ge24\) a first failing radius is excluded by a
direct lower bound. On the cone edge the conditional
distance of the center \(rx\) to the nearer cone line
in signed normal coordinates is \((1-r)b\).
At any angle in the cone, the other line has signed
margin at least \(raR\) before adding \(b\).
For the latter bound, use \(a s+c|t|=R\sin(\alpha+|\theta|)\),
whose minimum over the available angles is at least \(aR\)
since \(\alpha+|\theta|\le\alpha_1+\phi_0\).
The omitted sources of radius exceeding \(R\) or
below three have conditional masses at most
\(\exp(-((1-r)R/\sigma_r)^2/2)\) and
\(\exp(-(rR-3)^2/(2\sigma_r^2))\).
The union bound at \(R=24\), using \(b>.42\),
\(a\ge1/2\), and \((1-r)/\sigma_r>.16\),
gives source mass above \(.52\).
These bounds improve at larger \(R\). All allowed
sources below \(R\) are pure by the compact result
and the first-radius condition. Thus the entire
unbounded final cone is pure. Its half-angle is
greater than \(45^\circ\).

## Directed probability enclosure

At edge angle \(\alpha+\arcsin(b/R)\) the coordinates
are \(c\sqrt{R^2-b^2}-ab,\ a\sqrt{R^2-b^2}+cb\).
Enclose these two quantities at the extremal parameters
of each input box. Each coordinate increases with \(R\)
at fixed cone, and at fixed radius they respectively
decrease and increase with the cone parameter.
For the second stage the checker uses rational
\(v=\tan(\alpha/2)\), \(a=2v/(1+v^2)\),
\(c=(1-v^2)/(1+v^2)\), and \(b=3(4c-3a)/5\)
to enclose the endpoints. All coordinate rounding
uses integer square and quotient bounds.

For a standardized longitudinal Gaussian panel,
enclose its physical source projection by \([s_-,s_+]\).
The compact source mask in \(B_3\)
is safely retained for
\[
 |t|\le \min\bigl(\sqrt{9-s_+^2},
                  2(.866025s_--d_3)\bigr),\quad
 d_3=.06,\quad 0\le s_-\le s_+\le3.
\]
For the exterior part use the smallest cone in the
parameter box and bracket the radii \([3,24]\) by
\[
 \sqrt{(9-s_-^2)_+}\le|t|\le
           \min\bigl((as_-+b)/c,\sqrt{576-s_+^2}\bigr).
\]
Only full standardized panels lying in these physical
intervals for all possible conditional means and
variances are counted, using the appropriate endpoints
according to the sign of the standardized argument.
The compact and exterior intervals overlap at most
on the boundary. The checker uses independent
standard Gaussian panels of width \(1/96\) in \([-4,4]\)
for both axes and rounds their one-dimensional
probabilities downward in Arb.
Adaptive subdivision divides an input box whenever its
lower mass bound does not yet exceed \(.505\).
All accepted children cover the parent box.
The replay processes 10,658 boxes in the first stage
and 230,540 additional boxes in the second. The smallest
leaf numerator over both stages is
\(5050001026879899\) over \(10^{16}\).

## Exterior ordering and strict radial graphs

The final pure cone has half-angle \(\alpha_1>\pi/4\),
so throughout \(|x|\ge3\) all possible interfaces
lie in their respective corridors of half-angle
\(\chi=\pi/3-\alpha_1<\pi/12\) around the outgoing
reference ray. At small radii the compact sector
extension \(\eta=\pi/20\) gives the same inclusion
for \(R\ge.02\), and the joining-radius angle test gives it
for \(\delta_r\le R\le.02\).
Apply the exterior polarization proof of (GP2)
with \(|\theta|\le\chi\). In the compact disk the
needed ordinal comparison holds by the chord
argument on \(B_{.02}\), the support shrinkage,
and the single positive crossing just proved.
The inequalities
\(\chi+\eta<\pi/3\),
\(2\chi+\eta<2\pi/3-\eta\), and
\(\chi+\arcsin(60D/3)<\pi/6\) leave the same
support and ordering margins as before.

Consequently any reversed orbit outside the compact
disk is binary, and swapping all these orbits preserves
all three masses. The antisymmetric Mehler interaction
gives strict gain if the reversed set has positive area,
by the fixed positive-measure pure orbits.
Global maximality excludes them. Differentiating the
folded kernel on each mirror gives strictly positive
angular derivative of the actual pair contrast.
Each radius \(R\ge\delta_r\) has strictly prescribed
endpoint labels at corridor edges, so exactly one tie
and a real analytic radial graph. The three compact
arcs meet the exterior graphs without new triples by
the already identified rank-two score map.
Each strict-winner cell reconnects to its bisector on
these outer circles. In the central disk it connects
outward through its own straight score ray in the
star-shaped score image. This proves connectedness
and the stated geometry.

[Compact winner chart and signed score bounds](THREE_CELL_COMPACT_WINNER_CHART.md)
· [Spectator halfspaces and pure balls](THREE_CELL_SPECTATOR_HALFSPACE.md)
· [Balanced exterior polarization](THREE_CELL_GLOBAL_POLAR_CHART.md)
· [Exact polar comparison](THREE_CELL_POLAR_INTERFACE_COMPARISON.md)
· [Directed cone and compact geometry checker](check_three_cell_nested_cone_geometry.py)

## A compact score-field criterion for the same basin

Let \(r\in[.90,.95]\), \(d=1-r^2\), and
\(\sigma_r=\sqrt d\). Let \(A\) be an ordinary balanced planar
global maximizer with centered prices \(\beta\).
For a centered reference simplex \(T\) write
\(V_i=T_r(1_{A_i}-1_{T_i})\).
Put \(D_*=1/20000\), \(R_*=8/3+21/20\), and
\[
                     B(x)=D_*e^{|x|^2/2}/d .
\]
The following compact score assumptions suffice for all
geometric conclusions of the expanded winner chart.

- \(\max_{i,j}|\beta_i-\beta_j|\le26D_*\).
- \(V_i(x)\le B(x)/2\) for \(x\in B_{3.5}\) and each \(i\).
- \(|V_i(x)-V_j(x)|\le B(x)\) for \(x\in B_{R_*}\).
- For \(x\in B_3\) and every unit vector \(n\),
\[
       |\partial_n(V_i-V_j)(x)|
       \le 2 B(x)(|n\cdot x|+e^{-1/2}/\sigma_r).
\tag{SF1}
\]

The comparisons exclude every nonsimplex maximizer
meeting (SF1) throughout \([.90,.95]\). On \([.90,.91]\)
use the first row of the [wide polar comparison](THREE_CELL_WIDE_POLAR_COMPARISON.md),
viewing the larger disk of radius \(\sqrt d/20\) as the
central assignment. On \([.91,.95]\) use the
[high polar comparison](THREE_CELL_HIGH_POLAR_COMPARISON.md). The hypotheses can be applied directly
to a compact spatial assignment and its score field.

To prove this, run the expanded-basin proof with \(D_*\)
in place of \(D\) in every error budget.
Its compact spectator seed uses the one-sided score
bound and excludes the spectator for \(z\ge60D_*\).
Every later use of the small source mismatch or normalized
pressure only uses these scores and the stated price limit.
The pure ball and conic propagation steps then use the
same directed conditional probabilities. The compact
angular analysis uses only the signed and derivative
bounds for the two adjacent scores. Thus the same
compact and outer pure cones, balanced polarization,
and single-transverse-root argument work here.
The cutoff \(\sqrt d/50\) and angular spread \(\pi/6\)
suffice for the high polar comparison. That comparison
allows an arbitrary balanced central disk assignment and
places no separate condition on label mismatch to \(T\).

### The score assumptions allow larger label discrepancy

For an example demonstrating the distinction on ordinary
inputs, take the reference simplex inside the disk of
radius \(R_0=22/5\). At every larger radius apply the same
cyclic label permutation. This gives another balanced
partition with \(D=e^{-R_0^2/2}>1/20000\).
Take the test prices to be zero. Conditional score
differences are supported on \(\{|Y|\ge R_0\}\).
For \(R=|x|\le R_*\), put \(s=(R_0-rR)/\sigma_r\).
The Gaussian displacement tail is at most \(e^{-s^2/2}\).
The completed square identity is
\[
       s^2+R^2=R_0^2+(R-rR_0)^2/d .
\]
Since \(R_0^2/2>\log(2(.19)/D_*)\), the conditional tail
is below \(B(x)/2\).
A single-label contrast is bounded in absolute value
by one on the changed set, and a pair contrast by two,
so both score bounds hold.

For \(R\le3\), differentiation of the conditional
expectation bounds its pair derivative by
\[
       \frac{2r}{\sigma_r}(s+1/s)e^{-s^2/2}.
\]
Indeed \(\mathbb E[|Z|1_{|Z|\ge s}]
\le(s+1/s)e^{-s^2/2}\) in dimension two.
Here \(s>3.5\), \(s+1/s<15\), and the completed square
is at least \(R_0^2+(.90R_0-3)^2/.19\).
The inequality
\[
  \frac{.19}{D_*}\,15
  \exp\left[-\frac{R_0^2}{2}
                  -\frac{(.90R_0-3)^2}{2(.19)}\right]
                      <e^{-1/2}
\]
then gives the derivative bound in (SF1) using just its constant-direction allowance.
This example distinguishes the two hypotheses on ordinary partitions. The rigidity conclusion requires global maximality.

### A finite Hermite score check

The score conditions can be evaluated directly on a
candidate head using compact Mehler tails.
For a scalar transfer \(g\) (one coordinate or a pair
difference), write \(P_Ng\) for its Hermite head.
Cauchy–Schwarz gives
\[
 |T_r(g-P_Ng)(x)|
 \le \|g-P_Ng\|_2
   \left(M_{r^2}(x,x)-
      \sum_{|\alpha|\le N} r^{2|\alpha|}H_\alpha(x)^2\right)^{1/2}.
\]
Here \(M_s\) is the relative Mehler kernel and the
\(H_\alpha\) are the orthonormal probabilists' Hermites.
The corresponding tail for a derivative along \(n\)
uses
\[
 \left.\partial_{n_x}\partial_{n_y}M_{r^2}(x,y)\right|_{y=x}
       -\sum_{|\alpha|\le N}r^{2|\alpha|}
                             (\partial_n H_\alpha(x))^2 .
\]
Both residuals are nonnegative by the Hermite expansion.
If direct subtraction is inconvenient, fix \(q>r\);
bound each tail by \((r/q)^{2(N+1)}\) times the full
diagonal kernel or derivative at \(q^2\).
The latter diagonal expression, with \(s=q^2\), is
\[
 M_s(x,x)
       \left[\frac{s}{1-s^2}
                   +\frac{s^2(n\cdot x)^2}{(1+s)^2}\right],
\]
obtained by differentiating the Gaussian kernel.
Thus the score-field criterion gives compact inequalities
in the Hermite head, a residual energy bound, and the
two independent prices. It may be combined with a
distant-competitor covering method even on moment
boxes whose label mismatch is not tightly controlled.

[High polar comparison](THREE_CELL_HIGH_POLAR_COMPARISON.md)
