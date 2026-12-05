# Quantitative annular entry from a Steiner width trace

Fix \(0<\alpha<1\). Use the [radial Steiner bound](THREE_CELL_RADIAL_STEINER_CALIBRATION.md)
for an ordinary finite-perimeter three-phase partition of a disk
of radius \(B\). Let \(p(R)\) be its circular widths and let
\(b=(1/3,1/3,1/3)\). Write \(\Lambda\) for the radial pushed-forward
relative perimeter, counted once per interface, and set
\[
 {\cal E}=\Lambda-D[R G(p(R))]\ge0,\quad
 e=\frac{{\cal E}((\alpha B,B))}{B},\quad
 \epsilon=\|p(B^-)-b\|_\infty .
\]
Here \(Be\) is the radial Steiner excess on the tested annulus.

Put
\[
          \Delta=\frac{7}{20\alpha}\bigl((21/5)\epsilon+9e+6\sqrt{(1-\alpha)e}\bigr).
\]
If \(\Delta\le1/25\) and \(e<\alpha/50\), then
\[
         \|p(R)-b\|_\infty\le\Delta
              \quad\text{for a.e. }R\in[\alpha B,B].           \tag{SA1}
\]
On that annulus the radii where the slice fails to consist of
three consecutive arcs have ordinary radial length at most
\(25Be/18\). If also \(e<(18/25)(1-\alpha)\), there is one
centered tripod orientation and labeling \(T_0\) for which
\[
 \|1_A(R,\cdot)-1_{T_0}\|_{L^1(S^1;\ell^1)}
 \le 2\Delta+\frac{15}{\pi}\Delta\log(1/\alpha)
                  +\frac{5e+4\sqrt{(1-\alpha)e}}{\pi\alpha}
       \quad\text{for a.e. }R\in[\alpha B,B].                  \tag{SA2}
\]
The angular measure here is normalized to one. The hypotheses
use only trace widths and relative perimeter, with no angular
trace chart.

## Steiner coefficients on the positive width box

Set \(\delta=\|p-b\|_\infty\) and suppose \(\delta\le1/12\).
The three triangle angles are \(\pi p_i\) up to permutation,
by the inscribed angle theorem. They are below \(120^\circ\).
Thus the minimizing branch \(z\) lies in the open unit disk
and all three legs have positive length, since at a vertex
the sum of the two unit legs would have norm greater than
one. The three unit directions \(\xi_i=(\zeta_i-z)/|\zeta_i-z|\)
are \(120^\circ\) apart. The signed angle displacement from
\(\xi_i\) to \(\zeta_i\) is
\[
             d_i=\arcsin(z\cdot J\xi_i).
\]
Indeed the perpendicular component of \(\zeta_i\) relative
to \(\xi_i\) is that of \(z\), and the parallel component
is strictly positive. The circular order of the endpoints
and legs agrees, since rays from an interior point meet
the circle in their own order. The lifted successive gap
differences from \(2\pi/3\) are the successive differences
of the \(d_i\), with no turn ambiguity. One can see this
by continuously moving the common point from zero to \(z\)
while keeping the three leg directions fixed. The endpoints
stay distinct and their angle corrections remain in
\((-\pi/2,\pi/2)\).

The maximum pairwise difference of the \(d_i\) is therefore
\(2\pi\delta\). On the other hand, the three pairwise differences
of the projections \(z\cdot J\xi_i\) are \(\sqrt3\) times
projections of \(z\) on three unoriented axes separated by
\(60^\circ\). One has absolute value at least
\((\sqrt3)(\sqrt3/2)|z|=(3/2)|z|\).
The function \(\arcsin\) expands distances, so
\[
 |z|\le(4\pi/3)\delta\le\pi/9<.35,\qquad
 |w_i|=|z\cdot J\xi_i|\le |z|,\qquad a_i>.93.                 \tag{SA3}
\]
Conversely each width differs from \(1/3\) by at most
\(\arcsin|z|/\pi\le .35|z|\), using the derivative bound for
\(\arcsin\) through .35.

Both \(G\) and \(p\mapsto |z(p)|\) are Lipschitz on the box
\(\|p-b\|_\infty\le 1/12\), in the maximum-coordinate metric,
with constants \(.35\cdot2\pi\) and \(1.4\cdot2\pi\), respectively.
To verify this, join the two width vectors by their straight
line and rotate the endpoint lifts by subtracting the median
of their displacement velocities. Their sum of absolute
angular velocities is \(2\pi\) times the maximum coordinate
width change. For \(G\), use the tangential derivative of
the supporting active forces and (SA3). For \(|z|\), the
implicit equation \(\sum_i(\zeta_i-z)/|\zeta_i-z|=0\) is
smooth on the box and its matrix in \(z\), up to sign, is
\(\sum_i(I-\xi_i\xi_i^{\mathsf T})/|\zeta_i-z|\).
Its inverse has norm at most \((2/3)(1+.35)\) because
the three 120 degree directions satisfy
\(\sum_i(I-\xi_i\xi_i^{\mathsf T})=(3/2)I\).
Each reciprocal leg length is at most \(1/(1-.35)\).
Consequently the branch velocity has norm at most the sum
of endpoint speeds times \(1.4\). Its norm is rotation invariant.

## The physical branch changes only by the perimeter excess

Let \(E(R)\) be the absolutely continuous density of
\({\cal E}\). At a radius in the width box let \(n(R)\) be
the number of angular jumps. For a jump with velocity
\(u=R\theta'(R)\) and signed coefficient \(w\), put
\[
       D(u,w)=\sqrt{1+u^2}-\sqrt{1-w^2}-wu\ge0,\qquad
       u_*=\frac{w}{\sqrt{1-w^2}} .
\]
The exact Legendre decomposition in the radial Steiner proof
gives \(E=\sum D+\sum_{\rm jumps}a-G\).
For \(n=3\) the last difference is zero. For \(n\ge4\) it
is at least \(.93n-3\ge(18/25)(n-3)\).
In particular \(\sum D\le E\) and \(n-3\le25E/18\).
The positive rationalized loss formula gives
\[
 |u-u_*|\le2D+2\sqrt D .
\]
Indeed \(D=(a u-w)^2/(\sqrt{1+u^2}+a+wu)\),
\(a^2\ge .8775\), and \(|u_*|\le .38\) bound the
denominator by \(2.513+1.35|u-u_*|\).
Solving the resulting quadratic proves the inequality.
It follows by Cauchy–Schwarz and (SA3) that
\[
            \sum_{\rm jumps}|u|
                 \le 15\delta+5E+4\sqrt E .                   \tag{SA4}
\]

For each canonical tag \(i\to i+1\), sum \(u\) over its actual
jumps with the orientation sign \(\varepsilon=\pm1\), and call
the sum \(Q_i\). Then \(Q_i-Q_{i-1}=2\pi R p_i'\) by
polar flux. The absolute counts \(n_i\) of each tag satisfy
\(\sum_i|n_i-1|\le3(n-3)\). If all three tags occur the sum
is exactly \(n-3\). Otherwise there is a path with one
missing tag, both retained multiplicities at least two,
and the sum is \(n-1\le3(n-3)\).
Using \(|u_*|\le .38\) for each tag and the same Legendre
errors gives
\[
                 \sum_i |Q_i-w_i/a_i|\le6E+4\sqrt E.          \tag{SA5}
\]
In fact the errors of the actual jumps sum to at most
\(2E+2\sqrt{nE}\). The correction from the tag counts is
at most \(1.14(n-3)\).

Place the abstract consecutive endpoints at physical radius
\(R\), with an instantaneous common angular velocity chosen
so that \(R\vartheta_i'=Q_i\). Such a choice exists because
the differences of these three velocities are exactly the
width velocities. This construction uses approximate derivatives
at almost every radius and can equally be made by differentiating
a smooth path with the same first-order width data at the
chosen radius. Let \(x_i=R\zeta_i\) be these physical endpoints
in the chosen angular gauge, and \(Z\) their physical branch.
Thus \(|Z|=R|z(p)|\) independently of the gauge.
Differentiating \(\sum_i(x_i-Z)/|x_i-Z|=0\) gives
\[
 \left(\sum_i\frac{I-\xi_i\xi_i^{\mathsf T}}{|x_i-Z|}\right) Z'
       =\sum_i\frac{(I-\xi_i\xi_i^{\mathsf T})x_i'}
                         {|x_i-Z|}.
\]
At ideal velocities \(Q_i=w_i/a_i\), the endpoint derivative
\(x_i'\) is \(\xi_i/a_i\), which makes the right side zero.
The departure is at most \(|Q_i-w_i/a_i|\) in norm for each
endpoint. The inverse matrix norm times the largest reciprocal
leg length is at most \((2/3)(1+.35)/(1-.35)<1.4\).
Consequently
\[
                   |(R|z(p(R))|)'|\le9E+6\sqrt E .            \tag{SA6}
\]

On any open interval where the widths stay essentially
in the width box, the local Lipschitz bounds for the two
width functions and the radial perimeter flux imply
\[
 |D(R|z|)|^s\le1.4\Lambda^s,\qquad
       |R D(G\circ p)|^s\le .35\Lambda^s .
\]
Here the composition variation bound follows by summing
the Lipschitz estimates on partitions of a radial interval,
using \(\|p-q\|_\infty\le \|p-q\|_1/2\) for vectors of
equal coordinate sum. Multiplication by \(R\) preserves the
singular derivative formula. It follows that
\({\cal E}^s\ge .65\Lambda^s\) there. Integrating (SA6)
backwards from \(B\), with the singular bound and
Cauchy–Schwarz on the interval of length at most \((1-\alpha)B\), gives
\[
                    R|z(p(R))|
           \le B((21/5)\epsilon+9e+6\sqrt{(1-\alpha)e})                       \tag{SA7}
\]
through any such interval contiguous to the trace.
The width estimate following (SA3) proves (SA1) throughout
that interval.

## Preventing exit from the width box

A possible inward jump from within the width box has an
excess bound even when its inner trace is outside the box.
Write \(p\) for the outer trace and \(q\) for the inner trace
at the jump, and suppose \(\|p-b\|_\infty\le1/25\), as guaranteed by
(SA7) at a first exit. Then \(|w_i|\le (4\pi/3)/25<.17\).
Apply the supporting force bound (RS2) at
\(p\), with the endpoints of \(q\) rotated by the median
choice from (RS4).
At endpoint angle displacement \(t\), the term
\(\xi\cdot(\zeta-\zeta')\) is at most
\((1-\cos t)+.17|t|\). For all real \(t\),
\(1-\cos t\le3|t|/4\). For \(0\le t\le2\pi\) the only
possible nonzero interior minimum of
\(3t/4-1+\cos t\) is \(\pi-\arcsin(3/4)\).
Its value is positive by \(\arcsin(3/4)<.9\),
\(\pi>3.14\), and \(\sqrt7/4<2/3\).
For \(t\ge2\pi\) the estimate is immediate.
As \(.75+.17=.92\), this proves
\[
 G(p)-G(q)\le .92\cdot2\pi\|p-q\|_\infty .
\]
The jump in the width path costs at least
\(2\pi R\|p-q\|_\infty\) in \(\Lambda\) by the total
radial normal flux. Thus it costs at least
\((R/2)\|p-q\|_\infty\) in \({\cal E}\).

The trace assumptions initiate the width box near \(B\),
by its one-sided BV limit.
If the maximal inward interval ending at \(B\) on which
the widths stay in the box stopped at some \(R>\alpha B\),
(SA7) would give outer width trace distance at most
\(1/25\). The inner width trace distance would have to
be at least \(1/12\) by the definition of the maximal
interval and the inner BV trace. The jump would therefore
cost at least \(\alpha B/50\), contradicting the assumed
\(Be\). This proves the claimed width floor on the whole
annulus. Integrating the count estimate proves the measure
bound for nonconsecutive slices.

## A common orientation for most or all of the annulus

The total radial angular-assignment variation on
\((\alpha B,B)\), in normalized angular \(L^1\), is at most
\[
 \frac1\pi\int_{\alpha B}^B\frac{\sum_{\rm jumps}|u|}{R}\,dR
       +\frac1\pi\int_{(\alpha B,B)}\frac{d\Lambda^s}{R}.
\]
This follows by BV slicing on radial rays, as in the
balanced-trace equality argument of the radial Steiner
bound. Integrate (SA4), and use
\(\Lambda^s\le{\cal E}^s/.65\) and (SA1). The result is at
most the last two terms on the right of (SA2).
Each pair of slices in a full-measure radius set differs in
angular \(L^1\) by at most this total variation.
Under the additional bound on \(e\), there is one good
radius in this set having three consecutive arcs.
Use its cyclic ordering and balance its three widths by
moving the endpoints, with the median rotation. Their total
absolute displacement in turns is at most \(\Delta\).
An endpoint displacement changes angular \(L^1\) by at most
twice its length, so the resulting tripod differs from that
slice by at most \(2\Delta\). The total variation estimate
then gives (SA2).
