# A radial Steiner bound for arbitrary three-phase widths

Let \(A\) be a measurable three-phase partition of a disk in the plane,
with finite relative Euclidean perimeter. Measure interface length
once per pair. For almost every radius \(R\), let \(p_i(R)\) be the
fraction of its circle in label \(i\). Define \(G(p)\) by placing
three points on the unit circle whose successive arc widths are
\(p_1,p_2,p_3\) and setting
\[
 G(p)=\min_{z\in\mathbb R^2}\sum_{j=1}^3|\zeta_j(p)-z|.
\]
A simultaneous rotation of the three points leaves \(G\) unchanged.
Write \(\Lambda\) for the radial pushforward of the interface length
inside the disk. Then
\[
                 \Lambda\ \ge\ D\big[R\,G(p(R))\big]           \tag{RS1}
\]
as measures on positive radii. The right side is a signed derivative.
If the one-sided trace at the disk radius \(B\) has all three widths
\(1/3\), the relative Euclidean interface length is at least \(3B\).
The conclusion permits arbitrary interior widths, missing labels,
radial jumps, and fragmented boundary phases.

## The dual coefficients on a circle

Fix an interior width vector \(p\). Place the consecutive label
arcs in order 1, 2, 3. Let \(\zeta_i\) be the endpoint just after
label \(i\), with indices read cyclically. The endpoints are distinct
and noncollinear. The minimizing \(z\) lies in their convex hull
because orthogonal projection to that hull decreases the three
distances simultaneously.

There are vectors \(\xi_i\), of norm at most one, satisfying
\[
 \sum_i \xi_i=0,\qquad
 \xi_i=(\zeta_i-z)/|\zeta_i-z|\quad\text{if }\zeta_i\ne z.
\]
If all three distances are positive this is the usual derivative of
the sum of lengths at the minimizer. If \(z=\zeta_k\), the first
variation there gives \(|\sum_{i\ne k}\xi_i|\le1\), and we use
\(\xi_k=-\sum_{i\ne k}\xi_i\). In both cases
\[
 G(p)=\sum_i \xi_i\cdot\zeta_i,\qquad
       G(\widetilde p)\ge\sum_i\xi_i\cdot\zeta_i(\widetilde p) . \tag{RS2}
\]
The lower bound holds because for every \(\widetilde z\) each
\(\xi_i\cdot(\zeta_i(\widetilde p)-\widetilde z)\) is at most the
corresponding distance, and the \(\widetilde z\) terms sum to zero.
Thus along any differentiable path of widths at which \(G(p)\)
has a derivative, that derivative is the derivative of the last
expression in (RS2), by the common value and the two directions.
The same is true at a point of approximate differentiation, using
increments from a density-one set.

Put \(w_{i,i+1}=\xi_i\cdot J\zeta_i\), with \(J\) rotation by
\(\pi/2\). The derivative identity for a simultaneous rotation gives
\(w_{12}+w_{23}+w_{31}=0\). Hence these three values, extended
antisymmetrically, have the form \(w_{ij}=\lambda_i-\lambda_j\).
Let \(a_{ij}=\sqrt{1-w_{ij}^2}\). The following two inequalities
hold at every interior width vector:
\[
 \sum_{i<j}a_{ij}\ge G(p),\qquad
     2(a_{ij}+a_{jk})\ge G(p)
                \quad(\{i,j,k\}=\{1,2,3\}).                   \tag{RS3}
\]

First suppose all distances to \(z\) are nonzero. The three
vectors \(\xi_i\) are unit and sum to zero. At each endpoint
the radial projection is positive, since \(z\) is in the open
unit disk. Solving \(|z+t\xi_i|=1\) shows
\[
 \sqrt{1-w_{i,i+1}^2}
   =\xi_i\cdot\zeta_i=\sqrt{1-|z|^2+(z\cdot\xi_i)^2}.
\]
Thus the three \(a\)'s sum to \(G\), by (RS2).
They satisfy the triangle inequalities: use
\(z\cdot\xi_k=-z\cdot\xi_i-z\cdot\xi_j\) and apply the triangle
inequality to the vectors
\((\sqrt{1-|z|^2},z\cdot\xi_i)\) and
\((\sqrt{1-|z|^2},z\cdot\xi_j)\).
This proves (RS3) in this case.

If \(z=\zeta_k\), the two other endpoints each have radial
projection equal to half their chord length to \(\zeta_k\).
Their two corresponding \(a\)'s therefore sum to \(G/2\).
At \(\zeta_k\),
\(\xi_k\cdot\zeta_k=G/2\) by subtracting the first two
terms from (RS2). Since \(|\xi_k|\le1\), its corresponding
\(a\) is at least \(G/2\). Both assertions in (RS3) follow.

## Integrating the perimeter

Work first away from radius zero. On almost every circle
the angular slice of a finite-perimeter partition has finitely
many jumps. At such a circle each jump has a signed angular
velocity \(\theta'_e(R)\) in radians and its contribution to
the density of \(\Lambda\) is
\(\sqrt{1+(R\theta'_e(R))^2}\).
Here these statements mean the following standard slicing
formulas. On a regular pair boundary let \(\tau\) be a unit tangent
with positive radial component whenever it is nonzero.
Define \(R\theta'_e=(\tau\cdot e_\theta)/(\tau\cdot e_R)\).
The coarea formula on the rectifiable pair boundary projects
arclength with reciprocal Jacobian \(1/|\tau\cdot e_R|\)
for intersections where the latter denominator is nonzero.
The part with zero radial tangent component projects onto a
Lebesgue-null set by that same formula. The radial derivatives of
\(2\pi p_i\) have exactly the corresponding sums of signed
\(\theta'_e\) in their absolutely continuous densities. To
verify the signs and factors, test Gaussian-free Euclidean
divergence on each cell with the vector field
\(\psi(R)e_R/R\). This gives \(2\pi R Dp_i\) as minus the
radial normal flux pushed to the radius variable. On a jump
where label \(i\) is clockwise of \(j\), increasing its angle
increases the width of \(i\), giving the positive sign.

At a radius where all three labels have positive widths, apply
\[
             \sqrt{1+u^2}\ge\sqrt{1-w^2}+wu
                  \qquad(|w|\le1)
\]
to each actual jump of type \(i\to j\) with the signed coefficient
\(w_{ij}\) above. The linear terms sum to
\(2\pi R\sum_i\lambda_i p_i'(R)=R(G\circ p)'(R)\), by the
derivative identity (RS2) applied to the abstract consecutive
endpoints. That calculation uses their oriented gaps
\(2\pi p_i\), hence the same signed sums of endpoint velocities.

The remaining terms include at least \(G(p)\). If all three
types occur, there is at least one of each and the first
inequality in (RS3) applies. Otherwise the graph is a path on
the three occupied labels. Its two edge types have multiplicity
at least two each, since each peripheral label has positive
even degree in a cyclic list of jumps. The second inequality
in (RS3) applies. No cyclic order of the actual slice is assumed.

If a circle has two occupied labels with fractions \(t,1-t\),
the two repeated abstract endpoints coincide, and
\(G=2\sin(\pi t)\) is the chord length. The other width
has derivative zero almost everywhere on its zero set.
Thus \((G\circ p)'=2\pi\cos(\pi t)t'\) there, also when the
width path takes values off the side arbitrarily near the
radius in question. This follows from the Lipschitz bound
below and the zero derivative of the absent coordinate.
Use signed \(w=\cos(\pi t)\) on the two-label jumps.
At least two jumps occur, giving the baseline
\(2\sin(\pi t)=G\). A pure circle has \(G=0\) and its width
derivatives vanish almost everywhere on the pure set.
These arguments establish the absolutely continuous part
of (RS1).

For singular derivatives, the needed global continuity bound is
\[
 |G(p)-G(q)|\le 2\pi\max_i|p_i-q_i|
                    \le\pi\sum_i|p_i-q_i| .                 \tag{RS4}
\]
On a lift of the three endpoint turns, their changes before
rotation are the three successive partial sums of \(q_i-p_i\).
Rotate one triple to subtract their median. The sum of the
absolute changes is the range of these three partial sums,
equal to \(\max_i|p_i-q_i|\). Replacing a boundary point in
the sum of distances changes the minimum by at most that
point's Euclidean displacement, which is at most \(2\pi\)
times the absolute turn displacement. This proves (RS4).
It applies also to repeated endpoints. The one-dimensional BV
composition inequality gives
\[
 |D(G\circ p)|\le\pi\sum_i |Dp_i|.
\]
This follows directly by summing (RS4) over ordered partitions
of intervals in the total variation formula. The radial flux
identity above and the fact that each interface is counted
twice among the cell boundaries give, as measures,
\[
                 \pi R\sum_i|Dp_i|\le\Lambda .
\]
In particular \(R|D(G\circ p)|^s\le\Lambda^s\), where \(s\)
denotes the singular part relative to Lebesgue measure.
Together with the absolutely continuous bound, this proves (RS1).

Finally \(G\) is bounded by three, by testing \(z=0\).
Integrate (RS1) and use \(R\,G(p(R))\to0\) at zero.
The upper one-sided trace is well defined by BV on an outer
annulus. For \(p(B^-)=(1/3,1/3,1/3)\), the symmetric
unit equilateral endpoints have minimizer \(z=0\) and \(G=3\).
Thus the perimeter bound is \(3B\). If the pin refers to the
outer trace, include the circular perimeter at \(B\) to use
the same measure argument across the boundary jump.

The bound \(B G(p(B^-))\) is sharp for every prescribed trace
width vector. Choose its three consecutive boundary arcs and
join their endpoints by the three straight segments from a
minimizer \(z\). Each region receives the label of its boundary
arc. If \(z\) lies at an endpoint, the other two segments are
the two chords splitting the disk. If endpoints repeat, use
the single chord for two positive widths, or the pure disk for
one. The ordinary relative perimeter is exactly the sum
\(B\sum_i|\zeta_i-z|\).

## Explicit calibration and a quadratic trace allowance

Write \(b=(1,1,1)/3\) and \(q=\max_i p_i\). Then
\[
 G(p)=
 \begin{cases}
  \sqrt{3+2\sum_i\cos(2\pi(p_i-1/3))},&q\le2/3,\\
  2\bigl(\sin(\pi p_j)+\sin(\pi p_k)\bigr),&q=p_i\ge2/3,\quad
                                    \{i,j,k\}=\{1,2,3\}.
 \end{cases}                                                   \tag{RS5}
\]
To see this for distinct endpoints, their triangle angles are
the three numbers \(\pi p_i\) by the inscribed angle theorem.
The norm of the sum of the two unit legs pointing from a vertex
to the other vertices is at most one exactly when that angle is
at least \(120^\circ\). In this case the vertex minimizes the
sum of distances, by its supporting forces in (RS2), giving
the two incident chords in (RS5). In the other case no vertex
can minimize. An interior point of an edge cannot minimize
because the force from the third endpoint has nonzero inward
component. Thus the minimizing point is inside the triangle,
and its three unit legs sum to zero. They have angles \(120^\circ\)
and the cyclic order of the endpoints. By (RS2), the length is
the absolute value of the sum of the three endpoint unit
complex numbers after subtracting their respective reference
angles \(0,2\pi/3,4\pi/3\). Expanding the squared modulus gives
(RS5). Boundary cases follow by continuity, or by the chord
calculation for two distinct endpoints.

In particular \(0\le 3-G(p)\le18|p-b|^2\). For \(q\le2/3\),
use \(1-\cos t\le t^2/2\) in \(9-G^2\) and divide by
\(3+G\ge3\), giving the bound \(4\pi^2|p-b|^2/3\).
For \(q\ge2/3\), \(|p-b|^2\ge1/6\) by the label sum,
so \(3-G\le3\le18|p-b|^2\).
Consequently arbitrary fragmented boundary phases with trace
widths \(p(B^-)\) have the sharp perimeter lower bound
\(B G(p(B^-))\) and the quadratic allowance
\[
              \Lambda((0,B))\ge 3B-18B|p(B^-)-b|^2 .          \tag{RS6}
\]
With the Gaussian weight, integration by parts in (RS1)
also gives the exact pressure bound
\[
 2\pi P_\gamma(A)\ge
        \int_0^\infty R^2 e^{-R^2/2}G(p(R))\,dR                 \tag{RS7}
\]
whenever the Gaussian perimeter is finite. The boundary traces
vanish after multiplication by \(R e^{-R^2/2}\) at both ends.
The remainder in (RS1) is a positive measure, which can retain
additional width and angular information in this comparison.

## Rigidity of a balanced boundary pin

Suppose \(p(B^-)=b\) and \(\Lambda((0,B))=3B\).
Then the positive remainder \(\Lambda-D(RG(p))\) vanishes.
The Lipschitz bound in (RS4) is strict between any two distinct
width vectors. Indeed in the median-rotation argument at least
one endpoint moves through a nonzero angle, and its Euclidean
chord is strictly shorter than the arc. Therefore a jump of widths
at a positive radius has strictly positive perimeter remainder
by the singular radial flux bound. It follows that \(p\) has a
continuous representative on every compact subinterval of
\((0,B)\).

Near \(b\), (RS5) is smooth and every edge weight \(w_{ij}\)
vanishes at \(b\). In a sufficiently small convex neighborhood,
all \(|w_{ij}|<1/4\). The Lipschitz bound there is at most
\((\pi/4)\|p-q\|_1\) by integrating the edge-weight derivative
along a segment. Thus the singular perimeter vanishes on any
interval whose widths stay in this neighborhood, using the
radial singular bound and zero remainder. The widths are then
absolutely continuous on compact subintervals.

At almost every radius there, equality also requires a single
jump of each of the three pair types: if there are at least
four jumps, their constant costs in the Legendre inequality are
at least \(4\sqrt{1-1/16}>3\ge G(p)\). A connected cyclic list
with only three jumps and three occupied labels uses each pair
once. Equality in the Legendre inequality fixes the signed
velocities to \(w_{ij}(p)/\sqrt{1-w_{ij}(p)^2}\), oriented from
the clockwise cell to the counterclockwise cell. Reversing the
orientation changes both the weight and its label transfer sign.
Consequently
\[
 R p'(R)=\frac{1}{2\pi}\sum_{i<j}
           (e_i-e_j)\frac{w_{ij}(p(R))}
                           {\sqrt{1-w_{ij}(p(R))^2}} .
\]
This is a smooth ODE in \(\log R\) near \(b\) with equilibrium
\(b\). Its boundary value at \(B\) forces \(p=b\) on an outer
collar. By continuity and the same ODE uniqueness at every
positive radius, this extends inward throughout the disk.
For example, a positive infimum of radii above which \(p=b\)
would itself have width \(b\) and thus a neighborhood in the
same ODE uniqueness argument.

Now at almost every radius the angular slice has exactly
three jumps and every signed velocity is zero.
Also \(\Lambda\) has no singular part. Hence the radial
normal component on the whole interface is zero almost
everywhere. In polar coordinates this says that each label
indicator has zero distributional radial derivative off
the origin, so the angular coloring is independent of radius.
Its three arcs have widths \(b\), giving the centered
regular simplex up to rotation, relabeling and null sets.

## An obstruction to the estimate using only total switch count

The tag information in (RS3) matters. The untagged lower
functional [(PW1)](THREE_CELL_PERIMETER_WIDTH_PROJECTION.md)
can be strictly below the Gaussian simplex perimeter for
exactly balanced widths. Let \(v=(2/3,-1/3,-1/3)\), fix a
nonnegative smooth function \(\chi\) compactly supported in
\((1,2)\) with nonzero integral, and take
\[
 p_\epsilon(R)=b+v\left[\min(1,\epsilon/R)-c_\epsilon\chi(R)\right].
\]
Choose \(c_\epsilon\) to make the bracket have mean zero
against \(R e^{-R^2/2}\,dR\). Then \(c_\epsilon=O(\epsilon)\).
For small \(\epsilon>0\) the widths are valid, are pure label 1
at \(0<R\le\epsilon\), and all positive for \(R>\epsilon\).
They can be realized by consecutive arcs and are continuous
across \(R=\epsilon\).

In (PW1) take \(N=0\) on the pure disk and \(N=3\) elsewhere,
as given by this realization. The pure disk saves
\(3\epsilon/(2\pi)+O(\epsilon^3)\) in the untagged functional.
The excess outside it is at most
\[
 \frac{\pi}{6}\int_\epsilon^\infty
        R^2 |p_\epsilon'(R)|^2 e^{-R^2/2}\,dR
 \ \le\ \frac{\pi}{9}\epsilon+O(\epsilon^2).
\]
Here \(\sqrt{9+u}-3\le u/6\), \(|v|^2=2/3\),
and \(\int_\epsilon^\infty R^{-2}\,dR=1/\epsilon\).
The correction supported in \((1,2)\) costs \(O(\epsilon^2)\).
Since \(\pi/9<3/(2\pi)\), this one-dimensional functional is
strictly below the simplex perimeter. Its deficit does not
describe the perimeter of the actual partition. It shows
that a proof using projected radial derivatives needs to
retain more than the total number of angular switches.
