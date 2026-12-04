# A complete compact winner chart near correlation .90

Let \(A\) be an ordinary balanced planar partition that chooses
the winners of \(T_r1_{A_i}-\beta_i\), with centered prices.
Let \(T\) be a centered three-sector simplex in any fixed
orientation. Assume
\[
             r\in[.90,.91],\qquad
             D=\gamma_2(A\ne T)\le 3/200000 .
\]
Then the following conclusions hold.

- Every possible transfer winner in \(B_3\) has depth less
  than \(1/200\). In \(B_4\) every possible transfer winner
  has depth less than \(17/100\).
- There is exactly one active triple point in \(B_4\), within
  distance \(1/100\) of the origin. Its score map has rank two.
- The active interface in \(B_4\) consists of three analytic
  arcs from that point to the boundary, one for each pair.
  In the outgoing coordinates for that pair, away from the
  central score-coordinate chart, it is the unique binary
  normal graph on the two overlapping rectangles below.
  Each such outgoing branch crosses every circle from
  physical radius one to four exactly once.

The conclusions follow from the actual winner equations, balance,
and the stated label mismatch.

## Score and derivative estimates

Use the reference pair coordinates \((z,t)\) with \(t\ge0\)
in the reference source cell \(T_i\). Then \(z\ge-t/\sqrt3\).
Put \(a=.90\), \(b=.91\), \(\sigma_u=\sqrt{1-u^2}\),
\(D_0=3/200000\), and \(C=(1_{A_j}-1_{T_j})-(1_{A_i}-1_{T_i})\).
The positive and negative Gaussian masses of \(C\)
are each at most \(D_0\) by balance.
Write, for a squared radius \(R^2\),
\[
 B(R^2)=D_0\exp(R^2/2)/\sigma_b^2,\qquad
 M(R^2)=16D_0+B(R^2).
\]
The winner inequality implies
\(U_{ij}^T(x)\le M(R^2)\) for any actual transfer candidate
\(x\in T_i\cap B_R\) at which \(j\) is a winner.
It applies at an active pair tie as well.
This uses (BW1) and the pressure bound \(16D_0\) of (BW2).
Since each label's positive incoming mass is at most
\(D_0/2\), its raw actual score is at most its raw reference
score plus \(B(R^2)/2\).
A score winner must have raw score at least
\(1/3-32D_0/3\), by centering the prices and summing
the three adjusted scores.

For any unit direction \(n\), the completed square in the
Mehler kernel gives
\[
 |\partial_n T_r C(x)|
      \le 2 B(R^2)\bigl(|n\cdot x|+e^{-1/2}/\sigma_b\bigr).
                                                     \tag{BC4a}
\]
Indeed, with \(u=y-x/r\), the kernel is
\(\sigma_r^{-2}\exp(|x|^2/2-r^2|u|^2/(2\sigma_r^2))\).
Its derivative inserts \(n\cdot x+(r/\sigma_r^2)n\cdot u\).
The supremum of the product of \(|n\cdot u|\) with the
remaining source Gaussian is \((\sigma_r/r)e^{-1/2}\).
Finally \(\int |C|\,d\gamma_2\le2D_0\).
These estimates are uniform over the allowed rate band.

For the reference score contrast, use three lower bounds:
\[
 \begin{split}
 U_{ij}^T(z,t)&\ge
    g(t):=\tfrac12[\Phi(2at/\sigma_a)-1/2],\\
 U_{ij}^T(z,t)&\ge
    \Phi(az/\sigma_a)[2\Phi(at/\sigma_a)-1]\quad(z\ge0),\\
 U_{ij}^T(z,t)&\ge\tfrac12-2\overline\Phi(at/\sigma_a).
 \end{split}
\]
The first two use the reflected pair integral displayed
in the [balanced winner estimate](THREE_CELL_BALANCED_WINNER_DEPTH.md). The last follows from the two
halfspace descriptions of \(T_i\), with its other signed
distance nonnegative, and the opposite halfspace for
\(T_j\).

The \(B_2\) depth bound \(75D_0\) of (BW2) is below \(.005\).
In \(B_3\), the first bound rules out \(t\ge.20\).
For a proposed deeper transfer in \(B_3\setminus B_2\) the
remaining range \(t<.20\) forces \(z\ge\sqrt{4-.20^2}\)
by the cone. The second bound at \(t=.005\)
then exceeds \(M(9)\) by more than \(.00014\).
In \(B_4\setminus B_2\), for \(.17\le t\le1.2\)
the cone forces \(z\ge1.6\); its quadrant lower bound
exceeds \(M(16)\) by more than \(.0139\).
If \(t\ge1.2\), the third bound is already larger than
\(M(16)\). These prove the depth caps at actual tie points
as well as at strict winners. Similarly the first bound
proves \(t<.0012\) in \(B_1\).
In particular a reverse source in \(B_4\) cannot violate
the angular condition in (CY7). In its own coordinates
\(u\ge-v/\sqrt3\), so its competing projection is at most
\(2v/\sqrt3<.34/\sqrt3\).

## The central triple point and its three initial arcs

Use \(F(x)\) for the actual adjusted pair map with
contrasts \(1,3\) and \(2,3\), and let \(J_0\) be
the Jacobian of the corresponding reference map at zero.
It has minimum singular value at least
\((a/\sigma_a)3/(4\sqrt\pi)>.87\).
For example the reference sector centroid length is
\(\sqrt3/(2\sqrt{2\pi})\), and the two differences
of the centroid columns form an angle of \(60^\circ\).
The reference pair-map Hessian norm is at most
\(2b^2/\sigma_b^2\). In unit directions \(v,w\), each
contrast inserts the conditional Gaussian multiplier
\(Z\cdot v\,Z\cdot w-v\cdot w\), of squared expectation
at most two. The two contrast coordinates together cost
the stated factor two.

On \(B_{.01}\), (BC4a) and this Hessian bound give
\(\|I-J_0^{-1}DF\|<.12\).
The displacement of \(x\mapsto x-J_0^{-1}F(x)\) at zero,
using \(M(0)\), is below \(.00054\).
The map contracts the closed ball into its interior.
Its fixed point is the unique zero of \(F\) there,
and \(DF\) has rank two on the whole ball.
These equalities mean exactly that all three adjusted
scores coincide, so the point is an active triple.

The same estimates give the initial three active arcs.
Put \(H=J_0^{-1}F\). On the boundary of \(B_c\),
\(c=.01\), one has \(|H(x)-x|<(.12+.00054/c)c\)
and \(\|[DH(x)]^{-\mathsf T}-I\|<.12/(1-.12)\).
Consequently
\(\langle H(x),[DH(x)]^{-\mathsf T}x\rangle>0\).
The map is injective on the closed ball by its uniform
derivative error from the identity. Its image has
smooth boundary, contains zero in its interior, and
meets each ray from zero exactly once at the boundary:
the displayed inequality gives a strictly outward
crossing on each such ray, so a ray cannot re-enter.
Thus its intersection with each ray is an interval.
In the original two-score coordinates the active ties
are three straight rays from zero, by comparing the
three scores. Their preimages are exactly three analytic
arcs from the triple to the boundary of the ball.

There are no other triples in \(B_4\). For
\(.01\le |x|\le1\), a reference winner has depth at least
\(\sqrt3|x|/2\) toward one of its two competitors.
The reference gap toward that competitor exceeds \(M(1)\).
For \(1\le |x|\le4\), choose a spectator axis
\(\tau_k\) with \(\tau_k\cdot x\ge |x|/2\), possible
because the three axes are evenly spaced.
The reference spectator sector lies in
\(\{\tau_k\cdot y\le0\}\).
Its raw candidate score is therefore at most
\(\overline\Phi(a/(2\sigma_a))+B(16)/2<.29\),
below the own-score floor.

## Continuation and coverage of the outer arcs

Use the narrow rectangles \(.008\le z\le1\),
\(|t|\le.0012\). Both endpoints of each normal
segment have their indicated pair winners: at
\(t=\pm.0012\) the second reflected bound beats \(M(1+.0012^2)\).
The spectator is excluded throughout, because the depth
of the reference label toward the spectator is at least
\(\sqrt3(.008)/2-.0012/2\). Its first reflected lower
bound again exceeds \(M(1+.0012^2)\).
The reference normal derivative is at least
\((a/\sigma_a)\phi(b(.0012)/\sigma_b)\).
To see this in the reflected integral, the normal
derivative integrand is nonnegative when
\(r|t|/\sigma_r\le1\): writing it as a positive
factor times \(u\cosh(v)-r|t|\sinh(v)\), where
\(v=u r|t|/\sigma_r^2\), use \(\tanh(v)\le v\).
The tangential spectator factor in the integral is
at least \(1/2\). Dropping it to this lower bound gives
the stated derivative. Subtracting (BC4a) leaves a normal
derivative above \(.82\).
Thus the pair tie is a unique analytic height on the
narrow rectangle. At \(z=.008\) this graph lies inside
the central score-coordinate ball and must connect to
its corresponding pair arc.

Next use the wide rectangles \(.98\le z\le4\),
\(|t|\le.35\). The reference spectator score is bounded
by \(\overline\Phi(a(.98)/\sigma_a)\), because its entire
reference cell has \(z\le0\).
Adding \(B(16+.35^2)/2\) leaves it below the own-score
floor. For the reference contrast compare to the binary
halfplane contrast in these coordinates. Their integrands
differ by at most one, supported in \(z\le0\), so the
reference derivative at depth at most \(h\) is at least
\[
  \frac{2a}{\sigma_a}\phi(bh/\sigma_b)
       -\frac{2b\phi(0)}{\sigma_b}
                            \overline\Phi(a(.98)/\sigma_a).
\]
Subtracting (BC4a) leaves a derivative above \(.18\)
throughout the wide rectangle, and above \(.57\) on
\(|t|\le.20\). At \(t=\pm.20\) the reflected endpoint
margin exceeds \(.047\). Thus the tie is unique on
the whole wide rectangle and has height strictly
between \(-.20\) and \(.20\). These graphs agree on
the overlapping tangents of the narrow rectangles.

Every active pair tie outside the central ball in
\(B_4\) is accounted for. If neither tied label were
a reference winner, one of the two would be a
competitor at depth at least \(\sqrt3 |x|/2\).
For \(.01\le |x|\le1\) its reference gap exceeds
\(M(1)\), and for \(1\le |x|\le4\) its own raw
reference score is at most
\(\overline\Phi(a\sqrt3/(2\sigma_a))\).
Adding \(B(16)/2\) still leaves it below the own-score
floor. Thus the active pair includes a reference winner.
In \(B_1\setminus B_{.01}\), the depth cap \(.0012\)
and the source cone imply \(z>.008\).
In \(B_4\setminus B_1\), the depth cap \(.17\)
and the cone imply \(z\ge\sqrt{1-.17^2}>.98\).
The tie therefore lies in the relevant pair rectangle.

Finally, on these binary graphs \(z+h(z)h'(z)>0\).
To verify it, the reference tangent derivative is at most
\(b^2|t|/(\pi\sigma_b^2)\), by differentiating the
tangential factor in the reflected integral and bounding
its remaining normal integral by \(2\Phi(r|t|/\sigma_r)-1\).
For the perturbed part use (BC4a) in the tangent direction.
Divide by the established positive normal derivative
to bound \(|h'|\). The checker verifies
\(|h h'|<.008,.98,2\), respectively on the narrow
rectangle, the wide portion \(z\le2\), and the
wide portion \(z\ge2\). Thus each outgoing graph has
increasing radial distance on these ranges and crosses
\(B_4\)'s boundary just once. The rest of the disk has
unique score winners off these three arcs.

## Scope of the geometric bridge

On the STP1 remaining branch, every thick transfer
is now outside \(B_3\). Any failure of the CY7 depth
or reverse angular cap occurs outside \(B_4\).
The binary graphs exist throughout the intermediate
collar but their signed displacements there are not
fixed by regularity alone. For example, in the
two-label problem the halfplane graph \(t=c z\)
has exact zero-price Gaussian winner equations at
every positive rate and balanced masses. Relative
to the fixed reference line \(t=0\) it has transfers
of the same sign at every \(z>0\) if \(c\ne0\).
This example satisfies the isolated binary equation.
In the aligned three-label problem the three source fields
and the centroid moment must describe a single partition.

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_compact_winner_chart.py
~~~

[Directed checker](check_three_cell_compact_winner_chart.py)
· [Winner pressure and depth](THREE_CELL_BALANCED_WINNER_DEPTH.md)
· [Exact kernel local chart](THREE_CELL_EXACT_KERNEL_CORE_PILOT.md)
· [Cyclic source comparison](THREE_CELL_CYCLIC_SOURCE_RIGIDITY.md)
