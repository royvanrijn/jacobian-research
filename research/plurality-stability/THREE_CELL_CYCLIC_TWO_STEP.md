# A signed two-step comparison with the three labels in cyclic order

Use the same ordinary planar coloring \(A\) throughout. Let
\(N_A(t)=1-S_{\cos t}(A)\), \(0<t<\pi/4\), \(r=\cos t\),
\(h=\sin t\), and use three observations
\[
        X_0=rX-hZ,\quad X_1=X,\quad X_2=rX+hZ
\]
for independent standard planar Gaussians \(X,Z\). Label the
reference tripod \(T\) counterclockwise by \(0,1,2\) modulo three.
Write \(c(i,j)=1\) if \(j=i+1\), \(-1\) if \(j=i-1\), and zero
on the diagonal. Set \(a_j=A(X_j)\) and
\[
 q_A=\tfrac13\big[c(a_0,a_1)+c(a_1,a_2)+c(a_2,a_0)\big],
 \qquad
 R_A=\Pr(a_0=a_2\ne a_1).
\]
Thus \(q_A\) vanishes unless all three labels are different,
and then it is the orientation of their order.

## An all-rate test in two-point functions

For every measurable \(\omega=\omega(X,Z)\) with
\(|\omega|\le1\), put \(Q_\omega(A)=\mathbb E[\omega q_A]\).
When the rule for \(\omega\) is fixed independently of \(A\),
this is an explicit sum of three two-point integrals. In each
summand recover \(X,Z\) by inverting the two corresponding
observation equations. No independent assignment on any of
the three pairs is allowed.

Counting on the three positions gives the exact identity
\[
 \begin{split}
  2[N_A(t)-N_T(t)]
    &= N_A(2t)+Q_\omega(A)-2N_T(t) + B_\omega(A),\\
  B_\omega(A)&=2R_A+\mathbb E\big[|q_A|-\omega q_A\big]\ge0 .
 \end{split}                                                     \tag{CY1}
\]
It follows from [zero-return rigidity](THREE_CELL_ANCHORED_ROTATION_TRIPLES.md#rigidity-of-a-zero-two-step-return)
that the remainder is **strictly** positive for any balanced
nonsimplex. In particular a sufficient test on the single
[minimum-ratio witness RR8](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests)
is to find a rule with
\[
             N_A(2t)+Q_\omega(A)\ge2N_T(t).                      \tag{CY2}
\]
Here \(t\) is the witness angle. This uses the doubled value
of the very same assignment and requires no proved interval
there. The angle restriction follows from [WR1](THREE_CELL_WORST_RATIO_EXCLUSION.md).
The contradiction still follows if the right side is replaced by
\(2\bar\alpha N_T(t)\) with any known upper bound \(\bar\alpha\)
on the minimum ratio.

The simplest orientation is \(\omega=\operatorname{sgn}\det(X,Z)\).
For \(T\), the observation directions follow a monotone arc of
length below \(\pi\), since the columns \(X,Z\) map a circular
arc of length \(2t<\pi\) into an open half-plane. Its order is
the sign of the determinant. Thus \(B_\omega(T)=0\).
For \(0<u<\pi\), define
\[
 C_A(u)=\mathbb E[\operatorname{sgn}\det(X,Y)\,c(A(X),A(Y))],
 \qquad Y=X\cos u+Z\sin u .
\]
Then \(3Q_\omega(A)=2C_A(t)-C_A(2t)\) for this rule. More
generally \(D_A(u)=N_A(u)-C_A(u)/3\) is subadditive on
positive angles with sum less than \(\pi\), and
\[
                         D_T(u)=u/\pi .                          \tag{CY3}
\]
Indeed the cost per pair is \(2/3\) times the directed label
increment in \(\{0,1,2\}\) in the orientation of the orbit.
The increments add modulo three along the Gaussian rotation,
which gives subadditivity. For \(T\) there are at most two
ray crossings in any such arc. The increment counts them
exactly. Over a full parameter turn there are three crossings.
The parameter origin is uniform by Gaussian rotation
invariance. This proves (CY3), including for unequal steps.

## Even the best single orientation per ellipse loses at first order

Let \(H=XX^\top+ZZ^\top\). Allow **any** rule
\(\omega=\operatorname{sgn}\det(X,Z)\,\xi(H)\), where
\(|\xi|\le1\). This allows inspection of the entire coloring
on each ellipse before choosing its orientation. Even adding
the exact \(2R_A\) to the left side of (CY2), these tests fail
on ordinary balanced competitors arbitrarily close to \(T\)
at **every fixed** \(0<t<\pi/4\).

To see this, for small \(\delta>0\) subtract one modulo three
from the reference labels in the annulus
\(.44\delta<|x|<.50\delta\), obtaining \(A_\delta\).
All circular widths are unchanged. At the fixed rate,
\[
                 0\le N_{A_\delta}(t)-N_T(t)=O_t(\delta^3).
                                                                    \tag{CY4}
\]
The lower bound follows by [radial untwisting](THREE_CELL_RADIAL_UNTWISTING.md#alignment-on-a-pair-of-circles)
since the three arcs on every circle have equal widths. For the upper bound expand
against \(T\). The quadratic term in the stability of the
indicator difference is nonnegative, and the linear score
gaps of the smooth simplex scores vanish at the origin and
are \(O_t(\delta)\) in the annulus.

Conditional on \(H\), the observation path is a uniform phase
and either orientation on the ellipse. Parametrize in the
positive direction by
\[
 Y(s)=L v\cos s+b Jv\sin s ,
\]
where \(L>b>0\) and \(J\) is the positive quarter turn.
The relevant quantity is
\(q_A\operatorname{sgn}\det(X,Z)\), whose conditional law
is the order on \((Y(s-t),Y(s),Y(s+t))\) for uniform \(s\).
Reversing the orbit swaps the endpoints and cancels the
determinant sign. Write \(p_\pm(H)\) for the conditional
probabilities of orders \(+1,-1\).
Even the optimized discarded term is
\[
 \inf_\xi\mathbb E[|q_A|-\omega q_A]
                    =2\mathbb E\min(p_+(H),p_-(H)).             \tag{CY5}
\]

Take label zero centered on angle zero. Use ellipses with
\(1<L<2,\ .46\delta<b<.48\delta\) and major axis at angle
between \(14^\circ\) and \(16^\circ\). Their probability is
at least a fixed positive multiple of \(\delta\). Indeed
the matrix with Gaussian columns has positive density on
compact sets. In the two rotation angles and two singular
values the Jacobian on the positive determinant sheet is
\(L^2-b^2\) in absolute value, as seen by differentiating
the two rotations of the diagonal matrix at identity.
Restrict to an injective angular chart of fixed size.

* Near \(s=\pi/2\) choose \(.25\delta<L\cos s<.26\delta\).
  The radius exceeds \(.50\delta\) for small \(\delta\), and
  the direction is strictly in sector one. The endpoints
  approach directions \(v,-v\) uniformly, with labels zero
  and two. The order is positive.
* Near \(s=3\pi/2\) choose \(|L\cos s|<.01\delta\).
  The radius is inside the changed annulus. The direction is
  strictly in sector two, so the new middle label is one.
  The endpoints approach directions \(-v,v\), with labels
  two and zero. The order is negative.

Each phase set has probability bounded below by a positive
multiple of \(\delta\), uniformly on the selected ellipses
for sufficiently small \(\delta\) at fixed \(t\). Hence (CY5)
is \(\Omega_t(\delta^2)\). By (CY1) and (CY4) even the best
single orientation with the returns restored has a negative
margin of magnitude at least \(\delta^2\). The obstruction is
cancellation of opposite orders on the **same** ellipse.
It is an obstruction to an unrestricted test, with no
stationarity or maximizing claim for \(A_\delta\).

## A position-dependent orientation at the scale of score regret

There is a rule that avoids this order loss, including on
arbitrarily fragmented assignments. Use the three linear
simplex scores with unit pair distances between their gradients.
Let \(b_j\) be the highest minus second highest linear score
at \(X_j\), and \(\Delta_j\) the highest minus the score of
\(a_j\). Pick the two positions with **largest** \(b_j\),
breaking ties by index. Keep their reference labels and
complete to a distinct triple when possible. Use its order for
\(\omega_*\), taking \(+1\) if the two retained labels agree.
This rule depends only on the observation coordinates and the
reference. It gives \(B_{\omega_*}(T)=0\).

For every planar assignment and \(r\ge .899\),
\[
 \begin{split}
 B_{\omega_*}(A)
 &\le 6
     \mathbb E\min(1,10\Delta_1/h)
 \le 400 L_r(A;T),\\
 L_r(A;T)&=\mathbb E[(T_r1_{T(X)})(X)-(T_r1_{A(X)})(X)] .
 \end{split}                                                       \tag{CY6}
\]
Here \(1_i\) in the score notation means \(1_{T_i}\).

In fact on a lost distinct triple one of the retained positions
\(j\) disagrees with \(T\), and another position \(k\) has
\(b_k\le b_j\le\Delta_j\). The same conclusion with
\(b_k\le2\Delta_j\) holds on a return. If there are two or
more changes, take the largest changed margin. With one
changed middle label the endpoints have common reference label
\(i\), and the actual middle label is some \(l\ne i\).
The \(i,l\) linear gaps at the endpoints are nonnegative and
sum to \(2r\Delta_1\). With one changed endpoint \(j\), the
other endpoint has the new label \(i\) while the reference
middle label is \(l\ne i\). The \(l,i\) gap at \(X_j\) is at
least \(2r b_1\), and is bounded above by \(\Delta_j\).
No return is possible without a change.

Conditional on \(X_j\), each \(X_k\) for \(k\ne j\) has
scalar conditional standard deviation \(h\) or \(2rh\),
both at least \(h\). The event \(b_k\le2\Delta_j\) is
contained in three strips about unit-normal lines. Its
conditional probability is at most \(12\phi(0)\Delta_j/h\).
Union over the two other positions and then sum over \(j\),
with cost at most two per event. This proves the first bound.

For the second, put \(q=r\Delta_1/h\). At a disagreement,
use normal and tangential coordinates of the reference ray
between the winning and assigned labels. Its conditional
normal mean in noise units equals \(q\), and its tangential
mean \(s\) is at least \(-q/\sqrt3\) by membership in the
winning sector. Reflection across the ray gives the score gap
\[
 \int_0^\infty[\phi(u-q)-\phi(u+q)]\,\Phi(s+u/\sqrt3)\,du
 \ \ge\ \tfrac12[\Phi(2q)-1/2]\ge .2\min(q,1).
\]
Restrict to \(u\ge q\), then use concavity of \(\Phi\) on
the positive axis. This proves (CY6).
Here \(24\phi(0)<10\) and \(60/(.2\cdot .899)<400\).
In particular on the annulus example the **whole** discarded
term is \(O_t(\delta^3)\). The constant in (CY6) controls the size of the loss.
The sign of (CY2) is undetermined. Proving (CY2) for actual worst witnesses
or finding a different way to pay the residual remains open.
