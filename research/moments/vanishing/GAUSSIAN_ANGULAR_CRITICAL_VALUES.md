# Angular critical values and Gaussian moments

Take a circular pair \(W,Z\) and an independent standard Gaussian
\(Y\), with \(E[W^iZ^jY^k]=[i=j]i!E[Y^k]\). Give \(W,Z,Y\)
weights \(0,2,1\). Suppose the entire part of highest weight of
a complex polynomial \(P\) is
\[
           Z^jY^k C(W),\qquad j\ge1,\quad k\in\{0,1\}.
\]
All lower weights are allowed. Assume
\[
          \operatorname{ord}_0 C< j<\deg C,\qquad
          F(x)=C(x)/x^j .
\]
Thus \(F\) has poles at both ends of the punctured plane. By a
critical point below we mean a point of \(\mathbb C^*\) with
\(F'=0,\ F\ne0\). Its local degree is the vanishing order of
\(F-F(s)\) at the point \(s\).

**Theorem AC.** Infinitely many positive moments \(E[P^m]\) are
nonzero if either of the following holds.

1. Every critical point has local degree two or three, and
   the values at distinct critical points are distinct, even
   up to sign when \(k=1\).
2. The polynomial \(C\) has at most two distinct nonzero roots,
   with arbitrary multiplicities.

For the first test it suffices to check only points where the two
pole components touch at the separating level defined below.
The second test includes collisions of critical values. For example
it applies to \(Z^2Y(W-c)^6(W-b)\) for any nonzero \(b,c\).
There is no bound on the ordinary degree of the lower weights.

We replace the circular path of integration by a contour through
the critical points that separate the two poles. The radial variables
still have strict quadratic maxima. For distinct frequencies we
can separate exponentially small errors on the integers, even
at a cubic critical point. For coincident frequencies in the
two-root case, the orientation of the contour determines a sign
that would be lost by squaring the local amplitudes.

## The separating level

Let \(L\) be the supremum of \(v>0\) for which \(0,\infty\)
belong to the same component of \(\{|F|>v\}\) on the sphere.
It is positive by a path avoiding the zeros, and finite by a circle
separating the poles. Every component contains a pole by the maximum
modulus principle. At \(L\) the poles are in different open
components, since otherwise a compact path there would work at a
higher level. Their closures meet. In fact \(\{|F|\ge L\}\) is
the decreasing intersection of compact connected sets
\(\{|F|\ge v\}\) as \(v\) increases to \(L\), and these closed
superlevel sets are the closures of the open ones by the open
mapping theorem. A common point must be critical, since a regular
boundary arc has just one superlevel side.

There is a compact oriented cycle \(\Gamma\) in \(\mathbb C^*\)
of winding one around zero with \(|F|<L\) except at the contacts.
Here and below we assume the contacts have local degrees two or
three. To construct the cycle, orient the boundary of the component
containing zero with that component on the left. The level set
consists of finitely many analytic arcs and circles, as is seen by
lifting the circle of radius \(L\) cut at the critical values.
Near a critical point of local degree \(r\), take a holomorphic
coordinate \(z\) centered there with
\[
                    F(x)=F(s)e^{-z^r}.
\]
This follows by taking a local root of the logarithm with a minus
sign. The \(r\) superlevel sectors alternate with \(r\) sublevel
sectors. Take the two boundary arcs of each superlevel sector
belonging to the zero component. This prescription gives winding
one, by first deleting small disks about the vertices, taking
the oriented boundary and then replacing the arcs within those
disks by paths through the vertices. No disk contains a pole.

Push the regular arcs slightly into the sublevel side. Within each
vertex disk route the two sides of each selected sector along the
central rays of its neighboring sublevel sectors, joining to the
pushed arcs inside these sectors. Such replacements preserve the
winding. Oppositely traversed copies of a ray cancel. If all or
none of the sectors are selected nothing survives at the vertex.
At a contact a nonempty proper subset is selected. For \(r=2,3\)
it is one cyclic interval, leaving precisely one incoming and one
outgoing ray
\[
         z=\omega^l v,\qquad \omega=e^{2\pi i/r},\quad v\ge0
\]
with different indices. Away from the short ray pairs the remaining
compact arcs have a strict gap in modulus. If \(F\) is real, the
boundary orientation is reversed by conjugation. At conjugate
contacts one may make the modifications conjugate with reversed
orientations.

## From moments to local integrals

Put \(N=2j+k,\ q=m^{-1/2}\). In the \(m\)-th moment set
\(WZ=m u,\ Y=\sqrt m\,t\). We may set \(W=x,\ Z=m u/x\)
and use the cycle above to extract the angular constant term.
Indeed \(WZ\) has exponential density on the positive half-line
in the real Gaussian integral, and the angular integral extracts
a Laurent coefficient for each \(u,t\). Equivalently this follows
term by term from the displayed Wick rule. After division by
\(m^{Nm/2+3/2}/\sqrt{2\pi}\) the moment equals
\[
 \int_0^\infty\int_{\mathbb R}\int_\Gamma
 G(q,u,t,x)^m\,\frac{dx}{2\pi i x}\,dt\,du ,
 \quad
 G=e^{-u-t^2/2}\left[u^jt^k F(x)+
 \sum_{2b+c<N}d_{abc}q^{N-2b-c}x^{a-b}u^b t^c\right] ,
\]
where the lower coefficients multiply \(W^aZ^bY^c\).

At \(q=0\) the absolute maximum \(M=e^{-j-k/2} j^j L\)
occurs exactly at \(u=j\), at \(t_0=0\) for \(k=0\) or
\(t_0=\pm1\) for \(k=1\), and at the contacts \(s\).
Off small boxes there is a uniform strict gap for small \(q\).
On the tails a fixed polynomial in \(u,|t|\) times the Gaussian
and exponential factors gives an integrable majorant tending
to zero uniformly in \(x\). Bounding one factor by this majorant
and the other \(m-1\) by the strict maximum suffices there.

At each box set \(\beta=t_0^k F(s)/L\), taking \(t^0=1\).
Use increasing real analytic coordinates \(a,b\) in \(u,t\)
centered at the maximum. Taking signed square roots of the
negative normalized radial logarithms gives exactly
\[
  \log\frac{G}{M\beta}
    =-a^2-b^2-z^r+qB(a,b,z)+q^2D(q,a,b,z).                      \tag{1}
\]
Indeed the respective second derivatives at the maxima are
\(-1/j,-(1+k)\). The logarithm is chosen zero at the center
for \(q=0\). All functions extend holomorphically to a fixed
neighborhood of the closed small box. Use fixed symmetric
intervals in \(a,b\) and the two short rays of equal length in
\(z\). Write \(I(q)\) for the integral of
\[
 H(a,b,z)\exp\left(-\frac{a^2+b^2+z^r}{q^2}
                   +\frac{B(a,b,z)}{q}+D(q,a,b,z)\right)
                   \,da\,db\,dz ,                               \tag{2}
\]
where \(H\) includes the Jacobians and \(1/(2\pi i x)\), and is
nonzero at the origin. Eventual vanishing implies, for all
sufficiently large integers \(m\) and some \(c>0\),
\[
                \sum_{\rm boxes}\beta^m I(m^{-1/2})
                       = O(e^{-cm}).                            \tag{3}
\]

## Separating the frequencies on integer orders

**Lemma AS.** Let \(\beta_i\) be finitely many distinct unit
complex numbers. Suppose \(f_i\) are holomorphic on disks
\(|w-n|\le\rho n\) about all sufficiently large integers \(n\),
with uniform bounds \(\exp(o(n))\) there. If
\(\sum_i\beta_i^n f_i(n)=O(e^{-cn})\) for \(c>0\), then each
\(f_i\) is \(O(e^{-c'n})\) on \(|w-n|\le\delta n\) for some
\(c',\delta>0\).

Fix a target \(i\), let \(d\) count the frequencies and take a
positive integer \(h\) and complex \(|y|\le h\). There is a
polynomial \(T(X)=\sum p_l X^l\) of degree at most \(dh\)
whose jets through order \(h-1\) vanish at the other frequencies
and agree at \(\beta_i\) with \((X/\beta_i)^y\), using the
logarithm vanishing there. Set
\[
 A(X)=\prod_{j\ne i}\frac{X-\beta_j}{\beta_i-\beta_j}.
\]
Multiply \(A^h\)
by the Taylor polynomial through order \(h-1\) of
\((X/\beta_i)^y A^{-h}\) at \(\beta_i\).
On a fixed sufficiently small circle the Taylor input has modulus
at most \(C^h\). Cauchy's estimate and the binomial theorem give
\(\sum |p_l|\le C_1^h\) with constants independent of \(h,y\).
Applying \((X\partial_X)^v\) gives
\[
       \sum_l p_l\beta_j^l l^v=[j=i] y^v,\qquad 0\le v<h .
\]

Combine the identities at \(n+l\) with weights \(p_l\).
Taylor expansion of \(f_j(n+l)\) about \(n\) leaves precisely
\(\beta_i^n\) times the Taylor polynomial of \(f_i(n+y)\).
For \(dh\le\rho n/2\) every omitted tail, including the one at
\(y\), is bounded by \(2\exp(o(n))(dh/(\rho n))^h\).
Thus the bound for \(|f_i(n+y)|\) is
\[
 O(C_1^h e^{-cn})+
 O\left((1+C_1^h)\exp(o(n))(dh/(\rho n))^h\right).
\]
Choose \(h=\lfloor\epsilon n\rfloor\) with a fixed sufficiently
small \(\epsilon>0\). Both terms decay exponentially in \(n\).
This proves AS.

Apply AS to (3), grouping identical \(\beta\)'s. The functions
\(I(w^{-1/2})\) use the positive branch at \(n\). On disks of
relative radius \(1/4\) the first exponent in (2) has nonpositive
real part and the remaining terms cost at most \(O(\sqrt n)\)
in the exponent. Thus if a frequency occurs just once, its
individual integral is exponentially small on these smaller disks.

## A single contact at one frequency

**Lemma AL.** No individual integral (2) with the stated ray pair
and \(r=2,3\) satisfies the conclusion of AS for \(f(w)=I(w^{-1/2})\).

For \(r=2\), the two rays form a line with one of its orientations.
Set \((a,b,z)=q(A,B_1,Z_1)\) for \(q>0\). After removing
\(q^3 e^{B(0)/q}\), dominated convergence gives, up to orientation,
\[
   \pi^{3/2} H(0)\exp\left(D(0)+
      (B_a(0)^2+B_b(0)^2+B_z(0)^2)/4\right)\ne0.               \tag{4}
\]
The bound is Gaussian times an exponential linear in the norm.
Here \(D(0)\) means evaluation at all arguments zero. The Gaussian
identity for complex linear terms follows from its real version
by holomorphy.

For \(r=3\) and \(B_z(0)=0\), use \(z=q^{2/3}\omega^l s\)
on each ray, \(s\ge0\), and the same radial scaling.
After removing \(q^{2+2/3}e^{B(0)/q}\), the two radial Gaussian
integrals and the nonzero constant \(H(0)e^{D(0)}\) multiply
\[
            (\omega^{l_{\rm out}}-\omega^{l_{\rm in}})
                        \int_0^\infty e^{-s^3}\,ds\ne0 .
\]
Indeed the change in \(B/q\) is bounded by
\(C(|A|+|B_1|+q^{1/3}s^2)\). Neither limit permits exponential
decay in \(1/q^2\).

Now let \(r=3,\ \gamma=B_z(0)\ne0\). We explain the rotation
used to handle arbitrary complex \(\gamma\). The argument uses
the disk propagation of [MR](GAUSSIAN_WEIGHTED_RADIAL_CONTOURS.md#removing-the-first-constants)
at scale \(1/|q|^2\). Put \(\tau=n^{-1/2}\). The asserted
smallness would give \(O(e^{-c/\tau^2})\) on a fixed disk about
\(v=1\) for \(q=\tau v\), since \(w=n/v^2\).
At a fixed angle \(\theta\) rotate the two intervals by
\(e^{i\theta}\) and both rays by \(e^{2i\theta/3}\). Use these
fixed paths for \(v\) in a small disk about \(e^{i\theta}\).
The integral is holomorphic there, bounded by \(O(e^{C/\tau})\),
since the real part from the unperturbed terms is at most
\(-c_0(|a|^2+|b|^2+|z|^3)/\tau^2\). Changing the angle of the
paths slightly on an overlap costs \(O(e^{-c_1/\tau^2})\).
Indeed deform one variable at a time. On its endpoint arcs
one modulus is fixed away from zero and all leading terms still
decay. The paths stay in the holomorphic coordinate neighborhood.

Choose a fixed small radius \(d>0\) so disks of radius \(4d\)
admit these estimates and the initial disk of radius \(d\) has
the negative exponential bound. The three-circles inequality
at radii \(d,2d,4d\) preserves a strictly negative multiple of
\(1/\tau^2\) in the logarithmic bound at \(2d\). Move the center
along the unit circle by less than \(d\), reset the paths and
repeat. Finitely many steps give exponential smallness for the
rotated integral at any chosen real angle, following the ray
labels continuously even through full turns.

Choose \(\theta\) such that
\(\gamma e^{-i\theta/3}\omega^{l_{\rm out}}=|\gamma|\).
Set \(q=\tau e^{i\theta}\) and
\[
      a=q A,\qquad b=q B_1,\qquad
      z=e^{2i\theta/3}\omega^l\tau^{1/2}s .
\]
After extracting \(e^{B(0)/q}\), the exponent on each ray is
\[
 -A^2-B_1^2+\tau^{-1/2}
       (-s^3+\gamma e^{-i\theta/3}\omega^l s)+R ,
 \qquad |R|\le C(1+|A|+|B_1|+s^2).
\]
On bounded sets \(R\) tends to
\[
 B_a(0)A+B_b(0)B_1+D(0)+
              \tfrac12 B_{zz}(0)e^{i\theta/3}\omega^{2l}s^2 .
\]
The incoming ray has nonpositive real linear term in \(s\).
The outgoing ray has a unique positive maximum of
\(p(s)=-s^3+|\gamma|s\) at \(s_0=\sqrt{|\gamma|/3}\).
For large \(s\) the negative cubic absorbs \(Cs^2\) with
a uniform integrable tail. On bounded intervals away from
this maximum there is a strict gap. Near \(s_0\) put
\(s=s_0+\tau^{1/4}w\). The normalized limit in this variable
is \(e^{-3s_0 w^2}\), with a Gaussian majorant by strict local
concavity. The radial bound is also integrable uniformly.
Dividing by
\[
 q^2 e^{2i\theta/3}\omega^{l_{\rm out}}\tau^{3/4}
            \exp(B(0)/q+\tau^{-1/2}p(s_0))
\]
therefore gives a nonzero limit, the product of \(H(0)\),
the three Gaussian integrals and the exponential of the constant
part of the limiting \(R\) at \(s_0\). This contradicts the
rotated bound and proves AL.

There is at least one contact. Under the first test of AC every
frequency occurs once, so AS and AL finish that case. In fact
one frequency occurring once suffices when all contacts have
local degrees two or three.

## Coincident frequencies with at most two nonzero roots

For the second test, scalar multiplication and \(W\mapsto cW\),
\(Z\mapsto Z/c\) allow the normalizations
\[
   F(x)=x^{-a}(x-1)^m,\quad\text{or}\quad
   F(x)=x^{-a}(x-1)^m(x-b)^l,\qquad b\ne0,1 .
\]
Here \(a=j-\operatorname{ord}_0 C>0\) and the numerator degree
exceeds \(a\). The exponent \(m\) now denotes a multiplicity.
If eventual vanishing is possible, we may assume all coefficients
are algebraic. Impose all sufficiently late moment equations
on the normalized family, inverting \(b(b-1)\) in the two-root
case. The given solution makes the ideal proper over
\(\overline{\mathbb Q}\). The weak Nullstellensatz gives an
algebraic solution with the same multiplicities and weight
restriction. No condition on the positions of the critical
points has to survive this step.

One root gives a single simple critical point from
\(xF'/F=-a+m x/(x-1)\). For two roots put \(d=m+l-a>0\).
Then
\[
 U(x)=xF'(x)/F(x)=\frac{g(x)}{(x-1)(x-b)},\qquad
 g(x)=d x^2+[(a-l)+(a-m)b]x-a b .
\]
The quadratic is nonzero at \(0,1,b\). A double root gives a
single contact of local degree three, covered by the first
test. It remains to handle two distinct simple critical points
\(s,t\).

At a simple contact choose the sign of \(z\) so that its real
segment is traversed increasingly. Put
\[
          A_s=\frac{1}{i s}\frac{dx}{dz}(0),\qquad
          \kappa_s=sU'(s),\qquad A_s^2=2/\kappa_s .             \tag{5}
\]
The last formula follows from \(\log(F/F(s))=-z^2\).
We claim \(A_s+A_t\ne0\) whenever both are contacts.
Cancellation requires \(\kappa_s=\kappa_t\). Since
\(g'(s)=-g'(t)\), this implies
\[
             (1+b/(st))(s+t)=2(1+b).
\]
Substitute \(st=-ab/d,\ s+t=((l-a)+(m-a)b)/d\). We obtain
\[
              b=-\frac{a m+d l}{a l+d m}<0 .
\]
For such real \(b\), if both points are real then \(st>0\)
and \(g(1)=m(1-b)>0,\ g(b)=lb(b-1)>0\). Neither \(1\) nor
\(b\) lies between the roots. Thus \(s,t\) have the same sign,
the two denominators have the same sign and the curvatures have
opposite signs, a contradiction.

Otherwise they are conjugate. Partial fractions of \(1/(xU(x))\)
at \(0,s,t,\infty\) give
\[
              1/\kappa_s+1/\kappa_t=1/d+1/a>0 .
\]
Equal curvatures therefore give real nonzero amplitudes in (5).
Reversal of orientation under conjugation means the increasing
coordinate at \(t\) is the negative conjugate of the one at
\(s\). The minus sign cancels conjugation of \(i\) in (5), so
\(A_t=\overline{A_s}=A_s\). This proves the claim.

Finally take any frequency group in (3). There are at most two
boxes in it, since opposite radial maxima for \(k=1\) have
opposite frequencies at a fixed contact. By AS their sum is
exponentially small in \(q^{-2}\) on \(q=n^{-1/2}\). By (4)
each term has the form
\[
     K q^3 e^{u_i/q}( A_i e^{v_i}+o(1)),\qquad
 K>0,\quad u_i,v_i,A_i\in\overline{\mathbb Q},\quad A_i\ne0 .
\]
Indeed \(K\) collects the common radial Jacobians, \(1/(2\pi)\)
and the Gaussian factor. The Taylor coefficients in (1) are
algebraic after dividing out the center value, since the
coordinate changes use algebraic centers and square roots of
units with algebraic Taylor coefficients. In particular
\(u_i=B(0)\) and \(v_i\) is the exponent in (4).

Retain the maximal real part of \(u_i\). For identical \(u_i\)
the combined leading coefficient is nonzero. Distinct \(v_i\)
give this by [Lindemann–Weierstrass](https://isa-afp.org/entries/Hermite_Lindemann.html),
and equal \(v_i\) give it by the orientation claim. For distinct
imaginary parts the phases have vanishing cross averages, since
\[
 X^{-1}\sum_{X\le n<2X} e^{i\lambda\sqrt n}=O_\lambda(X^{-1/2})
              \qquad(\lambda\in\mathbb R\setminus\{0\}).
\]
Comparison with the integral costs \(O_\lambda(\sqrt X)\) before
division, by integrating the absolute derivative. Substitution
of \(\sqrt x\) and integration by parts give the same integral
bound. After dividing out the common scale, the limiting mean
square is consequently positive. This contradicts (3) after
frequency separation and proves AC.

The analytic argument concerns infinitely many nonzero moments.
It gives no universal cutoff for the first nonzero one.

## A neutral leading term

Here is a version of the contour argument where the leading
angular dependence appears only after taking a radial critical
value. Use \(q=m^{-1/2}\) as before. Substitute \(x=q^\alpha X\)
in the moment integral with rational \(\alpha\), removing the
common power of \(q\) so all exponents of \(q\) are nonnegative.
Write \(G\) for the resulting factor, including \(e^{-u-t^2/2}\).
Suppose the unique term at exponent zero gives
\[
 G(0,u,t,X)=c e^{-u-t^2/2}u^j t^k,\qquad
                  c\ne0,\quad j\ge1,\quad k=0,1 .
\]
Use algebraic coefficients. At \(u=j,\ t=t_0\) as in (1), let
\(\Phi\) be the log of \(G\) divided inside the logarithm by
its unperturbed value there. At fixed \(X\ne0\) the radial
critical point near \((j,t_0)\) depends analytically on a fixed
fractional power of \(q\), by the invertible radial Hessian.
Let \(\Psi(q,X)\) be the value of \(\Phi\) at this critical
point. Each series coefficient is a Laurent polynomial over
\(\overline{\mathbb Q}\), by recursive solution with the constant
invertible Hessian. The construction is uniform on each fixed
compact annulus for small \(q\).

**Lemma AN.** Suppose at one radial maximum the first
\(X\)-dependent coefficient of \(\Psi\) occurs at a power
\(0<\delta<2\), and after removing its constant term it is
\[
                    L(X)=A X^l+B X^{-d},
             \qquad A B\ne0,\quad l,d\ge1 .                    \tag{6}
\]
Then infinitely many positive moments are nonzero.

**Lemma AN2.** The same conclusion holds if there are no
\(X\)-dependent terms of order strictly below two at one maximum.

Indeed, the two radial maxima when \(k=1\) have distinct
frequencies, and when \(k=0\) there is just one. Use the whole
\(X\)-circle in each radial box. The fixed gap and the integrable
tail estimate preceding (1) apply on any such circle. Lemma AS
applies because on its disks the log modulus after normalization
is bounded above by \(O(m^{1-\epsilon})\) for some \(\epsilon>0\),
from the positive powers of \(q\). Thus eventual vanishing gives
exponential smallness in \(m\) of each box separately, including
on the smaller relative disks. By the rotation proof in AL this
persists for \(q=\tau e^{i\theta}\), \(\tau=m^{-1/2}\), on rotating
the two radial intervals centered at the maximum by \(e^{i\theta}\)
and keeping the \(X\)-circle fixed. Use the continued fractional
powers and the coordinates with unperturbed log \(-a^2-b^2\).
The sector upper bound needed in that proof is
\(\exp(o(\tau^{-2}))\). The radial endpoint arcs retain a fixed gap.

For fixed such \(q\), uniformly on the circle and a surrounding
annulus the radial integral is
\[
 q^2 e^{\Psi(q,X)/q^2}\big(K+o(1)\big)+O(e^{-c_0/\tau^2}),        \tag{7}
\]
with \(K>0\) independent of \(X\). The factor in parentheses
is holomorphic in \(X\). To see this, translate the rotated
intervals by the radial critical point in the \(a,b\) coordinates.
On the joining sides the original endpoint gap persists uniformly.
On the translated box the Hessian tends uniformly to \(-2I\)
and the linear terms vanish. Scaling the displacements by \(q\)
therefore gives uniform Gaussian domination and the nonzero limit
from the constant radial Jacobian. The translated integrals after
division by the critical exponential are holomorphic by integration
on fixed parameter intervals.

For AN2 take positive \(q\), extract the exponential from all
orders strictly below two and divide out \(q^2\). The limit of
the angular integral with measure \(dX/(2\pi i X)\) is
\[
              K [X^0]\exp([q^2]\Psi(q,X)).
\]
It is nonzero by [the Laurent exponential theorem LE](LAURENT_EXPONENTIAL_AVERAGES.md).
The extracted exponential and its inverse have size at most
\(\exp(o(q^{-2}))\), a contradiction.

For AN write \(\Psi=T(q)+q^\delta(L(X)+O(q^\epsilon))\) for
some \(\epsilon>0\), with \(T\) the \(X\)-independent terms
through order \(\delta\). Choose \(X_0\ne0\) with
\(l A X_0^l=d B X_0^{-d}\) and take the radius \(|X_0|\) from
the start. Choose \(\theta\) so
\(e^{i(\delta-2)\theta}A X_0^l=J>0\). This is possible since
\(\delta<2\), and the rotations for all rational powers are
algebraic. Put \(X=X_0 e^{i\phi}\). After removing \(T/q^2\),
the exponent in (7) divided by \(\tau^{\delta-2}\) tends to
\[
                 J(e^{il\phi}+(l/d)e^{-id\phi}).
\]
Its real part has \(\gcd(l,d)\) maxima where both exponentials
are one. The derivative vanishes and the second derivative is
\(-J l(l+d)\) at each. Near each maximum the scaled exponent
is analytic in \(\phi\) and a fractional power of \(\tau\).
Translate a small interval to its nearby complex critical point.
The joining segments and the remaining compact arcs have a
strict gap in the scaled real part. On each translated interval
the real part falls quadratically, uniformly for small \(\tau\).
The change of scale by \(\tau^{1-\delta/2}\) gives the same
positive Gaussian factor at every center, by (7).

More explicitly, after removing common factors the contributions
are \(e^{L_i(\tau)}(K_1+o(1))\), \(K_1>0\), with \(L_i\)
the shifted critical exponents after subtraction of \(T/q^2\).
They have convergent Laurent series in a fractional power of
\(\tau\), with algebraic coefficients since the critical equations
are solved at algebraic circle points with nonzero second derivative.
All have leading term \(J(1+l/d)\tau^{\delta-2}\).
Retain the lexicographically largest real parts of the negative
powers, in descending order of growth. After division by their
common real exponential, group identical imaginary negative
parts. The coefficient of each retained group is nonzero by
[Lindemann–Weierstrass](https://isa-afp.org/entries/Hermite_Lindemann.html)
applied to the constant exponents, with positive multiplicities
for repetitions. For distinct groups the phase difference at
\(\tau=m^{-1/2}\) is a real sum of powers of \(m\) with leading
power \(m^a\), \(0<a<1\). On \([N,2N]\) the absolute derivative
is comparable to \(N^{a-1}\), and the second derivative is
\(O(N^{a-2})\). Replacing its exponential sum by the integral
costs \(O(N^a)\) and integration by parts gives \(O(N^{1-a})\)
for the integral. The limiting mean square is therefore positive,
as in [BS2](../../foundations/extended-geometry/GAUSSIAN_BALANCED_SUPPORT_RESTRICTIONS.md#why-some-large-powers-survive).
This contradicts exponential smallness in \(\tau^{-2}\) and
proves AN.

## When the lowest top charge is zero

**Proposition AZ.** Suppose \(j=2,k=1\) and \(C(x)=x^2 F(x)\)
with \(F(0)\ne0\). If the first nonconstant term of \(F\) is
linear or quadratic, infinitely many positive moments are nonzero.
Every lower weight is allowed.

As in AC, eventual vanishing would give an algebraic example by
the weak Nullstellensatz, keeping the order \(l=1\) or \(2\) of
the first nonconstant term by coefficient equations and a nonzero
condition. Work with this specialization. In the initial scaling
\(W=x,\ Z=m u/x,\ Y=\sqrt m\,t\), the leading polynomial factor
is \(u^2 t F(x)\). The full negative part before multiplication
by the exponential is
\[
 q c_2 u^2 x^{-2}
 +q(c_1 u^2+c_5 u t^2)x^{-1}
 +q^2 c_3 u t x^{-1}+q^3 c_4 u x^{-1}.                           \tag{8}
\]
In particular the \(ZY^2\) coefficient \(c_5\) must be included
when arbitrary lower weights are allowed. Nonconstant positive
angular powers from lower weights have a factor \(q x\).

Use \(u=2,\ t=1\) as the unperturbed center and write
\(A=[x^l]F(x)/F(0)\). For \(x=q^\alpha X\) the first positive
term is \(q^{l\alpha} A X^l\) in the logarithm if
\(l\alpha<1+\alpha\). For the first applicable row of the table
choose \(\alpha=h/(l+d)\). The table assumes either that the
linear combination \(2c_1+c_5\) is nonzero, or that both
coefficients are zero, unless the first row already applies.

| Condition | \(h\) | \(d\) |
|---|---:|---:|
| \(c_2\ne0\) | 1 | 2 |
| \(2c_1+c_5\ne0\) | 1 | 1 |
| \(c_3\ne0\) | 2 | 1 |
| \(c_4\ne0\) | 3 | 1 |

Except for \(l=2,h=3\), the first angular order is
\(\delta=l\alpha=h-d\alpha<\min(2,1+\alpha)\).
At this order the negative coefficient of \(X^{-d}\) is the
selected term of (8) divided by \(u^2tF(0)\) at the center and
is nonzero. These first angular coefficients also hold for
\(\Psi\). Indeed the critical point for the angularly constant
part tends to the given center, and displacing it for a perturbation
of order \(q^\delta\) contributes only \(O(q^{2\delta})\) beyond
evaluation there. Thus AN applies. For \(l=2,h=3\) take
\(\alpha=1\). Every angular term has order at least two,
including \(q x\), so AN2 applies. If (8) is absent simply
take the constant angular part before raising to a power. Its
two radial boxes are nonzero at Gaussian order by (4) with
the angular coordinate omitted, contradicting AS.

Finally suppose \(c_2=0,\ 2c_1+c_5=0,\ c_5\ne0\).
Choose \(\alpha=2/(l+2)\) so \(l\alpha=2(1-\alpha)\).
The earlier negative term in the log is \(q^{1-\alpha} X^{-1}B\)
where
\[
 B=(c_5/F(0))(t/u-1/(2t)).
\]
It vanishes at the center. In coordinates \(u,t\) the unperturbed
Hessian there is \(H=\operatorname{diag}(-1/2,-2)\), and
\(\nabla B=(c_5/F(0))(-1/4,1)^t\).
At order \(2(1-\alpha)\) the direct square in the log vanishes
at the center as well. The displacement of the radial critical
point contributes the coefficient
\[
       -\tfrac12 (\nabla B)^t H^{-1}\nabla B
                        =\tfrac5{16}(c_5/F(0))^2
\]
of \(X^{-2}\), by solving the linearized critical equation
and substituting into the quadratic Taylor polynomial. All
other terms from lower weights are later or angularly constant
through this order, since \(2-\alpha>2(1-\alpha)\) and
\(2(1-\alpha)\le1\). Thus (6) holds with \(d=2\), proving AZ
also in the cancellation case.
