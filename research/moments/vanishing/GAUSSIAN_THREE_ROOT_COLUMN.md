# A three-root column in ternary Gaussian moments

Use the circular pair \(W,Z\) and independent standard Gaussian
\(Y\) of [AC](GAUSSIAN_ANGULAR_CRITICAL_VALUES.md), with
\(E[W^iZ^jY^k]=[i=j]i!E[Y^k]\). Give \(W,Z,Y\) weights
\(0,2,1\).

**Theorem AT.** Suppose a complex polynomial has entire highest
weight part
\[
             \gamma Z^2Y(W-c)^6(W-b_1)(W-b_2),
\]
with \(\gamma\ne0\) and \(c,b_1,b_2\) distinct and nonzero.
Infinitely many positive moments are nonzero. There is no ordinary
degree restriction on the lower weights.

The angular function has just three critical points counted with
multiplicity away from its zeros and poles. First we exclude a
multiple point. For three simple points we use two tests at once.
A set of points contributing to cancellation must have the same
squared critical value, and the oriented square roots of their
reciprocal curvatures must sum to zero. The simultaneous equations
are small enough to eliminate over the rationals. A real conjugate
of each surviving pair then gives a circle with a unique angular
maximum.

## Contacts of higher local degree

We record the local argument also for other top parts. Throughout
this section the top is \(Z^jY^k C(W)\) with \(j\ge1\),
\(k=0,1\), and \(\operatorname{ord}_0 C<j<\deg C\).
Use \(F(x)=C(x)/x^j\) and the separating contacts of AC.
Count the local degree \(r\) of a contact with weight \(r-1\).

**Lemma AQ.** If the sum of these weights over the contacts is at
most three and at least one contact has \(r\ge3\), infinitely many
positive moments are nonzero.

We use the [separating cycle](GAUSSIAN_ANGULAR_CRITICAL_VALUES.md#the-separating-level),
the integral (2), and Lemmas AS and AL there. For \(r=4\) the
cycle still gives one incoming and one outgoing sublevel ray.
Indeed the superlevel sectors belonging to either pole form a
cyclic interval. If two disjoint components alternate, join two
sectors of the first by a simple arc inside it and close the arc
through the vertex along the sectors. This gives a Jordan curve
separating two sectors of the other component. To choose the arc,
start with two short radial segments in the first component and
join their outer ends by a simple path there. Retain the portion
from the last meeting with the first segment before first meeting
the second. The resulting curve avoids the other component, a
contradiction. Thus the cancellation of adjacent ray copies in
AC leaves precisely two distinct rays also in this case.

Write \(q=n^{-1/2}\) and use the analytic radial coordinates
\(a,b\) and the angular coordinate \(z\) of AC. The normalized
local exponent is
\[
 -\frac{a^2+b^2+z^r}{q^2}
       +\frac{B(a,b,z)}q+D(q,a,b,z) .                           \tag{1}
\]
The analytic amplitude is nonzero at the center. For each frequency
\(\beta=t_0^k F(s)/L\), eventual vanishing implies that the sum of
these integrals is exponentially small in \(n\) on the relative
disks of AS. The [rotation argument in AL](GAUSSIAN_ANGULAR_CRITICAL_VALUES.md#a-single-contact-at-one-frequency)
therefore gives a bound \(O(e^{-c_\theta/\tau^2})\) for the group
at \(q=\tau e^{i\theta}\), \(\tau=n^{-1/2}\), on rotating the two
radial intervals by \(e^{i\theta}\) and the rays by
\(e^{2i\theta/r}\). This applies also to mixed local degrees,
since each integral has the same upper bound \(e^{O(1/\tau)}\)
on the small sectors and exponentially small endpoint errors.

### A cubic and possibly a quadratic

Suppose \(r=3\). A frequency at this contact can have at most
one other box, necessarily quadratic. A single box is excluded
by AL. Write \(B_i(0)\) for the two central constants.
If they differ, rotate to a direction in which
\(\Re(e^{-i\theta} B_i(0))\) is strictly greater for the
quadratic box. Its nonzero Gaussian leading term is as in AC (4),
with the factor \(q^3\). After extracting the cubic constant
exponential, the cubic integral is at most \(\exp(o(1/\tau))\).
Indeed the radial squares absorb the linear radial error at
bounded cost, and maximizing
\(-s^3/\tau^2+Cs/\tau\) costs \(O(\tau^{-1/2})\).
Thus the quadratic term survives.

For equal constants and \(B_z(0)=0\) at the cubic box, the
nonzero cubic term of order \(\tau^{2+2/3}\) in AL dominates
the quadratic term of order \(\tau^3\) at positive \(q\).
If \(B_z(0)\ne0\), use the direction chosen in AL. The cubic
term then has an additional exponential with strictly positive
real exponent of order \(\tau^{-1/2}\), whereas the quadratic
term still has only its Gaussian scale. Each case contradicts
the group bound.

### A quartic

Here the contact is unique and the radial boxes have distinct
frequencies if there are two. First let \(\gamma=B_z(0)\ne0\).
Choose \(\theta\) such that
\(\gamma e^{-i\theta/2} i^{l_{\rm out}}=|\gamma|\), using the
outgoing ray index \(l_{\rm out}\) modulo four. Put
\[
 a=q A,\qquad b=q B_1,\qquad
 z=e^{i\theta/2} i^l \epsilon v,\qquad
 \epsilon=\tau^{1/3},\quad v\ge0 .
\]
After extracting \(e^{B(0)/q}\), the leading spatial exponent is
\(\epsilon^{-2}(-v^4+\gamma e^{-i\theta/2}i^l v)\).
Only the outgoing ray attains the strict positive maximum of
\(p(v)=-v^4+|\gamma|v\), at \(v_0=(|\gamma|/4)^{1/3}\).
The other ray has nonpositive real linear term. On both rays the
radial variation of \(B/q\) is bounded by \(C(|A|+|B_1|)\).
The spatial remainder is bounded by \(C\epsilon^{-1}v^2+C\),
so the quartic controls the tails and there is a strict leading
gap off any fixed neighborhood of \(v_0\).

On the outgoing ray near \(v_0\), keeping the radial coordinates
zero in the \(B\) term first gives
\[
 \epsilon^{-2}p(v)+\epsilon^{-1}\eta v^2+\xi v^3+O(\epsilon)
\]
for fixed complex \(\eta,\xi\), by Taylor expansion. Put
\(v=v_0+\epsilon w\) and divide also by
\(\exp(\epsilon^{-2}p(v_0)+\epsilon^{-1}\eta v_0^2)\).
The limiting spatial exponent is
\(p''(v_0)w^2/2+2\eta v_0 w+\xi v_0^3\).
The remaining exponent tends to
\(-A^2-B_1^2+B_a(0)A+B_b(0)B_1+D(0)\).
The radial bound above and local strict concavity give a Gaussian
majorant times an exponential linear in \(|A|+|B_1|+|w|\).
Including the Jacobian \(q^2 e^{i\theta/2}i^{l_{\rm out}}\epsilon^2\),
the resulting leading coefficient is nonzero by the three Gaussian
integrals. This rules out the group bound.

Now let \(B_z(0)=0\). At positive \(q\) use \(a=q A,\ b=q B_1\)
and \(z=i^l q^{1/2}v\). After division by \(q^{5/2}e^{B(0)/q}\)
the limit is a nonzero common radial factor times
\[
  i^{l_{\rm out}}J((-1)^{l_{\rm out}}\mu)
   -i^{l_{\rm in}}J((-1)^{l_{\rm in}}\mu),
 \qquad
 J(w)=\int_0^\infty e^{-v^4+w v^2}\,dv,\quad
 \mu=B_{zz}(0)/2 .                                             \tag{2}
\]
The extra spatial exponent is bounded in real part by \(Cv^2+C\),
so dominated convergence applies. For \(k=0\), \(t_0=0\) and
the terms linear in \(q\) before taking logarithms all have odd
\(Y\)-degree. Thus \(B(0,0,z)=0\) identically and \(J(0)>0\)
settles the case.

For \(k=1\) both signs of \(t_0\) occur. The angular paths agree
and \(B(0,0,z)\) changes sign, since
\(G(-q,u,-t,x)=-G(q,u,t,x)\) in AC. Consequently (2) must vanish
for both \(\mu\) and \(-\mu\). For rays of the same parity this
forces \(J(\mu)=J(-\mu)=0\) directly. For opposite parities the
two equations are invertible since the ratio of the two ray
directions is \(\pm i\). But differentiation under the integral
and integration of the derivative of \(v e^{-v^4+w v^2}\) give
\(4J''=J+2wJ'\). Both \(J(w)\) and \(J(-w)\) solve that equation.
Their Wronskian is
\(-2J(0)J'(0)e^{w^2/4}\ne0\), precluding a common zero. This
proves AQ.

## The cancellation equations

**Lemma AK.** In the two-pole setting of AQ, suppose all coefficients
are algebraic and the sum of the contact weights is at most three.
If all sufficiently late positive moments vanish, all contacts are
simple critical points. For some subset of two or three distinct
contacts the values of \(F\) coincide up to sign, with the same sign
required for \(k=0\). Put
\[
  U=xF'/F,\qquad \kappa_s=sU'(s),\qquad R_s=1/\kappa_s .
\]
For a pair one must have \(\kappa_s=\kappa_t\). For a triple one
must have
\[
               \left(\sum R_s\right)^2=4\sum_{s<t} R_s R_t,    \tag{3}
\]
where the second sum counts each pair once.

Indeed AQ leaves only simple contacts. In a fixed frequency group
each contact occurs at most once. By AS the group is exponentially
small in \(n\), but [AC (4)–(5)](GAUSSIAN_ANGULAR_CRITICAL_VALUES.md#coincident-frequencies-with-at-most-two-nonzero-roots)
give its individual terms, with a common nonzero factor omitted,
as
\[
 q^3 e^{u_s/q}(A_s e^{v_s}+o(1)),\quad
 q=n^{-1/2},\qquad A_s^2=2R_s,\quad
 A_s,u_s,v_s\in\overline{\mathbb Q}.
\]
The Jacobian of the angular path includes the orientation in \(A_s\).
Retain maximal real part of \(u_s\) and group identical \(u_s\).
The mean square argument of AC forces the leading coefficient of
each retained group to vanish. Indeed the cross averages of distinct
phases \(e^{i\lambda\sqrt n}\) tend to zero.
[Lindemann–Weierstrass](https://isa-afp.org/entries/Hermite_Lindemann.html)
then forces the sum of the \(A_s\) for each repeated constant \(v_s\)
to vanish separately and excludes singletons. A pair gives equality
of the squares. For three terms, square \(A_1+A_2=-A_3\) and then
square the equation for \(2A_1 A_2\). This yields (3).
The conditions are necessary even though they ignore the signs of
the square roots.

## Exact elimination for the sixth power and two simple roots

Normalize \(c=1\) and the top scalar to one by an angular scaling
and a nonzero scalar multiplication. Write
\[
 F(x)=\frac{(x-1)^6(x^2-a x+b)}{x^2},\quad
 H(x)=(x-1)(x^2-a x+b),\quad
 g(x)=6x^3-5a x^2+(4b-a)x+2b .
\]
Then \(U=g/H\). The hypotheses give \(b(1-a+b)(a^2-4b)\ne0\).
The cubic has no roots at zero or at the roots of \(H\).
Its three roots counted with multiplicity exhaust the critical
points of interest. Hence the contact weight bound in AQ holds.

**Lemma AE.** For this \(F\) three distinct simple critical points
cannot have equal squared values and satisfy (3). If two distinct
simple critical points have equal squared values and equal
curvatures, \(a,b\) are algebraic with a common embedding under
which both are positive real numbers.

The finite polynomial identities below are verified by the
[exact checker](verify_gaussian_angular_collisions.py).
The calculations allow arbitrary complex roots. They do not
assume that every critical point occurs on the contour.

### Two points

For critical points \(s,t\) put \(S=s+t,\ P=st\) and denote the
third root of \(g\) by \(u\). Comparison of coefficients gives
\[
 g=6(x^2-Sx+P)(x-u),\qquad
 a=6(S+u)/5,\quad b=-3Pu,\quad D u=-(5P+S),\quad
 D=10P+5S+1 .                                                   \tag{4}
\]
For a scale \(d\ne0\) put \(A=da,\ B=db,\ V=du\). To compare
values set \(M=d x^2-Ax+B\). To compare curvatures use
\[
   \frac{(x-1)^6 M}{x^2}=dF(x),\qquad
   \frac{6x(2x-S)(d x-V)}{(x-1)M}=\kappa_x\quad(x=s,t).
\]
For each fraction reduce numerator and denominator modulo
\(x^2-Sx+P\) to \(v x+w,\ z x+r\). The cross difference divided
by \(s-t\) is \(vr-wz\), and the cross sum is
\(2Pvz+S(vr+wz)+2wr\). Use the difference for the curvature
equation \(K\), and either the difference or the sum for the
value equation. No denominator vanishes at the two points.

If \(D=0\), (4) forces \(S=-1/3,\ P=1/15\). With \(d=1\)
the curvature equation is proportional to \(45u^2-2u-1\).
The value equations are proportional to \(3249u+782\) and
\(495u-208\), respectively. Neither has a common root with
the curvature equation.

Otherwise take \(d=D,\ V=-(5P+S)\). Divide \(K\) by \(P\),
the value difference by \(P(4P-S^2)\), and the value sum by
\(P\). These are exact polynomial divisions by nonzero quantities
on this locus. For each of the two systems eliminate \(P\) by a
resultant. Factor the resulting nonzero polynomial in \(S\).
For each factor reduce by a lexicographic Gröbner basis of the
**simultaneous** equations for the factor, curvature and value,
with \(P\) first. Discard a factor only when
\[
                D P(P-S+1)(S^2-4P)
\]
reduces to zero. This product is nonzero at any admissible solution,
since \(P-S+1=(1-s)(1-t)\).

Exactly one factor survives each test. The table gives its degree,
a prime preserving degree and giving irreducible reduction,
an interval with opposite endpoint signs, and certified lower
bounds on the three reduced polynomials throughout the interval.

| Value condition | Degree | Prime | Interval for \(S\) | \(D\) | \(Da\) | \(Db\) |
|---|---:|---:|---|---:|---:|---:|
| Equal | 5 | 5 | \([997/1000,998/1000]\) | 12 | 9 | 6 |
| Opposite | 12 | 13 | \([17236/10000,17237/10000]\) | 18 | 31 | 16 |

In each case \(P\) reduces to a polynomial in \(S\). The last
three columns use rational interval arithmetic in Horner order
on the reductions of \(D,\ 6(2PS-P+S^2),\ 3P(5P+S)\).
Thus \(a,b\in\mathbb Q(S)\). Irreducibility gives an embedding
sending \(S\) to a real root in the indicated interval. The
simultaneous reductions and strict positivity of \(D\) imply
the required signs in this one embedding.

### Three points

Suppose \(g\) is squarefree. Write
\[
 L T^3+M T^2+N T+Q
       =\operatorname{Res}_x(g,xg'T-H).
\]
Its roots are the three \(R_s\) with multiplicity, since at a
root of \(g\) the reciprocal curvature is \(H/(x g')\).
Here \(L\ne0\) by simplicity and \(b\ne0\). Thus (3) implies
vanishing of the polynomial \(E=(M^2-4LN)/(bL)\).
Reduce \((x-1)^{12}(x^2-a x+b)^2\) and \(x^4\) modulo \(g\),
with coefficient vectors in ascending order
\((A,B,C)\) and \((U,V,W)\). For equality of the three squared
values the vectors must be proportional, by interpolation.
Hence
\[
         I=(AV-BU)/b^2,\qquad J=(AW-CU)/b
\]
must vanish. The divisions defining \(E,I,J\) are exact.

Take the gcd of the resultants of \(E,I\) and \(E,J\) in
each coordinate. The two necessary equations, up to scalar, are
\[
        a^2(125a^2+675a+486)=0,\qquad
        b^2(1000b^2-6075b+243)=0 .
\]
Drop only \(b^2\), then impose both equations together with
\(E,I,J\). The discriminant of \(g\) reduces to zero by the
lexicographic basis with \(b\) first, contradicting simplicity.
This proves AE.

## Conclusion and replay

If eventual vanishing held in AT, it would hold for algebraic
coefficients in the normalized family. Impose all sufficiently
late moment equations on the finite list of coefficients, with
\(b(1-a+b)(a^2-4b)\) inverted. The given solution makes the ideal
proper over \(\overline{\mathbb Q}\). The weak Nullstellensatz
gives the claimed specialization. This step precedes the choice
of any contour or collision pattern.

Now AK and AE imply a pair and an embedding with \(a,b>0\).
Extend the embedding to all the algebraic coefficients. The
moment equations have rational coefficients in the circular frame
and are preserved. For this conjugate,
\[
                 F(-x)=(1+x)^6(x^2+a x+b)/x^2
\]
has strictly positive Laurent coefficients on every exponent
from \(-2\) to \(6\). On a circle \(x=r e^{i\theta}\) its
modulus has a unique angular maximum at zero. Choose \(r\)
where the weighted mean exponent is zero, using probabilities
proportional to coefficient times \(r\) to the exponent.
The mean increases from \(-2\) to \(6\) with derivative in
\(\log r\) equal to the strictly positive variance. The angular
logarithm has first derivative zero and second derivative minus
that variance. Thus the same localization as in AC applies
directly on this circle. The local coordinate for the angular
logarithm maps the arc to a curve tangent to the real line. Bend
it to the real segment, joining the endpoints in the strict decay
sectors as in AC. There are just two quadratic boxes
with distinct frequencies from \(t_0=\pm1\), and AS and AL
exclude eventual vanishing. This finishes AT.

The checker uses CPython 3.12.3 and SymPy 1.14.0. From the
repository root run

~~~sh
.venv/bin/python research/moments/vanishing/verify_gaussian_angular_collisions.py
~~~

The inputs are generated from the displayed polynomials.
The internal run gave the two rows above and zero discriminant
remainder in the triple case. The computation checks only AE's
eliminations and sign certificates. The analytic estimates,
specialization and proof dependencies require mathematical review.
