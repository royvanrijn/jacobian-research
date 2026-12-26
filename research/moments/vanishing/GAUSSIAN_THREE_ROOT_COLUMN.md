# Three-root columns in ternary Gaussian moments

Use the circular pair \(W,Z\) and independent standard Gaussian
\(Y\) of [AC](GAUSSIAN_ANGULAR_CRITICAL_VALUES.md), with
\(E[W^iZ^jY^k]=[i=j]i!E[Y^k]\). Give \(W,Z,Y\) weights
\(0,2,1\).

**Theorem AT.** Suppose a complex polynomial has entire highest
weight part
\[
      \gamma Z^jY^k W^{j-p}(W-c)^m(W-b_1)^l(W-b_2)
\]
where \(\gamma\ne0\), \(c,b_1,b_2\) are distinct and nonzero,
\(j\ge p\) and the parameters belong to the following table.

| \(m\) | \(l\) | \(p\) | \(k\) |
|---:|---:|---:|---|
| 6 | 1 | 2 | 0 or 1 |
| 7 | 1 | 3 | 0 |
| 6 | 1 | 1 | 0 or 1 |
| 7 | 1 | 2 | 0 or 1 |
| 6 | 2 | 2 | 0 or 1 |

Infinitely many positive moments are nonzero. There is no ordinary
degree restriction on the lower weights. The first row with
\(j=2,k=1\) covers the degree-eleven column. The other four
rows cover every three-root column left by
[HN](GAUSSIAN_CONSTANT_FIBRE_OUTER_FACES.md#three-remaining-forms).

The angular function has just three critical points counted with
multiplicity away from its zeros and poles. First we exclude a
multiple contact. For simple contacts we use two tests at once.
Points contributing to cancellation must have the same critical
value up to a sign allowed by \(k\), and the oriented square roots
of their reciprocal curvatures must sum to zero. A real conjugate
of each surviving pair gives a circle with a unique angular maximum.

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

## Exact elimination for three roots

Use \(W\mapsto cW,\ Z\mapsto Z/c\) and multiply the polynomial
by a nonzero constant. The change of circular variables preserves
the moments and the scalar preserves vanishing. After this
normalization the angular function is \(F=(x-1)^m B(x)/x^p\).
Write \(U=g/H\). For \(l=1\) put \(d=m+2-p\). Then
\[
\begin{aligned}
 B&=x^2-a x+b,\qquad H=(x-1)B,\\
 g&=d x^3+(p-2-(d-1)a)x^2+((d-2)b-(p-1)a)x+p b .
\end{aligned}
\]
Here \(b(1-a+b)(a^2-4b)\ne0\). For \(l=2\) use
\[
\begin{aligned}
 B&=(x-a)^2(x-b),\qquad H=(x-1)(x-a)(x-b),\\
 g&=7x^3-(5a+6b+1)x^2+(4ab-a)x+2ab ,
\end{aligned}
\]
with \(ab(a-1)(b-1)(a-b)\ne0\). In either case the three
finite zeros of \(U\), counted with multiplicity, are away from
zero and the roots of \(H\). Indeed the poles at the nonzero
roots of \(F\) have nonzero residues. Thus AQ and AK apply.

**Lemma AE.** In each row of AT compare \(F^e\) for \(e=2\)
except that \(e=1\) for \(p=3\). Three distinct simple critical
points away from zeros and poles cannot have equal \(F^e\) and
satisfy (3). For two such points, equal \(F^e\) and equal
curvatures force algebraic \(a,b\) with a common embedding under
which both are positive real numbers.

The [exact computation](verify_gaussian_angular_collisions.py)
establishes the polynomial reductions and interval bounds below.
The critical points need not all lie on the separating contour.

### Two points

For two simple critical points \(s,t\) write \(S=s+t,\ P=st\)
and let \(u\) be the third root of \(g\). Reduce the numerator and
denominator of a fraction modulo \(x^2-Sx+P\) to \(v x+w,\ z x+r\).
The cross difference divided by \(s-t\) and the cross sum are
\[
             vr-wz,\qquad 2Pvz+S(vr+wz)+2wr .
\]
Use the difference for the curvature equation \(K\). For equal
values of \(F\) use the difference, and for opposite values use
the sum. The latter is needed only for \(e=2\). All denominators
are nonzero at the two points.

First take \(l=1\). Comparing \(g=d(x^2-Sx+P)(x-u)\) gives
\[
\begin{aligned}
 a&=(d(S+u)+p-2)/(d-1),\qquad b=-dPu/p,\qquad Du=V,\\
 D&=(d-2)(d-1)P+p(d-1)S+p(p-1),\\
 V&=-p\big((d-1)P+(p-1)(S+(p-2)/d)\big).
\end{aligned}                                                    \tag{4}
\]
For a scale \(h\ne0\), set \(M=h x^2-ha x+hb\). Use
\[
 hF(x)=\frac{(x-1)^m M}{x^p},\qquad
 \kappa_x=\frac{d x(2x-S)(h x-hu)}{(x-1)M}\quad(x=s,t).
\]
If \(D=0\), solve \(D=V=0\). In table order the solutions
\((S,P)\) are
\[
  (-1/3,1/15),\quad(-2/3,1/5),\quad(0,0),\quad(-2/7,1/21).
\]
The third violates \(P\ne0\). At each other solution set \(h=1\).
The gcd in \(u\) of \(K\) and each required value equation is
constant.

Otherwise set \(h=D,\ hu=V\). Divide \(K\) exactly by \(P\)
and eliminate \(P\) between this quotient and each value equation.
Factor the nonzero resultant in \(S\). For each factor take a
lexicographic Gröbner basis of the simultaneous equations for
that factor, the quotient and the value equation, with \(P\) first.
Discard a factor if the square of
\[
                  DP(P-S+1)(S^2-4P)
\]
reduces to zero. This product is nonzero at every admissible
solution since \(P-S+1=(1-s)(1-t)\).

One factor survives in each case. The sign relates the two values
of \(F\). The prime preserves degree and makes the factor
irreducible on reduction. The next column gives an interval with
opposite endpoint signs. The last three columns are lower bounds
for the respective reduced polynomials throughout that interval.

| \(m,p\) | Sign | Degree | Prime | Interval for \(S\) | \(D\) | \(Da\) | \(Db\) |
|---|---|---:|---:|---|---:|---:|---:|
| 6, 2 | \(+\) | 5 | 5 | \([997,998]/10^3\) | 24 | 19 | 13 |
| 6, 2 | \(-\) | 12 | 13 | \([17236,17237]/10^4\) | 37 | 62 | 33 |
| 7, 3 | \(+\) | 6 | 17 | \([1579416,1579417]/10^6\) | 47 | 70 | 42 |
| 6, 1 | \(+\) | 8 | 29 | \([1452373,1452374]/10^6\) | 31 | 42 | 23 |
| 6, 1 | \(-\) | 12 | 11 | \([903403,903404]/10^6\) | 20 | 14 | 10 |
| 7, 2 | \(+\) | 8 | 67 | \([647536,647537]/10^6\) | 24 | 10 | 11 |
| 7, 2 | \(-\) | 13 | 29 | \([1325711,1325712]/10^6\) | 40 | 48 | 29 |

In every surviving case \(P\) reduces to a polynomial in \(S\).
The bounds use rational interval arithmetic in Horner order.
Thus \(a,b\in\mathbb Q(S)\) by (4), and irreducibility gives an
embedding sending \(S\) to a real root in the indicated interval.
Both \(a,b\) are positive in this one embedding.

### A double root and a simple root

For the pair computation with \(l=2\) only, denote the double
root by \(b\) and the simple root by \(c\), so the remaining
root of \(F\) is 1. This keeps \(b\) as the elimination variable.
From \(g(u)=0\) obtain
\[
 D=4bu+2b-6u^2,\qquad N=-7u^3+(1+5b)u^2+bu,\qquad Dc=N.
\]
If \(D=0\) then \(2u+1\ne0\) and \(b=3u^2/(2u+1)\), yielding
\(N=u^2(u-1)^2/(2u+1)\ne0\). Hence \(D\ne0\). Put
\[
 A=(5bD+6N+D)/7-uD,\qquad B=-2bN/(7u),\qquad
 Q=D x^2-Ax+B .
\]
Here \(B\) is a polynomial because \(u\mid N\). We have
\(Dg=7Q(x-u)\), so \(S=A/D,\ P=B/D\).
Take the same cross equations, now using
\[
 DF(x)=\frac{(x-1)^6(x-b)^2(Dx-N)}{x^2},\qquad
 \frac{\kappa_x}{7}=\frac{x(2Dx-A)(x-u)}{(x-1)(x-b)(Dx-N)}
 \quad(x=s,t).
\]
Pseudo-remainders modulo \(Q\) only multiply each numerator or
denominator remainder by a power of \(D\). Multiply the cross sum
also by \(D\). Repeatedly divide out gcds with
\[
       Dbu(b-1)N(D-N)(bD-N)(A^2-4DB)Q(u).
\]
This product cannot vanish by distinctness, including \(u\ne s,t\)
since the selected points are simple.

Eliminate \(b\) by a resultant in each case. For each factor of
degree at most four in \(u\), the square of the displayed product
reduces to zero modulo the factor and the two equations. One
factor remains per sign. Modulo that factor, successive
pseudo-remainders in \(b\) give a linear relation in \(b\) with
invertible leading coefficient. Each remainder still vanishes at
any common zero. This determines \(b\), then \(c=N/D\), in
\(\mathbb Q(u)\). The same irreducibility and interval argument
applies, with 160 rational bisections preserving opposite endpoint
signs before interval evaluation of the two reduced polynomials.

| Sign | Degree | Prime | Initial interval for \(u\) | Lower bound for \(1000b\) | Lower bound for \(1000c\) |
|---|---:|---:|---|---:|---:|
| \(+\) | 14 | 17 | \([-295972156391,-295972156390]/10^{12}\) | 1769 | 566 |
| \(-\) | 26 | 293 | \([-74997175852,-74997175851]/10^{12}\) | 43 | 165 |

This proves the pair assertion also for \(l=2\).

### Three points

Return to the original \(a,b\) for each row and suppose \(g\)
is squarefree. Write
\[
 LT^3+MT^2+NT+Q=\operatorname{Res}_x(g,xg'T-H).
\]
Its roots are the three \(R_s\) with multiplicity, since at a
root of \(g\) the reciprocal curvature is \(H/(x g')\).
Here \(L\ne0\) by simplicity and absence of zero roots. Thus
(3) implies \(E=(M^2-4LN)/(wL)=0\), with \(w=b\) for \(l=1\)
and \(w=ab\) for \(l=2\). The division is exact.

Reduce the numerator and denominator of \(F^e\) modulo \(g\),
with coefficient vectors in ascending order \((A,B,C)\) and
\((U,V,W)\). For equality of all three values of \(F^e\) the
vectors must be proportional, by interpolation. Take
\(AV-BU\) and \(AW-CU\), replacing the first by \(BW-CV\)
when \(p=1\) since the denominator is then \(x^2\).
Divide out all powers of \(b\) from each minor to obtain \(I,J\).

For each coordinate compute the gcd of the resultants of \(E,I\)
and \(E,J\) eliminating the other coordinate. Both projections
must vanish. Drop all factors \(b\) from the projection onto \(b\).
For instance, in the double-root case the two equations remaining
up to scalar are
\[
\begin{aligned}
 a^{12}(1000a^4+7800a^3+20847a^2+16442a+567)&=0,\\
 (6b+1)^6(384b^4+1792b^3+2796b^2+132b-1)&=0 .
\end{aligned}
\]
Impose both projections together with \(E,I,J\). The following
polynomial reduces to zero by the lexicographic basis with \(b\)
first in every row,
\[
     \begin{cases}
       \operatorname{disc}_x g & l=1,\\
       a\operatorname{disc}_x g & l=2 .
     \end{cases}
\]
The extra factor in the second case is the nonzero double root.
Thus simplicity is impossible. This proves AE.

## Conclusion and replay

If eventual vanishing held in AT, it would hold for algebraic
coefficients in the normalized row. Impose all sufficiently
late moment equations on the finite list of coefficients, including
the parameters \(a,b\), and invert the stated nondegeneracy
product for the row. The given solution makes the ideal proper
over \(\overline{\mathbb Q}\). The weak Nullstellensatz gives
the claimed specialization. This step precedes the choice of
any contour or collision pattern.

Now AK and AE imply a pair and an embedding with \(a,b>0\).
For \(p=3\) the restriction \(k=0\) guarantees equality of the
values themselves. Extend the embedding to all the algebraic
coefficients. The moment equations have rational coefficients in
the circular frame and are preserved. For this conjugate, \(F(-x)\)
is up to sign
\[
 \frac{(1+x)^m}{x^p}
 \begin{cases}
   x^2+a x+b & l=1,\\
   (x+a)^2(x+b) & l=2 .
 \end{cases}
\]
There are strictly positive coefficients on every exponent
from \(-p\) to \(m+l+1-p>0\). On a circle \(x=r e^{i\theta}\)
the modulus has a unique angular maximum at zero. Choose \(r\)
where the weighted mean exponent is zero, using probabilities
proportional to coefficient times \(r\) to the exponent.
The mean increases from the lowest to the highest exponent
with derivative in \(\log r\) equal to the strictly positive
variance. The angular logarithm has first derivative zero and
second derivative minus that variance.

Thus the localization in AC applies directly on this circle.
The local coordinate for the angular logarithm maps the arc to
a curve tangent to the real line. Bend it to the real segment,
joining the endpoints in the strict decay sectors as in AC.
For \(k=0\) there is one quadratic box at \(t_0=0\). For \(k=1\)
there are two at \(t_0=\pm1\), with distinct frequencies.
AS and AL exclude eventual vanishing. This finishes AT.

The checker uses CPython 3.12.3 and SymPy 1.14.0. From the
repository root run

~~~sh
.venv/bin/python research/moments/vanishing/verify_gaussian_angular_collisions.py
~~~

The inputs are generated from the displayed polynomials.
The internal run gave the nine pair rows above and the five
zero remainders for the indicated discriminant multiples.
The computation covers AE's eliminations and sign certificates.
The analytic estimates, specialization and proof dependencies
require mathematical review.
