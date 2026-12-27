# The forced split at twenty-six axial roots

**Theorem PlanarAxialTwentySixSplit.**
Suppose a noninvertible characteristic-zero planar Keller pair of
partial degrees \(16,24\) has \(26\) roots of the squarefree \(A\)
in \(h=A^{28}\). In the
[algebraic axial normalization](PLANAR_AXIAL_SEVENTEEN.md#the-two-sets-of-data)
there is a collision above seventeen. At **every** such place,
after sending two maximally distant roots of \(AU\) to zero
and one, there are exactly two residue classes. Their counts
of roots of \(A,U\) are
\[
                         (24,60),\qquad (2,5).
\]
Write \(v(17)=1\) and \(2AU'-5A'U=t\) for the monic factors.
If \(\delta\) is the smallest valuation of a difference in
the large class, then \(T=v(t)=85\delta\). All pairwise
differences in the small class have valuation \(T/6\).
The large class must have an unbalanced child after rescaling
to unit diameter. A balanced group is one whose counts
\(a,u\) satisfy \(2u=5a\).

**Corollary PlanarAxialTwentySixMoments.**
Choose a root in the large class as origin and one in the small
class as one. In the large class write \(x_i=\pi y_i\) with
\(v(\pi)=\delta\), and let \(A_0(Y)\) be the monic product on
its twenty-four \(A\)-roots \(y_i\). Write \(b_1,b_2\) for the
two remaining \(A\)-roots in the original coordinate. Put
\[
 D_i=A_0'(y_i)(\pi y_i-b_1)(\pi y_i-b_2).
\]
For the unit scalar entries \(V_i\) and consistent fifth-root
choices of the residue equations,
\[
 v\left(\sum_{A_0(y_i)=0} y_i^j D_i^{-6/5}V_i\right)
                    =(53/5-j)\delta\qquad(0\le j\le11).
\]
The [large-group exclusion](PLANAR_AXIAL_LARGE_GROUP.md) uses
these twelve conditions to rule out the split.

## Inputs and notation

Use the [compulsory collision](PLANAR_AXIAL_SEVENTEEN.md#why-some-roots-must-collide)
and its notation. Put \(D=AU,\ G=U^2/A^5\), so that
\(G'/G=t/D\). The degrees are \(26,65\), and \(G-1\) has
order \(90\) at infinity. Normalize at a colliding place as
in the theorem. Let \(T=v(t)>0\). The residue equations are
\[
           \sum_{A(x_i)=0}g(x_i) A'(x_i)^{-6/5}V_i=0
                                \qquad(\deg g\le11).           \tag{1}
\]
The fifth-root choices are fixed. The \(V_i\) are scalar units
with reductions in \(\{1,10\}\) after common normalization.
Their [formula and local arithmetic](PLANAR_AXIAL_SEVENTEEN.md#scalar-arithmetic-at-seventeen)
will be used below.

Separate the roots by reduction, calling the groups obtained children.
First suppose some children are unbalanced. The reduction of
\(G\) is the seventeenth power of the signed product with
exponents \((2u-5a)/17\) at the centers. As in the
[contact bound](PLANAR_AXIAL_SEVENTEEN.md#following-the-contact-through-smaller-groups),
all child weights are multiples of seventeen and there are no
singletons. The product with divided exponents has contact at
least \(\lceil90/17\rceil=6\) with one at infinity, so both
its degree and the number of its distinct zeros and poles
less one are at least six. The
[checker](verify_axial_twenty_six.py) enumerates all unordered
lists subject to these bounds. There are eight. In the table
\(H_a\) denotes the pair in the following list with first
entry \(a\),
\[
 (0,17),\ (1,11),\ (5,4),\ (8,3),\ (11,2),\ (14,1),\ (17,0).
\]

| Row | Children |
|---:|---|
| 1 | \(H_0^3 H_5^3 H_{11}\) |
| 2 | \(H_0^3 H_5^2 H_8^2\) |
| 3 | \(H_0^2 H_1^2 H_5^2 H_{14}\) |
| 4 | \(H_0^2 H_1^2 H_5 H_8 H_{11}\) |
| 5 | \(H_0^2 H_1^2 H_8^3\) |
| 6 | \(H_0 H_1^4 H_5 H_{17}\) |
| 7 | \(H_0 H_1^4 H_8 H_{14}\) |
| 8 | \(H_0 H_1^4 H_{11}^2\) |

All sizes are at most seventeen. Hence \(T\le1\), distances
within a child of size \(m\) have valuation \(T/(m-1)\),
and the weights in (1) have valuation \(-6(a-1)T/(5(m-1))\)
there, by the [distance argument](PLANAR_AXIAL_SEVENTEEN.md#distances-and-the-first-five-rows).
The positive magnitudes for \(a=1,5,8,11,14,17\) in units
of \(T\) are \(0,3/5,21/25,1,39/35,6/5\).

## The children with eight, eleven or fourteen roots

In rows 1, 4 and 8 test on one \(H_{11}\) with powers through
one about a root of that child. In row 8 multiply also by the
square of a linear factor at one root of the other \(H_{11}\).
The other magnitudes after this multiplication where needed
are at most \(\max(21/25,1-2/12)<1-1/12\).
Thus the [eleven-root test](PLANAR_AXIAL_SEVENTEEN.md#eleven-roots-of-the-first-factor)
gives its two-point contradiction. In rows 2 and 5 take one
\(H_8\) with powers through two and a cubic at one root of
each other \(H_8\). The competing magnitudes are at most
\(\max(3/5,21/25-3/10)<21/25-2/10\). The
[eight-root test](PLANAR_AXIAL_SEVENTEEN.md#eight-roots-of-the-first-factor)
applies. These tests use degree at most eight.

In rows 3 and 7 take the single \(U\)-root of \(H_{14}\) as
zero. Normalize a root of an \(H_5\) or \(H_8\) respectively
to one. The reduced product with divided exponents has degree
six and contact six. Its monic numerator differs by a constant
from its monic denominator \(p(X)\).

* In row 7, \(p=X^4(X-1)^2\). The one double zero of the
  numerator must be \(4/6=12\) in the residue field, by
  differentiation. Its four simple zeros have monic polynomial
  \(g=(p-p(12))/(X-12)^2\). Use multiplier \((1-X)^5\).
* In row 3, \(p=X^4(X-1)(X-h)\), where \(h\) is the second
  \(H_5\) center. The two double zeros are the distinct roots
  of \(Q=X^2-5(1+h)X/6+4h/6\). The coefficient of \(X\) in
  \(p\bmod Q\) must vanish. It equals
  \(3(h+1)(h-2)(h-9)(h^2+7h+1)\), and \(Q\) has
  discriminant \(4(h^2+7h+1)\). This leaves \(h=-1,2,9\).
  The remaining simple zeros have monic polynomial
  \(g=(p-(p\bmod Q))/Q^2\). Use the square of a linear factor
  at one root of each \(H_5\), normalized at zero.

Multiply these tests by \(X^j\) for \(0\le j\le6\).
The competing magnitudes are at most \(21/25-5/10\) or
\(3/5-2/8\), both below \(2/5\). For the
[fourteen-root calculation](PLANAR_AXIAL_TWENTY_TWO.md#the-first-four-top-rows)
write \(B\) for the exterior factor of \(A\), \(E\) for that
of \(D\), and \(M\) for the multiplier, all reduced and
normalized at zero. Put \(u=g/g(0)\). Up to terms of degree
at least seventeen the data are

| Row | \(B\) | \(E\) | \(M\) |
|---:|---|---|---|
| 7 | \((1-X)^8u\) | \((1-X)^{11}u^{12}\) | \((1-X)^5\) |
| 3 | \(R^5u\) | \(R^9u^{12}\) | \(R^2\), where \(R=(1-X)(1-X/h)\) |

The omitted \(H_0\) factors are seventeenth powers. For the
inverse series \(F\) of the coordinate given by the reduced
residue equations with exterior factor \(E\), the checker computes
\[
 [Y^{10}]F^6 M(F)
     \left(\frac{F'}{B(F)(F/Y)^{14}}\right)^{6/5}.
\]
It gives \(6\) in row 7 and \(6,3,14\) in row 3 for
\(h=-1,2,9\), respectively. Thus the tenth column is independent
of the first six. The [frequency argument](PLANAR_AXIAL_SEVENTEEN.md#separation-of-the-first-surviving-terms)
detects a valuation at most \(-2T/5\), excluding both rows.

## A pure group of seventeen at unit valuation

In row 6 take a root of \(H_{17}\) as zero and a root of
\(H_5\) as one. Now \(p=X^5(X-1)\) and the numerator has
one double zero, at \(5/6=15\). Put
\(g=(p-p(15))/(X-15)^2,\ u=g/g(0)\).
The reduced exterior factors for \(H_{17}\) are
\[
 B=(1-X)^5u,\qquad
 E=(1-X)^9u^{12}(1-X/15)^{17}.
\]
Here \([X^{16}]E^{-1}=9\). Write \(D_e(0)\) for the actual
constant term of the monic outside product of \(D\). The
sum of residues of \(dX/D\) on this child equals \(-85/t\).
Multiplying by \(D_e(0)\) and reducing gives \(9\), so \(T=1\).

Use the [seventeen-root coordinate](PLANAR_AXIAL_TWENTY_TWO.md#seventeen-separated-terms)
with \(E\) in the reduced equations. Thus
\(\theta(x_i)=\lambda z_i\), with \(v(\lambda)=1/16\) and
\(\{z_i\}=\{0\}\cup\mu_{16}\subset\mathbb Q_{17}\).
In particular the product of the sixteen nonzero \(x_i\)
divided by \(\lambda^{16}\) reduces to \(-1\). Evaluating
\(t=-5A'(0)U(0)\) shows \(t/(5\lambda^{16}D_e(0))\) reduces
to one. Consequently \(-17/\lambda^{16}\) reduces to \(9\).
For a primitive seventeenth root of unity \(\zeta\) put
\(\eta=\zeta-1\). Then \(\eta^{16}/17\) reduces to \(-1\)
by the cyclotomic polynomial. Hence
\[
      d=\overline{\lambda/\eta},\qquad d^{16}=1/9=2,\qquad
                          d^{17^4}=-d,                        \tag{2}
\]
since \(2^4=-1\) modulo seventeen.

Use \(X^j(1-X)^4\), \(0\le j\le7\). The competing magnitudes
are at most \(3/5-4/8=1/10\). After removing the common
factor of valuation \(-6/5\), the child vector is
\[
        \sum_{n\ge0}\lambda^n S_n L_n,\qquad
        S_n=\sum v_i z_i^n .
\]
Here \(v_i\) are the scalar units times fifth roots of unity
and, for nonzero \(z_i\), a factor \((-16)^{-6/5}\) chosen
congruent to one modulo seventeen. The reduced columns
\(\bar L_n\) through \(n=16\) are the coefficients of
\[
     F^j(1-F)^4
     \left(\frac{F'}{B(F)(F/Y)^{17}}\right)^{6/5},
                      \qquad 0\le j\le7,
\]
with \(F\) the inverse of the reduced \(\theta\).
All entries are in \(\mathbb F_{17}\), including the entry
\(j=0,n=16\). Indeed the degree-seventeen coefficient of
\(F\) disappears in \(F'\) on reduction and contributes
nothing through degree sixteen to the seventeenth power.
The checker finds the eight odd columns independent and the
first eight even columns independent. In the unique dependence
of the even columns, normalized to end with one, the coefficients
at indices \(2,4,\ldots,16\) are
\[
                       11,\ 7,\ 12,\ 4,\ 3,\ 9,\ 3,\ 1.
\]
Only rows \(j>0\) are needed to check these eight coefficients,
since column zero is the first coordinate vector.

Some \(S_n\), \(0\le n\le16\), is a unit by the Vandermonde
matrix on the \(z_i\). The minimum of \(v(S_n)+n/16\) is
therefore at most one. Terms beyond sixteen and all exterior
terms have larger valuation.

First the reductions of all \(v_i\) must agree. Otherwise one of
\(S_0,\ldots,S_7\) is a unit, as follows. The reductions are
in \(\mu_5\{1,10\}\) after common scaling. Group them by
fifth root of unity. The only \(\mathbb F_{17}\)-linear
relation among the five roots up to scale is their sum, since
seventeen has order four modulo five. Thus if the first eight
sums vanish, the five vectors of sums with coefficients \(1,10\)
are equal. If all five groups occur, the two smallest together
have at most six elements, contradicting Vandermonde independence
on their union. If some group is empty, every nonempty group
needs at least nine elements, so just one occurs. In that group
the zeroth sum forces the number of entries \(10\) to be zero
or seventeen. This proves the assertion. A unit among the first
eight would confine the minimum to these eight triangular
columns, preventing cancellation.

Divide all entries by one of them. They now arise either all
from the simple scalar class at seventeen, or all from the
four ramified classes, by the
[scalar table](PLANAR_AXIAL_SEVENTEEN.md#scalar-arithmetic-at-seventeen).
The fifth-root factors from the reductions agree. Each entry
is \(\zeta^{j_i}\) times a unit differing from one by an element
of valuation at least \(1/4\). Moreover the normalized entries
belong to an unramified extension of \(\mathbb Q_{17}(\zeta)\)
of degree dividing four. Here are details for the ramified
classes. Their common local splitting field \(N_v\) is totally
ramified of degree four. Their moment ratios differ from one
by valuation at least \(1/4\), and their leading coefficient
ratios by valuation at least \(5/4\), by the scalar table.
For such a leading coefficient ratio \(1+b\), a seventeenth
root congruent to one to valuation at least \(1/4\) lies in
\(N_v\). Substitute \(1+\varpi Z\) with \(\varpi\) a uniformizer
and divide the equation by \(17\varpi\). The reduced equation
is linear with coefficient one, so lifts simply. Other roots
differ by powers of \(\zeta\).
Finally \(N_v\) is generated by a fourth root of \(17a\) for
a unit \(a\) in \(\mathbb Q_{17}\). Indeed choose \(a\) lifting
the residue of \(\varpi^4/17\) and adjust \(\varpi\) by a
fourth root of a unit reducing to one. Dividing this generator
by \(\eta^4\) leaves a fourth root of a unit, obtained in an
unramified extension of degree dividing four since
\(\mu_4\subset\mathbb Q_{17}\).

Thus the minimum is \(m/16\) for an integer \(m\le16\).
Divide the sum by \(\eta^m\) and reduce. Each surviving
coefficient is \(d^n\) times an element of
\(\mathbb F_{17^4}\), using \(S_n/\eta^{m-n}\) at the minimum.
By (2), applying the \(17^4\)-power map separates the odd and
even columns. Independence rules out any odd minimizer, and
the even relation requires both indices sixteen and fourteen.
It follows that \(m=16\) and \(v(S_{14})=2/16\).
But for \(0\le n\le15\) we must have \(v(S_n)>1/16\),
using the absence of the odd index fifteen. The constant
vector contributes zero in this range except at zero, where
its sum is seventeen. Subtracting it, dividing by \(\eta\)
and reducing gives
\[
                 \sum j_i \bar z_i^n=0\qquad(0\le n\le15).
\]
The kernel is one-dimensional and contains the constant
vector by the power sums on \(\mathbb F_{17}\). All phases
therefore agree. This forces \(v(S_{14})\ge1/4\), a contradiction.
All eight unbalanced rows are excluded.

## Pole orders in a balanced split

Suppose now that every child is balanced. Use \(k\) for the
size parameter of a balanced group, so its counts are \(2k,5k\).
Let \(q\) denote the order at infinity of the first nonzero
reduction of its signed product minus one in its own coordinate,
after dividing out the minimum coefficient valuation. Recall
[the contact inequalities](PLANAR_AXIAL_SEVENTEEN.md#following-the-contact-through-smaller-groups).
For \(1\le k\le12\) an upper bound \(q_k\) is obtained by
taking the maximum of the following bounds.

* The distinct-reduction bound \(7k-1\).
* The maximum of the divided-exponent bound over unbalanced
  splits, or zero for an empty list.
* For every nontrivial partition of \(k\), the sum of the
  bounds on its parts, taking zero if there is no partition.

The checker computes in order
\[
           6,\ 13,\ 20,\ 27,\ 34,\ 41,\ 51,\ 57,\ 68,\ 74,\ 85,\ 91.
\]
Write \(p_k=17\lfloor q_k/17\rfloor\).

Let \(e\) be the minimum coefficient valuation of \(G-1\).
The reduction \(H\) after division by this scale has order
at least \(90\) at infinity. Its poles at the child centers
have orders at most \(q_k\), by the proof of the balanced
contact inequality. More explicitly, the reductions of the
individual child products minus one at minimum valuation
contribute separate principal parts. The pole order at an
active child is the largest index attaining that valuation
in its expansion about its center.

The equation \(G'=tG/D\) gives \(e\le T\), by integrality
of the derivative after scaling. If \(e<T\), then \(H'=0\),
so each pole order is a multiple of seventeen. But every
nontrivial partition of thirteen has sum of \(p_k\) strictly
below ninety. Hence \(e=T\), and \(H'\) is a nonzero constant
over the reduced \(D\). At each child of size \(7k\), \(H\)
must have a pole of order at least \(7k-1\). If its order
is larger, the order must be a multiple of seventeen.
The case \(k=5\) is impossible since a derivative cannot
have a term of degree \(-35\) at the center in characteristic
seventeen.

Consequently the sum of the bounds \(\max(7k-1,p_k)\) is
at least ninety. Of the partitions of thirteen, fourteen
pass these tests. Each has one part \(k=7,9,11\) or \(12\)
and all other parts \(l\le6\). The large part must have pole
order \(p_k=51,68,85,85\), respectively. Indeed the smaller
ones have order \(7l-1\), and with only these ordinary orders
the total would be too small. The only possible multiple of
seventeen above the ordinary order and at most \(q_k\) is
the one displayed.

Each small child has distinct reductions in its own coordinate.
Otherwise a split into balanced groups would give \(q<7l-1\)
by the sum bound, and the unbalanced bound is also strictly
smaller for \(l\le6,\ l\ne5\). For such a child all pairwise
differences therefore have valuation \(T/(7l-1)\) by evaluation
of the logarithmic derivative. In particular its \(A\)-root
derivatives have valuation \((2l-1)T/(7l-1)\).

## Excluding large parts seven, nine and eleven

Fix one of these three large parts. Its pole order at the parent
is \(p_k=q_k>7k-1\). It must split into unbalanced children.
Indeed distinct reduction is impossible by the contact bound.
If it split into balanced children, its own normalized reduction
would have zero derivative. To see this, in its coordinate the
logarithmic derivative is the full one, with numerator of
valuation \(\nu=T-(7k-1)\delta\), minus the outside logarithmic
derivative. Here \(\delta>0\) is the smallest valuation of a
difference in the large part. The outside term is regular
on the unit disc. At an inside root the residue of the full
one is the given weight. More precisely, for the inside
denominator \(D_C\) and normalized exterior denominator \(E_o\)
the full one equals \(t_C/(D_C E_o)\), with \(v(t_C)=\nu\).
Modulo \(D_C\) the numerator of the inside logarithmic derivative
over \(D_C\) is therefore \(t_C E_o^{-1}\). The inverse is
integral there and reduces to one. The numerator has degree
less than \(\deg D_C\), so division by \(t_C\) gives an integral
polynomial reducing to one. The derivative of the inside
product thus has coefficient valuation \(\nu\). If the product
minus one also had minimum valuation \(\nu\), its normalized
reduction would have derivative a nonzero constant over
\(\bar D_C\), forcing contact at most \(7k-1\). A larger
minimum is impossible by differentiation. This proves the
zero derivative assertion. The pole orders of this reduction
would then be bounded by \(p_i\) for parts \(i\) of a nontrivial
partition of \(k\). Every such sum is strictly below \(q_k\),
as checked in the enumeration.

The unbalanced split now gives a nonconstant reduction of the
large part's product \(G_C\), of contact \(q_k\). In its own
coordinate put \(G_C-1=\sum_{j\ge1} g_j X^{-j}\). On passing
to the parent coordinate about the corresponding center, the
coefficient valuations become \(v(g_j)+j\delta\). Index
\(q_k\) attains the minimum \(T\) and \(g_{q_k}\) is a unit.
Thus
\[
             T=p_k\delta,\qquad
             \nu=(p_k-7k+1)\delta,\qquad
             v(g_j)\ge(p_k-j)\delta.                          \tag{3}
\]

In this coordinate the local derivative weights use the monic
inside \(A\)-factor and an exterior factor reducing to one.
The child sizes in the relevant unbalanced partitions are
at most seventeen, so the distance argument applies in this
coordinate with \(0<\nu\le1\). The earlier tests give a polynomial of degree at most \(J\)
with integral coefficients for which the inside sum has
valuation at most \(-c\nu\), with the following constants.

| \(k\) | \(J\) | \(c\) |
|---:|---:|---:|
| 7 | 2 | \(16/25\) |
| 9 | 6 | \(2/5\) |
| 11 | 9 | \(1/5\) |

Here the statement holds also with an extra fixed polynomial
multiplier reducing to a nonzero constant. For \(7,9\) use the
[six partitions and residue tests](PLANAR_AXIAL_SEVENTEEN.md#distances-and-the-first-five-rows).
The eight-root test through two detects a term of valuation
at most \((-21/25+2/10)\nu\), and the eleven-root test
through one gives at most \((-1+1/12)\nu\).
The fourteen-root test gives at most \(-2\nu/5\).
For \(11\) use the [five partitions](PLANAR_AXIAL_TWENTY_TWO.md#the-first-four-top-rows).
Their tests depend on reduced exterior factors, unchanged
by the new outside factors and multiplier. In particular for
the child of seventeen the first seventeen columns still
detect a valuation at most \((-6/5+1)\nu\), provided the
local valuation calculation persists.

Here is the necessary check for that calculation. The normalized
outside denominator \(E_o\) reduces to one, so the separated
residue at the child of seventeen still gives \(0<\nu<1\).
The reversed inside \(A\)-factor still has \(v(a_i)\ge\nu\)
in the [five-coefficient proof](PLANAR_AXIAL_TWENTY_TWO.md#five-coefficients-in-the-last-row),
using the full reciprocal differential with exterior denominator
\(E_o\). Translations inside the large part and unit scalings
preserve (3), since changing the center by an integral amount
in its coordinate only mixes in lower indices with integral
coefficients. The inside \(U\)-factor is monic of degree 55.
Multiply its reversed polynomial by \(G_C^{-1/2}\) expanded
at infinity to recover the reversed inside \(A\)-factor to
power \(5/2\). Thus (3) gives
\[
              v(c_j)\ge\nu+(76-j)\delta\qquad(72\le j<76).
\]
Also \(v(c_{76})=\nu\). Indeed the sum of the inside signed
powers of order \(76\) divided by \(t_C\) is the sum of
residues of \(X^{76}dX/(D_C E_o)\) and reduces to one,
since \(\deg D_C=77\). This is the coefficient of order
\(77\) in \(G_C'/G_C\) divided by \(t_C\). By (3) the
coefficient before division agrees with \(-76g_{76}\) up
to valuation strictly above \(\nu\), giving the assertion
by the inverse square root. In this case \(\delta=\nu/9\).
The four valuation bounds for \(j<76\) are strictly above
\(\nu+(307/4913)\nu\). They therefore leave every leading
balance in the five-coefficient proof unchanged, including
the final row 75. This gives \(\nu=4913/5220\) and the same
separation by the factor \(29\) in the denominator.

To use the tests globally, write \(X=x_0+\pi Y\) with
\(v(\pi)=\delta\) from the large part to the parent.
For each small part \(l\) fix a root \(b_l\) in that part,
using separate factors for repeated parts. Include the
multiplier \(\prod_l(X-b_l)^{d_l}\) with the following powers.

* For \(k=7\) use one in each small part.
* For \(k=9\) use one for \(l=1\) and two otherwise.
* For \(k=11\) use zero for \(l=1\) and one otherwise.

The multiplier reduces to a nonzero constant in \(Y\).
For a local test \(H(Y)\) of degree at most \(J\), the
polynomial \(\pi^J H((X-x_0)/\pi)\) has integral coefficients
in \(X\). Include the multiplier just chosen. The large part
gives a sum of valuation at most
\[
       \left(J-\frac65(2k-1)\right)\delta-c\nu.
\]
Each term in a small part has valuation at least
\[
             \left(d_l-\frac65(2l-1)\right)\frac{T}{7l-1}.
\]
In each of the thirteen partitions with \(k=7,9,11\) the latter
bound is strictly higher and \(J+\sum d_l\le11\), as checked
by rational arithmetic. This contradicts (1).

## The remaining two groups

Only \(k=12\) and \(l=1\) remain. The large part has pole order
\(85\). Thus with the same expansion as in (3),
\[
             T=v(g_{85})+85\delta\ge85\delta.
\]
If its children are unbalanced, its reduction is nonconstant
and the contact bound gives \(q\le85\). The pole order forces
\(q\ge85\), so \(g_{85}\) is a unit. Distinct reduction would
give \(q\le83\), which is impossible. If instead all children
are balanced, all coefficients have positive valuation. The
zero derivative argument above applies since \(q\ge85>83\).
To support that contact the sum of \(p_i\) for the next parts
must be at least \(85\). The only partitions of twelve still
possible are \((1,11),(3,9),(5,7)\), each with sum \(85\).
We now rule out all three, using the derivative before
reduction. Denote the two parts by \(l,k\) with \(l<k\).
The normalized contact is exactly 85, and the pole order
at the larger part is exactly \(p_k\). Put \(e=v(g_{85})\),
the minimum coefficient valuation of \(G_C-1\). It is positive
in this balanced case. In the coordinate of the group of
size 84, the numerator valuation of the full logarithmic
derivative is
\[
                        \nu=T-83\delta=e+2\delta.
\]
The larger part \(k=7,9,11\) must itself split with unbalanced
children, by the zero derivative and pole sum argument for
these three sizes above. That argument only needs that the
part has attained pole order \(p_k=q_k\) at its parent.
Consequently in its own coordinate the coefficient at index
\(p_k\) is a unit. If \(\delta'\) is the smallest valuation
of a difference in this part in the coordinate of the group
of size 84, scaling its principal part gives
\(p_k\delta'=e\). Its own numerator valuation is therefore
\[
        \nu'=\nu-(7k-1)\delta'
             =2\delta+(p_k-7k+1)\delta'>2\delta.
\]
Some child has nonzero integer weight divisible by seventeen
and of absolute value below \(17^2\). Taking the sum of reciprocal denominator
residues on such a child gives \(\nu'\le1\).
In particular \(\nu<e+1\).

Normalize the two centers to zero for \(k\) and one for \(l\)
in the coordinate of the group of size 84. As proved above
by taking the logarithmic numerator modulo the inside
denominator, \(G_C'/t_C\) reduces to
\[
                      \frac{1}{X^{7k}(X-1)^{7l}},
                 \qquad v(t_C)=\nu ,
\]
since \(G_C\) reduces to one. Here \(G_C\) refers to the product
on all 84 roots. Expand about zero on the annulus outside the
roots reducing to zero and inside the unit circle. Every
coefficient of \(G_C-1\) has valuation at least \(e\).
Indeed the normalized numerator is integral and each inside
denominator factor is inverted in negative powers using its
root of positive valuation. Each outside factor is inverted
in nonnegative powers using its unit constant term. On this
annulus the expansions converge, and for each fixed exponent
the coefficient sums converge as the negative indices tend
to minus infinity. They reduce to the corresponding Laurent
coefficients of the reduced rational function. The same
reasoning applies to \(G_C'/t_C\) by its integral expression
over a monic denominator.

For \(n\equiv1\bmod17\) the coefficient of \(X^{-n}\) in
\(G_C'/t_C\) has valuation at least \(e+1-\nu>0\), by
termwise differentiation. Yet for the reduced rational
function the indicated coefficient, up to sign, is
\(\binom{7l+i-1}{i}\) with \(i=7k-n\). The three choices are

| \(k\) | \(l\) | \(n\) | \(i\) | Binomial modulo seventeen |
|---:|---:|---:|---:|---:|
| 11 | 1 | 69 | 8 | 11 |
| 9 | 3 | 52 | 11 | 7 |
| 7 | 5 | 35 | 14 | 1 |

All are nonzero. This contradiction rules out a balanced
second split. Thus \(T=85\delta\), proving the split theorem.

For the corollary the two small-class derivatives have
valuation \(T/6\) and their ratio reduces to \(-1\), by their
common exterior factors and the opposite internal differences.
The corresponding powers with exponent \(-6/5\) therefore
have ratio reducing to a fifth root of unity. Multiplication
by the scalar entries and the test \(X^j\) cannot give a ratio
reducing to \(-1\). Indeed \(b_1,b_2\) both reduce to one,
and none of \(1,10,1/10\) is minus a fifth root of unity
in characteristic seventeen. Thus their sum has valuation
exactly \(-T/5\). On each large-class root,
\(A'(x_i)=\pi^{23}D_i\). Removing the common factor of
valuation \((j-138/5)\delta\) from that part of (1)
gives \((138/5-j)\delta-T/5=(53/5-j)\delta\), as claimed.

Run `python3 verify_axial_twenty_six.py` here with python-flint.
The checker imports the preceding partition enumeration and
series computation. It verifies the lists, the reduced
coefficient and rank tests, and the degree and valuation
inequalities. The arguments about normalized reductions,
the scalar extension and the application of the residue
equations are written proofs. Internal replay used Python
3.12.3 and python-flint 0.9.0.
