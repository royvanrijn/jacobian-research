# The large group excludes twenty-six axial roots

**Theorem PlanarAxialLargeGroupExclusion.**
For a hypothetical noninvertible characteristic-zero planar
Keller pair of partial degrees \(16,24\), the squarefree factor
\(A\) in \(h=A^{28}\) cannot have \(26\) roots. Thus \(r=\deg A\)
is even and at least \(30\), and the geometric degree \(21r\)
is at least \(630\).

**Corollary PlanarPartialTwentyFourCutoffTwentyFiveTwenty.**
Over a field of characteristic zero a planar Keller pair with
both partial degrees at most \(24\) in one variable is invertible
if the leading coefficient of every member of partial degree
\(24\) has degree strictly below \(2520\) in the other variable.
The same numerical criterion using differential orders implies
generation by a first Weyl algebra pair with nonzero scalar
commutator.

The [forced split](PLANAR_AXIAL_TWENTY_SIX.md) leaves a group
with 24 roots of \(A\). The exterior pair of roots prescribes
twelve moment valuations there. We use these conditions together
with two ways to extract more information in residue characteristic
seventeen. First, the seventeenth signed power sum gives local
coefficient tests even on groups too large for the distance
argument. Second, in the last case a rational primitive after
removing a seventeenth power fixes the first change in the
exterior centers. That change contradicts the local coefficient
test before reduction.

## The group of 84 roots

Suppose \(r=26\) and use the notation of the forced split.
Work above seventeen at a colliding place with \(v(17)=1\).
In the coordinate of the large group \(C\) its 84 roots have
unit diameter. Write \(A_0,U_0\) for the monic factors on its
\(24,60\) roots, \(D=A_0U_0,\ G_C=U_0^2/A_0^5\), and \(E_o\)
for the exterior denominator normalized at zero. Thus
\[
  \sum_{\text{all roots}}\frac{w_i}{X-x_i}
          =\frac{t_C}{D E_o},\qquad \nu=v(t_C)=2\delta>0,
\]
where \(\delta\) is the scale valuation of \(C\) in its parent,
and \(w_i=-5,2\) on the two types of root. All nonconstant
coefficients of \(E_o\) have valuation at least \(\delta\).
The pole of order 85 in the
[proof of the split](PLANAR_AXIAL_TWENTY_SIX.md#the-remaining-two-groups)
gives
\[
 G_C-1=\sum_{j\ge1} g_j X^{-j},\qquad
             v(g_j)\ge(85-j)\delta,\qquad v(g_{85})=0.         \tag{1}
\]
Indeed each coefficient acquires a factor of valuation
\(j\delta\) in the parent and the minimum is \(85\delta\).
These bounds hold after integral translations and unit scalings
because lower indices enter higher ones with integral coefficients.

For \(A_0(x_i)=0\), use the weights \(D_i^{-6/5}V_i\) of the
[forced moments](PLANAR_AXIAL_TWENTY_SIX.md), with the actual
exterior \(A\)-factors in \(D_i\). Their product as a polynomial
in \(X\) reduces to a nonzero constant. The units \(V_i\)
are the scalar entries of the
[collision theorem](PLANAR_AXIAL_SEVENTEEN.md#the-two-sets-of-data).
By linearity, for any integral test polynomial \(f\) we have
\[
 v\left(\sum_{A_0(x_i)=0} f(x_i)D_i^{-6/5}V_i\right)
 \ \ge\
 \begin{cases}
  3\nu/10 &\deg f\le10,\\
  -\nu/5  &\deg f\le11 .
 \end{cases}                                                   \tag{2}
\]
These inequalities persist under the same coordinate changes.

At least one child of \(C\) is unbalanced. Each child has size
\(m=a+u\ge2\) with \(a,u\) the counts on \(A_0,U_0\) and
\(\ell=(2u-5a)/17\) integral. The reduced \(G_C\) is the
seventeenth power of the signed product with exponents \(\ell\)
at the distinct centers. By (1) this latter product has contact
five with one at infinity. Its degree is at least five and at
least six exponents are nonzero. Taking a child with nonzero
\(\ell\), the [separated residue formula](PLANAR_AXIAL_CLUSTERS.md#a-logarithmic-differential-at-its-conductor-prime)
gives \(\nu\le1\), since \(v(17\ell)=1\).

The [checker](verify_axial_large_group.py) enumerates lists
with sums \(24,60\) and exactly these necessary bounds, using
the [earlier partition enumeration](verify_axial_seventeen.py).
There are 38 rows. Their numbers below start at one in the
lexicographic order of the lists of **pairs**, each list sorted
by \(a\) then \(u\). For clarity we display them in full.
A lone integer \(a\) denotes the unique pair of size at most
seventeen in this list with that first count,
\[
 (0,17),\ (1,11),\ (2,5),\ (5,4),\ (7,9),\
 (8,3),\ (11,2),\ (14,1),\ (17,0).
\]

| Row | Children | Row | Children |
|---:|---|---:|---|
| 1 | 0, 0, 0, 5, 5, 14 | 20 | 0, 1, 1, 1, 5, (16,6) |
| 2 | 0, 0, 0, 5, 8, 11 | 21 | 0, 1, 1, 1, 7, 14 |
| 3 | 0, 0, 0, 8, 8, 8 | 22 | 0, 1, 1, 1, 8, (13,7) |
| 4 | 0, 0, 1, 1, 5, 17 | 23 | 0, 1, 1, 1, (10,8), 11 |
| 5 | 0, 0, 1, 1, 8, 14 | 24 | 0, 1, 1, (3,16), 5, 14 |
| 6 | 0, 0, 1, 1, 11, 11 | 25 | 0, 1, 1, (3,16), 8, 11 |
| 7 | 0, 0, 1, 2, 5, 5, 11 | 26 | 0, 1, (2,22), 5, 5, 11 |
| 8 | 0, 0, 1, 2, 5, 8, 8 | 27 | 0, 1, (2,22), 5, 8, 8 |
| 9 | 0, 0, 1, 5, 5, 5, 8 | 28 | 0, (1,28), 5, 5, 5, 8 |
| 10 | 0, 0, 1, 5, 5, (13,7) | 29 | (0,34), 1, 5, 5, 5, 8 |
| 11 | 0, 0, 1, 5, 7, 11 | 30 | 1, 1, 1, 1, 1, 2, 17 |
| 12 | 0, 0, 1, 5, 8, (10,8) | 31 | 1, 1, 1, 1, 1, 5, 14 |
| 13 | 0, 0, 1, 7, 8, 8 | 32 | 1, 1, 1, 1, 1, 8, 11 |
| 14 | 0, 0, (3,16), 5, 5, 11 | 33 | 1, 1, 1, 1, 1, (19,5) |
| 15 | 0, 0, (3,16), 5, 8, 8 | 34 | 1, 1, 1, 1, (3,16), 17 |
| 16 | 0, 1, 1, 1, 2, 5, 14 | 35 | 1, 1, 1, (2,22), 5, 14 |
| 17 | 0, 1, 1, 1, 2, 8, 11 | 36 | 1, 1, 1, (2,22), 8, 11 |
| 18 | 0, 1, 1, 1, 5, 5, 11 | 37 | 1, 1, (1,28), 5, 5, 11 |
| 19 | 0, 1, 1, 1, 5, 8, 8 | 38 | 1, 1, (1,28), 5, 8, 8 |

For **any** child of size \(m\le17\) the distance argument
in [the collision proof](PLANAR_AXIAL_SEVENTEEN.md#distances-and-the-first-five-rows)
applies, even with larger siblings. It uses only the reciprocal
residue bound, the size of the chosen child and unit exterior
factors. All differences inside it have valuation \(\nu/(m-1)\).
For \(a>0\) the weight valuation there is
\(-6(a-1)\nu/(5(m-1))\).

The following 22 rows fall directly to the
[eight- and eleven-root tests](PLANAR_AXIAL_SEVENTEEN.md#eleven-roots-of-the-first-factor):
\[
  2,3,6,7,8,9,11,13,14,15,17,18,19,25,26,27,28,29,32,36,37,38.
\]
Kill the \(A_0\)-roots of every child of size above seventeen
with their linear factors. If there is a child with eleven
\(A_0\)-roots, choose one and test powers through one about a
root there. Include a squared linear factor at a root of each
other such child. Otherwise take an eight-root child, test
powers through two and include a cubic at a root of each other
eight-root child. In each row the checker verifies degree at
most ten and that all competing valuations are strictly higher
than the selected valuation even at the last power. The latter
is negative. The nonvanishing test therefore contradicts (2).

## A coefficient test at a large child

Put the center of a child of size \(m\ge18\) at zero and let
\(E\) denote the product of the other reduced factors of \(D\),
up to nonzero scale. Then
\[
                         [X^{m-18}]E^{-1}=0.                  \tag{3}
\]
In fact write \(S_j=\sum w_i x_i^j\) on this child. The sum
of the residues of \(X^j dX/(D E_o)\) there is \(S_j/t_C\)
and is integral. Thus \(v(S_1)\ge\nu\). The polynomial
\(S_{17}-S_1^{17}\) is divisible by seventeen over the integers
and each root has positive valuation. Consequently
\(v(S_{17})>\nu\), using \(\nu\le1\). Reducing this residue
sum gives (3).

This rules out seven more rows.

* Rows 12 and 23 have \(m=18\), so the constant coefficient
  would vanish.
* In rows 10, 20, 22 put the indicated large child at zero
  and a negative center at one. Write \(p\) for the monic
  denominator of the divided product. It has degree five,
  so the numerator equals \(p\) plus a constant. In row 10
  we have \(p=X^3(X-1)(X-h)\). The two double zeros are the
  roots of \(Q=X^2-4(1+h)X/5+3h/5\). The coefficient of
  \(X\) in \(p\bmod Q\) is
  \(-(h+2)(h+5)(h+7)(h+9)\). The discriminant of \(Q\)
  is \(2(h+2)(h+9)\), leaving \(h=10,12\).
  Put \(g=(p-(p\bmod Q))/Q^2\). At \(m=20\), (3) on
  \(E=(X-1)^9(X-h)^9g^{12}\) gives the nonzero value 16
  for both choices.
  In rows 20 and 22 use \(p=X^r(X-1)^{5-r}\) with \(r=4,3\),
  respectively, and \(g=(p-p(r/5))/(X-r/5)^2\).
  On \(E=(1-X)^{17-2r}g^{12}\) the coefficients in (3)
  are \(5,4\), respectively. Here and below a factor at a
  size-seventeen center may be omitted in these low degrees
  after normalizing its constant term.
* Rows 24 and 34 have a child \((3,16)\) at a center \(z\).
  We need \(E'(z)/E(z)=0\) in untranslated coordinates.
  In row 24 use \(p=X^4(X-1)\) with the negative centers at
  zero and one, and \(g=(p-p(11))/(X-11)^2\). The point \(z\)
  is a simple root of \(g\). Clearing the denominators of
  \(15/z+9/(z-1)+12g''(z)/(2g'(z))\) gives a polynomial
  coprime to \(g\). In row 34 take the negative center at
  zero and the five positive centers at the fifth roots of
  unity. The logarithmic derivative is \(12\cdot 2/z\)
  by applying the same formula to \(X^5-1\). Neither row
  satisfies (3).

## Six rows with a fourteen-root child

In rows 1, 5, 16, 21, 31 and 35 use the single \(U_0\)-root
of \((14,1)\) as zero and choose a root in another negative
child as one. Use the
[fourteen-root calculation](PLANAR_AXIAL_TWENTY_TWO.md#the-first-four-top-rows).
Here \(B,E,M\) denote the reduced exterior \(A_0\)-factor,
the reduced exterior \(D\)-factor and the test multiplier
normalized at zero. We have \(E=B^{12}\) through degree sixteen
since \(m\equiv12a\bmod17\) at each other center. A factor
of \(M\) at a center is taken at an actual root there, and
in row 35 both actual \(A_0\)-roots of \((2,22)\) are used
to kill that child. The table gives a unit entry in column
ten in a row of index at least six. All entries use tests
\(X^jM\) through the indicated power.

| Row | \(B\) | \(M\) | Power \(j\) | Entry |
|---:|---|---|---:|---|
| 1 | \(R^5\) | \(R^2\) | 6 | \(14,5\) |
| 5 | \((1-X)^8 u\) | \((1-X)^5\) | 6 | \(13,7\) |
| 16 | \((1-X)^5 u(1-bX)^2\) | \((1-X)^2\) | 8 or 9 | no common zero |
| 21 | \((1-X)^7 u\) | \((1-X)^2\) | 6 | \(15\) |
| 31 | \((1-X)^5(1+bX^4(X-1))\) | \((1-X)^2\) | 8 | \(1\) |
| 35 | \((1-X)^5 u(1-X/11)^2\) | \((1-X)^2(1-X/11)^2\) | 6 | \(3\) |

Here are the center calculations.

* In row 1 the degree-six denominator is \(X^4(X-1)(X-h)\).
  The numerator is a square of a monic cubic and differs from
  this denominator by a polynomial of degree at most one.
  Matching degrees five through three determines the cubic.
  Degree two then gives a nonzero multiple of
  \((h-6)(h-3)(h-1)^2\). Take \(h=6,3\) in that order and
  \(R=(1-X)(1-X/h)\).
* In row 5 the denominator is \(p=X^4(X-1)^2\). The numerator
  has two double zeros with monic polynomial \(Q=X^2+aX+b\).
  Hence \(p\bmod Q^2\) has degree at most one. For use also
  in row 4, let \(p=X^{6-t}(X-1)^t\), \(t=1,2\).
  The two equations in \(b\) are
  \[
   (6a+2t)b-4a^3-3ta^2-2(t-1)a=0,\quad
   3b^2-(2ta+2(t-1))b-3a^4-2ta^3-(t-1)a^2=0.
  \]
  The checker eliminates \(b\) with the first equation,
  verifying that its coefficients are coprime and that the
  resulting polynomial splits in the prime field. Excluding
  repeated roots and centers zero and one gives
  \((a,b)=(1,8),(15,10)\) for row 5. Take \(u\) to be the
  quotient of \(p\) by \(Q^2\) normalized at zero.
* In rows 16, 21 and 35 use \(p=X^4(X-1)\) and \(u\) the
  normalization at zero of \((p-p(11))/(X-11)^2\).
  In row 16 the extra balanced center is \(1/b\).
  In row 31 all five positive centers are simple zeros of
  \(p\) plus a constant, giving the factor displayed.

For the variable entries the
[coefficient extraction](PLANAR_AXIAL_SEVENTEEN.md#the-weight-expansion)
gives the coefficient at index \(10-j\) in
\[
      M B^8 C^{10},\qquad
      [X^i]C=\frac{14}{14-i}[X^i] B^{-12}\quad(0\le i\le10).
\]
Indeed the exponent \((42+10-14)/14\) reduces to ten and
\(-1/2\) reduces to eight. The checker uses only the coefficients
of degrees one and two for these entries. It reverts the reduced
coordinate directly in the fixed cases.

Thus the tenth column is independent of columns zero through
five. The [frequency argument](PLANAR_AXIAL_SEVENTEEN.md#separation-of-the-first-surviving-terms)
detects a valuation at most \(-2\nu/5\). The other nonzero
terms have valuations strictly higher. In units of \(\nu\)
the largest competing magnitudes after multiplication are at
most \(3/5-2/8\) for a five-root child, \(21/25-5/10\) for
an eight-root child, \(12/25-2/15\) for the seven-root child,
and \(1/5\) for a balanced two-root child. All test degrees
are at most eleven. This contradicts (2).

## Two rows with a pure seventeen-root child

Rows 4 and 30 both contain \((17,0)\), centered at zero.
We use the
[seventeen-root expansion and scalar argument](PLANAR_AXIAL_TWENTY_SIX.md#a-pure-group-of-seventeen-at-unit-valuation)
with the following data.

* In row 4 take a root of \((5,4)\) as one. In the quadratic
  calculation above use \(p=X^5(X-1)\), giving
  \((a,b)=(3,11),(4,13),(8,4)\). With the same normalized
  quotient \(u\) we have \(B=(1-X)^5 u\) and
  \(E=(1-X)^9 u^{12}\) through degree sixteen. The reduced
  coefficient \([X^{16}]E^{-1}\) takes the values \(2,3,15\).
* In row 30 scale the five positive centers to the fifth roots
  of unity. The center \(a\) of \((2,5)\) has residue zero
  for the reciprocal denominator differential because its
  signed weight is zero. Thus
  \[
       [Z^6]((a+Z)^5-1)^5
                 =11a^4(a^5-14^5)(a^5-7^5)^2=0.
  \]
  Indeed the other denominator is \(X^{17}(X^5-1)^{12}\)
  and its seventeenth powers only affect the constant scale
  through degree six. By scaling by a fifth root of unity we
  may take \(a=14,7\). Put \(R=1-X/a\). Then
  \(B=(1-X^5)R^2,\ E=(1-X^5)^{12}R^7\). The coefficients
  \([X^{16}]E^{-1}\) are \(16,8\), respectively.

The nonzero coefficients force \(\nu=1\) by the residue
\(-85/t_C\). Write \(\eta=\zeta_{17}-1\), and use
\[
  \sum_{n\ge0}\lambda^n S_n L_n,\qquad
  S_n=\sum_i v_i z_i^n,\qquad
  v(\lambda)=1/16,\quad \{z_i\}=\{0\}\cup\mu_{16}
\]
for the child vector after division by the factor of valuation
\(-6/5\). For a test multiplier with reduction \(M\), the
reduced columns through sixteen are coefficients of the
following series. Here \(F\) inverts the reduced coordinate
from the residue equations with factor \(E\), so
\([X^{16-j}](\theta/X)^j E^{-1}=0\) for \(1\le j\le15\)
and \(F=\theta^{-1}\). We use
\[
   W_j=F^j M(F)\left(\frac{F'}{B(F)(F/Y)^{17}}\right)^{6/5}.
\]
As before, the \(v_i\) include the chosen fifth roots of unity
and a unit correction congruent to one modulo seventeen.
Write \(m=\min_n(n+16v(S_n))\le16\), by Vandermonde
independence. Take \(M=(1-X)^4\) through \(j=7\) in row 4
and \(M=1\) through \(j=11\) in row 30. The competing terms
have valuations at least \(-1/5\) before division. Therefore
a surviving minimum \(m<16\) contradicts (2), even allowing
test degree eleven.

As in the cited argument, unequal reductions of the \(v_i\)
give a unit among the first eight sums, with no possible
cancellation by triangularity. Normalize by one entry, so
all reduce to one. The ratios then belong to an unramified
extension of \(\mathbb Q_{17}(\zeta_{17})\) of degree dividing
four and \(m\) is an integer. The scalar field statement here
concerns ratios after a common reduction is established.
In row 4 a minimum below sixteen
cannot cancel. In fact for \(r=[X^{16}]E^{-1}\) the reduction
\(d\) of \(\lambda/\eta\) satisfies \(d^{16}=1/r\).
Since \(r^4\ne1\), the fourth or eighth iterate of Frobenius
sends \(d\) to \(-d\), fixing the normalized scalar residues
after division by powers of \(\eta\). The even and odd columns
at the minimum separate. The checker verifies rank eight for
each parity among indices zero through fifteen.

### First variations of the scalar entries

We will rule out \(m<16\) also in row 30 and determine the
entries when \(m=16\) in either row. The following precision
in the [scalar table](PLANAR_AXIAL_SEVENTEEN.md#scalar-arithmetic-at-seventeen)
is useful. After common scaling we can write
\[
                  v_i=\zeta_{17}^{j_i} u_i (1+O(17))
\]
where \(O(17)\) has valuation at least one, and either all
\(u_i=1\) or they are ratios of units in the same totally
ramified quartic extension \(N_v\). In the latter case choose
a uniformizer \(\varpi\) with \(\varpi^4=17a\), \(a\) a
rational 17-adic unit, as in the earlier scalar argument.
Each \(u_i\) reduces to one. The reduction of \((u_i-1)/\varpi\)
distinguishes all four classes and takes values in a translate
of a nonzero multiple of \(\mu_4\).

Here are details. In the scalar table use \(Y=T-10\), and
denote its bracket and moment by \(b_{\rm sc},m_{\rm sc}\).
The reduction of \(Y^4/17\) is \(11\), with the four distinct
possible reductions of \(Y/\varpi\) differing by fourth
roots of unity. In \(b_{\rm sc}/17\) subtract the defining
quintic \(P(10+Y)\) to cancel the fourth-degree term modulo
\(17^2\). The difference from 260 divided by \(17Y\) reduces
to \(11-9-101\cdot11=13\) in the prime field. The derivative
of the polynomial \(m_{\rm sc}/17\) at ten reduces to \(13\),
as checked from the quintic table, and its value reduces to
four. Since the scalar leading coefficient is \(1/b_{\rm sc}\),
taking the near-one seventeenth root of a leading coefficient
ratio divides its first variation by seventeen. This follows
by expanding \((1+\varpi Z)^{17}\) as in the earlier argument.
The moment times the twenty-first power of this root therefore
has first relative variation between two classes equal to
\[
      \left(\frac{13}{4}-21\frac{13}{5}\right)
                 \frac{Y_i-Y_j}{\varpi}
                 =9\frac{Y_i-Y_j}{\varpi}
                      \quad\text{on reduction}.
\]
Here \(260\equiv5\). This proves the assertion.

Let \(J\) interpolate the phases \(j_i\) on the seventeen
\(\bar z_i\in\mathbb F_{17}\) with degree at most sixteen.
For valuations below one we can read the pure phase part
separately. Indeed modulo seventeen an integral quartic unit
has a unique expansion in \(1,\varpi,\varpi^2,\varpi^3\)
with prime-field digits, by successive subtraction. Put
\(\tau=\overline{\varpi/\eta^4}\). It has degree four over
\(\mathbb F_{17}\), since \(\tau^4\) is in the fourth-power
class of \(-11=6\) by \(Y^4/17\equiv11\) and
\(\eta^{16}/17\equiv-1\). The fourth power of \(6\) modulo
seventeen has order four, so \(\tau^{17}/\tau\) has order
four. For a fixed \(S_n\), expand each phase as
\((1+\eta)^{j_i}\) with representatives \(0\le j_i\le16\).
Among terms of weight \(k+4b<16\) from
\(\eta^k\varpi^b\), a nonzero first coefficient cannot cancel
against another \(b\), by the independence of the four
powers of \(\tau\). Each coefficient before the powers is
in \(\mathbb Z_{17}\), so a vanishing reduction contributes
nothing at any weight below sixteen. This also covers the
case of a single simple class, using just \(b=0\).

If \(d=\deg J\ge2\), let \(k=\lfloor16/d\rfloor\) and
\(n=16-kd\). The coefficient
\(\sum_i\bar z_i^n\binom{j_i}{k}\) is nonzero, by summing
a polynomial of degree sixteen with nonzero leading term
over the prime field. Thus \(m\le n+k\le8\). In row 30
triangularity already prevents cancellation at such a minimum.
We are left with affine phases in both rows.

With affine phases the pure phase coefficients with \(n+k<16\)
vanish, again by summing powers over the prime field. If the
quartic units vary, the polynomial on the \(\bar z_i\) giving
the first quartic digit has degree \(e\ge5\). A nonconstant
polynomial of degree at most four taking values in a translate
of a scaled \(\mu_4\) would satisfy a nontrivial equation of
degree at most sixteen on all seventeen points. The sum against
the power \(n=16-e\) now gives a nonzero quartic coefficient
at weight four. This forces \(m\le20-e<16\). In row 30 every
index attaining this minimum is at most eleven because all
contributing weights are at least four. Triangularity again
prevents cancellation. Row 4 already excluded \(m<16\).

It follows that the scalar classes agree and \(m=16\).
In row 4 retain the multiplier but stop at \(j=6\).
In row 30 now take \(M=R\), lifted with a linear factor at
a root of the balanced child, and stop at \(j=9\).
Competing valuations are strictly above \(-1/5\) and these
tests have degree at most ten. Remove the common constant
phase, writing \(J(X)=sX\). The entries for \(j\ge1\)
at weight sixteen, after division by \(\lambda^{16}\),
are the negatives of
\[
           \sum_{k=0}^{15}\frac{(s/d)^k}{k!}
                               [Y^{16-k}]W_j,\qquad
                   d=\overline{\lambda/\eta}.
\]
Indeed column zero contributes nothing on these rows. For
\(n=16-k\ge1\) the first possible phase term is the sum
of the leading degree-sixteen term, giving \(-s^k/k!\).
The checker finds constant gcd for the displayed polynomials
in \(s/d\) in each of the five cases. This contradicts (2)
and finishes both pure groups.
## The remaining child with nineteen roots

In row 33 there are five children \((1,11)\) and one
\(I=(19,5)\) of size 24. Put its center at zero. The divided
product has denominator \(X^5\) and numerator \(X^5\) plus
a nonzero constant. Thus the five other centers are a scaled
set of fifth roots of unity. By unit scaling arrange that
the product of their actual \(A\)-roots is one. The reduced
denominator on all 84 roots is \(X^{24}(X^5-1)^{12}\).
Its reciprocal differential has zero residue at zero, since
23 is not a multiple of five. Hence \(-85/t_C\) has positive
valuation and \(0<\nu<1\).

Write \(\epsilon\) for the smallest valuation of a difference
within \(I\). By the logarithmic derivative, \(23\epsilon\le\nu\).
First suppose equality holds. All differences in \(I\) then
have valuation \(\epsilon\).

### Centering and the coefficient at index 68

After translation inside \(I\) we may assume that the coefficient
at index seventeen of the reversed signed product
\[
             L_I(Z)=\prod_{i\in I}(1-x_i Z)^{w_i}
\]
is zero. To justify this, first take a root as origin and
divide the coordinates in \(I\) by a scalar of valuation
\(\epsilon\). In the scaled coordinates the coefficient after
a translation by \(-a\) is a polynomial in \(a\) of degree
seventeen with leading coefficient \(\binom{-85}{17}\), a
unit since \((1+Z)^{-85}\) reduces to \((1+Z^{17})^{-5}\).
All coefficients are integral, so a root is integral in a
finite extension. Undo the scaling. The new origin preserves
\(v(x_i)\ge\epsilon\) on \(I\). Restore the exterior product
normalization by unit scaling. All contact bounds persist.

Let \(b(Z)=\prod_{j=1}^5(1-b_j^* Z)=1-Z^5+\sum_{j=1}^4 b_j Z^j\)
for the exterior \(A\)-roots \(b_j^*\). Write
\[
                         L(X)=G_C(X)/b(1/X)^{17}.
\]
We claim \(L-1\) has coefficient valuation at least \(\nu\),
and the reduction \(J\) of \((L-1)/t_C\) satisfies
\[
     J'=\frac{1}{X^{24}(X^5-1)^{12}},\qquad J(\infty)=0 .
                                                               \tag{4}
\]
Here and below coefficient assertions for rational functions
can be read after clearing integral monic denominators whose
reductions are nonzero.

For each exterior child the eleven \(U\)-roots relative to
its \(A\)-root have power sums of valuation at least \(\nu\)
in degrees one through eleven, by taking sums of residues of
the full reciprocal denominator differential times the
corresponding powers. Newton's identities give the same bound
on their elementary symmetric functions. Thus the signed factor
of that child, divided by \((X-b_j^*)^{17}\), is one plus a
term of valuation at least \(\nu\). After division of this
error by \(t_C\), its reduction has pole order at most eleven
at that center and vanishes at infinity.

For the inside factor \(L_I(1/X)\), the signed power sums of
every positive order have valuation at least \(\nu\) by the
same residue argument. Logarithmic differentiation gives this
bound on its coefficients of indices one through 23 by the
integral recurrence at each index prime to seventeen and the
chosen zero at seventeen. For indices \(j>23\) the elementary
bound \(j\epsilon>\nu\) suffices. Thus after subtracting one
and dividing by \(t_C\) its reduction is a polynomial in \(1/X\)
of degree at most 23, with no term \(X^{-17}\). To see this
also as a rational reduction, the denominator in the variable
\(Z\) reduces to one. The factorization of \(L\) consists
precisely of these six normalized factors because the signed
weight of \(I\) is \(-85\). The reductions of their scaled
errors add. This proves the claimed bound and gives all the
poles of \(J\), including the missing term at zero.

For (4), the logarithmic derivative of \(G_C\) divided by
\(t_C\) reduces to the reciprocal of the reduced denominator
by the [inside numerator argument](PLANAR_AXIAL_TWENTY_SIX.md#excluding-large-parts-seven-nine-and-eleven).
The logarithmic derivative of the seventeenth power divided by
\(t_C\) reduces to zero since \(\nu<1\). This proves (4).

Define over the residue field
\[
  N(X)=\sum_{j=0}^5
   \frac{(-1)^{5-j}\binom5j}{5j-23} X^{5j-23},\qquad
  c=N(1)=12 .
\]
Then
\[
                        J=\frac{N(X)-cX^{17}}{(X^5-1)^{17}}.   \tag{5}
\]
Indeed the derivative is (4), and at any fifth root of
unity \(z\), \(N(z)=cz^{17}\). Since \(N'=X^{-24}(X^5-1)^5\),
the numerator vanishes there to order at least six. The pole
orders are therefore at most eleven. At zero there is no
term of order \(-17\), and the function vanishes at infinity.
The difference from \(J\) has zero derivative, hence can have
only poles of orders divisible by seventeen. The sole possible
order, seventeen at zero, was excluded. This proves (5).

In particular the first nonzero term at infinity is
\(-c X^{-68}\). In indices \(17,34,51,68\) the contact bounds
on \(G_C-1\) give valuations greater than \(\nu\).
Modulo errors of valuation greater than \(\nu\), the expansion
of \(b(Z)^{17}\) through degree 68 is \(1+\sum b_j^{17}Z^{17j}\)
since \(\nu<1\). Comparing \(G_C=b^{17}L\) gives
\[
          v(b_4)=\nu/17,\qquad v(b_1),v(b_2),v(b_3)>\nu/17.    \tag{6}
\]

### The seventeenth power sum contradicts (6)

Let \(E(X)\) be the actual product of the exterior factors
of the full denominator relative to \(I\), normalized at zero.
It includes the two roots of \(A\) and five of \(U\) outside
\(C\). Their normalized factors differ from
one by coefficients of valuation at least \(\delta=\nu/2\).
The eleven-root estimates above therefore give, up to errors
of valuation strictly greater than \(\nu/17\),
\[
  E(X)^{-1}=
  \left(1-X^5-\sum_{j=1}^4 b_j X^{5-j}\right)^{-12}.
\]
This is a power series at zero. Its coefficient of \(X^6\)
has valuation precisely \(\nu/17\), since the constant
specialization has no such term and the linear coefficient
on \(b_4\) is \(12\cdot13\), a unit. The coefficients in
degrees seven, eight and nine have valuation at least \(\nu/17\).

With \(S_j=\sum_{i\in I}w_i x_i^j\), the separated residue
formula gives, up to a common unit from the exterior normalization,
\[
   S_{17}/t_C=
      \sum_{j\ge0} h_j [X^{6+j}]E(X)^{-1},\qquad
   \sum h_j Z^j=\prod_{i\in I}(1-x_iZ)^{-1}.
\]
Indeed extract the coefficient of \(X^{-1}\) in the product
of \(X^{17}\), the reciprocal of the monic degree-24 inside
denominator expanded in negative powers, and the exterior
series. Equivalently apply partial fractions on the inside
roots to each polynomial truncation. Here \(h_0=1\) and
\(v(h_j)\ge j\epsilon\), so the series converges. Terms with
\(j\ge4\) have valuation at least \(4\nu/23>\nu/17\), and
indices one through three also give strictly higher valuations.
Consequently \(v(S_{17}/t_C)=\nu/17\).

On the other hand \(v(S_1)\ge\nu\) and the coefficients of
\(S_{17}-S_1^{17}\) as a polynomial in the inside roots are
divisible by seventeen. Homogeneity gives
\[
        v(S_{17}/t_C)\ge
              \min(16\nu,1+17\epsilon-\nu)>\nu/17,
\]
a contradiction.

### A further split inside the nineteen-root child

It remains to consider \(23\epsilon<\nu\). Rescale \(I\) to
unit diameter. The new numerator has valuation
\(q=\nu-23\epsilon\) with \(0<q<1\). Child weights are multiples
of seventeen. The only possible proper counts bounded by
\((19,5)\) are
\[
       (2,5),(5,4),(8,3),(11,2),(14,1),(17,0).
\]
Thus the new split is one of three pairs. Their sizes are
at most seventeen and the distance argument applies again.

Under the rescaling, each root of \(A\) in \(I\) contributes
a common derivative valuation \(18\epsilon\), and the
exterior factor reduces to a nonzero constant. If a local
test of degree at most ten detects a sum of negative valuation
in this new coordinate, multiply the translated test by the
tenth power of the scale to make its coefficients integral
in the coordinate of \(C\). The sum on \(I\) then has valuation
strictly below \((10-108/5)\epsilon<0\), whereas the five other
terms in \(C\) have valuation at least zero. This contradicts
the required moment bounds.

For \((11,2),(8,3)\) use the eleven-root test through one.
For \((14,1),(5,4)\) put the single \(U\)-root of the former
at zero and one root of the latter at one. Use the multiplier
\((1-X)^2\) and powers through seven. With exterior factors
\((1-X)^5,(1-X)^9\) the reduced tenth column has entry \(11\)
at row seven. The fourteen-root argument gives valuation at
most \(-2q/5\).

Finally consider \((17,0),(2,5)\), normalized at roots of the
first and second groups respectively. For the pure group use
the seventeen-root expansion with \(B=(1-X)^2,\ E=(1-X)^7\)
and powers zero through ten. The competing group has individual
valuations \(-q/5\), so after the common division for the pure
group its vector has valuation at least \(q\).
If the reduced scalar entries on the pure group are not all
equal, the triangular test through seven detects a valuation
strictly below \(q\). Otherwise normalize by one entry.
The \(S_n\) in the seventeen-root expansion now have valuations
in \(\frac1{16}\mathbb Z\) when nonzero, and \(S_{16}\) is
a unit. Since \(v(\lambda)=q/16\), tied indices differ by a
multiple of the reduced denominator of \(q\), which is at
least two. The checker verifies that for every modulus two
through sixteen each set of columns with indices congruent
modulo that modulus is independent on rows zero through ten.
Larger moduli yield singletons. Column sixteen is the vector
of ones. For its entry at row zero, the degree-seventeen
coefficient of \(F\) drops out of \(F'\) on reduction and
\((F/Y)^{17}\) is one through degree sixteen. Hence any minimum below \(q\) survives. At equality
the competitor reduces after scaling to a multiple of this
same column because its roots reduce to one. No other column
can participate in cancellation.

We check the coefficient of column sixteen. Let \(v_*\)
denote the common reduced scalar on the pure group, before
the normalization by one entry. Its sixteenth sum reduces
to \(-v_*\). The derivative of the monic inside \(A\)-factor
at zero is asymptotic to \(-\lambda^{16}\), meaning that
their ratio reduces to one. The corresponding \(U\)-value
reduces to \(-1\), so the local numerator is asymptotic to
\(-5\lambda^{16}\). Normalize the two \(A\)-roots in the
competing group by their midpoint and half-difference
\(\sigma\), giving roots \(\pm1\). The local reduced factors
are
\[
 P=X^2-1,\qquad Q=X^5-5X^3/2+15X/8,
 \qquad 2PQ'-5P'Q=-15/4.
\]
These follow by comparison from the top. The other seventeen
factors reduce to one at this center. Thus \(\sigma^6\)
is asymptotic to \(4\lambda^{16}/3\), and the two derivatives
are asymptotic to \(\pm2\sigma\). In comparing their weights
to the coefficient scale
\((-\lambda^{16})^{-6/5}\lambda^{16}\) of column sixteen,
the fifth powers of the ratios reduce to \(3/256=3\).
A fifth root of three is twelve in the prime field. Cancellation
would require
\[
       12(a\alpha+b\beta)=c\gamma,\qquad
       a,b,c\in\{1,10\},\quad\alpha,\beta,\gamma\in\mu_5 .
\]
The only relation among the five phases forces all three
phases to agree, and \(12(a+b)\) takes only \(7,13,2\).
This final contradiction excludes row 33.

## Consequences and replay

The [earlier cutoff](PLANAR_AXIAL_TWENTY_TWO.md) gives even
\(r\ge26\), and the [prime conductor test](PLANAR_AXIAL_CLUSTERS.md)
already excludes \(28\). Thus the first count left by these
arguments is \(30\). The [leading-root theorem](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md)
gives geometric degree \(21r\) and leading coefficient degree
\(84r\) on the degree-\(24\) member. The corollary at
\(84\cdot30=2520\) follows from the
[partial-degree reduction](PLANAR_PARTIAL_DEGREE_TWENTY_FOUR_PASSPORTS.md)
and [numerical Weyl transfer](PARTIAL_DEGREE_FOURTEEN_AND_WEYL_TRANSFER.md#the-weyl-to-plane-transfer-with-partial-degrees).
This does not settle unrestricted partial degree 24.

Run `python3 verify_axial_large_group.py` here with python-flint.
It imports the preceding scalar data, partition enumeration
and reduced series code. It checks the finite list, the
polynomial and residue calculations, and the rank and gcd
conditions. The valuation, primitive and transfer arguments
are written proofs. Internal replay used Python 3.12.3 and
python-flint 0.9.0.
