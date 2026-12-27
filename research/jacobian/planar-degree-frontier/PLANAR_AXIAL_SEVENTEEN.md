# A compulsory collision at seventeen for planar partial degrees (16,24)

**Theorem PlanarAxialSeventeenExclusion.**
For a hypothetical noninvertible characteristic-zero planar
Keller pair of partial degrees \(16,24\), the squarefree factor
\(A\) in \(h=A^{28}\) cannot have \(14,16,18\) or \(20\) roots.
In particular its degree \(r=2s\) is at least \(22\), and the
geometric degree \(21r\) is at least \(462\).

**Corollary PlanarPartialTwentyFourCutoffEighteenFortyEight.**
Over a characteristic-zero field, a planar Keller pair with
both partial degrees at most \(24\) in one variable is invertible
if the leading coefficient of each degree-\(24\) member has
degree strictly below \(1848\) in the other variable. The
corresponding condition using differential orders implies
generation by a first Weyl algebra pair with nonzero scalar
commutator.

The prime \(17\) comes from the scalar brackets. At this prime,
distinct reduction of the axial roots would make their field
too small locally to admit the scalar moments. A collision, on
the other hand, has to preserve a high order of contact at
infinity. We follow that contact through nested groups of
roots. For the four sizes in the theorem this leaves only
six configurations, all incompatible with the residue equations.
The argument needs neither symmetry nor primality of \(7s-1\).

## The two sets of data

Use [the axial normalization](PLANAR_AXIAL_TREE_CLASSES.md#counting-the-axial-covers)
and [the scalar field notation](PLANAR_AXIAL_GALOIS.md#the-residue-subspace).
We can choose algebraic monic \(A,U\) of degrees \(2s,5s\) with
\[
  2AU'-5A'U=t\ne0,\qquad
  D=AU,\qquad G=U^2/A^5,\qquad \frac{G'}G=\frac{t}{D}.
\]
The roots \(x_i\) of \(D\) are distinct. Give each weight
\(w_i=-5\) on \(A\) and \(w_i=2\) on \(U\).
Thus \(G=\prod (X-x_i)^{w_i}\) and \(w_iD'(x_i)=t\).
At infinity \(G-1\) vanishes to order \(7s-1\).
We call this order the contact with one. Logarithmic
differentials and the corresponding products of linear factors
also occur in [Bouw, Wewers and Zapponi, Section 4](https://arxiv.org/pdf/0801.1418v1).
Their good deformation data have a unique zero and conductor
prime to the residue characteristic. We work directly with the
product, including reductions in which it is a seventeenth power.

At each root \(x_i\) of \(A\) put \(d_i=A'(x_i)\). By
[residue compatibility](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#compatibility-between-different-high-roots),
there are nonzero weights satisfying
\[
   \sum_{x_i\text{ on }A} g(x_i)\,d_i^{-6/5} V_i=0
                       \qquad(\deg g\le s-2).                 \tag{1}
\]
The fifth-root choices are fixed across the equations.
Here \(V_i\) is a scalar moment divided by a common nonzero
factor. It belongs to the field
\[
   \mathcal L=N(\mu_5,\mu_{17}, (f_j/f_1)^{1/17}:1\le j\le5)
\]
of the [scalar scaling formulas](PLANAR_DERIVATIVE_CLASSES.md#the-field-of-the-moment-ratios).
The five normalized scalar classes have field \(N\), leading
coefficients \(f_j\), and moments \(m_j\). The entries available
for \(V_i\) are
\[
             m_j(f_j/f_1)^{21/17}\epsilon,\qquad
                        \epsilon\in\mu_{17},                  \tag{2}
\]
up to a common factor. Affine changes of the root coordinate
and restoration of monicity multiply the derivatives by a
common nonzero factor. They preserve (1) with these same
labels, allowing a common change of scale. This also follows
directly by changing the test polynomials \(g\).

## Scalar arithmetic at seventeen

Use \(v(17)=1\) and work in finite local extensions as needed.
The following calculation supplies three facts.

1. After a common rescaling the \(V_i\) are units with reductions
   in \(\{1,10\}\).
2. The residue degree of the scalar field \(\mathcal L\) at
   any place above \(17\) is prime to three.
3. For each ordered pair of distinct classes \(j,l\) there is
   a place of \(N\) at which \(v((f_j/f_l)^{16}-1)=1\).

Here are the exact inputs and a verification. In the
[monic gauge](PLANAR_TWO_ROOT_LAURENT_MATCHING.md#matching-the-middle-coefficient)
write the monic scalar polynomials as \(E(z^2),zF(z^2)\),
with \(E,F\) of degrees seven and ten and \([X^6]E=1\).
In this paragraph \(F\) is already divided by the original
leading coefficient \(f_j\). Then
\[
  EF+2XEF'-3XE'F=b,\qquad b=E(0)F(0)=1/f_j,\qquad
  m=2[X^6](X F^2 E'\bmod E).
\]
The [checker](verify_axial_seventeen.py) gives a quintic \(P\)
for \(T=E(0)\), and \(E_1,\ldots,E_5\) in
\(\mathbb Q[T]/P\). The table can be obtained by expressing the
[degree-35 first block](PLANAR_PARTIAL_DEGREE_TWENTY_FOUR_PASSPORTS.md#excluding-both-exact-laurent-polygon-systems)
in the gauge \([X^6]E=1\). Direct verification suffices.
The checker proves irreducibility modulo 67, recovers \(F\)
by the top ten rows, checks the complete equation, and computes
\(m\). The five distinct values of \(T\) exhaust the five classes,
so \(N\) is the splitting field of \(P\). In particular we may
choose the embedding sending any given class to any specified
root of \(P\).

The polynomials representing \(b/17,m/17\) are integral at 17.
Modulo 17 we have \(P=16T(T-10)^4\). The simple root lifts
to \(T_0\equiv-17\bmod 17^2\), with
\[
                 b(T_0)/17\equiv203\bmod 289,\qquad
                 m(T_0)/17\equiv16\bmod17.
\]
At the other four roots write \(T=10+Y\). Modulo \(289\),
\[
 \begin{aligned}
 P(10+Y)&=136+153Y+170Y^2+153Y^3+228Y^4+101Y^5,\\
 b(10+Y)/17&=107+187Y+238Y^2+204Y^3+228Y^4 .
 \end{aligned}
\]
Thus \(v(Y)=1/4\) by the two lowest terms. Each such root
generates a totally ramified extension of degree four.
All four belong to that extension, since substituting \(Y Z\)
for \(Y\) in \(P(10+Y)/17\) reduces to a nonzero multiple of
\(1-Z^4\), which splits simply over \(\mathbb F_{17}\).
In particular the local degree after adjoining the remaining
generators of \(\mathcal L\) divides \(4\cdot4\cdot16\) times
a power of seventeen. At these four roots \(b/17\) differs
from \(107-136\equiv260\bmod289\) by an element of valuation
strictly greater than one, and \(m/17\equiv4\) in the residue
field. Since \((203/260)^{16}\equiv52\bmod289\), the desired
valuation is one when one class is the simple root and the
other is any of the four. The residue ratio in (2), relative
to the simple class, is
\((4/16)(203/260)^{21}=10\) in \(\mathbb F_{17}\).
Indeed taking a seventeenth root is unique on reductions and
fixes this prime field. This proves all three facts.

## Why some roots must collide

**Proposition PlanarAxialSeventeenCollision.**
For any root count there is a place above \(17\) where the
roots of \(AU\), normalized by sending two maximally distant
roots to zero and one, do not all have distinct reductions.

Otherwise choose one fixed pair of roots as anchors for the
algebraic representative. At every place over 17 all differences
then have valuation zero, since all original distances are equal
at that place. This normalization works simultaneously at all
places. Let \(K\) be generated by the roots of \(A\) and \(\mu_5\)
over \(\mathbb Q\).

The normalized roots of \(D\) lie locally in an unramified
extension. Indeed the coefficients of orders \(1,\ldots,7s-2\)
of
\[
                     \prod_i(1-x_i Z)^{w_i}
\]
vanish. These are integral equations, including for negative
weights. In row \(j\) the derivative in an unanchored root is
\(-w_i x_i^{j-1}\), by the vanishing lower coefficients and
logarithmic differentiation in that root. The Jacobian is
an invertible weighted Vandermonde even in rows divisible by
17. The simple reduction lifts over an unramified field by
successive linear solves, uniquely even in a ramified extension.
Consequently \(K\) is unramified above 17.

This contradicts both alternatives of the
[quartic field theorem](PLANAR_AXIAL_PHASES.md). The quartic
subfield of the seventeenth cyclotomic field is totally ramified
at 17 by the Eisenstein polynomial for \(\zeta_{17}-1\).
For a proposed radical of \(f_j/f_l\) use the place of \(N\)
from the third scalar fact and extend to \(KN(\mu_{17})\).
The ramification index there is prime to 17, since adjoining
\(K\) locally is unramified. If \(\alpha^{17}=f_j/f_l\),
then \(x=\alpha^{16}\) reduces to one and \(v(x^{17}-1)=1\).
Expanding at one shows \(17v(x-1)=1\), impossible in that
value group. This proves the proposition.

## Following the contact through smaller groups

**Proposition PlanarAxialSeventeenPartitions.**
For \(7\le s\le10\), a collision as in the proposition forces
one of the six rows below, possibly inside a smaller disc.
The entries are counts of \(A,U\) roots in each residue class
after rescaling that disc to unit diameter.

| Number \(2k\) of \(A\)-roots in the disc | Pairs \((a,u)\) |
|---:|---|
| 14 | \((8,3),(5,4),(1,11),(0,17)\) |
| 14 | \((11,2),(1,11)^3\) |
| 18 | \((8,3),(5,4)^2,(0,17)^2\) |
| 18 | \((11,2),(5,4),(1,11)^2,(0,17)\) |
| 18 | \((8,3)^2,(1,11)^2,(0,17)\) |
| 18 | \((14,1),(1,11)^4\) |

An exponent on a pair means repetition. Start with the entire
set of roots. In any nonsingleton group, normalize by two of
its maximally distant roots and separate by reduction. The
resulting classes are its children. The process is finite.
Call a group balanced if its weights sum to zero. A balanced
group of size \(7k\) has \(2k\) roots of \(A\) and \(5k\) of
\(U\). Write \(G_B\) for the product of the linear factors
with their signed exponents over a balanced group \(B\).
It tends to one at infinity, in any affine coordinates.

In the normalized coordinate of \(B\), the identity for the
logarithmic derivative of the full product takes the form
\[
           \sum_{i\in B}\frac{w_i}{X-x_i}
              +\sum_{i\notin B}\frac{w_i}{X-x_i}
              =\frac{t_B}{D_B E_o}.                           \tag{3}
\]
Here \(D_B\) is the monic product
of the inside factors with multiplicity one, and
\(E_o=\prod_{i\notin B}(1-X/x_i)\). All outside roots have
negative valuation, so the outside term reduces to zero
and \(E_o\) reduces to one. At any inside root
\(t_B=w_i D_B'(x_i) E_o(x_i)\).

If the inside reductions are distinct, the reduced logarithmic
derivative is a nonzero constant divided by \(\bar D_B\).
The reduced contact is therefore at most \(7k-1\), since a
higher contact would force a higher order for the derivative
at infinity. If there is a collision, \(v(t_B)>0\) and no
child is a singleton. The reduced logarithmic derivative is
zero, so each child weight \(2u-5a\) is a multiple of 17.
If some weights are nonzero, set \(\ell_i=(2u_i-5a_i)/17\)
and let \(l\) count the nonzero ones. The reduction of \(G_B\)
is the seventeenth power of the corresponding product with
exponents \(\ell_i\). Since \(|\ell_i|<17\), the latter has
nonzero logarithmic derivative with denominator of degree
\(l\), hence contact at most \(l-1\). Its degree gives another
bound. Thus the reduced contact is at most
\[
                     17\min(l-1,\textstyle\sum_{\ell_i>0}\ell_i).
                                                                  \tag{4}
\]

Here is why a high contact survives passage through balanced
children. For any balanced group in its own coordinate, divide
\(G_B-1\) by a scalar of valuation equal to the smallest valuation
of its numerator coefficients, using its monic integral
denominator. Write \(q_B\) for the order at infinity of the
resulting nonzero reduction. This is the first index at which
the Laurent expansion of \(G_B-1\) at infinity attains its
minimum coefficient valuation, since the reversed denominator
is an integral unit with constant term one. For the entire set
\(q_B\ge7s-1\). If the reduction of \(G_B\) is nonconstant,
\(q_B\) is exactly its reduced contact.

Suppose all children \(C\) are balanced. In the parent coordinate
\(G_C\) reduces to one. After dividing \(G_C-1\) by its own
minimum coefficient scale, its reduction has a single pole at
the child's center, of order at most \(q_C\). Indeed, if
\(X=c+\lambda Z\) with \(v(\lambda)>0\) sends the child's
coordinate to the parent's, each coefficient of \(Z^{-j}\)
in the child expansion acquires the factor \(\lambda^j\)
in the expansion in \((X-c)^{-1}\). Indices above \(q_C\)
cannot attain the new minimum. The center \(c\) is integral
and translation preserves the coefficient norm. In the product
\(\prod_C G_C-1\) only the linear terms of smallest valuation
survive after normalization. Their poles are distinct, so
they cannot cancel. The order of their sum at infinity is
at most its total pole degree. We have proved
\[
                            q_B\le\sum_C q_C.                  \tag{5}
\]
In particular if \(q_B\ge7k-1\), some child of size \(7k'\)
has \(q_C>7k'-1\), since there are at least two children.

Descend as long as all children are balanced. A proper group
reached this way has strict excess, so cannot have distinct
reductions. At the top we already know there is a collision.
For \(k=1,\ldots,10\) the maximum of (4), with zero for an
empty list, is respectively
\[
                 0,\ 0,\ 17,\ 17,\ 34,\ 34,\ 51,\ 51,\ 68,\ 68.
\]
The checker enumerates unordered lists with sums \(2k,5k\),
each size at least two, weights divisible by 17 and some
weight nonzero. Keeping the high-contact cases just established
gives exactly the six rows. In particular the equality at
\(k=5\) cannot suffice in a proper group.

## Distances and the first five rows

Fix the disc \(B\) found above. Retain the normalized coordinate
of (3), writing the same letters for the transformed polynomials
made monic. Put \(\nu=v(t_B)>0\). For any child of size \(m\),
let \(W=2u-5a\). The sum of residues there of
\(dX/(D_B E_o)\) is \(W/t_B\). This is integral by the
[residue formula for a separated group](PLANAR_AXIAL_CLUSTERS.md#a-logarithmic-differential-at-its-conductor-prime).
Indeed one inverts the outside factor modulo the monic child
factor and reads its last coefficient. Thus \(\nu\le1\) by
any nonzero \(W\) in the table.

All child sizes satisfy \(2\le m\le17\). All pairwise differences
within such a child have valuation \(\nu/(m-1)\). To prove this
take the minimum valuation \(\delta\) in the child. By (3)
we have \((m-1)\delta\le\nu\). If strict, rescale that child
to unit diameter. The new numerator constant in (3) then has
valuation strictly between zero and one, since the outside
factors in the previous coordinate are units at the child.
The new reductions have weights divisible by 17 as above.
The sums of residues of the reciprocal denominator differential
reduce to zero, since an integer multiple of 17 divided by
the new constant has positive valuation. This is impossible.
Indeed, for a reduced monic denominator of degree \(m\le17\)
with at least two distinct roots, zero residues permit
integration of its higher partial fractions. The primitive
vanishing at infinity has denominator degree at most \(m-2\),
whereas differentiation of its first term forces order \(m-1\).
Thus equality holds, and (3) at each root gives the assertion.

On scaling a child to unit diameter, (3) now reduces to
\[
             2P Q'-5P'Q=\text{nonzero constant}              \tag{6}
\]
over \(\overline{\mathbb F}_{17}\), with \(P,Q\) the monic
reduced child factors of degrees \(a,u\) for \(A,U\).
This use of \(P,Q\) is local to the child. In particular
\(P'(\beta)\) is proportional to \(1/Q(\beta)\) on the roots
of \(P\).

To apply (1), first multiply the test function by
\(A_{\rm out}(X)=\prod_{x_i\notin B,\ x_i\text{ on }A}(1-X/x_i)\).
This kills all outside terms and reduces to one. The derivatives
of the monic inside factor of \(A\) then give the weights in
(1) up to a common scalar and unit factors reducing to one.
The free test degree is
\[
                      s-2-2(s-k)=2k-s-2 .
\]
This is at least two when \(k=7\) and at least six when \(k=9\).
In a child with \(a>0\) the weight valuation, after the common
normalization, is \(-\nu\,6(a-1)/(5(m-1))\).
The positive magnitudes in units of \(\nu\), including zero,
are
\[
\begin{array}{c|ccccc}
 (a,u)&(1,11)&(5,4)&(8,3)&(11,2)&(14,1)\\ \hline
 6(a-1)/(5(m-1))&0&3/5&21/25&1&39/35 .
\end{array}
\]

In each of the first five rows take a child of largest magnitude,
either \((8,3)\) or \((11,2)\). Use test powers \((X-c)^j\)
for \(j=0,1,2\), with \(c\) a root in that child. In the
row with two \((8,3)\) children also multiply by \((X-b)^3\)
with \(b\) a root in the other one, within the free degree
bound. This adds at least \(3\nu/10\) to the weight valuations there.
The chosen child's individual terms, before any cancellation,
dominate the others after scaling the test powers to the
child coordinate. More precisely the other valuations exceed
\(-21\nu/25+j\nu/10\) or \(-\nu+j\nu/12\) respectively,
by the table. The other test factors reduce to a common
nonzero constant on the chosen child. Reducing the sums thus
gives, by (6),
\[
 \sum_{P(\beta)=0}\beta^j e_\beta\, Q(\beta)^{6/5}=0
      \quad(0\le j\le2),\qquad e_\beta\in\mu_5\{1,10\}.       \tag{7}
\]
The fifth roots may be chosen arbitrarily before multiplying
by \(e_\beta\). The three simultaneous conditions are unchanged
under any further affine normalization, by the basis of powers
through degree two.

### Eleven roots of the first factor

For \((11,2)\) put \(Q=X^2-1\). Comparing coefficients from
the top in (6) gives
\[
          P=X^{11}+3X^9+6X^7+10X^5+15X^3+4X .
\]
Indeed the multiplier on the term \(X^i\) at degree \(i+1\)
is \(4-5i\), nonzero for \(0\le i<11\). Directly,
\(P=X(X-5)(X+5)g(X)g(-X)\) for the irreducible polynomial
\(g=X^4+8X^3+12X^2+11X+12\).
Thus all roots and fifth roots of unity lie in
\(\mathbb F_{17^4}\). In this field
\[
         Q^{(17^4-1)/5}\bmod g=8X^3+16X^2+9X+2 .
\]
The four conjugate values on \(g\) are the four nontrivial
fifth roots of unity, since the value is nonconstant and
17 has order four modulo five. The values on \(g(-X)\) repeat
them under sign change and those on the three linear factors
are one. Under the \(17^4\)-power map the terms of (7) are
therefore eigenvectors with these eigenvalues, allowing zero
terms. Distinct eigenvalues separate by a Vandermonde matrix
on the iterated equations. Each nontrivial group has two roots.
The equations for \(j=0,1\) on these two distinct roots cannot
hold with nonzero weights.

### Eight roots of the first factor

For \((8,3)\) translate to \(Q=X^3+bX+c\). Comparing the
positive-degree terms in (6) from the top gives
\[
 \begin{aligned}
 P={}&X^8-3b X^6-3cX^5+6b^2 X^4-5bcX^3\\
     &+(7b^3+6c^2)X^2+4b^2cX-2b^4+4bc^2,\\
        &c(3b^3+8c^2)=0 .
 \end{aligned}
\]
Here \(6-5i\ne0\) for \(0\le i<8\), and the last equation is
the degree-one coefficient. Simplicity and scaling leave
\((b,c)=(1,0),(3,3)\). In the second case \(b^3=3c^2\),
so a scaling of the variable by \(c/b\) gives the displayed
choice.

The checker splits \(P\) and takes the fifth roots of the
eight \(Q(\beta)\) in \(\mathbb F_{17^4}\) and
\(\mathbb F_{17^{12}}\), respectively. For each of two halves
of four roots it forms the set of possible sums of the triples
in (7). Each half has \(10^4\) choices. Repetitions among
the sums on one side do not affect the test. The two sets
are disjoint after negating the sums on the second side.
This checks all choices in (7) for any fixed partition
into halves, independently of the order of the roots.

## The last row and the higher moments

The remaining child \((14,1)\) requires a different argument.
The first moments may cancel. Normalize its single \(U\)-root
to zero in the coordinate of \(B\) and one of the four other
centers to one. The reduced product on \(B\) has contact at
least \(7\cdot9-1=62\). It is the seventeenth power of the
product with negative exponent four at zero and positive
exponents one at the four outside centers. This degree-four
product has contact at least four, so the four centers are
exactly the fourth roots of unity. Write \(B_0=1-X^4\).
The outside factor of \(A\) relative to this child, normalized
at zero, reduces to \(B_0\). The normalized outside factor of
the full denominator reduces to \(B_0^{12}\), as each of the
four children has size twelve.

### Internal coordinates

We give the change of coordinate explicitly to allow for
outside roots and for \(\nu\) possibly less than one.
Let \(I\) be the 14 indices of \(A\) in the child. Choose
\(\theta(X)=X+q_2X^2+\cdots+q_{14}X^{14}\) with integral
coefficients so that
\[
              \sum_{i\in I}\theta(x_i)^j=0\qquad(1\le j<14).
                                                                  \tag{8}
\]
Indeed the root at zero contributes nothing to positive powers,
so after multiplying by \(-5/t_B\) the equations are sums of
residues of \(\theta^j dX/(D_B E_o)\) on this child.
The sums are integral polynomials in the \(q_i\). Up to a
common nonzero constant their reductions are
\[
               [X^{14-j}](\theta/X)^j B_0^{-12}=0 .
\]
In descending \(j\) the coefficient of the new unknown
\(q_{15-j}\) is \(j\), a unit. The triangular system lifts
by successive linear solves.

Set \(\lambda=\theta(x_{i_0})\) for one \(i_0\in I\).
Then \(v(\lambda)=\nu/14\). By (8) and Newton identities,
\(\theta(x_i)=\lambda z_i\) with the \(z_i\) precisely
the fourteen distinct fourteenth roots of unity in characteristic
zero. Let \(F\) be the integral compositional inverse of
\(\theta\) at zero, and \(Z(X)=\theta(X)/X\). On reduction,
through degree ten we have
\[
 \theta'(X)=Z(X)^{15} B_0^{-12},\qquad
 Z(X)^{-14}=C(X)=1+10X^4+12X^8 .                             \tag{9}
\]
For the first identity compare \(d\theta/\theta^{15}\)
and \(B_0^{-12}dX/X^{15}\). They have equal leading terms
and their residues after multiplication by \(\theta^j\)
agree for \(1\le j<14\) by (8) in its reduced residue form.
For the first differential these residues vanish by integrating
a power. The triangular powers determine all coefficients
through \(X^{-2}\). Differentiating \(\theta^{-14}\) gives
\([X^i]C=14[X^i]B_0^{-12}/(14-i)\) through degree ten.

### The weight expansion

Let \(A_e\) be the product of **all** factors of \(A\)
outside the child, each normalized at zero. Put
\[
    R(Y)=\prod_{i\in I}
        \frac{F(Y)-F(\lambda z_i)}{Y-\lambda z_i}.
\]
It is integral as a convergent series on the open unit disc
and reduces coefficientwise to \((F(Y)/Y)^{14}\).
At \(Y=\lambda z_i\) the corresponding divided difference
is \(F'(\lambda z_i)\). Hence, up to a common factor from
the outside normalization,
\[
 d_i=\lambda^{13}\,14 z_i^{13}\, A_e(x_i)
                         R(\lambda z_i)/F'(\lambda z_i).
\]
Since \((z_i^4)^5=z_i^{-78}\), the weight factor
\((z_i^{13})^{-6/5}\) is \(z_i^4\) times a fifth root of
unity. For tests \(A_{\rm out}(X)X^j\), \(0\le j\le6\),
the child sum in (1), after removing a common factor,
therefore equals
\[
  \sum_{i\in I} z_i^4 v_i W_j(\lambda z_i),\qquad
  W_j(Y)=F(Y)^j A_{\rm out}(F(Y))
             A_e(F(Y))^{-6/5} R(Y)^{-6/5} F'(Y)^{6/5}.        \tag{10}
\]
Use the unit branches reducing to constant term one, available
by the invertible fifth-power map on units congruent to
one (the derivative of \(T^5\) is \(5T^4\)). Each \(v_i\)
is a scalar unit from (2) times a fifth root of unity, after
common normalization. In particular all \(v_i\) belong to
the completion of \(\mathcal L\), even though the series
coefficients may lie in larger fields. With this normalization
the other four \(A\)-roots inside \(B\) contribute terms of
valuation at least \(39\nu/35\) after the same division, by
the valuation table. The roots outside \(B\) have already
been killed.

Let \(L_n=([Y^n]W_j)_{j=0}^6\). The reduction of \(L_n\)
for \(n\le6\) ends at coordinate \(n\), with value one there.
We also need the coordinate \(j=6\) of \(L_{10}\).
For \(Y=\theta(X)\) the reductions in (9) give
\[
 W_j(Y)=X^j Z(X)^{-42} B_0^3
                      \qquad\text{through degree ten}.
\]
Indeed \(A_{\rm out}\) reduces to one, \(A_e\) to \(B_0\),
and the exponents on \(Z,B_0\) before simplifying are
\(-6/5,66/5\), respectively. These equal \(-42,3\) in
characteristic 17, sufficient for powers of units through
degree ten. Extracting coefficients by the residue of
\(W_j(Y)dY/Y^{11}\) gives
\[
 [Y^{10}]W_6=[X^4] B_0^{-1/2} C^{(42+10-14)/14}=7
                       \quad\text{on reduction}.             \tag{11}
\]
Here \(3-12=-9\equiv-1/2\bmod17\). The residue change is
valid directly, since powers of pole order two through eleven
have primitives and \(dY/Y\) has residue one.

### Separation of the first surviving terms

Set \(S_n=\sum_{i\in I}v_i z_i^{4+n}\).
The vector of the seven child sums is
\(\sum_{n\ge0}\lambda^n S_n L_n\). We show its minimum
coordinate valuation is at most \(10\nu/14\), strictly below
\(39\nu/35\).

Choose one value \(v_*\) and put
\(\epsilon=\min_i v(v_i-v_*)\), possibly infinite.
The constant vector with entries \(v_*\) contributes zero to
the \(S_n\) for \(0\le n<10\), and \(14v_*\) at ten.
If \(\epsilon\ge1\) the tenth term alone gives the claim
by (11) and \(10\nu/14<1\).

Otherwise divide \(v_i-v_*\) by one difference of minimum
valuation and reduce, giving a nonconstant vector \(b_i\)
in a residue field of degree \(f\) prime to three.
At least one of the six sums
\[
                    \sum b_i\bar z_i^{4+n},\qquad 0\le n\le5
\]
is nonzero. Indeed raising to \(17^f\) propagates their
vanishing to every nonzero frequency modulo fourteen.
The order of 17 modulo fourteen is six, so for \(3\nmid f\)
its \(f\)-th power generates a group containing \(17^4\).
The orbits of \(4,\ldots,9\) under multiplication by \(17^4\)
cover \(1,\ldots,13\). Vanishing of those thirteen sums would
force the vector to be constant by Fourier inversion.

Let \(n_0\le5\) be the first index attaining \(v(S_n)=\epsilon\).
Earlier terms may have valuation larger than \(\epsilon\)
but smaller index. Among indices \(0,\ldots,9\), only those
through \(n_0\) can minimize \(v(S_n)+n\nu/14\). Their
reduced columns \(L_n\) are linearly independent by triangularity,
and \(L_{10}\) is independent of them by (11).
If \(\epsilon>0\), \(S_{10}\) is a unit. If \(\epsilon=0\),
the term at \(n_0\) already has valuation less than
\(10\nu/14\). Thus the minimum is at most \(10\nu/14\),
terms beyond ten cannot attain it, and the independence
just proved precludes cancellation at the minimum. This
contradicts (1) and excludes the final row.

## Consequences and replay

The [previous cutoff](PLANAR_AXIAL_CLUSTERS.md) forces even
\(r\ge14\). This proof eliminates the next four even root
counts. The [leading-root theorem](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md)
gives geometric degree \(21r\) and degree \(84r\) of the
leading coefficient of the member of partial degree 24.
The [partial-degree reduction](PLANAR_PARTIAL_DEGREE_TWENTY_FOUR_PASSPORTS.md)
and [numerical Weyl transfer](PARTIAL_DEGREE_FOURTEEN_AND_WEYL_TRANSFER.md#the-weyl-to-plane-transfer-with-partial-degrees)
therefore give the corollary at \(84\cdot22=1848\).
The collision proposition remains available at larger sizes.
The [next exclusion](PLANAR_AXIAL_TWENTY_TWO.md) treats \(r=22\).
Unrestricted partial degree 24 remains open.

Run `python3 verify_axial_seventeen.py` here with python-flint.
Add `--all-splits` to repeat the eight-root test on all 35
unordered partitions into halves for each of the two cubics.
The internal replay used Python 3.12.3 and python-flint 0.9.0.
The tables are checked by exact arithmetic. The descent of
contact, the valuation arguments and the transfer are written
proofs.
