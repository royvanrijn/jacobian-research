# Residues on the axial trees with six and eight roots

**Proposition PlanarAxialReductionTest.**
In the [derivative class setting](PLANAR_DERIVATIVE_CLASSES.md),
let \(A\) be an algebraic monic representative of the leading
factor of degree \(r\), up to affine change. Let \(N\) be the field
of the five normalized scalar classes. Suppose at a prime \(p\)
the coefficients of \(A\) are integral, the reduction is squarefree,
\(p\equiv1\bmod5\), and \(N\) embeds into \(\mathbb Q_p\).
Let \(\mathbb F_q\) contain the residue field of the chosen
place on the splitting field of \(A\) over \(\mathbb Q\). For each
\(\epsilon\in\mu_5\) form the monic polynomial
\[
  B_\epsilon=\gcd\!\left(A,(A')^{(q-1)/5}-\epsilon\right)
                    \quad\text{over }\mathbb F_q.
\]
A Keller completion requires every nonconstant \(B_\epsilon\)
to have degree at least \(r/2\). If two have degree \(r/2\),
then for either such \(B\)
\[
       \left(A'\cdot(A/B)^5\right)^{17(p-1)}
                      \bmod B \quad\text{is constant}.           \tag{1}
\]
Here and below the reduction test uses the same place for
the coefficients and roots of \(A\).

**Theorem PlanarSixEightRootExclusion.**
For a noninvertible characteristic-zero planar Keller pair of
partial degrees \(16,24\), the squarefree factor \(A\) in
\(h=A^{28}\) cannot have six or eight roots. These cases have
seven and thirty possible axial covers, respectively, and all
fail the reduction test at \(4021\). Together with the
[previous exclusions](PLANAR_DERIVATIVE_CLASSES.md), this forces
even \(r\ge10\) and geometric degree \(21r\ge210\).

**Corollary PlanarPartialTwentyFourCutoffEightForty.**
A planar Keller pair in characteristic zero with both partial
degrees at most \(24\) in the same variable is invertible when
the leading coefficient of every component of partial degree
\(24\) has degree strictly below \(840\) in the other variable.
The same numerical criterion for differential orders implies
generation by a first Weyl algebra pair with nonzero scalar
commutator.

## The reduction test

Use the [field of the moment ratios](PLANAR_DERIVATIVE_CLASSES.md#the-field-of-the-moment-ratios)
with \(K\) generated over \(\mathbb Q\) by the roots of \(A\)
and \(\mu_5\). An affine change of the other variable followed
by normalization of the outputs allows us to use the chosen
representative of \(A\) throughout. Embed \(KN\) at the chosen
place into an algebraic closure of \(\mathbb Q_p\).
The field \(N/\mathbb Q\) is Galois, so its image lies in
\(\mathbb Q_p\) under every such embedding. In the applications
below the coefficients lift in an unramified field and the
simple roots lift in the unramified extension with residue
field \(\mathbb F_q\).

Write \(d_a=A'(a)\). In the field \(L\) of the derivative
class proof the \(d_a\) belong to at most two fifth-power
classes and each contains at least \(r/2\) roots. Since
\([L:KN]\) is prime to five, a ratio that becomes a fifth
power there already is one over \(KN\), by taking norms.
All the derivatives are units at the chosen place, so every
such class stays together in the partition by \(B_\epsilon\).
This gives the first test.

When there are two groups of equal size in the reduction, they
are exactly the two classes. Write \(B\) for the characteristic-zero
monic factor of one class and \(E=A/B\). On that class the
[separated residue equations](PLANAR_DERIVATIVE_CLASSES.md#separating-the-residue-sums)
say
\[
      \sum_{B(a)=0} a^j C_a M_a/d_a=0
                  \qquad(0\le j\le \deg B-2).
\]
The Vandermonde kernel is spanned by \(1/B'(a)\) by interpolation.
Since \(d_a=B'(a)E(a)\), the ratios \(C_a M_a/E(a)\) are
constant on the class. Also \(d_a C_a^5\) is constant. Thus
\[
       \frac{d_a E(a)^5}{d_b E(b)^5}=(M_a/M_b)^5
                 \qquad(B(a)=B(b)=0).
\]
The seventeenth power of the right side is in \(N\) by the
scalar scaling formula. The left side is a unit. Its seventeenth
power therefore reduces into \(\mathbb F_p^\times\). Raising
to \(p-1\) now gives (1), since \(B\) has distinct roots.
This argument needs no integral model of the proposed Keller pair.

## Counting the axial covers

Let \(m=5r/2,\ n=7r/2-1\). By the
[axial equation](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#the-remaining-cover-and-the-degree),
dividing \(B_0\) by \(A\) and normalizing gives a monic polynomial
\(U\) of degree \(m\) with \(2A U'-5A'U\) a nonzero constant.
In particular \(A,U\) are squarefree and coprime. The derivative
of \(U/A^{5/2}\) has order \(7r/2\) at infinity, so
\[
             \deg(U^2-A^5)=5r-n=3r/2+1.
\]
This is the Davenport–Zannier bound for partitions
\(2^m,5^r\) of \(5r\), since \(5r+1-(m+r)=3r/2+1\).
Their parts have gcd one and \(m+r\le5r+1\). Hence
[Pakovich and Zvonkin, Assumption 1.1 and Proposition 1.4](../../foundations/extended-geometry/sources/pakovich-zvonkin-1509.07973v2.pdf)
give a bijection of affine classes with weighted bicolored
plane trees. The count over \(\mathbb C\) gives the same upper
bound over any algebraically closed characteristic-zero field
by embedding the finitely generated field of any proposed
extra finite collection into \(\mathbb C\). Affine equivalence
of two given normalized polynomials is detected by the images
of two distinct roots, so such an embedding preserves inequivalence.

Each vertex of weighted degree two either is a leaf on a weight-two
edge or subdivides a connection of two degree-five vertices by
two unit edges. Remove the former and suppress the latter.
The resulting tree has \(r\) vertices of valence one, three or
five. At each trivalent vertex mark the cyclic gap of the deleted
weight-two leaf. At a univalent vertex the two deleted leaves
are indistinguishable and there is only one gap. These decorations
recover the weighted tree, with cyclic order preserved.

* For \(r=6\) the excess over valence one is four. There is one
  star. Otherwise two trivalent vertices are joined, each with
  two leaves. At either end the central edge distinguishes three
  gap positions. The unordered pair of positions gives six choices,
  for a total of seven.
* For \(r=8\) the excess is six. One five-valent and one trivalent
  vertex give three choices. Otherwise the three trivalent
  vertices form a path. The middle vertex has one ordinary leaf,
  so its cyclic order distinguishes the two ends starting from
  that leaf. There are three gap positions at each of the three
  vertices, giving \(27\) choices and a total of thirty.

## Realizing every class at one prime

Take \(p=4021\). The [five simple scalar lifts](PLANAR_TWO_ROOT_LAURENT_MATCHING.md#matching-the-middle-coefficient)
give \(N\subset\mathbb Q_p\) up to embedding.
Write \(A=y^r H(1/y)\), with \(H=1+\sum_{j=2}^r a_j t^j\).
Except for one explicit sextic, the representatives below use
\(a_2=1\). We do not assume all classes admit this normalization.
For \(h_i=[t^i]H^{5/2}\), the equations are
\[
       h_{m+1}=\cdots=h_{n-1}=0,\qquad h_n\ne0 .                 \tag{2}
\]
Indeed \(U\) is the polynomial part of \(A^{5/2}\).
Conversely (2) with that \(U\) gives the required degree of
\(U^2-A^5\) and \(2A U'-5A'U\) constant nonzero, by differentiating
the expansion of \(U/A^{5/2}\). Thus each lift gives a genuine
axial class.

The [finite checker](verify_axial_tree_classes.py) supplies all
coefficients in the following table. It evaluates (2) and checks
invertibility of its square Jacobian in \(a_3,\ldots,a_r\)
at each representative with \(a_2=1\). The entries up to the
factor \(5/2\) are \([t^{i-j}]H^{3/2}\). Therefore each point
lifts over the unramified extension of its coefficient field
by successively solving this linear system for the next digit.
The exceptional \(A=y^6+y\) satisfies (2) directly by the
binomial expansion of \((1+t^5)^{5/2}\).
The number of lifts will attain the tree count. In particular
the normalized solutions are algebraic over \(\mathbb Q\), by
finiteness in the fixed gauge.

In the table \(k\) is the coefficient field degree over
\(\mathbb F_p\) and \(q=p^s\). The checker verifies
\(y^q=y\bmod A\), proving squarefreeness and splitting.
The last column gives the degrees of the five factors in the
order \(\epsilon=1,2401,2708,2981,3972\).

| \(r\) | Parameter | \(k\) | Classes | \(s\) | Degrees |
|---:|---|---:|---:|---:|---|
| 6 | \(y^6+y\) | 1 | 1 | 1 | \(1,0,0,0,5\) |
| 6 | even, rational reduction | 1 | 1 | 2 | \(0,0,0,2,4\) |
| 6 | even, quadratic reduction | 2 | 2 | 4 | \(0,4,0,0,2\) |
| 6 | \(a_3\) cubic | 3 | 3 | 9 | \(3,2,0,1,0\) |
| 8 | \(a_3\) of degree four | 4 | 2 | 8 | \(0,6,0,2,0\) |
| 8 | \(a_3\) of degree eight | 8 | 4 | 16 | \(0,4,0,4,0\) |
| 8 | \(a_3\) of degree 48 | 48 | 24 | 96 | \(0,0,4,0,4\) |

Here is the distinctness check. In the centered \(a_2=1\) gauge
only the sign of the argument can change. Thus \(a_3^2\) and
\(a_4\) are invariants. The exceptional sextic has \(a_2=0\).
The three even reductions have distinct \(a_4\), and the last
sextic row has three distinct nonzero values of \(a_3^2\) under
Frobenius. For the octics the first list in the checker defines
a polynomial \(F\) of degree thirty. The substituted polynomial
\(F(b^2)\) for \(b=a_3\) has sixty distinct nonzero roots,
in three irreducible factors of the stated degrees. The remaining
lists give \(a_4,a_5/b,a_6,a_7/b,a_8\) as polynomials in \(b^2\).
Negation preserves each factor since its degree occurs just once.
Thus the octics give thirty distinct values of \(a_3^2\).
All finite checks are stable under Frobenius, and distinct
reductions of these invariants give inequivalent lifts. This
exhausts both tree lists without requiring any preassigned
reduction behavior of a hypothetical Keller pair.

In the first five rows a nonempty class has size below \(r/2\).
In the last two rows the checker verifies that the remainder in
(1) has positive degree for both size-four classes. This proves
the exclusions. The [partial-degree reduction and Weyl transfer](PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md#the-remaining-cover-and-the-degree)
give the corollary because \(84r\ge840\). The first remaining
root count is ten. The tests do not imply that every larger
passport fails.

## Replay

Run `python3 verify_axial_tree_classes.py` in this directory
using Python 3.12.3 and python-flint 0.9.0. The internal replay
checked all seven rows. The coefficient lists are witnesses
verified by substitution. They can be found by solving (2)
modulo \(4021\), saturating by \(h_n\), then eliminating in
the \(a_2=1\) gauge. The proof of completeness uses the count
and simple lifts, independently of the search algorithm.
