# Affine symmetries of the axial roots

**Theorem PlanarAxialSymmetryExclusion.**
For a hypothetical noninvertible characteristic-zero planar
Keller pair of partial degrees \(16,24\), let \(A\) denote
the squarefree factor of the common leading power \(h=A^{28}\).
If \(r=\deg A\) is \(14,16,26\) or \(36\), the only affine
transformation preserving the set of geometric roots of \(A\)
is the identity. More generally the only possible orders of
a nonidentity symmetry are two with \(r\equiv2\bmod4\) and
five with \(r\equiv1\bmod5\).

Here an affine symmetry is a map \(x\mapsto ax+b\) of the line
of roots, over the algebraic closure. The theorem concerns
neither abstract permutations of the labels nor all Galois
actions on the roots. In particular at the
[first remaining root count](PLANAR_AXIAL_CLUSTERS.md) of
fourteen it leaves the asymmetric cases open.

The two possible orders give different quotients of the axial
map, but the quotients have the same count of decorated trees
at a given number of free root orbits. This gives a small
exhaustive test without computing the full passport.

## Two quotients with a distinguished leaf

Recall the [axial equation](PLANAR_AXIAL_TREE_CLASSES.md#counting-the-axial-covers)
\[
       2AU'-5A'U=t\in K^\times,\qquad
       \deg A=r,\quad M=\deg U=5r/2,\quad N=7r/2-1 .
\]
Both polynomials are monic, coprime and squarefree. At infinity
\(U=A^{5/2}(1+O(x^{-N}))\), with the monic choice of the
square root, since the derivative of their ratio is a
constant times \(A^{-7/2}\). The error has exact relative
order \(N\), so \(U\) is uniquely the polynomial part of
\(A^{5/2}\).

Any symmetry has finite order since the permutation of the
roots determines the affine transformation. After translation
a nonidentity one acts by \(x\mapsto\epsilon x\) for a
primitive \(d\)-th root of unity with \(d>1\). Then
\(A(\epsilon x)=\epsilon^r A(x)\), and
\(U(\epsilon x)=\epsilon^M U(x)\) by uniqueness.
Each polynomial is supported in one congruence class of
exponents modulo \(d\). At least one vanishes at zero by
the differential equation, since otherwise both derivatives
vanish there. Exactly one does and its zero is simple.

If \(d\mid r\) and \(M\equiv1\bmod d\), then \(d\mid2\)
by \(2M=5r\), and \(r=2s\) with \(s\) odd. If
\(r\equiv1\bmod d\) and \(d\mid M\), then \(d\mid5\) and
\(r=5s+1\) with \(s\) odd. Here \(s\) counts the nonfixed
orbits of roots of \(A\), in both cases. Put \(Y=x^d\).
The resulting polynomials and the quotient pairs are as follows.

| \(d\) | \(A\) | \(U\) | Pair in \(Y\) | Degree of the pair |
|---:|---|---|---|---:|
| 2 | \(E(Y)\) | \(x V(Y)\) | \(Y V^2,E^5\) | \(5s\) |
| 5 | \(x E(Y)\) | \(V(Y)\) | \(V^2,Y E^5\) | \(5s+1\) |

In each case \(\deg E=s\), and \(E(0)V(0)\ne0\).
The difference in \(Y\) has degree \((3s+1)/2\) by the
order at infinity. If the common degree is \(b\), the numbers
of distinct roots in both members together are
\((7s+1)/2\) and \((7s+3)/2\) in the two rows respectively.
Thus the difference has degree \(b+1\) minus this count.
The partitions have gcd one because of the simple root
and their total number of parts is at most \(b+1\).
[Pakovich and Zvonkin, Assumption 1.1 and Proposition 1.4](../../foundations/extended-geometry/sources/pakovich-zvonkin-1509.07973v2.pdf)
therefore give the count of quotient pairs by weighted
bicolored plane trees. Affine equivalence on the quotient
has to preserve the unique simple root zero, hence is by
scaling. This lifts by a \(d\)-th root of the scale. In
particular the tree count bounds the original symmetric cases.

For \(d=2\) the simple vertex is a leaf adjacent to a vertex
of weighted degree five. For \(d=5\) it is a leaf adjacent
to a vertex of weighted degree two, whose other edge leads
to a vertex of weighted degree five. In the latter case
suppress this degree-two vertex. In either case keep the
distinguished incoming edge on the first degree-five vertex.

As in the [axial tree count](PLANAR_AXIAL_TREE_CLASSES.md#counting-the-axial-covers),
suppress all other vertices of degree two on unit edges and
delete the weight-two leaves while recording their gaps.
Each of the \(s\) remaining vertices has a parent edge and
either zero, two or four ordered children. At two children
there is one deleted leaf with three choices of gap, and at
zero children two indistinguishable deleted leaves with just
one gap. This operation is reversible. Therefore the ordinary
generating series \(T\) counting branches by vertices is
\[
              T=z(1+3T^2+T^4).
\]
Its coefficients in degrees \(1,3,5,7\) are \(1,3,19,153\).
Orientation is retained in the order of the children. The
count bounds pairs over any algebraically closed characteristic-zero
field by embedding a field of definition of any proposed
excess finite list into \(\mathbb C\), as in the axial tree count.

## Normalized lifts attaining the count

Write \(E(Y)=Y^s+\sum_{j=1}^s a_j Y^{s-j}\) and put
\[
       H(T)=(1+a_1 T+\cdots+a_s T^s)^{5/2},\qquad
                   m=\lfloor M/d\rfloor,\quad n=N/d.
\]
Then \(n-m=s\). The conditions are
\[
           H_{m+1}=\cdots=H_{n-1}=0,\qquad H_n\ne0.          \tag{1}
\]
Indeed \(A^{5/2}=x^M H(x^{-d})\), and choosing the
polynomial part gives \(U\). Conversely (1) gives the exact
order \(N\) at infinity, so \(2AU'-5A'U\) is a polynomial
of degree zero with nonzero constant term. This also guarantees
the simplicity and coprimality used in the quotient count.

The [checker](verify_axial_symmetry.py) supplies reduced
solutions with \(a_1=1\). No assumption is made that every
candidate admits that normalization. For each row below,
the table in the checker gives one squarefree monic equation
of degree equal to the tree count for \(a_2\), and
\(a_3,\ldots,a_s\) as polynomials in \(a_2\). The sizes in
the fourth column are degrees of irreducible factors over
the prime field.

| \(r\) | \(d\) | Prime | Factor degrees | Lifts |
|---:|---:|---:|---|---:|
| 14 | 2 | 4021 | \(3,3,9,18,120\) | 153 |
| 16 | 5 | 4021 | \(1,2\) | 3 |
| 26 | 5 | 5441 | \(1,1,1,1,2,5,8\) | 19 |
| 36 | 5 | 4021 | \(1,2,3,6,10,12,47,72\) | 153 |

For every factor the checker verifies (1) and the invertibility
of its square Jacobian in \(a_2,\ldots,a_s\). In row \(i\),
column \(j\), the entry up to a common factor \(5/2\) is the
coefficient of \(T^{i-j}\) in \(H^{3/5}\), by differentiation.
The prime exceeds all series indices used in this test.
Consequently the points lift uniquely in the corresponding
unramified fields by successive linear solves. They are
algebraic since the Jacobian makes the solutions isolated.
The lifted quotient pairs are inequivalent, because the
distinguished root fixes translation and \(a_1=1\) fixes
scaling of \(Y\). The different \(a_2\)'s remain distinct.
Thus the lifts exhaust the count, including any potential
case with \(a_1=0\). Within each factor it suffices to check
one point since the rest are Frobenius conjugates.

## The residue span

Use the [Frobenius residue argument](PLANAR_SCALAR_RAMIFICATION.md#frobenius-on-the-residue-equations).
The scalar gauge has five simple lifts over either prime,
using the [4021 calculation](PLANAR_TWO_ROOT_LAURENT_MATCHING.md#matching-the-middle-coefficient)
and the [5441 calculation](PLANAR_AXIAL_GALOIS.md#separation-at-a-second-prime).
The checker also verifies that all five moments are units at
each prime by the same coefficient formula. Use \(q=4021^8\)
or \(q=5441^{17}\), respectively. In both cases \(17(p-1)\)
divides \(q-1\), where \(p\) denotes the prime. Every scalar
moment ratio reduces to an element of \(\mathbb F_q^\times\),
since its seventeenth power belongs to \(\mathbb F_p^\times\).

For every reduced \(A\) the checker verifies squarefreeness.
The moment functional has nonzero weights on every root
and must vanish on all iterates of
\[
                 g\longmapsto (A')^{-6(q-1)/5} g^q
\]
starting at \(1,x,\ldots,x^{r/2-2}\) in the algebra modulo
\(A\). For \(r=14\) the span has full dimension fourteen,
impossible by interpolation.

For \(d=5\) use only starting monomials with exponent
divisible by five. The subalgebra they lie in, consisting
of polynomials in \(Y=x^5\), is the algebra modulo \(Y E(Y)\),
since the values of \(Y\) are zero and the distinct nonzero
roots of \(E\). In it \(A'=E+5Y E'\), so iteration stays
inside the subalgebra. Here the verified ranks are the full
dimensions \(4,6,8\) respectively. In particular \(E(Y)\)
belongs to the span. It is supported at the single root
\(x=0\), contradicting the nonzero weight there.
This proves the exclusion.

Run `python3 verify_axial_symmetry.py` in this directory.
The internal replay used Python 3.12.3, SymPy 1.14.0 and
python-flint 0.9.0. The coefficient tables can be sought by
eliminating \(a_3,\ldots,a_s\) from (1) with \(a_1=1\)
after saturation by \(H_n\). The certificates use only
substitution, ranks, lifting and the independent tree bound.
