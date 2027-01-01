# An exact cubic reduction for five-flows

For a connected bridgeless cubic graph on \(2n\) vertices, the
product of **just \(n-1\) edge readings**, reduced by \(n\)
triangular cubics over \(\mathbb F_5\), detects existence of a
nowhere-zero five-flow. Multiplying by any further homogeneous
test detects escape from its zero set. We also identify exactly
which coefficients the [weighted moments](FIVE_FLOW_MOMENTS.md#the-weighted-pairing)
can lose.

[Onn, Theorem 2.1](https://arxiv.org/pdf/math/0309347#page=3)
gives an ideal membership test for general graphs with complex
variables indexed by the edges and nonidentity roots of unity.
Here we start with conservation already imposed, in characteristic
five. The cubic relations used to bound
[interpolation at a tangent](FIVE_FLOW_MOMENTS.md#the-deletion-obstruction)
allow a quotient of dimension \(3^n\) after normalization. This
quotient can have nilpotents. The remaining edge product removes
their contribution exactly.

## Choosing the cubics

Let \(G\) be a connected bridgeless loopless cubic multigraph on
\(2n\) vertices, \(n\ge1\). Its cycle space \(V\) over
\(k=\mathbb F_5\) has dimension \(n+1\). Write \(W\) for the
nowhere-zero words. Choose a root edge with reading \(t\), and
normalize projective words by \(t=1\). Edge readings are linear
forms on \(V\). They span \(V^*\), and each is nonzero since its
edge lies on a circuit.

Grow a basis beginning with \(t\). Until the basis is complete,
some vertex has an incident reading in its span and another
outside, by connectedness. The third is outside too, by
conservation. Take the old reading \(Y_i\) and a new one \(X_i\)
outwards there. Read the other new edge inwards as \(X_i+Y_i\).
This chooses two previously unselected edges, and
\(Y_i\in\langle t,X_1,\ldots,X_{i-1}\rangle\). The edge supplying
\(Y_i\) can be outside the selected list even though its form
is in the span.

After \(n\) steps the selected list consists of the root and all
the new pairs. Call the remaining \(3n-(2n+1)=n-1\) edges \(D\).
Choose their orientations arbitrarily. With \(\ell_e\) the readings,
put
\[
  Q=\prod_{e\in D}\ell_e,\qquad
  P=\prod_{e\in E}\ell_e=tQ\prod_{i=1}^n X_i(X_i+Y_i).
\]
Work in the homogeneous ring
\[
 \begin{split}
 R &= k[t,X_1,\ldots,X_n]/(f_1,\ldots,f_n),\\
 f_i &= X_i^3-Y_iX_i^2+Y_i^2X_i-Y_i^3
      =\prod_{a=1}^3(X_i-aY_i).
 \end{split}                                                       \tag{1}
\]
The three factors describe the three choices of \(X_i\) keeping
\(X_i\) and \(X_i+Y_i\) nonzero when \(Y_i\ne0\).
Each relation is monic in a new variable. Successive division,
last variable first, gives a unique remainder \([U]\) with exponents
at most two in every \(X_i\), and unrestricted \(t\). Thus \(R\)
is free over \(k[t]\) on these \(3^n\) monomials. Set \(B=R/(t-1)\).

## The exact test

**Theorem 1 (normal form and rank).** For every homogeneous
polynomial \(A\) in the flow coordinates, including \(A=1\),
\[
 \#\{w\in W:A(w)\ne0\}/4
       =\operatorname{rank}_k\big(B\xrightarrow{\ Q A\ } B\big).
                                                                    \tag{2}
\]
This number is positive exactly when \([QA]\ne0\) in \(R\).
For a linear form \(L\), the equations \([QL]=0\) therefore
describe the annihilator of the span of \(W\).

**Proof.** In \(B\) build the successive algebras starting at
\(t=1\). As long as each next \(Y_i\) is nonzero on the branch
being followed, the three distinct roots split that field factor
into three copies of \(k\) by evaluation. The selected readings
remain nonzero.

At the **first** zero \(Y_i\) the branch is still a field before
adjoining \(X_i\). The parent edge must belong to \(D\). It is
neither the root nor a previous selected edge, and its reading
already belongs to the old span, so it cannot be selected later.
Consequently \(Q\) has a factor already zero in this field. It
remains identically zero throughout every further algebra over it,
including the step \(X_i^3=0\). This handles the whole possibly
nonreduced factor.

All surviving factors are fields, one per assignment of the
selected coordinates. They give flows since the coordinates form
a basis of \(V^*\). Those on which \(Q\ne0\) are exactly the
normalized full words, each occurring once. On these factors
multiplication by \(QA\) has rank one just when \(A\ne0\).
This proves (2). For a homogeneous input each \(X\)-monomial in
its remainder has only one possible \(t\)-exponent. Specializing
\(t=1\) therefore preserves nonvanishing. \(\square\)

## How much the moments see

For \(A\) homogeneous of degree \(j\), let \(s(A)\) be the smallest
\(t\)-exponent in \([QA]\), or infinity if the remainder is zero.
Thus \(s(A)\) is computed in the free module (1), **before**
setting \(t=1\). The order may depend on the root.

**Theorem 2 (first nonzero moment).** Suppose \(s=s(A)<\infty\).
The least total degree of a polynomial \(U(X_1,\ldots,X_n)\) for
which
\[
              \sum_{w\in W,\ t(w)=1} P(w)A(w)U(w)\ne0
\]
is
\[
                          d=n+1-j+s .                              \tag{3}
\]
For \(0\le j\le n+4\) the left kernel of the weighted moment
matrix \(M_j\) on degree \(j\) consists exactly of
\[
                 \{A:[QA]\in t^4 R\}.                              \tag{4}
\]
The kernel of evaluation on full words consists exactly of the
tests with \([QA]=0\).

More generally let \(\widetilde{PA}\) be the unique representative
of the polynomial **function** on \(V\) with all exponents at most
four, obtained using \(Z^5=Z\) in each flow coordinate. Then
\[
           \deg\widetilde{PA}=3n+j-4\lfloor s/4\rfloor .             \tag{4a}
\]
In particular the quotient \(\lfloor s/4\rfloor\) is independent
of both the root and every choice during the reduction.

**Proof.** Write \(\tau\) for extraction of the coefficient of
\(X_1^2\cdots X_n^2\) in the normalized remainder. For every
polynomial \(U\),
\[
  \tau(QAU)=(-1)^n\sum_{w\in W,\ t(w)=1} P(w)A(w)U(w).               \tag{5}
\]
Indeed on a field branch with \(Y_i\ne0\), extraction of the
quadratic coefficient after division by the monic \(f_i\) is
summation over its roots \(x\) with weights \(1/f_i'(x)\), by
Lagrange interpolation. Since
\((X_i+Y_i)f_i=X_i^4-Y_i^4\), the weight equals
\((x+Y_i)/(4x^3)=-x(x+Y_i)\). Extract from the last variable
backwards, or equivalently expand this interpolation recursively
starting with the first split. Any branch at its first zero parent
gives zero throughout by the factor of \(Q\) proved above. The
product of the remaining weights gives (5).

Order normalized monomials by total degree, breaking ties
lexicographically with later variables first. The leading monomial
of \(f_i\) is \(X_i^3\), so every reduction strictly decreases the
order. The degree of the normalized remainder of \(QA\) is
\(m=n-1+j-s\). Degrees below \(2n-m\) for \(U\) cannot reach the
top monomial. If the leading monomial is \(X^a\), multiply by
\(\prod_i X_i^{2-a_i}\). The leading term reaches the top
monomial unchanged and all lesser terms stay below it. This proves
(3), including \(0\le d\le 2n\).

The complementary degree in the
[weighted pairing](FIVE_FLOW_MOMENTS.md#the-weighted-pairing)
is \(4(n+1)-3n-j=n+4-j\). On normalized words homogeneous
tests of this degree give all polynomials up to that degree, by
homogenizing with \(t\). Summing over the four scalings multiplies
by four since the total degree including \(P\) is \(4(n+1)\).
Thus the row is nonzero exactly when \(d\le n+4-j\), or
\(s\le3\). Infinite order gives a zero row by Theorem 1. This
proves (4).

For (4a), the least homogeneous test degree with nonzero sum
over all of \(V\) is \(4(n+1)-\deg\widetilde{PA}\). Indeed
summing a monomial gives zero unless every exponent is a positive
multiple of four. At the stated degree use the complement to
exponent four of any top-degree monomial of the representative.
No other term contributes. This argument also shows that the
degree is independent of basis. By scaling, this first degree
is the least integer at least \(d\) congruent to \(-3n-j\)
modulo four. To attain it, homogenize the test from (3) with \(t\).
It equals \(n+4-j+4\lfloor s/4\rfloor\), proving (4a).
\(\square\)

## Support and span

Put \(N(d)=3^{\lfloor d/2\rfloor}(1+(d\bmod2))\).

**Corollary 3 (support of a test).** With the hypotheses of
Theorem 2, at least \(N(d)\) normalized words have \(A\ne0\).
Their span in \(V\) has codimension at most
\(\lfloor(n-1+j-s)/2\rfloor\). In particular
\[
 \begin{array}{ll}
 W\ne\varnothing &\Longrightarrow F_G(5)\ge4N(n+1),\\
 L\text{ linear},\ [QL]\ne0
   &\Longrightarrow \#\{w\in W:L(w)\ne0\}\ge4N(n).
 \end{array}                                                       \tag{6}
\]
If a linear test is nonzero on some full word but belongs to
the moment kernel, the second lower bound improves to \(4N(n+4)\).

Indeed use the leading monomial \(X^a\) above. Multiplication by
\(QA\) on the monomials \(X^b\) with \(0\le b_i\le 2-a_i\) gives
distinct leading terms, hence independent columns. Their number
is \(\prod_i(3-a_i)\). The integers \(2-a_i\) sum to \(d\).
Replacing two ones by zero and two decreases the product, giving
the bound \(N(d)\). For the codimension, row reduce independent
linear equations vanishing on these words after setting \(t=1\).
There is no nonzero constant equation. Each distinct leading
variable \(X_i\) must have \(a_i=2\), since otherwise multiplying
the remainder by that equation retains a nonzero leading term,
contrary to (2) for the product test. There are at most
\(\lfloor m/2\rfloor\) such variables.

### A sharp loss of information

Arrange \(n\) digons in a ring. Join the second vertex of each
digon to the first of the next by a connector. Orient connectors
around the ring. They have one common reading \(t\), and each
digon has three choices after \(t=1\). Root at a connector and
select the two parallel edges of each digon in turn. Then
\[
            [Q]=t^{n-1},\qquad F_G(5)/4=3^n=N(2n).
\]
Thus the order-sensitive count is sharp. For \(n\ge5\) even
\(A=1\) vanishes in the moment test (4) although every normalized
branch works. This example has small edge cuts. It leaves open
whether the same loss occurs under high cyclic connectivity.

## Application to the blocking problem

There are two different tests in the earlier reductions.

* For a [smoothed deletion](FIVE_FLOW_MOMENTS.md#the-deletion-obstruction)
  \(K\) of order \(2n\) with full words, let \(A\) be the product
  of the two marked readings. It never vanishes on a full word.
  A counterexample before deletion forces
  \(4\le s(A)\le n+1\) for **every** root. The upper bound is the
  degree of \(Q A\). Formula (3) gives the support bound
  \(N(n-1+s(A))\), recovering \(N(n+3)\) at the first possible
  order and improving it at larger orders.
* For the [crossed reconnections](FIVE_FLOW_CYCLE.md#two-linear-tests)
  \(K_B,K_C\) at an edge of a simple cubic graph, suppose both are
  connected loopless and bridgeless. In each let \(L\) be the sum
  of the two readings in that test. The original graph has a
  five-flow **if and only if** at least one of the two remainders
  \([QL]\) is nonzero. Here one needs to distinguish order at
  least four from infinite order. The same test applies to each
  signed equation in the [six-edge cut theorem](FIVE_FLOW_SIX.md#the-two-shores).
  If both crossed tests lie in their degree-one moment kernels
  and the original graph nevertheless has a full word, then it
  has at least \(4N(n+4)\) full words, where each reconnection
  has \(2n\) vertices. Indeed in one reconnection the test is
  nonzero somewhere. Its passing words inject into original
  full words by the unique completion at the removed edge.

In the reduced cubic class these crossed graphs meet the hypotheses.
After removing the ends of the edge, a disconnected exterior
would have two components each using at least three terminals.
An internal bridge would have at most two terminals on one side,
giving a cut of size at most three in the original graph. That
side must be a tree by cyclic connectivity, hence a single vertex
by cubicity, impossible with distinct terminals. The terminals
are distinct since a triangle would give a cyclic cut of size three
unless the other side is a single vertex. Here we assume cyclic
connectivity at least six and more than four vertices. Joining the
pairs now preserves bridgelessness.

The unrestricted task is still to show that \(Q\) cannot be zero
in (1) for a bridgeless cubic graph, or to force a nonzero crossed
remainder at some edge of a smallest counterexample. Having fewer
factors than cubic relations alone gives no such inference.
For instance, in the ring with all \(Y_i=t\) and \(n\ge4\), a
product of three linear factors can already equal \(f_1\).
The remaining factors in the graph problem must be actual edge
readings. The [prime density](FIVE_FLOW.md#the-arithmetic-readings)
is positive exactly in the nonzero case.

## Checks

The [checker](replay/check_five_flow_cubics.py) runs from the
repository root with Python 3.12.3 and the standard library.

```sh
python3 research/combinatorics/replay/check_five_flow_cubics.py
```

It eliminates the incidence equations, constructs (1), and computes
multiplication on all \(3^n\) normalized basis monomials. It compares
the rank with direct enumeration on the whole \(5^n\) affine chart,
checks (5) on the basis including orientation signs, and compares
the rank on linear tests with the span of the enumerated words.
For (4a) it separately reduces the full product as a polynomial
function, testing the constant, coordinate readings, one edge pair
and the first vanishing cubic. A graph with a bridge must be rejected.

| Graph | Projective full words | Points with a zero parent | \(s(1)\) | Span dimension |
|---|---:|---:|---:|---:|
| \(K_4\) | 6 | 0 | 0 | 3 |
| \(K_{3,3}\) | 15 | 0 | 0 | 4 |
| Triangular prism | 12 | 3 | 0 | 4 |
| Petersen | 60 | 21 | 0 | 6 |
| Ring of five digons | 243 | 0 | 4 | 6 |

The second count of points is on the reduced point set of (1)
at \(t=1\) for the specific choices in the checker. Those points
can have multiplicities. These are internal controls. The general
statements follow from the algebraic arguments above.
