# Alexander gradings of the straight link

Let \(T\) be a preferred quotient with positive Watson rank \(R\)
and zero integer Watson Euler polynomial. Use the notation \(L=\tau(0)\),
\(N,\lambda\) of the [Floer filling formula](FILLING_TRIANGLES.md).
In particular \(L\) is nonsplit, has two components and linking
number zero. Write \(A_1,A_2\) for the ordinary Alexander gradings,
\(M\) for Maslov grading and \(D=M-A_1-A_2\).

* At every rank the graded dimensions of
  \(\widehat{HFL}(L;\mathbb F_2)\) are a sum of \(N/2\) unit squares,
  each on a single \(D\), with one extra pair over the origin when
  \(\lambda=0\). There is a sign for each square giving the
  two-variable Alexander polynomial as the signed sum of their
  centers. Every row and every column of centers balances in sign.
* At \(N=16\), in particular for \(R=16,20\), if both components are
  unknots then **the Conway polynomial vanishes for either relative
  orientation**. The slope \(|\lambda|=8\) is impossible. If
  \(|\lambda|=4\), the two-variable Alexander polynomial vanishes
  and there are two squares at each of the four centers
  \((\pm1/2,\pm1/2)\).

Only the second assertion requires two unknots. The square decomposition
is a statement of graded dimensions, with no assertion of a splitting
of the filtered link complex.

## The graded squares

A unit square at \((x,y)\) contributes one dimension in each of
the four positions \((x\pm1/2,y\pm1/2)\). The actual Alexander
gradings are integral since linking is zero, so both center coordinates
are half-odd-integral. Use the conventions of
[Ozsváth–Szabó, *Holomorphic disks, link invariants and the multi-variable
Alexander polynomial*, pp. 1–2 and equation (1)](https://arxiv.org/pdf/math/0512286#page=2).
A common translation puts the relative tangle gradings in these coordinates.

The [meridional pairing argument](FILLING_TRIANGLES.md#the-meridional-pairing)
gives one rational curve of even integer slope \(\lambda\) and
vertical special curves \(\mathbf s_n\) in conjugate pairs. Pair
with the zero rational test curve. Each strand closes to its own
component. Thus there is no extra two-dimensional tensor factor in
[Zibrowius, *Peculiar modules for 4-ended tangles*, Theorems 3.7 and
5.9 and §5.1](https://arxiv.org/pdf/1712.05050#page=63).
Keep the two Alexander variables separate. Pairings of distinct
slopes are supported on one \(D\) by [Kotelskiy–Watson–Zibrowius,
Definition/Lemma 4.17](https://arxiv.org/pdf/2105.06308).

Each vertical special \(\mathbf s_n\) gives \(n\) unit squares.
Rotate the slopes to make the special horizontal and the test vertical.
In [Lidman–Moore–Zibrowius, Lemma 3.23, proof of Lemma 5.3 and
Figure 11(a)](https://arxiv.org/pdf/2006.03521#page=20),
take \(\alpha=n\) and the rational slope \(1/0\).
Use the \(4n\) intersections before removing any tensor factor.
The punctures labelled \(1,4\) there are the two at one end of the
original tangle. They belong to different components of \(L\).
The other type of vertical special uses the opposite pair, with
the same argument after relabelling.

For \(1\le i\le 2n\), a bigon over puncture 1 goes from
\(x_{2n+1-i}\) to \(x_{2n+i}\). All these pairs therefore have
the same signed unit difference along one Alexander axis.
Indeed Lemma 3.23 gives difference \(-2e_1\) before identifying
endpoint variables and dividing by two. Project each endpoint
to the signed basis vector of its component. For \(1\le j\le n\)
a bigon over puncture 4 goes from \(x_{2n+2j}\) to
\(x_{2n+2j-1}\), giving a unit difference along the other axis.
Each such pair and the corresponding two points on the first
half form one square. The calculation uses the displayed bigons
before the one-variable specialization in that proof. It requires
no sparseness assumption on knot Floer homology.

For \(\lambda\ne0\) the rational pairing gives the link Floer
groups of \(T(2,\lambda)\) up to shifts, mirror and choices of
orientations. Put \(m=|\lambda|/2\). These contribute \(m\)
squares with successive centers differing by \((1,1)\) or
\((1,-1)\), up to reversing their order. To see the normalization,
the Alexander polynomial of the coherently oriented \(T(2,2m)\)
is \(\sum_{j=0}^{m-1}(XY)^j\) up to a unit. Indeed the braid
closure gives the group presentation
\(\langle u,v\mid(uv)^m=(vu)^m\rangle\), since a full twist
conjugates both meridians by \(uv\), and commuting with \(u\)
then gives commuting with \(v\). In the abelian cover of the
presentation complex, the difference of the two lifted paths has
edge chain
\[
        \sum_{j=0}^{m-1}(XY)^j(1-Y,X-1).
\]
The kernel of the boundary row \((X-1,Y-1)\) is free on
\((1-Y,X-1)\). This computes the first homology of the abelian
cover, which depends only on the group with its abelianization.
Its order gives the asserted polynomial. Multiply by
\((X^{1/2}-X^{-1/2})(Y^{1/2}-Y^{-1/2})\) for the Floer Euler
polynomial. On a single diagonal, all terms at the same bidegree
have equal Maslov parity. Taking coefficient magnitudes thus gives
the stated squares. Reversing one component reflects one coordinate.

For \(\lambda=0\) the rational pairing gives the unlink groups
up to a common shift. They have rank two by the equal-slope
calculation in the filling formula. By [Ozsváth–Szabó, Lemma 3.13
and Proposition 7.1](https://arxiv.org/pdf/math/0512286), forgetting
either component gives the unknot group tensored with a pair in
Maslov degrees \(0,-1\). There is no Alexander shift since linking
is zero. Both classes survive each time by rank, so the two classes
have the same Alexander bidegree and their Maslov degrees differ
by one.
The dimension count in the filling formula now gives exactly
\(N/2\) squares in either case.

## Centering, signs and row sums

Conjugation in the Ozsváth–Szabó conventions above sends
\((M,A_1,A_2)\) to \((M-2(A_1+A_2),-A_1,-A_2)\), preserving \(D\).
The generating polynomial for square dimensions is divisible by
\[
                   (X^{1/2}+X^{-1/2})(Y^{1/2}+Y^{-1/2}).
\]
In the integral vertex coordinates, this means divisibility by
\((1+X)(1+Y)\). If the extra pair is at \((u,v)\), setting \(X=-1\)
in the conjugation identity gives \(2(-1)^uY^v=2(-1)^uY^{-v}\).
Thus \(v=0\), and similarly \(u=0\). Remove the pair. Division by
the symmetric factor in each \(D\) separately shows that the
multiset of centers at each \(D\) is invariant under simultaneous
negation. This argument places no advance constraint on the shifts
of different curves.

The sign of a square is \(\epsilon=(-1)^{D+x+y+1}\), the Maslov
sign of its upper right corner. Opposite centers in the same \(D\)
have the same sign. The pair over the origin cancels in Euler
characteristic. The link Euler formula therefore gives, up to
overall sign,
\[
                 \Delta_L(X,Y)=\sum \epsilon X^xY^y .             \tag{1}
\]
By the [Torres formula, as stated in Suciu, equation (10.5)](https://arxiv.org/pdf/1901.01419#page=28)
and linking number zero,
\(\Delta_L(X,1)=\Delta_L(1,Y)=0\), proving signed balance in every
row and column. In particular every occupied row or column has an
even number of centers counted with multiplicity.

## The mixed moment for two unknotted components

Suppose now that both components are unknots. The cubic coefficient
\(c_3(L)\) of the Conway polynomial vanishes. For a direct proof,
change only mixed crossings to split the components. Write \(t=e^s\)
and \(z=t^{1/2}-t^{-1/2}\). At a mixed crossing denote by \(j\) the
linking number on the positive side and by \(K\) the smoothed knot.
Then
\[
   t^{-2j}V_+ - t^{-2(j-1)}V_-=t^{1-2j}zV_K.
\]
By the [knot derivative identity](BAND_FLOER.md#the-two-neighboring-knots)
the coefficient of \(s^3\) on the right is
\((1-2j)^2/2+1/24-3a_2(K)\). The Conway skein relation gives
\(c_3(+) - c_3(-)=a_2(K)\). Along the crossing changes take each
difference with the sign of traversal. All terms depending only
on the step between \(j-1\) and \(j\) telescope to zero since the
linking number begins and ends at zero. The initial and final
Jones polynomials agree, and the final link is the unlink. This
proves \(c_3(L)=0\).

By the [Conway specialization, Cimasoni, §2, equation (2.1) and the
formula for \(\Omega_L\)](https://arxiv.org/pdf/math/0406177#page=2),
the one-variable Conway polynomial at \(z\) equals
\(z\Delta_L(t,t)\) up to a unit and sign. Thus the coefficient
of \(s^2\) in \(\Delta_L(e^s,e^s)\) is zero, since the linear
Conway coefficient also vanishes. By (1) and the row and column
balances this gives
\[
                         \sum \epsilon xy=0.                       \tag{2}
\]

## Eight squares

Suppose \(N=16\) and both components are unknots. First note a
restriction on either axis. If an extreme row or column has just
two centers, then these are **distinct and adjacent**. Indeed
they contribute rank four to the top Alexander grading for that
component. In [Binns–Dey, *Floer homology, clasp-braids and detection
results*, Corollary 5.4](https://arxiv.org/pdf/2405.11224#page=25),
braiding is impossible since a single closed braid has nonzero
linking with the axis. The disk case would be split. For either
type of clasp-braid [Corollaries 5.10 and 5.14](https://arxiv.org/pdf/2405.11224#page=29)
give the top profile \(1,2,1\) in the other coordinate up to
translation and reflection. In particular the two unit intervals
over this extreme must share exactly one endpoint.

There are four pairs of opposite centers. Exactly two pairs have each
sign. Choose the representative with positive first coordinate and
double both coordinates. Write the positive representatives as
\((A,\sigma B),(C,\tau E)\), where the capital letters are positive
odd integers and the lower case Greek letters are signs. Row and
column balance requires the negative representatives to have the
same multisets of absolute coordinates, separately on each axis.

* For a crossed matching \((A,\phi E),(C,\psi B)\), (2) reads
  \[
                   A(\sigma B-\phi E)=C(\psi B-\tau E).
  \]
  If the two parenthesized magnitudes differ, they are \(B+E\)
  and \(|B-E|\) in some order. One is divisible by four and the
  other is two modulo four, impossible for odd \(A,C\). If both
  vanish, the signs and values cancel at each center. Otherwise
  \(A=C\), and equality reduces to
  \((\sigma-\psi)B=(\phi-\tau)E\), again giving cancellation
  since the differences are zero or \(\pm2\).
* For a matching \((A,\phi B),(C,\psi E)\), a failure of cancellation
  in one entry forces it in both, with \(AB=CE\) and
  \(\sigma=-\tau\). If \(A=C\) there is still complete cancellation.
  Otherwise take \(A>C\), so \(E>B\). The extreme positive first
  coordinate has just two centers, at second coordinates \(\pm B/2\).
  The corresponding test on the other axis gives \(\pm C/2\).
  Thus \(B=C=1\) and \(A=E\).

The second case leaves the following possible nonzero polynomial
up to sign, with \(A\ge3\) odd,
\[
 (X^{A/2}-X^{-A/2})(Y^{1/2}-Y^{-1/2})
    -(X^{1/2}-X^{-1/2})(Y^{A/2}-Y^{-A/2}).                         \tag{3}
\]
It vanishes both at \(X=Y\) and \(X=Y^{-1}\). This proves Conway
vanishing for either relative orientation in all cases. In (3)
no two centers of equal sign are separated by a unit step on both
axes. Indeed such a pair would need \(A=3\) and would interchange
the absolute coordinates without changing their individual signs.
But interchanging them reverses the coefficient in (3). Since the
rational squares are on one \(D\) and have equal signs, (3) requires
\(\lambda=0\).

## The rectangle when the Alexander polynomial vanishes

If \(\Delta_L=0\), every occupied center occurs at least twice.
Two centers in an extreme column would then coincide, which is
impossible by the top profile. Thus at least four centers are in
each of the two opposite extreme columns. This exhausts the eight.
Applying the same argument to the rows leaves only positions
\((\pm a,\pm b)\), with \(a,b\) positive half-odd-integers.
The four successive rational squares for \(|\lambda|=8\) cannot
fit. For \(|\lambda|=4\), the two successive rational squares give
\(a=b=1/2\).

In the latter case the only alternative to two squares per corner
would be four at each of two opposite corners. Then after a possible
orientation reversal the support has \(|A_1+A_2|\le1\).
By [Ozsváth–Szabó, *Link Floer homology and the Thurston norm*,
Theorem 1.1](https://arxiv.org/pdf/math/0601618#page=3)
the sum class has norm zero, since there is no split unknot component.
This would give an annulus or two disks bounding \(L\). Indeed
take a norm-zero representative, discard closed components, cap
inessential boundary curves and join any opposite parallel boundary
pairs by annuli on the corresponding tori. These operations do not
increase the norm. The remaining boundary on each torus represents a
single longitude since linking is zero. Two disks would give a split
link. An annulus with unknotted core and zero linking gives the
zero-framed parallel of the unknot, also split. This proves the
assertion about the four corners.

The [two coordinate filtrations](FLOER_NEIGHBORS.md) further
eliminate (3) and the larger rectangles. The argument here alone
leaves these cases open at \(\lambda=0\). This is an internal
written proof, without independent review.
