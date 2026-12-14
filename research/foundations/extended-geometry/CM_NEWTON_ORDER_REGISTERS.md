# Separate order registers for horizontal tensors

Keeping the orders makes the geometric price unbounded. It also
produces a local comparison gap that can have different sizes at
ordinary and failed places. Two things limit the use of this gap.
On an order distribution selected by geometry the arithmetic budget
already pays for the separate coefficient heights. And one can give
every large order a full two-dimensional local image by retaining
a fixed number of neighboring coefficients. The resulting wires
exist with either reduction type.

## The exact mask and its contraction

Write \(a_i,b_j,c_k\) for the three horizontal vector coefficients.
Use an integer \(X\), \(I=[X,2X)\cap\mathbf Z\), \(m=X\), \(N=6X-3\).
Keep the tensor
\[
 T=\sum_{i,j,k\in I} e_i\otimes e_j\otimes e_k\otimes e_{i+j+k}
               \otimes a_i\otimes b_j\otimes c_k .
\]
This is a simultaneous collection of exact total-degree slices.
A projection of the fourth register imposes any desired band or
single total. A single total keeps at most one triple \((p,p,p)\).
The box keeps all of them for \(p\in I\) and no low orders. On summing
the first three registers we obtain the sector of the convolved jet,
not the full jet. No cancellation between omitted sectors is assumed.
The norm of the three summations together is one finitely and
\(m^{3/2}\) at infinity. They are local maps even at distinct sites.

In [Arithmetic tensor geometry §1.1](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf)
the extra planar price of copying an edge index to the third vertex
is half the triangle detour per bit. In [Nine fourths §§1.3, 3,
Corollary 11.1 and Lemma 9.1](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/paper.pdf)
matrix multiplication has three independent edge wires. At the
maximizer their lengths are \(3/4\) at common-label rate one.
Our scalar mask \(M\) (omit the last three legs) is instead exactly
the polynomial multiplication tensor of Lemma 9.1, after translation.
The sum register is a single output. It does not copy the three
inputs separately.

Let \(w\) be the common-label rate of the four register sites after
identifications, using nats. Then
\[
       w\log m\le H(M)\le w\log(3m-2).
\]
Evaluation and interpolation at \(3m-2\) points give the upper bound.
For the reverse inequality evaluate the output at \(m\) distinct
points. Each resulting input evaluation matrix is Vandermonde
and invertible. This gives a common label of size \(m\) by restriction,
over the ground field itself.

With nonzero vector entries at every order, placing each vector
with its order gives exactly \(H(M)\) by reversible local maps.
With separate vector sites the lower bound still holds by choosing
a generic functional per vector and rescaling orders. The upper
bound increases by at most \(\sum_l d_l\log 2\) by (3.1), where \(d_l\)
is the distance from order \(l\) to its vector. After contraction the
remaining tensor has rank at most eight by expanding in vector
coordinates. Thus for fixed placement and nonzero output the loss
is \(w\log m+O(1)\). No fixed finite projection recovers this price
when \(w>0\). This escapes the
[initial segment argument](CM_NEWTON_ADELIC_JET_COMPARISON.md).

For example place the inputs at the three maximizing sites scaled
to distances two and the output at the first. Then \(w=8/3\) versus
\(3\) on a planar equilateral triangle. The same rate holds with
output at a midpoint of two tips in the spectral extension, by
convexity of the shared-label price along that segment and deletion
of the copy. These are geometric comparisons. The placewise and
product rules of [Adelic comparison, Theorem A.1](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/paper.pdf)
used below are on the plane. No adelic tripod theorem is assumed.

## An arithmetic lower bound from marginal types

Use any fixed nonzero mask on the three indices with arbitrary
additional legs over the counting field. Keep each index explicitly
at its own assigned point. Allow coincidences. Delete unused indices.
At index \(i\) of input \(l\) attach an array \(A_{li}\), either

* a nonzero vector at the order point, or
* a rank-two matrix with columns indexed at the order point and
  two rows at an arbitrary vector point.

Write \(T_A\) for the resulting tensor. In the second case each order
can carry a separate two-dimensional wire. Put \(B_{li}=A_{li}\) in
the first case and let \(B_{li}\) be the vector of two-row minors in
the second. Set \(r_l=1,2\) respectively, \(b\) the number of matrix
inputs. Write \(h_\infty^*(B)=\sum_v n_v\log\max_j |B_j|_v\) using
maximum also at infinity, \(n_v=[K_v:\mathbf Q_v]/[K:\mathbf Q]\).
This height is nonnegative by the product formula. As usual one may
pass to a totally imaginary extension, summing weights over lifts.

**Theorem (height of separated orders).** For fixed placement there
are marginal probability vectors \(\mu_l\), selectable from the mask
alone, such that for every \(\lambda>0\)
\[
 \sum_v n_v(\mathbf E P_v(T_A)-H(T_A))
 \ \ge\ \lambda\sum_{l,i}{\mu_l(i)\over r_l} h_\infty^*(B_{li})
                -\tfrac34 b\lambda\log 2.                         \tag{1}
\]
The cost is independent of the order range, placement and column
counts. Geometrically \(H(T_A)=H(M)+\sum_{r_l=2}d_l\log 2\),
where here \(M\) denotes the chosen mask. For vectors one may also
use the Euclidean norm at infinity in (1).

**Proof.** Each decoration is obtained locally from a unit or a
wire and conversely, controlled by the order. In \(M^{\otimes k}\)
project onto words of prescribed counts of every input index,
independently in each register. These are local projections.
There are polynomially many joint choices for fixed format, and the
sum of the pieces is obtained by folding their direct sum. Hence
some piece \(M_k\) has \(H(M_k)\ge kH(M)-O(\log k)\).
Take its square to make every count even. Write \(s=2k\) and \(n_{li}\)
for the doubled counts, and take a subsequence with \(n_{li}/s\to \mu_l(i)\). All limits here are at fixed jet length.

For a matrix input replace the \(s\) wires over each order word by
the following tensor. Within the positions of each equal index,
take every noncrossing perfect pairing in their induced order.
At the order point use the pairing choices as basis labels, and
at the row point put the product of alternating vectors
\(e_1\otimes e_2-e_2\otimes e_1\) on the paired positions. Sum over
the labels. For a vector input just keep the order. Call the
result on \(M_k^{\otimes2}\) with these replacements \(R_s\).

We verify that \(H(R_s)\ge sH(T_A)-o(s)\). On \(2u\) positions the
pairing vectors are independent. Their leading words in lexicographic
order with 1 preferred have 1 at each opening and 2 at each close,
and the stack rule recovers the pairing. There are
\(\binom{2u}u/(u+1)\) such words by reflecting the first bad prefix.
Thus for each order word the spanned subspace has dimension at least
\(2^s/\operatorname{poly}(s)\), by multiplying over the fixed alphabet.
Polynomially many signed coordinate permutations of the \(2^s\)
row coordinates suffice to span the whole row space simultaneously
for every word. Indeed a uniform random such map sends a subspace
of relative dimension \(\alpha\) to one whose expected orthogonal
projector is \(\alpha I\) by signs and permutations. Its expected
dimension gained against any current span of codimension \(c\) is
at least \(\alpha c\) by taking the trace on the complement.
Iterate independently until the expected sum of codimensions over
at most \(|I_l|^s\) words is below one (\(I_l\) is this input alphabet).
This argument over the reals gives rational spanning by the same
integer matrices.

Use one direct summand per tuple of these permutations, polynomially
many. At each row site apply its permutation. At the order site the
spanning identities for its own word reconstruct every standard row
vector with its desired wire label, by linear combination across
summands and pairing labels. The Cartesian product of the summand
choices reconstructs all wires simultaneously. This costs \(O(\log s)\)
by direct sum, proving the claim.

At each place project \(T_A^{\otimes s}\) onto the chosen types.
For a vector pick a largest coordinate per index. For a matrix pick
a largest minor per index and apply its alternating two-column
functional on every pair, outputting the pairing label. The result
is \(R_s\) times a scalar with log absolute value
\(\sum_{li}(n_{li}/r_l)\log\|B_{li}\|_{\max,v}\).
All maps have norm at most one finitely. At infinity for each matrix
input there are at most \(2^s\) pairing rows per order word, each of
norm \(2^{s/4}\), and different words are separate blocks. The norm
cost is at most \(2^{3s/4}\) per input. For vectors a unit functional
can take the full Euclidean norm. These local operations use only
the order points.

Sum the resulting local lower bounds first on a fixed finite set
containing infinity and every place where any maximum differs from
one. The product inequality on \(R_s\) gives a nonnegative sum of
excesses there, since \(R_s\) has integral coefficients elsewhere
(include also the mask denominators). Divide by \(s\), take the limit,
then exhaust the places. This order of limits avoids summing a
geometric approximation error over infinitely many primes. This
proves (1). \(\square\)

Equivalently the total expected gap \(H+\lambda\log F_v-P_v\) is at
most \(\lambda\) times the tensor height **minus** the weighted
heights in (1), plus its stated constant. The geometry on these
types has already been paid for without a distribution theorem.
For vector decorations at their indices this works for the original
coefficients, even with zeros after deleting the affected terms.
It does not cover a single rank-one decoration at a distant site.
Even there, on a fixed type replacing each coefficient by any
proportional vector changes local prices just by the counts times
the scalar log norms, with zero global sum. Projective directions
can still matter.

## Short windows on a rational base

Work in the genus-zero setting with global coordinate \(t\) centered
at the fiber. Use rational frames regular and invertible there.
The following choice is fixed before \(X\) and works for each factor.
The [denominator staircase](CM_NEWTON_HORIZONTAL_DENOMINATOR_GROWTH.md)
is unchanged at good places.

**Lemma (uniform span).** After a fixed rational change of frame,
there is a constant \(B\) such that every \(B\) consecutive vector
coefficients span two dimensions in characteristic zero. Outside
finitely many characteristics, for the good split places and
\(p\in I\), the same holds on reduction for blocks contained in

* \([0,p)\) for either label, without scaling,
* \([p,2X)\) for an ordinary label after multiplication by \(p\),
* \([0,2X)\) for a failed label without scaling.

**Proof.** Write \(Y'=A Y\). First prescribe the horizontal matrix
through order three to start with \(I,E_{11},E_{12},E_{21}\), by
multiplying on the left by the truncated desired matrix times the
old inverse (truncate the product). This ensures that for any
constant nonzero row \(u\), the matrix with rows \(u,uA\) is invertible
over the rational function field. Otherwise the constant line
\(\ker u\) is invariant, so the first four horizontal coefficients on
that line stay there, impossible by spanning. This proof works in
large characteristic since the recursion through three divides by
units. The numerator degree of \(\det(u;uA)\) is bounded by a fixed
\(d\) after a common denominator is chosen.

Choose \(d+3\) distinct nonzero rational regular points of \(A\) and
divide \(Y\) by a polynomial \(g\) with double roots exactly there,
\(g(0)=1\). Denote the new solution by \(Z\), its matrix by
\(C=A-(g'/g)I\). For \(z=uZ\), the matrix \(L\) with rows \(u,uC\) still
has the same determinant. Recover \(Z=L^{-1}(z,z')^t\).
The equation \(z''=(uC'+uC^2)L^{-1}(z,z')^t\) after clearing denominators
is a nonzero polynomial differential equation of order two, with
coefficient degrees bounded by some \(D_0\) uniformly in \(u\) and in
large characteristic. Conversely every polynomial solution gives
a rational horizontal vector by the same recovery, by differentiating
the two rows. All rational operations here use fixed denominators
and the determinant, so the recovered vector multiplied by \(g\) has
a common denominator and numerators of degrees at most
\(\deg z+O(1)\) uniformly, the denominator of bounded degree.

If a block beginning at \(a\) is killed by a row, truncate its scalar
series just before \(a\). The polynomial through degree \(a-1\) solves
the scalar equation exactly for \(B>D_0+3\). Indeed its residual has
degree at most \(a-1+D_0\) and vanishes through \(a+B-3\) by the series
identity. For prefixes before \(p\) only the integral coefficients
through the block end are needed. For the scaled ordinary series
the same argument uses all coefficients from zero, including the
zero reductions below \(p\). The truncated polynomial is nonzero
since the first four terms starting at zero, or at \(p\) after scaling,
span the plane by horizontal recursion and the nonzero initial
vector at that start. If those four terms overlap the block, their
nonzero scalar coefficient must still precede it.

The determinant is a unit at three or more chosen roots of \(g\).
There \(L^{-1}\) has at most a simple pole because only the second
row of \(L\) can have poles, of order at most one.
The double roots ensure that the recovered nonzero vector
\(gL^{-1}(z,z')^t\) for \(A\) vanishes
at each of the three points. This is impossible in characteristic
zero. In characteristic \(p\) a positive order of vanishing at a
regular point is a multiple of \(p\) by the leading derivative.
A nonzero numerator must have degree at least \(3p\), whereas its
degree is less than \(2p+O(1)\). This proves the lemma. \(\square\)

Increasing \(B\) simultaneously for the three systems is harmless.
One application of (1) now keeps the same exact sum register but
places the columns
\[
           A_{1i}=[a_i,a_{i-1},\ldots,a_{i-2B+1}]
\]
at the first index, with analogous columns on the others. These
are coefficients of finitely many fixed shifts, including the
original as column zero. Even the earliest column indices tend to
infinity. Every matrix has full rank. At the places of the lemma
each has an integral right inverse over the local field (entries
of the inverse map integral), using either a unit block or \(p\)
times the inverse of a scaled unit block. One of the two sides of
\(p\) always contains \(B\) columns, for \(X\) large. Thus the wires can
be recovered contractively without knowing the reduction type.
The original tensor is a projection. The lower bound (1) for this
enlargement does not descend through that projection.

## The unmodified tensor at finite places

Use the frames of the lemma, without adding any columns. Write
\(f\) for the number of ordinary labels. In the cubic counting problem
\(f=2\) or \(3\) under the level and degree-one hypotheses of the
[full jet comparison](CM_NEWTON_ADELIC_JET_COMPARISON.md).
Let \(S\) denote the contracted sector and
\(L=\lfloor(2X-p)/(3B)\rfloor\). For \(L\ge1\) we have

**Proposition (two-sided cost of removing the orders).** For every
local price of Theorem A.1, with \(d_l\) as above,
\[
\begin{split}
 w\log L+\sum_l d_l\log 2+f\lambda\log p
 &\le P_v(T)\le H(T)+f\lambda\log p,\\
 f\lambda\log p &\le P_v(S)\le H(S)+f\lambda\log p .
\end{split}                                                     \tag{2}
\]
In particular with \(p\le(2-\epsilon)X\), \(0<\epsilon<1\) fixed,
\[
  0\le H(T)+\lambda\log F_v(T)-P_v(T)
          \le w\log((3m-2)/L)=O_\epsilon(w).
\]
The contraction loses \(w\log m+O_\epsilon(w+\sum d_l)\) locally,
the same leading geometric term for both types. The implicit constants
also depend on the fixed frames. This holds even with all seven
sites distinct and with possible zero coefficients.

**Proof.** Keep indices \(p+3Bh+r\), \(0\le h<L\), \(0\le r<B\) in
each input. The output determines \(h_1+h_2+h_3\) since the sum of
the three residues is less than \(3B\). Forget its residue by a basis
map of finite norm one. The residue at each input is still present.
After scaling each ordinary factor by \(p\), the lemma permits an
integral map on that input controlled by \(h\), converting the residue
and vector to an identity wire. This leaves the polynomial mask of
length \(L\). Evaluate the output at \(L\) distinct residues, lifting
them integrally. The three input Vandermonde matrices have unit
determinant, so we obtain a common label of size \(L\) by contractions.
This proves the first lower bound. The same restriction starting
at \(X\) in characteristic zero works with \(\lfloor m/(3B)\rfloor\)
blocks, so geometric growth needs no nonvanishing hypothesis on
individual coefficients in these frames. The price upper bound follows
from transport and interpolation as before and the finite norm
\(p^f\). For \(S\), reduce the scaled three sector polynomials. Each
has a first nonzero vector term, so their tensor product has nonzero
leading term. Its unit coordinate gives the second lower bound,
and the upper bound follows by the same norm rule. To see the
stated contraction error, bound \(H(S)\) by transporting its three
vector legs to the output, or by the rank-eight bound. \(\square\)

For the upper edge where \(L=0\) only \(O(B)\) rational primes are
missed per window. For the uniform estimate discard a strip of
length \(\epsilon X\) at the upper end with weighted cost at most
\(\epsilon X+o(X)\) by the rational prime number theorem and
\(\sum_{v\mid p}n_v=1\). A fixed positive weighted deficit can be
tested on interior windows by dyadic subdivision and then choosing
\(\epsilon\) small. The common triple \((p,p,p)\) is retained even
before making the restrictions. Its scaled coordinate can vanish
for a failed label. The proof uses the whole block there.

For bounded placements and fixed \(\lambda\), (2) bounds the weighted
sum of comparison gaps in the interior by \(O_\epsilon(X/\log X)\).
In particular \(P_v(T)-H(T)\) is positive there for both types for
large \(X\). Tensor powers multiply all these values and errors by
the same factor. This is a local statement. It does not bound gaps
at small or exceptional places. Nor is the error uniform after
division by \(\lambda\) if \(w/\lambda\) grows like \(\log X\) or faster.

## A real signal at growing distance

There is an exact two-site test of this last regime on the original
coefficients. Choose \(X\) divisible by \(B\). Split the first order as
\(i=X+Bq+r\), \(0\le r<B\). Put \(q\) alone at distance \(d>0\) from
everything else, including \(r\). This is a new placement after a
basis reshaping, not a free move of the residue. Let \(J=X/B\) and
\(h\) be the number of blocks with last index at least \(p\).
Rows have disjoint support since \(r,j,k,i+j+k\) determine \(q\).
Over any place this gives an orthogonal direct sum of rows, using
the finite maximum or infinite Euclidean norm \(R_{qv}\). Hence
\[
 H=d\log J,\qquad
 P_v=d_v'\log\sum_q R_{qv}^{\lambda/d_v'},\qquad
 d_v'=d+\tfrac{\lambda}{2}{\bf1}_{v\mid\infty}.
\]
Indeed each row is locally equivalent to its norm times a unit
coordinate, and over the ground field the rank is \(J\).

At the target places, for \(2X-p\ge B\), the other two labels supply
their maximal norms. A failed first label contributes one to every
row **norm**. An ordinary first label contributes \(p\) in exactly
\(h\) rows (including the row straddling \(p\) by first occurrence),
and one elsewhere. Thus the comparison gap is
\[
 G_v=\begin{cases}
 0&\text{first failed},\\
 -d\log\big(h/J+(1-h/J)p^{-\lambda/d}\big)&\text{first ordinary}.
 \end{cases}
\]
After contraction to the one remaining site \(P_v(S)=f\lambda\log p\),
so the local contraction loss is \(d\log J-G_v\). Placing each order
in turn at distance \(d\) and multiplying the three tests makes the
total gap \(f\) times the second expression. For \(d=\lambda\log X\)
and \(p/X\to u\in(1,2)\) this expression divided by \(\lambda\log X\)
tends to \(-\log(2-u+(u-1)/e)>0\). The distinction persists per copy.
Its sign reduces the advantage of an ordinary pole. The failed
case has **less** comparison gap and loses more on contraction.

Yet Jensen's inequality gives at all places
\[
  P_v-H\ge {\lambda\over J}\sum_q\log R_{qv}
           +{\lambda\over2}{\bf1}_{v\mid\infty}\log J .
\]
Summing already proves the product inequality by the individual
row heights, for any nonzero rows with these supports. No assumed
distribution of failures enters. This accounts also for the
archimedean normalization and every exceptional place. A clearing
scalar adds \(\lambda\log|Q|_v\) to both prices, including the cost
at infinity, with weighted sum zero. At an interior place clearing
by \(p^3\) changes the norm exponent from \(f\) to \(f-3\).
In particular the extra divisibility at a failure cannot be charged
again on top of the gap.

## The usual Legendre frame can reverse the local sign

The choice of rational frame in the span lemma matters even for
the sign of the excess over the geometric price. Here is a linked
control with the same exact sum register. Center the Legendre
family at \(z=1/2+t\), write \(L=z(1-z)\), and use the
[horizontal equations](CM_NEWTON_HORIZONTAL_DENOMINATOR_GROWTH.md)
\(Lu'=-w/4,\ Lw'=-Lu+L'w\) with initial vector \((1,0)\).
Take three copies. For \(p\ge7\), \(X\le p\le2X-5\), the minimum
coefficient valuation in **each** order interval \(I\) is
\[
  \min_{i\in I} v_p((u_i,w_i))=
  \begin{cases}
     -1 & p\equiv1\bmod4,\\
      1 & p\equiv3\bmod4 .
  \end{cases}
\]
In each case \(i=p\) attains it.

Indeed \(4Lu''=u\), so odd \(u\) and even \(w\) coefficients vanish
and for even \(n\ge0\)
\[
 u_n={\prod_{0\le j<n,\ j\ {\rm even}}(2j-1)^2\over n!},
 \qquad w_{n+1}={8n-1\over n+1}u_n .
\]
For \(n<2p\) there is at most one factor of \(p\) in the factorial.
At \(n=p-1\) the last formula loses one valuation since \(p\nmid9\).
If \(p\equiv1\bmod4\) the first even \(j\) with \(p\mid2j-1\)
is \((3p+1)/2\). Thus \(w_p\) has valuation \(-1\), minimal
since the denominator of \(w_{n+1}\) divides \((n+1)!\).
If \(p\equiv3\bmod4\) that first \(j\) is \((p+1)/2\).
Every relevant even index \(n\) (including \(i-1\) for odd \(i\))
is at least \(X-1>(p+1)/2\). The squared factor contributes two
valuations and \(w_p\) has valuation exactly one. This also identifies
the ordinary and failed classes at good primes by first occurrence.

Both \(T\) and \(S\) have minimum valuation three times the displayed
minimum, by the nonzero leading term after scaling. In particular
at the failed places \(P_v(T)-H(T)\le-3\lambda\log p\) **at every
planar placement**, without any clearing. This is an actual negative
local term of linear total size along dyadic windows by the prime
number theorem in progressions. At a single site it is canceled
to leading order already by the ordinary primes in the same interval.
Thus a blanket assertion that keeping separate orders can never
give a negative local term would be false. The example uses linked
elliptic factors and says nothing about the frequency of one failure
in the real-cubic problem. It also shows why changing to the frames
of the lemma can discard arithmetic information.

## Scope and checks

For rational frames the raw box at an archimedean embedding has
\(\log F_v(T)\le\sum_l 2X\log^+(1/\rho_{lv})+O_v(\log X)\)
by Cauchy on smaller convergence disks. At any fixed exceptional
finite place convergence gives the analogous upper bound with a
bounded remainder. Neither cost is assumed sublinear. Higher-degree
places are included in (1) and in the row calculation. Only in
counting the target do we restrict to good degree-one places.
The [cusp omission bound](CM_NEWTON_CUSP_OMISSION.md) still gives
\(A\le3-9[K:\mathbf Q]/8\) for the genus-zero lifted disks. The
auxiliary frame poles here are regular points of the original
system and supply no new monodromy or disk credit.

The span and mask arguments require no independence among the
three systems. In particular linked copies obey them too, and
the local calculations allow \(f=0\) for an all-failed test outside
the counting hypotheses. The geometric price alone cannot detect
independence. The result leaves open a placement with separated
single vector coefficients at growing distance, or a more selective
mask, for which projective directions impose new arithmetic
constraints. The estimates give no improvement in the denominator
constant or in ordinary density.

Run `python3 verify_cm_newton_order_registers.py` here for finite
checks of the pairing spans, integral extraction and row calculation.
The arrays for those checks are synthetic. A separate exact rational
recursion checks the Legendre interval minima at 87 primes in the
six windows starting at powers of two from 8 through 256.
