# At most 81 binary words of length 22 and distance ten

**Theorem (Length 22).** Every binary code of length 22 with minimum
Hamming distance at least ten has at most 81 words. Equivalently,
\[
                     A(21,9)=A(22,10)\le 81 .
\]
This is a computer-assisted proof with an [integer checker](replay/check_binary_22.cpp).
It assumes no linearity, encoder, translation kernel or symmetry of the code.

The [64-word constructions](FIVE_FACTOR_CODES.md#three-codes-at-length-22)
give the other end of the interval. [Gijswijt, Mittelmann and Schrijver,
Table 1](https://arxiv.org/pdf/1005.4959) give 84 by quadruple distances.
[Luo et al., Appendix F.2, p. 44](https://arxiv.org/pdf/2611.07962#page=44)
and the [Shoal report, §§2–6](https://shoal.club/news/binary-code-a22-10/)
each report 82. The latter describes using distant neighbors and spectral
moments. Neither proof of 82 was replayed here. All inequalities needed
below are derived here.

## Why count triangles

Suppose there are 82 words at mutual distance at least ten. Puncture
the last bit and append parity. The punctured
distance is at least nine and the restored distance is even and at least
ten. These same operations in opposite directions give the equality of
the two maxima. We work with the resulting even code.

The signs of the 22 columns have a Gram matrix close to a scalar matrix
in a precise sense below. We measure the deviation by its squared norm
\(E\). Bounds on the third moment then limit the effect of this deviation
on the codewords. To contradict this limit we test each word against a
weighted sum of its neighbors. This brings in triangles. In particular,
many neighbors at distances 14 and 16 force either pairs at distance 12
or additional triangles with a side of length 16. The weights let us
count both alternatives in the same inequality.

## Two matrix identities

Write \(H\) for the \(82\times22\) sign matrix, with rows \(x_i\) and a
minus sign for a one bit. Set
\[
 G=HH^T,\quad D=H^TH-82I,\quad E=\operatorname{tr}D^2,\quad
 P=HDH^T=G^2-82G .
\]
For \(i\ne j\) put \(e_{ij}=(d(i,j)-10)/2\in\{0,\ldots,6\}\),
and set \(e_{ii}=0\). Write \(B=(e_{ij})\), \(J\) for the all-ones matrix,
and define
\[
 r_i=46-\sum_j e_{ij},\qquad
 z_i=16\sum_j e_{ij}(e_{ij}-1)-996 .
\]
Since \(G=20I+2J-4B\), its row sums are \(4r_i\). Also
\[
 P_{ii}=z_i,\qquad
 P_{ij}=-492+168e_{ij}+8(r_i+r_j)+16(B^2)_{ij}\quad(i\ne j).       \tag{1}
\]
Indeed the diagonal of \(G^2\) is \(22^2+4\cdot81+16\sum_j e_{ij}(e_{ij}-1)\).
Off the diagonal the mixed terms with \(J,B\) in the square are
\(-8(92-r_i-r_j)\). In particular \(\sum_i z_i=\operatorname{tr}P=E\)
since \(\operatorname{tr}D=0\).

Each eigenvalue of \(D\) has absolute value at most \(\sqrt E\).
The largest eigenvalue of \(G\) is at most \(82+\sqrt E\), so
\[
 \sum_i r_i\ge0,\qquad
 4\sum_i r_i^2\le (82+\sqrt E)\sum_i r_i,\qquad
 \sum_i\|x_iD\|^2=82E+\operatorname{tr}D^3\le(82+\sqrt E)E .        \tag{2}
\]
The first two inequalities follow by testing \(G\) and \(G^2\) on the
all-ones vector. Two columns with the same parity of the number of
minus signs have inner product \(2\bmod 4\). There are at least
\(2\binom{11}{2}=110\) such unordered pairs. Thus \(E\ge880\).

## The local counts

At a fixed row write \(t,a,b\) for the numbers of other words at
distances \(12,14,16\). Identify each neighbor with the set of
coordinates where it agrees with the row. Distances between neighbors
are symmetric difference sizes. At most one neighbor has distance
at least 18, since two agreement sets of size at most four cannot be
ten apart. Let \(g\) be its value of \(e\), or zero if absent. Then
\[
 r=46-t-2a-3b-g,\qquad z=16(2a+6b+g(g-1))-996 .
\]

The \(b\) six-sets intersect pairwise in at most one point. Eight
six-sets would have 48 incidences on 22 points, hence at least
\(18\binom22+4\binom32=30\) pair intersections by balancing point
degrees. Only 28 are available, so \(b\le7\).
For \(g=4\) the six-sets avoid the four-set, giving \(b\le4\) since
five would use at least \(30-\binom52=20\) points. For \(g\ge5\)
we have \(b=0\), and for \(g=6\) also \(a=0\).

These bounds give \(E\le6232\). Indeed, when \(g\ne6\),
\[
 z+16r=16(3b+g(g-2)-t)-260\le76 .
\]
Rows with \(g=6\) occur in complementary pairs, with opposite row
sums and both \(z=-516\). Sum over all rows and apply (2) to get
\(E\le82\cdot76\).

The \(a\) eight-sets intersect each other in at most three points and
each six-set in at most two. A pair of eight-sets gives distance 12
exactly when its intersection has size two. For a family \(U\) of
eight-sets let \(j(U)\) count such unordered pairs.

**Lemma (Six and seven neighbors).** With the intersection restrictions
just given, the following hold.

* For \(b=6\), take \(U\) to consist of the eight-sets meeting every
  six-set in exactly two points. Then \(3|U|-j(U)\le30\).
* For \(b=7\), take \(U\) to consist of all the eight-sets. Then
  \(a\le9\), with \(j(U)\ge2\) for \(a=8\) and \(j(U)\ge9\) for \(a=9\).

**Finite proof.** For \(b=6,7\) write \(n_p\) for point degrees in
the six-sets. If \(u\) points are unused and \(m\) pairs of six-sets
miss each other, then
\[
 m+u+\sum_{p:n_p>0}\binom{n_p-1}{2}
   =\binom b2-6b+22=1 .
\]
This follows by counting shared points and subtracting the incidences
beyond the first at used points. There are exactly three types up to
permutations. Type 0 has one unused point, type 1 has one missing pair,
and type 2 has one triple point. Make one point for each intersecting
pair except those already supplied by the triple, then fill each set
to six with private points. This determines all incidences.

The checker generates all 22-bit masks of weight eight with the stated
intersections against these six-sets. It joins two masks if they meet
in at most three points and marks an edge if they meet in two. It tests
cliques, with \(j\) the number of marked edges. For \(b=7\) it suffices
to reach sizes 8, 9 and 10. For \(b=6\) any violation survives deleting
a vertex of marked degree at least three, since \(3|U|-j(U)\) cannot
decrease. Thus a violation exists only if one exists with maximum
marked degree at most two. Stop as soon as the score exceeds 30.
At degree at most two the score is at least \(2|U|\), so at most 16
selected vertices are ever needed.

The search starts with one edge of each orbit under permutations of
equal-incidence points and lifts of block swaps preserving the incidence
multiset. A lift rematches the points bijectively by their new incidence
columns. The checker deletes an orbit only after testing its representative.
In any violating clique take the earliest orbit of one of its edges.
Move that edge to the representative. No other edge can move into an
earlier orbit. Thus the remaining graph still contains the entire image.
This argument works for any subgroup of the symmetries.

After fixing the first pair, try additional vertices in increasing order,
keeping only common neighbors. For six blocks, each candidate stores the
mask of its marked neighbors already selected. Discard additions exceeding
degree two at either endpoint. A remaining vertex with \(p\) marks to the
current clique adds at most \(3-p\) to the score, since future marks can
only reduce the gain. This justifies both upper estimates in the recursion.
For seven blocks only branches unable to reach size eight are skipped.

| Six-sets | Type | Candidate eight-sets | Pair orbits | Recursive calls |
|---:|---:|---:|---:|---:|
| 6 | 0 | 735 | 284 | 1,842,720 |
| 6 | 1 | 781 | 1,261 | 6,823,914 |
| 6 | 2 | 807 | 1,002 | 10,498,007 |
| 7 | 0 | 465 | 23 | 85,363 |
| 7 | 1 | 155 | 23 | 49 |
| 7 | 2 | 591 | 529 | 265,608 |

No violating clique occurs. This proves the lemma.

## Counting the same triangle from its sides

For each row set
\[
 R=\begin{cases}
 \max(0,3a-30)& b=6,\\
 2 & b=7,\ a=8,\\
 9 & b=7,\ a=9,\\
 0 & \text{otherwise}.
 \end{cases}
\]
Choose \(v=8\) or \(9\). Give a pair weight \(w_{ij}=w_{ji}\)
according to its distance, with zero diagonal.

| Distance | 10 | 12 | 14 | 16 | 18 | 20 | 22 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Weight | 0 | \(v/8\) | 0 | \(v\) | 22 | 18 | 0 |

We claim
\[
                 \sum_{i,j}w_{ij}(B^2)_{ij}\ge v\sum_i R_i .       \tag{3}
\]
To see the counting convention, expand the left side as a sum over
ordered triples of distinct vertices of \(w_{ij}e_{ik}e_{kj}\).
Each pair counted by \(j(U)\) at a center has side lengths
\(14,14,12\). The two orientations of the length-12 side contribute
\(2(v/8)\cdot2\cdot2=v\). Its opposite center is unique in that triangle.

When \(b=6\), each of the \(a-|U|\) omitted eight-sets meets some
six-set in zero or one point. Choose one such six-set for it. The
resulting triangle has sides \(14,16,14\) or \(14,16,12\). Along the
length-16 side the two orientations contribute respectively \(8v\)
or \(4v\). The first triangle can be chosen at most twice, once from
each endpoint of that side. The second can be chosen only once, at
the vertex incident to both 14 and 16. Thus each omission accounts
for at least \(4v\) without overcounting. These triangles are disjoint
from the preceding type. By the lemma \(j(U)+4(a-|U|)\ge3a-30\)
when \(b=6\). The case \(b=7\) uses only \(j(U)\). All other
contributions are nonnegative, proving (3).

## Testing the third moment

For each row, suppress the index \(i\) and put
\[
 Y=\sum_j w_{ij},\quad W=\sum_j w_{ij}^2,\quad
 X=\sum_{j\ne i}w_{ij}(4e_{ij}-2),\quad u_i=\sum_j w_{ij}x_j .
\]
Then \(x_i\cdot u_i=-X\) and \(\|u_i\|^2\le20W+2Y^2\)
by the off-diagonal bound \(G_{jk}\le2\) and nonnegative weights.
For any real \(\lambda\), expand
\(\|x_iD-u_i-\lambda x_i\|^2\ge0\). This gives
\[
 \|x_iD\|^2\ge
  2\sum_j w_{ij}P_{ij}-20W-2Y^2+2\lambda(z+X)-22\lambda^2 .
\]
Use \(\lambda=(z+X)/22\) separately for each row and sum. In (1)
the \(r_j\) term has the same weighted sum as the \(r_i\) term.
Also \(-492+168e=-408+42(4e-2)\). With (3) we obtain
\[
 \sum_i\|x_iD\|^2\ge\sum_i L_v(i),\qquad
 L_v=\frac{(z+X)^2}{22}-20W-2Y^2
       +2\big((16r-408)Y+42X+16vR\big).                            \tag{4}
\]
Only the summed inequality is used here. In particular (3) need not
hold at each center separately.

The point of the weights at distances 12 and 16 is the factor of
eight in the contribution of a \(14,14,12\) triangle before weighting.
The other weights and the coefficients below are choices for a
finite inequality. One can seek them by bounding \(L_v\) below by
an affine function of \(z,r,r^2\) on the list of allowed rows.
The term in \(r^2\) allows a loss on individual rows with large
imbalance, which (2) controls after summing.

The second finite calculation gives the following **row inequalities**.
\[
 \begin{aligned}
 L_8&\ge140z+2850r-90r^2-260,\\
 L_9&\ge184z+3500r-80r^2-1300.                                    \tag{5}
 \end{aligned}
\]
For reproducibility, loop over \(g\in\{0,4,5,6\}\) and all nonnegative
\(t,a,b\) with \(t+a+b+[g\ne0]\le81\), \(b\le7\).
For \(g=4\) require \(b\le4\), for \(g\ge5\) require \(b=0\),
for \(g=6\) also \(a=0\), and for \(b=7\) require \(a\le9\).
These 42,046 tuples include every possible row. Substitute the weights
above into (4). The minimum left minus right in (5) is \(68/11\)
and \(140/11\), respectively. For example \(t=g=0,a=14,b=6\)
gives \(r=0,z=28,R=12\) and \(X=60v,Y=6v,W=6v^2\),
attaining both minima. The checker scales the weights by eight and
compares after multiplication by \(22\cdot64\), using signed 64-bit
integers. All intermediate magnitudes are below \(10^{12}\) by the
loop bounds.

For \(880\le E\le1900\) the sum of \(2850r-90r^2\) is nonnegative
by (2), since \(90(82+44)/4=2835\). For \(1900\le E\le6232\)
the sum of \(3500r-80r^2\) is nonnegative since \(80(82+79)/4=3220\).
Use the first line of (5) in the first interval and the second in the
second interval. By (2), (4) and \(\sum_i z_i=E\), we would have
\[
 \begin{array}{ll}
 (58-\sqrt E)E\le82\cdot260 & (880\le E\le1900),\\
 (102-\sqrt E)E\le82\cdot1300 & (1900\le E\le6232).
 \end{array}
\]
Both functions are concave. At the endpoints, using \(30,44,79\)
as strict upper bounds for the three square roots, the first function
exceeds \(24640,26600\) respectively and the second exceeds
\(110200,143336\) respectively. These exceed the respective limits
\(21320,106600\). This contradiction proves the theorem.

## Replay

Run from the repository root with assertions enabled.

~~~sh
mkdir -p .scratch
g++ -std=c++17 -O3 -march=native -Wall -Wextra \
  research/combinatorics/replay/check_binary_22.cpp -o .scratch/check_binary_22
.scratch/check_binary_22
~~~

The GCC 13.3 internal replay gives scaled minima 8704 and 17920
and the six counts above. It also tests the last comparison on every
integer from 880 to 6232 by squaring positive quantities. The proof
uses no numerical solver or
external code list. The checker verifies the finite steps. The matrix
argument and the completeness of the reductions require mathematical
review. No formal verification, independent replay or priority claim
is made.

## The construction question

**Open question.** Can a binary code of length 22 and minimum distance
at least ten contain 65 words?

Split on a coordinate and delete it. The two classes need distance
ten internally and nine across classes. Conversely restoring the class
bit suffices. By the length-21 entry of Table 1 of Gijswijt, Mittelmann
and Schrijver, the smaller class need only range from 32 down to 18.
This use of the table concerns only the search. Maintaining actual
words in each class realizes the two distance distributions, the
cross distribution and the projection counts together. Even words suffice even for a prescribed split, since one can replace
a different bit by the parity of the others while retaining the class bit.

For the related length-23 target with an affine nonconstant output,
choose that output as input bit \(s\) after an affine change of
variables. Each remaining quadratic coordinate is a quadratic in
\(x\in\mathbb F_2^6\) plus \(s\) times an affine form in \(x\).
Thus the two halves after puncturing are \(g(x)\) and \(g(x)+Ax+b\).
The search varies their shared quadratic terms as well as their
affine terms and restricts to even full words.

The [paired search](replay/search_paired_codes.cpp) is a separate
heuristic. It starts without either half prescribed, changes two positions
per move and scores distances in the restored code. Each unordered
pair at distance eight, six or below six costs 1, 9 or 60 respectively.
The source fixes the seeds, 12 trials per split, cooling schedule,
600,000 proposals per trial at length 22 and 150,000 at length 23.
The best 32+33 trial had 72 within-class pairs at distance eight
and 51 cross pairs at distance seven before restoration. The best
penalty over the 15 splits was 120 at 30+35. At 64+64 the minimum
observed penalty was 1699. None reached zero. These trials exclude
no split or encoder family and play no role in the upper bound.

~~~sh
g++ -std=c++17 -O3 -march=native -Wall -Wextra \
  research/combinatorics/replay/search_paired_codes.cpp -o .scratch/search_paired_codes
.scratch/search_paired_codes
~~~
