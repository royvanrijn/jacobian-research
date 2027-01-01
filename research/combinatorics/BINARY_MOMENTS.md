# Weighted triangles and signed moments for binary codes

**Theorem (Eighty words).** Every binary code of length 22 and minimum
Hamming distance at least ten has at most 80 words. Thus
\[
                 64\le A(21,9)=A(22,10)\le80 .
\]
The lower end comes from the [64-word examples](FIVE_FACTOR_CODES.md#three-codes-at-length-22).
The upper bound is a computer-assisted result. The argument below excludes
81 directly. It assumes neither linearity nor symmetry.

**Theorem (Odd sizes).** Normalize an even code of odd size by switching
each column of odd weight. At length 23, size 149 and minimum distance
at least ten, the number of columns with sign sum \(1\bmod 8\) must
belong to \(\{0,1,2,3,19,20,21,22,23\}\). At length 27, size 169 and
minimum distance at least twelve, **every** column must have sign sum
\(1\bmod8\). These are necessary conditions.

**Length 23.** The [contact argument](../../unpublished/binary-distance-ten/main.tex)
excludes all 149-word cases and gives \(A(23,10)\le148\). The
[exclusion of 150](BINARY_23_UPPER.md) is a separate argument.

## A common test

For even minimum distance \(d\), take any proposed size \(M\), puncture
one coordinate and append parity. The punctured distance is at least
\(d-1\), so the restored distance is even and at least \(d\). This
also proves the equality with the punctured maximum. For odd \(M\)
the number of odd columns is even, so the normalization above preserves
even row weight.

Write \(H\) for the sign matrix, with rows \(x\) and a minus sign for
a one bit. For \(I\subseteq[n]\) put \(x_I=\prod_{i\in I}x_i\),
\(S_I=\sum_x x_I\), and \(G=HH^T\). The basic local test sums a
polynomial of \(X=x\cdot y\) over \(y\), optionally multiplied by
\(x_J y_J\). If \(K_j(X)=\sum_{|I|=j}x_I y_I\), this gives
\[
 \sum_y x_J y_J K_j(x\cdot y)=\sum_{|I|=j}x_{I\triangle J} S_{I\triangle J}.
                                                               \tag{1}
\]
It holds at any sign vector \(x\). The empty mask reads distances.
Singleton masks keep the signs at each coordinate. On a code row,
the vector of singleton tests for \(K_1\), after undoing the signs
of \(x\) and subtracting \(Mx\), is \(xD\) with \(D=H^TH-MI\).
Testing this vector against weighted neighbors counts triangles.
At a fixed even center, subtracting the empty test from a singleton
test doubles the contribution on a coordinate slice and cancels the rest.
This gives stronger congruences than the unsigned sum.

Both tests retain integer projections. For \(s\) positions \(T\),
the cell at pattern \(v\) has size
\(2^{-s}\sum_{I\subseteq T}v_I S_I\), by expanding its indicator.
Its integrality gives individual residues, and its capacity is at most
\(A(n-s,d)\) by deletion. In particular every singleton at size 149
and length 23 has absolute sum at most \(2\cdot80-149=11\).

The [earlier triangle proof](BINARY_22_UPPER.md) used the same Gram
matrix at 82 words. Here the local bound charges every shortfall in
an intersection, including those of ten-sets, and the spectral
comparison keeps the unavoidable singleton energy of an odd code.
The [150-word proof](BINARY_23_UPPER.md) uses signed tests at rows
away from exceptional distances. The odd-size test below uses all
even centers, so it remains valid at exceptional rows as well.

For comparison, [Gijswijt, Mittelmann and Schrijver, Proposition 1 and
Table 1](https://arxiv.org/pdf/1005.4959) give the quadruple-distance
bound 84 at length 22. [Shoal, §§2–5](https://shoal.club/news/binary-code-a22-10/)
report 82 and describe local incidence searches. [Tseng and Yu,
v2, Theorems 7 and 13 and Table I](https://arxiv.org/pdf/2612.18146)
bound projected pair counts by balancing integer cells and by filling
them to capacity. Those averaged inequalities do not retain the signed
difference in (1). None of these numerical upper bounds is a premise.

## The row test at length 22

Put \(E=\mathrm{tr}(D^2)\), \(P=HDH^T=G^2-MG\). For distinct rows
write \(e_{ij}=(d(i,j)-10)/2\), with zero diagonal, and \(B=(e_{ij})\).
Let \(r_i=(10+M)/2-\sum_j e_{ij}\), \(z_i=P_{ii}\).
Squaring \(G=20I+2J-4B\), with \(J\) all ones, gives
\[
 G{\bf1}=4r,\qquad z_i=480-18M+16\sum_j e_{ij}(e_{ij}-1),
\quad
 P_{ij}=(M-40)(4e_{ij}-2)-4M-80+8(r_i+r_j)+16(B^2)_{ij}
 \quad(i\ne j).
\]
Since \(D\) is traceless and every eigenvalue has modulus at most
\(\sqrt E\), writing \(U=M+\sqrt E\) yields
\[
 \sum z_i=E,\qquad \sum_i\|x_iD\|^2=ME+\mathrm{tr}(D^3)\le UE,\qquad
 4\sum r_i^2\le U\sum r_i,\qquad 4\sum r_i=\sum_k S_k^2\ge22(M\bmod2).
                                                               \tag{2}
\]
The third inequality tests \(G^2\preceq UG\) on the all-ones vector.

Give distances 12, 16, 18 weights \(u,6u,y\), respectively, with
\(u\ge0,\ y\ge2u\), and all other entries weight zero. At one row
write \(t,a,b\) for the counts at 12, 14, 16. At most one distance
is at least 18, since two agreement sets of size at most four cannot
be ten apart. Write \(g\) for its \(e\), or zero if absent.
The key local estimate is
\[
        \sum_{ij} w_{ij}(B^2)_{ij}\ \ge\ 8u\sum_i R_i.             \tag{3}
\]
Here \(R\) is zero except for the following rows, where \([s]_+=\max(s,0)\).

| Condition | \(R\) |
|---|---|
| \(b=4,g=4\) | \([a-9]_+\) |
| \(b=5\) | \([a-13]_+\) |
| \(b=6\) | \([4a-41]_+\) |
| \(b=7,\ a\le6\) | \([3t/2-15]_+\) |
| \(b=7,\ a=7\) | \([3t/2-6]_+\) |
| \(b=7,\ a=8\) | \(\max(2,3t/2-3/2)\) |
| \(b=7,\ a=9\) | \(\max(9,3t/2+6)\) |

### Allocating a triangle

At each center represent neighbors by their agreement sets. Distances
are symmetric difference sizes. The six-sets meet pairwise in at most
one point. An eight-set meets each six-set in at most two and any
other eight-set in at most three. A ten-set meets them in at most
three and four, respectively. Call an intersection below the relevant
maximum a miss.

At a center take the following credits in units of \(8u\). We specify
both incident sides and the opposite side to avoid counting the same
credit twice.

| Incident distances | Opposite distance | Credit |
|---|---|---:|
| 14, 14 | 12 | 1 |
| 14, 16 | 12 or 14 | 3 |
| 14, 18 | 12 | 1 |
| 12, 16 | 12, 14 or 16 | 3/2 |
| 12, 14 | 12 | 1/2 |

For sides with indices \(p,q,s\), the left side of (3) supplies
\(2(w_p qs+w_q ps+w_s pq)\) in total. For instance a \(12,14,16\)
triangle supplies \(36u\), exactly the credits \(3+3/2\) in these
units. A \(14,14,16\) triangle pays three units at each of two
vertices. The checker compares the total credits with the supply on
all unordered triples of indices \(0,\ldots,6\) at \(u=1,y=2\).
Scaling and monotonicity cover all allowed weights.

### Incidence and clique bounds

Eight six-sets would have 48 incidences and at least 30 pair
intersections by balancing degrees on 22 points, exceeding 28.
For \(g=4\) the six-sets avoid the four-set, so \(b\le4\) since
five need at least \(30-10=20\) points. For \(g\ge5\) there are no
six-sets, and \(g=6\) also rules out eight-sets.

For \(b=5,6,7\), let \(m_0\) count disjoint block pairs, \(v\) unused
points and \(d_p\) the point degrees. Counting shared points gives
\[
 m_0+v+\sum_{p:d_p>0}\binom{d_p-1}{2}=\binom b2-6b+22=2,1,1
\]
respectively. Thus the incidence data consist only of missing pairs
and triple points with no repeated pair, ordinary pair points,
private points filling each block to six, and unused points.
For \(b=4,g=4\) the same identity on the 18 available points has
right side zero. These descriptions give 1, 8, 3 and 3 types up to
permutations at \(b=4,5,6,7\).

Write \(J_8\) for the number of eight-set pairs meeting in two
points and \(L\) for the number of misses between eight-sets and
six-sets. Thus we already have \(J_8+3L\) credits. For \(g=4\) an
eight-set avoiding the four-set earns another unit.
The [finite incidence checker](replay/check_binary_triangles.cpp)
establishes the following bounds.

* For four blocks with \(g=4\), or five blocks, take eight-sets
  attaining every maximum against the blocks and the four-set when
  present. Among these a family with \(J_8=0\) has size at most
  9 or 13, respectively. Each excluded set earns at least one unit,
  and deleting one endpoint per marked pair eliminates all marks.
* For six blocks, \(4a-J_8-3L\le41\). A violating family of minimum
  size has no set with two misses. Give the others value 4 or 1
  according as they have zero or one miss. Any marked degree at least
  the value would permit deletion. Thus marked edges can occur only
  between value-four vertices, at degree at most three.
* For seven blocks, \(a\le9\), with \(J_8\ge2,9\) at sizes 8, 9.
  Call a ten-set tight if it meets every block in three points.
  Every other ten-set earns at least \(3/2\). A tight one needs 21
  incidences, hence the triple point and nine double points. The
  remaining nine-sets on 18 points have pair distances at least ten.
  Their number \(N\) satisfies \(10\binom N2\le18N^2/4\) by counting
  differences per point. Hence \(N\le10\).
  For \(a=7,8,9\) let \(p(T)\) count eight-sets meeting tight \(T\)
  in three points. The checker gives, respectively,
  \[
       \sum_{T\ {\rm tight}}(3-p(T))\le 2J_8+6L+12,\quad
       2J_8+6L+3,\quad 2J_8+6L-12 .
  \]
  Indeed every such meeting earns half a unit. Subtracting half the
  left side from \(J_8+3L+3t/2\) gives the credits claimed in (3).

For completeness, the checker enumerates all masks of weight eight,
then joins compatible pairs and marks intersection two. It anchors
each search at a pair orbit under equal-column swaps and lifts of
block swaps that preserve the incidence multiset. The lifts rematch
points bijectively. Only after testing a representative does it erase
the orbit. The first orbit occurring in any violation can be moved to
its representative without introducing an earlier pair. The subgroup
need not be the full symmetry group.

Each extension retains later common neighbors. For \(b<7\) values
are nonincreasing, and each remaining gain is at most its value minus
marks to the current family. Three bit masks track marked degrees at
least one, two and three. The degree cap and value-one restrictions
make each gain positive, so before a violation at most 41 vertices
can be selected. For seven blocks every clique reaching seven is
tested, extending also past nine to detect a violation. Tight ten-sets
are generated from all weight-ten masks and filtered against that
clique. Their own search joins intersections at most five, omits
nonpositive gains and prunes only by the sum of all remaining gains.
The sole type admitting tight ten-sets has 228 candidates. These
tests prove (3) by summing the credits.

### Six rational comparisons

At a row put \(Y=\sum w_{ij}\), \(W=\sum w_{ij}^2\) and
\(X=\sum w_{ij}(4e_{ij}-2)\). The vector \(v_i=\sum_j w_{ij}x_j\)
has squared norm at most \(20W+2Y^2\) and \(x_i\cdot v_i=-X\).
Expand \(\|x_iD-v_i-(z_i+X)x_i/22\|^2\ge0\), sum, and use (3).
Symmetry of the weights combines the two row sums in \(P_{ij}\).
Consequently
\[
 UE\ge\sum_i L_i,\quad
 L=\frac{(z+X)^2}{22}-20W-2Y^2+
 2\big((16r-4M-80)Y+(M-40)X+128uR\big).
\]
For \(M=81\), off-diagonal column inner products are odd, so \(E\ge462\).
Outside complementary pairs,
\(z+16r=-250+16(3b+g(g-2)-t)\le86\).
Complements have opposite \(r\) and \(z=-498\) at both ends.
Thus \(E\le6966\) by (2).

For multipliers \(A,H_0,Q\) let
\(c=\min(L-Az-H_0r+Qr^2)\) over the row list. Loop over all
\(g=0,4,5,6\) and nonnegative \(a,b,t\) with
\(a+b+t+[g>0]\le M-1\), imposing just the bounds on \(a,b\) above.
Use \(2r=10+M-2(t+2a+3b+g)\) and
\(z=480-18M+16(2a+6b+g(g-1))\).
An integer energy is impossible if
\[
 Q\ge0,\qquad H_0\ge QU/4,\qquad
 Mc+(A-U)E+\tfrac{22}{4}(H_0-QU/4)>0 .                          \tag{4}
\]
This follows by summing the minorant and applying (2).
The [exact replay](replay/binary_moments.py) stores six tuples
\((u,y,A,H_0,Q)\) with denominator 100000. It computes the minimum
over 41,006 profiles after scaling by \(88\cdot100000^2\). It compares
the two sides of each radical inequality by squaring after checking
signs. In order, the tuples cover all remaining integers in the intervals
462–1149, 1150–1428, 1429–2257, 2258–3976, 3977–5582 and 5583–6966.
This proves the upper bound.

The [generator](replay/generate_binary_moments.py) searches at specified
energies. It uses affine tangents to the row expressions in the two
weights, then rounds and checks the actual minimum. No global
optimality or convergence assumption is needed. The bound at size
divisible by four uses zero in place of both odd floors, and at size
two modulo four the pair floor is 880 by balancing the two column
parities. The same six probes at size 80 leave 6,847 energies
uncovered, including zero.

## The character test at odd sizes

For general even \(d\), take a monic cubic \(P\) in \(X\) with
roots at distances \(d,k,k+2\), for even \(d<k\le n-2\). It is
nonpositive at every allowed off-diagonal distance. Write
\(P=\sum_{j=0}^3 c_jK_j\), retaining \(c_0>0,\ c_j\ge0\).
Here \(K_j\) is the coefficient of \(z^j\) in
\((1-z)^t(1+z)^{n-t}\) at distance \(t\). Summing (1) gives
\[
  \sum_{j=1}^3 c_j\sum_{|I|=j} S_I^2
  +\sum_{x\ne y}-P(x\cdot y)=M(P(n)-Mc_0).                     \tag{5}
\]
For even size the screen minimizes the forced squares over every
even number of odd columns. Indeed \(S_I\equiv M-2o_I\bmod4\)
where \(o_I\) counts odd columns in \(I\). At odd size subtract
one for every square and call the remaining budget the slack.

Suppose now that \(n,M\) are odd. After normalization
\(S_I\equiv\sigma\bmod4\) where \(\sigma=\pm1\) represents \(M\).
Write \(\gamma=(M-\sigma)/4\bmod2\). Mark a nonempty index set
if \(S_I\equiv\sigma+4\bmod8\). The representative of least
magnitude is then \(-3\sigma\), costing eight extra square units.
Let \(p_i\) indicate a marked singleton, and \(q_{ij}\) a marked
pair, viewed as an edge. Partition the positions into \(A\), where
\(p_i\ne\gamma\), and \(W\), where \(p_i=\gamma\), of sizes \(m,w\).
Write \(a,b,c\) for the edge counts inside \(A\), inside \(W\)
and across. These letters are local to the character test.

The all-plus three-cell formula forces the mark on \(i,j,k\) to be
\[
  |A\cap\{i,j,k\}|+q_{ij}+q_{ik}+q_{jk}\pmod2.                 \tag{6}
\]
The two-minus cell \((M-S_i-S_j+S_{ij})/4\), summed over \(j\ne i\),
has even total since rows are even and column \(i\) is even.
Thus \(\deg(i)\equiv\sum p_j+p_i\), equal to \(w\) on \(A\)
and \(w+1\) on \(W\) modulo two. Hence \(c\) is even. Also
\[
 a+b\equiv \sum p_i+\gamma\binom{n+1}{2}\pmod2 .
\]
Indeed a row with sign sum \(t\equiv n\bmod4\) contributes
\(t+(t^2-n)/2\equiv\binom{n+1}2\bmod8\) to the sum of singleton
and pair characters. Compare the total with their residues.

### Signed cost beyond the least representatives

For \((n,d,M)=(23,10,149),(27,12,169)\) the roots in use are
\(3,-5,-9\), and \(\sigma=1\). Put \(r=(n-15)/2\). The polynomial
\((X-3)(X+5)/2=r+K_1+K_2\) is divisible by eight at all even
distances. At the all-plus center subtract its unsigned sum from
the sum signed by column \(i\). By (1),
\[
 (r-1)(S_i-M)+\sum_{j\ne i}S_{ij}
   +\sum_{j<k,\ j,k\ne i}S_{ijk}-\sum_{j<k}S_{jk}
       \equiv0\pmod{16}.                                      \tag{7}
\]
Indeed every term in the difference is zero or minus twice a
multiple of eight.

At the least representatives this expression is **8 modulo 16**
at every vertex. To check this, put \(B=a+b+c\), \(d_i=\deg(i)\),
and on the other vertices set \(D_j={\bf1}_{j\in A}+q_{ij}\bmod2\).
Their sum \(s\) is even by the degree rule. For \(j\in D\) we have
\(q_{ij}={\bf1}_{j\in W}\), so after deleting \(i\) each such vertex
has degree \(d_j-q_{ij}\equiv w\bmod2\). Thus the cut of \(D\) has
even size. Also \(4\mid s(n-1-s)\).
By (6) the number \(h_i\) of marked triples through \(i\) is
\(B-d_i\bmod4\) on \(W\), and \(\binom{n-1}{2}-(B-d_i)\bmod4\)
on \(A\). Substitute into
\((r-1)(1-4p_i-M)+4(B-d_i-h_i)\), using the parity of \(B\)
above, to obtain 8.

A change by an odd multiple of eight flips (7) at the singleton
itself, at every vertex outside a changed pair, or on all three
vertices of a changed triple. The least costs are \(16c_j\) since
the initial magnitude is one or three. A singleton costs more than
544. Two pairs cost at least 704. With no pairs at least eight
triples are needed. With just one pair the remaining two vertices
cannot be flipped by a single triple, so the cost is at least
\(352+2\cdot96=544\). This expense is additional to the mark costs.

### Bounding the number of marks

Here are the complete lower bounds used by the integer loop. Let
\(K,G,F,I\) count marked triples of types \(AAA,WWW,AWW,WAA\).
Thus \(K,G\) count triples having odd edge count in the complement
on \(A\) and the graph on \(W\), respectively.

* In a graph of order \(x\) and size \(e\), switching across the
  neighborhood of a vertex of degree \(d\) isolates it without
  changing any triangle parity. The remaining edges count the odd
  triples there, at least \(|e-d(x-d)|\). Sum over the vertices
  with degree sum \(2e\) and divide by three. The total is
  \(e(x-2)\bmod2\).
* Isolate a vertex on the fewest odd triples, leaving \(i\) edges.
  The total is at least \(xi/3\), and at least
  \(i(x-2)-2\sum_v\binom{d'_v}2\) by counting edges in triples and
  subtracting twice the adjacent edge pairs. Here \(d'_v\) are the
  switched degrees. Bound the pair sum by \(\binom i2\). For a cut
  with smaller side \(j\), \(i\ge|e-j(x-j)|\) and
  \(i\equiv e-j(x-j)\bmod2\). Minimize over the possible \(i,j\),
  with \(i\le\binom{x-1}2\). The coarser test drops the parity
  constraint and uses the smallest absolute difference over \(j\).
* At even \(x\) the switch toggles all degree parities when \(j\)
  is odd. On the complement of \(A\), odd degrees before switching
  correspond to odd cross degrees, hence number at most \(c\).
  On \(W\) when \(m=1\), exactly \(c\) degrees are even. Use these
  facts when \(c<x\). With at least \(o\) odd degrees afterwards,
  \(2i\ge o\), and the pair sum is at most \(\binom{2i-o+1}2\)
  by concentrating all degrees beyond the first on one vertex.
* At an anchor in \(A\) having \(d\) neighbors in \(W\), (6)
  forces at least \(|\binom w2-b-d(w-d)|\) marks of type \(AWW\).
  Reverse roles for \(WAA\), using \(|a-d(m-d)|\).
  Both cross-degree sums are \(c\). Each minimization of
  \(\sum |T-d(x-d)|\) above uses the lower convex hull on the
  allowed integer degrees. With fixed mean, two degrees bracketing
  it suffice for the relaxed minimum, by linearity in the
  multiplicities with two equalities. Round up. When \(T=0\),
  concavity also gives \(v(x-v)\), with
  \(v=c\bmod x\), by filling
  degrees to \(x\). The parities of \(F,I\) are
  \(m(\binom w2-b),wa\) since \(c\) is even.
* Starting from all \(AWW\) triples, an edge inside \(W\) spoils
  at most \(m\), a cross edge at most \(w-1\). Thus
  \(F\ge m(\binom w2-b)-(w-1)c\).
  A four-set with three positions from one class and one from the
  other has an odd number of marked triples. Consequently
  \(wK+(m-2)I\ge w\binom m3\), and likewise for \(G,F\)
  interchanging \(m,w\). If the current lower bounds fall short,
  divide the deficit by the larger coefficient and round up to
  improve the sum. This is the function `together`.
* At most \(s=\min(c,c/2+\binom w2-b)\) vertices of \(W\)
  have positive cross degree. Indeed at most twice the number of
  missing internal edges can have odd cross degree, by the degree
  rule. For \(s<w,\ s\le m-2,\ m>2\), reserve \(w-s\)
  zero-cross-degree vertices, each contributing \(a\) to \(I\).
  Each remaining vertex contributes at least
  \((\binom m3-K)/(m-2)\) by the same four-set count. In the
  resulting bound on \(I+K\) the coefficient of \(K\) is nonnegative.
* Finally, suppose \(m\) is even and at least four, \(W\) is
  complete, and every cut of size \(\binom m2-a\) in the complete
  graph on \(A\) has even sides. If \(K=0\) the complement on
  \(A\) is a cut by the isolation argument. Thus every cross
  degree on \(A\) is even and \(F=\sum d(w-d)\ge c\) as \(w\)
  is odd. If \(K>0\), each fourth vertex extends an odd triangle
  to a four-set with another odd triangle, giving \(K\ge m-2\).
  Use the smaller of the two resulting lower bounds.

With \(p=\sum p_i\) and \(h=K+G+F+I\), subtract
\(8(c_1p+c_2(a+b+c)+c_3h)\) and the signed cost from the slack.
The checker loops over \(0\le m\le n\), the three edge totals from
zero to their complete sizes and the stated parity and degree
restrictions. It skips costs already at the current minimum for
that class. The least lower bound across excluded classes is
32,864 at \(m=18\) for length 23 and 18,336 at \(m=1\) for length
27. These exceed the respective slacks 32,560 and 18,144. Here
\(\gamma=1,0\), respectively, so \(m\) counts sums congruent to
one at length 23 and to five at length 27. This proves the
odd-size statement. The remaining classes still need the same
character arrays to satisfy (1) at all code rows. A lower bound
within budget supplies no such arrays or code.

## Table tests and replay

Inputs were chosen from [Brouwer's general table](https://aeb.win.tue.nl/codes/binary-1.html)
and the [Leaps in Bounds updates](https://leapsinbounds.org/families/binary-code/)
at lengths 21, 25 and 28. The cubic column is slack before graph
refinement. Zero is inconclusive.

| Length | Distance | Size | Cubic slack | Outcome here |
|---:|---:|---:|---:|---|
| 21 | 10 | 45 | 221760 | Inconclusive |
| 22 | 10 | 81 | 200320 | Excluded by (4) |
| 23 | 10 | 149 | 32560 | Nine classes remain |
| 24 | 10 | 268 | 205824 | Inconclusive |
| 25 | 12 | 53 | 460512 | Inconclusive |
| 26 | 12 | 96 | 405504 | Inconclusive |
| 27 | 12 | 170 | −18368 | Recovers the table upper bound of 169 |
| 27 | 12 | 169 | 18144 | One class remains |
| 28 | 12 | 288, 287, 286 | 0, 0, 30720 | Inconclusive |

Run from the repository root with assertions enabled.

~~~sh
mkdir -p .scratch/binary-bounds
g++ -std=c++17 -O3 -march=native -Wall -Wextra research/combinatorics/replay/check_binary_triangles.cpp -o .scratch/binary-bounds/check
.scratch/binary-bounds/check
python3 research/combinatorics/replay/binary_moments.py
python3 research/combinatorics/replay/binary_moments.py 23 10 149 --graph
OPENBLAS_NUM_THREADS=1 .venv/bin/python research/combinatorics/replay/generate_binary_moments.py
~~~

Internal replay used GCC 13.3.0 and Python 3.12.3. All 15 local types
passed, followed by (4) and the table tests. Controls compare whole
triangle charges, all eligible graphs on five vertices and a padded
simplex example, and reject invalid or vacuous multipliers. Raising the
seven-block requirement at size eight from two marks to three in a
disposable copy triggered the expected assertion in the triple-point case.
Only
discovery uses NumPy 1.26.4 and SciPy 1.14.1. The cubic screen takes
arbitrary length, even distance and fixed size, with optional graph
refinement at odd length and size. The weighted search takes a size
and optional energy probes at length 22 and distance ten. Transferring
its local credits to a new geometry requires new incidence bounds.
This is internal evidence, without independent replay, formal
verification, external review or a claim of priority.
