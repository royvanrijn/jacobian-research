# How many additional cycles do ten splits need?

The same snark can require any number from three to ten, depending on
the six perfect matchings. All ten splits still work. Even the list
of neighbourhoods at **every named vertex**, with the six matchings
visible but named separately in each neighbourhood, cannot determine
any nonconstant function of this number. The radius can be linear in
the order of the graph.

## The invariant

A Berge–Fulkerson cover labels each edge by the two perfect matchings
containing it. At each cubic vertex the three labels partition the six
slots. Write \(Z\) for the binary cycle space and \(L\) for the span of
the six matching complements \(m_i\). For each triple \(I\) avoiding
slot 6 choose an even subgraph \(z_I\) with value zero on labels
contained in \(I\) and one on labels disjoint from \(I\). Its other
bits are free subject to even degree. Then
\[
  (m_i+z_I)_{i\in I},\qquad \sum_{i\in I}m_i,\qquad z_I
\]
form a [five-cycle double cover](HECKE_BERGE_FULKERSON.md#one-additional-class).
When all ten choices exist put
\[
  d=\min_{(z_I)}\dim_{\mathbf F_2}\langle z_I+L:I\rangle
  \quad\text{in } Z/L.
\]
Changing shores adds the middle cycle to the witness. Thus a single
global permutation of the slots preserves \(d\). In contrast, the
alignment of the slots between distant parts of the graph matters.

[Hušek and Šámal, Theorem 3.16](https://arxiv.org/pdf/2607.24724#page=12)
give a feasibility test and count for extensions of one fixed flow.
Here the question concerns simultaneous linear relations between ten
choices. [The sharp lower bound](HECKE_SPLIT_RANK.md#why-three-is-the-sharp-lower-bound)
is three on graphs without a Petersen colouring. The upper bound ten
is immediate. Neither bound obstructs existence of a five-cycle cover.

## Gluing the pieces

Use the [110-vertex period](HECKE_SPLIT_RANK.md#why-three-is-the-sharp-lower-bound)
\(R',X,S'\) in the edge order of
[ring()](hecke-slice-profiles/replay/check_split_three.py). Open the
two edges \((110,2),(93,34)\) at zero-based positions 159 and 160.
Join the two outgoing ends to the corresponding incoming ends of the
next period around a ring. In any gap one may insert any number of
extra copies of the eight-vertex piece \(X\), with incoming vertices
\((2,3)\) and outgoing vertices \((0,4)\) in its own numbering.
Call these extra copies spacers. All joins between periods and spacers
carry the label \(\{1,3\}\). The internal labels of a spacer are those
of \(X\) at positions 76 through 85 in the original period.

**Lemma (Two bounds from one copy of each labelling).**
For pieces with common ordered join labels, the following calculations
bound \(d\) independently of the order and positive repetition counts
of the pieces.

* For a lower bound take one open copy of each chosen kind of piece,
  optionally omitting kinds. Treat the four dangling bits on each
  copy independently and impose even degree at every internal vertex.
  Minimise the dimension in the concatenated coordinates.
* For an upper bound take one copy of each kind used, optionally adding
  extra kinds. Close each by joining outgoing end \(i\) to incoming end
  \(i\) for \(i=1,2\). For each split require the bit on closing edge
  \(i\) to agree across the copies, separately for \(i=1,2\). Minimise
  with these extra equations. Feasibility alone gives all ten witnesses
  for the ring.

In **both** calculations quotient by the six concatenated complement
rows. One relation has a single vector of six coefficients shared by
all the pieces.

**Proof.**
Restriction to the selected pieces records each join bit at every
selected incident end. It sends each global row to the corresponding
concatenated row. Thus rank cannot increase. In the other direction
copy the solutions on the closed pieces to all occurrences, using the
common closing bits on joins. Every relation, including its six row
coefficients, is preserved on every edge. Separate row coefficients
on each copy would invalidate the upper bound.

## The full interval on one graph

**Theorem (Exact spectrum and dependence on the letters present).**
On the ring with \(r\ge2\) periods and no spacers the attainable
values of \(d\) are exactly \(3,4,\ldots,10\). For \(r\ge3\) the
same holds with any numbers of spacers. With \(t\) spacers in total
the graph has \(110r+8t\) vertices, girth five, cyclic edge connectivity
four and Petersen defect at least \(r\).

More precisely, take any nonempty cyclic word in the following five
labellings, one per period. The [checker](hecke-slice-profiles/replay/check_split_spectrum.py)
specifies the edge data. Letters refer to matching labels, never to
a change of the underlying graph.

* O is the original period. A applies \(\tau=(1\,3)(2\,6)(4\,5)\)
  to all its slots.
* B exchanges slots 1 and 3 along just the alternating eight-cycle
  \(77,78,79,84,81,83,80,82,77\) in O.
* C and D are the two explicit 165-digit words in the checker. A
  digit indexes the increasing list of two-bit masks on six slots,
  starting at zero. Slot \(i\) has bit \(2^{i-1}\).

All ten splits work. The exact dimension depends only on the set
of letters present. Write \([A]\) for the indicator of the presence
of A, and similarly for the other letters. Evaluate the rows in order.

| First applicable condition | \(d\) |
|---|---|
| A alone | 3 |
| D alone | 8 |
| D present | \(9+[A][C]\) |
| C present | \(7+[A]\) |
| Otherwise | \(3+[A]+2[B]\) |

In particular, A, C and D together force independence for **every**
choice of the ten witnesses. Each of the three pairs admits a relation.
A single alternating eight-cycle exchange in a ring of at least two
O's changes three to five.

**Proof.**
For the geometry, the [cut and restoration arguments](HECKE_SPLIT_RANK.md#connectivity-defect-and-oddness)
still apply. Each spacer passes the same four-port test as the
original \(X\), and the \(r\) disjoint stretches \(R',X,S'\) are
unchanged. Thus every cut of size at most three isolates a vertex,
a whole \(X\) gives a cyclic four-cut, and every stretch costs at
least one incorrect Petersen star. Internal girth is at least five,
with a pentagon in \(X\). A cycle returning across a join uses two
nonadjacent ports on each side, and a cycle going around the ring
must traverse at least three pieces with distinct incoming and
outgoing ports.

Here are the finite steps in the proof. For each of the 31 nonempty
sets the open lower test omits the spacers. The closed upper test
includes a spacer even if none will be used. The checker verifies
every star, solves the ten affine systems \(z_i=x_i+D_i\) by binary
elimination and obtains equal bounds. To explain the rank test, let
\(k\) be the proposed upper bound for a system.

1. Enumerate the sets of \(k\) pivot positions among the ten splits,
   in increasing shore-mask order. At every other position seek a
   relation expressing that column modulo the rows in terms of earlier
   pivots. A greedy basis padded to \(k\) positions proves completeness.
2. On each individual open piece retain all masks \(u\) of relations
   feasible there. One may first discard any with
   \(\sum u_i x_i\notin L+\sum_i D_i\). Intersect the lists across
   pieces. Every linear combination of the relations sought must
   belong to the intersection.
3. For each partial basis of relations solve simultaneously
   \[
     \sum_i u_i d_i=\sum_i u_i x_i\bmod L,\qquad d_i\in D_i
   \]
   for all its masks \(u\), using the *same* \(d_i\) in every equation.
   This is the [joint lift test](HECKE_SPLIT_RANK.md#the-space-of-choices).
   The list in step 2 alone would lose this condition.

At the displayed value \(d\) the open test fails for \(k=d-1\)
and the closed test succeeds for \(k=d\). The gluing lemma now
proves the formula for arbitrary ring lengths. For \(r\ge3\) take
the words O, OA, B, AB, C, AC, OD, ACD respectively, repeating a
letter already present to fill the ring. At \(r=2\) only ten needs
a different construction. Use the second and fifth alternative words
in the [earlier checker](hecke-slice-profiles/replay/check_split_three.py)
with common join label \(\{1,2\}\) and no spacers. Their open feasible
relation lists intersect in zero and the closed equations are
compatible. This proves the last assertion on attainable values.

For \(r\ge4\), begin with all O and change at most three preassigned
periods. The sets O, OA, OB, OAB, OC, OAC, OD, OACD attain the
successive values. Even with **globally named** slots, sampling
\(s\) uniform roots and reading radius \(h\) around each can miss
the entire difference. Coupling by the same roots bounds total
variation between any two of these experiments by
\(3s(2h+1)/r\), since a ball meets only periods within \(h\) steps
around the ring. This sampling statement uses no spacers.

## What every neighbourhood can miss

A local observation gives the induced ball of radius \(h\) at each
named vertex, together with the restrictions of the six matchings.
One may permute the six slots in each ball. The permutations in
different balls need not agree. With a single shared naming, all
labelled edges would already be available at radius one.

**Theorem (Exact counts for one list of local observations).**
Take \(r\ge1\) copies of O with \(s\ge\lceil 2h/3\rceil\) spacers per gap, \(h\ge1\).
Independently apply any combination of the following three slot flips
inside each period, keeping every spacer unchanged.
\[
    a=(1\,3),\quad b=(4\,5),\quad c=(2\,6),\qquad \tau=abc .
\]
All \(8^{r-1}\) resulting covers up to global slot permutation on
the named graph have the same local observations. For \(h\ge11\)
these exhaust **all** covers with those observations. All ten splits
work throughout.

Write \(H\) for the subspace generated in the binary three-space of
flips by the differences from the first period. The exact dimension
depends only on \(H\).

| \(H\) | \(d\) |
|---|---|
| Zero | 3 |
| Line generated by \(\tau\) | 4 |
| Line generated by \(b\) | 5 |
| Any other line | 6 |
| Plane | \(8-[\tau\in H]-[b\in H]\) |
| Whole space | 8 |

Put \(R_j=\prod_{i=0}^{j-1}(2^{r-1}-2^i)\). The counts for
\(d=3,4,5,6,7,8\), in order, are
\[
  1,\quad R_1,\quad R_1,\quad 5R_1+R_2,\quad 4R_2,\quad 2R_2+R_3.
\]
For three periods this gives \(1,3,3,21,24,12\). For example, at radius 11 on the 522-vertex graph
with eight spacers per gap, this is the complete list. A single set
of observations allows six different answers.

### Proof of the counts

The incoming ports in \(X\) have no neighbours among the outgoing
ports. Crossing \(s\) spacers therefore requires at least \(3s+1>2h\)
edges, including the joins. No ball meets two different periods.
The three spacer labels are exactly the pairs exchanged internally by \(a,b,c\).
They and the joins are fixed by every flip. If a period is visible,
its permutation works throughout the ball. All fifteen
pairs occur in O, so a permutation fixing O on its named edges
is the identity. Normalising the first period to O leaves exactly
\(8^{r-1}\) words.

Conversely, for \(h\ge11\), a period and its two neighbouring spacers
fit in the ball about vertex 52 of the period. Two consecutive
spacers fit in the ball about vertex 0 of the first spacer. The
checker verifies these distances inside the indicated pieces. In any
cover with the same observations, the images of the three named spacer pairs agree along
the entire ring. Indeed each spacer displays all three pairs, so
permutations supplied by overlapping balls must agree on those pairs.
Normalising the first period consequently fixes the three pairs
individually everywhere. Their stabiliser consists precisely of the
eight flips. This proves exhaustiveness, including the labels of the
joins.

### How to pass through a spacer

Record the ten witness bits on an edge as a vector. At each join the
sum of the two vectors is the same around the ring, by adding the
vertex equations on each piece. Unlike the closed test above we now
allow the two vectors themselves to change.

For a lower bound take one open period of each kind used and impose
only this common sum in addition to the open equations. For an upper
bound use the same test and one reference copy of \(X\) closed by
\((0,2),(4,3)\), both labelled \(\{1,3\}\). Set its two closing
vectors \(u,v\) equal to the first period's outgoing vectors. Use
the same six row coefficients for each relation throughout.

To prove sufficiency, call a split transverse if it separates the
two slots of each of the three spacer pairs. For every other split
the four terminal bits of an open period are forced to be equal
for all eight flips. They are zero if \(I\) contains \(\{1,3\}\)
and one otherwise. The checker verifies this on a particular
solution and every homogeneous direction. The same values thus
hold on the reference copy's closing edges.

Insert copies of the reference spacer. If a desired pair of vectors
at one end is \(u',v'\), the correction
\[
                 w=u'+u=v'+v
\]
is supported on transverse splits. Moreover every prescribed linear
relation kills \(w\), since the two edges compared carry the same
label and hence the same six complement bits. Add \(w\) along an
internal path between the two ports at that end, as well as to the
two terminal bits. The vertex equations still hold, the changed
splits are free on every spacer edge, and every relation survives.
Do this independently at both ends, even in a single spacer. For
longer gaps use \(u,v\) on the internal joins. This proves the
upper bound without a bound on the gap length.

### Finite verification and enumeration

For each affine basis of flips check the lower bound on its open
copies. For each affine span check the upper bound using every
member and the reference spacer. Every support lies between a basis
it contains and its affine span. Translation is a global permutation,
so there are just 22 lower tests and 16 upper tests. For example
the four-point affine bases give seven translation classes, since
of the 70 four-subsets, 14 are planes and all other translation
orbits have size eight. The checker uses the simultaneous rank
test from the spectrum proof. Both bounds give the table.

After normalisation, specifying a word generating a fixed \(j\)-space
amounts to specifying a surjection from \(\mathbf F_2^{r-1}\) to it.
Choosing the independent rows gives \(R_j\). Among the seven planes,
one contains both distinguished vectors, four contain exactly one,
and two contain neither. This proves the counts.

**Corollary (Linear radius with locally named matchings).**
For every integer \(h\ge0\) there is one snark on \(330+24\lceil 2h/3\rceil\)
vertices on which no nonconstant function of \(d\) can be recovered
for all successful covers from the full list of radius-\(h\) observations.

**Proof.**
Use three periods and \(\lceil 2h/3\rceil\) spacers per gap. For \(h\ge1\) the
previous theorem connects dimensions three through eight. Let G
be \(\tau\) applied to D. The open and closed tests give nine
for DGD, whereas DDD gives eight. The words OCD and ACD give
nine and ten. In each pair the change is invisible, since it is
\(\tau\) on just one period. Thus any recoverable function must
be constant on the entire interval. At radius zero even the edges
are invisible and the full interval is already attained. This
argument uses several lists with overlapping sets of answers.

## The same marked primes

**Corollary (Full spectrum on a single marked Selmer space).**
For each graph in the spectrum theorem there are infinitely many
rank-zero twists of the curve \([1,-1,1,-9,-8]\) at conductor 431
on which the same designated edge primes support all eight dimensions.
Use the full two-Selmer space for odd \(r\) and a specified hyperplane
for even \(r\). The two-primary Tate–Shafarevich group is elementary.

**Proof.**
The cycle dimension is \(55r+4t+1\), and its codimension in edge
coordinates is \(110r+8t-1\). As in the
[marked realisation](HECKE_SPLIT_RANK.md#marked-selmer-spaces-and-scope),
use the [binary code construction](HECKE_SELMER_CUTS.md#realising-the-required-support-spaces)
with an extra zero coordinate for odd codimension. If the dimension
is odd add a free coordinate and take its zero hyperplane. Prescribe
a [nonsingular first pairing](HECKE_PRIME_DEPTH.md#graph-kernels-at-rank-zero)
on the even-dimensional ambient space. The marked cycle space is
fixed before any matchings are chosen. Use the corresponding \(L\)
for each cover. The eight values measure the extra classes needed
for these constructions, not eight different Selmer ranks.

## Replay

Run from the repository root with Python 3.10 or later and assertions enabled.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_split_spectrum.py
~~~

The calculation proves the finite bounds on labelled pieces. Repetition,
local indistinguishability and arithmetic realisation use the arguments
above. There is no new arithmetic descent calculation in this test.
