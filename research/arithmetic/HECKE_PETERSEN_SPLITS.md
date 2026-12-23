# A four-split criterion for Petersen colouring

A Berge–Fulkerson cover has ten splits into triples. Each gives a
way to try to build a five-cycle double cover by adding one binary
cycle. How often can one reuse **the same extra cycle**, allowing
changes by the original rows?

Four prescribed splits suffice. Any seven suffice. Both numbers are
sharp, with witnesses on the two Petersen counterexamples of order
52. On those same graphs one can pass **all ten** tests separately
with a different cover, yet no two tests can use the same coset.

## The common cycle

Let \(G\) be a connected loopless cubic graph. Label each edge by the
pair of indices of the two perfect matchings using it in an ordered
Berge–Fulkerson cover \(B\). At each vertex these three pairs partition
the slots \(1,\ldots,6\). Denote the six matching complements by
\(m_i\), and their binary span by \(L_B\) inside the cycle space \(C\).
A cycle is an even subgraph.

For a split \(I\mid I^c\) into triples and a coset \(x+L_B\) in \(C\),
say the coset **works** if it contains a cycle \(z\) taking value
zero on pairs inside \(I\) and one on pairs inside \(I^c\). Crossing
pairs are free. Reversing the shores adds \(D=\sum_{i\in I}m_i\).
As in the [one-cycle test](HECKE_BERGE_FULKERSON.md#one-additional-class),
the five cycles
\[
             (m_i+z)_{i\in I},\quad D,\quad z
\]
then double-cover the edges. This follows at once by checking the
three types of pairs. Their span contains all three \(m_i\) for \(i\in I\).

**Theorem (A common cycle detects Petersen colourability).**
The following are equivalent.

1. \(G\) has a Petersen colouring.
2. There are \(B\) and one coset working for all ten splits.
3. There are \(B\) and one coset working for at least seven splits.
4. There are \(B\) and one coset working for the four splits keeping
   slots 5 and 6 together, with shores \(156,256,356,456\).
5. There are \(B\) and at most two cosets between them working for
   all ten splits.

More generally, a prescribed list of splits is sufficient on every
graph exactly when **each of the fifteen pairs is together in at least
one split** on the list. Necessity follows from the sharpness examples
below. In a graph without a Petersen colouring the successes of **each**
coset must all separate some fixed pair of slots. Five successes
already give exactly six, the six splits separating that pair.
These statements concern one cover throughout.

### A binary test on fifteen pairs

First suppose \(G\) is not 3-edge-colourable. Every pair occurs, since
two disjoint perfect matchings would leave a third. Regard the pairs
as edges of \(K_6\), and let \(L\) on this palette consist of the functions
\[
             p\longmapsto\sum_{i\notin p} a_i .
\]
This is the space inducing \(L_B\). For each split let \(h_I\) indicate
the six edges of the two triangles within the shores. Restricting \(L\)
to those six positions gives exactly the even-weight subspace. Indeed
each generator has weight four there. A vector \(a\) restricting to
zero has to be constant on each triple by subtraction, and the two
constants must agree. Thus both \(L\) and the restriction have dimension
five.

Mark a pair if \(x\) varies on its occurrences. Choose one value
\(\chi(p)\) from each pair. The exact test is
\[
 x+L_B\text{ works for }I
 \iff \operatorname{supp} h_I\text{ contains no marked pair and }
             h_I\cdot\chi=1.
\]
Indeed the prescribed word has odd weight three. For every choice of
\(\chi\) we have
\[
 h_I\cdot\chi = |E(\chi)|+\sum_{i\in I}\deg_\chi(i)\pmod2.
\]
The number of odd vertices is even. For zero or six odd vertices this
bit is constant. For two or four it depends only on whether a single
specified pair is separated. A pair is separated six times and kept
together four times.

If every pair is kept together by some successful split, there are
no marked pairs. The bit must be one on all ten splits or on just the
four keeping some pair together. The possibility of precisely six
ones is excluded because these six splits miss a pair. We will show
that the ten case gives Petersen and the four case gives a proper
3-edge-colouring.

### When all ten bits are one

We classify the functions \(\chi\) satisfying all ten equations,
modulo \(L\). The parities of the six degrees must be equal, by exchanging
one slot of a triple. This imposes four independent equations because
the possible degree parities form the full even subspace. The total
edge parity gives one more equation, independent by adding a triangle.
There are therefore \(2^{15-5-5}=32\) cosets.

Call a perfect matching of the six slots a star type. A type is allowed
if the sum of \(\chi\) on its three pairs is zero. This condition is
unchanged by adding \(L\), and the cycle condition on \(x\) requires
every vertex to have an allowed type when \(x\) depends only on the pair.

| Representative | Cosets | Allowed types |
|---|---:|---:|
| Triangle on one shore | 10 | 6 |
| Complement of a triangle | 10 | 9 |
| Pentagon on slots 1 through 5 | 6 | 10 |
| Complement of a pentagon | 6 | 5 |

All representatives satisfy the equations by degree and edge parity.
For a triangle the six allowed types use only crossing pairs. Their
union recovers the split. The two choices of triangle for that split
differ by the sum of the three complement rows on a shore. For a
pentagon there are twelve cycles on the specified five slots. Two
can agree modulo \(L\) only if equal or complementary within those
five slots, since a function of \(L\) zero on the star of slot six
is constant on the other ten pairs. Both constants occur.

To count the pentagon types, write the slots as
\(\{\infty\}\cup\mathbb Z/5\), with the pentagon of step one.
For each pair \(\infty i\), the two allowed types have remaining pairs
\[
 \begin{array}{ll}
 U_i:&(i+1,i+2),\ (i-1,i-2),\\
 V_i:&(i+1,i-2),\ (i-1,i+2).
 \end{array}
\]
The third possibility uses one pentagon edge. Complementing the
representative interchanges allowed and forbidden types, since a type
has three pairs. This proves all four counts, separates the rows
and exhausts the 32 cosets.

The triangle misses six labels. Its complement forces a proper
3-edge-colouring by the kinds of pairs (inside either shore or crossing).
For the complement of the pentagon each pair belongs to just one
allowed type, so connectedness forces only one vertex type. These
three possibilities are excluded in the non-3-edge-colourable case.

For the pentagon each pair occurs in **two** allowed types. Join
these two by an edge labelled with the pair. The graph has spokes
\(U_iV_i\), edges \(U_iU_{i+2}\) and edges \(V_iV_{i+1}\). This is
Petersen. Sending each edge of \(G\) to its label in this graph gives
the required colouring. A slot of the palette selects a perfect
matching of Petersen, so the original cover is a pullback.

### Why four prescribed splits suffice

Relabel so that the bit is one precisely when 5 and 6 stay together. This time
call a star type bad if the sum of \(\chi\) on it is odd. Every label
lies in at least one good type, since every label occurs. Put
\(m=|E(\chi)|\), let \(d_i=\deg_\chi(i)\), and let \(o\) be the number
of odd degrees. The parities on slots 1 through 4 are equal, opposite
to those on 5 and 6. Evaluating a shore \(i56\) gives
\(d_i\equiv1-m\pmod2\) for \(i=1,\ldots,4\).

We count the bad types in two ways. Of the three types containing a
label \(ij\), the number of bad ones has parity \(m+d_i+d_j\). Indeed
\(ij\) occurs three times and every disjoint pair once. An odd count
therefore means exactly one. Also the total number \(b\) of bad types
satisfies
\[
 b\equiv 3m-2\left(\binom m2-\sum_i\binom{d_i}2\right)
 \equiv 6m-m^2-o\pmod4.
\]
For a type containing \(t\) edges of \(\chi\), its parity as an integer
is \(t-2\binom t2\) modulo four. Each disjoint pair of edges determines
one type, and \(2\binom d2\equiv d-\mathbf1_{d\text{ odd}}\pmod4\).

If \(m\) is odd, \(o=2\). The label \(56\) and each of the six labels
internal to \(1,\ldots,4\) occur once among the bad types. One bad type
contains \(56\) and uses two internal labels. Each remaining bad type
uses one internal label, so \(b=5\), contradicting \(b\equiv3\pmod4\).

If \(m\) is even, \(o=4\). Each of the eight labels joining the first
four slots to the last two occurs once among the bad types. Hence
four bad types omit \(56\). There are zero or two more through \(56\).
Since \(b\equiv0\pmod4\), there are none. Each internal label occurs
zero or twice. The two occurring twice must be disjoint, since each
of their two completions without \(56\) is bad and the eight joining
labels occur just once. Relabel these internal pairs \(12,34\).

Consequently at every vertex of \(G\) either both \(12,34\) occur
or neither does. In the latter case colour the pair meeting 1 red,
the pair meeting 2 blue and the third green. In the former case use
red for \(12\), blue for \(34\) and green for \(56\). This is consistent
on labels and proper, the required contradiction.

### Closing the equivalences

The four splits keeping 5 and 6 together cover every pair by their
internal labels. Seven arbitrary splits also cover every pair. In
a graph without a Petersen colouring, some pair \(p\) must therefore
be separated by all successes. If there are five, no second pair is
missed. Two distinct pairs are separated together at most four times,
by counting choices of the third slot. The degree parity formula
forces the bit to be one on the sixth split separating \(p\) as well.
There is no possible marked pair except \(p\), so this split works.
If two cosets cover all ten, one works at least five times. The other
would then work on the four keeping \(p\) together, which is impossible.

Conversely, from any Petersen colouring pull back the six matchings
and the pentagon representative. The latter is a cycle because the
allowed types have even sum. The shifts in \(L\) fitting the ten
restrictions pull back as well. This works even if some pairs are
absent. A 3-edge-colourable graph always has a Petersen colouring
by mapping the three colours to one star, so that case is included.
This proves the equivalences.

The last palette construction is the familiar projection avoiding a
pentad, as in [Davis, Pentad defects](https://itsdavis.com/solved-conjectures/results/berge-fulkerson/pentad-defects/).
Here the split equations force the missing pentad when there is no
proper 3-edge-colouring. The [single split](HECKE_BERGE_FULKERSON.md#one-additional-class)
uses a separate cycle for each test, related to
[Hušek and Šámal, Theorem 3.16](https://arxiv.org/pdf/2607.24724#page=12).
The threshold is for one coset throughout.

## Sharpness

**Proposition (Six compatible splits and ten incompatible splits).**
On both [graphs of order 52](HECKE_PETERSEN_52.md), the maximum number
of splits working for a common coset, over all covers and cosets, is six.
Each graph also admits a second cover on which all ten splits work
individually and **every two** require distinct cosets.

The upper bound uses just the absence of a Petersen colouring from
[Goedgebeur et al., Theorem 6 and the switched example](https://arxiv.org/pdf/2608.10028v4#page=10).
For the lower bound the same labels and cycle work on both graphs.
The [certificate](hecke-slice-profiles/replay/check_petersen_splits.py)
gives the 78 pairs as six-bit masks in edge order. The common cycle,
with the first edge at the low bit, is `0xa0010a704900f12c1f3`.
The two joins affected by the switch carry the same pair. In the
table, bit \(i-1\) of the change mask adds \(m_i\) to this cycle.

| Shore | Change mask |
|---|---:|
| 125 | 15 |
| 135 | 4 |
| 235 | 29 |
| 145 | 30 |
| 245 | 8 |
| 345 | 16 |

These are precisely the six splits separating slots 5 and 6.
Any prescribed list missing a pair is a sublist after relabelling.
Any three specified splits can be made successful on either graph by
relabeling. In fact their sets of six internal pairs intersect pairwise
in two pairs, so their union has size at most \(18-6+2=14\).
Relabel a missing pair as \(56\). Thus four is the smallest sufficient
number for a prescribed list.

For the second cover the certificate supplies the labels separately
for each graph. The number of cycles satisfying each restriction is

| Shore | 123 | 124 | 134 | 234 | 125 | 135 | 235 | 145 | 245 | 345 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Straight | 1 | 1 | 1 | 8 | 1 | 2 | 128 | 8 | 256 | 1 |
| Crossed | 1 | 1 | 8 | 1 | 1 | 2 | 128 | 8 | 256 | 1 |

In each row the **407** cycles occupy **407 distinct cosets**.
For a split, fix the bits on internal labels, then take a spanning
forest of the crossing edges. Assign arbitrary bits off the forest
among the crossing edges. Leaf elimination forces each forest bit,
with the remaining parity checked at each root. This visits every
choice once. The least binary mask among all 32 translations by
\(L_B\) identifies each coset exactly.

Run `python3 research/arithmetic/hecke-slice-profiles/replay/check_petersen_splits.py`
from the repository root. It verifies the stars, cycle parities,
coset shifts and actual five-covers, including edge multiplicities.
No enumeration of all covers is needed for either assertion.
