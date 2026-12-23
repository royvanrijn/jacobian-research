# Every row separately, no two together

A Berge–Fulkerson cover \(B\) consists of six perfect matchings of a
cubic graph, using every edge twice. Let \(L_B\) be the binary span
of their **complements**. A five-cover \(C\) consists of five even
subgraphs using every edge twice, and \(L_C\) is their span. Allow
empty even subgraphs and order both kinds of cover.

On [flower snarks](HECKE_FLOWER_TRANSFER.md) any two perfect matching
complements belong to a common \(L_C\). The conclusion can fail even
for two slots of the same \(B\). In fact a fixed \(B\) can satisfy
\[
 L_B\ \subseteq\ \bigcup_C L_C,\qquad
 \max_C\dim(L_B\cap L_C)=1,\qquad \dim L_B=5.
\]
Thus every one of the 31 nonzero rows survives separately and none
of the 155 planes survives. No support condition is imposed.

First we give the smaller obstruction with a proof by hand. Then
we make all the obstructions simultaneous. All graphs below are
finite, simple and cubic.

## Two specified slots at thirty vertices

**Theorem (Two slots can be incompatible).**
There is a three-connected, three-edge-colourable graph \(K\)
with thirty vertices and a Berge–Fulkerson cover whose first two
complements cannot both lie in \(L_C\) for any five-cover.
Each complement separately can even be a member of a five-cover.

### Two labellings of a circuit

Take a circuit with positions \(i=0,\ldots,19\) in order, and ten
centres \(x_0,\ldots,x_9\). Join position \(i\) to \(x_{a_i}\)
and join \(x_j\) to \(x_{j+5}\) for \(0\le j<5\). Use
\[
\begin{array}{c|rrrrrrrrrr|rrrrrrrrrr}
a_i&0&1&3&2&8&6&9&7&1&2&5&8&9&6&5&7&4&3&0&4\\
c_i&0&1&2&0&1&0&1&2&3&1&2&3&2&3&0&3&0&3&1&2 .
\end{array}
\]
Label circuit edge \(i,i+1\) by the matching slots
\(\{i\bmod 2,2+c_i\}\), the spoke at \(i\) by the two remaining
slots there, and every centre matching edge by \(\{0,1\}\).
At the two visits to any centre the four incident circuit colours
\(c_{i-1},c_i\) are all different. This proves the matching conditions.
The first two matchings \(M,N\) agree precisely on the centre matching.

There is also a proper three-edge-colouring. In order of circuit
edges, spokes and centre matching it is

    12121212312323132312   33333333123111221123   12122

For connectivity, deleting two centres leaves the circuit intact.
Deleting one position and at most one centre leaves every surviving
centre attached to the remaining path. For two position deletions,
the five connected sets consisting of a matched pair of centres and
their remaining spokes must join the two arcs unless each surviving
letter modulo five occurs on only one arc. Directly in the word,
for every pair of nonadjacent deleted positions the two open arcs
have a letter modulo five in common. This last finite test can equally
be made by checking connectivity after each pair of deletions.

On any three-edge-colourable cubic graph, every even subgraph \(H\)
is a member of some five-cover. Use slots \(1,2,3\) for the colours.
On an edge of colour \(t\) use the pair \(\{4,t\}\) if in \(H\)
and \(\{1,2,3\}\setminus\{t\}\) otherwise. At each vertex the pairs
are the sides of a triangle, so the five slot rows are even. Slot 4
is \(H\), and slot 5 is unused.

### Why there is no common five-cover

The two complementary rows give edge values in
\(\mathbb F_2^2=\{0,1,2,3\}\), written in binary with addition by xor.
Their values on the centre matching, spokes and circuit are respectively
zero, three and alternating one and two. The two circuit parities
each make a graph on the ten centres by replacing the edges \(i,i+1\)
of that parity by \(a_i a_{i+1}\). Each of the two graphs consists
of two pentagons. Each pentagon contains one end of every centre
matching edge. Indeed the even graph is
\[
 (0,1,2,3,4),\quad (5,7,9,6,8).
\]
The odd graph is its image under the permutation with list of
images \((6,9,8,2,5,1,4,3,7,0)\), which preserves the centre matching.
Adding that matching to either graph gives Petersen.

Suppose two combinations of the five rows have the specified values.
Put the two combination coefficients on each of the five slots as a
colour. An edge carrying slots \(i,j\) has value the sum of their
colours. Around a vertex the three pairs must form a triangle,
since their xor is zero. The colours affinely span the plane. There
are only three possible multiplicity patterns.

* **Three, one, one.** Translate the repeated colour to zero.
  Both spokes at each centre have value three, so colour three
  must be one of the singletons. Otherwise only one pair has
  value three. Write \(t\) for the other singleton. The circuit
  edges of value \(3+t\) use the two singleton slots. Delete those
  edges and suppress the positions. The remaining graph is Petersen.
  Colour each spoke by its zero-coloured slot. Along a retained
  circuit edge the two spokes use the same such slot, by the
  triangle rule. At a centre these slots are distinct. Give the
  centre matching edge the missing slot, which is the same at both
  ends since the pair on that edge records the other two. This
  three-edge-colours Petersen, which is impossible. Indeed its six
  perfect matchings intersect pairwise, as can be checked by listing
  the matchings according to their one or five spokes.
* **Two, two, one.** Translate the double colours to \(0,t\).
  When \(t\ne3\), each spoke uses the singleton and a slot from one
  fixed double colour. The chosen slot switches at each centre,
  and stays the same across each circuit edge of value \(t\).
  This is impossible around the corresponding pentagon.
  When \(t=3\), each spoke has one slot of each double colour.
  A centre matching edge chooses one of the two colours to switch
  at both endpoints. Across the circuit edges of one parity the
  first slot stays fixed, and across those of the other parity the
  second stays fixed. Following a pentagon of each parity shows
  that each colour was chosen on an even number of centre matching
  edges. There are five such edges.
* **Two, one, one, one.** Translate the double colour to zero.
  Both spokes at each centre must use zero slots, and they use
  opposite ones. At a position, the triangle has three distinct
  colours including zero. Exactly one circuit edge there uses a
  zero slot, the same one as the spoke. These edges form one
  alternating matching of the circuit. Its pentagons would each
  switch zero slot five times.

This proves the obstruction. The circuit construction has a useful
division of labour. The four colours at each repeated letter furnish
the Berge–Fulkerson extension as in
[Davis, prescribed pairs, Euler circuit construction](https://itsdavis.com/solved-conjectures/results/berge-fulkerson/prescribed-pair/).
The two different Petersen graphs obstruct transfer **after**
extension. Here deleting the prescribed matchings even leaves just
ten paths of length two, so the pair is an \(S_4\)-pair in the sense
of [Kardoš, Máčajová and Zerafa, §1 and Corollary 2.5](https://arxiv.org/pdf/2204.10021#page=3).
That condition concerns the graph after deletion. The simultaneous
span question is also different from prescribing a single connected
circuit as a member in
[Ulyanov, Theorem 1.1](https://hexagonmath.org/pdf/2612.04261v1#page=2).

## A simultaneous obstruction

**Theorem (All lines and no plane).**
For every \(r\ge1\) there is a simple three-connected cubic graph
on \(636r+10\) vertices which is not three-edge-colourable and has
both kinds of cover. For every \(B\) its span has dimension five and
every nonzero row belongs to some \(L_C\). There is an explicit \(B\)
for which no two independent rows belong to a common \(L_C\).

In fact, for uniform ordered \(B\), except with probability
\(O(\exp(-c r))\), every independent pair in \(L_B\) disagrees on
at least \(\eta |E|\) edges with every pair in every \(L_C\), for
absolute \(c,\eta>0\). An edge counts once when either bit changes.
There is also a three-edge-colourable version on \(636r+2\) vertices,
with dimension five guaranteed for the explicit and typical covers.
The construction uses three-edge cuts.

### What the pieces have to exclude

A pair of combinations of the six complementary rows is given by
six colours \(z_i\in\mathbb F_2^2\). On an edge in matching slots
\(i,j\) the value is \(\sum_{k\ne i,j}z_k\). Translation of the
colours does nothing. Before mapping to the edge space, the rows
are independent modulo the all-one relation precisely when the
six colours affinely span the plane. There are 155 formal planes.
Indeed a plane corresponds to a partition of six slots into three
or four nonempty parts, since the affine group permutes the four
colours in every possible way.

For fixed source coordinates the five target colours may be translated
and reordered. All seven possibilities in order are
\[
  00012,\quad 00013,\quad 00023,\quad 00112,\quad 00122,\quad
  00123,\quad 00133 .
\]
They must be tested in the **same coordinates on every piece**.
The indicated pair of rows belongs to a five-cover span exactly
when at least one of these targets admits five-slot pairs on the
edges giving the required values and forming triangles at all
vertices. This criterion applies to any actual independent pair.
In using it on a piece we keep the spanning target even if the
restricted source loses rank.

Here is the small table behind the construction. \(L\) is a second
three-connected, three-edge-colourable graph on fourteen vertices.
Its edges are listed as \((u,v,t)\) with \(t\) the decimal mask of
the two matching slots, starting at bit zero.

    (0,1,24)  (1,10,3) (2,10,12) (2,3,17) (3,4,10) (0,11,6) (4,11,17)
    (0,5,33)  (1,6,36) (2,7,34)  (3,8,36) (4,9,36) (5,7,24) (6,8,10)
    (7,12,5)  (9,12,10) (5,13,6) (8,13,17) (9,6,17) (10,12,48) (11,13,40)

A three-edge-colouring in this order is \(121213223333112132231\).

| Piece | Source | Feasible target numbers |
|---|---|---|
| \(K\) | 120000 | none |
| \(K\) | 000123 | none |
| \(K\) | 001122 | none |
| \(K\) | 001123 | none |
| \(K\) | 000211 | 3 |
| \(L\) | 000112 | 5, 7 |

The first row is the hand proof above. For all six rows the
[checker](hecke-slice-profiles/replay/check_pair_transfer.py)
lists the ten pairs per edge and keeps those giving its prescribed
value. It assigns an unfilled edge at a most constrained vertex,
trying every remaining choice. Two pairs at a vertex must have
weight-two xor, and the third must equal that xor. Thus the search
discards no completion. It checks the input covers, edge-colourings
and connectivity separately.

The first four rows rule out four of the five source multiplicity
patterns up to permutation. For \(3,2,1\) use the last two rows
together, permuting the **slots** of the source separately in the
two pieces to put the singleton in the indicated position. The
target sets are disjoint. This explains the obstruction without
any estimate of how often the separate tests succeed.

### Assembling a single cover

To join two pieces, delete one vertex on each side and match up
their three neighbours. This preserves simplicity and three-connectivity.
With at most one further deletion per side the two sides remain
connected and some joining edge survives. With two deletions on one
side every remaining component on that side reaches a surviving
joining edge, by restoring its deleted centre and using connectivity
there.

The cut has odd sides. Each matching crosses it oddly, so each of
the six must cross once, by counting the six uses of the three
edges. Every even subgraph crosses evenly. Thus both kinds of
cover restrict after contraction, and either kind glues uniquely
from covers with equal edge labels on the joined stars. These
statements iterate along a chain, even for adjacent deleted stars.
Three-edge-colourings glue after a colour permutation and descend
since their three matching classes also cross once each.

The following word records the fixed covers on 33 consecutive pieces.
Each list of six digits sends the local slots \(0,\ldots,5\) to the
indicated global slots.

    K543210 K512034 K325401 K432510 K504321 K043152 K132045
    L452103 L543210 L543201 L543102 L532104 L432105 L542130
    L542031 L541320 L541203 L541032 L540321 L540312 L540123
    L531024 L530214 L431025 L430215 K534210 K524310 K425310
    K415320 K305421 K215430 K205431 K105432

Use the lexicographically first pair of vertices with identical
unordered partitions into slot pairs, excluding the entry vertex
of the current piece. Glue like pairs. For repetition take the entry
of the first piece from the last-to-first join. The checker verifies
these choices through two copies. In particular the repeat joins can
be iterated, since the first choice following the repeat is the
same on each passage. The word has fifteen copies of \(K\) and
eighteen of \(L\), contributing \(15\cdot28+18\cdot12=636\)
vertices beyond the initial two.

For each of the 155 partitions the checker numbers the parts in
order of first occurrence and intersects the feasible target lists
over the word. **All 155 intersections are empty.** This is an
exhaustion for the stated word. Each \(K\) in the word has all
fifteen slot pairs, so the five formal dimensions are actual.
Indeed their weight-four complementary columns span the even
six-bit space, since pairwise differences include all weight-two
vectors. Every pair of independent rows on the chain would restrict
with one common target, proving the claimed impossibility.

Attach a Petersen graph at vertex zero of Petersen to an unused
vertex of the last piece by any fixed bijection. Its six matchings
can be permuted to fit. This adds eight vertices and prevents a
three-edge-colouring. The six perfect matchings of Petersen are
checked by listing five-edge subsets. Each slot pair occurs once,
so the multiplicities of any two of these matchings in any cover
sum to two. Hence each occurs once. The rank-five argument therefore
applies to **every** cover of the capped graph.

### Why every single row survives

The uncapped chain is three-edge-colourable, so the four-slot
construction on \(H\) works for any even row. For the cap let the
row be the sum of one, two or three matching complements, replacing
a subset by its complement if necessary. Use the same expression on
Petersen. For one or two, the checker finds a five-cover on Petersen
giving the row by the slot coefficients \(00011\), without using the
pair of the last two slots on the joining star. For three it finds
one giving the row by \(00001\). It checks all subsets in each case.

On the rest of the chain use the four-slot construction with the
specified row as distinguished member. In the first case give the
unused slot coefficient one too. In either case the triangles at
the join can be matched by permuting slots within each coefficient
class. When the row vanishes on the star all triangle slots have
coefficient zero. Otherwise exactly one has coefficient one, by
the forbidden-pair condition in the first case. Its two sides are
precisely the two marked edges. This proves that the gluing preserves
the specified row, and supplies five-covers in particular.

### The typical ordered cover

Uniform ordered six-covers can be sampled from left to right. At
each new piece choose uniformly from covers matching the incoming
ordered triple of pairs. These sets have constant positive size
because slot permutations act transitively on ordered triples of
disjoint pairs. The number of extensions to the entire suffix is
therefore independent of the choices made so far. The cap, when
present, has the same property.

At the start of **each** word, whatever the incoming triple, some
common permutation of the displayed six slots fits that triple.
Conditionally the chance of obtaining that permuted word is at
least \(p=15^{-1053}\), since the pieces together have
\(15\cdot45+18\cdot21=1053\) edges before joining and each edge
has at most fifteen choices.
If \(Z\) counts successes, successive conditioning gives
\(\mathbb E 2^{-Z}\le(1-p/2)^r\). Thus \(Z\ge pr/4\) except with
exponentially small probability.

Each success forces a discrepancy on some edge of the word including
its joins. Otherwise the pair on that word would have passed all
the projection tests for one target. Its two rows there are still
independent because all source labels occur. One edge can account
for at most two words. Indeed the entry and exit of the second
\(K\) of each word are positions 11 and 1, which are nonadjacent,
so no edge passes through a whole word. There are at most \(969r\)
edges. This proves the assertion, for example with
\(\eta=p/(8\cdot969)\). The numerical constants are only existence
bounds.

## Girth and arithmetic realisation

**Corollary (Girth and marked rows).**
The same separation and exponential estimate hold on three-connected
graphs of girth at least five, still with a choice of whether to allow
a three-edge-colouring. They also hold on marked cycle spaces for twists of the curve of
conductor 431, with discrepancy measured at the designated primes.

**Proof.**
Before attaching the optional Petersen cap, replace each vertex
of the chain by the incidence graph of the Fano plane minus a point,
using the three incident lines as ports. This cubic bipartite graph
has girth six by uniqueness of the line through two points. It is
three-connected. After removing two points the other points remain
connected via their joining lines, and dually for two lines. After
removing a point and a line, any two remaining points on the deleted
line can connect through any remaining point off it. All remaining
lines still meet remaining points. Successive perfect matchings
from Hall's theorem three-edge-colour the incidence graph. Inside
each replacement distinct ports have distance at least four, since
their unique common point was deleted. Hence the enlarged chain has
girth at least six. A final join with Petersen preserves girth at
least five. Use vertex zero on Petersen as before.

The enlargement multiplies the uncapped order by thirteen. Uniform
six-covers project uniformly by the same constant-extension argument,
first contracting the cap if present. Pair discrepancies on original
edges persist on the corresponding external edges. For the individual
rows apply the single-row proof directly to the enlarged three-edge-
colourable chain and the unaltered Petersen cap. This proves the
graph assertions.

For each graph apply the
[marked binary code construction](HECKE_SELMER_CUTS.md#realising-the-required-support-spaces)
to its binary cycle space. On infinitely many twists of
\([1,-1,1,-9,-8]\) the marked ramification bits identify the
two-Selmer group with this space. Rank-zero examples can instead
use one extra marked bit if the cycle dimension is odd, by the
[rank-zero theorem](HECKE_PRIME_DEPTH.md#graph-kernels-at-rank-zero).
In that case take the hyperplane with the extra bit zero. The
probability law samples ordered covers on a fixed marked space,
without averaging over twists.

## Replay and boundary

    python3 research/arithmetic/hecke-slice-profiles/replay/check_pair_transfer.py

Use Python 3.10 or later without optimisation. The test is finite and
uses no external graph data. The argument for growing chains uses
cuts and conditional counting. The arithmetic assertion invokes the
existing existence proof and does not compute new twists.

The example rules out preserving even two independent combinations
of an *arbitrarily supplied* cover. The graphs have five-covers, and
the argument says nothing against changing the six matchings first.
It leaves open whether every graph admitting a Berge–Fulkerson cover
has **some** such cover with a two-dimensional transfer. A
[separate construction with free ends](HECKE_PAIR_SNARKS.md)
gives the one-row obstruction at cyclic edge-connectivity four
and linear oddness.
