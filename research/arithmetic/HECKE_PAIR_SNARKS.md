# All lines and no plane on cyclically four-edge-connected snarks

The [one-row separation](HECKE_PAIR_TRANSFER.md) persists without
the three-edge cuts used to prove it. It persists even when every
spanning two-factor has linearly many odd circuits. The key is to
cut **two** edges in each of the small graphs and check the obstruction
with independent choices on the four dangling edges. Five-covers can
then cross the boundary in any way they like.

**Theorem (One row at cyclic connectivity four).**
For each integer \(r\ge1\) there is a simple cubic graph \(G_r\) of
order \(1616r\), girth five and cyclic edge-connectivity four.
Every spanning two-factor has at least \(r\) odd circuits.
The graph admits both Berge–Fulkerson covers and five-cycle double
covers. A cycle here is an even subgraph, possibly empty.

For an ordered six-matching double cover \(B\) take the binary
span \(L_B\) of the matching complements. For a five-cover \(C\)
take the binary span \(L_C\) of its five cycles. For **every** \(B\)
we have \(\dim L_B=5\). For an explicit \(B\), and also for a uniform
ordered \(B\) except with probability exponentially small in \(r\),
\[
 \boxed{\quad L_B\subseteq\bigcup_C L_C,\qquad
             \max_C\dim(L_B\cap L_C)=1.\quad}
\]
Thus all 31 lines survive separately, and no two survive together.
In both assertions the edge labels of every independent pair in
\(L_B\) differ on at least \(\eta |E(G_r)|\) edges from every pair
in every \(L_C\), with an absolute \(\eta>0\).

## The ring and its cuts

Use the graphs \(K,L\) and matching labels from
[two incompatible slots](HECKE_PAIR_TRANSFER.md#two-specified-slots-at-thirty-vertices)
and [the fourteen-vertex table](HECKE_PAIR_TRANSFER.md#what-the-pieces-have-to-exclude).
Open each at two edges, retaining their ends in the displayed order.

| Piece | Left | Right | Vertices |
|---|---|---|---:|
| \(K^\circ\) | \(0,1\) | \(18,19\) | 30 |
| \(L^\circ\) | \(2,10\) | \(11,13\) | 14 |
| \(X\) | \(4,5\) | \(2,6\) | 8 |
| \(Y\) | \(0,1\) | \(2,3\) | 10 |

Here \(X\) is Petersen without vertices \(0,1\), and \(Y\) is
Petersen opened at edges \(01,23\), with the
[usual numbering and joins](HECKE_SNARK_TRANSFER.md#the-graphs-and-the-count).
The two ends of each deleted edge give the two ports on that side.
Join right to left in order. Take the following sequence of 45
pieces, followed by one \(Y\). The digits, used below to specify
a cover, permute the six local slots into global slots.

    K543210 K512034 K325401 K432510 K504321 K043152 K132045
    L452103 L543210 L543201 L543102 L542310 L542301 L541302
    L541203 L540123 L532104 L531204 L451320 L450321 L450312
    L432105 L431205 L423510 L423501 L421503 L413502 L352410
    L352401 L351402 L350214 L340215 L312504 L312405 L251403
    L251304 L241305 K534210 K524310 K425310 K415320 K305421
    K215430 K205431 K105432

Insert two copies of \(X\) after **each** of the 46 pieces, repeat
the period \(r\) times and close the ring. Its order per period is
\(15\cdot30+30\cdot14+10+92\cdot8=1616\).

For \(K,L\) the only edge cuts of size at most three are vertex
stars. The [checker](hecke-slice-profiles/replay/check_pair_snarks.py)
deletes every triple other than a star and tests connectivity.
Smaller cuts are excluded already by three-connectivity. Since the
two opened edges are disjoint, each open piece is connected and
bridgeless. A proper vertex subset of size at least two has at
least four outgoing edges counting ports. Indeed, opening edges can
only increase the cut count. If the complement was a single vertex,
at least one opened edge was internal to the subset. The whole
piece has four ports. The same two bounds for \(X,Y\) are the
[small cut checks](HECKE_SNARK_TRANSFER.md#cuts-and-colourings).

A cut of size at most three can split only one piece, since each
split costs at least two internal edges. A change of sides between
two intact pieces costs another two. Thus any such nonempty cut
isolates one vertex. The four edges at the ends of an \(X\) give
a cyclic cut. The open \(K,L\) pieces have neither triangles nor
squares, checked by neighbourhood intersections. Ports at one
end are nonadjacent in every piece. A circuit out and back across
one join uses at least six edges, and using two or more joins
cannot give a shorter one since all ports are distinct. A pentagon
survives in \(X\).

In a three-edge-colouring, the two edges at an end of \(X\) would
have equal colours and those at an end of \(Y\) different colours,
by restoring Petersen. More explicitly the sums of the two ends
in the nonzero binary colour pairs agree. A nonzero sum in \(X\)
would colour the missing edge between the restored vertices.
A zero sum in \(Y\) would restore the two deleted edges.
Every \(XY\) therefore contradicts colourability. To see the
oddness bound, delete one vertex per odd circuit of a two-factor.
Its remaining paths and even circuits admit alternating colours,
with a third colour on the remaining matching. An untouched \(XY\)
would inherit an impossible colouring, filling any missing external
edge with the colour missing there. Take the \(r\) disjoint such
pairs.

## Why one row passes

Each edge of \(B\) has a label consisting of two matching slots.
The three labels at a vertex partition the slots. Non-colourability
forces every pair of slots to occur, since two disjoint perfect
matchings would give a three-edge-colouring. The complementary
columns therefore span the even six-bit space, proving the rank
assertion.

The xor of the two labels at a join is constant around the ring by
summing at the even number of vertices of each piece. First take
the case of xor zero. Both edges in each join carry the same pair,
so that all opened pieces can be closed individually. In \(X\)
close each end by joining its two ports. A matching cover of a
closed \(Y\) uses the six Petersen matchings once each.

Write the desired nonzero row as the sum of \(s=1,2\) or \(3\)
complements using the all-one relation. The key is to use the
same five coefficients on every piece. Use \(00011\) for \(s=1,2\)
and \(00001\) for \(s=3\). On Petersen the checker verifies the
following for all subsets of the six matchings of these sizes.

* For \(s=1,2\), the row is attained with \(00011\), **avoiding
  slot five on both deleted edges**.
* For \(s=3\) it is attained with \(00001\).

On \(K,L\) use the
[four-slot construction](HECKE_PAIR_TRANSFER.md#two-labellings-of-a-circuit).
Use three zero slots for an edge-colouring and a distinguished one
slot for the desired row. At colour \(t\), a marked edge uses
the distinguished slot and \(t\). An unmarked edge uses the other
two zero slots. The fifth, unused slot takes the remaining coefficient.

It remains to connect these local lifts. A closed \(X\) can be
three-edge-coloured with **any prescribed colours on its two
closing edges**, including equal colours. The checker verifies
this for a fixed first colour, using pairs \(3,12,48\) as masks
for the three colours. Consequently for fixed choices of three
zero slots and a distinguished one slot, either end can independently
use any pair prescribed by the four-slot construction with the
correct mark.

For \(00011\) all pieces can use the first three slots and slot
four at their ends. For \(00001\) each end uses at most two of
the four zeros, so select a triple containing them for the adjacent
\(X\). The two triples at the intervening \(XX\) join share at
least two zeros. They allow a common pair for **either** value
of its mark. Thus each gap can be filled independently, including
the closing gap. The source row is even on each closed \(X\)
because its matching labels repeat at each end. This proves
separate survival of every line whenever the join xor is zero.

## Why two rows fail

Use the indicated labels on each \(K^\circ,L^\circ\), including
both halves of each cut edge, and use any closed Petersen cover
on \(Y\). The repeated label on one end of \(X\) can be joined
to **any** repeated label on its other end. This is checked for
one input against all fifteen outputs. Hence the indicated cover
exists. For a deterministic choice use the lexicographically
first completion in every gap in the edge order of the checker.

Use the [plane test](HECKE_PAIR_TRANSFER.md#what-the-pieces-have-to-exclude).
Number the parts of each partition of the six slots into three
or four parts by first occurrence, starting at zero. These are
the 155 source planes. For each of the seven five-slot colour
multisets, some indicated piece rules out the specified projection,
**even leaving all four ends free**. This last assertion is a
finite exhaustion in the checker. The triangle of five-slot
indices at a vertex is specified by the ordered list of the
three indices opposite the three incident edges. Try all 60 such
lists, retaining those giving the three required values.
Eliminate choices without a matching pair at the far end of an
internal edge. When this stops, branch on every remaining choice
at one undetermined vertex. On a cut edge the two halves must
each have the specified projected value but their slot pairs need
not agree. Thus failure on a piece excludes a lift on the ring.

In each period these very pieces see all fifteen input labels
because even the edges cut open in \(K\) retain their labels on
the joins. If a pair in \(L_C\) agreed on a period with the given
independent pair, its two coefficient lists would still be
independent modulo constants there. The test would have passed
for some target. There is therefore at least one error per period,
with no double counting since the tested pieces are separated
by copies of \(X\).

## Uniform covers

For fixed ordered input labels at the left end, the number of
six-matching completions on a piece with unrestricted output depends
only on the weight of the join xor. Slot permutations are transitive
at each weight. The counts are

| Piece | 0 | 2 | 4 |
|---|---:|---:|---:|
| \(X\) | 114 | 12 | 8 |
| \(Y\) | 48 | 24 | 56 |
| \(K^\circ\) | 662760 | 434292 | 371810 |
| \(L^\circ\) | 1086 | 561 | 351 |

For the first two rows the checker replays the
[direct enumeration](HECKE_SNARK_TRANSFER.md#what-a-join-remembers).
For the other two, process vertices in the orders given in the
checker. Record, for each slot, the subset of exposed edges on
which it occurs. If two incoming edges repeat a slot, discard
that state. At a vertex with one incoming edge distribute the
four free slots across its two other edges in six ways. At a
vertex with at least two incoming edges there is at most one
choice. Remove processed edges from the exposed sets and add the
new ones. Sort the six sets to index the next state, **adding**
the counts of all choices, even those producing identical states.
Slot symmetry gives identical continuation counts from every
representative, so this counts labelled covers. Sorting would
not in general retain a prescribed final labelled boundary.
We use it only for the row sums.

Put
\[
             D=114^{92}\,48\,662760^{15}\,1086^{30}.
\]
In each nonzero weight sector, multiply the corresponding column
entries with the same exponents. Both products are strictly below
\(D\). The number of closed covers in either sector is bounded
by 225 times the corresponding product to the power \(r\), by
allowing all outputs at the final join.

In weight zero choose the initial repeated pair uniformly, then
a uniform completion through each successive piece. The probability
of returning to the initial pair equals \(1/15+O(\theta^r)\)
for some \(\theta<1\). Indeed every normalised transition is
doubly stochastic by symmetry, and the \(X\) transition is strictly
positive. Subtracting a positive multiple of the uniform matrix
shows strict contraction on zero-sum vectors in supremum norm.
Conditioning on return samples closed covers uniformly, since
every open history has probability \(1/(15D^r)\). In particular
the total number of covers is \(D^r(1+O(\theta_1^r))\) for some
\(\theta_1<1\).

Start the period at the two copies of \(X\) preceding the first
indicated \(K^\circ\). Whatever the initial pair, the indicated
configuration can be forced throughout the period because \(X\)
connects any repeated labels. In the open experiment its conditional
probability is at least \(p=1/D\). If it occurs \(Z\) times,
\(\mathbb E 2^{-Z}\le(1-p/2)^r\) by successive conditioning.
Except with exponentially small probability \(Z\ge pr/4\).
Conditioning on closure costs a bounded factor. The same periods
force errors simultaneously for all the pairs. There are \(2424r\)
edges, so we may take \(\eta=1/(4\cdot2424D)\). This proves the
theorem.

## Scope and replay

**Corollary (Odd cycle dimension at cyclic connectivity four).**
For every \(r\) the same obstruction and law hold on a prescribed
hyperplane of the elementary two-primary Tate–Shafarevich group of
infinitely many rank-zero twists of the curve at 431.

**Proof.**
Use the
[same binary cycle-space construction](HECKE_PAIR_TRANSFER.md#girth-and-arithmetic-realisation).
Here the cycle dimension \(808r+1\) is odd. At rank zero take
the prescribed hyperplane in the construction with one extra
coordinate. The sampling law is over ordered covers on a fixed
marked space.

Run under Python 3.10 or later without optimisation.

    python3 research/arithmetic/hecke-slice-profiles/replay/check_pair_snarks.py

This rules out a guaranteed simultaneous two-row transfer from a
supplied six-matching cover even at cyclic connectivity four and
linear oddness. It does not show that one can always retain one row
on arbitrary graphs. It also leaves open whether the six matchings
can always be **chosen** to give a two-row transfer. The two
cover existence conjectures remain separate.
