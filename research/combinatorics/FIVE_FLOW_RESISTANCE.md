# Five-flows from two paths and even cycles

Let \(G\) be a connected bridgeless simple cubic graph. A cyclic cut
has a cycle on each side. Write \(\lambda_c\) for the minimum size
of a cyclic cut, taking it to be infinite when there is none.
Write \(r\) for **resistance**, the fewest edges whose deletion
allows a proper three-edge-colouring. Put
\[
           p=|V(G)|-\nu_2(G),
\]
where \(\nu_i\) is the maximum size of an \(i\)-edge-colourable
subgraph. Equivalently, \(p\) is the fewest paths in a spanning
collection of vertex-disjoint paths and even cycles. Count isolated
vertices as paths of length zero. Indeed each path costs one edge
relative to the number of vertices, and every such collection can
be edge-coloured with two colours.

**Theorem 1 (two paths).** If \(\lambda_c\ge7\) and \(p\le2\),
then \(G\) has a nowhere-zero integer five-flow. In particular
this holds if \(r\le4\), with no upper bound required on the
oddness of \(G\).

The two paths may **both have even length**. In the usual
construction from a perfect matching and a partial matching
on its complementary factor every path has odd length.
[Mazzuoccolo and Steffen, Theorem 1.2](https://arxiv.org/pdf/1412.5398#page=2)
give the flow at \(\lambda_c\ge6\) for oddness at most four.
Their Lemmas 2.3 and 2.4 motivate the alternating signs.
We give a separate obstruction at connectivity six in Theorem 2.
Theorem 3 uses colour switches to apply Theorem 1 when a given
factor has **six** odd cycles.

To relate the parameters, the two largest classes of a maximum
three-edge-colourable subgraph give
\(\nu_2\ge 2\nu_3/3\), as in
[Hambardzumyan and Mkrtchyan, Proposition 2.1](https://arxiv.org/pdf/1512.02546#page=3).
Consequently
\[
     p\le\lfloor 2r/3\rfloor,\qquad p\le\omega(G)/2 .
\]
For the second bound take the perfect matching outside a minimum
2-factor and a matching along the factor missing one vertex of
each odd cycle. We use only the forward implications of these
bounds.

## Rearranging the paths

For this section assume \(\lambda_c\ge6\) and \(p\le2\).
A cycle of length \(h<6\) has at most \(h\) exits, so its
complement is a forest of order at most \(h-2\). Thus either
the girth is at least six or the graph has at most eight
vertices. In the latter case a spanning 2-factor exists by Petersen's
theorem and has at most two odd cycles, giving the result
by the oddness theorem above.
We can also dispose of \(p\le1\) and of two odd-length paths.
All paths then have odd length by the even graph order.
Use alternating edges to take a perfect matching and a
disjoint matching missing only the path ends. Every odd cycle
outside the perfect matching must contain at least one missed
vertex. Thus the oddness is at most four.

Assume henceforth that the oddness exceeds four. Take a spanning
collection \(H\) attaining \(p=2\), so its two paths have even
length. Two ends of distinct paths cannot be adjacent, since
joining them would lower \(p\). This includes isolated vertices
as possible ends.

First minimize the number of isolated vertices. If \(x\) is
isolated, its neighbors are on even cycles or internal on the
other path. If a neighbor is on an even cycle, join it to \(x\)
and break the cycle at that neighbor. This removes an isolate.
Otherwise write the other path in order. It has at least three
internal vertices by simplicity. Connect \(x\) to any such
neighbor and delete the path edge from that neighbor towards
the more distant end. The detached piece has at least two
vertices and the piece containing \(x\) does too. This again
decreases the number of isolates. Therefore there are none.

Among these choices minimize the number of paths whose two
ends are adjacent. Suppose one can be closed to an odd cycle
\(C\). Opening \(C\) at any one edge still gives a choice
with \(p=2\). No vertex of \(C\) is adjacent to an end of
the other path. If a vertex \(u\) of \(C\) has a neighbor \(v\)
on an even cycle, break both cycles at \(u,v\) and join them
by \(uv\). The new path ends are nonadjacent by girth, since
they have distance at most three via \(uv\) in \(G\).
This improves our choice.

All edges leaving \(C\) therefore go to internal vertices of
the other path \(v_0,\ldots,v_l\). Its vertex set together
with the remaining cycles induces a graph of minimum degree
at least two. So at least six edges leave \(C\) and they end
at distinct internal vertices. At most three indices \(j\)
have \(v_{j+1}=v_l\) or \(v_{j+1}\) joined to \(v_l\) by an
edge outside the path. Choose an exit \(uv_j\) avoiding these
indices. Open \(C\) at \(u\) and replace \(v_jv_{j+1}\) by
\(uv_j\). The new path through \(C\) has ends \(v_0\) and a
vertex of \(C\), which are nonadjacent. The detached suffix
has at least two vertices. If it has just two, the resulting
odd-length paths already contradict the oddness assumption.
Otherwise its ends are nonadjacent by choice of \(j\).
Again we have improved our choice.

Thus the four path ends form an independent set. Write
\(R=E(G)\setminus E(H)\). Its components are pairs and four
three-vertex paths centred at the ends of the paths of \(H\).
Call these centres marks and the three-vertex paths triples.

## The only failure

Give alternating signs \(b_v=\pm1\) to each component of \(H\),
with both ends of one path positive and both ends of the other
negative. This is balanced. Write \(d=\sum_{v\in S} b_v\) and
\(k=|\delta(S)|\). A passing test \(5d\le3k\) for every \(S\)
gives the flow by [integral routing](FIVE_FLOW_SIGNS.md#from-signs-to-flows)
and [lifting](FIVE_FLOW.md#counting-and-lifting).

Suppose a set fails. Let \(t\) count marks disagreeing with
membership, taking positive to mean inside. Let \(j\) count
crossing edges of \(R\), and \(u\) crossing edges of \(H\)
with negative end inside. Summing signs with their degrees
in \(H\) gives \(2d-(2-t)=k-j-2u\), so
\[
       a=2d-k=2-t-j-2u,\qquad k<5a,\qquad k\equiv a\pmod2 .
                                                        \tag{1}
\]
The case \(a=1\) permits \(k=1,3\) only. A bridge is impossible.
At \(k=3\), \(d=2\) is even while \(|S|\) is odd, also impossible.
For \(a=2\) we have \(k=2,6\) by the same parity of \(d,|S|,k\).
There are no two-edge cuts, since a nonempty cubic forest
shore of order \(h\) costs at least \(h+2\).

It follows that **every failure is a cyclic six-cut**. It has
\(t=j=u=0\). Each side contains two triples and so cannot be
a forest. All exits lie in \(H\) with positive ends inside.
In particular \(\lambda_c\ge7\) proves Theorem 1. \(\square\)

## Four odd cycles at connectivity six

**Theorem 2 (a whole-cycle obstruction).** Suppose \(\lambda_c\ge6\),
\(r=4\) and \(G\) has no five-flow. Take any two-path collection
as above with independent ends, and colour its paths and even cycles
alternately with colours 1 and 2 in any phases. In \(R\) leave
one edge at each mark uncoloured and give all remaining edges
colour 3. Then the following hold.

1. The four uncoloured edges induce four disjoint odd cycles
   as defined below. There are two cycles of each of two types.
2. On deleting their internal path-colour edges from \(H\), the
   paths between these cycles pair their vertices within two
   disjoint groups of two cycles each, one of each type per
   group. Edges returning to the same cycle are allowed.
3. A cyclic six-cut separates the two groups **with all four
   cycles intact**. It misses every edge outside \(H\) and
   each of its shores has at least fourteen vertices.

This last assertion concerns one cut after varying the four
marks. The individual failed sign tests can have different cuts.

### The cycles of a minimum partial colouring

Here is the colouring fact used in the proof. Compare
[Allie, Lemma 2(i) and (ii)](https://arxiv.org/pdf/2611.32276#page=3),
attributed there to Steffen. We include the argument to specify
the freedom to move an uncoloured edge.

In a proper partial three-edge-colouring of a cubic graph with
as few uncoloured edges as possible, no two of them meet.
Otherwise at a common end \(x\) there must be exactly one
coloured edge, say of colour 1, and each other end must have
colours 2 and 3. Otherwise an edge can be coloured immediately.
The alternating \(1,2\) path starting at \(x\) misses at least
one of those two other ends, since each has degree one in
the two colours. Interchange the colours on that path and
use 1 on the uncoloured edge to the missed end, a contradiction.

At an uncoloured edge the ends miss distinct colours \(i,j\).
The alternating path of these colours from one end must reach
the other, or an interchange would allow the edge to be coloured.
It has even length, and together with that edge forms an odd
cycle, called its induced cycle. At each vertex the third
edge, if coloured, has the remaining colour. Thus the
uncoloured edge can be moved to any position on the cycle,
alternating \(i,j\) on the rest. The cycle cannot visit an
end of another uncoloured edge, since moving the first edge
there would give two adjacent uncoloured edges. Hence every
third edge has the remaining colour.

Cycles of the same colour pair are disjoint by the alternating
path construction. Two cycles with just colour \(i\) in common
could intersect only by sharing an \(i\)-edge. Traverse the first
cycle from its uncoloured edge to the first shared vertex \(v\).
The next edge \(vw\) is shared. Shift the uncoloured edge to
\(vw\), changing colours only up to \(v\) along the traversed
segment. At \(w\) the colour \(i\) is now missing, and the
segment of the second alternating path from \(w\) away from \(v\)
to its old end is unchanged, since no earlier vertex visited
on the first cycle is shared. That end now has its alternating
path terminating at \(w\), a contradiction. This proves
disjointness.

### The pairing of the four cycles

In Theorem 2 the colouring is minimum by \(r=4\).
The cycle at a mark missing colour \(i=1,2\) uses \(i,3\)
and its uncoloured edge. Call it type \(i\). It contains the
triple of the mark, and all its external incidences are in
the other path colour. Each even-length path has one end
missing each colour, giving two cycles of each type.

Delete from \(H\) the edges of colour \(i\) along each type
\(i\) cycle. The remaining paths pair all vertices of the
four cycles. There may also be closed components outside.
Call the pairs virtual edges. Independently on each odd cycle
choose any mark, restoring the matching of colour \(i\)
missing that vertex. This is possible by alternating the
colours along the path left after deleting the mark, using
colour 3 for the other edges except for one edge left
uncoloured at the mark. The resulting two-colour graph
again has two paths. The new triples are the marks and their two neighbors
on the four cycles. Indeed all external incidences at these
vertices still belong to the two-colour graph.

No completed path can join two marks of the same type.
Such a path would have odd length by alternation, hence
both paths would, which gives oddness at most four as
above. So no virtual edge can join distinct cycles of the
same type, since we could mark its ends.

Each odd cycle has an odd number of virtual edges to other
cycles. Suppose it has contacts to both opposite-type cycles.
One count is even and positive, the other odd. Mark an end
from the even group and install just this cycle's matching.
The chosen external edge ends at the mark. The remaining
external contacts now pair through the installed matching
and the returning virtual edges. Odd counts remain to both neighbors,
so some path joins those two same-type cycles. Mark its
ends and finish the construction, a contradiction.

Thus every cycle contacts exactly one other, proving the
pairing assertion. Each completion has one path within each
group, since each group has just two marks.

### Passing from marks to whole cycles

Fix which group gets the positive ends. For each of the four
mark positions, independently varied, (1) gives a six-cut
with all positive triples inside and both negative triples
outside. It avoids every edge outside the original \(H\)
that is not on a moving cycle. On the cycles themselves the
triple consists of the mark and both cycle neighbors.

Fix the two negative marks. Vary one positive mark in cyclic
order, keeping the other fixed, taking the union of the
successive positive shores. At each step the intersection
contains a fixed triple and at least two vertices from the
overlap of consecutive triples. The common outside contains
both fixed negative triples. Both cuts cost at least six
by order and cyclic connectivity. Submodularity forces
the union to cost six as well. This gives a shore containing
the entire first cycle. Repeat for the second positive mark
using the resulting unions. The first cycle is now present
throughout, so the same bounds apply.

For every pair of negative marks we now have a six-cut
containing both positive cycles. Apply the same two union
operations to the complementary shores, varying the negative
marks. This gives the asserted whole-cycle separation. No
union or complementation can introduce an exit absent from
all original cuts. As the four cycles are intact at the end,
all exits belong to the fixed part of \(H\). Each side
contains two odd cycles of length at least seven. This also
gives the stated size bound. \(\square\)

## Reducing six uncoloured edges to four

**Theorem 3 (two repairs by interchanging colours).** Let
\(\lambda_c\ge7\), and take any spanning 2-factor \(F\) with
six odd cycles. Give the outside matching colour 1. Mark a
vertex on each odd cycle, giving colour 2 to a matching along
\(F\) missing the six marks. Leave one edge from each mark to
a chosen cycle neighbor, its tip, uncoloured and give the rest
colour 3. Use \(H\) for the union of colours 1 and 2.

Interchange 1 and 2 on **any set of components** of \(H\).
Let \(D\) consist of the marks on the switched paths.
In the resulting two-colour graph of colours 1 and 3, consider
all path components whose two ends are chosen tips. If they
contain tips of at least two marks of \(D\) among their ends,
then \(r\le4\) and \(G\) has a nowhere-zero integer five-flow.

Indeed, at every chosen tip colour 3 is missing. At every mark
of \(D\) colour 1 is now missing. Switch 1 and 3 on the indicated
tip-to-tip paths. They cannot contain any mark of \(D\), since
such marks have degree one in these two colours. Each of the
specified uncoloured edges can now be given colour 1 at both
ends. These edges are independent. This proves the resistance
bound and Theorem 1 applies. \(\square\)

### A test using just the even factor cycles

Choose one alternating matching on each even cycle, called
phase zero, and let the other edges be phase one. At phase
\(i\), take the outside matching together with just the
phase-\(i\) edges, leaving all odd cycles uncovered by factor
edges. This gives paths pairing the vertices on the odd cycles.
Keep the paths themselves, including their internal vertices.

Take a phase-zero path \(P\) between vertices \(a,b\) of
different odd cycles. Choose a factor neighbor \(u\) of \(a\)
and a factor neighbor \(v\) of \(b\). Either condition suffices.

* A phase-one path joins \(u,v\) and is vertex-disjoint from \(P\).
* The phase-one paths from \(u,v\) are disjoint from \(P\)
  and end on two distinct further odd cycles.

In the second condition the paths are necessarily distinct and
vertex-disjoint. Mark \(a,b\), choosing \(u,v\) as tips. Make
each further specified endpoint a chosen tip by marking its
factor neighbor. Make the remaining choices arbitrarily, with
colour 2 on phase zero. Now \(P\) is a component of \(H\).
After switching it, the phase-one paths are intact components
of colours 1 and 3, since their ends have no edge of colour 3.
Apply Theorem 3. The same test applies with the phases exchanged.
It allows long paths and does not require the odd cycles to
touch. In the first condition the switch and recolouring even
leave colour 1 perfect, giving oddness at most four.

### Internal checks

Run with assertions enabled from the repository root.

    python3 research/combinatorics/replay/check_five_flow_resistance.py

The [checker](replay/check_five_flow_resistance.py) tests (1),
the contact parities and the two repairs. On the three
[earlier examples](FIVE_FLOW_TRANSVERSALS.md#testing-the-need-for-minimum-oddness)
it uses the specified six 9-cycles and one 54-cycle, taking
both initial phases and all edges of the virtual pairing
joining distinct cycles, with all four choices of neighboring
tips. For the further endpoints in the second condition it
marks their successors. The internal Python 3.12.3 run finds
the following counts of passing choices, checking all 162
edge colours after each stage.

| Example | One phase-one path | Two phase-one paths |
| --- | ---: | ---: |
| First | 0 | 181 |
| Second | 0 | 216 |
| Third | 0 | 186 |

A separate control on the same cycle lengths uses the order
\(0,9,2,1,10\) followed by the unused entries in increasing
order on the long cycle. Positions 0 and 1 supply the first
path and 3 and 4 the other, exercising the one-path repair.
No connectivity claim is needed for that colour check.
The three earlier graphs have oddness zero. These examples
check the switches on the displayed factors and do not test
whether a minimum factor of oddness six must allow them.

## Scope of the reduction

For comparison, [Jafari, Theorem 1](https://arxiv.org/pdf/2610.07034#page=2)
gives the modular orientation guarantee at edge-connectivity
ten for modulus five and strong connectivity. On replacing
each edge of a cubic graph by three copies, a modulo-five
orientation would give a five-flow by summing the three signs
on each edge and lifting. But singleton cuts have size nine.
The five-spanning-tree option for unrestricted compatible
residues also fails the edge count when the original graph
has more than ten vertices, since \(9n/2<5(n-1)\).
This explains why applying that general guarantee directly
does not finish the cubic case.

At oddness six and connectivity eight or nine, a counterexample
must have \(p=3\) and \(r=5\) or \(6\). The upper bound on
\(r\) comes from the initial partial colouring in Theorem 3.
For **every** choice in Theorem 3 at most one switched mark
can have its chosen tip paired to another tip by colours
1 and 3. If \(r=6\), even one such mark is impossible by
the same repair. This is an additional condition alongside
the [large one-mark cuts and the three cut sizes](FIVE_FLOW_SINGLETON.md).
We have not proved that these conditions conflict. At
connectivity six the two-path test can still fail, and the
whole-cycle obstruction in Theorem 2 requires \(r=4\).
The general conjecture also requires handling larger \(p\).
