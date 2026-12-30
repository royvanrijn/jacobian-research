# Can one alternating cycle repair the parity defect?

A single operation works on the trapped classes that defeated the entire
linear span in [the earlier construction](KEMPE_SPAN.md). It consists of
flipping a bit on one connected region whose complement is connected.
In the dual it exchanges the two halves of one alternating cycle.
The [universal assertion is false](KEMPE_EXCHANGE.md). It can fail
even without separating triangles and with both choices of binary
coordinate from one given contraction colouring.
The [repair polynomial](REPAIR_POLYNOMIAL.md) counts the cycles
required by a direct repair. Even at minimum degree five with every
triangle facial, its least exponent can grow linearly for both
coordinates. Those examples have separating quadrilaterals.

## The binary codes on the two sides

Let \(G\) be a simple sphere triangulation of order at least four, \(H\)
its cubic dual, \(T\) the odd-degree vertices of \(G\). Identify edges
across duality. On either side the cycle code consists of all even
edge sets, and the cut code consists of the edge differences of
vertex bits. The cut code on either side is the cycle code on the
other. Indeed the differences sum to zero around every face. Conversely,
face boundaries span the cycle code on the sphere, by summing inside
simple cycles, so the edge bits integrate along paths.

Write \(F=\delta x\), \(M=E-F\). The first bit \(x\) has no constant
facial triangle exactly when \(M\) is a perfect matching of \(H\). Each
face then has just one edge in \(M\). Conversely, the complement
of any such matching integrates to a first bit. There are three
equivalent success tests for that bit.

1. In \(G\), each component on the edges \(M\), including isolated
   vertices, contains an even number of members of \(T\).
2. In \(G\), \(M\) contains a \(T\)-join \(J\), a set with odd incidence
   precisely at \(T\).
3. In \(H\), every cycle of \(F\) has even length.

The first test is [component parity](KEMPE_SPAN.md#a-parity-check-on-the-last-thirty).
Its counting proof only needs nonconstant faces, even if a separating
triangle happens to be constant. For the second, pair the terminals
within each component and add paths
modulo two. The converse follows by summing incidences. For the third,
\(E-J\) is even in \(G\), so is a cut of \(H\) containing \(F\).
Conversely, alternate signs around the even cycles of \(F\) and take
\(J\) to be the edges joining equal signs.

Thus the join search is in the coset \(\mathbf1+C(G)\) of the cycle
code, with the additional condition that the dual edges must extend
to a perfect matching. [Minimum weight fails by a linear amount](PARITY_JOINS.md).
The third test is Tait's formulation. Alternating two edge colours
around the cycles and giving \(M\) the third makes a proper edge
colouring. Labelling the colours by the three nonzero binary pairs
and integrating recovers a vertex colouring on the sphere.
Compare [Bondy, §§1–2](https://paperzz.com/doc/8162373/balanced-colourings-and-the-four-241)
and [Kündgen and Thomassen, Proposition 1 and §2](https://backend.orbit.dtu.dk/ws/files/128128531/Halin_postscript.pdf).

## The induction needs only two adjacent odd cycles

**Theorem (Reduction to one marked edge).**
Suppose a simple sphere triangulation \(G\) has an edge whose contraction
is four-colourable. Then either \(G\) is four-colourable or \(H\) has
a perfect matching \(M\) whose complementary cycles have exactly two
odd members, joined by that very edge \(e=ab\) of \(M\). In the second
case there is a signing \(s:V(H)\to\{+1,-1\}\) of total sum zero with
\[
  2\left|\sum_{v\in X}s(v)\right|\ \le\ |\delta_H X|+1
                  \qquad(X\subseteq V(H)).                    \tag{1}
\]
Every violation of the bound without the extra unit separates \(a,b\),
and its cut has size \(1\bmod 4\).

**Proof.**
Pull back the colouring from the contraction, ignoring parallel edges.
Only the contracted edge \(uv\) has equal colours. Choose a binary
coordinate separating this colour from both third colours in the two
faces incident with \(uv\). This is possible because each of at most
two nonzero colour differences excludes one of the three functionals.
The bit is nonconstant on every face, giving \(M\) with \(e\in M\).

The two distinct differences on edges of \(F\) have first bit one.
At each face other than \(a,b\) they alternate, since all its colours
are distinct. At \(a,b\) the two differences coincide. On a cycle
the number of changes is even, so its length has the parity of the
number of these exceptional vertices on it. If they lie together we
are done. Otherwise they lie on the two odd cycles.

Alternate signs on each even cycle, on each of the paths left after
removing \(a,b\) from their respective odd cycles, and on \(ab\).
All three kinds of lists have even order. Choose their phases
independently. Assume \(s(a)=+1\). Direct each edge of \(F\) from
positive to negative where neither end is exceptional. At an exceptional
end direct the edge according to its other end. This gives one edge in
and one out at each exceptional vertex. Send one unit along these arcs,
two units from \(a\) to \(b\) on \(e\), and zero on \(M-e\).
Net outflow is \(2s\). Summing over \(X\) proves (1).

A violation requires \(e\) across the cut, with all other crossing
edges carrying one unit in the same direction. If \(d=|\delta_H X|\),
then \(2|\sum_Xs|=d+1\), so \(d\) is odd. Cubicity gives
\(\sum_Xs\equiv |X|\equiv d\bmod 2\), whence \(d\equiv1\bmod4\).
\(\square\)

If a violation exists, some violation is a bond. For the side with
positive excess use \(2\sum_Xs-|\delta X|\), which adds on components.
Take a connected violating component. The opposite side has positive
excess with signs reversed, so take a violating component there too.
Its complement is connected since all other components attach to
the first connected side. In \(G\) the bond is a simple cycle through
\(uv\) with all other
edges in \(\delta x\).

The adjacent odd cycles have a classical antecedent.
[Fiol, Mazzuoccolo and Steffen, Theorem 4.5](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v25i4p54/pdf#page=24)
characterise 4-flow-critical snarks using cyclic four-edge-connectivity
and such a factor at every edge. Here the contraction argument supplies
the factor for one edge, together with the cut bound.

## When the extra unit can be removed

For any signing put
\[
  D(s)=\max_{X\subseteq V(H)}\left(2\sum_Xs-|\delta_H X|\right).
\]
Call a signing external if its same-sign edges form a matching.
For signings of total sum zero the maximum is unchanged on putting
absolute value bars around the sum.

**Proposition (Exact deficit).**
For an external signing of sum zero, remove the endpoints of all
same-sign edges and take a maximum matching of the remaining bipartite
graph. The number left unmatched **per side** is \(D(s)\). For an
arbitrary signing of sum zero, \(D(s)=0\) holds exactly when a spanning
union of cycles alternates in \(s\). In the signing construction of
the theorem, if \(D(s)=0\) one alternating cycle through \(e\) suffices
to repair \(M\).

**Proof.**
There are equally many positive and negative pairs by counting the
edges between the two signs from each side. Let \(d\) be the number
left unmatched per side. Deleting the same-sign pairs and the maximum
matching (edges only) leaves a graph of crossing edges of degree two,
except for the unmatched vertices of degree three. Sum its degrees
weighted by signs on any \(X\). Internal contributions cancel and
the unmatched vertices change the sum from \(2\sum_Xs\) by at most
\(d\). This proves \(D(s)\le d\).

For the reverse inequality use [Bondy's Hall argument, p. 243](https://paperzz.com/doc/8162373/balanced-colourings-and-the-four-241).
In the residual bipartite graph take the positive vertices \(S\)
reachable from unmatched positives by alternating paths, starting
with nonmatching edges, and their negative neighbours \(N\).
No unmatched negative is reached, by maximality of the matching size,
and the matching pairs \(N\) with the reached matched positives.
Thus \(|S|-|N|=d\). Add both ends of all \(r\) negative pairs to
\(S\cup N\), obtaining \(X\). All neighbours of \(S\) lie in \(X\).
The boundary has size \(3|N|+4r-3|S|=4r-3d\), while
\(\sum_Xs=d-2r\). The complementary side has excess exactly \(d\).

A signed triple of equal sign spanning a path has at most five boundary
edges and forces positive deficit, so zero deficit implies externality.
The formula now gives a perfect matching \(P\) containing the same-sign
edges. Its complement alternates. Conversely any such complement
certifies zero deficit by summing its signed degrees.

In the construction of (1) exactly two edges outside \(M\) have equal
signs, one at \(a\) and one at \(b\). They must both enter \(P\).
The symmetric difference \(P\triangle M\) is a disjoint union of
alternating cycles. The cycle through \(e\) contains both entering
edges. Flipping only this cycle keeps every same-sign edge of \(M\)
and gains the two others, as required. \(\square\)

The external bisection property alone does not force zero deficit.
[Frijio, Theorem 1.1](https://arxiv.org/pdf/2612.19967v1#page=1)
asserts existence of an external bisection for connected loopless cubic
multigraphs with a perfect matching other than the Petersen graph.
The conclusion leaves the residual matching problem intact.

The phase choices alone cannot always do this. On
[Tilley's Figure 2](https://www.mdpi.com/2227-7390/6/12/309), restore
the horizontal edge \(uv\). Exactly four matchings have the marked
two-odd-cycle property there. Each has four sign choices up to reversal.
None gives zero deficit. Even changing the signs of one positive and
one negative vertex never suffices. Nevertheless all four matchings
can be repaired by one alternating cycle through \(e\), with either
turn specified at either one endpoint.

## One cycle as a binary code test

For a fixed starting bit \(x\), seek a successful first bit \(z\).
The difference of the corresponding perfect matchings is exactly
\(\delta(x+z)\). It is one cycle in \(H\) precisely when it is a
bond in \(G\), equivalently when **both sides of \(x+z\) are nonempty
and connected**. This says that \(\delta(x+z)\) is a minimal nonzero
word of the cut code under support inclusion. Indeed a disconnected
side gives a proper subcut, and connected sides force every subcut
to be constant on each side. Duality identifies minimal nonempty even
sets with simple cycles.

To use the marked edge require \(z_u\ne z_v\). In one chosen incident
face \(uvt\), specifying which of its other edges enters the new
matching amounts to specifying whether \(x+z\) agrees at \(u,t\).
This gives two tests per endpoint. No expression for \(z\) in the
original trapped span is required.

**Lemma (Prescribing a turn).**
For the universal single-cycle question on sphere triangulations with
a marked edge joining the only two odd cycles, allowing a prescribed
turn at one endpoint is equivalent to leaving the turn free.

**Proof.**
Glue two copies of \(G\) along the face \(uvt\), deleting its open
interior on each side and interchanging \(u,v\) in the identification.
The bit agrees across the seam. In the dual the two copies of the
exceptional odd cycle that used this face are opened at that vertex
and spliced together along the other two seam edges. They form one
even cycle. The two copies of the other odd cycle survive, joined by
the matching edge dual to \(uv\).

Apply the free-turn assertion to this new graph. The corrected bit
separates \(u,v\) and restricts to a successful bit on each copy.
Both sides of the difference bit stay connected on restriction.
Any excursion through the other copy can be shortened across the seam
triangle, which is a clique. Both sides still meet the marked edge.
Thus each restriction is a single-cycle repair. In the original names
the two turns are opposite, since the gluing exchanged \(u,v\).
The converse is immediate. \(\square\)

This argument concerns the universal assertion. Gluing creates a
separating triangle, so the equivalence does not automatically hold
within a class excluding such triangles.

**Theorem (One cycle on the trapped examples).**
Take the six classes of [the cut calculation](KEMPE_CUTS.md), the
two classes at orders 237 and 307 in [the span obstruction](KEMPE_SPAN.md),
and their following continuations.

* Use the indicated disk replacements at orders \(81+6k\).
* Stack repeatedly in faces of the deletion starting at 237.
* At 307 and thereafter split local vertex 6 between 7 and 10
  in the last icosahedral patch as in the span obstruction.

In each case take **any one** of the three coordinates from **any**
class member and either value at vertex 0 giving no constant facial triangle.
For **either** equal-bit edge incident with 0, the complementary cycles
have precisely two odd members joined by that edge in the dual.
There is an alternating cycle through that edge whose exchange leaves
only even cycles. One can prescribe either turn at either one chosen
endpoint.

**Proof.**
The rim uses four colours, one twice. The bit at 0 must match the two
singleton colours of one bit, since an independent set in a pentagon
has size at most two. Giving 0 the colour of the chosen neighbour
leaves exactly the marked edge improper. The first part of the proof
of the reduction applies. The two exceptional endpoints cannot lie
on the same cycle since that would complete a first cut from the
trapped class, contradicting [the common-cut argument](KEMPE_CUTS.md#keeping-one-coordinate).

The [checker](replay/check_kempe_parity.py) gives ordinary two-bit
colourings by their masks. It checks every edge and tries all three
projections of each verified colouring as \(z\), retaining only the
ones for which the bond and prescribed turn tests pass. It generates
each entire class by switches, enumerates the distinct input bits,
checks both lifts and considers both marked edges, both endpoints
and each turn. The counts below include each prescribed turn separately.

| Order | 67 | 81 | 87 | 99 | 137 | 142 | 237 | 307 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Colourings supplied | 6 | 7 | 7 | 14 | 10 | 8 | 32 | 36 |
| Cases covered | 160 | 160 | 160 | 616 | 160 | 160 | 160 | 160 |

For \(81+6k\) the seven full witnesses have the same local type
pattern as the starting class in the [disk proof](KEMPE_CUTS.md#why-the-count-persists).
They therefore lift to full colourings at every step. It remains to
check the bond. The difference \(x+z\) lifts by the same linear rule
(2) there. On types \(P,Q,V,Y\) its bits sum to zero, with the bit
at \(u\) kept separately. For each of the two boundary words there
are just sixteen possibilities. The checker verifies for each that
the connected components of either bit meet the boundary and give
identical boundary partitions before and after the change. This
includes differences constant on triangles. Exterior connectivity
and the selected turn are therefore preserved.

For stacking, the new difference bit is the sum of the three corner
bits, so agrees with some corner and preserves both connected sides.
For the icosahedral step the checker uses only projections \(z\)
nonconstant at local \(7,6,10\), globally \(302,301,305\) for the
first step. Thus the split lemma lifts both first bits and preserves
success of \(z\). If the old triple is
\((U,P,Y)\) in bits, the new one is \((U,U+P+Y,Y)\).
This is again nonconstant. For the difference bit, if the three bits
are constant the patch is connected in that bit and its old corners
were already connected. Otherwise the two type pairs give the old
connections by the split lemma. All members of the new class arise by
lifting. The changed patches avoid the rim faces, completing the
induction. \(\square\)

## What would finish a direct proof

It suffices to find a repair in the marked situation of the reduction
for **some** contraction and starting colouring at each inductive step.
A stronger target asks for a single alternating cycle through the
marked edge, with no turn prescribed, for every such matching.
[Gawrychowski and Wasylkiewicz, Lemma 2](https://drops.dagstuhl.de/storage/00lipics/lipics-vol308-esa2024/LIPIcs.ESA.2024.59/LIPIcs.ESA.2024.59.pdf#page=6)
give an alternating cycle through any specified edge for a perfect
matching of a bridgeless cubic multigraph. Their conclusion does not
control the parity after the exchange. The [disk construction](KEMPE_EXCHANGE.md)
rules out this stronger target. It also rules out replacing one cycle
by a bounded number of disjoint exchanges from the same start.

A least-order planar counterexample could be completed to a
simple triangulation. Contracting any edge and simplifying yields a
smaller planar graph, hence a starting colouring. A repair for even
one such start would give an even complementary factor and therefore
a colouring, a contradiction.
This reduction uses no configuration list. Restricting the resulting
colouring to any degree-five deletion would also supply a class with
a successful first cut of length one.

A more focused sufficient assertion remains open here. Use only the
[small-degree and separator arguments](KEMPE_RINGS.md#choosing-the-class-at-a-degree-five-vertex)
in the induction, stopping before the structural theorem. They leave
a simple sphere triangulation of minimum degree five with no separating
triangle or quadrilateral and no five-cycle with at least two vertices
on each open side. Euler's formula gives a degree-five vertex \(v\).

Take a proper colouring of the smaller graph \(G-v\). If its rim
uses at most three colours, extend immediately. Otherwise one colour
occurs twice and three occur once. Write the cyclic rim as \(A,B,A,C,D\).
For any partition into two pairs, one bit occurs three times, so two consecutive
rim vertices have that bit. The centre must take the other bit.
The pair \(C,D\) is adjacent and therefore impossible as the centre's
pair. The two remaining options \(B,C\) and \(B,D\) both give
nonconstant faces. For either equal-bit spoke give
\(v\) the full colour of its other end. This leaves just that spoke
improper. By the marked-edge proof, if the first bit fails then
**both** spokes join the same two odd cycles in the dual.

Thus it would suffice to prove, for every such rim colouring on this
restricted class, that one of the two bits succeeds already
or admits a single alternating repair through one of its two
equal-bit spokes. This allows a choice of bit and edge. It requires
no prescribed turn. A proof would complete the induction and give the
class on a degree-five deletion by restriction as above. The
counterexamples have separating quadrilaterals. They do not decide
this question. The [degree-five argument](KEMPE_FIVE.md) proves it
for particular neighbourhoods and for deletions built with boundary
length at most seven. Its separate census reaches order 24.
Even a method that first changes the deletion colouring
could suffice for the original induction.

One possible shortcut would invoke normality of the cut polytope or
the general planar edge-colouring theorem. In
[Jiang, Ma and Shi, §3.1](https://arxiv.org/pdf/2612.43924#page=5)
Lemma 3.1 takes the cases through degree seven as inputs, including
the cubic case at issue here. Neither their Theorem 1.1 nor its
Corollary 1.2 via that proof supplies a catalogue-free base case.

## Replay

    python3 -B research/combinatorics/replay/check_kempe_parity.py

CPython 3.12.3, standard library. The checker uses the previously
stored graphs and deterministic class constructions. The original
six inputs are [Righi's version 2 data](https://github.com/righi/kempe-degree-five/tree/v2).
At 237 and 307 a SAT search (python-sat 1.9.dev28 with CaDiCaL 1.9.5) supplied
candidate full colourings,
rejecting disconnected difference sides by requiring a connection
across the boundary of each separated component. Only the displayed
witnesses are needed for the proof. No negative conclusion depends on
solver failure. For Tilley's example the checker recursively pairs
the first remaining dual vertex with each available neighbour. It
lists all alternating signings of every even complement by component
flips and compares them with all phase choices at the four starts.
The checks and proofs are internal. No priority claim is made.
