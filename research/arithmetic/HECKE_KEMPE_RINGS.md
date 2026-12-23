# Two boundary intervals suffice on Steinberger's configurations

The degree-five question in [Three binary cuts escape a Kempe class](HECKE_KEMPE_CUTS.md)
has two quantifiers. If we may **choose** the class, the construction
below proves the requested existence for all orders. It uses Steinberger's
unavoidability theorem and a separate calculation with binary cuts. It
does not invoke the Four Colour Theorem as a premise. It is a variation
of the classical proof by reducible configurations. The calculation
gives a specific bound on the boundary changes within that proof.

If we must **keep a prescribed class** of the graph with just the
degree-five vertex removed, the question remains open here. The reason
for the distinction can already be seen in a small check. For a single
pentagon with one central vertex, five boundary states survive the
reduction test forever. For each of the 2,822 larger configurations,
none do. A reduction can temporarily delete a different set of vertices.

## The boundary operation

Represent the four colours by two binary vertex bits \((x,y)\). On each
edge at least one bit must change. We regard a bit up to complementation
as a cut. A Kempe change interchanges two colours on one connected
component of the subgraph induced by those colours. A Kempe class means
an orbit under these changes, up to permutations of colours.

Fix \(x\) on a properly coloured plane graph \(H\). Write \(F_x\) for the
spanning graph keeping edges with equal \(x\) at their ends. The bit
\(y\) alternates on each component of \(F_x\). Complementing it on any
collection of these components is a sequence of Kempe changes, all
keeping \(x\) fixed. We count such a simultaneous choice as one round.
At the next round we can choose any of the three coordinates \(x,y,x+y\)
to keep, since the four colours may be relabelled by any affine
permutation of the binary plane.

Consider a facial walk of length \(r\) on \(H\), read on an abstract
cycle \(R\) of positions. Vertices of \(H\) may occur repeatedly.
A **state** is a proper colouring of \(R\) modulo colour permutation.
Let \(T\) be the set of edges of \(R\) on which \(x\) changes.
An interval between two such edges consists of the positions strictly
between their midpoints going round the cycle in either direction.
The two choices differ by the whole cycle.

A round with budget \(b\) changes \(y\) on the symmetric difference
of at most \(b\) intervals on the boundary. It can change \(y\) far
from the boundary in the exterior graph. In particular with two
intervals the new second bit is the sum of at most three cuts in
the current exterior class. Indeed, if the two individual flips give
\(y_1,y_2\), the joint flip gives \(y+y_1+y_2\). This is in addition
to the fact that the joint flip itself stays in the class. The
restriction to two intervals is substantive because we prescribe how
the three bits differ on the ring.

**Lemma (Intervals available in an exterior).**
For any chosen first bit with \(T\ne\varnothing\), the positions of
\(T\) have a noncrossing perfect matching such that every subset of
matched pairs can be flipped simultaneously. A pair flip complements
the second bit on the corresponding boundary interval and is realized
by complementing whole components of \(F_x\).

**Proof.**
The maximal runs of constant \(x\) alternate in bit and each belongs
to one component of \(F_x\). The partition of the runs by component
is noncrossing. To see this even for a repeated facial vertex, draw
a simple curve just inside the face following its boundary, with a
separate contact for each occurrence. Join each contact by a short
spoke to the actual vertex. Distinct components occupy disjoint
connected sets on the other side of the curve and cannot connect
alternating contacts. For a disconnected exterior one needs just the
component containing the walk.

There is a singleton run in this partition. Otherwise choose a
shortest cyclic gap between successive members of one block.
They cannot be adjacent since bits alternate. A block meeting the
open gap is entirely inside it, forcing a singleton or a shorter gap.
Pair the two transition edges bounding the singleton and remove them
from the cyclic list. Merge the two neighbouring runs of equal bit,
joining their blocks if necessary. This coarsening is noncrossing,
since the two runs are now adjacent and can be joined along the
boundary. Stop with the last pair if only two transitions remain.

Apply the same procedure recursively. Upon undoing a step, put the
removed singleton on the side of each later pair that contains the
merged run. Thus each matched pair separates unions of entire original
blocks. The pairs are noncrossing because each pair removed is adjacent
in the remaining list. Complement the corresponding components, taking
symmetric differences for several pairs. This also proves that repeated
occurrences of a vertex always receive the same bit. \(\square\)

## A finite game on a ring

Fix a triangulated disk \(S\) with boundary \(R\). Give rank zero to
states which extend to \(S\). In the next synchronous round give rank
\(h+1\) to each unranked state for which one can choose a first cut
with nonempty transition set such that

* for **every** noncrossing perfect matching of those transitions,
* **some** choice of at most \(b\) pairs leads to a state of rank at
  most \(h\).

The matching may depend on the exterior. The choice of pairs may depend
on the matching. If \(T\) is empty all positions are in one component
of \(F_x\) and this choice of bit gives no new state. The rules are
unchanged by any naming of the four colours.

A state of rank \(h\) can be filled from **any** realization on the
exterior in at most \(h\) rounds, keeping the exterior Kempe class.
Use the lemma to supply a matching, then descend in rank. At rank zero
relabel the disk colouring to agree at every position. Repeated vertices
cause no problem since the actual boundary values are preserved.
The number of rounds is for this game and does not count individual
connected-component interchanges.

**Theorem (Two intervals on 2,822 rings).**
For every free completion in Steinberger's \(U_{2822}\), every state
has finite rank with budget two. The maximum rank over all these
games is 29. Budget one leaves 5,640 unranked states on configuration
97. Consequently two is the least uniform budget in this game. The
failure with one interval is a statement about the universal matching
test. It does not construct an exterior realizing a losing strategy.

The following table gives the exact certificate counts. The last column
names the first configuration attaining the maximum for that row.

| Ring length | Disks | States per disk | Maximum rank | First ID |
|---:|---:|---:|---:|---:|
| 6 | 1 | 31 | 5 | 1 |
| 7 | 1 | 91 | 6 | 2 |
| 8 | 5 | 274 | 7 | 3 |
| 9 | 15 | 820 | 9 | 6 |
| 10 | 58 | 2,461 | 11 | 271 |
| 11 | 184 | 7,381 | 12 | 1,774 |
| 12 | 473 | 22,144 | 18 | 144 |
| 13 | 740 | 66,430 | 21 | 1,859 |
| 14 | 745 | 199,291 | 23 | 2,045 |
| 15 | 439 | 597,871 | 28 | 695 |
| 16 | 161 | 1,793,614 | 29 | 2,527 |

## Proof by a cut calculation

The [C++ checker](hecke-slice-profiles/replay/check_kempe_rings.cpp)
uses the following finite enumeration. The data are the graphs of the
free completions with their cyclic orders on the ring. They include
earlier counts of extending states only as cross-checks. The computation
uses no supplied reducibility flags or lists of favourable moves.

**States.** Take differences around \(R\). Each edge is labelled by
one of \(10,01,11\). The labels sum to zero. Conversely such a word
integrates to a colouring, uniquely up to translation. The remaining
linear changes of coordinates permute the three labels freely.
Encode their three disjoint position masks in increasing integer order
\(u<v<w\), allowing a tie of two empty masks. With
\(f(m)=\sum_{j\in m}3^j\), the key is \(2f(u)+f(v)\).
The ternary digits recover the masks, so equality of keys is exactly
equivalence of states. There are \((3^r-3)/24\) states for odd \(r\)
and \((3^r+15)/24\) for even \(r\). Indeed the adjacency matrix of the
loopless complete graph on four colours has eigenvalues \(3,-1,-1,-1\),
so its \(r\)-th power has trace \(3^r+3(-1)^r\). Orbits have size 24
except for the one two-colour orbit of size 12 for even \(r\).

**Rank zero.** Enumerate pairs of vertex bits on \(S\) in a fixed order
of vertices, giving each vertex one of the pairs absent on already
coloured neighbours. Introduce unused colours in order of first use
to quotient out permutations. Record exactly the resulting ring keys.
There are 71,865,413 rank-zero entries among 760,855,964 disk-state
pairs. The checker compares the number for each disk with its recorded
count.

**Keeping one bit.** Loop over all nonempty even transition sets
\(T\) on the ring. Put \(|T|=2m\). Outside \(T\), the difference
of \(y\) is forced to be one. On \(T\) the last difference may be
set to zero by replacing \(y\) by \(y+x\). Parity then fixes the
penultimate difference. The remaining \(2m-2\) binary entries index a
table with \(2^{2m-2}\) rows. These tables enumerate every choice of
first cut and compatible second bit modulo the indicated renaming.
Each row maps to the global state key above. A two-colour state can
have repeated coordinate choices, which require only one table entry.

**Matching classes.** Generate each noncrossing matching recursively by
pairing the first available transition with a later transition leaving
an even number of available points between them, excluding crossings
with previous pairs. The counts for \(m=1,\ldots,8\) are
\(1,2,5,14,42,132,429,1430\).
A pair flip changes the difference of \(y\) exactly on the two paired
edges. For a fixed matching the \(m\) pair masks are disjoint, and the
sum of all of them is the mask of \(T\), which acts trivially after
normalization. Omitting the pair touching the last transition gives a
basis of the flip space. Projection to the stored \(2m-2\) entries
loses no vector in this basis span because the omitted penultimate
entry is determined by parity.

Each matching therefore partitions the table into orbits of size
\(2^{m-1}\). In the order of the binary coefficients on this basis,
positions \(i,j\) cost exactly
\[
  \min(k,m-k), \qquad k=\operatorname{wt}(i\mathbin{\mathrm{xor}}j).
\]
The two costs are the two complementary choices of pairs. For each
position keep the mask of positions within budget, at most 128 bits.
This is the extra restriction compared with allowing an arbitrary
subset of pairs.

**Descent.** For each row and matching there is one obligation, to
reach a ranked position within budget. For every newly ranked position
mark all obligations it meets in its matching classes. Each obligation
is discharged only once. The count of outstanding obligations for a
row starts at the Catalan number for \(m\). Reaching zero assigns
the next rank to its global state if still unranked. During pass \(h\)
only positions of rank exactly \(h\) are processed, so all obligations
from earlier passes remain satisfied and processing order within the
pass is immaterial. This implements the two quantifiers exactly.
A pass making no progress is a fixed point. The table records the
terminal ranks. \(\square\)

## The structural input

We import the following graph statement from John Steinberger,
[An unavoidable set of D-reducible configurations](https://arxiv.org/pdf/0905.0043v3),
Definitions 2.1, 2.5 and 3.3, the discussion following Definition 3.3,
Lemmas 4.1–4.3 and equation (5).

* A simple sphere triangulation of minimum degree at least five
  with no separating triangle or separating quadrilateral and no
  five-cycle having at least two vertices on each open side contains
  a configuration from \(U_{2822}\). In these statements a separating
  cycle has vertices on both open sides.
* The configuration occurs as an induced embedded interior with
  the prescribed degrees. Removing its vertices exposes a facial walk
  of the remaining graph, obtained from the free ring by allowing
  identifications. A filling of the free completion with the values
  on this walk gives a filling in the original graph.

The first assertion is the discharging part of the proof. The total
final charge in (5) is 12, so some cartwheel has positive charge.
Lemma 4.3 supplies the configuration there and Lemmas 4.1 and 4.2
transfer the statement to the triangulation. We use this published
structural result, including its computational input, without rerunning
the discharging scripts. For the second assertion, the triangular
faces inside the configuration stay facial because there is no
separating triangle. Following the outside neighbours in order gives
the free ring with its occurrences mapped to the exposed walk. The
extension check only needs each of these occurrences to receive the
actual colour of its image. This is the reason for allowing repeated
vertices in the interval lemma.

The proof below supplies the colouring argument separately. In
particular, no claim of reducibility from the source is needed for
the rank calculation.

## Choosing the class at a degree-five vertex

**Theorem (Existence with a choice of class).**
Let \(G\) be a finite simple sphere triangulation and \(v\) a
degree-five vertex. There is a Kempe class on \(D=G-v\) supplying
a cut which lifts to a first bit on \(G\) with bipartite equal-bit
graph. In particular at most three cuts suffice. The class can be
chosen without any assumption on a supplied colouring of \(D\).

**Proof.**
The statement with a free choice of class is equivalent, on each
instance, to four-colourability of \(G\). A successful first bit
admits an alternating second bit on the equal-bit components.
Conversely a full colouring restricted to \(D\) gives the class
and one of its first bits. This explains why three cannot be an
optimal bound for the existential question. We construct the full
colouring by the following induction, using the structural input above.

Prove by order that every finite simple planar graph has a covering
pair of cuts, equivalently two vertex bits changing between them on
every edge. Orders up to three are immediate. For larger orders we
can add edges to a simple plane triangulation on the same vertices.
For instance take a maximal simple planar supergraph on the vertex
set. It is connected and has no cut vertex, since otherwise two
consecutive neighbours from different components at a cut vertex could
be joined. Every facial cycle has length three since otherwise two
interleaving diagonals cannot both be present outside the face.
When an auxiliary graph below has parallel edges, retain one edge
per pair. No identification will be used across an existing edge.

At degree at most three remove the vertex and use an unused colour
on reinsertion. At degree four with four different neighbours' colours,
the two paths joining opposite pairs in their respective pairs of
colours cannot both exist. Switching a disconnected pair frees a
colour. We may thus assume minimum degree five.

The small separators are dealt with by Birkhoff's argument, as in
Steinberger's proof of Lemma 2.6. For clarity we give the gluing
steps since these deal with triangulations outside the hypotheses
of the structural result.

* At a separating triangle colour the two closed sides separately
  by induction and permute the names on one side to match.
* At a separating quadrilateral \(abcd\) add the diagonal \(ac\)
  in the empty face of either side, or use it if already present.
  Do the same separately for \(bd\). Each side therefore permits
  four different rim colours or permits both patterns having exactly
  one equal opposite pair. If the two sides have no common pattern
  then one permits four different colours and the other both
  single-equality patterns. The degree-four switching argument on
  the former side gives a common pattern.
* At a five-cycle with at least two vertices on each open side, assume
  the smaller separations are absent. A chord would split one side
  into a triangle and quadrilateral, one of which has vertices on
  its open side, giving a smaller separation. Thus there are no chords.

  Denote the patterns \(01012\) and \(01023\) by \(P_0,Q_0\),
  respectively, and their right rotations by \(P_i,Q_i\) for indices
  modulo five. These are all the proper patterns up to colour names.
  Write \(P_i\) or \(Q_i\) as a predicate meaning the pattern occurs
  on a particular side. Each side admits some \(P_i\), by adding a
  vertex adjacent to the ring on the empty side and using induction.
  This graph is smaller because at least two vertices were omitted.
  Two further implications hold on each side.
  \[
    P_i \land \neg P_{i+1}\ \Longrightarrow\ Q_i,\qquad
    \neg P_i \land \neg Q_i\ \Longrightarrow\ P_{i-1}.
  \]
  For the first take \(i=0\). If the two zeros are disconnected in
  colours \(0,2\), switching at the second gives \(01212\), of type
  \(P_1\). Otherwise the two ones are disconnected in colours \(1,3\)
  by planarity and switching at the second gives \(01032\), of type
  \(Q_0\). For the second, identify positions zero and two across the
  empty face, with no loop since there is no chord. By induction the
  side admits one of \(P_0,Q_0,P_4\), the three patterns equating
  these positions. Rotate for other indices.

  If there were no common pattern, choose \(P_i\) present and
  \(P_{i+1}\) absent on one side. This is possible since the other
  side admits a \(P\). The first implication gives \(Q_i\) there.
  Hence the opposite side lacks both \(P_i,Q_i\), forcing
  \(P_{i-1}\) there. Repeat with the sides interchanged. After five
  steps the opposite side has \(P_i\), a contradiction.

In the remaining triangulation the structural theorem gives a disk
from the table. Remove its interior and colour the smaller exterior
by induction. From this very colouring descend in rank at most 29
times and fill the disk. Each step retains a first bit on the
exterior and combines at most three second cuts there. This finishes
the induction. Restrict its output to \(G-v\) to obtain the asserted
class and cut. \(\square\)

## What is still missing at a prescribed class

The rank descent works for **every** exterior colouring at a listed
configuration. Its exterior need not be \(G-v\). When \(v\) is among
the interior vertices of an occurrence, a supplied colouring of
\(G-v\) restricts to a valid start on that exterior. Even here, after
the round sequence and the filling there is no guarantee of retaining
a three-term expression relative to the original class on \(G-v\).
If \(v\) lies elsewhere, even the initial exterior can include \(v\).

For a single deleted degree-five vertex with only its pentagonal ring
as interface, the rank-zero states are the five \(P_i\). All five
\(Q_i\) remain at the fixed point even with unrestricted subsets of
matched pairs. There are at most four transitions per bit on this
ring, so budget two already includes all subsets. This rules out
a proof by that boundary game alone. It does not rule out using
relationships among *different* colourings of the deletion, as in
[the consecutive short cuts theorem](HECKE_KEMPE_WINDING.md).

The remaining direct question is whether every trapped class \(K\)
on \(G-v\) admits a sum of three of its cuts that extends as a first
bit. The [two-cut lower bound](HECKE_KEMPE_CUTS.md) applies to that
question. The present proof neither establishes nor refutes it.
A proof avoiding the configuration catalogue would also be a separate
advance. There is no arithmetic hypothesis in the argument here.

## Data, comparison and replay

The ring and consistency method is classical. Steinberger's Sections
2–4 give the small-separator proof, the consistency test and the
structural theorem. See also Inoue, Kawarabayashi, Miyashita, Mohar,
Thomassen and Thorup, [The Four Color Theorem with Linearly Many Reducible Configurations and Near-Linear Time Coloring](https://arxiv.org/pdf/2603.24880v4),
Section 2.1, for extension levels and improving Kempe changes.
The rank here counts rounds with a bound on the number of boundary
intervals. A round can use many individual component switches.
No claim of priority or improvement in running time is intended.

The [edge records](hecke-slice-profiles/data/steinberger_rings.txt)
are a compact re-encoding of the adjacency data and rank-zero counts
in [Steinberger's configuration file](https://github.com/danromik/4ct/blob/8f8e25329d5a2adf0c10ea9a06e5881ca1dd5469/configurations/U_2822.conf)
from Dan Romik's mirror. See the [original format description](https://github.com/danromik/4ct/blob/8f8e25329d5a2adf0c10ea9a06e5881ca1dd5469/steinberger-code/README).
Each line has the original ID, the total number of vertices, ring
length, earlier count, and a string of base-36 endpoint pairs, with
zero-based vertices. The first \(r\) vertices form the implicit ring
in increasing order. The string contains every other edge once.
No external program is linked or run by the checkers.

From the root on Ubuntu 24.04 with g++ 13.3 and CPython 3.12.3 run

    base=research/arithmetic/hecke-slice-profiles
    mkdir -p .scratch
    g++ -std=c++20 -Wall -Wextra -O3 -fopenmp "$base/replay/check_kempe_rings.cpp" -o .scratch/check_rings
    OMP_NUM_THREADS=12 .scratch/check_rings < "$base/data/steinberger_rings.txt"
    python3 -B "$base/replay/check_kempe_ring_controls.py"

The C++ checker computes the table and tests the pentagon and the
one-interval obstruction. The [Python control](hecke-slice-profiles/replay/check_kempe_ring_controls.py)
uses vertex-colour words, direct interval switches and recursively
nested matchings. On disk 97 it starts with 6,016 unfilled states
and reaches 5,640 after twelve strict passes with budget one.
With budget two it reaches zero after eleven. It also checks the
pentagon. Passing the original configuration file as its one optional
argument checks the Git blob identifier and regenerates the entire
compact file for comparison. That comparison and both replays were
run internally. Neither checker verifies discharging, independent
review or a formalization.
