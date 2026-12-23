# Four binary readings decide whether any split works

A Berge–Fulkerson cover consists of six perfect matchings using
every edge twice. Suppose the graph is given, but instead of the six
matchings we can ask for binary sums of their complements,
as edge sets. How much of the passage to a five-cycle cover can
we recover?

Four suitably chosen sums determine all ten split tests and the
number of witnesses for each. Three sums cannot decide whether
**some** split passes, even if a deterministic algorithm can choose
each sum after seeing all earlier answers. The graph itself is given,
together with every ball of any prescribed radius, with a separate
choice of matching names on each ball.

## The exact criterion

Let \(m_1,\ldots,m_6\) be the matching complements on a finite
connected loopless cubic graph. Each edge carries the pair of its
two matching slots. A split is an unordered partition \(I\mid I^c\)
into triples. A witness is an even subgraph with value zero on pairs
in \(I\), one on pairs in \(I^c\), and either value on crossing pairs.
The [split construction](HECKE_BERGE_FULKERSON.md#one-additional-class)
then gives a five-cycle double cover. Count witnesses for one
orientation of the split. Either orientation gives the same number.

Fix columns \(v_i\in\mathbf F_2^d\), where coordinate \(j\) indicates
which \(m_i\) enter sum \(j\). On an edge labelled \(i\ell\), adding
the known constant \(\sum_i v_i\) to the observed vector gives
\[
                          v_i+v_\ell .
\]
Thus the same question applies to the perfect matchings themselves.
Let \(\Gamma\) consist of slot permutations \(\pi\) preserving every
observed pair sum. Equivalently,
\[
                 v_{\pi(i)}=v_i+t\qquad\text{for all }i
\]
for a single vector \(t\), since the differences agree on every pair.
Call a test recoverable if its answer is determined on every graph
by the observations of any given cover.

**Theorem (Linear readings and the slot stabiliser).**
For a specified split the following conditions are equivalent.

1. Every element of \(\Gamma\) preserves the split as an unordered
   partition.
2. At a single vertex the three observed edge values determine whether
   all three incident pairs cross the split, for every possible star.
3. The exact witness count is recoverable.
4. Passage or failure is recoverable.

If condition 1 fails, one can arrange two covers of the same snark,
with equal readings on every edge, passing just that split and no
split respectively. They even agree on every induced radius-\(h\)
ball up to a separate slot permutation per ball, for any prescribed
\(h\). The graph may be chosen independently of the readings and
split for fixed \(h\).

### Why an edge ambiguity need not be a star ambiguity

Assume 1. Equal columns must lie on the same shore since their
transposition belongs to \(\Gamma\). Group equal columns into
classes. Compare two stars giving the same observations. Suppose
all three pairs cross in the first star but only one crosses in the
second. These are the only possible crossing counts by parity.

On each of the two edges that change crossing status the old and
new pairs use **four distinct column classes**. Indeed a shared class
would force equal opposite columns by cancellation. A repeated class
within one pair would give zero and force a repeated class in the
other pair too, precluding a crossing. Thus each change gives a
four-set of distinct column values of sum zero. It has an odd number
on each shore.

If the two four-sets agree, consider the third edge. It crosses
in both stars. On the first two edges each class of the four-set
occurs twice across both stars, once for each change. To see why the
third pair agrees in classes, add the two changes as parity
vectors on the classes. The sum is zero. The total class
multiplicities in each star are fixed, and the third pair has two
distinct classes, so its parity vector determines its classes.
Consequently the first two pairs of the first star use the four
classes once each. Both cross, contradicting the odd shore count.

Otherwise the four-sets meet in exactly two classes. They meet in
at least two since there are at most six classes, and three would
force the fourth by the zero sums. All six columns are distinct.
The intersection and the two differences are three pairs with
the same column sum. Swapping both slots in each pair simultaneously
therefore belongs to \(\Gamma\). It cannot preserve a shore of odd
size, so it must exchange shores. Then each pair crosses and each
four-set contains exactly two slots of either shore, again a
contradiction. This proves 2.

### Recovering the count

Let \(U\) be the vertices with three crossing pairs. In the graph
of crossing edges all other vertices have degree one. Removing the
leaves leaves exactly the induced graph \(G[U]\), and components
disappearing entirely are single edges. Each component of the
crossing graph has an even number of vertices by the handshaking
lemma. Thus the parity of its leaf count is the parity of its
number of vertices in \(U\).

By the [leaf criterion](HECKE_BERGE_FULKERSON.md#one-additional-class),
equivalently the fixed-flow test of
[Hušek and Šámal, Theorem 3.16](https://arxiv.org/pdf/2607.24724#page=12),
the answer is
\[
 \#W_I =
 \begin{cases}
 0 & \text{if some component of }G[U]\text{ has odd order},\\
 2^{\,|E(G[U])|-|U|+c(G[U])} & \text{otherwise}.
 \end{cases}
\]
Here \(c\) counts components, with \(c(\varnothing)=0\).
Indeed the crossing edges must realise the leaf boundary, and
removing pendant edges preserves cycle dimension. This proves
\(2\Rightarrow3\Rightarrow4\).

### A counterexample to recovery that changes the total count

If condition 1 fails we may choose a permutation moving the split
which is either a transposition or a product of three disjoint
transpositions. Use a transposition of equal slots across shores
if possible. Otherwise all equal-column classes lie within shores.
A permutation moving the split must translate by a nonzero \(t\).
Match the slots of value \(x\) bijectively to those of value
\(x+t\) for each orbit of values, and swap the matched slots.
The classes have equal sizes and the new permutation has the same
effect on the shores.

Use two identical copies of the
[four-ring construction](HECKE_SPLIT_UNIVERSAL.md#four-rings-and-their-joins)
passing just the selected split. Add two more selected spacers to
the closing gap of the central ring of each copy, with at least
\(s=\lceil 2h/3\rceil\) untouched spacers on either side of each
new site before any other selected site or period. Join the copies as
in that construction by deleting
one edge from each extra selected spacer and using four new edges.
Fix the same spacer label for all four deleted edges in the template.
The geometry and separation arguments apply to this larger tree
of rings. By globally naming the slots in the template, arrange
that its central spacer partition consists of the three transpositions
or contains the single transposition. The ten independent switches
still allow the chosen singleton success set in this naming.

Now apply the chosen permutation to one copy only. It fixes the
three spacer pairs individually, hence also the four joining labels.
The readings on the entire graph stay unchanged. Every radius-\(h\)
ball meeting both copies across the splice sees only fixed spacer
labels on the far side, by the spacing rule. Thus the two covers
also agree locally up to renaming.

In both configurations the passing set is the intersection of the
two passing sets of the copies. All negative tests are witnessed
inside uninterrupted chains, and positive tests glue using the
independent cycle changes in the selected spacers. The intersection
changes from a singleton to the empty set. This proves necessity
even for the question whether any test passes. On this family the
[exhaustion argument](HECKE_SPLIT_UNIVERSAL.md#why-the-split-tests-are-exhaustive-here)
also makes it a change in the existence of a retained full-support
three-space. Neither question asks whether the underlying graph
has a five-cycle double cover independent of the chosen six matchings.

## How many readings are necessary?

**Corollary (Four fixed binary sums are optimal).**
The minimum number of fixed binary sums deciding whether any
split passes is four. Four also suffice to recover all ten counts.
With four independent sums, all ten counts are recoverable exactly
when the six columns are distinct.

**Proof.**
The action on the ten splits is faithful. For each pair of slots
the set of splits separating it identifies the pair. In fact one
can put the first pair on one shore while separating any other
specified pair. Hence all splits are fixed exactly for a trivial
stabiliser.

With three bits, either two columns agree or six distinct columns
omit two points of the binary cube. Translation by the sum of
the omitted points preserves the six present. Either way a
nonidentity permutation preserves the readings. The theorem supplies
the counterexample. With four independent sums the columns affinely
span the binary four-space, where independence is measured on the
even six-bit space. A nonzero translation preserving six distinct
columns would arrange them in three parallel pairs. These lie in
affine dimension at most three. Thus distinct columns suffice.

For a concrete example take
\[
           0,\ e_1,\ e_2,\ e_1+e_2,\ e_3,\ e_4 .
\]
This choice has colliding edge values, for example on pairs 12
and 34. Even the whole graph need not resolve all labels. In a
proper three-edge-colouring use the pairs 12, 34 and 56 as colour
classes. Exchanging 12 and 34 on an alternating circuit preserves
the readings. On the cube use the three coordinate directions and
switch just one of the two opposite faces in directions 1 and 2.
The two faces then have different assignments, so no global
permutation accounts for the change. All ten counts are nevertheless
determined.

## Choosing later sums after seeing earlier answers

One might use a first reading to locate a promising split, then
choose two further readings specifically for it. Even deciding
whether any split passes still needs four queries.

**Theorem (Optimal adaptive query complexity).**
For every \(h\ge1\) there is one cyclically four-edge-connected
snark on which no deterministic algorithm with three adaptive binary
queries decides whether some split passes. Each query may ask for
an arbitrary binary sum of the six matching complements and receives
the entire edge vector. The algorithm may know the graph, all vertex
names and every radius-\(h\) ball with locally named matchings.
There are two covers giving identical answers along its run, one
passing exactly one split and the other none. Four nonadaptive
queries suffice on every graph.

### Preparing the graph before the queries

Use a central copy and fifteen satellite copies of the
[restricted exchange construction](HECKE_SPLIT_UNIVERSAL.md#which-matchings-have-to-move).
In each copy the initial cover passes every split. There is one
private switch for each pair \((I,p)\) with \(p\) crossing \(I\).
It interchanges the slots of \(p\) on one period and adds exactly
\(I\) to the failure set. Failure sets combine by union.

Index the satellites by the fifteen partitions of the slots into
pairs. In satellite \(P\), globally name the slots so that one
ring has spacer partition \(P\). Attach this ring to a central
ring sharing one of its pairs. Such a ring exists since the central
construction uses every pair. Use the same four-edge splice as
in the restricted construction, with fresh selected spacers in the closing gaps. Separate
the new sites from each other, other sites and periods by at least
\(\lceil 2h/3\rceil\) untouched spacers. All choices of labels
and attachments so far are fixed independently of the algorithm.
The graph of rings remains a tree. The splice proof therefore
gives the stated geometry, and the global failure set is the union
of the failure sets of the copies.

In addition to the private switches we can interchange all three
pairs of \(P\) simultaneously throughout satellite \(P\). This
leaves its attachment labels fixed and permutes its failure set.
Every ball meeting both sides sees only fixed spacer labels on
the satellite side. All private switches and all these satellite
permutations preserve the initial observations. A satellite
permutation is used only as a last change to an already specified
cover.

### Keeping the first answer

After a query, give each slot its coefficient bit. If the two
bit classes have size three each, forbid their split on the central
copy, using just one private switch. Otherwise change nothing.
Return the first edge vector of that cover. Denote the set of
failures so far by \(F_0\), of size at most one.

Every split outside \(F_0\) can still be forbidden separately on
**any** copy while preserving this answer. Indeed it separates a
pair of equal first bits. Otherwise both shores would be unions of
bit classes, possible only for the split in \(F_0\). Use that
pair's private switch. This freedom is available simultaneously
for all the remaining splits.

### Preparing for any third query

The algorithm specifies the second query. The slots now have
two-bit prefixes. Before returning its answer, make a list of
permutations such that whatever the third query, at least one
listed permutation will preserve the three readings on its region.

* If a prefix occurs at least three times, list the three pairwise
  transpositions on three such slots. Two of their last bits agree.
* Otherwise the nonempty cell sizes are \(2,2,2\) or \(2,2,1,1\).
  List each within-cell transposition. One works unless all final
  columns are distinct. For that eventuality add the following
  permutations to the list.
* For \(2,2,2\) add the simultaneous swap of all three pairs.
  On distinct columns it translates by the last coordinate vector.
* For \(2,2,1,1\) add the two ways of pairing the two double
  cells bijectively and swapping the singleton slots. When the
  columns are distinct, translation by the sum of the two singleton
  columns interchanges them and exchanges the two double cells.
  Indeed the sum of all four prefixes is zero, and each double
  cell has both final bits. One of the two listed permutations
  effects exactly this translation.

The list has at most four members. Assign to each a different split
outside \(F_0\) moved by it. This is possible greedily. A transposition
moves the six splits separating its two slots. A product of three
disjoint transpositions fixes exactly its four transverse splits
and moves the other six.

Choose the following cover **before** answering the second query.
For a listed transposition forbid its assigned split only on the
central copy, using that very transposition's private switch. For a
listed triple of swaps forbid its assigned split only on the
corresponding satellite, using a private switch preserving the
first answer. These satellites are distinct. Forbid all remaining
splits only on the central copy, using the freedom after the first
answer and keeping \(F_0\) as it was. Every split now fails in
exactly one copy. Return the second edge vector of this cover.

### Two covers with the same transcript

Give the third answer on the same all-failing cover. Take a listed
permutation preserving the three readings as above. If it is a
transposition, undo its private switch. If it is a triple of swaps,
apply it throughout its satellite. Translation preserves pair sums,
so the entire transcript is unchanged. The satellite had just
one failure and moves it to a split already forbidden elsewhere.
In either case exactly the assigned split now passes. All choices
of queries are the same in both runs by determinism. Algorithms
stopping early can be padded with zero queries.

The proof uses the earlier private-switch certificates. The short
case analysis concerns coefficient bits and puts no restriction
on how the algorithm processes the returned edge sets.

As a consistency check the replay below runs through all
\(32^3=32{,}768\) triples of queries modulo complementation. Every
edge belongs to four matching complements, so a query and its
complement agree. For each two-query prefix the checker assigns the
private splits once, then checks every third query against the list
on all fifteen possible edge labels.

## All dimensions

**Proposition (Census of fixed linear observations).**
The table counts kernels of measurements on the even six-bit space
by their rank of observation and number of recoverable splits.
The number of readings is counted modulo linear dependence there.

| Rank | 0 splits | 1 | 2 | 4 | 10 |
|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 0 | 0 | 0 | 0 |
| 1 | 21 | 10 | 0 | 0 | 0 |
| 2 | 30 | 80 | 45 | 0 | 0 |
| 3 | 0 | 20 | 45 | 90 | 0 |
| 4 | 0 | 0 | 0 | 15 | 16 |
| 5 | 0 | 0 | 0 | 0 | 1 |

**Proof and replay.**
The [checker](hecke-slice-profiles/replay/check_split_readings.py)
starts with the zero space and adjoins each possible nonmember of
even weight, deduplicating the resulting spans until dimension five.
Every subspace occurs by following any basis. For each of the 374
kernels, label a pair by its coset. The checker enumerates all
720 slot permutations and all 90 ordered stars. For each split
it separately tests stabiliser invariance and disjointness of the
observations of the two kinds of stars. These agree throughout.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_split_readings.py
~~~

Run from the repository root with Python 3.10 or later and assertions
enabled. The census uses the enumeration. The adaptive argument above
is a proof for arbitrary deterministic choices. Both lower bounds
use the finite period certificates of the ring constructions.
