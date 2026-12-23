# Four binary readings decide whether any split works

A Berge–Fulkerson cover consists of six perfect matchings using
every edge twice. Suppose the graph is given, but instead of the six
matchings we see a fixed list of binary sums of their complements,
as edge sets. How much of the passage to a five-cycle cover can
we recover?

Four suitably chosen sums determine all ten split tests and the
number of witnesses for each. No three fixed sums even decide
whether **some** split passes. This remains true with the full graph
and an arbitrarily large prescribed radius of locally named matching
data. The lower bound concerns fixed linear observations. It makes
no claim about adaptive queries.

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
enabled. Only the census uses this enumeration. The necessity proof
uses the finite period certificates of the four-ring construction.
