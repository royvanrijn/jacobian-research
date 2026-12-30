# Trapped pentagons and joining two coloured disks

There are two ways to get information about simultaneous vanishing
from a disk. We count switches within a trapped class at a pentagon.
We also give a sufficient geometric condition for two arbitrary
Kempe classes to admit a common extension. Both arguments work
without assuming the Four Colour Theorem.

We count proper four-colourings modulo a global permutation. A Kempe
switch exchanges two colours on a component of their induced graph.
An entire permutation is available by such switches. A disk is a
finite simple triangulation of a closed disk with a simple rim.
A class is **trapped** if every colouring in it uses all four rim
colours. In particular no member extends to the cone.

## The parity of the number of components

[Tutte, §§2–5, Theorems II, IV and V](https://homepages.math.uic.edu/~kauffman/Tutte.pdf)
uses the parity of the number of two-colour components on a sphere.
His circuits for a trapped pentagon have lengths divisible by ten
and cannot have length ten. This still leaves, for example, the
number thirty arithmetically possible. We count incidences with
interior components in a whole class, including switches outside
a chosen circuit.

**Theorem (Twenty divides the class size).**
Every trapped Kempe class on a pentagonal disk has size divisible
by twenty. At each of the five rim patterns, the number of colourings
is a multiple of four. Exactly half have an odd total number of
two-colour components.

Write \(k_{ab}\) for the number of components induced by two colours,
and \(J=\sum_{\{a,b\}} k_{ab}\) over all six pairs. On a sphere
triangulation with \(m\) vertices let \(B\) denote one colour class.
Then
\[
        J\equiv m-3-\sum_{x\in B}\deg(x)\pmod 2.              \tag{1}
\]
Indeed the complementary regions of the graph induced by \(A,B\)
correspond to components on \(C,D\). On each triangle, away from
the first subgraph, normalize the barycentric coordinates on \(C,D\)
to have sum one. This retracts the complement onto the second
subgraph. Euler's formula gives
\(k_{ab}-k_{cd}=|A|+|B|-e_{ab}-1\), where \(e_{ab}\) counts edges
between the classes. Sum over the three partners of \(B\) modulo two.

Every member of the trapped class has a unique naming with rim
\(a,b,a,c,d\) in the chosen direction, starting at an appropriate
vertex. Call these positions \(0,\ldots,4\) locally, with apex
at 1. Exactly eight two-colour components meet the rim.

* The \(ab\) and \(cd\) rim vertices are joined by rim edges.
* The \(bc\) vertices must be joined, as otherwise switching at
  the singleton \(b\) frees a rim colour. The same holds for \(bd\).
* The \(bd\) path separates position 0 from positions 2 and 3
  for \(ac\). The \(bc\) path separates position 2 from 0 and 4
  for \(ad\). This gives two contacts in each pair.

Let \(\lambda\) switch just the \(ac\) component at 0. The rim becomes
\(c,b,a,c,d\), with new apex at 4. In the new order starting at 3,
the reverse operation switches the new \(ad\) component at the new
position 2. Thus \(\lambda\) permutes the class and advances the
apex three places.

Cap the disk by diagonals from 1 to 3 and 4. They preserve properness
in both states. Before the switch both join already connected vertices.
Afterwards \(bd\) is connected and the old \(bc\) pair at 1 and 3 is
disconnected by the new \(ad\) path from 2 to 4, using the original
names. Thus capping lowers \(J\) by zero before and by one after.
The two capped states share \(B\), so (1) shows that \(\lambda\)
reverses the parity of the disk's \(J\). The argument allows a
parallel edge in the cap. The same Euler calculation applies.

Fix an apex. The map \(\lambda^5\) pairs the two parity counts
bijectively. Now count incidences of an odd state with one of its
two-colour components disjoint from the rim, specifying also the
colour pair. Switching that component defines a fixed-point-free
involution on these incidences. The rim fixes all names, the
component can be switched back, and the same cap leaves \(J\)
unchanged on both sides of the switch. Formula (1) with either
untouched colour therefore preserves parity.

Each odd state contributes the odd number \(J-8\). The number of
odd states at this apex is even. The two parity counts are equal,
so the apex count is a multiple of four. All five counts are equal
by \(\lambda\), proving the claim. \(\square\)

## What equality forces

[Righi, Theorem 1.1 and Appendix B.2](https://hexagonmath.org/pdf/2612.02983v1#page=30)
gives a trapped class of size twenty. We show that the cycle
hypotheses of the [consecutive short cuts theorem](KEMPE_WINDING.md)
are automatic throughout the equality case.

**Theorem (Structure at twenty).**
In any trapped class of size twenty, the single-component permutation
\(\lambda\) has one cycle. Its ten odd states have \(J=9\), its ten
even states have \(J=8\). The two odd states at each apex differ by
one interior switch and agree on the cut separating \(a,b\) from
\(c,d\). With the odd states as \(X_j\), all the cycle and word
conditions in the consecutive short cuts theorem hold.

At a fixed apex there are just two states of each parity. Each
interior switch stays in the same parity by the cap argument.
Different choices give different states because the rim fixes
the names and the changed vertices determine the switch together
with their old and new names. Thus \(J-8\le1\), proving the stated
values. At an odd state the interior component cannot be in \(ac\)
or \(bd\), whose induced graphs are preserved by \(\lambda\) into an
even state. The inverse similarly rules out \(ad\) and \(bc\).
This leaves \(ab\) or \(cd\), proving the cut agreement.

For completeness here is a small binary check of Tutte's exclusion
of length ten. Each orbit length is divisible by ten by the apex
motion and parity. Suppose an orbit has length ten. At each disk
vertex record the subset of steps when it has the colour of the
current apex. At any step the preceding and following apex classes
survive unchanged into or from that step. They and the current apex
class are three distinct colours, seen at three distinct singleton
positions. Thus each cyclic three-step window contains at most one
mark. Neighbours have disjoint words and cannot both miss a window,
as they would then have the same fourth colour.

Form the graph on all such words with these two compatibility
conditions for edges. With apex initially at rim index 0 the rim
words have supports \(\{i:3i\equiv r\bmod 5\}\) for \(r=0,\ldots,4\).
The [binary elimination](replay/check_pairing_switches.py) gives

| words | edges | triangles | rank of triangle boundaries | rank with rim |
|---:|---:|---:|---:|---:|
| 46 | 195 | 200 | 149 | 150 |

The images of the disk triangles would sum modulo two to the rim,
a contradiction. This checks only words of length ten. Thus the
twenty states lie on one cycle.

Start at an odd state \(X_0\) with rim \(a b a c d\) starting at
\(r_0\). Put \(Y_j=\lambda X_j,\ X_{j+1}=\lambda Y_j\). The rim
start advances by one every two steps. In \(X_j\) let \(A_j\)
indicate \(b,d\), and \(B_j\) indicate \(b,c\), interpreted as
cuts modulo complementation. The forward move preserves \(A_j\)
and the backward move from \(X_{j+1}\) preserves \(B_{j+1}\).
These are distinct by their rim values, so \(Y_j\) is represented
by \((A_j,B_{j+1})\).

Each shared cut occurs in just two colourings. Its two sides induce
three components in total by the contact count and the absence of
interior components for those pairs. A second bit alternates on the
components, giving \(2^3\) choices identified in fours by adding a
constant and the first bit. Hence the twenty shared cuts are distinct,
since the cycle has twenty distinct consecutive pairs. We have already
proved \(A_j+B_j=A_{j+5}+B_{j+5}\) from the interior switch.
These are exactly the alternative cut conditions in
[the recognition argument](KEMPE_WINDING.md#recognizing-the-cycle-from-its-shared-cuts).
\(\square\)

**Corollary (A test on five interior components).**
Suppose the interior minimum degree is five or more. At each apex
take the vertex set of the unique interior component of an odd
state. It is the same in the other odd state there. If two cyclically
consecutive such sets have at most eight edges leaving each, the
cone is four-colourable. In particular three such small boundaries
anywhere suffice.

Indeed these are the five difference sets \(S_i\) in the consecutive
short cuts theorem, which supplies the length-three repairs.
The [examples defeating a whole span](KEMPE_SPAN.md) include a
minimum-degree-five graph with a trapped class of twenty, so such
short boundaries cannot be guaranteed in every prescribed class.

## Effect on rank-four incidences

Use the notation of [the vertex counts](PAIRING_PLANAR.md#vertex-cuts-in-the-row-space)
for a simple sphere triangulation \(G\) of order \(n\), minimum degree
five, all triangles facial and no induced quadrilateral. In particular
\(t=\chi_G(4)/24\), \(N_v=\chi_{G-v}(4)/24\), and \(R_v\) counts
rank-four star solutions containing the vertex cut in their row space.

**Corollary (A stronger divisibility at degree five).**
If all the [homogeneous-plane incidences](PAIRING_LOOPS.md) vanish,
then at each degree-five vertex \(v\) and every neighbour \(w\),
\[
   20\mid N_v,\qquad 12\mid S_{vw},\qquad 5\cdot2^{n-4}\mid R_v .
                                                               \tag{2}
\]
Here \(S_{vw}=\chi_{G/vw}(4)/24\). If \(N_v=20\), at least three
of the five interior components above have more than eight edges
leaving them, and no two small boundaries are consecutive.

Indeed simultaneous vanishing implies \(t=0\). Every deletion class
is trapped. If \(A\) is the common count at each apex, \(4\mid A\).
The vertex and spoke formulas give
\(N_v=5A,\ S_{vw}=3A,\ R_v=2^{n-6}N_v\). The equality case follows
from the preceding corollary.

This excludes the [constant spoke count 42](PAIRING_DYADIC.md).
Doubling those data to \(84\), with \(A=28\) at degree five and
\(a=b=12,\ y_j=8,\ x_j=16\) at degree six, passes these numerical
tests. No realization is asserted.

## Balancing every prefix of a rim

For the second argument let the rim have length \(q\ge5\).
Identify colours with \(\mathbb F_2^2\), writing \(A,B,C\) now for
the three **nonzero differences**. Read the increments
\(x_i=c_i+c_{i+1}\) of the rim vertex colours around the cycle
from a specified origin in a specified direction. The three
multiplicities all have parity \(q\bmod2\), since the sum is zero.

**Lemma (Balanced representative).**
In any Kempe class there is a representative such that for every
prefix of length \(p\) and every letter \(T\),
\[
             \big|\#T-p/3\big|\le2.                           \tag{3}
\]
The three counts on the whole rim can simultaneously be made to
differ by at most two. Their multiset is then determined by \(q\),
and all three are positive.

The path pairing is the disk form of the plane near-cubic
signatures in [Dvořák and Lidický, §1.2 and Observation 4](https://arxiv.org/pdf/1907.04066#page=4).
We use it within a single class and control all prefixes together.

First, the \(A,B\) positions admit a noncrossing perfect pairing
such that either exchanging \(A,B\) at both ends of a pair or doing
nothing is possible independently on every pair. Take the linear
bit with kernel \(\{0,C\}\). In every nonconstant triangle for this
bit, join the midpoints of the two edges where the bit changes.
The paths pair the marked rim edges without crossings. For each
chosen path add \(C\) to the vertex colours on one side. This acts
by whole Kempe switches since no edge whose endpoints have equal
bit crosses the path. Only the two corresponding rim increments
change. The bit and paths stay fixed throughout.

Read just these positions as signs \(+1,-1\). Each pair prescribes
equal or opposite signs, with the first sign free. We can keep
every running sum within \([-2,2]\). To see this, a matched
interval has a relation on the five allowed heights, consisting
of its possible start and end heights while staying in range.
The only relations needed are
\[
 I=\text{identity},\quad J=\text{exchange of }-2,2
 \text{ fixing the other three},\quad U=I\cup J,\quad
 V=\{(i,j):|i-j|=2\}.
\]
Concatenation composes relations. These commute, \(J^2=I\),
\(JU=U^2=U,\ JV=UV=V,\ V^2=U\). Wrapping an interval with a
pair of sign ratio \(s\) sends \((i,j)\) to all allowed
\((i-e,j+se)\) for \(e=\pm1\), giving

| inside | equal | opposite |
|---|---|---|
| \(I,J\) or \(U\) | \(V\) | \(I\) |
| \(V\) | \(J\) | \(V\) |

The empty interval gives \(I\). Wrapping and concatenation generate
every noncrossing matching. Each relation admits a start at zero,
proving the bound on all prefixes.

Balance the pairs \(AB,BC,CA\) cyclically using this procedure,
recomputing paths after each operation. For a fixed prefix put
\(d_T=\#T-p/3\). After balancing \(AB\),
\[
              \max(|d_A|,|d_B|)\le1+|d_C|/2 .
\]
The untouched letter at the next step was just balanced. Thus the
maximum absolute deviation of the untouched letter over all prefixes
is bounded after \(r\) steps by \(2+q/2^r\). Once this is less
than \(2+1/3\), discreteness gives at most two, and balancing gives
that bound for all three.

Full counts now differ by at most four and have the same parity.
If the range is four their deviations are \(2,0,-2\). Balance
the two extremes once more. This preserves (3) and gives range
at most two. Writing the counts as \(h,h,h\) with two added to
zero, one or two of the entries determines the multiset by the
sum. A zero entry would force \(q\le4\). \(\square\)

## Moving across a triangular annulus

A layer joins two disjoint \(q\)-cycles with each vertex \(d_i\)
on the next cycle adjacent to vertices \(c_i,c_{i+1}\) of the
current one, indices modulo \(q\). Use the same letters for
vertices and their colours. Let \((\sigma x)_i=x_{i+1}\). In
increment words a transition \(x\to y\) is possible exactly when
there are nonzero \(z_i\) with
\[
        z_i\ne x_i,\qquad
        \{y_i,z_{i+1}\}=\{x_i,z_i\}.                          \tag{4}
\]
Indeed \(z_i=d_i+c_i\) and the two triangles give (4). Conversely
\(d_i=c_i+z_i\) works. In particular a transition preserves
multiplicities. Reversing the two rings with the second one
reindexed gives \(y\to\sigma x\).

There is always at least one transition. Each \(d_i\) has a list
of two available colours. If consecutive lists differ, start at
one of them with a colour absent from the other and go round the
long way greedily, ending at that other list. If all agree then
\(c\) alternates two colours, so the cycle is even. This also
proves that two layers can implement \(\sigma\) alone.

**Lemma (Parallel exchanges in two layers).**
Select disjoint adjacent swaps of unlike letters in \(x\). For each
letter \(T\), between any consecutive occurrences of \(T\) cyclically,
select at most one swap of the other two letters. If all letters
occur, two layers can produce \(\sigma x'\) where \(x'\) makes
exactly the selected swaps.

It suffices to find a common output of \(x\) and \(x'\) under (4).
For a swap \(AB\leftrightarrow BA\) use incoming \(z=C\). Both
orders can output \(C,A\) with outgoing \(B\), or \(C,B\) with
outgoing \(A\). Thus the output can agree with either outgoing
choice. Solve each unchanged gap backwards from the next required
incoming letter \(T\). The set \(S\) of possible values at the end
of an unchanged letter \(X\) has predecessor set
\[
    \begin{cases}
    \{A,B,C\}\setminus\{X\} & X\in S,\\
    S & X\notin S.
    \end{cases}
\]
Starting from \(\{T\}\), it stays that singleton until meeting
\(T\), then has size two forever. A two-element set meets the
previous outgoing choices. The singleton also works unless the
previous swap has the same missing letter \(T\). In that case the
gap must contain \(T\) by hypothesis, including when there is
only one swap. The gaps are independent. Reverse the second
transition to finish. \(\square\)

## A uniform bound independent of the circumference

[Mohar, Proposition 4.3](https://users.fmf.uni-lj.si/mohar/Reprints/2006/BM06_GTP06_Bondy_KempeEquivalence.pdf#page=7)
finds one filling of a facial cycle to which two colourings of the
same plane graph can each extend after Kempe changes. Here two
different disks are given and we seek one joint colouring across
a specified triangulated cylinder.

**Theorem (Joining prescribed Kempe classes).**
Join two disks of rim length \(q\ge5\) by \(m\ge220\) successive
layers as above, indexing consistently through the cylinder.
For **any** Kempe class of proper four-colourings on each disk,
there is a four-colouring of the sphere restricting to those
classes. More precisely, writing \(\kappa_i\) for the number of
classes on disk \(i\), the number up to permutation satisfies
\[
 t\ \ge\ \kappa_1\kappa_2\,
 2^{\lfloor(m-220)/4\rfloor\max(1,\lfloor q/42\rfloor)}.       \tag{5}
\]
The condition concerns the classes. The initial named rim words
need not extend unchanged.

If \(m\) is odd, attach the first layer to the first disk using
the list argument and use the class of this extension. Its
restriction stays in the prescribed class since each subsequent
Kempe switch restricts to a union of component switches. We
can thus assume \(m=2l\).

Use (3) on the first disk and on the second disk **read after
shifting by \(\sigma^{-l}\)**. The latter just specifies where
to start reading. Permute the letters on one disk so that the
totals agree, possible by a linear change of the four colours.
Call the resulting increment words \(x,x^*\). We will transform
\(x\) into \(x^*\) in at most 110 sets of parallel exchanges as
in the lemma. Each costs two layers and shifts all indices once.
Track the same shifts on all later instructions and fill spare
pairs of layers with plain shifts. The final word is then
\(\sigma^l x^*\) as required. Equal increments determine vertex
colours up to one translation, available on the second disk.

### Eleven sorting phases

Match occurrences of each letter in linear order and label each
source position with its target position. We sort the resulting
permutation by swapping inverted pairs on odd edges, then even
edges, alternately on the line. For comparison,
[Albert, Li, Strang and Yu, Theorem 2.1](https://gyu.people.wm.edu/Permutations%20as%20product%20of%20parallel%20transpositions.pdf)
bounds the number of greedy phases for a permutation of bandwidth
\(b\ge1\) by \(2b-1\). Here we use the three letter counts directly.

For each threshold \(k\) project labels at most \(k\) to zero
and the rest to one. The compare-exchanges commute with this
projection. Let zero \(i\) start at position \(p_i\), numbered
from one, and put \(d_i=p_i-i\), the number of ones before it.
For \(d_i>0\) the crossings \((i,j)\) of this zero with ones
\(1\le j\le d_i\) occur on edges \(i+j-1\). Indeed at their
meeting there are \(i-1\) zeros and \(j-1\) ones to their left.
The only immediate prerequisites are \((i,j+1)\) and \((i-1,j)\)
when present. Ones must cross that zero in decreasing order, zeros
cross that one in increasing order, and these two lists exhaust the
intervening positions. Initially adjacent crossings wait at most
two phases. When the last prerequisite finishes, the next phase
has the correct edge parity. A chain from \((i,j)\) can have at
most \(k-i+j\) crossings, since \(i\) increases or \(j\) decreases.
Thus \(1+\max_{d_i>0}(k-i+d_i)\) phases suffice, with no work
if there are no inversions.

For such \(i\), let \(\Delta_T\) be the number of letters \(T\)
in the first \(p_i-1\) source positions minus their number in the
first \(k\) target positions. With \(s=\sum_T\Delta_T\), (3)
gives \(|3\Delta_T-s|\le12\). Matching in order gives
\[
     \sum_T(\Delta_T)_+=d_i,\qquad
     \sum_T(-\Delta_T)_+=k-i+1 .
\]
Indeed the excesses are exactly the ones in this prefix, and
the deficits are the zeros still missing. Both sums are positive.
Of three entries one sign occurs just once. Negate if necessary
so there is just one negative entry \(-a\). Then
\(\|\Delta\|_1=s+2a\le12-a\le11\), using \(s\) for the signed
sum after that choice. Hence eleven phases suffice for every
threshold and therefore for the permutation.

### Ten sets of exchanges per phase

In every intermediate word the counts of any two letters in any
prefix differ by at most four. To see this, fix the \(r\)-th
\(A\). The number of \(B\)'s preceding it stays between the
source and target values. The \(B\)'s stay in order and each pair
of labels crosses at most once, so this initial segment of the
\(B\)'s can only grow or only shrink. A positive maximum of
\(\#A-\#B\) occurs just after an \(A\). Apply (3) to both
endpoints, and likewise for the other ordered pairs.

A cyclic interval avoiding \(C\) thus has at most ten \(A\)'s.
Subtract prefix differences for \(A,C\), adding at most two
from the full word if the interval wraps. The same holds for
\(B\). Thus every gap between successive \(C\)'s contains at
most ten disjoint \(AB\) swaps. Number these swaps within each
gap from one, independently for each gap and each choice of the
missing letter. Execute equal numbers together. The original phase
is disjoint, so earlier numbers cannot move a separating \(C\)
past a pending \(AB\) pair. The two-layer lemma applies at every
number. This proves the claimed bound of \(11\cdot10\) pairs
of layers.

### Counting the spare choices

Take groups of four spare layers before sorting. On the balanced
word every cyclic interval of length 21 contains all letters by
the preceding gap bound. Partition a linear reading into full
blocks of 42 and a possible remainder. In the first 21 positions
of each full block choose an unlike adjacent pair. The intervening
unchanged gaps contain all letters. If there are no full blocks,
just use one unlike adjacent pair, with the third letter outside.
Swap any subset in two layers and undo it in two more. The
unchanged gaps still suffice. Each group returns the word shifted
twice. The intermediate word records the subset even after global
colour permutations are factored out, since we fix the first disk
and its triangle uses three colours. Different prescribed pairs
of classes give disjoint sets of colourings. This proves (5).
\(\square\)

## What this excludes

With colourable disks this gives \(t>0\), hence some \(z_D>0\)
in [the rank-four test](PAIRING_PLANAR.md). For example take
the plane of two nonadjacent vertex cuts far apart on the cylinder.
Its support misses a face and its incidence is exactly \(t\).
A least uncolourable sphere triangulation cannot have such a
cylinder. Its two disks are smaller and can each be capped by a
single new vertex for the induction.

There is no argument here that a general triangulation must contain
a cylinder of this form. In particular (2) still permits positive
deletion counts. Excluding simultaneous vanishing in general without
a catalogue remains open.

## Replay

Run from the repository root with CPython 3.10 or later.

```sh
python3 -B research/combinatorics/replay/check_pairing_switches.py
```

The rank comparison for ten steps is the only computation used
in the proof. Other checks validate the height table, reconstruct
the six classes in [the stored examples](replay/check_kempe_cuts.py)
and exercise the layer arguments at circumferences five through
eight. The five classes of size twenty give the following sorted
boundary lengths. The class at order 99 has size eighty.

| sphere order | interior boundaries |
|---:|---|
| 67, 81 | 8, 8, 8, 8, 8 |
| 87 | 8, 8, 8, 8, 14 |
| 137 | 72, 72, 72, 72, 72 |
| 142 | 28, 28, 28, 28, 28 |

The layer checks enumerate 2,430 closed increment words, 30,132
allowed sets of swaps on words using all three letters and 524,400
ordered pairs with common balanced counts satisfying (3). These
are finite tests of the written construction.
