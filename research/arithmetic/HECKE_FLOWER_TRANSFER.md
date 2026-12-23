# Exactly how many rows survive on a flower snark?

Start with six perfect matchings using every edge twice. Their
complements are even subgraphs. Which combinations can also occur
in the span of five even subgraphs using every edge twice?

On every flower snark **any two prescribed perfect matchings**
have complements in the span of a common five-cover. At 44 vertices
one six-matching cover blocks every independent triple at once.

On a large flower snark the typical answer is strikingly rigid.
Every individual combination can be retained. Of the 155 planes,
exactly 75 can be retained, and no three-space can. The choice of
the five-cover is allowed to depend on the subspace. Even dropping
the [full-support condition](HECKE_SNARK_TRANSFER.md#the-graphs-and-the-count)
does not change the leading asymptotic for retaining three rows.

## The law and its first exception

Use \(n\ge5\) odd. The Isaacs flower snark \(J_n\) consists of \(n\)
claws in a ring. Join corresponding leaves on three rails, swapping
the last two rails at the closing join. Swapping them at *every*
join is equivalent by relabelling alternate claws. This is the graph
in [Ulyanov, §2.4 and Theorem 2.1](https://arxiv.org/pdf/2501.05348#page=7),
which constructs an oriented six-cycle four-cover. We count all
ordered Berge–Fulkerson covers without orientations. No quotient by
automorphisms is taken.

For a cover \(B\) let \(L_B\) be the binary span of the six
complementary rows \(m_i\), with slots numbered from zero. Call
\(U\subset L_B\) **retained** if \(U\subseteq L_C\) for the row span
of some ordered five-cycle double cover \(C\). Here and below a
cycle means an even subgraph. Write
\[
             d(B)=\max_C\dim(L_B\cap L_C).
\]
Call a retained three-space a full-support transfer if the union
of the supports of its rows is the whole edge set.

**Theorem (Overlap law on flower snarks).**
Choose \(B\) uniformly. Put \(\rho=9.012623909\ldots\), the largest
real root of \(t^3-10t^2+16t-64\). For some absolute \(0<\theta<1\),
\[
 \Pr(d(B)\ge3)
    =10(\rho/10)^n(1+O(\theta^n)).
\]
The same estimate holds for full-support transfer.

Except with probability \(O(\theta^n)\), \(L_B\) has dimension five,
every line is retained, and the complete list of retained planes is
\[
 \langle m_i,m_j\rangle\quad(15),\qquad
 \langle m_i,m_j+m_k\rangle\quad(60)
\]
with distinct indices. Then \(d(B)=2\).

Conditional on \(d(B)\ge3\), again except with probability
\(O(\theta^n)\), one unordered split \(I\mid I^c\) into triples
gives the entire change to this list. The two additional planes
are
\[
        \langle m_i+m_j,m_j+m_k\rangle,
              \qquad \{i,j,k\}=I\ \text{or}\ I^c .
\]
The only retained three-spaces are the two corresponding coordinate
spans. Both have full support and \(d(B)=3\).

**Theorem (First failure and linear distance).**
Every \(J_n\) has a cover permitting full-support transfer. At
\(n=5,7,9\) every \(B\) permits it. Starting at \(n=11\), thus
44 vertices, there are covers with \(d(B)=2\) at every odd
\(n\). This threshold is within the flower family.

Moreover there is an \(\epsilon>0\) such that, except with
exponentially small probability, **every** ordered independent
triple in \(L_B\) disagrees on at least \(\epsilon|E|\) edges with
**every** triple in the span of **any** five-cover. Disagreement
on an edge means that its three-bit labels differ.

The proofs share a local description. We give the threshold
first, then count the exceptional covers and classify the planes.
The [finite checks](#replay) use just the six slots, the five slots
and the three rails. In particular no asymptotic is inferred from
sampling snarks.

## A walk on ninety states

In one matching exactly one spoke is used in each claw. Thus the
numbers of matching edges on the joins immediately before and after
that claw sum to two. Since \(n\) is odd, every join is met exactly
once. This also proves non-three-edge-colourability. In a colouring
the three colours on every join would form a permutation, changing
by a derangement at every step. Such derangements are even and the
closing swap is odd.

These graphs have cyclic edge connectivity \(\min(n,6)\). For
a cut of size less than this, some claw is monochromatic for the
two sides. Two oppositely monochromatic claws would cost at least
three rail changes in each direction. So all monochromatic claws
are on the same side. A circuit on the other side would have
distinct first and last claws upon opening at a monochromatic
one. Each extreme would require two leaves on that side. The
number of such leaves per claw must rise from zero to at least
two and fall back, costing four rail changes, besides at least
one spoke at each extreme. Conversely the first rail and the
union of two consecutive claws give cyclic cuts of sizes \(n\)
and six. This takes the transfer question beyond the
[four-edge joins](HECKE_SNARK_TRANSFER.md).

Give each edge the pair of matching slots using it. Each join
state \(x\) is an ordered partition of the six slots into pairs.
Write \(x\sim y\) when the entries in each position are disjoint.
The three spoke labels are then
\[
            s_j=\{0,\ldots,5\}\setminus(x_j\cup y_j).
\]
They partition the slots automatically. Thus covers correspond
bijectively to walks \(x_0,\ldots,x_n=\tau x_0\) in the 90 states,
where \(\tau\) is the rail swap. Each state has ten successors,
two cyclic permutations of its pairs (called rotations) and eight
others. The adjacency matrix \(A\) is symmetric with \(A^3>0\).
The number of covers is \(\operatorname{tr}(A^n\tau)\sim10^n\),
with exponentially small relative error by Perron–Frobenius.
The permutation commutes with the matrix and fixes the constant
vector. Avoiding any one pair throughout the edges leaves at most
six choices per step. Hence \(O(6^n)\) walks lack some pair.
When all pairs occur, the complement columns are all weight-four
vectors of length six. These span the even space, so the sole
row relation is \(\sum m_i=0\).

## The split test in two steps

For \(I\mid I^c\) seek a cycle \(x\) whose bit is one on labels
inside \(I^c\), zero inside \(I\), and free on crossing pairs.
Write \(D\) for the sum of the three rows in \(I\).
It is one exactly on the noncrossing pairs. The
[split test](HECKE_BERGE_FULKERSON.md#one-additional-class)
then gives a five-cover retaining the three rows. For
\(I=\{i,j,k\}\) use
\[
           (m_i+x,\ m_j+x,\ m_k+x,\ D,\ x).
\]
On a pair in \(I^c\) the last two bits are one and the first
three vanish. On a pair in \(I\) just one of the first three is
one, as is \(D\). At a crossing pair the first three have weight
two or one according as \(x\) is zero or one, and \(D=0\).
In the earlier split coordinates this amounts to taking
\(a=m_i+D,\ b=m_j+D\) and permuting the rows.
The three original rows cover
all edges and are independent, since otherwise two binary cycles
cover all edges, giving a three-edge-colouring. This is an instance
of the flow extension test of
[Hušek and Šámal, Theorem 3.16](https://arxiv.org/pdf/2607.24724#page=12).
Reversing the split replaces \(x\) by \(x+D\), giving the other
triple as well.

The parity \(p\) of the three witness bits on a join is constant,
by summing vertex equations on a claw. It is unchanged by reversing
the split. If two successive witness triples are \(u,v\) their
spoke bits must be \(u+v\), which sum to zero. At a mixed join
\(M\) only one pair crosses, so parity fixes its bit too. At a
join \(P\) of three crossing pairs there are four choices.

Here is the complete local rule, with the finite check spelled
out in the replay. Start with the allowed triples at a join, and
at each step take the **set** of all possible next triples.
This counts matching covers once, regardless of how many choices
of \(x\) they permit.

* At parity one the only obstruction is a rotation at a mixed join.
* At parity zero no single step fails. A step \(M\to P\) fixes
  one of the four triples. A step \(P\to P\) allows all four,
  since the spokes are crossing. Failure occurs exactly at a
  consecutive \(M,P,M\) where the two required middle triples
  disagree. Each two-step walk obstructs at most two of the ten
  splits and neither step of an obstruction can be a rotation.

For example, the first assertion allows a forced triple on entering
\(P\). The check is that it leaves the next set unchanged compared
with starting that next step with all four choices. Both rules hold
cyclically. If there is a mixed join, open at that singleton and
return to its prescribed swap. If every join is \(P\), all spokes
cross and a constant swap-invariant triple of either parity works.

If no split passes, the pair partitions at rotation steps have
no common transversal dividing the slots into triples. Any two
partitions have one by alternating on their union of even circuits,
including doubled edges. So at least three different partitions
occur at rotations, requiring at least three runs of rotations.
Write \(l\) for the number of nonrotation steps and \(k\) for
the number of runs of these steps. We have \(k\ge3\). Only
\(l-k\) consecutive pairs can obstruct parity zero. Thus
\(2(l-k)\ge10\), yielding \(n\ge3+3+5=11\).

A passing example at every odd length starts with the walk
\[
       (3,12,48),\ (20,33,10),\ (40,6,17),\ (3,48,12)
\]
in bit masks. It passes in parity zero for \(I=13\). Insert
any number of backtracks, retracing also the witness bits.

## Projecting either cover

We need a test allowing arbitrary changes of basis and triples
missing some edges. For \(h\) rows assign a colour \(z_i\in
\mathbb F_2^h\) to each of the six slots, the coefficients of
\(m_i\) in the rows. The target label on an edge with matching pair
\(e\) is
\[
             F_z(e)=\sum_{i\notin e} z_i.
\]
To read the same rows on a five-cover assign five colours \(w_i\).
A five-cover edge is labelled by a pair \(b\) and must give
\(G_w(b)=\sum_{i\in b}w_i=F_z(e)\). Translating all colours in either
list changes nothing. For independent rows each list must affinely
span. On the six side, when all pairs occur this also suffices by
the sole row relation.

The following rule tests the existence of five-cover labels along
an open walk. Regard pairs as binary masks. At a join \(x\) allow
all triples \(b=(b_1,b_2,b_3)\) of five-slot pairs with
\[
  G_w(b_j)=F_z(x_j),\qquad \sum_j b_j=d.
\]
The mask \(d\) is even and \(G_w(d)=0\), extending \(G_w\) linearly
to even masks. Indeed the three projected labels sum to zero.
The mask is constant along the walk by the vertex equations.
To pass from \(b\) to \(b'\) require that each \(b_j+b'_j\)
have weight two. These must be the spoke pairs. They sum to
zero at the centre, and the prescribed projected labels follow by
linearity at the leaves. This proves both directions, since a
pair labelling summing to zero at every vertex is exactly a five-cover.

Begin with every allowed triple at the first join. At each step
retain all next triples reached from the current set. An empty set
proves impossibility on any extension. For a closed cover one must
also match the end to the swapped start. We use open paths for upper
bounds and give explicit closure arguments for lower bounds.

## Two arbitrary prescribed matchings

**Theorem (Two prescribed complements).**
For any two distinct perfect matchings of \(J_n\) there is one
five-cover whose span contains both complements. The matchings
need not come from a common Berge–Fulkerson cover. In particular
\(d(B)\ge2\) for every \(B\), since a six-matching cover cannot
use just one matching.

This is a simultaneous assertion about a **span**. Compare
[Ulyanov, Theorem 1.1](https://hexagonmath.org/pdf/2612.04261v1#page=2)
on prescribing a single connected circuit as a member of the cover.
A matching complement may have several components.

**Proof.**
Each matching gives a sequence of occupied rails. Its rail changes
at every step since a leaf cannot be matched twice, and this sequence
determines the matching since the spoke uses the remaining leaf.
Open at a join where the matchings differ. Move the swap to the
closing join by exchanging the two affected rails as needed.
Exchanging matchings or those two rails leaves just two possible
starting pairs, \((0,1)\) and \((1,2)\), with rail zero fixed by
the swap. For a state \(q=(i,j)\), the two complement bits on
rail \(k\) are
\[
             ({\bf1}_{k\ne i},{\bf1}_{k\ne j}).
\]
Use the projection rule with these as the required labels, encoding
the bits with weights \(1,2\). The spoke projections follow by
evenness. Two choices suffice:
\[
                 (w,d)=(00013,0),\qquad (00123,3).
\]
Here the strings list colours in slot order and \(d\) is a mask.

For each choice retain the relation of possible initial and current
five-cover triples. Begin with the identity relation on all allowed
triples at the start. For each of the four next pairs \(q'\) changing
both rails, replace each relation by
\[
 R'=\{(a,c): c\text{ allowed at }q',\ (a,b)\in R
       \text{ for some }b\text{ with }|b_k+c_k|=2\text{ for all }k\},
\]
where the bars count set bits. By induction this records precisely
the endpoints of open lifts with those colours and mask.
A state consists of \(q\), the two relations, step parity, and
the step count capped at five. For each start there are 828
reachable states. In every state at odd length at least five with
\(q\) the swapped start, one relation contains \((a,\tau a)\).
The checker exhausts the successor closure, so this finite assertion
covers all lengths. The returning triple closes the five-cover.
The two prescribed rows are independent since they are distinct
and nonzero.

## The 44-vertex obstruction

In six-slot masks take the following eleven steps, displayed in
reading order.
\[
\begin{array}{rrrr}
 (3,12,48)&(12,48,3)&(17,6,40)&(6,40,17)\\
 (9,18,36)&(20,40,3)&(34,17,12)&(20,10,33)\\
 (33,20,10)&(6,40,17)&(24,5,34)&(3,48,12)
\end{array}
\]
They end at the swap of the start. All fifteen pairs occur.
Set \(h=3\). Take a basis of each of the 155 three-spaces in the
dual of the even six-bit space. On the five side take each of
the 35 affinely spanning colour multisets up to translation.
The basis on the six side is fixed, so do **not** quotient the
five colours by basis changes. Reject missing projected labels,
then try the two possible \(d\)'s. Every one of the remaining
760 open systems reaches the empty set.

Thus the obstruction holds with both ends free to choose their
five-cover labels. It persists on inserting two-step backtracks
*outside* the eleven steps before closing. This proves the claimed
threshold, even for triples missing edges. The two prescribed
complements theorem makes \(d(B)=2\) exact for these covers.

For the distance assertion, the obstructing word occurs linearly
many times with exponentially high probability. Indeed in a uniform
walk, allow three steps to reach the specified start, then follow
the eleven steps. Each disjoint fourteen-step trial has conditional
probability at least \(p=10^{-14}\). For \(K\) successes in \(l\)
trials, successive conditioning gives
\(\mathbb E 2^{-K}\le(1-p/2)^l\), hence \(K\ge pl/4\) except with
exponentially small probability. One can discard the last trial
to avoid the closing join. Conditioning on the swapped return
costs a bounded factor since its probability tends to \(1/90\).
The eleven-step intervals, including both end joins, are edge-disjoint.
On each interval the original three rows still have rank three
because all labels occur. Consequently any triple agreeing there
would be among the impossible projections. This proves the second
theorem.

## Counting the exceptional covers

For a fixed split, keep the state consisting of a join and a
nonempty set of possible witness triples, starting at each join
with the full allowed set for the given parity. At parity zero
the resulting transition matrix \(M\) has 198 states. Group them
as mixed, all crossing with four options, and all crossing with one
option. The counts into these groups from any state in each group
give
\[
 \begin{array}{c|r|rrr}
     &\text{size}&M\text{ixed}&P\text{ with four}&P\text{ with one}\\\hline
  \text{Mixed}&54&6&0&4\\
  P\text{ with four}&36&6&4&0\\
  P\text{ with one}&108&2&4&0
 \end{array}
\]
The swapped trace \(\operatorname{tr}(M^n\tau)\) counts exactly
the covers passing with even parity. At a mixed join the set is
fixed and the set updates are deterministic. On an all-crossing
walk only the all-options states can recur. Thus neither choice
of starting set nor multiplicity of witnesses introduces a factor.

The fourth power is positive. The positive eigenvector of the
three-by-three row-sum matrix lifts to one of \(M\), so its largest
root \(\rho\) is the Perron root of \(M\). The rail swap fixes that
eigenline. Hence each split contributes \(\rho^n\) with exponentially
small relative error. For two distinct splits it suffices to take
\(012\) and \(013\), since the splits are unordered. Track both sets
on the same walk. On the 414 pairs of states sharing a join the
maximum five-step count is \(54624<9^5\). For a single odd-parity
test the maximum ten-step count is \(3464593408<9^{10}\). Thus
apart from \(O(9^n)\) walks, successful splits are unique and
even. It remains to rule out a competing main term from arbitrary
subspaces and to determine the smaller overlaps.

### The five kinds of plane

For \(h=2\), changing basis and translating the six colours allows
every permutation of the four colours. Thus the sorted multiplicities
classify the planes up to slot permutations. In the five-space
of rows we have the following counts.

| Multiplicities | Planes | Typical behaviour |
|---|---:|---|
| \(4,1,1\) | 15 | retained |
| \(3,2,1\) | 60 | retained |
| \(3,1,1,1\) | 20 | exceptional, associated to a triple |
| \(2,2,1,1\) | 45 | absent |
| \(2,2,2\) | 15 | absent |

These are simply partitions of the six slots, with at least
three parts. The first two types are the displayed common planes.
Together they contain every line, since up to complement any subset
of slots has size at most three. The third type is the plane of
pairwise sums on the three singleton slots. Of the 155 three-spaces,
the twenty coordinate triples each contain six common planes and
their own plane of pairwise sums. Each other three-space contains
a plane of one of the last two types. The checker verifies this
small incidence calculation by representing forms with last
coefficient zero.

### An upper bound from two rows

Use the projection rule with the seven target colour multisets
up to translation and the four constant masks \(d\) for each.
For each fixed problem form a directed graph of states
\((x,S)\), with \(S\) the nonempty set of possible five-cover
triples at \(x\). Begin at **each** nonempty full initial set.
Include all states reached by repeatedly applying the rule.
The following bounds refer to the number of walks from a single
state, counting only choices of matching labels.

| Six colours \(z\) | Tests bounded | Largest number of states | Maximum ten-step count |
|---|---:|---:|---:|
| \(001123\) | 28 | 342 | 1,196,455,448 |
| \(001122\) | 28 | 1092 | 651,283,872 |
| \(000123\) | 26 | 360 | 3,464,593,408 |

Each last entry is less than \(9^{10}\). Thus these tests together
account for \(O(9^n)\) walks, even after allowing all relabellings.

The two omitted cases have \(z=000123,\ w=00123,\ d=0,3\) in
decimal masks. Follow the open projection test simultaneously
with the even split test for \(012\mid345\), starting with both
full sets on each join. For both masks **the two sets become empty
at precisely the same steps**. This follows by checking all ten
successors at each reachable pair of nonempty sets, numbering
198 and 252 respectively. If the plane lifts on the ring, the
even split therefore passes on the open walk starting at any
mixed join. There its unique allowed witness triple ensures
closure at the swapped end. If all joins cross, the split already
passes.

We have now shown that, outside \(O(9^n)\) covers, a retained
three-space forces an even split and must be a coordinate triple
for that split. The reverse implication retains both coordinate
triples. This proves the claimed probability since \(\rho>9\).
It also determines every exceptional plane up to this same error.
No four-space can then be retained, since it would contain fifteen
three-spaces.

### Why the other 75 planes are present

The first 15 follow from the two prescribed complements theorem.
For the remaining type take \(z=000112,\ w=00123,\ d=0\).
The open test has 162 reachable states and **all ten** successors
exist from every state. The following four-step return has two
possible five-cover triples at its initial join and permits either
of them to reach either at the end.
\[
  (3,24,36),\ (40,5,18),\ (5,18,40),\ (40,5,18),\ (3,24,36).
\]
Consequently the occurrence of this word suffices. Lift the
remaining open path first, transporting the rail swap through it.
The four steps can join the two prescribed ends. By positivity of
\(A^3\), avoiding a fixed word has exponentially small probability,
as in the distance proof.

The assertion survives conditioning on an even split. For every
one of the ten splits this word is possible from its
full initial set in the even-split graph. These initial states
are among the 198 states. From every state there is a path of
length four to that initial state, since \(M^4>0\). Avoidance
therefore deletes at least one path from every row of \(M^8\).
In the norm weighted by a positive right Perron vector this
reduces the bound from \(\rho^8\) by a fixed positive fraction.
Applying it to disjoint eight-step blocks gives an exponentially
small relative error also in the swapped trace. Slot permutations
carry this argument to all 60 remaining planes. This finishes the overlap law.

## At the marked primes of 431

**Corollary (Odd cycle dimension at 431).**
For each flower snark the same law and threshold hold in the
marked two-Selmer group of infinitely many twists of
\([1,-1,1,-9,-8]\). The distance counts marked primes where
the three ramification bits differ. In infinitely many rank-zero
examples the same statements hold on a specified hyperplane
of an elementary two-primary Tate–Shafarevich group of dimension
\(2n+2\).

**Proof.**
The cycle dimension is \(6n-4n+1=2n+1\). Apply the
[marked code construction](HECKE_SELMER_CUTS.md#realising-the-required-support-spaces)
to this cycle space with one mark per edge. For the second assertion
apply it instead to the direct sum with a single binary coordinate.
The dimension is now even, so the
[rank-zero pairing theorem](HECKE_PRIME_DEPTH.md#graph-kernels-at-rank-zero)
applies with one further varying prime. Impose zero ramification
bit at the extra coordinate. All spans in this version are taken
in that hyperplane. The odd cycle dimension is why we distinguish
these two statements.

## Replay

Run the [checker](hecke-slice-profiles/replay/check_flower_transfer.py)
under Python 3.10 or later, without optimisation.

    python3 research/arithmetic/hecke-slice-profiles/replay/check_flower_transfer.py

For the parity tests it enumerates all ninety joins, ten successors
and ten successors of each successor. For projection it lists all
pair triples with the required sum, then keeps a triple precisely
when one surviving predecessor has a weight-two difference on
each rail. The state searches close under all successors. Bounds
on paths are obtained by iterating the adjacency matrix on the
all-ones vector using integers. The 44-vertex calculation uses
open paths, so the terminal swap is not imposed on the five-cover.
The arithmetic application uses the existing existence theorem,
without a search for primes.

The two-row conclusion has a
[sharp limitation outside the flower family](HECKE_PAIR_TRANSFER.md).
Even two matching slots of one cover can be incompatible. In a
three-connected family all 31 lines can survive with no common plane.

These results address the choice of covers on a family admitting
both. They leave open whether the existence of six matchings as
above on a general bridgeless cubic graph guarantees **some**
transferable cover, and whether such a transfer is needed at all
to obtain a five-cover.
