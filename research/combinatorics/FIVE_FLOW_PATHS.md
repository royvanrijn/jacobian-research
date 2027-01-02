# Overlapping path contractions and two-edge deletions

Let \(G\) be a smallest bridgeless cubic counterexample to
Tutte's five-flow conjecture, by vertex count. For any path
\(a b c d\), write \(K\) for the contraction of the whole path
and \(H\) for the graph obtained by **deleting just \(ab,cd\)**
and suppressing the four degree-two vertices. The tests below
give
\[
           14/3\ \le\ \phi_c(K)\ \le\ 5,\qquad
                         \phi_c(H)=5 .
\]
There are at least six choices of the middle edge \(bc\) for
which **all four** resulting graphs \(H\) have cyclic
edge-connectivity at least six and girth at least ten. The
graphs have four fewer vertices. There is no claim that the
24 or more paths give nonisomorphic graphs.

For each selected path, at least \(1/15\) of the nowhere-zero
mod-five flows after deletion force a blocking cut of size
at least nine for one of three shifts, with no smaller cut
for that shift. The main count is a bound of \(7/5\) for the
expected number of three-vertex paths with equal exits meeting
a marked edge under a uniform nowhere-zero flow in a cubic
graph of girth at least six.

The estimate for the contraction uses both
[two-edge path contractions](FIVE_FLOW_TWO_SUMS.md#contractions-of-two-edge-paths)
inside \(a b c d\). The deletion argument sends a unit through
the retained edge \(bc\). It provides a way to test a smaller
cubic graph directly. The difficult case is simultaneous
rigidity of these smaller graphs.

## Background and conventions

A circular \(r\)-flow has positive values in \([1,r-1]\) in
some orientation, with outward minus inward sum zero at every
vertex. Its infimum parameter is \(\phi_c\). We call a real
circulation in \((1,4)\) strict. Scaling an \(r\)-flow for
\(r<5\) by \(5/r\) gives a strict circulation with margin
\(\eta=5/r-1\) at both bounds. Scaling a strict circulation
down slightly gives some \(r<5\).

[Esperet, Mazzuoccolo and Tarsi, Section 7.2](https://arxiv.org/pdf/1501.03774#page=27)
describe integer polygons for three-terminal capacities. We
keep four terminal divergences and use projections onto two
of them. For the strict modular formulation see
[Goedgebeur, Mattiolo and Mazzuoccolo, Proposition 2.3](https://arxiv.org/pdf/1804.00957#page=3).
Here a flow with real values in \((1,4)\) and conservation
modulo five also gives a strict circulation. With outward
incidence matrix \(B\), round \(x/5\) to a zero-one vector \(y\)
with the same integral boundary by
[circuit rounding](FIVE_FLOW.md#counting-and-lifting). Reverse
the negative edges of \(x-5y\). The same proof applies to the
closed box \([1,4]\), and a circulation in that box rounds to
an integral one by pushing on fractional circuits.

We use the [small-cut reduction](FIVE_FLOW_LOCAL.md#the-small-cut-reduction)
and the [girth bound](FIVE_FLOW_LOCAL.md#a-necessary-density-for-a-failed-ball).
In particular \(G\) is connected and simple, has girth at least
twelve and no cut below six with a cycle on each side. Any
nonempty induced forest of order \(n\) and \(j\) components
has \(n+2j\) exits, so every nonempty proper cut has at least
three edges. A cyclic cut of size six has no two edges at a
common vertex. Moving that vertex would preserve both cycles
and decrease the cut.

## Restoring edges along a trail

**Theorem 1 (restoration).** Let \(L\) be a connected spanning
subgraph of a finite loopless graph \(F\), with a strict
circulation \(x\) in some orientation. Suppose a trail in \(F\)
uses every edge outside \(L\). On each edge of \(L\) used by
the trail require
\[
  x_e<3\ \text{if traversed forwards},\qquad
  x_e>2\ \text{if traversed backwards}.                            \tag{1}
\]
Then \(F\) has a nowhere-zero integer five-flow.

Orient the missing edges along the trail and give them value one.
Add one unit along the trail on the used edges of \(L\). These
values remain strictly between one and four by (1). The total
divergence is now a unit at the start and its negative at the end,
or zero for a closed trail.

For each cut the room to increase the net outward sum on the
edges of \(L\) is
\[
           \sum_{\rm leaving}(4-x'_e)+\sum_{\rm entering}(x'_e-1)
\]
using the adjusted values. On nontrivial cuts it is positive by
connectivity and strictness. It is an **integer**, since \(x'\)
on \(L\) alone has integral divergence. Thus every cut permits
the return of a unit. More explicitly, the desired divergence
on \(L\) is minus that of the new edges, differing from the present
one by at most one on every cut. It satisfies both box inequalities
by the room bound and complementation. Integral
[cut routing](FIVE_FLOW_TWO_SUMS.md#circular-flows-and-a-unit-triangle)
gives the required integral values on \(L\). \(\square\)

With two missing edges joined by a single retained edge, one
direction on that edge always meets (1). More generally, for
three missing edges in alternate positions on a five-edge path,
the test fails on that path only when the two intervening edges
each allow just one direction and these disagree along the path.
In a fixed strict orientation of a graph failing the test for
every strict circulation, even the choice of these directions
cannot change. The strict box of circulations is convex, and a
change would pass through a value in \((2,3)\), allowing both
directions. This does not say that all orientations agree.

### Three shifts and their cuts

**Theorem 2 (outer deletions).** For \(G\) and \(a b c d\) as
above, put \(L=G-\{ab,cd\}\) without suppression. Both \(L\)
and \(H\) have circular flow number exactly five. On **every**
nowhere-zero mod-five flow \(w\) on \(L\), normalize by a
common multiplier so that \(w(bc)=1\) from \(b\) to \(c\).
For each \(s\in\{1,-2,2\}\) there is a cut separating \(a\)
from \(d\), with both shores connected in \(L\), as follows.
Read outwards from the side of \(a\).

* A cut avoiding \(bc\) has all readings \(s\) and size a
  positive multiple of five.
* A cut using \(bc\) is allowed only for \(s=2\). It reads
  \(-1\) on \(bc\) from \(c\) to \(b\) and \(2\) elsewhere.
  Its size is \(4\bmod 5\).

Call such a cut a blocking cut for the shift. The cuts for
\(1,-2\) are edge-disjoint.

Indeed \(L\) is connected by the cut bound. If it had a bridge,
some cut in \(G\) of size at most three would contain the two
disjoint deleted edges. A cut of size three isolates a single
vertex on one side by the forest formula, impossible. Suppression
therefore gives a smaller connected bridgeless cubic graph, with
a five-flow by minimality. Subdivision preserves circular flows in
both directions by conservation. Theorem 1 on the three-edge path
excludes strictness.

Give \(ab,cd\) value \(s\) along the path and increase \(bc\)
by \(s\). This has only the endpoint imbalance left. Direct the
available moves in \(L\) by allowing a traversal if adding \(s\)
in that direction keeps the current value nonzero. A directed
path from \(d\) to \(a\) would finish the flow on \(G\), impossible.
In the complement of the set reachable from \(d\), take the
undirected component containing \(a\). Its exterior is connected,
since all other components touch the connected reachable set.
All its outward readings now equal \(s\), since the reverse move
is blocked. Conversely any such cut prevents this return.

The updated value \(1+s\) on \(bc\) cannot be \(s\), and is
\(-s\) only for \(s=2\). In this last case if \(bc\) crosses,
it reads \(-1\) outwards on the original word, giving
\(2(k-1)-1=0\bmod 5\) for the cut size \(k\). Otherwise
\(ks=0\bmod 5\). Finally \(\{\pm1\},\{\pm2\}\) are disjoint.
\(\square\)

## The contraction of three edges

**Theorem 3 (overlap).** For \(K=G/(a b c d)\) as above,
\(\phi_c(K)\) lies in \([14/3,5]\). In every orientation with
a strict circulation the margin is limited by three inequalities
of total slack one. Up to reversal of the path or flow their cut
sizes are at least \(5,5,4\) or \(5,1,8\), respectively.

A five-flow on \(L\) gives one on \(K\) by ignoring the retained
middle edge and identifying the four vertices. For the other
bound let \(J=G-E(a b c d)\), keeping the four vertices as
terminals. It is connected, since every cut of size at most
three in \(G\) isolates a vertex and no vertex loses three edges.
In a fixed strict orientation of \(K\), consider **all**
circulations in its closed box. They give flows on \(J\) with
conservation off the four terminals.

Write \(x,y,z,t\) for the divergences at \(a,b,c,d\) after
adding fixed multiples of five. We can choose these translations
so that throughout the box
\[
 -1\le x,t\le1,\qquad 1\le y,z\le4,\qquad x+y+z+t=5 .             \tag{2}
\]
Indeed, at \(b,c\) there is one edge each, so translate an
incoming reading by five. At \(a\), a strict point with
divergence in \((1,4)\) modulo five would restore \(ab\) with
a strict modular reading. This gives a strict flow on the
contraction of \(b c d\), contrary to
[the two-edge theorem](FIVE_FLOW_TWO_SUMS.md#contractions-of-two-edge-paths).
Similarly \(t\) uses the contraction of \(a b c\).
Each strict range is connected, hence lies in one translate of
\([-1,1]\). The closed range follows by taking convex combinations
with a strict point and passing to the limit. The sum in (2) is
a multiple of five strictly between zero and ten at a strict
point, proving the normalization.

### The projection

For a terminal subset \(I\) the lower bound \(m_I\) on its
translated sum is the largest of the cut bounds
\[
                 \ell(S)=|\delta^+(S)|-4|\delta^-(S)|
\]
over shores with exactly those terminals, plus the corresponding
translation. These integer bounds, including the complementary
ones, describe the feasible set exactly by
[box routing](FIVE_FLOW_TWO_SUMS.md#circular-flows-and-a-unit-triangle).
Each integral feasible tuple lifts integrally. The projection
onto \(x,t\) has just integer bounds on \(x,t,x+t\). Indeed
identify \(b,c\) temporarily so only their combined divergence
is prescribed. Routing there recovers individual divergences
on separating them, integral if the prescribed pair is integral.
The projection has dimension two, since arbitrary divergence
changes of total zero can be routed along a tree in \(J\) and
small changes preserve the strict bounds.

At an integral point the three missing readings, up to sign,
are \(x,x+y,t\) modulo five, by summing along prefixes of the
path. They cannot all be nonzero. This gives the following
short list of restrictions on the projection.

* Neither \((1,1)\) nor \((-1,-1)\) occurs. At \((1,1)\) the
  middle zero would require \(y=4\), although \(y+z=3\).
  The other case follows by reversal of all currents.
  As the polygon has integer vertices, \(-1\le x+t\le1\).
* At \((1,-1)\) one must have \(y=4,z=1\). In fact
  \[
                          y+t\ge3                                \tag{3}
  \]
  throughout the box. To see this, fix \(x=1,t=-1\).
  The admissible interval of \(y\) has integer endpoints. Its
  lower endpoint must be four, since any smaller integer would
  lift to a full word of \(G\). The lower bounds on \(y\)
  come from \(y,x+y,y+t,x+y+t\). Three of these sums are
  strictly below \(4,5,4\), respectively, at a strict point
  for \(y,x+y,x+y+t=5-z\). Thus only \(m_{bd}=3\) can give
  the required lower endpoint.
* The opposite corner \((-1,1)\) would similarly give
  \(y+t\le2\). Thus at most one opposite corner occurs.

If no opposite corner occurs, after reversing all currents if
needed the polygon is
\[
                   x,t\ge0,\qquad x+t\le1 .
\]
Indeed the only possible lattice points are the origin and the
four axial neighbors. A pair of unit neighbors of opposite signs
on different axes would include their sum by the bounds on
\(x,t,x+t\), an excluded corner. Dimension two now forces the
triangle. Its three sides come from the cuts for \(a,d,bc\) with
minimum translated sums \(0,0,4\), respectively.

If an opposite corner occurs, choose signs so it is \((1,-1)\).
Then either \(x\ge0\) throughout or \(t\le0\) throughout. Otherwise
the integer extrema and the bounds on \(x,t,x+t\) give the
excluded corner \((-1,1)\). By reversing both the path and the
currents if needed we may take \(x\ge0\), retaining \((1,-1)\).
Its minimum is zero by integrality and dimension. Now the three
cuts for \(a,c,bd\) have minimum translated sums \(0,1,3\).
For \(c\) use the singleton cut, since \(c\) is a leaf of \(J\)
and \(z=1\) occurs. The last bound is (3).

### Why the last cut costs eight

In either case the three slacks sum to one by (2). The cut
sizes are congruent to their translated lower bounds modulo
five. This gives the required sizes immediately except for
a possible cut of size three realizing (3).

Suppose such a cut exists. Its shore \(S\) containing \(b,d\)
is connected. A terminal-free component makes a strictly negative
contribution to the lower bound by strict feasibility and could
be removed. Separate components containing \(b\) and \(d\)
would give a bound strictly below three, since \(y<4\) is
feasible and \(t=-1\) is feasible separately. The complementary
shore is connected by the upper-bound version. Indeed the
upper bound \(x+z\le2\) cannot be attained as a sum of separate
upper bounds, since \(x=1\) is feasible and \(z>1\) is feasible.

Restoring the three path edges gives a cut of size six in
\(G\), with two exits at \(b\). It cannot be cyclic. A forest
shore must therefore be a four-vertex tree, by connectivity
and cubicity. Its terminals \(b,d\) or \(a,c\) are at distance
at most three in the tree. The two edges of the original path
between them go through the opposite shore and complete a
cycle of length at most five, impossible. Thus this cut costs
at least eight.

At margin \(\eta=5/r-1>0\) each crossing contributes at least
\(\eta\) to its slack. Hence \(1\ge14\eta\) in either case,
giving \(r\ge14/3\). \(\square\)

### An endpoint check in one orientation

Here is a test of the first cut pattern \(5,5,4\). It is a
small example for the projection, without the girth and
connectivity assumptions on \(G\). Use the central tree and
the two pairs of branches \(p,q\) in the
[fourteen-link example](FIVE_FLOW_TWO_SUMS.md#why-a-change-of-orientation-matters).
Place the two branches of \(p\) at \(a\), those of \(q\) at
\(d\), and use branches \((0,6)\) at \(b\) and \((3,12)\)
at \(c\). Adding the path gives a cubic graph.

On the contracted graph give links \(1,6,12\) value \(-11\)
and the rest \(3\) towards the central tree. Branch sums have
magnitudes from 3 to 11, and the total is zero. Orient by the
signs and divide magnitudes by three. This gives a circular
\(14/3\)-flow. In its orientation the closed-box divergences
before translation have lower bounds \(0,5,-6\) for the
terminal groups \(a,d,bc\) from their link cuts. Consequently
at integral points at least one of the first two divergences
vanishes modulo five. No such point restores the path.
In contrast, put \(3\) on links \(0,1,2\) and \(1\) elsewhere
modulo five. The branch sums are nonzero and the divergences
at \(a,b,c,d\) are \(2,4,2,2\) modulo five, so all three path
edges can be restored. This shows the obstruction at equality
for one orientation only.

## Preserving cyclic connectivity for overlapping paths

**Theorem 4 (an internal family).** In \(G\) there are at least
six edges \(bc\) such that every choice of \(a,d\) completing
a three-edge path \(a b c d\) gives a graph \(H\) of girth
at least ten and cyclic edge-connectivity at least six. In
particular each of these smaller cubic graphs has circular
flow number five by Theorem 2.

First, the girth bound holds for every path. A cycle of length
at most nine in \(H\) would lift to one of length at most
thirteen in \(L\). The lifted cycle cannot contain both ends
of a deleted edge, since the edge would form a chord giving
a cycle of length at most seven in \(G\). Thus at most two
suppressed vertices are on the lift, making its length at most
eleven, impossible.

A cyclic cut of size at most five in \(H\) lifts to a cyclic
cut of the same size in \(L\), by extending along subdivided
edges with at most one crossing per path. Adding the two
deleted edges gives a cyclic cut of \(G\) of size six or seven,
crossing at least one of the deleted edges and necessarily
crossing both if the size is seven. If \(G\) has no such small
cyclic cut, every path works. There are more than six edges
by the girth bound.

Otherwise let \(X\) be a smallest shore by order of any cyclic
cut of \(G\) of size at most seven. Call vertices of \(X\) that
have a neighbor outside it ports. A path in \(X\) whose four
vertices are not ports will suffice.

### How another small cut can enter the shore

Write \(c(U)=|\delta_G(U)|\). Suppose the lifted cut with shore
\(Y\) splits \(X\). Name the four cells
\[
           A=X\cap Y,\quad B=X\setminus Y,\quad
           C=Y\setminus X,\quad D=V(G)\setminus(X\cup Y).
\]
Then \(|C|\ge |B|\), \(|D|\ge |A|\) by minimality of \(X\).
The opposite pairs satisfy
\[
       c(A)+c(D)\le c(X)+c(Y),\qquad
       c(B)+c(C)\le c(X)+c(Y).                                   \tag{4}
\]
The two differences on the right minus the left are twice
the numbers of edges \(BC\) and \(AD\), respectively.
Any cyclic cell inside \(X\) has cut size at least eight,
since the opposite shore contains the cyclic exterior of \(X\).

If \(B\) contains a cycle, then \(c(C)\le6\) and
\(|C|\ge |B|\ge12\), so \(C\) also contains a cycle. Thus
\(c(C)=6,c(B)=8,c(X)=c(Y)=7\), and there are no \(AD\) edges.
The symmetric conclusion applies if \(A\) contains a cycle.
Both cannot do so, since then
\(c(A)+c(B)=16=c(X)+2|E(A,B)|\) has the wrong parity.
Nor can both be forests, since \(c(A)+c(B)\le7+2\cdot7=21\)
would imply \(|X|\le17\), whereas \(|X|\ge34\) as proved below.

Take \(A\) to be the forest. Put \(p=|E(A,C)|\) and
\(q=|E(A,B)|\). Since there are no \(AD\) edges,
\(q-p=c(B)-c(X)=1\) and \(q\le7\).
For **each** component of \(A\), removing that component from
\(X\) leaves the cycle in \(B\) and the cyclic exterior. The
increase in the cut must be at least one and equals its
contribution to \(q-p\). Hence \(A\) is a tree, with
\[
                    |A|=p+q-2=2p-1\le11.                        \tag{5}
\]
There are no nonport leaves of \(A\). If such a leaf existed,
it would have two neighbors in \(B\), and adding it to \(B\)
would reduce \(c(B)=8\) to seven, violating minimality.
A singleton \(A\) has a port by (5).

Nor can two adjacent nonports both have degree two in \(A\).
Delete their joining edge in the tree. Each of the two parts
can be removed from \(X\) at cost at least one. For a part
\(U\) this cost is
\[
               |U|+2-2|E(U,C)| ,
\]
using cubicity and absence of \(AD\) edges. Thus
\(2|E(U,C)|-|U|\le1\). If the endpoint of the deleted tree
edge in this part is a degree-two nonport, removing that
endpoint from the part leaves a nonempty connected tree with
the same number of edges to \(C\). Applying the inequality
to that tree gives \(2|E(U,C)|-|U|\le0\). With two such
endpoints the two parts would give \(2p-|A|\le0\), contradicting
(5).

Since \(c(Y)=7\), the cut crosses both \(ab\) and \(cd\),
all four vertices being nonports in \(X\). Each of the two
vertices on side \(A\) therefore has degree exactly two in the
tree. If \(bc\) crosses too, one vertex of \(A\) has two
neighbors in \(B\), impossible. If \(b,c\in A\), these are
adjacent degree-two nonports, just excluded. If \(a,d\in A\),
their tree path has length at least nine by girth, since the
other two vertices are in \(B\). Both endpoints have a further
tree neighbor, requiring at least twelve vertices in \(A\),
again impossible. This excludes every lifted cut in question.

### Counting the middle edges

For the order bound take a shortest cycle in \(G[X]\) of
length \(g\ge12\). It has no chord. There are at most seven
exits from \(X\) in all. If \(p_0,p_1,p_2\) of them start on
the cycle, at distance one and at distance two inside \(X\),
the first two layers have respectively
\(n_1=g-p_0\) and \(n_2=2n_1-p_1\) vertices. Collisions or
extra edges up to and including edges inside the second layer
would give a shorter cycle, using a detour of length at most
five and at most half the original cycle. The same argument
for branches at one cycle vertex uses just the tree path
between them. There are \(2n_2-p_2\) edges to the third layer.
Each vertex there receives at most three. Hence
\[
 |X|\ge g+n_1+n_2+(2n_2-p_2)/3
      \ge g+(1+2+4/3)(g-7)\ge34.
\]
Let \(U\) be \(X\) without the ports. It has at least 27
vertices, and at most fourteen edges to the ports. Thus at
most fourteen vertices in \(G[U]\) have degree below three.
The other vertices supply at least \(3\cdot13=39\) incidences,
at most \(2\cdot14=28\) of which can meet the lower-degree
vertices. There are at least six edges with both ends of
degree three in \(G[U]\). Each supplies all four paths as
claimed. \(\square\)

## A bound for five equal exits

Call a three-vertex path uniform for a flow if the five edges
leaving its vertices have equal outward readings in \(\mathbb F_5\).

**Theorem 5 (a marked edge).** In a cubic graph of girth at
least six with a nowhere-zero mod-five flow, draw such a flow
uniformly at random. For a fixed edge \(uv\), the expected
number of uniform three-vertex paths meeting at least one of
\(u,v\) is at most \(7/5\).

Count at \(u\) the three paths centred there and the four
paths starting there whose first edge is different from \(uv\).
The analogous seven at \(v\) complete the list without duplication.
It suffices to bound the first expected count by \(7/10\).
No independence between counts will be used.

Consider the following eight vertices. Besides \(u,v\) take
the two children of \(u\) away from \(v\), and their four
children in turn. They induce a tree by girth. Label the ten
edges leaving it in pairs, first the two pairs below the left
child, then the two below the right child, finally the pair
at \(v\). Read outwards. For a tuple \(s\) of nonzero labels
of total zero write \(p,q,r,t,e\) for the five pair sums,
\(l=p+q\) and \(h=r+t\). The tree extends the tuple uniquely,
with full support precisely when all seven sums are nonzero.
Let \(I\) be the indicator of this condition.

At a valid tuple the number \(N\) of uniform paths in our
list of seven counts the constant rows among
\[
\begin{array}{lll}
 (p,q,r,t,e), & (p,q,h,s_8,s_9), & (r,t,l,s_8,s_9),\\
 (e,h,q,s_0,s_1), & (e,h,p,s_2,s_3),\\
 (e,l,t,s_4,s_5), & (e,l,r,s_6,s_7).
\end{array}
\]
Indeed each displayed entry is an exit reading, by conservation
on the branches. Numbering starts at zero.

### An integer certificate

Let \(\Omega\) contain all tuples as above with \(s_0=1\).
Let \(\chi_\pi\) indicate zero sum on each block of a partition
of the ten positions. The exterior count \(f(s)\) is nonnegative
and lies in the span of these functions by the
[partition lemma](FIVE_FLOW_CYCLE.md#exterior-counts).
This is the linear count method of
[Kochol, Section 4](https://www.mdpi.com/2227-7390/11/11/2570).
Normalization loses only a common factor four by scalar symmetry.

The [certificate](replay/check_five_flow_paths.py) supplies
a nonnegative function \(W\) for which, for every \(\pi\),
\[
 \sum_{s\in\Omega}
 \big[4126004\,I(s)(7-10N(s))-W(s)\big]\chi_\pi(s)=0.              \tag{6}
\]
The term with \(N\) is taken as zero when \(I=0\).
To read the 85 integer weights in the file, set \(W=0\)
when \(e=0\). Otherwise divide through by \(e\), sort each
pair, sort the two pairs within each of the first two arms,
then sort those arms. Append the sorted final pair. Interpret
the ten digits as a key, with weight zero for absent keys.
These symmetries compress only the weights. The check of (6)
uses **all** 52,429 normalized tuples and all 17,722 partitions
without singleton blocks. A singleton makes the summand zero.
The checker represents sets of tuples by bit masks. For each
block it builds the mask for zero sum by adding one position
at a time modulo five. Intersecting the block masks gives the
support of \(\chi_\pi\), so the check uses only integer counts.
The weights were found by linear programming and solving on
the resulting support over the rationals. No optimizer is
needed for the proof.

By linearity (6) holds with \(f\) in place of \(\chi_\pi\).
The right side after moving \(W\) across is nonnegative.
Dividing by \(4126004\sum fI>0\) gives the desired bound at
\(u\), proving the theorem. \(\square\)

## How often the blocking cuts must be large

**Theorem 6 (large cuts).** Take any one of the paths selected
in the proof of Theorem 4. For at least \(1/15\) of all
nowhere-zero mod-five flows on \(L\), there is a shift in
Theorem 2 for which **every** blocking cut has size at least
nine in \(L\) and at least eleven after restoring \(ab,cd\)
in \(G\). A cut of size nine in \(L\) then gives a cyclic
eleven-edge cut in \(G\).

To see this, first consider a blocking cut of size below nine.
If \(bc\) crosses, the cut has size four, with all three path
edges crossing in \(G\), so its restored size is six. It cannot
be cyclic since two exits meet at \(b\). Nor can a shore be a
tree on four vertices containing \(a,c\) or \(b,d\), by the
short cycle argument in Theorem 3. Thus this case is impossible.

Otherwise the size is five, and just one deleted edge crosses,
so the restored size is again six. A cyclic cut of size six
cannot split the selected path. In the case with a smallest
shore \(X\) this follows from (4) and the argument immediately
following it, which forces any splitting cyclic cut of size
at most seven to have size seven. Thus one shore in \(G\)
is a four-vertex tree. It cannot contain \(b,c\), since then
it would also contain one of \(ab,cd\) internally. Deleting
that edge would disconnect the tree, contrary to connectedness
on both sides in \(L\). The tree therefore contains exactly
one of \(a,d\) and neither middle vertex.

In \(H\) mark the edges resulting from suppression at \(a,d\).
They are distinct and each comes from just one degree-two
vertex, by girth in \(G\). Suppress that one vertex in the
tree just found. The remaining three vertices induce a path
meeting the corresponding marked edge. If the suppressed
vertex was a leaf, that edge is now an exit, with the old
reading by conservation. If it had degree two in the tree,
the marked edge is internal. Either way all five exits have
the same reading. For a given mark and a given three-vertex
path the original tree is recovered by adding back the specified
outer vertex. Hence it accounts for at most one shift, since
the outward reading from the side of \(a\) determines the shift.

Under suppression the uniform measure on full-support flows
is preserved. Normalization at \(bc\) does not affect which
paths are uniform. By Theorem 5 the expected number of shifts
admitting a cut below nine is at most
\[
                          2\cdot 7/5=14/5.
\]
Thus the proportion on which all three admit such a cut
is at most \(14/15\). For the remaining flows a cut avoiding
\(bc\) for the indicated shift costs at least ten, rising to
at least eleven in \(G\). A cut using \(bc\) costs at least
nine, rising to at least eleven. At nine, a forest shore in
\(G\) would be a tree of order nine joining \(a,c\) or \(b,d\)
by a path of length at most eight. Adding the two-edge path
outside the tree violates girth twelve. \(\square\)

## What is left

A single strict circulation on one of the graphs \(H\)
would finish the five-flow construction. Even in the absence
of strictness it suffices to find a word on one deletion for
which one shift has no blocking cut. Theorem 6 rules out an
explanation by small cuts alone on each of at least 24 paths.
It leaves cuts with arbitrarily many exits. The argument does
not show that the larger cuts are cyclic in general, or that
the four choices about a middle edge are incompatible.
The contraction estimate also leaves the interval from \(14/3\)
through five.

## Replay

From the repository root run

    python3 research/combinatorics/replay/check_five_flow_paths.py

The Python checks cover the shift arithmetic, normalized
four-terminal bounds, link assignments, small-cut arithmetic
and (6). The projection check finds 86 systems with no opposite
corner and 24 with one after the indicated filters. These are
integer bound systems, with no assertion of realizability.
Theorem 5 uses the finite certificate. As a control, the
all-ones word has seven nonzero branch sums and just the
first row constant, giving score \(-3\). Five copies of
\((1,4)\) give score zero by invalidity. The internal Python
3.12.3 replay passed (6), and increasing the first weight
by one in memory caused rejection. The deductions for
arbitrary graphs are written proofs.
