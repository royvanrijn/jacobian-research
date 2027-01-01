# A nine-cut from two ten-cuts in the six-odd-cycle problem

Let \(G\) be a connected bridgeless loopless cubic multigraph with
cyclic edge-connectivity at least seven. Fix a spanning 2-factor \(F\)
with exactly six odd cycles and put \(M=E(G)\setminus E(F)\).
Assume **some edge of \(M\) joins different odd cycles**. This includes
the nonempty stars and the triangle left by the
[two-edge theorem](FIVE_FLOW_ODD_SIX.md#two-edges-and-the-six-cut-exclusion).
The factor need not minimize oddness.

We use the [marking construction](FIVE_FLOW_FOUR_PAIRS.md#marks-and-cuts).
Choose any such direct edge \(e\). Take a matching \(N\) in \(F\)
covering all vertices except one vertex on each odd cycle,
called its mark.
The components of \(R=E(F)\setminus N\) are pairs and six triples,
each a path centred at a mark. Its other vertices are the tips.
A set is closed on \(R\) if it is a union of these components.
The graph \(H=M\cup N\) consists of even cycles and three odd-length
paths. Write \(P_i\) for the two marks at the ends of path \(i\).
Require the first path to be \(e\) and all four tips at \(P_3\) to
lie on cycle components of \(H\). Such choices exist for every
\(e\) and every choice of \(N\) on the even factor cycles, by the
construction just cited.

Write \(c(U)=|\delta(U)|\). A cyclic cut has a cycle on both shores.
Call a shore a *candidate* if it is closed on \(R\), contains exactly
one mark of \(P_2\) and one of \(P_3\) and no other marks, and has
six exits of \(M\) and four of \(N\). Require in addition at least
30 vertices on each side.

**Theorem 1 (difference of ten-cuts).** Suppose \(G\) has girth at
least nine and no cyclic cut of size seven or eight closed on \(R\).
Both hypotheses hold automatically at cyclic connectivity at least
nine. If \(G\) has no nowhere-zero five-flow, then for every choice
above satisfying the hypotheses the following hold.

1. All four pairs between \(P_2\) and \(P_3\) occur on candidates.
2. There are two candidates \(X,Y\) sharing exactly one mark with
   \(|X\setminus Y|,|Y\setminus X|\ge10\) and, after interchanging them
   if necessary,
   \[
        c(X\setminus Y)=9,\qquad c(Y\setminus X)\in\{9,11\}.
   \]
   Both sides of the nine-cut have at least **33 vertices**.
   It is closed on \(R\), misses \(e\), and isolates one mark
   of \(P_2\cup P_3\) from the other five.

Thus it suffices to rule out the indicated differences for one
marking satisfying the hypotheses. At connectivity nine this allows arbitrary nine-cuts
around short cycles, arbitrary three-against-three splits of the
marks and arbitrary nine-cuts crossing \(R\). In particular, if
every cyclic nine-cut has a shore of order nine, the conclusion
is a five-flow. For comparison the
[earlier four-pair condition](FIVE_FLOW_FOUR_PAIRS.md#marks-and-cuts)
does not impose a common arrangement on the witnessing ten-cuts.

[Steffen, Theorem 2](https://arxiv.org/pdf/math/0607077v2#page=2)
uses separation of odd cycles in a minimum factor, with threshold
twelve at oddness six.
[Mazzuoccolo and Steffen, Theorem 1.2](https://arxiv.org/pdf/1412.5398#page=2)
treat oddness at most four at connectivity six. We use
[changes of path signs](https://arxiv.org/pdf/1412.5398#page=4)
and compare four failing cuts at once. The proof needs the sizes
of their intersections, as well as which marks they separate.

## Sizes of shores

At cyclic connectivity nine the girth is at least nine. Indeed a
shorter cycle has fewer than nine exits and misses an odd factor
cycle. Every vertex of the short cycle uses at least one factor
edge on it, so each factor cycle visited contributes at least two
vertices.

We give the size estimates under the stated girth and connectivity
hypotheses. A forest on \(h>0\) vertices has at least \(h+2\) exits.
For a cyclic cut with a shore of order \(h\) and boundary \(k\)
we will use
\[
\begin{array}{c|c|c}
 k & \text{assumption} & \text{conclusion}\\ \hline
 9 & h>9 & h\ge33\\
 10 & h>10 & h\ge30\\
 11 & h\ge15 & h\ge25 .
\end{array}                                                        \tag{1}
\]
Remove vertices of internal degree at most one from that shore
until the minimum degree is two. Each removal decreases the
boundary by at least one, preserving a cycle on each side.
The new order \(n\) and boundary \(l\) satisfy \(n-l\ge h-k\)
and \(7\le l\le k\). No closure condition is needed during pruning.

Here is the walk estimate, related to the odd-girth bound in
[Alon, Hoory and Linial, Theorem 1](https://web.math.princeton.edu/~nalon/PDFS/ahl1.pdf#page=2).
Exactly \(l\) vertices of the remaining graph have degree two,
the rest degree three. Starting with a uniform directed edge and
continuing uniformly without immediate reversals keeps the current
directed edge uniform. Each possible next edge receives equal
total probability from its predecessors. The chance to extend at a
degree-three vertex is \(\alpha=3(n-l)/(3n-l)\).

Count nonbacktracking walks from a uniform vertex through length four.
Their endpoints are distinct for each start by girth. For length
\(j+1\) the mean count is \((3-l/n)\mathbb E 2^{J_j}\), where
\(J_j\) counts degree-three vertices at the \(j\) extension steps
of the directed-edge experiment. Indeed an individual walk in
that experiment has probability \(2^{-J_j}/(3n-l)\).
With \(T(t)=2^{\lfloor t\rfloor}(1+t-\lfloor t\rfloor)\),
convexity and \(\mathbb E J_j=j\alpha\) give
\[
                    n\ge1+(3-l/n)\sum_{j=0}^3 T(j\alpha).          \tag{2}
\]
For \(l=7,8,9,10\), substituting \(n=l+2,l+4,\ldots\) in (2)
gives first possible orders \(37,36,33,30\), respectively.
For \(l=11\) starting at 15, equality occurs at 15 and the next
possibility is 25. Parity follows from cubicity.

Equality at 15 is impossible. Here \(1<3\alpha<2\), so equality
in the interpolation bound requires \(J_3\in\{1,2\}\) on every walk.
Thus no three consecutive degree-two vertices occur. Suppressing
the eleven degree-two vertices leaves four degree-three vertices
joined by six paths of length at most three. No separate cycle of
degree-two vertices is possible. Loops and parallel edges after
suppression contradict girth, so the resulting graph is \(K_4\).
The four triangles lift to cycles of total length
\(2(3\cdot15-11)/2=34<36\), impossible. This proves (1).

## Four comparisons

Assume no five-flow exists. No two disjoint pairs of odd cycles
are joined directly, by the two-edge theorem. In particular there
are no edges between different odd cycles belonging to the four
marks off \(e\).

Give the vertices signs alternating on \(H\). By
[integral routing](FIVE_FLOW_SIGNS.md#from-signs-to-flows)
and [lifting](FIVE_FLOW.md#counting-and-lifting), for every signing
some shore \(S\) has \(5\sum_{v\in S} b_v>3c(S)\).
By [the classification](FIVE_FLOW_ODD_SIX.md#the-four-kinds-of-failure)
only row D is possible. Each such shore is closed on \(R\), has
seven exits in \(M\) and four in \(N\), contains exactly the three
positive marks and has the positive end inside on every exit.
Its complement has the same properties with signs reversed.
Each side contains a whole odd cycle and two other triples, so has
at least 15 vertices, hence at least 25 by (1).

Use four tests indexed by bits \(1,2,4,8\). Write subsets of bits
as single hexadecimal digits. A sign label records in which tests
a vertex is positive. Give the endpoints of the three paths the
respective complementary labels
\[
                       (3,C),\quad (5,A),\quad (9,6).
\]
On each cycle of \(H\) alternate \(9,6\), choosing the phase so
that a specified tip of the mark labelled \(9\) has sign label \(6\).
For each test choose a failing shore. Now label each vertex by its
**membership** in the four shores. This second label agrees with
the sign label at marks, and is constant on each pair or triple
of \(R\). A cell consists of all vertices of one membership label.
A string of digits denotes the union of the indicated cells.

Compare tests 1 and 2, reversing the signs of the second and
complementing its shore. The signs now differ only at the two
ends of \(e\). Do the same for tests 4 and 8. The intersections
and common outsides in these comparisons give the four sets
\[
                  159D,\qquad 89AB,\qquad 4567,\qquad 26AE.         \tag{3}
\]
Each has exactly two marks, one from each of \(P_2,P_3\).
For completeness, in either comparison the sum of the two new
boundaries is at most \(22-2=20\), by the cut identity since \(e\)
joins the two differences. For the intersection, cancellation in
the two matchings gives \(s,s-2\) exits in \(M,N\) respectively,
where \(s\) is the common sign sum on the intersection. Every exit
has positive end inside, as it crosses one of the compared shores
and is different from \(e\). The second count is even as it counts
all crossing factor edges. Thus the boundary is \(2\bmod4\).
The common outside has the same property by reversal. Each has
at least six vertices and its complement at least twelve. By
the forest bound and connectivity each costs at least seven,
hence at least ten. Both cost ten with six and four exits.

## Small or large

Each set in (3) consists of just two triples or is a candidate.
By (1) and the complement's four triples, it suffices to exclude
orders eight and ten.

At order eight the induced graph is a tree by girth and cubicity.
The extra pair joins the two triples. At order ten it has ten
edges and is connected and unicyclic. Indeed any cycle uses at
least nine vertices and there is no room for a chord or a second
cycle by girth. Contract the two triples and two pairs. The cycle
must visit all four blocks since omitting one leaves at most eight
vertices. There are no edges between the triples, so the blocks
alternate around the cycle.

In either case each extra pair joins both triples by edges of
\(M\). A joining edge in \(N\) would put the pair on that triple's
odd cycle and force a direct connection to the other odd cycle.
Take a joining edge at the triple of \(P_3\), viewing the set
as the common inside by reversal if necessary. Its endpoint there
has the same sign in both tests. A mark is positive, and a tip
is positive too since its \(N\)-edge leaves the set. The endpoint
in the pair is therefore negative in both tests. Its \(N\)-edge
must stay inside, impossible since the joining edges already
account for all internal edges outside \(R\).

Both sets containing 9 are candidates. Indeed the specified tip
has the opposite sign to the mark in every test. Its two neighbors
in \(H\) must have membership label 9 too. When the tip is negative
inside it cannot have an exit, and when positive outside it cannot
have an edge entering. Girth excludes either neighbor from its own
triple, and no other triple has this label. Thus the cell 9 alone
contains more than its triple. The choice of which endpoint of
\(P_3\) receives label 9 was arbitrary. This proves part 1.

## Differences and the remaining cells

For two candidates from (3) sharing one mark we have
\[
 c(X\setminus Y)+c(Y\setminus X)
 =20-2|E(X\cap Y,V(G)\setminus(X\cup Y))|.                         \tag{4}
\]
If both differences have at least ten vertices, each boundary is
odd by the one mark and closure on \(R\). Each is at least nine
by the forest count and the cut hypotheses. Thus one is nine
and the other nine or eleven. The nine-cut is cyclic with both
sides larger than nine and (1) applies on both sides. Since
both candidates avoid the ends of \(e\), so does their difference.
This proves part 2 in this case.

Suppose then that for every such pair at least one difference
has at most nine vertices. Comparing \(159D,89AB\) forces their
intersection, cell 9, to have at least \(30-9=21\) vertices.
If both \(4567,26AE\) are candidates then cell 6 likewise has
at least 21 vertices. Comparing \(159D,4567\) would now give
two differences of order at least 21. So one set containing 6
is small. We can assume it is \(26AE\) by interchanging bits
1 with 8 and 2 with 4 simultaneously. This preserves 9 and
interchanges the two ends of each of the first two paths.
Consequently 2 and E are empty and 6 and A are single triples.

Call a cell large when it has at least **seven** vertices.
If \(4567\) is small, cells 4 and 7 are empty. If it is a
candidate then \(159D\setminus4567\) contains cell 9. Hence
\(4567\setminus159D=467\) has at most nine vertices. Cell 5
has at least 21, and cells 4 and 7 together have at most six.
Thus the large labels in either case belong to
\[
                       0,1,3,5,8,9,B,C,D,F.                         \tag{5}
\]

Here is the coverage argument for the final count. Each side
of a test contains exactly one set in (3). If that set is a
candidate, some cell on the side is large since \(30>4\cdot6\).
Otherwise it consists of six vertices, leaving at least 19 on
the side in four other cells. If \(4567\) is small too, one
of those four cells is empty in every such side, and
\(19>3\cdot6\). If \(4567\) is a candidate, a side without a
large cell must contain \(26AE\). Its remaining cells are
\(048C\) or \(37BF\), and **all four are occupied** since three
can hold at most 18.

Select an inclusion-minimal subset of the large labels retaining
both values in every bit where both occur among large labels.
Require it to contain 9, and if some bit is constant require it
also to contain 5. In this latter case both 5 and 9 are large by
the preceding argument. Call the selected set the case. The first
ten rows of the table below cover the 18 cases with all bits varying.
The last seven cover the others. For the first group, enumerate
subsets of (5) containing 9 and covering both values in every
bit. Discard a subset if any digit other than 9 can be removed
while keeping this property.
For the constant-bit cases start with 5 and 9. The only possible
missing sides have remainders \(048C,37BF\). At most one extra
label is needed, from just one of these two remainders and
subject to (5).

## The cut sums

On the left of the table sum the boundaries of the indicated
cell unions, counting repetitions. Bound each summand below
by the following rules.

* The four sets (3) have boundary ten.
* Any other listed union meeting the case has size at least seven
  and includes at most three labels. Its complement contains at
  least three triples. The forest count and the cut hypotheses
  give at least nine exits for an odd number of marks and ten
  for an even number.
* A remaining singleton mark label contributes at least five
  by its triple. A remaining unmarked singleton occurs only in
  an occupied remainder on a missing side and contributes at
  least four by its pair.

On the right a single digit denotes the **test** of that bit,
costing eleven. Four digits denote one of (3), costing ten.
In every case the left sum plus the extra column is bounded
above by the right sum. Nevertheless the lower bounds just
given, plus the extra column, strictly exceed the right sum.

<!-- begin cut sums -->
| Cases | Left | Right | Extra |
| --- | --- | --- | ---: |
| 09F | 26AE 0 3 F 59 | 1 2 4 8 | 0 |
| 39C | 3 5 9 9 A C 367 46C | 1 2 4 8 159D 89AB | 0 |
| 0359 059B 09BD 3589 389D | 6 08 3B 5D | 1 2 4 | 1 |
| 039D | A 04 37 9D | 1 2 8 | 1 |
| 09BC | 26AE 0 3 5 9 CF | 1 2 4 8 | 0 |
| 189F 19BC 59BC 59CF | 6 15 8C BF | 1 2 8 | 1 |
| 19CF | A 19 4C 7F | 1 2 4 | 1 |
| 389F | 5 9 F 8A 346 | 1 4 8 159D | 1 |
| 589B 189BD | 6 8 B 15D | 1 2 89AB | 0 |
| 589F | 3 F 45 89 | 2 4 8 | 1 |
| 59 | 26AE 3 5 9 C 0 F | 1 2 4 8 | 0 |
| 059 | 0 C 57 9B | 1 4 8 | 1 |
| 359 | 26AE 5 9 C 3F 0 | 1 2 4 8 | 0 |
| 589 | 26AE 3 3 3 5 5 5 6 6 9 C 08 89A 89C 8AC F F F | 1 2 4 8 1 2 4 8 1 2 4 8 | 5 |
| 59B | 26AE 3 5 5 5 6 6 9 C C C BF 39B 3AB 9AB 0 0 0 | 1 2 4 8 1 2 4 8 1 2 4 8 | 5 |
| 59C | 26AE 3 5 C 09 F | 1 2 4 8 | 0 |
| 59F | 3 F 45 89 | 2 4 8 | 1 |
<!-- end cut sums -->

For instance in case \(0359\) the four left terms cost at least
\(5+10+9+9=33\). The three tests on the right cost 33 together,
and the direct edge contributes one more unit on the right
than on the left. To check the inequalities, consider each
unordered pair of different labels outside \(2,E\). Count the
listed sets on each side separating the pair, using test bits
on the right. Right minus left is always nonnegative and is at
least the extra column for the pair \(3,C\). Summing over edges
proves the comparison since \(e\) joins \(3,C\). Edges inside
a cell contribute zero. This exhausts the cases and proves the
theorem. \(\square\)

## Checking the argument and its limits

Run `python3 research/combinatorics/replay/check_five_flow_nine.py`
from the repository root with assertions enabled. The checker
uses the displayed table directly. It verifies the substitutions
in (2) with rational arithmetic, the four sets and remainders,
the case enumeration, and all \(25\binom{14}{2}=2275\)
coefficient comparisons with integer arithmetic. The smallest
contradiction margin is one. The reduction from graph cuts to
these checks is a written argument.

For a test independent of the marking, at cyclic connectivity
nine fix \(e\) and list cyclic nine-cuts with both shores of
order at least 33 missing \(e\). On the two odd cycles meeting
\(e\) require all crossing factor edges to belong to the matching
missing the endpoint of \(e\). Discard cuts whose crossing factor
edges on any one even cycle cannot all lie in a single alternating
matching. If \(r(B)\) counts the even cycles split by a remaining
cut \(B\), failure requires
\[
                              \sum_B 2^{-r(B)}\ge1 .
\]
Indeed each independent uniform choice of the even matchings
extends to a marking and needs a surviving cut, and a given cut
survives those choices with probability \(2^{-r(B)}\).
Count cuts up to complement. The test applies separately to
each direct edge.

The argument leaves open whether the required differences can
persist for every marking. At connectivity seven and eight it
also leaves open the cases of smaller girth or cyclic seven-
or eight-cuts closed on \(R\). The case
with no direct edge lacks the four comparisons used in (3).
