# A positive middle assignment and an adjacent side

The [continuation bound](KEMPE_CONTINUATION.md) leaves a possible
positive contribution at a branching seven with a six in its
two-position gap. If a positive assignment arrives in the middle,
we can charge half of it to each side. The key is to test the
middle neighbour and one side neighbour together.

## The local inequality

Work in a least counterexample completed to a simple sphere
triangulation. Let \(H\) be induced by the vertices of degree at
least seven, called high vertices. Suppose **all high vertices are
sevens and \(H\) is triangle-free**. There are at most three high
neighbours on a seven's link, since these positions are independent.
Write \(A\) for the vertices of \(H\) with at most two high neighbours
and \(J\) for those with three.

At \(y\in J\) write the link as
\[
                         Z,\ a,\ X,\ b,\ T,\ c,\ d .
\]
Here \(X\) is the high neighbour in the middle, \(Z,T\) are the
two high neighbours on the sides, and the other positions have
degree five or six. Write \(h=h(y)\) for the number of sixes among
\(c,d\). We use \(a=5\), for instance, to specify the degree at \(a\).

Use the [signed assignments](KEMPE_PATHS.md#the-division-at-a-seven)
\(p(u,y)\) from \(u\in A\) to a high neighbour \(y\). The two tips
of \(uy\) are the opposite vertices on its incident faces. At a
five-tip read the link as \(u,y,i,j,k\). Let \(g(uy)\) count such
tips with \(i,k\) high and \(\beta(uy)\) those with \(i,k\) low and
\(j\) high. Put
\[
                  R(u,y)=p(u,y)+g(uy)/2-\beta(uy).
\]

**Theorem (Transfer to an adjacent side).** If \(h\ge1\),
\(X,Z\in A\) and \(p(X,y)>0\), then
\[
                        2R(Z,y)+R(X,y)\le h.                     \tag{1}
\]
In particular \(R(Z,y)\le h/2-1/2\), improving to \(h/2-1\)
when \(p(X,y)>1\). If also \(T\in A\), then
\[
               -h+R(X,y)+R(Z,y)+R(T,y)\le0.
\]

**Proof.** The two tips \(a,b\) at the middle edge each have a
high flank on the \(y\) side. Thus \(\beta(Xy)=0\), so \(R(X,y)\)
is at least \(1/2\) and at least \(3/2\) in the second case. Since
\(2R(Z,y)\) is integral, (1) gives the individual bounds.
Adding (1) and its reflection and dividing by two gives the
last assertion.

## Testing the two assignments

Use the [two-star construction](KEMPE_CHAIN.md#testing-the-exterior)
at \(Z,y\). The ten-cycle, starting at \(d\), has word
\[
                  w=(d,s_1,s_2,s_3,s_4,a,X,b,T,c).
\]
Read the links at \(Z,X\), omitting \(y\), in the respective orders
\[
           s=(d,s_1,s_2,s_3,s_4,a),\qquad x=(a,t_1,t_2,t_3,t_4,b).
\]
Use 7 for a high vertex, 5 and 6 for low degrees and 4 for a
private five, one whose only high neighbour is its centre.
The [checker](replay/check_kempe_transfer.py) regenerates the
[oriented sides at members of \(A\)](KEMPE_PATHS.md#local-verification).
Each of \(s,x\) is among the 202 with low tips. At \(a=5\) the
link is \(y,Z,s_4,t_1,X\), so \(s_4,t_1\) cannot consist of one
private five and one high vertex.

Choose both words with the same \(a\), observing this restriction,
and take each degree for \(c\). Keep \(h\ge1\) and \(p(X,y)>0\).
Before the possible deduction at \(d\), the doubled terms are
\[
\begin{aligned}
 L &=2p(Z,y)+{\bf1}_{a=5,\ s_4=7},\\
 M &=2p(X,y)+{\bf1}_{a=5,\ t_1=7}+{\bf1}_{b=5,\ t_4=7}.
\end{aligned}
\]
Indeed \(c\) is low, so only \(a\) can count for \(g(Zy)\), and
\(X\) is high, so only \(d\) can count for \(\beta(Zy)\).
It suffices to test the cases with \(2L+M-2h>0\). A unit of
\(\beta(Zy)\) reduces this discrepancy by four.

In each test delete the indicated vertices and construct their
paths of contacts with the exterior walk. Use
[all subsets of paired intervals](KEMPE_MIXED.md#checking-full-interval-support)
on this walk, allowing repeated vertices. A complete ranking rules
out the disk. Otherwise, for each edge incident with \(Z\) or \(y\)
require an unranked state with a filling having just that edge
improper. This follows by
[contracting the edge](KEMPE_CHAIN.md#testing-the-exterior) in the
least counterexample. An inconclusive disk excludes nothing.

First delete \(Z,y\) and the low positions of \(w\), reading marks
as fives. Each deleted position of degree \(D\) gives a path of
\(D-4\) edges, or \(D-5\) at a common tip. Use three further
tests on these two stars.

* When \(d=5\) and \(s_1\) is low, the
  [outside neighbour test](KEMPE_CONTINUATION.md#verifying-the-local-facts)
  at \(d\) can force this neighbour high. This contradicts a
  private mark on \(s_1\) and otherwise gives \(\beta(Zy)=1\).
* At \(a=t_1=5\) delete \(t_1,X\) together by the
  [pair rule](KEMPE_FORK.md#extra-information-from-the-middle-edge).
  This uses only the known degree five beyond \(a\) and the degree
  seven at \(X\).
* On rims of length at most fifteen also test the
  [two outer neighbours of a private five](KEMPE_CHAIN.md#testing-the-exterior)
  at each marked \(s_i\). Use a mark for exclusion only if all
  its prescribed path lengths give exclusions.

### Adding the middle neighbour

For the remaining words return to the initial two stars and
delete \(X\). Its three earlier deleted neighbours are \(a,y,b\),
so the new path consists of \(t_1,t_2,t_3,t_4\) in order.
Extend the [three-centre argument](KEMPE_CONTINUATION.md#adding-the-middle-neighbour)
to both possible degrees at \(a\).

The two stars at \(X,y\) give the contacts of the \(t_i\) with
the link of \(y\). A coincidence \(s_j=t_i\) would give an induced
quadrilateral through \(Z,y,X\). An edge \(s_jt_i\) gives an
induced pentagon through these centres. Its
[compulsory apex](KEMPE_RINGS.md#choosing-the-class-at-a-degree-five-vertex)
must be a common tip of \(Z,y\) adjacent to \(X\), hence \(a\).
The induced links of \(Z,X\) now force \(j=4,i=1\). On the link
of \(a\) the positions \(s_4,t_1\) are consecutive precisely when
\(a=5\). Thus the extra edge is present exactly in that case.

The four counts of earlier deleted neighbours, including \(X\),
are consequently
\[
             2+{\bf1}_{a=5,\ s_4\text{ deleted}},\quad 1,\quad 1,\quad 2 .
\]
Delete low positions among the \(t_i\). Their only mutual edges
are consecutive ones by the induced link of \(X\). Each position
of degree \(D\) with \(l\) earlier contacts and \(m\) newly deleted
neighbours gives a path of \(D-l-m-1\) edges.

To cover several pairs of words with one disk, allow a mask to
retain low positions among the eight \(s_i,t_i\), keeping at least
one deletion on each arc. These masks use no path lengthening.
The checker first tries masks covering at least four pairs on
rims of length at most fifteen, then raises the limit to sixteen.
For the outstanding pairs it tests the full construction with
all low positions deleted.

### One more outside vertex

The checker verifies the following alternatives for every marked
case left by the full construction.

* **At \(a=6\)** we have \(d=5\) and \(s_1\) private. The outside
  neighbour \(u\) of \(d\) has only \(s_1,d,c\) as earlier contacts.
  This holds on the ten-cycle by the
  [second rings](KEMPE_CHARGE.md#a-uniform-boundary-computation)
  at \(Z,y\). In particular \(u\) misses \(X\), so it cannot be
  any \(t_i\). A further edge \(ut_i\) gives the induced pentagon
  \(u,d,y,X,t_i\). Its apex must be a common tip of \(y,X\)
  adjacent to \(d\), and neither qualifies. Since \(s_1\) is
  private, \(u\) is low. Use a two-edge path at \(u\),
  [lengthening from one](KEMPE_CHAIN.md#testing-the-exterior)
  if necessary.
* **At \(a=5\)** both \(s_4,t_1\) are low and at least one is
  private. Delete the tip \(u\) of \(s_4t_1\) other than \(a\).
  It must be a six. Indeed \(u\) is low, and on the link of the
  private five it is nonconsecutive with the five \(a\). The
  [positive-charge theorem](KEMPE_CHARGE.md#the-charge-and-the-comparison)
  forbids two such fives.

  The contacts of \(u\) are \(s_4,t_1\), also \(s_3\) if \(s_4=5\)
  and \(t_2\) if \(t_1=5\), counting only deleted positions.
  Indeed \(u\) is outside the link of \(y\), since the only
  neighbours of \(s_4\) on that link are \(Z,a\) and \(Z\) misses
  \(t_1\). Thus \(u\) is outside the links of \(Z,X\) as well,
  since otherwise there would be a second edge between exclusive
  positions. The second rings at \(Z,X\) give the stated contacts.
  For instance, on the link of \(s_4\) the consecutive positions
  \(s_3,Z,a,t_1,u\) close up exactly at degree five.
  The only possible further deleted contact is \(c\). An edge
  \(uc\) gives the induced pentagon \(u,s_4,a,y,c\). Its apex must
  be \(Z\), the only common neighbour of \(y,a\) adjacent to
  \(s_4\). But \(Z\) misses \(c\). This verifies the contact list
  even when \(u\) has four earlier contacts and the resulting
  path has just one edge.

All final disks give complete rankings, proving (1). \(\square\)

## Replay and remaining charge

Run with CPython 3.12.3 and g++ 13.3.0 from the repository root.

~~~sh
python3 -B research/combinatorics/replay/check_kempe_transfer.py
~~~

After regenerating the marked sides the checker runs the
[all-subset solver](replay/check_kempe_subsets.cpp) with four
OpenMP threads. It checks every output index and the endpoints
of each reported missing edge. Of 5,389 marked cases the
two-centre tests leave 1,539, giving 955 distinct degree pairs.
The masks reduce these to 156 pairs and the full three-centre
test leaves 40.

| Test | Complete ranking | Missing required error | Inconclusive | Largest rim |
|---|---:|---:|---:|---:|
| Two centres | 20 | 43 | 146 | 16 |
| Low outside neighbour at \(d\) | 23 | 33 | 10 | 16 |
| Pair deletion at \(a\) | 28 | 28 | 34 | 16 |
| Private five | 3 | 7 | 49 | 16 |
| Three-centre masks | 38 | 31 | 314 | 16 |
| Full three-centre test | 112 | 4 | 40 | 18 |
| Additional vertex at \(d\) | 12 | 0 | 0 | 18 |
| Additional vertex at \(a\) | 28 | 0 | 0 | 17 |

This internal calculation pays the whole branch in the
[continuation sum](KEMPE_CONTINUATION.md#starting-charge-and-local-bounds)
when the middle assignment is positive, \(h\ge1\) and all three
high neighbours lie in \(A\). Then \(\epsilon(y)=0\) and the branch
can receive no continuation from another branch. If a side lies
in \(J\), (1) controls the other side when it lies in \(A\).
Accounting for transfers between branches remains a separate
obligation, as do high triangles and vertices of higher degree.
