# Removing higher leaves from the path sum

The [division along paths of sevens](KEMPE_PATHS.md) assigns
charge to each end of a path. If an end meets a leaf of higher
degree, a positive assignment there forces a deficit at the leaf
large enough to absorb it. The key is to test the two links
together. The assignment restricts one link, and the absence of
a sufficient deficit would force a matching on the other.

There is a second issue even without a positive assignment.
The [earlier bound at a leaf](KEMPE_FRINGE.md#one-high-neighbour)
subtracts a correction for runs of fives. The path sum spends the
same units on edges elsewhere. Three more tests allow us to drop
the correction here.

## Absorption at a leaf

Work in a least counterexample completed to a simple sphere
triangulation. Let \(H\) be induced by the vertices of degree at
least seven, called high vertices. Write \(d\) for full degree
and \(q\) for degree in \(H\). At a high vertex let \(k\) count
its five-neighbours and \(r\) its private five-neighbours, those
having just one high neighbour. Put
\[
                        W=k+r-2(d-6).
\]
Use the [signed assignment \(p(x,y)\)](KEMPE_PATHS.md#the-division-at-a-seven)
from a seven \(x\) to its high neighbour \(y\).

**Theorem (Removing higher leaves from the path sum).**
If \(d(y)\ge8\) and \(q(y)\le1\), then \(W(y)\le0\).
If its unique high neighbour \(x\) has \(d(x)=7,\ q(x)\le2\),
then also
\[
                            W(y)+p(x,y)\le0 .
\]
Thus in the [branch bound](KEMPE_FORK.md#the-reduced-sum) one has
\[
 24 \le
 \sum_{y\in J}\big(1+o(y)/2\big)
 +\sum_{y\in O,\ q(y)\ge2}\min\{5,12-d(y)+q(y),12-2q(y)\}.
\]
Here \(J\) denotes the sevens with three independent high
neighbours and no other high neighbours. The class \(O\)
contains all higher vertices and the remaining sevens with
at least three high neighbours. The count \(o(y)\) still
includes every side of \(y\) in \(O\), even a leaf.

**Proof.**
Let \(j\) count six-neighbours. By the
[matching on high links](KEMPE_SINGLE.md#charge-bound)
\(r\le j\), so \(W=12-d-q-j+r\le12-d-q\). For \(q=0\)
the [isolated vertex argument](KEMPE_FRINGE.md#no-high-neighbour)
applies directly to \(W\). At eight it excludes every five.
For \(9\le d\le11\), positivity requires \(k>d-6\) and
\(r\ge d+j-11\). The upper bound on \(r\) there only uses
matching and at most one private endpoint of a run of three.
Thus the same tested words cover all possibilities.

Now suppose \(q=1\) and \(W>0\), so \(8\le d\le10\).
Keep the unique high neighbour last, with the other \(d-1\)
degrees forming a word \(s\). The
[leaf tests](KEMPE_FRINGE.md#one-high-neighbour) cover \(s\)
if one can choose \(j+d-10\) matched pairs without marking both
ends of any odd run of length at least three. Indeed this
is exactly (3) there with \(b_d=1\), and the other restrictions
follow from \(k>d-6\) and \(k\le2(d-6)\), the latter by the
[positive initial charge bound](KEMPE_CHARGE.md#the-charge-and-the-comparison).
Here \(r\ge j+d-10\). Hence some such odd run must have both
ends private. It has length at least five since a
[run of three](KEMPE_PRIVATE.md#removing-isolated-sevens-from-a-charge-bound)
cannot have two private ends. Both ends are flanked by sixes on
their free sides. The bound on \(k\) excludes degree eight.

At degree nine, up to reflection, \(s\) is \(6555556u\) with
\(u\) low. At degree ten every six must be matched, since \(r=j\).
A run of seven gives \(655555556\). With a run of five we have
the following two possibilities up to reflection.
* In \(6555556uv\), \(u\) must be a five. Otherwise the extra
  six cannot be matched since a five at the last position
  touches the high neighbour and is not private.
* In \(u6555556v\) both \(u,v\) must be fives. An end six
  would have no adjacent five.

Use the three masks
\[
                    65555566,\qquad 655555656,\qquad 565555565
\]
followed by the retained high neighbour. In the first two
also delete the two outside tips at the first five, private
by construction. Use the [two paths of length two](KEMPE_FRINGE.md#one-high-neighbour)
there. They cover both low degrees. Each five recorded as a six
on the original link is away from this mark and its neighbours.
In particular the middle mask covers the run of seven by
lengthening the path at its sixth five. The three complete
rankings prove \(W\le0\).

It remains to consider a positive assignment \(p(x,y)\).
Suppose \(W(y)+p(x,y)>0\). By
[(2) of the mixed edge calculation](KEMPE_MIXED.md#transfer-bound),
\[
             d=d(y)\in\{9,10,11\},\qquad q(x)=2,\qquad
                   p(x,y)\in\{1/2,1\}.
\]
Thus \(W(y)\ge0\) by integrality. The two faces at \(xy\) have
opposite vertices called the common tips. Both tips are low
since \(y\) has no other high neighbour. Write \(a\) for the
six positions on the link of \(x\) other than \(y\), from one
tip to the other. In the corresponding orientation the link of
\(y\) is
\[
                           (x,a_5,b,a_0),
\]
where \(b\) has \(d-3\) letters, all fives or sixes.

## Covering both links

Use the [two-centre disk and path lengthening](KEMPE_MIXED.md#tests-at-one-edge)
at \(xy\). A mask on the side of \(x\) keeps the tips exact.
At other positions it can keep a five or six at its actual degree,
record a five as a six by lengthening, or retain any vertex on
the exposed walk, written \(*\). In particular the other high
neighbour of \(x\) must be retained. Thus a mask covers a side
when it agrees at the tips and dominates coordinatewise in the
order \(5<6<*\), allowing reflection of the whole disk.

Take the marked links after the
[single-star tests in the path proof](KEMPE_PATHS.md#local-verification).
Read from each of the two high neighbours in both directions.
Keep the sides with low tips and positive assignment to the
chosen high neighbour. There are 78 oriented marked sides. Forget
the private marks and identify reversals, leaving 30 sides.

The [first leaf calculation](KEMPE_MIXED.md#a-leaf-receiving-from-l)
already excludes \(W(y)\ge0\) with masks \(55***6\) and \(655**6\).
The [second](KEMPE_MIXED.md#a-leaf-receiving-from-x) does so with
\(55**55\). Indeed, once a mask is chosen, those disk tests use
only the displayed degrees and the receiver condition. Every
asterisk can retain a vertex of arbitrary degree. Of the 30
sides, 15 remain. The following six masks cover them all.
\[
             55***5,\quad 565*65,\quad 5*5566,\quad
             5***56,\quad 65**56,\quad 6655*6 .
\]
The [checker](replay/check_kempe_arrival.py) regenerates the
sides, checks this coverage and treats every receiver orientation
for each mask.

For the receiver, \(W(y)\ge0\) requires at least
\[
                         \max(0,2(d-6)-k(y))
\]
private fives. Neither tip can be private since it meets both
centres. By the [matching on high links](KEMPE_SINGLE.md#charge-bound)
at least this many distinct fives of \(b\) can be matched to
distinct adjacent sixes on the link of \(y\), allowing a six-tip
as a match. Generate every word \(b\) meeting this necessary
condition.

Let \(N\) be the length of the exposed walk for the chosen mask
with all letters of \(b\) recorded as sixes. Keeping a five at its
actual degree shortens the walk by one. Use covering words \(t\)
with exactly \(\max(0,N-19)\) fives and all other letters sixes.
For \(5***56\) at degree ten keep one more five, using 18 in place
of 19. A word covers \(b\) when \(t\ge b\) coordinatewise. For the
symmetric mask \(65**56\) we may also reverse \(b\). Repeatedly
choose the word covering the most outstanding candidates, breaking
ties lexicographically. The checker requires every candidate to
be covered.

Apply the [full interval test](KEMPE_MIXED.md#checking-full-interval-support)
to each selected disk. An exterior colouring of the least
counterexample would give a surviving boundary state. Moreover,
for each edge incident with either centre, some surviving state
must admit a filling with just that edge improper by the
[single-error test](KEMPE_CHAIN.md#testing-the-exterior).
Lengthening preserves these witnesses, since the new vertices
can avoid both ends of the old edge and the deleted neighbour.
Every disk either loses all states or lacks a required witness.
This contradicts the supposed violation.

At each \(y\in O\) the branch proof uses the contribution
\(B(y)+\sum_{x\sim y,\ x\in A}p(x,y)\), where \(A\) consists of
the sevens with at most two high neighbours. For \(q(y)\le1\)
we have \(B(y)=W(y)\). The contribution is thus nonpositive
in all cases, giving the displayed inequality. \(\square\)

## Replay and remaining charge

Run from the repository root with CPython 3.12.3 and g++ 13.3.0.

~~~sh
OMP_NUM_THREADS=5 python3 -B research/combinatorics/replay/check_kempe_arrival.py
~~~

The generator uses the [path checker](replay/check_kempe_paths.py)
for the marked sides and the [mixed edge checker](replay/check_kempe_mixed.py)
for the matching, covering and disk construction. It checks every
output index of the [interval solver](replay/check_kempe_subsets.cpp).
The three odd-run masks rank in four sweeps each on walks of
lengths 14, 15 and 13, respectively. In the table, ordered
candidates count receiver words across the six masks
before covering.

| Degree | Ordered candidates | Complete rankings | Missing required error | Most sweeps to rank |
|---|---:|---:|---:|---:|
| 9 | 268 | 5 | 3 | 9 |
| 10 | 356 | 17 | 9 | 11 |
| 11 | 328 | 43 | 4 | 11 |

These are internal finite checks. Of the 81 two-centre disks, 16 need the
single-error test. For instance at degree nine the mask \(65**56\)
with all six letters of \(b\) recorded as sixes leaves 18,592,705
of 47,089,624 initially unfilled states. None witnesses the edge
between the centres.

The remaining sum allows charge at branching sevens and higher
vertices with at least two high neighbours. Removing the leaves
does not determine the signs there.
