# Paying the full charge at a five surrounded by sevens

The [five-cycle bound](KEMPE_PENTAGON.md) leaves up to one unit at
each five surrounded by high vertices. We recover that unit. The key
is to use the other end of an edge when a branch has no six available
to pay its share. On a five-cycle this leaves only the case of two
separated runs of branches.

## Statement and accounting

Consider a least counterexample completed to a simple sphere
triangulation. Let \(H\) be induced by the vertices of degree at least
seven, called high vertices. Assume **every high vertex has degree
seven and \(H\) is triangle-free**. Write \(A\) for the vertices of
\(H\) with at most two high neighbours, and \(J\) for those with three,
called branches. These exhaust \(H\) by independence on a seven-cycle.

Use the [division at a seven](KEMPE_PATHS.md#the-division-at-a-seven)
for the signed shares \(p\) from \(A\). At \(y\in J\) write the link as
\[
                        Z,\ a,\ X,\ b,\ T,\ c,\ d ,
\]
where \(Z,X,T\) are high and \(h(y)\) counts the sixes among \(c,d\).
The middle neighbour is \(X\) and the sides are \(Z,T\). A positive
middle assignment means \(X\in A\) and \(p(X,y)>0\).

For each five \(f\) with all five neighbours high, let \(C_f\) be
its link cycle. Denote the number of these cycles by \(F\), and the
number entirely in \(A\) or entirely in \(J\) by \(F_0\). Use
[the partition of positive middle assignments](KEMPE_PENTAGON.md#the-remaining-assignments).

* Let \(I\) count the branches with a positive middle assignment
  lying on at least one \(C_f\).
* Of the others, put in \(E\) those with \(a,b\) both fives and
  another five immediately beyond at least one of them on the
  link of \(X\), away from \(y\).
* Let \(S\) consist of the remaining branches with positive middle
  assignments and put \(P=\sum_{y\in S}p(X,y)\).

**Theorem (Full payment on five-cycles).** Under these hypotheses
\[
                     24+F_0/2 \ \le\ P+I/2 \ \le\ |S|+I/2 .
\]
In particular even arbitrarily many such five-cycles leave a need
for at least 24 positive middle assignments outside \(E\).

**Proof.** For a high edge \(uv\), count a five-tip with link
\(u,v,i,j,k\) in \(\beta(uv)\) if \(i,k\) are low and \(j\) is high.
Use equation (2) of the [five-cycle argument](KEMPE_PENTAGON.md#the-remaining-assignments),
\[
 \begin{split}
 24 &\le 2F-\sum_{AA}D+\sum_{y\in J}C(y)-\sum_{JJ}\beta,\\
 D(uv)&=\beta(uv)-p(u,v)-p(v,u),\\
 C(y)&=-h(y)+\sum_{x\sim y,\ x\in A}\big(p(x,y)-\beta(xy)\big).
 \end{split}                                                     \tag{1}
\]
Keep the [deficits beside assignments to \(E\)](KEMPE_PENTAGON.md#deficits-beside-a-selected-assignment).
The demanding and receiving vertices there are off all the cycles.
The remaining branches off the cycles contribute at most \(P\)
altogether, since their two sides together contribute at most \(h\).
The positive middle assignments on cycles total at most \(I/2\),
and those in \(S\) are at most one each.

At a branch \(y\) on a particular cycle \(C_f\), take \(a=f\)
by reflection. Mark the cycle edge to \(Z\), its side neighbour.
The edge to \(X\) is unmarked at \(y\). Allow \(h(y)/2\) for each
side in \(C(y)\). Each side independently stays within its allowance
by the [side bound on a cycle](KEMPE_PENTAGON.md#counting-on-each-five-cycle),
including the exclusion of the exceptional word by the private
flank test. We count savings from these allowances, the \(AA\)
and \(JJ\) terms in (1), and certain off-cycle deficits. We need
two units at each \(f\).

## A spare half at the unmarked end

Suppose \(b\) and its next neighbour \(z\) on the link of \(X\)
away from \(y\) are fives. There is at least one spare half-unit
at this occurrence of \(y\). Indeed the local proofs for
[a five at \(c\)](KEMPE_PENTAGON.md#a-five-at-c) and
[a six at \(c\)](KEMPE_PENTAGON.md#a-six-at-c) use just the
displayed degrees, including that \(X\) is a seven. Neither proof
requires \(X\in A\) or a positive middle assignment.

For \(c=5\), the off-cycle vertex \(T\in J\) has \(C(T)\le-1\).
For \(c=6\), \(T\) contributes at most zero and \(h\ge1\),
so the unused allowance at the \(T\) side gives at least a half.

These spare halves can be used simultaneously. The five \(b\)
touches \(z\), so its neighbours are not all high. Thus \(y\) lies
on just this one cycle and its \(T\) side has no other cycle claim.
Only \(y\) can use \(T\)'s deficit in the first case since only
\(y\) is flanked by two fives on the link of \(T\). The same
observation prevents interference with the assignments to \(E\).

## Counting runs

Save one half for every \(AA\) edge on the cycle, and one half
for each branch's marked edge. The \(AA\) and marked \(AJ\)
savings are from the [five-cycle count](KEMPE_PENTAGON.md#counting-on-each-five-cycle).
An edge \(JJ\) marked twice saves both halves there. If \(JJ\)
is marked at just one end, its unused side allowance supplies
the required half unless \(h=0\) at that end. In that case the
outside tip and its next neighbour at the marked end are both
fives. Apply the spare-half argument at the unmarked end. This
uses its off-cycle side or a compulsory deficit off the cycle.
No unmarked end has two claims. An edge on two cycles is middle
at both ends, so neither occurrence has a claim. A branch on two
cycles uses its two distinct side allowances.

Write \(r\) for the number of runs of \(A\) on a mixed cycle
and zero if the cycle lies entirely in one class. The number
of halves saved so far is at least
\[
                  \#AA+\#J=5-r ,
\]
since on a mixed cycle each run of \(A\) has one fewer internal
edge than vertices. We need four halves, so only \(r=2\) requires
attention. Such a cycle has two or three branches in two runs.
At least one branch is isolated among the branches of this cycle,
meaning that both its cycle neighbours belong to \(A\).

## An isolated branch on a mixed cycle

At such a branch \(y\), \(Z,X\in A\). There is only one cycle at
\(y\), since a second would force \(X\) to be a branch. Its
unmarked edge cannot be compensating a singly marked \(JJ\) edge.
Thus its outside allowance at \(T\) is available in full. At its
marked edge \(Zy\) the actual saving in half-units is
\[
                     h-2p(Z,y)+2\beta(Zy) \ \ge\ 1 .               \tag{2}
\]
Write the six neighbours on the link of \(Z\) after \(y\) as
\(s=(d,e,j,k,Z',f)\), with \(Z'\) the other cycle neighbour of
\(Z\). Use 4 for a private five, meaning one with just one high
neighbour. We claim an extra half is available at \(y\) except
possibly when \(s=664575\).

Start with the [256 oriented sides](KEMPE_PATHS.md#replay-and-remaining-charge)
and retain those with low first position ending in \(75\).
Only \(d\) can contribute to \(\beta\). Keeping equality in (2),
allowing \(\beta=0\) or also 1 when \(d\) is a five, gives the
following possibilities.

| \(h\) | Sides |
|---|---|
| 0 | 546675, 555675 |
| 1 | 556675, 565675, 566575, 646675, 655675, 656575, 664675, 665575, 666575 |
| 2 | 645675, 654675, 655575, 664575 |

Use the [full interval and single-error tests](KEMPE_PENTAGON.md#the-local-exclusions).
After deletion of a connected patch, a complete ranking excludes
every exterior colouring. Otherwise every edge at an original
centre must have a witness on an unranked state with just that
error. Use the centre and its five neighbours in a wheel or the
two original centres of a two-star test. A newly deleted vertex
of degree \(D\) with \(l\) previously deleted contacts and \(m\)
neighbours deleted in its block leaves a path of \(D-l-m-1\)
edges. A five can be recorded as six when its true path has at
least one edge, by [lengthening it](KEMPE_FRINGE.md#lengthening-an-exterior-path).

### No six in the pair

For \(h=0\) the outside tip \(d\) and its two flanks \(e,c\)
are all fives. This is impossible on any such cycle. Use the
wheel at \(f\) and delete positions 2,3,4 of its induced second
ring at degree five, indexing from an outside tip at position
zero. These are the two flanks and the tip between them.
The paths have lengths two, zero and two. The test finds a
missing required error.

### One six in the pair

For \(h=1\) every listed share is zero. Use the two stars at
\(Z,y\), with ten-cycle \(s,X,b,T,c\), using actual degrees
for \(s\) and recording \(b\) as six. This noncommon position
loses no endpoint to the extra deletions below.

If \(d=5\), delete its remaining neighbour as low, with path
length two covering one by lengthening. It has exactly the three
earlier contacts \(e,d,c\) by the second rings. The tests force
\(\beta=1\), saving the extra half. If \(d=6\) the four cases
without a private mark are excluded directly. For the two with a
private mark, delete its two outside neighbours as low, as in the
[path tests](KEMPE_PATHS.md#local-verification). Each has two old
contacts and one new neighbour, giving lengths one or two.
Use two for both. This excludes those words too.

### Two sixes in the pair

For \(h=2\) the first three words have \(e=5\). A share
\(p(T,y)\ge1\) from \(T\in A\) is then impossible. Use the
two stars at \(T,y\). If its oriented side is \(s'\), with
\(s'_0=c=6,\ s'_5=b\) low, the ten-cycle is
\(s',X,f,Z,d\). Delete \(Z,e\) together. The former has
earlier contacts \(y,f,d\), the latter only \(d\).

Indeed \(e\) is the outside tip of \(Zd\) and sees only
those positions on the link of \(y\). An edge \(eT\) would
yield an induced quadrilateral through \(Z,y\). A contact
with an exclusive neighbour of \(T\) would give an induced
pentagon through \(Z,y,T\) with an apex adjacent to \(Z\)
and common to \(T,y\), impossible since neither \(b\) nor
\(c\) sees \(Z\). This is the reflected
[opposite-tip construction](KEMPE_FORK.md#ordinary-side-bound).
Both replacement paths have length two. The 18 marked sides
with the specified share reduce to 14 degree words, all excluded.
Since shares are half-integral, at most a half-unit is used of
the one-unit allowance on the \(T\) side. This proves the claim.

## Finishing the two-run case

Suppose there is no extra half anywhere on this cycle. Every
isolated branch has the exception \(664575\) at its marked
neighbour \(Z\). At the other cycle edge of \(Z\), its tip and
its next position on the \(Z\) side are fives \(k,j\), the
latter private.

If \(Z'\in J\) and the edge \(ZZ'\) is unmarked at \(Z'\),
these two fives give the spare half at \(Z'\). This is unused
because \(Z\in A\). If the edge is marked at \(Z'\), its
outside tip \(k\) is a five. In case the next position beyond
\(k\) at \(Z'\) is a five, the wheel test on the three positions
\(j,k\) and that five excludes it. Otherwise that next position
is a six. The marked edge has \(h(Z')=1\) and \(p(Z,Z')=1/2\)
by the path division for \(664575\). Its saving \(1-1+2\beta\)
is even and at least one, hence at least two half-units. This
also supplies the extra half, using only the marked side.

Therefore \(Z'\in A\). There must be three members of \(A\) in
the two runs, with just one \(AA\) edge. Both branches are now
isolated and their marked neighbours must be the distinct ends
of this same \(AA\) edge. The outside tip is a five and both
flanks are private fives. The wheel test again excludes this.
Thus every cycle saves four halves, and cycles entirely in one
class save at least five. Substitution in (1) proves the stated
bound. \(\square\)

## Replay and remaining charge

Run the [checker](replay/check_kempe_cycle.py) from the repository
root with CPython 3.12.3 and g++ 13.3.0.

~~~sh
OMP_NUM_THREADS=3 python3 -B research/combinatorics/replay/check_kempe_cycle.py
~~~

After regenerating the sides the checker verifies 24 disks.

| Tests | Complete ranking | Missing required error | Maximum walk |
|---|---:|---:|---:|
| Three consecutive outside fives | 0 | 1 | 15 |
| Force \(\beta\) | 0 | 3 | 15 |
| Two neighbours of a private five | 0 | 2 | 16 |
| Direct two-star test | 0 | 4 | 15 |
| Outside share with two sixes | 14 | 0 | 16 |

All complete rankings take at most six sweeps. This internal
calculation leaves the positive middle assignments counted by
\(P\) and \(I\). The argument assumes away high triangles and
higher degrees.
