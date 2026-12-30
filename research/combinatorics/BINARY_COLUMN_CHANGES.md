# How far is the eight-pair matrix from a minimal code?

Let $G$ be the [eleven rows of length 34](BINARY_ELEVEN.md#a-direct-length-34-search-and-a-test-for-replacing-rows)
with exactly eight disjoint pairs. Its columns are distinct nonzero
eleven-bit vectors. Number the positions from zero and take the first
row as the low bit of a column.

**Theorem (Retained columns and exact repairs).**
The shortest minimal binary linear code of dimension eleven whose
generator in some basis contains at least 31 columns of $G$ has length
36. Appending the columns 482 and 780 to $G$ gives such a code of
minimum distance 12. In particular every minimal code of length 34
shares at most 29 columns with $G$ in any choice of basis.

At length 34, replace $t$ columns by distinct nonzero vectors outside
the original column set. The exact minima of the number of disjoint
pairs are as follows. The last two columns give attaining choices.

| $t$ | Deletion sets | Pairs exposed by deletion | Minimum left | Delete positions | Insert columns |
|---:|---:|---:|---:|---|---|
| 1 | 34 | 23–34 | 8 | 25 | 1045 |
| 2 | 561 | 50–72 | 10 | 9, 13 | 506, 546 |
| 3 | 5,984 | 87–123 | 9 | 0, 9, 17 | 536, 1025, 1664 |

All three witnesses have distance 10. A small number of disjoint
pairs need not mean that the distance requirement is met. If unchanged,
repeated or zero columns are allowed, the best count with **at most**
three replacements is eight. Indeed redundant columns can be exchanged
for omitted old columns without losing any intersections.

## Two replacements by elimination

Write $W(u)=uG$. For each unordered pair of distinct nonzero messages
let $S(u,v)$ be the set of coordinates where $W(u)$ and $W(v)$ both
have a one. After deleting $D$ the pairs needing coverage are exactly
those with $S(u,v)\subseteq D$. Since $G$ has distance 11, deleting
up to three columns preserves rank. A column $g$ covers a pair when
$u\cdot g=v\cdot g=1$. All pairs covered is equivalent to minimality
by the [binary intersection criterion](BINARY_ELEVEN.md#the-length-obstruction).

For each two-element $D$ try **every** $g_1\in\mathbb F_2^{11}$.
For every exposed pair missed by $g_1$, impose both equations
$$
                  u\cdot g_2=1,\qquad v\cdot g_2=1 .
$$
Binary Gaussian elimination gives a contradiction in all
$561\cdot2048=1,148,928$ systems. In particular no restriction on
repeating columns or using zero is needed. The checker stores the
right hand side in bit zero and eliminates the highest coefficient
bit first. The row with just bit zero left is the contradiction.
As a positive control the system with no deletions and $g_1=482$
is consistent and $g_2=780$ works.

This also follows from the earlier row and column exclusion. At one
position the change is addition of a vector $h$. If nonzero, choose
a row basis sending $h$ to a unit vector, so this change affects
just one row. The second column is still arbitrary in this basis.
Three independent changes need a further argument.

## Minimum residual counts

For each deletion set of size $t\le3$, give each of the 2,013 possible
new columns a bit mask on the exposed pairs, at most 123 bits. To beat
a proposed minimum $l$ with $r$ choices left and $m$ pairs still
uncovered, some choice must cover strictly more than $(m-l)/r$ of
these pairs. Otherwise even the sum of the cover sizes is too small.
Branch on every such choice, remove its hits and repeat, testing the
last mask directly. Repetitions are allowed in this lower-bound test.
It rejects every strict improvement in the table. The displayed
witnesses are checked directly on all 2,094,081 pairs.

## Keeping 31 columns

Suppose a code retained at least 31 of the columns and had length at
most 35. Removing zeros and repetitions and adding fresh columns to
length 35 preserves all intersections. Let $t$ be the number of
columns outside the original set. Then $1\le t\le4$ and exactly $t-1$
old positions were deleted.

Group pairs by $S(u,v)$. A group is covered if each pair in it is hit
by at least one of the new columns. The empty-set group of eight pairs
must be covered. Call an old position eligible if its singleton group
is covered. Every deleted position must be eligible. The table counts
sets of $t$ new columns covering the empty-set group, by the number
of eligible positions. No larger counts of eligible positions occur.

| $t$ | 0 | 1 | 2 | 3 | 4 | 5 |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| 2 | 2,712 | 0 | 0 | 0 | 0 | 0 |
| 3 | 17,312,409 | 12,210 | 14 | 0 | 0 | 0 |
| 4 | 33,329,215,229 | 593,098,341 | 7,976,198 | 101,588 | 1,441 | 12 |

Enumerate new columns as decreasing integers. For four columns,
after the first three the remaining eight-bit requirement determines
a precomputed list of possible last columns. Take only entries below
the third. The same loop checks prefixes of two and three columns.
For each singleton group a separate bit mask keeps track of which
pairs still need a hit. For two additions, retaining **all** old
positions gives 2,712 minimal length-36 codes as labelled column
sets. Ten have distance 12, the rest distance 11.

For the 14 triples admitting two eligible positions, the group indexed
by those two positions still has at least three unhit pairs. For four
additions, join eligible positions when their two-position group is
covered. Deleting three positions requires a triangle. There is only
one triangle over all additions. It consists of positions $4,13,25$
with additions $275,691,925,1770$. Its three-position group still
has two unhit pairs, $(51,1816)$ and $(88,407)$. This excludes length
35. A length-34 solution retaining 30 positions could be extended
by a missing old column, which proves the final assertion. The same
argument forces a length-33 solution to retain at most 28.

## Replay

The [checker](replay/check_binary_column_changes.cpp) uses the displayed
input from the linked note, without randomness. Only intersections
of size at most three are needed in the grouped tests. The length-36 witness
and the failed triangle are also checked directly on all message pairs.
Run from the root with GCC 13.3.0 on x86-64 and assertions enabled.
OpenMP only distributes independent cases.

~~~sh
mkdir -p .scratch/binary11-repair
g++ -O3 -march=native -std=c++17 -fopenmp -Wall -Wextra -Wpedantic research/combinatorics/replay/check_binary_column_changes.cpp -o .scratch/binary11-repair/check
OMP_NUM_THREADS=7 .scratch/binary11-repair/check
~~~

This is an internal exhaustive check for one specified column set.
The [unrestricted length question](BINARY_ELEVEN.md#a-direct-test-at-the-two-remaining-lengths)
remains open.
