# Ternary fingerprints for 128 recipients

Use [the 27-trit table](data/fingerprints27.csv) for the short construction.
The first field is a recipient ID. Encode only `t01` through `t27` in order,
using three distinguishable variants at each position. Keep the mapping from
IDs to recipients separately. The [64-trit table](data/fingerprints64.csv)
is a comparison using weighted four-trit blocks.

**Guarantee.** Suppose that at each position a coalition must output one of
the symbols present there among its members. No group of one to four
recipients can output the exact word of any other recipient. This is the
narrow-sense marking assumption. Allowing an arbitrary third symbol when
members disagree changes the problem.

The guarantee requires reliable extraction. In the short table, IDs 3, 6,
7 and 15 can match ID 1 everywhere except `t03`. One erasure there defeats
the separation. IDs 2 and 3 together can output all zeros, as can IDs 4
and 5 together. Consequently there is no general tracing rule that can
name a guilty recipient from a mixed copy. Treat an unmatched word as
unattributed. Do not assign a nearest neighbour. The tables supply the
coding layer only. An application must separately validate its embedding,
extraction and marking assumptions.

For 128 recipients, 27 is optimal if every row has at most eight marks
and every separation uses a nonzero mark of the outsider. An earlier
binary packing also gives 27 trits. The unrestricted minimum is
undetermined here.

## Replay and use

Run the [checker](replay/check_fingerprints.py) from this directory with
CPython 3.12 and the standard library. The default checks the constructions,
both CSVs, the small certificates and the finite benchmarks. The full run
also repeats the 256 paired trials and the direct coalition enumeration.

```sh
python3 replay/check_fingerprints.py
python3 replay/check_fingerprints.py --all
python3 replay/check_fingerprints.py --lookup 001020200000000000002000002
python3 replay/check_fingerprints.py --export fresh-tables
```

The example returns recipient 1. Export requires a new directory. Each
table has 128 distinct rows. For each table the full check gives 10,668,000
coalitions, 1,322,832,000 coalition–outsider pairs and zero failures.

The additional length-26 tests use Python and a C++20 compiler. Run
these from the same directory. The optional exports write the comparison
tables to new files.

```sh
python3 replay/check_extensions.py --export comparison136.csv --short short124.csv
g++ -std=c++20 -O3 -Wall -Wextra replay/check_length26.cpp -o /tmp/check_length26
/tmp/check_length26
```

## Is 27 a record?

An existing binary table already implies the same length, with room for
136 recipients. The conversion below gives a checkable benchmark. It does
not establish the unrestricted optimum or show who first used this
conversion. A shorter ternary code could exploit zeros as witnesses or
use larger supports. The length-26 exclusions at the end of this note
leave both possibilities open in general.

**Proposition (Conversion at length 27).** The binary code of size 140
credited to Robert Łojewski in [Brouwer's table for distance eight](https://aeb.win.tue.nl/codes/Andw.html#d8)
contains a subcode of size 136 whose points can be paired to give ternary
4-frameproof words of length 27.

**Proof.** Read the [source masks](https://aeb.win.tue.nl/codes/cwc/d8/a54.8.5.140H)
as hexadecimal integers, numbering bits from zero at the right. All
supports have size five and pairwise intersection at most one. Among
points 1 through 53 the pairs never appearing together are 22 disjoint
pairs covering 1 through 44. Take these pairs and add $(0,45)$,
$(46,47)$, $(48,49)$, $(50,51)$ and $(52,53)$. Delete the four supports
with zero-based indices 60, 62, 65 and 67, counting after the header.
These are exactly the supports containing both points of a chosen pair.

In each pair encode neither point by 0, the smaller point by 1 and the
larger by 2. All five points in a surviving support now occupy distinct
positions. Another word agrees with at most one of the five nonzero
symbols. Even four other words therefore leave some symbol unavailable.
The [checker](replay/check_extensions.py) verifies the source, point
pairing, deletions and resulting ternary intersections. $\square$

The table dates the contribution to 12 December 2026. The input in
`data/a54.8.5.140H` is the original numerical file. A binary constant
weight bound alone would not ensure that its points admit the required
pairing. The 135-word construction below uses a different, cyclic design.

## The short construction

**Proposition (Five marks).** There is a ternary 4-frameproof code of
length 27 with 135 words. Length 27 is minimal for 128 words if each word
has at most five nonzero positions and every separation must be witnessed
at a nonzero position of the outsider.

**Proof.** Call a pair (position, nonzero symbol) a mark. Work modulo 27
with positions numbered from 0. Take the 27 cyclic translates of each
row below, putting zero elsewhere.

| Seed | Positions carrying 1 | Positions carrying 2 |
| --- | --- | --- |
| A | 0 | 2, 4, 18, 24 |
| B | 0, 15, 19, 26 | 13 |
| C | 0, 18 | 3, 6, 7 |
| D | 0, 25 | 9, 17, 26 |
| E | 0, 3, 13 | 8, 23 |

No two rows share two marks. This can be checked on the five seeds alone.
For like symbols take the smaller cyclic distance of the two positions,
keeping separate lists for each symbol. For unlike symbols subtract the
position of 1 from that of 2 modulo 27. In each list no difference repeats.
A pair of marks in two translates would therefore come from the same
seed pair and the same translation, since 27 is odd. The checker also
examines all 9,045 pairs of words directly. There are 5,157 disjoint pairs
of mark sets and 3,888 with one shared mark. Four other words can supply
at most four of any target's five marks.

For the converse suppose there are at most 26 positions. Repeatedly
remove a row carrying a mark unique among the remaining rows, charging
one such mark per removal. After $t$ removals at most $52-t$ marks remain
in use. The required property is hereditary. In the remaining family,
if nonempty and of size at least two, each mark has another supplier.
Every row must have five marks, since four or fewer can be supplied by at
most four others. Likewise a repeated pair of marks would let one other
row supply two and at most three more supply the rest. Hence the rows
containing a fixed mark use disjoint sets of four other marks. There are
at most $\lfloor 51/4\rfloor=12$ such rows. Counting incidences gives at
most $t+12(52-t)/5\le124.8$ original rows. A remainder of size zero or
one gives at most 53. This excludes 128 in the stated class. The proof
leaves unrestricted ternary codes open. $\square$

The seeds can be found by listing five-position patterns with a 1 at
position zero. Reject a repeated difference, then search for five patterns
with disjoint difference lists, using 1, 4, 2, 2 and 3 ones respectively.
The certificate is the displayed set of seeds. No completeness of this
search is needed.

## Choosing the 128 assignments

Index the 135 words from zero in seed order, then by shift from 0 to 26.
Drop indices 0, 1, 59, 92, 98, 105 and 121. Renumber the survivors from
one in that order. Each position has 23 or 24 nonzeros, the closest
possible balance since $128\cdot5=640$. The counts of the three symbols
are (104,12,12) at 14 positions, (104,11,13) at five and (105,11,12) at
eight.

The selection uses the inverse fourth root from the weighted construction.
Full frameproofness already holds for every subset, so score the auxiliary
event that four independent uniform draws supply **at least four** marks
of a target $z$. For its five marks let $d_i$ count other suppliers in the
retained table. These supplier sets are disjoint. The number of unordered
four-member coalitions excluding $z$ that supply four marks is
$$
 E_z=\sum_{i=1}^5\prod_{j\ne i}d_j .
$$
For ordered draws with replacement the event has probability
$D_z=B_z/128^4$ with $B_z=128^4-127^4+24E_z$. The first two terms count
tuples containing the target. Maximize $\sum_z B_z^{-1/4}$, which differs
from the uniform inverse moment only by a fixed factor. This is a criterion
for choosing a subset. Its value does not certify robustness to erasures.

Require the seven removed rows to share no marks with each other and to
meet every position. Each position then loses one or two of its original
25 marks. Translate the first affected orbit so that one removed row has
shift zero. Enumerating all remaining choices gives 63 anchored lists,
including translates. The checker rounds each score term down at scale
$10^{16}$ by two integer square roots. The top two lists are translates.
Their summed floors beat every other sum by more than 128 units, bounding
all rounding errors. The choice also minimizes $\sum_z E_z$ over these
lists, giving 8,958,060. This counts coalitions by coverage of nonzero
marks only. Some also miss zero positions.

## Four-trit weighted experiment

The second table tests blocks as long as the coalition size. To specify a
correlated block law $u$, draw four positions without replacement from 38
of which ten are marked. Give each mark an independent uniform label 1 or 2.
This trial sets the marginal mark fraction near $2\cdot82/625$, the
single-coordinate trial in `SEPARATING.md`. For a particular pattern $z$
of weight $h$ the mass is
$$
 u(z)=\frac{\binom{10}h\binom{28}{4-h}}
 {\binom{38}4\binom4h 2^h}.
$$
Let $D(z)$ be the chance that four independent blocks from $u$ supply every
symbol of $z$, including zeros. Inclusion-exclusion over the positions
missed by all four draws gives
$$
 D(z)=\sum_{S\subseteq[4]}(-1)^{|S|}
       \left(\sum_{x:\ x_j\ne z_j\ \forall j\in S}u(x)\right)^4.
$$
The optimal outsider law for fixed $u$ is proportional to $uD^{-5/4}$.
Indeed Hölder bounds $(\sum u^{4/5}v^{1/5})^5$ by
$(\sum uD^{-1/4})^4\sum vD$, with equality at this law. The common
sampling distribution is therefore $r\propto uD^{-1/4}$.

Group patterns by weight, with masses $r_h$. Choose a modal histogram of
16 independent blocks. Each increment to count $c_h$ contributes a factor
$r_h/(c_h+1)$ to the multinomial mass apart from a common factor. Taking
the 16 largest increments is optimal because each list decreases. The
checker compares fourth powers exactly. The counts for weights 0 through
4 are (3,7,5,1,0) under $r$ and (5,7,4,0,0) under $u$.

Sample one word conditional on this grouped composition, uniformly within
each weight class. Take its orbit under shifts of the 16 blocks, a common
cyclic shift within all four-trit blocks and a global interchange of
symbols 1 and 2. This gives 128 indexed words. The weighted CSV uses
CPython `random.Random(128)` and the following seed.

```text
0000001020002200100200012020120020100000112000000010000110000020
```

The shifts and label swap act transitively on the indices. Thus it suffices
to test the first target against all pairs of pairs of other indices.
For each first pair intersect the sets of second pairs supplying each
remaining position. An empty intersection for every first pair proves
separation. Repetitions amount to smaller coalitions. A duplicate word
would also fail. The full check below avoids this symmetry reduction.

For integer seeds 0 through 255 the same procedure with the two grouped
compositions gave the following exact counts.

| Both succeeded | Weighted only | Unweighted only | Neither |
| ---: | ---: | ---: | ---: |
| 148 | 44 | 48 | 16 |

The weighted sampler succeeded 192 times and the control 196 times. These
trials show no success advantage from the tilt. Conditioning on grouped
counts and imposing orbit symmetry produces dependent words. The independent
deletion theorem gives no performance prediction for this search. The
asymptotic question for blocks proportional to the coalition size remains
open here.

## Finite comparisons

* **28 trits by design conversion.** [Forbes, Theorem 3.1, p. 6](https://arxiv.org/pdf/2202.13911#page=6)
  gives a group divisible design of type $4^{12}8^1$ with blocks of size
  five. Pair points within each group to make 28 coordinates and label
  the two points in each pair by 1 and 2. A block meets any group at
  most once and two blocks share at most one point. The same five-mark
  proof gives 144 words, of which one can keep 128. The checker regenerates
  all blocks from the three bases and verifies the pair multiplicities.
  The ternary conversion is ours. This comparison makes no priority claim.
* **95 and 85 trits by independent symbols.** The inequality of
  [Dalai, Della Fiore, Rescigno and Vaccaro, Theorem IV.3, p. 5](https://arxiv.org/pdf/2303.07211#page=5)
  specializes to $5\binom{160}4 p^N\le1$ with per-coordinate failure
  probability $p=513/625$ at masses $(3,1,1)/5$. This first holds at 95.
  Uniform symbols give $p=65/81$ and 85 in the same inequality. Directly,
  among 160 draws the expected failure count is
  $160\binom{159}4 p^N\le32$ under that condition. Removing one index
  per failure suffices.
* **78 trits by fixed weight.** This is an existence calculation. The
  one-coordinate tilted sampler with equal rare-symbol masses, conditioned
  on exactly $w$ marks, is uniform on $M=\binom Nw 2^w$ words. The tilt
  cancels under this conditioning. For a fixed target, the number of words
  avoiding its symbols at specified $i$ marked and $j$ zero positions is
  $A_{ij}=\sum_{k=0}^{\min(i,w-j)}\binom ik\binom{N-i-j}{w-j-k}2^{w-k}$
  for $j\le w$, and zero otherwise. The $j$ positions must be marked,
  and the $k$ marks in the first set must carry the opposite label.
  Inclusion-exclusion gives failure probability
  $\sum_{i,j}(-1)^{i+j}\binom wi\binom{N-w}j(A_{ij}/M)^4$.
  For $N=78,w=24$, multiplying by $158\binom{157}4$ gives an expectation
  between 25.18 and 25.19. One sample loses at most 25 of its 158 indices.
  At length 77 the minimum expectation over weights for 158 draws is
  between 32.13 and 32.14. This is a limitation of that calculation.

## Direct enumeration

For each table pack the mismatch masks of one member against all 128
targets into an integer, with one extra high bit per target. Intersect the
four members' masks. Each target field now records exactly the positions
where its symbol is unavailable. Set every high bit and subtract one from
each field simultaneously. There is no borrow between fields, and a high
bit survives precisely when a position was unavailable. Exactly 124 such
bits must survive, since the four members always have empty masks against
themselves. Enumerate the four indices in increasing order. Smaller
coalitions can be padded to size four while excluding the target.
These are internal finite checks.

## What would length 26 require?

The exclusions below have different hypotheses. The completion arguments
allow arbitrary additional words but fix a large subcode. None proves
an unrestricted lower bound of 27.

### Up to eight marks

**Theorem (Eight marks).** Suppose every word has at most eight nonzero
symbols and every coalition of at most four must miss a **nonzero** symbol
of every outsider. Then the minimum ternary length for 128 words is 27.

**Proof.** We have the upper bound. Pad a putative shorter code with
zeros to length 26 and keep exactly 128 rows. There are 52 possible
marks and $4\binom{26}2=1300$ pairs at distinct positions. Remove rows
with a private mark as in the five-mark proof. If $t$ rows were removed,
at least $t$ marks disappeared. Each had 50 possible partners, so at most
$1300-50t+\binom t2\le1300-10t$ pairs remain, using $t\le52$.

In the surviving family a pair is private if it occurs in just one
row, and shared if it occurs at least twice. For each row of weight $w$
make a graph on its marks with the shared pairs as edges. All marks have
other suppliers, so $5\le w\le8$. A matching of $w-4$ edges would let us
cover the row using one supplier per matched edge and one per unmatched
vertex, at most four in total. This adapts the private-pair argument of
[Shangguan and Ge, Lemma III.2](https://arxiv.org/pdf/1501.03566#page=3).
The printed lemma stops at $w=7$ for this parameter. The same matching
argument above applies at eight.

Give a mark in a row a contribution of $\min(4,d)$, where $d$ counts
private pairs in that row incident to the mark. The sum for a fixed mark
over all rows is at most 48. Indeed, two or more distinct shared partners
leave at most 48 private partners. With at most one shared partner every
occurrence has $d\ge4$ (at weight five the graph has no edge). There can
be at most $\lfloor50/4\rfloor=12$ such occurrences.

The local facts needed below are small graph calculations. In the table
$P$ is the number of private pairs, $E$ the number of shared pairs and
$C$ the sum of contributions in the row. Assign class B first, then A
when $C<20$, and put the rest in the regular class.

| Class | Necessary properties | Counts for weights 5, 6, 7 and 8 |
| --- | --- | --- |
| Regular | $C\ge20,\ P\ge10$ | 1, 192, 46,915, 25,067,407 |
| A | $C\ge18,\ P\ge11,\ E\ge10$ | 0, 0, 21, 48,384 |
| B | $w=8$, an isolated vertex, $E\ge18$, $C\ge11$ | 0, 0, 0, 12,496 |

Here is the complete enumeration in [the C++ checker](replay/check_length26.cpp).
For $5\le w\le7$ take every bit mask on the $\binom w2$ possible edges
and discard graphs admitting the forbidden matching. The matching test
either skips the first vertex or matches it with each available neighbour
in turn. For eight vertices use **all** seven-vertex graphs before
discarding any. The last vertex can have any subset of the neighbours
whose deletion from the first seven leaves no three-edge matching.
This generates exactly the graphs without a perfect matching, once each.
The checker counts the three classes and tests every displayed inequality.

Write $a,k$ for the numbers of A and B rows. The total contribution bound
gives
$$
 20(128-t)-2a-9k\le48(52-t),
 \qquad 2a+9k\ge64+28t. \tag{1}
$$
In each B row set aside the seven marks other than the isolated one.
The isolated mark has seven private pairs. Let $L$ be the graph formed by
taking the union of **all** pairs on each set of seven, even its private
pairs. These edges are disjoint from the seven private pairs just counted
in each B row and from all private pairs counted in other classes.
Writing $l$ for the number of edges of $L$, we obtain
$$
 10(128-t-k)+a+7k+l\le1300-10t,
 \qquad a+l\le20+3k. \tag{2}
$$

Of the 35 triples on each set of seven, at least 31 occur in no other
row. Indeed if another row supplies a triple, the four complementary
marks cannot have two disjoint shared edges. Otherwise those two
suppliers, the triple supplier and a supplier of the isolated mark would
cover the row. Blocking all three perfect matchings on four vertices
requires at least three missing edges. The seven marks lack at most
three shared edges in total. Thus any such four-set contains the endpoints
of the same three missing edges, at least three specified vertices. At
most four four-sets qualify.

Consequently $L$ contains at least $31k$ distinct triangles. Its adjacency
matrix has eigenvalues $\lambda_i$, so
$$
 186k\le \sum_i\lambda_i^3
 \le\left(\sum_i\lambda_i^2\right)^{3/2}=(2l)^{3/2}.
$$
For each integer $3\le k\le128$ the checker verifies
$(186k)^2>(2(20+3k))^3$, contradicting (2). For $k=2$ the two seven-sets
share at most four vertices, since five would repeat ten triples.
Then $l\ge42-6=36>26$. For $k=1$ we have $l=21$ and $a\le2$.
For $k=0$ we have $a\le20$. Neither remaining case meets (1). $\square$

### Arbitrary replacements after deleting one position

**Proposition (Fixed rows).** Delete any one position from the 128-row
table and keep all rows that were zero there. With these rows fixed, the
largest ternary 4-frameproof completion has exactly 110 rows. The new
rows may use any of the $3^{26}$ words and may rely on zero witnesses.

**Proof.** Call the fixed rows the core. They still have five marks per
row, pairwise overlap at most one and at least nine suppliers of every
mark, as verified for all 27 cores. Among suppliers of a specified mark,
at most two rows are nonzero at any other specified position, since each
of its two labels can occur with the mark only once.

A new row with at most four marks can be copied. Draw a core supplier
independently for each mark, padding to four draws by picking suppliers
of any one of the target marks. If there are no marks, draw four uniform
core rows instead. For a target with marks the probability of missing at least one zero is at
most $26(2/9)^4<1$ by a union bound. For the all-zero target the nonzero
fraction is at most $24/104<1/4$, giving $26/4^4<1$.
Repeated draws merely give a smaller coalition.

A new row also cannot share two marks with any core target. Use that
row and draw other core suppliers for the remaining three marks of the
target, excluding the target. Each draw has at least eight choices.
The probability that some target zero is unavailable is at most
$21(2/8)^3<1$. This argument works for any five-mark target in the
completion, using the core suppliers.

Join marks at distinct positions if they occur together in no core row.
Every possible addition must be a clique of size at least five. The
Python checker extends each clique only by larger common neighbours,
pruning if it cannot reach five. The complete counts are below.

| Core size | Candidate words | Positions giving this case |
| ---: | ---: | ---: |
| 104 | 6 | 15 |
| 104 | 7 | 3 |
| 104 | 8 | 1 |
| 105 | 5 | 5 |
| 105 | 6 | 3 |

All candidates have exactly five marks. By the preceding argument two
additions cannot share two marks. Conversely the pair condition suffices.
Checking all subsets of the at most eight candidates gives an upper bound
of 110 rows. The full cyclic family has exactly 110 rows zero at any
given position and these give a completion for each core. $\square$

### A 26-trit code for 124 recipients

**Proposition (Maximal packings).** At length 26 the bound of 124 in
the five-mark proof is attained. Moreover, every set of 124 words of
weight five sharing at most one mark per pair is maximal even among
unrestricted ternary 4-frameproof codes.

**Proof.** Use Jordan Boisclair's [52-point binary code](https://aeb.win.tue.nl/codes/cwc/d8/a52.8.5.124H)
from the same table, retained as `data/a52.8.5.124H`. With the same
bit convention, pair points as follows.
$$
 (0,1),(2,3),(4,10),(5,11),(6,16),(7,17),(8,14),(9,15),
 (12,18),(13,19),\quad (i,i+16)\quad(20\le i<36).
$$
The checker verifies that each of the 124 supports meets each pair at
most once, has size five and meets each other support in at most one
point. This gives the claimed construction.

In any such packing each of the 52 marks occurs at most 12 times
because its partners in the rows containing it must all be distinct.
There are $124\cdot5=620$ incidences, just four below $52\cdot12$.
Hence every mark occurs at least eight times. The supplier argument
above still applies with $26(2/8)^4<1$ and $21(2/7)^3<1$.
For the all-zero target use $24/124<1/4$. Thus an additional word needs
at least five marks and must share at most one mark with each old word.
Any five of its marks could therefore be appended as a new weight-five
row, contradicting $125\cdot5>52\cdot12$. $\square$

### Five cyclic orbits of weight nine

**Proposition (Cyclic nine-mark search).** Take five distinct full shift
orbits of ternary words of weight nine on 26 positions and delete any two
rows. It is impossible that each pair of remaining rows shares at most
two marks.

**Proof.** The proposed pair bound would suffice for separation since
$4\cdot2<9$. Every word has 26 distinct translates as $\gcd(9,26)=1$.
A violating pair in the full 130 rows would persist after deleting two,
because among the 26 simultaneous shifts at most four involve a deleted
row. Work with all 130 rows.

Call an intersection of exactly one mark a single. A given mark lies
in $d$ rows. For its 50 possible partners write $b_j$ for the numbers of
rows containing both. We have $\sum b_j=8d$, and
$\binom d2-\sum\binom{b_j}2$ counts the singles through this mark.
Nonnegativity and Cauchy–Schwarz give $d\le25$. Balancing the integers
$b_j$ gives the following upper bounds.

| $d$ | 20 | 21 | 22 | 23 | 24 | 25 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Singles at this mark | 10 | 6 | 3 | 1 | 0 | 0 |

By translation the two mark degrees are constant within each label and
sum to 45. Count singles by summing over the five seeds the numbers of
shifts of all five seeds meeting them in just one mark. This ordered
count equals twice the total singles divided by 26. The table therefore
bounds it by 20, 12 or 8 for degrees $(20,25),(21,24),(22,23)$.

If two seeds have counts $u,v$ of one label, their overlap summed over
relative shifts is $uv+(9-u)(9-v)$. For equal parities this is odd,
forcing a single. Among five seeds at least four unordered pairs have
equal parities. Thus at least eight ordered singles come from different
orbits. In the first degree case every partner count for the label of
degree 25 equals four by equality in the bound. Writing $u_i$ for the
five seed counts of this label gives $\sum u_i=25$ and
$\sum u_i(u_i-1)=25\cdot4$, hence all $u_i=5$. Then all ten pairs force
singles, using the full allowance of 20.

Within a seed the number of single shifts is even. Opposite shifts
pair off and the half-turn has even overlap. In all three degree cases
at least three seeds must therefore have no single shifts of their own.

The C++ checker considers each nine-position support up to rotation,
keeping its least integer mask, and every binary labelling on that
support. Of 5,370,652 orbits satisfying the internal pair bound, 4,200
have no single shifts. For all unordered pairs among these 4,200 it
checks all 26 relative shifts. The 7,464 compatible pairs each have
at least four single shifts. Three such orbits already require at least
$2\cdot3\cdot4=24$ ordered singles, a contradiction. $\square$

This excludes one construction using weight nine. Other orbit structures,
mixed weights above eight and separation using zeros outside the fixed
cores are not excluded by these arguments.
