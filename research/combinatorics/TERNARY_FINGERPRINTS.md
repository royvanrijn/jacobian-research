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
