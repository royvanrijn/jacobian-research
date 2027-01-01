# Three rows over a byte with one global check

**Theorem 1 (width).** Let $N$ be the greatest width of a linear maximally
recoverable (MR) grid $T_{3\times n}(1,1,1)$ over $\mathbb F_{256}$.
Then
$$
                         40\le N\le63.
$$
There is a further restriction on improving the lower bound. After the
normalization below, a wider grid shares at most 29 columns with the
specific 40-column grid in this note. This comparison allows arbitrary new
columns. The upper bound of 63 is independent of the starting grid.

A byte here is a field symbol. Only XOR is needed to test the coefficients.
The global check on *data* uses field multiplication too. For the 40-column
example there are 120 symbols and 77 information symbols. The row and
column sums have rank $3+40-1=42$, and the global check is independent
because it detects a rectangle.

## What the literature supplies

* [Brakensiek, Dhar and Gopi, v2](https://arxiv.org/pdf/2509.15013v2#page=8),
  Theorem 13, give $q=n^{m-1}$ for power-of-two $n$ and one global parity.
  This gives 16 columns here. Theorem 17 uses an odd prime power.
* [Kurz, v1](https://arxiv.org/pdf/2612.39280v1#page=2), §1.1 and §2,
  identifies the three-row binary problem with tricolored sum-free sets
  and gives the cycle criterion (1). The growing-prime construction in
  Theorem 1 does not specialize to this byte field. The fixed-characteristic
  exponent is asymptotic. The 17 columns over this field in Figure 2(b)
  have **two** global checks. I could not verify the small-field tables of
  the separate Filecoin Foundation preprint cited as [11] there.
* [Kleinberg, Theorem 1](https://arxiv.org/pdf/1605.08416v1#page=2)
  bounds the target set of a perfectly matched sequence. All our sums
  $a_i+b_i$ are distinct. At $p=2$ in dimension eight the theorem gives
  $3(1+8+28)=111$. Even the disjointness argument below gives 86.
* [Edel and Bierbrauer, Theorems 1 and 2 and Lemma 3](https://www.yvesedel.de/Papers/a40cap.pdf)
  give a 40-cap and maximality in $AG(4,4)$. This yields the construction
  below and limits the fixed $\mathbb F_4$ multiplier construction to 40.
  Their maximality result concerns caps. General grid labels need not use
  that multiplier.

The bounds here improve on the specified finite estimates. The comparison
is incomplete and carries no priority claim. All inputs to the interval and
the replacement result are checked below without assuming a cap classification.

## Erasures and additive triples

**Lemma 2 (cycle criterion).** Use one tensor-product local check per row
and per column, with nonzero weights $\beta_j$ across every row and
$\alpha_i$ down every column, and one linear global check. Scale symbol
$(i,j)$ by $\alpha_i\beta_j$ and divide its global coefficient by the same
factor. The local checks become sums. Adding multiples of the column
checks to the global check makes its columns $(a_j,b_j,0)$. Write
$c_j=a_j+b_j$. For $n\ge2$ maximal recoverability is equivalent to
$$
           a_i+b_j+c_k=0\quad\Longleftrightarrow\quad i=j=k.       \tag{1}
$$
This is a tricolored sum-free set in the additive space $V=\mathbb F_2^8$.
Any binary linear identification with the field works in both directions.

To prove this, draw an edge for each erased cell between its row and column.
The homogeneous local solutions have dimension $|E|-|V_E|+\kappa$,
with incident vertices $V_E$ and $\kappa$ components. Indeed, assigning
the edges outside a spanning forest determines the forest edges by leaf
elimination. The last equation in each component follows by summing the rest.
One extra equation can recover at most one degree of freedom. A forest
already recovers, and in cycle rank one the only free vector up to scale
is the indicator of the unique simple cycle. Some global check detects it
(for instance a coefficient on just one cycle edge). Thus every generically
recoverable pattern recovers precisely when all simple cycles have nonzero
global sum. One can decode the last free scalar by dividing the residual
global syndrome by this sum.

Rectangles test injectivity of each of $a,b,c$. Six-cycles use the three
row pairs once each, on distinct columns. Their sums are exactly the
left side of (1) with distinct indices. Two equal indices reduce to an
injectivity test, proving the equivalence. Throughout, deleting columns
preserves (1).

## A collision bound for any binary dimension

**Proposition 3 (pair sums).** For (1) of size $n\ge2$ in a binary vector
space of order $q$,
$$
                     4n^2\le q(n+3).                              \tag{2}
$$
In particular $n\le66$ for a byte. This argument gives a separate bound
without a computer.

Write $A,B,C$ for the three coordinate sets. For $d\ne0$, let $r_A(d)$
count indices $i$ with $a_i+d\in A$ and define the other two counts likewise.
The three sets of indices are disjoint. For instance $a_i+d=a_j$ and
$b_i+d=b_k$ would give $a_j+b_k=c_i$. Thus $u=r_A+r_B+r_C\le n$.
Summing gives $3n(n-1)\le n(q-1)$, in particular $n<q$.

Let $t(x)$ count ordered representations $x=a_i+b_j$. On $C$ it is one.
Counting pairs of distinct representations by the common difference gives
$$
 \sum_{d\ne0} r_A(d)r_B(d)=\sum_{x\notin C}t(x)(t(x)-1)
 \ \ge\ n(n-1)\frac{n^2-q}{q-n}.
$$
The inequality uses Cauchy–Schwarz and $\sum_{x\notin C}t(x)=n(n-1)$.
Sum over the three choices of colors. At each difference the sum of
pairwise products is at most $u^2/3\le nu/3$, so the total is at most
$n^2(n-1)$. Rearranging gives (2).

## Excluding 64 by Walsh coefficients

It suffices to rule out exactly 64 triples. Use $A_0=A,A_1=B,A_2=C$ and
the integer sums
$$
 s_i(f)=\sum_{x\in A_i}(-1)^{f(x)},\qquad z_i(f)=|s_i(f)|/2
 \qquad (f\in V^*).
$$
The key constraint is that the odd values of $z_i$ occupy a whole
half-space when present. Among the even values, those congruent to two
modulo four also have a minimum support. These constraints rule out
concentrating almost all the squared mass on large, nearly equal triples
of absolute values.

**Lemma 4 (Walsh constraints).** At width 64, summing over nonzero $f$,
$$
 \sum z_i^2=3072,\qquad
 \sum -s_0s_1s_2/8=30720.                                         \tag{3}
$$
Indeed, the sum of a character over the dual is 256 at zero and zero
elsewhere by pairing the two signs. The second moments including zero
are $256\cdot64$ by injectivity, and the sum of products including zero
is $256\cdot64$ by (1). Subtract the trivial character and scale.

At each frequency $0\le z_i\le32$ and $\sum_i z_i$ is even. Each column
contributes a sign triple of product one, and its sign sum is 3 or $-1$,
so $\sum_i s_i$ is divisible by four. If $s_0s_1s_2<0$, flip two signs
if necessary to make all three sums negative. Each column still contributes
at least $-1$ to the sum, so $\sum_i z_i\le32$. Consequently
$$
 -s_0s_1s_2/8\ \le\ T(z):=
 \begin{cases}z_0z_1z_2&\sum_i z_i\le32,\\0&\text{otherwise}.\end{cases}
$$

Set $L_i=[z_i\text{ odd}]$ and $Q_i=[z_i\equiv2\bmod4]$. If $w_i$ is
the weight of $(f(x))_{x\in A_i}$, then $z_i=|32-w_i|$ and
$L_i=f(\sum_{x\in A_i}x)$ over the binary field. A nonzero $L_i$ has
weight 128. For **every** $i,j$,
$$
                          \sum L_i z_j^2\le2048.                    \tag{4}
$$
For $L_i(f)=f(d)$ with $d\ne0$, expand the square and sum using
$[f(d)=1]=(1-(-1)^{f(d)})/2$. This gives
$256(64-|A_j\cap(A_j+d)|)/8$. A zero form gives zero.

On $\ker L_i$, $Q_i$ equals $\binom{w_i}{2}\bmod2$, a polynomial of
degree at most two obtained by summing all pair products of the bits.
Outside the kernel $Q_i=0$. A nonzero Boolean polynomial function of
degree at most $r$ on $m$ bits has at least $2^{m-r}$ ones. For a
nonconstant function choose a variable on which it depends. The sum
modulo two of the two restrictions has degree at most $r-1$ and is
nonzero. Every one there yields at least one original one, giving
induction from the constant case. Apply this in linear coordinates
on the kernel. Neither indicator counts the trivial character.

| Type | Weight of $L_i$ | Weight of $Q_i$ |
|---|---:|---:|
| Z | 0 | 0 |
| Q | 0 | at least 64 |
| L | 128 | 0 |
| B | 128 | at least 32 |

The three linear forms sum to zero by the diagonal identities, so
exactly one nonzero form is impossible. After permuting colors there
are 14 profiles, with $r=0,2,3$ nonzero forms and $(r+1)(4-r)$ choices
of how many quadratics are nonzero inside each group.

**Lemma 5 (integer certificate).** For every profile the constraints
above imply $\sum_{f\ne0}T(z(f))<30720$.

The table in [the Walsh checker](replay/check_grid_walsh.py) is a dual
certificate. Its row $(d,a,b,c,P)$ for each profile satisfies
$$
 d\,T(z)\le
 \sum_{i=0}^2 (a_i z_i^2-b_i L_i-c_i Q_i)
 +\sum_{(i,j,v)\in P}v L_i z_j^2.                                 \tag{5}
$$
Here $d>0$ and all discounts $b_i,c_i$ and multipliers $v$ are
nonnegative. To verify (5), enumerate each coordinate from 0 through
32, discarding forbidden residues and odd total sums. The right side
summed over nonzero frequencies is at most
$$
 3072\sum_i a_i-128\sum_{L_i\ne0}b_i-\sum_i c_i q_i
 +2048\sum_{(i,j,v)\in P}v,\tag{6}
$$
where $q_i$ is the minimum weight in the last column of the table.
For example LLZ uses
$3T\le10\sum z_i^2-20L_0+L_0z_2^2$. Its summed bound is
$92160-2560+2048=91648<3\cdot30720$.
The checker verifies every pointwise inequality and that (6) is strictly
less than $30720d$ in each row. The smallest difference before division
by $d$ is 64. This contradicts (3) and proves $N\le63$.

For finding such rows, one can minimize (6) with $d=1$ under the
pointwise linear constraints. Clear denominators or round and retest
the inequalities exactly. The retained integers alone suffice for the
proof. No optimizer verdict or numerical tolerance is used.

## Forty columns

**Proposition 6 (construction).** The following labels give 40 columns
satisfying (1). Work in $\mathbb F_4=\{0,1,\omega,\omega^2\}$,
$\omega^2=\omega+1$. Identify its elements in that order with two-bit
integers 0 through 3. Pack four coordinates from low bits to high bits.
Write $W$ for multiplication by $\omega$ in each coordinate. It is
binary linear and $I+W=W^2$. In particular no special multiplication
table for the byte field is required to generate the labels.

Use the points $K$ from Edel and Bierbrauer, Lemma 3. For each
$a,b,c,d,e\in\mathbb F_4$ with $ad+bc=1$ put
$$
 F_e(a,b)=\omega^2(ae+be^2)+(ab)^2,\qquad
 p=(F_e(a,b),F_e(c,d),ab,cd).
$$
Keep distinct points and use the global columns $(p,Wp,0)$ in increasing
byte order. The [cap checker](replay/check_grid_cap.py) obtains 40 points
and checks (1) on every ordered index triple. For intuition, the equation
$x+Wy+W^2z=0$ with distinct points says that they lie on one affine
$\mathbb F_4$ line. Conversely any collinear triple can be so ordered,
since the two ratios other than zero and one are interchanged by swapping
the two endpoints. This explains the cap comparison.

## How many columns must change?

**Proposition 7 (replacement obstruction).** A family satisfying (1) of
size at least 41 cannot retain 30 or more of these 40 columns.

Use point labels $(x,y,z)$ for a column with differences
$(x,Wy,W^2z)$. The diagonal condition is $x+Wy+W^2z=0$. The old columns
are $(p,p,p)$, $p\in K$. Let $D$ be exactly the deleted old points,
$k=|D|\le10$. By discarding excess fresh columns we seek $k+1$
columns different from **all** old ones.

For each $x\notin K$, form the pairs of old points $(y,z)$ such that
$x=Wy+W^2z$. The checker finds 96 lists of five and 120 lists of nine,
each with disjoint endpoints. In fact each line through $x$ with two
old points gives one ordered pair. For $x$ to occur in a fresh column
every pair must meet $D$, or (1) fails against two retained columns.
Cycling the three point coordinates preserves the equation, so this is
the same test in all three positions. Write $E(D)$ for the exterior
points passing it. Every fresh column uses only $D\cup E(D)$ by
injectivity. It must use at least one exterior point, since a triple
entirely in $K$ would be an old column. Therefore
$$
                         3|E(D)|\ge k+1.                           \tag{7}
$$

The following finite enumeration in the cap checker proves the claim.

1. For a point of $E(D)$, choose one deleted endpoint from every pair.
   Thus $D$ contains one of the enumerated five- or nine-element sets.
   Reduce these sets by the affine maps of Edel and Bierbrauer, §2.
   For each proposed map $g$ check bijectivity, preservation of $K$,
   and that $g-g(0)$ is additive and commutes with $W$. Removing one
   set bit at a time proves additivity from the tests on bytes.
   Hence applying $g$ simultaneously in the three positions preserves
   (1), since $I+W+W^2=0$. Only images of chosen representatives are
   discarded. Applying the inverse sends any extension back to one of
   the 8 five-element or 109 nine-element representatives.
2. Enumerate all supersets of each representative through size ten by
   adding unused indices in increasing order. For each exterior point
   store 15 plus the number of unhit pairs in a five-bit field. This
   ranges from 15 to 24. A new deletion subtracts the incident pairs
   except those already hit at the other endpoint. The high bit is zero
   exactly for members of $E(D)$. All completed updates fit their slots.
   Of 3,076,832 visits with multiplicity, 149,452 survive (7).
3. For each ordered $x,y$ in the allowed set, the third point is
   $z=W(x+Wy)$. Keep it if allowed, excluding just old triples.
   In particular $(x,x,x)$ is allowed for exterior $x$. In scaled
   coordinates keep a pair of fresh candidates compatible if they
   differ in all three positions and no choice of one coordinate from
   each plus the remaining coordinate from a retained column sums to
   zero. Every successful extension is a clique for these pair tests.
   Branch on the first chosen candidate, keeping later compatible
   candidates. Prune if too few remain or too few distinct first
   coordinates remain. No clique of size $k+1$ survives. This suffices
   even though a clique could still fail (1) on three fresh columns.

## Replay and remaining question

Run from the repository root with Python 3.12.3, standard library only.

```sh
python3 research/combinatorics/replay/check_grid_walsh.py
python3 research/combinatorics/replay/check_grid_cap.py
```

The internal replay passed 92,742 pointwise checks over 14 profiles,
2,340 rectangles and 59,280 six-cycles. The replacement counts after
(7) for $k=7,8,9,10$ were 34, 1,517, 4,877 and 143,024, with none
for smaller $k$. The checkers reject two invalid certificate rows,
a repeated column and three collinear points. These are finite checks
of the stated inputs. The mathematical reductions require separate review.

**Open question.** What is $N$ between 40 and 63? A width-41 witness
must leave the fixed multiplier cap construction and, in the coordinates
above, discard at least eleven old columns. The Walsh argument excludes
64 using the residue classes for that width. The same table cannot be
applied unchanged at 63.
