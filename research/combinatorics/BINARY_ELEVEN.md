# Short minimal binary codes of dimension eleven

For the shortest length of a binary minimal linear code we obtain
$$
                     33\le m(11,2)\le35.
$$
The lower bound is a weight argument. It also excludes even codes at
length 33. At the other end, [Chubenko and Kurz, §4, Table 2](https://arxiv.org/html/2312.00885v3#S4)
give 31–35 and exhibit length 35. The [complement marker](../../unpublished/universal-binary-codes/main.tex)
in Proposition 4.3 gives 32 as a lower bound. Here we count how many
coordinate characters can contribute to a quadratic sum after adding
a parity bit. The lower bound uses no classification or computer search.

The construction problem at lengths 33 and 34 remains open here.
There is a sharp symmetry constraint. With distinct nonzero columns,
length 35 is optimal among codes with any nonidentity coordinate
automorphism. We exhibit an order-three action and exclude all
prime-order actions below that length. Even an asymmetric construction
cannot retain 30 columns of a cyclic $[31,10]$ seed on ten rows.
The [prime construction](THETA_PRIME_CODES.md) concerns growing dimensions.

## The length obstruction

**Theorem (Length and parity).**
No even binary linear code of length 34 and dimension
12 containing $\mathbf1$ has distance at least 12. Consequently
$m(11,2)\ge33$, and a minimal binary $[33,11]$ code must contain an
odd word.

**Proof.** Suppose $T$ were such an even code. Its weights other than
$0,34$ lie in $\{12,14,16,18,20,22\}$ by complementation.
Write $B_j$ for the number of weight-$j$ vectors of $T^\perp$ and
$K_j(w)=[z^j](1-z)^w(1+z)^{34-w}$. Summing $(-1)^{a\cdot x}$
over $x\in T$ and all $a$ of weight $j$ in either order gives
$\sum_{x\in T}K_j(\operatorname{wt}x)=4096B_j$.

Set $q(x)=\operatorname{wt}(x)/2\bmod2$ and let $\ell_i$ evaluate
coordinate $i$ on $T$. For a linear form $\ell$ on $T$ put
$$
 W(\ell)=\sum_{x\in T}(-1)^{q(x)+\ell(x)},\qquad S=\sum_{i=1}^{34} W(\ell_i).
$$
A word of weight $w$ contributes $L(w)=(-1)^{w/2}(34-2w)$ to $S$.
On the six interior weights $8L=47+9K_2+K_4$. The values are
unchanged by complementation.

| $w$ | $K_2$ | $K_4$ | $L$ |
|---:|---:|---:|---:|
| 0 | 561 | 46376 | 34 |
| 12 | 33 | −264 | 10 |
| 14 | 1 | −104 | −6 |
| 16 | −15 | 104 | 2 |

Correcting for the two end words gives
$$
 S=512(47+9B_2+B_4)-12800=11264+4608B_2+512B_4.               \tag{1}
$$

Now let $R=T\cap T^\perp$, and let $r=12-\dim R$ be the rank of the
dot product on $T$. It is alternating, hence of even rank, and
$\mathbf1\in R$, so $r\le10$. The dot product is the polar form of
$q$ by the weight formula for a sum of two binary words. In particular
$q|_R$ is linear. Substituting $x+z$ for the second variable in the
square gives
$$
 W(\ell)^2=4096\sum_{z\in R}(-1)^{q(z)+\ell(z)}.
$$
Thus the only contributing coordinates satisfy
$\ell_i|_R=q|_R$, each contributing in absolute value
$H=2^{12-r/2}$. There are two useful bounds on their number.

* For $r=0,2$ there are only $2^r$ distinct extensions of $q|_R$ to
  $T$. Every repetition beyond the first costs at least one pair of
  equal coordinate forms, and these pairs are counted by $B_2$.
  Hence $S\le H(2^r+B_2)\le8192+4096B_2$, contradicting (1).
* For $r\ge4$ every contributing coordinate vanishes on
  $U=\ker(q|_R)$, of dimension $a=11-r$ since $q(\mathbf1)=1$.
  If $U$ uses $s$ coordinates, its weight sum is $2^{a-1}s$ and
  is at least $12(2^a-1)$. For $r=4,6,8,10$ this gives respectively
  $s\ge24,24,21,12$. So $S\le(34-s)H$ is at most
  $10240,5120,3328,2816$ respectively, again impossible.

To apply this, recall that minimality means pairwise intersection of
nonzero supports. A disjoint pair gives a containment by summing,
and summing two words in strict containment gives a word disjoint
from the smaller. In a rank-eleven generator the columns on a
nonzero support must span all eleven dimensions or a disjoint word
exists. The columns off it must span the ten-dimensional kernel of
the message or a proper containment exists. Hence
$11\le\operatorname{wt}(c)\le n-10$ for $c\ne0$.

Pad a prospective code of length at most 32 with zeros to length 32.
Append a zero coordinate, then adjoin $\mathbf1$ as an extra row.
The result has length 33, dimension 12 and distance at least 11.
Extending by parity retains the all-ones word and gives exactly the
forbidden parameters. For an even code of length 33 the same marker
construction already gives an even length-34 code of distance at
least 12. $\square$

## A direct test at the two remaining lengths

Equivalently, seek a binary linear code $D$ of dimension 12 on
$N=34$ or $35$ positions containing $\mathbf1$, of distance at
least 11, with no three nonzero words partitioning the coordinates.
The only forbidden weight triples, up to permutation, are

| $N$ | Partition weights |
|---:|---|
| 34 | $(11,11,12)$ |
| 35 | $(11,11,13)$ or $(11,12,12)$ |

Indeed the marker above produces such a $D$ from a minimal code.
Conversely shorten $D$ at any position, keeping the words zero
there and deleting that coordinate. The dimension is eleven.
A disjoint pair in the shortening completes to a partition in $D$
by adding both words to $\mathbf1$. Conversely, in any partition
the other two words miss the chosen position and survive as a
disjoint pair. Thus one may test just the disjoint weight-11 pairs
when $N=34$, and also the disjoint weight-12 pairs when $N=35$.

## The shortest example with an odd-order symmetry has length 35

**Proposition (Odd-order symmetry).**
A binary minimal linear code of dimension 11 and length
at most 34 with distinct nonzero columns has a coordinate automorphism
group of order a power of two, possibly one. At length 35 there is
a binary minimal code of dimension 11 with distinct nonzero columns
and an automorphism of order three.

In particular, this excludes an odd cyclic symmetry on the desired
column set. Removing repeated or zero columns preserves minimality but
can destroy a permutation acting only on repeated coordinates.

### Which cycles can occur?

Use the [weight bounds](THETA_DIMENSION_TEN.md#1-the-short-argument)
$k\le w\le n-k+1$ for nonzero words of a binary minimal $[n,k]$ code
and the length bound $n\ge33$ just proved for $k=11$.
We use the elementary length bound
$g_q(a,d)=\sum_{j=0}^{a-1}\lceil d/q^j\rceil$
for an $a$-dimensional $q$-ary code of minimum distance at least $d$.
Indeed, deleting the support of a minimum word of weight $D$ leaves
dimension $a-1$ and distance at least $\lceil D/q\rceil$. In a coset of
the word's span the average weight on its support is $D(1-1/q)$.
A representative of at most this weight must retain at least
$\lceil D/q\rceil$ nonzero symbols outside unless the coset is
zero. Iterate.

Suppose an automorphism has odd prime order $p$, with $b$ cycles of size
$p$. Summing the powers of the permutation projects the code onto its
fixed subcode $F$, of dimension $f$. Its kernel $M$ vanishes on fixed
positions and has even weight on every cycle. Thus the original code is
$F\oplus M$. The action on the code is nontrivial since the columns
are distinct, so $M\ne0$. Let $d$ be the order of $2$ modulo $p$.
Each irreducible factor of $1+X+\cdots+X^{p-1}$ has degree $d$ by the
Frobenius orbit of a primitive root. The factors are distinct, so the
action splits $M$ into vector spaces over fields of degree $d$. In
particular $11-f$ is a positive multiple of $d$.

For a nonzero fixed word let $S$ be the set of cycles on which it is
one. Restriction of $M$ to $S$ and restriction to the complementary
cycles are both injective. A nonzero word in either kernel would be
disjoint from the fixed word or strictly contained in it. Consequently
the masks $S$ determine their fixed words, and no mask is all ones.
Writing $P$ for their binary space (including zero), we obtain
$\dim(P+\langle\mathbf1\rangle)=f+1\le b$. When the cyclotomic polynomial
is irreducible, $M$ is an $r=(11-f)/d$ dimensional code over
$\mathbb F_{2^d}$ on the $b$ cycles. Both $S$ and its complement must then
have size at least $r$, so the enlarged binary space has distance at
least $r$.

The orders $d$ for $p=3,5,7,11,13,17,19,23,29,31$ are respectively
$2,4,3,10,12,8,18,11,28,5$. Since $b\le\lfloor34/p\rfloor$, the only
possibilities for $p\ge7$ after the dimension tests are
$(p,f)=(7,2),(11,1),(23,0)$. At most $2^f-1$ coordinates can be fixed,
since their columns are distinct nonzero forms on $F$. This leaves
only $p=11,b=3$. For $p=5$ we need $f=3$ and $r=2$. Every nonzero word
of $M$ uses at least five cycles. Averaging over its 15 nonzero
scalar multiples gives binary weight $5\cdot 8/15$ per active cycle,
and the total is at least 11. Thus $b=6$ and no two columns of the
two-row matrix are proportional.

For $p=3$ each nonzero symbol has binary weight two, so $M$ has
quaternary distance at least six and $b\ge g_4(r,6)=r+6$ for $r\ge2$.
The compressed fixed code, keeping one bit per cycle and every fixed
position, is itself binary minimal. Its length is at most $34-2b$.

- For $f=9$, $b\ge10$, whereas length at least $2f-1=17$ is necessary.
  For $f=7$ the enlarged space has parameters $[b,8,\ge2]$, so $b\ge9$.
  The [complement marker](THETA_DIMENSION_TEN.md#1-the-short-argument)
  gives compressed length at least $g_2(8,7)-1=17$, again impossible.
- For $f=5$, $b=9$ would give an enlarged binary $[9,6,\ge3]$,
  impossible since its nine parity-check columns must be distinct
  nonzero three-bit vectors. Also $b=11$ would require compressed length
  at most 12. Pad that code to length 12 and apply the marker. In the
  resulting $[13,6,\ge5]$ containing the all-ones vector the even part
  has dimension five and nonzero weights 6 and 8. Its effective length
  is at least $g_2(5,6)=13$. Summing weights gives multiplicities
  $20,11$. Then $\sum w(w-1)=1216<13\cdot12\cdot8$, impossible since
  every ordered pair of distinct positions is jointly one at least
  eight times. This leaves $b=10$.
- For $f=3$, $b=10$ or 11. For $f=1$, $b=11$. In this last case take
  the five-cycle side of the partition as information set for $M$.
  Pad the fixed part to one nonzero coordinate if necessary. If a
  quaternary word is active on $u$ information cycles and $v$ other
  cycles, adding the fixed word gives weight $16-2u+2v$ or
  $19+2u-2v$. In both cases $11\le w\le24$ forces
  $-2\le v-u\le4$.

### Covering the possible moving codes

The [checker](replay/check_binary_eleven_odd.cpp) uses the field
$\mathbb F_2[X]/(1+\cdots+X^{p-1})$ in the remaining cases. Multiplying
a representative of degree below $p-1$ by $1+X$ gives an even binary
cycle. This bijection intertwines multiplication by $X$ and rotation.
For $p=11$ all three columns are nonzero since each cycle moves some
codeword. Normalize the first to 1. For $p=5$ a change of basis and
reordering puts the first three distinct projective points at
$0,\infty,1$ (finite slope $a$ denotes $(1,a)$). Enumerate increasing
triples of other slopes. A common scalar fixes the first column
multiplier at 1. In both cases independently rotating each other cycle
leaves $(2^{p-1}-1)/p$ multiplier representatives per column.

For triples generate $[I_r\mid A]$ over $\mathbb F_4$. Each row of $A$
has weight at least five. Independent column scaling is available by
rotation. Sort the columns of $A$ lexicographically and require their
first nonzero symbols to equal 1. At each new row also normalize the
first nonzero entry among columns with nonzero earlier prefix to 1.
Indeed, in the first eligible equal-prefix block scale the row to
turn one nonzero entry into 1, restore its identity column by scaling,
then sort each tied block and normalize newly active columns. Earlier
prefixes remain unchanged. The integer order on symbols has 1 first
among nonzero symbols. For each new row, test all sums with earlier
rows at new coefficient 1. Scaling covers the other nonzero coefficients.
For $r=5$ the additional difference test above already leaves no matrix.

For $r\le4$ reduce repetitions by choosing successive basis columns
of greatest score outside the previous span. The score for a point
is the sum of $32^{c_H}$ over projective hyperplanes containing it,
where $c_H$ counts columns in $H$. This is invariant under the basis
change and independent scalings. Here $c_H\le b-6\le5$ and there are at
most 85 hyperplanes, so unsigned 32-bit arithmetic suffices.
Scores on the basis must decrease weakly, and a remaining column whose
last nonzero entry is in row $i$ cannot outscore basis point $i$.
No zero column is possible on a moving cycle. Finally take the least
sorted list of normalized tail columns over diagonal row scalings
with first multiplier 1. Each column is encoded as its least scalar
multiple in base four. At most seven bytes suffice. Equal keys therefore
give equivalent matrices, with identity columns restored by scaling.

### Testing fixed words

Pad fixed positions to $t=34-pb$. For each surviving $M$ test the
binary weight bounds and intersection internally (automatic for triples,
since two sets of six out of eleven meet and two even nonzero triples
meet). For each proposed nonzero mask $s$ compute the interval of
allowed fixed-position weights by requiring
$$
 11\le \operatorname{wt}(x+R(s))+a\le24\qquad(x\in M),
$$
where $R$ repeats a bit over a cycle and $0\le a\le t$. Also require
every nonzero $x\in M$ to meet every word of $M+R(s)$. For triples
simultaneous rotation lets the first nonzero scalar of $x$ be 1,
since $R(s)$ is fixed and the other word runs through a whole coset.

Enumerate spaces $P$ of allowed masks by successively taking the least
unused mask outside the preceding span and checking every new sum. For
this greedy basis the new coset lies above all previous masks. Indeed
the greatest set bit of each new basis mask is higher than all earlier
ones, since otherwise one could clear earlier pivot bits to obtain a
smaller choice outside the span.

For $f=5$ there is a shorter enumeration. The enlarged binary
$[10,6,\ge3]$ has ten distinct nonzero parity-check columns in four
dimensions summing to zero. The five missing nonzero vectors also
sum to zero and any four form a basis, since no proper subset can sum
to zero. Their ten pair sums are distinct and give exactly the ten
columns. Label them by the edges of $K_5$. Then a set of columns sums
to zero exactly when its edge degrees are even. The only other
possible parity vector is all ones, which has odd weight.

Use all $10!/5!=30240$ edge assignments up to vertex permutations.
Label the edge at position zero by $01$, orient it by the next incident
edge, and order the remaining vertices by their edge to vertex zero.
In the ordered cycle space $K[0],\ldots,K[63]$ the checker verifies
linearity in the index and $K[63]=\mathbf1$. Every complement of
$\langle\mathbf1\rangle$ is
$K[i]+(a\cdot i)\mathbf1$ for $0\le i<32$ and some five-bit $a$.

For every retained projection assign the $t$ fixed bits to each basis
row in all ways, sorting fixed columns by their prefixes. For each new
sum check its weight interval. Two masks whose fixed bits are disjoint
require intersection of every pair from the corresponding moving
cosets, including within a coset when its fixed bits vanish. The checker
tests all these pairs and caches each result for this $M$. No lift
survives. By Cauchy's theorem this proves the exclusion.

### Attainment with a three-cycle action

The following eleven row masks generate a binary minimal $[35,11,11]$
code. Number the coordinates 0 through 34 from the low bit.

~~~text
3681288195 7362576390 3674320920 7348641840 3233493184 6450241920
3905697280 6857190400 25887277055 18119425592 16121069511
~~~

The example comes from the same triple construction with $b=11$,
$f=3$ and two fixed positions. To check attainment directly, form all
binary sums of these rows. There are 2,048 words and 35 distinct
nonzero columns. Simultaneously rotating the eleven triples
$(3j,3j+1,3j+2)$ for $0\le j<11$ preserves the word set. All
2,094,081 unordered pairs of different nonzero words intersect. As
a negative control, puncturing at coordinate 33 gives nine disjoint
pairs. These checks use the displayed rows independently of the
enumeration.

### Replay and scope

Run with assertions enabled from the repository root, using GCC 13.3.0.

~~~sh
mkdir -p .scratch/binary11
g++ -std=c++17 -march=native -O3 -Wall -Wextra -Wpedantic research/combinatorics/replay/check_binary_eleven_odd.cpp -o .scratch/binary11/odd
.scratch/binary11/odd
~~~

The internal run returned these counts. Trials count complete tuples
of slopes and multipliers for $p>3$, or systematic matrices after the
row tests for triples. Constituents count the remaining moving codes
entering the mask tests. Projections count spaces sent to the fixed-bit
lift. These presentations can include equivalent codes. An unexcluded
lift or five-row matrix terminates the checker unsuccessfully.

~~~text
length 35 distance 11 disjoint 0 after puncture 9
p b f trials constituents projections
11 3 1 8649 212 0
5 6 3 88452 2680 0
3 11 1 0 0 0
3 10 3 1926 450 0
3 10 5 33915 184 4268928
3 11 3 26513905 10940 1041024
~~~

[Chubenko and Kurz, Definition 4 and Section 4](https://arxiv.org/html/2312.00885v3#S4)
use generalized circulant matrices for short constructions and give
a length-35 example with trivial automorphism group by inverse projection.
The proposition rules out odd-order symmetry at lengths 33 and 34.
A subcode or puncturing can break this symmetry.

## Involutions on the coordinates

**Theorem (Trivial automorphism group below length 35).**
A minimal binary linear code of dimension eleven and length at most
34 with distinct nonzero columns has trivial coordinate automorphism
group.

It remains to exclude an involution, since a nontrivial group of
order a power of two contains one. Distinct columns make the action
on words faithful. We will exclude any involutory permutation acting
nontrivially on the words, allowing repeated and zero columns.

### From an involution to two smaller codes

Pad to length 34 by fixed zeros. If a swapped pair is always equal on
the code, replace that swap by two fixed points. Suppose there remain
$t$ swaps and $f=34-2t$ fixed points. Order the coordinates as
$(x,e,y)$ in blocks of lengths $t,f,t$. The involution $\tau$ exchanges
$x$ and $y$. Define
$$
 A=\{x+y:(x,e,y)\in C\},\qquad
 D=\{(x,e):(x,e,x)\in C\}.
$$
Write $r=\dim A$ and $d=\dim D=11-r$. Since
$(1+\tau)(x,e,y)=(x+y,0,x+y)$, we have $A\times0\subseteq D$.
Thus $1\le r\le5$. Every column of $A$ is nonzero by the choice of
swaps.

By the [binary intersection criterion](THETA_DIMENSION_TEN.md#1-the-short-argument),
$A$ and $D$ are minimal. The words of $C$ other than zero have weights
11 through 24. For every $a\in A\setminus\{0\}$ the projection of
$D$ onto the support of $a$ in its first $t$ coordinates is injective.
A nonzero kernel element would give a fixed word disjoint from
$(a,0,a)$. In particular $A$ has minimum distance at least $d$,
and the projection $D'$ of $D$ onto the first $t$ coordinates has
dimension $d$.

The binary Griesmer bound gives $t\ge10,14,14,14,13$ for
$r=1,2,3,4,5$, respectively. Here the bound in dimension $b$ and
distance $s$ is $\sum_{j=0}^{b-1}\lceil s/2^j\rceil$, by the
[minimum-word deletion argument](THETA_DIMENSION_TEN.md#two-shortenings).
For $r=1,2$ the same bound on $D$ gives $34-t\ge26,24$
respectively, impossible. We use $m(7,2)=20$ from
[Chubenko and Kurz, §4, p. 13](https://arxiv.org/pdf/2312.00885v3#page=13),
their LinCode enumeration, without replaying it. For $r=3$ we would
have a minimal code $D$ of dimension eight and length at most 20.
Requiring a zero at one nonzero column and deleting that column
gives a minimal code of dimension seven and length at most 19.
For $r=4$ the same input forces $t=14$.

### Enumerating the fixed codes

The [checker](replay/check_binary_involutions.cpp) uses binary masks
with the first coordinate in the low bit. It enumerates marked codes
$(D,A\times0)$ up to changes of basis and permutations within the
two coordinate blocks. Every nonzero $(v,e)\in D$ must satisfy
$$
 11\le2\operatorname{wt}(v)+\operatorname{wt}(e)\le24.
$$

**Rank four.** The $14$ columns of $A$ are all the nonzero
four-bit columns except one. Indeed its fifteen nonzero weights sum
to $14\cdot8=112$, so their excesses over seven sum to seven.
For each nonzero column $p$, summing weights over $u\cdot p=1$
gives $56+4m_p$ with $m_p$ its multiplicity. Therefore
$4m_p\le7$ and $m_p\le1$. Omit mask 15 and place the identity first.

Label cosets modulo $A$ by clearing the first four bits. Retain the
nonzero labels whose full cosets meet the support of every nonzero
member of $A$. Enumerate three-dimensional subspaces of these labels,
requiring their lists in binary coefficient order to increase. Every
subspace has such a basis by taking a reduced basis with successive
highest bits increasing and all other pivots cleared. There are 224
eligible labels, 1,792 two-dimensional spaces and 448 three-dimensional
spaces. For each of the last, $D$ is the graph over $D'$ of a linear
map vanishing on $A$. Try all nondecreasing lists of six three-bit
columns for this map, allowing zero and repetitions. Check the weight
bounds and all intersections in $D$. There are 3,136 presentations.

**Rank five.** Start $A$ with the identity and enumerate the other
$t-5$ columns as nondecreasing masks in $1,\ldots,31$. For prefixes
of up to five extra columns, discard any prefix that decreases after
permuting the five rows and sorting. In a least complete list this
cannot happen, since sorting with the remaining columns can only
further decrease the initial segment. Prune when even extending to
length 17 cannot bring a weight up to six. At the target length,
test intersection and the weight range $6,\ldots,12$. A word of
weight 12 already meets every word of weight at least six.
For $t=13,\ldots,17$ the counts up to equivalence are
$0,2,23,239,1184$.

Choose a nonzero coset $v+A$ for the additional projected row,
clearing the first five bits and sorting its bits on equal extra
columns of $A$. Every element of this coset must intersect each
nonzero word of $A$, hence have weight at least five by injectivity
of $A$ on its support. Let $l,L$ be the minimum and maximum
coset weights. The additional row on the fixed coordinates consists
of $j$ ones followed by zeros up to permutation. Try
$$
 \max(0,11-2l)\le j\le\min(f,24-2L).
$$
When $j=0$ check intersections within the coset as well.

**Equivalence test.** On $A$ alone, color each message by its weight.
For $D$, color by membership in $A\times0$ and the two separate
block weights. The checker packs these integers injectively on the
indicated ranges. A hash groups possible matches. Only a linear
bijection preserving every color permits removal. The search extends
the images of a basis one vector at a time, checking all new sums
for nonvanishing and color. The weight function on a block of length
$b$ determines all its column multiplicities by Walsh inversion,
since $b-2\operatorname{wt}(uG)$ is the character sum over the
columns. Thus the test induces actual permutations of the two blocks
preserving the marked subcode.

### Lifting all difference words

Write $V=\mathbb F_2^{t+f}/D$. For $a\in A$ the possible $(x,e)$
above $a$ form one coset $z_a\in V$. These labels are linear in $a$.
Conversely a linear map $A\to V$ defines all words by
$$
 (x,e,x+a),\qquad (x,e)\in z_a.
$$
This gives dimension eleven and is invariant since $(a,0)\in D$.
The checker represents labels by clearing pivot coordinates of $D$.
The pivots all lie among the first $t$ coordinates by injectivity of
the projection onto $D'$.

For each nonzero $a$, test every label and all its representatives.
Require the word weight to be in $[11,24]$. Its occupied positions
after compressing the pairs have mask $(x\mathbin{\mathrm{OR}}a,e)$.
This mask cannot be a subset of a nonzero fixed mask or of its
complement. The tests exclude containment in a fixed word and
disjointness from a fixed word. They also exclude disjoint words
with the same nonzero difference, since their sum would be a fixed
word containing each.

For distinct nonzero $a,b$, work in $V^2$ modulo the span of
$$
 (a_j[e_j],b_j[e_j])\qquad(1\le j\le t),
$$
where $[e_j]$ is the label of the unit coordinate. These translations
swap the two coordinates of pair $j$. For any two words $X,Y$
above $a,b$, test for disjointness of each pair among $X,Y,X+Y$.
At a position in the union of the supports of $a,b$, the following
table gives one choice of first bits of $X,Y$ for each disjointness
condition. Its translate by $(a_j,b_j)$ is the only other choice,
as can be checked on the two bits of each word in the pair.

| $(a_j,b_j)$ | $X,Y$ | $X,X+Y$ | $X+Y,Y$ |
|---|---|---|---|
| 10 | 00 | 01 | 00 |
| 01 | 00 | 00 | 10 |
| 11 | 10 | 11 | 00 |

Outside the union, including the fixed positions, the two bits of
$X,Y$ can be any of $00,10,01$ in the first test, $00,11,01$ in
the second and $00,10,11$ in the third. The checker enumerates these
choices recursively and marks the corresponding classes in the
quotient. A marked class rejects the pair of labels. Indeed adding
elements of $D$ changes representatives freely, and undoing any
swaps preserves disjointness. Conversely every disjoint pair gives
one of the marked classes. This checks an entire line
$\{a,b,a+b\}$ at once.

Extend the map one basis image at a time. The floating-point score
only orders the basis. For every new basis element use swaps at
positions absent from the previous support union to clear pivot bits
of the span of their unit labels. These swaps fix all previous images.
Also sort the new bits on adjacent fixed positions still equal in
all fixed and earlier rows. This preserves the cleared pivots, since
swapped-pair labels are the only ones used in this reduction and
the pivots of $D$ lie in the first block. More explicitly, permuting
equal fixed columns acts by permuting just those bits on reduced
representatives. The unit labels used for swaps are invariant under
these permutations. Their span is constant within each such run,
so its least-bit elimination can pivot only at the first position of
a run. Sorting in increasing order keeps a cleared first bit zero.

For a proposed label $x$, every new sum with earlier label $z$
must have an allowed single label $x+z$. The implementation tests
64 choices at a time by XOR-shifting the allowed bit sets. Each
line newly in the span has two new elements and one old element,
so the loop over unordered pairs of new elements tests all such
lines. An unexcluded full map gives an unsuccessful exit.

### Replay

Run from the root with GCC 13.3.0 on x86-64 with BMI2 and POPCNT.
OpenMP distributes independent fixed codes. A serial build omits
the OpenMP flag.

~~~sh
mkdir -p .scratch/binary11
g++ -std=c++17 -O3 -mbmi2 -mpopcnt -fopenmp -Wall -Wextra research/combinatorics/replay/check_binary_involutions.cpp -o .scratch/binary11/involutions
OMP_NUM_THREADS=10 .scratch/binary11/involutions
~~~

The columns count marked fixed codes, those for which each nonzero
difference has an allowed single label, and final basis extensions
passing all single-label tests and all earlier line tests before
checking the last new lines. No complete assignment survives.

| $r$ | $t$ | Fixed codes | Single labels available | Final extensions |
|---:|---:|---:|---:|---:|
| 4 | 14 | 8 | 8 | 5,008 |
| 5 | 14 | 6 | 6 | 15,908 |
| 5 | 15 | 46 | 46 | 204,421 |
| 5 | 16 | 856 | 856 | 55,998 |
| 5 | 17 | 1,069 | 101 | 20 |

For the first line table built per fixed code, the checker compares
16 deterministic pairs of labels against a direct scan over pairs
of representatives. The two methods agreed on 46 compatible and 82
incompatible pairs in rank four, and 15,193 compatible and 951
incompatible pairs in rank five.

This is an internal exhaustive check of the involution obstruction.
It does not classify codes without such actions or independently
replay the dimension-seven input.

## A punctured cyclic obstruction

**Proposition (Punctured cyclic seeds).**
No minimal binary code of dimension eleven and length at most 34 has
a ten-dimensional subcode whose restriction to some 30 coordinates
is a once-punctured cyclic binary $[31,10]$ code, up to permutation.
In particular even changing one of the 31 old columns arbitrarily
before extending the matrix does not suffice.

To see the range of this test, index a cyclic code by
$z\in\mathbf F_{32}^*$ so the shift is multiplication by a generator.
Over $\mathbf F_{32}$ the functions $z^j$ for $0\le j<31$ are an
eigenbasis with distinct eigenvalues, by polynomial interpolation.
An invariant subspace is spanned by a subset of this basis since
interpolation in the shift gives every eigenprojection. Scalar extension
of a binary subspace is stable under squaring, so the ten exponents are
a union of two nonzero doubling orbits of size five. Reindexing by a
power map makes one exponent 1. In the other orbit take a representative
of $3,5,7,11,15$. Interchanging the two orbits replaces the exponent
by its inverse modulo 31. The inverses of 7 and 11 are 9 and 17, in
the orbits of 5 and 3. Hence only $d=3,5,15$ remain.

A generator has columns $(z,z^d)$ in a binary basis. Indeed the five
coordinate functions on $z$ are binary linear forms and are spanned
over the extension field by $z,z^2,z^4,z^8,z^{16}$, since these are
five independent binary-linear maps to the field. The same holds for
$z^d$. Thus the binary row space has the stated scalar extension, which
determines it by row reduction. The original code is transitive, so
puncture at $z=1$.

Pad a prospective code by zeros to length 34. Write $C$ for the
punctured code. Choose the ten old rows first. The eleventh row on
the 30 positions can be taken modulo $C$ because the four remaining
columns are unrestricted. In the [checker](replay/check_binary_eleven_cyclic.cpp) the field modulus is
$T^5+T^2+1$ (no factor of degree one or two). The row labels run through
the $2^{20}$ masks zero at the ten binary pivots. It suffices to take
the least reduced mask under the five powers of the permutation
$z\mapsto z^2$, which acts linearly and invertibly on both column halves
and fixes the deleted point.

For such a row $x$, the old words are $w_u$ for ten-bit messages $u$.
New words on the 30 positions are $x+w_u$. In a completion all nonzero
messages must weigh between 11 and 24. New weights must therefore already
lie between 7 and 24. At weight 7 all four appended bits must be 1,
and at weight 24 all must be 0. At weights 8 and 23 at most one bit
may differ from 1 and 0 respectively.

List every pair of distinct nonzero messages with disjoint old supports,
using all 30 positions. Old nonzero weights lie in $[9,20]$ by direct
enumeration. In a mixed disjoint pair the new word weighs at most
$24-9=15$, since the sum is new. For two disjoint new words the sum
is old, so each weighs at most $20-7=13$.

Each of the 2048 possible appended columns passing both forced-bit
tests covers the pairs on which both bits are 1. It also has a list
of misses at weights 8 and 23. The four lists must be pairwise disjoint.
At a node requiring $r$ more columns, sort by decreasing coverage of
the remaining pairs. Branch on the first selected index, keeping the
suffix from that index, including repetitions, and deleting columns
conflicting with a selected miss. If the first choice covers $s$ pairs,
the suffix together can cover at most $rs$ using $r$ choices. This
justifies the pruning even when the child is sorted afresh.

| $d$ | Orbits | New weights in $[7,24]$ | Four-column covers |
|---:|---:|---:|---:|
| 3 | 209728 | 64043 | 0 |
| 5 | 209728 | 64043 | 0 |
| 15 | 209728 | 64787 | 0 |

This excludes only the specified subcodes. The test is an internal
exact enumeration with GCC 13.3.0 and assertions enabled.

~~~sh
mkdir -p .scratch/binary11
g++ -O3 -march=native -std=c++17 -Wall -Wextra -Wpedantic research/combinatorics/replay/check_binary_eleven_cyclic.cpp -o .scratch/binary11/cyclic
.scratch/binary11/cyclic
~~~

## A direct length-34 search and a test for replacing rows

A direct search changing individual columns to reduce the number of
disjoint pairs gave the following row masks, with the low bit first.

~~~text
11481466881 13205473282 15475658756 620457992 10094145552 7998193696
6167142464 11339806848 8946940160 15297151488 14510117888
~~~

**Proposition (Row and column replacement).**
These rows generate a binary $[34,11,11]$ code of maximum weight 24
with exactly eight disjoint pairs of distinct nonzero words. No
choice of basis followed by arbitrary replacement of one row and
one column gives a minimal code of dimension eleven.

Here is a test useful also for other seeds. For a minimal binary
$[34,10]$ subcode $H$ of a proposed solution, the new row $x$ must
increase the rank of the restriction to both the support of every
nonzero $c\in H$ and its complement. Otherwise some $x+b$, $b\in H$,
is disjoint from $c$ or contained in it. The two initial ranks are
10 and 9 respectively by minimality of $H$. For weight 11 on the
support side or weight 24 on the complement side the respective
region has size just one more than its rank. Hence the unique
nonzero word $q$ of $H^\perp$ supported there gives a forced equation
$$
                              x\cdot q=1.
$$
One can solve all these equations together after clearing the ten
pivots of $H$ in $x$.

For the displayed matrix, index the words by the binary masks on its
rows, starting with the low bit for row one. Enumerating all sums
checks the dimensions and weights. The only disjoint pairs are

~~~text
(7,648) (23,1832) (85,1698) (299,1600)
(515,1224) (577,1198) (689,1294) (818,1089)
~~~

The ten rows retained in some basis span the image of a message
hyperplane $\ker h$. For each of the 2,047 nonzero $h$ and each
column $j$, first omit $j$ and seek its replacement on $\ker h$.
This replacement is a linear form, represented uniquely by an
eleven-bit mask zero at the highest set bit of $h$. Both words in
each pair disjoint off $j$ must receive a one. Words weighing 10
or 24 off $j$ must receive a one or zero respectively. These linear
equations leave 9,173 choices of $(h,j)$ and 17,638 solutions in
total. We need no extra variable for the new bit outside $\ker h$
since the new row is arbitrary.

If $k$ is the highest set bit of $h$, take the ordered basis
$e_i+h_i e_k$ for $i\ne k$ in increasing order. Removing identical
lists of ten rows gives 10,840 lists. All have rank ten. The forced
equations for the new row are inconsistent for 6,598 lists. For
the others, the 97,978 solutions in total each give a word $x+b$ of
weight outside $[11,24]$. This proves the proposition. The exclusion
concerns only replacements from this particular matrix. Nothing in
the argument bounds the minimum positive number of disjoint pairs
for arbitrary matrices.

The [checker](replay/check_binary_eleven_repair.py) starts from the
exact masks and exhausts the replacements with binary elimination.
It needs no randomness or replay of the exploratory search. Run
from the repository root with Python 3.12.3 and assertions enabled.

~~~sh
python3 research/combinatorics/replay/check_binary_eleven_repair.py
~~~
