# Second residuals and cliques in dimension eleven

Suppose a binary minimal linear code of dimension eleven has length
33 or 34. Use its [marked code](BINARY_ELEVEN.md#a-direct-test-at-the-two-remaining-lengths)
$D$ of length $N=34$ or $35$. Thus $D$ has dimension 12, contains
$\mathbf 1$, has distance at least eleven and admits no partition
into three nonzero word supports.

Join weight-eleven words meeting in five positions. The graph has
[at least one edge](BINARY_RESIDUALS.md#two-isolated-vertices-cannot-coexist).
For an edge $e=xy$ let $a(e)$ count the four-vertex cliques through
$e$ whose four words sum to zero. Write $M=\max_e a(e)$.

**Theorem (Second residuals and the maximum clique count).**
The numbers of binary linear $[n,10,\ge3]$ codes containing all ones
up to coordinate permutations are 45,351 at $n=17$ and 1,963,847 at
$n=18$. With distinct generator columns the numbers admitting the two
surjections in (1) below with jointly trivial kernel are 33,807 and
1,305,984 respectively. Every marked code as above satisfies
$$
   2\le M\le10\quad(N=34),\qquad 0\le M\le10\quad(N=35).
$$

In particular a length-33 construction requires **two distinct
zero-sum cliques sharing an edge**. The lower bound here is on a
maximum. Other edges may lie in no such clique. The exact minimum
length is still open in this calculation.

## What is classified

Use the [second residual](BINARY_RESIDUALS.md#the-second-residual-and-four-minimum-words)
on $Z$ after removing the union of the two minimum supports. Denote it
by $B$, with $n=N-17$. The remaining blocks are $I,J,K$ of sizes
$5,6,6$, with $x$ on $I\cup J$ and $y$ on $I\cup K$. A word of
weight three in $B$ gives exactly two further minimum words. They are
interchanged by $x+y$ and complete the clique. Thus $a(e)=A_3(B)$.

Set $U=B/\langle\mathbf1\rangle$. Write $\rho_s$ for weight folded
about $s/2$, so it is defined on a class modulo constants. The two
difference blocks give linear surjections $g,h$ from $U$ to
$\mathbb F_2^6/\langle\mathbf1\rangle$ with
$$
 \rho_n(u)+\rho_6(g(u))\ge6,\qquad
 \rho_n(u)+\rho_6(h(u))\ge6
 \quad(0\ne u\in U).                                             \tag{1}
$$
Indeed, project off the support of $x$ or $y$ to get a first residual
of distance at least six. It contains the remaining difference block
indicator and all ones, so the two weights can be folded independently.
Surjectivity follows by restriction to the two minimum supports, each
of rank eleven. If a class maps to zero on both blocks, its lift can
be made zero on $J\cup K$ by adding $x,y$. The rank condition for
$x+y$ then makes it constant on $Z$. Thus $\ker g\cap\ker h=0$.

For each weight-three word, (1) forces both images to have weight
three. The two linear parity forms agree on their span, taking value
one on every such word and zero on $\mathbf1$. For odd $n$ this
excludes $\mathbf1$ in the span. For even $n$ weight parity on $B$
itself satisfies these prescriptions. When the images of the triples
span $U$, the two parity forms coincide on all of $U$, hence $x+y$
is orthogonal to $D$.

It suffices to classify **distinct** generator columns for the lift
test. At $N=34$ a repetition would contradict
[the length bound](BINARY_ELEVEN.md#the-length-obstruction) after
deleting one copy and shortening. At $N=35$ a repetition can likewise
be deleted, preserving dimension, all ones and absence of partitions.
Shortening then gives a minimal code, so every nonempty proper
support in the reduced marked code still has rank eleven and weight
at least eleven. Thus no weight-eleven word used a repeated position.
All original edges and their zero-sum cliques survive. This transfers
the upper bound on $M$ from length 34 in the repetition case. In the
distinct case $B$ also has distinct generator columns since it is a
projection.

Here are the successive counts. The first column of counts includes
repetitions. The parity and distinctness columns separately test the
two conditions just described. After requiring both, the last two
columns require respectively one surjection and two jointly injective
surjections satisfying (1). These counts precede the common-block test.

| $n$ | Distance | All | Parity | Distinct | Both | One map | Joint |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 17 | 3 | 45099 | 43882 | 34463 | 33925 | 33586 | 33583 |
| 17 | 4 | 252 | 252 | 224 | 224 | 224 | 224 |
| 18 | 3 | 1904133 | 1904133 | 1252837 | 1252837 | 1252448 | 1252448 |
| 18 | 4 | 59714 | 59714 | 53536 | 53536 | 53536 | 53536 |

The joint column splits as follows.

| $A_3(B)$ | 17 | 18 |
|---:|---:|---:|
| 0 | 224 | 53536 |
| 1 | 636 | 164515 |
| 2 | 1949 | 298781 |
| 3 | 3623 | 326555 |
| 4 | 6189 | 254199 |
| 5 | 6837 | 135087 |
| 6 | 6834 | 54105 |
| 7 | 4237 | 15097 |
| 8 | 2362 | 3537 |
| 9 | 706 | 466 |
| 10 | 180 | 99 |
| 11 | 24 | 4 |
| 12 | 6 | 3 |

## Generating and counting all bases

The distance-four counts agree with
[Bouyukliev and Bakoev, Table 3](https://doi.org/10.3390/math11244950).
Their table counts optimal self-complementary codes. It does not give
the distance-three rows. Their Theorem 1 and §3 describe the residual
bound and construction. Here is the full generation argument used by
the [checker](replay/check_binary_edges.cpp).

For exact minimum weight $t$ in dimension $k>1$ delete the support of
a minimum word. The projection kernel is its span, and each lift can
be toggled to use at most $\lfloor t/2\rfloor$ of the deleted bits.
The parent has dimension $k-1$, contains ones and has distance at least
$\lceil t/2\rceil$. Generate all these parents recursively, starting
with the repetition code in dimension one. In dimension greater than
one complementation gives $t\le n/2$. Iterating the residual bound gives
$n\ge\sum_{j=0}^{k-1}\lceil t/2^j\rceil$. The recursion tries all
distances meeting these bounds and $t\le n-k+1$ (from projection rank).

For each parent choose the lift with final deleted bit zero. This
linear section maps the parent all-ones word to zero on the whole
deleted block. It is determined by $t-1$ bits per basis vector modulo
ones. For each nonconstant class require that the folded parent
weight plus the folded deleted weight be at least $t$. This tests all
translates by the minimum word and ones, and the prescribed minimum
word attains $t$. In systematic coordinates the parent basis rows sum
to ones, so the last row's new bits are the xor of the others. All
row searches sort the free columns by their successive prefixes,
ordering only columns still tied. They check all newly determined
sums at each step. Scores only choose the next basis vector.

The equivalence test uses the columns of a parity-check matrix.
A coordinate permutation is an equivalence precisely when an
invertible linear map identifies their multisets. Choose a basis
among the columns, try all possible images among the other columns,
and check multiplicities on the whole successive span, rejecting
a zero image of any nonzero vector. Hashes only group candidates.
For the auxiliary colours, the binary character transform of the
multiplicities is indexed by linear forms. Applying a fixed function
entrywise and transforming again gives colours on vectors that are
preserved by any equivalence. Unsigned arithmetic modulo powers of
two suffices for these filters. For the final check sets the columns
are distinct and nonzero by distance three, so the same test counts
the permutation group exactly.

For a separate count put $d=n-10$. Let $F_i$ count spanning $n$-sets
of nonzero vectors in $\mathbb F_2^i$ with sum zero. With $q=2^i$,
$$
 F_i=\frac{\binom{q-1}{n}+(q-1)[z^n](1-z)^{q/2}(1+z)^{q/2-1}}q
       -\sum_{j<i}{i\brack j}_2 F_j,\qquad F_0=0 \quad (i>0).
$$
Character averaging gives the first term, since a nontrivial character
has $q/2$ negative values. Subtract by exact span, using the binary
Gaussian binomial for the number of $j$-spaces. Ordering the check
columns and dividing by the number of ordered bases gives the labelled
total $n!F_d/\prod_{j<d}(2^d-2^j)$. It agrees with the sum of
$n!/|\operatorname{Aut}B|$ in each length.

| $n$ | Mass at distance three | Mass at distance four | Labelled total |
|---:|---:|---:|---:|
| 17 | 9021560256938829600 | 18399621557116800 | 9039959878495946400 |
| 18 | 7957455982027649697600 | 248417584128199886400 | 8205873566155849584000 |

## Choosing an edge when cliques are scarce

Suppose $N=34$ and $M=0$ or $1$. Choose an edge attaining $M$.
In the first residual $C$ at either endpoint, the other endpoint
projects to a weight-six word $v$. Every weight-six word corresponds
to a neighbour. For each such $v$,
$$
 \#\{s\in C:\operatorname{wt}s=\operatorname{wt}(s+v)=6\}
       =2 A_3(\operatorname{Res}(C,v)).                             \tag{2}
$$
Indeed these are the two lifts of each weight-three word after deleting
$v$. They must use three positions on $v$ by distance six. Thus no
weight-six word in either residual can meet more than $2M$ others in
three positions. In particular for $M=1$ the triples $\{v,s,v+s\}$
of weight-six words are vertex-disjoint.

Break ties for the chosen edge by minimizing a score of its second
residual. For each coordinate count twice the number of weight-four
words through it. The score is a fixed symmetric function of these
counts, computed in `Blocks::least`. Only its invariance matters.
For each weight-six word attaining equality in the bound $2M$ at
either endpoint, the corresponding score must be at least as large.
Projecting all of $C$ off that word gives each projected word twice,
exactly the factor used in the score. Zeros on the six deleted
positions do not affect it.

Test (2) as soon as the relevant words are determined. For each
nonzero class of $B$ the smaller representative on 17 positions is
unique. The difference block can be complemented independently. A
weight-six lift must use the smaller weights on both blocks, with
both orientations possible at a tie on the six positions, by (1).
The zero class contributes only the block indicator at weight six.
This accounts for all words used in (2). The bound on a partial list
cannot discard a valid completion since adding words never decreases
the counts.

## Testing both maps and the common block

For each six-position map take the linear section whose last coordinate
is zero. Assign rows on a basis of $U$, sorting the five free columns
by prefixes. Test (1) on every newly determined class. Surjectivity
is equivalent to a kernel of size 16. In the initial joint test,
for each surviving first map require the second to be nonzero on the
15 nonzero kernel elements. Stop at the first successful pair, or
exhaust the choices. Thus a positive entry in the joint column only
establishes feasibility so far.

For the cases below requiring a complete test, enumerate the single
maps. For maximum zero or one also apply (2) and the score test on
both sides. Each map is a list of six forms with a common translation
ignored. Take the least sorted list after translating each possible
column to zero. This removes only permutations and changes of section.
In a full lift a translation of the $J$ or $K$ forms can be absorbed
by adding $x$ or $y$ with a linear coefficient, leaving the common
block free to be determined.

Compute the actions of all check-set automorphisms of $B$ on $U$ by
permuting coordinates and restoring the last systematic bit to zero
by complementation. The checker verifies closure of the list under
these actions. For the first map take an orbit minimum. For the
second take **every** map at least as large as the first, including
the diagonal. Indeed, swap the blocks so that the lesser of the two
orbit minima belongs to the first block, then apply one simultaneous
action to both maps to attain that first minimum. The new second map
is still at least that large. Discard pairs sharing a nonzero kernel
element.

Fix the section on $B$ with final systematic bit zero. For each
nonzero class of $U$, let $j,k,w$ be its weights on $J,K,Z$ in the
chosen sections. Try all weights $i=0,\ldots,5$ on $I$. For each of
the eight translates by $x,y,\mathbf1$, complement exactly the
affected blocks. On the resulting tuple $(i',j',k',w')$ require
$$
 i'+j'+k'+w'\ge11,\qquad
 i'+j'>0,\quad i'+k'>0,\quad j'+k'>0.
$$
The three intersection tests follow from the ranks on $x,y,x+y$.
Now assign five-bit rows to a basis of $U$, sorting columns by
prefixes. For each newly determined sum require its weight to be
among those just retained. A linear section of the three fixed
projections exists since $\langle x,y,\mathbf1\rangle$ acts freely
and transitively on their eight choices of orientations. The remaining
common bits therefore form a linear map, so this search covers every
lift.

At each leaf form all 4,096 words and recheck distance. Count disjoint
pairs of weight eleven, and at $N=35$ also disjoint pairs of weight
twelve. Each pair completes a partition by taking its complement
outside the union. Conversely every partition has exactly one such
pair by the possible [partition weights](BINARY_ELEVEN.md#a-direct-test-at-the-two-remaining-lengths).

| $N$ | Edge selection | Bases | Maps | First orbits | Pairs | Jointly injective pairs | Leaves | Partition-free |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 34 | $M=0$, least score | 224 | 1457 | 215 | 78464 | 4656 | 0 | 0 |
| 34 | $M=1$, least score | 636 | 18709 | 11602 | 10317963 | 4948050 | 0 | 0 |
| 34 | $a(e)\ge11$ | 30 | 262034 | 43034 | 418380941 | 114235087 | 0 | 0 |
| 35 | $a(e)\ge11$ | 7 | 453888 | 5870 | 386605812 | 112485204 | 11628 | 0 |

Counts of search nodes depend on representatives and ordering.
They are not numbers of inequivalent marked codes. The last row has
at least 38 partitions per leaf, illustrating why a distance test
alone cannot complete the search. This proves the claimed bounds
on $M$. $\square$

## Replay and remaining cases

Run from the root with GCC 13.3.0, libstdc++ and OpenMP on x86-64.
The program generates all inputs with assertions enabled.

~~~sh
mkdir -p .scratch/binary-edges
g++ -std=c++17 -O3 -march=native -Wall -Wextra -fopenmp \
    research/combinatorics/replay/check_binary_edges.cpp -o .scratch/binary-edges/check
(cd .scratch/binary-edges && OMP_NUM_THREADS=12 ./check --list)
~~~

Omit `--list` to skip writing the two lists. Each row of
`residuals17.txt` and `residuals18.txt` gives the ten columns of $P$
in the check matrix $[I_{n-10}\mid P]$ as decimal bit masks, the
automorphism order, $A_3(B)$ and four bits for parity, distinctness,
one map and joint feasibility. The last two flags include the first
two requirements. As controls the checker recovers one $[8,4,4]$
class of automorphism order 1344 (the eight affine points in four
binary dimensions), and no $[6,3,3]$ class containing ones (six of
the seven nonzero three-bit columns cannot sum to zero). The local
translate test at $(w,j,k)=(3,3,3)$ allows common weights two and
three, and replacing one three on a difference block by two gives
no allowable weight.

For an edge attaining the maximum, there are still 32,917 candidate
bases at $N=34$ with $2\le A_3(B)\le10$ and 1,305,977 at $N=35$
with $0\le A_3(B)\le10$ in the distinct case. These are counts
after (1) and joint injectivity. They do not assert the existence of
the common block. The test (2) also applies at higher maxima, where
many more maps may survive. The full simultaneous lift and partition
problem in these ranges remains open. In particular these internal
checks do not decide between 33, 34 and 35.
