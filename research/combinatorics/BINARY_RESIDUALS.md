# Residual codes in the dimension-eleven problem

Let $D$ be a binary linear code of length $N=34$ or $35$, dimension 12
and minimum distance at least 11. Assume that it contains $\mathbf1$ and
that no three nonzero words partition its positions. These are precisely
the [marked codes](BINARY_ELEVEN.md#a-direct-test-at-the-two-remaining-lengths)
for minimal codes of dimension eleven and length $N-1$. The partition
condition also says that the columns on every nonempty proper word
support have rank 11. Indeed the kernel of restriction contains the
complementary word, and any other nonzero member completes a partition
with the word on that support.

**Theorem (Minimum words and their residuals).**
Both lengths require
distance exactly 11. Join two weight-11 words when their supports meet
in five positions.

| $N$ | Lower bound on vertices | Residual after deleting any vertex support |
|---:|---:|---|
| 34 | 68 | $[23,11,6]$, at least eight words of weight six |
| 35 | 10 | $[24,11,6]$ or $[24,11,7]$ |

The degree of a vertex equals the number of residual words of weight
six. In the distance-seven case the residual contains odd words, has
24 to 96 words of weight seven (at most 80 for distinct columns),
and the dot product on its even part has rank at most six. In
particular neither length can use a subcode of the corresponding
binary Golay code as a residual.

We prove the theorem below. The two main constraints come from different
counts. A quadratic character sum forces low weights even when there
are repeated columns. Parity of triple intersections then gives an upper
bound on residual distance. These are necessary conditions.
A [finite elimination](#two-isolated-vertices-cannot-coexist) below
shows that at most one vertex can have residual distance seven.
Thus both lengths require a pair meeting in five positions.
The [remaining lift problem](#what-remains) is open.

## An exact test on the residual

Fix a weight-11 word $x$ with support $X$ and write $Y=X^c$. Projection
on $Y$ gives a code $C$ containing $\mathbf1_Y$, with kernel
$\langle x\rangle$ in $D$. Projection on $X$ is onto, with kernel
$\langle\mathbf1+x\rangle$. Thus the lift is a linear isomorphism
$$
 f:C/\langle\mathbf1_Y\rangle\longrightarrow
       \mathbb F_2^X/\langle\mathbf1_X\rangle .
$$
For $c\in C$ let $a(c)$ be the smaller of the two weights representing
$f([c])$. Every nonconstant $c$ satisfies
$$
       \min(\operatorname{wt}c, |Y|-\operatorname{wt}c)+a(c)\ge11.       \tag{1}
$$
In particular $d(C)\ge6$. Each word of weight six lifts with five or
six ones on $X$, giving exactly one neighbor of $x$. Conversely each
neighbor projects to such a word. At weight seven the two possibilities
for $a$ are 4 and 5.

There is a test using only three integers for each partition of $Y$
by three nonzero words of $C$. Sort their smaller weights as
$a\le b\le c$ on $X$. Require
$$
                     a+b\ne c,\qquad a+b+c\ne11.                       \tag{2}
$$
Indeed their images sum to zero in the quotient. Representatives with
weights adding to 11 have odd total weight, so their binary sum is
$\mathbf1_X$ and they partition $X$. To obtain total 11 one can take
all three smaller weights or complement just the largest. Two
complements already weigh at least 12. A partition upstairs cannot
use a word projecting to zero since then the other two words would
both vanish on $X$, where the kernel has dimension one. Conversely,
given $C$ and $f$, take all pairs
$(u,c)$ with $[u]=f([c])$. Equations (1) and (2) suffice for the
required distance and absence of partitions for any binary
$[N-11,11]$ code $C$ containing ones. For $N=34$ this excludes
$(11,11,12)$ upstairs. For $N=35$ it excludes both $(11,11,13)$ and
$(11,12,12)$.

## Character sums and weight counts

For an even code $F$ of dimension $k$ put $q(w)=\operatorname{wt}(w)/2
\bmod 2$, $R=F\cap F^\perp$, $r=k-\dim R$. As in the
[length obstruction](BINARY_ELEVEN.md#the-length-obstruction),
$$
 W(\ell)=\sum_{w\in F}(-1)^{q(w)+\ell(w)}
$$
vanishes unless $\ell|_R=q|_R$. The $2^r$ remaining values have magnitude
$H=2^{k-r/2}$ and exactly $(2^r+2^{r/2})/2$ are positive, since their
sum over all linear forms is $2^k$. The rank $r$ is even. For an odd
coset $o+F$, the sign $(-1)^{\lfloor\operatorname{wt}(o+w)/2\rfloor}$
is a constant sign times $(-1)^{q(w)+o\cdot w}$, so the same magnitude
bound applies.

Write $\ell_j$ for coordinate evaluation. If $\mathbf1\in F$ and
$W(\lambda+\ell_j)\ne0$, then $\ell_j|_R=(q+\lambda)|_R$. The common
restriction takes value 1 on $\mathbf1$. Its kernel in $R$ has dimension
$k-r-1$ and vanishes at every contributing position. Hence their number
is at most
$$
 \min\{2^r+B_2(F),\ n-g(k-r-1,d(F))\},\qquad
 g(a,d)=\sum_{i=0}^{a-1}\lceil d/2^i\rceil.                            \tag{3}
$$
Here $n$ denotes the length, $B_j(F)$ counts weight-$j$ words of
$F^\perp$, and we use the elementary
[residual proof of the length bound](BINARY_ELEVEN.md#which-cycles-can-occur).
The first term allows for repetitions, each of which costs an equal
pair of coordinate forms.

For clarity, the following interpolation identities specify the
numerical calculations. Put $K_j=[z^j](1-z)^w(1+z)^{n-w}$,
$Q=(-1)^{\lfloor w/2\rfloor}$ and $L=(n-2w)Q$. For the even interior
weights $d,d+2,\ldots,n-d$, set $P=\mathbf1_{w=d}+\mathbf1_{w=n-d}$
and $M=\mathbf1_{w=d}-\mathbf1_{w=n-d}$. Substitution gives

| $(n,d)$ | $512P$ | $256M$ |
|---|---|---|
| $(36,12)$ | $79+12K_2+K_4+16Q$ | $11K_1+K_3+4L$ |
| $(24,6)$ | $22+6K_2+K_4-16Q$ | $5K_1+K_3-4L$ |

Summing the first column of formulas and dividing by 1024 counts
weight $d$ by complementation. Summing the second with sign
$(-1)^{w_j}$ for bit $j$ of a word and dividing by 512 counts weight
$d$ with that sign. Subtract the contributions from $0,\mathbf1$ on
the right, respectively $(130,30)$ at length 36 and $(24,8)$ at length
24 after division. The sum of $K_i$ with character $\lambda$ is
$2^k$ times the number of $i$-subsets whose coordinate forms sum to
$\lambda$, by character orthogonality. On $o+F$ each such subset has
the extra sign given by its parity against $o$.

## How many minimum words at length 34?

The code $D$ has distinct columns. A repetition could be deleted,
preserving the dimension, all ones and absence of partitions, so
shortening would contradict $m(11,2)\ge33$. The even part $F$ has
dimension 11 by the even length obstruction. Write
$p=B_2(F)$, $t=B_4(F)$, $u=B_4(D)$, $h=H/64$. Equal pairs on $F$
are disjoint and split on the odd coset $O$, since only two
extensions of a form to $D$ are available. Consequently
$u\ge\binom p2$.

Let $G=\sum_{w\in O} Q(\operatorname{wt}w)$ and let $A$ count the
words of weight 11. Then
$$
 \sum_j W(\ell_j)=256(9p+t-3),\qquad
 A=134-22p+4u-2t-G/64.                                                  \tag{4}
$$
The first identity is the length obstruction's $8L=47+9K_2+K_4$
with $|F|=2048$. For the second, on odd weights from 11 to 23,
$512(\mathbf1_{w=11}+\mathbf1_{w=23})=67+11K_2+K_4-16Q$.
The signed dual counts on $O$ are $-p$ and $2u-t$.

Here are bounds for (4). Put $b=9p+t$. At ranks 0 and 2, count
positive extensions and allow at most $p$ repetitions, with each
form occurring at most twice. At higher ranks use (3).

| $r$ | $h$ | Upper bound on $b$ | Upper bound on $p$ | Lower bound on $A$ |
|---:|---:|---|---:|---:|
| 0 | 32 | $\min(19,11+8p)$ | 2 | 92 |
| 2 | 16 | $15+4p$ | 2 | 68 |
| 4 | 8 | 21 | 2 | 80 |
| 6 | 4 | 14 | 1 | 98 |
| 8 | 2 | 11 | 1 | 106 |
| 10 | 1 | 11 | 1 | 107 |

Indeed $9p+\binom p2\le b$ and
$A\ge134-4p+4\binom p2-2b-h$. At rank zero this last inequality
already gives $A>0$, so $G=2048$ is impossible since weight 11 has
negative sign. Use $G\le0$ there. This proves the claimed 68.

## Distance 12 is impossible at length 35

Extend $D$ by a parity position $j$ to an even $[36,12,\ge12]$ code
$E$ containing $\mathbf1$. In this section use $W,R,r,H$ for $E$.
Put $p=B_2(E)$, $t=B_4(E)$, let $m$ count occurrences of $\ell_j$
including $j$, and let $u$ count triples of distinct positions whose
forms sum to $\ell_j$, allowing $j$ in the triple. The unsigned and
signed weight-12 counts above give
$$
 2A=216+48p-88m+4t-8u-\Delta,\qquad
 \Delta=\frac{\sum_i W(\ell_j+\ell_i)-2W(0)}{128},                     \tag{5}
$$
where $A$ counts weight 11 in $D$. Indeed these are precisely the
weight-12 words of $E$ through $j$. For example, the unsigned count
is $186+48p+4t+W(0)/64$.

First suppose $E$ has distinct columns. Translate its forms by
$\ell_j$ and omit the resulting zero to obtain a set $S$ of size 35.
Thus $u$ counts zero-sum triples in $S$, and $v=t-u$ counts zero-sum
quadruples in $S$. For $a\ne0$ write $k_a$ for the number of unordered
pairs in $S$ summing to $a$. Then
$$
 3(u-v)=\sum_{a\in S}k_a-\sum_{a\ne0}\binom{k_a}2\le |S|.              \tag{6}
$$
Each quadruple gives three pairings. In particular $u-v\le11$.
The loss from $|S|$ in (6) at a direction $a$ is nonnegative, and
at least $k_a-1-\mathbf1_{a\in S}$.

Write $s$ for the number of contributing coordinates in (5).
Replacing the term at $j$ by its negative gives
$\Delta\le sH/128$. For $r=0,2,4,6,8,10$, the bounds (3) on $s$
are respectively $1,4,10,12,15,24$, and $H/128$ is respectively
$32,16,8,4,2,1$. Except at rank four with $s\ge9$ we have
$\Delta\le64$ and $2A\ge128-44-64=20$.

At rank four the contributing translates lie in one coset of the
four-dimensional annihilator $V$ of $R$. Write $b=|V\cap S|$.
Their pair sums lie in $V$. If the coset is $V$, then $b=s-1$ and
the sum of the $k_a$ on the 15 nonzero directions of $V$ is at
least $\binom b2$. Thus the loss in (6) is at least
$\binom b2-15-b$, giving $u-v\le10,7$ for $s=9,10$ respectively.
For any other coset, the sum is at least $\binom s2+\binom b2$,
so the loss is at least $\binom s2-16$. Thus $2A\ge128-4(u-v)-8s\ge20$
except possibly for the coset $V$ when $s=9$.

In this last case set $P=V\cap S$, of size eight. Count pairs inside
$P$ with sum $a$ by $l_a$. At $a\in P$ the loss in (6) is
$(k_a-1)(k_a-2)/2$, at least $l_a-2$. At $a\in V\setminus(P\cup\{0\})$
it is at least $l_a-1$. These bounds sum to $28-16-7=5$.
Equality would require $l_a\in\{2,3\}$ for every $a\in P$.
Some $l_a$ would equal three since $\sum_{a\in P}l_a$ is a multiple
of three. Fix this $a$. Apart from $a$ itself, $P$ consists of
three full pairs modulo $\langle a\rangle$ and a singleton $b$.
A pair summing to $b$ must use two of the full pairs. In the quotient
their two classes and the class of $b$ are the three nonzero points of
a plane. For a point $c$ of the remaining full pair, the only way to
sum to $c$ is then $a+(a+c)$. This contradicts $l_c\ge2$.
Thus the loss is at least six, $u-v\le9$, and $2A\ge20$.

Here are the repetition cases. The original $D$ can have at most one
redundant position, since deleting two would again contradict the
length bound after shortening. Let $d$ be the number of equal pairs
in $D$, thus 0 or 1. Then $p=d+m-1$.

* If $m=1,d=1$, remove one copy of the repeated nonzero translate,
  leaving 34 points. Denote the repeated translate by $a$ and compute
  $k_a$ on the reduced set. Restoring it adds $k_a$ zero-sum triples
  avoiding $j$ and one triple using $j$. It adds $k_a$ quadruples
  through $j$ and possibly others. Hence by (6), keeping the loss
  at $a$,
  $$
    2u-t\le 2+k_a+\lfloor(34-(k_a-1)(k_a-2)/2)/3\rfloor\le16.
  $$
  The unfloored quadratic has maximum at $k_a=9/2$.
  By (3), $\Delta\le80$ (use $2^r+1$ at ranks 0 and 2).
  Thus $2A\ge176-64-80=32$.
* If $m=2$, the two terms at the repeated form cancel $2W(0)$.
  Triples counted by $u$ avoiding both copies give two quadruples
  each. If $d=1$ the other repeated pair gives two more triples
  and one quadruple. Thus $2u-t\le3d$. At ranks 0 and 2 the
  remaining contributing forms number at most $2^r+d$. At rank
  four the remaining positions contribute at most eight terms.
  Indeed the kernel used in (3) consists of radical words $w$
  with $q(w)=w_j$. Puncturing both copies still leaves minimum
  distance at least 12 since a word using them had weight at least
  14. The kernel has dimension seven, so at least $g(7,12)=26$
  of the other 34 positions are used. Higher ranks already give
  $\Delta\le48$. Thus $\Delta\le64+16d$, giving
  $2A\ge88+48d-12d-(64+16d)\ge24$.
* If $m=3$, then $d=1,p=3$ and $u=1+u_0$, where the 1 counts the triple
  of copies and $u_0$ counts zero-sum triples avoiding the three
  copies. There are no other types since the remaining translates
  are distinct and nonzero. Each of the latter triples gives three
  quadruples, so $t\ge3u_0$. After cancellation at most one copy
  remains, giving
  $\Delta\le80$ by (3) and distinctness of the remaining forms.
  Thus $2A\ge96-8+4u_0-80$. To sharpen this at rank four, the two
  cancelled positions can again be punctured on the kernel in
  (3), leaving at most eight contributing positions. At every
  other rank $\Delta\le64$ already, so $2A\ge24$.

This proves $A\ge10$ in all cases. In particular even without imposing
the partition condition there is no binary $[35,12,\ge12]$ containing
$\mathbf1$, since distance 12 alone precludes such a partition.

## Excluding Golay residuals and counting weight-six words

When $N=34$, extend $C$ by parity to $T$ of length 24. When $N=35$
and $C$ is even, take $T=C$. In either case $T$ is even of dimension
11, contains $\mathbf1$, and has minimum distance at least six. Its
weight-six words correspond exactly to those of $C$. Set
$p=B_2(T)$, $t=B_4(T)$ and use $W$ for $T$. The length-24 counts give
$$
                    M_6=20+12p+2t-W(0)/64.                             \tag{7}
$$

If $M_6=0$, then $W(0)\ge1280$. The only possible value is 2048,
so $T$ is doubly even and self-orthogonal. This is the weight
structure one would obtain from an extended binary Golay subcode.
For the usual punctured Golay code the parity extension recovers
the extended one. For the background parameters see
[Bamberg et al., §2.5](https://arxiv.org/pdf/1407.8312#page=8) and
[Munemasa and Tamura, introduction](https://arxiv.org/pdf/1006.2414#page=2).
We need no uniqueness or classification theorem.

Take in $T/\langle\mathbf1\rangle$ the preimages of the eleven
singleton labels under $f$, using the parity extension when needed.
Choose representatives $c_1,\ldots,c_{11}$. Their sum is constant.
Every sum of one, two or three distinct representatives must have
weight 12. Indeed the only alternative up to complement is an octad.
An octad punctured to weight seven violates (1) on these labels.
An intact octad violates (1) for one or two labels. For three it
gives a weight-11 lift with dependent columns, since self-orthogonality
makes the octad a dual check on the residual, hence also on the lift.
This contradicts rank 11.

It follows that each pair of representatives meets in six positions,
and each triple in three, by expanding the weight of the binary sum.
On the intersection of the first pair the other nine have total
incidence $9\cdot3=27$. But the sum of all eleven is constant, so
the incidences at the six positions have the same parity, impossible.

In fact $M_6\ge8$. If $0<M_6<8$, (7) forces $W(0)=1024$, $p=0$ and
$t=0$ or 1. The signed count at coordinate $j$ gives the number $m_j$
of weight-six words through $j$ as
$$
 m_j=t-4-2u_j+4s_j,\qquad
 s_j=\sum_i W(\ell_i+\ell_j)/1024,
$$
where $u_j$ counts dual quadruples through $j$. All $s_j$ are integers.
For $t=0$ each $m_j$ is 0 or 4, making all four words identical.
For $t=1$ summing over $j$ gives $36=-72-8+4\sum_j s_j$, so
$\sum_j s_j=29$. This sum is even by symmetry of the off-diagonal
terms and the 24 diagonal ones. This proves the claimed degree bound.

If $N=35$ and $d(C)\ge8$, puncture any position and extend again
by parity. The resulting even $[24,11,\ge8]$ containing $\mathbf1$
is doubly even by (7). An odd word in $C$ would have both zero and
one positions, and puncturing the two kinds before extending gives
weights differing by two. Thus $C$ is even, already ruled out at
that distance. The only possible residual distance above six is
therefore seven at $N=35$.

## The residual of distance seven

Let $F$ be the even part of such a $C$. Its parameters are
$[24,10,\ge8]$, and it contains $\mathbf1$. Put $O=C\setminus F$,
$p=B_2(F)$, $b=B_4(F)$ and $t=2B_4(C)-b$. Put $e=B_2(C)$,
so $0\le e\le1$ by the repetition bound on $D$. The signed pair and
quadruple counts on $O$ are $2e-p,t$. We obtain
$$
 \begin{aligned}
 b&=2+W(0)/64-6p,\\
 A_7(C)&=72+16(2e-p)+2t,\\
 V=\sum_{w\in O}L(\operatorname{wt}w)&=-128(12+4(2e-p)+t).
 \end{aligned}                                                         \tag{8}
$$
Indeed $K_4=-22-6K_2+16Q$ on $8,10,12,14,16$ (add $12288$
at each endpoint before summing). On $7,9,11,13,15,17$ we have
$256(\mathbf1_{w=7}+\mathbf1_{w=17})=36+8K_2+K_4$ and
$8L=-12-4K_2-K_4$.

Here $V$ is a sum of coordinate characters on the odd coset.
The shifted form on $R$ takes value one on $\mathbf1$, so (3) applies.
Rank eight would give $p=0$, $b\le3$ and $|V|\le16\cdot64$,
inconsistent with $|t|\le b$ in (8). For the other ranks,
$b\le18-6p$ gives $p\le3$ and $A_7(C)\ge36-4p\ge24$.
At ranks two, four and six respectively we have
$|V|/128\le4(4+p),16,10$. Substituting into
$A_7(C)=48+8(2e-p)-V/64$ proves the upper bounds.
At rank zero use $|V|/128\le8(1+p)$ for $p\le2$, and $b=0$ for
$p=3$. This completes the proof. $\square$

## Two isolated vertices cannot coexist

**Proposition (Isolated vertices).**
At marked length 35 at most one
weight-11 word has a residual of distance seven. In particular at least
nine vertices have positive degree and the graph has at least five
edges.

Here is a finite proof. Suppose $x,y$ are distinct isolated vertices.
Their intersection size $r$ is between 1 and 4 by the partition and
distance conditions and isolation. Write $I,J,K,Z$ for the common
positions, those in $x$ only, those in $y$ only, and the rest. The
lengths are $r,m,m,n$ with $m=11-r$ and $n=13+r$.

### Two extensions of the same code

The projections on $J\cup Z$ and $K\cup Z$ have distance seven.
Each contains the indicator of its difference block ($J$ or $K$).
Further projection on $Z$ loses exactly one more dimension, since two
independent words of distance at least seven need at least eleven
positions and $m\le10$. Thus the common image $B$ has dimension ten,
contains ones and has distance at least $7-\lfloor m/2\rfloor$ by
toggling the difference block. The kernel in $D$ is $\langle x,y\rangle$.

Set $U=B/\langle\mathbf1_Z\rangle$. There are linear maps
$$
 g:U\to\mathbb F_2^J/\langle\mathbf1_J\rangle,\qquad
 h:U\to\mathbb F_2^K/\langle\mathbf1_K\rangle .
$$
They are well defined by the kernel just computed. Both maps are
onto because the projections on the supports of $x$ and $y$ are
onto. The joint map is injective since a representative mapping to
zero on both blocks modulo constants can be adjusted by $x,y$ to
vanish on $J\cup K$. By the rank condition for $x+y$ the adjusted
word must be zero or the complement of $x+y$, constant on $Z$.

For a representative of $u\ne0$ in $B$ of weight $w$ let
$j,k$ be weights of representatives of $g(u),h(u)$. Put
$\rho_s(t)=\min(t,s-t)$. Require
$$
 \rho_n(w)+\rho_m(j)\ge7,\qquad \rho_n(w)+\rho_m(k)\ge7.               \tag{9}
$$
This follows by allowing addition of the indicators of both blocks
and of all ones. Choose *linear* sections for all three quotients.
Each $u$ then has a unique lift with those representatives on $Z,J,K$,
so the remaining bits on $I$ give a linear map $U\to\mathbb F_2^r$.

For each $u\ne0$ try common weights $0\le t\le r$. Start with
$(t,j,k,w)$ and take all eight translates by $x,y,\mathbf1$.
Adding a word complements the weights within exactly the blocks it
uses. For every resulting tuple $(i,a,b,c)$ require
$$
 i+a+b+c\ge11,\qquad
 i+a+b+c=11\ \Longrightarrow\ 1\le i+a,i+b\le4.                       \tag{10}
$$
The second test excludes a disjoint minimum word and any neighbor of
$x$ or $y$. None of these translates equals $x$ or $y$.

### Exhaustive search

The [C++ checker](replay/check_binary_isolated.cpp) uses the following
reductions. None assumes symmetry of the final code.

1. Choose independent parity-check columns of $B$ as a basis. Write
   the matrix as $[I_d\mid P]$ with $d=n-10$. Its column sum must
   vanish. For $r=1$ the columns are nonzero and can occur at most
   twice. Indeed three equal columns yield three weight-two words
   summing to zero. By (9) all three images on $J$ have weight five
   modulo complementation in length ten. Parity is well defined there,
   contradicting linearity. Enumerate the ten columns of $P$ as a
   multiset. For $r=2,3$ the check columns are distinct and nonzero.
   For $r=4$ no three may sum to zero either. This last test requires
   each extra column to have weight at least three, each pair to have
   sum of weight at least two, and no later column to equal a pair sum.
2. In the distinct cases put a minimum-weight extra column first, with
   its ones in the low bits, and order the rest by increasing integer.
   No other extra column is smaller. Among the remaining permutations
   of tied bit positions choose the lexicographically least list.
   Within each tied run the next column has its ones first starting
   at the low end, since exchanging an inverted pair would decrease
   that column without changing previous ones. This justifies the
   successive ordering tests. The last column is forced by the sum.
   Discard equivalent sets only after matching the check columns by a
   linear bijection. The checker matches colors on every nonzero vector
   by extending independent basis images. The color records multiplicity
   for multisets. For sets it is 10 on columns and the number of pair
   sums elsewhere, at most eight. Hashing only selects comparisons.
3. Represent $U$ by the nine free systematic bits with the tenth zero.
   Enumerate a linear map for one difference block by choosing images
   of a basis, testing (9) on each new half of the span. For odd $m$
   use even representatives and sort the $m$ coordinate columns by
   their basis bits. For even $m$ set the high bit to zero and sort
   the other $m-1$ columns. The basis order depends only on the base
   weights. Keep surjections and identify lists of $m$ coordinate
   forms up to permutation and translation of all forms by a common
   linear form. Translation changes only the choice of section.
   Sorting after translating each possible column to zero and taking
   the least list gives a representative. The checker recomputes
   (9) and the kernel size on each retained list.
4. Pair these maps on the **same** $U$. For $r=1,2,4$ take unordered
   pairs including the diagonal. For $r=3$ reduce the first map
   under permutations of $B$ induced by linear permutations of the
   check columns. The checker acts on a word by permuting its bits
   then restoring the last systematic bit to zero by complementation
   as needed. This induces the substitution on coordinate forms.
   Check that every transformed map belongs to the list. For each
   first representative use **every** second map, since a change of
   base acts on both at once.
5. Reject a pair if the joint kernel is nontrivial or any nonzero
   message has no allowed common weight in (10). For each remaining
   pair assign the $r$ common bits on successive basis vectors, trying
   all $2^r$ possible rows. Test every newly determined sum against
   its allowed weights. Ordering by the number of excluded rows
   changes only the basis used to search. Every full assignment
   would pass the tests on all 511 nonzero messages.

Run from the repository root with GCC 13.3.0 and libstdc++ on x86-64.
The program generates all inputs and uses assertions.

~~~sh
g++ -std=c++17 -O3 -march=native -Wall -Wextra research/combinatorics/replay/check_binary_isolated.cpp -o /tmp/check_binary_isolated
/tmp/check_binary_isolated
~~~

| $r$ | Bases $B$ | Maps summed over bases | Pairs tested | Pairs reaching step 5's row search | Pairs admitting a lift |
|---:|---:|---:|---:|---:|---:|
| 1 | 31 | 7520 | 4046000 | 22672 | 0 |
| 2 | 17 | 3814 | 3700597 | 61845 | 0 |
| 3 | 858 | 14746 | 116044 | 3206 | 0 |
| 4 | 252 | 1295 | 41791 | 527 | 0 |

For a local check, with $r=3$ and $(w,j,k)=(6,1,1)$, weight at least
eleven forces $t=3$. The translates pass (10). Replacing $j$ by zero
makes eleven unreachable in the initial tuple. The program checks
both cases and tests the last search on the projection to the first
three bits and an inconsistent modification. The zero final column
excludes two isolated vertices. The vertex bound then gives the edge
count. $\square$

## The second residual and four minimum words

At length 34 there are at least $68\cdot8/2=272$ edges. At either
length take any edge $x,y$ and split the positions into the common
part $I$, the two differences $J,K$ and the remaining set $Z$.
Their sizes are $5,6,6,N-17$. Projection to $Z$ has kernel
$\langle x,y\rangle$, since a binary code of dimension three and
distance 11 needs at least $11+6+3=20$ positions. The image has
dimension ten, contains ones and has distance at least three. In a
nonzero fibre the four lifts average $17/2$ on the deleted positions.

For a word of weight three in this second residual the four full
weights sum to $4\cdot3+2\cdot17=46$. The two pairs differing by
$x$ have opposite parity within each pair, so the weights are
$11,11,12,12$. The two weight-11 lifts differ by $x+y$.
If one of them has weights $(i,j,k)$ on $I,J,K$, it satisfies
$i+j+k=8$ and $i+j=i+k=5$ by the weights of its sums with $x,y$.
Thus $(i,j,k)=(2,3,3)$. The two lifts and $x,y$ form a complete
graph on four vertices with binary sum zero. Conversely any such
four vertices through the edge give a weight-three word on $Z$ by
the same intersection calculation.

In particular both parity functionals on $J,K$ descend to the second
residual, vanish on its all-ones vector and take value one on every
weight-three word. At length 34 the weight-three words therefore
cannot span the all-ones vector, since its weight 17 is odd.

## Small checks

The [checker](replay/check_binary_residuals.py) multiplies the generating
polynomials to check the weight identities including endpoint corrections,
checks the numerical inequalities including the 6435 eight-point
subsets in the rank-four argument and compares (2) to literal partitions
for every line in the ten-dimensional quotient. Run from the repository
root with Python 3.12.3 and assertions enabled.

~~~sh
python3 research/combinatorics/replay/check_binary_residuals.py
~~~

Of 174251 lines, 28501 admit a partition. This agrees with the number
$(3^{11}-3\cdot2^{11}+3)/6$ of unordered partitions of 11 positions
into three nonempty parts. This Python check is independent of the C++
search domain. Both checks are internal.

## What remains

At both lengths it suffices to classify lifts from a second residual
$[N-17,10,\ge3]$ containing all ones. Use the blocks $I,J,K,Z$ above
and the construction of the two maps in (9), now with sizes $5,6,6,N-17$
and lower bound six in (9). The same surjectivity and joint injectivity
arguments apply. Test every lift for distance eleven and for the
partition condition (2). In (10) the upper intersection limit is
now five. A full test must compare the other words with one another
as well. The parity restrictions above apply to every weight-three
word on $Z$.

No exclusion of all these lifts or shorter construction is supplied here.
Consequently $33\le m(11,2)\le35$, and the
[fixed prime pool](THETA_UNIVERSAL_POOLS.md) in the one-moving-prime
model still costs between 33 and 35 primes at dimension eleven.
