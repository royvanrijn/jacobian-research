# Expanding parity checks from Pfaffian readings

A four-vertex identity alone has a locality obstruction. In a bounded-degree
expander built from those identities on a single choice of subsets, the
product of dimension and distance is only linear in the block length.
The remedy is to use different readings of the same bit. We prove their
equality by a two-term specialization of a Pfaffian identity. We can
also derive each equality by a chain of four-vertex identities.

This gives two families with linearly many fixed primes, positive rate,
linear distance and deterministic linear-time correction of a positive
fraction of adversarial errors. The following table distinguishes
transmitting every occurrence from transmitting one reading per bit.
The latter uses the equality proofs when checking the other occurrences.

| Base variable degree | Transmitted coordinates | Length | Rate at least | Relative distance greater than | Guaranteed errors |
|---:|---|---:|---:|---:|---:|
| 4 | one per bit | $2n$ | $1/4$ | $1/128$ | $\lfloor a_4/8\rfloor$ |
| 4 | every occurrence | $6n$ | $1/12$ | $1/96$ | $2\lfloor a_4/8\rfloor$ |
| 12 | one per bit | $6n$ | $1/12$ | $1/240$ | $\lfloor a_{12}/2\rfloor$ |
| 12 | every occurrence | $22n$ | $1/44$ | $3/220$ | $6\lfloor a_{12}/2\rfloor$ |

Here $n$ is the base length, $a_4=\lfloor n/200000\rfloor$ and
$a_{12}=\lfloor n/3072\rfloor$. The estimates hold simultaneously
with probability tending to one in each ensemble. The construction is
randomized. The rate bounds hold for every draw. The ordinary codes
come from regular graph lifts, partial sums and repetition. The results
specific to the modular form concern the obstruction and the simultaneous
realization of the checks. No improvement on the best known LDPC
parameters or claim of priority is intended.

## 1. The identity and the obstruction

Work over $\mathbb F_2$. Use the [arithmetic graph theorem](../../unpublished/universal-binary-codes/main.tex)
of *Universal Binary Codes in One Modular Form*, Theorem 2.1. On a
fixed prime pool $F$ let $A$ be the adjacency matrix. Write $p(T)$ for
the Pfaffian on an even set, with $p(\varnothing)=1$. This equals the
determinant in this field. The primes are nonsquares modulo 431, with
fixed primes congruent to 1 and the common moving prime $q$ congruent
to 3 modulo four. For an odd subset $T$ of the pool put

$$
 b_T=p(T+q)=2^{-(|T|+1)/2}c\left(q\prod_{i\in T}i\right)\bmod 2.
$$

Here $+$ and $-$ on sets insert and remove listed vertices.
The input $X=(A_{iq})_{i\in F}$ has the uniform law in relative natural
density. Expansion at $q$ gives $b_T=w_T^t X$, with
$(w_T)_i=p(T-i)$ on $T$ and zero elsewhere. The vector restricted to
$T$ generates the kernel of $A[T]$ at nullity one, and is zero otherwise.
Indeed the adjugate at nullity one is $ww^t$ for the kernel generator,
and at larger nullity it vanishes. In particular $Aw_T$ is zero on $T$.

For odd sets $I,J$ the symmetric difference identity is

$$
 \sum_{x\in I\triangle J} p(I\triangle\{x\})p(J\triangle\{x\})=0. \tag{1}
$$

To see this, superimpose a matching of each factor in a summand.
The path starting at $x$ ends at a different vertex $y$ of the
symmetric difference. Swap the two matching colours along the path.
This pairs that term with one indexed by $y$. For an even $S$ and
three distinct fixed vertices $a,b,c$ outside it, use $I=S+abc$,
$J=S+q$. This gives

$$
 p(S)b_{S+abc}=p(S+ab)b_{S+c}+p(S+ac)b_{S+b}+p(S+bc)b_{S+a}. \tag{2}
$$

Call a check **direct** if its transmitted coordinates use exactly
the indicated sets in (2), after zero coefficients are removed.
In the variable graph join each pair of coordinates in a check,
counting multiplicities. Its edge expansion $h$ is the minimum
number of crossing edges divided by the size of the smaller side
of a nontrivial cut.

**Theorem 1 (locality bound).**
Suppose $N$ readings with fixed sets
$T_1,\ldots,T_N$ give a code of dimension $k>0$ and distance $D$.
On any graph $G$ on these positions with $h>0$,

$$
 kD\ \le\ N+\frac{2}{h}\sum_{ij\in E(G)}|T_i\triangle T_j|. \tag{3}
$$

In particular direct checks give $kD\le N+4|E(G)|/h$. A family with
bounded average degree and expansion bounded below cannot have both
positive limiting rate and positive limiting relative distance.

**Proof.** For any $P$ with $p(P)=1$, change coordinates on the
reading vectors by

$$
 w\longmapsto (w_{F\setminus P},(Aw)_P).
$$

This is invertible by solving with $A[P]$. The transformed vector of
$T_i$ is supported on $T_i\triangle P$. In the matrix with these
vectors as columns there are at least $k$ nonzero rows, each a
codeword of weight at least $D$. Thus $kD\le\sum_i |T_i\triangle P|$.

For each fixed vertex let its minority count be the smaller of the
numbers of sets containing it and omitting it. Write $M$ for the sum
of these counts. Applying expansion to every membership cut gives
$hM\le\sum_{ij\in E(G)}|T_i\triangle T_j|$. Restrict attention to the
nonzero readings. Each minority count can only decrease. For a uniform
choice of one such $T_j$, the expected sum of distances to the other
nonzero sets is at most $2M$, by counting ordered pairs in each cut.
Choose such a centre, then remove a vertex where $w_{T_j}$ is one
to get $P$. The transformed zero columns still vanish, so counting
actual row weights gives (3). Any two distinct sets in (2) differ
at exactly two positions. This proves the last assertion.

Even expansion just on sets of size at most $\eta N$, for fixed
$\eta>0$, obstructs the usual direct construction. Suppose the
variable graph has bounded degree and each such set has at least a
fixed positive multiple of its size in outside neighbours. Every ball
exceeds $\eta N$ within $O(\log N)$ steps. Disjoint such balls along
a shortest path give diameter $O(\log N)$ in each component. Taking
any nonzero centre there gives the bound $kD=O(N\log N)$ for a
connected graph by the same pivot. If disconnected and the checks
define the whole code, it is the product of the component codes and
we can sum their bounds. Without completeness this last step need
not hold. The usual small-set check-neighbour expansion by more than
half the left degree implies the stated variable growth for regular
variables and bounded check sizes at least two, by counting checks
meeting a set just once.

## 2. How different subsets read the same bit

**Lemma 2 (equal readings).**
If $w_T=w_U=w\ne0$, one extra fixed
vertex $z$ with $(Aw)_z=1$ outside both sets certifies $b_T=b_U$
by (1). There is also a derivation by exactly $|T\triangle U|/2$
applications of (2) using intermediate readings.

**Proof.** In (1) take $I=T+qz$ and $J=U$. The terms for $q,z$
give the two readings since $p(T+z)=p(U+z)=1$ by expansion at $z$.
For $x\in T\triangle U$, $p(U\triangle\{x\})$ is either $w_x$ for
$x\in U$ or $(Aw)_x$ for $x\notin U$. Both vanish at a difference
position by the two kernel conditions. A probe always exists by the
graph theorem. One common probe will suffice for our construction.

For the second assertion put $P=T+z$, $Q=U+z$ and take
$x\in P\triangle Q$. Apply (1) to $P\triangle\{x\}$ and
$Q\triangle\{x\}$. The term at $x$ is one, so another term at $y$
is one. Toggle $x,y$ in $T$. The new set $T'$ still contains the
support of $w$ and lies where $Aw$ vanishes. Since $p(T'+z)=1$,
its odd matrix has nullity one and $w_{T'}=w$. The distance to
$U$ decreases by two.

If this step swaps two vertices, write the sets as $H+x,H+y$.
In (2) use core $H$ and extras $x,y,z$. Both $H$ and $H+xy$ have
the nonzero kernel vector $w$, killing the unwanted terms. If the
step adds or removes a pair $x,y$, write the smaller set as $H+i$
where $w_i=1$. Use core $H$ and extras $i,x,y$. Now $p(H)$ and
$p(H+xy)$ are one, while $p(H+ix)$ and $p(H+iy)$ vanish. These
are the required direct equalities.

The intermediate coordinates need not be transmitted. In fact (3)
forces total symmetric-difference length $\Omega(N^2)$ across the
edges of any bounded-degree expanding realization of an asymptotically
good code. Shortening these derivations to equality checks matters.

## 3. Simultaneous four-term checks

Take $b$ layers on $r=2b$ colours, with $s$ variables per colour and
$n=rs$. We will use $b=4,12$. Each layer partitions the variables
into $s$ ordered checks with one variable of each colour, in colour
order. The base code $C$ imposes even parity on each of the $bs=n/2$
checks. Its dimension $k$ is at least $n/2$. For a check
$(x_1,\ldots,x_r)$ write $P_i=x_1+\cdots+x_i$. With $m=b-1$, split
the check into the $m$ quartets

$$
 (P_{2j-1},x_{2j},x_{2j+1},P_{2j+1}),\qquad 1\le j\le m, \tag{4}
$$

each having sum zero. Here $P_1=x_1$ and the last $P_{r-1}$ means
$x_r$. The other $m-1$ prefix bits are private to the check. For
example at degree four the three rows are

$$
 (x_1,x_2,x_3,P_3),\quad(P_3,x_4,x_5,P_5),\quad(P_5,x_6,x_7,x_8).
$$

In the merged code keep one coordinate per original bit and per
private prefix. In the occurrence code keep four distinct positions
per quartet. Connect successive copies of each bit by equality checks
along a path in any order. Each original bit occurs $b$ times and each
private bit twice. In both formats the check equations define exactly
the extension of $C$. After identifying the copies, the prefixes are
uniquely forced and the last equation is the original parity.

**Theorem 3 (realization).**
For every choice of layers, the occurrence
code is the image of distinct readings on a common pool of at most
$k+1+6m+8m(k-3)+n$ fixed primes. Each quartet comes from (2) with
all four coefficients one. The path checks are the two-term identities
of Lemma 2. Each transmitted coordinate belongs to at most three checks.
For the merged code select any one of the certified readings per bit.
The quartets then use those equalities when a different representative
is needed. Both codes are uniform as $q$ varies.

**Proof.** Choose a generator basis of $C$ beginning with the $r-1$
words that are one on colour $i$ and colour $r$, for $1\le i<r$,
and zero elsewhere. These independent words satisfy every check.
Use column labels $g\in\mathbb F_2^k$ in this basis, adding labels
for partial sums. Put

$$
 L_j(g)=(g_1,g_{2j},g_{2j+1}).
$$

For the four labels $g_1',g_2',g_3',g_4'$ at step $j$ of (4), the
images under $L_j$ are $100,010,001,111$ in order. At a different
step $\ell$, the middle two labels project to zero. The first and
fourth project to $111$ if $\ell<j$ and to $100$ if $\ell>j$.
These facts follow from the prefix and colour definitions, including
the last colour. They make it possible to use the same vertices
throughout the pool.

Construct the following fixed graph. Every adjacency not specified
is zero. Linear forms on a list of vertices specify a new vertex's
neighbours by their nonzero coefficients.

* Start with $k$ independent vertices $V$. Reserve a probe adjacent
  to the first $r-1$ of them. The sum of the corresponding basis
  words is the all-one word, so the probe pairs to one with every
  label in (4), including each odd prefix.
* For every $j$ put in a triangle of three vertices, with variables
  $v_j=(v_{j1},v_{j2},v_{j3})$. Add three helper vertices with
  neighbourhoods specified by the three entries of $v_j+L_j(g)$,
  where $g$ denotes the coordinates on $V$. The equations at the
  helpers copy the indicated coordinates onto the triangle.
* For the current quartet put $U=\langle g'_1,g'_2,g'_3\rangle$.
  For each $i\notin\{1,2j,2j+1\}$ use a helper on $V$ for
  $g_i+\sum_{a=1}^3(g'_a)_i L_j(g)_a$. These $k-3$ functionals
  are independent and cut out $U$. Reuse identical neighbourhoods
  across quartets. There are at most eight choices per $(j,i)$.
* Reserve one isolated edge per base check and include both endpoints
  in every set for that check. This distinguishes even repeated base
  rows without changing the Pfaffians. It accounts for the $n$ term
  in the pool bound.

For the core $S$ of a quartet take $V$, its $k-3$ helpers cutting
out $U$, all three copy helpers of step $j$, and its reserved edge.
For $\ell<j$ include the whole triangle and its three copy helpers.
For $\ell>j$ include just the first vertex and its copy helper.
Leave out all three triangle vertices of step $j$ itself. They are
the extras $a,b,c$ of (2).

To compute the Pfaffians, discard the isolated edge and view the
other vertices as data vertices (including present triangle vertices)
and helpers. In the core the two sides have equal size. The helper
equations first force $g\in U$, then $L_j(g)=0$, then every other
data entry zero. Thus their matrix is invertible. Adding any subset
of the three extras preserves full row rank. Its space of data
solutions identifies with the corresponding coordinate subspace of
$U$ in the basis $g'_1,g'_2,g'_3$.

For clarity, the full alternating matrix has blocks
$\left(\begin{smallmatrix}B&H^t\\H&0\end{smallmatrix}\right)$.
For $H$ of full row rank, a data vector $v\in\ker H$ extends to a
kernel vector exactly when $Bv$ annihilates $\ker H$, and then
uniquely, since $\operatorname{im}H^t=(\ker H)^\perp$. On this
data space the earlier triangles contribute zero, since their
entries are multiples of $111$, and later triangles have just one
vertex. Only the induced triangle on the extras remains. With zero
or two extras the restriction is nonsingular, giving all four
coefficients in (2) equal to one. With one or three extras the
kernel is a line, generated respectively by the selected unit or
by $111$ on the current triangle. For these vectors $Bv$ actually
vanishes on the selected vertices, so all helper entries are zero.

Consequently the four cofactor vectors are exactly

$$
 \widetilde g=(g,L_1(g),\ldots,L_m(g),0_{\rm helpers},0_{\rm probe},
                     0_{\rm edges})
$$

for the four labels in order, with absent entries extended by zero.
Occurrences of the same bit have identical cofactor vectors. Lemma 2
applies with the common probe. The map $g\mapsto\widetilde g$ is
linear and injective, so pairing with the uniform input gives the
full uniform $k$-bit message. The arithmetic graph theorem realizes
the finite graph on primes. Each index has at most $2k+6(m-1)+6$
prime factors including $q$. All supports are distinct by the private
edges and the different triangle choices.

## 4. Good codes and decoding

**Theorem 4 (expanding families).**
In every layer independently
permute the $s$ slots of each colour uniformly and independently.
As $s$ tends to infinity, with probability tending to one the two
codes of Theorem 3 have the parameters in the opening table. Their
Tanner graphs (bits on one side and checks on the other) and their
variable graphs have edge expansion bounded below by a positive
constant. Decoding the received binary word takes linear time and
linear space for fixed $b$.

### Small sets

For a fixed set of $u$ variables expose the slots in each layer
successively. A collision means the slot was already occupied in
that layer. After $i$ exposures, of which $j$ have the next colour,
the chance of collision is at most $(i-j)/(s-j)\le i/s$.
The conditional bound holds for every history. Across the layers
the sum of the bounds is at most $bu^2/(2s)$. The chance of at least
$t$ collisions is at most

$$
 \frac{(bu^2/(2s))^t}{t!}\le
 \left(\frac{ebu^2}{2st}\right)^t .
$$

Indeed sum the products of the bounds over all choices of $t$
exposures. For $b=4$ set $\lambda=3/2$, and for $b=12$ set
$\lambda=3$. Take $t=\lceil\lambda u\rceil$ and union bound over
sets. For $u\le a_b$, the base in the power is less than one even
with $t$ replaced by $\lambda u$. The resulting bound is

$$
 \left[e\left(\frac{ebr}{2\lambda}\right)^\lambda
             (u/n)^{\lambda-1}\right]^u. \tag{5}
$$

The bracket at the upper endpoint is below $0.95$ for degree four
and $0.65$ for degree twelve. For each fixed $u$ it tends to zero.
Summing by geometric domination shows that with high probability
every nonempty set of size $u\le a_b$ has more than $(b-\lambda)u$
neighbouring checks. In particular more than $(b-2\lambda)u$
checks meet it exactly once.

### Minimum distance

A nonzero word of weight $u$ has even $u$, since one layer partitions
the variables. In each layer the chosen variables can be paired within
slots, with at most $(u-1)!!\le(u/2)^{u/2}$ possible pairings by
the arithmetic-geometric mean inequality. In a fixed pairing, equal
colours in a pair are impossible. Expose successive pairs. At most
one slot per colour has been used by each previous pair. The second
member must hit the first member's slot with conditional probability
at most $1/(s-u/2)$ for $u<2s$. Thus the union bound at $z=u/n$ is

$$
 \left[\frac e z\left(\frac{bz}{1-bz}\right)^{b/2}\right]^u .
$$

The bracket increases with $z$. At $z=1/64$ for degree four it
is $64e/225<1$, and at $z=1/40$ for degree twelve it is
$40e(3/7)^6<1$. Geometric domination again applies. Thus the base
distance exceeds $n/64$ or $n/40$, respectively, with high probability.
The extension preserves dimension. In merged length $bn/2$ each
base bit remains, while in occurrence length $2(b-1)n$ each occurs
$b$ times. These counts give the rates and distances in the table.

### Expansion of the actual check graphs

For a fixed pair of colours the first four layers induce four
independent uniform perfect matchings between their slots. With high
probability every cut with smaller side of size $1\le t\le s$ crosses
more than $t/100$ edges. To prove this let the smaller side contain
$i,j$ slots of the two colours. In a bad cut $i+j=t$ and
$|i-j|\le t/100$. Put $B=\max\{\binom si,\binom sj\}$. For given
slot sets, map the side with more possible subsets across a random
matching. Its image must have symmetric difference at most $t/100$
from the target. Its probability is bounded by

$$
 \frac{\sum_{l\le t/100}\binom sl}{B}
 \le \frac{(100es/t)^{t/100}}{B}.
$$

The binomial bound follows by weighting by $(t/(100s))^l$.
There are at most $B^2$ choices for given $i,j$, and
$B\ge(s/(0.505t))^{0.495t}$. The union bound over sizes at fixed $t$
is therefore at most
$(t+1)[0.64(t/s)^{0.95}]^t$, summable with limit zero.
There are constantly many colour pairs.

Now take $u\le n/2$ base variables, with colour counts $u_i$.
The sum of the smaller side sizes of all pair cuts is at least

$$
 \sum_{i<j}(u_i+u_j-2u_i u_j/s)
 \ge (r-1)u-(1-1/r)u^2/s \ge (r-1)u/2 .
$$

Indeed each summand is at most both $u_i+u_j$ and $2s-u_i-u_j$.
For the second inequality use $\sum_i u_i^2\ge u^2/r$.
Each base check contributes at most $r^2/4$ crossing pairs, so a
positive multiple of $u$ base checks are mixed. This also gives
edge expansion of the base Tanner graph. For a cut of size $B_0$
in edges choose the side having fewer variables, say $u$. Then
$u=O(B_0)$ by the mixed checks. At most $bu$ check vertices on
that side touch these variables and all others there contribute
a crossing edge. Hence the smaller side has size $O(B_0)$.

In the occurrence Tanner graph replace each base variable by its path
of copies with equality checks, and each base check by the chain of
quartet checks connected through the paired prefix copies and their
equalities. These are connected pieces of bounded size. Between pieces
there is precisely one edge for each old incidence. For any cut of
$B_1$ edges at most $B_1$ pieces are split. Round each split piece
to one side. The resulting base cut has at most $(1+r)B_1$ crossing
edges. Its smaller side has $O(B_1)$ pieces, so the original smaller
side has $O(B_1)$ vertices. Contracting each equality and its endpoints
to one variable gives the merged Tanner graph. Cuts there lift with
the same boundary and at least as many vertices on either side.
Finally a cut of variables extends to a Tanner cut by putting each
check on a majority side. The number of clique edges crossing the
variable cut is at least this Tanner boundary. These arguments prove
the asserted expansion for both representations.

### Decoders

First take original bits from the merged format, or a majority of
the $b$ copies of each original bit with ties settled as zero. Each
wrong majority costs at least $b/2$ errors. Ignore the received
prefixes. After base decoding recompute all prefixes and copies.

* At degree four mark the currently unsatisfied checks. Repeatedly
  erase an unerased variable touching at least two marked checks and
  mark all its checks. For $e_0$ initial errors there are initially
  at most $4e_0$ marks and each erasure adds at most two. If
  $e_0\le \lfloor a_4/8\rfloor$ and $a_4>0$, reaching $a_4$
  erasures would contradict the strict $5/2$ neighbourhood bound.
  At termination let $U$ be the erroneous bits still unerased.
  Each check meeting $U$ once was initially unsatisfied or touches
  an erasure. Either way it is marked. If $U$ is nonempty there
  are more than $|U|$ such checks, so another erasure is possible.
  This proves all remaining entries are correct. A check with a
  single erasure determines that entry. Such a check exists for
  every remaining nonempty erasure set by the same expansion. Use
  a queue for each phase. A check is marked once and each variable
  is erased and filled at most once.
* At degree twelve repeatedly flip a bit touching more than six
  unsatisfied checks. A nonempty error set of size $v\le a_{12}$
  has more than $6v$ checks meeting it once. These are unsatisfied,
  so a flip is available. The number of unsatisfied checks decreases
  strictly, even when a correct bit is flipped. Starting with at most
  $\lfloor a_{12}/2\rfloor$ errors, the number of unsatisfied checks
  is at most $6a_{12}$. The error count cannot reach $a_{12}>0$,
  since there it would have more than $6a_{12}$ unsatisfied checks.
  Thus the process ends with no errors. There are at most $n/2$
  flips. Maintain counts and queues for the thirteen scores, updating
  only neighbours and discarding stale queue entries.

Zero errors require no changes, including when $a_b=0$. Each
decoder uses $O(n)$ operations and storage on an adjacency-list
machine with word size $O(\log n)$. The program also tries strict
majority flipping on the original received base word if degree-four
peeling stalls. This fallback has the same time bound. No correction
beyond the stated radius is guaranteed. This completes the proof.

The decoding bounds are for recovering the transmitted word. They
exclude constructing the generator, choosing primes and evaluating
Fourier coefficients. The abstract graph and all sets have a
polynomial-time construction by linear algebra given the permutations.
A uniformly random draw has the guarantees with high probability.
We have no efficient certification of every draw or polynomial-time
method here for finding a prime for a prescribed message. The uniform
prime law applies at each fixed block length.

## 5. Eleven fixed primes

A small version uses one quartet per check. Use $113$ and the
triangle $a,b,c=13,17,37$. The triangle has no edge to 113. Each
row below has core $\{113,h\}$ with the edge $113h$ present.
The three-bit mask records the edges from $h$ to the triangle,
with $a$ the low bit. Use 281 as probe, adjacent to the three
triangle vertices and nonadjacent to 113.

| $h$ | 137 | 257 | 101 | 601 | 857 | 89 |
|---|---:|---:|---:|---:|---:|---:|
| mask | 0 | 7 | 3 | 4 | 1 | 6 |

If $x$ is the moving adjacency to 113 and $y_1,y_2,y_3$ those to
the triangle, put $y_4=y_1+y_2+y_3$. The four readings for a mask
with low-to-high bits $m_1,m_2,m_3$ are

$$
 y_i+m_i x\quad (1\le i\le4),\qquad m_4=m_1+m_2+m_3.
$$

This follows by expansion on the two core vertices and (2).
Each of the eight bits $y_i,y_i+x$ occurs three times. The masks
$0,1,3,7$ affinely span the three-bit space. Consequently the six
checks on the eight bits force equal pair differences and even parity
on the four first entries. The dimension is four. For $x=1$ the
weight is four, and for $x=0$ it is twice an even weight. This gives
the extended Hamming $[8,4,4]$ code (four complementary pairs of
columns in an affine hyperplane) and the occurrence $[24,4,12]$
code. For example $q=31$ gives $10010110$ in pair order. The
six occurrences of the four-term equation use the same moving prime.

## 6. Literature and reproducible evidence

* The four-vertex formula is Tanner's identity in [Knuth, *Overlapping
  Pfaffians*, (1.0)–(1.1)](https://arxiv.org/pdf/math/9503234).
  The full symmetric difference formula is [Cai and Gorenstein,
  *Matchgates Revisited*, Theorem 3.2](https://theoryofcomputing.org/articles/v010a007/v010a007.pdf).
  Signs disappear over the binary field. For the coordinate exchange
  in (3) compare the kernel transformation in [Brijder, Theorem 1](https://arxiv.org/pdf/1307.4272).
  We use only the directly proved support bound.
* The base construction is a permutation lift of an all-one
  protograph. See [Lentmaier, Mitchell, Fettweis and Costello,
  Section II](https://arxiv.org/pdf/1005.1062) for the construction
  of block codes by replacing entries by permutation matrices.
  Our distance and expansion estimates were proved above for the
  specific lifts used here.
* The sequential decoder follows [Sipser and Spielman, *Expander
  Codes*, Section V.A, Lemma 9 and Theorem 10](https://cs-www.cs.yale.edu/homes/spielman/PAPERS/expandersIT.pdf).
  The degree-four argument specializes the marking and peeling
  method of [Viderman, *Linear-Time Decoding of Regular Expander
  Codes*, Sections 4.1–4.2](https://www.researchgate.net/publication/220137843_Linear-Time_decoding_of_regular_expander_codes).
  The strict inequalities and integer thresholds used here are derived
  above. Neither algorithm requires the input prime.

Run from the repository root with assertions enabled.

~~~sh
python3 research/combinatorics/replay/theta_pfaffian_codes.py
sage -python research/combinatorics/replay/check_pfaffian_coefficients.py
~~~

The [binary construction and decoder](replay/theta_pfaffian_codes.py)
use Python 3.12.3 in the internal replay. The code samples the permutations
with seed 431. For example, from the replay directory,

~~~python
from theta_pfaffian_codes import lift, geometry, encode, decode
checks = lift(12, 431, degree=4)
A, sets, probe, labels = geometry(checks)
word = encode(checks, 431, merged=True)
assert decode(checks, word, merged=True) == word
~~~

The adjacency rows and subsets are integer masks with low bit first.
The occurrence checks use successive blocks of four. The function
`layout` returns their merged labels, the occurrences by label and the
links between occurrences. The first occurrence of each label suffices
for the merged code. The function `local_path` expands a link into (2).

The finite checks included 134,144 pivot and reading pairs over all
1,024 graphs on five vertices, and all four-vertex identities there.
The following runs checked the four coefficients of every quartet,
the cofactor vectors, equality conditions, rank of the full check
system and rank of the image. The path tests expanded every link into local moves.

| $b$ | $s$ | $k$ | Pool | Distinct readings | Quartets | Links | Paths tested |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 4 | 19 | 176 | 192 | 48 | 128 | 128 |
| 4 | 12 | 51 | 661 | 576 | 144 | 384 | 384 |
| 12 | 1 | 23 | 154 | 528 | 132 | 384 | 384 |
| 12 | 2 | 35 | 334 | 1056 | 264 | 768 | 768 |
| 12 | 4 | 59 | 1325 | 2112 | 528 | 1536 | 1536 |

All single errors on one word at lengths 96, 576 and 2112 were
corrected for the last lift. At $n=24576$ degree twelve corrected
24 concentrated occurrence errors and, separately, 245 scattered base
errors. At $n=8192$ degree four corrected 32 occurrence errors by
peeling. With 80 errors the erasure phase stalled and the flipping
fallback succeeded. These are individual trials, without certification
of the asymptotic expansion conditions on these draws.

The [coefficient checker](replay/check_pfaffian_coefficients.py) uses
SageMath 10.9, the [form computation](../../unpublished/universal-binary-codes/verify.py)
and the [ternary counter](../arithmetic/hecke-slice-profiles/replay/prime_spin_theta.cpp)
compiled with g++ 13.3.0. It checks primality and residues and counts
55 fixed pair coefficients at $3ab$ and 64 moving pair coefficients
at $aq$ for sixteen primes covering all messages in Section 5.
For $q=7,31,43,67$ it counts all 96 readings directly through index
53055213419. The other words use the proved matching law. The
computations are internal checks. There has been no independent replay,
formal verification or external review of these results.
