# General position in the binary cube

**Theorem (Hypercube rate).** For the largest size $gp(Q_N)$ of a set
with no three distinct words on a geodesic,
$$
 \liminf_{N\to\infty}\frac{\log_2 gp(Q_N)}{N}
 \ \ge\ \frac{1}{94}\log_2
 \frac{423263232^3\cdot56180}{5186376144441519575093847}
 \ >\ 0.20901816672.
$$
This bounds the limsup $\alpha$ as well. A simpler two-layer construction
already gives $0.20761981$ without a computer search or algebraic geometry.

The benchmark in [the general position survey, p. 19](https://arxiv.org/pdf/2501.19385#page=19)
is $\beta=(3/50)\log_2 11=0.207565897\ldots$, from
[Randriambololona, Theorem 1](https://arxiv.org/pdf/1010.5764#page=2).
We compare with this specific bound. Priority for these constructions
and the optimal exponent remain unsettled here.

## Deletion with repetitions

In a binary interval $[x,y]$, the word $z$ must match the endpoints on
their agreements and is free elsewhere. Equivalently
$(x\oplus z)\mathbin{\&}(y\oplus z)=0$. This is precisely the distance
equality, since each violation contributes two to the triangle slack.

For a nonempty block $C\subseteq Q_n$ of size $M$, let $U$ count ordered
$(x,y,z)\in C^3$ with $z\in[x,y]$, including repetitions, and put $F=U/M^3$.
If $B$ counts distinct bad triples with the endpoints unordered, then
$$
 U=2M^2-M+2B.
$$
Indeed, the repeated cases are $x=z$ or $y=z$. The middle of three
distinct collinear words is unique.

**Lemma (Weighted deletion).** For any integer statistic $h$ on $C$
and $r>0$, set
$$
 V(r)=\sum_{x,y,z\in C,\ z\in[x,y]} r^{h(x)+h(y)-2h(z)}.
$$
Then the liminf above is at least $\log_2(M^3/V(r))/(2n)$.

**Proof.** In $C^m$ take a largest class of words with a common sum of
$h$ over blocks. Its size $L$ is at least $M^m/(1+m(\max h-\min h))$.
Interval membership holds blockwise. Every ordered bad triple from
this class has total weight one, so there are at most $V(r)^m$ of them.
For three independent uniform draws the probability is at most
$p=V(r)^m/L^3$.

The assertion is trivial if $V(r)\ge M^3$. Otherwise take
$K=\lfloor p^{-1/2}\rfloor$ independent samples for large $m$.
The expected number of index triples bad in at least one ordering is
at most $3\binom K3 p\le K/2$. Choose a realization at or below this
bound and remove one index from each bad triple. At least $K/2$ indices
survive. They represent different words, as a repeated pair with any
third index would have been bad. Hence the surviving general position
set has the claimed exponent. Padding by fewer than $n$ zero bits covers
every sufficiently large length.

At $r=1$ the class restriction can be dropped. A finite witness beats
$\beta$ exactly when
$$
 U^{25}11^{3n}<M^{75}. \tag{1}
$$
This is the Cartesian-power argument in
[Klavžar, Patkós, Rus and Yero, Theorem 5.1 and the star example](https://arxiv.org/pdf/1907.04535#page=17),
applied to the ambient cube with the sampling measure supported on $C$.
The union bound on index triples handles coincident samples.
[Yuan and Zhu, Lemmas 2.1 and 3.1](https://arxiv.org/pdf/2611.11262#page=10)
use a related failure probability and parity restriction for perfect
hashing. Here the role of the middle is distinguished, which allows the
asymmetric weights in the lemma.

## Two layers suffice

Take all 20-bit words of weight 7 or 12. For weights in a set $S$, the
contribution at endpoint weights $i,j$ and middle weight $k$ is
$$
 A_n(i,j,k)=\binom ni\sum_{t=\max(0,i+j-n)}^{\min(i,j,k)}
 \binom it\binom{n-i}{j-t}\binom{i+j-2t}{k-t}.
$$
Choose the two supports with intersection size $t$. The middle contains
that intersection and chooses its remaining ones from the symmetric
difference. Thus $M=\sum_{i\in S}\binom ni$ and $U=\sum_{i,j,k\in S}A_n(i,j,k)$.
For $n=20$ the eight terms, grouping the two endpoint orders when different, give

| Endpoint weights | Middle 7 | Middle 12 |
|---|---:|---:|
| 7, 7 | 1,997,005,510,800 | 25,374,389,040 |
| 7, 12 in both orders | 8,086,316,628,000 | 8,086,316,628,000 |
| 12, 12 | 152,246,334,240 | 8,299,081,847,550 |

So $M=203490$, $U=26646341337630$ and (1) holds. The gain comes from
the small counts when both endpoints occupy one layer and the middle
occupies the other. Two more checks of (1) are

| $n$ | Allowed weights | $M$ | $U$ | Rate at $r=1$ (rounded) |
|---:|---|---:|---:|---:|
| 36 | 14, 21 | 9364199760 | 25854995098755848640433680 | 0.207706671 |
| 43 | $2\bmod 8$ | 1032011954688 | 4627441504692957846715358415360 | 0.207648057 |

The last set imposes three parity conditions. On a weight-$w$ word the
elementary symmetric polynomials of degrees $1,2,4$ modulo two give
the low three bits of $w$, by factoring $(1+T)^w$ over $\mathbb F_2$.
Fix their values to $0,1,0$.

## Sixteen simultaneous pairs of layers

The two-layer idea can be imposed from several centres at once.
Index sixteen blocks of three bits by $a\in\mathbb F_2^4$.
Use the sixteen centres constant on each block with value $a\cdot b$
for $b\in\mathbb F_2^4$. Require distance 20 or 28 to **every** centre.
Fix the first bit of block zero to zero and delete it to obtain $C$ of
length 47. Complementing blocks by any linear function of $a$ permutes
the centres and preserves the fixed bit. Thus $C$ is also a union of
cosets of a four-dimensional subspace.

**Proposition (Block counts).** This code has $M=423263232$ and
$U=92319716532523576320$. For $h$ equal to the weight in the two
remaining positions of block zero, the coefficients of $V$ are

| Power | Number of ordered triples |
|---:|---:|
| $-2$ | 11342488435149392640 |
| $-1$ | 20472912882442460160 |
| $0$ | 29247773592317575680 |
| $1$ | 20176939189438940160 |
| $2$ | 11079602433175207680 |

**Proof and finite verification.** Before shortening write $w_a$ for a
block weight, $s_a=3-2w_a$ and $H_{ba}=(-1)^{a\cdot b}$.
The signed correlation $48-2d$ to centre $b$ is $(Hs)_b$.
As $H^2=16I$, the allowed profiles are exactly
$$
 w=(6\mathbf{1}-He)/4,\qquad e\in\{-1,1\}^{16},\qquad
 (He)_a\in\{-6,-2,2,6\}\ \text{for every }a.
$$
The [integer checker](replay/check_hypercube.py) enumerates all $2^{16}$
choices, finding 14336 profiles. Each has ten entries in $\{1,2\}$,
also forced by $\sum s_a^2=64$. Each represents $3^{10}$ words.
Global complementation preserves the set, so shortening halves its size.

For three profiles $x,y,z$ the number of unshortened triples is
$\prod_a A_3(x_a,y_a,z_a)$. There is no ordering restriction between
the profiles. To compute the shortened polynomial directly, replace
the factor for block zero by $A_2(x_0,y_0,z_0)T^{x_0+y_0-2z_0}$,
with impossible weights contributing zero. In either count a block
contributes one of six legal bit patterns at each position, so the
exponent for the marked block after shortening is between $-2$ and $2$.

The following equivalent calculation makes the replay small.

1. For each profile triple sum over all 48 choices of a marked bit
   where the three symbols agree. For $000$ in block $a$ use exponent
   $x_a+y_a-2z_a$. For $111$ negate that exponent, corresponding to
   complementing all words first. For fixed local weights use the numbers
   of such incidences among the $A_3$ local triples in place of that
   factor. The checker tabulates them by looping over $8^3$ triples.
   The final sum is $96V(T)$ by global complementation and coordinate
   transitivity (translate blocks and permute within blocks).
2. This sum is invariant under affine permutations of block indices
   and under complementing all blocks where a linear form is one.
   The former permute centres up to complementation, the latter permute
   centres. Complementing a marked block swaps $000$ with $111$ and
   changes the sign of its weight difference, preserving the contribution.
   The checker closes one first profile under translations, elementary
   shears and the four coordinate forms, checking equality with the full
   list. Thus fix $x$ equal to zero on $\{0,1,2,4,8,15\}$ and two elsewhere
   (indices in binary), multiplying by 14336.
3. For this $x$, use five permutations interchanging adjacent elements of
   the displayed six-point list. The checker verifies each extension is
   affine, bijective and fixes $x$. It partitions the second profiles into
   62 orbits under these permutations. For each representative sum over
   **all** third profiles and multiply by the orbit size. Zero products
   contribute nothing. Otherwise divide out the marked local factor
   exactly before multiplying by its incidence counts. The unmarked
   sum per fixed first profile is 38638274218411095.

This proves the table with repetitions included. In particular
$F=218114188885/179151763563085824$ and $F^{1/47}=0.7484430908\ldots$.
Simple deletion gives $0.2090177360\ldots$. The negative first moment
of the displayed powers suggests taking $r$ slightly larger than one.
Substitution gives
$$
 V(160/159)=5186376144441519575093847/56180 < U.
$$
The weighted deletion lemma proves the theorem. The checker bounds
logarithms by the odd-power series for $2\operatorname{arctanh}((x-1)/(x+1))$
on $1\le x\le2$ with a geometric tail bound.

## A quadratic alternative over 128 symbols

**Proposition (Quadratic encoders).** Injective Boolean encoders of
degree at most two with general position image attain limsup rate at
least $47/225=0.208888\ldots$.

Use all 128 words of the once-shortened Nordstrom–Robinson code.
Their distances are $6,8,10$, so no interval contains a third word
($10<6+6$). The [finite checker](replay/check_hypercube_small.py)
generates the full code by the systematic octacode matrix $[I\mid A]$,
$$
 A=\begin{pmatrix}3&1&2&1\\1&2&3&1\\3&3&3&2\\2&3&1&1\end{pmatrix}
 \quad\text{over }\mathbb Z/4.
$$
For each symbol $a+2b$ use bits $(b,b+a\bmod 2)$. The first eight
coordinates are invertible linear functions of the eight input bits.
The low bit in any output sum is linear. Its high bit adds the high
bits and all pair products of low bits modulo two, since
$\binom t2\bmod2$ is the second bit of $t$. Thus fixing the first
systematic bit to zero gives the stated seven-input quadratic map.

[Randriambololona, pp. 3–4 and Corollary 11](https://arxiv.org/pdf/1010.5764#page=11)
uses 121 of the 128 words for the square alphabet. The corollary
applies over a perfect field to a curve with $N>4g$ rational points,
giving a linear intersecting code of length $N$ and dimension
$\ge (N-g)/2$. The doubling step in Lemma 9 explicitly handles
positive characteristic. The balanced split $7=3+4$ in
[Bassa, Beelen, Garcia and Stichtenoth, Theorems 1.1–1.2](https://arxiv.org/pdf/1202.5922#page=4)
is coprime. Over $\mathbb F_{2^7}$ their tower has growing genera and
limiting $N/g\ge 2/(1/7+1/15)=105/11$ (Corollary 3.2 and (26)).
Consequently $N>4g$ eventually and the outer rate is asymptotically
at least $(1-11/105)/2=47/105$.

For distinct outer words $x,y,z$, the nonzero differences $x-z,y-z$
have a common support position. There the middle symbol differs from
both endpoints. Equal endpoint symbols force a violation, and unequal
ones do too by inner separation. The outer encoder is binary linear
in a basis of $\mathbb F_{128}$, so block substitution preserves degree
at most two. The binary rate bound is $(7/15)(47/105)=47/225$.
The weighted construction does not use either imported theorem.

## Finite obstructions

**Proposition (Unrestricted triple bounds).** For every binary set
with the indicated length and cardinality the following are lower
bounds on $B$, counting endpoint order only once.

| $n$ | $M$ | Lower bound | $M$ | Lower bound |
|---:|---:|---:|---:|---:|
| 12 | 50 | 1 | 64 | 277 |
| 13 | 74 | 1 | 81 | 99 |
| 14 | 111 | 6 | 128 | 367 |
| 15 | 165 | 4 | | |
| 16 | 249 | 10 | 256 | 136 |

Thus $gp(Q_n)\le 49,73,110,164,248$ respectively for $12\le n\le16$
by heredity. At $(12,64),(14,128),(16,256)$ the largest $B$ allowed
by (1) is respectively $84,2346,18579$. The first is impossible.
The other two unrestricted deletion targets and separation at
$(16,169),(17,256)$ are not resolved by these certificates.

**Proof.** The three-point method is related to
[Schrijver, equations (19) and (24)](https://homepages.cwi.nl/~lex/files/codes.pdf).
Here a direct sum of squares suffices. For independent uniform $X,Y,Z$
write $u=X\oplus Z,v=Y\oplus Z$. Let $a,b,c,d$ count their coordinate
types $10,01,11,00$. Put $i=a+c,j=b+c$.
On $2k$ different uniformly ordered positions, form the product of
the $k$ differences of successive paired entries of $u$. Multiply by
a row value $f_i$ (zero outside $k\le i\le n-k$). Form the same
expression for $v$ with the same positions and row. The expectation
of their product is nonnegative by conditional independence given $Z$
and the positions, as it is an average of squares.

At fixed $u,v$ the average over positions is $f_i f_j P_k$, where
with falling factorials
$$
 P_k=\frac{2^k}{(n)_{2k}}
 \sum_{s=0}^k(-1)^s\binom ks(a)_s(b)_s(c)_{k-s}(d)_{k-s}.
$$
Indeed nonzero pairs use $10,01$ in either order with sign minus or
$11,00$ with sign plus. Also
$(1-M\mathbf{1}_{i=0})w_{a+b}$ has mean zero for arbitrary weights $w$,
since conditional on $X=Z$ the distance between $X,Y$ has its original law.
Hence the expectation of
$$
 \mathbf{1}_{c=0}+(1-M\mathbf{1}_{i=0})w_{a+b}
 -\sum_{\text{rows }(k,f)} f_i f_j P_k
$$
is at most $F$. Symmetrize over all six permutations of $a,b,c$
by exchangeability of the three words. The minimum $L$ over
$0\le a\le b\le c$, $a+b+c\le n$, is a lower bound for $F$.
The [certificates](replay/hypercube_squares.json) give $w$ and the
rows $[k,f_k,\ldots,f_{n-k}]$, with all weights and row entries except
the index $k$ scaled by $10^9$. The finite checker evaluates every
symmetrized value over the rationals and returns
$\lceil(M^3L-2M^2+M)/2\rceil$. Floating point semidefinite optimization
was used only to find rows. No optimality of the bounds is assumed.

## Changing the Nordstrom–Robinson cosets

**Proposition (Eight cosets).** Let $K$ be the translation kernel
$\{v:D+v=D\}$ of either code $D$ below. Among all unions of eight
different cosets of this fixed $K$, the minimum $B$ is attained by $D$.

| $D$ | $n$ | Kernel size | Minimum $B$ |
|---|---:|---:|---:|
| Full Nordstrom–Robinson | 16 | 32 | 32512 |
| Shorten at bit one and puncture bit two in the displayed Gray order | 14 | 16 | 5376 |

In particular neither minimum meets (1). The search includes every
injective encoder $Lx+q(y)$ with $L$ an isomorphism onto the indicated
kernel, $y$ three bits, and $q$ an arbitrary vector of quadratic Boolean
functions. The claim even allows arbitrary functions of those three bits.

**Proof.** Label cosets by a linear quotient map. Let $H(u,v)$ count
ordered pairs of disjoint-support words with those labels. Start at
$(0,0)$ and for each coordinate add its label to neither component,
the first, or the second. These three choices give exactly the table
by induction. For a set $R$ of eight labels the ordered count is
$$
 U=|K|\sum_{x,y,z\in R}H(x+z,y+z).
$$
Indeed, fixing the actual middle word permits these two differences
independently subject to disjointness. For $g(u)=2H(0,u)+H(u,u)$ and
$w=u+v$ minimize
$$
 J=g(u)+g(v)+g(w)+6(H(u,v)+H(v,w)+H(w,u))
$$
over all pairs of distinct nonzero labels $u,v$. These are the three
edge differences of a triangle of labels. Terms with exactly two
equal labels contribute $2g$ per unordered edge, and distinct labels
give twice the parenthesized sum per triangle. Each edge occurs in six
triangles, so
$$
 U/|K|\ge 8H(0,0)+\binom{8}{3}\min J/3.
$$
The finite checker finds $(H(0,0),\min J)=(93,288),(31,132)$ respectively
and tests equality for the actual eight labels of each $D$.

## Replay

From the repository root with standard Python (internal run on CPython 3.12.3)

~~~sh
python3 research/combinatorics/replay/check_hypercube.py
python3 research/combinatorics/replay/check_hypercube_small.py
~~~

The first checks the layer examples, profile enumeration, ordered
triple polynomial, threshold and rate. The second checks the nine
universal bounds, integer cutoffs, inner distances and both complete
coset comparisons. All inputs are generated in the checkers except
the linked square certificates. These are internal checks. Independent
replay, formal verification and external review are outstanding.
