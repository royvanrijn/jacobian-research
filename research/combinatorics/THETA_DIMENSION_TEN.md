# Twenty-nine primes are necessary and sufficient in dimension ten

In the [one-bit model](THETA_UNIVERSAL_POOLS.md#1-the-model-and-the-simplex-test)
of *Universal Binary Codes in One Modular Form* the answer is
$N(10)=m(10,2)=29$. The coding obstruction already follows from a
nonexistence result of Jaffe. It applies to arbitrary binary linear
minimal codes, without any divisibility restriction. Section 2 gives
a separate finite proof of exactly the obstruction needed here.
Sections 3 and 4 give the primes and a way to keep them in a growing
family of asymptotic rate at least $\tfrac12\log_2(4/3)$.

## 1. The short argument

**Theorem (binary optimum).** The shortest binary minimal linear code of
dimension ten has length 29. Equivalently a smallest strong blocking set in
$\mathrm{PG}(9,2)$ has 29 points.

**Proof.** Write $G$ for a rank-$k$ binary generator matrix of length $n$.
Minimality means that the support of a nonzero word never properly
contains the support of another nonzero word. It is equivalent to pairwise
intersection of nonzero supports. Two disjoint words violate minimality
via their sum, and a proper containment gives a disjoint pair by adding
the smaller word to the larger one.

For $u\ne0$, the columns where $uG$ is one span the whole space, since
a nonzero annihilator would give a disjoint word. The columns where
$uG$ is zero span $u^\perp$, since any annihilator outside $\langle u\rangle$
would give a proper containment. This second span condition also implies
minimality. Removing zero or repeated columns preserves it and the rank.
It is the strong blocking set condition in binary projective space.
In particular
$$
 k\le \operatorname{wt}(uG)\le n-k+1 .
$$

Suppose $k=10$ and $n\le28$. Pad by zero coordinates to length 28.
The nonzero weights lie between 10 and 19. Adjoin the all-ones vector
$\mathbf1$ as an extra generator. It is new, and every new word has
weight at least $28-19=9$. Appending an overall parity bit gives an
even binary code of length 29, dimension 11 and minimum distance at
least 10. Distance at least 12 would require length at least
$12+6+3+2+7=30$ by the binary Griesmer bound recalled below.

David B. Jaffe excluded a binary $[29,11,10]$ code in
[*New results on binary linear codes*, ``VI–IX](https://arxiv.org/html/math/9508219/).
The announcement omits extension details in `IX. The result is also
explicit in the abstract of his [journal paper](https://doi.org/10.1016/S0012-365X(99)00135-1),
*Discrete Mathematics* **223** (2000), 135–155. The independent route
in Section 2 avoids using the classification or relying on the abstract
as proof.

For the other direction, [Chubenko and Kurz, `4, Table 2](https://arxiv.org/html/2312.00885v3#S4)
give the interval 28–29 and supply a
[generator on p. 17, left](https://arxiv.org/pdf/2312.00885v3#page=17).
Move the identity block to the front. The 19 other columns, read with
the first row as the least significant bit, are

~~~text
365 375 791 91 613 197 313 153 457 470 678 582 1018 170 330 658 802 828 960
~~~

The [binary check](replay/check_theta_ten.py) finds all 29 columns
distinct and nonzero, rank nine in each of the 1,023 hyperplanes and
nonempty intersection for all 522,753 unordered pairs of different
nonzero words. The nonzero weight polynomial is
$$
 92z^{10}+234z^{12}+264z^{14}+231z^{16}+156z^{18}+46z^{20}.
$$
This proves attainment. $\square$

The short argument uses the extremal weights together. For any binary
minimal $[n,k]$ code with $k\ge2$ it produces an even
$[n+1,k+1]$ code of distance at least $2\lceil(k-1)/2\rceil$.
The literature comparison above makes no priority claim for the application.

## 2. A finite proof of the obstruction

Let $Y$ be the length-28 span obtained **before** appending parity.
Its even part contains $\mathbf1$ and has dimension at least ten. Choose
a ten-dimensional subspace $D$ of the even part containing $\mathbf1$.
Then $D$ has minimum distance at least ten. For $y\in Y\setminus D$ every
word of $y+D$ has weight at least nine. This contradicts the following
lemma, where covering radius is the maximum of the minimum weights of
the cosets.

**Lemma (covering radius).** Every even binary $[28,10]$ code containing
$\mathbf1$ and having minimum distance at least ten has covering radius
at most eight.

**Proof.** We reduce to three small codes, then enumerate the possible
extensions using [this C++17 checker](replay/check_binary_ten.cpp).

### Two shortenings

If every set of at most four columns were independent, the corresponding
coordinates of a uniform codeword would be independent fair bits. For
$S=28-2\operatorname{wt}(x)$ this gives
$\mathbb E S^2=28$ and $\mathbb E S^4=28+6\binom{28}2$ by expanding
the sum of 28 signs. Complementation and the weight restrictions leave
only weights $0,10,12,14,16,18,28$. The two moments and total size then give
multiplicities $1,112,399,0,399,112,1$ in that order.

On an even code $q(x)=\operatorname{wt}(x)/2\bmod2$ has polar form
the dot product. The sign sum is $1024-2(112+112)=576$. Squaring and
substituting $y=x+z$ in the double sum gives
$$
 \left(\sum_{x\in D}(-1)^{q(x)}\right)^2
 =2^{10}\sum_{z\in D\cap D^\perp}(-1)^{q(z)}.
$$
Indeed the inner character sum over $x$ vanishes unless $z\in D^\perp$.
The restriction of $q$ to the radical is linear, so the square is zero
or a power of two, a contradiction.

Take a minimal dependent set of at most four columns and extend it
one independent column at a time to four columns of rank three.
Shortening there means imposing four zeros and deleting those positions.
The result $K$ has length 24 and dimension seven. All its nonzero
weights are even and between 10 and 18, the upper bound coming from
complements in $D$. Among the columns of $K$ some set of at most four
is dependent because $1+24+\binom{24}2>2^7$ counts sums of up to two
columns. Repeat the rank-three shortening to obtain an even
$[20,4]$ code $J$ of minimum distance at least ten.

Its effective length is at least $10+5+3+2=20$, so there are no zero
columns. For the length bound, delete the support of a minimum word
of weight $d$. In each coset modulo that word the two restrictions
to its support are complementary, so one has weight at most
$\lfloor d/2\rfloor$ there. Each nonzero coset therefore retains at
least $\lceil d/2\rceil$ ones outside. Dimension drops by one. Iteration
proves the bound used here and in Section 1.

### Three starting matrices

Write the weights at nonzero messages $u\in\mathbb F_2^4$ as $10+2m_u$.
Each column contributes eight to the weight sum, giving $\sum m_u=5$.
If column $p\ne0$ has multiplicity $a_p$, summing weights over
$u\cdot p=1$ gives $80+4a_p=80+2\sum_{u\cdot p=1}m_u$.
Thus the multiset with multiplicities $m_u$ determines all columns.
Its five elements sum to zero over $\mathbb F_2$ by integrality of
every $a_p$. Up to a change of basis the possibilities, in bit masks, are

~~~text
(1,1,1,2,3)     (1,1,2,4,6)     (1,2,4,8,15).
~~~

Removing a repeated pair leaves three distinct nonzero vectors on a
line. The pair lies on that line or outside it. With no repetition,
no proper subset can sum to zero since it or its complement would
have size one or two. Any four are then a basis.

### Recovering all possible intermediate codes

In the four coordinates restored to $J$ the projection of $K$ has
rank three. Its one relation has weight $r$ from one to four. Put the
relation on the last $r$ coordinates. For $r=1,2,3,4$ respectively,
the checker uses the following three basis masks for the projection.

~~~text
(1,2,4)     (1,2,12)     (1,10,12)     (9,10,12)
~~~

The three tail labels $x,y,z$ run through $\mathbb F_2^{20}/J$.
Choose pivot columns greedily in increasing column order, moving them
to the final four positions. Each label has a unique representative
zero there, encoded on the first 16 bits. For each of the seven nonzero
sums of the lifts, let $s$ be its head weight and $v$ its tail label.
The test requires even total parity and
$$
 10\le s+\min_{j\in J}\operatorname{wt}(v+j),\qquad
 s+\max_{j\in J}\operatorname{wt}(v+j)\le18 .
$$
Both extrema are tabulated over all 16 words. These tests cover every
word outside $J$.

For completeness take the lexicographically least integer triple in
the orbit under two types of permutations. For $r=4$ the first three
head coordinates can be permuted and for $r=3$ the second and third
can be exchanged. This gives $x<y<z$ or $y<z$, respectively, since
equal labels would permit a word of weight at most four. Among equal
nonpivot columns of $J$, a swap must put the smaller bit triple in
the more significant position, comparing the bit of $x$ first, then
$y$, then $z$. Otherwise the integer triple decreases. Testing a
prefix only rejects an already reversed pair. These simultaneous
necessary conditions retain a representative in every orbit.

### Testing the outer extension and the radius

For a fixed $K$, let $H$ be its head space and $L:H\to\mathbb F_2^{20}/J$
the lift just found. A coset of $K$ has unique label $(a,v)$ with
$a=0$ or $8$ (mask 8 violates the relation) and $v$ a 16-bit label.
Its distance is
$$
 \min_{b\in H}\left(\operatorname{wt}(a+b)
 +\min_{j\in J}\operatorname{wt}(v+L(b)+j)\right).
$$
A term below eight suffices to discard the label. For every retained
triple the computation finds no distance above eight. Denote by $F$
the labels at distance eight and by $\Omega$ the label of $\mathbf1_{24}$.
To reduce the latter, add all three lifts. Their summed head is 7 or
15, leaving 8 or 0, and the remaining tail is reduced modulo $J$.

The outer four coordinates of $D$ again have one relation. Since
$\mathbf1\in D$, it has weight two or four. Weight two would allow a
singleton head, forcing a tail coset of $K$ of distance at least nine.
Hence the head space is the even subspace. Lift $e_1+e_2,e_1+e_3$
with tail labels $s,t$ modulo $K$. Their sum and the complements of
all three have weight-two heads too. Consequently
$$
 s,t,s+t\in F\cap(F+\Omega).
$$
The labels are distinct since $0\notin F$. Exchanging coordinates two
and three permits unordered pairs.

A coset of $D$ of distance at least nine cannot have even head, since
one could then reduce it to head zero and the tail distance is at most
eight. Reduce an odd head to $e_1$, with tail label $v$. The four
singleton heads, using the two lifts and their sum plus $\mathbf1$,
force
$$
 v,\quad v+s,\quad v+t,\quad v+s+t+\Omega\quad\text{all in }F .
$$
The checker tests every $v\in F$ and finds no solution. Here are the
counts before that last test. They count retained presentations, with
possible equivalences. The cases $r=1,2$ give no triples.

| Starting multiset in order | $r$ | Triples | Triples with pairs | Pairs summed over triples |
|---|---:|---:|---:|---:|
| 1 | 3 | 23,040 | 0 | 0 |
| 1 | 4 | 39,680 | 6,928 | 269,472 |
| 2 | 3 | 5,040 | 1,008 | 36,288 |
| 2 | 4 | 9,151 | 817 | 34,032 |
| 3 | 3 | 5,760 | 0 | 0 |
| 3 | 4 | 18,996 | 2,814 | 114,768 |
| Total | | 101,667 | 11,567 | 454,560 |

This rules out a coset of distance at least nine and proves the lemma.
$\square$

## 3. An optimal arithmetic witness

Let $g=\sum c(n)q^n$ be the weight-$3/2$, level-1724 form in
[*Universal Binary Codes in One Modular Form*](../../unpublished/universal-binary-codes/paper.pdf).
Write $\mathcal P_i$ for primes $p\equiv i\bmod4$ with $(p/431)=-1$.
Choose a pool in $\mathcal P_1$. Each output bit is
$$
 2^{-(|S|+1)/2}c\left(q\prod_{p\in S}p\right)\bmod2
$$
for one odd subset $S$ of the pool. Here $q\in\mathcal P_3$ is the same
moving prime in every coordinate. Repetitions are allowed and the zero
coordinate also requires a reading. Universality through $h$ requires
every labelled binary linear code of dimension at most $h$ and any finite
length, with each word equally frequent in relative natural density.

**Theorem (fixed primes).** The minimum pool size in this model through
dimension ten is 29. The following ordered lists give ten data primes
and nineteen auxiliary primes attaining it.

~~~text
37 73 137 349 641 1277 1361 1801 2621 4133

33317 13633 12601 9613 7841 30161 6101 21661 27509 18233
50033 91873 61121 47441 63977 79561 6961 8093 20021
~~~

**Proof.** The lower bound follows from the
[minimum pool theorem](THETA_UNIVERSAL_POOLS.md#3-exact-pool-size)
and Section 1. For the witness use Theorem 2.1 of the
[manuscript](../../unpublished/universal-binary-codes/main.tex).
The edge between distinct fixed primes $p,r$ is $c(3pr)/2\bmod2$.
The 3 is used to identify fixed edges and is absent from the output
indices. Direct ternary lattice counts give zero for all 45 data edges
and the 19 masks of Section 1 for the 190 data-to-auxiliary bits, in
the orders displayed. Edges between auxiliary vertices are unrestricted.

Here is the reading rule for any such systematic minimal code $[I_h\mid A]$.
For a nonzero binary column $u$ of weight $s$ take its $s$ data vertices.
Restrict the auxiliary columns orthogonal to $u$ to these positions.
They span the even subspace of dimension $s-1$ because all the columns
in $u^\perp$ span it before restriction, and the basis columns there
restrict to zero. Take the first $s-1$ independent restrictions in order
and include their auxiliary vertices. The induced adjacency has block
form
$$
 \begin{pmatrix}0&R\\R^{\mathsf T}&*\end{pmatrix}.
$$
Full column rank of $R$ forces the auxiliary part of any kernel vector
to vanish, and the data part is constant. The kernel line therefore
reads precisely the form $u$ on the data adjacencies to $q$, by the
[simplex test](THETA_UNIVERSAL_POOLS.md#1-the-model-and-the-simplex-test).
For $u=0$ take the first three data vertices, whose adjacency is zero.
The moving adjacency column is uniform by the arithmetic graph theorem.
Apply the rule to each column of a desired generator padded to height
$h$. This realizes the required distribution. $\square$

The witness uses at most 20 factors per index including $q$. Simultaneous
attainment with the separate optimal constant factor count 16 remains
outside this result.

## 4. Growing one sequence of prime pools

For the first extension add data prime 7901 and six auxiliary primes
$89849,2909,13037,170957,102181,14957$, in that order. Append the bit
row below to the original 19 masks, followed by the six new masks.

~~~text
1 0 0 0 1 1 1 1 1 1 1 1 0 1 1 0 0 0 1
153 738 1120 1026 470 183
~~~

This gives a minimal $[36,11]$ code, checked by the same two binary
tests. The aim here is to keep every old prime. Table 2 of Chubenko
and Kurz already gives a length-35 example for dimension eleven.

**Theorem (nested family).** Starting at the two displayed pools, one
can deterministically grow systematic minimal binary codes and universal
pools for every $h\ge10$. All old data and auxiliary primes retain their
roles and all old readings remain available. For $h\ge12$ the number
$n_h$ of primes satisfies
$$
 n_h\le \left\lceil\frac{2h+2}{\log_2(4/3)}\right\rceil,\qquad
 \liminf_{h\to\infty}\frac h{n_h}\ge\frac{\log_2(4/3)}2 .
$$
The matrices are nested by restriction to the old rows and columns.
The construction gives a bound on length. It allows exponential
search time and gives no bound on prime sizes.

**Proof.** Write $G=[I_h\mid A]$ for the current matrix of length $n$.
Define
$$
 T(h,n)=4^h(3/4)^n,\qquad
 P(G)=2^h\sum_{u\ne0}2^{-\operatorname{wt}(uG)},\qquad
 Q(G)=P(G)/T(h,n).
$$
Maintain $Q<2$ along with intersection. The starting values in dimensions
ten and eleven are respectively
$5230733295616/7625597484987$ and
$111711034217070592/150094635296999121$ by exact summation.

Put $k=h+1$, $N=\lceil(2k+2)/\log_2(4/3)\rceil$ and $r=N-n-1\ge0$.
Then $T(k,N)<1/4$, strictly since $3^N$ is odd and greater than one.
First consider a random completion to length $N$. The new data vertex
has zero edges to old data and a fair independent bit to each old
auxiliary. The $r$ new auxiliary columns are independent uniform
$k$-bit vectors. These are formal choices of bits. The graph theorem
realizes every choice on fresh primes.

Let $B$ count disjoint unordered pairs of distinct nonzero words.
Old pairs already intersect and two words with last message bit one
share the new systematic coordinate. A remaining pair has messages
$(u,0),(v,1)$ with $u\ne0$. For fixed $u$ there are
$2^{h-\operatorname{wt}(u)}$ choices of $v$ avoiding its data support.
The probability of avoiding its old auxiliary support is
$2^{-\operatorname{wt}(uA)}$. Each new auxiliary misses the pair with
probability $3/4$ since the messages are independent. Thus
$$
 \mathbb E B=P(G)(3/4)^r=Q(G)T(k,N)/3 .
$$
In $P(G')$ of the completed matrix, old messages contribute
$2(3/4)^rP(G)$ in expectation. For $(v,1)$ the systematic weight is
$1+\operatorname{wt}(v)$ and the $N-k$ other bits are independent fair
bits for each fixed $v$. Summing gives
$$
 \mathbb E P(G')=2(3/4)^rP(G)+3^h(3/4)^{N-k},
 \qquad
 \mathbb E Q(G')=\tfrac23Q(G)+\tfrac13.
$$
It follows that $\mathbb E(B+Q(G')/2)<1/6+5/6=1$.

This estimate gives a rule that selects primes directly. At any length
$m$ after adding the data vertex, let $G_m$ be the partial matrix and
$B_m$ its current number of disjoint pairs. Use the score
$$
 \Phi_m=(3/4)^{N-m} B_m+\tfrac12 Q(G_m).
$$
This is the conditional expectation of the final score. Each remaining
uniform column multiplies the expected number of surviving pairs and
the expected weight sum by $3/4$, cancelling the same factor in $T$
for the normalized sum.

1. In increasing order take the first fresh data prime in $\mathcal P_1$
   with zero edges to the old data and $\Phi_{n+1}<1$. Such a pattern
   exists by the strict expectation bound.
2. Scan fresh auxiliary primes in $\mathcal P_1$ in increasing order
   starting at the smallest, continuing the scan after each acceptance.
   Accept a prime when its column of $c(3pr)/2\bmod2$ on the data
   makes $\Phi_{m+1}\le\Phi_m$. At least one such column exists by
   averaging.
3. Stop as soon as $B_m=0$. At length $N$ the inequality $\Phi_N<1$
   forces the integer $B_N$ to vanish, so the procedure stops by then.
   At the stopping time $Q(G_m)<2$.

Each admissible pattern occurs at infinitely many primes by the arithmetic
graph theorem, so every scan terminates. The old induced graph is unchanged
and supports every previous reading. This completes the induction.
$\square$

For strong blocking **sets**, remove zero and repeated columns at each
stage, keeping the basis first and otherwise the earliest representative.
Retain the full matrix internally for the induction. Previously kept
columns have distinct nonzero old prefixes. New basis columns have zero
old prefix and a duplicate among old columns could not have had earlier
priority. Thus the retained prime sets also grow by inclusion.

The rate is the classical probabilistic rate for separate dimensions,
as in [Alon, Bishnoi, Das and Neri, Theorem 2.11](https://arxiv.org/pdf/2305.15297#page=5).
The extra requirement here is compatibility of the matrices and the
actual arithmetic readings as the dimension grows.

## 5. Reproduction and limits

Run from the repository root with assertions enabled. The checks use
GCC 13.3.0, Python 3.12.3, PARI/GP 2.15.4 and SageMath 10.9.

~~~sh
mkdir -p .scratch/binary10
g++ -std=c++17 -O3 -Wall -Wextra research/combinatorics/replay/check_binary_ten.cpp -o .scratch/binary10/radius-ten
.scratch/binary10/radius-ten
python3 research/combinatorics/replay/check_theta_ten.py
sage -python research/combinatorics/replay/check_theta_ten.py --grow 12 --primes
~~~

The C++ run prints Section 2's counts and exits unsuccessfully on any
unexcluded pair and coset. The Python check uses the displayed matrices
and lists. With `--grow 12` it applies the prime rule, adding data prime
19037 and auxiliary primes

~~~text
101 113 181 193 233 293 313 373 557 601 653 857 1049 1061
~~~

It stops at 51 primes, below the cap 63. Candidate columns use the
[cubic reading of the same graph](../arithmetic/HECKE_RADO_VALUES.md)
via the [PARI routines](../arithmetic/hecke-slice-profiles/replay/check_selmer_line.py).
The local quadratic characters at the degree-one and degree-two primes
agree because the class has square norm. With `--primes` the
[direct lattice counter](replay/check_code_theta.py) checks all required
fixed edges through dimension 11, or through 12 if growing that far.
The cumulative counts are 235, 330 and 534, with largest index
9,763,525,227. The three binary checks verify 1,024, 2,048 and 4,096
supports by linear algebra. The full products with the moving prime
use the arithmetic graph theorem.

Larger `--grow H` runs continue the recurrence with the cubic reading.
For example dimension 13 reaches length 56. Direct lattice checks and
the separate all-pairs and hyperplane tests stop at dimension 12.
The general conclusion uses the induction. These are internal checks,
without formal verification or external review.
