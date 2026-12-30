# Deterministic minimal codes from prime columns

There are two deterministic choices in the
[Selmer graph at 431](../arithmetic/HECKE_RADO_VALUES.md#why-half-of-all-primes-work).
We can fix the first row primes and choose columns by the pairs they
cover. Alternatively, we can keep **all** the first column primes
and choose rows by conditional expectations. Both constructions
attain limiting rate
$$
          L/2=0.207518\ldots,\qquad L=\log_2(4/3).
$$
They take exponential time. They select primes separately at each
size. There is no prescribed target matrix and no need to assume ERH.

For $a\in\{1,3\}$ write $\mathcal P_a$ for the primes $p\equiv a\bmod4$
with $(p/431)=-1$. The entries are $G_{ij}=A_{p_iq_j}$ with distinct
row primes in $\mathcal P_1$ and distinct column primes in $\mathcal P_3$.
The [coefficient formula](THETA_GRAPH.md#reading-the-full-graph)
also gives $A_{pq}=c(pq)/2\bmod 2$ for the level-1724 form. This
interpretation uses the ordinary comparison at 431.

The rate is the classical probabilistic one in
[Alon, Bishnoi, Das and Neri, Theorem 2.11](https://arxiv.org/pdf/2305.15297#page=5).
For unrestricted columns the [one-column bound](BINARY_ONE_COLUMN.md)
saves a logarithmic term. The [random prefix theorem](THETA_PRIME_CODES.md)
gives almost-sure limits on a single infinite matrix. Here we give
algorithms with finite length guarantees, including an explicit
[dimension-eleven example](#a-small-prime-pool-in-dimension-eleven).

## A prime pool of small bias

Fix the first $s$ primes of one family and sample a prime uniformly
in the other family in $(X,2X]$. Let $Y$ be its vector of $s$ edge bits.
For a nonempty parity on $\ell$ entries, its bias is
$|\mathbb E(-1)^{\sum_{j\in S}Y_j}|$, where $|S|=\ell$.

At fixed $s$ all biases tend to zero. Indeed use
[the parity field with $i$ adjoined](THETA_INTERVALS.md#a-single-parity-field),
where $i^2=-1$. It is Galois of degree 48. Over residual transpositions
with the specified action on $i$, the two parity signs occupy equal
fractions of the group. By [Chebotarev density, Theorem 3.1](../arithmetic/sources/lenstra-chebotarev-density-notes.pdf#page=3)
and the prime number theorem the signed count in the interval is
$o(X/\log X)$ and the number of candidates is asymptotic to
$X/(4\log X)$. The latter uses just the fixed residual field with
$i$ adjoined. At fixed size we can thus find suitable prime pools
by doubling and exact tests using only classical density.

For quantitative bounds use two more recent results.
[Cureton and Thorner, Theorem 1.1](https://hexagonmath.org/pdf/2610.00200v2#page=3)
give nonvanishing off the pole for the Dedekind zeta function of
every number field in $\Re z>31/32$. This gives the hypothesis with
$\delta=1/32$ of
[Frei, Sofos and Widmer, Theorem 1.1](https://arxiv.org/pdf/2610.18491v2#page=2).
For a Galois field over $\mathbb Q$ of degree $a$, absolute
discriminant $\Delta$ and conjugacy class of fraction $\rho$, the
latter bounds the error from $\rho\operatorname{Li}(x)$ for unramified
primes through $x>2$ by
$$
              O(\rho x^{31/32}(32\log\Delta+a\log x)).
$$
The largest fixed prime is $O(s\log s)$, again by the fixed-field
count. For $X=s^{33}$ or $s^{65}$ and large $s$, the parity fields
have $\log\Delta=O(\ell\log s)$ by their discriminant formula.
The sample avoids all ramified primes. Summing errors with the class
fractions at both endpoints, then dividing by the candidate count, gives
$$
                   O(\ell X^{-1/32}\log^2 s)                         \tag{1}
$$
for the bias, uniformly in the subset. Symmetry of $A$ allows either
choice of the fixed side. The two quantitative theorems are imported,
with no local verification of their proofs.

For polynomially bounded primes, trial division suffices to find
the primes. The entry calculation also costs polynomial time in $s$,
even by enumerating the [fixed positive definite ternary lattices](CODE_THETA.md#the-form-and-the-uniform-identity)
through the largest norm $p_i q_j$. The coordinates needed are
$O(\sqrt{p_i q_j})$. These polynomial bounds have large exponents.

## Choosing the columns

**Theorem (Greedy prime columns).**
For every $k\ge8$, the first $k$ primes in $\mathcal P_1$ give rows
of a deterministically constructible minimal code of dimension $k$
and length at most
$$
                     \left\lceil(2k-1)/L\right\rceil-2.
$$
For all sufficiently large $k$, the column primes can be chosen
at most $2k^{65}$ and the algorithm takes $2^k\operatorname{poly}(k)$
bit operations. The guaranteed ratio of minimum distance to the length bound tends
to the lower
root of $D_{1/2}(x)=L/2$, where
$D_p(x)=x\log_2(x/p)+(1-x)\log_2((1-x)/(1-p))$ by continuity at the endpoints.

Put $m=\lceil(2k-1)/L\rceil-3$,
$\epsilon=1/(100k)$, $p=(1-\epsilon)/2$ and $r=3(1+\epsilon)/4$.
Find a candidate pool in $(X,2X]$ by starting at $X=k^{65}$ and
doubling until its size is at least $4(m+1)/\epsilon$ and all
nonempty parities have bias at most $\epsilon/2$. This terminates
by density. By (1) with $s=k$ the first interval works for all
sufficiently large $k$, since $k^{-33/32}\log^2 k=o(1/k)$.
After removing at most $m$ primes the biases are at most $\epsilon$
by the triangle inequality.

Write $F_{j,p}(d)=\Pr(\operatorname{Bin}(j,p)<d)$. Take the largest
integer $d$ with $2^k F_{m,p}(d)\le1/k$. We have $4k-5\le m\le5k$,
so $2^k(1-p)^m\le 2^{5-3k}e^{1/20}<1/k$ and $d\ge1$.
These binomial tests are rational, and the length ceiling can be
computed by comparing integer powers. The distance limit follows
from the [binomial estimates (3)](THETA_PRIME_CODES.md#lower-bounds-on-both-minima)
since $k/m\to L/2$ and the point probabilities at $p$ differ from
those at $1/2$ by bounded factors $(1\pm\epsilon)^m$.

After $i$ choices let $A_i$ count unordered pairs of distinct nonzero
messages whose current words are disjoint, including pairs with a
zero word. Write $w_i(u)$ for the current weight of the word of $u$.
Choose the unused prime giving the least next score, breaking ties
by the smaller prime, for the score
$$
           r^{m-i}A_i + 3\sum_{u\ne0} F_{m-i,p}(d-w_i(u)).           \tag{2}
$$
On a uniform remaining prime every nonzero message gets a one with
probability at least $p$. For a distinct nonzero pair $u,v$, expand
the indicator of two ones as
$(1-\chi_u-\chi_v+\chi_{u+v})/4$ with $\chi_u(g)=(-1)^{u\cdot g}$.
Thus the probability of missing the pair is at most $r$.
The binomial recursion and linearity of expectation show the average
next score is at most (2). The initial score is below
$$
                 (4/3)^3 e^{1/20}+3/8 <3,
$$
since $A_0<2^{2k-1}$. After $m$ choices the score is integral.
Every nonzero word has weight at least $d$ and at most two pairs
remain uncovered.

One last prime suffices. Prescribe a one on all endpoints of the
remaining pairs. An inconsistent system would have an odd relation.
With at most four nonzero endpoints it would have to involve three
distinct messages, including a complete pair $a,b$ and their sum.
The partner of $a+b$ would be disjoint from both $a$ and $b$, since
their supports are disjoint and their words nonzero. This forces
more than two pairs. Thus the system is consistent. At rank $j\le4$
the fraction of remaining primes satisfying it is at least
$2^{-j}(1-(2^j-1)\epsilon)>0$ by expanding the indicators on a
basis. Take the least such prime if any pair remains. Intersecting
nonzero words give minimality by the
[binary criterion](BINARY_ELEVEN.md#the-length-obstruction).

### Counting all gains at once

Here is how to evaluate (2) within the claimed time. Given the
current list, for $u\ne0$ split its columns into $U_1(u),U_0(u)$ by
their dot product with $u$. Put
$$
 \begin{aligned}
 a_u &= 2^{k-\operatorname{rank} U_1(u)}-1-\mathbf1_{U_1(u)=\varnothing},\\
 b_u &= 2^{k-\operatorname{rank} U_0(u)}-2.
 \end{aligned}
$$
The first counts disjoint partners. They annihilate $U_1(u)$ and
we remove zero and, when necessary, $u$ itself. The second counts
ordered disjoint pairs with sum $u$. Their first message annihilates
$U_0(u)$ and must differ from zero and $u$. Thus $\sum a_u=2A_i$.
The indicator expansion above shows that the number of unordered
pairs newly hit by column $g$ is
$$
             \frac18\left(2A_i+\sum_{u\ne0}(b_u-2a_u)\chi_u(g)\right).
$$
This takes one Walsh transform for all $g$. A second transform deals with the
weight term. With $j=m-i-1$, increasing the weight of $u$ by one
saves $3\Pr(\operatorname{Bin}(j,p)=d-w_i(u)-1)$ in the next score.
Sum these savings against $(1-\chi_u(g))/2$. All integers and common denominators
have polynomial bit length. Even testing all initial biases directly takes only
$2^k\operatorname{poly}(k)$ operations when the first interval works.

### A small prime pool in dimension eleven

For a finite test take the first 11 row primes and try the first
$11^3$ column candidates before using the general pool construction.
Here $m=48$ and $d=11$. Minimize (2), take the least prime in a tie
and stop once distance and intersection both hold. The result is a
minimal $[37,11,11]$ code, with minimum intersection one. The column masks in selection order, low bit for
the first row, are

~~~text
918 121 1809 1360 411 1978 1363 573 1599 1236 562 942 1484
1939 1537 923 1480 446 605 1304 1835 1493 1164 1058 2030 1346
354 858 667 175 1453 1185 1601 319 999 203 927
~~~

This smaller pool has no assumed uniformity. The result is a direct
check and leaves the [shortest length question](BINARY_ELEVEN.md)
open. The [checker](replay/check_theta_greedy.py) enumerates eligible
primes through 60,000, stopping the two lists at 11 and 1,331. It
compares both directions of the [local edge test](../arithmetic/hecke-slice-profiles/replay/check_selmer_line.py)
and uses the two transforms above. It checks that (2) never increases
using integer numerators with denominator $(400k)^{m-i}$, and
checks the 37 gains against the first hits observed directly on all
2,094,081 pairs of distinct nonzero messages.
Run from the root with Python 3.12.3 and PARI/GP 2.15.4.

~~~sh
python3 research/combinatorics/replay/check_theta_greedy.py
~~~

## Keeping every column in the prime prefix

We can instead fix the first $n$ primes in $\mathcal P_3$ as the
columns. The cost is a larger deterministic search over rows. This
also gives a linear intersection guarantee at any smaller positive
limiting rate. The algorithm chooses a separate matrix for each
$(k,n)$, with no assertion about nested choices.

Let $h=\lfloor\log_2 k\rfloor$, $L=\log_2(4/3)$ and take
$$
 n\ge n_0(k)=\left\lceil
       \frac{2k-1-\log_2(1-1/h)}{L}\right\rceil,\qquad
 F_p(b)=\Pr(\operatorname{Bin}(n,p)< b).
$$
Define $d$ and $b$ as the largest integers in $[1,n]$ satisfying,
respectively,
$$
 2^k F_{1/2}(d)\le 1/k,\qquad
 2^{2k-1} F_{1/4}(b)\le 1-1/h.                              \tag{3}
$$
These are exact rational tests, including the test for the least
$n$ allowing $b=1$.

**Theorem (Fixed prime columns).** For all sufficiently large $k$ and $n_0(k)\le n=O(k)$,
one can deterministically select distinct
$p_i\in\mathcal P_1\cap(n^{33},2n^{33}]$ giving dimension $k$,
minimum distance at least $d$ and intersection at least $b$ for
every two distinct nonzero words. The selection takes
$4^n\operatorname{poly}(n)$ bit operations.
If $k/n\to R>0$, then $d/n$ and $b/n$ tend to the lower solutions
of $D_{1/2}(x)=R$ and $D_{1/4}(x)=2R$ respectively by
[the binomial bounds (3)](THETA_PRIME_CODES.md#lower-bounds-on-both-minima).
Already at $n=n_0(k)$ the code is minimal,
since $b\ge1$. Below limiting rate $L/2$, the guaranteed
intersection grows linearly.

For a uniform candidate row $Y$ in this interval, (1) with $s=n$
bounds the bias of every parity on $\ell\ge1$ coordinates by
$$
                      (\ell/n)n^{-1/64}                              \tag{4}
$$
eventually, since $n^{-33/32}\log^2 n=o(n^{-1-1/64})$.

### A score with expectation below one

Draw the $k$ rows independently with replacement. Let
$T=\lceil 256 n/\lfloor\log_2 n\rfloor\rceil$ and
$\eta=1/\lceil(\lceil\log_2 n\rceil)^{1/8}\rceil$.
Call a nonzero message sparse when its weight is at most $2T$,
and balanced when the weight of its **word** differs from $n/2$
by at most $\eta n$. Use the nonnegative integer score given by
the sum of the following counts.

1. Sparse messages that are not balanced.
2. Nonzero messages of weight above $2T$ whose word has weight below $d$.
3. Unordered pairs $u,v$ of distinct nonzero messages with word
   intersection below $b$, counted only when every sparse member of
   $u,v,u+v$ is balanced.

With score zero, every sparse word has weight at least $d$ for
large $n$ by (3) and $k/n$ bounded below. Thus the rank is $k$
and all desired conditions hold.

The expected first count is $o(1/h)$. For a given message of
weight $s\le2T$ let $W$ be the sum of the $n$ signs of its word.
Expand $W^{4s}$. Terms with all column multiplicities even are
covered by pairings, hence number at most $(4s)^{2s}n^{2s}$.
Every other term has an odd support of size at most $4s$, to
which (4) applies independently on $s$ rows. Thus
$$
 \mathbb E(W/n)^{4s}\le (4s/n)^{2s}+((4s/n)n^{-1/64})^s.
$$
Multiply by $(2\eta)^{-4s}\binom ks$ and use $\binom ks\le(en/s)^s$.
The sum of the second terms is $O(\eta^{-4}n^{-1/64})$.
For the first terms the bound is $(C\eta^{-4}s/n)^s$.
Through $s\le\sqrt n$ sum geometrically with ratio
$C\eta^{-4}/\sqrt n$. Above $\sqrt n$ the base is eventually at
most $1/2$ since $\eta^{-4}T/n=o(1)$.

For one or two messages whose nonzero combinations all have
weight at least $T$, their words are uniform up to relative error
$2^{-2n}$ on every event. A nontrivial Walsh character tests a
nonzero combination at some coordinate, so at least $T$ different
rows have a nonempty parity. Independence and (4) bound the
character mean by $n^{-T/64}\le 2^{-4n}$. Walsh inversion adds
at most $2^{2n}$ such errors relative to a uniform atom.
Thus the expected second count is at most $(1+2^{-2n})/k$.
Pairs satisfying this combination condition contribute at most
$(1+2^{-2n})(1-1/h)$ by (3).

In a remaining pair some member $w$ of the triple has weight
below $T$. When all three are sparse and balanced, the intersection
is at least $(1/4-3\eta/2)n$ by adding the two weights and
subtracting the third, then dividing by two. This exceeds $b$
eventually. Otherwise, for a counted pair we can take a member
$z$ of weight above $2T$. Condition on just the rows in $w$.
More than $T$ rows of $z$ remain independent, so its word still
has the uniform estimate, up to translation. To obtain two ones
at a position prescribes one bit each for the words of $w,z$.
By balance at least $(1/2-\eta)n$ positions have the prescribed
first bit. For $0<t\le1$ the probability of being counted is at most
$$
 (1+2^{-2n})t^{-(b-1)}((1+t)/2)^{(1/2-\eta)n}
 \le(1+2^{-2n})2^{\eta n} t^{-(b-1)}((3+t)/4)^n .
$$
Here $\sqrt{(1+t)/2}\le(3+t)/4$. The infimum of the last two
factors $t^{-(b-1)}((3+t)/4)^n$ is at most $2^{-2k+O(\log n)}$
by (3). Indeed, for $y=(b-1)/n<1/4$ this infimum is
$2^{-nD_{1/4}(y)}$. The mass at $b-1$ is at least this quantity
divided by $n+1$, by changing the binomial parameter from $y$
to $1/4$ at a mode. There are only $2^{k+o(n)}$ such pairs, by
choosing $w$ of weight below $T=o(n)$ and one other message.
Their contribution is exponentially small. This proves that the
expected score is strictly below one.

### Exact selection

Fix the rows successively. Take the least candidate prime for
which the conditional expected score does not increase. Such a
choice exists by averaging. At the end the score is zero. Full
rank excludes repeated row primes.

To evaluate the conditional expectation exactly, let $N$ be the
number of candidates. For each unfixed row try every candidate
once. For each fixed row use only its prescribed value, with
multiplicity $N$. Start a table at the all-zero state with count
one. At row $i$, branch over the row value $Y$ with these
multiplicities and the four choices $(a,c)$ of message bits.
The state consists of two partial words and three integer counts.
Add $aY,cY$ to the partial words over the binary field, and add
$a,c,a\mathbin{\mathrm{XOR}}c$ to the three counts. Combine
equal states by adding their multiplicities.

After $k$ steps the counts are the weights of $u,v,u+v$. For the
first two parts of the score take states with positive message weight
for $u$ and zero message weight for $v$. For the third take all three
counts positive and divide that sum by two.
The common denominator is $N^k$. This counts every ordered message
pair and every allowed completion with its exact multiplicity.
There are at most $4^n(k+1)^3$ states with $O(k\log(4N))$-bit
entries. The number of trials, primes and transitions per state
is polynomial in $n$. Prime enumeration and
entry evaluation have the polynomial bounds given after (1).

Without the quantitative input, start above the largest column prime
and double $X$ until there are candidates in $(X,2X]$ and the exact
initial expected score is below one. At fixed $n$, density gives (4)
eventually for the finitely many parities. The same proof gives
termination for sufficiently large $k$ without a bound on prime size
or time.
