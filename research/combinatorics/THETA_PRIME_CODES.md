# Distance and intersection from consecutive columns of the 431 graph

Take the first $n$ primes in one residue family as the columns of a
binary generator. Choose one prime per row in successive disjoint
intervals without testing any matrix entries. At positive rate the
relative minimum distance and the smallest relative intersection of
two nonzero words have explicit limits, almost surely along one
infinite matrix.

For $a\in\{1,3\}$ write $\mathcal P_a$ for the primes $p\equiv a\bmod4$ with
Legendre symbol $(p/431)=-1$. Use the symmetric
[Selmer graph at 431](../arithmetic/HECKE_RADO_VALUES.md#why-half-of-all-primes-work)
with entries $A_{pq}$. For $p\in\mathcal P_1$ and $q\in\mathcal P_3$
the [pair formula](THETA_GRAPH.md#reading-the-full-graph) also gives
$A_{pq}=c(pq)/2\bmod2$ for the level-1724 form. The estimates below
use the graph directly. Its coefficient interpretation additionally
uses the ordinary comparison at 431.

## Prefix theorem

Let $q_j$ be the $j$-th prime in $\mathcal P_3$. Independently choose
$p_i$ uniformly from
$$
 \mathcal P_1\cap(i^7,(i+1)^7]
$$
for all $i\ge i_0$. Take $i_0$ sufficiently large and fix any
$i_0-1$ distinct earlier row primes in $\mathcal P_1$ below $i_0^7$.
The estimates below ensure these choices exist. Put
$G_{k,n}=(A_{p_iq_j})_{1\le i\le k,\,1\le j\le n}$.
For $k\ge 2$ let $d$ denote the minimum weight of $uG_{k,n}$ for $u\ne0$, and $I$
the minimum size of the support intersection of $uG_{k,n}$ and
$vG_{k,n}$ for distinct nonzero messages $u,v$. These definitions
apply even before checking rank. Write
$$
 D_p(x)=x\log_2(x/p)+(1-x)\log_2((1-x)/(1-p)),\qquad
 R_*=\tfrac12\log_2(4/3),
$$
with $0\log_2 0=0$.

**Theorem (Distance and intersection limits).**
With probability one, for every sequence $k=k(n)$
with $k/n\to R\in(0,1)$, the matrices eventually have rank $k$ and
$$
 \frac d n\longrightarrow\delta,\qquad
 \frac I n\longrightarrow\iota,\qquad
 D_{1/2}(\delta)=R,\qquad D_{1/4}(\iota)=\min(2R,2R_*).
$$
Take the solutions in $[0,1/2]$ and $[0,1/4]$ respectively. For
$R<R_*$ the codes are eventually minimal. For $R>R_*$ eventually
$I=0$. At equality the assertion about $I$ is only $I=o(n)$.

In the first regime one can delete any fewer than $I$ columns and
retain rank and minimality. Indeed $I\le d$ and all pairs still
intersect. Over the binary field a disjoint pair gives a proper
support containment by adding its words, and adding the smaller word
to the larger in a proper containment gives a disjoint pair.

The rate $R_*$ is the classical probabilistic bound for binary
strong blocking sets, as in [Alon, Bishnoi, Das and Neri, Theorem
2.11](https://arxiv.org/pdf/2305.15297#page=5).
[Guruswami and Mosheiff, Definition 2.1 and Theorem 1](https://arxiv.org/pdf/2109.11725#page=6)
transfer avoidance of local, coordinate-symmetric obstructions below
their random linear code thresholds to independent uniform samples of
coordinates of a low-bias linear code. Here the coordinates are fixed
in order. We sample generator rows from different prime intervals and
prove both directions of the two thresholds. The argument gives no
optimality bound for arbitrary minimal codes or finite guarantee at a
specified dimension.

## The first primes in both directions

There is also a deterministic conclusion. Take the first $k$ primes
in $\mathcal P_1$ and the first $n$ primes in $\mathcal P_3$. For
$2\le k=o(\sqrt n/\log^{3/2}n)$,
$$
 d=n/2+O(k\sqrt n\log^{3/2}n),\qquad
 I=n/4+O(k\sqrt n\log^{3/2}n).
$$
Indeed the first application of (1) below bounds every nonzero
weight, and twice a pair intersection is the sum of the two weights
minus the weight of the sum. This proves eventual full rank and
minimality for these deterministic prefixes. Their rate tends to zero.

For $k=11$ the first row primes are
$13,17,37,73,89,101,113,137,181,193,233$. The first prefix with
full rank and all pairs intersecting ends at $q_{52}=1319$. Its
minimum distance is 15. Through $q_{64}=1567$ the distance is 18 and
the smallest intersection is two. The prefix uses every column,
including repetitions. This example does not reduce the
[shortest known length](BINARY_ELEVEN.md).

The [finite check](replay/check_theta_prime_codes.py) generates the
primes by enumerating primes to 3000 and filtering by the two residue conditions.
It uses the [cubic representatives](../arithmetic/hecke-slice-profiles/replay/check_selmer_line.py)
and the [local edge formula](../arithmetic/HECKE_RADO_VALUES.md#why-half-of-all-primes-work).
For a vertex with class representative $z=pw$ of norm $p^4$ the
factor $(13-6y)^{b_2(z)}$ clears the second dyadic sign bit, where
$y^3-y-8=0$ and the second root is $13\bmod32$. The checker compares
both local components and both directions at all 704 edges. It tests
all 2,047 nonzero messages and takes the maximum of the first shared
positions over their 2,094,081 unordered pairs. Before that prefix
some pair misses, and at that prefix every message is nonzero.
Replay from the repository root with Python 3.12.3 and PARI/GP 2.15.4.

~~~sh
python3 research/combinatorics/replay/check_theta_prime_codes.py
~~~

## Two uses of the same character sum

All unmarked logs are natural. Use
[the uniform parity estimate (4), (6)](THETA_INTERVALS.md#uniform-counts-and-a-common-interval)
with modulus four, including its imported Dedekind ERH input to
Grenié–Molteni, Corollary 1.2. For $n\ge2$, $a\in\{1,3\}$, nonempty
$S\subset\mathcal P_{4-a}$ with $\max S\le (n+1)^8$, and
$2\le x\le(n+1)^8$, it gives
$$
 \left|\sum_{\substack{p\in\mathcal P_a\\p\le x}}
       (-1)^{\sum_{q\in S}A_{pq}}\right|
   \ll |S|\sqrt x\log n.                                      \tag{1}
$$
In fact the dyadic bound on $(z,2z]$ is
$O(\sqrt z(\log(2z)+1+\sum_{q\in S}\log q))$. Sum geometrically
down to the bounded initial interval. For the empty set the count
is $\tfrac14\int_2^x du/\log u+O(\sqrt x\log(2x))$. Thus
$q_n\asymp n\log n$, and each row interval has
$\gg i^6/\log i$ candidates for large $i$.

Work with the first $n$ rows and columns. For any sum of $s\ge1$
rows, (1) summed over the columns bounds its weight discrepancy
from $n/2$ by $O(s\sqrt n\log^{3/2}n)$. This is $o(n)$ uniformly if
$s\le L=\sqrt n/\log^2 n$, even for deterministic row choices.

In the other direction, the sign of a parity of $\ell\ge1$ columns
on row $i>h=\sqrt n/\log^3 n$ has expectation in absolute value
$$
 \ll \frac{\ell\, i^{7/2}\log n}{i^6/\log i}
 \ll \ell n^{-5/4}\log^{19/2}n
 \le (\ell/n)n^{-1/5}                                          \tag{2}
$$
for sufficiently large $n$, absorbing the constants in the final
inequality. Apply (1) at both endpoints. Symmetry of $A$ is what
allows both estimates.

## Sums of rows

Put $T=\lceil 32n/\log_2 n\rceil$. We need two consequences.

**Sparse messages.** Almost surely every sum of $1$ to $2T$ rows
has weight $n/2+o(n)$ uniformly. For $L<s\le2T$ fix $s$ rows and
let $W$ be the sum of the $n$ signs of their binary sum. Expand
$W^{4s}$. Tuples of column indices with all multiplicities even
are covered by pairings, hence number at most $(4s)^{2s}n^{2s}$.
In every other tuple the columns of odd multiplicity form a test
of size between $1$ and $4s$. Independence across rows and (2) give
$$
 \mathbb E(W/n)^{4s}\le (4s/n)^{2s}
             +\big((4s/n)n^{-1/5}\big)^{s-h}.
$$
For fixed $\eta>0$, multiply by $\eta^{-4s}\binom ns$ to bound
the probability of any $|W|>\eta n$ at this $s$. The result is
at most
$$
 (C_\eta s/n)^s+(C_\eta n^{-1/5})^s.
$$
Indeed $\binom ns\le(en/s)^s$ and the cost of the missing $h$
factors is at most $\exp(O(h\log n))=\exp(O(s))$. These bounds
summed over $s$ are summable in $n$ since $T=o(n)$ and $L$ grows
faster than $\log n$. Use the deterministic bound for $s\le L$,
then take $\eta\downarrow0$ through a sequence.

**Dense combinations.** Let $r\le4$ linearly independent messages have every
nonzero binary combination of weight at least $T$. The joint law of
their $r$ words agrees with $rn$ independent fair bits up to a
multiplicative $1+O(2^{-2n})$ on every event. For any nontrivial
Walsh character of the $r$ words, some column tests a nonzero
combination of the messages. At least $T$ different rows therefore
carry a nonempty parity test. By (2) and independence, the character
mean has absolute value at most
$n^{-(T-h)/5}\le2^{-6n}$ eventually. Walsh inversion adds at most
$2^{4n}$ such errors relative to a uniform atom. The same proof
applies after conditioning on any fixed subset of rows if the
restricted messages on the remaining rows still meet the weight
condition. The fixed contribution just translates the words.

## Lower bounds on both minima

Take $k=\lfloor Rn\rfloor$ at first. For $0\le x<p$ the binomial
lower tail $F_p(x)=\Pr(\operatorname{Bin}(n,p)\le xn)$ satisfies
$$
 2^{-nD_p(x)-O(\log n)}\le F_p(x)
 \le \inf_{0<t\le1}t^{-xn}(1-p+pt)^n=2^{-nD_p(x)}.             \tag{3}
$$
The upper bound follows by taking moments of $t$ to the binomial
power. For the lower bound retain the mass at $m=\lfloor xn\rfloor$.
Its mass at parameter $m/n$ is maximal among the $n+1$ terms,
hence at least $1/(n+1)$, and changing the parameter to $p$
multiplies it by $2^{-nD_p(m/n)}$.

For $D_{1/2}(x)>R$ on the lower branch, sparse messages eventually
have weight above $xn$. For all others (3) and the dense estimate
give a summable failure probability after multiplying by $2^k$.

Suppose $0\le x<1/4$ and $D_{1/4}(x)>2R$. For a pair $u,v$, if
all three of $u,v,u+v$ have weight at least $T$, the dense estimate
and (3) apply with $p=1/4$. If all three have weight at most $2T$,
their word weights give intersection $n/4+o(n)$ by the identity
$2|\operatorname{supp}a\cap\operatorname{supp}b|
=\operatorname{wt}a+\operatorname{wt}b-\operatorname{wt}(a+b)$.

For each remaining pair there is a message $w$ of
weight below $T$ and one $z$ of weight above $2T$ in the triple.
Condition only on the rows indexed by the support of $w$.
The word of $z$ is still uniform to the stated relative error since
more than $T$ of its rows remain. The event that both original bits
equal one at a column prescribes one bit each for the words of $w$
and $z$, by invertibility. Provided the word of $w$ has weight
within $\eta n$ of $n/2$, there are at least $(1/2-\eta)n$ positions
with the prescribed first bit. Thus the conditional probability of
intersection at most $xn$ is at most
$$
 (1+O(2^{-2n}))\,t^{-xn}((1+t)/2)^{(1/2-\eta)n}
 \le (1+O(2^{-2n}))\,2^{\eta n} t^{-xn}((3+t)/4)^n
$$
for $0<t\le1$, by the arithmetic-geometric mean inequality. Take
the infimum and fix $\eta>0$ smaller than $D_{1/4}(x)-2R$.
The exceptional sparse weights were already controlled. The other
probabilities remain summable even after counting $2^{2k}$ pairs.

## Matching upper bounds

We may restrict the messages to a subspace of dimension $b=k-o(n)$
whose nonzero elements have weight at least $T$. There are
$2^{o(n)}$ lighter messages by $\binom ns\le(en/s)^s$, so the kernel
of $o(n)$ independent uniform parity tests can avoid all nonzero
ones by a union bound. Now the dense estimate applies to a basis
of any span of at most four messages from the subspace.

If $D_{1/2}(x)<R$ and $0\le x<1/2$, count nonzero messages of word
weight at most $xn$ in this subspace. By (3) the expected count
grows exponentially, and distinct tests have joint probability
$(1+O(2^{-2n}))F_{1/2}(x)^2$. Dividing the variance by the squared
mean gives an exponentially small bound for the probability of zero.

If $D=D_{1/4}(x)<2R$ and $0\le x<1/4$, count unordered pairs of
distinct nonzero messages with intersection at most $xn$. The
mean is $\asymp 2^{2b} F_{1/4}(x)$, again exponentially large.
Two pairs spanning four dimensions have joint probability
$(1+O(2^{-2n}))F_{1/4}(x)^2$. Those spanning two dimensions number
$O(2^{2b})$ and cost at most the single probability each.

For the $O(2^{3b})$ cases of rank three, first replace the three
words of a fixed message basis by independent uniform bit strings.
In one column the two intersection indicators $X,Y$ have means $1/4$ and simultaneous
success probability at most $1/8$, since simultaneous success fixes
all three bits if consistent. For $0\le s\le1$,
$$
 \mathbb E s^{3(X+Y)}\le (5+2s^3+s^6)/8
 \le ((3+s^4)/4)^{3/2}.
$$
The difference $(3+s^4)^3-(5+2s^3+s^6)^2$ factors as
$(1-s)^3(2+6s+12s^2-3s^4+3s^5+4s^6)\ge0$.
Both counts at most $xn$ force their sum at most $2xn$.
Multiply the moment bound over the columns, divide by $s^{6xn}$
for $s>0$ and use (3) with $t=s^4$. This gives a joint bound
$2^{-3nD/2}$, up to the relative error for the actual words.
After division by the squared mean the rank-three contribution is
at most $2^{-b+nD/2+O(\log n)}$, exponentially small.
The rank-two contribution is of order at most the reciprocal mean.
Thus the zero-count probabilities are summable also for pairs,
including $x=0$ when $R>R_*$.

Summable failure probabilities imply almost sure eventual success
by bounding the union of all failures past each cutoff. Apply the
arguments for countably many rational $R,x$ and use continuity of
the lower branches. Both minima decrease weakly as $k$ increases,
so squeezing between rational rates yields all sequences in the
theorem on the same event. Since $\delta>0$, the ranks eventually
equal $k$. This proves the theorem.
