# One column repairs a linear number of disjoint pairs

Let $m(k,2)$ be the shortest length of a binary minimal linear code
of dimension $k$. Minimality means that the support of no nonzero word
properly contains that of another nonzero word. Equivalently,
any two nonzero words have intersecting supports. Disjoint words give
a containment on taking their sum, and a proper containment gives a
word disjoint from the smaller one by the same operation.

**Theorem (One additional column).** Put $L=\log_2(4/3)$. For every
integer $k\ge64$,
$$
 m(k,2)\ \le\ 1+n,\qquad
 n=\left\lceil\frac{2k-\log_2 k+1}{L}\right\rceil.                  \tag{1}
$$
In a uniform binary $k\times n$ matrix $G$, call an unordered pair
$\{u,v\}$ of distinct nonzero messages **bad** if $uG$ and $vG$ have
disjoint supports. With probability $1-e^{-\Omega(k)}$, $G$ has rank
$k$ and the list of all endpoints of bad pairs is linearly independent,
even counting repeated occurrences separately. The probability of this
joint event is positive for every $k\ge64$.

To see the implication for length, prescribe the value one on every
endpoint and extend linearly to a functional on $\mathbb F_2^k$.
Append its column to $G$. Both words in each bad pair now have a one
in the new position. All old intersections persist. In fact, a column
with the prescribed values exists exactly when every relation has even
weight, since then the sum of coefficients depends only on the vector
represented. Independence gives the stronger property that all values
can be assigned freely.

The saving over $(2k-1)/L$ in
[Alon, Bishnoi, Das and Neri, Theorem 2.11](https://arxiv.org/pdf/2305.15297#page=5)
is $\log_2 k/L-O(1)$. The limiting rate of this bound is still $L/2$.
[Saglam, §2 and Remark 3.2](https://arxiv.org/pdf/2612.08065#page=2)
uses odd circuits of short vectors to add a parity check.
[Yuan and Zhu, Lemmas 3.6–3.8](https://arxiv.org/pdf/2611.16447#page=8)
count minimal dependencies among projective messages whose images have
low weight, then pass to a hyperplane. Here each event involves two messages.
A minimal dependency among individual endpoints could leave their
partners uncontrolled. Taking a minimal family of *whole pairs* keeps
the space of relations small and forces each nonzero relation to use
every pair. The length bound is self-contained. No priority claim is made.

## Counting dependent families

For a fixed pair the two evaluations on a uniform column are independent
fair bits. The allowed patterns for a bad pair are $D=\{00,10,01\}$.
Write $X$ for the number of bad pairs and put
$$
 \mu=\tfrac12\,4^k(3/4)^n,\qquad
 \mathbb E X=\binom{2^k-1}{2}(3/4)^n,\qquad
 3k/16<\mu\le k/4.                                                   \tag{2}
$$
The last inequalities account for rounding in (1). We have
$2k\le n\le5k$ since $2/5<L<1/2$ and $k\ge64$. The chance of a nonzero
message in the kernel is at most $(2^k-1)2^{-n}<2^{-k}$.

Call a family of distinct pairs independent if its endpoint list is
independent. Consider an inclusion-minimal dependent family of $t$ pairs,
ordered and oriented as $(u_i,v_i)$ for counting. We have $t\ge2$.
Its relation space is
$$
 K=\ker\left((\mathbb F_2^2)^t\longrightarrow\mathbb F_2^k,\quad
 (a_i,b_i)_{i=1}^t\longmapsto\sum_i(a_i u_i+b_i v_i)\right).
$$
Projection to **each** block is injective on $K$. A nonzero relation
vanishing on that block would survive deletion of the pair. Thus
$d=\dim K$ is one or two and every nonzero member of $K$ has $t$
nonzero blocks.

For $d=1$ there are at most $3^t$ such spaces. For $d=2$ choose an
ordered basis of $K$. Its projections are ordered bases in each block,
giving at most $6^t$ possibilities. Set $B_1=3$ and $B_2=6$. For a
fixed $K$ exactly $2^{k(2t-d)}$ maps factor through the quotient by $K$.
We need only those with kernel exactly $K$. Each unordered family gives
$2^t t!$ distinct arrays, even if pairs share endpoints. Hence the number
of families is at most
$$
 \frac{B_d^t\,2^{k(2t-d)}}{2^t t!}.                                 \tag{3}
$$

For any such array the evaluations on a single uniform column are
uniform on $K^\perp$, by transposing the defining map. Let $Y$ be
uniform on $D^t$. The probability that the column misses all $t$ pairs
is
$$
 \frac{|D^t\cap K^\perp|}{2^{2t-d}}
 = (3/4)^t\sum_{a\in K}\mathbb E(-1)^{a\cdot Y}
 \ \le\ (3/4)^t\left(1+(2^d-1)3^{-t}\right).                       \tag{4}
$$
Indeed the character sum over $K$ is $2^d$ on $K^\perp$ and zero
elsewhere. On one block the three nonconstant character means are
$1/3,1/3,-1/3$. Since every nonzero $a\in K$ uses every block,
its character mean has magnitude $3^{-t}$.

There is one special case. When $t=d=2$, the two distinct pairs are
bases of the same plane. They have the form $\{u,v\},\{u,u+v\}$. If
both are bad, $uG=0$, since wherever $uG$ is one exactly one of $vG$
and $(u+v)G$ is one. This case is covered by the rank failure estimate.

By independence of the $n$ columns, (3) and (4) bound the expected
number of minimal dependent families of bad pairs of each type by
$$
 T_{t,d}=2^{-dk}\frac{(B_d\mu)^t}{t!}
          \left(1+(2^d-1)3^{-t}\right)^n.                           \tag{5}
$$
No conditioning on full rank is used in this estimate.

## Summing the probabilities

For small families the factor in parentheses in (5) matters. For
large families it is close to one, and we can truncate the sum because
a long minimal dependency contains a large independent family.

* For $t=2,d=1$ the bound is at most
  $\tfrac12 k^2(17/20)^k$, since $(10/9)^5/2<17/20$.
* For $t=3,4$ the two bases $(28/27)^5/2$ and $(10/9)^5/4$ are both
  below $5/8$. The four terms together cost at most $4(2k)^4(5/8)^k$.
* For $5\le t\le k/3$ use $B_d^t\le B_d^{k/3}$ and
  $\sum_{t\ge0}\mu^t/t!=e^\mu$. For each $d$ the sum of (5)
  is at most
  $$
  \left[
   \frac{(1+(2^d-1)/243)^5}{2^d}\, B_d^{1/3}e^{1/4}
  \right]^k < (19/20)^k.
  $$
  Both comparisons follow by raising to the twelfth power and using
  $e<11/4$.

If a minimal dependent family has more than $k/3$ pairs, some
$\lfloor k/3\rfloor$ of them form an independent family. Let $Z$ be the
sum of $3^{-|S|}$ over all independent families $S$ of bad pairs,
including the empty one. For each fixed independent family of size $j$
the joint probability is exactly $(3/4)^{nj}$, since its $2j$ evaluations
are independent on each column. There are at most $(4^k/2)^j/j!$ such
families. Thus
$$
 \mathbb E Z\le \sum_{j\ge0}\frac{(\mu/3)^j}{j!}=e^{\mu/3}.
$$
An independent family of size $\lfloor k/3\rfloor$ contributes, together
with its subsets, $(1+1/3)^{\lfloor k/3\rfloor}$. Markov's
inequality bounds the probability of this case by
$$
 e^{k/12}(3/4)^{\lfloor k/3\rfloor}
 \le \tfrac43\big[e^{1/12}(3/4)^{1/3}\big]^k
 < \tfrac43(99/100)^k.
$$
The last comparison again follows from $e<11/4$ after taking
twelfth powers.

Including rank failure, the total failure probability is at most
$$
 2^{-k}+\tfrac12 k^2(17/20)^k+4(2k)^4(5/8)^k
       +2(19/20)^k+\tfrac43(99/100)^k.                              \tag{6}
$$
At $k=64$ the five terms are respectively below $0.001$, $0.063$,
$0.001$, $0.076$ and $0.701$ by direct powering. Each decreases
thereafter, as seen by taking consecutive ratios. This proves (1)
and the exponential estimate. $\square$

How many pairs does the extra column repair? Distinct pair indicators
have zero covariance when their four endpoints are independent. For
the other pairs of indicators the sum of joint probabilities, counted
once each, is at most $T_{2,1}+T_{2,2}$, since each such two-pair family
is minimal. Here $T_{2,2}=18\mu^2 2^{-2k}(4/3)^n=9\mu$.
Consequently $\operatorname{Var}X\le\mathbb E X+2(T_{2,1}+9\mu)=O(k)$.
By (2) and Chebyshev's inequality, $X/\mathbb E X\to1$ in probability.
Thus a single column typically repairs $\Theta(k)$ disjoint pairs.

## Two consequences

**Corollary (Universal pools).** For every $h\ge64$, the number of
fixed primes needed in the [one-moving-prime model at 431](THETA_UNIVERSAL_POOLS.md#3-exact-pool-size)
satisfies
$$
 N(h)\le 1+\left\lceil\frac{2h-\log_2 h+1}{L}\right\rceil.
$$
Indeed the minimum pool theorem gives $N(h)=m(h,2)$ and allows at most
$2h$ factors per index including the moving prime. The bound chooses
each dimension separately and gives no estimate on prime sizes.

**Corollary (Two-wise Davenport constant).** For every integer $r\ge256$,
$$
 D_2(C_2^r)>\frac{2r+\log_2 r-4}{\log_2 3}.                         \tag{7}
$$
Here $D_2$ is the least length forcing two disjoint nonempty zero-sum
subsequences in every sequence over $\mathbb F_2^r$. This adds a
logarithmic term to the $j=2$ estimate of
[Plagne and Schmid, Proposition 7](https://arxiv.org/pdf/1007.0259#page=7).
We give the needed direction of the correspondence in
[Borello, Schmid and Scotti, Remark 5.11 and Theorem 5.12](https://arxiv.org/pdf/2406.04034#page=22)
directly.

**Proof.** Write $B=2-L=\log_2 3$ and set
$k=\lfloor(Lr+\log_2 r-4)/B\rfloor$. Since $L/B>1/4$ and
$\log_2 r-4>B$, we have $k\ge r/4\ge64$. Thus
$$
 Bk\le Lr+\log_2 r-4\le Lr+\log_2 k-1-L.
$$
Equivalently $(2k-\log_2 k+1)/L\le r+k-1$. Apply (1) and pad with
zero coordinates to length $r+k$. The columns of a full-rank parity
check matrix form a sequence in $\mathbb F_2^r$ of that length.
The indicator of each nonempty zero-sum subsequence is a nonzero word
of the code. Two disjoint ones would contradict minimality. It follows
that $D_2\ge r+k+1$, giving (7). $\square$

## A finite obstruction

The [eight-pair matrix in dimension eleven](BINARY_ELEVEN.md#a-direct-length-34-search-and-a-test-for-replacing-rows)
illustrates why the number of pairs alone is insufficient. The pairs
$(7,648)$, $(299,1600)$ and $(515,1224)$ are on its list, and in
binary message masks $648\oplus1600=1224$. These three endpoints cannot
all evaluate to one. Appending a column cannot repair this particular
matrix. Whether $m(11,2)$ is 33, 34 or 35 remains open here.
