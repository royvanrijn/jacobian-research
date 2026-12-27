# Codewords at consecutive primes in a fixed residue class

Let \(D=1724\). Fix a unit \(r\bmod D\) with \(r\equiv3\bmod4\)
and \((r/431)=-1\), for example \(7\). List **all** the primes in
this class as \(q_1<q_2<\cdots\). For a binary linear code \(C\)
of dimension \(b\), put \(k=|C|=2^b\). Use the
[fixed construction](THETA_GRAPH.md#one-varying-prime) with
\(h\ge\max(2,b)\), the integral form \(g=\sum c(n)q^n\) of weight
\(3/2\) and level \(D\), and its multipliers \(M_j\). Write
\[
 a_n=W(q_n)=\big(2^{-h}c(M_jq_n)\bmod 2\big)_{j=1}^m\in C .
\]

## Fixed multipliers and the open question

Does every finite list in \(C\) occur as \(a_n,\ldots,a_{n+t-1}\)
with these same multipliers for all \(t\)? Equivalently, does every
list occur infinitely often? Indeed, finding the concatenation of
\(s\) copies gives at least \(s\) starts. The answer is immediate
for \(k=1\). For \(k>1\) the general assertion remains open here.

The [progression theorem](THETA_PATTERNS.md) counts tuples with
variable start and difference. Fixed translates have proportional
linear parts. Even for a variable difference, restricting the span
to \(O(\log X)\) leaves volume \(O(X\log X)\) in two variables, below
the resolution of its \(o(X^2)\) weighted error. Also, every word
survives in every compatible refinement of the residue class.
Congruences alone cannot force a word at a surviving prime.

For comparison, [Lau, Theorem 1.5](https://arxiv.org/pdf/2409.12819#page=4)
finds a pattern selected from a longer list of residues for a
squarefree modulus, with bounded repetition of selected indices.
Here the requested list is exact and the labels within one residue
are nonabelian. [Ash, Bate and Gross](https://sites.bc.edu/rob-gross/wp-content/uploads/sites/88/2020/01/ABG.pdf)
study independence of successive Frobenius classes experimentally.

## How many lists must recur?

Let \(p(t)\) count length-\(t\) blocks occurring infinitely often
and set \(p(0)=1\).

**Theorem (Recurrent blocks with fixed multipliers).**
For every \(t\ge0\),
\[
             p(t+1)-p(t)\ge k-1,\qquad p(t)\ge 1+t(k-1).       \tag{1}
\]
In fact, for the graph whose edges are the recurrent length-\(t+1\)
blocks and whose vertices are their length-\(t\) prefixes and
suffixes, the letter-count vectors of closed walks span
\(\mathbb R^C\). Count the first letter of each edge.

**Proof.** Each word has relative density \(1/k\). More strongly,
for any real \(u\ne0\) on \(C\) with \(\sum_w u(w)=0\),
\[
             \sum_{q_n\le X}u(a_n)
                 =\Omega\left(\frac{\sqrt X}{\log X}\right).    \tag{2}
\]
Here \(\Omega\) means a lower bound in absolute value along a
sequence. In the [word field](THETA_PATTERNS.md#the-fixed-reading-and-its-field)
adjoin \(\zeta_D\). Weight a conjugacy class by \(u(w)\) if it
restricts to the class of \(w\) and to \(r\) on the cyclotomic
factor, and by zero otherwise. The total group proportion for each
pair \((w,r)\) is \(1/(k\varphi(D))\) by (2) there. The class function
is nonzero with mean zero. Apply
[Kisilevsky and Rubinstein, Theorem 3, (1.10)](https://arxiv.org/pdf/1112.4945v6#page=6)
over \(\mathbb Q\). In particular the weighted jumps at distinct
rational primes of a nonzero class cannot cancel at a common norm.
We use no assertion about the signs of the discrepancies.

Direct the edges from prefix to suffix, retaining loops and parallel
edges. After a finite initial segment the sequence traces a walk in
this graph visiting every vertex and edge infinitely often. Thus it
is strongly connected. If a nonzero \(u\) annihilates all closed-walk
count vectors, the sums of \(u\) along every finite path are bounded
uniformly. Deleting segments between repeated vertices preserves the
sum and leaves a simple path. Applied to the tail this bounds all
prefix sums up to a fixed additive cost. The single-word densities
force \(\sum_w u(w)=0\), contradicting (2).

The edge-count vectors of closed walks lie in the kernel of the
oriented incidence matrix. Its rank is \(p(t)-1\), by connectivity
and a spanning tree. Mapping each edge to the basis vector of its
first letter gives the claimed span, so
\(p(t+1)-p(t)+1\ge k\). Summing proves (1).

In particular, on two words both changes of letter recur, and at
least one double letter recurs. In a prefix the number of \(00\)
pairs minus the number of \(11\) pairs is the single-letter excess
up to an endpoint error of at most one. Hence the number of equal
pairs up to \(X\) is \(\Omega(\sqrt X/\log X)\). This argument
does not specify which double letter recurs.

## Prescribing a finite window before fixing the multipliers

**Theorem (A universal finite window).**
Fix \(h\ge2\) and \(T\ge1\). Choose any consecutive window of
\(2^{hT}+T-1\) primes in the class. One pool of at most \(6h\)
primes suffices for **all** binary codes of dimension at most \(h\),
of any length. For each code choose the multipliers from the pool
once. Every list of at most \(T\) words occurs within the chosen
window. For dimension exactly \(h\) the length of the window is
minimal.

**Proof.** First prescribe any finite vector string \(v_n\in
\mathbb F_2^h\) on the specified primes. Choose the \(h\) data primes
in the opposite part \(\mathcal P_1\) one by one, imposing
nonadjacency to the earlier data primes and
\(A_{p_iq_n}=(v_n)_i\) at every specified prime. The
[graph extension property](../arithmetic/HECKE_RADO_VALUES.md#why-half-of-all-primes-work)
applies to the union of those finite constraints. Symmetry gives
the desired columns. Complete the pool by the check primes of the
[determinant construction](THETA_GRAPH.md#one-varying-prime).
This realizes every linear functional of the prescribed vectors.

For the string take all length-\(T\) words over \(\mathbb F_2^h\)
as edges from prefix to suffix of length \(T-1\). The graph is
balanced and strongly connected by appending letters. Traverse an
Euler circuit, starting with its initial vertex and appending the last
letter of each successive edge. The resulting string contains each
length-\(T\) word exactly once. Project through any surjection onto
the desired code, taking one multiplier for each output coordinate.
Every list lifts. At dimension \(h\), a window of length \(L\) gives
only \(L-T+1\) starts for \(2^{hT}\) lists, proving minimality.

For a fixed code of any dimension \(b\le h\), take a string over
\(\mathbb F_2^b\) instead and pad each vector with \(h-b\) zeros.
This gives the optimal length \(k^T+T-1\) even for \(b=0,1\).

The data primes in this construction can depend on \(T\) and the
window. Taking larger windows does not produce a single pool valid
for unbounded \(T\).

## A sufficient estimate at the scale of the mean gap

Keep the original multipliers fixed. Put \(B=X/(\varphi(D)\log X)\)
and \(H=\lambda\varphi(D)\log X\). For \(w\in C^t\) let
\(N_w(X,\lambda)\) count increasing tuples of \(t\) primes in the
class, all in \((X,2X]\), carrying \(w\) in order, of diameter at
most \(H\). Intervening primes are allowed.

**Proposition (From short tuples to consecutive blocks).**
Fix \(t\ge2\) and a single target \(w\). Suppose there is a constant
\(c_w>0\) such that for arbitrarily small fixed \(\lambda>0\)
\[
 \liminf_{X\to\infty}\frac{N_w(X,\lambda)}{B}
                 \ \ge\ c_w\lambda^{t-1}.                        \tag{3}
\]
Then \(w\) occurs on a positive lower proportion of consecutive
starts. Replacing liminf by limsup suffices for infinite recurrence.
No joint distribution assumption at order \(t+1\) is needed.

**Proof.** We first bound the number of increasing \(s\)-tuples of
ordinary primes in \((X,2X]\) of diameter at most \(H\), for fixed
\(s\ge2\) and \(1\le H\le X\), by
\[
                        \ll_s X H^{s-1}/(\log X)^s.              \tag{4}
\]
Here are details to keep the constant independent of the span.
For shifts \(0=d_1<\cdots<d_s\le H\) put
\(\Delta=\prod_{i<j}(d_j-d_i)\). Sieve \(n\in(X,2X]\) at primes
\(p>s\) not dividing \(\Delta\), each with \(s\) forbidden residues
\(-d_i\). Put \(z=X^{1/10}\) and use squarefree indices \(d\le z\)
supported on those primes. Extend \(f(p)=s/p\) and
\(g_0(p)=s/(p-s)\) multiplicatively on squarefree numbers.
Write \(G=\sum_d g_0(d)\).

Choose weights \(l_d\) by downward inversion of
\[
        y_a=\sum_{a\mid d}l_df(d)=\mu(a)g_0(a)/G
\]
on this divisor-closed set. Then \(l_1=1\) and
\(|l_d|f(d)\le1\), hence \(|l_d|\le d\). Sum the square of
\(\sum_{d\mid\prod_i(n+d_i)}l_d\) over \(n\). This majorizes the
prime tuples since all their components exceed \(z\). Counting
residues modulo each least common multiple gives
\[
 X\sum_{d,e}l_dl_ef([d,e])+O(z^6)
       = X\sum_a y_a^2/g_0(a)+O(z^6)=X/G+O(z^6).
\]
Indeed \(1/f((d,e))=\sum_{a\mid(d,e)}1/g_0(a)\), and a pair
of indices costs at most \([d,e]\le z^2\) in residue counting error
before weighting.

Take \(Y=z^{1/(4s)}\). In the product of \(1+g_0(p)\) over the
sieved primes up to \(Y\), the mean log of the index, weighted by
the expansion terms, is at most \(s\sum_{p\le Y}(\log p)/p\le
2s\log Y\). The last inequality follows by counting multiples of
\(p\) in \(\lfloor Y\rfloor!\). Thus at least half the mass has
index at most \(z\). Since \((1-s/p)^{-1}\ge(1-1/p)^{-s}\)
and the full Euler product up to \(Y\) for exponent one dominates
the harmonic sum to \(Y\), we have
\[
       X/G\ll_s\frac{X}{(\log X)^s}\prod_{p\mid\Delta}(1-1/p)^{-s}.
\]
The product is bounded by the product of
\(F(d_j-d_i)=\prod_{p\mid(d_j-d_i)}(1-1/p)^{-s}\) over pairs.
With \(J=\binom{s}{2}\), the mean of \(F(n)^J\) for \(1\le n\le H\)
is bounded by
\(\prod_p(1+((1-1/p)^{-sJ}-1)/p)<\infty\), by expanding over
squarefree divisors. Each positive difference for any fixed pair
occurs \(O_s(H^{s-2})\) times. Hölder's inequality over the \(J\)
pairs now proves (4), absorbing the \(z^6\) error.

Insert any one intervening prime of the class into a spoiled tuple.
Each resulting \((t+1)\)-tuple has at most \(t-1\) possible internal
deletions. By (4) the number spoiled is at most
\(O_{t,D}(B\lambda^t)\). Fix a sufficiently small \(\lambda\) in
(3). The remaining tuples give distinct consecutive starts numbering
\(\gg_w B\). The class has asymptotically \(B\) primes in this
interval. Using \((X,2X]\) up to each cutoff proves the liminf
claim, and a subsequence proves the limsup claim.

There is also a precise prediction. If for every fixed \(s\ge2\),
\(v\in C^s\) and \(\lambda>0\) one has
\[
     N_v(X,\lambda)/B\longrightarrow
              k^{-s}\lambda^{s-1}/(s-1)!,                       \tag{5}
\]
then the limiting share of consecutive length-\(t\) blocks equal
to \(w\) is \(k^{-t}\). To see this, count a \(w\)-tuple together
with \(j\) extra class primes strictly between its endpoints. Choose
their positions among the \(t+j-2\) internal places and sum their
labels freely. By (5) its normalized count tends to
\[
 k^{-t}\binom{t+j-2}{j}\frac{\lambda^{t+j-1}}{(t+j-1)!}.
\]
Alternating partial sums give upper and lower bounds for no extra
prime, by the binomial identity applied to the number of extra primes.
The limiting series converges absolutely and sums to
\(k^{-t}\int_0^\lambda e^{-u}u^{t-2}/(t-2)!\,du\).
Let \(\lambda\) increase after taking the limit in \(X\). The lower
bounds tend to \(k^{-t}\) for each of the \(k^t\) lists, while
their total without a diameter bound tends to one. This gives
the dyadic proportions and hence the prefix proportions by dyadic
summation, with at most \(t-1\) boundary starts per interval.

Both (3) and (5) are additional hypotheses for general prescribed
lists. The sieve proves the removal of intervening primes given
(3). It supplies no such lower bound.

## The same four-word example

Take \(h=2\) and \(M_j=13\cdot73\cdot r_j\) with
\((r_1,r_2,r_3)=(89,37,17)\). In the class \(7\bmod1724\) the
[earlier progression](THETA_PATTERNS.md#two-exact-examples)
\(77587,82759,87931,93103\) occupies positions **11 through 14**.
Its words \(110,011,000,101\) therefore occur consecutively.

Up to \(20\,000\,000\,000\), there are \(1\,025\,289\) primes in
this class and \(1\,025\,282\) overlapping windows of length eight.
All \(4^8=65\,536\) lists occur, with individual counts from 3 to
34. The last new list is
\[
                011,\ 000,\ 000,\ 011,\ 000,\ 000,\ 110,\ 101 .
\]
It first ends at prime number \(718\,553\) **in the class**, in
the window from \(13\,778\,682\,107\) to \(13\,778\,847\,611\).

Run `sage -python research/combinatorics/replay/check_theta_consecutive.py` from the
repository root. The [checker](replay/check_theta_consecutive.py)
compares an index sieve with PARI's primality test for every candidate,
reads the two cubic residue bits at each prime, and uses the graph
formula \((x,y,x+y)\) over the binary field for the codeword.
It separately counts the twelve ternary lattice coefficients at
positions 11 through 14. The full scan uses the graph interpretation,
including the internal ordinary comparison at 431. These are finite
internal checks with Sage 10.9, PARI/GP 2.15.4 and g++ 13.3.0.
