# Sampling thresholds and cubic formulas for the 431 graph

Let \(E=[1,-1,1,-9,-8]\), \(V=E[2]\), \(G_d=E^{(d)}\), and
\[
 Z=\{d>0\text{ squarefree}:d\equiv1\bmod8,\ (d/431)=1,\
                             \operatorname{Sel}_2(G_d)=0\}.
\]
Sample distinct primes of \((Y,2Y]\) away from \(2\cdot431d\)
with \((p/431)=-1\), in one fixed **cell** of residues modulo
eight and Legendre signs at the prime divisors of \(d\) splitting
completely on \(V\). On each pair use the
[three colours of \(G_d^{(pq)}\)](HECKE_TWO_RANDOM.md)
from its Selmer group and first Cassels–Tate pairing.

| Colour | Arithmetic outcome | Product-model probability |
|---|---|---:|
| \(0\) | Trivial two-Selmer | \(1/2\) |
| \(K\) | Rank zero and \(\Sha[2^\infty]\simeq(\mathbb Z/2)^2\) | \(1/4\) |
| \(L\) | A two-Selmer plane lifting in full to four-Selmer | \(1/4\) |

An adjacency means colour \(0\). A refinement assigns \(K\) or
\(L\) to each nonedge. All logarithms are natural unless indicated.

* [Theorems 1–3](#ordered-patterns-in-one-interval) give relative
  errors even for rare words, a Poisson law for the last missing
  patterns, and sampling from much smaller intervals. At \(Y=X\)
  the independent model holds up to relative error \(o(1)\) for
  **all patterns of any prescribed size \(o(\log X)\)** outside
  \(o(X)\) bases up to \(X\).
* [Theorem 4](#the-critical-window-for-simultaneous-assignments)
  starts at any fixed base. It gives the distribution of the linear
  constraints on refinements across auxiliary twists, including
  the transition from all assignments being possible to some being
  impossible.
* [Theorems 5–6](#the-absolute-sign-over-a-fixed-cubic-field)
  return to the absolute pairing at a single fixed base. One can
  work over the fixed cubic field of \(t^3-t-8\), either with a
  bounded trace for a pair of rows or with one scalar Rédei symbol
  for a single bit. The latter has disjoint ramification over the
  cubic field away from two and infinity.

The [absolute fixed-base limit](HECKE_TWO_FIXED.md#the-remaining-absolute-estimate)
is still open. In particular the Poisson law requires a cut estimate,
which we prove for almost all bases as the base bound grows. The
cubic formulas isolate an arithmetic estimate still needed when the
base is held fixed.

## Ordered patterns in one interval

Use the [one-interval colours](HECKE_TWO_RANDOM.md#the-sampling-theorem)
on a cell of \(N\) vertices. Write \(W_a\) for the colour indicators
with zero diagonal, \(p_0=1/2,\ p_K=p_L=1/4\). Assume \(1/N\le\delta\to0\)
and for each colour \(a\)
\[
 \sup_{|f|,|g|\le1}\left|N^{-2}\sum_{u,v}
             f(u)(W_a(u,v)-p_a)g(v)\right|\le\delta .
\]
Sample uniformly without replacement. Read vertices either in draw
order or in increasing prime order. A word of size \(h\) specifies
the colours of all pairs of positions \(1,\ldots,h\). It occurs on
a subsequence if the induced colours agree in that order.

**Theorem 1 (Relative errors and the ordered universality threshold).**
Put \(H=\lfloor\log(1/\delta)/100\rfloor\). In either order the
following hold.

* For \(h\le H\), the probability of any word on a sample of size \(h\)
  is its product probability times \(1+O(\delta^{1/10})\), uniformly.
  This relative estimate persists for arbitrary nonempty events and
  after conditioning on any nonempty family of words.
* Let \(h\to\infty,\ 2h\le H,\ h\le k\le N\), and put
  \[
       b=\binom h2,\qquad \mu=\binom kh4^{-b}.
  \]
  If \(\mu-b\log 2\to x\in\mathbb R\), the number of missing words
  of size \(h\) in a sample of size \(k\) converges in law to
  \(\operatorname{Poisson}(e^{-x})\). Thus the probability of containing
  every word through size \(h\) tends to \(\exp(-e^{-x})\).
  The probability tends to zero or one for \(x=-\infty\) or
  \(+\infty\), respectively.
* Counting only missing \(0,K\) words, the centring changes to
  \(\mu-\tfrac12\log b\to x\) and the limiting Poisson mean to
  \(e^{-2x}+\tfrac12 e^{-4x}\), with the same zero and one limits
  for universality at the two infinite endpoints.

Indeed any shorter word extends to size \(h\). The least likely words
use only \(K,L\). There are \(2^b\) of them and each has expected count
asymptotic to \(\mu\), since a uniform subset of \(h\) sample positions
has the original sampling law of size \(h\) in either order. This
explains the centring. At a finite \(x\),
\(k\asymp h4^{(h-1)/2}\), or
\(h=2\log_4 k-2\log_4\log_4 k+O(1)\).

In the [arithmetic cut estimate](HECKE_TWO_RANDOM.md#removing-the-absolute-bias)
we may take \(\delta=\exp(-c\sqrt{\log X})\) for a sufficiently small
\(c>0\), with the same exceptional sets and scale ranges. Thus the
probability of avoiding \(L\) on all pairs is
\((1+O(\delta^{1/10}))(3/4)^b\) through \(h\le H\) of order
\(\sqrt{\log X}\). Conditional on this event all pairs have rank zero
and the graph of colour \(0\) has the relative estimate against
\(G(h,2/3)\). The universality threshold uses samples as large as
\(\exp(c'\sqrt{\log X})\) for small \(c'>0\), even though it only
requires counting patterns on at most \(2h\) positions at once.

### Counting relative to the product probability

Put \(r=1/8,\ \epsilon=\delta^{1/8},\ \beta=\delta^{1/6}\).
We first count a partial specification of pairs on \(j\le H\)
positions sampled independently, each uniformly from a set \(S_i\)
of mass at least \(\beta r^{H-j}\) in the cell. The sets may overlap.
Equal draws on a prescribed pair always fail its test. We claim the
probability is the product over specified pairs times
\(1+O(j^2\epsilon)\).

Induct from \(j=1\). Given the first draw \(u\), restrict each later
set with a prescribed pair to the neighbours of \(u\) of the required
colour. Except on a fraction at most
\[
           \theta_j=\frac{8j\delta}{\epsilon\beta^2 r^{2(H-j)}}
\]
of \(S_1\), every restricted fraction is within relative error
\(\epsilon\) of the prescribed probability. Indeed test the cut on
the violating vertices of each sign and the corresponding later set,
using \(p_a\ge1/4\). On success the remaining masses meet the
induction bound for \(j-1\). On failure discard the constraints at
the first vertex and use induction on the original later sets.
This last upper bound loses at most \(4^{j-1}\) relative to the
full product. Consequently the inductive lower and upper ratios are
multiplied respectively by at least \((1-\theta_j)(1-\epsilon)^{j-1}\)
and at most \((1+\epsilon)^{j-1}+4^{j-1}\theta_j\).
Since \(4^{j-1}\theta_j\ll j\delta/(\epsilon\beta^2 r^{2H})
\ll j\epsilon\), the products give the claim.

Taking full sets gives the draw-order estimate, dividing for complete
words by the probability \(1-O(h^2/N)\) of distinct draws. For prime
order divide the cell consecutively into
\(M=\lceil\delta^{-1/8}\rceil\) bins of sizes differing by at most one.
Each has mass at least \(\beta\) for small \(\delta\). Condition the
independent draws on their bin labels. On distinct bins the order is
fixed and the claim applies, giving a lower bound since the probability
of a repeated bin is \(O(h^2/M)\). For arbitrary occupancies \(n_i\)
the probability of the sorted word with all draws distinct is at
most \(\prod_i n_i!\) times the same upper estimate, by summing
over orders within the bins. By the multinomial formula
\[
  \mathbb E\prod_i n_i!
   \le h!\binom{M+h-1}h(1/M+1/N)^h
   \le 1+O(h^2/M+hM/N).
\]
Divide again by the probability of distinct draws. This proves the
first assertion by summing the estimates and taking ratios.

### Avoiding dependent events

We give the elementary estimate used below, related to
[Peres and Yang, Lemma 5.4](https://arxiv.org/pdf/2606.28860v1#page=18).
Suppose events \(A_i\) depend on subsets of independent variables.
Join indices whose subsets intersect. Put \(p_i=\Pr(A_i)\),
\(p=\max p_i,\ \lambda=\sum p_i\), and let \(D\) bound the maximum
degree. Write \(\Delta\) for the sum of intersection probabilities
over unordered adjacent pairs. If \((D+1)p\le1/8\), then
\[
 \Pr(\text{none})=\exp\{-\lambda+O(\Delta+(D+1)p\lambda)\}.
\]
Indeed, conditional on avoiding any list of other events, the chance
of \(A_i\) is at most \(p_i/(1-2Dp)\le2p_i\). Induct on list length,
conditioning first on avoiding the nonneighbours, which leaves \(p_i\)
unchanged. If there are neighbours in the list, avoiding these too
costs a denominator at least \(1-2Dp\) by the previous bounds.
For a lower bound subtract from \(p_i\) the conditional intersection
probabilities with these neighbours given avoidance of the nonneighbours.
For neighbour \(j\), each such term is at most
\(\Pr(A_i\cap A_j)/(1-2Dp)\) by first avoiding only events disjoint
from both inputs and using the upper bounds for the remaining at most
\(D\) events. The final denominator is at most one. Taking logarithms
of successive conditional miss probabilities proves the estimate.

### The missing words

First suppose \(x\) finite. The bounds
\((k/h)^h\le\binom kh\le(ek/h)^h\) give the stated scale for \(k\).
In particular \(k^2/M=o(1)\). Use independent draws and condition on
distinct bin labels, at total probability cost \(o(1)\) including
the switch from sampling without replacement. Fix any such labels.
In either order the draws are now independent within their bins.
All estimates below are uniform in these labels.

Fix \(t\ge1\) distinct words using only \(K,L\), with \(t\) constant.
For each of the \(n=\binom kh\) subsets of positions of size \(h\),
test whether one of these words occurs there. The event has probability
\((1+O(h^2\epsilon))t4^{-b}\). For two different subsets sharing \(s\)
positions the intersection probability is at most
\(2(t4^{-b})^2 4^{\binom s2}\). Indeed each compatible assignment is a
partial specification on at most \(2h\) positions with at most
\(\binom s2\) repeated pair tests. Incompatible assignments contribute
zero.

Let \(u_s\) be the probability that two independent uniform subsets
of size \(h\) intersect in \(s\) positions. For \(1\le s\le h/2\),
\[
   u_s4^{\binom s2}\le ((h^2/k)4^{h/4})^s
\]
by choosing \(s\) positions in the first subset and requiring their
inclusion in the second. For \(h/2<s<h\), set \(l=h-s\). Then
\[
   u_s4^{\binom s2}
     =\mu^{-1}\binom hl\binom{k-h}l4^{-l(2h-l-1)/2}
     \le\mu^{-1}(O(h^2)4^{-h/4})^l .
\]
Both geometric bounds decay exponentially in \(h\). Thus
\(\Delta\ll_t\mu^2\sum_{s=1}^{h-1}u_s4^{\binom s2}=o(1)\).
Also \(D\le nh^2/k,\ (D+1)p\lambda=o(1)\) and
\(\lambda=t\mu+o(1)\). The probability of missing all \(t\) words is
\(\exp(-t\mu+o(1))\). Summing over ordered distinct lists, the
\(t\)-th factorial moment of the missing count among the \(2^b\)
words tends to \(e^{-tx}\). These moments give the stated Poisson
law, for example by alternating inclusion-exclusion bounds for
each fixed count. The moments here are conditional on the bin labels.
Their limits, and hence the distribution limits, hold uniformly on
the distinct labels.

For any other word with \(a\ge1\) pairs of colour \(0\), retain each
occurrence independently with probability \(2^{1-a}\), using a fresh
coin per subset. The same probabilities and upper bounds hold with
\(t=2\), since a repeated pair still costs at most a factor four.
The conditional probability that any such word is missing is at most
\(3^b\exp(-2\mu+o(1))=o(1)\). Averaging over the labels and restoring
the discarded samples proves the finite-\(x\) result.

Finally the event of containing every word is increasing in sample
size by taking nested samples in either order. For fixed real \(x\),
rounding \(k\) at the first crossing of \(b\log 2+x\) by \(\mu\)
changes the target by \(o(1)\), since the ratio of successive values
is \(k/(k-h)\) there and \(k\) grows exponentially in \(h\).
These crossings are feasible since \(N\ge1/\delta\) and \(2h\le H\).
Comparison at arbitrary fixed \(x\) gives both infinite limits.
\(\square\)

### The distinct threshold for rank-zero graphs

Under the same hypotheses as the second part of Theorem 1, count
missing words using **only** \(0,K\) and leave all other pairs of
the sample unrestricted. Every copy has rank zero on all its pairs.
Now if
\[
                        \mu-\tfrac12\log b\ \longrightarrow\ x,
\]
the missing count tends for finite \(x\) to
\[
              \operatorname{Poisson}\left(e^{-2x}
                                     +\tfrac12 e^{-4x}\right).
\]
Thus the probability of containing every ordered simple graph
through size \(h\) with the indicated rank-zero pair tests tends
to \(\exp(-e^{-2x}-\tfrac12e^{-4x})\), again with limits zero
and one at the infinite endpoints. This is a statement about
induced copies in an unconditioned sample. Conditioning the whole
sample to avoid \(L\) gives a different problem.

Indeed the critical \(k\) is still \(\asymp h4^{(h-1)/2}\).
Work conditionally on distinct bin labels as in the proof. A word
with \(j\) pairs of colour \(0\) has product probability
\(2^j4^{-b}\), and there are \(\binom bj\) such words. For a fixed
list of \(t_1\) distinct words with \(j=1\) and \(t_2\) distinct
words with \(j=2\), the same avoidance argument gives
\[
               \exp(-(2t_1+4t_2)\mu+o(1))
\]
for missing them all. The overlap bound uses \(2t_1+4t_2\)
in place of \(t\), since a repeated pair costs at most four.
The mixed factorial moments therefore tend to
\(e^{-2xt_1}(e^{-4x}/2)^{t_2}\). Summing by the binomial formula
gives the claimed Poisson moments for their total.

The unique \(j=0\) word is missed with probability
\(\exp(-\mu+o(1))=o(1)\). For \(j\ge3\), thin each occurrence
independently with probability \(8j/(3\cdot2^j)\le1\).
The avoidance bound gives a miss probability at most
\(\exp(-(8j/3)\mu+o(1))\), uniformly in \(j\le b\). In fact
the overlap and degree errors are bounded by the previous estimates
with \(t=8j/3\), still \(o(1)\) since those bounds save exponentially
in \(h\) against polynomial factors. Summing with
\(\binom bj\le b^j\) costs \(o(1)\) since
\(b\exp(-8\mu/3)=O_x(b^{-1/3})\). This proves the assertion.
The same nested sampling and rounding argument gives the endpoints.

## A power saving for comparison within a fibre

Recall the [fibres](HECKE_TWO_DENSITY.md#2-grouping-by-local-conditions).
In one fibre the bases differ only in three-cycle primes and have
identical two-Kummer conditions everywhere. Their transposition cells
are identical. Write \(A\) for the common adjacency, and put
\[
  T=(-1)^A,\qquad W_d={\bf1}_{A=0}(-1)^{B_d}
\]
on distinct vertices of a cell, where \(B_d\) is the pairing bit
(one for \(K\), zero for \(L\)). Extend by zero everywhere else.
For this section normalize cuts on **all** primes in \((R,4R]\).

**Theorem 2 (Small twist ratios).**
For distinct \(d,e\in Z\) in one fibre let \(t\) be the squarefree
part of \(de\). For any one cell and \(R\ge4\),
\[
 \|T\|_\square\ll \exp(C\omega(d))R^{-1/20}\log^2(2R),\qquad
 \|W_d W_e\|_\square
    \ll \exp(C(\omega(d)+\omega(e)))\,t^C R^{-1/38}\log^2(2R).
\]
Here \(C\) is absolute and products are entrywise. In particular
the cost of a **common** bad prime is independent of its size.

**Proof.**
Use [Smith I, v2, Definition 5.7 and Theorem 5.8, pp. 40–41](https://arxiv.org/pdf/2207.05674v2)
with ground field \(\mathbb Q\) and exponent two. Its auxiliary
Galois field \(F\) is \(\mathbb Q(V)\) for adjacency and
\(\mathbb Q(V,\sqrt t)\) for comparison, of degrees 6 and 12
respectively. The quadratic subfield of the residual field is
imaginary. Take \(S\) to contain infinity, two, 3, 431 and the
prime divisors of the bases in use, so it includes all ramification
and primes dividing twice the degree. For a set \(U\) of places
write \(F(U)\) for the maximal elementary abelian two-extension
of \(F\) unramified outside \(U\). We need a class function for
each row \(p\notin S\) on
\(\operatorname{Gal}(F(S\cup\{p\})/\mathbb Q)\) of absolute value
at most one with mean zero on every coset of the subgroup fixing
\(F(S)\). Rows outside the cell may be taken zero.

For adjacency use the singleton \(x_p\) with the cell tests. For
comparison use [the difference formula (3)](HECKE_TWO_FIXED.md#a-cochain-for-a-difference)
with just one old vertex and these two bases. The row on primes
\(q\notin S\cup\{p\}\) is zero outside the cell or on adjacencies.
On common nonedges it reads the sign of \(\lambda_\sigma Z(\mathrm{Fr}_q)\)
with \(\partial Z=\chi_t\smile x_p\) and a choice of \(Z\) on
each part of the formula. Its class invariance was checked in
[the translation argument](HECKE_TWO_FIXED.md#translating-the-row).
All the squareclass tests, including the two signs modulo eight,
use quadratic characters supported on \(S,p\). On \(G_F\) both
\(x_p\) and each \(Z\) are homomorphisms to a binary space.
Crucially \(Z\) is unramified even at its reference prime. Thus
the entire piecewise function factors through the indicated group,
with no separate cost per part.

For adjacency the normal closure of inertia at \(p\) contains
products of two conjugate inertia elements killing all quadratic
tests and giving any translation on \(x_p\), by separate ramification
and the \(S_3\) action. Hence the projected bit is balanced. For
comparison take \(u\) fixing \(V\) with \(\chi_t(u)=1\) and \(h\)
in that normal closure with \(x_p(h)\) arbitrary. The commutator
\([u,h]\) preserves all parts and shifts \(Z\) by \(x_p(h)\) by
(4) of the translation argument. In either case choose a translation
with projection one over the chosen residual representative, using
its conjugates on the other fibres. The normal closure fixes \(F(S)\),
so the required coset means vanish.

In our notation Smith's (5.9) bounds \(\sum_q|\sum_p\varphi_p(q)|\).
Multiply the row functions by arbitrary real weights of magnitude
at most one, setting them zero outside the box. Restrict the outer
sum to the box, which bounds every separated weighting. Primes of
\(S\) may be omitted there, and the diagonal is zero by convention.
With both endpoints \(4R\) the exponent is \(1/(3[F:\mathbb Q]+2)\)
and the prefactor is at most \((\exp(|S|)|D_F|)^{O(1)}\).
The composite discriminant is \(O(t^C)\) by bounded degree and
ramification at the fixed primes and divisors of \(t\) only.
Division by the square of the number of primes proves the bounds.
\(\square\)

## A wider range of absolute laws

**Theorem 3 (Sampling below powers of the base).**
Let \(X\to\infty\), and choose parameters satisfying
\[
  1000\log\log X\le g,\qquad g=o(v),\qquad v\le\log X .
\]
For all but \(o(X)\) members of \(Z\) up to \(X\), in **every**
cell simultaneously for **every** real
\[
                       \exp(v)\le Y\le\exp(X e^{-5g}),
\]
the cell size is asymptotic to
\(2^{-3-s(d)}\int_Y^{2Y}dt/\log t\) and Theorem 1 applies with
\(\delta=e^{-g}\). Here \(s(d)\) counts the split prime divisors.
This also holds for any single \(Y\ge\exp(v)\) without an upper
bound if the exceptional set can depend on that scale.

For example, one can start at \((\log X)^{A(X)}\) for any
\(A(X)\to\infty\) with \(A(X)\log\log X\le\log X\), taking
\(g=1000\log\log X\). At the other extreme take \(v=\log X\).
For **any prescribed** \(h=o(\log X)\) we get the relative product
law for all patterns through \(h\) at \(Y=X\), by taking
\(g\ge100h\). This is close to the limit from counting tuples.
A cell of size \(N\) has at most \(N^h\) ordered tuples, so even
positivity for all words requires \(3^{\binom h2}\le N^h\).
These choices need not have the same exceptional set.

### Counting the vertices

Discard \(\omega(d)>4\log\log X\) at cost \(o(X)\) by
\(\sum_{n\le X}2^{\omega(n)}\le X(1+\log X)\).
We prove the size assertion throughout \(Y\ge e^v\). In the
[cell expansion](HECKE_TWO_RANDOM.md#how-many-primes-are-in-a-cell)
the relative error is bounded by the sum of the magnitudes of
nonprincipal prime sums, divided by the prime main term, plus the
relative error for all primes and the cost of deleting prime divisors
of \(2\cdot431d\). On a dyadic block \(R\le Y<2R\), write
\(L=\log R\), \(N_0=R/L\). The deletion costs at most
\(O(2^{s(d)}(1+\omega(d))/N_0)\), uniformly negligible since
\(\log\log X=o(\log R)\).

Use a mesh of step at most \(R/L^2\) in \([R,2R]\) with \(O(L^2)\)
subintervals. For \(Y\) between consecutive endpoints \(a,b\),
sandwich the cell by the counts in \((b,2a]\) and \((a,2b]\).
Their main terms differ by relative \(O(L^{-2})\).
Fix one such test interval \(I\) and a character \(\psi\) from
the four characters modulo 8 and the two choices of sign character
modulo 431. For odd squarefree \(m\) prime to 431 put
\[
                 S_m=\sum_{p\in I}\psi(p)(p/m).
\]
Here and below \(p\) ranges over primes. For every cell the terms
for this \(\psi\) use \(m\mid d\). Thus the mean over \(d\le X\)
of the maximum relative contribution is bounded, up to a constant,
by
\[
             \frac1{N_0}\sum_{m\le X}'\frac{|S_m|}{m},
\]
omitting the principal character and using the stated restrictions.
We show this is \(O(L^{-8})\). For \(m\le L^{30}\) this follows
from [Green, Proposition 4.2 (4.4)](sources/green-roth-primes-2005.pdf#page=9)
by summing over reduced residues and partial summation. The same
estimate handles the ordinary prime main term.

For \(M<m\le2M\), \(M\ge L^{30}/2\), let
\(j=\lceil 2\log(2M)/\log R\rceil\). The coefficients of the
\(j\)-fold product of the prime sum before twisting by \((\cdot/m)\)
are supported up to \((4R)^j\) and their squared magnitudes sum to
at most \(j!(C N_0)^j\), by unique factorization. The elementary
large sieve gives
\[
            \sum_{M<m\le2M}'|S_m|^{2j}
           \ll ((4R)^j+M^2) j!(C N_0)^j .
\]
Indeed the Jacobi characters are primitive by squarefreeness.
The Gauss sum expression and Cauchy–Schwarz bound each squared
character sum by the sum of the squared exponential polynomial
over reduced fractions of denominator \(m\). The Gauss sum has
modulus \(\sqrt m\) by the prime Gauss sum identity and CRT.
These points are spaced by at least \(1/(4M^2)\) on the circle.
On disjoint arcs of that length about them, bound each point value
of \(|P|^2\) by its arc average plus the integral of
\(2|P P'|\). Parseval and Cauchy–Schwarz give the claim.

Hölder now bounds the block contribution after normalization by
\[
                         \ll M^{-1/(2j)}\sqrt{jL}.
\]
For \(j=1\) sum geometrically. For \(j\ge2\),
\(\log M/(2j)\ge L/10\) for large \(R\), using
\(2\log(2M)> (j-1)L\). There are \(O(1+\log X)\) blocks and
\(j=O(1+\log X)\), so their total is \(R^{-1/10+o(1)}\).
This proves the mean estimate. Markov at \(L^{-1}\), followed by
summing over the mesh, the eight characters and all dyadic
\(R\ge e^v/2\), discards a fraction
\(O(\sum_R(\log R)^{-5})=o(1)\). This proves the size assertion.

### Removing one three-cycle divisor

Take \(T_0=e^{10g}\) and \(z=e^{\eta v}\) for a sufficiently small
absolute \(\eta>0\). All but \(o(X)\) squarefree \(d\le X\) have a
three-cycle prime \(\ell\mid d\) in \((T_0,z]\). Indeed apply the
[elementary multiplicative bound](HECKE_TWO_DENSITY.md#5-counting-the-exceptions)
to the squarefree indicator excluding these primes. Its sum is
\[
  \ll \frac X{\log X}\prod_{p\le X}(1+1/p)
     \prod_{\substack{T_0<\ell\le z\\\ell\ {\rm three\text{-}cycle}}}
                             (1+1/\ell)^{-1}
  \ll X\left(\frac{\log T_0}{\log z}\right)^{1/3}.
\]
The last step uses [Arango-Piñeros–Keliher–Keyes, Theorem A (1.6)](https://arxiv.org/pdf/2103.14747v2#page=3)
for the fixed residual field. The prime-square corrections are bounded.

Choose one such \(\ell\) for each remaining \(d\) and group by
\(n=d/\ell\) and the Legendre signs of \(\ell\) at split divisors
of \(n\). Each group lies in one fibre and two different bases there
have ratio of squarefree part at most \(z^2\). The number of groups
is at most
\[
              \sum_{n\le X/T_0}2^{\omega(n)}
                         \ll X(1+\log X)e^{-10g}.
\]
On every dyadic box \((R,4R]\), \(R\ge e^v/2\), Theorem 2 gives
cut bounds \(O(R^{-\alpha})\) for adjacency and the product of
signed matrices for distinct bases in any one group, for some
absolute \(\alpha>0\). Indeed \(\omega(d)=o(v)\) on the retained
set and one can first choose \(2C\eta<1/100\). For products we
may use two different cells, since within a fibre different cells
are disjoint.

### Summing the scales

Define \(\delta_d(R)\) as the maximum signed cut norm over cells,
still on all primes of the box. In each group optimize the two
weights and cell separately for each \(d\). The resulting weighted
matrices have norm at most one in normalized \(L^2\) and pairwise
inner products \(O(R^{-\alpha})\), since products of separated
weights still separate. By [the Gram matrix bound](HECKE_TWO_RANDOM.md#removing-the-absolute-bias)
and summing over groups,
\[
   \sum_d\delta_d(R)^2
     \ll X(1+\log X)e^{-10g}+XR^{-\alpha}.
\]
For \(\log R\le e^{2g}\) there are \(O(e^{2g})\) boxes. Summing
the first term over these and the second as a geometric tail,
then multiplying by \(e^{4g}\), gives \(o(X)\).

For larger \(\log R\) use all bases together. Here \(R\ge X\)
eventually and the support bound satisfies the hypotheses of
[Proposition 4 and (12)](HECKE_TWO_RANDOM.md#removing-the-absolute-bias).
The corresponding bound is \(1+O(X\exp(-b\sqrt{\log R}))\).
There are \(O(1+Xe^{-5g})\) boxes up to the stated upper endpoint.
The exponential tail summed even to infinity is
\(O(X\exp(-b'e^g))\) for some \(b'>0\). Multiplying by \(e^{4g}\)
again gives \(o(X)\). For a single unrestricted scale use only its
one box.

Thus outside \(o(X)\) bases all relevant \(\delta_d(R)\le e^{-2g}\).
Restrict weights to the cell in \((Y,2Y]\subset(R,4R]\) with
\(R\le Y<2R\). Renormalization costs \(O(4^{s(d)})\le O((\log X)^6)\)
by the size estimate. The three off-diagonal indicators are
\((1-T)/2,(1+T)/4-W_d/2,(1+T)/4+W_d/2\) within this cell.
The diagonal adjustment costs \(O(1/N)\). These bounds and
Theorem 2 give the required cut errors at most \(e^{-g}\).
\(\square\)

## The critical window for simultaneous assignments

Return to **any fixed** \(d\in Z\) and a fixed cell. Take the
[first \(m\) auxiliary three-cycle primes](HECKE_TWO_FIXED.md#exact-counts-on-the-same-sampled-vertices)
\(\ell_i\equiv1\bmod8d\) away from \(2\cdot431d\), and set
\(d(a)=d\prod_i\ell_i^{a_i}\) for \(a\in\mathbb F_2^m\).
On \(k\) uniform ordered distinct primes in the cell in \((Y,2Y]\)
let the shape be the common graph of adjacencies. Put \(s=\binom k2\)
and write \(r\) for the number of nonedges. List them lexicographically.
By the affine identity (6) in the cited proof their bits on \(d(a)\)
are
\[
                            b+Da,\qquad
 b\in\mathbb F_2^r,\quad D\in\operatorname{Mat}_{r\times m}(\mathbb F_2).
\]
Here \(b\) is the absolute bit vector at the original base.
The following counts require no assumption on it.

**Theorem 4 (Random linear parts and the transition).**
There are constants \(c,\gamma>0\) such that, for large \(Y\),
\(1\le m\le c\log Y/\log\log Y\), the following hold.

* For \(s\le 3m\), conditional on **any** shape, the kernel of the
  linear map on the smaller side (\(\ker D^t\) for \(r\le m\),
  \(\ker D\) otherwise) has total variation distance \(o(1)\) from
  that for a uniform binary matrix of the same size, uniformly.
  In particular all \(2^r\) assignments occur on the same tuple with
  conditional probability
  \[
                 {\bf1}_{r\le m}\prod_{i=0}^{\min(r,m)-1}
                                      (1-2^{i-m})+o(1).
  \]
  On success each occurs \(2^{m-r}\) times.
* If \(m\to\infty\) and \((s-2m)/\sqrt{2m}\to x\), the unconditional
  probability of this success tends to \(\Phi(-x)\), where \(\Phi\)
  is the standard normal distribution function, allowing infinite
  endpoints. For \(m\to\infty\) and \(m\le s\le3m\), conditional
  on \(r=m\), the limit
  instead is \(\prod_{j\ge1}(1-2^{-j})=0.288788\ldots\).
* For \(k(m+2)\le c\log Y\), every individual shape and **entire**
  matrix \(D\) has probability
  \[
                        (1+O(Y^{-\gamma}))2^{-s-mr}.
  \]
  There is also an absolute version. Fix a sufficiently small constant
  \(\tau>0\), decreasing \(c,\gamma\) if necessary. For all but a
  fraction \(O(Y^{-\gamma})\) of the three-cycle primes
  \(l\equiv1\bmod8d\) in \((Y^\tau,2Y^\tau]\), use the translated
  family \(l d(a)\). Every joint value of the shape, the matrix
  and the **absolute** intercept at \(ld\) has probability
  \[
                       (1+O(Y^{-\gamma}))2^{-s-(m+1)r}.
  \]
  The exceptional set can be chosen simultaneously for all these
  \(k,m\). Both entire-matrix assertions also hold in increasing
  prime order.

In particular the conditional law of every matrix in the transition
region is available for \(m\le c'(\log Y)^{2/3}\). For larger \(m\)
in the stated range we recover the kernel law without needing such
an estimate for all matrices. The extra prime in the last assertion
is chosen before sampling. The theorem makes no claim that the
absolute assertion holds at \(l=1\).

### All linear tests

By the fixed positive prime density, \(\ell_i\ll_d(i+1)\log(i+2)\).
The product of the first \(m\) primes is therefore at most \(Y^{C_d c}\)
in the indicated range for large \(Y\). Renormalize to the fixed
cell, at bounded cost. By Theorem 2 for some \(\nu>0\) all nonzero
binary combinations \(a\) of the columns have
\[
        \left\|{\bf1}_{A=0}(-1)^{B_{d(a)}+B_d}\right\|_\square
                            \ll Y^{-\nu}.
\]
The same bound holds for the adjacency sign. Indeed the number of
prime factors is \(O_d(m+1)=o(\log Y)\), and \(c\) can be taken
sufficiently small for the discriminant cost. All signed indicators
are zero on the diagonal.

Fix any shape with \(s\le3m\) in draw order. Its probability is
\((1+o(1))2^{-s}\) uniformly by the counting proof of Theorem 1
with two colours. For any nontrivial binary character of the matrix
entries, its expectation multiplied by the shape indicator is
\(O(Y^{-\nu}+s/N)\). Indeed write the character as a product of
the corresponding tests on the nonedges. Keep the two vertices
of a nontrivial test free. The other factors separate after fixing
all remaining vertices. Apply the cut estimate on independent draws
and pay at most \(O(s/N)\) for avoiding collisions. Since \(s=o(\log Y)\),
after conditioning **every nontrivial character** still has expectation
\(O(Y^{-\nu'})\) for some \(\nu'>0\).

### Recovering the law of the whole kernel

Put \(a=\min(r,m)\), \(b'=\max(r,m)\) and let \(L\subseteq\mathbb F_2^a\)
be the indicated kernel. A star denotes the uniform matrix model.
For every subspace \(U\) of dimension \(j\), Fourier inversion gives
\[
 \Pr(U\subseteq L)=2^{-b'j}+O(Y^{-\nu'})
                 =\Pr(U\subseteq L_*)+O(Y^{-\nu'}).
\]
The event is a linear system of rank \(b'j\) in the entries, whose
indicator has Fourier coefficients of absolute sum one. For each
**fixed** \(j\) the sum of absolute errors over all such \(U\)
is \(o(1)\), since there are at most \(2^{aj}=Y^{o(1)}\) of them.

For detail on why these estimates suffice, denote by
\({n\brack j}_2\) the number of \(j\)-planes in a binary \(n\)-space,
zero for \(j>n\). Counting ordered bases gives
\({n\brack j}_2\ll 2^{j(n-j)}\), with absolute constant
\(\prod_{i\ge1}(1-2^{-i})^{-1}\). Thus
\(\mathbb E{\dim L\brack j}_2\ll 2^{-j^2}+o(1)\) for fixed \(j\),
also for \(L_*\). This controls the tails of the dimensions.

For a fixed \(t\)-plane \(U\), approximate \({\bf1}_{L=U}\) by
\[
   \sum_{i=0}^{J}(-1)^i2^{\binom i2}
       \sum_{\substack{W\supseteq U\\\dim W=t+i}}{\bf1}_{W\subseteq L}.
\]
The error is bounded by the magnitude of the next term. Indeed for
\(U\subsetneq L\), \(n=\dim L-t\), the partial sum equals
\((-1)^J 2^{\binom{J+1}2}{n-1\brack J}_2\), by telescoping
\({n\brack i}_2=2^i{n-1\brack i}_2+{n-1\brack i-1}_2\)
(with out-of-range coefficients zero). Consecutive truncations bracket zero. The cases \(U=L\) and
\(U\not\subseteq L\) are exact. Summed over \(U\) of dimension
\(t\), the expected error at truncation \(J\), \(j=t+J+1\), is at most
\[
  2^{\binom{J+1}2}{j\brack t}_2\mathbb E{\dim L\brack j}_2
          \ll 2^{\binom{J+1}2+t(j-t)-j^2}+o(1).
\]
For fixed \(t,J\) the summed absolute difference of the two models'
truncated expectations tends to zero by the containment estimates,
each \(W\) counted only \({t+i\brack t}_2\) times. Send \(J\)
to infinity after \(Y\), then use the dimension tail. This proves
total variation convergence of the subspaces themselves.

Full row rank gives the stated assignment count by linear algebra.
The uniform matrix probability follows by exposing its rows in
order. Unconditionally \(r\) has the binomial \((s,1/2)\) law up
to \(o(1)\) in total variation when \(s\le3m\). For finite \(x\)
the band \(|r-m|\le m^{1/4}\) has probability \(o(1)\) by the
binomial central limit theorem. Below it the rank probability is
\(1-o(1)\), since the sum of the excluded factors \(2^{i-m}\)
is at most \(2^{r-m}\). Above it success is impossible. Standardizing
\(m\) against mean \(s/2\) and deviation \(\sqrt s/2\) gives
\(-x\). For infinite endpoints use the same tail argument by
Chebyshev, restricting to the first vertices up to \(5m/2\) pairs
(rounded down to a triangular number) if \(s>3m\).

### All entries, including an absolute bit after translation

The alphabet for each pair consists of the edge symbol and the
\(2^m\) possible rows of \(D\). Each indicator has cut error
\(O(Y^{-\nu}+1/N)\) by binary Fourier inversion, since the absolute
coefficient sum for one specified row is one. For translated families
we can take \(l\) outside the auxiliary list since
\(\ell_m=O_d(\log Y)\). By affinity in all \(m+1\) directions
the matrix is unchanged. For the enlarged alphabet also recording
the intercept, the additional Fourier tests are exactly \(W_{ld(a)}\)
for all \(a\), now including zero.

Fix \(a\). The cut norms squared of these last matrices summed over
\(l\) are
\[
                  O(1+M Y^{-\nu})
\]
by the weighted Gram bound used in Theorem 3, with \(M\asymp_d
Y^\tau/\log Y\) primes in the list. Indeed the ratio of two such
bases has squarefree part \(ll'\), so Theorem 2 applies, decreasing
\(\nu\) for sufficiently small \(\tau\). The number of \(a\)'s even
at maximum \(m\) is \(Y^{o(1)}\). Thus except for a fraction
\(O(Y^{-\kappa})\) of the primes all signed cut norms are
\(O(Y^{-\kappa})\) for some \(\kappa>0\). Shorter lists are obtained
by padding with zeros. Fourier inversion gives the same bound on
the enlarged alphabet.

In both cases take a common cut error \(\delta=Y^{-\kappa'}\)
with \(0<\kappa'<\min(\kappa,\nu,1)\). The smallest product-model
probability of an individual colour is at least \(\rho=2^{-m-2}\).
Repeat the counting proof of Theorem 1 with shrinkage \(\rho/2\),
\(H=k\), and the same \(\epsilon,\beta,M\) there. The bound for
bad first vertices becomes
\(2j\delta/(\rho\epsilon\beta^2(\rho/2)^{2(H-j)})\), and dropping
incident conditions costs at most \(\rho^{1-j}\). Their product
is \(O(j\epsilon)\) since
\((2/\rho)^{2H}\le\delta^{-1/4}\) on shrinking \(c\).
The bin argument is unchanged. This gives both relative estimates
with a positive \(\gamma\). \(\square\)

## The absolute sign over a fixed cubic field

In [the four-cycle test](HECKE_TWO_FIXED.md#the-remaining-absolute-estimate)
fix \(d\in Z\), a cell and two distinct rows \(p_1=p,p_2=p'\) in
\((Y,2Y]\). Write \(V=E[2]\), \(x_i=x_{d,p_i}\), \(x=x_1+x_2\), with
fixed cocycle representatives. We give another formula for
\(W(p,q)W(p',q)\) on common nonedges. Its summand is an ordinary
quadratic residue at a degree-one prime of a **fixed** cubic field.
The numerator is constrained by a conic and depends on \(q\).

Choose \(T\ne0\) in \(V\), write \(\sigma\) for the transposition fixing
\(T\), and set
\[
 K=\mathbb Q(V)^{\langle\sigma\rangle},\qquad
 \lambda_u(v)=e_2(u,v),\qquad
 \Delta=\lambda_T(x)|_{G_K}.
\]
Here the Weil pairing is binary. Write \(G_M\) for the absolute Galois
group of a field \(M\). Since \(G_K\) fixes \(T\), \(\Delta\) is a
quadratic character. It is nonzero since the residual kernel gives all
translations on \(x\). Write \(\Delta=\chi_\theta\) over \(K\), and
\(L=K(\sqrt\theta)\), where \(\chi\) denotes a binary Kummer character.

Put \(\Sigma=\{\infty,2,431,p,p'\}\cup\{\ell:\ell\mid d\}\). Partition
the common nonedges \(q\) by local squareclasses on \(\Sigma\), choosing
one reference \(r\) in each nonempty part. Mark a place above each
such prime where Frobenius on \(V,x_1,x_2\) is \((\sigma,0,0)\).
This is possible since the two classes are independent by ramification.
The image is \(V^2\rtimes S_3\) by
[simultaneous evaluation](HECKE_TWO_FIXED.md#common-vertices-across-different-bases),
and the nonedge tests let translations kill both values. Thus \(x_i\)
vanish on the marked decomposition groups. In particular at the linear
prime \(\mathfrak q\) of \(K\) above \(q\), \(L\) splits. Denote the
marked prime of \(L\) by \(\mathfrak q_+\), the other by \(\mathfrak q_-\).

**Theorem 5 (A conic over the fixed cubic field).**
For \(q\ne r\) in one part the conic
\[
              A^2-\theta B^2=qr H^2,\qquad A,B,H\in K,\quad H\ne0
\]
has a solution satisfying the local tests below, with
\(\beta=A+B\sqrt\theta\) a unit at \(\mathfrak q_+\) and of positive
valuation at \(\mathfrak q_-\). Every such solution gives
\[
 W(p,q)W(p',q)=
 (-1)^{\lambda_T((z_{1,r}+z_{2,r})(\mathrm{Fr}_q))}
                  \left(\frac{2A}{\mathfrak q}\right)_K .
\]
Here \(z_{i,r}\) are the [relaxed reference lifts](HECKE_TWO_FIXED.md#a-cochain-for-a-difference)
to \(G_d^{(p_i r)}[4]\). For \(q=r\) use the prefactor alone.
For boundedly many Frobenius pieces with constant prefactor, lift the
chosen representative in each refined class after adjoining the
reference actions and lifts, and keep the references separate, as in
[the quartic calculation](HECKE_TWO_FIXED.md#uniformly-bounded-auxiliary-data).
The tests allow exactly two squareclasses of \(\beta\).
One can take \(2A,H\) integral with all archimedean absolute values
\(O_d(Y^2),O_d(Y)\), respectively.

### Local tests on the conic

Set \(\chi=\chi_{qr}\) on \(G_{\mathbb Q}\). On \(G_K\) use the
permutation module on the two embeddings of \(L/K\), writing the two
coordinates as \((b,a+b)\), the inclusion first. In \((a,b)\) notation
the action is \((a,b)\mapsto(a,b+\Delta(g)a)\). Take the Kummer
cocycle of \(\beta\) in this module, recording the signs under Galois
transport of square roots of its two conjugates. The coordinate sum is
\(\chi|_{G_K}\) by the norm. Denote the other coordinate by \(b\), so
\[
           \partial b=\Delta\smile\chi,\qquad
           b|_{G_L}=\chi_\beta .
\]
All choices change \(b\) by at most \(\Delta\), since a coboundary
in this module has that form.

For each nonzero \(u\in V\) fix \(g_u\) with \(g_uT=u\),
\(x(g_u)=0\) and \(\chi(g_u)=0\), taking \(g_T=1\). These may be
chosen independently of \(q,r\). The commutator subgroup maps onto
\(V\rtimes A_3\) in the affine \(S_4\) of \(x\), and \(A_3\) is
transitive on the three vectors. Use local groups \(G_\ell\) at
chosen places, with the markings above at \(q,r\). On the stabilizer
\(G_\ell^u\) of \(u\) in \(G_\ell\) put
\[
                       b_u(h)=b(g_u^{-1}h g_u).
\]

* At each \(\ell\in\Sigma\) require one \(V\)-cocycle \(y_\ell\) on
  \(G_\ell\) such that \(b_u(h)=\lambda_u(y_\ell(h))\) on each
  \(G_\ell^u\). Its class must be two-Kummer for \(G_d\) except at
  \(p,p'\), where it is unrestricted.
* At \(q,r\) require each \(b_u\) to be unramified. These restrictions
  are characters since \(x\) vanishes on the marked groups and
  \(\Delta(g_u^{-1}hg_u)=\lambda_u(x(h))\).
* Elsewhere require \(\beta\) to have even valuations.

Adding \(\Delta\) adds the local coordinates of \(x\), preserving
the tests. No pairing bits occur in these conditions.

### Existence and independence of the solution

For existence use also the relaxed lifts \(z_{i,q}\) of the same
representatives and identify the underlying four-torsion by twisting.
As in [the proof of the quartic formula](HECKE_TWO_FIXED.md#one-moving-field-per-pair-of-rows)
the \(V\)-valued cochain
\[
 C=\sum_i(z_{i,q}-z_{i,r}),\qquad D=C+\chi x
\]
satisfies \(\partial C=\chi\smile x,\ \partial D=x\smile\chi\), where
\(\chi x\) is pointwise multiplication. At \(\Sigma\), \(\chi=0\)
and \(D\) is locally two-Kummer away from \(p,p'\) by local Kummer
exactness. At the marked \(q,r\) it is an unramified cocycle. Elsewhere
it vanishes on inertia.

Set \(b_0=\lambda_T(D)|_{G_K}\). Then \((\chi,b_0)\) is a cocycle
in the permutation module above. It arises from some \(\beta\) by
Kummer theory and the degree-one argument below. Its coordinate sum
gives \(N_{L/K}\beta=qr\) modulo squares. For \(h\) fixing \(u\),
expand \(D(hg_u)=D(g_u(g_u^{-1}hg_u))\) and apply \(\lambda_u\).
Both cup terms vanish by the choices of \(g_u\), and we get
\[
              b_0(g_u^{-1}h g_u)=\lambda_u(D(h)).
\]
Thus all the tests hold. At the marked \(\mathfrak q_+\) the
character of \(\beta\) is unramified, and at \(\mathfrak q_-\)
it is ramified since the norm has odd valuation. Multiplying by
a square we may arrange the required valuations by weak approximation.

Here is the degree-one argument used twice in this proof. For a finite
transitive \(G\)-set with base point \(o\) and representatives \(s_v\)
sending \(o\) to \(v\), evaluation at \(o\) on its stabilizer identifies
first cohomology in the binary permutation module with the characters
of that stabilizer. Indeed a character \(\kappa\) gives the cocycle
with coordinate \(gv\) at \(g\) equal to
\(\kappa(s_{gv}^{-1}g s_v)\). This satisfies the cocycle rule by
multiplication. For an original cocycle \(f\), expanding \(f(g s_v)\)
shows that reconstruction differs by the coboundary of
\((f(s_v)_v)_v\). Take \(s_o=1\). The same proof applies orbit by
orbit on restriction to local groups.

For any other solution passing the tests, \(\kappa=b+b_0\) is a
character of \(G_K\). Apply the argument to the permutation module
on \(V\setminus\{0\}\). This module splits into the constants and
\(V\) via \(v\mapsto(\lambda_u(v))_u\), whose image is the sum-zero
plane. Thus \(\kappa\) corresponds to a binary character and a
\(V\)-class over \(\mathbb Q\). Locally their combined coordinates
on the stabilizers are \(b_u+(b_0)_u\), using one \(u\) per local
orbit. At \(\Sigma\) the scalar class therefore vanishes and the
\(V\)-class satisfies the base conditions except at \(p,p'\).
At all remaining places both are unramified, since inertia fixes all
three vectors and all three inertia coordinates vanish. Outside
\(\Sigma,q,r\) this uses that \(L\) is unramified there and the
valuations of both elements are even.

The scalar class is zero since \(\mathbb Q\) has no nontrivial
quadratic extension unramified at every finite prime. The \(V\)-class
is in the span of \(x_1,x_2\) by subtracting ramified coordinates and
using base vanishing. Its localization at \(q\) is zero. Consequently
\(b(\mathrm{Fr}_q)=b_0(\mathrm{Fr}_q)=\lambda_T C(\mathrm{Fr}_q)\).
The first value reads the residue of \(\beta\) at \(\mathfrak q_+\).
Its conjugate vanishes there, so this is the symbol of \(2A\).
The last value reads the sum of the two bits plus the reference
exponent by the relaxed local formula. This proves the sign identity.

More precisely restriction of \(\kappa\) to \(G_L\) measures
the change of the squareclass of \(\beta\). The possible
\(\kappa\)'s lie in the span of \(\lambda_T x_i|_{G_K}\).
These two characters are independent by simultaneous evaluation
on the residual kernel. Their sum is \(\Delta\), which spans the
kernel of restriction on all binary characters of \(G_K\). This
gives at most two squareclasses. For the other one, multiply by
a representative in \(K^\times\) of \(\lambda_T x_1|_{G_K}\).
The norm changes by a square, and \(b\) changes by this character
up to adding \(\Delta\). On stabilizers the change is the
corresponding projection of \(x_1\), since conjugating a cocycle
gives its transport up to a coboundary, killed by the projection.
Thus the local conditions persist. Restore the prescribed valuations
by a square as before.

### Size of the trace

At \(\ell=p,p'\) the field \(K\) has primes of degrees one and two.
The inertia of \(x\) takes values on the fixed line of Frobenius,
nontrivially. Projection by \(\lambda_u\) kills it exactly on the
singleton orbit. Thus \(L/K\) ramifies tamely at just the quadratic
prime there. The other ramified primes lie above fixed places and
have bounded discriminant exponents by the
[local different bound](HECKE_TWO_RANDOM.md#cancellation-when-both-primes-move).
Hence \(|D_L|\asymp_d(pp')^2\). The character of \(\beta\) is
unramified over \(p,p'\). Indeed every local \(y_\ell\) on inertia
is a binary multiple of \(x\) there, by the unique quadratic tame
quotient and the Frobenius fixed line. Therefore \(b_u\) kills the
kernel of \(\Delta\) on the corresponding inertia. This works at
both primes of \(L\) in a split fibre, since \(\chi\) is trivial
locally at \(p,p'\).

Write \((\beta)=\mathfrak a\mathfrak b^2\) with \(\mathfrak a\)
integral squarefree. At \(q,r\) all primes of \(K\) split in \(L\)
by the vanishing of \(x\) on the marked groups. Over each such prime
exactly one valuation is odd, by the norm. Thus
\(N\mathfrak a\asymp_d(qr)^3\asymp Y^6\).

Embed \(\mathfrak b^{-1}\) as a lattice in real dimension six,
scaling each archimedean coordinate of \(t\) by the square root
of the absolute value of the corresponding conjugate of \(\beta\).
Its covolume is
\(2^{-r_2}|D_L|^{1/2}(N\mathfrak a)^{1/2}\ll_d Y^5\)
by the discriminant determinant, with \(r_2\) complex places.
We seek \(t\) outside \(\mathfrak q_+\mathfrak b^{-1}\) of scaled
length \(O_d(Y)\). Such a \(t\) makes \(\beta t^2\) integral and
a unit at \(\mathfrak q_+\).

If a shortest nonzero vector is outside, it suffices, since its
length is \(O_d(Y^{5/6})\) by packing balls. Otherwise the shortest
length is \(\gg Y^{2/3}\), since for that vector
\(|N_{L/\mathbb Q}(\beta t^2)|\ge N\mathfrak a\cdot q^2\).
A translate of a cube of side \(MY\) contains \(\gg_d M^6Y\)
lattice points by averaging over a fundamental domain. An affine
\(K\)-line in these coordinates lies in a real three-dimensional
affine space and can contain only \(O_d(M^3Y)\) such points by
packing. For a sufficiently large constant \(M\), differences give
two \(K\)-independent vectors of length \(O_d(Y)\). Multiplying by
a fixed integral basis of \(K\) gives six real-linearly independent lattice
vectors of that size. They and the lattice points in their fundamental
parallelepiped generate the full lattice, so some such short vector
lies outside the proper sublattice.

Replace \(\beta\) by \(\beta t^2\), preserving its squareclass and
the odd valuation at \(\mathfrak q_-\). All conjugates are now
\(O_d(Y^2)\). The trace bound follows, and the norm gives
\(H=O_d(Y)\) at each embedding. Since \(qr\) is squarefree in
\(\mathcal O_K\), the integrality of \(qrH^2\) forces that of \(H\).
\(\square\)

This replaces the quartic spin by a residue of a bounded trace in
one fixed cubic field. The conic and the local conditions still vary
with the primes. No cancellation in the absolute estimate (8) of
[the four-cycle test](HECKE_TWO_FIXED.md#the-remaining-absolute-estimate)
is inferred from the height bound.

## A two-anchor formula for one absolute bit

Fix \(d\in Z\) and a cell as in
[the fixed-base law](HECKE_TWO_FIXED.md#common-vertices-across-different-bases).
Write \(x_b=x_{d,b}\), \(A=A_d\), \(B=B_d\),
\(V=E[2]\), and \(S=\{2,431,\infty\}\cup\{\ell:\ell\mid d\}\).
Use additive binary characters \(\chi_n\) of squareclasses, the binary
Weil pairing \(e\) on \(V\), and binary local invariants (read \(1/2\)
as one). Use additive bits also for the admissible signs of
[Koymans–Smith, Definition 2.2, Lemma 2.3 and Proposition 2.4](sources/koymans-smith-cubic-twist-pairing-2405.09311v1.pdf#page=7).
Thus a bracket \([a,b,c]\) below is zero for sign \(+1\), one for
sign \(-1\). We check admissibility before using these brackets.
Over \(\mathbb Q\) the input modules are \(\mathbb F_2,V,V\) with
product \(a\,e(b,c)\). Over the cubic field the three inputs are scalar
quadratic characters, identified with squareclasses.

At a vertex \(b\), let \(t_b\) generate the fixed line of the
transposition \(\sigma_b\), and write \(\lambda_b=e(t_b,-)\). Put
\[
 c_b=\lambda_b x_b(\mathrm{Fr}_b).
\]
This is well-defined even though \(x_b\) ramifies. Its inertia values
lie on the fixed line and adding a coboundary also changes the value
only by that line. In fact for \(2\widetilde t_b=t_b\) in \(G_d[4]\),
\[
 c_b=\lambda_b\big((\mathrm{Fr}_b-1)\widetilde t_b\big).
\]
The Kummer cocycle of \(t_b\) on the local ramified twist is nonzero
on inertia, since the original action is unramified and the twist
changes sign. It therefore generates the ramified Kummer line.
The possible sign on Frobenius adds just \(t_b\) to its value.
In particular \(c_b\) is fixed four-torsion Frobenius data.

Give \(b\) the type consisting of its local squareclasses on \(S\),
the local classes \(x_b|_S\), and \(c_b\). For a nonedge \(p,q\)
choose two further vertices \(s,r\), all four distinct, with
\[
\begin{gathered}
 \operatorname{type}(s)=\operatorname{type}(p),\qquad
 \operatorname{type}(r)=\operatorname{type}(q),\\
 A(p,s)=c_p,\qquad A(q,r)=c_q,\qquad
 A(i,j)=0\quad(i=p,s,\ j=q,r),\\
 (q/p)=(r/p)=(q/s)=(r/s).                                      \tag{R1}
\end{gathered}
\]
The last line uses Legendre symbols. It makes \(qr\) square at \(p,s\)
and \(ps\) square at \(q,r\), by reciprocity and the common residue
modulo eight.

Fix \(T\ne0\) in \(V\). Let \(K=\mathbb Q(T)\), the cubic subfield
fixed by its stabilizer in the residual group. For a \(V\)-cocycle
\(v\) write \(\nu_v=e(T,v)|_{G_K}\). Put
\[
 u=x_p+x_s,\qquad h=x_q+x_r,\qquad
 a=\nu_u,\qquad b=\nu_h .
\]
In a squareclass product we write \(a,b\) multiplicatively.

**Theorem 6 (A scalar diagonal over the cubic field).**
For any anchors as in (R1), one has
\[
 B(p,q)=[-pqrs\,ab,a,b]_K
          +L_g(C_p(g))+\rho(p)+\theta(q),\qquad g=\mathrm{Fr}_q. \tag{R2}
\]
Here the first bracket has pairwise disjoint ramification. Away from
two and infinity its first character ramifies exactly at the linear
primes over \(p,s,q,r\), the second at the quadratic primes over \(p,s\),
and the third at the quadratic primes over \(q,r\). The functions
\(\rho,\theta\) depend on only one moving vertex each for fixed anchors.
The cocycle \(C_p\) takes values in a fixed finite module, unramified
as a module outside \(S,r,s\). The cocycle is unramified outside
\(S,r,s,p\). The binary homomorphism \(L_g\) on the relevant subgroup
of coinvariants depends only on the action and fixed anchor data at
\(g\). Formulas for these objects are given below.

Anchors exist for every nonedge. For every integer \(M\ge1\) a fixed
finite list of anchor pairs, independent of \(Y\), suffices outside
a fraction \(O_d((63/64)^M)+o_{d,M}(1)\) of all ordered vertex pairs
in the cell in \((Y,2Y]\), counting only uncovered nonedges as failures.
The three scalar inputs still share rational primes. Disjoint supports
over \(K\) do not provide three independently varying inputs.

### Choosing the anchors

Each type is a Frobenius test in a fixed finite Galois field unramified
outside \(S\). For the old localizations use
[the complementary Lagrangians and (3)](HECKE_TWO_RANDOM.md#local-switches-and-the-old-classes).
Against any fixed list of distinct old vertices, the new prime's
adjacency bits and its Legendre signs at the old vertices are independent
fair bits in each occurring type. Indeed in the joint quotient inertia
at one old vertex fixes the type field and all other old data. It
acts by a nonzero translation on that singleton and changes its own
Legendre sign. Products of two conjugates give every translation in
\(V\) with that sign fixed, since \(S_3\) permutes the three nonzero
vectors. This gives independent translations and sign changes.
Use the binary coinvariants and Chebotarev as in
[the evaluation argument](HECKE_TWO_FIXED.md#common-vertices-across-different-bases).
Every occurring type has positive prime density. Thus for given
\(p,q\) choose \(s\) and then \(r\) meeting (R1).

Alternatively, for each pair of types and sign \(\varepsilon=\pm1\),
choose \(M\) disjoint pairs \(s,r\) of these types with \(A(s,r)=0\)
and \((r/s)=\varepsilon\), avoiding all earlier choices. For independent
\(p,q\) of the indicated types, demand
\[
 A(p,s)=c_p,\ A(p,r)=0,\ (r/p)=\varepsilon,\qquad
 A(q,r)=c_q,\ A(q,s)=0,\ (q/s)=\varepsilon .
\]
By the evaluation just proved, each pair succeeds with limiting
probability \(1/64\), independently for this fixed list. Here reciprocity
allows either orientation of a Legendre sign. Natural densities give
the corresponding interval proportions. Exclude failures for **either**
sign before testing the actual \((q/p)\) and \(A(p,q)\).
The union bound and negligible collision probability prove the stated
coverage. The first successful choice for a given sign and types uses
only tests on the individual vertices.

### Local tests and primitives

Use \(\alpha=\chi_{ps},\ \beta=\chi_{qr}\) and
\(\Sigma=S\cup\{p,s,q,r\}\). Over \(\mathbb Q\) we use the following admissible triples.
\[
 (\beta,x_p,h),\quad(\beta,x_s,h),\quad(\beta,u,h),
                    \quad(\alpha,u,h),\quad(\alpha,h,u).         \tag{R3}
\]
On \(S\), \(\alpha,\beta,u,h\) vanish locally as classes. At \(p,s\)
the classes \(\beta,h\) vanish, and at \(q,r\) the classes
\(\alpha,x_p,x_s,u\) vanish. At \(p,s\) the only additional cup test
needed is \(\alpha\smile u=0\). Pair against \(t_i\) for \(i=p,s\).
The resulting second character \(e(t_i,u)\) is unramified and has
Frobenius value \(c_i+A(p,s)=0\). This proves the test by local duality.
The same reasoning gives \(\beta\smile h=0\) at \(q,r\).
Elsewhere all modules and inputs are unramified and local two-cups vanish.

Here and below a triple can be evaluated on the enlarged set \(\Sigma\)
or its places upstairs. At a place added to the minimal bad set the
primitive in Definition 2.2 is unramified with unit values. If an input vanishes
locally the correcting cochain of Definition 2.2 can also be taken
unramified with unit values, using a local zero-cochain. Their difference
has invariant zero (unramified local units have vanishing second
cohomology, as in the proof of Proposition 2.4). In every use below
some input does vanish at every added place. We may then replace the
primitive of Definition 2.2 by any global primitive unramified with unit values
outside the enlarged set. The difference is a global Brauer cocycle,
with zero invariant outside that set, so
[reciprocity, Theorem 4](https://www.numdam.org/article/AST_1992__209__215_0.pdf#page=6)
preserves the answer.

We use two elementary facts about primitives. For scalar binary
two-cocycles, local exactness gives global exactness by Kummer theory
and the same Brauer theorem. The same holds for \(V\), since
\[
       v\longmapsto(e(t,v))_{t\in V\setminus\{0\}}
\]
identifies \(V\) with the sum-zero direct summand of the three-letter
permutation module \(\operatorname{Ind}_K^{\mathbb Q}\mu_2\). Apply
Shapiro and Brauer injectivity over \(K\). When the right side is
unramified away from a finite set containing \(S\), we may keep a
primitive unramified there. At each of the finitely many extra primes
subtract locally an unramified primitive first (the unramified quotient
has cohomological dimension one). The unwanted inertia is that of a
local one-cocycle. In the scalar case remove it by the quadratic
character of that prime. For \(V\), prescribe the corresponding local
classes modulo the unramified lines or planes at all extra primes at
once, and subtract a global cocycle realizing them. Such a cocycle
unramified outside \(S\) and the extra primes exists by the same
complementarity over this enlarged set, since the original base
Selmer group vanishes. At three-cycles there is nothing to prescribe.
After killing inertia the primitive is unramified by its differential.

### Removing one moving twist

Fix cocycles for the anchor classes. For each \(p\) choose a
representative \(x=x_p\) vanishing on a marked decomposition group at
\(r\), possible by (R1). Use a
[relaxed lift](HECKE_TWO_FIXED.md#a-cochain-for-a-difference)
\(z\) of \(x\) on \(G_d^{(pr)}[4]\), four-Kummer off \(r\) and
unramified \(V\)-valued at \(r\). Write \(\partial_n\) for the
differential in the action on \(E^{(n)}[4]\), identifying the
underlying groups by twisting. Choose scalar primitives
\[
           \partial\gamma_j=x\smile x_j,\qquad j=q,r,
\]
with the cup using \(e\). At \(S\) use Kummer isotropy, at \(p,j\)
the nonedge conditions, and elsewhere unramifiedness. Take
\(\gamma_j\) unramified outside \(S,p,j\). We can make
\(\gamma_r\) unramified at \(r\) as well, since \(x\) vanishes there
as a cocycle. The choices for \(r\) are independent of \(q\).

At the marked place over \(q\) write \(x=\partial P\) locally,
\(P\in V\), and take \(2\widetilde P=P\). Put \(P_q=P,\ P_r=0\).
For \(y=x_q,x_r,h\) use \(\gamma_y=\gamma_q,\gamma_r,\gamma_q+\gamma_r\)
respectively, so \(\partial\gamma_y=x\smile y\). Put
\[
  \Lambda(y)=\sum_{i=q,r}\operatorname{inv}_i
             \left(\beta\smile(\gamma_y-P_i\smile y)\right).
\]
The inner difference is a local character. By Definition 2.2,
\(\Lambda(h)=[\beta,x,h]\) using primitive \(\beta\smile\gamma_h\).
At \(\Sigma\setminus\{q,r\}\) take the zero trivialization of \(\beta\).
At \(q,r\) trivialize \(x\) by \(P_i\). Cup-product signs disappear
in \(\mu_2\). For \(y=x_r\) both inner characters are unramified,
so
\[
       \Lambda(x_r)=(\gamma_r-P\smile x_r)(g)
                                 +\gamma_r(\mathrm{Fr}_r).
\]

In [Morgan–Smith, Definition 3.2](https://arxiv.org/pdf/2103.08530v3#page=11)
for \(B(p,q)\) take the global cochain \(z\). Its new differential
is \(\beta\smile x\), since a sign change adds the double of a
four-torsion point. Take primitive \(\beta\smile\gamma_q\).
At \(S,p\) use \(z\) itself locally, since the ratio is square.
At \(r\) use zero. The unramified discrepancy there pairs to zero
with \(x_q\). At \(q\) use the local Kummer coboundary
\(\partial_{dpq}\widetilde P\). Its discrepancy is
\[
 z-\partial_{dpq}\widetilde P
       =(z-\partial_{dpr}\widetilde P)+\beta\smile P .
\]
The first term is an unramified \(V\)-cocycle and pairing it
against \(x_q\) reads its binary Frobenius coordinate. At all
other places choose genuine unramified local four-Kummer lifts
of the chosen representative. The local formula gives unramified
two-cocycles, with zero invariant. Consequently
\[
 \begin{aligned}
 B(p,q)
 &=\lambda_q((z-\partial_{dpr}\widetilde P)(g))+\Lambda(x_q)\\
 &=\lambda_q((z-\partial_{dpr}\widetilde P)(g))
      +[\beta,x,h]+(\gamma_r-P\smile x_r)(g)+\gamma_r(\mathrm{Fr}_r).
 \end{aligned}                                                    \tag{R4}
\]

### The second anchor and the fixed module

Choose \(U\) with \(\partial U=\alpha\smile u\), unramified outside
\(S,p,s\), using (R3) and the primitive argument. This is a choice
depending on \(p\) and the anchors alone. Then
\[
       [\alpha,u,h]=\lambda_q U(g)+\lambda_r U(\mathrm{Fr}_r).
\]
Indeed use primitive \(U\smile h\). At \(S,p,s\) write
\(h=\partial H\) locally. Subtracting the local correction
\(\alpha\smile u\smile H\) gives the coboundary of \(U\smile H\).
At \(q,r\), \(\alpha=0\) locally and the unramified \(U\)
pairs with the ramified generator \(h\).

For fixed \(s,r\) put \(D=E^{(dsr)}\). On
\(\mathcal W=D[4]\oplus\mathbb F_2\oplus\mathbb F_2\) take the action
\[
        g(Z,j,b_0)=
        (g_D Z+j x_s(g),\ j,\ b_0+e(x_r(g),g(2Z))).
\]
The cocycle laws for \(x_s,x_r\) give the group law since
\(2x_s=0\). Define pointwise
\[
 C_p=(Z,\alpha,\Gamma),\qquad
 Z=z-U+\alpha x_s,\qquad
 \Gamma=\gamma_r+e(x,x_r).
\]
Here \(\partial_{dsr}z=\alpha\smile x\) and \(2Z=x\).
The pointwise product rule gives
\(\partial_{dsr}Z=x_s\smile\alpha\) and
\(\partial\Gamma=x_r\smile x\). These identities make \(C_p\)
a cocycle in \(\mathcal W\), unramified outside \(S,p,r,s\).

For \(g\) at \(q\) and a vector \((Z_0,0,b_0)\) satisfying
\(2Z_0=(\sigma_q-1)P\), set
\[
 L_g(Z_0,0,b_0)=
    \lambda_q\big(Z_0-(g_D-1)\widetilde P\big)
                   +b_0+e(gP,x_r(g)).
\]
Changing the half by an element of \(V\) does not affect the
projection. Replacing \(P\) by \(P+t_q\) changes the answer by
\(c_q+A(q,r)=0\), since the extra twist by \(sr\) adds at most
\(t_q\) in the calculation of \(c_q\). Adding choices proves
additivity. The indicated subgroup contains \((g-1)\mathcal W\)
and \(L_g\) kills it. Indeed for \((g-1)(Z_1,j,b_1)\) take
\(\widetilde P=Z_1\). The two pairing terms cancel, leaving
\(j\lambda_q x_s(g)=jA(s,q)=0\).

Now \(\alpha\) vanishes at \(q\), so \(C_p(g)\) lies in the indicated
subgroup and \(g_D=g_{dpr}\). Also
\((\gamma_r-P\smile x_r)(g)=\Gamma(g)+e(gP,x_r(g))\).
Substituting in (R4) and using trilinearity gives
\[
 B(p,q)=[\alpha+\beta,u,h]+L_g(C_p(g))+\rho(p)+\theta(q),
 \quad
 \rho(p)=\gamma_r(\mathrm{Fr}_r)+\lambda_r U(\mathrm{Fr}_r),
 \quad
 \theta(q)=[\beta,x_s,h].                                       \tag{R5}
\]
The row and column functions are for the fixed ordered anchors.
All inputs to \(L_g\) are unramified at \(q\), and the formula
works at any marking above \(q\). In particular the value on
\(C_p(g)\) is invariant under change of marking by (R5), since
the other terms there are. One can therefore choose a single
representative of each Frobenius class in the fixed module action
and evaluate the cocycle at a lift giving that representative.
The action records \(\sigma_q,g_D,x_r(g),x_s(g)\), so the test
on the coinvariants uses only this fixed finite quotient. The
cocycle itself still varies with \(p\).

### Projection to the cubic field

In (R5) first split the bracket into \([\beta,u,h]\) and
\([\alpha,h,u]\), using symmetry. Each has the form
\([\xi,v,y]\) with \(\xi\) ramified at two of the four vertices,
\(v\) locally trivial there, and both \(\xi,y\) locally trivial
elsewhere in \(\Sigma\). We claim
\[
             [\xi,v,y]=[\xi|_{G_K},\nu_v,\nu_y]_K .              \tag{R6}
\]
At either ramified vertex \(i\), \(y\) has inertia generator
\(t_i\) and \(\lambda_i y(\mathrm{Fr}_i)=0\) by (R1).
In the three-letter module the linear prime corresponds to \(t_i\),
so \(\nu_y\) vanishes there. At the quadratic prime \(\nu_y\)
agrees with \(\xi\). Both are ramified on the quadratic tame
quotient, and both are zero on squared Frobenius, since
\((1+\sigma_i)y(\mathrm{Fr}_i)=0\). Their cup vanishes there,
as \(-1\) is a square in this unramified quadratic local extension
and \((z,z)=(z,-1)\) for the quadratic Hilbert symbol. This last
identity follows since \(-z\) is a norm from adjoining \(\sqrt z\).
The remaining local conditions over \(K\) follow from the indicated
trivial restrictions. This proves admissibility.

To verify (R6) also on the level of primitives, take \(D_1\) with
\(\partial D_1=\xi\smile v\) unramified outside \(\Sigma\), as above.
Use \(D_1\smile y\) on the left and
\(e(T,D_1)|_{G_K}\smile\nu_y\) on the right. Where \(\xi,y\)
vanish locally take the zero trivialization of \(\xi\). Each
contribution there vanishes. At a ramified vertex write
\(v=\partial P_i\) locally. The corrected cup is now
\[
                     (D_1-\xi\smile P_i)\smile y.
\]
The two inputs are actual local cocycles. Their pairing is the
sum of the local scalar pairings on the two orbits, by local
Shapiro with the dot product, whose restriction to the sum-zero
submodule is \(e\). See
[Morgan–Smith, Definition 4.3, Proposition 4.4 and Lemma 4.12](https://arxiv.org/pdf/2206.13403#page=12).
For precision on the differing embeddings, if \(l\) is local,
\(g'=\tau l\tau^{-1}\) and \(P'_i=\tau P_i+v(\tau)\), the new
trivialization satisfies \(v(g')=(g'-1)P'_i\). The cochain rule gives
\[
 D_1(g')+\xi(g')g'P'_i
 =\tau(D_1(l)+\xi(l)lP_i)
        +(g'-1)\big(D_1(\tau)+\xi(\tau)\tau P_i\big).
\]
Thus on each stabilizer the projected corrected class really is
the one obtained using \(T\) over \(K\), up to a coboundary.
This proves (R6). Combining the two scalar brackets gives
\([pqrs,a,b]_K\).

### Separating the ramification

Over \(K\) put \(A_1=\chi_a,\ B_1=\chi_b,\ \kappa=\chi_{-1}\).
We verify the sign in the replacement of \(pqrs\) by \(-pqrs\,ab\).
The characters \(A_1,B_1\) vanish above \(S\). Above \(p,s\)
\(B_1\) vanishes, and \(A_1\) can be nontrivial only at the
quadratic primes, where \(\kappa=0\). Above \(q,r\) interchange
\(A_1,B_1\).
Thus the brackets below are admissible and
\[
       [\kappa+A_1,A_1,B_1]_K+[A_1,B_1,B_1]_K=0.                 \tag{R7}
\]
To see this, choose a binary cochain \(\gamma\) with
\(\partial\gamma=A_1\smile B_1\) by Brauer injectivity over \(K\).
Take the \(0,1\) lifts of \(\gamma,A_1\) in
\(\mu_4=\mathbb Z/4(\kappa)\), and of \(B_1\) in the trivial
\(\mathbb Z/4\). Then
\[
 E_1=\tfrac12\big(\partial\widetilde\gamma-
                       \widetilde A_1\smile\widetilde B_1\big)
\]
is binary and has differential
\((\kappa+A_1)\smile A_1\smile B_1+A_1\smile B_1\smile B_1\).
Indeed the lifted character differentials divided by two are
\((\kappa+A_1)\smile A_1\) and \(B_1\smile B_1\).

At places above \(\Sigma\) one of \(A_1,B_1\) vanishes identically.
Both symbols allow zero local correction there, and \(E_1\) represents
the connecting image of the local character \(\gamma\) for
\(\mu_2\to\mu_4\to\mu_2\). This is zero since the map
\(H^1(\mu_4)\to H^1(\mu_2)\) is surjective by Kummer theory.
Elsewhere, if \(\gamma\) is ramified, compare it locally to an
unramified primitive of \(A_1\smile B_1\). Their difference is a
character, so the change in \(E_1\) again has trivial class by this
connecting map. The difference between \(E_1\) and the sum of the
two primitives from Definition 2.2 is therefore a global Brauer cocycle of
zero invariant outside the enlarged set. Reciprocity proves (R7).

By symmetry and trilinearity (R7) reads \([-ab,a,b]_K=0\).
Adding this to \([pqrs,a,b]_K\) gives (R2).
The local descriptions used in (R6) show that \(pqrs\,ab\)
is locally square at each moving quadratic prime and has odd
valuation at each moving linear prime. Multiplication by \(-1\)
preserves these properties. This proves the claimed support
description and completes the formula. \(\square\)

### A sufficient bilinear estimate for the fixed-base limit

For clarity, fix a pair of types, a sign \(\varepsilon\), and one
fixed ordered anchor pair \(s,r\) chosen above. On the cell in
\((Y,2Y]\), form the matrix
\[
  F_{s,r,\varepsilon}(p,q)=
   {\bf1}_{\text{prescribed types, (R1), }(q/p)=\varepsilon}
     (-1)^{[-pqrs\,ab,a,b]_K+L_{\mathrm{Fr}_q}(C_p(\mathrm{Fr}_q))}.
\]
It is zero off the indicated domain, including the diagonal.
All objects in its exponent can be chosen without knowing the
absolute bit on the pair. The two remaining signs in (R2) are
separate vertex weights.

For the product law in this fixed cell it suffices to show
\(\|F_{s,r,\varepsilon}\|_\square=o(1)\) for every such **fixed**
choice. Indeed take the finite lists for \(M\), applying the
criterion separately for both signs. Within each prescribed sign
and pair of types, preventing success at earlier anchor pairs
multiplies the matrix by a product of at most \(M-1\) factors
\(1-f(p)g(q)\) with binary functions on the individual vertices.
Expand this product. Each separated weight costs at most one copy
of the assumed cut bound, and the factors from \(\rho,\theta\)
are harmless. Thus the covered part of \(W_d\) has cut norm
\(o_{d,M}(1)\). The remaining part costs at most
\(O_d((63/64)^M)+o_{d,M}(1)\) by its support. Let \(Y\) tend to
infinity first and then \(M\) to infinity. Now use the
[cut criterion](HECKE_TWO_FIXED.md#why-the-upper-bound-suffices).

The unresolved dependence is visible in (R2). The linear prime
in the first input and the quadratic prime in another input
lie over the same moving rational prime. A bound for three freely
varying squareclasses does not give the needed saving on this
restricted family merely by permitting bounded pair weights.
