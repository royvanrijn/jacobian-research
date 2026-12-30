# Goldfeld densities and the full Selmer tower in one prime interval

Choose a uniform $k$-element subset of **all** primes in $[X,2X]$.
Write $P$ for their product and fix either sign $\delta=\pm1$.
Assume $k\to\infty$ and either of the following bounds.
\[
 \begin{array}{ll}
 \text{(U)}&\log k=o(\log X),\\
 \text{(D)}&k=o(\sqrt X/(\log X)^2)
                 \quad\text{assuming Dedekind ERH}.
 \end{array}                                                       \tag{1}
\]
Range (U) includes $k=o(\log X)$ and every fixed positive power of $\log X$.
It requires no Riemann hypothesis. For (D) the external input is
[OpenAI, 11 December 2026, Theorem 1.1](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L104-L107),
that all zeros of every Dedekind zeta function in the open critical
strip lie on its middle line. We state this implication separately.

Use the squareclass
$D=\delta P$ even when $D\equiv3\bmod4$. There is no condition on
the factors at two, on their residual types or on an initial Selmer space.

For an elliptic curve $E/\mathbb Q$ write $E_D=E^{(D)}$ and put
\[
 F_j(B)=2^{j-1}\operatorname{Sel}_{2^j}(B/\mathbb Q)
           \ \subseteq\ \operatorname{Sel}_2(B/\mathbb Q),\qquad
 d_j=\dim_{\mathbb F_2} F_j(E_D).
\]
Write $T(m,r)$ for the nullity law of a uniform alternating $m$ by $m$
matrix over $\mathbb F_2$, including $T(0,0)=1$. Set
\[
 \pi_r=c\,\frac{2^{-r(r-1)/2}}{\prod_{i=1}^r(1-2^{-i})},
 \qquad r\ge0,\qquad \sum_r\pi_r=1.                              \tag{2}
\]
The two parities each have mass $1/2$.

For explicit probabilities $T(m,r)=0$ unless $m-r=2b\ge0$. Otherwise
\[
 T(m,r)={m\brack r}_2\,2^{\binom{2b}{2}-\binom m2}
                        \prod_{i=1}^{b}(1-2^{1-2i}).
\]
The binary Gaussian binomial counts the choices of radical. On the
quotient a perfect form must pair its first vector nontrivially.
This has probability $1-2^{1-2b}$ for $b>0$. Given that row, choose
a partner and a basis for the rest of the row kernel modulo the
first vector. Making those basis vectors orthogonal to the partner
by adding the first vector leaves their mutual entries independent
and uniform. Induction gives the product.

**Theorem (Selmer tower in one interval).**
For $E=[1,-1,1,-9,-8]$, the law of the **entire sequence**
$(d_1,d_2,\ldots)$ converges in total variation to the chain starting
with $\pi$ and using $T$ at every subsequent step. Thus for each
nonincreasing sequence $r_1,r_2,\ldots$ its limiting mass is
\[
                   \pi_{r_1}\prod_{j\ge1} T(r_j,r_{j+1}).         \tag{3}
\]
The same result holds for every fixed elliptic curve over $\mathbb Q$
with image $S_3$ on $V=E[2]$ and multiplicative reduction of odd
minimal discriminant valuation at some odd prime. For arbitrary
$S_3$ image the same transitions hold with the parity weights
[specified below](#the-parity-weights).

The limiting full $2^\infty$-Selmer corank is the parity of the first
state, read as zero or one. In particular its two frequencies for the
431 curve are $1/2,1/2$. This assertion and (3) use no rank converse.

**Corollary (Ranks and finite groups).**
With the [pointwise low-corank converse](sources/openai-selmer-converse-every-prime-2026-10-07.pdf)
of OpenAI, Theorem 1.1, p. 3, at $p=2$, the Mordell–Weil and analytic
ranks both equal zero on a proportion tending to $1/2$ and both equal
one on a proportion tending to $1/2$ in the balanced case above.
Higher ranks have density zero, and the whole Tate–Shafarevich group
is finite on a set of density one. Every fixed positive real moment
of the Mordell–Weil rank tends to $1/2$, including the mean.

For $b=0,1$ and $H=\bigoplus_{j=1}^h(\mathbb Z/2^j)^{a_j}$ put
$r_i=b+2\sum_{j\ge i}a_j$. The limiting probability of rank $b$ and
$\operatorname{Sha}[2^\infty]\simeq H\oplus H$ is (3), with the
product ending at $h$. This includes $h=0$. In the general case replace
$\pi$ in (3) by the stated parity mixture and $1/2$ for the moment
limit by the odd weight.

For $k=X^{o(1)}$, the [analytic moment theorem](HECKE_DYADIC_ZEROS.md#conclusions)
gives the same limits for all positive real powers of the analytic
rank, and convergence of every fixed exponential moment, assuming
also the December elliptic RH statement. Its large sieve proof
avoids a separate Dedekind ERH input in this range. The
[low-zero laws](HECKE_DYADIC_ZEROS.md#the-diagonal-and-the-orthogonal-kernels)
include all fixed levels with total Fourier support at most $1/2$
and use symmetric-square nonvanishing. The
[joint law](HECKE_DYADIC_ZEROS.md#conditioning-on-selmer-dimensions)
uses Dedekind ERH and a smaller support depending on Selmer depth.

## What changes in a single interval

[Smith, Assumption 1.1(1), Definition 1.4 and Theorem 1.5](https://arxiv.org/pdf/2207.05674#page=4)
give (3) for ordinary integer twists ordered by absolute value.
Here $E(\mathbb Q)[2]=0$, but at any height $Y$ covering our products
the family has relative size at most
$\binom{M}{k}/X^k\le(C/(k\log X))^k$, with $M$ the interval prime
count. The height theorem gives no relative estimate on this scale.
[Klagsbrun–Mazur–Rubin, Theorem A and Proposition 2.4](https://arxiv.org/pdf/1303.6507#page=2)
give the first equilibrium law with their fan ordering and iterated
limits. We use the same one-coordinate transition, with a coupling
estimate for a bounded initial block.

There are two different random matrix operations here. During the
construction of the first matrix we add coordinates, so the kernel
can grow or shrink. After descent we put a fresh alternating form on
that kernel and pass to its radical. Three steps connect them.

* The [single parity field](../combinatorics/THETA_INTERVALS.md#a-single-parity-field)
  reads a binary sum of transposition entries in degree 24. A character
  of a whole new block needs at most two sums, even at a split prime.
  We count exceptional fields by the number of interval primes they
  actually ramify at. This gives range (U) without any Riemann
  hypothesis.
* In the [fixed-$\lambda$ construction](HECKE_FIXED_LAMBDA_SHA.md#the-first-random-matrix)
  the number of active primes is bounded and their sizes are separated.
  Here a product of three-cycle primes supplies all the split blocks.
  We control the rank of the new rows on the **current radical**.
  Only the last few blocks need to approach the uniform transition.
* The [interval comparison](HECKE_DYADIC_SUBSETS.md#from-higher-pairings-to-the-last-prime)
  uses a fixed plane. Here the space varies. We truncate its dimension
  and vary a **product** of auxiliary primes at each comparison.
  Matching its local signs costs up to $2^k$ in inverse density.
  On the last product the pairing is a sum of single-prime terms,
  so the saving for each odd Fourier character is raised to the
  number of factors. Only one quadratic extension per comparison
  enters the geometric argument, regardless of that number.

## A uniform prime estimate on random supports

Fix a degree bound $B$ and a finite set of places $\Sigma$ containing
$2,\infty$. An interval support $L$ is a set of at most $2k$ interval
primes. For all sufficiently large $X$ these are outside $\Sigma$.

**Lemma (Exceptional supports in (U)).**
There is a hereditary class of good supports (closed under taking
subsets) with the following properties.

1. For a good $L$, any Galois field $K/\mathbb Q$ of degree at most
   $B$ unramified outside $\Sigma\cup L$, and any class function $f$
   of modulus at most one on its group $G$,
   \[
     \frac1M\sum_{q\in[X,2X],\ q\ {\rm prime},\ q\notin L}
         f(\operatorname{Fr}_q)
       =\frac1{|G|}\sum_{g\in G} f(g)+O(e^{-c\sqrt{\log X}}).       \tag{4}
   \]
2. A support drawn in $2k$ or fewer positions fails goodness
   with probability $O(X^{-1/2})$ if each draw, given the past, has
   point masses at most $C/M$, for a fixed $C$. Repetitions may be
   collapsed to a single prime.

Constants can depend on the fixed data. In particular we may draw
without replacement from any prescribed sequence of fixed positive
density prime classes, using their interval populations.

**Proof.** By the local different bound $e-1+e v_p(e)$ at
ramification index $e$, a degree at most $B$ field ramified outside
$\Sigma$ at exactly $s\ge1$ interval primes and nowhere else has
absolute discriminant at most $X^{As}$ for fixed $A=A(B,\Sigma)$.
For $s=0$ the bound is constant. Choose fixed $0<\epsilon<1$ with
$2A\epsilon<1/4$. Use the bad Galois extensions of
[Lemke Oliver–Smith, Definition 1.8 and Theorem 1.9](https://arxiv.org/pdf/2405.08383#page=3)
over $\mathbb Q$ at this $\epsilon$. For $s\ge1$ at most
$X^{2A\epsilon s}$ such fields meet the preceding bound, uniformly
in $s$. Indeed both the extra exponent $O_B(1/\sqrt{\log\log\Delta})$
in their estimate and the logarithmic factor are absorbed for every
$\Delta=X^{As}\ge X^A$.

Forbid a support only when it contains **all** the moving ramified
primes of one such bad field with $s\ge1$. For any specified set of
$s$ primes, summing over injections into the positions bounds its
inclusion probability by $(C'(k+1)/M)^s$. Thus the total probability
removed is at most
\[
            \sum_{s\ge1}\left(X^{1/4} C'(k+1)/M\right)^s
                         \ll X^{-1/2}.
\]
This proof does not make the remaining draws independent. We always
average over the original sampling law and charge bad supports as
errors.

Every bad Galois subfield of a field in (4) now has bounded discriminant.
Apply [Lemke Oliver–Smith, Theorem 6.7](https://arxiv.org/pdf/2405.08383#page=39)
at both endpoints. In (U), $\log\Delta\ll(k+1)\log X=X^{o(1)}$,
so both exceed $(\log\Delta)^{2+B/(2\epsilon)}$. For each bad subfield $L'$
the condition $\log X\gg_B(\log(3\Delta_{L'}))^2$ holds, and the
finitely many possible exceptional zeros have fixed positive gaps
from one, eventually exceeding $1/(40\sqrt{\log X})$.
Subtract the class counts, sum over at most $B$ classes, and absorb
endpoints and the omission of $O(k+1)$ primes. This proves (4).

**Uniform estimate in (D).** Take every support to be good.
In (4) replace the error by
\[
                  O_{B,\Sigma}\big((k+1)(\log X)^2/\sqrt X\big).
\]
Indeed [Grenié–Molteni, Corollary 1.2 for $\pi_C$](https://arxiv.org/pdf/1709.07609v3#page=3)
under Dedekind ERH gives an error
$O(\sqrt X(\log\Delta_K+[K:\mathbb Q]\log X))$ per class at
each endpoint for the unramified prime counts over $\mathbb Q$.
Use the same estimate for $\mathbb Q$ itself to replace the integral
by the actual prime count. The preceding discriminant bound and
$M\asymp X/\log X$ give the claimed error, including the omission
of $O(k+1)$ primes.
This does not require Artin holomorphy.

In either range we may restrict the new prime to a fixed Frobenius
cell of positive density. Include its field before fixing $B$ and
divide by the cell proportion. Deleting any further $O(k)$ primes
costs $O((k+1)/M)$. For every fixed degree bound, eventually all
these errors for individual tests are bounded by
\[
 \eta=\begin{cases}
     \exp(-(\log X)^{1/4})&\text{in (U)},\\
     ((k+1)(\log X)^2/\sqrt X)^{1/2}&\text{in (D)}.
 \end{cases}
\]
Here and below we use the appropriate bound for the route chosen.
In particular $\eta\to0$, $k^2/M=o(1)$, and
\[
 H=4+\left\lceil\frac{4k}{\log(1/\eta)}\right\rceil=o(k),
 \qquad 2^k\eta^{H/2}\le\eta^2 e^{-(2-\log 2)k}=o(1).             \tag{4a}
\]

### Products with prescribed signs

Let $L$ be a good support of size at most $k$. Each of $H$ primes
will be drawn from its own prescribed positive density cell in
a fixed Galois field unramified outside $\Sigma$, omitting $L$.
A **bundle** is the ordered list, also denoted by its product $w$
when used as an integer. Prescribe
$\lambda_L(w)=((w/p))_{p\in L}$ arbitrarily.

First draw independently with replacement. A nontrivial character
of $\lambda_L$ for a single prime is a quadratic character ramified
at a nonempty subset of $L$, hence independent of the fixed field.
Include this quadratic extension in the degree bound. By (4) and
its version in (D), the single-prime mean has modulus at most $\eta$.
Consequently any $j\ge H/2$ independent factors have each product
label with probability
\[
             2^{-|L|}(1+O(2^k\eta^{H/2})).                       \tag{4b}
\]
Indeed inversion sums at most $2^{|L|}-1$ errors of size $\eta^j$.
This holds also with additional fixed exclusions of size $O(k)$.

Conditionally on a label of the whole bundle, any specified values
of $a\le H/2$ positions have probability at most $2(C/M)^a$
for some fixed $C$. Apply (4b) to the remaining factors and divide
by the full label probability. The same comparison for the event
of equality of two positions bounds its probability by $O(1/M)$.
Hence internal collisions cost $O(H^2/M)$ conditionally as well.
After requiring distinct primes each label still has probability
$2^{-|L|}(1+o(1))$, uniformly, and the bound on prescribed
positions holds with an enlarged constant. The same statements
hold for a subset of the signs by using that subset in the proof.
All degree bounds here and below are fixed before $X$ varies.

## The first Selmer matrix

Fix an $S_3$ curve $E$. Use
[Mazur–Rubin, Theorem 1.5](https://arxiv.org/pdf/0904.3709#page=3)
with $r=0$ to choose **one** twist $A=E^{(a)}$ with
$\operatorname{Sel}_2(A)=0$. The ground field has a real embedding
and there is no rational two-torsion. The squarefree $a$ stays fixed.
Thus $E_D=A^{(aD)}$. Include in $\Sigma$ the bad primes of both curves,
the divisors of $a$, two and infinity. Take
\[
 m=8\prod_{\ell\in\Sigma,\ \ell\ {\rm odd\ prime}}\ell,\qquad
 G_m=(\mathbb Z/m)^\times .
\]
The sign character $\chi$ of the residual field is quadratic on
$G_m$, since its quadratic field ramifies only in $\Sigma$.
Sample an ordered tuple of distinct interval primes and forget
the order at the end. Call the list of their individual residues
modulo $m$ and residual conjugacy types the profile. Each possible
single-prime cell has fixed positive density by (4) for
$\mathbb Q(V,\zeta_m)$. Conditional on a feasible profile, sample
uniformly without replacement in each cell. The type probabilities
before conditioning are $1/2,1/6,1/3$ for transposition, identity
and three-cycle, up to $O(\eta)$.

Call the first two types active and the third auxiliary. Write
$b_p=\dim V^{\operatorname{Fr}_p}$, respectively $1,2,0$, and put
$n=\sum_{p\mid P} b_p$. The profile fixes $u=P\bmod m$ and all
target Kummer images $L_v$ of $E_D$ at $v\in\Sigma$. Let $L_v^0$
denote the images for $A$, and set
\[
 I_v=L_v^0\cap L_v,\qquad
 h=h_\delta(u)=\sum_{v\in\Sigma}\dim(L_v^0/I_v).                   \tag{5}
\]
In particular $h$ is bounded even when $n$ tends to infinity.

### Reduction at all fixed places

Use the common local quadratic forms on $H^1(\mathbb Q_v,V)$ of
[Klagsbrun–Mazur–Rubin, Definition 3.3(iii), opening of §5 and Lemmas 5.2 and 5.4](https://annals.math.princeton.edu/wp-content/uploads/annals-v178-n1-p05-p.pdf#page=13).
All twist Kummer images are totally singular Lagrangians and the
sum of the quadratic values of a global class is zero. At each
fixed place reduce to $I_v^\perp/I_v$ with transverse Lagrangians
$L_v^0/I_v,L_v/I_v$. The quadratic form descends since $I_v$
is totally singular. This includes the ramified unit twists at two.

Away from $\Sigma$ and the active primes the local conditions agree.
Indeed they are unramified at places of good odd reduction for both
curves and $H^1(\mathbb Q_p,V)=0$ at the three-cycles. At an active
$p$ the base condition $U_p$ is the unramified one, of dimension $b_p$.
Take as complement $R_p$ the condition of $A^{(p)}$. Each ramified
twist condition is transverse to $U_p$ by
[Mazur–Rubin, Lemmas 2.2, 2.10 and 2.11](https://arxiv.org/pdf/0904.3709#page=7).
A totally singular complement is the graph over $R_p$ of an
alternating matrix in dual bases. Hence it is unique if $b_p=1$.
If $b_p=2$, the two ramified squareclasses give different complements by
[Klagsbrun–Mazur–Rubin, Proposition 5.8](https://annals.math.princeton.edu/wp-content/uploads/annals-v178-n1-p05-p.pdf#page=16).
The second graph has matrix $J=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)$.

Relax the conditions for $A$ at $\Sigma$ and the active primes.
Projection of global relaxed classes to the direct sum of the local
quotients by the base conditions is an isomorphism. Its kernel is
$\operatorname{Sel}_2(A)=0$, and the dimensions agree by
[Mazur–Rubin, Lemma 3.2](https://arxiv.org/pdf/0904.3709#page=8)
since the strict space is also zero. At each fixed place restrict
the quotient coordinate to $(L_v+L_v^0)/L_v^0$. This is precisely
the restriction to $I_v^\perp$ before reduction because
$L_v+L_v^0=I_v^\perp$. After reduction the quotient coordinate is
in $L_v/I_v$. Thus there are $h+n$ free coordinates $x$ on the
target complements, using $R_p$ at moving places, and the base
coordinates in dual bases are $Cx$. The global sum of the quadratic values
gives $x^t Cx=0$ for all $x$. In particular $C$ is alternating.

Each coordinate class is obtained by relaxing only the corresponding
place, by uniqueness in the projection. Thus the fixed $h$ by $h$
corner $C_0$ depends just on the specified fixed conditions and bases,
and the column classes already chosen never change as more active
places are added. The target space is the kernel of
\[
           C+\operatorname{diag}\big(0_h,(\epsilon_p J)_{b_p=2},
                                              (0)_{b_p=1}\big),
       \qquad (-1)^{\epsilon_p}=\left(\frac{a\delta(P/p)}p\right), \tag{6}
\]
with blocks in the corresponding coordinate order. The numerator
contains the integer quotient $P/p$. Indeed, membership after
reduction at $v$ gives membership in $L_v$ before reduction since
$I_v\subseteq L_v$. At $p$ the indicated bit chooses the ramified
complement. This proves the kernel description in both directions.

### Reading a whole row block

We use the following evaluation fact twice. For independent
$c_1,\ldots,c_s\in H^1(\mathbb Q,V)$, simultaneous evaluation
on the subgroup fixing $V$ is onto $V^s$, even on further fixing
any finite abelian extension of $\mathbb Q$. In fact
$H^1(S_3,V)=0$ by the normal subgroup of order three with zero
invariants. Restriction therefore preserves independence. A proper
image, being a submodule of the semisimple module $V^s$, would be
annihilated by a nonzero map to $V$. Such a map is a scalar
combination of projections since $V$ is simple with endomorphism
ring $\mathbb F_2$. Further restriction as stated can lose only a
quotient with trivial action, which $V^s$ does not have.

**Lemma (First matrix at fixed profile).**
For any feasible profile containing at least $H$ auxiliary primes,
every fixed positive power of $d_1$ is uniformly integrable.
As the number of active primes tends to infinity the law of $d_1$
approaches $\pi$ conditioned on parity $h+n$, uniformly in those
profiles.
In the smaller range $k=o(\sqrt{\log X})$, one auxiliary prime
suffices even for convergence of the whole matrix (in independent
uniform split frames) to the uniform alternating law with corner $C_0$.

**Proof.** Expose the active places one at a time. Choose the frame
of $U_q$ uniformly and the dual frame on $R_q$ at a split $q$.
There is just one basis for a binary line. The new off-block rectangle
has $b_q$ rows. Its columns are the values of the earlier independent
classes $c_i$ in $U_q=V/(\operatorname{Fr}_q-1)V$. Here the earlier
list includes the $h$ fixed classes and has length at most $h+2k$.

For a nonzero binary character of this rectangle let $t_{ji}$
be its coefficient matrix. Row $j$ needs only the cocycle
$\sum_i t_{ji}c_i$. A basis for these sums has size one or two.
The action on $V$ and these cocycles define a Galois field of degree
at most $6\cdot4^2$ before including $\mathbb Q(\zeta_m)$, unramified
outside $\Sigma$ and the prefix. For a single nonzero sum this is
the degree-24 affine group. At any fixed residual and cyclotomic
element all evaluations of the independent sums are uniform by
the evaluation fact. Their images in the quotient are still uniform.
For any frame the character is nontrivial on these images, since
expressing the row sums in their basis gives a nonzero coefficient
matrix. Its mean is zero, including when the two sums coincide.
Averaging over the frame gives a class function because conjugation
transports the quotient and changes cocycle values only by this
transport and coboundaries. The same holds for the unique line frame.

At every good prefix the bias of each nontrivial character is
therefore at most $\eta$. This uses the original sampling law of
the active primes given the profile, without conditioning on goodness.

To randomize the internal split blocks, hold all primes except
one bundle of $H$ auxiliaries fixed. The off-block entries and $C$
do not depend on the bundle. Its product $w$ changes the split
blocks by the signs $(w/p)$ at the split places. If the frozen
support is good, (4b) with distinct draws gives each sign vector
its uniform mass times $1+o(1)$, **in relative error**. This
remains true after adding the original internal blocks and frozen
signs. Thus on good frozen supports we may compute expectations
of any nonnegative function of the matrix and frozen data
using independent fair internal bits
with a multiplicative $1+o(1)$ error. Frozen supports are all good
in (D). In (U) the probability of failure is $O(X^{-1/2})$, negligible
even weighted by any fixed power of $2k+\max h$.

For the smaller range in the lemma use just one auxiliary prime.
Fourier inversion there costs at most $2^k$ for the split signs
and $2^{2(h+2k)}$ for each rectangle. The original error
$O(e^{-c\sqrt{\log X}})$ in (4) absorbs these factors and the sum
over $k$ steps. Replace first the internal bits and then the
rectangles from last to first, so that each prefix still has its
original law. Bad supports cost $O((k+1)X^{-1/2})$. This proves
the whole-matrix statement with total variation error
$O(e^{-c'\sqrt{\log X}})$.

### The evolving kernel

Border an alternating matrix of nullity $r$ by one independent uniform
column and its transpose, with zero diagonal. The nullity goes to
$r+1$ with probability $2^{-r}$ and to $r-1$ otherwise. Indeed the
new functional vanishes on the radical exactly in the first case,
when it is removable by a change of basis. Otherwise one radical
vector pairs with the new coordinate and a hyperbolic plane splits
off. Starting from $C_0$, take $n$ such steps in the ideal law.
For example, from a zero corner of size zero the first
two steps give $1$ and then either $0$ or $2$ with equal probability.
Thus a split coordinate pair really needs its internal random bit.

Writing the process as $R_i$, we have
\[
 \mathbb E(2^{R_{i+1}}\mid R_i=r)=2^{r-1}+3/2.                    \tag{7}
\]
Detailed balance $\pi_r2^{-r}=\pi_{r+1}(1-2^{-r-1})$ proves
stationarity of (2). The rapidly decreasing weights are summable
with finite exponential moments, and each step switches parity,
proving equal parity masses. Couple two starts of the same parity
by the same uniform number at every step. Their order is preserved
because distinct states are at least two apart. By (7) the expected
absolute difference of their powers of two halves at each step.
Taking the second start from $\pi$ conditioned on the starting
parity gives total variation error $O(2^{-n})$ to $\pi$ conditioned
on parity $h+n$ at the end, uniformly in $C_0$. Here its initial
nullity has parity $h$. Starting with the empty matrix also identifies
$\pi$ with Smith's parity-averaged $T(\infty,\cdot)$.

For the larger ranges use the actual rectangles and independent
fair internal bits. At a block of width $b\in\{1,2\}$ let $r$ be
the previous nullity and $Z$ the $b$ by $r$ matrix of the new
functionals restricted to its radical. Eliminate their components
on a nonsingular complement by adding old vectors to the new
ones. This adds an alternating correction to the internal block,
which therefore remains uniform given the preceding matrix and
the rectangle. The new nullity $r'$ is that of
\[
             \begin{pmatrix}0_r & Z^t\\ Z & U_b\end{pmatrix}
\]
with $U_b$ uniform alternating. In particular $r'=r-b$ at full
row rank of $Z$ and $r'\le r+b$ always.

At any good active prefix every nontrivial character of $Z$ is a
nontrivial rectangle character, since restriction to the radical
is onto on the space of functionals. For each nonzero row
combination of $Z$, Fourier inversion at zero gives probability
at most $2^{-r}+\eta$ of vanishing. Hence
\[
 \begin{aligned}
 \Pr(\operatorname{rank}Z<b\mid\text{prefix})
      &\le(2^b-1)(2^{-r}+\eta),\\
 \mathbb E(2^{r'}\mid\text{prefix})
      &\le(1/2+12\eta)2^r+12.
 \end{aligned}                                                     \tag{7a}
\]
The prefix includes the earlier frames and fair bits. Multiply by
the indicator of a good prefix and use heredity, so the next good
indicator can only decrease the left expectation. Iterating from
the bounded corner bounds $\mathbb E(2^r\,1_{\rm good})$ uniformly
at every block. The active support is a subset of the frozen one,
so this bound controls the final nullity on good frozen supports
as well. Together with the relative comparison of internal bits
and the polynomial moment bound on bad frozen supports this proves
the claimed uniform integrability.

For convergence use only the last $j$ active blocks, $j$ fixed.
The probability that the starting nullity exceeds $A$ or that
any active prefix is bad is $O(2^{-A})+o(1)$ by (7a) and heredity.
While the nullity is at most $A+2j$ and the prefix good,
inverting all the characters of $Z$ costs at most
$2^{2(A+2j)}\eta$ in total variation. Uniform $Z$ and independent
$U_b$ give exactly $b$ ideal steps, by the same elimination applied
to a uniform rectangle. Thus we can couple this final segment
to the ideal chain at cost $O_{A,j}(\eta)$ plus the exceptional
probability, stopping at a bad prefix. For starts at most $A$,
(7) gives an additional error $O((2^A+1)2^{-j})$ to equilibrium
on the final parity. Let $X$ tend to infinity, then $j$ and then
$A$. Returning to the original bits costs $o(1)$ in total variation.
This proves the lemma.

### The parity weights

For every fixed $s$ the probability of fewer than $sH$ auxiliaries
or fewer than $k/4$ active primes is exponentially small in $k$.
Indeed the corresponding independent draws with replacement have
this bound by the binomial tail and $H=o(k)$. Conditioning on
distinctness divides by a probability $1-O(k^2/M)=1-o(1)$.
Also $u$ tends to uniform on $G_m$. In the independent model just
the first factor is uniform up to $O(\eta)$ by (4), and convolution
with the remaining factors cannot enlarge the error. As only the
transpositions contribute odd dimensions, $(-1)^n=\chi(u)$.
Consequently the first state has limiting probabilities
\[
  2 w_{r\bmod2}\pi_r,\qquad
  w_b=\frac{\#\{u\in G_m:(-1)^{h_\delta(u)}\chi(u)=(-1)^b\}}
                 {|G_m|}.                                         \tag{8}
\]
Since $d_1\le 2k+\max h$ always, the exponential profile exception
preserves uniform integrability of every fixed positive power of $d_1$.

Suppose $\ell$ is odd with multiplicative reduction of $E$ and
odd minimal discriminant valuation. The target condition there
is independent of the unit $D$ by Mazur–Rubin, Lemma 2.10(iii),
even if the reference $A$ is bad in a different way. The sign
field is $\mathbb Q(\sqrt{\Delta_E})$ by the permutation action
on the cubic roots. Its character changes sign when only the
$\ell$-component is multiplied by a nonsquare. This leaves (5)
unchanged, so $w_0=w_1=1/2$. For the stated model $\Delta_E=-431$,
$c_4=417$ and the two-division cubic $4x^3-3x^2-34x-31$ has no
root modulo three. Thus the image is $S_3$ and $\ell=431$ works.
Even after fixing $D\bmod8$ the two weights remain equal here.

## Higher pairings on the varying kernel

Use the [lifting rule](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex)
from [Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5).
For a variety $B$ used below write $D_i(B)=\operatorname{Sel}_{2^i}(B)$
and let $C_i(B)$ be the alternating form on $F_i(B)$ given by
\[
      C_i(B)(x,y)=2^{i-1}\langle x_i,y_i\rangle_{\rm CT}
                 =\langle x_i,y\rangle_{\rm CT},                 \tag{9}
\]
on the images in Sha, for lifts $x_i,y_i$ in $D_i(B)$.
Identify $\tfrac12\mathbb Z/\mathbb Z$ with $\mathbb F_2$.
There is no rational two-torsion, so the torsion inclusions identify
$D_j$ with $D_i[2^j]$ for $j\le i$, by exactness and the preimage
description of local Kummer conditions. The pairing of $D_{i-1}$
with $D_1$ has right kernel $F_i$ ($D_0=0$). This gives independence
of lifts. A lift annihilating $F_i$ can be adjusted by $D_{i-1}$
to annihilate $D_1$, precisely the condition to lift once more.
Thus $\operatorname{rad} C_i=F_{i+1}$. Alternation follows from the
elliptic origin divisor, also for the restrictions of scalars with
product polarisation by
[Morgan–Smith, Theorem 4.5 and Example 4.6](https://arxiv.org/pdf/2206.13403#page=13).

Fix $t\ge1$ and a dimension cutoff $R$. Work at any feasible
profile having at least $tH$ auxiliary positions. Reserve $t$ bundles
of $H$ such positions by a rule depending only on the profile.
Freeze the other $k-tH$ primes as a tuple $L$. In each bundle $i$
the individual positions keep their own prescribed cells. Partition
by the label of the product $w_i$,
\[
                    \lambda_L(w_i)=((w_i/p))_{p\in L}.            \tag{10}
\]
Admissible choices avoid $L$ and all collisions. For each fixed
vector of labels the first space $S=F_1(E_D)$ is constant as
a subspace of $H^1(\mathbb Q,V)$. Indeed replacements have the
same local squareclass throughout $\Sigma$ and at $L$, and local
cohomology vanishes at all possible replacement primes.

A history through $i$ is a sequence of alternating forms starting
on the given first space and continuing on the successive radicals.
Allow all such formal histories, regardless of arithmetic occurrence.
Choose a basis of $S$ separately for each $L$ and label vector,
independent of the choice within it.

**Lemma (Uniform higher forms after averaging).**
On each such cell with $\dim S\le R$ prescribe a history through
$t-1$ and a nonzero $z\in\bigwedge^2 F_t$ on that history. Use the
test $(-1)^{C_t(z)}$ times the history indicator. One may multiply
by an arbitrary cell-dependent coefficient of modulus at most one,
and use zero where no test is chosen or $\dim S>R$. Averaged over
the reserved bundles **and** $L$ conditional on the profile, the
test has mean $o_{R,t}(1)$, uniformly in the profile and all choices.
This is an absolute error before dividing by the probability of a
particular label or history.

### Pair comparisons and the dimension bound

Fix good $L$ and one label per bundle. We will restore the sampling
law below. Within each bundle draw uniformly subject to its label,
avoiding $L$ and with distinct factors. Draw bundles independently,
giving colliding tuples test value zero. Let $\mathcal U_i$ denote
this set of ordered choices in bundle $i$. It is nonempty by (4b).
Choose
$\beta=\alpha\wedge\alpha'$ on $S$ with $\beta(z)=1$, possible by
extending a basis of $F_t$ and reading a nonzero coefficient.
After $d$ comparisons let $(u_i,v_i)$ for $1\le i\le d$ be pairs
of alternative bundle products with all $2dH$ factors distinct
and outside $L$. In particular $u_i v_i$
is locally square at $\Sigma$ and throughout $L$. Put
\[
 K_J=\mathbb Q(\sqrt{u_i v_i}:i\in J),\quad
 B_J=\operatorname{Res}_{K_J/\mathbb Q}(E_D)_{K_J},\quad
 W_J=V[\operatorname{Gal}(K_J/\mathbb Q)]\qquad (J\subseteq[d]).
\]
In each entry of the comparison list, $D$ includes the frozen
factors, one alternative in each compared position, the remaining
variables and the original sign. The square roots are independent
by ramification at any one prime of each product. The number of
quadratic generators is $|J|$, independent of $H$.
The markings on $B_J[2]=W_J$ use the orthogonal
sum $e_J$ of the Weil pairings. Write $\pi_J$ for coordinate
sum to $V$ and also for its cohomology map.

The augmentation filtration refines to factors $V$, since the
group algebra is generated by commuting square-zero differences
of the generators from one. Thus there are no global invariants.
At every auxiliary prime both $H^0$ and $H^1$ vanish for $V$
and hence for $W_J$ by exactness. For $V$ use the absence of
fixed vectors, self-duality and the local Euler characteristic,
as in [the interval proof, (4)](HECKE_DYADIC_SUBSETS.md#which-primes-enter-a-comparison).
At $\Sigma$ and $L$ the twist is locally fixed. Elsewhere away
from the auxiliary primes there is good reduction with unramified
conditions, since the inducing extension is unramified there.
Consequently the marked spaces $S_J=\operatorname{Sel}_2(B_J)$
are independent of the alternatives and remaining variables for
this list and label vector.

For $i\notin J$ use the diagonal and sum sequence of
[Morgan–Smith, (8.4) and the following exact sequence](https://arxiv.org/pdf/2206.13403#page=35)
for $B_J$ and the character of $\sqrt{u_i v_i}$. Its end conditions
are the same because the two binary Kummer structures agree at
every place. By disjointness and transitivity of Weil restriction
the middle variety is the one indexed by $J\cup\{i\}$. Exactness
at the middle gives
\[
 S_J\longrightarrow S_{J\cup\{i\}}\xrightarrow{\rho} S_J,\qquad
       \dim S_J\le 2^{|J|}R,\qquad \pi_J S_J\subseteq S,           \tag{11}
\]
by induction, with $\rho$ the sum over the two new blocks.
This is where matching the two alternatives at **every frozen
prime** matters. A bound by the number of bad primes would grow
with $k$.

### Reducing the height

At depth $d$ of the comparison put $i=t-d$. The list has at most
$3^d$ entries. On histories through $i$ translate only the last
form, by
\[
        \pi_J^*\beta\quad\text{for entries with }J=[d],
        \qquad 0\quad\text{for all others},                       \tag{12}
\]
restricted to the current domain. The test is bounded by one and
odd under (12), initially by $\beta(z)=1$. We detail preservation
of this assertion to account for the varying domains.

For $i\ge2$ split by histories through $i-1$, then expand on the
product of last-form spaces by Fourier inversion. By (11) there
are $O_{R,t}(1)$ parts and characters. Each surviving character is
odd under (12), by translating its Fourier coefficient. Apply
Cauchy–Schwarz in the other variables, squaring the sum in the
next bundle. Two independent draws from $\mathcal U_{d+1}$
share a prime with probability $O(H^2/M)$ by the one-position
bound following (4b). This includes the diagonal. For disjoint
alternatives $u,v$ keep both
history indicators. Replace each entry by its two instances
$B_u,B_v$ and the new restriction of scalars $B'$ of $B_u$ from
$\mathbb Q(\sqrt{uv})$. The last entry adds index $d+1$ to $J$.

On the common earlier history every evaluation of the character
uses the [orthogonal lift identity](HECKE_SHA_PROGRAMMING.md#5-lowering-the-pairing-index)
\[
      C_i(B_u)(x,y)+C_i(B_v)(x,y)=C_{i-1}(B')(x',y').             \tag{13}
\]
Here $x',y'\in F_{i-1}(B')$ map to $x,y$ under $\rho$ and are
orthogonal for $C_{i-1}(B')$ to the kernel of $\rho$ on that
domain. To verify existence, the sum and difference isogeny
$\phi:B_u\times B_v\to B'$ has $\phi^\dagger\phi=[2]$
and $\phi^\dagger=(\rho,\rho)$ on two-torsion, by the two by two
sum and difference matrix over the quadratic field. For a pair of
lifts $w$ of $(x,x)$ at level $i$, $\phi w$ is killed by $2^{i-1}$
because $\phi$ kills the diagonal on two-torsion. Hence
$x'=2^{i-2}\phi w$ works, since $\phi^\dagger x'=(x,x)$ and
$\langle\phi w,l\rangle_{\rm CT}=\langle w,\phi^\dagger l\rangle_{\rm CT}=0$
for every kernel element $l$. With a second pair $w'$ over $(y,y)$,
adjunction gives
$2^{i-2}\langle\phi w,\phi w'\rangle_{\rm CT}
=2^{i-1}\langle w,w'\rangle_{\rm CT}$, proving (13). Different
orthogonal lifts give the same value since their differences are
in the kernel.

Expand the character wedge into pairs and use (13) on each.
On formal histories set the test to zero if required lifts fail.
The enlarged translation leaves the two indicators unchanged.
It preserves the lift test because $\pi_{J\cup\{d+1\}}=\pi_J\rho$,
and changes (13) by precisely the old translation on a full index.
Thus the new test on histories through $i-1$ is odd under (12).

For clarity, let $A_d$ be the supremum of the absolute normalized
remaining sum for a fixed prefix of pairs. Take the supremum over
odd functions of the formal histories alone, of modulus at most one,
chosen before evaluating the remaining primes. The degree bound
in (4) can be taken separately for each fixed $R,t$, large enough
for the fields in the next step, including the label character.
Give invalid prefixes or those admitting no completion value zero.
All averages use the independent uniform laws on the
$\mathcal U_j$ with indicators for avoiding earlier factors and
other bundles. The preceding expansion proves
\[
       A_d^2\ll_{R,t} H^2/M+
         \mathbb E_{u,v\in\mathcal U_{d+1}} A_{d+1},
                       \qquad 0\le d<t-1.                        \tag{14}
\]
The two new draws are independent, with invalid prefixes counted
as zero. We next bound $A_{t-1}$, with no squaring needed when $t=1$.

### The last bundle and its label

Write $d=t-1$ and let $L^+$ consist of $L$ and all $2dH$ comparison
primes, of total size $k+(t-2)H\le 2k$ eventually. Choose any
allowed last bundle $r$ in the required label outside $L^+$,
unless the sum is empty. In each entry choose cocycles for a
basis of $S_J$ using $r$ as reference. For each
pair $x,y$ of basis cocycles choose a continuous binary cochain $\gamma$ with
\[
             d\gamma(g,h)=e_J(x(g),g y(h)).
\]
Local Kummer isotropy and injectivity of Brauer localization give
existence. The actions and cocycles are unramified outside
$\Sigma\cup L^+$, **including at each factor of $r$**. Indeed
the module is unramified there and the local class is zero. At an extra odd
prime the restriction of $\gamma$ to inertia is a character.
Kill each such nonzero restriction by adding the character of
$\sqrt p$ at that prime $p$. There is just one nonzero quadratic
inertia character, and the adjustment is unramified at every other
odd prime. There are finitely many adjustments by continuity.
The differential identity now implies unramified descent there.
At a comparison prime $p$, write $x=dP_p$ locally and normalize
$\gamma+e_J(P_p,y)$ to be unramified in the same way. This is a
character since its differential vanishes. The module may still
ramify at that prime.

For any allowed last bundle $w$ the first form on $x,y$ equals
\[
  C_1(B_J(r))(x,y)+\sum_{p\mid r}\psi(\operatorname{Fr}_p)
                      +\sum_{p\mid w}\psi(\operatorname{Fr}_p),
 \qquad
 \psi(g)=\gamma(g)+e_J((g-1)^{-1}x(g),y(g)),                      \tag{15}
\]
where $B_J(w)$ denotes the entry with this last product.
The inverse exists over a three-cycle by the filtration and
$\psi$ is a class function by
[Morgan, Remark 3.2](https://arxiv.org/pdf/2309.02374#page=10).
When $w=r$ as products the formula is tautological.

Otherwise the relative character $\xi$ of $\sqrt{rw}$ splits
at $\Sigma$ by the profile and at $L$ by (10). It need not split at every bad place
of the reference. We use
[Morgan's proof, (3.5)–(3.6)](https://arxiv.org/pdf/2309.02374#page=11)
as in [the common twist calculation](HECKE_DYADIC_SUBSETS.md#first-forms-with-an-arbitrary-common-twist).
In the diagonal and sum sequence lift $x$ by $(x,0)$ and use
$\xi\cup\gamma$ as correction cochain. The split places above
contribute zero using this same local lift. At good unramified
places outside $\Sigma\cup L^+$ and the prime factors of $rw$,
take an unramified lift of the Frobenius value, giving zero
invariant. At each pair prime and each factor of $rw$ take the
local coboundary $d(P_p,0)$ with $x=dP_p$. Its difference from
$(x,0)$ is the diagonal of
$\xi\cup P_p$, giving the term
\[
             \operatorname{inv}_p\big(\xi\cup
                      (\gamma+e_J(P_p,y))\big).
\]
The inner character is unramified. The term vanishes at the
comparison primes and at every common prime factor of $r,w$ since
$\xi$ is unramified there. At a prime dividing exactly one of
$r,w$, $\xi$ is ramified and the term reads the Frobenius bit of
the inner character. This proves (15), since a common factor
occurs twice on the right. No factor of $r$ adds ramification
to the varying test field.

The actions, cocycles, primitives, pair fields and profile field
factor through a common Galois quotient of order $O_{R,t,E,a}(1)$
unramified outside $\Sigma\cup L^+$. Indeed (11) bounds the number
and sizes of the modules and inputs. On the kernel of the actions
the cocycles are homomorphisms. On their joint kernel the primitives
are additive and invariant under conjugation by the differential
identity. Their common kernel there is normal and the same identity
gives descent. Record the vector $\Psi(g)$
of $\psi$ on all pairs above the diagonal, for each entry of the
list, whenever $g$ acts by a three-cycle on $V$. Its length is
bounded in terms of $R,t$. By (15) the array of first forms is a
constant array plus $\sum_{p\mid w}\Psi(\operatorname{Fr}_p)$.
Here we identify alternating forms with their entries above the
diagonal. The sum defines an array even off the prescribed label,
without requiring any Selmer interpretation there.

To see the mean cancellation, take $\sigma,\tau$ fixing $V$ and
the pair fields, with evaluations on $S$ given by
$\alpha\otimes v,\alpha'\otimes v'$ where $e(v,v')=1$. The
evaluation fact supplies them. Choose inertia $s_i$ at one prime
dividing $u_i$, changing just the $i$-th pair root and fixing $V$. Starting with
$\sigma_0=\sigma$, put $\sigma_i=[s_i,\sigma_{i-1}]$. Each fixes
all modules. For every input cocycle $x$,
\[
                 x(\sigma_i)=(s_i-1)x(\sigma_{i-1}).
\]
Thus $x(\sigma_d)=0$ if $J$ omits an index. For $J=[d]$ the product
of the differences is the group norm in characteristic two, giving
the constant vector with entry $(\pi_J x)(\sigma)$. This also
holds for $d=0$.

Multiplication by $[\sigma_d,\tau]$ preserves the profile cell,
all quadratic characters, actions and cocycle values. By the
differential identity it changes a primitive by
\[
      e_J(x(\sigma_d),y(\tau))+e_J(x(\tau),y(\sigma_d)).
\]
Pairing a constant vector uses the sum of the other coordinates,
so this realizes exactly (12). Write $v_*$ for this
translation vector. Thus multiplying $g$ by the commutator
changes $\Psi(g)$ by $v_*$ on every single-prime cell of the
last bundle.

Expand the odd test on the array of first forms in Fourier
characters $\theta$. Only $\theta(v_*)=-1$ contributes, and there
are $O_{R,t}(1)$ characters of modulus one with coefficients of
modulus at most one. For each such character and each character
$\nu$ of (10), the single-prime test
\[
           \theta(\Psi(\operatorname{Fr}_p))\,\nu(\lambda_L(p))
\]
has zero group mean in each of the prescribed cells, by that
commutator. This uses at most one additional quadratic extension
ramifying only in $\Sigma\cup L$, which the commutator fixes.
If $L^+$ is good, (4) and its version in (D) bound the average
over that cell outside $L^+$ by $\eta$.

Draw the $H$ primes independently from their respective cells
outside $L^+$. By multiplicativity of the character and additivity
in (15), the preceding bound becomes $\eta^H$ on the product for
each $\theta,\nu$. The indicator of the prescribed product label
has Fourier coefficients of absolute sum one. Dividing by the label
probability in (4b) costs at most $2^{|L|+1}$. Removing repeated
factors costs $O(H^2/M)$ in this conditional law, by (4b) with
the additional exclusions. The resulting measure is precisely
uniform on the members of $\mathcal U_t$ disjoint from the prefix.
Multiplying by the probability of this disjointness can only
decrease the bound. Hence
\[
              A_{t-1}\ll_{R,t} 2^k\eta^H+H^2/M
                      \qquad(L^+\text{ good}).
\]

### Restoring the sampling law

We need the exceptional support estimate for the draws in (14),
which are already conditioned on labels. Draw $L$ in the original
profile law and discard bad $L$, of probability $O(X^{-1/2})$
in (U) and zero in (D). For **any** choice of target labels
depending on good $L$, draw two independent bundles for each of
the first $t-1$ positions as in (14). Then in (U)
\[
      \Pr(L\text{ good},\ L^+\text{ bad})\ll_t X^{-1/2}.          \tag{16}
\]
To prove this fix the $s\ge1$ moving ramified primes of a forbidden
field and assign them injectively to positions of $L^+$. For
$s\le H/2$ the probability of these assignments with $L$ good
is at most $O_t(1)(C/M)^s$. Indeed first bound the probability
for the prescribed positions of $L$ by sampling without replacement,
then for every good realization apply the prescribed-position
bound after (4b) separately in each of the $2(t-1)$ bundles.
For $s>H/2$ compare the conditional bundles to independent draws
avoiding $L$, paying $O_t(1)2^{2(t-1)k}$ for distinctness within
each bundle and all labels by (4b). This costs at most $X^{s/8}$
eventually, since in (U) we have $H\log X/k\to\infty$.
There are at most $(2k)^s$ injections and $X^{s/4}$ fields to
cover. Thus the sum is
$O_t(1)\sum_{s\ge1}(2CkX^{3/8}/M)^s\ll_t X^{-1/2}$.
This argument permits collisions between bundles in the enlarged
sampling space. In (D) there are no bad supports.

Iterate (14) with Jensen's inequality, setting the quantities to
zero for bad $L$. For the chosen labels,
\[
  (\mathbb E_L A_0)^{2^{t-1}}\ll_{R,t}
     H^2/M+\mathbb E_{L,\ {\rm pairs}} A_{t-1}
       \ll_{R,t} H^2/M+X^{-1/2}+2^k\eta^H=o(1).
\]
Here $A_{t-1}\le1$ on bad $L^+$, and $t=1$ just uses the last
bundle on $L$. In particular we may choose labels maximizing
$A_0$ separately for each $L$, so no sum over labels is lost.
For fixed $L$ the true sampling law draws independent bundles with
distinct factors within each and outside $L$, then conditions on
no collisions between them. The probability of that event is
$1-O_t(H^2/M)$ by the one-position bound, even given the labels
at good $L$. Thus the conditional test mean is bounded in absolute
value by $(1+o(1))A_0$. Averaging proves the higher forms lemma.

## From finite histories to all levels

Fix a depth $s$ and truncate at $d_1\le R$. Profiles with fewer
than $sH$ auxiliary positions have probability tending to zero.
For each remaining profile reserve $s$ bundles, partition as
above and use one basis for each resulting $S$. At any step
$t\le s$ we may freeze the other $s-t$ bundles as well, refining
the labels at the $t$ remaining ones. The old basis and history
tests are fixed on each refined cell, so the lemma applies with
that same basis. In particular there is no incompatible choice
of coordinates between steps.

Given an earlier formal history with current domain of dimension
$r$, the indicator of one specified next form has constant Fourier
coefficient $2^{-\binom r2}$. Every nonconstant coefficient pairs
with a nonzero wedge, and its contribution times the earlier history
indicator tends to zero by the lemma. Thus the joint probability
of the longer history equals $2^{-\binom r2}$ times that of the
earlier history up to an additive $o(1)$. This also covers $r=0,1$
with no nonconstant characters. For fixed $R,s$ only boundedly many
histories in the chosen coordinates occur. Iterating and taking
radicals gives $T$ at every step. Finally let $R$ tend to infinity
using the first-state tail. This proves convergence of finite
segments in total variation, with (8) for the initial distribution.

Both the model and actual sequences are nonincreasing with constant
parity. From $r\ge2$ the chance in the model of staying at $r$ is
$2^{-\binom r2}<1$. Thus it reaches $0$ or $1$ almost surely.
At either state the whole future is forced in both processes.
For a fixed $s$ couple the first $s$ dimensions with mismatch
probability equal to their total variation distance. The probability
of a mismatch anywhere is at most that distance plus the model
probability of still being above one at $s$. First send $X$ and
then $s$ to infinity. This proves the asserted total variation
on paths without any estimate uniform in growing height.

### The rank interpretation

Write $D_\infty=\operatorname{Sel}_{2^\infty}(E_D/\mathbb Q)$ with
the full local Kummer conditions. The torsion identification used
in (9) gives $D_i=D_\infty[2^i]$. The dual is finitely generated
over $\mathbb Z_2$ since $D_\infty[2]$ is finite, by compact
Nakayama. Thus $d_i$ is the corank plus the number of cyclic factors
of order at least $2^i$ in the finite quotient by the divisible
subgroup. Equivalently, for $i\le j$ it counts factors of order at
least $2^i$ in $D_j$. This explains why the path specifies the
whole law of the finite Selmer groups. Its eventual value is the
full corank, which bounds Mordell–Weil rank by Kummer. In particular
the higher Mordell–Weil ranks already have density zero without
a converse.

For corank zero or one apply the project's
[accepted external theorem and its review scope](MORDELL_RAY_CASSELS_TATE_PAIRING.md)
cited in the corollary. Its hypothesis concerns exactly $D_\infty$,
including possible divisible Sha, with no restriction on reduction
at two. It gives simultaneous equality of the two ranks with the
corank and finiteness of Sha on this event. Kummer now identifies
the divisible part with the point contribution and the finite
quotient with $\operatorname{Sha}[2^\infty]$. The multiplicities
$d_i-d_{i+1}$ are even by alternation, giving the group formula.
Uniform integrability from (7a) and the upper bound by $d_1$ give
the Mordell–Weil moment assertions. This last domination makes
no assertion about the analytic ranks on the exceptional set.

## Evidence and limits

This is an internal written proof. The first-matrix estimate uses
(7a) uniformly, then couples only a fixed final segment. The
higher-form estimate is uniform for fixed $R,t$. Neither estimate
supplies a rate for the entire path law. The argument does not
address bounded $k$ or profiles forced to have no auxiliary primes.

Independent review remains due, especially of the simultaneous
support exclusions in (4) and (16), the relative label estimate
(4b), the restricted rectangle law in (7a), the comparison spaces
in (11), cochain normalization and the product formula (15).
The extra range (D) uses the cited December statement as an
external assumption. No replay of its proof is claimed here.
The rank corollary imports the pointwise theorem with its existing
review status. The Selmer tower proof does not depend on that input.
