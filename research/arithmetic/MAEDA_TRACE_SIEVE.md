# One trace vector for all local Hecke projectors

In weight 128 every local rank from 1 to 5 occurs at 2, 3 and 7.
Even the largest denominator exponents at 3 and 7 occur at **each**
of those ranks. With trace moduli \(2^{38},3^{17},7^9\), any two
places allow a bounded integer trace of \(T_2\) for every choice.
All three together leave just one of 27,084,133 tuples. Its exponent
at 3 drops from 13 to 11. One more digit at 7 excludes it too.
A second test exhibits the need to use the **same local subsets**
for \(T_2\) and \(T_3\).

The general point is that the odd places can determine the selection
at two. In power-of-two weights a single bounded integer, the trace
of \(T_2\) on the proposed component, encodes the whole dyadic subset.
Once this subset is known, the odd denominator itself supplies enough
congruences to recover all the remaining traces with only \(O(k)\)
additional binary digits per coordinate. There is also a positivity
test that makes the simultaneous conditions sufficient.

This sharpens the upper test of [M26](MAEDA_SQUARE_ZERO.md). We do
not obtain an asymptotic upper exponent below \(1/2\). The weight-128
conclusion overlaps [M9](MAEDA_PERIOD_FIBRES.md) and uses neither
its factorization patterns nor an irreducibility input.

## What is read at two

Use the order \(\mathbb T\), basis \(T_1=1,\ldots,T_d\), rational
algebra \(A\) and regular trace of [M1](MAEDA_PERIOD_ORDERS.md).
Take \(k=4K\ge12\) in level one and \(d=\lfloor k/12\rfloor\).
A rational idempotent \(P\) of rank \(r\) chooses a union of Galois
orbits of normalized eigenforms. Replace it by its complement so
\(1\le r\le d/2\). Write \(w=(k-1)/2\) and set
\[
 x_j=\operatorname{Tr}(PT_j),\qquad
 B_j=\lfloor r\,\tau(j)j^w\rfloor,\qquad
 x_1=r,\quad x_j\in\mathbb Z,\quad |x_j|\le B_j .                \tag{52}
\]
Indeed the summands are algebraic integers and the sum is rational.
[Deligne, Weil I, Théorème 8.2, p. 302](https://www.numdam.org/item/PMIHES_1974__43__273_0.pdf)
applies to every conjugate since level-one cusp eigenforms are new,
normalized here, of weight at least two, and every prime is good.
For a prime power \(\ell^a\) the Hecke recurrence sums the \(a+1\)
monomials of degree \(a\) in the two roots of absolute value
\(\ell^w\). Multiplicativity gives (52), with \(\tau\) the divisor
count. For a local projector at \(p\) the same sum is in \(\mathbb Z_p\).

**Proposition M27 (Reading the subset from a trace).**
In weights \(k=2^a,\ a\ge4\), let \(\lambda_i\) be the eigenvalues
of \(T_2\) in order of increasing valuation \(\beta_i\). For any
different subsets \(S,S'\) of the \(d\) lines,
\[
 v_2\left(\sum_{i\in S}\lambda_i-\sum_{i\in S'}\lambda_i\right)
                    =\beta_{\min(S\triangle S')}.              \tag{53}
\]
Thus \(x_2\bmod 2^{\beta_d+1}\) uniquely determines a possible
subset. The exact sum is rational if and only if the corresponding
projector is rational.

*Proof.* The specialization of [BC1](BUZZARD_CALEGARI.md) calculated
in [M18](MAEDA_DYADIC_EXPONENT.md) has simple slopes
\(\beta_i=1+2v_2((3i)!/i!)\). M18 gives all the lines over
\(\mathbb Q_2\). In the difference the term of least valuation is
unique. Equivalently, given a residue, subtract already selected
eigenvalues and read bit \(\beta_i\) of the remainder at step \(i\).
Check the full residue at the end, including the intervening bits.

Fix an embedding of the splitting field into \(\overline{\mathbb Q}_2\).
Every Galois conjugate of a rational sum is the same sum. By (53)
it selects the same subset. Hence the sum of the corresponding
primitive idempotents is Galois fixed. The converse follows by taking
a trace. This argument concerns an exact sum. A congruence with an
integer alone does not establish rationality. \(\square\)

There is a version for the other weights here. In the BC1 polygon,
fix the choices on all geometric lines at slopes of multiplicity
greater than one. The remaining \(u\) singleton slopes distinguish
the remaining choices by the same least-valuation proof, using
precision one past the largest singleton slope if \(u>0\). Thus a
given residue admits at most \(2^{d-u}\) subsets, before enforcing
rank or local Galois stability. One can enumerate geometric lines
in a common splitting field, even when \(T_2\) alone does not
separate them. BC1 gives multiplicities, with no general assertion
of splitting at a repeated slope.

For comparison, [van Hoeij, Lemma 2.2](https://www.math.fsu.edu/~hoeij/knapsack/paper/May16_2001/knapsack.pdf)
tests rationality of a monic factor of a monic integral polynomial
of degree \(d\) in characteristic zero via its first \(\lfloor d/2\rfloor\)
Newton sums. Here (53) makes the first sum separating on **all**
subsets. The other coordinates in (52) use the Hecke basis, so
\(x_3\), for example, is not a power sum of the chosen \(T_2\) roots.
The prime types of [Ghitza–McAndrew, §3](https://arxiv.org/pdf/1207.3480)
use factor degrees. Our finite tests work even when every prime
used admits every subset of its ten local lines.

## Putting the local upper bounds on the same integers

From here take \(k=2^a,\ a\ge4\). Fix the last Hecke index \(m\)
and rank \(r\). Require (16) of [M11](MAEDA_PROJECTORS.md) and
\(m>d/1024\) by [M25](MAEDA_SQUARE_ZERO.md). Choose a set of
trace indices \(J\subseteq\{1,\ldots,d\}\) containing 2. The following
construction is for \(d\ge2\).

* At two list the rank-\(r\) subsets. Record the traces on \(J\)
  to precision \(2^{h_2}\) and, when needed, the denominator exponent
  \(c\le e_2(k)\) of the sum by [M19](MAEDA_DYADIC_EXPONENT.md).
* For odd \(p\) use the same local tests and caps as M26. Keep
  each surviving exponent \(e\) **together with** the traces of its
  witness modulo \(p^{h_p}\). Include rank-\(r\) integral choices
  with \(e=0\). An empty list rejects this \((m,r)\).
  Test all possible denominator primes from (40) for a global
  product, and add any auxiliary primes. With only some primes
  tested, bound just their contribution or retain the M26 caps
  elsewhere.
* Use (40), (41), the M20 bound and (43) where applicable. For
  positive \(e\) impose the primitive square-zero, support and
  residual rank conditions of M21 on the same lift as (42).
  More precisely, for \(y\) as in [M22](MAEDA_SQUARE_ZERO.md)
  at precision \(2e+h_p\), record
  \(\operatorname{Tr}((y/p^e)T_j)\bmod p^{h_p}\).
  The corrected projector \(P_p\) differs from \(y/p^e\) by
  \(p^{h_p}\) times a normalization element. Hence these residues
  are integral and correct. Also \(p^eP_p\equiv y\bmod p^{h_p}\mathbb T_p\),
  where \(\mathbb T_p=\mathbb T\otimes\mathbb Z_p\).
  Require the scaled coordinates above \(m\) to vanish to this
  precision. The same lift with \(e=0\) works without primitivity,
  by the same inverse square root proof. One can equivalently
  enumerate actual local projectors. At two impose the scaled
  support condition with \(e=c\).

**Theorem M28 (Simultaneous upper bound).**
For one integer vector \(t=(t_j)_{j\in J}\) in (52) matching a
dyadic record, let \(b_p(t)\) be the largest exponent of an odd
record matching **every** \(t_j\) modulo \(p^{h_p}\). Discard the
vector if any list is empty after matching. Put
\[
 V_{m,r}=\max\left(\{1\}\cup
             \left\{\prod_{p\ {\rm odd}} p^{b_p(t)}:t
                            \text{ retained}\right\}\right).    \tag{54}
\]
Here the list of primes is finite as above. For a full product and
the corresponding M26 choices,
\[
                 M(P)_{\rm odd}\le V_{m,r}\le U_{m,r}.
\]
In particular (51) with \(V\) in place of \(U\) suffices for eventual
one orbit. For a fixed tuple of records with \(H=\prod p^{h_p}\)
including two, the test on each coordinate is exactly
\[
             \min_{n\in\mathbb Z}|a_j-nH|\le B_j,               \tag{55}
\]
where \(a_j\) is its Chinese remainder, also enforcing \(t_1=r\)
if present. When \(2^{h_2}>2\max_{j\in J} B_j\), at most
\(\binom dr\) vectors need testing regardless of the odd lists.

*Proof.* Every rational projector supplies the **same** \(t\) by
(52) and a witness at every place. The product at this \(t\) is
a multiple of its odd denominator and divides \(U_{m,r}\).
Maximization gives the inequalities. There is no divisibility claim
for \(M(P)_{\rm odd}\) into the numerical maximum. Conversely for
a fixed \(t\) the largest local exponents can be chosen independently
for this relaxed test. The Chinese remainder theorem proves (55).
With the displayed binary precision, each dyadic subset yields at
most one bounded vector before inspecting any odd place. \(\square\)

Thus the loss from the unrestricted product can be computed without
forming a Cartesian product. Write \(u_p=v_p(U_{m,r})\). When the
retained set is nonempty,
\[
 \log U_{m,r}-\log V_{m,r}
     =\min_t\sum_p (u_p-b_p(t))\log p .                         \tag{56}
\]
Even a single missing high exponent must now be charged at the
prime where that vector loses it.

### Excluding entire dyadic tails with a smaller odd modulus

Fix odd records of combined modulus \(Q\), with no lower bound on
the denominator. Use \(h_2\ge\beta_d+1\). Choose any integer
\(b\ge0\) with \(2^b Q>2B_2\) and put
\(l=\#\{i:\beta_i<b\}\). Then at most
\[
        \sum_{j=\max(0,r-d+l)}^{\min(l,r)}\binom lj
\]
rank-\(r\) subsets can pass (55) at \(T_2\). Indeed, once a subset
of the first \(l\) lines is fixed, all its continuations agree
modulo \(2^b\). If \(l=d\) the bound is immediate. Otherwise
\(h_2>b\), so any passing integer is fixed modulo \(2^b Q\)
and hence unique in the interval. Equation (53) allows just one
continuation for this integer.

In particular for \(0<\epsilon<1/3\), if
\(Q\ge2^{(1/6+\epsilon)k}\), the number at any rank is at most
\[
                     2^{d-\epsilon k/4+O(\log k)} .
\]
Take the least admissible \(b\). By (52),
\(b\le(1/3-\epsilon)k+O(\log k)\).
In M27, counting even factors recursively gives
\(v_2(n!)=n-\sigma(n)\) with \(\sigma\) the binary digit sum.
Thus \(\beta_i=4i+O(\log k)\) uniformly, so
\(l\le d-\epsilon k/4+O(\log k)\). Bound the sum by \(2^l\).
In the middle rank this is exponentially smaller than
\(\binom d{\lfloor d/2\rfloor}\ge2^d/(d+1)\). This estimate
is **per fixed odd tuple**. Summing it over all tuples could lose
the entire gain.

## When the test is exact

Use all \(d\) traces for the moment. Let \(G=(\operatorname{Tr}(T_iT_j))\)
and \(C(x)_{ij}\) be the linear functional \(T_l\mapsto x_l\)
evaluated on \(T_iT_j\), as in [M4](MAEDA_PERIOD_ORDERS.md).
For a proposed full denominator \(M\), write \(e_p=v_p(M)\).
Choose local projectors of rank \(r\) with these exact exponents
at each tested prime, including two and all primes dividing \(M\).
The selected records prescribe traces to precision \(p^{h_p}\).

**Theorem M29 (A finite criterion for a common projector).**
Suppose
\[
                         H> M\,r(d-r)/d .                       \tag{57}
\]
An integer vector \(x\) with \(x_1=r\) satisfying the prescribed
trace congruences gives a rational projector realizing those trace
records, support and denominator if it passes the following tests.
They are also necessary.
\[
 \begin{gathered}
 z=M G^{-1}x\in\mathbb Z^d,\qquad
 \gcd(M,z_1,\ldots,z_d)=1,\qquad z_m\ne0,\quad z_{>m}=0,\\
                       0\preceq C(x)\preceq G .                  \tag{58}
 \end{gathered}
\]
It suffices to prescribe the first \(m\) traces if each scaled local
projector \(p^{e_p}P_p\) vanishes above \(m\) modulo
\(p^{h_p}\mathbb T_p\). In this case solve for \(z_1,\ldots,z_m\)
using the leading \(m\times m\) block of \(G\), set \(z_{>m}=0\)
and require all entries of \(x=Gz/M\) to be integral.

*Proof.* Write \(Y=\sum_i z_i T_i/M\). Its regular trace is \(r\).
In real character coordinates the two forms in (58) are the
diagonal forms with entries \(\sigma(Y)\) and 1, respectively.
Thus \(0\le\sigma(Y)\le1\) and
\[
       0\le L=M\operatorname{Tr}(Y-Y^2)
          =Mr-z^t x\le M(r-r^2/d).
\]
The last inequality is Cauchy–Schwarz. This is an integer. At a
tested place, \(P_p^2=P_p\) and \(\operatorname{Tr}(P_p)=r\), so
\[
 -L=\sum_{i=1}^d [M(Y+P_p)]_i
                    \big(x_i-\operatorname{Tr}(P_pT_i)\big),    \tag{59}
\]
where brackets denote Hecke coordinates. The first factors are
integral at \(p\). For \(i\le m\) the second factors vanish modulo
\(p^{h_p}\). For \(i>m\) either the same is true or the first
factors vanish there and the second are integral. Hence \(H\mid L\).
By (57), \(L=0\). Each nonnegative \(\sigma(Y)(1-\sigma(Y))\)
vanishes, proving idempotence. The gcd and support tests give the
exact denominator and last index. The leading block used in the
shorter test is positive definite. Necessity follows by taking
\(Y=P\). \(\square\)

The conclusion identifies the prescribed residues and exponents.
Different local projectors can have the same record. To identify
a particular local projector, separate those choices by more traces
or digits. This is possible since the full trace form is nonsingular
and the lists are finite.

**Corollary M30 (One bounded vector per odd choice).**
For a proposed odd denominator \(N\) satisfying (50), fix a tuple
of odd records on the first \(m\) traces at the primes of \(N\)
with \(h_p=e_p\) and scaled support as in M29. For all
sufficiently large power-of-two weights this tuple determines at
most one dyadic subset that can occur globally, without enumerating
dyadic subsets. Once that subset and its denominator exponent \(c\)
are known, for \(M=2^cN\) satisfying M11's second bound in (17),
precision \(h_2=c+k\) determines at most one bounded prefix through
\(m\). These precisions suffice for (57).

*Proof.* By (50) and \(e_2(k)=O(k)\),
\(\log N\ge (k/2)\log k-O(k)\), whereas
\(\log(2B_2)\le(k/2)\log 2+O(\log k)\). Thus \(N>2B_2\)
eventually. The odd records alone give at most one integer \(x_2\)
by (55). Decode it by (53), rejecting a failed residue or wrong rank.
Now \(c\le e_2(k)=O(k)\) and \(\beta_d+1\le 6d+2\le k\)
by the factorial formula. Using (17), \(H=2^k M\) satisfies
\[
 H\ge\sqrt2\,e^{(\log 2-0.35)k}m^w
                  >d^2m^w\ge2\max_{1\le j\le m}B_j
\]
for \(k\ge32\), since \(2r\le d,\ \tau(j)\le j\), and the
exponential exceeds \((k/12)^2\) at 32 with larger logarithmic
derivative thereafter. Also \(2^k>r(d-r)/d\). Apply (55) and
M29. The binary precision here is on traces. Computing them from
a matrix can require extra working digits. \(\square\)

There is a specific saving at the split quadratic blocks of
[M23](MAEDA_SQUARE_ZERO.md). Suppose \(s\) such primes contribute
positive exponents \(e_p\). Fix everything in the odd tuple except
which of the two lines is taken at each of these primes. In the
block \(X^2=u\), write \(T_j=b_j+c_j X\) after projection. Flipping
the choice changes its trace by \(\pm2c_j\sqrt u\). The two trace vectors
agree modulo \(p^{e_p}\) on *every* coordinate. Some \(c_j\) is
a unit because the images of the basis span the block, so they
differ modulo \(p^{e_p+1}\) on the full vector.

Under M30, reconstruct just once at the common precisions. Test
the resulting full \(x\) at one extra digit for each such prime.
**At most one of the \(2^s\) orientations can survive**, including
when the dyadic choice was initially free. The argument still works
if the scaled support condition already removed some choices.
This saves choices, with no automatic saving in the exponent if
one orientation survives. The distinction matters for (56).

## A strict reduction at weight 128

**Proposition M31 (Two simultaneous exclusions).**
Set \(k=128,\ d=m=10\) and \(1\le r\le5\). Use all actual local
rank-\(r\) projectors, including integral ones. At each of
\(2,3,7,17,19\) the algebra splits into ten lines. For every such
rank the largest denominator exponents are respectively
\(36,13,2,0,0\), attained even with last index 10 at the first
three places. In particular M26 at this support allows
\(3^{13}7^2\) at the two indicated odd primes.

1. With \(J=\{2\}\) and precisions \((38,17,9)\) at \(2,3,7\),
   the maximum contribution of 3 and 7 over the surviving tuples
   is \(3^{11}7^2\), a factor of nine smaller. With \((38,17,10)\)
   there are no survivors.
2. With precisions \((38,13,4,4,5)\) at \(2,3,7,17,19\), the
   \(T_2\) test alone still allows \(3^{13}7^2\). The joint test
   \(J=\{2,3\}\) leaves no tuple. Dropping any one place makes
   that joint test feasible. So does letting the two coordinates
   use different subsets at 19.

These are statements about (52) and the indicated local records.
Neither (57)–(58) nor any global discriminant bound is used in
the exclusions. The numbers are contributions of the named primes,
not a factorization of the entire M26 product.

*Proof by exact calculation.* The [checker](check_maeda_trace_sieve.py)
uses [the Fourier construction of M15](check_maeda_projectors.py)
for \(T_2,T_3,T_5,T_7\), and obtains the other basis operators
by the Hecke recurrence. Let \(f=\det(X-T_2)\). In each residue
disk \(a+p^b\mathbb Z_p\) substitute \(a+p^b X\) into \(f\)
and remove the common power of \(p\). Branch over roots of the
reduction, using Newton iteration once the root is simple. Finding
ten distinct roots at each prime certifies exhaustion by degree.
At two the slopes are
\(3,7,13,15,17,25,29,31,33,37\), so 38 bits already distinguish
all subsets.

For a root \(\alpha\) the line projector is
\[
           P_\alpha=\frac{(f(X)/(X-\alpha))(T_2)}{f'(\alpha)}.
\]
At a residue \(a\) to \(b\) digits put \(t=v_p(f'(a))\), let
\(E\) be the displayed local maximum and \(h\) the largest trace
precision used there. The checker verifies \(b\ge2t+E+h\) and
\(f(a)\equiv0\bmod p^{b+t}\), with \(b=440\) at two and 80
elsewhere. Synthetic division gives the numerator modulo
\(p^{t+E+h}\). The derivative divided by \(p^t\) is a unit known
to this same precision. Dividing by the remaining \(p^t\) and
scaling by \(p^E\) gives \(p^E P_\alpha\bmod p^{2E+h}\).
Integrality at that scale, the equation, trace, partition of
unity and \(T_2\) value are checked.

Sum these matrices over each subset. If the least entry valuation
capped at \(E\) is \(v\), the denominator exponent is \(E-v\).
Indeed membership in the order is equivalent to preserving the
integral cusp lattice by M1. Full support is witnessed by a nonzero
first-row last-column entry, since this is the scaled
\(a_1(P h_d)\) of M11. For each positive odd exponent the checker
also reduces after removing the content, tests square zero, rank,
trace kernel and (40)–(41) using [the Smith routines](check_maeda_square_zero.py).
Here \(m=d\), so (40) only uses \(j=1\). The reduced cusp action is
dual to multiplication, hence has the required rank. The witnesses
are actual projectors, so they pass (42) at arbitrary precision.

For \(l=3,5\) places the respective counts before (55) are
\[
        \sum_{r=1}^5\binom{10}r^l
                    = 27\,084\,133,\quad 1\,449\,732\,948\,157 .
\]
For \(n_p=p^{h_p}\) multiply the local residues by the CRT weights
\((H/n_p)((H/n_p)^{-1}\bmod n_p)\). Sort all sums at the last
two places modulo \(H\), retaining their indices, including ties.
For each choice at the other places with weighted sum \(u\),
search the closed interval of radius \(B_2\) about \(-u\) on
the residue circle, splitting at zero if needed. This counts every
tuple satisfying (55) exactly once since \(2B_2<H\). Recover
\(x_3\) for each hit using those very indices.

The following are **all** hits for \(T_2\) in the two tests before
the extra digit at 7. Both have rank four and full support at all
their places. Each row gives the least nonnegative residues for
the indicated place, in the order \(x_2,x_3\).

| Place | Three places | Five places |
|---:|---:|---:|
| 2 | 86603988992, 85910807856 | 123244988800, 202990760368 |
| 3 | 27934092, 103559661 | 1492911, 524880 |
| 7 | 27153962, 5088247 | 598, 1347 |
| 17 | | 49390, 59521 |
| 19 | | 1658404, 2085041 |

At three places the first trace is \(-24787606104013012992\)
with exponents \((36,11,2)\). The largest pair modulus
\(2^{38}3^{17}\) is at most \(2B_2+1\) even at rank one, so
**every pair** passes the interval test. Lifting 7 from 9 to
10 digits removes the last tuple. Even then every pair passes
in ranks 2 through 5.

At five places the first trace is \(-64220621378058368640\)
with exponents \((34,13,2,0,0)\). Both first traces also satisfy
\[
       (d x_2-r G_{12})^2\le r(d-r)(dG_{22}-G_{12}^2),
\]
by direct substitution, the Cauchy bound after removing scalars.
But the least absolute representative for the second trace at five
places is
\[
 -91733547800873023672670730767952,\qquad
 B_3=15859506223663557289669838862174 .
\]
Removing any prime reduces the modulus to at most \(2B_3+1\),
so the retained rank-four tuple restricted to the remaining places
works for both coordinates. Alternatively, keep the first four
places unchanged and take the first four roots at 19 in increasing
lexicographic order of digits starting with the units. This allows
\(x_3=13024005919676601921008823251376\) but fails the \(T_2\)
test. This proves both exclusions. \(\square\)

### Replay and remaining estimate

Run from the root with CPython 3.12.3, python-flint 0.9.0 and
FLINT 3.6.0.

    .venv/bin/python research/arithmetic/check_maeda_trace_sieve.py

The internal run reproduced the two singletons and the empty
three-place list after lifting. The checker compares the circular
search with exhaustive enumeration on small lists with ties and
boundary hits. It also checks the denominator test on an order
in a split algebra and rejects a corrupted trace. No independent
replay, formal verification or external review is recorded.

The remaining problem is to control the **maximum** in (54).
For example, it would suffice to prove, uniformly over \(m,r\)
with nonempty lists, that the loss in (56) is at least
\(\log U_{m,r}-(1/2-\epsilon)k\log k\) for some fixed
\(\epsilon>0\) along an unbounded sequence of dyadic weights.
That requires a loss of exponent for every candidate vector where
the old product is too large. Counting discarded choices alone
cannot give it. Neither this estimate nor irreducibility on an
infinite sequence follows from M31. The full symmetric group in
[Maeda's conjecture, Conjecture 1.1](https://arxiv.org/pdf/1207.3480)
is a separate issue.
