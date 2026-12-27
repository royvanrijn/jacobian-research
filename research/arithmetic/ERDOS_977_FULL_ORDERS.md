# Simple primes of full order in powers and Pell traces

There are two reasons to prescribe the order. A prime in \(2^n-1\)
need not distinguish \(n\) from a proper divisor. In the
[prime tests for #364](ERDOS_364_PELL_AND_JOINT_DETERMINANT.md#prime-orders-for-the-pell-traces)
different orders can force different new factors into the same index.
We obtain a large prime for each order and use the product of those
primes to bound growth of the index. We also obtain a bound for the
largest simple prime in \(2m+1\) when \(m,m+1\) are powerful.

The [rational calculation](ERDOS_936_977_SIMPLE_DIVISORS.md#simultaneous-orders-for-both-signs)
allows a bounded cofactor. To remove it we use a **varying-field**
height theorem. We give both the quantitative and qualitative inputs.
The latter already suffices for the prime and index bounds.

## Order and size

Use either of the following data, with \(n>2\).

| Base \(z=A/B\) | \(h\) | Positive integer \(Z_n\) |
|---|---|---|
| Coprime integers \(A>B\ge1\) | \(\log A\) | \(\Phi_n(A,B)\) |
| \(A=\epsilon=t+u\sqrt D>1,\ B=1\), \(t,u\) positive integers, \(D>1\) squarefree, \(t^2-Du^2=1\) | \((\log\epsilon)/2\) | \(\epsilon^{-\varphi(n)/2}\Phi_n(\epsilon,1)\) |

Here \(\Phi_n\) is the homogeneous cyclotomic polynomial. In the second
row conjugation sends \(\epsilon\) to its inverse. Reciprocity fixes the
displayed algebraic integer, hence it is rational integral. Conjugate
pairs of roots give positivity. Write \(T_j=(\epsilon^j+\epsilon^{-j})/2\).
Order in the second row is in the units of the quadratic ring modulo \(p\).

Let \(S_n\) be the product of odd primes \(p\parallel Z_n\) with
\(p\nmid n\), also excluding \(p\mid D\) in the second row.
Write \(L=\log\log n\). All errors are uniform in the data.

**Theorem 1 (Simple mass of full order).**
Every prime counted in \(S_n\) has order \(n\) for \(z\).
With the field estimate (F) below,
\[
 \log S_n=\bigl(1+O(1/L)\bigr)\varphi(n)h.                    \tag{1}
\]
The estimate (V) alone gives \(1+o(1)\) in place of \(1+O(1/L)\).

**Corollary 2 (Large primes).**
For all sufficiently large \(n\), the primes in \(S_n\) exceeding
\(\varphi(n)^2h/64\) contribute at least \(\varphi(n)h/2\) in log mass.
In the first row they divide \(A^n-B^n\) exactly once. At order \(2n\)
they divide \(A^n+B^n\) exactly once. In the second row those at order
\(4k\) divide \(T_k\) exactly once. This also proves the common cofactor statement with \(r=1\),
since the ratio of \(p-1\) to the exact order in the rational case
is prime to \(p\), preserving simplicity on lifting. In particular at every sufficiently
large index the two signs in [#977](ERDOS_936_977_SIMPLE_DIVISORS.md)
admit the full orders \(n,2n\), simultaneously for every rational base.

### Relation to the literature

We specialize the twists in [Pineda Montoya, §§3–4](https://hexagonmath.org/pdf/2612.02055v1#page=13).
His [Theorem A](https://hexagonmath.org/pdf/2612.02055v1#page=4)
gives stronger constants for real Lehmer pairs under a varying-field
hypothesis. His [Theorem 10.3 on prescribed branches](https://hexagonmath.org/pdf/2612.02704v1#page=16)
gives the quantitative simple-ideal estimate for algebraic bases,
with growing degrees and prescribed roots of unity, under (F).
Here one twist for each primitive root of a single auxiliary order
suffices. We work directly with the rational integers \(Z_n\) and
give the applications to the two index tests below.

## Two field inputs

Let \(E\) have absolute degree \(f\), and put
\(\Delta_E=f^{-1}\log|\operatorname{disc}E|\). For \(x\in E\setminus\{0,1\}\)
use absolute logarithmic height \(h_E(x)\). Write \(R_E(x)\) for the sum
of \(\log N\mathfrak p/f\) at finite primes where \(x\) or \(1-x\) is
not a unit. The input from Alpöge, Anonymous and Claude, project 13, is
\[
 h_E(x)\le(1+1/(j+1))R_E(x)
 +2^{2^{2^{16}(j+2)}}\left(\Delta_E+
        (1+\log f)^{2^{2^{13}(j+2)}}\right)
 \quad(j\ge0\text{ integral}).                                 \tag{F}
\]
The inner arguments in the two towers are \(65536(j+2)\) and
\(8192(j+2)\). The third conjunct of the
[statement](sources/alpoge-statements/AbcInequalityFields.lean)
quantifies over all number fields despite its name. The
[solution](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/13-abc-number-fields/src/Statements/AbcInequalityFieldsProved.lean)
identifies the definitions and theorem type by reflexivity. The
[release record](sources/alpoge-project-13/FieldAbcRelease.txt)
distinguishes the original challenge with its placeholder from the proof.

For each fixed \(\eta>0\) the weaker estimate is
\[
 h_E(x)\le(1+\eta)R_E(x)+C_\eta f(1+\Delta_E).                  \tag{V}
\]
Indeed in (F) take \(1/(j+1)\le\eta\) and use
\((1+\log f)^b\ll_b f\) for fixed \(b\).

There is another route to (V). Use OpenAI's
[sharp higher abc](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Vojta/Unbounded/SharpHigherAbc.lean)
with length parameter two, exponent loss \(\eta\), relative degree
bound one, field cost parameter one and both fields equal to \(E\).
The tuple is \((x,-1,1-x)\). Its entries are nonzero and sum to zero.
The exceptional polynomial is 1 and the ratio field is \(E\).
The [relative charge](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Vojta/Unbounded/FieldTerms.lean)
vanishes and the cost is \(f(1+\Delta_E)\).
The [tuple height and radical](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Vojta/Unbounded/ProjectiveRadical.lean)
are normalized by \(f\). The tuple height dominates the height of
\([x:1]\) by dropping the last entry. Since \(-1\) is a unit the
radical counts precisely the stated primes. This is a separate use of
the theorem from the [rational specialization](ERDOS_943_RADICAL_AMPLIFICATION.md).
Both field inputs are imported. We have not built either proof here.

## Proof of Theorem 1

For a nonzero algebraic integer \(Y\) in \(E\), let
\[
 \mathcal D_E(Y)=\frac1f\sum_\mathfrak p
          \max(v_\mathfrak p(Y)-1,0)\log N\mathfrak p
\]
with integral valuations. We bound the extra copies in a product
that contains \(\Phi_n(A,B)\). It is important to choose the product
small enough that its degree is comparable to \(\varphi(n)\).

Put \(y=(\log n)/8,\ r=\prod_{p\mid n,\ p\le y}p,\ k=n/r\).
The [elementary primorial bound](ERDOS_936_977_SIMPLE_DIVISORS.md#a-finite-bound-for-all-four-sequences)
gives \(r\le4^y\le n^{1/4}\). Moreover
\[
 \frac{k\varphi(r)}{\varphi(n)}
 =\prod_{\substack{p\mid n\\p>y}}(1-1/p)^{-1}=1+O(1/L),          \tag{2}
\]
since there are at most \(\log n/\log y\) factors.
Take \(E=\mathbb Q(A,\zeta_r)\). Then \(f\le2r\) and
\(\Delta_E\ll h+\log(2r)\). Indeed the elements \(\zeta_r^i\)
and \(A\zeta_r^i\), \(0\le i<r\), span \(E\). Choose a basis among
them. The entries of its embedding matrix have modulus at most
\(\exp(2h)\). Hadamard's inequality bounds the square of the absolute
determinant by \(f^f\exp(4fh)\). This is a bound for the absolute discriminant
of the integral lattice spanned by the basis. That discriminant is a
multiple of the absolute field discriminant.

For each primitive \(r\)-th root \(\xi\), put
\(Y_\xi=A^k-\xi B^k\) and \(x=(A/B)^k/\xi\). Then \(h_E(x)=kh\),
by the absolute values at the embeddings and coprimality at finite
primes. Also \(f^{-1}\log|N_{E/\mathbb Q}Y_\xi|\le kh+\log 2\).
In the unit case half the embeddings send \(A\) to \(\epsilon^{-1}\).
The primes of \(AB\) cost at most \(2h\) in the rational case and
nothing in the unit case. Thus
\[
 R_E(x)\le 2h+kh+\log 2-\mathcal D_E(Y_\xi).                  \tag{3}
\]
For (F) choose \(j=\lfloor L/2^{18}\rfloor\). The logarithm of
the tower multiplier is \(O((\log n)^{(\log 2)/4})\), and
\[
 2^{8192(j+2)}\log(1+\log f)
 \ll(\log n)^{(\log 2)/32}(1+L).
\]
The additive cost is at most \((1+h)n^{o(1)}\). Since \(k\ge n^{3/4}\)
and \(h\) is bounded away from zero, (3) gives
\(\mathcal D_E(Y_\xi)\ll kh/L\).
For (V), \(f(1+\Delta_E)\ll n^{1/4}(h+\log n)=o(kh)\).
Taking any fixed \(\eta\) and then letting it tend to zero gives
\(\mathcal D_E(Y_\xi)=o(kh)\).

The product over \(\xi\) is \(\Phi_r(A^k,B^k)\), divisible by
\(\Phi_n(A,B)\) since taking \(k\)-th powers sends primitive \(n\)-th
roots to primitive \(r\)-th roots. Away from the primes above \(r\)
the roots of \(X^r-1\) remain distinct. Hence at most one \(Y_\xi\)
vanishes modulo a given prime there. At primes above \(r\) we may
lose at most one copy per factor when summing the defects. Therefore
\[
 \mathcal D_{\mathbb Q}(Z_n)\le\mathcal D_E(Z_n)
 \le\sum_\xi\mathcal D_E(Y_\xi)+\varphi(r)\log r.              \tag{4}
\]
The first inequality follows from \((ev-1)_+\ge e(v-1)_+\) at
ramification index \(e\) and the local degree formula. The unit
in \(Z_n\) does not affect the valuations. By (2) the right side is
\(O(\varphi(n)h/L)\) with (F) and \(o(\varphi(n)h)\) with (V).

Möbius inversion gives
\(\log Z_n=\varphi(n)h+O(\tau(n)h)\), using
\(1-(B/A)^i\ge1/A\) at the positive real embedding and the normalizing
unit in the second row. Here \(\tau(n)\le2\sqrt n\) and
\(\varphi(n)\gg n/L\) by [Lemma 4](ERDOS_936_977_SIMPLE_DIVISORS.md#choosing-a-common-divisor).
Deleting repeated primes with all their multiplicities costs at most
twice (4). Deleting the remaining excluded primes costs at most
\(\log(2n)+4h\), since \(D<\epsilon^2\). At the other primes the
cyclotomic factors of \(X^n-1\) are disjoint modulo \(p\), so the
order is exact in every residue field. In the quadratic case \(p\)
is unramified and these residue fields give the ring modulo \(p\).
This proves (1) and its qualitative version.

## From log mass to large primes

*Proof of Corollary 2.* In the rational case \(p\equiv1\bmod n\).
In the quadratic case the order divides \(p-1\) at a split prime
and \(p+1\) at an inert prime, since conjugation acts by inversion.
There are at most two reduced classes. For \(X=\varphi(n)^2h/64\)
we have \(X\ge n^{3/2}\) for all sufficiently large \(n\). Applying
[Montgomery and Vaughan, (1.10)](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3)
to \((1,1+X]\) bounds the log mass below or at \(X\) by
\(4X\log X/(\varphi(n)\log(X/n))\le12X/\varphi(n)\).
This leaves the claimed mass. The other cyclotomic factors contribute
no further copies at \(p\). For the plus sign use
\(A^{2n}-B^{2n}=(A^n-B^n)(A^n+B^n)\). For traces use
\(2T_k=\epsilon^{-k}(\epsilon^{2k}+1)\) and note that
order \(4k\) excludes a divisor of \(\epsilon^{2k}-1\).
\(\square\)

## Forced growth in the two order tests

**Theorem 3 (New factors of the running index).**
Take either running product \(M=M_B\) after testing primes up to \(B\)
in the [power](ERDOS_364_PELL_AND_JOINT_DETERMINANT.md#power-of-two-centers-and-forced-non-wieferich-primes)
or [Pell](ERDOS_364_PELL_AND_JOINT_DETERMINANT.md#prime-orders-for-the-pell-traces)
criterion of #364. In the first case let \(b\ge2\) be the even base
and \(W=b^{2M}-1\). In the second let \(W=T_M\) for the specified
Pell unit. Put \(w=\omega(M)\) and let \(Q\) be the largest prime
factor of \(M>1\).

For all sufficiently large \(Q\), at least \(2^w\) distinct primes in
the power case and \(2^{w-1}\) in the Pell case exceed both \(B\) and
\(Q\), divide \(W\) exactly once and are forced into every subsequent
product tested through \(W\) or farther. In particular \(W>B\), and
\[
 \log(M_W/M_B)\ \ge\ (1-o(1))\log W \qquad(Q\to\infty).          \tag{5}
\]
The estimates are uniform in the base or field.

*Proof.* The index is odd and squarefree in both tests. For every
\(d\mid M\) divisible by \(Q\) take orders \(d,2d\) at base \(b\)
or \(4d\) at base \(\epsilon\). Each order gives at least one prime by
Theorem 1, and distinct orders give disjoint sets. In fact **all**
primes from Theorem 1 at these orders exceed \(Q\). In the first
case \(Q\mid p-1\), in the second \(4Q\mid p-1\) or \(4Q\mid p+1\).
Thus \(p\nmid M\). In the power case lifting from the exact order to
\(2M\) preserves valuation one. In the Pell case the trace rank is
\(d\) and lifting from \(d\) to \(M\) also preserves valuation one.

Each such prime now requires divisibility of the index by \(p\),
since its trigger \(d\) divides \(M\). A prime at most \(B\) would
already divide \(M\), which is impossible. The trigger persists as
the product grows. Each prime is visited by \(W\) since it divides
\(W\). Finally
\[
 \sum_{\substack{d\mid M\\ Q\mid d}}\varphi(d)=(1-1/Q)M .
\]
For odd \(d\), \(\varphi(2d)=\varphi(d)\) and
\(\varphi(4d)=2\varphi(d)\). Summing the uniform mass from Theorem 1
therefore gives \((1-o(1))2M\log b\) or
\((1-o(1))M\log\epsilon\) respectively. This proves (5). \(\square\)

A stabilized product can have only bounded prime factors, with an
absolute bound in both tests. The
[partial-product argument](ERDOS_364_FORCED_PRIME_GROWTH.md#what-rational-abc-gives)
gives explicit index thresholds and a rate for (5) with rational
\(abc\) alone. At the four recorded indices a
[conditional count](ERDOS_364_FORCED_PRIME_GROWTH.md#four-recorded-products)
uses separate weighted estimates. The
[unconditional index test](ERDOS_366_NAM_BOUND.md#consequences-for-the-sweeps)
rules out stabilization at any product greater than one.

## A trace bound for every consecutive powerful pair

**Corollary 4 (Dependence on the Pell index).**
Let \(m,m+1\) be powerful and write \(2m+1=T_k\) in the
[period parametrization of #365](ERDOS_365_CONSECUTIVE_POWERFUL_TARGET.md#exact-count-by-pell-periods).
For all sufficiently large \(m\) the largest simple prime satisfies
\[
 P_1(2m+1)\gg \frac{\varphi(k)^2}{k}\log(2m+1)
 \gg \frac{k}{(\log\log(3k))^2}\log(2m+1).                      \tag{6}
\]
In particular a fixed upper bound on \(P_1(2m+1)/\log(2m+1)\)
bounds the index \(k\) and hence the period multiplier \(L_D\).

*Proof.* For large \(k\) use Corollary 2 at \(4k\),
\(\varphi(4k)\ge2\varphi(k)\) and \(\log T_k\le k\log\epsilon\).
For bounded \(k\) use the
[trace radical bound](ERDOS_936_977_SIMPLE_DIVISORS.md#the-kernel-and-trace-of-a-powerful-pair)
and \(\sum_{p\le x}\log p\le x\log4\), giving
\(P_1(2m+1)\gg\log(2m+1)\). The totient bound gives the second
inequality after adjusting the constant for small \(k\).
The period formula gives \(L_D\mid k\). \(\square\)
