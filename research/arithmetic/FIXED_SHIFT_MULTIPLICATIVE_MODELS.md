# Hardy–Littlewood models for fixed shifts of multiplicative indicators

The fixed-shift problem separates into evaluating a local model and comparing it
with the actual indicators at the full sparse scale. The model evaluation below
works at every fixed order for periodic first-power prescriptions, with arbitrary
prime-power rules and a joint residue condition. It gives the coefficient in the
proposed asymptotic and an unconditional upper bound of that order for the actual
count. It also gives an asymptotic for two sums-of-two-squares slots with any fixed
number of additional dense slots, under the analytic inputs of the Gaussian pair
theorem. For a fixed Gaussian triple, progression-localized pair asymptotics also
give a reduction to a single cubic correlation for a slowly growing periodic model.

Freiberg, Kurlberg and Rosenzweig's [Conjecture 1.1](https://arxiv.org/abs/1701.01157)
already gives the all-Gaussian specialization. Heimrath's [hypothesis U(k) in §4](https://arxiv.org/abs/2611.32160)
extends that formulation to a fixed genus and asks for uniformity over shifts up
to the mean-spacing scale. Matthiesen's [Theorem 2.1](https://arxiv.org/abs/1606.04482)
and Loughran–Matthiesen's [Theorem 1.9](https://doi.org/10.4171/jems/1374)
require pairwise linearly independent nonconstant parts. Every nonconstant part
here is \(n\). The arithmetic factors extend the finite-character formula in
[the independent-form theorem](MULTIPLICATIVE_HARDY_LITTLEWOOD.md).

## The model and its coefficient

Fix distinct integer shifts \(h_1,\ldots,h_k\), an even modulus \(Q\), and
multiplicative indicators \(f_i\) extended by zero to nonpositive integers. Put
\(G=(\mathbb Z/Q)^\times\). For \(p\nmid Q\), assume
\(f_i(p)=\mathbf1_{p\bmod Q\in S_i}\) for a nonempty \(S_i\subset G\).
At primes dividing \(Q\) and at higher prime powers, the zero-one rules are
arbitrary. Write \(H_i=\langle S_i\rangle\), \(\alpha_i=|S_i|/|G|\), and
\(\kappa=\sum_i(1-\alpha_i)\). For each prime put
\[
 \nu_{i,p}=(1-1/p)\sum_{e\ge0}f_i(p^e)p^{-e},\qquad
 c_i=\frac{1}{\Gamma(\alpha_i)}
         \prod_p (1-1/p)^{\alpha_i-1}\nu_{i,p}.
\]
The \(c_i>0\) are the one-variable Selberg–Delange constants, with the
products taken in prime order. Formula (H.2) of the independent-form note gives
this normalization. Allowing nonzero exponents at the finitely many primes
dividing \(Q\) multiplies the coprime constant by the corresponding Euler
factors. In the convolution proving this, the tail of the fixed-prime smooth
parts \(a>\sqrt X\) has total reciprocal mass \(O_Q(X^{-1/4})\).

Put \(y=\exp((\log X)^{2/5})\), and let \(a_y(t)=\prod_{p\le y}p^{v_p(t)}\)
for \(t>0\). For large \(X\), all primes of \(Q\) lie below \(y\). Define
\[
 D_{i,X}(t)=c_i(\log X)^{\alpha_i-1}\prod_{p\le y}\nu_{i,p}^{-1}
       f_i(a_y(t))[G:H_i]\,\mathbf1_{(t/a_y(t))\bmod Q\in H_i}.
 \tag{1}
\]
Set \(D_{i,X}(t)=0\) for \(t\le0\). The residue test uses the quotient
after removing the small-prime part. Higher powers of primes outside \(S_i\)
can change the coset of a value, even when they leave its density exponent
unchanged.

For \(\boldsymbol\chi\in\prod_i H_i^\perp\), let
\[
 B_p(\boldsymbol\chi)=\int_{\mathbb Z_p}
     \prod_i f_i(p^{v_p(t+h_i)})\chi_i(p)^{-v_p(t+h_i)}\,dt
      \qquad(p\nmid Q).
\]
Use normalized Haar measure throughout. On \(\prod_{p\mid Q}\mathbb Z_p\),
write \(e_{i,p}=v_p(t+h_i)\). Define the unit \(u_i\bmod Q\) by
reducing \((t+h_i)/p^{e_{i,p}}\prod_{q\mid Q,\ q\ne p}q^{-e_{i,q}}\)
modulo \(p^{v_p(Q)}\) in the \(p\)-adic coordinate. Values on the null
sets \(t+h_i=0\) may be assigned arbitrarily. Put
\[
 A_Q(\boldsymbol\chi)=\int_{\prod_{p\mid Q}\mathbb Z_p}
    \prod_i \left[\chi_i(u_i)\prod_{p\mid Q}f_i(p^{e_{i,p}})\right] dt,
 \quad
 \mathfrak S=\left(\prod_i c_i\right)
    \sum_{\boldsymbol\chi\in\prod_i H_i^\perp}
    \frac{A_Q(\boldsymbol\chi)}{\prod_{p\mid Q}\prod_i\nu_{i,p}}
    \prod_{p\nmid Q}\frac{B_p(\boldsymbol\chi)}{\prod_i\nu_{i,p}}.
 \tag{2}
\]
Outside the primes dividing \(Q\prod_{i<j}(h_j-h_i)\), the roots of the
shifts modulo \(p\) are disjoint. Writing \(m_p=\#\{i:f_i(p)=0\}\), the
numerator and denominator of each good-prime ratio are both
\(1-m_p/p+O_k(p^{-2})\). This uses \(\chi_i(p)=1\) whenever
\(f_i(p)=1\). Thus the products converge absolutely.

**Theorem (fixed-shift model).** For any fixed residue class \(a\bmod q\),
\[
 \sum_{X<n\le 2X\atop n\equiv a\ (q)}\prod_i D_{i,X}(n+h_i)
       =\left(\mathfrak S_{a,q}+o(1)\right)\frac{X}{(\log X)^\kappa}.
 \tag{3}
\]
Here \(\mathfrak S_{a,q}\) uses (2) with \(n\equiv a\bmod q\) inserted in
the joint Haar integrals at the primes dividing \(q\). In particular
\(\mathfrak S_{0,1}=\mathfrak S\), and the coefficients are real and
nonnegative. The actual tuple count is \(O(X/(\log X)^\kappa)\).

**Proof.** Omit a fixed finite set of sieve primes containing the divisors of
\(Qq\prod_{i<j}(h_j-h_i)\) and all primes up to \(2k\). At another prime
\(p\), call valuation one forbidden in a slot when \(f_i(p)=0\). The union
of these forbidden classes has size \(m_p(p-1)\) modulo \(p^2\). For a
squarefree sieve divisor \(d\), the Chinese remainder theorem bounds the
remainder in the root count on an interval by \(k^{\omega(d)}d\). The same
bound applies inside a single progression if the primes dividing its modulus
are omitted from the sieve. The progression's length parameter is then
\(X/\text{modulus}\). This uses a single residue class at every marked prime.

Apply the fundamental lemma in
[Richert, Theorem 11.7](sources/richert-sieve-methods-1976.pdf), at level
\(X^{1/100}\). The theorem applies to counts of divisibility by products of
sieve primes by assigning to each integer the squarefree product of the primes
at which it lies in a forbidden class. The local density is at most \(k/p\)
and bounded away from one. The dimension bound follows from prime Mertens,
and the total weighted remainder is \(O_k(X^{1/40})\) since it is at most
\(\sum_{d\le X^{1/100}}(3k)^{\omega(d)}d\). At a cutoff \(z\), the product
of retained factors is \(\asymp(\log z)^{-\kappa}\) by Mertens in fixed
progressions. Omission of one further prime costs a bounded factor. With
\(z=X^{1/1000}\), this proves the actual upper bound. With \(z=y\), the
fundamental-lemma relative error tends to zero faster than any reciprocal
power of \(\log X\).

For the model count, first fix \(R\) containing the omitted sieve primes.
For \(R<p\le y\), replace the local rule in each slot by the first-power
rule allowing every exponent if \(f_i(p)=1\) and only zero otherwise.
The residue mask after this replacement receives no nontrivial coset from
those primes. A discrepancy in the unscaled product of masks is supported on
\(p^2\mid n+h_i\) for some \(R<p\le y\). On its progression apply the
valuation-one upper sieve to the remaining primes up to \(y\). Both masks
still require these valuation-one exclusions. The total discrepancy is
\[
 O\left(X(\log y)^{-\kappa}\sum_{p>R}p^{-2}+yX^{1/40}\right).
\]
For primes \(p\le R\), also discard valuations at least \(M\) in any slot.
The same argument on \(n\equiv-h_i\pmod {p^M}\) gives a discrepancy
\(O(X(\log y)^{-\kappa}\sum_{p\le R}p^{-M})+O_R(X^{1/40})\).
The scale removed in these unweighted estimates is restored by the prefactor
in (1), which in the product is \(O((\log X)^{-\kappa}(\log y)^\kappa)\).

For fixed \(R,M\) the retained valuations and unit parts are fixed by a finite
progression partition. At primes dividing \(Q\) keep precision
\(p^{M+v_p(Q)}\), so the division used to define \(u_i\) is determined.
In each progression, primes \(R<p\le y\) now exclude \(m_p\) classes
modulo \(p\), so the fundamental lemma evaluates the count with their full
product of densities. The remainder summed over the fixed partition is
\(o(X/(\log X)^A)\) for every fixed \(A\). On that partition expand each
\([G:H_i]\) times its residue mask as the sum of the characters in
\(H_i^\perp\). The character on the unit part contributes \(A_Q\), and
the small-prime factors removed from the unit part contribute the inverse
powers in \(B_p\). The congruence modulo \(q\) is retained in the finite
integrals. Let \(X\to\infty\), then \(M\to\infty\), then \(R\to\infty\).
The two discrepancy bounds and absolute convergence give (3). Nonnegativity
follows from (1) and (3). \(\square\)

## Two sparse slots with dense restrictions

**Corollary (two Gaussian slots with dense restrictions).**
Suppose the first two slots are the Gaussian indicator \(b\) of sums of two
squares, and every remaining slot satisfies \(f_i(p)=1\) outside a finite set
of primes. Then under the ZF and G inputs of
[the Gaussian pair theorem](CONNORS_KEATING_INDICATOR_CORRELATIONS.md#1-statement-and-imported-inputs),
\[
 \sum_{n\le X}\prod_i f_i(n+h_i)
      =\left(\mathfrak S+o(1)\right)\frac{X}{\log X},
 \tag{4}
\]
where (2) uses any fixed multiple of four containing the exceptional primes
of the dense slots. Such a modulus describes the Gaussian prime support by
all its unit classes that are \(1\bmod4\), and the allowed exponents at the
primes of the modulus are still the actual exponents. Set \(f_1=f_2=b\).

First the Gaussian comparison holds on every fixed progression of the start
integer. Insert the progression test in the first endpoint and its model,
and select the same banks in the narrower class \(1\bmod\operatorname{lcm}(4,q)\).
The test is invariant under those primes. In (C3) it multiplies the periodic
weight by a fixed-period factor after the smooth record is fixed. The
positive envelope (C4) still holds by the Gaussian record-sieve proof,
which counts the same CRT atoms for these banks and permits the nonnegative
restriction. Hence the [binary comparison theorem](SPARSE_ARITHMETIC_MODEL_COMPARISON.md#2-shared-comparison-theorem)
applies. On the bulk interval \((X,2X]\), its Gaussian Hankel model is (1)
up to relative \(O((\log X)^{-1/2})\) off the discarded smooth-record set,
by [(CK.14)](CONNORS_KEATING_INDICATOR_CORRELATIONS.md#5-evaluation-of-the-model-product).
For an enlarged \(Q\), the corresponding \(H_i\) is the inverse image of
\(1\bmod4\), so the same mask results. The regular record contribution
is \(O(X/\log X)\) by (3), and the exceptional set is superlogarithmically
small by the one-variable smooth-record bound. This proves pair-to-model
replacement on each fixed progression.

Now approximate the dense tests by testing primes up to fixed \(R\), with
valuations below a fixed cap \(M\). This is a union of residue classes
modulo a fixed integer. For the actual pair, a missed dense test at
\(R<p\le X^{1/1000}\) requires \(p^2\mid n+h_i\) and costs in total
\(O((X/\log X)\sum_{p>R}p^{-2}+X^{1/1000+1/40})\) by the marked upper
sieve on the two Gaussian slots. The larger primes cost
\(O(X^{1-1/1000}+\sqrt X)\) by counting square divisors directly. For the
model pair use the same marked sieve up to \(y\), including its model
prefactor, and count square divisors directly beyond \(y\). Valuations above
the fixed cap at \(p\le R\) cost \(O((X/\log X)\sum_{p\le R}p^{-M})\) in
each case, apart from the power-smaller sieve remainders. Transfer on the
finite progression test and take the same successive limits as in (3).
This compares the actual tuple with the model pair times the dense tests.
Each dense \(D_{i,X}\) has trivial coset, prefactor tending to one, and
differs in support from its dense indicator only at square divisors with
prime \(>y\). Thus its insertion changes the normalized limit by \(o(1)\).
Use (3) and sum over dyadic intervals to obtain (4).

## Fixed Gaussian triples and a periodic comparison

**Proposition (fixed Gaussian cubic reduction).** Under the same ZF and G
inputs, the fixed Gaussian triple law is equivalent to an all-centered cubic
estimate for the periodic model constructed below.

Let \(P_j(t)\) test the Gaussian local conditions at \(2\) and at the inert
primes \(p\le j\), for \(j\ge3\), discarding valuations \(v_p(t)\ge j\) at
these primes. At two, the test below the cap is that the odd part is
\(1\bmod4\). The function \(P_j\) is periodic, and we write \(m_j>0\) for its
mean over a period. Define \(V_{j,X}(t)=K P_j(t)/(m_j\sqrt{\log X})\),
where \(K\) is the Landau–Ramanujan constant.

Fix a tuple of distinct shifts and choose at most two of its slots to carry
actual indicators \(b\). Put \(V_{j,X}\) in every other slot. For fixed \(j\)
the periodic masks impose finitely many progression tests on the actual
slots. For two actual slots use the progression comparison proved above.
For one use recordwise centering (C3) from the Gaussian model proof,
with the fixed periodic test on each record. Summing the retained reciprocal
records costs a fixed logarithmic power, and the smooth-record tail and the
endpoint smoothing errors are negligible by the bounds in Sections 2 and 5
of the [Gaussian indicator proof](CONNORS_KEATING_INDICATOR_CORRELATIONS.md).
With no actual slots, count the residue classes directly.

These mixed products have leading scale \(X/(\log X)^{k/2}\).
The coefficient is \(K^k\) times the product of joint-to-marginal local
density ratios. In the actual slots the local tests are the full Gaussian
tests from (2) with \(Q=4\). In the other slots the local tests are the
finite tests defining \(P_j\), and their one-slot factors multiply to
\(m_j\). This follows by adding (3) over the retained progressions and
using \(m_j^{-1}\) for each periodic slot. At each prime the joint and
marginal tests converge to the full Gaussian tests as \(j\to\infty\).
At odd primes outside the fixed collision primes, failures in different
slots are disjoint and each has probability at most \(1/p\), uniformly in
\(j\). The normalized factor is consequently \(1+O_k(p^{-2})\).
The mixed coefficients converge to the full Gaussian coefficient.

Choose \(j=j(X)\to\infty\) sufficiently slowly for every mixed term with
at most two actual slots to have this limit. Such a choice follows by taking
successive thresholds in \(X\) for the finitely many mixed terms at each
fixed \(j\). In particular, if \(k=3\) and \(\xi_X=b-V_{j(X),X}\), expansion
of the product gives the equivalence between the fixed triple law and
\[
 \sum_{X<n\le2X}\prod_{i=1}^{3}\xi_X(n+h_i)
                   =o\bigl(X/(\log X)^{3/2}\bigr).
\]
The normalization and the mixed limits come from fixed progressions.
The periodic model's cutoff is chosen by a diagonal limit and differs from
the scale \(y\) used by the weighted-dilation proof.

## Three-sparse-slot benchmarks

For the Gaussian indicator and \(Q=4\), the good-prime characters are
trivial on every permitted exponent. The character sum at two gives \(2^k\)
times the joint probability of the dyadic norm condition. Thus (2) gives
the coefficient of Freiberg, Kurlberg and Rosenzweig's Conjecture 1.1.
At \((0,1,2)\) the joint dyadic mass is \(1/16\): \(n\) must lie in
\(8\mathbb Z_2\), and half that ball satisfies the remaining norm condition
at \(n\). At odd inert primes the three forbidden-valuation events are
disjoint and each has mass \(1/(p+1)\). The coefficient is
\[
 \frac{K^3}{2}\prod_{p\equiv3\ (4)}\left(1-\frac3{p^2}-\frac2{p^3}\right)
     =\frac K4\prod_{p\equiv3\ (4)}\left(1-\frac{2}{p(p-1)}\right),
\]
the expression in [Freiberg–Kurlberg–Rosenzweig, §2.1](https://arxiv.org/pdf/1701.01157).

For pure semigroups generated by prime classes \(S_i\), with primes dividing
\(Q\) excluded, (2) simplifies. Let \(r\) count \(t\bmod Q\) with
\(t+h_i\in H_i\) for all \(i\). At \(p\nmid Q\), let \(d_p\) count the
distinct classes \(-h_i\bmod p\) among the slots forbidding that prime.
Then
\[
 \mathfrak S=\left(\prod_i c_i\right)\frac{Q^{k-1}r}{\prod_i|H_i|}
     \prod_{p\nmid Q}\frac{1-d_p/p}{(1-1/p)^{m_p}}.
\]
In particular, for \(C_{12}\) at shifts \((0,12,24)\), the model has
scale \(X/(\log X)^{9/4}\) and positive coefficient
\[
 144c_{12}^3\prod_{p\nmid12,\ p\not\equiv1\ (12)}
               \frac{1-3/p}{(1-1/p)^3},
\]
with \(c_{12}\) as in [(S.4)](SPLITTING_SEMIGROUP_LOCAL_GLOBAL.md#exact-constant).
Here the differences have no good-prime divisors and the smallest good
forbidden prime is five. The common residue test is essential. For example,
the semigroup generated by primes \(1\bmod4\) forces every value to be
\(1\bmod4\), so shifts \((0,2)\) give zero even though all separate
valuation-only tests admit solutions.

For the general fixed-shift theorem the remaining estimate is
\[
 \sum_{X<n\le2X}\left(\prod_i f_i(n+h_i)-\prod_i D_{i,X}(n+h_i)\right)
          =o(X/(\log X)^\kappa).
\]
Using (1) in a slot-by-slot comparison introduces centered pair tests against
a third shifted sparse weight at scale \(X/(\log X)^\kappa\).
That third model depends on primes up to \(y\). The
weighted-dilation argument in the current pair proof uses two endpoints.
A third physical argument sees the selected dilation label, as
shown by the [direct insertion tests](AVERAGED_GAUSSIAN_NORM_TRIPLES.md#tests-of-direct-use-of-the-two-endpoint-graph).
The same note controls mixed triple terms after window averaging. The
pointwise estimate for three sparse shifts belongs to
`GAP-HL-DEPENDENT-SPARSE-CORRELATIONS`.
