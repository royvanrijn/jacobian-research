# Rational \(abc\) with three exponentials

Write \(R=\operatorname{rad}(abc)\) for the product of the distinct primes
dividing \(abc\), and set \(T_0(x)=x,\ T_{i+1}(x)=2^{T_i(x)}\).
The multiplier form of rational \(abc\) in project 11 of Alpöge, Anonymous
and Claude gives a useful saving. If the radical is too small, moving its
contribution to the left leaves a positive power of \(c\). This removes
one exponential from several [effective cutoffs](EFFECTIVE_ABC_POWERFUL_NUMBERS.md).
For consecutive products it pays to keep the multiplier until the last step.

## The imported inequality

For every integer \(n\ge0\) and positive integers \(a+b=c\) with
\(\gcd(a,b)=1\), the imported theorem gives
\[
 c\le K_n R^{1+1/(n+1)},\qquad K_n=T_3(12n+90).                 \tag{A}
\]
The product defining the radical is over the finite set of prime divisors.
The tower is evaluated on naturals and the exponent of \(R\) is real.

The [original challenge](sources/alpoge-statements/AbcInequalityRationals.lean)
comes from Alpöge's 7 December statements archive, retrieved on 15 December
2026 (69,913 bytes, SHA-256
`8320c39d8c43ba74d4ba5d3b2e3bb87a6340764d1c2e5d923d3f99f848636796`).
Its last declaration is a placeholder. The project 11
[statement](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/11-abc-roth-subspace-class-groups/src/Statements/AbcInequalityRationals.lean)
omits that declaration and keeps the definitions unchanged. In the
[proof entry](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/11-abc-roth-subspace-class-groups/src/Statements/AbcInequalityRationalsProved.lean),
`AbcInequalityRationalsProof.definitions_agree` identifies the four definitions
by reflexivity and `statement_eq_proof_type` identifies the theorem type.
The declaration `theoremProved` uses
[Arithmetic.abcInequalityRationals](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/11-abc-roth-subspace-class-groups/src/P/AbcPolynomialMethod/AbcOverRationals/RationalAbcTheorem.lean),
the first projection of `AbcPolynomialMethod.abc_and_logarithmicRadicalBound`.

[Sutherland's report](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/VERIFICATION.md) of 16 December 2026 records
the project tree, both challenge comparisons with standard axioms and
the kernel, comparator and closure checks for this target. The
[release manifest](sources/alpoge-project-11/RationalAbcRelease.txt)
pins the relevant files. Use the complete upstream project 11 with Lean
v4.34.1 and Mathlib d13f23b to build `lake build +Statements.AbcInequalityRationalsProved`.
We rely on the external result. We have not rebuilt the project or replayed
the exports locally. The deductions below are written proofs. The separate
[audit of the printed OpenAI argument](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#imported-height-bound)
remains open.

## From (A) to the maximum form

Fix \(n\ge0\) and write \(K=K_n\), \(e=1/(n+1)\). If \(R^e\ge K\),
then \(c\le R^{1+2e}\). Otherwise \(R<K^{n+1}\) and \(c<K^{n+3}\).
Writing \(K=2^Y\) gives \(Y=2^{2^{12n+90}}>n+3\), hence
\(K^{n+3}<2^{Y^2}=T_3(12n+91)\). Thus
\[
 c\le\max\{T_3(12n+91),R^{1+2/(n+1)}\}.                         \tag{B}
\]

For a prescribed \(\delta>0\), put \(m=\lceil1/\delta\rceil\) and \(j=m+1\).
If \(R^{1+\delta}\le c\), substitute \(R\le c^{1/(1+\delta)}\)
directly into (A) with \(n=m\). Since \(\delta\ge1/m\),
\[
 1-\frac{1+1/(m+1)}{1+\delta}
 \ \ge\ 1-\frac{m(m+2)}{(m+1)^2}=\frac1{(m+1)^2}.
\]
It follows that
\[
 R^{1+\delta}\le c\quad\Longrightarrow\quad
 c\le K_m^{(m+1)^2}<T_3(12j+79).                               \tag{C}
\]
Indeed \(2^{2^{12m+90}}>(m+1)^2\), so the preceding comparison with
\(2^{Y^2}\) still works. In particular
\(c\le\max\{T_3(12j+79),R^{1+\delta}\}\). Since \(j\ge2\),
\(12j+79\le24j+55\). This also gives the weaker thresholds
\(T_4(10^7j)\) and \(B_j=T_6(10^{15}j)\).

## The numerical radical inequality

For \(0<\eta<1\) set \(A(\eta)=T_3(12\lceil1/\eta\rceil+79)\).
Taking \(\delta=\eta/(1-\eta)\) gives \(j=\lceil1/\eta\rceil\).
The inclusion of equality in the hypothesis of (C) gives the strict conclusion
\[
 c\ge A(\eta)\quad\Longrightarrow\quad R>c^{1-\eta}.             \tag{D}
\]
This implies the numerical [inequality (L)](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#from-the-checked-log-inequality-to-the-maximum).
Indeed for \(0<\eta<1/2\), \(q=\lceil64000/\eta\rceil\) satisfies
\(50q\ge12\lceil1/\eta\rceil+79\), whence
\[
 \log c\ge H(\eta)=2^{2^{3\cdot 2^{50q}}}
 \ \Longrightarrow\ c>\log c\ge T_3(50q)\ge A(\eta).
\]
Thus every application of the numerical inequality has a second proof
route. The verification records for the two source theorems remain separate.

## Consequences for full triples and short blocks

* **Primitive 4-full triples (#939).** We have
  \(R^4\le abc\le c^3/4\). Take \(\delta=1/3\) in (C) to obtain
  \(c\le T_3(126)^{16}<T_3(127)\). The [Family 385 argument and search](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#a-uniform-cutoff-for-primitive-full-triples)
  already exclude these triples by a different route.
* **Width three (#364 and #137).** If \(t\ge2\) and the product
  \((t-1)t(t+1)\) is powerful, then the primitive sum
  \(1+(t^2-1)=t^2\) has radical at most \(\sqrt{t(t^2-1)}<t^{3/2}\).
  Again (C) gives \(t^2\le T_3(126)^{16}<T_3(127)\).
  This covers individual powerfulness as well as powerfulness of the product.
  The two existence questions remain open.
* **All hyperbolic orders.** For primitive \((p,q,r)\)-full triples with
  orders at least two and reciprocal sum below one, the
  [sorted orders](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#a-uniform-cutoff-for-primitive-full-triples)
  give \(R<c^{41/42}\). With \(\delta=1/41\), (C) yields
  \(c\le T_3(582)^{1764}<T_3(583)\).
* **Other uses of the maximum.** In [the small-width argument](EFFECTIVE_ABC_POWERFUL_NUMBERS.md)
  at \(\delta=1/32\), (3) holds with \(T_3(475)\) in place of \(B_{33}\).
  In the [Pell count](EFFECTIVE_ABC_POWERFUL_NUMBERS.md)
  the additive \(B_j\) can be replaced by \(T_3(12j+79)\), since above that
  threshold (C) supplies the same lower bound on the radical.

## A shorter threshold at variable width

Use the constants \(M_r,C'_r,D_r\) of the
[polynomial construction for #935](ERDOS_137_AND_935_SIMPLE_PRIME_COUNTS.md#an-effective-estimate-at-every-width).
Here \(P_r(m)=m(m+1)\cdots(m+r-1)\) and \(Q_2(N)\) removes all primes
of valuation one from \(N\). For \(r\ge2\) the bound (12) there holds for
\(m\ge\max(M_r,A(\eta))\), \(0<\eta<1/2\). Indeed for \(r\ge3\) the
primitive sum constructed there has largest member at least \(m\).
Apply (D) to it in place of (L). The factorization and the estimate
\(Q_2(N)\le(N/\operatorname{rad}(N))^2\) are unchanged. Width two
follows directly from \(m(m+1)\le2m^2\).

In particular for \(L_3=\log_2\log_2\log_2 m\ge182\) take \(\eta=24/L_3\).
Then \(12\lceil1/\eta\rceil+79\le L_3/2+91\le L_3\), so for \(m\ge M_r\)
\[
 Q_2(P_r(m))\le C'_r m^{2+48D_r/L_3}.                           \tag{E}
\]
Thus \(m^{2+o(1)}\) is an upper bound even along varying widths with
\(M_r\le m,\ D_r=o(L_3)\) and \(\log C'_r=o(\log m)\).

## An all-width cutoff for Erdős #137

Set \(K=K_5=T_3(150)\) and \(U=K^{10}\). Write \(M=n+k\), \(n\ge0\),
and let \(S_k(n)\) count the primes of valuation one in \(P_k(n+1)\).
Then
\[
 k\ge3,\quad S_k(n)=0\quad\Longrightarrow\quad M<U.              \tag{F}
\]
For every integer \(k\ge K^5\), the minimum of \(S_k(n)\) over \(n\ge0\)
equals the Ramanujan prime count \(\pi_R(k)\).

Suppose \(M\ge U\), so \(L=\log M\ge10\log K>10^{14}\).
If \(M\le k^2\), the [complementary comparison](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#the-complementary-range-and-the-exact-minimum)
gives a simple prime. For \(M>k^2\) and \(k\ge M^\alpha\), where
\(\alpha=2/9+10^{-7}\), the [two determinants](ERDOS_137_AND_935_SIMPLE_PRIME_COUNTS.md#two-determinants-for-large-square-divisors)
give \(S_k(n)>k/4\).

Assume \(3\le k<M^\alpha\). Every entry exceeds \(M/2\). If \(k=3,4\)
and \(S_k(n)=0\), the product \(w\) of the simple primes in each entry
divides 6, since a larger prime cannot recur. Hence for the first triple
with center \(t\), the radical of \(1+(t^2-1)=t^2\) is below
\(6^{3/2}t^{3/2}<t^{8/5}\), using \(\operatorname{rad}(a)^2\le a w(a)\).
Now (A) with \(n=5\) as its parameter gives
\(t^2<Kt^{28/15}\), impossible since \(t>M/2>K^{15/2}\).

For \(k\ge5\), put \(q=\lfloor k/5\rfloor\) and \(S=S_k(n)\). We exclude
\(S=0\) for \(\log k<10^{12}\), and even \(S\le D(k)=\pi(k)-\pi(k/2)\)
for \(\log k\ge10^{12}\). In the first case \(k/q\le9\) and
\(9\log(256k)<0.1 L\). In the second,
\(S\le0.51k/\log k\) by the complementary comparison, so
\(q-S\ge k/5-1-0.51k/\log k>0\) and \(k/(q-S)\le5+10^{-8}\).
By the [window estimate (3)](ERDOS_137_AND_935_SIMPLE_PRIME_COUNTS.md#short-windows-inside-a-long-block),
some five consecutive entries with center \(t\) satisfy
\[
 \log F\le\frac{k}{q-S}\log(256k)
 \le(5+10^{-8})(\alpha L+\log256),\qquad F=\prod_{i=-2}^2w(t+i).
\]
The integer \(u=(t^3-3t)/2\ge t^3/4\) has
\(2(u\pm1)=(t\mp1)^2(t\pm2)\), so
\(\operatorname{rad}(u(u^2-1))<t^{9/2}\sqrt F\) by the
[five-entry factorization](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#five-entries-and-one-square-target).
Apply (A) at parameter 5 directly to \(1+(u^2-1)=u^2\). This gives
\[
 t^6/16\le u^2<Kt^{21/4}F^{7/12},\qquad
 \log F>\tfrac97\log t-\tfrac{12}7\log(16K)
 >\tfrac{39}{35}L-\tfrac{57}7\log2 .
\]
The last step uses \(t>M/2\) and \(\log K\le L/10\). This contradicts
the upper bound since \(39/35-(5+10^{-8})\alpha>0.003\).

This proves (F). For \(k\ge K^5\) all \(M>k^2\) have \(S_k(n)>D(k)\)
by the same argument, since \(\log k>10^{12}\) and \(D(k)<k/4\).
The complementary comparison gives the minimum and attains it at
\(0\le n\le k/2\). As \(K^{60}<T_3(151)<T_4(20329453)\), this improves
the [earlier all-width bound](ERDOS_137_AND_935_SIMPLE_PRIME_COUNTS.md#a-sharper-explicit-cutoff-in-every-width).
Together with the [finite exclusion](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#the-all-width-exclusion-through-ten-to-the-nineteenth),
the remaining range is \(10^{19}<M<T_3(150)^{10}\), still far beyond
exhaustive search.
