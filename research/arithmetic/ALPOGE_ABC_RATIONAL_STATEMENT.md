# Alpöge's rational \(abc\) statement (statement only)

Write \(\operatorname{rad}(m)\) for the product of the distinct prime divisors of \(m\)
and \(T_0(u)=u,\ T_{i+1}(u)=2^{T_i(u)}\), the convention of the
[effective \(abc\) note](EFFECTIVE_ABC_POWERFUL_NUMBERS.md).

## The statement and its status

The file [AbcInequalityRationals.lean](sources/alpoge-statements/AbcInequalityRationals.lean)
comes from Levent Alpöge's archive `statements_only.tar.gz`, retrieved from
`https://alpo.ge/statements_only.tar.gz` on 15 December 2026 (69,913 bytes,
SHA-256 `8320c39d8c43ba74d4ba5d3b2e3bb87a6340764d1c2e5d923d3f99f848636796`).
Its definitions are `tower 0 x = x`, `tower (h+1) x = 2 ^ tower h x`, and
`naturalRadical m = ∏ p ∈ m.primeFactors, p`. It asserts, for every natural
number \(n\ge0\) and all positive coprime naturals \(a+b=c\),
\[
 c\ \le\ K_n\,\operatorname{rad}(abc)^{1+1/(n+1)},
 \qquad K_n=T_3(12n+90).                                       \tag{A}
\]
The real exponent uses `(1 / (n + 1))` with `n` cast to the reals.

**Status.** The final declaration is `theorem statement : Statement := sorry`.
Each of the 41 files in the archive has exactly one `sorry`, in its final
theorem. No proof was released with the statement. Nothing here is therefore
a theorem, a formal verification or an independent replay of anything. The
statement is used below only as a labelled hypothesis. We have not seen a proof
and have no review of the claim.

**What it does not do.** It does not audit the printed derivation of the
[OpenAI maximum bound](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#imported-height-bound).
That node concerns a different written argument. A statement with no proof is
not a second source for a proof. The OpenAI node stays open, and nothing depends
on it structurally, since the kernel-checked log inequality already gives
\(T_4(10^7j)\).

## From (A) to the maximum form

Fix \(n\ge0\), put \(m=12n+90\), \(K=T_3(m)\), \(\varepsilon=1/(n+1)\) and
\(R=\operatorname{rad}(abc)\). Assume (A).

* If \(R^{\varepsilon}\ge K\), then \(c\le K R^{1+\varepsilon}\le R^{1+2\varepsilon}\).
* If \(R^{\varepsilon}<K\), then \(R<K^{n+1}\), so \(R^{1+\varepsilon}<K^{n+2}\)
  and \(c<K^{n+3}\). Write \(K=2^Y\) with \(Y=2^{2^m}\ge n+3\). Then
  \((n+3)Y\le Y^2=2^{2^{m+1}}\), so \(K^{n+3}\le T_3(m+1)\).

Hence, for every integer \(n\ge0\),
\[
 c\ \le\ \max\{T_3(12n+91),\ R^{1+2/(n+1)}\}.                   \tag{B}
\]
Given \(\delta>0\), take \(n+1=\lceil2/\delta\rceil\). Then \(2/(n+1)\le\delta\)
and \(R\ge1\), so with \(j=1+\lceil1/\delta\rceil\) and
\(\lceil2/\delta\rceil\le2\lceil1/\delta\rceil=2(j-1)\),
\[
 c\ \le\ \max\{T_3(24j+55),\ R^{1+\delta}\}.                    \tag{C}
\]
This has the shape of the unconditional bound
\(c\le\max\{T_4(10^7j),R^{1+\delta}\}\) from the checked log inequality, with the
tower one level shorter. Every deduction in the effective \(abc\) note that
uses its \(B_j\) goes through verbatim with \(B_j\) replaced by
\(T_3(24j+55)\), under the hypothesis (A).

## Two instances

**Primitive 4-full triples (#939).** Here \(R^4\le abc\le c^3/4\), so
\(R^{4/3}\le c/4^{1/3}<c\). Take \(\delta=1/3\), that is \(n=5\) in (B). Then
(B) forces
\[
 c\le T_3(151)=2^{2^{2^{151}}}.
\]
**Width three (#364 and #137).** For a center \(t\) with \(t-1,t,t+1\) powerful,
\(c=t^2\) and \(R<t^{3/2}\), so \(R^{4/3}<c\). Again \(n=5\) gives
\[
 t^2\le T_3(151).
\]
The unconditional cutoffs are \(B_4=T_6(4\cdot10^{15})\), and
\(T_4(4\cdot10^7)\) by the log route. The conditional cutoff has
\(\log_2\log_2=2^{151}\approx2.8\cdot10^{45}\). It is far smaller but still not
searchable, and it rests on an unproved statement.
