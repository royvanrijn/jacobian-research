# Fixed Gaussian triples with prescribed missing positions

Let \(E\) be the positive sums of two integral squares. For disjoint
fixed finite sets \(P,Z\subset\mathbb Z\) with \(|P|\le3\), the number of
integers \(1\le n\le X\) with
\[
 n+u\in E\quad(u\in P),\qquad
 n+v\notin E\quad(v\in Z)
\]
is \(\gg_{P,Z}\sqrt X/\sqrt{\log X}\) for all sufficiently large \(X\).
The lower bound concerns distinct starts in the cumulative range. If
\(P\) has fewer than three elements, pad it with distinct offsets
outside \(P\cup Z\) and apply the three-positive assertion.

The proof uses the fixed-shift construction of Kimmel and Kuperberg
(Proposition 3 and §3.2), which arranges two exact norms along a
quadratic parameter. Their proof of Theorem 2 applies the same
odd-prime conditions to the interior positions in a prescribed
consecutive triple. Brüdern and Dietmann's Theorem 1.2 already gives
infinitely many consecutive Gaussian triples with any two positive
gaps. Below, the excluded set can surround the positive
positions or omit any interior positions. The final count uses
Friedlander and Iwaniec's half-dimensional sieve directly.
[Kimmel–Kuperberg, arXiv:2306.12855v4](https://arxiv.org/pdf/2306.12855v4)
· [Brüdern–Dietmann, Theorem 1.2 and §3](https://doi.org/10.1017/S0013091509000285)
· [Friedlander–Iwaniec, Theorem 1](https://doi.org/10.1007/BF02545740)

## Local conditions

Translate the least positive offset to zero and write the other two as
\(0<h<k\). The set \(Z'\) of translated excluded offsets can contain
negative integers. The characterization of the nonzero dyadic norm
values is that their odd unit is \(1\bmod4\), and multiplying by a
power of two preserves this condition. Three distinct offsets always
have a common stable dyadic residue. To verify this, while all three
offsets share a parity, choose the start so the three values are even
and divide all three by two. This reduces the 2-adic valuation of
each pair difference by one, so after finitely many steps the offsets
have both parities. Choose the starting parity so exactly one of the
values is odd, and use the start modulo four to make that one
\(1\bmod4\).

- If the two even values are \(0\) and \(2\bmod4\), first set the
  second to \(2\bmod8\). The first is then either \(0\) or
  \(4\bmod8\). Extend the first to \(8\bmod32\) in the former case
  and to \(4\bmod16\) in the latter.
- If both even values are \(2\bmod4\), their offsets agree modulo
  four. Switch the starting parity and set both to \(1\bmod4\). The
  remaining even value can be made a norm by extending the residue
  to \(2\bmod8\) or \(4\bmod16\), according to its residue modulo four.
- If both are \(0\bmod4\), divide the two even values by four. They
  become a two-shift problem with free start, since varying the original
  start by four varies this divided start by one. For a pair of different
  parities, make the odd value \(1\bmod4\) and extend the even residue as
  above. For a pair of equal parities, arrange that both values are even
  and divide by two until their parities differ.

Every selected dyadic norm value lies in a fixed residue class that
sets its valuation and odd unit modulo four. Thus we can require that
the initial two-adic condition hold at an arbitrarily large precision
\(2^Q\), with the three valuations fixed and finite. For each
\(v\in Z'\), independently choose a different prime \(p_v\equiv3\bmod4\)
larger than the span of \(\{0,h,k\}\cup Z'\), and require
\[
 n\equiv p_v-v\pmod{p_v^2}.
\]
This makes \(v_{p_v}(n+v)=1\), while \(n,n+h,n+k\) are all units at
\(p_v\). Write \(M=2^Q\prod_{v\in Z'}p_v^2\) and let \(a\bmod M\)
be the resulting class by CRT. For every odd prime dividing \(M\)
all three positive residues are locally representable, since the norm
map of the unramified quadratic extension is onto the units. The
dyadic condition is stable under every lift of \(a\bmod M\).

## Exact quadratic parameter

Set \(q=2M\), and take an integer lift of \(a\) to \(\mathbb Z/q\mathbb Z\).
By the local conditions and CRT, choose integer vectors
\(A,B\in\mathbb Z^2\) with
\[
 \|A\|^2\equiv a\pmod q,\qquad
 \|B\|^2\equiv a+h\pmod q.
\]
Let \(m=\min(v_2(A_1),v_2(A_2))\), where a zero coordinate has infinite
valuation. Since \(v_2(a)\) was fixed at a lower precision,
\(2m\le v_2(a)\). In a coordinate with valuation \(m\), choose the sign
of \(A_i\) so that \(B_i-A_i\not\equiv0\bmod 2^{m+2}\). Such a sign
exists since the two differences differ by \(2A_i\).

Write \(W=B-A=(u,v)\). Modify \(B_2\) by a multiple of \(q\) if
necessary to ensure \(v\ne0\). For each odd prime \(p\mid v\) with
\(p\nmid q\), choose the residue of the integer \(t\) modulo \(p\) so
that \(p\nmid u+tq\), and modify \(B_1\) by \(tq\) using CRT. No odd
prime dividing \(q\) divides both coordinates of \(W\), because the
two norms differ by the nonzero residue \(h\) at every such prime.
Consequently \(g=\gcd(u,v)\) is a power \(2^e\) with \(e\le m+1\).
The changes by multiples of \(q\) preserve this dyadic bound. We chose
\(Q\) sufficiently large that \(2(m+1)\le Q\), which is possible from
the fixed bound on \(v_2(a)\).

Put \(T=M/g=q/(2g)\). For every integer vector \(R\),
\[
 \|A+TR\|^2\equiv a\pmod M
\]
because \(T^2\) is a multiple of \(M\) and \(g\) divides both
coordinates of \(2A\). Also
\[
 \|A+TR+W\|^2-\|A+TR\|^2
 =\|B\|^2-\|A\|^2+2T W\mathbin{\cdot}R.
\]
Since \(h-(\|B\|^2-\|A\|^2)\) is a multiple of \(q=2Tg\), there
is an integer vector \(R_0\) making this difference exactly \(h\).
All vectors \(R=R_0+sV\), where \(s\in\mathbb Z\) and
\(V=(v/g,-u/g)\), preserve the same difference. Thus
\[
 n(s)=\|U+TsV\|^2,qquad U=A+T R_0,
\]
gives two exact norms \(n(s),n(s)+h\), lies in \(a\bmod M\), and
forces every excluded position to fail. The use of \(q=2M\) leaves the
necessary factor of two in the first congruence when \(g\) divides
\(2A\) but fails to divide \(A\).

## Counting the remaining norms

Let \(F(s)=n(s)+k\), with positive leading coefficient
\(A_F=T^2\|V\|^2\), middle coefficient \(B_F\), and discriminant
\[
 D=-4\bigl(\det(U,TV)^2+kT^2\|V\|^2\bigr)<-4.
\]
The last strict inequality follows by taking the fixed precision
large enough that \(T\ge2\). If \(D=-w^2\) for some integer \(w\),
then \(4A_F F(s)=(2A_Fs+B_F)^2+w^2\) and \(4A_F\) is itself a
positive norm. Hence \(F(s)>0\) is a rational Gaussian norm and, being
integral, has even valuation at every inert prime. So every \(F(s)\)
belongs to \(E\).

Otherwise use Friedlander–Iwaniec's Theorem 1 with sieving primes
\(p\equiv3\bmod4\), \(p\nmid M\). For every such prime \(A_F\) is
a unit: \(T\) has prime factors only in \(M\), the vector \(V\) is
primitive, and the sum of two squares is anisotropic at \(p\).
Thus the number \(\rho(p)\) of roots of \(F\) modulo \(p\) is at
most two and strictly less than \(p\). Outside finitely many primes
it is two exactly when \((D/p)=1\). The quadratic field of \(D\) is
distinct from \(\mathbb Q(i)\), so the two independent quadratic
characters select one quarter of the reduced residue classes of a
fixed modulus. The prime number theorem in these classes and partial
summation give
\[
 \sum_{p\le z}\frac{\rho(p)}{p-\rho(p)}\log p
   =\tfrac12\log z+O(1),\qquad
 \prod_{p<z}\left(1-\frac{\rho(p)}p\right)
   \asymp(\log z)^{-1/2},
\]
where this sum and product run over the sieving primes. These are
the hypotheses and product in Theorem 1. Its statement and proof
allow a nonfundamental polynomial discriminant.

For parameters \(1\le s\le Y\), take
\(z=Y(\log Y)^{1/3}\). The theorem gives
\(\gg Y/\sqrt{\log Y}\) sifted values since its error
\(6\pi(z)=O(Y/(\log Y)^{2/3})\). The finitely many omitted inert
primes dividing \(M\) all see units at \(F(s)\).
The odd part of \(F(s)\) is one modulo four by its fixed dyadic
condition. Hence the total inert multiplicity is even. Each
remaining inert prime factor is at least \(z\), and \(z^2\)
eventually exceeds \(\max_{1\le s\le Y}F(s)\).
The even-multiplicity condition therefore leaves no inert factors.
Every sifted value is in \(E\).

For all sufficiently large positive \(s\), the quadratic \(n(s)\)
is strictly increasing, so the count transfers to distinct starting
values. Choosing \(Y\) to be a small fixed multiple of \(\sqrt X\)
puts these starts in the required cumulative range, after shifting
back by the original least positive offset. This proves the claimed
lower bound.

## The fixed-correlation route to Erdős #675

Let \(A_N=E\cap[1,N]\), with \(k_N=|A_N|\). Its unrestricted
Gaussian singular series is positive: the modulus of the
[norm-polynomial reduction](ERDOS_675_TRANSLATION_PATTERNS.md#6-fully-positive-local-admissibility)
exhibits positive local translation measure at every prime, and the
normalized local product converges absolutely. Let
\(S_N(X)=\#\{n\le X:n+a\in E\text{ for all }a\in A_N\}\) with
positive integer starts. The unconditional fixed-order
[valuation-one upper sieve](HEIMRATH_POISSON_MOMENTS.md#upper-bounds-at-every-fixed-order)
bounds starts also hitting any one excluded position by
\(O_N(X/(\log X)^{(k_N+1)/2})\). Summing over the finite excluded set
gives this same error bound for the difference between \(S_N(X)\)
and the number of whole-pattern returns.

In particular, it suffices to show, for every fixed \(N\),
\[
 \limsup_{X\to\infty}
 \frac{(\log X)^{(k_N+1)/2}}{X}S_N(X)=\infty.
\]
A lower bound at the natural order \(X/(\log X)^{k_N/2}\) implies
this condition, as would Heimrath's \(U(k_N)\) at this one fixed
tuple. The [modular return lemma](ERDOS_675_TRANSLATION_PATTERNS.md#4-returns-on-any-prescribed-modulus)
then converts all unrestricted initial-block returns into returns
along the prescribed progressions. A count of growing windows
containing \(k_N\) or more values provides no estimate at the
particular tuple \(A_N\). The three-positive lower bound above gives
arbitrary fixed mixed patterns at that order through imposed
congruences. The known family returning the complete initial block
through eight already includes more than three positive positions.
