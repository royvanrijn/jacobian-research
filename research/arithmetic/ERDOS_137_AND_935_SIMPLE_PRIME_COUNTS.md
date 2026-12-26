# Simple primes in long blocks and the powerful part of short blocks

Write \(P_r(m)=m(m+1)\cdots(m+r-1)\) for \(m\ge1\). Put
\[
 w(a)=\prod_{p\parallel a}p,\quad Q_2(a)=a/w(a),\quad W_r(m)=w(P_r(m)).
\]
Here \(p\parallel a\) means that \(p\) divides \(a\) exactly once. In [Erdős #935](https://arxiv.org/pdf/2601.22401v3#page=21), \(r=\ell+1\). The first question asks for \(Q_2(P_r(m))<m^{2+\delta}\) eventually for every fixed \(r\ge2,\delta>0\). The third asks whether \(W_r(m)\to\infty\) for each fixed \(r\ge3\), since \(P_r(m)\sim m^r\). The second, about unbounded limsup after division by \(m^2\), is separate.

For [Erdős #137](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#five-entries-and-one-square-target) let \(M=n+k\), \(n\ge0\), and \(S_k(n)=\omega(W_k(n+1))\), the number of simple primes. Put \(D(x)=\pi(x)-\pi(x/2)\). A failure of the Ramanujan minimum for large \(k\) would force a block with \(M>k^2\) and \(S_k(n)\le D(k)\). We show that such blocks force arbitrarily long runs of small \(w\), and bound their total length. The counts (7) and (8) and the short-width improvement do not use \(abc\). The [three-prime reduction](#a-short-exponential-sum-sufficient-for-all-widths), the [width-three bound](#width-three-and-the-coefficient-bound) and subsequent pointwise results use the replayed external log inequality.

## The height of a distant block

We use the unconditional part of [Venkat, Theorem 3.1 and its proof](sources/venkat-ramanujan-primes-2611.00598v1.pdf#page=3). For \(k\to\infty\), \(M\ge k^2\), put \(A=\log M/\log k\). For some absolute \(c>0\),
\[
 M\le H(k)=\exp\left(c(\log k)^{3/2}/\sqrt{\log\log k}\right)
 \quad\Longrightarrow\quad S_k(n)\gg k/A^2.                       \tag{1}
\]
The bound at each fixed polynomial height and the uniform estimate in the proof are both important.

Here are the details of the input. For \(k^2\le M\le k^3\), each prime contributes at most \(M\) to \(\binom Mk\) by the factorial floor differences. The binomial coefficient is at least \((M/k)^k\). Discard primes through \(Z=k(\log k)^{1/3}\), numbering \(o(k)\) by [Dusart (6.5)](sources/dusart-primes-1002.0442v1.pdf#page=9). A remaining nonsimple divisor has \(bp^2\in(M-k,M]\), with \(b\le M/Z^2=o(k)\). For fixed \(b\) there is at most one such \(p>Z\) by spacing. The remaining simple primes survive in the block, giving at least \((1/2-o(1))k\).

For \(M\ge k^3\) use [Granville, Lemma 2](sources/granville-powerful-binomial-coefficients-1999.pdf#page=5), the Sander estimate for \(J=1,2\). It counts primes \(p\le y\le M^{1/J}\) with \(\{M/p^i\}<\sigma_i\) for \(1\le i\le J\), \(0\le\sigma_i\le1\), by \(\pi(y)\prod_i\sigma_i\) with error
\[
 \ll (y^{1-b(\log y/\log M)^2}+y^{1+J/2+1/10}M^{-1/2})(\log M)^{4J}
\]
for a common \(0<b\le1\). Take bands \(P<p\le2P\), \(P=2^i k\), \(i\ge0\), \(2P\le k^{1+b/(4A^2)}\le\sqrt M\). Subtract the two-coordinate count from the one-coordinate count at both endpoints, retaining
\(\{M/p\}<k/(2P)\) and \(\{M/p^2\}\ge k/P^2\). Then \(M\bmod p<k\) and \(M\bmod p^2>k\). The prime divides exactly one entry and does so simply. The main term per band is
\((\pi(2P)-\pi(P))k(1-k/P^2)/(2P)\gg k/\log k\)
by the same prime estimates. Before the logarithmic factor the errors are at most
\(k\exp(-3b\log k/(4A^2))\) and \(k^{(37/36)(21/10)-3/2}<k^{0.7}\).
Choose \(c\le1\) with \(3b/(4c^2)>16\). Then \((\log M)^8\le(\log k)^{12}\) and each error is \(o(k/\log k)\) after this factor. There are \(\gg\log k/A^2\) bands, proving (1).

In particular, \(S_k(n)=o(k)\) forces \(A\to\infty\) on distant blocks. If \(S_k(n)\le D(k)\), then \(M>H(k)\) for all sufficiently large \(k\), since \(k/A^2\gg k\log\log k/\log k\) below that height.

## Short windows inside a long block

For \(1\le r\le k\), split from the left into \(q=\lfloor k/r\rfloor\) disjoint windows and discard any remainder. Mark a window if an entry has a simple prime \(>k\). Each such prime occurs only once in the block, so at most \(S=S_k(n)\) windows are marked. The unmarked windows satisfy
\[
 \prod_{\text{unmarked }m}\ \prod_{i=0}^{r-1} w(m+i)\le(256k)^k.   \tag{2}
\]
Indeed all contributing primes are at most \(k\), and each contributes at most \(k/p+1\) times. For completeness, with \(\vartheta(x)=\sum_{p\le x}\log p\), the logarithm is at most \(\log(k!)+2\vartheta(k)\), by counting multiples in \(k!\). Summing \(\vartheta(2a)-\vartheta(a)\le2a\log2\) over dyadic \(a\) gives \(\vartheta(k)\le4k\log2\). In particular if \(q>S\), some window has
\[
 W_r(m)\le\prod_{i=0}^{r-1} w(m+i)\le (256k)^{k/(q-S)}.             \tag{3}
\]
The first inequality holds because a simple prime of the product is simple in one entry. Conversely, for fixed \(r\)
\[
 \prod_{i=0}^{r-1}w(m+i)\le C_r W_r(m),\qquad C_r=\prod_{p<r}p^r,  \tag{4}
\]
since all primes at least \(r\) occur in at most one entry. The distinction matters even for \(2,3,4\).

## One spacing suffices

Suppose \(k\to\infty\), \(M\ge k^2\), \(S=o(k)\). For every fixed \(r\), (1) and (3) give a window with
\[
 \prod_{i=0}^{r-1} w(m+i)\le k^{r+o(1)}=m^{o(1)}
\]
because \(m\ge M-k+1\). In fact for each fixed \(\eta>0\) all but \(o(k)\) of the disjoint windows have product below \(m^\eta\), by (2). For any fixed \(r\) and fixed number of consecutive windows this gives consecutive runs of that many good windows by grouping them. For instance, if every group of \(b\) windows contained a bad one, there would be at least \(\lfloor q/b\rfloor\) bad windows, impossible for fixed \(b\).

Use \(r=5\). For the center \(t=m+2\), let \(u(t)=(t^3-3t)/2\) and call \(t\) exceptional if
\(\operatorname{rad}((u(t)-1)u(t)(u(t)+1))<u(t)^{48/25}\).
By the [five-entry factorization and (6)](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#five-entries-and-one-square-target), a nonexceptional center requires \(\prod_{i=0}^4 w(m+i)>2^{-8}t^{63/25}\). Thus almost every center is exceptional, with arbitrarily long runs spaced by five. More specifically, **it suffices that for every sufficiently large \(t\), at least one of \(t,t+5\) be nonexceptional**. Indeed (4) then gives
\(W_{10}(t-2)\ge 2^{-8}t^{63/25}/C_{10}\), hence \(W_{10}(m)\ge m^{5/2}\) eventually. This is one infinite family. It leaves the other 399 spacings unrestricted.

More generally if \(W_r(m)\ge m^\eta\) eventually for **one** fixed \(r\ge3,\eta>0\), then \(S_k(n)\gg k\) uniformly for \(M\ge k^2\) and large \(k\). Otherwise a sequence with \(S/k\to0\) contradicts (3). The first question of #935 even at one such width implies this condition by taking \(0<\delta<r-2\).

## A subpower condition from Erdős 935

For the exact minimum alone a smaller growth rate suffices. Put
\[
 L(m)=(\log m)^{2/3}(\log\log m)^{1/3}\quad (m>e).
\]
Assume that for **one** fixed \(r\ge3\),
\[
 \frac{\log W_r(m)}{L(m)}\longrightarrow\infty.                  \tag{5}
\]
If there were arbitrarily large \(k\) with \(M\ge k^2\) and \(S\le D(k)\), then \(M>H(k)\) by (1). Thus \(m\ge M/2\) gives \(\log k\ll L(m)\), by raising the height inequality to the power \(2/3\) and using \(\log\log k\le\log\log m\). Yet (3) gives \(\log W_r(m)\le(r+o(1))\log k\). This contradicts (5). By [the complementary comparison](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#the-complementary-range-and-the-exact-minimum) the minimum over \(n\ge0\) is therefore \(\pi_R(k)\) for every sufficiently large \(k\), attained at \(n\le k/2\). The same comparison applies to the linear lower bound above. The bare divergence asked in the third question of #935 supplies no such rate. The stronger pointwise estimate (10) below does. These criteria do not decide existence at bounded widths.

## An elementary count for two repaired entries

For any fixed positive integers \(f,g\), the number of \(1\le m\le Y\) with \(m/f,(m+1)/g\) both powerful is
\[
 \ll Y^{2/5}\log(2Y)                                           \tag{6}
\]
with an absolute constant, uniform even when \(f,g\) vary. Write \(m=fd^3u^2,\ m+1=ge^3v^2\) by extracting one cube at each odd valuation of the powerful quotient. The terms with \(d>Y^{1/5}\) cost at most \(\sqrt Y\sum_{d>Y^{1/5}}d^{-3/2}\ll Y^{2/5}\), and similarly for \(e\).

For each remaining \(d,e\), put \(a=fd^3,b=ge^3\). List solutions in order of \(m\), with \(z_i=\sqrt b\,v_i+\sqrt a\,u_i=\sqrt{m_i+1}+\sqrt{m_i}\). For \(j>i\), \(z_j/z_i>1\) and
\[
 \tfrac12(z_j/z_i+z_i/z_j)=b v_i v_j-a u_i u_j
\]
is an integer, since \(z_i^{-1}=\sqrt b\,v_i-\sqrt a\,u_i\). The integer is at least two, so successive ratios exceed two. This gives \(O(\log(2Y))\) solutions per pair, proving (6).

## Total length of exceptional blocks

Let \(h(k)\ge0\) be any function with \(h(k)=o(k)\) and \(h(k)\le\lfloor k/3\rfloor/2\) for \(k\ge3\). The cap only restricts finitely many widths for a given sublinear threshold. Let \(\rho(M)\ge0\) tend to zero. Sum over \(0\le n\le X,\ k\ge3,\ M=n+k\ge k^2\), retaining a block if **either**
\[
 S_k(n)\le h(k)\qquad\text{or}\qquad W_k(n+1)\le M^{k\rho(M)}.
\]
Then for every \(\varepsilon>0\)
\[
 \sum_{\text{retained }(n,k)} k\ll_{\varepsilon,h,\rho} X^{2/5+\varepsilon}. \tag{7}
\]
In particular this counts all entries with multiplicity over both starts and widths. The second test includes a subpower bound for \(W_r\) at each fixed \(r\ge3\), a density result for the third question of #935. The first includes all sufficiently large widths with \(S\le D(k)\) by taking the minimum of \(D(k)\) and the cap. The complementary comparison excludes any further offsets \(n>k/2\) with \(S\le D(k)\) at those widths. The restriction on offsets is essential because the minimum can be attained near zero.

Indeed \(M\le2X\) since \(k\le M/2\). Uniformly over retained blocks \(k\le X^{o(1)}\). Otherwise along a subsequence \(k\ge X^\delta\) for some \(\delta>0\), and (1) gives \(S\gg_\delta k\). Each simple prime exceeds \(k/2\), so \(\log W_k\ge S\log(k/2)\gg_\delta k\log M\), excluding both tests. For the first test use (3) with \(r=3\). Since \(\lfloor k/3\rfloor\ge k/5\), the product of the three \(w\)'s is at most \((256k)^{10}\). For the second test, the product of **all** the \(w\)'s is at most \((256k)^k W_k\), by the small-prime estimate in (2) and uniqueness for primes \(>k\). Thus some disjoint triple has product at most \(((256k) M^{\rho(M)})^5\). Both bounds are \(X^{o(1)}\) uniformly, with bounded \(M\) harmless.

The width, position of this triple, its three coefficients \(w\), and a marked position anywhere in the block have \(X^{o(1)}\) choices together. The first entry \(m\le2X\) of the triple then recovers \(n\). Apply (6) to its first two entries and absorb the losses to obtain (7).

[Plymesser, Lemma 8.3](sources/plymesser-powerful-products-hexagon2611.00602-v1.0.1.pdf#page=13) gives the intermediate exponent \(77/320=0.240625\) in (7) in place of \(2/5\), subject to that source input. For loss \(\varepsilon/2\) take the lemma's \(\eta>0\). The three coefficients above are all at most \((2X)^\eta\) for large \(X\). Apply the lemma to each fixed triple at \(Y=2X,\ N=m-1\), including \(N=0\). All choices together cost \(X^{o(1)}\), absorbed by the remaining loss. The source's Lemma 8.2 only needs uniformity on primitive windows after removal of the two common divisors in Lemma 8.3. We use the latter statement directly, with no primitivity assumption on the coefficients.

With the [uniform three-entry count](ERDOS_137_UNIFORM_SMALL_COEFFICIENT_COUNTS.md#repaired-consecutive-terms) the very same sum is \(O_{\varepsilon,h,\rho}(X^{6/25-10^{-7}+\varepsilon})\). Use start \(m-1\), absorb the case \(m=1\) separately, and choose the coefficient exponent after fixing half the desired loss. This determinant route depends on the still unaudited growing-shift estimate. None of these counting arguments implies finiteness. The last section proves boundedness by a separate argument using (L).

## Two fixed-width estimates for Erdős 935

For fixed \(r\ge3\), \(\lambda>0\), \(\varepsilon>0\), we have
\[
\begin{aligned}
 \#\{X\le m\le2X:Q_2(P_r(m))\ge m^2\}&\ll_{r,\varepsilon}X^{3/5+\varepsilon},\\
 \#\{X\le m\le2X:Q_2(P_r(m))\ge\lambda m^r\}
 &\ll_{r,\lambda,\varepsilon}X^{29/100+\varepsilon}.               \tag{8}
\end{aligned}
\]
The first estimate holds even at \(m^{5/3}\) for \(r\ge2\), with exponent \(7/12\) in place of \(3/5\) for \(r\le4\), as proved below. These are exceptional-set bounds, even allowing the exponent two in the first. They do not by themselves give pointwise bounds. For comparison, the single-factor argument in [this working report, (3.4)–(3.5)](https://www.erdosproblemaday.com/report/935) gives exponents \(1-(2+\delta)/(2r)\) at \(m^{2+\delta}\) and \(1/2\) at \(\lambda m^r\). No optimality claim is intended.

### The fixed-shift input

We apply [Reuss, Theorem 1](sources/reuss-consecutive-1212.3150v2.pdf#page=2) to \(e^a v^b-d^a u^b=h\) for **fixed** \(h\ne0\) and \((a,b)=(2,1),(3,2)\). In windows of sizes \(D,E,U,V\), with \(U=(x/D^a)^{1/b}, V=(x/E^a)^{1/b}\), put \(s=\log_x(DE), z=\log_x(UV)=(2-as)/b\). When \(D,E,x>1\), \(s,z\) bounded above and away from zero, and \(DE\gg x^{1/2}\) in the first case, his upper bound is
\[
 \ll x^\varepsilon\min\{x^{(s+9sz/8)/2}+D+E,\quad
                         x^{(z+9sz/8)/2}+U+V\}.                \tag{9}
\]
All applications have both products of order \(X\) with constants depending only on the fixed data. To respect the strict factor-two windows, group the first product in \([T,1.1T]\), set \(x=0.8T\), and cover \(d,e\) by overlapping intervals with \(1.01<d/D,e/E<1.02\). For large \(T\) the ratios \(u/U,v/V\) are strictly between one and two, since \(h\) is fixed. There are \(O(\log^2 X)\) windows, absorbed by starting with smaller \(\varepsilon\). Exponents measured at base \(X\) and at base \(x\) on such windows differ by \(O(1/\log X)\), changing the bounds only by constant factors.

### A large powerful part

In fact put \(E_r(X)=\{X\le m\le2X:Q_2(P_r(m))\ge m^{5/3}\}\). We prove
\[
 |E_r(X)|\ll_{r,\varepsilon}
 \begin{cases}
 X^{7/12+\varepsilon}&2\le r\le4,\\
 X^{3/5+\varepsilon}&r\ge5.
 \end{cases}
\]
The key is to retain the full multiplicity of each repeated prime when selecting congruences. Put \(a=5/12,\ b=7/12\). For each \(p^j\parallel P_r(m)\) with \(j\ge2\) write
\(x_p=\log_X p,\ y_p=(j-1)x_p\).
For a selection of these primes let \(C=\prod p,\ B=\prod p^{j-1}\), over the selection. We may discard at cost \(O_{r,\varepsilon}(X^{b+\varepsilon})\) all starts admitting a selection with
\[
 \log_X C\le b,\qquad \log_X B\ge a.                         \tag{S}
\]
Indeed the modulus \(CB\) permits \(O_{r,\varepsilon}(X^\varepsilon)\) residue classes. For \(p\ge r\) there are at most \(r\) choices of the vanishing entry modulo \(p^j\). For each \(p<r\) choose an entry of maximal valuation. Each other valuation is at most \(\lfloor\log_p r\rfloor\) by subtraction, giving at most \(r p^{(r-1)\lfloor\log_p r\rfloor}\) classes. Apply the Chinese remainder theorem and absorb \(r^{\omega(C)}\) by bounding \(r\le p^\varepsilon\) for large primes.

For each squarefree \(C\) there are \(O_{r,\varepsilon}(X^\varepsilon)\) choices of exponents. Indeed \(CB\le(3X)^r\) for large \(X\), so for any \(\delta>0\) the count is at most
\((3X)^{r\delta}\prod_{p\mid C}\sum_{j\ge2}p^{-j\delta}\).
Only finitely many local sums exceed one. Choose \(\delta\) sufficiently small. Summing \(1+X/(CB)\le1+X^b/C\) over \(C\le X^b\) proves the assertion, starting with smaller losses.

Call \(p\) large if \(x_p>1/6=b-a\). Outside (S), every \(y_p<a\) since \(p\le\sqrt{2X+r}\) for large \(X\) (the primes below \(r\) also satisfy this). If two large primes have \(x_p+x_q\ge a\), then their sum exceeds \(b\) by (S). They occur in different entries since \((pq)^2>X^{7/6}\). Apply (9) with square divisors \(p,q\), \((2,1)\) and the difference of the indices. Here \(b\le s\le2a\) up to \(O(1/\log X)\), so \(DE\gg X^{1/2}\) and both logarithmic conditions hold. For \(s\le2/3\), \(s(1+9(2-2s)/8)/2\) increases to \(7/12\), and \(D,E\ll X^a\). For \(s\ge2/3\), \((2-2s)(1+9s/8)/2\) decreases from \(7/12\), and \(D,E\gg X^{2/3-a}=X^{1/4}\) give \(U,V\ll X^{1/2}\). Discard these starts at the same cost.

Now every pair of large primes has sum of \(x\)'s below \(a\). Its sum of \(y\)'s is also below \(a\) by (S). In particular when there are at least two large primes, all have valuation exactly two, since \(3/6>a\). Write \(\sigma=\sum_{x_p\le1/6} y_p\). For **any** at most two large primes their combined \(y\)-sum plus \(\sigma\) is below \(a\). Otherwise append small primes one at a time until the \(y\)-sum first reaches \(a\). Just before crossing, the \(x\)-sum is below \(a\), so the last step gives (S). With at most four large primes, splitting them into two groups now gives \(\sum y_p<2a\), whereas
\(\log_X Q_2(P_r(m))=\sum(x_p+y_p)\le2\sum y_p\).
This contradicts \(Q_2\ge m^{5/3}\).

Every triple of large primes has \(x\)-sum greater than \(b\), since it exceeds \(1/2\) and (S) fails. If two occur in one entry, group them as a single square divisor and take a third prime in a different entry (all three in one is impossible). The two square divisors have individual exponents below \(a\) and sum above \(b\), so the identical Reuss argument applies. Thus outside \(O_{r,\varepsilon}(X^{b+\varepsilon})\) starts, **at least five distinct entries carry distinct prime squares**. This proves the short-width bound.

### Five squares and the three smallest primes

Take five of the large primes, ordered with exponents \(x_1\ge\cdots\ge x_5\). Put \(s=x_1+x_2,\ t=x_3+x_4+x_5\). We have
\[
 7/12<t\le3s/2,\qquad s+\sigma<5/12,\qquad
 1/6<x_5\le x_1<2/9,\qquad \sigma<1/36.                     \tag{F}
\]
Indeed \(x_2\ge t/3>7/36\). For fixed dyadic sizes and fixed distinct offsets, counting congruences for the two largest primes costs \(O_r(X^{1-s}+X^s)\). For the three smallest it costs \(O_r(X^t+X^{1-t})\). Here and below actual exponents can be replaced by dyadic ones at constant cost in the bounds. If \(s\ge2/5\) use the pair, otherwise \(t<3/5\) and use the triple. This proves the all-width estimate. The two bounds meet at \(s=2/5,t=3/5\), which forces all five exponents to equal \(1/5\).

More precisely, for \(0\le d\le1/60\) the same proof costs \(O_{r,\varepsilon}(X^{3/5-d+\varepsilon})\) except when
\[
 s<2/5+d,\qquad t>3/5-d.
\]
There \(1/5-2d<x_i<1/5+4d/3\), by \(x_5\ge t-s\) and \(x_2\ge t/3\). This explains why the equal-size case matters even for a small improvement.

## A short exponential sum sufficient for all widths

We now use the [pointwise estimate (12)](#an-effective-estimate-at-every-width) in addition to the counting argument. For every fixed \(r\), \(\log_X Q_2(P_r(m))\le2+o(1)\) uniformly on the dyadic interval. Six large primes would contribute more than \(4b>2\) by splitting into two triples. Thus there are exactly five in the remaining case. Moreover \(s+t\le1+o(1)\), whence \(t\le3/5+o(1)\) by (F). For the original threshold \(m^2\) we also have \(s+t+\sigma\ge1\). These deductions do not assert that the five primes alone supply the whole powerful part.

Here is a sufficient estimate involving **only three primes**. Fix distinct nonnegative offsets \(i,j,k\), and take distinct primes \(p,q,l\) in dyadic intervals with lower endpoints \(P,Q,L\) between \(X^{1/6}/2\) and \(X^{5/24}\). These cover the three smallest by \(x_3\le s/2\). Put \(R=PQL\), \(H=\lfloor R/X^{7/12}\rfloor\), and write \(e(z)=\exp(2\pi\mathrm i z)\). For every \(\varepsilon>0\) it would suffice to prove, uniformly for \(2X^{7/12}\le R\le X^{3/5+\varepsilon}\),
\[
 \sum_{h=1}^{H-1}\left|\sum_{p,q,l}^{*}
 e\left(h\left[
 \frac{(k-i)\overline{(ql)^2}}{p^2}+
 \frac{(k-j)\overline{(pl)^2}}{q^2}\right]\right)\right|
 \ll_{i,j,k,\varepsilon} R X^\varepsilon .                    \tag{T}
\]
The star restricts to distinct primes, and each inverse is taken modulo the displayed denominator. For the actual remaining boxes \(H\le X^{1/60+o(1)}\). The trivial bound costs an extra factor \(H\).

Indeed if \(p^2,q^2,l^2\) divide \(m+i,m+j,m+k\) respectively, the phase in brackets equals \((m+k)/(pql)^2\) modulo one by the Chinese remainder theorem. Each triple determines at most one start since \((pql)^2>X\). For \(R<2X^{7/12}\) count triples directly. Otherwise \(H\) times the distance to the nearest integer is \(O(X^{1-7/12}/R)=o(1)\). Hence the squared modulus of the geometric sum over \(0\le h<H\) at this phase is at least \(H^2/4\) for large \(X\). Summing over all triples and expanding bounds the number of hits by
\[
 \ll H^{-1}\left(R+\sum_{h=1}^{H-1}|\text{inner sum in (T)}|\right).
\]
Since \(R/H\ll X^{7/12}\), (T) gives the desired bound after absorbing logarithms. A sufficiently small loss in (T) is chosen first, then (12) ensures the corresponding upper endpoint for \(R\). This would give \(O_{r,\varepsilon}(X^{7/12+\varepsilon})\) even at \(m^{5/3}\) for every fixed width. The cancellation in (T) is open here. Reuss's Theorem 3 gives an error for a different count, the simultaneous squarefree sieve. Its proof in §4 retains the \(3/5\) loss at the sieve truncation for squares. Theorem 1 alone bounds the large pairs above.

## A positive fraction of the full product

Now \(W_r(m)\ll_{r,\lambda}1\), so all \(w(m+i)\) are bounded by (4). Fix these finitely many coefficients. Write the first three entries as \(f_i d_i^3 u_i^2\). Two of the three \(d_i\)'s lie on the same side of \(X^{29/100}\) (include equality on the lower side). For that pair, with coefficients \(f,g\) and indices \(i,j\), multiply the difference by \(f^2g^2\). The two products become
\((f d_i)^3(g u_i)^2,\ (g d_j)^3(f u_j)^2\).
Thus the shift \(h=(j-i)f^2g^2\) is fixed. Write the scaled variables as \(d,u,e,v\), with \(d\ge e\) after swapping and changing the sign if necessary.

Use dyadic size exponents \(\beta,\gamma\) for \(d,e\), respectively, with \(s=\beta+\gamma,\ z=1-3s/2\), ignoring \(O(1/\log X)\) as in (9). The number of points is \(O_h(\min(X^s,X^z))\) per box. Indeed fixing \(d,e\) confines \(v/u\) to a relative interval of length \(O_h(1/X)\) about \((d/e)^{3/2}\). Distinct ratios have relative spacing \(\gg1/(UV)\), and a ratio determines at most one scale by the nonzero shift. Fixing \(u,v\) gives the same argument for \(d/e\) with spacing \(\gg1/(DE)\). Both \(UV\) and \(DE\) are \(O(X)\).

Consequently we need only \(s,z\ge0.29\), excluding the case where both cube factors exceed \(X^{0.29}\). Now \(\beta,\gamma\le0.29\). For \(s\le0.4\) use the first branch of (9) with \((a,b)=(3,2)\). The exponent \(s(1+9z/8)/2\) increases to \(0.29\). For \(s\ge0.4\), \(z(1+9s/8)/2\) decreases from \(0.29\), so the second branch suffices if \(\gamma\ge0.14\). If a cube factor is bounded in the first branch, (9) needs \(D,E>1\). This boundary is covered directly next.

In the outstanding imbalanced range \(s\ge0.4,\ \gamma<0.14\), we have \(\beta>0.26,\ \gamma\ge0.11\). Fix \(e,u\) and count \(d\) using \(u^2d^3\equiv-h\bmod e^3\). There are \(O_{h,\varepsilon}(X^\varepsilon)\) residue classes. To see this, at \(p^j\parallel e^3\) with \(j>v_p(h)\), the valuations of \(u^2,d^3\) must sum to \(v_p(h)\). After division the unit cube equation has at most three roots modulo \(p^{j-v_p(h)}\) (cyclic units at odd primes, cubing bijective at two). Restoring the valuations costs at most \(p^{v_p(h)}\) lifts. Smaller prime powers cost at most this many trivially. The resulting factor \(3^{\omega(e)}\ll_\varepsilon X^\varepsilon\) follows by absorbing large primes individually. Thus the bound is
\[
 \ll_{h,\varepsilon} X^\varepsilon EU(1+D/E^3).
\]
The exponents \(1/2-3\beta/2+\gamma,\ 1/2-\beta/2-2\gamma\) are at most \(0.25,0.15\), respectively. Finally a bounded smaller cube factor in the first branch has \(DE\ll X^{0.29}\), already covered by spacing. This proves (8) without a growing-shift estimate.

For the sharper estimate one can bypass this pair analysis. Under [Plymesser, Lemma 8.3](sources/plymesser-powerful-products-hexagon2611.00602-v1.0.1.pdf#page=13) the second count in (8) is
\[
 O_{r,\lambda,\varepsilon}(X^{77/320+\varepsilon}).
\]
Indeed \(W_r\le 2^r/\lambda\) for large \(X\), so fix the three \(f_i=w(m+i)\) for \(i=0,1,2\), each bounded by \(2^r C_r/\lambda\). The lemma applies with \(N=m-1,\ Y=2X\). Even its fixed-coefficient specialization suffices. The [retuned estimate](ERDOS_137_UNIFORM_SMALL_COEFFICIENT_COUNTS.md#repaired-consecutive-terms) yields \(0.2399999\) by the same substitution. These determinant routes have separate audit obligations. Independently, (10) and (4) make this set empty for sufficiently large \(X\), since \(W_r\ge W_3/C_r\).

## Fixed widths and finiteness

For the third question of #935 it suffices to show \(W_3(m)\to\infty\). For each fixed \(r\ge3\), (4) gives \(W_3(m)\le C_r W_r(m)\). In particular this limit implies finiteness for each fixed width in #137 and for the consecutive powerful triples of #364. It follows already from the [square-target lower bound](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#five-entries-and-one-square-target) at exponent \(48/25\). Indeed \(\operatorname{rad}(P_3(m))^2\le P_3(m)W_3(m)\) prime by prime, giving \(W_3(m)>(m+1)^{21/25}\) eventually. This also suffices for (5).

The first question of #935 also follows from ordinary \(abc\) by [Granville, Theorem 1′](sources/granville-powerful-binomial-coefficients-1999.pdf#page=3). For fixed \(r\ge3\), take \(m\) large so \(r\le(m+r-1)/2\). The simple-prime product of \(\binom{m+r-1}r\) is then \(\gg_{r,\epsilon}m^{r-2-r\epsilon}\). Multiplication by \(r!\) loses at most the product of the primes through \(r\), so the same lower bound holds for \(W_r(m)\). Choose \(0<r\epsilon<\delta\). Division into \(P_r(m)\) proves the desired strict inequality for large \(m\). Width two is immediate. The strict-radical finiteness form of \(abc\) suffices since the finitely many exceptions at each fixed exponent are absorbed into the implied constant.

The first question therefore supplies (5) at width three and the third question at every fixed width. More generally, (5) at any one width together with the third question suffices for all-width finiteness in #137. The eventual minimum is positive by the complementary comparison, leaving finitely many widths, each with finitely many powerful blocks. This implication gives no effective cutoff. Independently, for counting powerful blocks, (7) with \(h=\rho=0\) covers \(M\ge k^2\), and the complementary comparison leaves only finitely many pairs with \(M<k^2\). The same transfer applies to the sharper conditional count.

## Width three and the coefficient bound

We now use the [checked external logarithmic inequality (L)](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#from-the-checked-log-inequality-to-the-maximum). Its application below is a written argument. Put \(t=m+1\). With the threshold \(J\) defined there, for \(0<\eta<1/4\) and \(t^2\ge J(\eta)\),
\[
 \boxed{\quad W_3(m)>t^{1-4\eta},\qquad Q_2(P_3(m))<t^{2+4\eta}.\quad} \tag{10}
\]
Indeed \(1+(t^2-1)=t^2\) is primitive with radical \(\operatorname{rad}(P_3(m))\). Prime by prime \(\operatorname{rad}(a)^2\le a\,w(a)\). Apply (L) and use \(P_3(m)=t^3-t<t^3\). In particular (4) gives \(W_r(m)\ge W_3(m)/C_r\) for every fixed \(r\ge3\), proving the limit in #935(iii).

Suppose \(m+i=f_i q_i\) for \(i=0,1,2\), with \(q_i\) powerful, \(f_i\ge1\). Every simple prime of the product divides \(F=f_0f_1f_2\), even without any coprimality hypotheses. Hence
\[
 t\le \max\{\sqrt{J(\eta)},\,F^{1/(1-4\eta)}\}.                 \tag{11}
\]
At \(\eta=1/8\) this caps the center by \(\max(\sqrt{J(1/8)},F^2)\). For every \(\varepsilon>0\), uniformly for \(f_i\le Y^{\varepsilon/6}\), the number of such starts \(m\le Y\) is \(O(Y^\varepsilon)\), even counting the union over those coefficients. When all three entries are powerful, this bounds every center, including both fundamental and nonfundamental Pell centers, so each of those counting functions is bounded. This gives another route to the numerical bound for [repaired triples](ERDOS_137_UNIFORM_SMALL_COEFFICIENT_COUNTS.md#repaired-consecutive-terms) without checking its growing-shift determinant argument.

## An effective estimate at every width

The following version of the Belyi argument in [Granville, Theorem 5 and §§2–3](https://dms.umontreal.ca/~andrew/PDF/polysq3.pdf#page=4) keeps the width dependence computable. For each \(r\ge2\) we construct integers \(D_r,C'_r,M_r\) such that, for every \(0<\eta<1/2\),
\[
 m\ge\max(M_r,J(\eta))\quad\Longrightarrow\quad
 Q_2(P_r(m))\le C'_r m^{2+2D_r\eta}.                            \tag{12}
\]
Width two is immediate with \(D_2=1,C'_2=2,M_2=1\). For \(r\ge3\) start with \(f(X)=-X/(r-1)\) for even width and \(f(X)=(1+2X/(r-1))^2\) for odd width on the marked set \(0,-1,\ldots,1-r\). Its image consists of rational numbers in \([0,1]\) including both endpoints. While there is an interior image, take the least one \(a/(a+b)\) in lowest terms, \(a,b>0\), and replace \(f\) by \(g\circ f\), where
\[
 g(z)=\frac{(a+b)^{a+b}}{a^a b^b}z^a(1-z)^b.
\]
It maps both endpoints to zero and the selected point to one. Differentiation gives all finite critical values in \(\{0,1\}\) and shows \(g([0,1])=[0,1]\). The image shrinks strictly and retains both endpoints. The chain rule preserves the critical-value condition. At termination \(f=A/B\), \(A\in\mathbb Z[X]\), \(B>0\) the least common denominator, has degree \(D=D_r\ge2\). The polynomial \(A(A-B)\) has exactly \(D+1\) distinct complex roots. Its repeated-root excess equals the total multiplicity \(D-1\) of the roots of \(A'\), since all critical points lie above zero or one and the two fibres are disjoint.

Write \(A(A-B)\) as its signed content \(b_0\) times powers of distinct primitive irreducibles with positive leading coefficients. Their product is \(P_r(X)G(X)\) for some \(G\in\mathbb Z[X]\) of degree \(D+1-r\), by the marked roots and Gauss's lemma. Write \(\|\,\|_1\) for the sum of absolute coefficients. With \(a_D\) the leading coefficient of \(A\), take
\[
 M_r=2+2r+2B+2\|A-a_D X^D\|_1,\qquad K=2B|b_0|\|G\|_1.
\]
Then \(|A(m)|\ge m^D/2>B\). Rearrange \(A(m)+(B-A(m))=B\) into a positive sum and divide by \(\gcd(A(m),B)\). Its largest member \(c\) is at least \(m^D/(2B)\ge m\), and its radical is at most \(B|b_0|\operatorname{rad}(P_r(m))\|G\|_1 m^{D+1-r}\). Indeed every prime divides the constant or a value of one of the distinct factors. Applying (L) gives
\[
 \operatorname{rad}(P_r(m))>K^{-1} m^{r-1-D\eta}.
\]
Since \(Q_2(P)\le(P/\operatorname{rad}(P))^2\) and \(P_r(m)\le(2m)^r\), take \(C'_r=(2^r K)^2\). The construction depends only on the integer width. For example, the five marks at width five first map to \(0,1/4,1\) as a set. One composition then gives \(f(X)=(X+2)^2(4-(X+2)^2)^3/27\) of degree eight.

For example, set \(L_4=\log_2\log_2\log_2\log_2 m\), where each log is to base two. When \(L_4\ge 2\cdot10^7\), take \(\eta=6400000/L_4\). Then \(50\lceil64000/\eta\rceil+3\le L_4/2+53\le L_4\). For all \(m\ge M_r\) in this range,
\[
 Q_2(P_r(m))\le C'_r m^{2+12800000D_r/L_4}.
\]
This proves #935(i) for every fixed width and retains the bound \(m^{2+o(1)}\) along any changing widths with \(M_r\le m,\ D_r=o(L_4),\ \log C'_r=o(\log m)\). Such unbounded widths exist by taking successive finite maxima of the constants and letting \(m\) cross the corresponding thresholds. The [three-level variant (E)](ALPOGE_ABC_RATIONAL_STATEMENT.md#a-shorter-threshold-at-variable-width) replaces the exponent loss by \(48D_r/L_3\) for \(L_3=\log_2\log_2\log_2 m\ge182\) and \(m\ge M_r\). The thresholds are far beyond practical computation.

## Sharp exponent and the two products

The product of the individual powerful parts divides the powerful part of the product, and (4) bounds their ratio by \(C_r\). Thus (12) proves [#367(i)](https://github.com/scottdhughes/erdos367) as well, including width one by inspection. For every fixed \(r\ge2\) the limsup of the logarithm of either product divided by \(\log m\) equals two. For \(r\ge3\) neither product is \(O_r(m^2)\), as in the Pell construction for [#935(ii), Feng et al., §4.2](https://arxiv.org/pdf/2601.22401v3#page=22).

Here is a single-prime version. Put \(\alpha=3+2\sqrt2\), \(\alpha^k=x_k+y_k\sqrt8\) and \(m=8y_k^2=x_k^2-1\). Then \(m,m+1\) are powerful. Since \(\alpha^3=99+70\sqrt2\equiv-1\bmod5\), binomial expansion gives \(\alpha^{3\cdot5^j}\equiv-1\bmod5^{j+1}\) in \(\mathbb Z[\sqrt2]\). Take \(2k=3\cdot5^j+1\). Using the inverse unit as well,
\[
 4(m+2)=\alpha^{2k}+6+\alpha^{-2k}\equiv-\alpha+6-\alpha^{-1}=0
 \pmod{5^{j+1}}.
\]
For \(j\ge1\) the third powerful part is at least \(5^{j+1}\gg\log m\). This proves the lower assertions independently of (L). The width-two pair alone suffices for its logarithmic limsup. No novelty is claimed for the lower bound.

## Uniformity in the long block

For each \(\varepsilon>0\), uniformly over \(M=n+k\ge k^2\) as \(k\to\infty\),
\[
 \log W_k(n+1)\ge k\log(M/k)-\varepsilon k\log M,\qquad
 S_k(n)\ge k(1-\log k/\log M-\varepsilon).                       \tag{13}
\]
Take \(r\ge3\) fixed with \(3/r<\varepsilon/2\). By #935(i), for every sufficiently large \(m\), \(W_r(m)\ge m^{r-3}\). Use \(\lfloor k/r\rfloor\) disjoint windows, each starting above \(M/2\). Their simple-prime products multiply to at most \((256k)^k W_k(n+1)\), by the small-prime estimate in (2) and uniqueness above \(k\). Hence
\[
 \log W_k(n+1)\ge (k/r-1)(r-3)\log(M/2)-k\log(256k).
\]
The losses besides \(k\log k\) are at most \((3k/r+r)\log M+9k\log 2\), giving the first inequality and then the second since each prime is at most \(M\). This is consistent with the uniform simple-prime product estimate of [Granville, Theorem 1′](sources/granville-powerful-binomial-coefficients-1999.pdf#page=3). Here only fixed widths enter (12).

Consequently the sum in (7) stays **bounded** as \(X\to\infty\) for each fixed \(h,\rho\) there. With \(\varepsilon=1/4\), (13) excludes both tests for large \(k\). At each remaining fixed width, (3) and (10) exclude the first test for all large starts, because the cap leaves an unmarked triple with bounded product. The second test is excluded by (12) with \(2+2D_k\eta<k\), since \(W_k(n+1)\) then grows at least as a positive power of \(M\).

Combining (13) with the complementary comparison gives the eventual Ramanujan minimum. At the explicit level the [all-width proof](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#explicit-consequences-for-all-widths) works with \(T=\lfloor\sqrt{T_4(80000003)}\rfloor\), by taking \(\eta=1/25\) in (L) on square targets. Thus every powerful block of length at least three has \(M\le2T\), and the minimum is \(\pi_R(k)\) for \(k>\sqrt{2T}\). No exclusion of the remaining pairs follows.

For comparison, [Prizmic's 13 December 2026 snapshot](https://zenodo.org/records/25134529) already gives Lean deductions for #935(i),(iii), #367(i) and #137 at each fixed width from the classical abc development. The inspected declarations are in `lean/openai_unconditional/MarkPort/`, especially `Unconditional935.lean`, `Erdos935Complete.lean`, `Erdos367All.lean` and `Erdos137.lean`. Its #137 theorem fixes \(k\) before asserting finiteness. We use our own written deductions from (L) and make no claim to a first solution or to a replay of that snapshot.

## Two determinants for large square divisors

Here is a fully explicit version of a portion of the polynomial-height range in
[Venkat, Theorem 3.1](sources/venkat-ramanujan-primes-2611.00598v1.pdf#page=3).
That theorem gives more asymptotically. We need numerical constants for an
effective cutoff. We bound points close to \(M/x^2\), as in the
[short-interval squarefree problem](sources/filaseta-trifonov-fractional-parts-1996.pdf).
The proof below supplies the constants directly.

**Claim.** Put \(\alpha=2/9+10^{-7}\). If \(\log M\ge10^{14}\) and
\(M^\alpha\le k<\sqrt M\), then more than \(k/4\) simple primes exceed \(2^{16}k\).
In particular \(S_k(n)>k/4\), without an \(abc\) hypothesis.

The floor differences for \(\binom Mk\) give at least
\(k\log(M/k)/\log M>k/2\) distinct prime factors. Discard primes through
\(Z=2^{16}k\), fewer than \(k/1000\) by [Dusart (6.5)](sources/dusart-primes-1002.0442v1.pdf#page=9).
For a remaining prime failing to be simple, there is an integer \(b\) with
\(M-k<bp^2\le M\). For \(p\ge Y=256\sqrt{M/k}\) this costs at most
\(k/2^{16}\) primes, since \(b\le k/2^{16}\) and distinct squares of
integers above \(k\) are separated by more than \(k\).

Partition the remaining primes into bands \(P\le p<2P\), starting at
\(P=Z\) and doubling while \(P<Y\). Each band is split into at most
\(256 M^{2/9}\) intervals of length at most \(H=P/(128 M^{2/9})\).
In one such interval the integer pairs \((x,b)=(p,b)\) have distinct
abscissae and
\[
 |b-f(x)|\le e=k/P^2,\qquad f(x)=M/x^2 .
\]
For \(r+1\) such points write \(V\) for the absolute Vandermonde
product and \(\Delta_r\) for the determinant with columns
\(1,x,\ldots,x^{r-1},b\). Replacing \(b\) by \(f\) gives a determinant
of absolute value
\[
 V\frac{(r+1)M}{\xi^{r+2}},\qquad P\le\xi\le2P,
\]
by the mean value formula for divided differences (interpolate and
apply Rolle's theorem \(r\) times). Replacement costs at most
\(e\sum_i V_i\) by cofactor expansion, where \(V_i\) omits point \(i\).

* If \(P\ge M^{1/3}\), every three points satisfy
  \(|\Delta_2|\le3MH^3/P^4+3eH<1\), hence are collinear. Three
  abscissae with pairwise spacing at least \(4096\) would give
  \(3M/(16P^4)\le3e/4096^2\) after division by \(V\), impossible
  since \(kP^2/M<2^{16}\). Taking the first, 4097th and 8193rd
  abscissae if present bounds the count by 8192.
* If \(P<M^{1/3}\), then \(kP^2/M<2^{-16}\), so even unit spacing
  rules out three collinear points by the same comparison. Thus each
  triple has \(1\le|\Delta_2|\le3MV/P^4+3eH\), implying
  \(V\ge P^4/(6M)\). On four points
  \[
    |\Delta_3|\le4MH^6/P^5+4eH^3<1
  \]
  by \(P^3<M\) and \(kP<M^{2/3}\). If this determinant vanishes,
  fix any point and sort its three distances as \(a\le b'\le c'\).
  The triple with the two nearest neighbors has Vandermonde product
  at most \(2ab'c'\). Hence \(ab'c'\ge P^4/(12M)\).
  Dividing the four-point estimate for the replacement error by \(V\)
  now gives
  \[
      M/(8P^5)\le 48 kM/P^6,
  \]
  contradicting \(P\ge2^{16}k\). There are at most three points.

There are at most \(2\log M\) bands. The total loss in them is at most
\(2^{22} M^{2/9}\log M<k/1000\), since for \(L=\log M\ge10^{14}\)
we have \(10^{-7}L>\log(1000\cdot2^{22}L)\) by evaluation at the
endpoint and monotonicity of the difference. This proves the claim.

## A sharper explicit cutoff in every width

The [direct multiplier argument (F)](ALPOGE_ABC_RATIONAL_STATEMENT.md#an-all-width-cutoff-for-erdős-137) gives \(M<T_3(150)^{10}\) for powerful products. Here we retain the route from the logarithmic inequality alone. Put \(\eta=64000/406589\), \(J=T_4(20329453)\) and \(U=4J^{1/6}\).
Then **every powerful block of width at least three has \(M\le U\)**.
Moreover for **every integer \(k>\sqrt U\)** the minimum of \(S_k(n)\)
over \(n\ge0\) equals \(\pi_R(k)\).

Suppose \(M>U\), so \(\log M>10^{14}\).
For \(M\le k^2\) use the [complementary comparison](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#the-complementary-range-and-the-exact-minimum).
For \(M>k^2,\ k\ge M^\alpha\) the determinant estimate applies.
It remains to exclude \(S_k(n)=0\) at smaller widths, and even
\(S_k(n)\le D(k)\) there when \(\log k\ge10^{12}\).

If \(k=3,4\) and the product is powerful, every \(w(m)\) in the
block divides 6. The first triple has center \(t>M/2\) and radical
at most \(6^{3/2}t^{3/2}<t^{8/5}\), contradicting
[(L)](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#from-the-checked-log-inequality-to-the-maximum)
at \(\eta'=1/5\) for the sum \(1+(t^2-1)=t^2\).
Indeed \(t^2>J^{1/3}>T_4(16000003)\), since
\(T_3(20329453)>3T_3(16000003)\).

Otherwise \(k\ge5\). Set \(q=\lfloor k/5\rfloor,\ S=S_k(n)\).
By (2) some unmarked group with center \(t\) has
\(F=\prod_{i=-2}^2 w(t+i)\le(256k)^{k/(q-S)}\) provided \(S<q\).
If \(\log k<10^{12}\) and \(S=0\), this gives
\(\log F\le9\log(256k)<0.1\log M\).
Otherwise \(\log k\ge10^{12}\) and \(S\le D(k)\le0.51k/\log k\),
so \(q>S\) and \(k/(q-S)\le5+10^{-8}\).
Thus in either case
\[
 \log F\le (5+10^{-8})(\alpha\log M+\log256).
\]
On the other hand, the
[five-entry substitution](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#five-entries-and-one-square-target)
gives \(u=(t^3-3t)/2\ge t^3/4\) and
\(\operatorname{rad}(u(u^2-1))<t^{9/2}\sqrt F\).
Since \(t>M/2\), \(u^2>M^6/1024>J\).
Applying (L) to \(1+(u^2-1)=u^2\) forces
\[
  \log F>(3-12\eta)\log t-8\log2.
\]
This contradicts the preceding bound, because
\(3-12\eta-(5+10^{-8})\alpha>3\cdot10^{-6}\).
For \(k>\sqrt U\), all \(M>k^2\) are now excluded from the minimum,
as \(D(k)<k/4\) and \(\log k>10^{12}\). The complementary comparison
supplies the minimum and its attainment. This strengthens the cutoff
above while leaving a finite but inaccessible range beyond the
[bounded exclusion](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#the-all-width-exclusion-through-ten-to-the-nineteenth).
