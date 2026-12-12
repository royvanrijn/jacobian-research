# Simple primes in long blocks and the powerful part of short blocks

Write \(P_r(m)=m(m+1)\cdots(m+r-1)\) for \(m\ge1\). Put
\[
 w(a)=\prod_{p\parallel a}p,\quad Q_2(a)=a/w(a),\quad W_r(m)=w(P_r(m)).
\]
Here \(p\parallel a\) means that \(p\) divides \(a\) exactly once. In [Erdős #935](https://arxiv.org/pdf/2601.22401v3#page=21), \(r=\ell+1\). The first question asks for \(Q_2(P_r(m))<m^{2+\delta}\) eventually for every fixed \(r\ge2,\delta>0\). The third asks whether \(W_r(m)\to\infty\) for each fixed \(r\ge3\), since \(P_r(m)\sim m^r\). The second, about unbounded limsup after division by \(m^2\), is separate.

For [Erdős #137](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#five-entries-and-one-square-target) let \(M=n+k\), \(n\ge0\), and \(S_k(n)=\omega(W_k(n+1))\), the number of simple primes. Put \(D(x)=\pi(x)-\pi(x/2)\). A failure of the Ramanujan minimum for large \(k\) would force a block with \(M>k^2\) and \(S_k(n)\le D(k)\). We show that such blocks force arbitrarily long runs of small \(w\), and bound their total length. The argument does not assume \(abc\).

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
If there were arbitrarily large \(k\) with \(M\ge k^2\) and \(S\le D(k)\), then \(M>H(k)\) by (1). Thus \(m\ge M/2\) gives \(\log k\ll L(m)\), by raising the height inequality to the power \(2/3\) and using \(\log\log k\le\log\log m\). Yet (3) gives \(\log W_r(m)\le(r+o(1))\log k\). This contradicts (5). By [the complementary comparison](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#the-complementary-range-and-the-exact-minimum) the minimum over \(n\ge0\) is therefore \(\pi_R(k)\) for every sufficiently large \(k\), attained at \(n\le k/2\). The same comparison applies to the linear lower bound above. The bare divergence asked in the third question of #935 supplies no such rate. These criteria do not decide existence at bounded widths.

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

With the [uniform three-entry count](ERDOS_137_UNIFORM_SMALL_COEFFICIENT_COUNTS.md#repaired-consecutive-terms) the very same sum is \(O_{\varepsilon,h,\rho}(X^{6/25-10^{-7}+\varepsilon})\). Use start \(m-1\), absorb the case \(m=1\) separately, and choose the coefficient exponent after fixing half the desired loss. This sharper bound depends on the still unaudited growing-shift estimate. Neither count implies finiteness.

## Two fixed-width estimates for Erdős 935

For fixed \(r\ge3\), \(\lambda>0\), \(\varepsilon>0\), we have
\[
\begin{aligned}
 \#\{X\le m\le2X:Q_2(P_r(m))\ge m^2\}&\ll_{r,\varepsilon}X^{3/5+\varepsilon},\\
 \#\{X\le m\le2X:Q_2(P_r(m))\ge\lambda m^r\}
 &\ll_{r,\lambda,\varepsilon}X^{29/100+\varepsilon}.               \tag{8}
\end{aligned}
\]
The first estimate also holds for \(r=2\). These are exceptional-set bounds, even allowing the exponent two in the first. They leave the pointwise questions open. For comparison, the single-factor argument in [this working report, (3.4)–(3.5)](https://www.erdosproblemaday.com/report/935) gives exponents \(1-(2+\delta)/(2r)\) at \(m^{2+\delta}\) and \(1/2\) at \(\lambda m^r\). No optimality claim is intended.

### The fixed-shift input

We apply [Reuss, Theorem 1](sources/reuss-consecutive-1212.3150v2.pdf#page=2) to \(e^a v^b-d^a u^b=h\) for **fixed** \(h\ne0\) and \((a,b)=(2,1),(3,2)\). In windows of sizes \(D,E,U,V\), with \(U=(x/D^a)^{1/b}, V=(x/E^a)^{1/b}\), put \(s=\log_x(DE), z=\log_x(UV)=(2-as)/b\). When \(D,E,x>1\), \(s,z\) bounded above and away from zero, and \(DE\gg x^{1/2}\) in the first case, his upper bound is
\[
 \ll x^\varepsilon\min\{x^{(s+9sz/8)/2}+D+E,\quad
                         x^{(z+9sz/8)/2}+U+V\}.                \tag{9}
\]
All applications have both products of order \(X\) with constants depending only on the fixed data. To respect the strict factor-two windows, group the first product in \([T,1.1T]\), set \(x=0.8T\), and cover \(d,e\) by overlapping intervals with \(1.01<d/D,e/E<1.02\). For large \(T\) the ratios \(u/U,v/V\) are strictly between one and two, since \(h\) is fixed. There are \(O(\log^2 X)\) windows, absorbed by starting with smaller \(\varepsilon\). Exponents measured at base \(X\) and at base \(x\) on such windows differ by \(O(1/\log X)\), changing the bounds only by constant factors.

### A large powerful part

Let \(d_i^2\) be the largest square dividing \(m+i\), \(0\le i<r\). Since \(j\le3\lfloor j/2\rfloor\) for \(j\ge2\), (4) gives
\[
 Q_2(P_r(m))\le C_r\prod_i Q_2(m+i)\le C_r(\prod_i d_i)^3.
\]
Thus \(\prod_i d_i\gg_r X^{2/3}\). If any \(d_i\ge X^{2/5}\), counting multiples of its square costs \(O_r(X^{3/5})\) by summing \(O(X/d_i^2)\) up to \(\sqrt{2X+r}\).

If a subset of the \(d_i\) has product \(B\in[X^{2/5},X^{3/5}]\), fix its values. Their squares have least common multiple \(\gg_r B^2\) because pairwise gcds divide nonzero differences of indices. Hence \(O_r(1+X/B^2)\) starts satisfy those congruences. In each dyadic range \(B\asymp B_0\) there are \(O_r(B_0\log^r(2X))\) tuples by grouping each factor dyadically, giving the desired bound after summation.

Otherwise the largest two factors have product \(>X^{3/5}\). Indeed if the second largest were \(\le X^{1/5}\), multiplying in decreasing order up to the first crossing of \(X^{2/5}\) would give a subset in the forbidden range. With the second largest \(>X^{1/5}\), the pair exceeds \(X^{2/5}\), so it must also exceed \(X^{3/5}\).

For a pair of product \(>X^{3/5}\), use (9) with \((a,b)=(2,1)\) and \(h\) the difference of the corresponding indices. Here \(3/5\le s\le4/5\) up to constant factors in the sizes. For \(s\le2/3\), \((s+9s(2-2s)/8)/2\) is increasing and at most \(7/12\), and \(D,E\ll X^{2/5}\). For \(s\ge2/3\), \((2-2s)(1+9s/8)/2\) is decreasing from \(7/12\), and both \(D,E\gg X^{1/4}\), so \(U,V\ll X^{1/2}\).

### A positive fraction of the full product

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

## Fixed widths and finiteness

For the third question of #935 it suffices to show \(W_3(m)\to\infty\). For each fixed \(r\ge3\), (4) gives \(W_3(m)\le C_r W_r(m)\). In particular this limit implies finiteness for each fixed width in #137 and for the consecutive powerful triples of #364. It follows already from the [square-target lower bound](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#five-entries-and-one-square-target) at exponent \(48/25\). Indeed \(\operatorname{rad}(P_3(m))^2\le P_3(m)W_3(m)\) prime by prime, giving \(W_3(m)>(m+1)^{21/25}\) eventually. This also suffices for (5).

The first question of #935 follows conditionally from ordinary \(abc\) by [Granville, Theorem 1′](sources/granville-powerful-binomial-coefficients-1999.pdf#page=3). For fixed \(r\ge3\), take \(m\) large so \(r\le(m+r-1)/2\). The simple-prime product of \(\binom{m+r-1}r\) is then \(\gg_{r,\epsilon}m^{r-2-r\epsilon}\). Multiplication by \(r!\) loses at most the product of the primes through \(r\), so the same lower bound holds for \(W_r(m)\). Choose \(0<r\epsilon<\delta\). Division into \(P_r(m)\) proves the desired strict inequality for large \(m\). Width two is immediate. The strict-radical finiteness form of \(abc\) suffices since the finitely many exceptions at each fixed exponent are absorbed into the implied constant.

The first question therefore supplies (5) at width three and the third question at every fixed width. More generally, (5) at any one width together with the third question suffices for all-width finiteness in #137. The eventual minimum is positive by the complementary comparison, leaving finitely many widths, each with finitely many powerful blocks. This implication gives no effective cutoff. Independently, for counting powerful blocks, (7) with \(h=\rho=0\) covers \(M\ge k^2\), and the complementary comparison leaves only finitely many pairs with \(M<k^2\). The same transfer applies to the sharper conditional count.
