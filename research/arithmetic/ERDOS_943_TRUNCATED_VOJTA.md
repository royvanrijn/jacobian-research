# The pointwise square-full bound from truncated Vojta

Assume the truncated Vojta inequality on each product of three-marked projective lines. The exact hypothesis \(\mathrm V_m\) is equation (1) of the [standalone paper](../../unpublished/square-full-sums-and-triples/paper.pdf#page=3). [OpenAI, Theorem A, §1.1](sources/openai-vojta-2026-12-11.pdf#page=2) in the [December 11, 2026 preprint](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf) claims a result that would imply this hypothesis. The deduction is conditional and does not rely on an assessment of that proof.

A positive integer is square-full if its nonzero prime valuations are at least two, so \(1\) is square-full. Let \(R_\pm(N;X)\) count ordered positive square-full pairs \(a,b\le X\) with \(a\pm b=N\).

**Pointwise bound.** For every \(\varepsilon>0\), uniformly for \(X\ge 2\) and integers \(1\le N\le 2X\),
\[
 R_\pm(N;X)\ll_\varepsilon X^\varepsilon.
\]
For sums, \(X=N\) gives the upper-bound form of [Erdős #943](https://www.erdosproblems.com/943). The difference bound concerns pairs of bounded height.

## The shared radical divisor estimate

For a positive primitive triple \(q=(u,v,w)\) with \(u+v=w\), put \(P(q)=\operatorname{rad}(uvw)\). For fixed \(0<\delta<1\), there are \(O_\delta(1)\) triples satisfying
\[
 Y\le w<2Y,\qquad B\mid P(q),\qquad P(q)/B\le Y^{1-\delta},
\]
uniformly for \(Y\ge 2\) and squarefree \(B\ge 1\). This is the first assertion of [Lemma 6.2](../../unpublished/powerful-triple-asymptotics/main.tex).

Let \(E\) consist of the fractions \(u/w\) in this family. They are reduced and determine the triples. Fix an integer \(m>3/\delta\) and a positive rational \(\theta<\delta-3/m\). Use \(\mathrm V_m\) on \((\mathbf P^1_{\mathbf Q})^m\) with the reduced coordinate boundary at \(0,1,\infty\), the product model over \(\mathbf Z\), only the infinite place excluded, and degree bound one. The boundary has simple normal crossings. Its log canonical bundle is \(\mathcal O(1,\ldots,1)\), which is ample and also serves as the error bundle. With the Segre height, the height of a grid point is \(\sum_i\log w_i\ge m\log Y\), and the discriminant term is zero.

For a primitive fraction \([u:w]\), the three reduction tests detect \(p\mid u\), \(p\mid w-u\), and \(p\mid w\), respectively. The support of the reduced product boundary is the union of the contact sets. By the product hypothesis each finite prime in that union contributes one \(\log p\), including at crossings. Thus on \(E^m\) the count is at most
\[
 \log B+\sum_{i=1}^m\log(P(q_i)/B)
 \le [3+m(1-\delta)]\log Y+3\log 2,
\]
since a nonempty family has \(B\le (2Y)^3\). The hypothesis \(\mathrm V_m\) fixes its proper closed exceptional set and additive constant from the data above, before choosing \(Y\) and \(B\). The inequality off that set is impossible for large enough \(Y\) because \(m(1-\theta)>3+m(1-\delta)\). The entire grid then lies in the same exceptional set. On the dense affine chart, a nonzero polynomial vanishes on the exceptional set. If \(|E|\) exceeded its maximum individual degree, interpolation in each variable would force the polynomial to be zero. Bounded \(Y\) gives finitely many primitive triples uniformly in \(B\).

## Proof of the pointwise bound

Fix \(g=(a,b)\mid N\) and write \(a=gU,\ b=gV,\ n=N/g\). The integers \(U,V,n\) are pairwise coprime. For sums take the primitive triple \((U,V,n)\), and for differences take \((V,n,U)\). Its height \(H=\max(U,V,n)\) satisfies \(2\le H\le 2X\). Fix a dyadic interval \(Y\le H<2Y\).

Let \(S\) and \(T\) be the products of primes with valuation one in \(U\) and \(V\), respectively. Such a prime must divide \(g\), since otherwise its valuation would also be one in \(a\) or \(b\). Primes dividing \(g\) with higher remaining valuations fit the same decompositions as the other primes. Fix \(S,T\), and write uniquely
\[
 U=Sx^2y^3,\qquad V=Tz^2t^3
\]
with \(y,t\) squarefree, using one cube at each odd valuation at least three. In particular \((S,xy)=(T,zt)=1\).

Fix \(0<\eta<1\). If \(yt>Y^\eta\), the fixed squarefree integer \(B=\operatorname{rad}(n)ST\) divides \(P=\operatorname{rad}(UVn)\) by coprimality. On this slice,
\[
 P/B=\operatorname{rad}(U/S)\operatorname{rad}(V/T)
 \le xyzt=\sqrt{UV/(STyt)}\le 2Y^{1-\eta/2}.
\]
For sufficiently large \(Y\) this is at most \(Y^{1-\eta/4}\). The shared radical divisor estimate gives \(O_\eta(1)\) triples and hence as many ordered pairs. The finitely many smaller height intervals obey the same bound after increasing the constant.

For \(yt\le Y^\eta\), there are \(O(Y^\eta\log(2Y))\) possible pairs of cube factors, by summing \(\lfloor Y^\eta/y\rfloor\) over \(y\le Y^\eta\). Fix them and put \(A=Sy^3\) and \(C=Tt^3\). Positive solutions to \(Ax^2\pm Cz^2=n\) on this slice have \((Ax^2,Cz^2)=1\), so \(A,C,x,z\) are units modulo \(n\) when \(n>1\). The class \(x/z\) is a square root of \(\mp C/A\) modulo \(n\). There are at most \(4\cdot 2^{\omega(n)}\) classes, since an odd prime power has at most two unit roots and a power of two at most four. Use one class when \(n=1\). Two solutions in the same class have \(n\mid xz'-x'z\), including when \(n=1\). If the determinant is zero, the vectors are positively proportional, and homogeneity with the fixed nonzero right side forces equality.

For sums, \(xz',x'z<n/\sqrt{AC}\le n\), so there is at most one solution per class. For differences, take \(z,z'\) in the same dyadic interval and order them by \(z'\ge z\). The two equations give
\[
 |xz'-x'z|=\frac{n(z'^2-z^2)}{A(xz'+x'z)}
 \le \frac{n}{2\sqrt{AC}}\left(\frac{z'}{z}-\frac{z}{z'}\right)<n.
\]
Here \(x\ge\sqrt{C/A}\,z\), \(x'\ge\sqrt{C/A}\,z'\), and \(1\le z'/z<2\). Hence each class has at most one solution per interval, and \(z<2Y\) allows \(O(\log(2Y))\) intervals. Without a height bound, the difference one already has infinitely many square-full pairs \((x^2,8z^2)\) from \(x+z\sqrt8=(3+\sqrt8)^k\) for integers \(k\ge 1\).

There are at most \(\tau(N)^3\) choices of \(g,S,T\) and \(O(\log(2X))\) height intervals. Since \(N\le 2X\), both \(\tau(N)\) and \(2^{\omega(n)}\) are \(X^{o(1)}\) uniformly. Summation gives a bound of \(X^{\eta+o(1)}\) for fixed \(\eta\). Taking \(0<\eta<\min(1,\varepsilon)\) proves the claim.

For a fixed \(m>6\), take \(6/m<\eta<1\). In the large-factor step replace \(\eta/4\) by any \(\delta\) with \(3/m<\delta<\eta/2\), absorbing the constant 2 for bounded height. This uses only \(\mathrm V_m\). Taking \(\eta\) close enough to \(6/m\) gives \(O_{m,\varepsilon}(X^{6/m+\varepsilon})\). [Corollary 3.1](../../unpublished/square-full-sums-and-triples/paper.pdf#page=5) transfers this bound to a triple tail.

## Consequences

For fixed orders \(s_1,s_2,s_3\ge 2\) with maximum \(M\), the number of ordered positive \((s_1,s_2,s_3)\)-full triples \(a+b=c\le X\) with arbitrary common divisor is \(X^{1/M+o(1)}\). Fix one position of order \(M\). There are \(O_M(X^{1/M})\) choices for that entry. Indeed, an \(M\)-full number can be written as \(d^M\prod_{j=1}^{M-1}b_j^{M+j}\), assigning primes of exponent congruent to \(j\) modulo \(M\) to \(b_j\) once. Summing the upper bound for \(d\) uses the convergent series \(\sum_{b\ge 1} b^{-(M+j)/M}\). If the fixed entry is \(c\), use the sum bound, and if it is \(a\) or \(b\), use the difference bound. For the lower bound take \(a=b=(2k)^M,\ c=2(2k)^M\).

For fixed \(\eta>0\), the square-full triples with an entry whose squarefree cube factor in its unique square-times-cube decomposition exceeds \(X^\eta\) contribute \(O_{\eta,\varepsilon}(X^{1/2-\eta/2+\varepsilon})\). There are at most \(\sqrt X\sum_{y>X^\eta}y^{-3/2}\ll X^{1/2-\eta/2}\) choices for that entry. For each of the three positions, fixing the entry gives the same sum or difference application as above.
