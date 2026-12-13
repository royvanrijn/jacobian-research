# Distinct ratios and their multiplicities in square-full triples

For \(X\ge1\) count ordered positive square-full triples \(a+b=c\le X\). Let \(M_X(z)\) be the number with \(a/c=z\), and \(B_r(X)\) the number of rational \(z\) with \(M_X(z)\ge r\), for integers \(r\ge1\). Each ratio has a unique least square-full representative. Its reduced numerator and denominator need not themselves be square-full. For instance \(1/2\) first appears at \(4+4=8\).

We use [Square-full sums, additive triples and the truncated Vojta conjecture, §§4–6 and Appendix A](../../unpublished/square-full-sums-and-triples/main.tex) and the [supporting conic estimates](SQUAREFULL_TRIPLE_ASYMPTOTICS.md). The global estimates below assume the large-cube tail with saving \(\delta=1/22\) after summation, for instance \(\mathrm T(1/7,1/22)\). The [dimension-four proof](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#the-tail-in-dimension-four) obtains this hypothesis under \(\mathrm V_4\) using only elementary least representatives and multipliers from this analysis. The identities and the conic series below are unconditional. No multiplicity asymptotic enters the tail proof.

## Results

Write \(a_i=x_i^2 y_i^3\) uniquely with \(x_i>0\) and \(y_i\) squarefree, and \(W=y_1y_2y_3\). Let \(Q_{\mathbf y}(X)\) count triples of this type with \(\gcd(\mathbf x)=1\) and let \(q_{\mathbf y}=\lim_{X\to\infty}Q_{\mathbf y}(X)/\sqrt X\). Put
\[
 \delta=1/22,\qquad B=\sum_{W\ {\rm squarefree}}q_{\mathbf y},
 \qquad C=\sum_{\mathbf y}q_{\mathbf y}.
\]
The restricted sum runs over ordered vectors. For every \(\varepsilon>0\),
\[
 B_1(X)=B\sqrt X+O_\varepsilon(X^{1/2-\delta+\varepsilon}).
\]
The [joint gcd law](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#common-squares-and-the-gcd-distribution) gives square-gcd proportion \(B/C+O(1/\log X)\). The mean multiplicity among represented ratios is
\[
 \frac C{2B}\log X+\frac DB+o(1),
\]
where \(D\) is the [second coefficient for all triples](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#common-squares-and-the-gcd-distribution).

Uniformly for \(1\le r\le\sqrt X\), set \(T=X/r^2\). Then
\[
 B_r(X)=\sqrt T\left(F(r)+O_\varepsilon(T^{-\delta+\varepsilon})\right),
 \qquad F(r)=\sum_d b_d\,\frac r{\sqrt{m_{d,r}}}=C+O(r^{-1/3}).
 \tag{1}
\]
The weights \(b_d\) count least representatives by their square gcd \(d^2\) in the limit, and \(m_{d,r}\) is their \(r\)-th allowed multiplier. In particular \(B_r(X)\sim C\sqrt X/r\) if \(r\to\infty\) and \(r=o(\sqrt X)\). For fixed \(r\) the limiting proportion among represented ratios with at least \(r\) appearances is \(F(r)/(rB)\). The limiting singleton proportion lies strictly between \(1-1/\sqrt2\) and \(1/2\).

If instead a **triple** is sampled uniformly, \(2\log M_X(a/c)/\log X\) converges in law to the uniform distribution on \([0,1]\).

## Least representatives

Write \(z=u/w\) in lowest terms with \(0<u<w\), let \(v=w-u\) and put
\[
 d=\prod_{p:\ v_p(uvw)=1}p .
\]
Since \(u,v,w\) are pairwise coprime, at least two are units at each prime. Thus \(g(u,v,w)\) is square-full precisely when \(g\) is square-full and \(d^2\mid g\). This is the order-two case of the local multiplier description in [the higher-order argument](../../unpublished/powerful-triple-asymptotics/main.tex). The least representative has gcd \(d^2\) and height \(H=d^2w\).

A prime divides \(y_i\) precisely when its entry has odd valuation. At least two of these parities equal the parity of \(v_p(g)\), so \(W\) is squarefree exactly when \(g\) is a square. In this case \(g=d^2 k^2\). At every \(p\mid d\) the least representative has valuations \(3,2,2\) in some order, so one root is a unit and \(p\mid W\). Away from \(d\) at least two entries are units. Its roots are therefore primitive, and multiplication by \(k^2\) multiplies their gcd by \(k\). Hence
\[
 B_1(X)=\sum_{W\ {\rm squarefree}} Q_{\mathbf y}(X).
\]
This distinction matters even for fixed \(\mathbf y\). Requiring primitive entries as in [Browning and Van Valckenborgh, (1)](sources/browning-van-valckenborgh-squareful-1106.4472v1.pdf#page=2) would select only \(d=1\).

We use two bounds from §§4–5 of the square-full draft, for \(U\ge1\),
\[
 \sum_{\mathbf y}|Q_{\mathbf y}(U)-q_{\mathbf y}\sqrt U|
 \ll_\varepsilon U^{1/2-\delta+\varepsilon},\qquad
 \sum_{W\ {\rm squarefree}} q_{\mathbf y} W^\alpha<\infty
 \quad(0<\alpha<1/2). \tag{2}
\]
In the second bound \(W\) equals the lcm on this restricted set. The first proves the estimate for \(B_1\), with \(B>0\) from primitive Pythagorean triples. The square-gcd count is \(\sum_{k\le\sqrt X}B_1(X/k^2)=(B/2)\sqrt X\log X+O(\sqrt X)\), since the errors sum to \(O(\sqrt X)\) for any fixed \(0<\varepsilon<\delta\). Divide by the total
\[
 A(X)=(C/2)\sqrt X\log X+D\sqrt X+O_\varepsilon(X^{1/2-1/24+\varepsilon})
\]
to get the claimed proportion. For the mean take \(A(X)/B_1(X)\). The denominator's relative error times \(\log X\) tends to zero.

## Separating the gcd on a fixed conic

Assume \(W\) squarefree. Let \(L_{\mathbf y,d}(U)\) count least representatives of type \(\mathbf y\) with gcd \(d^2\) and height at most \(U\), setting the count to zero unless \(d\mid W\). At \(p\mid y_i\) let \(E_p\) mean that \(p\) divides both other roots. On primitive root vectors \(E_p\) is equivalent to \(p\mid d\), since it says exactly that all three entries are divisible by \(p\).

Start with roots primitive outside \(W\). Impose primitivity at \(W\) by selecting \(j\mid W\) dividing all roots with weight \(\mu(j)\). Simultaneously impose exactly the events for \(p\mid d\) by selecting \(d\mid k\mid W\) with weight \(\mu(k/d)\) and requiring \(E_p\) for each \(p\mid k\). Indeed, if the product of true event primes is \(s\), this second sum vanishes unless \(s=d\), when it is one.

After division by \(j\), the events at primes dividing \(j\) have already been met in the original coordinates. Put \(k'=k/\gcd(k,j)\), \(k'_i=\gcd(k',y_i)\), and write \(x_i=j(k'/k'_i)v_i\). This enforces precisely the selected divisibilities, allowing extra events. Outside \(W\) the multipliers are units, so \(\ell=\gcd(\mathbf v)\) is supported on \(W\). Conversely every such \(\ell\) times a primitive vector gives allowed roots for this summand. With \(F_{\mathbf c}\) the [positive primitive diagonal-conic count](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#uniform-conic-estimate),
\[
 L_{\mathbf y,d}(U)=\sum_{j\mid W}\sum_{d\mid k\mid W}\mu(j)\mu(k/d)
 \sum_{\ell\mid W^\infty}
 F_{(y_i^3/(k'_i)^2)}\!\left(\frac U{(jk'\ell)^2}\right). \tag{3}
\]
Here \(\ell=1\) is included, with no restriction on exponents at the selected support. The all-height conic estimate, with determinant at most \(4W^3\), gives for \(U\ge1\)
\[
 L_{\mathbf y,d}(U)=b_{\mathbf y,d}\sqrt U+
 O_\varepsilon(W^\varepsilon U^{1/4}\log(2U)). \tag{4}
\]
Both series after substitution converge absolutely, since \(\tau(W)^2\prod_{p\mid W}(1-p^{-1/2})^{-1}\ll_\varepsilon W^\varepsilon\). The limits \(b_{\mathbf y,d}\) are nonnegative and sum over \(d\mid W\) to \(q_{\mathbf y}\) by the exact partition. With \(b_d=\sum_{W\ {\rm squarefree},\,d\mid W} b_{\mathbf y,d}\), we have \(\sum_d b_d=B\) and \(\sum_d b_d d^\alpha<\infty\) for \(0<\alpha<1/2\) by (2).

## Multipliers and the constant C

For a fixed reduced ratio the allowed \(m=g/d^2\) are exactly the integers square-full outside \(d\). Write their increasing sequence as \(m_{d,r}\). Uniquely
\[
 m=k^2h_d(e),\qquad h_d(e)=e^3/\gcd(e,d)^2,\qquad e\ {\rm squarefree}.
\]
The primes of \(e\) are the primes with odd valuation in \(m\). Their least allowed odd exponent is one on \(d\) and three elsewhere. Define
\[
 K_d=\sum_{e\ {\rm squarefree}} h_d(e)^{-1/2}
 =\prod_{p\mid d}(1+p^{-1/2})\prod_{p\nmid d}(1+p^{-3/2})
 \ll_\eta d^\eta\qquad(\eta>0).
\]

There is a direct identity for the constant, before any summation over \(r\). Multiplying a least representative by \(h_d(e)\) leaves the roots primitive. At a prime of \(e\), the two quotient units have valuation three in the scaled triple, whether or not the prime divides \(d\). Elsewhere primitivity is unchanged. Thus the general multiplier \(k^2h_d(e)\) gives root gcd exactly \(k\).

For each least type \(\mathbf y\) and squarefree \(e\), the new cube factors are
\[
 y'_i=y_i e/\gcd(y_i,e)^2 .
\]
This toggles membership of each prime of \(e\) in all three coordinates. Conversely, from any squarefree-coordinate vector \(\mathbf y'\) take \(e\) to be the product of primes present in at least two coordinates. Toggling these primes recovers the unique \(\mathbf y\) with \(W\) squarefree. Therefore
\[
 Q_{\mathbf y'}(X)=\sum_{d\mid W}L_{\mathbf y,d}(X/h_d(e)),\qquad
 q_{\mathbf y'}=\sum_{d\mid W} b_{\mathbf y,d}/\sqrt{h_d(e)} .
\]
The limit is only over a finite sum. Summing the nonnegative coefficients using this bijection yields
\[
 C=\sum_d b_d K_d. \tag{5}
\]

For \(U\ge1\) the number \(N_d(U)\) of allowed multipliers through \(U\) is \(\sum_e\lfloor\sqrt{U/h_d(e)}\rfloor\) over squarefree \(e\), at most \(K_d\sqrt U\). To estimate the loss, write \(e=fb\) with \(f\mid d\) and \((b,d)=1\), so \(h_d(e)=fb^3\). For each \(f\), dropping restrictions on \(b\) in the loss gives
\[
 0\le K_d\sqrt U-N_d(U)
 \le\sum_{f\mid d}\sum_{b\ge1}\min(1,\sqrt{U/f}\,b^{-3/2})
 \ll U^{1/3}\sum_{f\mid d}f^{-1/3}.
\]
Split at \(b=(U/f)^{1/3}\) when \(f\le U\). For \(f>U\) use \((U/f)^{1/2}\le(U/f)^{1/3}\). Since squares are allowed,
\[
 (r/K_d)^2\le m_{d,r}\le r^2,\qquad
 0\le K_d-\frac r{\sqrt{m_{d,r}}}
 \ll \tau(d)K_d^{1/3}r^{-1/3}.
\]
The \(b_d\)-moment absorbs the divisor and \(K_d\) factors. Together with (5) this proves the estimate for \(F(r)\) in (1), with no epsilon loss in \(r\).

## Uniformity in the multiplicity threshold

For \(1\le r\le\sqrt X\), set \(U_d=X/m_{d,r}\) and \(Z=T^{1/11}\), where \(T=X/r^2\ge1\). The least representative contributes precisely when its height does not exceed \(U_d\). Hence
\[
 B_r(X)=\sum_{W\ {\rm squarefree}}\sum_{d\mid W} L_{\mathbf y,d}(U_d),
 \qquad T\le U_d\le T K_d^2\ll_\eta T W^\eta. \tag{6}
\]
The corresponding main terms sum to \(\sqrt T F(r)\). For \(W\le Z\) each prime has three choices of coordinate and two choices of membership in \(d\). Summing (4) over at most \(6^{\omega(W)}\) choices per \(W\) thus costs
\[
 \ll_\varepsilon T^{1/4+\varepsilon} Z
 \le T^{1/2-\delta+\varepsilon},
\]
using sufficiently small exponent allowances. For \(W>Z\) the main terms are bounded in total by
\(\sqrt T\sum_{W>Z,\,W\ {\rm squarefree}}\sum_{d\mid W} b_{\mathbf y,d}K_d
 \ll_\rho \sqrt T Z^{-1/2+\rho}\)
for any small \(\rho>0\), by (2).

The actual counts require a common height before applying (2). For any contributing pair \((\mathbf y,d)\), each \(y_i^3\le U_d\), so \(W\le U_d\). For any fixed \(0<\eta<1\), (6) gives \(U_d^{1-\eta}\le c_\eta T\) with \(c_\eta\ge1\). Put \(U_*=(c_\eta T)^{1/(1-\eta)}\). Monotonicity and the disjoint partition at this height give
\[
 \sum_{W>Z,\,W\ {\rm squarefree}}\sum_{d\mid W} L_{\mathbf y,d}(U_d)
 \le\sum_{W>Z,\,W\ {\rm squarefree}} Q_{\mathbf y}(U_*)
 \ll_\rho \sqrt{U_*} Z^{-1/2+\rho}+U_*^{1/2-\delta+\rho}.
\]
The two exponents of \(T\) on the right are \(1/(2(1-\eta))-\delta+\rho/11\) and \((1/2-\delta+\rho)/(1-\eta)\). Both are below \(1/2-\delta+\varepsilon\) for sufficiently small positive \(\eta,\rho\) depending only on \(\varepsilon\). This proves (1), including bounded \(T\).

## Sampling ratios and sampling triples

For each fixed \(r\), division by \(B_1(X)\) gives the asserted limiting proportion \(F(r)/(rB)\). In particular the limiting singleton proportion is
\[
 1-\frac1B\sum_d \frac{b_d}{\sqrt{m_{d,2}}}.
\]
The second multiplier is \(2\) if \(2\mid d\), \(3\) if \(2\nmid d\) and \(3\mid d\), and \(4\) otherwise. Both extreme cases have positive mass. For \(d=1\) use the all-ones conic. For \(d=2\) take coprime \(s,t\) of opposite parity with \(0<t<s/4\). Write \(P=s^2-t^2,\ R=2st,\ S=s^2+t^2\). On the conic of type \((1,1,2)\) take
\[
 (x_1,x_2,x_3)=(2(P+R),2(P-R),S).
\]
These are positive primitive roots since \(S\) is odd and \((P,R)=1\). The event at two holds, so \(d=2\). The ordered roots determine \(P,R,S\) and hence \(s,t\). The region \(8S^2\le X\) in this sector contains \(\gg\sqrt X\) such pairs by primitive lattice counting (the density for the two parity classes is \(\tfrac12\prod_{p>2}(1-p^{-2})\)). Thus \(b_2>0\), proving strictness at both ends.

To count triples, each ratio of multiplicity \(m\ge r\) contributes \(r\) copies plus one at every level \(r<j\le m\). The count is therefore
\[
 r B_r(X)+\sum_{j>r} B_j(X).
\]
For \(J=\lfloor\sqrt X\rfloor\) we have \(B_J(X)=O(1)\) by (1). Also \(M_X(z)=N_d(X/H)\le K_d\sqrt X/(d\sqrt w)\ll\sqrt X\) for represented ratios, so the sum over \(j>J\) costs \(O(\sqrt X)\). For \(1\le j\le J\), replacing \(B_j(X)\) by \(C\sqrt X/j\) costs in total
\[
 \ll_\varepsilon \sqrt X\sum_{j\le J} j^{-4/3}
 + X^{1/2-\delta+\varepsilon}\sum_{j\le J}j^{-1+2\delta-2\varepsilon}
 \ll_\varepsilon \sqrt X\qquad(0<\varepsilon<\delta).
\]
In particular summing all levels gives \(A(X)=(C/2)\sqrt X\log X+O(\sqrt X)\), also furnishing a comparison proof of (5). For \(r=\lceil X^{t/2}\rceil\), \(0<t<1\), we have \(r B_r(X)\ll\sqrt X\) and the harmonic tail gives \((1-t)(C/2)\sqrt X\log X+O(\sqrt X)\) triples in total. Division by \(A(X)\) gives limiting survival probability \(1-t\), as required.

## Finite verification

Run [verify_squarefull_ratios.py](verify_squarefull_ratios.py) from the repository root with

~~~sh
python3 research/arithmetic/verify_squarefull_ratios.py
~~~

The internal run used Python 3.12.3, the standard library and the [existing primitive conic enumerator](verify_squarefull_triple_inversion.py). Direct addition through \(10^6\) gave 30,105 ordered triples, 8,661 with primitive roots, 1,910 with primitive entries, 17,105 with square gcd, 4,279 ratios and 2,096 singletons. For every ratio the least gcd and the full list of multipliers, root gcds and cube factors agreed. At height 30,000, (3) matched the direct counts for all 11,233 choices of pairwise coprime squarefree \(y_i\le19\) and \(d\mid W\).

For all three indices of each least representative the radical cancellation and bound agreed. At the full cutoff 126 representatives satisfy \(W^{11}>X^5\), including 76 with \(d>1\), all in the median case. At their own heights \(H\), 260 use the median and six the complement. Integer powers test the bounds for \(G_4(B)\) on this whole range, including the sharper \(G_4(W/y_0)\le X^{25/11}W^{-5}\) below the median threshold. For the [three-factor reduction](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#a-remaining-family-in-dimension-three) at \(\eta=1/240\), testing also at the 84 intermediate cutoffs \(X'=W^2\) with \(H\le X'\le10^6\) gives 78 median cases and six cases with an interval divisor. No remaining exceptional family was encountered at these test heights. Among 4,941 primitive-root triples with \(R^7>X\), 1,257 have \(f>1\) and 373 have \(b^7>X\). The lcm divisibility, square-gcd criterion and both gcd cutoffs passed, including endpoint thresholds and 2,756 occurrences of \((W,b)>1\). These checks concern finite identities only.
