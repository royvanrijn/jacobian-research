# A second term for square-full triples

The [Lean project](formal/square-full/README.md) proves the real-height large-cube bound for any positive cutoff using the pointwise theorem. It checks the fixed-conic decompositions, common-square sum and finite gcd inequalities. The formal transfers for primitive counts and the leading unrestricted term take the truncated estimates as inputs. The analytic estimates and limiting statements below use written proofs.

Let \(a_1+a_2=a_3\le X\) be an ordered triple of positive square-full integers. Write \(a_i=x_i^2y_i^3\) uniquely with \(x_i>0\) and \(y_i\) squarefree. Let \(A(X)\) count all such triples, \(P(X)\) those with \(\gcd(\mathbf a)=1\), and \(Q(X)\) those with \(\gcd(\mathbf x)=1\).

## Theorem on square-full triples

The [standalone paper](../../results/square-full-sums-and-triples/paper.pdf#page=2) separates the unconditional estimates from the large-cube tail. Write \(R=\max y_i\) and use subscripts \(\le V\) and \(>V\) for the corresponding restrictions. Unconditionally, for \(0<v<1/6\) and \(\beta=\min(v/2,1/2-3v)\),
\[
 P_{\le X^v}(X)=c_{\rm BVV}\sqrt X+O_\varepsilon(X^{1/2-\beta+\varepsilon}),\qquad
 Q_{\le X^v}(X)=C\sqrt X+O_\varepsilon(X^{1/2-\beta+\varepsilon}).
\]
In particular \(Q(X)\ge(C-o(1))\sqrt X\) and \(A(X)\ge(C/2)\sqrt X\log X-O(\sqrt X)\).

The tail hypothesis \(\mathrm T(v,\sigma)\) is \(Q_{>X^v}(X)\ll_\varepsilon X^{1/2-\sigma+\varepsilon}\) for fixed \(0<v<1/6,\ \sigma>0\) and every \(\varepsilon>0\). The [pointwise bound](ERDOS_943_TRUNCATED_VOJTA.md#proof-of-the-pointwise-bound) gives \(\mathrm T(1/7,1/14)\) by fixing one large-cube entry. Thus Theorem 1.2 takes \(\delta=1/14,\ \kappa=1/16\). More generally a tail \(\mathrm T(v,\sigma)\) suffices for \(\delta=\min(1/14,1/2-3v,\sigma)\) and \(\kappa=\delta/(1+2\delta)\). [Theorem 5.4](../../results/square-full-sums-and-triples/paper.pdf#page=11) gives the alternative savings \(1/22,1/24\) from four factors alone. With the full pointwise bound, for every \(\varepsilon>0\),
\[
\begin{aligned}
 P(X)&=c_{\rm BVV}\sqrt X+O_\varepsilon(X^{3/7+\varepsilon}),\\
 Q(X)&=C\sqrt X+O_\varepsilon(X^{3/7+\varepsilon}),\\
 A(X)&=\tfrac12 C\sqrt X\log X+D\sqrt X
       +O_\varepsilon(X^{7/16+\varepsilon}),\\
 D&=C\gamma+\tfrac12\int_1^\infty (Q(t)-C\sqrt t)t^{-3/2}\,dt .
\end{aligned}
\]
Here \(\gamma\) is Euler's constant. The integral is absolutely convergent. Whether \(D\ne0\) is left open. The positive constants \(c_{\rm BVV}\) and \(C\) sum the fixed-vector coefficients \(p_{\mathbf y}\) and \(q_{\mathbf y}\) defined below. The first is the ordered conic series in Browning and Van Valckenborgh (2–2), numbered (3) in the preprint. For a uniform draw among the \(A(X)\) triples the logarithmic gcd is asymptotically uniform and independent of the cube factors. For any admissible \(\mathrm T(v,\sigma)\), uniformly for \(0\le t\le1\) and sets \(S\) of cube-factor vectors,
\[
 \Pr\!\left(\frac{\log\gcd(\mathbf a)}{\log X}\le t,\ \mathbf y\in S\right)
 =\frac{t}{C}\sum_{\mathbf y\in S} q_{\mathbf y}+O(1/\log X).
\]

The lcm of the cube factors keeps the small conics few enough for a uniform error while giving a summable tail even at primes shared by all three factors. The resulting power saving for \(Q\) makes the second term accessible by splitting off the common square. Only \(P\) needs the extra coprimality inversion.

The [three-factor argument](#a-remaining-family-in-dimension-three)
now gives a separate power saving. The only new arithmetic input
beyond that reduction is a quadratic class-group mean. The
[comparison with Chey Loveday's telescope](ERDOS_943_RADICAL_AMPLIFICATION.md#which-inequality-is-needed)
explains why the rational five-term height inequality also suffices.

## Uniform conic estimate

For positive integers \(d_i\), put \(\Delta=4d_1d_2d_3\) and let \(F_{\mathbf d}(U)\) count positive primitive vectors \(\mathbf z\) with \(d_1z_1^2+d_2z_2^2=d_3z_3^2\le U\). For every \(\varepsilon>0\), uniformly for all coefficients and \(U>0\),
\[
 F_{\mathbf d}(U)=f_{\mathbf d}\sqrt U+
 O_\varepsilon(\Delta^\varepsilon U^{1/4}\log(2+U)),\qquad
 f_{\mathbf d}=\lim_{U\to\infty}F_{\mathbf d}(U)/\sqrt U. \tag{1}
\]
[Sofos, Theorem 1.1 and §§2–3](sources/sofos-uniform-conics-1305.0374v4.pdf#page=3) gives a uniform estimate with polynomial dependence on coefficient size and the parametrization by lines. Compare [Heath-Brown, Theorem 1](https://arxiv.org/pdf/2203.13889v1#page=3) on partitioning primitive zeros of primitive isotropic ternary forms among lattices in three variables. We [prove (1) directly](#verification-of-the-projective-error) using lattices in the two parameters and the diagonal height. Neither a small zero nor a restriction on common coefficient factors is needed. We use both signs of the primitive parameter pair and divide by eight off the coordinate lines.

## Primitive entries and primitive roots

Subscripts \(\mathbf y\) restrict the counts to this fixed vector. Put \(R=\max_i y_i\) and \(W=y_1y_2y_3\). Always \(Q_{\mathbf y}(X)=F_{(y_i^3)}(X)\), allowing overlaps, and \(q_{\mathbf y}=f_{(y_i^3)}\).

For \(P\) the entries must be pairwise coprime by the equation. Set \(p_{\mathbf y}=0\) if the \(y_i\) are not pairwise coprime. Otherwise \(W\) is squarefree and the exact condition is \(\gcd(x_1y_1,x_2y_2,x_3y_3)=1\). Retain primitivity of the roots only outside \(W\) initially. At \(p\mid y_i\) exclude the event that \(p\) divides both other roots. Selecting these events by \(k_i\mid y_i\), put \(k=k_1k_2k_3\) and substitute \(x_i=(k/k_i)v_i\). Dividing by \(k^2\) gives coefficients \(d_i=y_i^3/k_i^2\). Outside \(W\) all the multipliers are units, so \(L=\gcd(\mathbf v)\) has prime support in \(W\). Conversely, any such \(L\) times a primitive vector gives an admissible \(\mathbf v\) for the selected events, with further events allowed. Inclusion-exclusion gives
\[
 P_{\mathbf y}(X)=\sum_{k_i\mid y_i}\mu(k)
 \sum_{L\mid W^\infty} F_{(y_i^3/k_i^2)}\!\left(\frac{X}{(kL)^2}\right). \tag{2}
\]
The inner sum includes \(1\). Inserting (1) for every argument gives the coefficient \(p_{\mathbf y}=\sum_{k_i\mid y_i}\mu(k) f_{(y_i^3/k_i^2)} k^{-1}\prod_{p\mid W}(1-p^{-1})^{-1}\). Since \(\Delta\le4W^3\), the determinant factor is absorbed by reducing the exponent allowance. The errors are absolutely summable since
\(\tau(W)\prod_{p\mid W}(1-p^{-1/2})^{-1}\ll_\varepsilon W^\varepsilon\)
by absorbing the bounded small primes separately. Thus for \(X\ge2\),
\[
 |P_{\mathbf y}(X)-p_{\mathbf y}\sqrt X|+
 |Q_{\mathbf y}(X)-q_{\mathbf y}\sqrt X|
 \ll_\varepsilon X^{1/4}\log(2X)W^\varepsilon. \tag{3}
\]

**Effect on the lower bound.** In the [published article](https://doi.org/10.1080/10586458.2011.605733), p. 209, right column, the Möbius inversion immediately before the application of (3–1) counts projective points with height evaluated on primitive coordinates as on p. 206. Thus restricting to nonzero coordinates and dividing by four for signs gives only the \(L=1\) sum \(J_{\mathbf y}\). The same display precedes the application of (15) on p. 7 in both the [arXiv version](sources/browning-van-valckenborgh-squareful-1106.4472v1.pdf#page=7) and the [July 2011 KU Leuven manuscript](sources/browning-van-valckenborgh-squareful-leuven-2011.pdf#page=7). Grouping (2) by \(L\) gives \(P_{\mathbf y}(X)=\sum_{L\mid W^\infty}J_{\mathbf y}(X/L^2)\). Inverting over the primes of \(W\) gives
\[
 J_{\mathbf y}(X)=\sum_{s\mid W}\mu(s)P_{\mathbf y}(X/s^2),\qquad
 \lim_{X\to\infty} J_{\mathbf y}(X)/\sqrt X
 =p_{\mathbf y}\prod_{p\mid W}(1-p^{-1}).
\]
Thus the per-conic step changes the leading coefficient if \(W>1\) and \(p_{\mathbf y}>0\). Their Theorem 1.2 on p. 205 still follows with the series (2–2) on p. 206 (Theorem 1 and (3) in the preprint). The fixed-conic identification in [§4.2](../../results/square-full-sums-and-triples/paper.pdf#page=6) and positivity give \(\liminf P(X)/\sqrt X\ge\sum_{R\le T}p_{\mathbf y}\) for each fixed \(T\). Let \(T\to\infty\). No uniform conic error or tail assumption is needed for this lower bound.

**Finite check.** At \(X=3125\) and \(\mathbf y=(1,1,5)\) the two conics have no rational points on the axes. Their positive primitive counts give \(J_{\mathbf y}=6-4=2\). The \(L=5\) terms supply \(4-2=2\), giving the direct count four. For instance, the negative \(k=5\) term includes \((2,11,5)\), whose inverse image \((10,55,5)\) is divisible by five. The positive \(L=5\) term restores that cancellation.

With \(\mathbf y=(1,1,5)\) and \(X=30000\), the \(L=1\) terms give \(14-8=6\), the \(L=5\) terms give \(4-2=2\), and larger powers give zero. The direct count is eight. In particular one cannot use only primitive transformed roots in the Möbius step of [Browning and Van Valckenborgh, §3](sources/browning-van-valckenborgh-squareful-1106.4472v1.pdf#page=7). Running [the integer check](verify_squarefull_triple_inversion.py) with `python3 research/arithmetic/verify_squarefull_triple_inversion.py` from the repository root (Python 3.12.3, standard library) compared (2) to direct addition of square-full entries for all 1,075 ordered pairwise coprime vectors with squarefree coordinates through 19 at this height. All agreed. Keeping only \(L=1\) failed in 25 cases. The check tests the identity on this finite domain only.

## Fixed conics and the uniform majorant

For pairwise coprime \(y_i\) the limit defining \(p_{\mathbf y}\) uses the local restrictions in Browning and Van Valckenborgh (2–1)–(2–8) on pp. 206–207, [preprint (2)–(9)](sources/browning-van-valckenborgh-squareful-1106.4472v1.pdf#page=3) and [Shute, (4.5)–(4.7)](sources/shute-campana-leading-constant-2104.14946v2.pdf#page=17). To check the coefficient independently of the Möbius step there, fix a soluble conic and parametrize it by integral binary quadratics \(\mathbf F\) giving an isomorphism from \(\mathbf P^1\). For coprime parameter pairs the content of \(\mathbf F\) divides a fixed integer by the adjugate identity for the invertible matrix on \((s^2,st,t^2)\). Thus its valuation and the extra tests after division are determined by finitely many residue classes at finitely many primes.

Write \(H_\infty=\|\mathbf F\|\) in the weighted norm and \(H_p=\max_i|F_i|_p\). On primitive \(p\)-adic pairs let \(I_p\) indicate the additional condition \(\min_i v_p(x_i y_i)=0\) after making the image primitive. Ordinary lattice counting on each class gives the projective coefficient
\[
 \operatorname{area}\{t>0:H_\infty(s,t)\le1\}
 \prod_p\int_{\mathbf Z_p^2\setminus p\mathbf Z_p^2} I_p H_p^{-1}\,ds\,dt.
\]
Indeed the real area scales by the content \(\prod_p H_p^{-1}\) and by the height bound \(\sqrt X\). The region is bounded with piecewise algebraic boundary. Primitivity elsewhere contributes \(1-p^{-2}\) with the Möbius tail beyond \(m>M\) bounded by \(O_{\mathbf y}(\sqrt X/M)\) by counting nonzero multiples in a box of radius \(O_{\mathbf y}(X^{1/4})\).

For clarity, set \(s=rt\). The real area becomes \(\tfrac12\int_{\mathbf R}H_\infty(r,1)^{-1}\,dr\). Each finite factor becomes \((1-1/p)\int_{\mathbf Q_p} I_p(r)H_p(r,1)^{-1}\,dr\), with Haar mass one on \(\mathbf Z_p\). Indeed primitivity fixes \(|t|_p=1/\max(1,|r|_p)\), and the Jacobian and shell volume cancel the quadratic scaling. These are precisely the factors of the restricted Peyre constant in (2–3) through (2–7) of the journal version. On \(\mathbf P^1\) the pulled-back anticanonical bundle is \(\mathcal O(2)\), so in the chart \(r\) its local measure is \(|dr|_v/H_v(r,1)\) by the metric in the frame \(\partial/\partial r\) (a rational scalar in the bundle identification cancels by the product formula). The factor \(1/2\) is the Picard volume and \(1-1/p\) the convergence factor. An insoluble conic has an empty local factor by Hasse–Minkowski. Dividing by four for signs gives exactly the individual summand in (2–2) of Browning and Van Valckenborgh.

Repeated primes in the \(y_i\) are allowed for \(Q\). Let \(h_0\) be the product of primes in all three \(y_i\), \(h_i\) the product of primes occurring exactly in the other two components, and \(b_i\) the product of primes occurring only in \(y_i\). The seven factors are pairwise coprime. With \(h=h_0h_1h_2h_3\), one has \(y_i=(h/h_i)b_i\). For each prime \(p\mid h_i\), the other two terms are divisible by \(p^3\), so \(p^3\mid x_i^2\) and \(p^2\mid x_i\). Substitute \(x_i=h_i^2u_i\) and divide by \(h^3\). The new conic has coefficients \((D_1,D_2,-D_3)\), where \(D_i=h_i b_i^3\) are pairwise coprime, and \(\gcd(\mathbf x)=1\) implies \(\gcd(\mathbf u)=1\). All the new variables satisfy \(0<u_i\le Z_i=\sqrt{X/(h^3D_i)}\).

Writing \(D_0=D_1D_2D_3\), the degree-two box bound for primitive solutions has terms \(2^{\omega(D_0)}\) and \(2^{\omega(D_0)}(Z_1Z_2Z_3/D_0)^{1/3}\). Consequently
\[
 P_{\mathbf y}(X)\le Q_{\mathbf y}(X)
 \ll 2^{\omega(D_0)}\left(1+\frac{\sqrt X}{h^{3/2}\sqrt{D_0}}\right).
\]
If any \(Z_i<1\) the positive count is zero. The factor \(2^{\omega(D_0)}\) is from [Browning and Van Valckenborgh, arXiv Lemma 3](sources/browning-van-valckenborgh-squareful-1106.4472v1.pdf#page=8) for degree two. Published Lemma 4.1 on p. 210 gives \(D_0^\rho\) for any \(\rho>0\). This suffices for the asymptotics since \(D_0\le L_0^3\) for the lcm \(L_0\) below. For a moment of order \(\alpha<1/2\), choose \(3\rho<1/2-\alpha\) and \(9\rho<\varepsilon\), using \(D_0\le V^9\) on \(R\le V\).

By taking limits, \(0\le p_{\mathbf y}\le q_{\mathbf y}\ll M_{\mathbf y}\), where
\[
 M_{\mathbf y}=\frac{2^{\omega(D_0)}}{h_0^{3/2}(h_1h_2h_3)^2(b_1b_2b_3)^{3/2}},
 \qquad L_0=\operatorname{lcm}(y_1,y_2,y_3)=h b_1b_2b_3 .
\]
For \(0<\alpha<1/2\), \(\sum_{\mathbf y}M_{\mathbf y} L_0^\alpha<\infty\). Bound \(2^{\omega(D_0)}\ll_\eta D_0^\eta\) with \(3\eta<1/2-\alpha\) and drop coprimality to get seven convergent series. The product \(W=h_0^3(h_1h_2h_3)^2b_1b_2b_3\) charges the shared primes three times. Both leading series converge and are positive from the primitive Pythagorean triples at \((1,1,1)\).

## Summing the conics

Take \(V=X^v\) with \(0<v<1/6\). For each squarefree \(L_0\le V\) there are \(7^{\omega(L_0)}\) vectors, since each prime chooses a nonempty subset of the coordinates. Here \(R\le L_0\) and \(W\le L_0^3\), so summing (3) costs \(O_\varepsilon(X^{1/4+\varepsilon}V)\), using smaller exponent allowances in (3).

For \(L_0>V\) the moment bounds the main terms of both counts by \(O_\varepsilon(\sqrt X V^{-1/2+\varepsilon})\) in total. This includes all omitted main terms for \(R>V\). On the part with \(R\le V\) the box bound gives
\[
 \sum_{L_0>V,\ R\le V}Q_{\mathbf y}(X)\ll_\varepsilon V^{3+\varepsilon}+\sqrt X\,V^{-1/2+\varepsilon}.
\]
Indeed \(D_0\le W^3\le V^9\) here. Since \(X^{1/4}V\le\sqrt X\,V^{-1/2}\), the sum of absolute errors on \(R\le V\) plus the omitted main terms is \(O_\varepsilon(X^{1/2-\beta+\varepsilon})\) with \(\beta=\min(v/2,1/2-3v)\). Its maximum is \(1/14\) at \(v=1/7\), where \(Q(t)\ge C\sqrt t-O(t^{1/2-b})\) for any fixed \(0<b<1/14\). The common-square identity sums these errors to \(O(\sqrt X)\), giving the unconditional lower bound for \(A\).

The missing actual counts are at most \(2Q_{>V}(X)\). Under \(\mathrm T(v,\sigma)\), first replace \(v\) by \(\max(v,1/7)\). This can only shrink the tail, and the resulting \(\min(\beta,\sigma)\) equals \(\delta=\min(1/14,1/2-3v,\sigma)\) for the original \(v\). This proves the claimed saving for the sum of absolute errors over all vectors.

Fixing an entry \(N=x^2y^3\le X\) with squarefree \(y>V\) leaves a sum or a difference. Thus an upper bound \(O_\varepsilon(X^{1/2-\sigma+\varepsilon})\) for the sum of \(R_+(N;X)+2R_-(N;X)\) over just these targets suffices. There are \(O(\sqrt X V^{-1/2})\) targets. A uniform exponent \(\theta+\varepsilon\) suffices when \(2\theta<v<1/6\), possible precisely for \(\theta<1/12\) in this argument. Taking \(v=(1+2\theta)/7\) gives \(\sigma=(1-12\theta)/14\). For \(\theta=2/m\) this gives \((m-24)/(14m)\). The [radical estimate](ERDOS_943_TRUNCATED_VOJTA.md#proof-of-the-pointwise-bound) instead gives \(O_{m,\varepsilon}(X^\varepsilon(X/V)^{1/2+1/m})\) since \(\operatorname{rad}(N)\le\sqrt{X/V}\). Balancing \(v/2-(1-v)/m=1/2-3v\) gives \(v=(m+2)/(7m+2)\) and \(\sigma=(m-10)/(14m+4)\). A saving of \(1/22\) is reached at \(m=66\) and \(m=28\) respectively. The direct argument below needs only four factors.

## Least representatives and their multipliers

The following identities are unconditional. Reduce a positive additive triple to \(gq\), where \(q=(u,v,w)\), \(u+v=w\), \(\gcd(q)=1\). Put \(d=\prod_{p:v_p(uvw)=1}p\) and \(L=\operatorname{rad}(uvw)\). At least two entries of \(q\) are units at each prime. Thus \(gq\) is square-full exactly when \(g\) is square-full and \(d^2\mid g\). The unique least representative \(\mathbf a=d^2q\) has height \(H=d^2w\). Its odd valuations are supported on disjoint sets of primes because \(q\) has pairwise coprime entries. Hence \(W=y_1y_2y_3=L_0\) is squarefree and \(d\mid W,\ d\mid L\).

Write \(e\) for the squarefree product of the primes of odd valuation in \(g/d^2\). The minimum odd exponent in this quotient is one on primes of \(d\) and three elsewhere. Setting \(f=(d,e)\), \(b=e/f\) gives the unique expression
\[
 gq=k^2h_d(e)\mathbf a,\qquad h_d(e)=e^3/(e,d)^2=fb^3,\quad f\mid d,\quad (b,d)=1 .
\]
Conversely all such choices work. Before multiplication by \(k^2\), the two reduced units get exponent three at \(p\mid e\), giving unit roots. At \(p\nmid e\) they stay units unless \(p\mid d\), in which case the three valuations are \(3,2,2\) in some order. Thus the root gcd is exactly \(k\), with no coprimality condition on \(k\).

The new cube factors are \(y'_i=y_i e/(y_i,e)^2\) by parity. Their lcm \(\ell'\) divides \(Wb\) because \(f\mid d\mid W\). A prime of \(e\) occurs in at least two of the new factors. Hence their product is squarefree precisely for \(e=1\), equivalently \(g\) square. With \(k=1\) this characterizes the least representatives. No estimate for the number or multiplicities of ratios enters these identities.

## The tail in dimension four

Assume \(\mathrm V_4\). Let \(\mathcal L_{>Z}(X)\) count least representatives with \(H\le X\), \(W>Z\). For \(X\ge1,\ Z>0,\ 0<\rho<1/2\) we claim
\[
 \mathcal L_{>Z}(X)\ll_\rho X^{5/11+\rho}+\sqrt X\max(1,Z)^{-1/2+\rho}.
\]
For \(Z<W\le X^{5/11+\rho/2}\) use the unconditional conic bound. Each squarefree \(W\) has \(3^{\omega(W)}\) ordered factorizations and \(D_0=W^3\). Since \(W\le X\), the additive terms cost \(O_\rho(X^{\rho/2})\) per product. The volume terms give the second term by \(L_0=W\) and the moment with \(\alpha=1/2-\rho\).

Order the cube factors \(y_-\le y_0\le y_+\), breaking ties by index. Let \(B_0\) be the radical of the entry with cube factor \(y_0\). Every prime of \(d\) occurs in one reduced entry and all three least entries. The other primes of \(L\) occur once in each triple's list of radicals, and no new primes occur. Thus \(W,B_0\mid L\) and \(\prod_i\operatorname{rad}(a_i)=d^2 L\). Apply \(\operatorname{rad}(a_i)\le x_i y_i\le\sqrt{H/y_i}\) to all three entries and to the two outside the median to obtain
\[
 \frac Lw\le\sqrt{\frac H W},\qquad B_0\le\sqrt{X/y_0},
 \qquad \frac L{B_0 w}\le\sqrt{\frac{y_0}W}.
\]
Write \(G_m(B)=B(L/(Bw))^m\) for \(B\mid L\). Under \(\mathrm V_m\), if \(G_m(B)\le X^{-c}\) for fixed \(0<c<m\), the [shared radical divisor estimate](ERDOS_943_TRUNCATED_VOJTA.md#the-shared-radical-divisor-estimate) with \(\delta=c/m\) applies since \(w\le X\).

For \(W>X^{5/11+\rho/2}\) use two choices.

- If \(y_0\ge X^{1/11}\), take \(B=B_0\le X^{5/11}\). As \(y_0^2\le W\),
  \[
   G_4(B)\le X^{1/2}y_0^{3/2}W^{-2}\le X^{1/2}W^{-5/4}<X^{-3/44}.
  \]
- If \(y_0<X^{1/11}\), take \(B=W/y_0=y_-y_+\). Since \(y_+\le X^{1/3}\),
  \[
   X^{4/11+\rho/2}< B\le X^{14/33}<X^{5/11},\qquad
   G_4(B)\le X^2 W^{-2}B^{-3}< X^{-5\rho/2}.
  \]

Thus the large range contributes \(O_\rho(X^{5/11})\), since each \(B\) allows boundedly many reduced triples and each determines its least representative. The slack is essential in the second test. For a target cost \(X^s\), the median threshold \(X^{1-2s}\) makes \(B_0\le X^s\) above the threshold. Below it the complementary test at \(W=X^s\) gives only \(X^{5-11s}\).

For \(V=X^{1/7}\), a primitive-root multiple has \(k=1\) and \(Hfb^3\le X\). If its maximum cube factor exceeds \(V\), then \(Wb>V\). For each \(b\) and least representative, \(f\mid d\) leaves at most \(\tau(d)\ll_\rho X^\rho\) choices. Drop \(f\) from the height restriction to get
\[
 \begin{aligned}
 Q_{>V}(X)&\ll_\rho X^\rho\sum_{b\le X^{1/3}}\mathcal L_{>V/b}(X/b^3)\\
 &\ll_\rho X^\rho\left(X^{5/11+\rho}\sum_b b^{-15/11}
       +\sqrt X\, V^{-1/2+\rho}\sum_b b^{-1-\rho}\right).
 \end{aligned}
\]
For \(0<\rho<1/2\), \(\max(1,V/b)^{-1/2+\rho}\le(V/b)^{-1/2+\rho}\) even when \(b>V\). Both series converge. The exponents after the outer factor are \(5/11+2\rho\) and \(3/7+8\rho/7\). Take \(0<\rho<\min(1/2,\varepsilon/3)\) to obtain \(\mathrm T(1/7,1/22)\). Thus \(\delta=1/22\) and \(\kappa=1/24\). No estimate of the number of representations of an individual target enters this argument.

## A remaining family in dimension three

**Reduction (Corollary 5.5).** Assume \(\mathrm V_3\) and fix \(0<\eta<1/200\). Write \(E_\eta(X)\) for the number of least representatives of height at most \(X\) satisfying all four restrictions.

1. \(X^{1/2-\eta}<W<X^{1/2+\eta}\).
2. \(y_-\le X^{7\eta}\) and \(X^{1/4-3\eta}\le y_0\le y_+\le X^{1/4+4\eta}\).
3. \(L\) has no divisor in \([X^{3/8+\eta},X^{1/2-\eta}]\).
4. \(W\) is a product of an integer \(<X^{2\eta}\) and at most four primes, each \(>X^{1/8-3\eta}\).

For \(0<\rho<1/2\) the same conic argument on \(Z<W\le X^{1/2-\eta}\) gives the first two terms of
\[
 \mathcal L_{>Z}(X)\ll_{\eta,\rho}
 X^{1/2-\eta+\rho}+\sqrt X\max(1,Z)^{-1/2+\rho}+E_\eta(X).
\]
Above this range \(W\le X^{1/3}y_0^2\) gives \(B_0\le X^{11/24+\eta/4}\le X^{1/2-\eta}\). Since
\[
 G_3(B_0)\le X^{1/2}y_0 W^{-3/2}\le X^{1/2}/W,
\]
we have \(G_3(B_0)\le X^{-\eta}\) if \(W\ge X^{1/2+\eta}\), or if \(y_0<X^{1/4-3\eta}\) by the first inequality. Otherwise \(y_-\le W/y_0^2\) and \(y_+\le W/y_0\) give the remaining size restrictions. A divisor in the interval of condition 3 gives
\[
 G_3(B)\le X^{3/2}W^{-3/2}B^{-2}\le X^{-\eta/2}.
\]
Both tests together therefore discard at most \(O_\eta(X^{1/2-\eta})\) representatives.

Now \(W\mid L\). A divisor \(g\mid W\) in \([X^{2\eta},X^{1/8-3\eta}]\) would put \(W/g\) in the excluded interval. The first partial product of primes of \(W\) below \(X^{2\eta}\) reaching \(X^{2\eta}\) would be below \(X^{4\eta}\le X^{1/8-3\eta}\), which is impossible. The other primes exceed \(X^{1/8-3\eta}\) and five would exceed the upper bound on \(W\). This proves the estimate.

The full pointwise bound gives \(E_\eta(X)\ll_{\eta,\varepsilon} X^{3/8+3\eta/2+\varepsilon}\) by taking the cutoff \(\tfrac12 X^{1/4-3\eta}\) below the lower bound for \(y_+\).

**Resolution by quadratic norm spacing.** For the same range of \(\eta\),
without any product height inequality,
\[
                 E_\eta(X)\ll_\varepsilon X^{3/8+17\eta/2+\varepsilon}.
                 \tag{4}
\]
Only the first two size conditions are needed. Thus under \(\mathrm V_3\)
the preceding reduction gives \(\mathrm T(1/7,\eta)\), since
\(3/8+17\eta/2<1/2-\eta\). The multiplier sum converges because
\(3(1/2-\eta)>1\), just as for four factors. The transfer gives
savings \(\eta\) for \(P,Q\) and \(\eta/(1+2\eta)\) for \(A\), up to
epsilon. These are sufficient savings. The stronger rates with more
factors above remain useful.

Why is a separate argument needed? At the level of sizes take cube
factors \(1,p,q\) with primes of exponent \(1/4\) on the \(X\) scale
and three further prime roots of exponents \(1/2,1/8,1/8\).
Then \(L/w\) has exponent \(1/4\), and a strict saving in \(G_3(B)\)
at cost below \(X^{1/2}\) requires a divisor exponent strictly between
\(3/8\) and \(1/2\). All subset sums are multiples of \(1/8\).
This is a limitation of that test, without asserting an additive
solution. The norm calculation instead retains divisibility **after
taking a cube root** in a quadratic field.

### Spacing for two square terms and a varying cube

Write each reduced entry as
\[
 q_i=d_i b_i^3 r_i^2,\qquad y_i=d_i b_i,\qquad
 x_i=(d/d_i)r_i,\qquad d=d_1d_2d_3 .
\]
Here \(d_i\) collects exactly the valuation-one primes of \(q_i\),
and \(b_i\) the odd valuations at least three. In particular
\(d_i b_i\) is squarefree, the \(y_i\) are pairwise coprime,
and \((d_i,r_i)=1\). Permute the terms so that \(y_1=y_-\)
and \(d_3\le d_2\), allowing either order for the two large factors.
Use signs \(\sigma,\tau\in\{1,-1\}\) such that
\(q_1+\sigma q_2=\tau q_3\).

Fix \(s=y_1,t=y_2,d_1\mid s,d_2\mid t,d_3,r_3\), and the signs,
with \(st>1\). Put \(D=-\sigma st\), \(K=\mathbb Q(\sqrt D)\) and
\(h_3(K)=|\mathrm{Cl}(K)[3]|\). For \(y_3\le U\) the number of
possibilities at height \(H\le X\) is
\[
 \ll_\varepsilon X^\varepsilon h_3(K)
       \left(1+\frac{U}{d_3 b_1 b_2\sqrt{st}}\right).
                                                         \tag{5}
\]
The term 1 counts a possible isolated direction. In applying this
estimate it matters which root is fixed.

Fix also \(e=(2,b_3)\) and write \(b=b_3/e\). Set
\[
 \alpha=d_1 b_1^2 r_1 + b_2 r_2\sqrt D,\qquad
 M=s e^3 d_3 r_3^2,\qquad N_{K/\mathbb Q}\alpha=\tau M b^3 .
\]
We can write \((\alpha)=\mathfrak f\mathfrak a^3\) with integral
ideals of norms \(M,b\) respectively, with \(X^{o(1)}\)
choices for \(\mathfrak f\). Indeed each \(p\mid b\) is odd and prime to \(st\).
The rational and irrational coefficients of \(\alpha\) are units at
\(p\) by pairwise coprimality of the \(q_i\). Hence \(p\) splits,
and only one prime above it occurs, to exponent at least three. Put
that prime once in \(\mathfrak a\), including when \(p\mid r_3\).
The residual ideal has norm \(M\), so there are at most \(\tau_{\rm div}(M)\)
possibilities by quadratic prime factorization, with \(\tau_{\rm div}\)
the divisor function.

For fixed \(\mathfrak f\), the class of \(\mathfrak a\) has at most
\(h_3(K)\) choices by cubing. Within one class choose a reference
solution. The ratio of any \(\alpha\) to the reference has principal
ideal the cube of a principal fractional ideal. Partition by the
resulting unit modulo cubes. This costs a bounded factor by the
quadratic unit theorem. Within each part, every two solutions satisfy
\(\alpha/\alpha'=\xi^3\) for some \(\xi\in K^\times\). Thus
\(\gamma=b'\xi\) satisfies
\[
 \gamma^3=\frac{\alpha\overline{\alpha'}}{\tau M},\qquad
 (\gamma)=\mathfrak a\overline{\mathfrak a'},\qquad N\gamma=bb'.
\]
In particular \(\gamma=(l+j\sqrt D)/2\) is integral with \(l,j\in\mathbb Z\).
The coefficient of \(\sqrt D\) in the displayed cube is
\[
 \frac{j(3l^2+D j^2)}8
 = \frac{b_1 b_2(r_2r_1'-r_1r_2')}{\tau e^3 d_3 r_3^2}.
\]
At every \(p\mid b_1 b_2\) outside \(2,3\), the denominator on the
right is a unit, \(p\mid D\) and \(p\nmid bb'\), hence \(p\nmid l\).
So \(b_1b_2/(b_1b_2,6)\mid j\). If \(j=0\) the ratio of the two
\(\alpha\)'s is rational. Its norm forces \(b/b'\) to be a square,
so \(b=b'\) by squarefreeness. Positivity of the rational coefficients
gives \(\alpha=\alpha'\), recovering the same solution.

For the archimedean count put \(z(\alpha)=\alpha/\bar\alpha\) in
one embedding. For different solutions in the same part,
\[
 |j|\sqrt{st}=|\gamma-\bar\gamma|,\qquad
 z(\alpha)/z(\alpha')=(\gamma/\bar\gamma)^3 .
\]
In the imaginary case a small angular separation of the **cubes**
alone would allow different cube roots. Instead choose
\(\xi_\alpha^3=\alpha/\alpha_*\) relative to a fixed member of the
part, so we may always take \(\xi=\xi_\alpha/\xi_{\alpha'}\).
On the unit circle the points \(\xi_\alpha/\bar\xi_\alpha\)
are separated in chord distance by at least
\(b_1 b_2\sqrt{st}/(6\sqrt{bb'})\), since \(|\gamma|=\sqrt{bb'}\).
In the real case the ratios \(\xi_\alpha/\bar\xi_\alpha\) are positive
and their logs lie in an interval of length \(O(\log(2X))\) by the
polynomial size of both embeddings of \(\alpha\) and its nonzero
integer norm. For log distance \(h\) we have
\(|\gamma-\bar\gamma|=2\sqrt{bb'}\sinh(h/2)\).
Within any unit interval the separation is therefore
\(\gg b_1 b_2\sqrt{st}/\sqrt{bb'}\). In both cases
\(\sqrt{bb'}\le U/d_3\). Packing proves (5).

For example let \(s=1,t=5,d_1=d_2=d_3=r_3=1\) and
\(\alpha=(a+5\sqrt D)^3\). With \(D=-5\) and \(a=22,24\)
the triples \((r_1,r_2,b_3)\) are \((2398,1327,609)\) and
\((4824,1603,701)\), satisfying \(r_1^2+125r_2^2=b_3^3\).
For \(D=5\) the corresponding triples are \((18898,1577,359)\)
and \((22824,1853,451)\), with a minus sign. In both fields
the comparison element \((22+5\sqrt D)(24-5\sqrt D)\) has
\(j=20\), divisible by 5. This illustrates the spacing step only.

### Checks on the cube-root comparison

The residual ideal, its cube-root class and the unit coset are
separate restrictions. At an odd prime of \(b\), one can take
\(\mathfrak a=(b,\alpha)\) globally. Indeed the selected prime
above each \(p\mid b\) occurs just once in this gcd of ideals.
This uses squarefreeness of \(b\), even if \(p\mid r_3\) and
\(\mathfrak f\) contains the same prime. In a fixed class, changing
a generator of the principal ideal \(\mathfrak a/\mathfrak a_*\)
changes the residual unit by a cube. After fixing the unit coset,
the cube roots can all be taken relative to the same member of
that coset. This avoids any choice of a principal branch over
\(\mathbb C\). In the real case \(N\xi=b/b'>0\), including when
both original norms are negative.

Three examples distinguish the hypotheses. In each let \(z=\sqrt D\)
and \(s=1,\ t=|D|\).

* For \(D=-23,\ d_2=23,\ d_1=d_3=1,\ r_3=2,\ b_3=6\),
  take \(\alpha=29+z,\ \alpha'=17+5z\). Both norms are \(864\).
  The residual ideals are equal since their norm is \(32\) and
  \(\alpha/\alpha'=(19-4z)/27\) is a unit at both primes above 2.
  If the classes agreed the quotient would be a cube, since the
  only units are \(\pm1\). This would give \(l^2+23j^2=36\)
  with \(j\ne0\), impossible.
* For \(D=2\), all \(d_i=1,\ b_3=r_3=1\), the two units
  \(17+12z,\ 3+2z\) have quotient \(3+2z\). A cube root would
  have norm one and integral trace \(l\) with \(l^3-3l=6\).
  No integer satisfies this equation. The ideals and classes alone
  do not justify taking a cube root.
* For \(D=-3\), all \(d_i=1,\ r_3=1\), take
  \(\alpha=28+45z,\ \alpha'=10+9z\), with \(b_3=19,7\).
  Then \(\alpha\overline{\alpha'}=((23+z)/2)^3\).
  Here \(b_2=3\) but \(j=1\). This both requires allowing half
  integers and precludes imposing the missing factor 3 on every
  comparison. At 2 one can strengthen the divisor to
  \(b_1b_2/(b_1b_2,3)\), since even \(b_1b_2\) gives even
  squarefree \(D\) and then \(j\) is even.

The [exact checks](SQUAREFULL_TWO_FACTOR_TAIL.md#exact-controls)
compare the ideal and unit partitions with direct cube-root solving.
The [two-factor reduction](SQUAREFULL_TWO_FACTOR_TAIL.md#the-three-choices-of-norm)
uses (5) in every orientation. It separates the cost of the
isolated directions from the cost of packing many directions.

### Summing the norm estimate

Put \(y_i\in[Y_i,2Y_i)\) and \(d_3\in[J,2J)\) in dyadic intervals.
For each fixed \(s,t\) the divisors \(d_1,d_2\) cost \(X^{o(1)}\).
There are at most \(J\) choices for \(d_3\) and
\[
 r_3\le\frac{\sqrt X}{Y_3^{3/2}d_1d_2}.
\]
The product \(J/(d_1d_2)\le1\) by orientation, and in the second
term of (5) all three \(d_i\) cancel up to a constant.
For either sign,
\[
 \sum_{s,t}h_3(\mathbb Q(\sqrt{-\sigma st}))
 \ll_\varepsilon X^\varepsilon Y_1 Y_2
\]
over these coprime squarefree parameters with \(st>1\).
Each radicand occurs with divisor multiplicity, gives a distinct field
for a fixed sign, and has absolute discriminant at most \(16 Y_1Y_2\).
Use [Davenport–Heilbronn, as stated by Bhargava, Shankar and Tsimerman,
Theorem 2, p. 440](sources/bst-2013-davenport-heilbronn.pdf#page=2).
Consequently the box count is
\[
 \ll_\varepsilon X^{1/2+\varepsilon}
 \left(\frac{Y_1Y_2}{Y_3^{3/2}}+
       \frac1{\sqrt{Y_1Y_2Y_3}}\right).                   \tag{6}
\]
For \(E_\eta\) we have \(st>1\) for \(X>1\),
\(Y_1Y_2Y_3\asymp W\) and \(Y_3\gg X^{1/4-3\eta}\).
The first exponent is at most \(1/2+1/2+\eta-(5/2)(1/4-3\eta)\),
the second at most \(1/4+\eta/2\). This proves (4) after absorbing
the dyadic choices. At the balanced sizes \(Y_i\asymp X^{1/6}\),
the first term still costs \(X^{7/12+\varepsilon}\). Thus the
spacing argument by itself does not give the full asymptotics.

The ideal-class partition also occurs in the
[fixed-trace argument for consecutive powerful numbers](ERDOS_365_CONSECUTIVE_POWERFUL_TARGET.md#fixed-fibers-from-a-trace-equation)
and the [fixed square–cube estimate](ABC_EXCEPTIONAL_SET_AND_POWERFUL_TRIPLES.md#a-uniform-fixed-coefficient-estimate).
Here both coefficients of \(\alpha\) move. A fixed trace or a fixed
right side for a binary cubic is unavailable. The divisibility of \(j\)
supplies the separation instead. [Heath-Brown, Theorems 1.1–1.2](sources/heath-brown-squarefull-2601.07817v1.pdf#page=3)
give a global exponent \(3/5-3/1555\) for the unrestricted and specified
coefficient counts. That global estimate does not give (4). These
comparisons establish no priority.

## Common squares and the gcd distribution

Put \(k=\gcd(\mathbf x)\). Dividing all entries by \(k^2\) preserves the squarefree cube factors and leaves a triple counted by \(Q\). Conversely multiplication by \(k^2\) restores the original triple with that root gcd. Thus \(A(X)=\sum_{k\le\sqrt X}Q(X/k^2)\).

Use the estimate with \(\delta=1/14\). Let \(E(t)=Q(t)-C\sqrt t\), \(K=\lfloor X^{1/16}\rfloor\), \(U=X/K^2\). The bound on \(E(t)\) with any \(0<\varepsilon<\delta\) proves absolute convergence in \(D\). Put \(q_n=Q(n)-Q(n-1)\) with \(Q(0)=0\). Counting the part with \(k>K\) by the height \(n\) after division gives exactly
\[
 A(X)=\sum_{k\le K}Q(X/k^2)
  +\sum_{n\le U}q_n\left(\left\lfloor\sqrt{X/n}\right\rfloor-K\right).
\]
The first sum is \(C\sqrt X(\log K+\gamma)\) up to
\(O_\varepsilon(\sqrt X/K+X^{1/2-\delta+\varepsilon}K^{2\delta})\)
by the harmonic sum estimate and \(\sum_{k\le K}k^{-1+2\delta}\ll K^{2\delta}\). Removing the floor in the second sum costs at most \(Q(U)\ll\sqrt X/K\). Partial summation gives
\[
 \sqrt X\sum_{n\le U}q_n n^{-1/2}-KQ(U)
 =\tfrac12\sqrt X\int_1^U Q(t)t^{-3/2}\,dt,
\]
because \(\sqrt{X/U}=K\), also for nonintegral \(U\). The main logarithms combine by \(\log K+\tfrac12\log U=\tfrac12\log X\). Extending the \(E\) integral costs \(O_\varepsilon(\sqrt X\, U^{-\delta+\varepsilon})\). Now \(U\asymp X^{7/8}\), so both errors give the stated saving \(1/16\). A little-oh estimate for \(E(t)/\sqrt t\) alone would not ensure convergence.

For the joint law assume any \(\mathrm T(v,\sigma)\) as above. Write \(\ell=L_0\) and \(g=\gcd(\mathbf a)\). At each prime some normalized root \(x_i/k\) is a unit, so \(k^2\mid g\mid k^2\ell^3\). For any set \(S\) of vectors and cutoffs \(0<K_{\mathbf y}\le\sqrt X\), summing the absolute conic error over vectors at each height \(X/k^2\) gives
\[
 \sum_{\mathbf y\in S}\sum_{k\le K_{\mathbf y}}Q_{\mathbf y}(X/k^2)
 =\sqrt X\sum_{\mathbf y\in S} q_{\mathbf y}\log^+ K_{\mathbf y}+O(\sqrt X).
\]
Indeed for fixed \(0<\varepsilon<\delta\) all errors are bounded by a constant times \(X^{1/2-\delta+\varepsilon}\sum_{k\le\sqrt X}k^{-1+2\delta-2\varepsilon}\ll\sqrt X\), even allowing any subset of vectors at each \(k\). The harmonic sum equals \(\log^+ u+O(1)\) with \(\log^+u=\max(0,\log u)\), including the empty sum when \(u<1\).

The count with \(g\le X^t\) and \(\mathbf y\in S\) is between these sums with cutoffs \(X^{t/2}\ell^{-3/2}\) and \(X^{t/2}\). For \(0\le t\le1\) their positive logarithms differ by at most \(\tfrac32\log\ell\). Since \(\sum q_{\mathbf y}(1+\log\ell)<\infty\), both have main term \(\tfrac12 t\sqrt X\log X\sum_{\mathbf y\in S}q_{\mathbf y}\) with uniform error \(O(\sqrt X)\). Divide by \(A(X)\) to obtain the stated law, including sets depending on \(X,t\). At \(t=0\) for all vectors the probability is \(P(X)/A(X)\sim 2c_{\rm BVV}/(C\log X)\), proving sharpness.

For \(B=\sum_{W\ {\rm squarefree}}q_{\mathbf y}\), the least representatives count distinct ratios \(a_1/a_3\) once each, so their count is \(B\sqrt X+O_\varepsilon(X^{1/2-\delta+\varepsilon})\) by the absolute error estimate. At \(t=1\) the same set of vectors gives square-gcd proportion \(B/C+O(1/\log X)\). The [finite test](verify_squarefull_ratios.py) checks the radical, multiplier and gcd identities by direct addition through \(10^6\). The [test results](SQUAREFULL_RATIO_MULTIPLICITIES.md#finite-verification) provide finite evidence only.

## Verification of the projective error

Write \(q(\mathbf z)=d_1z_1^2+d_2z_2^2-d_3z_3^2\), \(B=\sqrt U\). If the conic is insoluble over the rationals take \(f_{\mathbf d}=0\). Otherwise complete any primitive integral zero to the middle column of a unimodular matrix \(M\). Write \(q(M(s,y,t)^\top)=G(s,t)+yL(s,t)\), \(G=as^2+cst+ft^2,\ L=bs+et\). Taking the determinant of twice the symmetric matrix gives \(ae^2-cbe+fb^2=\Delta\). The parametrization
\[
 \mathbf F=M(sL,-G,tL)^\top=T(s^2,st,t^2)^\top,\qquad
 T=M\begin{pmatrix}b&e&0\\-a&-c&-f\\0&b&e\end{pmatrix}
\]
has \(|\det T|=\Delta\). It is an invertible linear image of the Veronese map onto \(q=0\). Thus \(\mathbf F\) never vanishes at a nonzero real pair, so neither does \(F_3\) since \(d_1,d_2>0\). Consequently \(\Phi=|F_3|\) is a positive definite integral quadratic form. For primitive pairs the adjugate gives \(h=\gcd(\mathbf F)\mid\Delta\), since the three monomials have gcd one. The bound is \(\sqrt{d_3}\Phi\le Bh\). Counting both signs of the primitive pairs and dividing by eight gives \(F_{\mathbf d}(U)+O(1)\), since there are four projective sign choices off the axes and at most six projective axis points.

For exact content \(\lambda\mid\Delta\) use the height test with \(\lambda\) in place of \(h\) and sum \(\mu(k)\) over \(n=k\lambda\mid\Delta\) such that \(n\mid\mathbf F\). The latter condition is \(n\mid L,G\) on primitive pairs. If none satisfy it, skip this term. Otherwise choose such a primitive pair as the second vector of an integral unimodular basis in the parameter plane. In these coordinates \(G\equiv sJ(s,t)\pmod n\) for an integral linear form \(J\). The identity
\[
 \mathbf 1_{n\mid sJ}=\sum_{d\mid n}\sum_{e\mid n/d}\mu(e)\mathbf 1_{de\mid s}\mathbf 1_{n/d\mid J}
\]
selects \(d=\gcd(s,n)\). Impose also \(n\mid L\) and sum \(\mu(j)\) over \(j\mid\gcd(s,t,n)\) for primitivity at primes of \(n\). This gives at most \(\tau(n)^3\) signed full-rank lattices, with primitivity outside \(n\) still required. Each contains \(n\mathbf Z^2\) and satisfies \(n\mid L,G\), hence \(n\mid\mathbf F\), on all its vectors.

In a lattice basis \(\Phi/n\) is integral by evaluation at the two basis vectors and their sum. Complete a shortest nonzero vector to a basis and shear the second vector to reduce the mixed coefficient. The resulting form \(A u^2+Duv+C v^2\) has \(|D|\le A\le C\) and \(A\ge1\), so it dominates \((u^2+v^2)/2\). The ellipse \(\mathcal E=\{\sqrt{d_3}\Phi/n\le1\}\) in these coordinates has bounded area and perimeter. The number of nonzero integer points in \(r\mathcal E\) is \(r^2\operatorname{area}(\mathcal E)+O(1+r)\) by counting unit squares meeting its four coordinate-monotone boundary arcs.

For \(B\ge1\), divide the ambient parameters by \(m\) with \((m,n)=1\) and weight by \(\mu(m)\). Membership in each lattice is unchanged since all congruence moduli divide \(n\). On the divided nonzero vector \(\sqrt{d_3}\Phi/n\) lies between one and \(B/(km^2)\). Thus \(m\le\sqrt B\). Take \(r=\sqrt{B/k}/m\) in the lattice bound and extend the area sum to infinity at cost \(O(\sqrt B)\). Each signed lattice contributes, before its sign,
\[
 \frac Bk\operatorname{area}(\mathcal E)\sum_{(m,n)=1}\frac{\mu(m)}{m^2}
       +O(\sqrt B\log(2B)).
\]
There are at most \(\tau(\Delta)^2\) pairs \(k,\lambda\). This gives the error \(O(\tau(\Delta)^5\sqrt B\log(2B))\) and \(0\le f_{\mathbf d}\ll\tau(\Delta)^5\) by the limit and the area bound. For \(0<U<1\) the count vanishes and \(\sqrt U\le U^{1/4}\). This proves (1).

**Finite test.** Run [the lattice checker](verify_squarefull_conic_lattices.py) with `python3 research/arithmetic/verify_squarefull_conic_lattices.py` from the repository root using Python 3.12.3, assertions enabled, standard library only. Eight choices of form and initial basis at \(U=1,125,3125,30000\) gave 32 exact comparisons, 4,848 signed lattice terms and 3,132 surviving parameter pairs. Every absolute primitive vector and its sign multiplicity agreed with direct enumeration, including axes, shared coefficient factors and a basis shear of \(10^6\). This checks finite identities only.

## Numerical comparisons

The [checker](verify_squarefull_constants.cpp) counts by direct addition and evaluates the finite comparisons in [§7](../../results/square-full-sums-and-triples/paper.pdf#page=14). Run at the repository root with GCC 13.3.0 and assertions enabled.

~~~sh
mkdir -p .scratch
g++ -std=c++17 -O3 -Wall -Wextra -Werror research/arithmetic/verify_squarefull_constants.cpp -o .scratch/verify_squarefull_constants
.scratch/verify_squarefull_constants
~~~

At \(X=10^9\) direct enumeration gave \((P,Q,A)=(72124,415986,2234891)\) with \(1122682\) square gcds. The 10056 primitive Pythagorean triples give \(0.317999\sqrt X\) to six decimals in the coefficient, close to \(1/\pi\) from the \(1/8\) normalization. On \((1,1,5)\) the direct count of 1502 agrees with a separate scan of the transformed conics in (2). The \(L=1\) sum gives 1198.

For the comparison series let \(W\) be the product on the least representative. At a fixed least type and \(d\mid W\) split by entry gcd \(d^2\). Put \(d_i=(d,y_i)\), substitute \(x_i=(d/d_i)v_i\), and require primitive reduced entries and \(p\nmid v_i\) for \(p\mid d_i\). [Appendix B](../../results/square-full-sums-and-triples/paper.pdf#page=17) gives the coefficient \(\pi\prod_p\lambda_p/(8W^{3/2})\) from the primitive congruence densities of this conic, including the unit tests. Sum over \(d=1\) for the primitive constant, all \(d\) for the least representative constant \(B\), and all \(d\) with weight \(\sum_e h_d(e)^{-1/2}\) over squarefree \(e\) for \(C\). This last formula follows from the elementary multiplier decomposition and fixed-vector limits alone. The primes appearing at least twice in a new vector determine \(e\), so its least type is recovered before summing over \(d\).

With \(W\le10^6\) the three partial sums are about \(2.661276,7.172014,19.499254\), giving a partial ratio \(0.367810\). These are floating-point comparisons. Neither the truncation errors for the full series nor the sign of \(D\) are established by this computation. In particular the observed square-gcd proportion \(0.502343\) still differs substantially from the partial ratio. The checker also compares data and series for the same restriction \(W\le30\). No asymptotic proof uses the numerical evidence.

### Finite heights and the apparent second term

Use the subscript \(T\) for the restriction \(W\le T\) on the least representative throughout this comparison. For fixed \(T\) we have unconditionally
\[
 Q_T(X)=C_T\sqrt X+O_T(X^{1/3}).
\]
Indeed the count for a fixed least type \((\mathbf y,d)\) is \(b_{\mathbf y,d}\sqrt U+O_T(U^{1/4}\log(2U))\) for \(U\ge1\). On primitive roots the entry gcd \(d^2\) is fixed by residue tests at primes of \(W\) since the gcd must be the square of a divisor of \(W\). The fixed parameter classes described above therefore suffice. For common parameter divisors \(m\ll_T U^{1/4}\) coprime to the modulus the lattice error after division is \(O_T(1+U^{1/4}/m)\). Sum over \(m\) and extend the area terms with cost \(O_T(U^{1/4})\). This uses only the fixed-conic parametrization and the unconditional lattice estimate.

There are \(O_T(V^{1/3})\) multipliers \(h=h_d(e)=fb^3\le V\), since \(f\mid d\). Substituting \(U=X/h\) on the range \(2^j\le U<2^{j+1}\) gives total error \(O_T((j+1)2^{-j/12}X^{1/3})\). The main terms with \(h>X\) cost \(O_T(\sqrt X\sum_{h>X}h^{-1/2})=O_T(X^{1/3})\) by dyadic summation. The implicit constant can depend on \(T\), so this gives no unrestricted rate.

At \(T=30\) record the sorted heights of least representatives for each ordered \((\mathbf y,d)\). For every type with positive coefficient the scan found a first height \(H_0\le10^9\). Sum \(b_{\mathbf y,d}/\sqrt h\) over \(H_0h\le X\) to measure the weight of the classes represented at height \(X\). The checker also sums the numbers of least heights at most \(X/h\), reproducing the direct count of \(Q_{30}\) at \(10^6,10^7,10^8,10^9\). At \(10^9\) the represented weight is \(6.946363787\), compared with \(Q_{30}/\sqrt X=7.018928249\) and \(C_{30}\simeq7.392969288\). Thus the missing weight of \(0.446606\) is partly offset by \(0.072564\) from the represented classes. The net deficit relative to \(C_{30}\) is \(5.06\%\).

For any counting function \(F\) below and comparison coefficient \(c\), the portion of the integral through \(X\), including the constant term, is
\[
 I_X(F,c)=c(\gamma-\tfrac12\log X)+
 \sum_{n\le X}(F(n)-F(n-1))(n^{-1/2}-X^{-1/2}).
\]
This follows by integrating the step function. At \(10^9\) it gives \(-27.68\) for \((Q_{30},C_{30})\) and \(-127.77\) for \((Q,C_{10^6})\). In the second comparison the contributions to the integral over the three successive factors of \(10^3\) are \(-63.16,-46.54,-29.33\) before adding \(C_{10^6}\gamma\simeq11.26\). The checker reconstructs the corresponding \(A\) counts independently as sums over common squares. The residuals \(A_{30}(X)/\sqrt X-\tfrac12 C_{30}\log X\) and \(A(X)/\sqrt X-\tfrac12 C_{10^6}\log X\) are \(-27.89\) and \(-131.37\). Under the tail hypothesis \(D\) equals \(I_X(Q,C_{10^6})\) plus \((C-C_{10^6})(\gamma-\tfrac12\log X)\) and the remaining integral from \(X\) to infinity with the true \(C\). The former correction is nonpositive at this height. The latter is numerically uncontrolled, so these computations do not settle the sign of \(D\).

## Comparison with previous bounds

Heath-Brown's Theorem 1.1 bounds the count with arbitrary gcd by \(O_\varepsilon(X^{3/5-3/1555+\varepsilon})\). Theorem 1.2 treats a uniform family of primitive equations with pairwise coprime squarefree coefficients. Browning and Verzobio, §1, discuss the primitive three-twos case and the same upper-bound exponent. Shute distinguishes the conic series from the earlier Campana leading-constant prescription. The asymptotic here concerns exactly the positive ordered conic series. [Heath-Brown, Theorems 1.1–1.2](sources/heath-brown-squarefull-2601.07817v1.pdf#page=3) · [Browning and Verzobio, §1](sources/browning-verzobio-powerful-sums-2608.24512v1.pdf#page=2) · [Shute, Theorem 1.2](sources/shute-campana-leading-constant-2104.14946v2.pdf#page=4)
