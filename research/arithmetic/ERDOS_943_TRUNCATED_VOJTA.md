# The pointwise square-full bound from truncated Vojta

The [Lean proof](formal/square-full/README.md) specializes OpenAI's [joint radical theorem](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Vojta/Unbounded/LinearForms/Bounds.lean) to rational points and proves the uniform bounds for both signs. The approved axiom list is checked transitively. The separate [Formal Conjectures statement](formal/square-full/SquareFull/Erdos943.lean) uses Google DeepMind's definitions and accounts for the two possible extra representations involving zero.

The joint radical estimate \(\mathrm V_m\) is equation (1) of the [standalone paper](../../results/square-full-sums-and-triples/paper.pdf#page=3). It is the positive rational specialization of [Vojta, A more general abc conjecture, Conjectures 2.1 and 2.3, (2.3.1)](sources/vojta-more-general-abc-math-9806171v1.pdf#page=6). Take \(k=\mathbb Q,\ r=1,\ S=\{\infty\}\), the product with its reduced marked boundary, and \(\mathcal O(1,\ldots,1)\) as the ample bundle with tolerance \(\rho\). The [definition in §1](sources/vojta-more-general-abc-math-9806171v1.pdf#page=4) truncates the order of the entire pulled-back divisor to one, including at a crossing.

[OpenAI, Theorem A, §1.1](sources/openai-vojta-2026-12-11.pdf#page=2) in the [December 11, 2026 preprint](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf) gives the broader geometric context. For (1), take the field parameter one and the coordinates \(z_j=u_j/w_j\) over \(\mathbb Q\) in the joint radical theorem. The field cost is constant, the logarithmic heights are \(\log w_j\), and the archimedean contribution to the radical vanishes. A finite prime contributes once if some \(z_j\) or \(1-z_j\) fails to be a unit. The nonzero exceptional polynomial is chosen before the points.

A positive integer is square-full if its nonzero prime valuations are at least two, so \(1\) is square-full. Let \(R_\pm(N;X)\) count ordered positive square-full pairs \(a,b\le X\) with \(a\pm b=N\).

**Pointwise bound.** Under \(\mathrm V_m\) for any fixed \(m\ge2\), for every \(\varepsilon>0\) and uniformly for \(X\ge2\), \(1\le N\le2X\),
\[
 R_+(N;X)+R_-(N;X)\ll_{m,\varepsilon} X^\varepsilon\operatorname{rad}(N)^{2/m}.
\]
In particular the exponent of \(X\) is at most \(2/m+\varepsilon\), since \(\operatorname{rad}(N)\le 2X\). Choosing the dimension sufficiently large, the bound is \(O_\varepsilon(X^\varepsilon)\).
For sums, \(X=N\) gives the upper-bound form of [Erdős #943](https://www.erdosproblems.com/943). The difference bound concerns pairs of bounded height.

The [amplification argument](ERDOS_943_RADICAL_AMPLIFICATION.md)
compares Chey Loveday's independent proof and gives a signed
weighted version uniform in real coefficients, a mixed-order
all-height bound, and an application at unit radical budget.

## The shared radical divisor estimate

For a positive primitive triple \(q=(u,v,w)\), \(u+v=w\), put \(L(q)=\operatorname{rad}(uvw)\). Under \(\mathrm V_m\), for fixed \(0<\delta<1\) and any squarefree \(D\ge1\), there are \(O_{m,\delta}(1)\) such triples over all heights with
\[
 D\mid L(q),\qquad D^{1/m}L(q)/D\le w^{1-\delta}.
\]
In particular \(L(q)/D\le w^{1-\alpha}\) suffices for \(3/m<\alpha<1\) if \(D\mid L(q)\), since \(D\le w^3\).

Fix a rational \(0<\rho<\delta\). On the product of \(m\) projective lines mark \(0,1,\infty\) in each factor. The Segre height of a grid point of reduced fractions \(u_j/w_j\) is \(S=\sum_j\log w_j\). The truncated count charges each prime of \(\prod_j u_jv_jw_j\) just once. The exceptional set \(Z\) and additive constant \(K\) of (1) are fixed before choosing \(D\). Outside \(Z\) the inequality implies
\[
 (1-\rho)S\le\log D+\sum_j\log(L(q_j)/D)+K\le(1-\delta)S+K .
\]
Remove the bounded number of triples with \(\log w\le\max(0,K)/(\delta-\rho)\). The remaining fractions form a set \(E\) with \(E^m\subset Z\), since repetitions are allowed. A nonzero polynomial vanishing on the affine part of \(Z\) bounds the size of \(E\) by its maximum individual degree, by interpolation on any finite subgrid. Each reduced fraction recovers the triple.

For the [four-dimensional tail estimate](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#the-tail-in-dimension-four), use the following form. If \(w\le X\), \(D\mid L(q)\), and \(D(L(q)/(Dw))^m\le X^{-\eta}\) for fixed \(\eta>0\), then
\[
 D^{1/m}L(q)/D\le w X^{-\eta/m}\le w^{1-\delta},\qquad \delta=\min(\eta/m,1/2).
\]
Thus \(O_{m,\eta}(1)\) triples suffice uniformly in \(D,X\), including mixed heights and bounded \(X\). Equivalently, on each grid tuple the radical is at most \(X^{-\eta}\prod_j w_j\), obtained by taking the \(m\)-th root of each individual inequality before multiplying.

The same argument works with \(L(q)\mid Bc(q)\) and \(B^{1/m}c(q)\le w^{1-\delta}\) for positive integers \(B,c(q)\). The radical of the product on the grid divides \(B\prod_j c(q_j)\). No divisibility of \(L(q)\) by \(B\) is needed.

## Generalized Fermat equations and Mordell curves

This application of the common radical lemma assumes only \(\mathrm V_7\). Fix nonzero integers \(A,B,C\). For all signatures \(p,q,r\ge2\) with \(1/p+1/q+1/r<1\) taken together, the number of ordered term triples in \(Ax^p+By^q=Cz^r\) with positive integer variables and pairwise coprime terms is bounded by an absolute constant. The signs of \(A,B,-C\) determine the largest absolute term \(w\). Put \(D=\operatorname{rad}(|ABC|)\). Then \(D\mid L\), \(L/D\le xyz\) and
\[
 D^{1/7} L/D\le |ABC|^{1/7}xyz
 \le w^{1/\min(p,7)+1/\min(q,7)+1/\min(r,7)}
 \le w^{41/42}.
\]
For the middle bound, \(|A|^{1/7}x\le (|A|x^p)^{1/\min(p,7)}\) and likewise for the other terms. In increasing order the exponents dominate \((2,3,7)\), \((2,4,5)\) or \((3,3,4)\), even after capping at seven. Apply the lemma with \(\delta=1/42\). For each fixed signature the terms determine the variables. Across signatures we count distinct terms, since a unit base can admit infinitely many exponent labels.

Taking \(|x|^2\pm|y|^3=k\cdot1^7\) gives \(O(1)\) coprime integral points on \(x^2-y^3=k\) uniformly for \(k\ne0\). There are boundedly many sign choices and axis points. For nonzero \(x,y\), \(\gcd(x,y)=1\) gives pairwise coprimality of the terms.

[Darmon and Granville, Theorem 2](sources/darmon-granville-generalized-fermat-via-curves-1995.pdf#page=3) prove finiteness for fixed data with \(\gcd(x,y,z)=1\). There is a coefficient-uniform precedent. [Granville, pp. 201–202](sources/granville-generalized-fermat-1995.pdf#page=5) deduces at most two distinct nontrivial solutions for a single sufficiently large common exponent from a generalized multi-term \(abc\) hypothesis. His determinant involves six terms. See footnote 3 on p. 200 for distinctness and the discussion preceding Conjecture 2. The ordinary \(abc\) estimate on p. 199 allows the height to depend on the coefficients. He discusses unequal exponents on p. 204. The argument above counts term triples simultaneously for all hyperbolic signatures under a different conjectural input.

[Granville, Theorem 1](sources/granville-generalized-fermat-1995.pdf#page=6) constructs arbitrarily many distinct power triples with the same coefficients, pairwise coprime variables and varying common exponent. In particular one may take distinct odd primes at least five as exponents. Passing to positive bases and absorbing signs into coefficients costs a bounded number of sign patterns. This distinguishes the simultaneous bound for coprime terms from a simultaneous bound for coprime variables. No priority claim is made.

**Large heights with primitive variables.** Fix the signature and suppose only \(\gcd(x,y,z)=1\). Write \(H\) for the largest absolute term, \(F=|ABC|\), and \(g\) for the common gcd of the three terms. At each prime one variable is a unit, so \(g\mid F\). Divide out \(g\) to obtain the primitive triple of height \(w=H/g\). If \(H>F^{100}\), then
\[
 w\ge H^{99/100},\qquad L\le Fxyz\le H^{1/100+41/42}
 \le w^{1-8/2079}.
\]
The lemma with \(D=1\) gives an absolute bound on the number of reduced triples, even under \(\mathrm V_1\) alone. For each reduced triple write \(u_1,u_2,u_3\) for the absolute reduced terms in the original order and \(A_1,A_2,A_3=A,B,C\), respectively. Then
\[
 v_\ell(g)=\max_i\bigl(v_\ell(|A_i|)-v_\ell(u_i)\bigr).
\]
Indeed each difference is \(v_\ell(g)\) minus the valuation of the corresponding power, and at least one such valuation is zero. Thus \(g\) is recovered uniquely and there is no factor \(2^{\omega(F)}\). This argument leaves the smaller heights untreated for primitive variables.

## Proof of the pointwise bound

[Section 3](../../results/square-full-sums-and-triples/paper.pdf#page=4) and the [formal proof](formal/square-full/SquareFull/Pointwise.lean) use the squarefree parts \(U=Dx^2,V=Ez^2\) after removing \(g=\gcd(a,b)\). Outside \(N\) every prime of \(UV\) divides \(xz\), so use \(B=\operatorname{rad}(N)\), \(c=xz\) above for \(DE>B^{2/m}(2X)^\eta\). For smaller products, fix a solution \((r,s)\) of \(Dx^2\pm Ez^2=n=N/g\) and group solutions by \(\gcd(n,xs+rz)\) and the dyadic intervals of \(x^2,z^2\). The determinant doubled is divisible by \(n\) and has magnitude below \(n\).

The following variant uses squarefree cube factors and modular square roots.

Fix \(g=(a,b)\mid N\) and write \(a=gU,\ b=gV,\ n=N/g\). The integers \(U,V,n\) are pairwise coprime. For sums take the primitive triple \((U,V,n)\), and for differences take \((V,n,U)\). Its height \(H=\max(U,V,n)\) satisfies \(2\le H\le 2X\).

Let \(S\) and \(T\) be the products of primes with valuation one in \(U\) and \(V\), respectively. Such a prime must divide \(g\), since otherwise its valuation would also be one in \(a\) or \(b\). Primes dividing \(g\) with higher remaining valuations fit the same decompositions as the other primes. Fix \(S,T\), and write uniquely
\[
 U=Sx^2y^3,\qquad V=Tz^2t^3
\]
with \(y,t\) squarefree, using one cube at each odd valuation at least three. In particular \((S,xy)=(T,zt)=1\).

Fix \(0<\eta<1\) and put \(J=\operatorname{rad}(n)^{2/m}(2X)^\eta\). For \(yt>J\) set \(D=\operatorname{rad}(n)ST\), a squarefree divisor of \(L=\operatorname{rad}(UVn)\). We have \(L/D\le xyzt=\sqrt{UV/(STyt)}\), so
\[
 D^{1/m}L/D\le H\operatorname{rad}(n)^{1/m}(ST)^{1/m-1/2}/\sqrt{yt}
 \le H(2X)^{-\eta/2}\le H^{1-\eta/2}.
\]
The shared radical divisor estimate counts \(O_{m,\eta}(1)\) triples on the slice.

For \(yt\le J\), there are \(O(J\log(2J))\) pairs by summing \(\lfloor J/y\rfloor\) over \(y\le J\). Fix them and put \(A=Sy^3\) and \(C=Tt^3\). Positive solutions to \(Ax^2\pm Cz^2=n\) on this slice have \((Ax^2,Cz^2)=1\), so \(A,C,x,z\) are units modulo \(n\) when \(n>1\). The class \(x/z\) is a square root of \(\mp C/A\) modulo \(n\). There are at most \(4\cdot 2^{\omega(n)}\) classes, since an odd prime power has at most two unit roots and a power of two at most four. Use one class when \(n=1\). Two solutions in the same class have \(n\mid xz'-x'z\), including when \(n=1\). If the determinant is zero, the vectors are positively proportional, and homogeneity with the fixed nonzero right side forces equality.

For sums, \(xz',x'z<n/\sqrt{AC}\le n\), so there is at most one solution per class. For differences, take \(z,z'\) in the same dyadic interval and order them by \(z'\ge z\). The two equations give
\[
 |xz'-x'z|=\frac{n(z'^2-z^2)}{A(xz'+x'z)}
 \le \frac{n}{2\sqrt{AC}}\left(\frac{z'}{z}-\frac{z}{z'}\right)<n.
\]
Here \(x\ge\sqrt{C/A}\,z\), \(x'\ge\sqrt{C/A}\,z'\), and \(1\le z'/z<2\). Hence each class has at most one solution per interval, and \(z\le\sqrt X\) allows \(O(\log(2X))\) intervals. Without a height bound, the difference one already has infinitely many square-full pairs \((x^2,8z^2)\) from \(x+z\sqrt8=(3+\sqrt8)^k\) for integers \(k\ge 1\).

There are at most \(\tau(N)^3\) choices of \(g,S,T\), \(2^{\omega(n)}\le\tau(N)\) and \(\operatorname{rad}(n)\le\operatorname{rad}(N)\). Summation gives \(O_{m,\eta}(\tau(N)^4\operatorname{rad}(N)^{2/m}X^\eta\log^2(2X))\). Take \(\eta<\varepsilon\) for the fixed-dimension bound. For the subpower bound take \(m>4/\varepsilon\) and use the fixed-dimension bound with \(\varepsilon/2\).

## Consequences

For a square-full target \(N=x^2y^3\le X\) with \(y>T\), \(\operatorname{rad}(N)\le\sqrt{X/T}\). There are \(O(\sqrt{X/T})\) such targets, so [the proof of Corollary 3.1](../../results/square-full-sums-and-triples/paper.pdf#page=5) bounds the triple tail by \(O_{m,\varepsilon}(X^\varepsilon(X/T)^{1/2+1/m})\). Balancing against the conic errors gives saving \((m-10)/(14m+4)\), positive from dimension 11 and at least \(1/22\) from dimension 28. Using only the generic exponent \(2/m\) gives \((m-24)/(14m)\), with corresponding dimensions 25 and 66. The [direct argument](SQUAREFULL_TRIPLE_ASYMPTOTICS.md#the-tail-in-dimension-four) gets the saving \(1/22\) for \(P,Q\) and \(1/24\) for \(A\) under \(\mathrm V_4\) without the pointwise theorem.

The following consequences use all dimensions.

For fixed orders \(s_1,s_2,s_3\ge 2\) with maximum \(M\), the number of ordered positive \((s_1,s_2,s_3)\)-full triples \(a+b=c\le X\) with arbitrary common divisor is \(X^{1/M+o(1)}\). Fix one position of order \(M\). There are \(O_M(X^{1/M})\) choices for that entry. Indeed, an \(M\)-full number can be written as \(d^M\prod_{j=1}^{M-1}b_j^{M+j}\), assigning primes of exponent congruent to \(j\) modulo \(M\) to \(b_j\) once. Summing the upper bound for \(d\) uses the convergent series \(\sum_{b\ge 1} b^{-(M+j)/M}\). If the fixed entry is \(c\), use the sum bound, and if it is \(a\) or \(b\), use the difference bound. For the lower bound take \(a=b=(2k)^M,\ c=2(2k)^M\).

For fixed \(\eta>0\), the square-full triples with an entry whose squarefree cube factor in its unique square-times-cube decomposition exceeds \(X^\eta\) contribute \(O_{\eta,\varepsilon}(X^{1/2-\eta/2+\varepsilon})\). There are at most \(\sqrt X\sum_{y>X^\eta}y^{-3/2}\ll X^{1/2-\eta/2}\) choices for that entry. For each of the three positions, fixing the entry gives the same sum or difference application as above.

## Actual kernel graphs and six-cycles

Fix positive integer coefficients \(k,l\) and a target \(n\ge2\). Count
positive solutions
\[
             k a^2 b^3 + l c^2 d^3=n,\qquad b,d\ \text{squarefree}.
\]
An actual edge joins \(b\) to \(d\) when such a solution exists. The
following bounds also count all choices of edge representatives.

**All boxes.** The number of solutions is \(O_\varepsilon(n^\varepsilon)\)
uniformly in \(k,l\), without coprimality. For a nonempty family both
coefficients are at most \(n\). Set \(P=\operatorname{rad}(kl)\). Multiply both
sides by \(P^2\), so every newly introduced prime occurs at least
twice even in the term whose coefficient it does not divide. Both resulting
summands are square-full and their sum is \(P^2n\le n^5\).
For this fixed coefficient pair, division by \(P^2 k,P^2 l\) recovers
the two products. In a product \(a^2 b^3\), the primes of \(b\) are
exactly those of odd valuation, so the positive roots and kernels
are unique. Apply the pointwise sum bound with exponent \(\varepsilon/5\).
This gives a bound for one coefficient pair at a time.

**Uniform constant in two boxes.** For coprime summands one can use
much less of the radical input. Put \(u=k a^2 b^3,\ v=l c^2 d^3\).
For \(D=\operatorname{rad}(kln)\) and \(L=\operatorname{rad}(uvn)\),
we have \(D\mid L\) and \(L/D\le abcd\). Thus the shared radical
divisor estimate above gives the following bounds.

* In the [balanced box](ERDOS_943_SIX_CYCLES.md), \(k=l=1\),
  \(a,b,c,d\asymp T\) and \(n\asymp T^5\). Using \(\mathrm V_6\),
  \(D^{1/6}L/D\ll n^{1/6+4/5}=n^{29/30}\).
* In the [critical rectangle (2s)](ERDOS_943_CRITICAL_RECTANGULAR_CYCLE_CRITERION.md),
  the two root caps give \(ac\le4n^{22/51}/(kl)\) and the two
  kernel caps give \(bd\le4n^{64/153}/(kl)^{2/3}\). Using \(\mathrm V_7\),
  \[
     D^{1/7}L/D\le16 n^{130/153+1/7}(kl)^{1/7-5/3}
                  \le16 n^{1-8/1071}.
  \]
  No coefficient gate is needed for this estimate.

Take \(\delta=1/60\) and \(4/1071\), respectively. The fixed factors
are absorbed above a constant threshold, and the number of ordered
pairs at any smaller target is at most \(n-1\). For fixed \(k,l,n\)
the divisor \(D\) is fixed. Each primitive triple gives at most one
solution by the recovery argument. Thus both boxes have \(O(1)\)
solutions, uniformly in the target and coefficients, with constants
depending on the fixed box constants and the indicated radical input.

An ordered list of six oriented edges specifies at most one traversal.
Consequently \(e\) actual edges give at most \((2e)^6\) simple six-cycles.
This gives \(O(1)\) in the two boxes, including every subset selected
by the lcm, ratio, continuation, norm-class and paired-product tests.
Alternatively the all-box estimate with exponent \(\varepsilon/6\)
gives \(O_\varepsilon(n^\varepsilon)\) cycles even without the caps.
In particular the balanced \(T^{2+\varepsilon}\) and rectangular
\(n^{26/51+\varepsilon}\) budgets follow. A congruence witness or a
compatible pair of kernels without actual edges is outside the proof.

## Weighted support of exact-five carriers

Use the [actual support and weights (13)](ERDOS_943_THREE_FULL_EXACT_FIVE_CARRIERS.md#5-large-carriers-and-a-conditional-global-saving).
Each ordered sum of two positive 3-full numbers determines one ordered
carrier pair. Both summands are square-full, hence for every \(H,V\ge1\)
\[
 \#\mathcal C_N(H,V)\le r_3(N)\le R_+(N;N)\ll_\varepsilon N^\varepsilon
 \quad(N\ge2).
\]
Since \(vw\ge1\), each weight in (13) is at most \(N^{3/14}\).
Therefore \(\mathfrak C_N(H,V)\ll_\varepsilon N^{3/14+\varepsilon}\),
including the empty case \(N=1\). This proves (15) throughout
\(0<\eta\le1/28\), since \(1/4-1/28=3/14\). The decisive input is
the subpower representation bound. A small power saving below \(1/4\)
alone would leave the weight unpaid.
