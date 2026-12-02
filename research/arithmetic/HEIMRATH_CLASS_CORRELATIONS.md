# Transfer of genus correlations to individual classes

Fix a negative discriminant \(d\), a genus \(R\) of primitive positive-definite forms of discriminant \(d\), and a class \(C\subset R\). Use \(E_R,E_C\) and \(\rho_k^R,\rho_k^C\) as in the [Heimrath import](HEIMRATH_POISSON_QUADRATIC_FORMS.md). Let \(G\) be the class group, \(h_d=|G|\), and \(B=G^2\) its subgroup of squares. If \(B=\{1\}\), then \(E_C=E_R\). Otherwise let \(r_d\) be the least prime divisor of \(|B|\) and put \(\delta_d=(1-1/r_d)/2\). For fixed \(k\ge1\), uniformly over distinct integers \(0\le h_i\le x\), the class–genus correlation difference satisfies
\[
 0\le \rho_k^R(h;x)-\rho_k^C(h;x)
 \ll_{k,d}
 \frac{(\log\log x)^{r_d-2}}{(\log x)^{k/2+\delta_d}}\,
 \prod_{\substack{p\mid\prod_{j<\ell}(h_\ell-h_j)\\p>2k+2}}(1-k/p)^{-1}.
 \tag{1}
\]
The bound is unconditional. A missing class forces a shortage of split prime factors whose squares of ideal classes lie outside a suitable subgroup of \(B\). Sieving these primes in the exceptional translate supplies the extra factor \((\log x)^{-\delta_d}\), with \(\delta_d\ge1/4\). For the other conditions it suffices to exclude inert primes to the first power. The argument applies to nonfundamental discriminants and to imprimitive representations.

## Exceptional integers and the split-prime input

Bernays' dissertation, Part II p. 94, gives the two-way rule for primitively represented coprime factors. If a form class \(K\) represents \(n=uv\) primitively and \((u,v)=1\), then \(K=K_uK_v\) for classes primitively representing \(u\) and \(v\). Conversely, such primitive representations compose in \(K_uK_v\). No coprimality with \(d\) is required. The unrestricted rule on p. 96 follows by removing the square of the coordinate gcd \(t\), splitting it as \(t_u^2t_v^2\) with \(t_u^2\mid u\) and \(t_v^2\mid v\), and applying the primitive rule to the coprime integers \(u/t_u^2\) and \(v/t_v^2\). Scaling the resulting representations recovers \(u,v\) in their respective classes. Conversely apply the primitive rule to the reductions of any two given representations and scale back by \(t_ut_v\). This allows all factors at primes dividing \(d\) to stay in the residual class in a coprime decomposition. [Göttingen scan of Bernays](https://gdz.sub.uni-goettingen.de/download/pdf/PPN313341249/PPN313341249.pdf)

For \(n\in E_R\setminus E_C\), fix a class \(K\) in \(R\) representing \(n\). Separate all split primes \(p\nmid2d\) for which \(v_p(n)=1\) from the residual factor. By the unrestricted composition rule, \(K\) decomposes into a class \(A_p\) for each split \(p\) and one class for the coprime residual integer. Neither a square part nor a conductor prime can obstruct this separation. Each \(p\) is also represented by \(A_p^{-1}\), so recombining with the residual class fixed shows that \(n\) is represented by every class in \(KT\), where \(T\subset B\) is the set of subset products of the factors \(A_p^{-2}\). The genus is \(KB\), so \(T\) is proper. With \(H=\{b\in B:bT=T\}\), the image of \(T\) in \(B/H\) is proper and has trivial stabilizer. Every prefix subset-product set in the quotient has trivial stabilizer, since a period persists after multiplying by later subset-product sets. Each prime with \(A_p^2\notin H\) therefore strictly increases its size. Starting from size one and ending with size at most \([B:H]-1\), there are at most \([B:H]-2\) such primes. This is the finite stabilizer argument of [(E.8a)](PRIMITIVE_NORM_ENDPOINT_CLASS_ERROR.md#2-exact-inputs-and-the-sharper-stabilizer-cover), applied here through unrestricted representation instead of primitive norm ideals.

The weaker alternative in Bernays pp. 100–102 places the exceptional \(n\) in a finite union of deficiencies for cyclic-factor generators \(A\) with \(A\ne A^{-1}\). For such an \(A\), the integer has fewer than a fixed \(K_A\) primes represented by \(A\) whose exact exponent is coprime to \(\operatorname{ord}(A)\). In particular there are fewer than \(K_A\) such primes at exponent \(1\). This alternative leads to the same sieve with saving \(1/h_d\) and mark bound \(K_A-1\), by restricting the extra split primes to one such inverse pair.

Write \(\mathcal P_A\) for the rational primes coprime to \(2d\) represented by \(A\). Since positive prime values have primitive representations, removing the prime \(2\) gives precisely the set used by Bernays on pp. 120–122 up to a finite change. There the prime Dirichlet series \(\phi_A(s)\) is
\[
 \sum_{p\in\mathcal P_A}p^{-s}
   =\frac{1}{h_0}\log\frac1{s-1}+O_d(1)\qquad(s\downarrow1),
 \qquad
 h_0=\begin{cases}
 2h_d,& A=A^{-1},\\
 h_d,& A\ne A^{-1}.
 \end{cases}
 \tag{2}
\]
The coefficient is the value of \(1/h_0\) in Bernays' character formula on pp. 121–122. The nonprincipal class terms are regular at \(1\). These same coefficients are the Chebotarev densities in the ring class field interpretation. The rational-prime Frobenius conjugacy class for a split prime in \(A\) is the inverse orbit \(\{A,A^{-1}\}\) in the group of order \(2h_d\), so its size is two exactly in the nonambiguous case. The proof here uses (2) directly.

For any prime set, evaluating its prime Dirichlet series at \(s=1+1/\log z\) differs from its reciprocal sum up to \(z\) by \(O(1)\). Below \(z\) the difference is at most \((\log z)^{-1}\sum_{p\le z}\log p/p=O(1)\) by the Chebyshev bound. Above \(z\), partial summation and \(\pi(t)\ll t/\log t\) bound the tail by \(O(\int_z^\infty t^{-s}\,dt/\log t)=O(1)\) after \(u=\log t/\log z\). Thus a nonambiguous \(A\) satisfies \(\sum_{p\le z,\ p\in\mathcal P_A}1/p=h_d^{-1}\log\log z+O_d(1)\).

The primes \(p\nmid2d\) with \((d/p)=1\) belong to exactly one inverse orbit of prime-representing classes. Indeed, for such \(p\) there is a lift \(b\) of a nonzero square root of \(d\bmod p\) with \(b^2\equiv d\bmod4\). Then \([p,b,(b^2-d)/(4p)]\) is primitive with discriminant \(d\). Conversely, a representation of \(p\) by a form has primitive coordinates and can be moved to the leading coefficient by a unimodular basis change. The two possible roots for \(b\bmod p\), together with the required parity, give at most two classes with leading coefficient \(p\). Changing \(b\) by \(2p\) is a proper change of basis and changing \(b\) to \(-b\) gives the inverse class. Therefore summing (2) over the inverse orbits gives coefficient \(1/2\) for the split prime sum. The ordinary reciprocal prime sum has coefficient one, by the Euler product for \(\zeta(s)\) and the same smoothing argument. It follows that \(\sum_{p\le z,\ (d/p)=-1,\ p\nmid2d}1/p=\frac12\log\log z+O_d(1)\). [Bernays, Part II §§1 and 3](https://gdz.sub.uni-goettingen.de/download/pdf/PPN313341249/PPN313341249.pdf)

For a proper subgroup \(H<B\), define \(\mathcal Q_H=\{p\ {\rm split}:p\nmid2d,\ A_p^2\notin H\}\), using either of the two inverse classes representing \(p\). Put \(r_H=[B:H]\), \(K_H=r_H-2\), and \(\delta_H=(1-1/r_H)/2\). The fibres of \(G\to B,\ A\mapsto A^2\), have common size. The inverse pairs outside the preimage of \(H\) number \(h_d(1-1/r_H)/2\), because no self-inverse class is outside this preimage. Thus (2) gives \(\sum_{p\le z,\ p\in\mathcal Q_H}1/p=\delta_H\log\log z+O_d(1)\).

Bourgain–Fuchs, Theorems 2′ and 3′, use subgroup deficiencies and extra split-prime exclusions to bound squarefree exceptional integers and squarefree exceptional values of a fixed shifted prime, with \(d\) in a growing range. Their equation (0.14) gives the same reciprocal-density coefficient by partial summation. The fixed-order primitive norm [class-error estimate](PRIMITIVE_NORM_ENDPOINT_CLASS_ERROR.md) applies this subgroup mechanism to binary additive targets. The argument here estimates simultaneous translated correlations with unrestricted representations and arbitrary fixed \(k\) at fixed \(d\). [Bourgain–Fuchs, arXiv:1105.3698v2](https://arxiv.org/pdf/1105.3698v2)

## A sieve with a bounded number of marked primes

Fix a shift index \(i\) and a proper subgroup \(H<B\). Count starting points \(1\le n\le x\) for which all \(n+h_j\) belong to \(E_R\), and for which at most \(K_H\) primes of \(\mathcal Q_H\) divide \(n+h_i\) to exact exponent \(1\). We bound a superset of these starts. Let \(D_h=\prod_{j<\ell}(h_\ell-h_j)\), \(J_k(D_h)=\prod_{p\mid D_h,\ p>2k+2}(1-k/p)^{-1}\) and \(p_0=2k+2\). Use the cutoff \(z=x^\varepsilon\) for a sufficiently small fixed \(\varepsilon>0\) depending on \(k,d\). At each inert prime \(p_0<p\le z\) with \(p\nmid2dD_h\), exclude the residue classes for which \(v_p(n+h_j)=1\) for at least one \(j\). There are \(k(p-1)\) such classes modulo \(p^2\), disjoint since the shifts are distinct modulo \(p\). Membership in \(E_R\) excludes these classes by the even valuation rule at odd inert primes.

Among \(p\in\mathcal Q_H\) with \(p_0<p\le z\), let \(q\) be the product of those primes with \(v_p(n+h_i)=1\). Thus \(q\) is squarefree with at most \(K_H\) prime divisors, each at most \(z\). For each possible \(q\), impose \(v_p(n+h_i)=1\) for \(p\mid q\), a set of \(\prod_{p\mid q}(p-1)\) residues modulo \(q^2\) of density \(a_q=\prod_{p\mid q}(p-1)/p^2\). At every other prime of \(\mathcal Q_H\) in the cutoff exclude those first-power residues. The marked primes are disjoint from the inert primes. At each sieve prime \(p\), write \(r(p)\) for its number of excluded residues modulo \(p^2\) and \(g(p)=r(p)/p^2\). Thus \(r(p)=k(p-1)\) or \(p-1\), and \(0<g(p)<1/2\).

Let \(D_0=x^{1/20}\). The following upper-bound weights only use that the exclusions are specified at the pairwise coprime moduli \(p^2\). For squarefree \(u\) composed of sieve primes write \(g(u)=\prod_{p\mid u}g(p)\), and let \(a(u)=\prod_{p\mid u}(1-g(p))/g(p)\). Sum over the downward-closed set \(\mathcal D\) of such \(u\le D_0\), including \(1\). For real weights \(\lambda_b\) supported on \(\mathcal D\), the main-term sieve quadratic form satisfies
\[
 \sum_{b,c\in\mathcal D}\lambda_b\lambda_c g([b,c])
 =\sum_{u\in\mathcal D}a(u)y_u^2,\qquad
 y_u=\sum_{\substack{b\in\mathcal D\\u\mid b}}g(b)\lambda_b .
\]
This follows from \(g([b,c])=g(b)g(c)/g((b,c))\) and \(g(t)^{-1}=\sum_{u\mid t}a(u)\) for squarefree \(t\). If \(G_0=\sum_{u\in\mathcal D}a(u)^{-1}\), choose \(y_u=\mu(u)/(a(u)G_0)\). Möbius inversion gives \(\lambda_1=1\), and the quadratic form equals \(1/G_0\). Inverting at \(b\) shows
\[
 |\lambda_b|=\frac{1}{g(b)a(b)G_0}
 \sum_{\substack{m\le D_0/b\\m\in\mathcal D,\ (m,b)=1}}a(m)^{-1}
 \le \prod_{p\mid b}(1-g(p))^{-1}\le b.
\]
At a start avoiding every excluded residue, the sum of \(\lambda_b\) over \(b\) for which the start meets all the exclusions at primes dividing \(b\) equals \(1\). Its square therefore majorizes the indicator of surviving the sieve, and is nonnegative on all other starts.

Since \([b,c]\) is coprime to \(q\), CRT gives the number of starts meeting the \(q\) marks and the exclusion at every prime dividing \([b,c]\) as
\[
 x\,a_q\,g([b,c]) + O\bigl(q[b,c]^2\bigr).
\]
The count of residue classes at the marks is at most \(q\), and that at the exclusions is at most \(\prod_{p\mid[b,c]}p^2=[b,c]^2\). Each residue count in \([1,x]\) differs from its expected value by at most \(1\). There are at most \(D_0^2\) weight pairs, each weight product is at most \(D_0^2\), and \([b,c]\le D_0^2\). The sieve upper bound at fixed \(q\) is consequently \(x a_q/G_0+O(qD_0^8)\).

To bound \(G_0\) below, let \(W=\prod_p(1-g(p))^{-1}\) over the finite sieve prime set. Expanding \(W\) in divisors gives weights \(a(u)^{-1}\), and normalizing by \(W\) gives the probability law of a product \(u\) of independently selected primes with selection probabilities \(g(p)\). Its expected \(\log u\) is at most \(k\sum_{p\le z}\log p/p\ll k\log z\). A fixed \(\varepsilon\) small in \(k\) makes this at most \((\log D_0)/2\) for large \(x\). Markov's inequality then gives \(G_0\ge W/2\), uniformly in the primes removed for the shifts and marks.

If all inert primes and \(\mathcal Q_H\) in the specified cutoff and above \(p_0\) are included, the two reciprocal prime sums and \(g(p)=k/p+O_k(p^{-2})\) or \(1/p+O(p^{-2})\) give \(W^{-1}\ll_{k,d}(\log z)^{-k/2-\delta_H}\). Removing the at most \(K_H\) marked primes costs a bounded factor. Removing the inert primes that divide \(D_h\) costs at most
\[
 \prod_{\substack{p\mid D_h\\p>p_0}}(1-k/p)^{-1}
 \ll_k \bigl(\log\log(|D_h|+3)\bigr)^k
 \ll_k (\log\log x)^k .
\]
Here \((1-k/p)^{-1}\le (1-1/p)^{-k}\exp(O_k(p^{-2}))\) on this prime range. For a fixed number of prime divisors the product of \((1-1/p)^{-1}\) is maximal at the first primes. The bound follows from \(\omega(m)\ll\log m/\log\log m\) and Mertens' estimate. For \(k=1\) the empty \(D_h\) is \(1\).

Finally \(\sum_q a_q\le\sum_{j=0}^{K_H}(\sum_{p\le z}1/p)^j/j!\ll_d(\log\log z)^{K_H}\). There are at most \(z^{K_H}\) different possible \(q\), and each is at most \(z^{K_H}\), so their total remainder is \(O(z^{2K_H}D_0^8)\). Choose \(\varepsilon\) small enough so that \(2K_H\varepsilon+8/20<1\) for every \(H\). This remainder is a power saving in \(x\). Since \(\log z=\varepsilon\log x\), the normalized bound for \(i,H\) is \(O_{k,d}(J_k(D_h)(\log x)^{-k/2-\delta_H}(\log\log x)^{K_H})\). Any start counted by the correlation difference has some coordinate in \(E_R\setminus E_C\), hence some \(i,H\) in this finite union. The smallest subgroup index is \(r_d\), by the order formula and the existence of a quotient of prime order \(r_d\) for the finite abelian group \(B\). The strictly larger \(\delta_H\) at each larger index absorbs its extra fixed powers of \(\log\log x\). This proves (1).

## Consequences for correlations, moments and patterns

The same sieve proof with just inert primes and no marks gives
\[
 \rho_k^R(h;x)\ll_{k,d}(\log x)^{-k/2}J_k(D_h).
\]
Write \(\rho_R=N_R(x)/x\) and \(\rho_C=N_C(x)/x\). Both densities are asymptotic to \(b(d)/\sqrt{\log x}\) by Bernays. The order-one instance of (1) at shift zero gives \(\rho_C/\rho_R=1+O_d((\log\log x)^{r_d-2}(\log x)^{-\delta_d})\). The last upper bound and (1) imply
\[
 \sup_{0\le h_i\le x,\ h_i\ {\rm distinct}}
 \left|\frac{\rho_k^R(h;x)}{\rho_R^k}
       -\frac{\rho_k^C(h;x)}{\rho_C^k}\right|
 \ll_{k,d}
 \frac{(\log\log x)^{r_d-2+k}}{(\log x)^{\delta_d}}.
\]
The singular series is identical for \(R\) and every \(C\subset R\), by their identical local value sets. Thus the genus and class versions of \(U(k)\) are equivalent for each fixed \(k\). The bound also transfers every fixed positive-pattern main term on the scale \(x(\log x)^{-k/2}\).

At a window length \(y=O(\sqrt{\log x})\), the absolute difference of the two \(k\)-th factorial moments is \(O_{k,d}((\log\log x)^{r_d-2}(\log x)^{-\delta_d})\). For this use (1) and the [bounded box mean for collision products](HEIMRATH_POISSON_MOMENTS.md#upper-bounds-at-every-fixed-order), since \((1-k/p)^{-1}\le1+2k/p\) for \(p>2k+2\). This transfers each moment even if higher genus moments are unknown. The same proof applies to mixed factorial moments for finitely many disjoint windows with total span \(O(\sqrt{\log x})\), by imposing the corresponding restrictions on each coordinate in the sum.

The pointwise estimate also allows a different fixed genus \(R_j\) and class \(C_j\subset R_j\) of discriminant \(d_j\) at each shift \(h_j\). Write \(G_i\) for the class group of \(d_i\) and define \(r_i,\delta_i\) from \(G_i^2\) as in (1). The difference between the mixed genus and class indicators summed over \(1\le n\le x\), divided by \(x\), is at most
\[
 O_{\boldsymbol d,k}\left(
 J_k(D_h)(\log x)^{-k/2}
 \sum_{i:\,G_i^2\ne\{1\}}
       (\log\log x)^{r_i-2}(\log x)^{-\delta_i}\right).
\]
For a missing value at slot \(i\), apply the subgroup constraint for that order. Omit primes dividing \(2\prod_jd_j\) or \(D_h\), and at all other primes test valuation one separately at each slot where the prime is inert. An extra split prime test at slot \(i\) may coexist with inert tests at other slots. Their exclusions remain disjoint because the tested shifts are distinct modulo \(p\), and a split prime in the exceptional slot has no inert test there. Each marked prime divides the marking modulus \(q^2\), so omit all other tests at it, losing a bounded factor. The unmarked product now has logarithmic exponent \(k/2+\delta_H\) since the reciprocal prime sums add one half per inert slot and \(\delta_H\) at the exceptional slot. Omitting collision primes costs at most \(J_k(D_h)\) since there are at most \(k\) distinct slot tests at any prime. The CRT and mark estimates are unchanged. This gives the stated mixed bound and transfers any mixed genus main term at order \(x(\log x)^{-k/2}\).

For disjoint fixed finite sets of positive and negative shifts \(P,Q\subset\mathbb Z\), translate the combined pattern to nonnegative shifts. A shift in the starting-point range by a fixed integer changes the count by \(O_{P,Q}(1)\). The discrepancy between the counts of mixed patterns for genus and class lies in a union over coordinates where the two indicators differ. For a positive coordinate, count a genus-positive pattern with one of its \(|P|\) coordinates exceptional. For a negative coordinate, count the \(|P|+1\) genus-positive coordinates including that negative coordinate with its exceptional value. The proof of (1) bounds each such term. If \(|P|\ge1\), the class and genus mixed counts differ by \(o(x(\log x)^{-|P|/2})\). If \(P=\varnothing\), the same argument with one exceptional coordinate gives an \(o(x)\) difference. In particular known genus asymptotics at the natural order transfer to mixed class patterns. This estimate gives no lower bound for a positive pattern at genus level.
