# Poisson statistics for quadratic-form values

This note records the inputs and implications of Jack Heimrath's [arXiv:2611.32160v1](https://arxiv.org/abs/2611.32160v1), dated 24 November 2026. References to section and theorem numbers use that version. The [v1 PDF](https://arxiv.org/pdf/2611.32160v1) inspected here has SHA-256 `72f68c6b7e3e57f7657917a3d3b170f8148be3f75e2369873dd795580f5c8b3f`. The counting inputs, comparison of classes and genera, local and CRT calculations, and singular-series average are unconditional. Hypothesis \(U(k)\) is a global correlation conjecture for \(k\ge2\) in general. The Poisson conclusions in Theorems 1.1 and 1.2 assume the family of hypotheses \(U(k)\).

## Bernays counting and the class–genus comparison

Fix a negative discriminant \(d\equiv0,1\pmod4\) and a proper genus \(R\) of primitive positive-definite integral binary quadratic forms of discriminant \(d\). For a proper class \(C\subset R\), write \(E_C\) for the positive integers represented by any representative of \(C\) and \(E_R=\bigcup_{C\subset R}E_C\). Write \(N_C(x)\) and \(N_R(x)\) for their counting functions. Representations may have a common divisor in the two coordinates. Discriminants may be nonfundamental.

Bernays' 1912 dissertation, Part II pp. 91–92 and 117, gives \(N_C(x)\sim b(d)x/\sqrt{\log x}\), where \(b(d)>0\) is independent of \(C\) across all genera of discriminant \(d\). Page 92 states equality of the leading constants for the unrestricted-representation counts \(B_K(x)\). Page 117 gives the corresponding genus count \(N_R(x)=b(d)x/\sqrt{\log x}+O_d(x/(\log x)^{3/4})\) with the same constant. This is Heimrath's §2 Input A and its genus version.

Let \(h(d)\) be the class number and \(\Delta=E_R\setminus E_C\). Heimrath's §2 Input B takes \(0<\theta<1/h(d)\) with \(\theta\le1/4\). Bernays p. 102 places each member of \(\Delta\) in an exceptional set for some generator class in a finite choice of fundamental classes of the form class group. Part II §3, pp. 117–129, bounds each such set by \(O_{d,\theta}(x/(\log x)^{1/2+\theta})\) throughout \(0<\theta<1/h(d)\). In particular this gives the comparison in Heimrath's range by taking the finite union. Bernays p. 92 imposes the extra restriction \(\theta\le1/4\) when giving the per-class asymptotic error through the genus counting error. The exceptional-set estimate on p. 129 does not require that cap. If the class group has exponent dividing two, the genus of each class consists of that class, so \(\Delta=\varnothing\). This includes \(h(d)\le2\). [Bernays thesis catalogue](https://gdz.sub.uni-goettingen.de/id/PPN313341249) · [Göttingen scan](https://gdz.sub.uni-goettingen.de/download/pdf/PPN313341249/PPN313341249.pdf)

The Göttingen PDF inspected for the stated inputs has SHA-256 `cbb07fbd8d564e96799bbafaceeaf762527c83748fc367ec32381455b61fb5c1`. Printed pp. 91, 92, 102, 117 and 129 appear at PDF pages 102, 103, 113, 128 and 140, respectively. In Bernays' terminology the \(\textit{schlechthin}\) count includes primitive and imprimitive representations. The term \(\textit{Fundamentalklassen}\) on p. 102 describes the chosen generators of the class group and does not impose a restriction on \(d\).

## Coupling of genus and class window counts

Let \(n\) be uniform on \(1,\ldots,\lfloor x\rfloor\), and let \(Y_R,Y_C\) count the corresponding sets in \((n,n+y]\). For \(y=O(\sqrt{\log x})\), the nonnegative difference \(Y_R-Y_C\) counts \(\Delta\) in the window. Each member of \(\Delta\cap[1,x+y]\) occurs in at most \(\lfloor y\rfloor\) windows. Consequently
\[
  \Pr(Y_R\ne Y_C)\le {\mathbb E}(Y_R-Y_C)
  \ll_{d,\theta} \frac{y}{(\log x)^{1/2+\theta}} .
\]
This is the unconditional implication proved in §3. It bounds the total variation distance between the two laws. The same proof and a union bound apply to a fixed finite vector of windows whose endpoints are fixed nonnegative multiples of \(\sqrt{\log x}\) from the starting point. The window calibrations \(yN_R(x)/x\to\tau\) and \(yN_C(x)/x\to\tau\) coincide by the asymptotics. A limiting genus law therefore transfers to any class in its genus.

The coupling alone controls bounded statistics. At a fixed shift set \(h\) in the window, the difference between genus and class correlation densities is bounded by \(O_{k,d,\theta}((\log x)^{-1/2-\theta})\), since a losing start must place some coordinate in \(\Delta\). When summed over all \(k\)-tuples, this gives \(O((\log x)^{(k-1)/2-\theta})\), insufficient for \(k\ge2\) in Heimrath's range. To transfer an individual factorial moment one can use uniform integrability of \((Y_R)_k\) together with \(0\le(Y_C)_k\le(Y_R)_k\). For example, a uniform bound on \({\mathbb E}Y_R^{k+1}\) suffices. Under the full family \(U(j)\), those genus moment bounds follow from Theorem 8.1 and the relation between ordinary and factorial moments.

## Hypothesis U(k) and its normalization

In §§4 and 8 write \(E=E_R\), \(\rho(x)=N_R(x)/x\), and
\[
  \rho_k(h;x)=\frac{1}{x}\sum_{1\le n\le x}\prod_{i=1}^k 1_E(n+h_i).
\]
For a form \(f\) representing \(R\), let \(S_p=f(\mathbb Z_p^2)\), independent of the choice of \(f\) by local equivalence within the genus. Put
\[
  \delta_h(p)=\mu_p\!\left(\bigcap_{i=1}^k(S_p-h_i)\right),\qquad
  \sigma_p=\mu_p(S_p),\qquad
  \lambda_h(p)=\frac{\delta_h(p)}{\sigma_p^k},\qquad
  \mathfrak S_R(h)=\prod_p\lambda_h(p).
\]
These are probabilities of representation of a value, with Haar mass \(1\) on \(\mathbb Z_p\). They count each eligible integer once independently of its number of representations. The finite-level density \(\delta_h^{(\alpha)}(p)\) uses the intersection of the reductions of the individual translates modulo \(p^\alpha\), divided by \(p^\alpha\) after counting. With \(\sigma_p^{(\alpha)}=\delta_{\{0\}}^{(\alpha)}(p)\), define \(\lambda_h^{(\alpha)}=\delta_h^{(\alpha)}/(\sigma_p^{(\alpha)})^k\). Repetitions are permitted at finite level for full CRT averages.

Hypothesis \(U(k)\) fixes \(d,R,k\) and requires, for every fixed \(C_0>0\),
\[
  \max_{\substack{h\subset(0,C_0\sqrt{\log x}]\cap\mathbb Z\\ |h|=k}}
  \left|\frac{\rho_k(h;x)}{\rho(x)^k}-\mathfrak S_R(h)\right|\longrightarrow0 .
\]
The error is absolute in the normalization by \(\rho(x)^k\) and the hypothesis supplies no rate for the little \(o\). The quantifier is over all distinct shifts in that range and gives no uniformity in \(d,R,k,C_0\). Translating all shifts by \(t\) preserves the local factors and changes the count normalized by \(x\) by at most \(2|t|/x\). Thus anchoring at zero costs \(o(\rho(x)^k)\) uniformly in the stated range. For \(k=1\), \(\mathfrak S_R(h)=1\) and the same endpoint estimate with Bernays' asymptotic proves \(U(1)\). A zero local factor precludes simultaneous positive represented values because each nonzero value is interior to its local value set by the stability argument below.

## Local densities at odd primes

Heimrath §§5.1–5.6 choose a representative \(f(x,y)=ax^2+bxy+cy^2\) with \(p\nmid a\). Such a representative exists since a primitive form is nonzero at some primitive vector modulo \(p\). One of \((1,0),(0,1),(1,1)\) works and extends to an integral unimodular basis. At odd \(p\), \(4aS_p\) is the image of \(X^2-dY^2\) on \(\mathbb Z_p^2\). Use this unit scaling to test \(4a(m+h_i)\) in the image. While multiplying by a unit preserves the one-point mass, the shifts must be multiplied by the same unit in multi-point calculations.

For \(p\nmid d\) the split image is \(\mathbb Z_p\), by factorization into two independent linear factors. In the inert case the image consists of zero and the elements of even valuation. The unit norms lift from the norm map on the residue field and a singular solution is divisible by \(p\) in both coordinates, reducing out a factor \(p^2\). Hence \(\sigma_p=1\) in the split case and \(p/(p+1)\) in the inert case (Propositions 5.5–5.6).

For \(e=v_p(d)\ge1\) write \(d=p^e u_0\), \(u_0\in\mathbb Z_p^\times\), and \(T_e=\{X^2-p^e u_0Y^2\}\) for \(X,Y\in\mathbb Z_p\). The exponent-zero case uses the split or inert rule with \(u_0\). For \(e=1\), zero is included and \(p^j u\) for unit \(u\) belongs exactly when \(u\) is a square modulo \(p\) for even \(j\), or \(-u/u_0\) is a square modulo \(p\) for odd \(j\). The two terms in the norm have different valuation parities. For \(e\ge2\), split on \(p\mid X\) to obtain the disjoint recursion
\[
  T_e=(\mathbb Z_p^\times)^2\ \cup\ p^2 T_{e-2}.
\]
Thus, with \(L_p=p/(2(p+1))\), Lemmas 5.7–5.9 and Propositions 5.10–5.12 give
\[
  \sigma_p =
  \begin{cases}
  L_p+p^{-(e-1)}/(2(p+1)),&e\ {\rm odd},\\
  L_p+(p+2)p^{-e}/(2(p+1)),&e\ {\rm even},\ u_0\ {\rm square\ mod}\ p,\\
  L_p(1+p^{-e}),&e\ {\rm even},\ u_0\ {\rm nonsquare\ mod}\ p.
  \end{cases}
\]
This includes conductor primes even when they are split or inert in the underlying quadratic field. The unit \(4a\) remains part of the value-set description at these primes.

## Local densities at 2

Take \(a\) odd. If \(d\) is odd, the completed-square identity describes \(4aS_2\) using \(X^2-dY^2\) with \(X\equiv Y\pmod2\). For \(d\equiv1\pmod8\) the parity constraint gives the product of two even factors with arbitrary halves, so \(4aS_2=4\mathbb Z_2\) and \(\sigma_2=1\). If \(d\equiv5\pmod8\), a primitive pair with the same parity consists of two odds and gives exactly the elements of valuation \(2\). Pairs with both coordinates even yield the higher even valuations after removing powers of \(4\). Dividing by \(4a\) gives the set of even valuations together with zero, and \(\sigma_2=2/3\). These are Propositions 6.2–6.3.

If \(d=4m\), then \(aS_2=\{X^2-mY^2\}\) with \(X,Y\) unrestricted. Write \(m=4^\kappa m_0\) with \(v_2(m_0)=0\) or \(1\), and \(T_\kappa=\{X^2-4^\kappa m_0Y^2\}\). The set \(T_0\) is zero together with \(\bigcup_{j\ge0}4^jP\), where \(P\) is the union of the primitive-pair value cosets in the following table. Here odd unit squares are exactly \(1+8\mathbb Z_2\). Taking the three parities with at least one odd coordinate gives the cosets directly (Lemma 6.1).

| \(m_0\) | \(X,Y\) odd | \(X\) odd, \(Y\) even | \(X\) even, \(Y\) odd |
|---|---|---|---|
| odd | \((1-m_0)+8\mathbb Z_2\) | \(1+4\mathbb Z_2\) | \(-m_0+4\mathbb Z_2\) |
| \(v_2(m_0)=1\) | \((1-m_0)+8\mathbb Z_2\) | \(1+8\mathbb Z_2\) | \(\{-m_0,4-m_0\}+16\mathbb Z_2\) |

For \(\kappa\ge1\), Proposition 6.8 gives \(T_\kappa=B_\kappa\cup 4T_{\kappa-1}\), a disjoint union. The odd part \(B_\kappa\) is \(1+4\mathbb Z_2\) if \(\kappa=1\) and \(m_0\) is odd, and \(1+8\mathbb Z_2\) otherwise. This follows by considering \(X^2-4^\kappa m_0Y^2\) modulo 8 when \(X\) is odd. Varying the odd square \(X^2\) realizes each indicated coset. The even \(X\) give the factor \(4\). Propositions 6.4–6.9 now give the following exact masses:

| Base type | \(\mu_2(T_0)\) | \(\beta\) in \(\mu_2(T_\kappa)=1/6+\beta\,4^{-\kappa}\) for \(\kappa\ge1\) |
|---|---:|---:|
| \(m_0\equiv1\pmod8\) | \(3/4\) | \(13/12\) |
| \(m_0\equiv5\pmod8\) | \(2/3\) | \(1\) |
| \(m_0\equiv3\pmod4\) | \(1/2\) | \(5/6\) |
| \(v_2(m_0)=1\) | \(1/2\) | \(1/3\) |

For the first two base types, the unions in \(j\) describe, respectively, all valuations except \(1\) and all even valuations, with zero included. For the other types \(P\) has mass \(3/8\) in valuations \(0,1\) only, and the scaled sets are pairwise disjoint, giving mass \(1/2\). Beyond \(\kappa=1\) the recursion for the mass has fixed point \(1/6\). The rescaling by \(a\) preserves the measure but must also act on the translated arguments in the multi-point densities. For example, \(d=-4\) with \(f=x^2+y^2\) gives \(S_2=\{0\}\cup\{m:\text{the odd part of }m\text{ is }1\bmod4\}\) and \(\sigma_2=1/2\). The nonfundamental example \(d=-16\) with \(f=x^2+4y^2\) gives \(\sigma_2=1/4+(1/4)(1/2)=3/8\).

## Local regularity and singular-series convergence

Lemmas 5.17–5.18 and 6.10–6.11 imply
\[
 0\le \delta_h^{(\alpha)}(p)-\delta_h(p)
 \le k\,p^{c_p-1-\alpha},
 \qquad
 c_p=\begin{cases}1&p\ {\rm odd},\\3&p=2.\end{cases}
\]
At \(p=2\) with odd \(d\), \(c_2=1\) is enough. An elementary proof of the bounds is that, for \(m\ne0\) in \(S_p\), every \(m'\equiv m\bmod p^{v_p(m)+c_p}\) has \(m'/m\) a unit square. Scaling both coordinates in a representation of \(m\) by a square root represents \(m'\). Each class in the completion of \(S_p\) modulo \(p^\alpha\) which meets \(S_p\) at valuation \(\le\alpha-c_p\) is therefore contained in \(S_p\). All remaining classes lie in \(p^{\max(0,\alpha-c_p+1)}\mathbb Z_p\). Apply the resulting bound to each translate and take the union. This also covers repeated coordinates. Compactness of \(S_p\) gives measurability and the finite-level density interpretation.

Write \(D(h)=\prod_{i<j}(h_j-h_i)\) for distinct shifts. If \(p\) is odd inert and \(p\nmid D(h)\), the forbidden events \(a+h_i\notin S_p\) are disjoint, each of mass \(1/(p+1)\). Then \(\delta_h(p)=1-k/(p+1)\) and \(\lambda_h(p)=1+O_k(p^{-2})\). At any odd inert \(p\), \(\lambda_h(p)\le(1+1/p)^{k-1}\) by \(\delta_h(p)\le\sigma_p\), and \(\lambda_h(p)\ge1-k/p\) since all units are represented. At \(p\mid2d\), the one-point formulas give \(\sigma_p\ge1/6\). These bounds imply the absolute convergence of the nonzero factors in \(\mathfrak S_R(h)\) and
\[
 0\le \mathfrak S_R(h)\ll_{k,d}(\log\log(|D(h)|+3))^{k-1}.
\]
For the bound one estimates the product of \(1+1/p\) over primes dividing \(D(h)\) by the product over the first \(\omega(|D(h)|)\) primes, and uses Mertens' estimate. A vanishing factor gives singular series zero. This is Corollary 7.2.

## The CRT average and Theorem 7.3

For a finite abelian group \(G\) and \(T\subset G\), take \(a,h_1,\ldots,h_k\) independently uniform in \(G\). For fixed \(a\), the \(a+h_i\) are independently uniform, so the mean of \(\prod_i1_T(a+h_i)\) is \((|T|/|G|)^k\). Taking \(T=S_p\bmod p^\alpha\) gives \(\mathbb E_{h\bmod p^\alpha}\lambda_h^{(\alpha)}(p)=1\), including repeated coordinates. CRT multiplies these exact identities over distinct primes (Lemma 7.1).

For fixed \(d,R,k\), Theorem 7.3 states
\[
 \sum_{0<h_1<\cdots<h_k<H}\mathfrak S_R(h)
 =\frac{H^k}{k!}\left(1+O_{k,d}\!\left(\frac1{\log\log H}\right)\right)
 \qquad(H\to\infty).
\]
Here is the quantitative truncation in its proof. Set \(Y=c\log H\) for fixed \(0<c<1/2\), \(L=\log H(\log\log H)^k\), and \(\alpha_p=\lceil\log L/\log p\rceil\) for \(p\le Y\). The cutoff eventually contains every prime dividing \(2d\). At \(p>Y\) away from \(D(h)\), sum \(O_k(p^{-2})\). At \(p>Y\) dividing \(D(h)\), each factor is \(1+O_k(1/p)\) and there are \(O_k(\log H/\log\log H)\) such primes. The tail product is therefore \(1+O_k(1/\log\log H)\) uniformly for distinct tuples in \([0,H]^k\).

The product \(\Phi(h)=\prod_{p\le Y}\lambda_h^{(\alpha_p)}(p)\) is periodic in each coordinate modulo \(Q=\prod_{p\le Y}p^{\alpha_p}\), with \(\log Q\le\pi(Y)\log L+\sum_{p\le Y}\log p=(2+o(1))Y\). The local factor difference is \(O_k(p^{-\alpha_p})\) by the regularity bound and the lower bound \(1/6\) for the one-point mass. Products of any combination of exact and truncated factors at primes up to \(Y\) are \(O_{k,d}((\log\log H)^{k-1})\) by Mertens and the one-point upper bounds for the normalized factors. Telescoping the product makes the total replacement error \(O_{k,d}((\log\log H)^{-2})\) per tuple. Using additive estimates here allows local obstructions.

On a complete residue box \(\Phi\) has mean \(1\) exactly. Tiling the shift box with residues modulo \(Q\) gives total \(H^k+O_{k,d}(H^{k-1}Q(\log\log H)^{k-1})\). There are \(O_k(H^{k-1})\) tuples with a repeated or endpoint coordinate, and their removal costs at most this count times the finite-product supremum. On the surviving tuples restore the truncation and the tail. Positivity permits use of the uniform tail estimate relative to the sum of small-prime products. Finally divide by \(k!\) to pass from distinct ordered tuples to increasing tuples. This proves an arithmetic average of local models. The proof uses the prime number theorem, Mertens' estimate and the local bounds above, with no hypothesis about \(\rho_k\). Ford's corresponding prime argument uses the same complete residue box mechanism. [Ford, arXiv:1108.3861v2](https://arxiv.org/pdf/1108.3861v2)

## Factorial moments and conditional Poisson convergence

Fix \(\tau>0\) and \(y\) with \(y\rho(x)\to\tau\). For \(Y_R=\sum_{0<t\le y}1_E(n+t)\), §8 uses the exact identity
\[
 \mathbb E[(Y_R)_k]=\frac{x}{\lfloor x\rfloor}\,k!
        \sum_{0<h_1<\cdots<h_k\le y}\rho_k(h;x).
\]
Theorem 7.3 with \(H=\lfloor y\rfloor+1\) gives
\[
 k!\,\rho(x)^k\!\sum_{0<h_1<\cdots<h_k\le y}\mathfrak S_R(h)\longrightarrow\tau^k.
\]
Thus for each fixed \(k\) the exact remaining condition for the \(k\)-th genus factorial moment is
\[
 \sum_{0<h_1<\cdots<h_k\le y}
 \bigl(\rho_k(h;x)-\rho(x)^k\mathfrak S_R(h)\bigr)=o(1).
\]
This is a signed sum at the specified window lengths, equivalent to \(\mathbb E[(Y_R)_k]\to\tau^k\) given the unconditional local average. In normalized \(U(k)\) units the bound is \(o(y^k)\). Uniform absolute error from \(U(k)\) suffices because \(y\rho(x)=O(1)\). Theorem 8.1 needs only that order \(k\), while the method of moments in Theorem 1.2 needs all fixed orders. The Poisson law is moment determinate, so convergence of all these factorial moments gives the law of \(Y_R\). Theorem 1.1 then follows by coupling. Hypothesis \(U(1)\) is dispensable as a conjectural input. In the case \(d=-4\), the prior result of Freiberg, Kurlberg and Rosenzweig assumes averaged correlation asymptotics over dilates of bounded convex sets and also addresses nearest-neighbour gaps. [Freiberg–Kurlberg–Rosenzweig, arXiv:1701.01157](https://arxiv.org/abs/1701.01157)
