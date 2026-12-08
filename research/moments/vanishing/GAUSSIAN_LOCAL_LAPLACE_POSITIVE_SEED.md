# Local Laplace exponents give the positive regular seed

The [bounded regular reduction](../../../results/gaussian-boundary/bounded_regular_reduction.tex)
excludes purity once the zero-exponential summand \(M_0\) has a full
horizontal dual frame whose members take the seed to strictly positive
order (`lem:regularpositiveseed`). In the released paper that frame and
its positive orders are constructed family by family from scaled fixed
models. This note proves the frame and its positivity in one step when
every zero-level critical point of \(P\) is isolated. It uses Malgrange's
complex Laplace expansion for isolated singularities.

## Setting

Let \(n\ge2\), let \(P\in\mathbb C[x_1,\dots,x_n]\) have degree \(D\ge2\)
and leading form \(F_D\), and let \(q\) be the Gaussian quadratic. Put
\(\epsilon=1/t\) and \(S=tP-q=P/\epsilon-q\). Let \(M\) be the
exponential de Rham module of \(S\) over \(K=\mathbb C(t)\), that is,
\(K\otimes_{\mathbb C[t]}\mathbb C[t][x]\) modulo the relations
\((\partial_iS)B+\partial_iB\), with \(\nabla_t[A]=[\partial_tA+PA]\).
The formal Gaussian functional is \(J([A])=\mathbb E[Ae^{tP}]\in\mathbb C[[t]]\),
and \(P\) is *pure* exactly when \(J([1])=1\). After a finite cover
\(\rho=t^{-1/N}\) at infinity write
\(\widehat M=\bigoplus_Q M_Q\) for the formal exponential decomposition
and \(M_0\) for its zero-exponential summand. Write
\(\mathbb F=\mathbb C((\rho))(\log\rho)\).

Consider the hypotheses:

- **(H1)** Locally uniformly for small nonzero \(\epsilon\), \(S\) has a
  complex linear gradient lower bound outside a compact set
  (constants may depend on \(\epsilon\)).
- **(H2)** \(q_2(w)\ne0\) whenever \([w]\in\mathbb P^{n-1}\) and
  \(\nabla F_D(w)=0\).
- **(H3)** Every critical point of \(P\) with critical value \(0\) is an
  isolated critical point. Equivalently, the algebraic set
  \(Z=\operatorname{Crit}(P)\cap P^{-1}(0)\) is finite.

(H1) and (H2) are exactly the hypotheses of `prop:boundedregularrank`.

## Statement

**Theorem (LS1).** Assume (H1)–(H3). Then \(M_0\) has a full horizontal
dual frame over \(\mathbb F\) consisting of the formal asymptotic
expansions of local Laplace periods at the points of \(Z\). Every member
takes every polynomial marker \([A]\), in particular the seed \([1]\), to
a polynomial in \(\log\rho\) of degree at most \(n-1\) whose coefficients
lie in \(\rho\,\mathbb C[[\rho]]\).

**Corollary (LS2).** Under (H1)–(H3), \(P\) is not pure.
Consequently a pure \(P\) of degree at least two in \(n\ge2\) variables
violates (H1), (H2) or (H3): its gradient is not tame at infinity in the
stated sense, its leading form has an isotropic singular direction, or
it has a non-isolated critical point at level zero.

**Corollary (LS3).** Under (H1)–(H3), \(P\) is not safe. Indeed
\(\Phi_1(t)=\mathbb E[e^{tP}]\) is not a polynomial in \(t\). Hence
safety-to-purity holds vacuously for every phase satisfying
(H1)–(H3). A safe phase, and in particular a counterexample to
safety-to-purity, must violate (H1), (H2) or (H3).

LS2 follows from LS1 and the logarithmic form of
`lem:regularpositiveseed`. LS1 is local at \(Z\). It says nothing
about branches escaping to infinity. Those are excluded from \(M_0\) by
(H2) through `prop:boundedregularrank`.

## Imported input (verified in the primary source)

B. Malgrange, *Intégrales asymptotiques et monodromie*, Ann. Sci. ÉNS (4) 7
(1974), 405–430, [DOI 10.24033/asens.1274](https://doi.org/10.24033/asens.1274).
The printed pages were read from the Numdam scan.

- **§3–4 (pp. 409–415).** \(\varphi\) is holomorphic near \(0\in\mathbb C^n\), \(\varphi(0)=0\), with an
  isolated singularity. \(X=B_\varepsilon\cap\varphi^{-1}(T)\) is a Milnor
  representative. For \(\omega\in\Gamma(X,\Omega^{n-1}_{X/T})\) and a
  horizontal family \(\gamma(t)\) of \((n-1)\)-cycles,
  \(\int_{\gamma(t)}\omega=\sum C_{\alpha,q}t^\alpha(\log t)^q\) (4.7.1).
  Here \(\exp(2\pi i\alpha)\) is an eigenvalue of the monodromy (4.7.2),
  \(0\le q\le n-1\) (4.7.3), \(C_{\alpha,q}\ne0\Rightarrow\alpha>0\) (4.7.4),
  and the \(\alpha\) are bounded below (p. 415). The monodromy eigenvalues
  are roots of unity (p. 415, 1°), so every \(\alpha\) is rational.
- **§6 (pp. 419–423), \(n>1\).** \(X^-=X\cap\varphi^{-1}\{\operatorname{Re}t<0\}\),
  \(\Gamma\in H_n(X,X^-)\) and \(\psi\in\Gamma(X,\Omega^n_X)\). The integral
  \(\int_\Gamma e^{\tau\varphi}\psi\), \(\tau\to+\infty\), is defined up to
  exponentially decreasing terms and depends only on the class of
  \(\Gamma\) (p. 420). \(\partial:H_n(X,X^-)\to H_{n-1}(X(-1))\) is an
  isomorphism (p. 420). There is the expansion
  \(\int_{\gamma(t)}\psi/d\varphi=\sum d_{\alpha,q}t^\alpha(\log t)^q\)
  with (4.7.2), (4.7.3), and \(d_{\alpha,q}\ne0\Rightarrow\alpha>-1\) (6.2).
  Termwise Laplace integration (6.1) then gives
  \(\int_\Gamma e^{\tau\varphi}\psi=\sum d'_{\alpha,q}\tau^{-\alpha-1}(\log\tau)^q\)
  (6.3). The \(d'\) determine the \(d\) (p. 421). The expansion depends
  continuously on \(\psi\) for the \(\mathfrak m\)-adic topology (p. 421,
  via Prop. 5.3). The relations (6.4)–(6.5) hold, in particular
  \(\int_\Gamma e^{\tau\varphi}d\omega=-\tau\int_\Gamma e^{\tau\varphi}d\varphi\wedge\omega\)
  and \(\frac{d}{d\tau}\int_\Gamma e^{\tau\varphi}\psi=\int_\Gamma e^{\tau\varphi}\varphi\psi\).
- **Théorème 3.1 (p. 409).** The restriction of \(H^{n-1}(\varphi_*\Omega^\bullet_{X/T})\)
  to \(T^*\) is locally free and identifies with the sheaf of holomorphic
  sections of \(t\mapsto H^{n-1}(X(t),\mathbb C)\).

Only Malgrange's isolated-singularity statements are used. His
Théorème 1.1 (p. 406) treats real oscillatory integrals with arbitrary
critical sets and is not used.

## Proof of LS1

Fix a direction \(\theta\). Replacing \(P\) by \(e^{i\theta}P\) in what
follows, take \(t\to+\infty\) along that ray. All functionals below are
formal and do not depend on this choice once constructed.

**1. Local periods.** For \(x_0\in Z\), translate \(x_0\) to the origin
and apply §6 to \(\varphi=P\). By (H3) its singularity is isolated, and
\(P(x_0)=0\). Choose a Milnor representative \(X_{x_0}\) and let
\(\mu_{x_0}=\dim\mathcal O_{x_0}/(\partial P)\). For
\(\Gamma\in H_n(X_{x_0},X_{x_0}^-)\) and a polynomial \(A\) put
\(\psi_A=e^{-q}A\,dx\), which is holomorphic on \(X_{x_0}\). Define
\(F_\Gamma([A])\) as the asymptotic expansion of
\(\int_\Gamma e^{tP}\psi_A\).

**2. Positive orders.** By (6.2)–(6.3),
\(F_\Gamma([A])=\sum d'_{\alpha,k}t^{-\alpha-1}(\log t)^k\) with
\(\alpha>-1\) and \(0\le k\le n-1\). The \(\alpha\) lie in finitely many
classes modulo \(\mathbb Z\), since the classes are monodromy
eigenvalues. Let \(N\) clear the finitely many denominators, over all
\(x_0\in Z\). Then \(t^{-\alpha-1}=\rho^{N(\alpha+1)}\) with
\(N(\alpha+1)\) a positive integer, and \(\log t=-N\log\rho\). Since the
\(\alpha\) are bounded below,
\(F_\Gamma([A])\in\bigoplus_{k\le n-1}\rho\,\mathbb C[[\rho]](\log\rho)^k\).

**3. A horizontal functional on \(M\).** A relation
\((\partial_iS)B+\partial_iB\) is
\(e^{-tP}\,d\big(e^{tP}e^{-q}B\,\widehat{dx_i}\big)\) up to sign. By
Stokes, its period over \(\Gamma\) is a boundary integral over
\(\partial\Gamma\subset X^-\), which is exponentially small (p. 420).
Hence \(F_\Gamma\) vanishes on the relations of \(M\). It is
\(\mathbb C[t]\)-linear and extends \(K\)-linearly, expanding rational
coefficients at \(t=\infty\). By (6.5), together with the fact that
asymptotic expansions of holomorphic functions on a sector may be
differentiated termwise,
\(F_\Gamma(\nabla_t[A])=\partial_tF_\Gamma([A])\). Thus \(F_\Gamma\) is a
horizontal map \(M\to\mathbb F\) and extends to \(\widehat M\).

**4. It factors through \(M_0\).** The proof of `lem:regularpositiveseed`
shows that every horizontal map from a nonzero exponential summand
\(M_Q\) to \(\mathbb F\) vanishes. Hence \(F_\Gamma\) vanishes on
\(\bigoplus_{Q\ne0}M_Q\), and
\(F_\Gamma(a)=F_\Gamma(\pi_0a)\) for every \(a\).

**5. Independence at one point.** Suppose \(F_\Gamma([A])=0\) for every
polynomial \(A\). The functions \(e^{-q}A\) are \(\mathfrak m\)-adically
dense in \(\mathcal O_{x_0}\), because \(e^{-q}\) is a unit and
polynomials are dense. The expansion is \(\mathfrak m\)-adically
continuous (p. 421), so it vanishes for every \(\psi\in\Omega^n_{x_0}\).
The passage from \((d_{\alpha,q})\) to \((d'_{\alpha,q})\) in (6.1)–(6.3)
is termwise Laplace integration. For fixed \(\alpha\) it is triangular in
the logarithmic degree, with diagonal entries a nonzero multiple of
\(\Gamma(\alpha+1)\), which is nonzero for \(\alpha>-1\). Hence all
\(d_{\alpha,q}\) vanish, and the convergent series (6.2) gives
\(\int_{\gamma(t)}\psi/dP\equiv0\) for all \(\psi\). By Théorème 3.1 the
classes \(\psi/dP\) span \(H^{n-1}(X(t),\mathbb C)\) at each
\(t\in T^*\), so \(\gamma(t)=0\) by de Rham duality. Then \(\Gamma=0\),
since \(\partial\) is an isomorphism. Therefore the \(\mu_{x_0}\)
functionals \(F_\Gamma\), for \(\Gamma\) in a basis of
\(H_n(X_{x_0},X^-_{x_0})\cong H_{n-1}(X(-1))\), are \(\mathbb C\)-linearly
independent. The rank of this group is the Milnor number (Théorème 3.7,
p. 411).

**6. Independence across points.** Suppose \(\sum_{x_0\in Z}L_{x_0}=0\),
where each \(L_{x_0}\) is a combination of the functionals at \(x_0\).
Fix \(x_1\in Z\) and a polynomial \(B\). By continuity, for every \(m\)
there is \(K\) such that \(A\in\mathfrak m_{x}^K\) forces
\(L_x([A])\in\rho^m\mathbb F_{\ge0}\), for each of the finitely many
\(x\in Z\). By the Chinese remainder theorem choose polynomials \(A_K\)
with \(A_K-B\in\mathfrak m_{x_1}^K\) and \(A_K\in\mathfrak m_x^K\) for
\(x\ne x_1\). Then \(L_{x_1}([B])=L_{x_1}([B-A_K])-\sum_{x\ne x_1}L_x([A_K])\)
has \(\rho\)-order at least \(m\) for every \(m\), so it vanishes. By
step 5, \(L_{x_1}=0\).

**7. The count equals the regular rank.** By `prop:boundedregularrank`,
under (H1)–(H2), \(\operatorname{rank}M_0\) is the sum of the generic
local Milnor numbers of the bounded critical branches of \(S\) with
limiting \(P\) value zero. Such a branch satisfies
\(\nabla P(x(\epsilon))=\epsilon\nabla q(x(\epsilon))\to0\), so its limit
is a critical point of \(P\) at level zero, that is, a point of \(Z\).
Conversely, fix \(x_0\in Z\). The ideal \(I=(\partial_iP-\epsilon\partial_iq)\)
in \(\mathcal O_{(0,x_0)}\) of \(\mathbb C_\epsilon\times\mathbb C^n\) has
\(n\) generators, and \(V(I)\cap\{\epsilon=0\}=\{x_0\}\) near \(x_0\) by
(H3). Thus \(\mathcal O/I\) is a one-dimensional complete intersection,
hence Cohen–Macaulay, and it is finite over \(\mathbb C\{\epsilon\}\). A
finite Cohen–Macaulay module over this regular one-dimensional ring is
free. Its rank is the special fibre dimension \(\mu_{x_0}\) and also the
sum of the local lengths at the generic fibre. These lengths are the
Milnor numbers of the critical points of \(P-\epsilon q\), and hence of
\(S\), lying on branches tending to \(x_0\). Summing over \(Z\),
\(\operatorname{rank}M_0=\sum_{x_0\in Z}\mu_{x_0}\).

**8. Fullness.** The constants of \(\mathbb F\) are \(\mathbb C\) (shown
in the proof of `lem:regularpositiveseed`). Hence the horizontal maps
\(M_0\otimes\mathbb F\to\mathbb F\) form a \(\mathbb C\)-space of
dimension at most \(\operatorname{rank}M_0\). Steps 5–7 supply
\(\operatorname{rank}M_0\) independent ones, so they form a basis. They
are therefore a full horizontal dual frame, and \(M_0\) is trivial over
\(\mathbb F\). Step 2 gives the asserted seed values. \(\square\)

**Proof of LS2.** LS1 supplies the second hypothesis of
`lem:regularpositiveseed` over \(\mathbb C((\rho))(\log\rho)\). The
Gaussian setting supplies the formal hypotheses of `lem:seedfunctional`.
Hence \(J([1])\ne1\). \(\square\)

**Proof of LS3.** Suppose \(P\) is safe, so that
\(\Phi_A(t)=\mathbb E[Ae^{tP}]\in\mathbb C[t]\) for every polynomial \(A\).
Gaussian integration by parts,
\(\mathbb E[(t\partial_iP-x_i)Be^{tP}+\partial_iBe^{tP}]=0\), shows that
\(J([A])=\Phi_A\) is a well-defined \(\mathbb C[t]\)-linear map on the
polynomial classes. A \(\mathbb C[t]\)-torsion class \(m\) with
\(p(t)m=0\) has \(p\,J(m)=0\), hence \(J(m)=0\). So \(J\) extends to a
\(K\)-linear map \(M\to K\), and it is horizontal because
\(\partial_t\Phi_A=\Phi_{PA}\). Expand its values at \(t=\infty\). The
result is a horizontal map \(\widehat M\to\mathbb C((\rho))\subset\mathbb F\).
By step 4 it vanishes on \(\bigoplus_{Q\ne0}M_Q\). By step 8 its
restriction to \(M_0\) is a constant combination of the frame of LS1.
Hence \(\Phi_1=J([1])\) has strictly positive \(\rho\)-order. A polynomial
in \(t=\rho^{-N}\) with this property is zero, but \(\Phi_1(0)=1\).
\(\square\)

LS3 does not use `lem:seedfunctional`. Safety gives the functional on
the whole module with rational values, so no quotient extension is
needed.

## Sanity checks

- \(x_1x_2\), \(x_1^2+x_2^2+x_3^2\) and \(x^3+y^3+z^3\) satisfy
  (H2) and (H3), and their gradients are tame. LS2 says they are not
  pure, and indeed \(\mathbb E[P^2]\ne0\) in each case. LS3 says they are
  not safe. For instance, for \(x_1x_2\) the series
  \(\Phi_1=(1-t^2)^{-1/2}\) is not a polynomial.
- \((x_1+ix_2)^2\) and \((x_1+ix_2)x_3\) are pure. Their leading forms
  are singular along the isotropic direction \([1:i:0]\), where
  \(q_2=0\), so (H2) fails. The first also violates (H3).
- The exceptional pure cubic \(W+ZT-Z^3/2\) of the released paper has
  \(\nabla F_3=0\) on \(Z=0\), which contains the isotropic directions
  \(W=\pm iT\). So (H2) fails, as LS2 requires.

## Scope and remaining obligations

- **Application to the released paper's cases is not checked.** The paper
  verifies positive seeds family by family on reduced modules, sometimes
  after Gaussian elimination and with rational normalizations. LS1 is a
  statement about the original module. Replacing a paper case by LS1
  requires checking (H1)–(H3) for that \(P\). No case has been replaced,
  and the released paper is unchanged.
- **Non-isolated zero-level critical points (open).** Kashiwara proved
  that the roots of \(b_f\) are negative rational numbers for every
  nonzero holomorphic germ, with no isolatedness assumption
  (M. Kashiwara, Invent. Math. 38 (1976), 33–53, §1(b), p. 34, read in
  the scan). The positive \(V\)-filtration bound for the holomorphic
  delta section is recorded separately as
  `EXT-V-POSITIVE-HOLOMORPHIC-SEED`. Either could replace (H3). That
  needs a verified transfer from these \(\mathcal D\)-module statements to
  the asymptotic exponents of complex Laplace periods over relative
  rapid-decay cycles. It also needs a replacement for the multiplicity
  count of step 7. Neither is supplied here. M. Saito's sharper bound
  (Bull. SMF 122 (1994), 163–184: the roots of \(\tilde b_f(-s)\) lie in
  \([\alpha_f,n-\alpha_f]\), per the Numdam abstract) is not needed for
  positivity.
- **Escaping branches with zero action (open, the hard case).** When (H2)
  fails, branches can escape along isotropic singular directions of
  \(F_D\) with zero action and contribute to \(M_0\). LS1 gives no control
  there. All pure cases above are of this kind.
- **Resurgence (unexplored).** Stokes constants as intersection numbers
  of Lefschetz thimbles (Pham's descent of saddles) are a possible
  analytic description of the escaping contributions. No statement from
  that theory is used or verified here.
