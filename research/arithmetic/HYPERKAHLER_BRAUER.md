# Uniform Brauer bounds for hyperkähler varieties

Let \(X/K\) be a smooth projective geometrically irreducible symplectic
variety over a number field of degree at most \(D\). Fix a complex
embedding to specify its deformation type \(\tau\). Use cohomological
Brauer groups, \(G_K=\operatorname{Gal}(\bar K/K)\) and
\(\operatorname{Br}_0(X)=\operatorname{im}\operatorname{Br}(K)\).
Write
\[
 b=b_2(X),\qquad \rho=\operatorname{rk}\operatorname{NS}(\bar X),
 \qquad w_\tau=|H^3(X(\mathbb C),\mathbb Z)_{\rm tors}|.
\]
For \(b>3\) let \(\delta\) be the absolute determinant of the integral
Beauville–Bogomolov lattice, doubling the pairing first if it is odd.
These topological inputs \(b,w_\tau,\delta\) are constant in a deformation
type by smooth proper local triviality and deformation invariance of the
form. The Picard rank may vary.

**Theorem (Uniformity in every deformation type).**

With the functions below, simultaneously at all primes,
\[
 \begin{aligned}
 |\operatorname{Br}(\bar X)^{G_K}|&\le w_\tau B(D),\\
 |\operatorname{Br}(X)/\operatorname{Br}_0(X)|
 &\le |\operatorname{GL}_{b-2}(\mathbb F_3)|^{\rho-1} w_\tau B(D).
 \end{aligned}                                                    \tag{1}
\]
There are no CM, polarization degree or reduction hypotheses. An ample
bundle over \(K\) may be chosen arbitrarily. Use Mathlib's Ackermann
function as in the [K3 bound](UNIFORM_K3_BRAUER.md).

* For \(b>3\) take
  \[
    g=2^{2+8b},\quad m_0=(96\delta)^{b^2},\quad
    a=\operatorname{ack}(6,2g+9),\quad
    R=\left\lfloor\sqrt{2^{4g}(a m_0D)^a}\right\rfloor,\qquad
    B(D)=\delta(gR)^{b-\rho}.                                      \tag{2}
  \]
  Thus one can take \(A_\tau=a(b-1)/2\) and
  \(C_\tau=w_\tau\delta\big(g\,2^{2g}(a m_0)^{a/2}\big)^{b-1}\)
  for the geometric bound. Only the ground-field endomorphism
  discriminant in dimension \(2g\) is used.
* If \(b=3\), put \(a_1=\operatorname{ack}(6,10)\),
  \(J=2^{2^{2a_1}}\) and take
  \[
             B(D)=(2a_1 JD)^{2a_1}(1152D^2)^2.                     \tag{3}
  \]
  This separate rank-two argument uses the geometric endomorphism
  discriminant in dimension one. It makes no existence assertion about
  such varieties. The Hodge numbers give \(b\ge3\) and
  \(1\le\rho\le b-2\).

Here are the inputs for the four families, from
[Song, Theorem 3.1, Table 1](https://arxiv.org/pdf/2101.04791v2#page=9).
In the two series \(n\ge2\) is fixed. The surface case also satisfies
(2), with a much smaller dimension available in the K3 bound.

| Type | \(b\) | \(\delta\) | Largest power of \(gR\) needed |
|---|---:|---:|---:|
| \(K3^{[n]}\) | 23 | \(2(n-1)\) | 22 |
| \(\mathrm{Kum}_n\) | 7 | \(2(n+1)\) | 6 |
| OG6 | 8 | 4 | 7 |
| OG10 | 24 | 3 | 23 |

[Fu–Li–Takamatsu–Zou, v2, Corollary 1.12](https://arxiv.org/pdf/2203.10391v2#page=7)
give both uniformities for CM varieties with \(b\ge4\). Their proof
on pp. 37–38 uses the CM finiteness theorem and a bound for forms.
Here the strategy for \(b>3\) is to compare the geometric Brauer group
with one built from a **unimodular ambient lattice**. The kernel costs
at most \(\delta\) in order, even when the transcendental discriminant
is large. A torsion map on one abelian variety then detects the entire
order of a class up to a trace factor. No bound on ample squares,
wall divisors, monodromy indices, automorphism kernels or heights enters.

Both branches use the external Alpöge–Anonymous–Claude project 01
theorem in Sutherland's edition, with [retained statement](sources/alpoge-project-01/AbelianVarietyEndomorphismRings.lean)
and [statement comparison and proof links](UNIFORM_K3_BRAUER.md#the-import-and-the-existing-implication).
In dimension \(j\) and field degree at most \(d\) it gives an upper
bound \((c_j d)^{c_j}\), \(c_j=\operatorname{ack}(6,j+9)\), on the
absolute regular trace discriminant of either endomorphism ring.
Indeed the order in the statement is isomorphic as a ring to the
endomorphism ring in question, so the trace of left multiplication
and its determinant transfer. The formulas are theoretical, even for
the smallest dimensions. Given the topological data they require no
further constants depending on the deformation type.

## The two integral comparisons

Let \(L=H^2(X(\mathbb C),\mathbb Z(1))\),
\(N=\operatorname{Pic}(\bar X)=\operatorname{NS}(\bar X)\),
\(Q=L/N\). Use the étale actions on all completions by comparison.
Simple connectedness gives torsion-free \(L\) and \(H^1(\mathcal O)=0\).
The exponential sequence and Lefschetz \((1,1)\) identify \(N\) with
the primitive sublattice of integral Hodge classes, compatibly with
étale Chern classes as in [FLTZ, (2.5)–(2.6)](https://arxiv.org/pdf/2203.10391v2#page=11).
For a free lattice \(V\) with these local actions write
\(V_{\rm div}=V\otimes\mathbb Q/\mathbb Z\), with the corresponding
action on each primary component.

**Lemma (Cohomology and gluing).**

There is a \(G_K\)-stable inclusion \(Q_{\rm div}\subset\operatorname{Br}(\bar X)\)
of index \(w_\tau\). For \(b>3\) put \(T=N^\perp_L\), and
\(T^\vee=\operatorname{Hom}(T,\mathbb Z)\). The pairing induces
\[
 Q\hookrightarrow T^\vee,\qquad
 H=T^\vee/\operatorname{im}Q,\qquad |H|\mid\delta .
\]
On divisible groups it induces a surjection with kernel of order
\(|H|\). At level \(m\) the kernel of \(Q/m\to T^\vee/m\) is \(H[m]\).

**Proof.** For each \(m\ge1\), the coefficient sequence and comparison give
\(0\to L/m\to H^2_{\rm et}(\bar X,\mu_m)\to
H^3(X(\mathbb C),\mathbb Z(1))[m]\to0\), using primary components
with their étale actions. Kummer quotients the middle term by \(N/m\).
For \(m\mid m'\) the transition on \(Q/m\) is multiplication by \(m'/m\),
and on the last group it is inclusion, by naturality of the connecting
map. Taking the direct limit gives the first assertion since the cohomological
Brauer group is torsion. In particular
the free rank of \(H^3\) contributes nothing. There is no need to split
the sequence equivariantly or to lift fixed points from its last term.

The form on \(N\) is nondegenerate by the hyperkähler Hodge index
theorem, so \(T^\perp_L=N\). Restriction \(L^\vee\to T^\vee\) is onto
because \(T\) is primitive. Thus \(H\) is a quotient of \(L^\vee/L\).
Reduction gives the claimed kernel by the snake lemma, and the map on
rational spaces is an isomorphism identifying its two integral lattices
up to index \(|H|\). This proves the divisible-group assertion.
In particular \(T\subset Q\subset T^\vee\) under rational identification.
The first index is \([L:N\oplus T]\), which need not divide \(\delta\).
Only the second index is charged in (2). \(\square\)

It suffices for (1) to bound \(|Q_{\rm div}^{G_K}|\) by \(B(D)\).
Indeed geometric restriction embeds the quotient by \(\operatorname{Br}_1\)
into the geometric invariants. Hochschild–Serre embeds
\(\operatorname{Br}_1/\operatorname{Br}_0\) into \(H^1(K,N)\).
The image \(G\) on \(N\) is finite and injects modulo 3 since the
principal level-three subgroup has no torsion. Hence \(|G|\) divides
\(h=|\operatorname{GL}_{b-2}(\mathbb F_3)|\). Inflation-restriction
gives \(H^1(K,N)=H^1(G,N)\) by torsion-freeness and continuity.
It is killed by \(h\) and is the quotient of \((N/hN)^G\) by
\(N^G/hN^G\). A primitive fixed ample direction supplies at least
\(h\) elements of the latter, giving the factor \(h^{\rho-1}\).

## Detecting classes on the ambient lattice

**Proposition (Ambient bound).**

For \(b>3\), over the field \(F\) below,
\[
 \exp((T^\vee_{\rm div})^{G_F})\le g R,\qquad
 |(T^\vee_{\rm div})^{G_F}|\le(gR)^{b-\rho}.
\]

**Proof.** We specify the integral data from the
[uniform level-three construction](HYPERKAHLER_SHAFAREVICH.md#a-single-ambient-lattice-and-a-bounded-field).
Take any ample class over \(K\), let \(P\) be its orthogonal complement
and embed \(P\) primitively in \(\Sigma=U^2\oplus E_8(-1)^b\).
Use the field cut out by \(L/(96\delta)L\). Then \([F:K]\le m_0\).
The construction applies after choosing any finite set outside which
\(X\) has a smooth projective model. Its degree estimate is independent
of that set. Here are the features of its proof needed for Brauer groups.

1. For a Galois element \(u\) over \(F\), extend its action on \(P\)
   rationally by the identity on the added complement. Every local
   functional on \(P\) lifts to \(L^\vee\). Projection of that lift
   differs from it only along the fixed ample line, so
   \((u-1)P^\vee\subset96P\) locally, using
   \(\delta L^\vee\subset L\). This handles the gluing to \(\Sigma\)
   even at primes dividing the ample square. The extended action on
   \(\Sigma\) is integral and trivial modulo 96.
2. The oriented period comparison and the spin lift in that proposition
   give \(A/F\) of dimension \(g\) with
   \(W=H_1(A(\mathbb C),\mathbb Z)=C^+(\Sigma,-(\ ,\ )/2)\),
   using \(v^2=-(v,v)/2\) in the Clifford algebra. On completions
   the Tate action is left multiplication by spin similitudes whose
   conjugation on vectors is the extended action in step 1. This uses
   the integral frames at finite coordinate 1 in the level tower.
   It requires \(b>3\) for the abelian motive input.
3. \(T\) is primitive in \(P\), hence in \(\Sigma\). Set
   \(C=T^\perp_\Sigma\). Rationally \(C\) is the added complement
   plus the algebraic part of \(P\), by Lefschetz \((1,1)\).
   The action on \(N\) is trivial over \(F\) by primitivity and
   level three. Thus \(C\) is fixed pointwise, including any
   integral glue. Unimodularity gives an isomorphism
   \(\Sigma/C\simeq T^\vee\) equivariant over \(F\) on completions.

Take \(f=e+e'\) for a hyperbolic basis in the first \(U\).
For \(v\in\Sigma\) let \(\phi_v(x)=vxf\) on \(W\). This is equivariant
under conjugation on operators since right multiplication commutes
with the left action. The analogous Hodge action rotates the period
plane and fixes its complement. For \(\beta(x,y)=\operatorname{Tr}_W(xy)\),
\[
                   \beta(\phi_v,\phi_z)=g(v,z).                    \tag{4}
\]
Indeed \(f^2=-1\), and \(\phi_v\phi_z=-L_{vz}\), where \(L_{vz}\)
denotes left multiplication. Cyclicity and \(vz+zv=-(v,z)\) give
(4) since \(W\) has rank \(2g\). This integral identity precedes
any reduction modulo an even integer.

Put \(E=\operatorname{End}_F(A)\subset\mathcal L=\operatorname{End}_{\mathbb Z}(W)\)
and \(d=|\det(\beta|_E)|\). Then
\[
                  \phi(C)\subset E,\qquad \phi(T)\perp E .          \tag{5}
\]
For the first inclusion the operators commute with the complex
structure, hence give abelian endomorphisms by complex uniformization.
They descend first to \(\bar F\) by rigidity, then to \(F\) by
equivariance, step 3 and faithfulness on the Tate module. For the
second assertion, pairing \(\phi_v\) with a Hodge endomorphism defines
a rational Hodge functional on \(\Sigma\), represented by a vector
of \(C_{\mathbb Q}\). This also follows from the
[Clifford trace calculation](HYPERKAHLER_SHAFAREVICH.md#the-trace-determinant-without-reduction-hypotheses).

The trace pairing on \(E_{\mathbb Q}\) is nondegenerate by semisimplicity
up to \(F\)-isogeny and faithfulness on homology. Write \(\pi\) for
orthogonal projection onto this subspace. Inverting its trace matrix
gives \(d\pi(\mathcal L)\subset E\). Thus (5) gives a well-defined
integral map
\[
 J_0:\Sigma/C\longrightarrow\mathcal L,\qquad
 [v]\longmapsto d(1-\pi)\phi_v,\qquad
 \beta(J_0[v],\phi_z)=dg(v,z)\quad(z\in T).
\]
It is equivariant on completions since conjugation preserves trace
and fixes \(E\). In particular we can apply it modulo \(m\) to a
fixed class without choosing a fixed lift.

Take any element of exact order \(m\) in \((T^\vee_{\rm div})^{G_F}\).
It gives a fixed \([v]\in(\Sigma/C)/m\) of that order. Then
\(J_0[v]\bmod m\) is a \(G_F\)-map \(u:A[m]\to A[m]\) on homological
torsion. Let \(t\) be its order modulo reductions of \(E\). Pairing
\(tJ_0[v]\) with every \(\phi_z\) gives \(m\mid dgt\), since the
functional \((v,-)|_T\bmod m\) has order \(m\).

Apply the [graph estimate and trace comparison](UNIFORM_K3_BRAUER.md#one-determinant-for-the-projection-and-the-graph)
to \(Z=(A\times A)/\{(x,-u(x)):x\in A[m]\}\).
This is an abelian variety over \(F\) because the graph is defined
over \(F\). For the homological trace discriminant \(\Delta_F\),
[Pineda Montoya, Lemma 4.1 and Theorem 4.3](sources/pineda-montoya-hexagon2612.02301v1.pdf)
give
\[
 t^2d^4=t^2\Delta_F(A\times A)\mid\Delta_F(Z)
               \le 2^{4g}(a m_0D)^a.                             \tag{6}
\]
Indeed the graph represents the extension of order \(t\), and
the two diagonal and two opposite off-diagonal blocks of the product
give four copies of the determinant \(d\) in absolute value.
On split matrix blocks of sizes \(s_i\) and homology multiplicities
\(r_i\) for \(Z\), the regular trace is \(s_i\) times matrix trace,
the homological trace \(r_i\) times. The base-two logarithm of the
determinant ratio is
\(\sum s_i^2\log_2(r_i/s_i)\le\sum s_i r_i=4g\).
This explains (6) from the ground-field branch in dimension \(2g\).

Now \(td^2\le R\), so \(m\le gR\) for the **whole order**, including
composite \(m\). All elements are killed by
\(\operatorname{lcm}(1,\ldots,gR)\), giving finiteness inside a divisible
group of rank \(b-\rho\). The exponent is realized by one element
and is therefore at most \(gR\). This proves the proposition.
Restriction from \(G_K\) to \(G_F\) can only enlarge the fixed subgroup.
The gluing lemma now gives (2). \(\square\)

## The case of second Betti number three

**Proposition (Rank-two bound).**

When \(b=3\), every finite subgroup of \(Q_{\rm div}^{G_K}\) has
order at most (3). Thus (3) bounds the full fixed subgroup as well.

**Proof.** Here \(\rho=1\). The algebraic line is fixed, being spanned
by an ample class \(h\) over \(K\). Identify \(V=Q_{\mathbb Q}\)
with the rational primitive complement to \(h\) using
\(\int_X xyh^{\dim X-2}\). The form on this plane is positive definite
by the Hodge–Riemann relations, since its Hodge types before twisting
are \((2,0),(0,2)\). It is preserved on every completion by cup product
and trace. We will use the actual lattice \(Q\) for torsion.

Let \(E=\mathbb Q(\sqrt{-\det V})\), an imaginary quadratic field,
and \(\Delta=|\operatorname{disc}E|\). A rational diagonalization
identifies the plane up to scaling with the norm form on \(E\).
Consequently its special orthogonal group over any completion acts by
multiplication by norm-one elements of the quadratic algebra. Indeed
after matching the image of 1, an orientation-preserving isometry fixing
1 fixes its orthogonal line pointwise.

The determinant characters agree at every prime by smooth proper base
change, [Deligne, Weil I, (1.6)](sources/deligne-weil-I.pdf) at common
good primes and Chebotarev. We may spread out with a projective smooth
model away from finitely many places. Kill this one sign and adjoin
\(E\), obtaining \(F\supset K\) with \(d=[F:E]\le 2D\).
On \(G_F\) all these representations have values in the norm-one torus.
At any one auxiliary prime \(l\) the image is infinite. Otherwise after a
finite extension \(H^2_{\rm et}(1)\) would be trivial. At a completion
above \(l\), de Rham comparison for smooth proper varieties gives
nonzero graded pieces in degrees \(-1,1\) even after that extension,
whereas a trivial representation has only degree zero. See
[Scholze, v2, Theorem 1.6 and Corollary 1.8](https://arxiv.org/pdf/1205.3463v2#page=4)
on the proper analytification with constant coefficients, using proper
comparison and coherent GAGA.

*Frobenius in prescribed ray classes.* Let \(U\subset Q_{\rm div}^{G_K}\)
be finite of order \(n\), and define
\[
 m=\prod_{p^e\parallel n}p^{k_p},\qquad
 k_p=\begin{cases}
 \lceil e/2\rceil & p\nmid\Delta,\\
 \lfloor e/2\rfloor & p\mid\Delta .
 \end{cases}
 \qquad n\mid\Delta m^2.                                          \tag{7}
\]
Write \(C_m\) for the ray class group of \(E\) modulo \(m\mathcal O_E\),
including \(C_1=\operatorname{Cl}(E)\). By
[Milne, Class Field Theory, V.3.5–3.6](sources/milne-cft403.pdf),
the image \(B_m\) of \(G_F\) in \(C_m\) under Artin reciprocity has
index at most \(d\). We claim
\[
                 B_m\subset C_m^{\,c},                            \tag{8}
\]
where \(c\) is complex conjugation acting on ideals.

For each class in \(B_m\) choose a prime \(v\) of \(F\) mapping to it
with absolute residue degree one at a rational prime \(p\) away from
\(ln\Delta\) and the bad places, and with Frobenius of infinite order
on \(V_l\). To justify this simultaneous choice, the preimage of the
class is a coset of an open subgroup and has infinite image at \(l\).
The torsion in \((E\otimes\mathbb Q_l)^\times\) is finite. Avoid it
on a nonempty open subset of this coset, then prescribe a finite
Galois quotient on which these conditions hold. They are conjugacy
invariant since both images are abelian. By
[Chebotarev, Lenstra, Theorem 3.1](sources/lenstra-chebotarev-density-notes.pdf)
the resulting primes have positive density, whereas higher residue
degrees contribute a bounded Dirichlet series at 1. Use arithmetic
Frobenius for the Artin map. Passing to the inverse for cohomology
preserves the trace and order in the norm-one torus.

Write \(v|_E=\mathfrak p\), so \(p\) splits in \(E\) and the Frobenius
in the ray group is \([\mathfrak p]\), since the relative residue
degree is one. On \(V\) the geometric Frobenius polynomial is
\(x^2-sx+1\) with \(s\in\mathbb Q\), independent of the completion
away from \(p\), by Deligne after removing the ample line and twisting.
Its roots are distinct by the infinite-order condition. Their field
is \(E\). In fact at every prime \(q\ne p\) split in \(E\) both roots
belong to \(\mathbb Q_q\), and at every inert \(q\ne p\) they are
conjugate and distinct in \(E_q\) by the norm-one description.
Another quadratic field, or rational roots, would contradict these
splitting conditions by Chebotarev.

For either root \(\lambda\), \(p\lambda\) and \(p\lambda^{-1}\)
are algebraic integers by the untwisted degree-two cohomology.
Thus the valuations of \(\lambda\) vanish away from \(p\), and over
\(p\) are opposite and at most one in absolute value. They cannot both
vanish since units of \(\mathcal O_E\) have finite order. Exchange the
roots if necessary to get
\[
                        (\lambda)=\mathfrak p/\bar{\mathfrak p}.
\]
For \(q^e\parallel n\), the \(q\)-part of \(U\) lies in the kernel of
\(1-\operatorname{Frob}_v\) on \(Q\otimes\mathbb Q_q/\mathbb Z_q\).
The order of this kernel is
\(q^{v_q(N_{E/\mathbb Q}(1-\lambda))}\) by Smith normal form on
\(Q\otimes\mathbb Z_q\). Hence the valuation is at least \(e\).
Since \(1-\bar\lambda=-(1-\lambda)/\lambda\), we have
\((1-\lambda)^2\in q^e(\mathcal O_E\otimes\mathbb Z_q)\).
At unramified primes this gives divisibility by \(q^{\lceil e/2\rceil}\)
in every factor. At ramified primes it gives at least \(e\) powers of
the uniformizer, hence \(q^{\lfloor e/2\rfloor}\), including at 2.
Consequently \(\lambda\equiv1\bmod m\) locally at all primes of the
modulus. This proves (8).

*Bounding the modulus.* The image of \(1-c\), i.e. \(x\mapsto x/\bar x\),
on \(C_m\) has size at most \(d\). Restrict to principal ideals of
elements prime to \(m\). On \(A_m=(\mathcal O_E/m)^\times\) their
ratios map into \(C_m\) with kernel on the ratios of size at most six,
since the only ambiguity in a generator is a global unit. Hence
\[
               |A_m|/|A_m^c|\le 6d .
\]
Locally modulo \(q^k\), \(k>0\), the number of units is at least
\(\varphi(q^k)^2\) by the split, inert and ramified residue counts.
For a basis \(1,\omega\), a fixed \(x+y\omega\) requires \(2y=0\)
and \(y\operatorname{Tr}(\omega)=0\) modulo \(q^k\).
At odd primes there are exactly \(\varphi(q^k)\) fixed units.
At 2 at most two values of \(y\) occur, each allowing at most
\(2^{k-1}\) unit values of \(x\) when the trace is even, since then
2 ramifies and the residue field is binary. For odd trace \(y=0\).
Thus \(|A_m^c|\le2\varphi(m)\) and \(\varphi(m)\le12d\).
The local factors give \(m\le 2\varphi(m)^2\) (only \(2^1\) needs
the factor two), so \(m\le1152D^2\).

*Bounding the ramified loss.* The natural map \(C_m\to C_1\) is onto since
every ideal class has a representative prime to the modulus. Conjugation
acts on \(C_1\) by inversion, so (8) bounds the number of squares in
the ordinary class group by \(d\). Its two-torsion is
generated by ramified primes. Indeed conjugation inverts classes,
and for a fixed class with \(\bar{\mathfrak a}=(u)\mathfrak a\)
we have \(u\bar u=1\) by norms. Writing \(u=z/\bar z\) by Hilbert
90 makes \((z)\mathfrak a\) conjugation-invariant. Split pairs and
inert primes contribute principal ideals. Thus
\[
 h_E\le d\,2^{\omega(\Delta)}\le d J\Delta^{1/(2a_1)},
\]
where \(\omega\) counts distinct primes. Charge 2 to \(p^{1/(2a_1)}\)
for \(p\ge 2^{2a_1}\) and use \(J\) for all smaller primes.

An elliptic curve with geometric endomorphism ring \(\mathcal O_E\)
exists over a field of degree at most \(h_E\). Indeed the lattice
\(\mathcal O_E\) gives one over \(\mathbb C\), all its conjugates
have that same endomorphism ring, and the ideal classes give just
\(h_E\) possible \(j\)-invariants by
[Milne, Modular Functions and Modular Forms, 12.6–12.8](sources/milne-modular-functions-131.pdf).
Take a Weierstrass model over the field of \(j\). Rigidity preserves
the ring over the algebraic closure. Its regular trace discriminant
is \(\Delta\) in absolute value, so the geometric branch gives
\[
 \Delta\le(a_1h_E)^{a_1}\le(a_1 d J)^{a_1}\sqrt{\Delta}.
\]
Now (7) proves (3). Any finite set of invariants generates a finite
subgroup, so the same bound holds for all invariants. \(\square\)

For comparison, [Schütt, Theorem 15 and Corollary 16](https://arxiv.org/pdf/math/0612396v2)
relate the genus of a singular K3 transcendental lattice to the field
of definition via singular abelian surfaces, assuming that field
contains the CM field and is Galois over it. Here (8) uses the
rank-two compatible system directly, with a modulus determined by a
finite subgroup of the Brauer group.

## A generalized Kummer fourfold at 2 and 3

For the entire \(\mathrm{Kum}_2\) deformation type we have
\(L=U^3\oplus\langle-6\rangle\) and \(w_\tau=1\). The latter uses
[Kapfer–Menet, erratum, Theorem 1](https://arxiv.org/pdf/1907.07031v1),
which treats dimension four. In particular their Lemma 2 uses a
degree-three cover to exclude prime-to-three torsion and Lemma 3
handles three via the alternating subgroup cover. The free third Betti
number is eight. We use no blanket torsion-freeness assumption in
higher dimension.

**Proposition (A cyclic six-isogeny example).**

Take \(E_0/\mathbb Q:y^2=x^3-x+1\), any cyclic subgroup \(C_6\) of
order six, \(K=\mathbb Q(C_6)\) its field of definition as a subgroup,
and \(E_1=E_0/C_6\). For \(X=K_2(E_0\times E_1)\), the zero fibre of
summation on the Hilbert scheme of three points, \([K:\mathbb Q]=12\)
and
\[
  \operatorname{Br}(\bar X)^{G_K}[2^\infty]\simeq(\mathbb Z/2)^2,
  \qquad
  \operatorname{Br}(\bar X)^{G_K}[3^\infty]=0.                      \tag{9}
\]
In contrast, \((T_{\rm div})^{G_K}\) has primary parts
\(\mathbb Z/4\) and \(\mathbb Z/3\), respectively. The map from
these two parts to the geometric Brauer group is zero.

**Proof.** First the joint image on \(T_2 E_0,T_3 E_0\) over
\(\mathbb Q\) is the full product of general linear groups.
The discriminant is \(-16\cdot23\) and \(j=-6912/23\). At 23
the Tate parameter has valuation one by
[Tate, (17)–(18), Theorem 1 and the description of torsion](sources/tate-nonarchimedean-uniformization.pdf).
Indeed inversion of the \(j\)-series gives the parameter, and the
possible quadratic twist is unramified since both discriminants have
valuation one (an odd-valuation twist changes this by six modulo twelve).
Over the maximal unramified extension the roots of unity of order
\(2^i3^j\) are present. Adjoining a \(2^i3^j\)-th root of the parameter
has full degree by its valuation. Thus inertia gives the full product
of upper unipotent groups in suitable bases, independently at 2 and 3.

Counting points at 3 and 5 gives 7 and 8, respectively. The resulting
Frobenius polynomials \(x^2+3x+3\) modulo 2 and \(x^2+2x+5\) modulo 3
are irreducible. At each prime the inertia line therefore has a
conjugate distinct modulo that prime. Conjugate the unipotents supported
in just that factor. In a basis of the two lines we have both elementary
subgroups in full, generating \(\operatorname{SL}_2(\mathbb Z_\ell)\)
by row operations over the local ring. The joint determinant is
surjective by the Weil pairing and cyclotomy. This proves the image
claim and the degree \(3\cdot4\) by counting possible pairs of lines.
It also implies \(\operatorname{End}_{\bar K}E_0=\mathbb Z\), since a
geometric endomorphism centralizes an open subgroup on the Tate module,
whose centralizer consists of scalars. Equivalently use the nonintegral
\(j\) and [Milne, Corollary 12.15](sources/milne-modular-functions-131.pdf).
The isogeny generates \(\operatorname{Hom}_{\bar K}(E_0,E_1)\) since
this has rank one and its degree six is square-free.

By [Kapfer–Menet, Proposition 5.12, Notation 5.13 and Proposition 6.1](https://arxiv.org/pdf/1607.03431v2#page=13)
the second lattice is the orthogonal sum of \(H^2(E_0\times E_1)\)
and the algebraic exceptional direction of square \(-6\).
The comparison is equivariant. The inclusion there uses the incidence
correspondences and restriction to the zero fibre, defined over \(K\),
and the exceptional class is half a fixed divisor. Equivariance over
the rationals suffices for these integral maps of free lattices, also
at 2. In \(H^2(1)\) the two factor classes split off \(U\).
The remaining Künneth summand is
\(\operatorname{Hom}(H_1(E_0),H_1(E_1))\) by elliptic duality,
with the Tate modules at finite primes. In oriented symplectic bases
its square is \(-2\det\) by the exterior product. Its integral Hodge
classes are exactly the homomorphisms of elliptic curves.
Choose Smith bases so the isogeny is \(P=\operatorname{diag}(1,6)\).
Thus \(N=U\oplus\langle-12\rangle\oplus\langle-6\rangle\), and on the
mixed block
\[
 \begin{array}{ll}
 T=P^\perp: &\begin{pmatrix}x&y\\z&-6x\end{pmatrix},\\[3pt]
 Q=M_2(\mathbb Z)/\mathbb Z P:
  &\begin{pmatrix}0&y\\z&w\end{pmatrix}.
 \end{array}
\]
Here \(Q=T^\vee\) since the mixed block is unimodular. The natural
map \(T\to Q\) has \(w=-12x\), with the other entries unchanged.

For \(\ell=2,3\) the stabilizer over \(K\) runs through
\[
 u=\begin{pmatrix}a&6b'\\c&d'\end{pmatrix}\in
 \operatorname{GL}_2(\mathbb Z_\ell),\qquad
 u'=PuP^{-1}=\begin{pmatrix}a&b'\\6c&d'\end{pmatrix}.
\]
Indeed the kernel line is the second coordinate modulo \(\ell\).
A matrix \(M\) is fixed modulo \(\ell^k\) in \(Q\) exactly when
\(u'M-Mu\) is a scalar multiple of \(Pu\) at that level for every
\(u\). In \(T\) the difference must vanish. The diagonal
\((-1,1)\) forces \(2y=2z=0\) in \(Q\). The upper elementary matrix
with entry 6 gives \(w=6z=0\). Conversely these conditions suffice.
The off-diagonal entries of the difference vanish since \(a,d'\)
are units and agree modulo 2, and the diagonal is
\((b'z-cy,0)\), obtained using scalar \((b'z-cy)/a\).
For \(T\) the upper and lower elementary matrices with entries 6 and
1 give \(z=y=0\) and \(12x=0\), sufficient by direct multiplication.
Passing to the limit proves (9) and the assertions for \(T\).
In particular, replacing \(Q\) by \(T\) would predict a spurious
fixed class at three. \(\square\)

### Testing the other index

For a natural fourfold the exceptional class is algebraic, so the
example tests the first index in \(T\subset Q\subset T^\vee\).
To test the second separately use the same deformation lattice with
the primitive rank-one marking
\(N=\mathbb Z h_s\), \(h_s=s(e+6f)+v\) in
\(U\oplus\mathbb Z v\), \(v^2=-6\), \(s=1,2,3,6\).
These are positive lattice examples without a field-of-definition
claim. Suppress the two untouched hyperbolic planes. In \(Q\) use
\(e,f\), and in \(T\) use \(e-6f,(6/s)f+v\). The pairing matrix
with rows indexed by \(T\) is
\[
              \begin{pmatrix}-6&1\\6/s&0\end{pmatrix}.
\]
Consequently \(H\) is cyclic of order \(6/s\), realizing all four
possibilities including the full loss six. Reduction at level \(m\)
has kernel of order \(\gcd(m,6/s)\), even though the lattice map is
injective. For \(s=1\) these kernels have orders 2 and 3 at levels
4 and 9 respectively.

### Exact checks and review scope

Run `python3 research/arithmetic/check_hyperkahler_brauer.py` at the
repository root (Python 3.12.3, standard library). The
[checker](check_hyperkahler_brauer.py) counts the two reductions of
\(E_0\), enumerates fixed classes by direct matrix action at levels
2, 4, 8, 3, 9 and 27, checks the natural map and tests the four
markings at those levels and 36. It finds fixed group orders
\(4,4,4,1,1,1\) for \(Q\) and \(2,4,4,3,3,3\) for \(T\).
The all-level statements and the Galois image use the written proof.

This is an internal argument. Independent review should check the
integral level comparison and trace projection in (4)–(6), the
simultaneous Frobenius choice and ramified moduli in (7)–(8), and the
mixed integral action in (9). The imported endomorphism theorem was
not replayed locally. No formal verification, external review or
priority determination is claimed.
