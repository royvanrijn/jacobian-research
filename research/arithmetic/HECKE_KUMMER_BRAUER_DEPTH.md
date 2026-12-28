# Selmer near-companions and the Brauer group of a product Kummer surface

Let \(E,A\) be geometrically nonisogenous elliptic curves over a number
field \(K\). Put \(B=E\times A\), \(X=\operatorname{Kum}(B)\), and write
\(T(Y)=\operatorname{Br}(Y)/\operatorname{Br}_1(Y)\) for the image in the
geometric Brauer group. Pullback from the K3 surface identifies
\[
                        T(X)=2T(B).
\]
The reason is local along the exceptional lines. A homomorphism on
\(n\)-torsion gives a cup product on the free quotient. Its residues
measure exactly the obstruction to lifting the homomorphism to
\(2n\)-torsion. Thus passage to the surface costs one level at two.

The surface alone detects Selmer near-companionship **without a
residual image hypothesis**. For every \(h\ge1\) the test is
\[
           \exists\,\alpha\in T(X)[2^h]\quad
                     q_X(2^{h-1}\alpha)=1 .
\]
Here \(q_X\) is the [quadratic form](#the-intrinsic-quadratic-form)
on geometric Brauer two-torsion obtained by halving the transcendental
pairing and taking its half-norm. It detects invertibility on residual
torsion. Thus the test is also equivalent to a bounded difference of
the logarithms of the two \(2^h\)-Selmer sizes on all common quadratic
twists. [Two rational examples](#two-groups-of-order-two-with-opposite-quadratic-values)
have the same abstract surface group \(\mathbf Z/2\) and opposite answers.

For the pair of conductors \(431\) and \(228442499\) the groups
\(T(B)\) and \(T(X)\) are \(\mathbb Z/4\) and \(\mathbb Z/2\), respectively.
The surviving class obstructs weak approximation. Its only nonconstant
local evaluations are at \(61\) and \(8689\).

## The product and the free quotient

We first work over any field \(K\) of characteristic zero, writing
\(G=G_K\). A bar denotes base change to an algebraic closure. Put
\[
 H_m=\operatorname{Hom}(E[m],A[m]),\qquad M_m=H_m^G .
\]
Use the blow-up of \(B[2]\) in \(B\) and its quotient by simultaneous
negation. Write \(\pi^*\) for pullback followed by the inverse of blow-up
pullback on Brauer groups. Write \(U=(B-B[2])/\{\pm1\}\) and \(L_{P,Q}\)
for the exceptional line at \((P,Q)\), over its field of definition.

We use the following results of Skorobogatov–Zarhin
([SZ], arXiv:0911.2261v2).

* [Propositions 1.2–1.4](https://arxiv.org/pdf/0911.2261#page=4)
  give the residue sequence at the lines, the geometric isomorphism
  \(\operatorname{Br}(\bar X)\simeq\operatorname{Br}(\bar B)\), and,
  when \(\operatorname{Hom}(\bar E,\bar A)=0\), the permutation basis
  of \(\operatorname{Pic}(\bar X)\) and \(\operatorname{Br}_1(X)=\operatorname{Br}(K)\).
  The line \(L_{0,0}\) has a \(K\)-point.
* [Theorem 2.4](https://arxiv.org/pdf/0911.2261#page=11)
  gives the injection on arithmetic images and equality at odd order.
  [Lemma 3.1 and Proposition 3.3](https://arxiv.org/pdf/0911.2261#page=13)
  identify the geometric product group killed by \(m\) with \(H_m\)
  when the geometric Hom vanishes. Every invariant lifts to an arithmetic
  class killed by \(m\) by pairing the two multiplication torsors.
  In particular
  \[
        T(B)[m]=\operatorname{Br}(\bar B)[m]^G=M_m.
  \]
  This last equality uses surjectivity onto the invariants. In general
  one must distinguish the \(m\)-torsion of a quotient from the image
  of the \(m\)-torsion.
* [Proposition 3.7](https://arxiv.org/pdf/0911.2261#page=17) computes a
  kernel at \(m=2\) under rationality of both two-torsion groups and
  additional hypotheses. The test below uses arbitrary \(2\)-power
  levels and allows nonsplit two-torsion.

For \(f\in M_n\) define \(C_f\in\operatorname{Br}(U)[n]\) as follows.
Twist the constant families \(E,A\) over \(U\) by the double cover
\(B-B[2]\to U\) and negation. The projections of the cover are
anti-equivariant and so give sections \(R,S\) of these twists. Apply
the Kummer maps for multiplication by \(n\), then take
\[
                 f_*\delta_n R\ \cup_{e_{A,n}}\ \delta_n S.          \tag{1}
\]
Here \(f\) twists on both sides, \(e_{A,n}\) is the Weil pairing and
we pass from \(\mu_n\) to \(\mathbb G_m\). Pullback trivialises the twist
and gives exactly the mixed product class of [SZ], (17)–(18), with the
convention \((x,y)\mapsto e_{A,n}(fx,y)\). On a field point of \(U\),
(1) is evaluated on the common quadratic twist specified by its fibre.
This construction and the next residue calculation allow isogenous
curves too.

## A residue is the defect of a lift

**Proposition (Residues of the twisted cup product).**

Let \(n\) be even. Lift \(f\) as an abstract module map to
\(\widetilde f\in H_{2n}\). In the exact sequence
\[
   0\longrightarrow H_2\xrightarrow{\,b\mapsto b\circ[n]\,}
      H_{2n}\xrightarrow{\mathrm{res}} H_n\longrightarrow0
\]
the left arrow includes the output in \(A[2n]\). Thus
\[
        {}^g\widetilde f-\widetilde f=Z_f(g)\circ[n],
        \qquad Z_f\in Z^1(K,H_2),                                   \tag{2}
\]
where the action on maps is conjugation. Over \(k=K(P,Q)\) the residue
of (1) at \(L_{P,Q}\), as a binary character of \(G_k\), is
\[
             g\longmapsto e_{A,2}\big(Z_f(g)P,Q\big).               \tag{3}
\]
We write the order-two pairing additively. A change of lift adds a
coboundary to (2), which pairs to zero in (3) since \(g\) fixes \(P,Q\).

*Proof.* Complete at the generic point of the line. The residue field
is \(k(t)\), and the cover is a ramified quadratic extension with
character \(\chi\). Indeed, over \(k\) choose odd local parameters at
\(P,Q\) by antisymmetrising uniformisers. On a blow-up chart the
parameters are one of them, say \(s\), and their ratio \(t\), and
negation fixes \(t\) and negates \(s\). The downstairs field is
\(D=k(t)((s^2))\). In the covering field the two projections reduce to
\(P,Q\). Their differences from these constants are uniquely divisible
by \(n\) in the formal groups since the residue characteristic is zero.
Uniqueness preserves anti-equivariance, so downstairs the Kummer
classes in (1) are those of \(P,Q\) on the \(\chi\)-twists.

Write \(g*V=\chi(g)gV\). Choose \(V\in E[2n]\) with \(nV=P\), and
put \(P'=f(P)\in A[2]\). Subtracting the Kummer representatives using
\(V\) and \(\widetilde f(V)\) gives
\[
 f(g*V-V)-(g*\widetilde f(V)-\widetilde f(V))
      =-Z_f(g)P .
\]
Indeed \(g*V-V\in E[n]\), and \(n(g*V)=P\). The right hand side is
a two-torsion cocycle \(b\) inflated from \(k\), since the torsion of
the original curves is constant over \(\bar k\) and sign disappears
on two-torsion.

The term \(\delta_n P'\cup\delta_n Q\) is zero. Under
\(A^\chi[n]\hookrightarrow A^\chi[n^2]\) the first class becomes a
coboundary since its chosen division point belongs to \(A^\chi[n^2]\).
The second class lifts to \(\delta_{n^2}Q\) under multiplication by \(n\).
The assertion follows from compatibility of the Weil pairings
\(e_{n^2}(x,y)=e_n(x,ny)\) for \(x\) killed by \(n\).
The same compatibility reduces the remaining term to
\(b\cup_{e_{A,2}}\delta_2^\chi Q\).
Using an untwisted half of \(Q\) over \(\bar k\) gives
\[
                   \delta_2^\chi Q=\delta_2 Q+\chi_2 Q
\]
with \(\chi_2\) the additive binary character of the cover. The first
summand is unramified. The second pairs to the cup of the unramified
character \(e_{A,2}(b,Q)\) with the uniformiser character. Its residue
is that first character by the quaternion residue rule
[used in SZ, Lemma 3.6](https://arxiv.org/pdf/0911.2261#page=16).
Extension \(k\subset k(t)\) is injective on squareclasses. This proves
(3), including the zero residue when either input is zero. \(\square\)

## Which classes extend

**Theorem (Exact Kummer image).**

Suppose \(\operatorname{Hom}(\bar E,\bar A)=0\). For each even \(n\),
\[
 \pi^*T(X)[n]=\operatorname{im}(M_{2n}\longrightarrow M_n)
              =2\,T(B)[2n] \quad\text{inside }T(B)[n].               \tag{4}
\]
In particular \(\pi^*T(X)=2T(B)\) on the full groups.

*Proof.* Remove just the nine geometric lines with both \(P,Q\ne0\),
writing \(W\) for the resulting open. By (3) and [SZ], Proposition 1.2,
\(C_f\) extends to \(W\). We need to rule out cancellation of its other
residues by an algebraic class.

The nine omitted classes form the subset \(\Lambda\) of the permutation
basis in [SZ, Proposition 1.4(i)]. The divisor sequence therefore gives
\(\bar K[W]^\times=\bar K^\times\) and \(\operatorname{Pic}(\bar W)\)
free on the complementary permutation basis \(\Sigma\). Its first
Galois cohomology vanishes by Shapiro. Hochschild–Serre gives
\(\operatorname{Br}_1(W)=\operatorname{Br}(K)\). This is the argument of
[SZ], Proposition 3.5(i) using the Galois-stable sets, without assuming
the individual lines rational. Hence any class on \(X\) with geometric
image \(f\) differs from \(C_f\) on \(W\) only by a constant, by the
geometric isomorphisms of [SZ], Propositions 1.2–1.3. It follows that
\(f\) comes from \(X\) exactly when all residues (3) vanish.

An equivariant lift clearly suffices. Conversely let
\(L=K(E[2],A[2])\). Restricting (3) to \(G_L\) tests every pair of
vectors. Nondegeneracy gives \(Z_f|_{G_L}=0\). For
\(D_0=\operatorname{Gal}(L/K)\) we have
\[
                  H^1(D_0,H_2)=0.                                  \tag{5}
\]
Indeed \(D_0\subset S_3\times S_3\), and restriction to a Sylow
two-subgroup is injective by odd index and transfer. After conjugation
this subgroup lies in \(C_2\times C_2\). The natural binary plane and
its dual are regular modules on a transposition, which swaps suitable
basis vectors. Hence \(H_2=E[2]^*\otimes A[2]\) is regular for the
ambient \(C_2\times C_2\), and free on restriction to any subgroup.
Shapiro gives (5). Subtracting the resulting coboundary from the lift
in (2) makes it equivariant.

Finally doubling the class of \(F\in M_{2n}\) gives the class of
\(F|_{E[n]}\). In the cup product multiply each \(2n\)-division
cocycle by two to obtain the \(n\)-division cocycle and use
\(e_n(2x,2y)=e_{2n}(x,y)^2\). This proves (4). Taking the union over
even \(n\) gives the full equality, since all Brauer classes are
torsion. In particular doubling is surjective on the odd part as
in [SZ], Theorem 2.4. \(\square\)

An extending \(C_f\) vanishes on \(L_{0,0}\). It vanishes on the free
part of the image of \(E\times\{0\}\) by (1), hence on its strict
transform by injectivity at the generic point. That curve meets
\(L_{0,0}\) in a rational point, and the Brauer group of the line is
constant. This fixes the additive constant for evaluation.

## The intrinsic quadratic form

Work over a number field \(K\), still with \(\operatorname{Hom}(\bar E,\bar A)=0\).
The surface carries a four-dimensional quadratic space over \(\mathbf F_2\).
Exactly six of its sixteen vectors have value one. They correspond
to the \((4-1)(4-2)\) possible isomorphisms of the two binary planes.

**Proposition (The residual determinant).**

For \(Y=X,B\) write
\[
 L_Y=(\operatorname{NS}(\bar Y)\otimes\mathbf Z_2)^\perp
       \subset H^2_{\mathrm{et}}(\bar Y,\mathbf Z_2(1))
\]
with cup product followed by trace, denoted by \((\, ,\,)_Y\).
On \(L_X\) the form \(b_X=(\, ,\,)_X/2\) is even and unimodular.
Regard \(\beta\in\operatorname{Br}(\bar X)[2]\) as a functional on \(L_X\).
Choose \(v\in L_X\) with \(\beta=b_X(v,-)\bmod 2\). Then
\[
 q_X(\beta)=\frac{b_X(v,v)}{2}\bmod 2
           =\frac{(v,v)_X}{4}\bmod 2
           =\det(f),                                                \tag{Q}
\]
where \(f:E[2]\to A[2]\) represents \(\pi^*\beta\) under [SZ], (17)
and Proposition 3.3. The form is nonsingular, split, Galois invariant
and natural under isomorphisms of K3 surfaces. Its definition uses no
choice of elliptic factors.

*Proof.* The Kummer sequence identifies
\[
 \operatorname{Br}(\bar Y)[2]\simeq
 \operatorname{Hom}(L_Y,\mathbf F_2),\qquad
 [c]\longmapsto (t\mapsto(c,t)_Y\bmod 2).
\]
Here \(c\) lifts a Kummer representative to integral 2-adic cohomology.
For \(X\) see [Orr–Skorobogatov–Zarhin, v3, (21)–(22)](sources/orr-skorobogatov-zarhin-1809.01440v3.pdf#page=29).
Indeed \(H^3\) has no 2-torsion, the divisor lattice is primitive,
and unimodularity of the full \(H^2\) identifies its quotient by
divisors with \(L_Y^\vee\) by restriction. For \(B\) this also follows
directly from [SZ], (10) and (17). The two fibre classes span the
entire divisor lattice, a unimodular hyperbolic plane, and \(L_B\)
is the mixed summand
\[
 (H^1_{\mathrm{et}}(\bar E,\mathbf Z_2)\otimes
 H^1_{\mathrm{et}}(\bar A,\mathbf Z_2))(1).
\]

Write \(\sigma:\widetilde B\to B\) for the blow-up and
\(p:\widetilde B\to X\) for the double cover. The map adjoint to
Brauer pullback is
\[
                 j=p_*\sigma^*:L_B\longrightarrow L_X .
\]
It lands in \(L_X\) since \(\sigma_*p^*\) sends divisors to divisors.
For \(t\in L_B\) the projection formula gives
\[
                 (\pi^*\beta)(t)=\beta(jt).
\]
Indeed the blow-up decomposition writes \(p^*c=\sigma^*d+e\)
with \(e\) exceptional, hence orthogonal to \(\sigma^*t\). Then \(d\)
modulo two represents \(\pi^*\beta\) because \(e\) is algebraic.
By [SZ], Proposition 1.3, geometric Brauer pullback is an isomorphism
even on two-torsion. Thus \(j\bmod 2\) is an isomorphism by
duality, so \(j\) is an isomorphism of free \(\mathbf Z_2\)-modules.

Both \(\widetilde B\) and \(X\) have second Betti number 22. Hence
\(p_*p^*=2\) gives \(p^*p_*=2\) on rational \(H^2\), and also
integrally since the blow-up has torsion-free \(H^2\). Consequently
\[
                   (jt,js)_X=2(t,s)_B .
\]
This proves the scaling for the specific map dual to Brauer pullback.
In particular, if \(z\in L_B\) represents the mixed class \(\pi^*\beta\)
modulo two, then \(v=jz\) represents \(\beta\) via \(b_X\).

Choose bases \(e_1,e_2\) and \(a_1,a_2\) of the two first cohomology
groups with \(\langle e_1,e_2\rangle=\langle a_1,a_2\rangle=1\),
using a common trivialisation of the Tate twist over \(\bar K\).
Write \(z=\sum c_{ij}e_i\boxtimes a_j\).
Interchanging the middle degree-one factors gives
\[
 (e_i\boxtimes a_j,e_k\boxtimes a_l)_B
       =-\langle e_i,e_k\rangle\langle a_j,a_l\rangle,\qquad
 (z,z)_B=-2(c_{11}c_{22}-c_{12}c_{21}).
\]
Writing \(U\) here for a hyperbolic plane over \(\mathbf Z_2\), we have
\(L_B\simeq U\oplus U\) and \(L_X\simeq U(2)\oplus U(2)\).
In particular \(v\) is unique modulo \(2L_X\). Changing it by \(2w\)
changes the half-norm for \(b_X\) by \(2b_X(v,w)+2b_X(w,w)\).
Its polar form is \(b_X\bmod 2\). Everything defining \(q_X\) is
preserved by Galois and by surface isomorphisms. Equivalently
\(L_X^\vee=\tfrac12 L_X\) for the original pairing, and
\(\beta\mapsto v/2+L_X\) identifies \(q_X\) with the discriminant
form, whose values here are integral modulo two.

Under [SZ], (17)–(18), the mixed tensor modulo two is the bilinear
map \((P,Q)\mapsto e_{A,2}(fP,Q)\). In dual bases its coefficient
matrix is \(f^{\mathsf t}J\), where \(J\) is the binary Weil pairing
matrix on \(A[2]\). Its determinant is \(\det f\), since \(J\) and
every binary basis change have determinant one. Hence
\((v,v)_X/4=(z,z)_B/2\) reduces to \(\det f\), as claimed. \(\square\)

For comparison, [van Geemen, §§3.1 and 3.5](https://arxiv.org/pdf/math/0408006#page=5)
uses the half-norm on a unimodular transcendental lattice of rank 20
for a general Jacobian elliptic K3 with Néron–Severi lattice \(U\).
Here the original rank-four pairing vanishes modulo two. Dividing it
before identifying functionals with vectors is essential.

## The Selmer criterion without an image hypothesis

**Theorem (Intrinsic detection of Selmer near-companionship).**

For every fixed \(h\ge1\) set
\[
 D_h(X)=2^{h-1}T(X)[2^h]\subseteq\operatorname{Br}(\bar X)[2].
\]
For geometrically nonisogenous elliptic curves \(E,A\) over a number
field \(K\), write \(m_h(C)=\log_2|\operatorname{Sel}_{2^h}(C/K)|\).
Then
\[
\begin{aligned}
 &\sup_{u\in K^\times/K^{\times2}} |m_h(E^u)-m_h(A^u)|<\infty\\
 &\quad\Longleftrightarrow\ E,A\text{ are }2^h\text{-Selmer near-companions}\\
 &\quad\Longleftrightarrow\ E[2^{h+1}]\simeq A[2^{h+1}]
                                    \text{ as }G_K\text{-modules}\\
 &\quad\Longleftrightarrow\ \exists\,\beta\in D_h(X)
                                      \text{ with }q_X(\beta)=1 .
\end{aligned}
\]
The last test is intrinsic to \(X/K\). All product presentations over
\(K\) satisfying the hypotheses therefore give the same answer.

*Proof.* By (4) and compatibility of doubling with restriction,
\[
 \pi^*D_h(X)=
 \operatorname{im}\big(M_{2^{h+1}}\longrightarrow H_2\big).
\]
The arrow restricts \(F\) to \(E[2]\), which reduces its matrix modulo
two in compatible bases. By (Q) the required value is one precisely
when \(\det F\) is a unit modulo \(2^{h+1}\). In this case \(F\)
is invertible and its inverse is equivariant. Conversely an equivariant
isomorphism restricts at level \(2^h\) to a surface class \(\alpha\)
by (4), with \(q_X(2^{h-1}\alpha)=1\). This already forces \(\alpha\)
to have exact order \(2^h\), also for \(h=1\). The first two equivalences
are the [one-size theorem without an image restriction](HECKE_ODD_ISOGENY_SELMER.md#proof-of-the-one-size-theorem).
Here near-companionship requires maps from the two Selmer groups to a
common group on each twist, with orders of kernels and cokernels bounded
uniformly in \(u\). Only the first two equivalences use the Selmer input. \(\square\)

One can also compute the same subspace from the geometric Galois module.
By [SZ], Propositions 1.3 and 3.3, the product realises all geometric
invariants, so (4) gives
\[
 D_h(X)=2^h\big(\operatorname{Br}(\bar X)[2^{h+1}]^{G_K}\big).
\]
Using invariants at level \(2^h\) in place of \(T(X)[2^h]\) in the
definition would lose the required extra level. For example, the
431 pair below has a geometric invariant of order four with nonzero
quadratic value on its double, yet fails the height-two test.

The spaces \(D_h\) decrease with \(h\). To decide whether \(q_X\) is
nonzero on \(D_h\), it suffices to test a basis and its pairwise sums by
polarisation. If either residual module is irreducible, every nonzero
equivariant residual map is invertible, so \(D_h\ne0\) then suffices.

## Selmer depth

**Corollary (The three depths).**

Let \(K\) be a number field, assume geometric nonisogeny and suppose
\(\operatorname{Gal}(K(E[2])/K)=S_3\). Define \(t\) as the greatest
\(j\ge1\) for which \(E[2^j]\simeq A[2^j]\) as \(G\)-modules, with
value zero if none. Then
\[
 T(B)\{2\}\simeq\mathbb Z/2^t,\qquad
 T(X)\{2\}\simeq\mathbb Z/2^{\max(t-1,0)}.                            \tag{6}
\]
Here braces denote primary subgroups. The largest positive \(k\)
giving \(2^k\)-Selmer near-companionship is \(\max(t-1,0)\), again
using zero for the empty range.

*Proof.* The product group is finite by
[Skorobogatov–Zarhin, arXiv:math/0605351v4, Theorem 1.1(i)](https://arxiv.org/pdf/math/0605351#page=2),
applied to the trivial torsor of \(B\). A map in \(M_{2^j}\) has
additive order \(2^j\) exactly when its matrix is nonzero modulo two.
The reduction is then an isomorphism by simplicity of the source and
equality of dimensions. Thus the original matrix is invertible. This
also proves that \(t\) is finite. The residual centraliser is scalar
(commute with the upper and lower transvections), so \(M_2\) has at
most two elements even if no residual marking was assumed on \(A\).
A finite abelian two-group of two-rank at most one is cyclic. Now use
(4) for the second group.

For the Selmer assertion use the
[two-power near-companion theorem](HECKE_TWO_POWER_SELMER_NEAR_COMPANIONS.md).
Its comparison is over all common quadratic twists, with kernels and
cokernels of the two maps to a common group bounded uniformly in the
twist for fixed \(k\). It identifies that condition precisely with
\(t\ge k+1\). Only this last step uses the internal Selmer theorem.
In particular \(t=1\) gives a product class, but no surface class at two. \(\square\)

There is also a direct link between the two proofs. At the last
matching level \(n=2^t\) use bases matched by \(f\), and lift by the
identity matrix in those bases. Then (2) is
\((\rho_A(g)\rho_E(g)^{-1}-I)/n\bmod 2\). At a good odd split prime
outside the ramification of the division fields, (3) on Frobenius
is the block \(e(Z_f(\sigma)P,Q)\) in
[the common-lift difference formula (1)](HECKE_TWO_POWER_SELMER_NEAR_COMPANIONS.md#the-local-difference-at-every-height)
when \(t\ge2\). The formula there uses inertia values of Selmer classes
for \(P,Q\). Here the same vectors index an exceptional line.

The [uniform bound via graph quotients](HECKE_UNIFORM_KUMMER_EXPONENT.md#the-uniform-bound)
bounds the exponent over fields of bounded degree even without a
residual image assumption. With full \(S_3\), [one exceptional
line](HECKE_UNIFORM_KUMMER_EXPONENT.md#testing-one-exceptional-line)
detects whether a given marking lifts one more level.

## Binary coordinates and the split residue matrix

We record the coordinates used below. On \(d y^2=\prod_i(x-a_i)\)
with three distinct roots, for a point away from the roots and infinity
the two-Kummer class has characters
\[
                   d(x-a_i)\pmod{\text{squares}}                    \tag{7}
\]
under pairing with \(T_i=(a_i,0)\), over the respective root fields.
Indeed change to monic coordinates \((X,Y)=(dx,d^2y)\).
Writing \(z=X-da_i\), the equation is \(Y^2=z(z^2+bz+c)\).
The duplication formula gives
\[
             z(2R)=\big((z(R)^2-c)/(2Y(R))\big)^2 .
\]
Translation by \(T_i\) sends \((z,Y)\) to \((c/z,-cY/z^2)\),
fixing this square root. The character of translations by two-torsion
on the root is nontrivial, since otherwise \(z\) would be a square
downstairs, with half-divisor \([T_i]-[0]\) principal. Thus it is
\(e_2(-,T_i)\), proving (7), also at a different root. The three
characters sum to zero. They identify the plane with the even-sum
subspace of the three permuted binary coordinates, on which the dot
product is its Weil pairing. This inclusion splits by the constant
line. Hence on \(H^1\) the coordinates are faithful by Shapiro and
cup products are sums of corestrictions of quaternion symbols from
the root fields (the induced-module dot product sums over the orbit).

**Corollary (Symmetry of the split residues).**

For split two-torsion the residue matrix in
[SZ, Lemma 3.6, (22)](https://arxiv.org/pdf/0911.2261#page=16) is
the matrix of an alternating pairing with values in squareclasses.

*Proof.* For \(n=2\) write \(\rho_{E,4}(g)=I+2U_E(g)\), and similarly
for \(A\). Then \(Z_f(g)=U_A f+fU_E\). Under \(S\otimes T\mapsto
(P\mapsto e_E(S,P)T)\), formula (3) reads
\[
  e_E(S,P)e_A(U_A T,Q)+ e_E(S,U_E P)e_A(T,Q).                       \tag{8}
\]
Here \(e_E,e_A\) are the binary pairings. Interchanging \(S,T\) with
\(P,Q\) adds
\((\operatorname{tr} U_A+\operatorname{tr} U_E)e_E(S,P)e_A(T,Q)\)
by the two-dimensional adjoint identity. This vanishes since both
determinants modulo four are cyclotomic. Each pure tensor has zero
self-pairing, hence by symmetry so does every tensor.

For the precise ordering in (22), use the roots \(0,a,b\) and
\(0,a',b'\). On the common twist \(d\) has squareclass
\(x(x-a)(x-b)\), so (7) for the root \(0\) gives \((x-a)(x-b)\)
and the root \(a\) gives \(x(x-b)\). The other factor works identically.
Thus \(A_{a,a'},A_{a,0},A_{0,a'},A_{0,0}\) from [SZ], (20) give
the ordered tensors indexed by \((0,0),(0,a'),(a,0),(a,a')\), the
same order as the test lines. Here \(0\) labels a finite root, not
the neutral point. This answers the symmetry question following
(22) without a nonisogeny assumption. \(\square\)

## The conductors 431 and 228442499

**Proposition (The two full transcendental groups).**

Take \(E=[1,-1,1,-9,-8]\) and
\(A=[1,1,1,-7139512,-280704426840]\) over \(\mathbb Q\). Then
\[
 T(B)\simeq\mathbb Z/4,\qquad
 \operatorname{Br}(X)/\operatorname{Br}(\mathbb Q)=T(X)
      \simeq\mathbb Z/2.
\]
The exact congruence depth is \(t=2\).

*Proof.* Use the models \(y^2=F(x)\) and \(w^2=H(u)\) with
\[
 F(x)=x^3-139x-634,\qquad
 H(u)=u^3+\tfrac54u^2+(-7139512+\tfrac12)u-280704426840+\tfrac14.
\]
For \(E\) complete the square and scale by \(x=4x_{\rm old}-1\),
\(y=4(2y_{\rm old}+x_{\rm old}+1)\). For \(A\) just complete the square.
The original integral models have \((c_4,\Delta)\) respectively
\((417,-431)\) and \((342696577,-431\cdot530029^4)\).
The entries in each pair are coprime. Thus the models are minimal
and semistable, of conductors \(431\) and \(61\cdot431\cdot8689\).
At \(61\) the first has good reduction and the second multiplicative
reduction with \(v_{61}(j)=-4\). Good reduction persists over finite
extensions and a negative valuation of \(j\) stays negative. Any
geometric isogeny would be defined over a finite extension, contradicting
[Serre–Tate, Corollary 2 to Theorem 1, p. 493](https://wstein.org/papers/bib/Serre-Tate-Good_Reduction_of_Abelian_Varieties.pdf)
at a place above \(61\) (finite, hence perfect, residue field). The cubic \(F\) is irreducible modulo
three and has discriminant \(-431\cdot16^2\), giving full \(S_3\).

For clarity the marking can be recovered without a torsion search.
Put
\[
 c=-19321/2536,\quad h=634F(c)=-(530029/5072)^2,\quad
 r=-75313433/10144 .
\]
Then \((x-c)^3 H(h/(x-c)-r)=634h^2F(x)\). This identifies \(A\)
with the quartic \(v^2=634(x-c)F(x)\), via
\(u=h/(x-c)-r,\ w=hv/(x-c)^2\). It is the member at \(t=0\) in
[Bruin–Fisher, arXiv:1701.07528v2, Lemma 6.1](https://arxiv.org/pdf/1701.07528#page=16)
with cusp polynomial value \(-530029\). For the roots of the two
cubics it gives the equivariant matching
\[
 \beta_i=\frac h{\alpha_i-c}-r,\qquad
 \frac{\beta_i-\beta_j}{\alpha_i-\alpha_j}
    =634(\alpha_k-c)=s_k^2,\qquad s_k=(2\alpha_k^2-139)/2,             \tag{9}
\]
where \(\{i,j,k\}=\{1,2,3\}\). The second equality uses \(F(\alpha_k)=0\).

Here is a direct check of the four-congruence. The matching gives
\(f:E[2]\simeq A[2]\). Over the common splitting field, (7) at the
other two roots and (9) identify the two Kummer cocycles of every
matched two-torsion point. Indeed the action on the coefficient planes
is trivial, and any two of the three characters detect a vector.
For \(n=2\) their difference is precisely \(Z_f(g)P\) by the calculation
preceding (3) with trivial twist. Hence \(Z_f\) vanishes on the
splitting subgroup. By (5) the marking lifts over \(\mathbb Q\) to
four-torsion, necessarily invertibly.

The trace pairs at \(7,19\) are \((2,-2),(7,3)\), respectively.
The first precludes eight-congruence. For every odd \(\ell\) take
\(p=7\) unless \(\ell=7\), when we take \(19\). The two Frobenius
polynomials modulo \(\ell\) differ by \(4X\) up to sign and have
nonzero constant term modulo \(\ell\). They are coprime, so
Cayley–Hamilton forces every intertwiner to vanish, including singular
ones. This eliminates the odd part. At two we have a unique nonzero
residual map, a lift of order four and no map of order eight, since
a map of full order reduces to an isomorphism by simplicity. Thus the
product group is cyclic of order four, and (4) gives the surface group.
The surface generator is \(C_f\), whose pullback is twice a product
generator. In contrast \(\operatorname{Br}(\bar X)^{G_{\mathbb Q}}\)
still has order four by geometric pullback. \(\square\)

By the three-depth corollary, this gives two-Selmer near-companionship
and excludes \(2^k\)-Selmer near-companionship for every \(k\ge2\).
The Brauer calculations themselves do not use Selmer detection.

## The Brauer–Manin set

**Theorem (Two places detect weak approximation).**

On the dense chart \(z^2=F(x)H(u)\ne0\) put \(d=F(x)\) modulo local
squares. The invariant of \(C_f\) is zero except possibly at \(61,8689\).
At either of those primes \(p\), use this table, with all entries in
the middle four columns reduced modulo \(p\).

| \(p\) | roots of \(F\) | \(a=c\bmod p\) | simple root of \(H\) | double root \(b\) of \(H\) | \((-r-b)/p\bmod p\) |
|---:|:---|---:|---:|---:|---:|
| 61 | 13, 51, 58 | 51 | 11 | 32 | 47 |
| 8689 | 927, 1270, 6492 | 6492 | 3208 | 3826 | 8668 |

Take \(d\) with valuation zero or one. The invariant is \(1/2\)
exactly when all three conditions hold.
\[
 \begin{split}
 &v_p(d)=0,\
 &v_p(u+r)=1,\
 &d(x-\alpha_*)\text{ is a nonsquare in }\mathbb Q_p,\quad
                       \alpha_*\equiv a\pmod p,\quad F(\alpha_*)=0 .
 \end{split}                                                       \tag{10}
\]
On the smooth surface use the locally constant extension from this chart.
The full Brauer–Manin condition is equality of these two local invariants.
Both maps attain both values, so weak approximation fails although
\(X(\mathbb Q)\ne\varnothing\).

*Proof.* A chart point lifts to \(d y^2=F(x),\ d w^2=H(u)\), with
\(z=dyw\). By (1) and (7) the pairing is the sum, over the orbits of
matched roots, of the corestrictions of
\[
                        (d(x-\alpha_i),d(u-\beta_i)).              \tag{11}
\]
Each triple of entries has square norm. We use two consequences.

First, the symbol sum vanishes if one triple is realised on the other
curve on the same twist. To see the self-pairing calculation directly,
let the entries for two points on one curve be \(a_i'\) and
\(a_i'+D\) with \(D\) constant. For \(D\ne0\) the Steinberg relation
on \(-a_i'/D\) gives
\[
                 (a_i',a_i'+D)=(a_i',D)+(-D,a_i'+D).
\]
Corestrict and sum, using the norm projection formula. For \(D=0\)
use \((a_i',a_i')=(a_i',-1)\). Conversely, to realise the first
triple on the second curve it suffices to find a rational local
abscissa \(u'\) with the matching squareclasses. The square norm
then makes \(H(u')/d\) a square.

Second, over an odd local field a symbol of two elements of even
valuation vanishes. For a first entry of even valuation and a second
of odd valuation it is nonzero exactly when the first is nonsquare,
by the norm group of the unramified quadratic extension.

**At two.** The polynomial \(F\) has a simple root modulo two, and
its discriminant is a square in \(\mathbb Q_2\) since
\(-431\equiv1\bmod8\). Thus it splits completely there. Choose \(i\)
maximising \(v_2(x-\alpha_i)\) and take
\(u'=\beta_i+(x-\alpha_i)/4\). By (9), for \(j\ne i\),
\[
 \frac{4(u'-\beta_j)}{x-\alpha_j}
    =1+\big((2\alpha_k^2-139)^2-1\big)
           \frac{\alpha_i-\alpha_j}{x-\alpha_j}\ \in 1+8\mathbb Z_2 .
\]
Indeed the last fraction is integral by maximality, and the roots
of \(F\) are integral. The ratio for \(j=i\) is one. This realises
the same triple for every local twist at two. At infinity the two
cubics each have just one real root, so a square norm forces the
real entry positive and the complex part contributes nothing.

**Odd primes with \(v_p(d)=1\).** If \(v_p(x)<0\), all \(x-\alpha_i\)
have squareclass \(x\) in their fields, and \(dx\) is square by the
norm condition. Otherwise \(x\) reduces to a root of \(F\). If it is
simple it lifts to a rational \(\alpha_i\). Put
\(u'=\beta_i+p^4(x-\alpha_i)\). The ratio in coordinate \(i\) is
\(p^4\). For any other coordinate the two differences have the
squareclasses of \(\beta_i-\beta_j\) and \(\alpha_i-\alpha_j\),
respectively. Indeed \(v_p(\beta_i-\beta_j)\le2\) by integrality and
the discriminant of \(H\), normalising \(v_p(p)=1\). The classes
agree by (9).

The only multiple root of \(F\) at an odd prime occurs at \(431\).
Suppose \(x\) reduces to it, with roots \(\alpha_2,\alpha_3\) above it
and \(\alpha_1\) the remaining rational root. Their matched roots
have the same clustering, since \(h\) and \(F(c)\) are units at \(431\).
Now
\[
            u'=\beta_2+s_1^2(x-\alpha_2)=\beta_3+s_1^2(x-\alpha_3)
\]
is rational locally and matches both coordinates. For the remaining
coordinate the ratio reduces to that of the corresponding root
differences in (9), a square unit in the residue field. Indeed the
double roots form a ramified quadratic pair since the discriminant
has valuation one. This proves vanishing also in this case.

**Odd primes with \(v_p(d)=0\).** At a good prime of a monic integral
cubic all three coordinates have even valuation. For nonintegral
abscissas this follows from the leading term. For integral abscissas
only a simple rational root can be approached, and the product has
even valuation. At \(431\) both cubics have discriminant valuation
one. An integral abscissa reducing to the double root has distance of
valuation \(1/2\) from each root above it, hence gives odd valuation
of the product and is excluded. This follows by completing the square
in the quadratic factor. All remaining entries have even valuation.

It remains to consider the two rows of the table. Both cubics split
locally by Hensel and (9). The two roots \(\beta_i\) matched to
\(\alpha_i\not\equiv a\) are congruent to \(-r\bmod p^2\) by the
formula for \(h\). They differ at valuation exactly two by the
discriminant, and \(\beta_*\) is the simple root. Thus the only way
to have odd valuations in the second triple is \(v_p(u+r)=1\).
Then both close entries have valuation one. At distance of valuation
at least two from \(-r\), one of the two distances has valuation two
and even total valuation forces the other even. All first entries
have even valuation. The product of the two tested first entries has
the same squareclass as the third, \(d(x-\alpha_*)\). This proves (10).

Here are points with invariant \(1/2\). The last two columns give
nonzero square roots of \(F(x)/d\) and \(H(u)/(p^2d)\) modulo \(p\).

| \(p\) | \(x\) | \(u\) | \(d\) | \(y\bmod p\) | \(w/p\bmod p\) |
|---:|---:|---:|---:|---:|---:|
| 61 | 2 | 32 | 2 | 6 | 17 |
| 8689 | 5 | 3826 | −1204 | 1 | 2794 |

Hensel lifts the indicated units. The last squareclasses of (10)
reduce to \(24,7626\), respectively, both nonsquares in their fields.
For value zero use any rational point of \(L_{0,0}\). Evaluation on a
smooth local variety is locally constant and the chart is locally
dense by smoothness, so this also specifies evaluation off the chart.
Reciprocity kills constants on every adelic point. As \(C_f\) generates
the quotient, the two invariants must agree and this suffices. Replacing
just the \(61\)-component of the rational adelic point by the first
row gives a point outside the Brauer–Manin set. Disjoint evaluation
values at the two places give a product of local opens missed by all
rational points. \(\square\)

## Two groups of order two with opposite quadratic values

**Proposition (A generator of quadratic value zero).**

Over \(\mathbf Q\) let \(C_a:y^2=x^3+ax^2+x\) and take
\(E=C_1,\ A=C_7\). Then \(T(X)\simeq\mathbf Z/2\) and its generator
has \(q_X=0\). For the pair of conductors \(431,228442499\) above the
group is also \(\mathbf Z/2\) and its generator has \(q_X=1\). Thus
even the abstract group \(T(X)\) does not determine near-companionship
at height one.

*Proof.* The invariants of \(C_a\) are
\(\Delta=16(a^2-4)\) and \(c_4=16(a^2-3)\). At 5 the first curve
has good reduction and the second has \(v_5(j)=-1\), proving geometric
nonisogeny as in the 431 example. Also \(E[8]\) is unramified at 5 by
[Serre–Tate, Theorem 1(a,b)](sources/serre-tate-good-reduction-1968.pdf#page=3).
The two-division fields are \(\mathbf Q(\sqrt{-3})\) and
\(\mathbf Q(\sqrt5)\). The two transvections therefore act independently.
Every equivariant binary map factors from the one-dimensional
coinvariants of the source to the one-dimensional invariants of the
target, so \(M_2\) has order two and its nonzero map has rank one.

Take \(P=(-1,i)\) on \(E\) and \(Q=(1,3)\) on \(A\). Both double
to \((0,0)\), and \(P\) transforms by the cyclotomic character modulo
four. Define \(F:E[4]\to A[4]\) by
\[
            F(R)=rQ,\qquad i^r=e_{E,4}(P,R).
\]
Since \(e_{E,4}(P,gR)^{\chi_4(g)}=e_{E,4}(gP,gR)=i^{r\chi_4(g)}\)
for the cyclotomic character \(\chi_4\), the map is equivariant.
Perfection of the pairing gives surjectivity onto
\(\langle Q\rangle\). Thus \(F\) restricts to the nonzero residual map
and (4) gives the claimed order-two class with value zero by (Q).

To rule out order four on the surface, suppose a map in \(M_8\) has
order eight. Its image is cyclic since it is fixed by inertia at 5,
whereas any noncyclic subgroup of \(A[8]\) contains the ramified
\(A[2]\). Its kernel and image are both Galois-stable cyclic groups
of order eight. Indeed the surjection onto the image has a unit entry
in bases over \(\mathbf Z/8\), so its kernel is a free line.

On either \(C_a\), let \(R\) generate such a stable subgroup. Its
unique point of order two is rational, so \(4R=(0,0)\). Translation
by that point sends \(x\) to \(1/x\), hence the generator abscissas
are \(x=x(R)\) and \(1/x\). Their sum \(s\) is rational. The duplication
formula gives
\[
 x(2R)=\frac{(x^2-1)^2}{4x(x^2+ax+1)}
      =\frac{s^2-4}{4(s+a)}=\pm1 ,
\]
where the last equality follows by doubling once more. For \(a=1\)
the rational possibilities are \(s=0,-4\), and for \(a=7\) they are
\(s=8,-4\). Thus all these generator abscissas lie in
\(L=\mathbf Q(i,\sqrt3,\sqrt5)\), by \(x^2-sx+1=0\).
Choose \(g\) fixing \(L\) and negating \(\sqrt2\), possible by
independence of the four squareclasses. It acts by a sign on both
kernel and image since it fixes the generator abscissas. Hence its
determinant on \(E[8]\) is \(\pm1\) modulo eight. But the Weil pairing
gives determinant \(5\) since \(g\) negates \((1+i)/\sqrt2\). This
contradiction and (4) exclude order four on the surface.

Finally the point counts at two good primes give trace differences
of absolute value eight. Here the last column lists all \(x\) where
the cubic is a nonzero square, so the count is one plus the number
of roots plus twice the length of that list.

| \(p\) | \(a\) | \(\#C_a(\mathbf F_p)\) | roots | nonzero square values occur at |
|---:|---:|---:|---|---|
| 13 | 1 | 16 | 0, 3, 9 | 1, 2, 5, 7, 8, 12 |
| 13 | 7 | 8 | 0 | 1, 2, 7 |
| 17 | 1 | 16 | 0 | 4, 5, 7, 11, 13, 14, 16 |
| 17 | 7 | 24 | 0 | 1, 2, 3, 5, 6, 7, 8, 9, 11, 14, 15 |

For each odd \(\ell\) choose a row pair with \(p\ne\ell\). Subtracting
the two Frobenius polynomial identities on an intertwiner gives zero
for eight times its composite with Frobenius, so it vanishes modulo
\(\ell\). This kills the odd part as in the 431 example. For that
earlier pair the generator pulls back to an isomorphism on two-torsion,
giving value one by (Q). The intrinsic criterion therefore gives
two-Selmer near-companionship for the 431 pair and an unbounded
absolute difference of log two-Selmer sizes for \(C_1,C_7\).
\(\square\)

## Evidence and scope

Run the [exact checker](hecke-slice-profiles/replay/check_kummer_brauer_431.py)
from the repository root with Python 3.12.3, standard library only.

    python3 research/arithmetic/hecke-slice-profiles/replay/check_kummer_brauer_431.py

The internal run verified the model and root identities by polynomial
degree bounds, the integral invariants, the residual tests, both full
point counts at each of \(7,19\), both root tables and both local
witnesses. It returned invariant \(1/2\) for each row.

For the rank-one example the four short lists can be checked directly.
The following internal control with PARI/GP 2.15.4
also gave counts \((16,16)\) and \((8,24)\) in curve order and doubles
\((0,0)\) for both points.

~~~gp
forstep(a=1,7,6, C=ellinit([0,a,0,1,0]); print([ellcard(C,13),ellcard(C,17),ellmul(C,if(a==1,[-1,I],[1,3]),2)]))
~~~

The arguments for all torsion levels, all twists and all other local
points are written proofs. Independent replay, specialist review and formal
verification remain outstanding. In particular the Selmer equivalence
uses the internal one-size theorem. Review should check the adjoint
map in (Q), the level shift in the criterion, and the exclusion of
order eight on the product in the example with a rank-one map.

The comparison here concerns products with origins. In the
[marked 431 construction](HECKE_KUMMER_SIGNS.md#all-the-pair-classes)
the factors are coverings of geometrically isomorphic curves and the
pair classes there are algebraic. Neither that classification nor
the equality (4) is asserted for arbitrary Kummer torsors. No density
of rational points in the Brauer–Manin set or priority claim is made.

[SZ]: https://arxiv.org/pdf/0911.2261
