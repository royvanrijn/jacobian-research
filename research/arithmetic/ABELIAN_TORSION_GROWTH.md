# Second-order torsion growth for a fixed abelian variety

Let \(A/K\) be a nonzero abelian variety over a number field. Write
\[
 T_A(D)=\max_{[L:K]\le D}|A(L)_{\rm tors}|,\qquad x=\log D.
\]
Extensions need not be Galois. Logs are natural, \(D\to\infty\), and
constants may depend on \(A/K\). The first term measures dimensions.
At a prime where a subgroup attains the best dimension ratio, a finite
component group can lower its field degree. This saving occurs once
per prime, even for arbitrarily deep torsion.

## The CM example

**Theorem (Torsion in the Cadoret–Moonen family).**

Let \(E=E_0 k\) with \(E_0\) totally real of degree \(g\ge3\) and \(k\)
imaginary quadratic. Label the embeddings above one embedding of \(k\)
by \(\tau_1,\ldots,\tau_g\). Take any number-field model \(B/K\) of
the CM isogeny class of type \(\{\tau_1,\bar\tau_2,\ldots,\bar\tau_g\}\).
Then
\[
 \log T_B(D)=\frac{2g}{g+1}x+
   \frac{2g\log(g-2)}{(g+1)^2}\frac{x}{\log x}
      +O\!\left(\frac{x}{(\log x)^2}\right).                       \tag{1}
\]
In particular for \(g=4\),
\[
 \boxed{\log T_B(D)=\frac85 x+\frac{8\log 2}{25}\frac{x}{\log x}
                  +O\!\left(\frac{x}{(\log x)^2}\right).}
\]
The two factors in the coefficient have different origins. A full
new prime costs about \(5\log p\) in log degree, so one can use
about \(x/(5\log x)\) primes. Each saves \(\log 2\) in log degree,
which buys \((8/5)\log 2\) in log order. The upper bound must also
rule out a better choice of partial torsion.

For this fourfold let \(p_j\) be the successive rational primes and set
\[
 n(D)=\max\{n\ge0:\prod_{j=1}^n(p_j^5/2)\le D\}.
\]
In fact
\[
 \boxed{T_B(D)\asymp D^{8/5}\,2^{8n(D)/5}\,(\log\log D)^{8/5}.}        \tag{2}
\]
These statements are unconditional. The prime count in (2) uses all
rational primes. Replacing it by a first-order asymptotic would lose
the precision needed for the last factor.

### The two components and the common field

Use [Cadoret–Moonen, Example 5.6](sources/cadoret-moonen-integral-adelic-mt.pdf#page=13).
For \(g\ge3\) the type is simple. In the torus \(T\) given by
\(z\bar z\in\mathbb G_m\) inside \({\rm Res}_{E/\mathbb Q}\mathbb G_m\),
write the cocharacters as \((a_i,b_i)\) with \(a_i+b_i\) independent of
\(i\). Use the basis \(f_i=\tau_i-\bar\tau_i,\ t=\sum\bar\tau_i\)
in the permutation lattice. The Hodge cocharacter and its conjugates
are
\[
                f_i+t,\qquad \sum_{j\ne i}f_j+t .
\]
Indeed the normal closure of the real field is disjoint from \(k\).
Modulo the first set, \(f_i=-t\), and the second set imposes just
\((g-2)t=0\). Thus the Mumford–Tate torus is \(T\), of dimension \(g+1\),
and the lattice quotient is cyclic of order \(g-2\).

Let \(R\) be the reflex norm from the restriction of scalars of the
reflex field. Its cocharacter columns are exactly the translates above.
This follows by transposing the character formula in
[Lombardo, Definitions 2.9–2.10 and §2.4](sources/lombardo-cm-1506.04734v2.pdf#page=8).
The column at the distinguished embedding is the indicator of the
type and the other columns are obtained by Galois action. Quotient
the source by \((\ker R)^\circ\). The resulting torus \(\widetilde T\)
has cocharacter lattice the **image** of the columns inside \(X_*(T)\).
Smith reduction shows that the isogeny \(\widetilde T\to T\) has
geometric kernel of order \(g-2\), the component count of \(\ker R\).
For \(g=4\) this kernel is \(\mu_2\), also over the ground field since
its automorphism group is trivial.

Here is why one can use this index repeatedly. After a fixed finite
extension we can assume all endomorphisms are defined over the
base and that it contains the reflex field. In
[Lombardo, Theorem 5.1 and the argument preceding Proposition 5.2](sources/lombardo-cm-1506.04734v2.pdf#page=15),
the action of a finite unit idèle \(a\) at \(\ell\) equals
\[
                 \varepsilon(a) R(N_{K/E^*}(a)_\ell)^{-1}
\]
with \(E^*\) the reflex field, using \(K\) here for the enlarged field.
The finite units have image of finite index by class field theory
(the field is totally imaginary and the class group finite).
On those units \(\varepsilon\) takes values in roots of unity and is
trivial on every good local unit group. Restrict at the finitely many
bad places to small open subgroups killing it. This costs a single
bounded index in the adelic image. Now the unit groups at different
rational primes act independently. Off finitely many primes the
local norm onto the reflex units is onto, and those units map onto
\(\widetilde T(\mathbb Z_\ell)\). Both maps have smooth connected
kernel in good models, so this follows from Lang's argument and smooth
lifting. At the remaining primes surjectivity of the differential
over \(\mathbb Q_\ell\) gives open image. We have the independent
projected groups up to bounded index. The index divisibility in
Lombardo's Theorem 1.3 alone would not give this assertion.

At every sufficiently large prime for \(g=4\), the projected group
modulo \(\ell\) has order \(|T(\mathbb F_\ell)|/2\). Indeed isogenous
tori have the same finite-field order by the Frobenius determinant,
and both kernel points are rational. The isogeny is étale, so it
costs \(\ell^5\) to add another full level. This calculation concerns
the independent subgroup. The original image can have extra cosets
whose **total** effect on log degree is bounded.

In the dual basis the weights are \(u_i,v-u_i\), where \(v\) is the
multiplier. An optimal subspace for a torus is a sum of entire weight
spaces. Enlarging to the weight support leaves the Lie restriction
rank unchanged, since annihilating the subspace means vanishing on
every weight in the support. A selection of \(s\) singletons and
\(b\) complete pairs has rank \(s\) if \(b=0\), otherwise \(s+b+1\).
Thus the largest dimension per rank is \(2g/(g+1)\), uniquely at the
full space. The [degree argument](#from-local-costs-to-growth) below
now proves (1), with the preceding idèle comparison as its only
Galois input. The [sharp comparison](#a-sharp-comparison-for-the-fourfold)
proves (2).

## The general law

Fix a complex embedding and take \(V=H_1(A(\mathbb C),\mathbb Q)\),
the homology convention for the Tate modules, dual to \(H^1\).
Let \(G=\operatorname{MT}(V)\) and \(\pi:\widetilde G\to G\) be the
maximal connected isogeny admitting the Hodge cocharacter \(\mu\).
For a geometric maximal torus \(P\) of \(G\),
\[
 \pi_1(G)=X_*(P)/\mathbb Z\{\text{coroots}\},\qquad
 \pi_*\pi_1(\widetilde G)=\mathcal L
     =\langle \sigma[\mu]:\sigma\in{\rm Gal}(\overline{\mathbb Q}/\mathbb Q)\rangle .
\]
This finite-index description is [Cadoret–Moonen, §§2.2–2.3 and 2.8](sources/cadoret-moonen-integral-adelic-mt.pdf#page=4).
For each nonempty sum \(U\) of **whole geometric isotypic components**
of \(V_{\overline{\mathbb Q}}\) put
\[
 G_U={\rm im}(G\to{\rm GL}(U)),\quad d_U=\dim G_U,\quad
 N_U=\ker(\widetilde G\to G_U),\quad h_U=|\pi_0 N_U|.
\]
All counts are geometric. The scalar torus ensures \(d_U>0\). Write
\[
 \beta=\max_U\frac{\dim U}{d_U},\qquad
 \mathcal O=\{U:\dim U=\beta d_U\},\qquad
 \lambda=\max_{U\in\mathcal O}\frac{\log h_U}{d_U}.
\]

**Theorem (Torsion growth under Mumford–Tate).**

Assume the connected rational \(\ell\)-adic monodromy group of \(A\)
is \(G_{\mathbb Q_\ell}\) at one prime. Then
\[
 \boxed{\log T_A(D)=\beta x+\beta\lambda\frac{x}{\log x}
                       +O\!\left(\frac{x}{(\log x)^2}\right).}       \tag{3}
\]
In particular the coefficient is positive exactly when, for some
\(U\in\mathcal O\), the image of \(\mathcal L\) in \(\pi_1(G_U)\)
is proper. Its index is \(h_U\). For \(A_{\bar K}\) isogenous to a
power of a simple abelian variety, the coefficient is
\[
               \frac{2\dim A}{(\dim G)^2}\log[\pi_1(G):\mathcal L].
                                                                    \tag{4}
\]
Thus in this case positivity is precisely failure of Hodge maximality.
For products the optimal projections matter. When \(\lambda=0\) a
[smaller term](#when-the-component-correction-vanishes) always remains.

To see the index formula factor the surjection through the quotient
by the connected kernel. A quotient by a connected normal subgroup
induces a surjection on algebraic fundamental groups. Indeed a maximal
torus maps onto a maximal torus with connected kernel (its intersection
with the connected normal subgroup is a maximal torus there, as is
seen by starting with such a torus and using its centralizer in that
subgroup). Cocharacters therefore surject. The remaining central
isogeny identifies coroot lattices and has index equal to its degree
on maximal tori. This proves the formula even for \(U\) defined only
over a splitting field.

[Le Fourn–Lombardo–Zywina, Theorem 1.1 and Proposition 3.7](sources/le-fourn-lombardo-zywina-2208.02345v2.pdf#page=2)
identify the optimal power and the stabilizer slope. The maximal
optimal space descends to \(\mathbb Q\) by uniqueness, so the \(\beta\)
here agrees with theirs. To get (3) one needs **all** equalities,
and the loss at each prime to relative precision \(1+O(1/\ell)\).
The proof adapts [simultaneous Brauer growth, (7)–(10)](K3_SIMULTANEOUS_BRAUER_GROWTH.md#arbitrary-fixed-tuples).
The extra issue here is the multiplier in weight one. In the standard
\({\rm GL}_2\) action every line ties the whole plane.

### The projected adelic group

**Proposition (Adelic comparison for homology).**

Under the hypothesis of (3), after finite extension the adelic
image is the projection of a compact open of \(\widetilde G(\mathbb A_f)\).

Follow [Cadoret–Moonen, §§1.2, 3.1–3.2, Proposition 5.2 and proof of Theorem 5.3](sources/cadoret-moonen-integral-adelic-mt.pdf#page=11).
After a finite extension and isogeny take a principal polarization,
level three and, if necessary, finer neat level. The point at the
identity coset of the Mumford–Tate subdatum of the Siegel datum is
algebraic, and the compatible identity cosets identify its tower
representation with the Tate action. An isogeny changes the lattice
only at finitely many primes and identifies rational actions.

Lift the Hodge point to the maximal datum of §2.8(iii), at neat
level mapping into the chosen level. The lifted identity-coset point
is algebraic over a finite extension. The map is defined over a
number field by functoriality and has discrete fibers since the
isogeny identifies the local symmetric domains. The fiber over the
algebraic point therefore has dimension zero. Include the fields of
definition of the point and component. By §3.2(i) the tower action
upstairs projects to the one just described. It is locally open at
the chosen prime by §1.2 and the hypothesis. Indeed its projection
is open and the preimage thereof is a finite union of translates of
the compact local image. Thus the lifted point is locally Galois-generic.

For clarity, transfer genericity to the adjoint point by
[Cadoret–Kret, Proposition 6.1.1, (1) and (3)](https://msp.org/ant/2016/10-9/ant-v10-n9-p02-s.pdf#page=19).
The adjoint datum is of abelian type since the original subdatum
is of Hodge type and the isogeny preserves adjoints. Apply their
Theorem A there and transfer adelic genericity back by the same
proposition. The trivial adjoint case is automatic. The generic
Mumford–Tate condition upstairs holds by §2.8(i). By Cadoret–Moonen
Corollary 3.7(iii) the tower image upstairs is open by maximality.
This proves the proposition. Finite extensions preserve openness.

A compact open contains an independent product of compact opens,
equal to the full good integral groups off a finite set, at finite
index. At each exceptional prime the projection is locally open and
we may compare with the lattice stabilizer in \(G(\mathbb Q_\ell)\).
The resulting product model and the actual image are commensurable.
For any finite subgroup of torsion its field degree is the index of
its **pointwise** stabilizer, so this comparison changes log degree
by \(O(1)\) uniformly. Restricting to a fixed finite extension likewise
costs at most its degree, by intersection of the acting groups. These
observations also apply to the CM proof above.

## Equality in the slope bound

**Lemma (All minimizing subspaces in weight one).**

Over \(\mathbb C\), let \(c(W)\) be the rank of the restriction map
\(\mathfrak g=\operatorname{Lie}G_{\mathbb C}\to\operatorname{Hom}(W,V_{\mathbb C})\).
Then \(c(W)\ge\alpha\dim W\), where \(\alpha=1/\beta\).
Every nonzero equality space is either in \(\mathcal O\) or has the form
\[
  W=L\otimes M\subset S=\mathbb C^2\otimes M,\qquad
  S\in\mathcal O,\quad G_S={\rm GL}_2,\quad \dim L=1,               \tag{5}
\]
with standard action on the first factor and trivial action on the
second. In (5) the kernel of \(\widetilde G\to G_S\) and the preimage
of the pointwise line stabilizer are connected.

### The multiplier and the stable part

Initially take \(\alpha=\min_{W\ne0} c(W)/\dim W>0\) and call equality
optimal, including zero. For \(E(W)\subset\mathfrak g^*\) take the span
of \(A\mapsto f(Aw)\) for \(w\in W,\ f\in V_{\mathbb C}^*\).
It has dimension \(c(W)\), respects sums and takes intersections
into intersections. Comparing dimensions as in
[Le Fourn–Lombardo–Zywina, Lemmas 3.2–3.3](sources/le-fourn-lombardo-zywina-2208.02345v2.pdf#page=12)
shows that for optimal \(W,W'\) the sum and intersection are optimal and
\[
                   E(W\cap W')=E(W)\cap E(W').                     \tag{6}
\]
Every optimal \(W\) is invariant under the entire commutant of \(G\).
Indeed \(E(aW)\subset E(W)\) for a commuting endomorphism \(a\),
so enlarging to \(W+aW\) cannot increase rank. Thus in isotypic
coordinates \(W\) is a direct sum of spaces \(L_i\otimes M_i\) with
the whole multiplicity space \(M_i\). A stable optimal space consists
of full isotypic components. The span of the \(G\)-translates of an
optimal space is optimal and stable. Since \(c(U)=d_U\) on such sums,
this proves \(\alpha=1/\beta\).

Write \(B\) for the symplectic polarization, \(\chi\) for the multiplier
and \(\nu=d\chi\). Let \(\tau v=h(i)\bar v\), choosing the sign of
\(B\) so \(B(v,\tau v)>0\) for \(v\ne0\). This antilinear operator
normalizes the group and the Lie algebra and preserves optimality.
Here \(\tau^2=-1\). On full isotypic components it pairs each type
with its \(\chi\)-twisted dual, since it permutes the components
and \(B\) pairs each with its image nontrivially.

For a stable optimal \(U\), the action on \(\tau U\) therefore gives
\[
             E(\tau U)\subset E(U)+\mathbb C\nu .
\]
If \(\nu\in E(U)\), optimality of the sum gives \(\tau U=U\),
so \(U\) is nondegenerate. Otherwise \(U\cap\tau U=0\), since a
nonzero \(\tau\)-invariant intersection would contain a pair with
nonzero pairing, and
\[
              B(Aw,z)+B(w,Az)=\nu(A)B(w,z)                          \tag{7}
\]
would put \(\nu\) in \(E(U)\). By (6) the two functional spaces
are disjoint, forcing \(c(U)\le1\). A nonzero such \(U\) is one
character with all its copies, since the connected image has
dimension one and contains the scalars.

Take a nonstable optimal \(W\) and put \(T=\sum_g gW,\ U=\bigcap_g gW\).
Both are stable optimal, by finite-dimensionality. The space \(T\)
contains a constituent of dimension at least two by commutant
invariance. Thus \(T\) is \(\tau\)-invariant. Any character component
in \(T\) belongs wholly to \(U\), again by commutant invariance.
Consequently \(U\) cannot be a nonzero character space with
\(\nu\notin E(U)\), since then \(\tau U\) too would be a character
component in \(T\), hence in \(U\).

We claim \(U=0\). Otherwise \(U\) is nondegenerate, and the ideal
\(\mathfrak n\) killing it acts by isometries since \(\nu\in E(U)\).
On \(U^\perp\) its restriction ranks are \(c(U+Z)-c(U)\ge\alpha\dim Z\),
with equality for \(W\cap U^\perp\). Choose a smallest nonzero equality
space \(Y\) inside that intersection. Use (6) now for \(\mathfrak n\).
Each \(g\tau Y\) is an equality space since both operations preserve
the ideal and complement. If it differs from \(Y\), its intersection
with \(Y\) is zero by minimality. Then the two functional spaces
are disjoint, so (7) for \(A\in\mathfrak n,\ w\in Y,\ z\in g\tau Y\)
forces \(B(Aw,z)=0\). If the spaces differ for any \(g\), they differ
on a dense open by connectedness. Hence \(\mathfrak nY\) is orthogonal
to the whole span of \(G\tau Y\), which contains \(\tau(\mathfrak nY)\)
by differentiation. Positivity gives \(\mathfrak nY=0\), impossible.
Otherwise \(Y\) is stable, contradicting maximality of \(U\).
This adapts the [isometry argument](K3_SIMULTANEOUS_BRAUER_GROWTH.md#all-minimizing-subspaces)
only after removing the multiplier.

### Independent restrictions force a plane

Choose a smallest nonzero optimal \(X\subset W\). It is nonstable
because \(U=0\). The stable optimal span \(S=\sum_g gX\) is
nondegenerate as above. Write it as a direct sum of \(r\ge2\)
translates \(X_i\), starting with \(X_1=X\). Each new translate
is contained in the previous sum or disjoint from it, by (6) and
minimality, which holds also for translates. As
\(c(S)=\sum_i c(X_i)\), the Lie image \(\mathfrak a\) on \(S\)
allows independent restrictions to these summands. The restriction
map into the direct sum of its individual images is injective
between spaces of equal dimension. In particular
\(AP_i\in\mathfrak a\) for \(A\in\mathfrak a\) and the coordinate
projections \(P_i\). Since \(I\in\mathfrak a\), each \(P_i\) is an
infinitesimal similitude. Here \(\nu\) factors through \(\mathfrak a\)
by nondegeneracy of \(S\).

For a nontrivial projection, (7) makes its zero and one eigenspaces
pair perfectly with each other and be totally isotropic. Indeed the
two eigenvalues must be permuted by \(a\mapsto\nu(P_i)-a\), so
\(\nu(P_i)=1\). Thus \(r=2\). In this Lagrangian decomposition each
diagonal block of any \(A\) is scalar, by applying (7) to \(AP_i\).
Subtracting the appropriate multiple of \(P_i\) from each \(AP_i\)
now isolates the two off-diagonal blocks separately. For
any allowed upper block \(b\) and lower block
\(c\), the commutator gives scalar \(bc\) and \(cb\). Some such
product is nonzero. Otherwise all off-diagonal matrices together
would form an abelian ideal, hence central by reductivity, which
their brackets with \(P_1\) forbid. If both block spaces vanished
the group would preserve \(X\) by connectedness. A nonzero product
makes both blocks invertible and forces each block space to have
dimension one by pairing with this inverse direction. Identifying
the two summands by one such block gives
\(\mathfrak a=\mathfrak{gl}_2\otimes I_M\) and hence the indicated
connected group. In particular \(S\) is a single isotypic component.

We have \(W\cap S=X\), by commutant invariance and \(U=0\).
The multiplier differential on this plane action is trace by (7)
(or the two projections and their brackets). Thus \(\nu\notin E(X)\)
as witnessed by \(P_2\). By (6), \(\nu\in E(W)\) would imply
\(\nu\in E(W)\cap E(S)=E(X)\). Thus (7) makes \(W\) isotropic.
But \(W+S\) is optimal and contains a
nonzero stable optimal space, so by the preceding argument it is
stable, and nondegenerate since it contains \(S\). Isotropy forces
\(W\subset X\oplus S^\perp\) because \(X\) is Lagrangian in \(S\).
It follows that \((W+S)\cap S^\perp=W\cap S^\perp\) is both
nondegenerate and isotropic, hence zero. This proves \(W=X\).

Finally the multiplier on \(G_S\) is determinant. Its composition
with the lifted Hodge cocharacter has degree one up to sign. Thus
\(\pi_1(\widetilde G)\to\pi_1({\rm GL}_2)=\mathbb Z\) is onto by
determinant, and \(h_S=1\). The pointwise stabilizer of a line is
\(\mathbb G_a\rtimes\mathbb G_m\), so its inverse image too is
connected. This proves the lemma.

### Geometrically isotypic varieties

For a single character component in \(\mathcal O\) the projected
character on \(\widetilde G\) is primitive. A Hodge cocharacter
or its complex conjugate has pairing of absolute value one, since
the Hodge weights of the pair on that line are \(1,0\) in some
order up to convention. Thus \(h_U=1\).

For a power of a geometrically simple variety, \(V\) is rationally
isotypic by the Hodge description of homomorphisms of abelian
varieties ([Le Fourn–Lombardo–Zywina, Lemma 2.2 and (3.2)](sources/le-fourn-lombardo-zywina-2208.02345v2.pdf#page=5)).
In particular the geometric isotypic components form a single
Galois orbit, since a union of orbits gives a rational central
idempotent in the commutant. The sum of conjugates of any stable
optimizer is optimal, so \(V\) is optimal. If \(\nu\in E(U)\),
the same holds for every Galois conjugate, since \(\nu\) is rational.
By (6) their intersection is nonzero and hence all of \(V\). The
only possible proper stable optimizers are therefore the characters
just treated. This proves the reduction of (3) to (4).

## From local costs to growth

The proof here needs only the independent product comparison, either
from the proposition or directly from CM reciprocity. For a finite
subgroup \(H=\bigoplus H_\ell\) of geometric torsion the model cost
is \(I(H)=\prod I_\ell(H_\ell)\), the product of pointwise indices.
Finite subgroups of cost at most \(D\) up to a constant suffice,
with the constant in opposite directions for the two bounds.
Indeed \(K(H)\) realizes \(H\), and every finite subgroup of
\(A(L)\) costs at most \([L:K]\) in the actual image. The uniform
bounds on finite subgroups also imply finiteness of the torsion in
question and existence of the maximum.

### The first layer and higher depths

Outside a fixed finite set use smooth reductive models and an étale
isogeny. Over a finite Galois field spread out the isotypic projectors,
the groups and maps for the optimal sums, their kernels, connected
components and representatives, and the plane descriptions (5).
This is a finite list, with one family of lines per exceptional
component. Enlarge the field to split the tori and the reductive
groups in question. After inverting finitely many primes, all
dimensions, smooth kernels, geometric component counts and connected
root data persist. One can spread the split group identifications
and the finitely many translates of each connected kernel, clearing
denominators in the maps, inverse maps and identities.

The lower rank bound and list of equality spaces persist over
\(\overline{\mathbb F}_\ell\). On each Grassmannian rank upper bounds
are minors. The listed points and line families are closed, the
latter being the images of projective lines under \(L\mapsto L\otimes M\).
A violation or an unlisted equality is constructible with empty
geometric generic fiber, hence occurs at only finitely many primes.
This argument also gives the rank inequality over characteristic-zero
local fields. At good primes Frobenius must preserve any selected
rational equality space and hence its supporting isotypic components.

Use a basis \(v_i\) of the Tate lattice \(\Lambda_\ell\) putting
\(H_\ell\subset(\Lambda_\ell\otimes\mathbb Q_\ell)/\Lambda_\ell\)
in elementary divisors \(v_i/\ell^{e_i}\) modulo the lattice.
Let \(W_j\) be the residue span of the \(v_i\) with \(e_i\ge j\).
Smoothness and the differential of the isogeny give
\[
 |H_\ell|=\ell^{\sum_j\dim W_j},\qquad
 I_\ell\ge
 \frac{|\widetilde G(\mathbb F_\ell)|}
      {|{\rm Fix}_{\widetilde G}(W_1)(\mathbb F_\ell)|}
             \ell^{\sum_{j\ge2} c(W_j)} .                            \tag{8}
\]
Indeed the stabilizer reduces into the indicated pointwise group,
and its intersection with depth \(j-1\) maps at the next step
into the Lie subspace killing \(W_j\). The ambient kernel maps
onto the whole Lie algebra. These constraints give lower bounds
on indices even if not all allowed lifts occur.

We detail the finite-field estimates to track terms of order \(1/\ell\).
For \(q=\ell\) and a connected reductive group \(J\) of dimension \(a\)
from our list,
\[
 |J(\mathbb F_q)|=q^a\left(1-\frac{{\rm tr}(F\mid X^*(J)_{\mathbb Q})}{q}
                     +O(q^{-2})\right),                              \tag{9}
\]
where \(F\) acts on geometric characters by the finite-order Galois
action. Indeed choose a rational Borel and maximal torus by Lang's
argument. For a connected smooth group the twisted conjugation
orbits under \(y\mapsto z^{-1}y\,{\rm Frob}(z)\) are open by their
differentials and hence form a single orbit. This also proves
surjectivity on finite points for quotients with smooth connected
kernel. The torus contributes \(\det(qI-F)\) on its character space
by the degree of Frobenius minus identity (Smith reduction).
Unipotent radicals contribute the power given by dimension, by
root heights and vector group descent. In the flag variety
only Frobenius-stable Bruhat cells contribute. A fixed Weyl
element has a rational representative by Lang on the torus,
and the unipotent subgroup parametrizing its cell has the same
height filtration, giving \(q^{\operatorname{length}(w)}\) points.
The longest element is fixed. The cells one dimension down
correspond to fixed simple roots, whose
number is the trace on the root span. This cancels that part of
the torus trace, giving (9). Inverse Frobenius gives the same traces.

For arbitrary \(W_1\) the denominator in (8) is
\(O(q^{\dim G-c(W_1)})\). Its dimension is at most that of its
tangent space at identity by translations, and its degree is
uniformly bounded by the fixed equations and bounded-degree
stabilizer conditions. The affine point bound follows by slicing
each positive-dimensional geometric component with a nonconstant
coordinate at all \(q\) values and using the hyperplane degree
bound inductively. For a nonoptimal first layer the positive
excess in \(c(W_1)-\alpha\dim W_1\) is bounded below by the
reciprocal of the denominator of \(\alpha\). The extra power of
\(\ell\) absorbs the constant, giving \(I_\ell\ge |H_\ell|^\alpha\)
after finitely many exclusions.

For a stable optimal first layer \(U\), its denominator counts
\(N_U(\mathbb F_q)\), with at most \(h_U\) translates of the
identity component contributing, and all contributing at completely
split primes. Therefore
\[
 \begin{aligned}
 \log I_\ell&\ge\alpha\log |H_\ell|-\log h_U-O(1/\ell),\\
 \log I_\ell&\ge d_U\log\ell-\log h_U-O(1/\ell).
 \end{aligned}                                                       \tag{10}
\]
On \(U\) alone at level one these hold with equality to this
precision at split primes. If \(h_U=1\), the first-layer index at
every prime fixing \(U\) is exactly \(|G_U(\mathbb F_q)|\).
A full first layer on \(U\) is the corresponding subgroup of
\(A[\ell]\) via the comparison lattice. At a fixed completely
split good prime we may increase its depth on the lifted summand
to any \(e\), multiplying the cost by \(\ell^{d_U(e-1)}\) and
the order by \(\ell^{\dim U(e-1)}\), since the smooth kernel
and ambient group lift at every depth.

In (5) the first-layer index is \(q^2-1\). To see this even on
descent, the supporting \(S\) is Frobenius-stable and the quotient
map to \(G_S\) is onto on rational points by connectedness.
In the geometric tensor description the semilinear Frobenius on
\(S\) is a pair of matrices times coordinate Frobenius. Indeed its
linear part normalizes the full matrix algebra on the plane, so it
acts by an inner automorphism there, with remaining factor in the
commutant. Matrix units give innerness by a change of basis.
Lang on the two general linear groups removes both matrices.
The line is now rational and the index counts nonzero vectors.
This has just \(O(q^{-2})\) log saving, so no component correction.

At a fixed exceptional prime \(p\) the uniform cost is
\(\gg_p |H_p|^\alpha\). Here are details following the
[fixed-prime logarithm argument](K3_SIMULTANEOUS_BRAUER_GROWTH.md#counting-the-first-layer).
At depth \(s\ge2\), log identifies the group with
\(p^s(\mathfrak g_{\mathbb Q_p}\cap{\rm End}(\Lambda_p))\) and
preserves congruences in both directions. The logarithm is tangent
by differentiating interpolated integral powers. Conversely the
left invariant derivation of a Lie vector preserves the group
ideal, so Taylor expansion puts its small exponential in the group.
The series give the congruence claim, including at two. Fixing a
generator by \(\exp A\) is equivalent to \(Av_i\in p^{e_i}\Lambda_p\)
since \(\exp A-I\) is \(A\) times an integral unit matrix.
Order \(e_i\) decreasingly. Select independent rows of the maps
\(A\mapsto Av_i\) greedily over \(\mathbb Q_p\), in this order on
the Lie lattice. At each basis the final square determinant has
bounded valuation in a neighborhood. Finitely many such choices
suffice by compactness of the basis space. With \(r_i\) the cumulative
rank at the center of the chosen neighborhood, the bounded index
of the row image gives log index to base \(p\) at least
\(\sum_i(r_i-r_{i-1})e_i-O(1)\), \(r_0=0\), by counting modulo
a power beyond all depths. The initial \(s\) changes the bound
only by a constant. Summation by parts and \(r_i\ge\alpha i\)
give the assertion.

### Spending the degree budget

Sum (10) over good primes with stable optimal first layer, labelled
\(U_\ell\). Every such prime costs \(\gg\log\ell\) in log degree.
There are \(O(x/\log x)\) by separating primes below \(\sqrt x\),
and their reciprocal sum is \(O(1+\log\log x)\) by partial summation
up to \(x\) and the count for the tail. We use the elementary
[Chebyshev estimates](K3_SIMULTANEOUS_BRAUER_GROWTH.md#a-bounded-factor-estimate-for-rank-one)
\(\pi(y)\asymp y/\log y\) and \(\sum_{p\le y}\log(y/p)=O(y/\log y)\).
Consequently
\[
 \alpha\log|H|\le x+\sum_\ell\log h_{U_\ell}+O(1+\log\log x),\qquad
 (\log x)\sum_\ell d_{U_\ell}\le x+O(x/\log x).
\]
For the second inequality first sum the second bound of (10), then
replace \(\log\ell\) by \(\log x\), bounding the shortfall by
\(\dim G\sum_{p\le x}\log(x/p)\). This proves the upper bound in
(3) since \(\log h_U\le\lambda d_U\).

Fix a maximizing \(U\) in \(\mathcal O\). By [Chebotarev, natural
density, Theorem 3.1](sources/lenstra-chebotarev-density-notes.pdf#page=3)
there are enough completely split good primes below \(C x\), for
large fixed \(C\), to choose
\[
 \left\lfloor\frac{x-C_2}{d_U\log x+C_1}\right\rfloor
 =\frac{x}{d_U\log x}+O(x/(\log x)^2)
\]
of them including one fixed prime. Here \(C_1\) bounds the extra
log cost of a full first layer and \(C_2\) covers the adelic comparison.
Take these layers and raise the depth at the fixed prime until
only bounded log budget remains. Each chosen prime saved
\(\log h_U+O(1/\ell)\) exactly once. This proves (3) and completes
the proof of (1). In particular no density multiplier occurs in
the coefficient.

## When the component correction vanishes

**Corollary (The remaining logarithmic factor).**

Under the hypothesis of (3), suppose \(\lambda=0\). Use a finite
Galois group \(\Delta\) through which the actions on the optimal
sums and their character lattices factor. Set
\[
 b(\sigma)=\max\big(\{0\}\cup
   \{{\rm tr}(\sigma\mid X^*(G_U)_{\mathbb Q}):
                     U\in\mathcal O,\ \sigma U=U\}\big),\qquad
 \kappa=|\Delta|^{-1}\sum_{\sigma\in\Delta}b(\sigma).
\]
Then \(\kappa\ge1\) and
\[
                     T_A(D)\asymp D^\beta(\log\log D)^{\beta\kappa}.
                                                                    \tag{11}
\]

Here \(b\) depends only on the conjugacy class of the cyclic subgroup
generated by \(\sigma\). Indeed the fixed sums are unchanged under
changing generators, and rational traces are unchanged by raising
roots of unity to an exponent coprime to their orders. For any such
function \(f\) we have, omitting a fixed finite set including ramified
primes,
\[
 \sum_{p\le y} f(F_p)/p
   = \left(|\Delta|^{-1}\sum_\sigma f(\sigma)\right)\log\log y+O(1).
                                                                    \tag{12}
\]
To see this, use the permutation characters on \(\Delta/C\), one
per conjugacy class of cyclic subgroups \(C\). Their evaluations
at generators form a triangular matrix ordered by subgroup size,
with nonzero diagonal, since a fixed coset requires containment in
a conjugate. Each has mean one by transitivity. Its Frobenius value
counts degree-one primes in the corresponding fixed field by
[the splitting rule, Fact 2.1](sources/lenstra-chebotarev-density-notes.pdf#page=3).
Higher residue degrees have summable reciprocal norms. Apply
[Garcia–Lee, Theorem 1 (B1)–(B2), §2.4](sources/garcia-lee-2007.10313v4.pdf#page=2)
for fields of degree at least two. For \(\mathbb Q\) one can use
\(\log\zeta(1+1/\log y)=\log\log y+O(1)\) by integral comparison.
Prime powers contribute \(O(1)\), and Chebyshev and partial summation
bound the tail beyond \(y\) and the cost of replacing \(p^{-1-1/\log y}\)
by \(p^{-1}\) below \(y\) by \(O(1)\).

The sum of all stable optimal spaces is rational and nondegenerate
by \(\tau\)-invariance. Its image has the nonzero rational multiplier
character, so the mean of its trace, the dimension of invariants,
is at least one. This proves the assertion about \(\kappa\).
By (8)–(9) the saving \(\alpha\log |H_p|-\log I_p\) at a good prime
is at most \(b(F_p)/p+O(p^{-2})\), with this precision attainable
by choosing a maximizing first layer or none. The exceptional
lines give \(O(p^{-2})\). Summing up to \(x\) by (12) and bounding
the selected tail as above proves the upper bound. For the lower
bound use maximizing layers through \(\sqrt x\) at total log cost
\(O(\sqrt x\log x)=o(x)\). Reserve one fixed split prime to fill
the budget by full levels of an optimal sum. Since
\(\log\log\sqrt x=\log\log x+O(1)\), (12) proves (11).

### A product where the full index gives the wrong test

Let \(B\) be the fourfold above and \(C\) an elliptic curve with CM
by an imaginary quadratic field disjoint from the normal closure of
\(E\). Work over a common number field and take \(A=B\times C^m\),
\(m>8\). The joint torus is the fiber product of the two tori over
the common multiplier. Indeed a cocharacter is given by the five
coordinates for \(B\) and one new coordinate for \(C\), its other
coordinate determined by the multiplier. Each translate on \(B\)
occurs with either choice on \(C\) by disjointness. Subtraction gives
the new coordinate integrally, leaving the index two on \(B\).
Thus the translates span this torus rationally and have index two
integrally. Include both reflex fields in the base. In the joint
unit-idèle argument the two norm formulas on the same restriction
of scalars from the base field have as columns precisely these
simultaneous translates. Their joint image is the stated torus,
and quotient by the connected kernel gives its maximal cover. In
particular the local images have full Lie algebra, giving the
hypothesis of (3) in this example.

The two \(C\)-weights have multiplicity \(m\) and are independent.
A selection with \(j=0,1,2\) of these and any \(B\)-weight has rank
at least \(j+1\), since no \(B\)-weight lies in their span. Its
dimension is at most \(jm+8<(j+1)m\). Thus only sums supported on
\(C^m\) attain \(\beta=m\). Their projected cocharacter lattices
are full. Hence \(\lambda=0\) despite the full index two. In (11)
the maximum trace is two at split primes of the quadratic field
and zero at inert primes, giving \(\kappa=1\).

## A sharp comparison for the fourfold

Here only a full first layer is optimal. At good primes write
\(a_p=5\log p-\log 2\) and \(t_p={\rm tr}(F_p\mid X^*(T)_{\mathbb Q})\).
Its log cost is
\[
                         a_p-t_p/p+O(p^{-2}).
\]
The mean trace is one. On cocharacters over \(\mathbb Q\) there is
the common weight line plus the span of the \(f_i\), on which
complex conjugation acts by minus one. Dualizing preserves the
mean. Thus \(\sum_{p\le y}t_p/p=\log\log y+O(1)\) by (12).

Put \(n=n(D)\). The elementary prime estimates above show that
the cost sum through \(y\) is comparable to \(y\) and the next prime
is \(O(y)\). Thus \(p_n\asymp x\) and the unused nominal cost is
\(O(\log x)\). Replacing each \(\log p\) by \(\log x\) in the prefix
costs \(O(x/\log x)\) in total, so \(n=x/(5\log x)+O(x/(\log x)^2)\).
Take full first layers on the first \(n\) primes
except the fixed exclusions. Their actual model log cost is at most
\(x-\log\log x+O(1)\), allowing the fixed comparison loss. Fill
the budget to bounded log error at one fixed prime of this prefix.
This gives
\[
              \alpha\log T_B(D)\ge x+n\log 2+\log\log x-O(1),
                   \qquad \alpha=5/8 .
\]

For the upper bound let \(P\) consist of the good primes with full
first layer and \(r=|P|\). The cost and saving bounds give
\[
  \sum_{p\in P} a_p\le x+O(1+\log\log x),\qquad
  \alpha\log |H|\le x+r\log 2+\sum_{p\in P}t_p/p+O(1).
\]
If \(r<n/2\) the claim follows from the absolute reciprocal sum
bound. Otherwise \(p_r\gg x\) and \(p_r\ll x\) by the cost bound.
The first inequality compared to the cheapest prefix implies
\(r\le n+O(1)\). Let \(m\) count primes up to \(\sqrt x\) absent
from \(P\). Relative to the cheapest \(r\) primes each omission
costs at least \(c\log x\) for fixed \(c>0\), by pairing omitted
primes with replacements above \(p_r\). Hence
\[
 c m\log x\le x-\sum_{j\le r}a_{p_j}+O(1+\log\log x)
             \le O((1+\max(n-r,0))\log x).
\]
In particular \(r\le n-c' m+O(1)\) for some \(c'>0\).
The trace sum over \(P\) is at most
\(\log\log x+O(1)+\epsilon m\) for any fixed \(\epsilon>0\).
Indeed the reciprocal sum from \(\sqrt x\) to \(x\) is bounded,
the selected tail is bounded, and each omitted prime except finitely
many changes the sum by at most \(\epsilon\). Choose
\(\epsilon<c'\log 2\). This proves the matching upper bound and (2).

## Scope and review

The general assertion is an implication from rational Mumford–Tate
at one prime. [The December 2026 preprint, Theorem 1.1](https://mathcommunity.github.io/oai-math-revised/papers/The-Mumford-Tate-conjecture-for-abelian-varieties-December-11-2026/paper.pdf#page=1)
states the required equality for every abelian variety over a number
field. Its proof and period estimates are outside this review and no
result here relies on that claim. The CM inputs above suffice
independently. No uniformity over varieties or priority claim is
intended. The comparisons \(\asymp\) allow bounded factors and do
not assert limiting constants.

Internal written argument. Independent review should check the
simultaneous unit restriction, the maximal tower lift, the stable
core and independent-column arguments, descent of the exceptional
line families, the fixed-prime estimates and the omitted-prime bound.
