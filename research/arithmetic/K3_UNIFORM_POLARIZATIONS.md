# A degree bound for K3 polarizations and unpolarized Shafarevich counts

Fix a number field \(K\) of degree at most \(D\) and a K3 surface \(X/K\).
Write \(P=\operatorname{Pic}(X_{\bar K})\) with the intersection form and
\(M=P^{G_K}\). Write \(\Delta\) for absolute lattice discriminant.
A polarization here is a **class** in \(M\), ample over \(\bar K\).
For a quasi-polarization require big and nef instead. Primitivity is in \(P\).

**Theorem (Uniform degree).**

There is a primitive quasi-polarization over \(K\)
of square at most \(H(D)\), and a primitive polarization over \(K\) of square
at most \(3^{40}H(D)\). One choice is
\[
\begin{aligned}
 n&=2^{28},\qquad g=n/2,\qquad c=2\cdot 3^{28^2},
       \qquad a=\operatorname{ack}(6,g+9),\\
 B(D)&=g^{56}n^{n^2}(acD)^a,\\
 H(D)&=4\cdot25^{19}\cdot 3^{16000}B(D).
\end{aligned}                                                    \tag{1}
\]
Here \(\operatorname{ack}\) is Mathlib's Ackermann function. This is a
computable polynomial in \(D\) with an enormous fixed exponent.
There is no reduction hypothesis. No algorithm for finding the Picard group
of a presented surface is needed to evaluate the bound.

The arithmetic input is the geometric part of
[Alpöge–Anonymous–Claude, project 01](#the-endomorphism-input).
The [count over \(K\)](#counting-over-the-original-field) uses in addition
Goel's polarized Theorem 1.1(2). A separate [geometric count](#a-geometric-count-over-varying-fields)
uses a different counting input. These are written deductions using the cited
theorems, with their respective dependencies. They have not been independently
reviewed or formalized here.

## Where the constants enter

[Orr–Skorobogatov–Zarhin (OSZ), §5, Proposition 5.1 and Theorem 5.2](https://arxiv.org/pdf/1809.01440#page=24)
deduce bounded geometric Picard discriminant from Coleman. We use the
even unimodular choice in their discussion, also used by
[Takamatsu, Proposition 3.2.1 and §§3.2–3.3](https://arxiv.org/pdf/1810.12279#page=9).
We bound the field of a **single** lift and keep its integral Betti lattice.
We then compare two traces and bound the index of the orthogonal splitting.
No field of definition of a simultaneous section enters (1).

[She, Proposition 4.1.2](https://arxiv.org/pdf/1705.09038#page=8)
and [Takamatsu, Lemma 4.3.1](https://arxiv.org/pdf/1810.12279#page=18)
discuss bounding polarization degrees via Picard lattices.
[Goel, Proposition 4.2](https://hexagonmath.org/pdf/2612.01120v1#page=18)
uses a thin convex body and uniqueness in the geometric nef chamber for
Enriques surfaces. We adapt this argument to variable discriminant and
prove the needed uniqueness directly on integral positive classes.
In particular, a wall coming from a geometric curve need not be defined
by a root of \(M\). We also give an explicit move off all walls.

## The endomorphism input

For an order \(R\) let \(D_{\rm reg}(R)\) be the absolute determinant of
\((x,y)\mapsto \operatorname{Tr}(L_{xy}\mid R_{\mathbb Q})\) in an integral
basis, where \(L_b\) is left multiplication. For an abelian variety \(A/F\)
of dimension \(g\) with \([F:\mathbb Q]\le e\), we use
\[
  0<D_{\rm reg}(\operatorname{End}_{\bar F}A)\le (ae)^a.           \tag{2}
\]
In the [retained statement](sources/alpoge-project-01/AbelianVarietyEndomorphismRings.lean)
embed \(F\) in the chosen algebraic closure of \(\mathbb Q\) and use the
first existential in `UniformEndRings`, with `geometricGrp` the pullback.
`HasEndRing` preserves addition and composition. `Order` uses the determinant
of the regular trace in `traceDiscr`. Neither the small generators nor a
choice of integral representation of the order is required. The
[abelian surface application](HECKE_UNIFORM_KUMMER_EXPONENT.md#the-arithmetic-input)
uses the other branch at \(g=2\).

The retained file agrees with [Sutherland's edition, d4095ece](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/further/statements/AbelianVarietyEndomorphismRings.lean).
The [bridge](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/further/bridges/AbelianVarietyEndomorphismRingsProved.lean)
identifies the geometric base change and dimension definitionally and applies
[`TorsionPoints.uniformEndRings`](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/01-torsion-lang-silverman-shafarevich/src/P/EffectiveAbelianVarieties/UniformTorsionBounds/TorsionConjecture.lean#L114).
[Sutherland's report](https://math.mit.edu/~drew/alpoge-anon-claude/further/index.html#AbelianVarietyEndomorphismRings)
records the axiom, comparison and kernel checks. We inspected those sources
without a local replay.

## One lift at fixed level

**Proposition (Field and Betti lattice).**

For a chosen complex embedding there is an abelian variety \(A/F\) with \([F:K]\le c\), of dimension \(g\),
whose integral first Betti realization is the full Clifford lattice of
\[
                  L=U^2\oplus E_8^3
\]
with the Kuga–Satake structure for the embedded period of \(X\).
Here \(U\) is the hyperbolic plane, \(E_8\) is positive definite, and the
quadratic form is \(Q(x)=(x,x)/2\). In particular left multiplication
embeds \(L\) as a Hodge lattice of weight zero in the endomorphisms of
this realization, with the trace factor computed below.

*Proof.* Take any ample class over \(K\) and divide by its geometric
divisibility. Such a class exists by projectivity, and the primitive root
is fixed because \(P\) is torsion-free. Write its square as \(2d\).
Use the **negative** of cup product on primitive cohomology. The primitive
lattice is
\[
                   L_d=U^2\oplus E_8^2\oplus\langle 2d\rangle .
\]
Use the characteristic-zero period map of
[Madapusi Pera, arXiv:1301.6326v3, §§2.1–2.3, 3.1–3.4, 4.1, Proposition 4.2 and Corollary 4.4](https://arxiv.org/pdf/1301.6326#page=16).
The determinant orientation costs degree at most two. The oriented point
maps over that field into the orthogonal Shimura stack at level
\(K_d=\ker(\operatorname{SO}(L_d\otimes\widehat{\mathbb Z})
\to O(L_d^\vee/L_d))\). In complex uniformization choose a marking as
in §4.1 so the period is represented by \([h,1]\), with \(h\) its oriented
negative two-plane. The determinant choice can be switched by reflection
in a norm-two vector in a hyperbolic summand, trivial on the discriminant.

Embed \(L_d\) in \(L\) by using
\((1,1,b_1,b_2,b_3,b_4,0,0)\) in the third \(E_8\), with
\(\sum b_i^2=2d-2\) by four squares. Its coordinate sum is even and its
zeros and first coordinate exclude division in the integral or half-integral
cosets of \(E_8\). Thus the embedding is primitive, including for \(d=1\).
Extend an element of \(K_d\) by the identity on the rational complement.
This preserves the integral overlattice at every prime, since the gluing
subgroup in the two discriminant groups is fixed pointwise.
Write \(r\) for this orthogonal inclusion.

Take the principal level-three subgroup \(J\) of
\(\operatorname{SO}(L\otimes\widehat{\mathbb Z})\).
The index of \(K_d\cap r^{-1}J\) in \(K_d\) is at most
\(|\mathrm{GL}_{28}(\mathbb F_3)|<3^{784}\).
The level cover is finite étale over the stack, with fiber the coset set
after pullback to an object. Choose the geometric lift represented by
\([h,1]\) at this finer level. Its residue degree over the oriented field
is at most that index. Functoriality of canonical models for the orthogonal
embedding (OSZ, pp. 26–27) gives the point \([r(h),1]\) at level \(J\)
over this field. Equivalently one can work on coarse spaces, where the
geometric fibers at the level change have cardinality at most the index.

### Integral lifting, including at two

Let \(C=C(L,Q)\), with \(x^2=Q(x)\), and let \(\widetilde J\) be the
elements of \(\operatorname{GSpin}(L_{\mathbb Q})(\mathbb A_f)\) that
are units of \(C^+\otimes\widehat{\mathbb Z}\) and equal to one modulo
three. We claim \(\operatorname{ad}(\widetilde J)=J\).
One inclusion follows from \(C_{\mathbb Z_p}\cap L_{\mathbb Q_p}=L_{\mathbb Z_p}\)
in the ordered monomial basis, also giving the congruence at three.

For the converse, at any prime \(p\) lift the local isometry \(u\)
over \(\mathbb Q_p\) by a product of an even number of reflecting vectors
(Cartan–Dieudonné). Scale the product by a scalar to a primitive
\(b\in C^+_{\mathbb Z_p}\). Then \(bx=u(x)b\) for \(x\in L_{\mathbb Z_p}\).
The full Clifford algebra modulo \(p\) is central simple, also at two.
Indeed the polar form is perfect and the rank is even. Over the algebraic
closure, successively split hyperbolic planes by taking an isotropic
vector, a partner pairing to one, and subtracting the partner's quadratic
value times the first vector from the partner. For a hyperbolic sum the
exterior and contraction operators on the exterior algebra of a maximal
isotropic summand give the full matrix algebra. Products of the coordinate
occupation projections and their complements select individual basis
monomials, and creation and contraction then give all matrix units.
Dimensions agree by the Clifford basis theorem. This proves the assertion
by scalar extension.

Modulo \(p\) the nonzero right ideal \(\bar b C_{\mathbb F_p}\) is also
a left ideal by the intertwining identity and surjectivity of \(u\) on
the generators. Thus \(\bar b\) is a unit. Invertibility of the matrix
of left multiplication lifts this to \(\mathbb Z_p\), and the inverse is
even. At three, \(\bar b\) centralizes every generator and is a nonzero
scalar. Rescale by a unit to make it one. This proves the claim without
assuming smoothness of a chosen integral spin model at two.

### The central fiber and the integral representation

The map of spin to orthogonal Shimura varieties at these levels is over
\(\mathbb Q\) (OSZ, pp. 24–25). The domains agree. In the double quotient,
any two lifts of a geometric point differ by a central finite idele.
Indeed lift the rational orthogonal element relating representatives by
Cartan–Dieudonné over \(\mathbb Q\), and lift the right level element by
the preceding calculation. The remaining discrepancy is in the scalar
kernel. But
\[
  \mathbb A_f^\times/
  \big(\mathbb Q^\times(\widetilde J\cap\mathbb A_f^\times)\big)=1 .
\]
A rational scalar clears all valuations, and a sign makes the unit at
three equal to one modulo three. In particular the specific spin lift
\([\tilde h,1]\) above \([r(h),1]\) is unique and descends over the same
field. The level-three groups are neat. In the faithful representations
on \(L\) and \(C\) the eigenvalues at three lie in
\(1+3\overline{\mathbb Z}_3\), a torsion-free group by the logarithm.
Thus this argument takes place on varieties, with no residual gerbe.
For the scalar calculation we use the full double quotient, in which
\(-1\) acts trivially on the domain, as in [Goel, Lemma 4.1, Step 1](https://hexagonmath.org/pdf/2612.01120v1#page=15).
Even using only positive rational scalars gives at most two lifts and
would suffice on replacing \(c\) by \(2c\).

For clarity, the last input is the full left regular spin representation
on \(C\), with the stabilizer of \(\widehat C\) acting trivially on
\(C/3C\) as Siegel level. See
[Madapusi Pera, arXiv:1212.1243v6, §§1.1–1.4, 3.4–3.6](https://arxiv.org/pdf/1212.1243#page=16)
for the rational representation, conjugation subspace and symplectic
embedding, and [Takamatsu, Definition 3.2.5 and Remark 3.2.6](https://arxiv.org/pdf/1810.12279#page=11)
and OSZ, p. 25, for the integral Siegel level. For example, take
\(j=(e_1-f_1)(e_2-f_2)\) in the two hyperbolic planes with standard
isotropic bases. Use \(\pm\operatorname{tr}_{C}(xjy^*)\) with reversal
\(*\) and the sign for the chosen component. This regular trace is a
positive scalar multiple of the reduced trace of §1.6. To check definiteness
at the reference plane, extend the two negative unit vectors to a real
orthogonal frame with all remaining quadratic values one. For each ordered
monomial \(u\) in this frame, \(uju^*=j\), since each frame vector
\(v\) has \(vjv=j\). Hence the form evaluated on \((u,ju)\) has the
same nonzero sign for every \(u\), and off-diagonal terms vanish by the
zero regular trace of nonconstant monomials. Equivariance up to similitude
transports definiteness. The alternating form is integral and perfect at
three, since \(j\) is a unit and modulo three the matrix size \(2^{14}\)
multiplying the reduced trace is a unit.
Left multiplication by \(\widetilde J\) preserves the lattice, acts as
identity mod three and has unit similitude. Thus the Shimura morphism
over \(\mathbb Q\) goes to the moduli of polarized abelian varieties with
level three, which carries the universal abelian variety. At finite
component \(1\) the lattice is exactly
\(C_{\mathbb Q}\cap\widehat C=C\), of rank \(n\), giving dimension \(g\).
One can use the homology convention for Siegel data or the dual abelian
variety for cohomology. Dualization transposes endomorphisms and preserves
the trace pairing. Conjugation on left multiplication by vectors is the
orthogonal representation. This gives the asserted Hodge embedding and
completes the field bound \(2\cdot3^{784}\). \(\square\)

## Two discriminant comparisons

**Proposition (Geometric discriminant).**

With (2), \(\Delta(P)\le B(D)\).

*Proof.* First work in \(L\) with the Hodge structure of the embedded
period. Put \(N=L\cap L_{\mathbb C}^{0,0}\) and \(T=N^\perp_L\).
The orthogonal complement of \(L_d\) in \(L_{\mathbb Q}\) has type
\((0,0)\), so \(T\) lies in \(L_d\) by primitivity. In \(L_{d,\mathbb Q}\)
the rational \((0,0)\) classes are the primitive algebraic classes by
Lefschetz \((1,1)\). Together with the original polarization they span
\(P_{\mathbb Q}\) in full K3 cohomology. Thus \(T\) is exactly the
transcendental lattice with sign reversed. Here geometric Picard groups
are unchanged on extension to \(\mathbb C\), since the K3 Picard scheme
is étale in characteristic zero. In either unimodular lattice a primitive
nondegenerate sublattice and its orthogonal complement have equal absolute
discriminant. Indeed restriction onto the dual of the sublattice is
surjective, with kernel the complement, so the index of the orthogonal sum
equals either discriminant. Consequently
\[
                        \Delta(P)=\Delta(T)=\Delta(N).
\]

On \(W=\operatorname{End}_{\mathbb Z}(C)\) take the unimodular form
\(\langle x,y\rangle=\operatorname{tr}_{C}(xy)\).
Let \(R\) be its lattice of integral Hodge endomorphisms. By complex
uniformization and algebraicity of homomorphisms of abelian varieties this
is \(\operatorname{End}_{\bar F}A\), up to opposite ring. For the base
extension assertion, spread a complex homomorphism over a connected
finite type \(\bar F\)-base and specialize to a closed point. On each
torsion group it is constant since these are finite constant groups,
and torsion is dense. This identifies the original homomorphism with the
base change of its specialization. See also
[Milne, I, Theorems 1.1 and 2.9](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf#page=20).

We compare \(\Delta_W(R)\) for this form with (2). Over \(\mathbb C\)
write the endomorphism algebra as \(\prod_i M_{s_i}(\mathbb C)\).
Semisimplicity also follows from (2), since a nilpotent radical lies in
the radical of the regular trace form. On factor \(i\) the regular trace
is \(s_i\) times the ordinary matrix trace, the same for the opposite
ring. The representation on \(C_{\mathbb C}\) has multiplicity \(m_i\)
of the column module, with \(1\le m_i\le n\) by faithfulness. Thus the
determinant ratio, unchanged by simultaneous basis change, gives
\[
 \Delta_W(R)=D_{\rm reg}(R)\prod_i(m_i/s_i)^{s_i^2}
       \le n^{n^2}(acD)^a,                                      \tag{3}
\]
as \(\sum_i s_i^2\le n^2\). For instance scalars acting on \(n\) coordinates
have trace discriminant \(n\) and regular discriminant one.

For left multiplication by vectors the relation \(xy+yx=(x,y)\)
and cyclicity give \(\langle x,y\rangle=g(x,y)\), where \(g=n/2\).
This factor uses the half-square convention for \(Q\).
The sublattice \(L\subset W\) is primitive by evaluation at \(1\) and the
ordered monomial basis. Therefore
\[
                  [W:L\oplus L^\perp]=g^{28}.
\]
Both summands are rationally Hodge substructures, since the trace pairing
is invariant for conjugation. Hence
\(R\cap(L\oplus L^\perp)=N\oplus (R\cap L^\perp)\). The index of the
right side in \(R\) divides \(g^{28}\) by injection of quotients.
The orthogonal sum is nondegenerate by (3), so its second integral
determinant has absolute value at least one, also in rank zero. Thus
\[
 \Delta(N)\le g^{\operatorname{rk}N}\Delta(N)
     \le g^{56}\Delta_W(R)\le B(D).
\]
In particular we did not bound the determinant of an arbitrary sublattice
by that of its ambient lattice. The bounded index is essential. \(\square\)

## A small invariant class

**Proposition (From a lattice to a quasi-polarization).**

For any \(X/K\)
as above, there is a primitive invariant big and nef class \(h\) satisfying
\[
        0<h^2\le 4\cdot25^{19}\Delta(M)
                  \le 4\cdot25^{19}3^{16000}\Delta(P).              \tag{4}
\]

*Proof.* Let \(G\) be the Galois image on \(P\). It is finite since a
finite basis is defined over a finite extension. Its order \(b\) is at most
\(3^{400}\), by the rank bound 20 and torsion-freeness of the kernel of
reduction mod three (apply the matrix logarithm). The lattice \(M\)
contains an ample class and is primitive in \(P\). Its signature is
\((1,r-1)\) by the index theorem, with \(1\le r\le20\).
For \(x\in P\), the sum \(\sum_{\sigma\in G}\sigma x\) lies in \(M\) and
its difference from \(bx\) lies in \(M^\perp_P\). Thus the orthogonal
sum has index at most \(b^{20}\) in \(P\), giving
\(\Delta(M)\le b^{40}\Delta(P)\).

Choose an real basis on \(M_{\mathbb R}\) so the form is
\(t^2-\sum y_i^2\), with the ample component future pointing.
The Euclidean covolume is \(\sqrt{\Delta(M)}\). The box
\[
 |t|\le 2\cdot5^{r-1}\sqrt{\Delta(M)},\qquad |y_i|\le 1/5
\]
has volume \(2^{r+1}\sqrt{\Delta(M)}\). Minkowski gives a nonzero lattice
vector. Its square is at least \(-19/25\), hence nonnegative by integrality.
A positive square already satisfies the first bound of (4), including
in rank one. If the vector is isotropic, let \(w\) be its primitive root.
The positive generator \(k\) of \((w,M)\) divides \(\Delta(M)\) since
\(w/k\) has order \(k\) in \(M^\vee/M\). Choose \(u\) with \((u,w)=k\).
The squares of \(u+jw\) run through \(u^2+2k\mathbb Z\), so one lies in
\([1,2k]\). For example, for the standard isotropic basis of \(U\) this
gives the sum of the two vectors, of square two. Change sign to the
ample component and take the primitive generator of the ray. This yields a positive vector
\(v\in M\) primitive even in \(P\), by saturation.

### Descent on the geometric positive cone

Fix an integral ample class \(A_0\in M\). For any integral \(x\) in this
positive component and any irreducible curve \(C\) with \(x\cdot C<0\),
adjunction and the index theorem give \(C^2=-2\). Indeed a curve of
nonnegative square is in the closed future cone since it pairs positively
with \(A_0\). Reflect by
\[
                       x\longmapsto s_Cx=x+(x\cdot C)C .
\]
This integral isometry preserves the component, since it fixes a positive
vector in \(C^\perp\). It strictly decreases the positive integer
\(x\cdot A_0\). Every descent therefore ends in a nef class.

Here is why *all* descents from \(x\) end at the same point, including
when some pairings vanish. Suppose two distinct choices \(C,E\) are
available. Then \(0\le C\cdot E\le1\), since otherwise \(C+E\) would have
nonnegative square and negative pairing with \(x\). If the curves are
orthogonal, the steps commute and each remains available after the other.
If \(C\cdot E=1\), put \(p=x\cdot C<0,\ q=x\cdot E<0\). The three steps
\(C,E,C\) have successive tested pairings \(p,p+q,q\) and end at
\(x+(p+q)(C+E)\). The steps \(E,C,E\) have the same endpoint. Induction
on \(x\cdot A_0\) now proves uniqueness. This endpoint is constant on
the orbit generated by these reflections, since for each nontrivial
reflection edge the direction from the end of greater height is a descent.

Galois sends every descent from \(v\) to another from \(v\). The unique
endpoint \(h\) is fixed, even though the individual curves used need
not be fixed. The isometries preserve primitivity and square. Finally
\(h\) is big by Riemann–Roch applied to positive multiples, since their
negatives pair negatively with \(A_0\). This proves (4). \(\square\)

The proof gives the integral positive-square case of the chamber argument
in [Huybrechts, *Lectures on K3 surfaces*, Chapter 8, §2, Corollaries 2.9 and 2.11](https://www.math.uni-bonn.de/people/huybrech/K3Global.pdf#page=150).
It uses no fundamental domain for the automorphism group and makes no
assertion about boundary rays of square zero.

## Moving off the walls

**Proposition (Ample upgrade).**

Every invariant big and nef \(h\) of
positive square gives an invariant primitive ample class of square at
most \(3^{40}h^2\).

*Proof.* Take the finite set \(\mathcal R\) of all effective classes
\(\delta\) of square \(-2\) perpendicular to \(h\) in \(P\), and put
\(z=-\sum_{\delta\in\mathcal R}\delta\). It is invariant. For the Euclidean
metric given by negating the pairing on \(h^\perp\), these roots have
length \(\sqrt2\) and mutual distance at least \(\sqrt2\) by evenness.
Packing disjoint open balls of radius \(1/\sqrt2\) in the ball of radius
\(3/\sqrt2\) gives \(|\mathcal R|\le 3^{19}=:m\), so \(-z^2\le2m^2\).

For every irreducible curve \(C\) perpendicular to \(h\), one has
\(C\in\mathcal R\) by the index theorem and adjunction. Reflection in
\(C\) permutes \(\mathcal R\setminus\{C\}\). In fact every effective
representative of another such root has a component other than \(C\),
as a positive multiple of \(C\) has square \(-2\) only for multiplicity
one. The other components are all perpendicular to \(h\) by nefness.
Their classes, together with \(C\), are linearly independent. Otherwise
splitting an integral relation into disjoint positive and negative parts
would give two numerically equal nonzero effective divisors with no common
components, of nonnegative mutual intersection but negative square in
\(h^\perp\). An effective nonzero divisor cannot be numerically zero.
Reflection changes only the coefficient of \(C\), so the reflected root
cannot have effective negative, by the same independence applied to the
union of supports. Riemann–Roch makes one sign effective. Thus
\(s_C z=z+2C\), or \(z\cdot C=2\).

Now \(y=3mh+z\) has positive square and lies in the same component as
\(h\). For any irreducible \((-2)\)-curve \(E\) with \(t=h\cdot E\ge1\),
Cauchy–Schwarz on the projection to \(h^\perp\) gives
\[
 |z\cdot E|\le\sqrt2\,m\sqrt{2+t^2/h^2}\le\sqrt5\,m t<3mt .
\]
Curves of nonnegative square already pair positively with \(y\).
Nakai–Moishezon gives ampleness. Dividing by the geometric divisibility
preserves invariance and leaves square at most \((3m)^2h^2\). \(\square\)

Together the propositions prove (1). For a single contracted rational
curve the correction is \(-C\), with pairing \(+2\) on \(C\). In general
the sum uses all positive roots, including reducible ones.

## Counting over the original field

**Corollary (Goel 7.1).**

With [Goel, 2612.01120v1, Theorem 1.1(2)](https://hexagonmath.org/pdf/2612.01120v1#page=4),
one obtains [Conjecture 7.1](https://hexagonmath.org/pdf/2612.01120v1#page=30).
For \(D=[K:\mathbb Q]\), a finite set \(S\) of finite places and
\[
 N_{K,S}=1+\frac{\log|\operatorname{disc}K|+\sum_{v\in S}\log Nv}{D},
 \qquad J_D=H(D)/2,
\]
the number of \(K\)-isomorphism classes of K3 surfaces with good reduction
outside \(S\) is at most \(\exp(\Phi(D)N_{K,S})\), where
\[
               \Phi(D)=\log J_D+\max_{1\le d\le J_D}
                                      \Phi_{\rm K3}(d,D).          \tag{5}
\]

*Proof.* Goel's convention on p. 4 requires an element of
\(\operatorname{Pic}_{X/K}(K)=P^{G_K}\) primitive, big and nef geometrically.
Good reduction is the existence of smooth proper algebraic space models of
the surface locally outside \(S\). There is no requirement on the
specialization of the chosen class. Thus the forgetful map from the
disjoint union of the counted sets of pairs for \(1\le d\le J_D\) onto
the unpolarized set is surjective already over \(K\), by (4) and evenness.
Sum Theorem 1.1(2) and use \(N_{K,S}\ge1\). The finite maximum of
computable reals is computable, or one may take rational upper
approximations to accuracy one throughout. No monotonicity in \(d\) is
needed. \(\square\)

The extension \(F/K\) served only to apply (2). There is no enlargement
of \(S\) or counting of twists over \(F\) in (5). In particular (5) keeps
the linear dependence in the exponent. The argument does not assert that
a primitive invariant class is represented by a line bundle on \(X\).

## A geometric count over varying fields

**Corollary (Goel 8.3, with separate inputs).**

Use in addition the
fixed-degree Kuga–Satake transfer and geometric fiber bound of
[Goel, 2612.01120v1, Lemma 4.1 and §4.2, Step 2](https://hexagonmath.org/pdf/2612.01120v1#page=14)
and the principally polarized abelian count of
[Goel, 2612.01683v1, Theorem 1.2(1)](https://hexagonmath.org/pdf/2612.01683v1#page=5).
For a fixed number field \(K\), a positive integer \(b\)
and \(\varepsilon>0\), the number of **geometric** isomorphism classes
of K3 surfaces over all extensions \(L'/K\) of degree at most \(b\)
unramified outside \(S\), with good reduction outside the places above \(S\),
is at most \(C(K,b,\varepsilon)\exp(\varepsilon |S|)\). This is
[Conjecture 8.3 of the second paper](https://hexagonmath.org/pdf/2612.01683v1#page=28).

*Proof.* Apply (1) with \(D=b[K:\mathbb Q]\). It suffices to treat a
fixed \(d\le J_D\). Lemma 4.1 of the first paper provides a polarized
abelian variety \((A^+,\lambda)\) of dimension \(g_0=2^{19}\) and
Pfaffian degree \(q=\Delta_\alpha(d)\) over an extension of \(L'\) of
degree at most \(M_{\rm KS}(d)\). It has good reduction and the extension
is unramified away from the places above
\(S'=S\cup\{v:v\mid 2\ell_0 d q\}\) in \(K\), where \(\ell_0\) is the
first odd prime not dividing \(2d\). This construction uses the
surface reduction hypothesis. We do not assume the pair extends to a
fixed integral spread of the ample moduli stack.

Adjoin the \(q\)-torsion, at cost at most \(q^{4g_0^2}\) in degree and
without extra ramification outside \(S'\) by good reduction. If \(q=1\)
this step is trivial. There is a quotient \(f:A^+\to B\) of degree \(q\)
and a principal polarization \(\mu\) with \(f^*\mu=\lambda\) over that
field. Indeed, in a complex symplectic elementary-divisor basis the
alternating form has blocks of size two with entries \(\pm d_i\),
\(\prod d_i=q\). Divide the first vector of each pair by \(d_i\) to
obtain a unimodular overlattice. The corresponding subgroup is in
\(A^+[q]\), hence defined over the field. The quotient descends there by the universal
property,
and its principal polarization descends by uniqueness of the solution
to \(f^\vee\mu f=\lambda\) in rational homomorphisms. Here we use the
Riemann form description and finite subgroup quotient in
[Milne, *Abelian Varieties*, v2.0, I §§2, 8, Remark 8.12](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf).
Good reduction passes through the isogeny by the unramified Tate module
criterion.

The extensions over \(K\) now have degree at most
\(bM_{\rm KS}(d)q^{4g_0^2}\) and are unramified outside \(S'\).
Theorem 1.2(1) counts the resulting principally polarized \(B\)'s over
all these fields together. For fixed geometric \((B,\mu)\), the map
\(u:B\to A^+\) with \(uf=[q]\) has kernel in \(B[q]\) and
\(u^*\lambda=q^2\mu\) by pulling back along \(f\). Its kernel determines
the quotient and the polarization is then unique. There are at most
\(2^{q^{2g_0}}\) such subgroups. Finally for fixed \((A^+,\lambda)\)
the first paper, Theorem 3.1(2) and §4.2 Step 2(i)–(iii), bounds the
geometric pairs by \(2d\,N_{\rm KS}(L_d,\alpha)\), independently of
the defining field. Forget the class, absorb the fixed extra primes
into the constant and sum over the finite range of \(d\). \(\square\)

This last count inherits the bounded-degree truncated Vojta input of
2612.01683v1. It does not enter (5), which instead imports the polarized
theorem with the prior height and companion counting results in §2 of
2612.01120v1. No effective value for the norm-free constant is asserted.

## Review scope

The degree proof uses characteristic-zero period descent, functoriality
of canonical models and the Siegel moduli interpretation. It uses no
integral extension of a period map at bad primes. The count imports
Goel's stated theorems. We checked their definitions, transfer and
counting steps, without independently verifying the underlying height
or Vojta developments. Priorities for specialist review are the integral
lattice at the chosen spin lift, the regular-to-Betti determinant ratio,
and the two different counting hypotheses. No priority claim is made.
