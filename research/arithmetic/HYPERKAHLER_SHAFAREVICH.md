# Effective unpolarized Shafarevich bounds for hyperkähler varieties

Let \(K\) be a number field of degree \(D\), \(S\) a finite set of finite
places, and put
\[
 Y=\mathcal N_{K,S}=1+D^{-1}\left(\log|\Delta_K|+\sum_{v\in S}\log Nv\right).
\]
Fix a complex embedding to specify a deformation type. We count smooth
projective geometrically irreducible symplectic varieties up to **isomorphism
over \(K\)**. In particular the types below include all deformations,
including those with no given Hilbert scheme or moduli space presentation.

**Theorem (Four deformation types).**

For \(K3^{[n]}\) and \(\mathrm{Kum}_n\) with \(n\ge2\) fixed, and for OG6 and OG10, the number
admitting a smooth proper model over \(\mathcal O_{K,S}\) is at most
\[
                         \exp(\Phi_\tau(D)Y).
\]
The same bound works with smooth proper models locally at each place
outside \(S\). The recipe below computes \(\Phi_\tau\). More strongly,
**without any reduction assumption**, the geometric Picard discriminant
and the square of some ample line bundle over \(K\) are bounded by
computable polynomials in \(D\) for fixed type. One can also choose a
primitive invariant ample class within the same bound. For any prescribed
upper bound on the square, the proof counts polarized pairs as well.
There is no relative ampleness hypothesis on a model.

This is a written argument for the indicated cases of
[Goel, Conjecture 7.2](https://hexagonmath.org/pdf/2612.01120v1#page=31).
The uniform degree argument imports the geometric endomorphism
theorem. The effective count additionally uses the abelian height theorem. Independent
review of the argument, including the passage from that theorem's formal
statement, is outstanding. No local formal verification is asserted.

[Goel, Theorem 1.3 and §5](https://hexagonmath.org/pdf/2612.01120v1#page=5)
treat a fixed primitive square and divisibility in the two series, requiring
a smooth proper polarized model in the Kummer case. Substituting a growing
degree in that theorem also makes its field degree and height constants
vary. [Fu–Li–Takamatsu–Zou (FLTZ), Theorems 1.4, 5.13 and 7.4](https://arxiv.org/pdf/2203.10391v2)
give qualitative finiteness and a uniform Kuga–Satake construction. Their
proof of Theorem 7.4 uses finiteness of the ambient period points.

The quantitative step here is to restrict the Clifford trace projector
to the **endomorphism order**. Its denominator bounds an index inside
that order. As in the [K3 degree argument](K3_UNIFORM_POLARIZATIONS.md#two-discriminant-comparisons),
the order's trace determinant then bounds the discriminant
of the transcendental lattice, independently of the starting ample class.
A hyperbolic lattice argument finds a small invariant ample direction
in the original chamber. We count integral extensions of the
transcendental lattice with this extra vector, keeping the same ambient
Kuga–Satake variety throughout. The surface case \(n=1\) is treated
in the [K3 note](K3_UNIFORM_POLARIZATIONS.md), with sharper constants.
In higher dimension there can be small contractions. A wall need
not give an integral reflection taking a positive vector toward the
ample cone. The argument in (3) uses no such reflections.

## Geometric inputs

Write \(L=H^2(X_{\mathbb C},\mathbb Z)\) with integral Beauville–Bogomolov
pairing \((\, ,\,)\), \(x^2=(x,x)\), rank \(b\), signature \((3,b-3)\),
and \(\delta=|\det L|\). All discriminants below are absolute. Use
\(I\ge[O(L):\mathrm{Mon}^2]\), \(a\ge|\ker(\mathrm{Aut}\to O(L))|\).
Let \(B\ge1\) bound \(-w^2\) for primitive integral normals of the
hyperplanes cutting out the ample chamber inside the positive cone of
the geometric Néron–Severi lattice. The following loose integers suffice.

| Type of dimension \(2n\) | \(b\) | \(\delta\) | \(I\) | \(a\) | \(B\) |
|---|---:|---:|---:|---:|---:|
| \(K3^{[n]}\) | 23 | \(2(n-1)\) | \(2\delta\) | 1 | \(\delta^2(n+3)/2\) |
| \(\mathrm{Kum}_n\) | 7 | \(2(n+1)\) | \(4\delta\) | \(2(n+1)^4\) | \(\delta^2(n+1)/2\) |
| OG6 | 8 | 4 | 2 | 256 | 4 |
| OG10 | 24 | 3 | 2 | 1 | 24 |

* For the lattices see [Song, Theorem 3.1, Table 1](https://arxiv.org/pdf/2101.04791v2#page=9).
  In the first two rows the discriminant group is cyclic. In \(O^+\)
  the discriminant kernel suffices in the first case, and its
  determinant-one subgroup in the second, by
  [Markman, Lemma 9.2](https://arxiv.org/pdf/1101.4606v3) and
  [Markman, Theorem 1.4 and (1.3)–(1.4)](https://arxiv.org/pdf/1805.11574v4)
  with the description in Song. The automorphism group of the cyclic
  discriminant group has order at most \(\delta\). Allow index two for
  orientation. For both sporadic types monodromy is \(O^+\), by
  [Mongardi–Rapagnetta, Theorem 1.4](https://arxiv.org/pdf/1909.07173v2)
  and [Onorati, Theorem 5.4](https://arxiv.org/pdf/2002.04129v5).
* For the kernels see [FLTZ, Theorem 2.8 and Example 2.10](https://arxiv.org/pdf/2203.10391v2#page=11),
  [Oguiso, Theorems 1.1–1.2](https://arxiv.org/pdf/1208.3750)
  (use \(n+1\) points), and [Mongardi–Wandel, Theorems 2.1 and 4.2
  in the preprint](https://arxiv.org/pdf/1411.0759). We will allow a
  nontrivial kernel.
* By [Amerik–Verbitsky, Theorem 1.19](https://arxiv.org/pdf/1401.0479)
  the Kähler cone is a chamber of the MBM arrangement. Intersect with
  the real Néron–Severi space. For the two series
  [Vikulova, Theorems 1.7 and 1.9](https://arxiv.org/pdf/2401.08456v3#page=4)
  give lower bounds \(-(n+3)/2\) and \(-(n+1)/2\) for the square of
  \(w/\mathrm{div}(w)\), respectively. Indeed the subtracted term is
  at most \((n-1)/2\) or \((n+1)/2\), and the other term at least
  \(-2\) or \(0\). Divisibility is the order of the dual class modulo
  \(L\) by primitivity, so it divides \(\delta\). For OG6 use
  [Mongardi–Rapagnetta, Theorem 1.2(2)](https://arxiv.org/pdf/1909.07173v2#page=2).
  For OG10 use [Mongardi–Onorati, Proposition 5.4 and Theorem 5.5](https://arxiv.org/pdf/2010.12511v3),
  including the walls of square \(-24\) and divisibility three.

All subsequent formulas work for a fixed even lattice of rank \(b>3\)
and a deformation type with the three supplied bounds \(I,a,B\) and
the indicated chamber description. In fact the Picard discriminant
bound and list below only need \(b>3\), \(\delta\) and the degree bound. They do not require a list of
polarization orbits. For an odd integral form use twice the pairing
throughout, replacing \(\delta,B\) by \(2^b\delta,2B\). This preserves
the group, periods and chambers and multiplies squares by two, as in
FLTZ, Remark 5.12. All bounds below then refer to this even normalization.

## A single ambient lattice and a bounded field

**Proposition (Uniform level three).**

Set \(t=2+8b\),
\(\Sigma=U^2\oplus E_8(-1)^b\), of signature \((2,t)\), \(s=t+2\),
\(g=2^t\), and
\[
                  M=96\delta,\qquad m_0=M^{b^2}.
\]
For any ample line bundle on \(X/K\) there is an even-Clifford abelian
variety \(A/F\) on this ambient lattice of dimension \(g\) with a fixed
polarization degree. Here \([F:K]\le m_0\), \(F/K\) is unramified
outside \(S_M=S\cup\{v:v\mid M\}\), and \(A\) has good reduction
outside the places over \(S_M\).

**Proof.** Write \(h\) for the starting class and \(P=L\cap h^\perp\).
Use [FLTZ, Lemma 5.11](https://arxiv.org/pdf/2203.10391v2#page=24)
to embed \(P\) primitively in \(\Sigma\). Indeed \(t\ge2\,\mathrm{rk}(P)-2\)
and \(t\equiv2\bmod 8\). The complement is negative definite. Give it
type \((1,1)\). The resulting period is the oriented positive plane
\(p\) of \(X\) inside \(\Sigma_{\mathbb R}\).

Use a Betti marking and comparison. Take \(F\) cut out by reduction
modulo \(M\) of the adelic \(H^2(1)\) lattice representation. This means
the quotient of the integral lattice, without assuming any comparison
of that quotient with all of finite-coefficient cohomology. The asserted
degree and ramification follow from the matrix count and smooth proper
base change. Galois preserves the pairing and fixes \(h\). Its
determinant on each local factor is \(+1\) over \(F\). Indeed it is
\(\pm1\), trivial at 2 by reduction modulo 4, and independent of the
prime by the determinant argument in [Bindt, proof of Lemma 4.3.1](https://pure.uva.nl/ws/files/54829137/Thesis.pdf#page=46).
Equivalently, compare characteristic polynomials at common good
Frobenii by the Weil conjectures and then use density.

For any such isometry \(u\equiv1\bmod M\) of \(L_{\widehat{\mathbb Z}}\),
\[
             (u-1)P^\vee_{\widehat{\mathbb Z}}
                        \subset 96 P_{\widehat{\mathbb Z}}.                 \tag{1}
\]
Indeed a functional on \(P\) lifts to \(z\in L^\vee\) locally since
\(P\) is primitive. Its representing vector in \(P^\vee\) is the
orthogonal projection of \(z\), differing from it by a rational local
multiple of \(h\). Now \((u-1)z\) lies in \(96L\) locally and is
perpendicular to \(h\). Primitivity gives (1). Extend \(u|_P\) by the
identity on the new complement. Every vector of \(\Sigma\) projects
into \(P^\vee\), so the extension preserves \(\widehat\Sigma\) and is
the identity modulo 96. This is where the factor \(\delta\), independent
of \(h^2\), enters.

Here are details on the field of the period and of its lift. We use
the characteristic-zero period theorem in [Bindt, Theorem 4.5.2,
pp. 56–58](https://pure.uva.nl/ws/files/54829137/Thesis.pdf#page=58)
and [FLTZ, Proposition 5.9 and (5.8)](https://arxiv.org/pdf/2203.10391v2#page=22).
The required statement at a point is that the full orthogonal period
\([p,1]\) transforms by the comparison representation on \(P\), extended
by identity. More explicitly, on the full tower use Bindt's Theorem
2.3.3 for the primitive rational motive with trivial summand
\((P^\perp_\Sigma)_{\mathbb Q}\) after Tate twist. As in the proof
of 4.5.2, \(h^2(X)(1)\) is an abelian motive over \(\mathbb C\)
by André for \(b>3\). The form, the projector off \(h\) and the
determinant orientation are motivated by full faithfulness (Bindt,
Example 2.2.1 and Theorem 2.2.2). Their étale realizations are fixed
over \(F\) by Bindt's Theorem 4.2.4, the definition of \(h\) and the determinant
calculation. Faithfulness of realization identifies the conjugate tensors.
The only change in the tuple of Theorem 2.3.3 is therefore the right
translation of the adelic frame by the indicated representation.
This pointwise description also avoids any assumption of geometric
connectedness of polarized moduli or of faithfulness of the period map.

Use \(Q(x)=-x^2/2\) on \(\Sigma\), hence signature \((t,2)\) in
Goel's Clifford convention. Write \(W=C^+(\Sigma,Q)\) and let \(U_3\)
be the compact group of adelic integral even Clifford units in GSpin
congruent to 1 modulo 3. By [Goel, Lemma 3.2](https://hexagonmath.org/pdf/2612.01120v1#page=13)
for the **unimodular** lattice, \(\Gamma_\Sigma(96)\subset\mathrm{ad}(U_3)\).
Thus (1) makes the point rational over \(F\) at this adjoint level.

In fact the lift \([p,1]\) at \(U_3\) is unique over that point.
The domain map is bijective and the morphism is over \(\mathbb Q\)
(Bindt, (2.1), Lemma 2.1.3 and FLTZ (5.5)). Two lifts differ, after
lifting the rational orthogonal identification by Hilbert 90 and the
level element by definition, by a central finite idele. But
\[
 \mathbb A_f^\times=\mathbb Q^\times
       \big((1+3\mathbb Z_3)\times\prod_{\ell\ne3}\mathbb Z_\ell^\times\big).
\]
Clear valuations, then choose the rational sign modulo 3. The second
factor is in \(U_3\), proving uniqueness and hence rationality. This
argument uses GSpin, with central kernel \(\mathbb G_m\).

Choose \(f_i=e_i+e_i'\) in the two hyperbolic planes, \(\alpha=f_1 f_2\).
Use the even spin map of FLTZ (5.5) with the regular trace form
\[
 E(x,y)=\pm\operatorname{Tr}_{W}(L_{x\alpha y^*}),\qquad
 d=|\det E|^{1/2},
\]
where \(L_z\) denotes left multiplication, \(*\) reverses products and
the sign is chosen for positivity. Here \(Q(f_i)=-1\), so \(d\) is
a computable power of two by [Goel, §3.1 and proof of Theorem 3.1,
Step 1](https://hexagonmath.org/pdf/2612.01120v1#page=9). It can simply
be computed on the ordered even monomials. Indeed at each odd prime
diagonalize the unimodular lattice in a basis of unit quadratic values.
The regular trace pairing with reversal is diagonal on the resulting
monomials with entries units times \(2^{s-1}\), and \(\alpha\) is a unit. The image is at full level
three on this lattice, prime to \(d\), hence gives a polarized abelian
variety over \(F\) with rational 3-torsion. The identity finite coset
gives exactly \(H_1(A_{\mathbb C},\mathbb Z)=W\), with complex structure
left multiplication by the Clifford product of an oriented orthonormal
frame of \(p\).

For clarity, the tower at this point gives a Galois representation into
\(U_3\). The stabilizer is trivial since the rational stabilizer acting
on the polarized lattice is finite and level three kills torsion.
Taking successively smaller levels therefore gives a torsor of frames.
Projection by \(\mathrm{ad}\) gives the above orthogonal representation
(the adjoint level also acts trivially modulo 3), and spin gives the
Tate module representation by the Siegel level interpretation.
Thus at any place \(w\) above a place outside \(S_M\),
inertia at the 3-adic factor projects trivially by base change. Its
similitude is cyclotomic by the Weil pairing and is trivial there.
A central scalar of square one congruent to 1 modulo 3 is 1.
Néron–Ogg–Shafarevich proves good reduction. This uses only the model
of \(X\). \(\square\)

## The trace determinant without reduction hypotheses

Here and through (5), only the bounded field of the ambient lift
is needed from the arithmetic part of the uniform construction.
This applies to every projective \(X/K\),
since every such variety has good reduction off some finite set.

**Proposition (Trace projection and Picard discriminant).**

Use Mathlib's Ackermann function and put
\[
 c_g=\operatorname{ack}(6,g+9),\qquad
 V_0=(2g)^{(2g)^2}(c_g m_0 D)^{c_g},\qquad
 Z=g^s V_0,\qquad P_0=\delta Z .
\]
Let \(N=\mathrm{NS}(X_{\mathbb C})\) and \(T_X=N^\perp_L\), with
its integral Hodge structure. Then \(|\det T_X|\le Z\) and
\(|\det N|\le P_0\). For each geometric polarized \(A\)
there are at most
\[
                     C_\Sigma=(1+2dg\sqrt{s})^{16g^4}
                                                               \tag{2}
\]
possible isometry classes of \(T_X\) with their Hodge structures.

**Proof.** Write \(R=\mathrm{End}(A_{\mathbb C})\) and use
\(\beta(x,y)=\mathrm{Tr}_{H_1}(xy)\).
Apply the geometric branch of Alpöge–Anonymous–Claude,
[UniformEndRings](sources/alpoge-project-01/AbelianVarietyEndomorphismRings.lean),
as in the [K3 endomorphism input](K3_UNIFORM_POLARIZATIONS.md#the-endomorphism-input),
with dimension \(g\) and degree bound \(m_0D\). The retained statement
is compared with the [project 01 proof](https://math.mit.edu/~drew/alpoge-anon-claude/further/index.html#AbelianVarietyEndomorphismRings)
in Sutherland's edition. Its first existential identifies the geometric
order, and its nonzero absolute discriminant for **regular** trace
is at most \((c_gm_0D)^{c_g}\). The complex and geometric orders agree
by rigidity of abelian homomorphisms. For example spread a homomorphism
over a connected finite type base over \(\bar F\) and specialize at
a closed point. Its maps on every finite torsion subgroup are constant
and torsion is dense.

We recall the trace comparison because the two traces differ.
On a complex matrix block of size \(k_i\) of the semisimple algebra
\(R_{\mathbb C}\), regular trace is \(k_i\) times matrix trace. The
faithful homology representation has multiplicity \(1\le m_i\le 2g\)
there. The ratio of determinants in any common basis is therefore
\(\prod_i(m_i/k_i)^{k_i^2}\le (2g)^{(2g)^2}\), since
\(\mathrm{rk}\,R\le(2g)^2\). Hence \(0<|\det(\beta|_R)|\le V_0\).

On \(W\) put \(\phi_v(x)=vxf_1\) for \(v\in\Sigma\).
The trace of left multiplication by a bivector with zero scalar part
is zero in an orthogonal monomial basis. Thus
\(\beta(\phi_v,\phi_w)=g(v,w)\), with the original sign of \(\Sigma\).
The image is saturated in \(\mathrm{End}_{\mathbb Z}(W)\).
Indeed evaluating at 1 and multiplying by \(f_1^{-1}=-f_1\)
recovers \(v\) in the integral Clifford algebra, whose intersection
with the vector space of generators is \(\Sigma\) by its ordered
monomial basis. For the trace-orthogonal projection \(\pi\) onto
\(\phi(\Sigma_{\mathbb Q})\), unimodularity gives
\(g\pi(\mathrm{End}_{\mathbb Z} W)\subseteq\phi(\Sigma)\).

Conjugation by the Hodge circle on \(W\) rotates \(p\) by twice
the angle and fixes its complement on this vector representation.
This follows by conjugation by \(\cos\theta+\sin\theta\,J_p\)
with \(J_p\) the Clifford frame product. Hence \(\pi\) commutes
with the circle. An integral operator commuting with the complex
structure is exactly a complex abelian endomorphism. Consequently,
for \(C=\Sigma\cap p^\perp\),
\[
 R\cap\mathrm{im}\,\pi=\phi(C),\quad
 g\pi(R)\subseteq\phi(C),\qquad
 [R:\phi(C)\oplus(R\cap\ker\pi)]\le g^{\mathrm{rk}\, C}.
\]
For the last inequality map the quotient by \(\pi\) into
\(g^{-1}\phi(C)/\phi(C)\). The trace-orthogonal kernel summand has
nonzero integral determinant since \(C\) is negative definite and
\(\beta|_R\) nondegenerate. Taking determinants gives
\[
            g^{\mathrm{rk}\, C}|\det C|
               \le g^{2\mathrm{rk}\, C}V_0 .
\]
By Lefschetz \((1,1)\), \(C_{\mathbb Q}\) is the sum of the added
complement and the algebraic part of \(P_{\mathbb Q}\). Its integral
orthogonal complement in \(\Sigma\) is precisely \(T_X\) since both
\(P\hookrightarrow\Sigma\) and \(P\hookrightarrow L\) are primitive.
The primitive complements in the unimodular lattice have equal
discriminant. In \(L\) the quotient \(L/(N\oplus T_X)\) injects
into \(T_X^\vee/T_X\) by projection, so
\(|\det N|\le\delta|\det T_X|\).

For (2) only the projector packing of
[Goel, Theorem 3.1, Step 3](https://hexagonmath.org/pdf/2612.01120v1#page=12)
is needed. Transport \(g\pi\) to \(V=\mathrm{End}_{\mathbb Z}H_1(A)\)
by any polarized identification. Its Frobenius norm for the polarized
Weil metric is \(g\sqrt{s}\). Indeed \(\phi(\Sigma_{\mathbb R})\)
is adjoint-stable because the adjoint for \(E\) sends \(\phi_v\) to
\(-\phi_v\) since \(\alpha f_1=-f_1\alpha\), and passing to the
positive metric conjugates by the complex structure. Hence trace
projection is Euclidean orthogonal projection. For integral operators
on \(V\) commuting with conjugation by the complex structure, the
positive-metric adjoint equals the adjoint for
\(\mathrm{Tr}(x^{\dagger_E}y)\). Its denominator divides \(d^2\)
since the Gram matrix and inverse are, up to coordinate order, tensor
products of \(E\) and \(E^{-1}\), each cleared by \(d\). Nonzero
differences therefore have squared norm at least \(1/d^2\).
Packing disjoint balls of radius \(1/(2d)\) in dimension \(16g^4\)
gives (2). The image of each projector recovers the saturated lattice
with pairing \(\beta/g\) and circle action. Its integral nonalgebraic
orthogonal summand \(C^\perp\) thus determines a single \(T_X\).
Here orthogonal complement is taken inside that lattice, without
assuming an integral direct sum. \(\square\)

## Small ample classes inside a prescribed chamber

**Lemma (Small vector in every chamber).**

Let \(R_0\) be an integral
lattice of signature \((1,r-1)\) with \(r\le b\), discriminant at most
\(P\ge1\). Cut one sheet of its positive cone by any set of hyperplanes
with integral normals \(w\) satisfying \(1\le-w^2\le C\), \(C\ge1\).
Every chamber contains an integral vector of positive square at most
\[
  U(P,C)=4\big((b+1)!(20b C H_0)^{b+1}\big)^2,\qquad
  H_0=b^b(2C)^b P.                                             \tag{3}
\]
Real upper bounds can be used, with \(20\) allowing for rounding.

**Proof.** For a future unit vector \(x\) use the positive Euclidean
majorant \(\|v\|_x^2=2(x,v)^2-v^2\). It has covolume
\(\sqrt{|\det R_0|}\), and \(|(v,z)|\le\|v\|_x\|z\|_x\), by sign
reversal on \(x^\perp\). We first find \(x\) in the given chamber
with minimum length at least \(1/(2C)\).

If this fails at the starting point, a shorter vector is null by
integrality. Make it primitive and future pointing, say \(e\).
Write \(a_0=(x,e)>0\), \(f=(x-e/(2a_0))/a_0\), so \(f^2=0\)
and \((e,f)=1\). Move along \(x(u)=uf+e/(2u)\) from \(u=a_0\)
to \(1/(2C)\). For a wall through the cusp \((e,w)=0\), the sign
of \((x(u),w)\) stays fixed. At a crossing of another wall, project
\(e\) onto \(x(u)^\perp\). Its negative-definite length is \(u\),
so \(1\le |(e,w)|\le u\sqrt C<1\). Thus there is no crossing.
At the endpoint \(e\) has length \(\sqrt2/(2C)\), and a
nonproportional integral null vector has length at least the reciprocal
by its nonzero integral pairing with \(e\). Other nonzero vectors
have length at least one. This includes rank one, where no move
is needed.

Minkowski's second theorem, using the inscribed cube in the unit ball,
gives independent lattice vectors \(v_1,\ldots,v_r\) of lengths at most
\(r^{r/2}\sqrt P(2C)^{r-1}\le H_0\). They need not be a basis of
the lattice. In these coordinates put a closed rational box about
\(x\), taking endpoints \((\lfloor R x_i\rfloor-1)/R\) and
\((\lfloor R x_i\rfloor+2)/R\) with \(R=\lceil16 bH_0\rceil\).
It lies in the majorant ball of radius \(1/8\) about \(x\), hence
in the positive sheet. If a cutting hyperplane meets the box, then
\(|(x,w)|\le\|w\|_x/8\), giving \(\|w\|_x\le2\sqrt C\).
There are only finitely many such normals. Orient each to pair
positively with \(x\).

Inside the box maximize \(z\in[0,1]\) subject to
\(\sum_i y_i(v_i,w)\ge z\) for those normals. The optimum is
positive by the strict inequalities at \(x\), also for an empty
list. At an optimal vertex all coefficient entries after clearing
the box denominators are integers bounded by \(20b C H_0\) in
absolute value. The right sides need only be integral. Cramer's
rule bounds the common denominator by the determinant bound in
(3). Clearing it gives a vector in the chamber since every other
wall misses the box. Before clearing, its majorant length is less
than two. This proves (3). \(\square\)

**Corollary (Polarization over the ground field).**

Define
\[
 A_b=3^{b^2},\qquad e_n=(2n+1)!(n+1),\qquad
 Q_0=e_n^2 U(A_b^{2b}P_0,A_b^2 B).
                                                               \tag{4}
\]
There is an ample line bundle on \(X/K\) of square at most \(Q_0\).

**Proof.** The finite image \(G\) of Galois on \(N\) has order at
most \(A_b\), by reduction modulo 3 (the principal congruence kernel
is torsion-free by the 3-adic logarithm). Here we identify the complex and geometric Picard groups via the
étale Picard scheme in characteristic zero. The invariant sublattice
\(R_0=N^G\) contains a positive ample class. Its perpendicular is
negative definite and \(|G|N\) lies in the sum of the two, by the
norm operator. Thus \(|\det R_0|\le A_b^{2b}P_0\).

For an original wall \(w\), its normal on the invariant space can be
taken to be \(\sum_{\sigma\in G}\sigma w\). It is nonzero since the
starting invariant ample class avoids that wall. Discard hyperplanes
missing the positive cone. The remaining normals are negative and
their squares are at least \(-A_b^2 B\), since averaging is orthogonal
projection with negative definite kernel. The chamber through the
starting ample class stays ample by the original chamber description.
Apply (3) there and divide out any content. Primitivity in \(N\)
is preserved since \(N^G\) is saturated.

The resulting geometric line bundle \(H_*\) is invariant in class
since \(\mathrm{Pic}^0=0\) and the Picard lattice is torsion-free.
Let \(\eta\in\mathrm{Br}(K)\) be its descent obstruction. On the
determinant of cohomology of \(H_*^j\) the scalar cocycle acts with
weight \(j\chi(H_*^j)\), so this integer kills \(\eta\) for every
\(j\). Indeed one can compute over a finite Galois field of definition,
where the maps on this one-dimensional determinant have coboundary
equal to that power of the scalar cocycle. By Riemann–Roch this weight
is a polynomial of degree at most \(2n+1\) whose linear coefficient
is \(\chi(\mathcal O_X)=n+1\) by the holomorphic forms of an irreducible
symplectic manifold. Interpolate at \(0,\ldots,2n+1\). Each Lagrange
denominator divides \((2n+1)!\), so \(e_n\eta=0\).
The descended power gives (4). It may be imprimitive. We never
assert that it extends as a polarization of a good model. \(\square\)

## Counting the geometric fibers

**Lemma (Integral extensions with an ample vector).**

For fixed \(T_X\) as above, the number of geometric polarized pairs of type
\(\tau\) with ample square at most \(Q_*\ge1\) is at most
\[
 \begin{split}
 R_1&=b^b P_0 Q_*^b,\\
 C_{\rm ext}(Q_*)&=I(1+2R_1^2)^{b^2}
                   (1+2R_1 Q_*)^b(Z R_1^{2b})^b .
 \end{split}                                                   \tag{5}
\]

**Proof.** For the ample vector \(h'\in N\), use the majorant at
\(h'/\sqrt{(h')^2}\). A nonzero integral null vector has length at
least \(\sqrt{2/Q_*}\) because its pairing with \(h'\) is nonzero,
and a non-null one has length at least one. As in (3), take
\(\mathrm{rk}\, N\) independent vectors of length at most \(R_1\).
Count their integral Gram entries and pairings with \(h'\) in the
first two parentheses of (5). The latter determine \(h'\) in the
rational span by nondegeneracy. Write \(N_0\) for the lattice they
span. The discriminant of \(T_X\oplus N_0\) is at most \(Z R_1^{2b}\)
by Hadamard for the majorant. Every integral overlattice is the inverse
image of a subgroup of its discriminant group. Each such subgroup
is generated by at most \(b\) elements, by lifting to the free dual
lattice of rank \(b\). Counting ordered \(b\)-tuples, allowing zeros,
gives the last factor.

These data specify an integral Hodge lattice with an ample vector
for each realized pair, since the nonalgebraic Hodge line lies in
\(T_X\). To see the cost of parallel transport, identify each copy
of \(H^2\) by transport with a common reference manifold of the type.
The isometries from the abstract data to the reference lattice split
into at most \(I\) left monodromy cosets. Two choices in one coset give
a Hodge isometry between the manifolds which is a parallel transport
operator and carries one ample class to the other.
[Markman, Theorem 1.3(2)](https://arxiv.org/pdf/1101.4606v3#page=4)
gives an isomorphism carrying the line bundles, since their classes
determine them. For algebraic pairs over \(\bar K\) complex
isomorphism suffices by base change of the polarized Isom scheme.
This counts actual models even when a period has multiple birational
models. \(\square\)

**Corollary (A finite list for geometric Picard lattices).**

For every deformation type with \(b>3\), given the lattice discriminant
and a degree bound \(D\), one can compute a finite list containing
every geometric Picard lattice over fields of degree at most \(D\).
This gives [FLTZ, Conjecture 1.8](https://arxiv.org/pdf/2203.10391v2#page=6)
in this range. It is independent of the effective abelian height
theorem and the three geometric constants \(I,a,B\).

**Proof.** Use the discriminant bound \(P_0\) alone. For each rank
\(1\le r\le b-2\), apply (3) to the geometric Picard lattice with
the empty arrangement and \(C=1\). With \(Q_*=U(P_0,1)\), the first
paragraph of the proof of (5) only needs a positive vector of square
at most \(Q_*\). Enumerate symmetric integral Gram matrices of
signature \((1,r-1)\) with entries of magnitude at most \(R_1^2\).
For each enumerate the subgroups of its finite discriminant group
and retain integral inverse images in the dual with discriminant at
most \(P_0\). For a doubled pairing undo the doubling and retain
integral forms. This covers the requested lattices. It need not
decide which on the list are realized. \(\square\)

## Arithmetic size for the count

For a degree-\(\le m\) extension \(E/K\) unramified outside \(T\),
write \(T_E\) for the places over \(T\). We use
\[
 \frac{\log|\Delta_E|}{[E:\mathbb Q]}
       \le \mathcal N_{K,T}-1+\log(m!),\qquad
 \mathcal N_{E,T_E}\le 2\mathcal N_{K,T}+\log(m!).
                                                               \tag{6}
\]
Indeed the different exponent at a prime of ramification index \(e\)
is at most \(e-1+v_E(e)\) with normalized local valuation. After the
unramified part, differentiate a uniformizer's Eisenstein polynomial.
The nonzero derivative terms have distinct valuations modulo \(e\),
and the leading term gives the bound. Sum using \(e\mid m!\), the
discriminant tower formula and \(\sum_{w\mid v}f_w\le [E:K]\).
Also \(\mathcal N_{K,S_M}\le Y+\log M\).

**Lemma (Abelian height input).**

An abelian \(g\)-fold over a degree
\(j\) field with good reduction off \(T\) has stable Faltings height
in the original metric at most
\[
     (g/2+1)\mathcal N_{K,T}+\operatorname{ack}(28,g+j+5),
\]
where \(K\) here denotes that field. Add \((g/2)\log\pi\) for the
Deligne metric.

**Justification of the import.** Use the second conjunct
`StableNeronHeightWith` of
[Alpöge–Anonymous–Claude, HeightConjecture.Statement](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/statements/HeightConjecture.lean)
at parameter zero, with the Ackermann function of that statement.
The statement file is a challenge. The [proof entry](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/03-effective-mordell-skolem-ridout/src/Statements/HeightConjectureProved.lean)
and [Sutherland's comparison report, item 25](https://math.mit.edu/~drew/alpoge-anon-claude/)
postdate the announcement discussed in Goel. The statement file inspected
has SHA-256 `0ae41a03687473843492c08245cd240257787bbc67f46e0eead8e643570f56a1`.
We use this theorem as an external result. Those checks do not verify
the following identification or the hyperkähler argument.

Embed the field into \(\overline{\mathbb Q}\). The good reduction
predicate is inertia triviality on prime-to-residue-characteristic
torsion, which follows from good reduction. Choose separating parameters
\(z_1,\ldots,z_g\) and a nonzero invariant top form
\(\omega=c\,dz_1\wedge\cdots\wedge dz_g\). Shrink to a dense affine
open on which \(c\) is regular and the parameter map is étale. Its
coordinate ring in the function field gives the required top form
model. The integral of the sum over complex fibers in
`archSqNorm` is, by change of variables,
\[
                 \frac{i^{g^2}}{2^g}\int\omega\wedge\bar\omega.
\]
The deleted locus has measure zero and the result is positive and
finite, as required by regularity. Take a common finite extension of
the theorem's auxiliary field and a semistable reduction field. For
the base changed variety the function field satisfies
`IsCompositum` by geometric integrality and generation after
base change. Apply the Néron branch to its Néron model. In
`RegularOn` the finite sums of coefficients times exterior
products of differentials generate the image of the local top
differentials in the function field, since constants in the integer
ring differentiate to zero. Smoothness makes the sheaf locally free.
Thus requiring regularity at every point gives exactly the fractional
ideal of multiples of \(\omega\) in the Néron Hodge line, by restriction
at the identity and translation of invariant forms. Its negative log
norm divided by the extension degree over \(\mathbb Q\), less the
average log archimedean norm, is the stable height in
`DegreeBelow`. The archimedean average is unchanged on
extension. Replacing \(2^g\) by \((2\pi)^g\) gives the stated shift.
Compare [Goel, abelian companion, Lemma 2.1](https://hexagonmath.org/pdf/2612.01092v1#page=9).
This argument needs only the upper bound. \(\square\)

To cover also a principal quotient of \(A\), define
\[
 m_1=m_0 d^{4g^2},\quad J=Dm_1,\quad
 H=1+(g/2+1)(2(Y+\log M)+\log(m_1!))
    +\max_{1\le j\le J}\operatorname{ack}(28,g+j+5)+(g/2)\log\pi .
                                                               \tag{7}
\]
Indeed write the integral Riemann form in elementary divisor
blocks \(d_i\) with \(\prod_i d_i=d\). Dividing one vector in each
block by \(d_i\) gives a unimodular overlattice. The corresponding
subgroup has order \(d\) and lies in \(A[d]\). Over \(F(A[d])\) the
quotient \(f:A\to A_0\) exists and the geometric principal polarization
\(\mu\) descends by uniqueness in \(f^\vee\mu f=\lambda\), since \(f\)
is invertible in rational Hom. Here \(\lambda\) is the original
polarization. See the [principal quotient argument for K3](K3_UNIFORM_POLARIZATIONS.md#a-geometric-count-over-varying-fields)
and [Milne, I §§2, 8](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf). The field has degree at most \(m_1\)
over \(K\), unramified outside \(S_M\) since \(d\) is a power of two.
The quotient has good reduction away from those places by isogeny
invariance. Hence (6) and the height input give \(H\) for both.

## Explicit ambient count

Write
\[
             \mathcal P(j,h)=j^2(1+2^{j+1}\exp(jh))^{j+1}.
\]
This bounds the number of algebraic numbers of degree at most \(j\)
and absolute logarithmic height at most \(h\ge0\). Their primitive
minimal polynomials have Mahler measure at most \(\exp(jh)\), so
bound the coefficients by the binomial theorem and count roots.
In particular a point of degree at most \(j\) and projective height
at most \(h\) in \(\mathbb P^{l-1}\) has at most
\(l\mathcal P(j,h)^{l-1}\) possibilities by taking coordinate ratios.

**Lemma (Counting polarized abelian images).**

Define
\[
 r=4(g+2)4^g g!,\quad m=r^2,\quad l=m^g,\quad
 G_0=l!\,(m^2)^l,\quad J_0=J\,2^{2g}G_0,\qquad
 H_\theta=H/2+1000l(\log l)^5(H+2).
\]
The number of possible geometric polarized \((A,\lambda)\) is at most
\[
          C_{\rm ab}=d^{4g^2}\,G_0^{m^{2g}}\,l\,
                         \mathcal P(J_0,H_\theta)^{l-1}.        \tag{8}
\]

**Proof.** This is the geometric part of the strategy of
[Goel, abelian companion, §4](https://hexagonmath.org/pdf/2612.01092v1#page=15).
We give a coarser reconstruction to avoid needing a moduli degree or
a field of definition for a preferred theta structure.

Use \(A_0\) from (7) and a geometric symmetric line bundle \(L_0\)
inducing its principal polarization. There are \(2^{2g}\) such
classes, a torsor under dual 2-torsion. Embed by \(L_0^m\) with the
translated basis of [Pazuki, §§2.3.1–2.3.4, Proposition 2.5 and
Definition 2.6](https://arxiv.org/pdf/0907.1458v2#page=7).
Its origin has logarithmic projective height at most \(H_\theta\)
by Corollary 1.3(2) there for even \(r\), using (7),
\(\log(H+2)\le H+2\) and the archimedean sup norm bounded by the
Euclidean norm.

Here are the finite choices in these coordinates. Pull a generator
of \(H^0(L_0)\) back by \([r]\), identify \([r]^*L_0=L_0^m\),
and translate by representatives of \(A_0[m]/A_0[r]\).
Over \(\bar K\) choose theta-group lifts of a basis of \(A_0[m]\)
of order \(m\) by rescaling, and ordered products for the other
elements. Products differ from the lift of the sum by \(m\)-th
roots of unity by the commutator pairing. Any two systems with this
property differ by \(m^2\)-th roots since the \(m\)-th power of a
lift is in \(\mu_m\) with the identity lift normalized. On \(A_0[r]\)
the canonical lifts from \([r]^*L_0\) fix the pulled-back section
and have order dividing \(r\). Thus changing representatives, lifts
or ordering, and also translating by \(A_0[m]\), acts projectively
by monomial matrices with entries in \(\mu_{m^2}\). The initial
section and the bundle identification contribute only a common
scalar. This gives at most \(G_0\) matrices. Conjugates over the
degree-\(\le J\) field of the principally polarized quotient use
one of the symmetric classes and these same choices, so the origin
has degree at most \(J_0\). For each origin point allow \(G_0^{m^{2g}}\)
ordered lists of images of all \(m\)-torsion points.

Such a list determines the embedded variety. We give details because
a finite fiber of unknown size would not suffice. The ideal sheaf is
\((g+2)\)-regular. In fact put \(B_0=L_0^4\), which is very ample.
Multiplication of sections of \(B_0^k\) by sections of \(B_0\)
is surjective for \(k\ge g+1\) by Castelnuovo–Mumford multiplication,
since \(H^i(B_0^{k-i})=0\) for \(i>0\) by Kodaira vanishing and
dimension. Iterating and grouping factors proves normal generation
of \(B_0^{m/4}\) since \(m/4\ge g+1\). This gives the required
\(H^1\) vanishing for the ideal. For \(2\le i\le g+1\) use the
ideal sequence and vanishing for the positive power \(L_0^{m(g+2-i)}\).
For larger \(i\) use dimension and the cohomology of projective
space (also in top degree since \(g+2-i>-l\) for \(i\le l-1\)).
Hence the equations of degree \(g+2\) cut out the image.

A degree-\((g+2)\) equation vanishing at all listed points that does
not vanish identically would cut out a divisor of class
\((g+2)m L_0\) containing \(A_0[m]\). Intersect it with the
\([m]\)-pullbacks of \(g-1\) general members of \(|4L_0|\) through
zero. These systems have finite base locus \(A_0[m]\), so one
can cut properly at each step. The intersection length is
\[
                  (g+2)m(4m^2)^{g-1}g! < m^{2g},
\]
a contradiction. The marked origin and the embedding recover the
abelian group and \(m\) times the polarization, hence the polarization
by torsion-freeness of Hom.

Finally a degree-\(d\) isogeny to this quotient corresponds over
\(\mathbb C\) to an index-\(d\) sublattice of its homology. Such a
lattice contains \(d\) times the original lattice, so there are at
most \(d^{4g^2}\) choices by the generator argument of (5).
The polarization is the pullback. This proves (8). \(\square\)

## Forms over the number field and the final bound

**Lemma (Twists without integral polarizations).**

Per geometric polarized pair occurring over \(K\), the number of \(K\)-forms with
the required reduction of the underlying varieties is at most
\[
 \begin{split}
 A_*&=a A_b,\qquad j_*=DA_*,\\
 h_*&=(j_*+3)\log(2j_*)+
     \tfrac12 j_*\big(Y+2\log((A_*)!)\big),\\
 C_{\rm tw}&=\mathcal P(j_*,h_*)\, A_*^{(A_*)!}.
 \end{split}                                                    \tag{9}
\]

**Proof.** Fix one \(K\)-pair in the set. Its geometric automorphism
group preserving the ample class has order at most \(A_*\). It is
finite as a discrete projective linear stabilizer via a very ample
power. Its image on \(H^2\) injects modulo 3, and its kernel
has order at most \(a\). We count isomorphisms of varieties carrying
the classes, without a scalar choice of bundle map.

Apply [FLTZ, Lemma 6.2](https://arxiv.org/pdf/2203.10391v2#page=26)
over the completion at every \(v\notin S_{(A_*)!}\).
Both generic fibers already have smooth proper models and the group
order is invertible there. The lemma needs only such models up to
generic birational equivalence. Its proof compares the two conjugate
isomorphisms on the dense special opens given by Matsusaka–Mumford.
Inertia acts trivially there, and specialization is injective on the
prime-to-residue-characteristic finite group (FLTZ, Lemma A.3).
Thus **every** geometric polarized isomorphism to a second pair is
inertia-fixed. In particular its field of definition \(E\) has degree
at most \(A_*\) over \(K\) and is unramified outside \(S_{(A_*)!}\).
This use of the isomorphism set avoids needing a separate estimate
on ramification of the automorphism group.

By (6) we have \(\log|\Delta_E|\le j_*(Y+2\log((A_*)!))\).
One factorial term enlarges \(S\) and one bounds the different.
In the real and complex Minkowski coordinates (one unscaled complex
coordinate per pair) \(\mathcal O_E\) has covolume at most
\(\sqrt{|\Delta_E|}\) and minimum at least one by the norm.
As in (3) take \([E:\mathbb Q]\) independent integers of lengths at
most \(j_*^{j_*}\sqrt{|\Delta_E|}\). Some linear combination with
coefficients in \(\{0,\ldots,j_*^2\}\) separates all embeddings
because each pair excludes a proper hyperplane, containing at most a
\(1/(j_*^2+1)\) fraction of the grid. This primitive integer has
height at most \(h_*\), giving the field count in (9), including
embedded fields. Over the Galois closure over \(K\), of relative
degree at most \((A_*)!\), the chosen isomorphism trivializes the
form. The descent cocycle takes values in the group of automorphisms
over that closure. Equal cocycles give \(K\)-isomorphic pairs, and
counting all functions gives the remaining factor. \(\square\)

**Proof of the theorem.** Every \(X\) admits a starting ample class
over \(K\). The uniform construction, (7) and (8) count its possible
geometric abelian images. By (2) this bounds the number of possible
integral transcendental Hodge structures. The polarization in (4)
can be chosen afterwards since \(T_X\) is intrinsic. For this class
use (5) and (9). Forgetting the class can only reduce the count.
Thus a bound, with all symbols defined above, is
\[
             \mathcal B(Y)= C_{\rm ab}\, C_\Sigma\,
                              C_{\rm ext}(Q_0)\, C_{\rm tw}.    \tag{10}
\]
If one wants polarized pairs of any given bounded square, replace
\(Q_0\) in (10) by the prescribed upper bound. No second application
of Kuga–Satake with that square is involved. If type is defined by
existence of a complex embedding rather than by a fixed one, allow
an extra factor \(D\) in (10).

For an explicit \(\Phi_\tau(D)\), include that factor \(D\), expand
(10) as products of constants, polynomials in \(Y\) with nonnegative
coefficients, and the two powers of \(\mathcal P(j,u+vY)\)
with \(u,v\ge0\). For each polynomial \(P\) (including constants)
add \(\log(1+P(1))+\deg P\). For each copy of \(\mathcal P\) add
\[
              2\log j+(j+1)((j+2)\log 2+j(u+v)).
\]
These contributions bound the corresponding logarithms divided by
\(Y\), since \(Y\ge1\). This proves the claimed exponential rate
with an algorithm for its coefficient. \(\square\)

## A separate geometric consequence

**Corollary (Varying fields, using Goel's principally polarized count).**
Fix \(K,\tau\), a relative degree bound \(u\) and \(\varepsilon>0\).
Import [Goel, 2612.01683v1, Theorem 1.2(1)](https://hexagonmath.org/pdf/2612.01683v1#page=5)
with its bounded-degree truncated Vojta input. Across all extensions
\(K'/K\) of degree at most \(u\) unramified outside \(S\), the number of
geometric classes of the four types (with dimension fixed) having
good reduction outside the places above \(S\) is at most
\(C(K,\tau,u,\varepsilon)\exp(\varepsilon |S|)\).

**Proof.** In (2)–(5) take the degree bound \(uD\). These bounds
are independent of \(S\). The principal quotients above occur over
extensions of \(K\) of degree at most \(u m_1\), unramified outside
\(S_M\), with good reduction off the primes above \(S_M\). Apply
the imported theorem once across all these fields. Reverse the
isogeny at cost at most \(d^{4g^2}\) per geometric quotient as in (8),
then use (2), (4), (5) and forget the polarization. The fixed extra
places and a possible factor \(uD\) for embeddings are absorbed in the
constant. There is no twist count and no effective claim for this
constant. This separate input is unnecessary for (10). \(\square\)

## Scope and remaining questions

For example, \(K3^{[2]}\) has \(B=10\) and \(M=192\). A wall of
primitive square \(-10\) and divisibility two has dual square
\(-5/2\), illustrating why the divisibility factor matters.
For \(\mathrm{Kum}_2\) the recipe uses \(B=54\), \(M=576\)
and \(a=162\). OG6 and OG10 use \(M=384,288\) respectively.
Even at these ranks (10) is a theoretical bound, with no claim
of practical enumeration or bounds for defining equations of \(X\).

**Open question (Arbitrary deformation type).**

Supply effective geometric data for an unspecified deformation type or remove those
inputs. The calculation is uniform given \(n,b,\delta,I,a,B\) after
even normalization for \(b>3\). A qualitative finite index, a deformation
invariant finite kernel and existence of a bound on primitive MBM
squares do not supply their numerical values. In particular FLTZ's
\(b\ge5\) isomorphism finiteness does not by itself give this
effectivity. The period argument given here does not treat \(b=3\). No assertion about existence of new types
or priority of the four-type result is made.

Independent review should check the full-tower comparison and the
level-three lift, the trace determinant on the geometric order,
the use of the Néron branch of the height theorem, and the chamber
and torsion interpolation arguments. The proof uses no finite
search as evidence for an unrestricted statement.
