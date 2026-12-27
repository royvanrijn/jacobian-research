# A uniform Brauer bound for K3 surfaces at all primes

Let \(K\) be a number field of degree at most \(D\), \(X/K\) a K3 surface,
\(N=\operatorname{Pic}(\bar X)=\operatorname{NS}(\bar X)\) and
\(\rho=\operatorname{rk}N\). Write \(G_K=\operatorname{Gal}(\bar K/K)\).
There is no restriction on the polarization, reduction or geometric Picard lattice.

The qualitative implication from Coleman is due to Orr–Skorobogatov–Zarhin.
For an explicit estimate we use two 512-dimensional abelian varieties.
Pairing the two directions of Clifford multiplication recovers 512
times the negative cup product. Removing algebraic homomorphisms costs a determinant.
Its square already occurs in the discriminant of the product, so the
product formula controls both this projection and the obstruction
to lifting an equivariant torsion map. More precisely, given a Galois-invariant
geometric Brauer class of order \(n\), we construct a graph quotient \(Z\)
with \(n^2\mid 512^2\Delta(Z)\), where \(\Delta\) uses the trace on
first homology.

**Theorem (Uniform bound).**

Use Mathlib's Ackermann function and put
\[
  E=4\cdot3^{22^2}D,\quad a=\operatorname{ack}(6,1033),\quad
  B=(a E)^a,\quad R=\left\lfloor\sqrt{2^{2048}B}\right\rfloor,\quad C=512R .
\]
Then
\[
 \begin{split}
 |\operatorname{disc}N|&\le 512^\rho R,\\
 \exp\big(\operatorname{Br}(\bar X)^{G_K}\big)&\le C,\\
 |\operatorname{Br}(\bar X)^{G_K}|&\le C^{22-\rho}\le C^{21}.
 \end{split}                                                     \tag{1}
\]
A common annihilator is \(512\operatorname{lcm}(1,\ldots,R)\).
The only uniformity input is the ground-field regular discriminant bound \(B\)
in dimension **1024** over fields of degree at most \(E\). In fact any
positive integer upper bound in its place gives (1). In particular
\(C^{21}\le 512^{21}2^{21504}(4\cdot3^{484}aD)^{21a/2}\), a bound
of polynomial growth in \(D\) with an absolute exponent.

The [Brauer–Manin consequence](#what-can-be-tested-adelically) includes a
degree-only torsion level and at most 21 tests. The numbers are computable
in the recursion-theoretic sense. Even writing out the Ackermann value
is impractical.

## The import and the existing implication

We import Alpöge, Anonymous and Claude, project 01,
[TorsionPoints.uniformEndRings](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/01-torsion-lang-silverman-shafarevich/src/P/EffectiveAbelianVarieties/UniformTorsionBounds/TorsionConjecture.lean#L114)
in A. V. Sutherland's edition. In the [retained statement](sources/alpoge-project-01/AbelianVarietyEndomorphismRings.lean)
choose any \(g,d\ge1\). Embed each number field in the indicated algebraic
closure of \(\mathbb Q\). An abelian variety gives a proper geometrically
integral group over it, of the required Krull dimension. The two
`HasEndRing` clauses respect addition and composition. Thus a *single*
finite list up to ring isomorphism covers both geometric and rational
endomorphism rings for \([K:\mathbb Q]\le d\). For either ring the `Order`
clause bounds the absolute discriminant of the trace of left multiplication
by \((a_g d)^{a_g}\), \(a_g=\operatorname{ack}(6,g+9)\). This trace is
intrinsic under ring isomorphism. The
[bridge](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/further/bridges/AbelianVarietyEndomorphismRingsProved.lean)
uses `UniformEndRings_iff` and `theoremProved`. The
[external checks](https://math.mit.edu/~drew/alpoge-anon-claude/further/index.html#AbelianVarietyEndomorphismRings)
concern that import. We did not replay the Lean development. The
[product Kummer argument](HECKE_UNIFORM_KUMMER_EXPONENT.md#the-arithmetic-input)
uses its dimension-two specialization.

**Corollary (Qualitative uniformity).**

The all-dimensional statement implies
Coleman's conjecture in both forms, hence Br(K3) of
[Orr–Skorobogatov–Zarhin, v3](sources/orr-skorobogatov-zarhin-1809.01440v3.pdf)
(OSZ).

Indeed their §1 asks exactly for the finiteness just obtained. Proposition
3.2 and Lemma 3.1 relate the regular, reduced and homological traces.
Theorem 4.1(d) excludes all sufficiently large primes in the invariant
geometric Brauer group of abelian varieties. For each of the finitely
many other primes Theorem 4.10 applies to the whole family in fixed
dimension \(g\). Its auxiliary varieties are isogenous over the same
field to subvarieties of \(A^{Q(2g)}\), so bounding dimensions through
\(gQ(2g)\) suffices. Take maxima over the finitely many dimensions and
field degrees, using absolute discriminants and increasing strict cutoffs
by one. This gives Br(AV), in particular in dimension \(2^{25}\) for
**every** degree bound as required by Theorem 6.2. Theorem 5.2 supplies
finitely many geometric Néron–Severi lattices, hence a strict discriminant
cutoff for Theorem 6.2. That theorem now applies to every \(X\).
The fixed-prime finiteness of possible orders and modules in the proof
of Proposition 4.9 gives no numerical multiplier here. We derive (1)
separately. We use rank \(22-\rho\), which can be 21 for a projective K3.

## Integral spin factors over a bounded extension

Fix a complex embedding and set \(H=H^2(X(\mathbb C),\mathbb Z(1))\)
with pairing \(b\) equal to minus cup product and \(q(x)=b(x,x)/2\).
Thus \(H\) is even unimodular of signature \((19,3)\), isometric to
\(U^3\oplus E_8^2\). We write \(H_\ell=H\otimes\mathbb Z_\ell\) with
its étale action. Let \(T=N^\perp\). The Lefschetz \((1,1)\) theorem
identifies \(N\) with the integral classes of type \((0,0)\), primitively
embedded. The Hodge index theorem makes \(N\) nondegenerate.

**Proposition (Two spin factors).**

Over some \(F/K\) of degree at most
\(4\cdot3^{22^2}\), \(G_F\) fixes \(N\) pointwise and there exist abelian
varieties \(A_+,A_-\) of dimension 512 with \(S_\pm=H^1(A_\pm(\mathbb C),\mathbb Z)\)
and maps of integral Hodge structures
\[
  c_\pm:H\longrightarrow\operatorname{Hom}(S_\pm,S_\mp),\qquad
  \operatorname{Tr}_{S_+}(c_-(y)c_+(x))=512 b(x,y).                  \tag{2}
\]
They are equivariant at every prime under comparison over the same \(F\).

*The lattice.* Use \(C(H)\) for the Clifford algebra with \(x^2=q(x)\).
Here are details ensuring integral control even at 2. First \(C(H_{\mathbb Q})\)
is a split matrix algebra on a graded space of dimension \(2^{11}\).
For \(U\) use exterior multiplication and contraction on the exterior
algebra of a line. Each \(E_8\) in its usual eight coordinates has
\(q=\sum x_i^2/2\) rationally. On four coordinate pairs the change
\((u,v)\mapsto(u+v,u-v)\) identifies this form with eight squares.
On two copies of the rational octonions with norm eight squares, let
\(x\) act by the off-diagonal blocks \(L_x,L_{\bar x}\).
Their product in either order is \(q(x)I\) in the new coordinates,
by alternativity. Take the graded tensor product of the five modules
(odd operators on different factors anticommute). The even-dimensional
nondegenerate Clifford algebra is central simple and dimensions agree,
so this representation is an isomorphism. Both parities have rank 1024.

Take the \(C(H)\)-span of any full graded lattice. This is again a
full graded lattice \(S=S_+\oplus S_-\) since the Clifford algebra is
finite free with the ordered square-free monomials as basis. In fact
\(C(H)=\operatorname{End}(S)\). Modulo any prime and over the algebraic
closure the quadratic space is a sum of eleven hyperbolic planes.
This holds also in characteristic two since the polar form is perfect
(split off an isotropic line and a dual isotropic partner successively).
Exterior multiplication and contraction generate the full matrix algebra
on the exterior algebra of eleven variables, as the occupation projections
and these operators give every matrix unit. The representation on \(S\)
modulo that prime is therefore unital on a simple algebra of the right
dimension, hence an isomorphism. This proves the integral assertion.

Write \(c_\pm\) for the two blocks of the vector action. The trace of
\(yx\) is the same on the two parities. For rational \(x,y\), conjugate
by a vector of nonzero norm perpendicular to both, which commutes with
\(yx\) and switches parity. Cyclicity of the full trace and
\(xy+yx=b(x,y)\) now give (2).

*The level.* Take the primitive ray generator \(v\) of an ample class
over \(K\). It is \(G_K\)-fixed by torsion-freeness and defines a
polarization in the relative Picard functor, as in
[Madapusi Pera, v3](sources/madapusi-pera-1301.6326v3.pdf) (MP), §2.1.
This needs no descent of a primitive line bundle. Put \(P=v^\perp\)
of signature \((19,2)\). The discriminant kernel \(K_P\) in
\(\operatorname{SO}(P_{\widehat{\mathbb Z}})\) consists of the isometries
extending integrally by the identity on \(v\) (MP §2.10). Indeed
unimodularity glues the two primitive orthogonal lattices along the
graph of an isomorphism of their discriminant groups.

Let \(\widetilde K\) consist of elements of
\(\operatorname{GSpin}(P_{\mathbb Q})(\mathbb A_f)\) that are units of
\(C^+(P_{\widehat{\mathbb Z}})\) congruent to 1 modulo 3. Its adjoint
image is exactly
\[
 K_0=\{g\in K_P:g|_{H/3H}=1\}.                                     \tag{3}
\]
Indeed such units and their inverses preserve \(H\) locally by conjugation
since \(C(H_{\mathbb Z_p})\cap H_{\mathbb Q_p}=H_{\mathbb Z_p}\).
Conversely extend \(g\) to \(H_{\mathbb Z_p}\). Its Clifford automorphism
is inner by a unit of \(\operatorname{End}(S_{\mathbb Z_p})\). To see this,
the transformed diagonal matrix units split the lattice into free lines
and the transformed matrix units transport a basis of the first to bases
of the others. Over \(\mathbb Q_p\), Cartan–Dieudonné on \(P\) gives an
even product of vectors with the same conjugation on \(H\), including
\(v\). The two implementers differ by a scalar. Thus our unit and its
inverse belong to \(C^+(P_{\mathbb Q_p})\cap C(H_{\mathbb Z_p})=
C^+(P_{\mathbb Z_p})\) by extending a basis of the primitive \(P\).
At 3 the implementer is scalar modulo 3 since it centralizes the vector
generators. Rescale by a unit to obtain 1 modulo 3. This proves (3)
without inverting the degree of the polarization.

*The field and the realizations.* Work on the moduli stack with the
actual polarized surface. An orientation of the primitive determinant
costs degree at most two. MP §§3.1–3.4, Proposition 4.2, Corollary 4.4
and Proposition 4.6(1) give the rational period map to the orthogonal
Shimura stack at \(K_P\) and identify its tautological local systems
with primitive twisted cohomology at every prime in characteristic zero.
The integral Betti marking extends over \(H\) by the gluing in MP §4.1.
Lift through the finite étale level cover at \(K_0\) at cost at most
\([K_P:K_0]\le 3^{22^2}\). For the spin cover at \(\widetilde K\)
allow a further factor two. Indeed the only remaining ambiguity is
central, by [Madapusi Pera, Spin, v6](sources/madapusi-pera-1212.1243v6.pdf),
§3.2. In the complex double quotient, lift a rational orthogonal
identification to GSpin by Hilbert 90 and a level identification by (3).
The remaining finite idèle is taken modulo positive rationals and
integral units equal to 1 modulo 3, giving at most two choices.
The levels are neat by the level-three condition (OSZ §5, pp. 24–25).
In applying the prime-local notation of Spin §3 one can fix an auxiliary
odd prime away from 3 and the discriminant of \(P\).

Choose the geometric lifts given by the Betti marking and finite
coordinate 1 at each stage. The degree estimates apply to the residue
field of *that* choice, since we pull back the covers to the given
point. This avoids inferring a comparison for a twist from a coarse
moduli point. Over the resulting \(F\) the level action on \(H_\ell\)
is the one on \(P_\ell\) extended by the identity on \(v\). Equality
on the rational orthogonal sum determines it on the whole lattice.
In particular it is trivial on \(H/3H\). The action on \(N\) has finite
image, and \(N/3N\) injects into \(H/3H\). A finite subgroup congruent
to 1 modulo 3 is trivial, as cubing \(1+3^j U\) with \(j\ge1\) and
\(U\not\equiv0\bmod3\) increases the exact depth by one and powers
prime to 3 preserve it.

For clarity, the small factors can be obtained by the same Siegel
construction as the regular Kuga–Satake variety. Restrict each
\(S_{\pm,\mathbb Q}\) to \(\operatorname{GSpin}(P)\) by left multiplication.
It embeds as a \(C^+(P_{\mathbb Q})\)-module into a finite sum of regular
modules by semisimplicity. Hence it is a subrepresentation of copies
of \(C(P_{\mathbb Q})\). By Spin §§3.1, 3.4–3.6 these copies have a
polarization with common similitude character and give weight-one
Hodge structures in the cohomological convention. Restrict the sum
polarization. Its restriction is nondegenerate by Hodge positivity,
and has the same similitude character. Clearing denominators on
\(S_\pm\) gives a Siegel morphism for each lattice. The spin level
preserves the lattices and acts trivially modulo 3. Thus the maps of
Shimura data induce maps over \(\mathbb Q\) to Siegel varieties with
full level 3, where we pull back the universal abelian schemes
(OSZ §5, Spin §§3.7–3.11). Equivalently, if the Siegel moduli convention
records homology, use the dual lattices for homology and the corresponding
dual alternating forms, scaled to be integral.

At finite coordinate 1 these abelian varieties have the specified
integral \(H^1\). At each prime the identification is functorial in the
level representation. Indeed further principal levels on the Siegel
side give compatible frames of the finite torsion of the universal
abelian scheme respecting the level data, dualized for \(H^1\). Their pullbacks are given by the action of
the spin level on the corresponding finite modules. Taking the inverse
limit gives the asserted lattice with its Galois action, including at
primes dividing the type of the alternating form. This uses full
lattice frames and requires no identification with the dual by a
polarization. Conjugation on \(H\) and left action on \(S_\pm\) intertwine
Clifford multiplication, both for the Hodge parameter and on these
level towers. This completes the proof of (2).

## One determinant for the projection and the graph

For abelian varieties \(U,V\) over \(F\) write
\(D(U,V)\) for the absolute determinant pairing \(\operatorname{Hom}_F(U,V)\)
with \(\operatorname{Hom}_F(V,U)\) by trace of composition on first
homology. Put \(\Delta(U)=D(U,U)\). This is OSZ's \(|\delta_U|\).
Duality and cyclicity give the same numbers on cohomology. The pairings
are rationally perfect by the simple-factor decomposition up to
\(F\)-isogeny. A nonzero matrix entry can be paired with its inverse
in the reverse position, giving the dimension of first homology of
that simple factor. The empty determinant is 1.

**Lemma (Graph estimate).**

Let \(f:U[n]\to V[n]\) be any \(G_F\)-map
and \(t\) the additive order of its class modulo restrictions of
\(\operatorname{Hom}_F(U,V)\). Then for
\(Z=(U\times V)/\{(x,-f(x)):x\in U[n]\}\),
\[
    t^2\Delta(U)\Delta(V)D(U,V)^2\ \mid\ \Delta(Z).                 \tag{4}
\]
This is [Pineda Montoya, v1](sources/pineda-montoya-hexagon2612.02301v1.pdf),
Lemma 4.1, (4.5) and Theorem 4.3. We spell out the index argument.
The extension \(0\to V\to Z\to U\to0\), with last map induced by
\((u,v')\mapsto nu\), is the pushout of the multiplication sequence
along \(f\). Its class has order \(t\) by exactness. For any abelian
variety \(W\) let \(i_W,j_W\) be the indices of
\[
  \operatorname{Hom}_F(W,Z)\to\operatorname{Hom}_F(W,U),\qquad
  \operatorname{Hom}_F(Z,W)\to\operatorname{Hom}_F(V,W)
\]
in their targets. Both are finite since the extension splits rationally.
Bases of the kernels and lifts of image bases give a block triangular
trace matrix with diagonal pairings for \(U,V\) restricted on one side
to these images. Thus
\(D(W,Z)=D(W,U)D(W,V)i_Wj_W\). Apply this with \(W=Z\), then by symmetry
with \(W=U,V\). The identities of \(U,V\) have order \(t\) in the
respective cokernels for \(i_U,j_V\) by pullback and pushout. This
gives (4), also when the factors are isogenous or \(n\) is composite.

For \(Z\) of dimension 1024 over a field of degree at most \(E\),
\[
                       \Delta(Z)\le 2^{2048}B.                    \tag{5}
\]
Indeed over a splitting algebraic closure, write the semisimple
endomorphism algebra over \(F\) as blocks of sizes \(s_i\), with
multiplicities \(m_i\ge1\) on first homology. The regular trace on
each block is \(s_i\) times matrix trace and the homological trace
is \(m_i\) times matrix trace. Taking the ratio in the same basis
cancels the change of basis, just as in OSZ Lemma 3.1. Thus the
absolute regular discriminant is multiplied by
\(\prod_i (m_i/s_i)^{s_i^2}\). Since \(\log_2(u)\le u\) for \(u>0\),
the base-two logarithm of the ratio is
at most \(\sum_i m_i s_i=2048\). In particular (5) holds.

*Projection.* Put \(U=A_-\), \(V=A_+\). Inside
\(L=\operatorname{Hom}_{\mathbb Z}(S_+,S_-)\) let \(P_+\) be the
pullbacks by \(\operatorname{Hom}_F(U,V)\), and let \(P_-\) be the
reverse lattice. Write \(d=D(U,V)\). The maps \(c_\pm\) send \(N\)
into \(P_\pm\). Indeed integral Hodge maps on first cohomology are
pullbacks of homomorphisms of complex abelian varieties by complex
uniformization and algebraicity. These descend to \(\bar F\) by
rigidity, then to \(F\) by (2), Galois invariance of \(N\) and
faithfulness on Tate modules (compare Spin, proof of Proposition 3.11).
For the trace pairing in opposite directions,
\[
                     c_\pm(T)\perp P_\mp .                         \tag{6}
\]
In fact pairing with any such Hodge map gives an integral Hodge
functional on \(H\), represented by an element of \(N\) via unimodularity.

Let \(\pi:L_{\mathbb Q}\to P_{+,\mathbb Q}\) be projection along
\(P_-^\perp\). Its matrix uses the inverse mixed trace matrix, so
\(d\pi(L)\subset P_+\). The map
\[
    J:H/N\longrightarrow L,\qquad
    [x]\longmapsto d(1-\pi)c_+(x)
\]
is integral and \(G_F\)-equivariant on every completion. For \(y\in T\),
\[
             \operatorname{Tr}\big(c_-(y)J([x])\big)=512d\,b(x,y).   \tag{7}
\]
In particular we never require Galois invariants of a quotient to
lift to invariant representatives.

*Proof of (1).* For every \(n\ge1\), Kummer and comparison give
\[
 \operatorname{Br}(\bar X)[n]\simeq(H/N)/n\simeq T^\vee/n .
\]
Here the second map is \(b\) restricted to \(T\), surjective because
\(T\) is primitive and \(H\) unimodular (OSZ (21)–(22), then Chinese
remainders). Take an invariant class \(\alpha\) of exact order \(n\).
Applying \(J\bmod n\) to \(\alpha\) gives a \(G_F\)-map on \(H^1\bmod n\), hence
dually a map \(f:U[n]\to V[n]\). Torsion duality here uses the
\(\mathbb Z/n\)-linear dual of the two first cohomologies. For its
obstruction order \(t\), the map \(tJ(\alpha)\) lies in the reduction
of \(P_+\). Pair with \(c_-(T)\) and use (6)–(7) to obtain
\[
                   n\mid 512dt,\qquad (dt)^2\mid\Delta(Z).
\]
The graph is defined over \(F\) since the torsion schemes are finite
étale. Its quotient is an abelian variety of dimension 1024.
Equations (4) and (5) give \(dt\le R\) for the **whole order**.
This proves the common annihilator. The group is therefore finite,
and it contains an element realizing its exponent. Its subgroup of
elements killed by that exponent embeds into \(22-\rho\) copies of the
cyclic group of that order. This proves both Brauer bounds. For example
with \(\rho=1\) one must allow 21 copies. At 2 the trace contributes
exactly the multiplier \(2^9\), with no division by 2 modulo \(n\).

For the lattice estimate, trace against \(c_\mp(H)\) gives maps
\(r_\pm:P_\pm\to N\) by the same Hodge-functional argument. The composites
\(r_\pm c_\pm\) on \(N\) are \(512I\). Thus the sublattices
\(c_\pm(N)\oplus\ker r_\pm\) have indices dividing \(512^\rho\), by
mapping the respective quotients into \(N/512N\). Their mixed pairing
is block diagonal with first block \(512 b|_N\). Taking determinants
gives \(|\operatorname{disc}N|\mid512^\rho d\).
Finally \(d\le R\) follows already by taking the product \(U\times V\)
in (5), since its discriminant is \(\Delta(U)\Delta(V)d^2\).

## What can be tested adelically

Write \(\operatorname{Br}_0\) for the image of constants,
\(\operatorname{Br}_1\) for the kernel of geometric restriction, and
\[
  h=|\operatorname{GL}_{20}(\mathbb F_3)|,\qquad
  M=512h\operatorname{lcm}(1,\ldots,R).
\]

**Corollary (A uniform Brauer–Manin level).**

For every \(X/K\) above,
\[
 \begin{split}
 |\operatorname{Br}(X)/\operatorname{Br}_0(X)|&\le
 h^{\rho-1} C^{22-\rho}\le C^{21},\\
 X(\mathbb A_K)^{\operatorname{Br}}&=
 X(\mathbb A_K)^{\operatorname{Br}(X)[M]} .
 \end{split}
\]
At most 21 classes in \(\operatorname{Br}(X)[M]\) suffice, each of
order at most \(hC\). For a K3 surface given by projective equations
over a specified number field the Brauer–Manin set is effectively
computable.

*Proof.* The finite image \(G\) on \(N\) has order dividing \(h\) by
reduction modulo 3 and adjoining trivial directions. Hochschild–Serre
injects \(\operatorname{Br}_1/\operatorname{Br}_0\) into
\(H^1(K,N)=H^1(G,N)\) by inflation-restriction and torsion-freeness.
The latter group is killed by \(h\) by restriction and corestriction.
It is a quotient of \((N/hN)^G\) by \(N^G/hN^G\) from the multiplication
sequence. A primitive invariant polarization spans a direct summand
of \(N\) as an abelian group. Factoring out that one cyclic summand
modulo \(h\) shows that the quotient is a subquotient of
\((\mathbb Z/h)^{\rho-1}\). Thus the algebraic part needs at most
\(\rho-1\) generators. The transcendental quotient injects into the
geometric invariants and needs at most \(22-\rho\). This proves the
size and generator bounds since \(h<3^{400}<C\). The exponent of the
extension divides \(M\) and is at most \(hC\) by (1).

It matters that this bounds a quotient by constants. If there are no
adèles the equality is automatic and zero tests suffice. Otherwise fix
an adelic point \((P_w)\). If a generator is represented by \(\beta\)
with \(m\beta\) the image of \(b_0\in\operatorname{Br}(K)\), where \(m\)
is its order modulo constants, then the local \(b_{0,w}\) have roots
under multiplication by \(m\), namely \(\beta(P_w)\). Choose roots of
finite support, using zero wherever \(b_{0,w}=0\). Their invariant sum
is killed by \(m\). Subtract this sum at one finite place using the
local invariant isomorphism. The new roots come from a global class
\(b_1\) by Brauer–Hasse–Noether (Kresch–Tschinkel, §1), and \(mb_1=b_0\) by
injectivity.
Thus \(\beta-b_1\) is killed by \(m\) and gives the same adelic test
by reciprocity. This also handles real places and even \(m\).
Apply this to each generator.

For effectivity use [Poonen–Testa–van Luijk, v4](sources/poonen-testa-van-luijk-1210.3720v4.pdf),
Theorems 8.38 and 8.33(b) and the proof of 8.33(a). In characteristic
zero these give the geometric Néron–Severi group with divisor
representatives. For K3 surfaces this is the torsion-free geometric
Picard group. Thus the hypotheses of
[Kresch–Tschinkel, v1](sources/kresch-tschinkel-1005.4331v1.pdf),
Theorem 1, hold. Their effective space at \(n=M\) lies between the two
equal adelic sets above. We use their algorithm, including descent and
local evaluations, without assuming surjectivity of geometric restriction.
For the same algorithmic combination on special K3 families compare
[Balestrieri–Johnson–Newton, Theorems 7.7–7.8](https://arxiv.org/pdf/2006.14907#page=32).

The count of 21 alone uses only finite generation of the arithmetic
quotient and the two rank estimates. The uniformity input supplies the
common level and the explicit size bound. The divisors, classes, relevant places and local precision
can depend on the equations. No practical running time or decision on
rational points when the Brauer–Manin set is nonempty follows.

## Scope of review

The quantitative step to check independently is the use of the two
integral half-spin lattices with opposite Hom groups and the factor
\(d^2\) in (4). In particular review level descent at primes dividing
\(2b(v,v)\), the lattice convention on the Siegel side and the constant
adjustment in the adelic test. For comparison,
[Goel, Lemma 3.2 and §4](https://hexagonmath.org/pdf/2612.01120v1#page=13)
bounds a spin level index using the primitive lattice discriminant.
Here (3) uses the unimodular full lattice. OSZ supplies the qualitative
implication and Pineda Montoya supplies (4). This is an internal written
argument. Priority for the quantitative combination has not been established.
