# A uniform Brauer exponent and the order-32 test

A torsion graph produces an abelian surface whose two elliptic subvarieties
intersect in the image of the torsion map. The exponent of that intersection
divides the index of its endomorphism ring in a product of two orders.
This makes the discriminant bound in the **ground-field** half of
[uniform endomorphism rings](#the-arithmetic-input) directly applicable.

Put \(a=\operatorname{ack}(6,11)\) in Mathlib's convention and
\(B_d=(ad)^a\). Over number fields \(K\) of degree at most \(d\), we obtain

* \(n^2\le B_d\) for any \(G_K\)-isomorphism \(E[n]\simeq A[n]\)
  between elliptic curves that are not \(K\)-isogenous.
* For geometrically nonisogenous factors, the two-primary exponent of
  \(T(X)=\operatorname{Br}(X)/\operatorname{Br}_1(X)\) on
  \(X=\operatorname{Kum}(E\times A)\) is at most \(\sqrt{B_d}/2\).

Neither bound requires a residual image hypothesis. The first gives a
degree-only cutoff in [Mazur–Rubin, Question 4.2](https://arxiv.org/pdf/1203.0620#page=6)
for **all** moduli. Its proof uses neither Selmer detection nor Kummer
descent. For full residual \(S_3\) over \(\mathbb Q\) the much smaller
question is whether the ring of discriminant \(4096\) described below
can occur. The uniform estimate does not decide it.

## The arithmetic input

For an order \(R\) write
\[
  D(R)=\left|\det\big(\operatorname{Tr}(L_{b_i b_j}:R\to R)\big)_{ij}\right|
\]
in any integral basis \(b_i\), with \(L\) denoting left multiplication.
This is the regular trace. A basis change multiplies the determinant
by the square of a unit. Ring isomorphisms preserve the trace by
conjugation of the multiplication maps.

We use Alpöge, Anonymous and Claude, project 01,
[`TorsionPoints.uniformEndRings`, line 114](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/01-torsion-lang-silverman-shafarevich/src/P/EffectiveAbelianVarieties/UniformTorsionBounds/TorsionConjecture.lean#L114)
in A. V. Sutherland's edition. Its consequence here is
\[
  D(\operatorname{End}_K C)\le B_d
  \quad\text{for every abelian surface } C/K,\quad [K:\mathbb Q]\le d. \tag{1}
\]
Here is the precise reading of the [statement](sources/alpoge-project-01/AbelianVarietyEndomorphismRings.lean).

1. Embed \(K\) in the chosen algebraic closure of \(\mathbb Q\).
   The abelian surface gives a proper geometrically integral group
   scheme of Krull dimension two over that intermediate field.
   No polarization, simplicity or reduction assumption occurs.
2. In `UniformEndRings` take \(g=2\) and use the **second** existential
   conclusion. In `HasEndRing` the bijection takes multiplication to
   composition and addition to the group operation on morphisms.
   Thus the chosen ring is isomorphic to \(\operatorname{End}_K C\).
3. In `Order` use the nonzero discriminant bound for a basis.
   `traceDiscr` uses `LinearMap.mulLeft`. The bound is
   \((\operatorname{ack}(6,g+9)d)^{\operatorname{ack}(6,g+9)}\).
   The cardinality of the finite list and the small generators are unused.

The retained file is the [Mathlib statement](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/further/statements/AbelianVarietyEndomorphismRings.lean)
from the additional theorems in that edition. The
[bridge](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/further/bridges/AbelianVarietyEndomorphismRingsProved.lean)
identifies the definitions and converts the group structures in both
directions. Its `theoremProved` applies the source theorem via
`UniformEndRings_iff`. [Sutherland's report of 16 December 2026](https://math.mit.edu/~drew/alpoge-anon-claude/further/index.html#AbelianVarietyEndomorphismRings)
records successful challenge comparisons and kernel checks for this
entry. We import this theorem. We inspected the definitions, bridge,
proof entry and report, without replaying the external development.
The deductions here are written proofs.

For comparison, [Orr–Skorobogatov–Zarhin, Proposition 3.2 and Theorem 4.10](https://arxiv.org/pdf/1809.01440)
give the general Coleman route to uniform geometric Brauer invariants at
a fixed prime, using discriminants also for varieties isogenous to
subvarieties of auxiliary powers. [Pineda Montoya, Theorems A, K and 4.3,
Corollary 18.8](https://hexagonmath.org/pdf/2612.02301v1) treats the
graph quotient, proves divisibility for a ratio of homological trace
discriminants, and obtains uniform lifting under a Siegel point bound.
The direct argument below needs only (1) in dimension two. In the split
rational case the trace on first homology counts each scalar twice,
giving a discriminant four times the regular one. No priority claim
is made for the implication from bounded endomorphism rings.

## Intersection of the elliptic factors

**Proposition (Graph discriminant).**

Let \(E,A\) be elliptic curves over a number field \(K\) with
\(\operatorname{Hom}_K(E,A)=0\). For any equivariant map
\(f:E[N]\to A[N]\) of additive order \(n\), form
\[
 C_f=(E\times A)/\{(x,-f(x)):x\in E[N]\}.
\]
Then \(n^2\mid D(\operatorname{End}_K C_f)\). Over \(\mathbb Q\) the
endomorphism ring over the ground field is exactly
\[
 R_n=\{(u,v)\in\mathbb Z^2:u\equiv v\bmod n\},
 \qquad D(R_n)=n^2.                                                \tag{2}
\]

*Proof.* The graph is finite and Galois stable in characteristic zero.
We use the quotient and its factorization property
[Milne, Abelian Varieties, I, Remark 8.12 and Lemma 2.1 on p. 135](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf#page=45).
Factorizations over the algebraic closure are unique, hence descend
when the maps are defined over \(K\).

More generally let \(C\) be any surface \(K\)-isogenous to \(E\times A\).
Take the images \(U,V\) of the factors under an isogeny to \(C\). They
are elliptic curves with no \(K\)-homomorphisms between them in either
direction, by composition with isogenies and their duals. Addition
\(U\times V\to C\) is an isogeny with kernel the anti-diagonal of
\(H=U\cap V\). Every \(K\)-endomorphism preserves the two curves. Indeed,
the projection to \(V\) multiplied by \(\exp H\) descends to \(C\),
with connected kernel component \(U\). Its composite with any
endomorphism restricted to \(U\) vanishes. Interchange the factors
for \(V\). Restriction is injective by surjectivity of addition.
The converse is descent through the addition isogeny. Hence
\[
 R=\operatorname{End}_K C
 =\{(u,v)\in S=\operatorname{End}_K U\times\operatorname{End}_K V:
            u(x)=v(x)\text{ in } C\text{ for every }x\in H\}.          \tag{3}
\]
If \(m=\exp H\) (one for trivial \(H\)), then \(mS\subset R\) and
\((1,0)\) has additive order exactly \(m\) in \(S/R\). Thus
\(m\mid[S:R]\). The endomorphism algebra of each factor is a number
field. Indeed complex uniformization embeds its endomorphism ring in
\(\mathbb C\) by the differential, and in the endomorphisms of a
rank-two integral lattice, so its rational span is a finite-dimensional
commutative domain. The product trace form is nondegenerate. In the
common rational algebra, a change of lattice gives
\[
                         D(R)=[S:R]^2D(S).
\]
For \(C_f\), the first image is \(E/\ker f\), the second is \(A\)
embedded, and their intersection in the latter is precisely \(f(E[N])\).
Its exponent equals \(n\), even for a singular map.

Over \(\mathbb Q\) the two differential scalars are rational and preserve
integral lattices, hence are integers, including for CM factors. So
(3) is \(R_m\), with basis \((1,1),(m,0)\) and trace matrix
\(\left(\begin{smallmatrix}2&m\\m&m^2\end{smallmatrix}\right)\).
This proves (2). \(\square\)

## The uniform bound

**Theorem (Uniform torsion bound).**

Let \([K:\mathbb Q]\le d\). For any \(K\)-nonisogenous elliptic curves,
the order \(n\) of any equivariant map as above satisfies \(n^2\le B_d\).
In particular, isomorphic \(N\)-division modules force \(K\)-isogeny if
\(N>\lfloor\sqrt{B_d}\rfloor\).

*Proof.* Apply (1) to \(C_f\) and use the proposition. An isomorphism
on \(N\)-torsion has additive order \(N\). \(\square\)

**Corollary (Uniform Brauer exponents).**

Under the same degree bound, for geometrically nonisogenous factors put \(Y=E\times A\) and
\(X=\operatorname{Kum}(Y)\). With \(b=\lfloor\log_4 B_d\rfloor\),
\[
 \exp T(Y)\{2\}\mid 2^b,\qquad
 \exp T(X)\{2\}\mid 2^{b-1}.                                      \tag{4}
\]
The exponents refer to the arithmetic images in geometric Brauer groups.

*Proof.* [Skorobogatov–Zarhin, Lemma 3.1 and Proposition 3.3](https://arxiv.org/pdf/0911.2261#page=13)
identify \(T(Y)[N]\) with the equivariant maps when geometric Hom
vanishes. In fact the geometric group killed by \(N\) is the space of
all maps, and every invariant has an arithmetic lift by the mixed cup.
Apply the map bound to each element of two-power order. Then use
[exact Kummer descent, (4)](HECKE_KUMMER_BRAUER_DEPTH.md#which-classes-extend)
to divide the exponent by two when it exceeds one. Here \(b\ge1\).
Even without this last step the geometric pullback isomorphism bounds
the surface exponent by \(2^b\). \(\square\)

## The rational isogeny class

**Proposition (Recovering the depth).**

Let \(E,A/\mathbb Q\) be geometrically nonisogenous, with full \(S_3\)
on \(E[2]\). Write \(t\) for the greatest \(j\ge0\) with
\(E[2^j]\simeq A[2^j]\). For \(C\) running through abelian surfaces
\(\mathbb Q\)-isogenous to \(E\times A\),
\[
 \max_C v_2 D(\operatorname{End}_{\mathbb Q} C)=2t.
\]
For \(k\ge1\), \(T(X)\) contains an element of order \(2^k\) if and only
if some such \(C\) has \(\operatorname{End}_{\mathbb Q} C\simeq R_{2^{k+1}}\).

*Proof.* The depth is finite by the uniform bound. A graph realizes
\(R_{2^j}\) at every \(j\le t\), including the product at \(j=0\).
Conversely take \(C,U,V,H,m\) as in (3), and set \(j=v_2(m)>0\).
There is an odd-degree rational isogeny \(E\to U\). Indeed, take one
of least degree. If its kernel meets \(E[2]\) nontrivially, simplicity
forces it to contain \(E[2]\), so it factors through doubling.
Consequently \(U[2]\) is simple and \(U[2^j]\simeq E[2^j]\).
Now \(2^{j-1}H\{2\}\) is nonzero in \(U[2]\), hence equals \(U[2]\).
Lifting a basis shows \(H\{2\}=U[2^j]\), since two elements whose
\(2^{j-1}\)-multiples are independent form a basis modulo two.
The same subgroup fills \(V[2^j]\) by cardinality. Thus \(V[2]\) is
simple as well, so a least-degree isogeny \(V\to A\) has odd degree.
This proves \(j\le t\). Use (2)–(3) and
[the three depths, (6)](HECKE_KUMMER_BRAUER_DEPTH.md#selmer-depth)
for the assertions. Indeed (4) of the descent argument gives a
lift at \(2^{k+1}\) of a map of order \(2^k\). Its reduction is
nonzero and therefore invertible by simplicity and equal dimensions.
Conversely an isomorphism at \(2^{k+1}\) restricts to an order-\(2^k\)
map in the Kummer image. This argument uses no Selmer input.
\(\square\)

In particular, order \(32\) is equivalent to realizing \(R_{64}\),
of regular discriminant \(64^2=4096\), in the indicated rational
isogeny class. A surface with a larger two-part in (3) would give
one with this exact ring by restriction of torsion and fresh gluing.
The residual simplicity and restriction to this kind of isogeny
class matter. An arbitrary order of discriminant \(4096\) does not
by itself certify a pair of the required kind.

## Testing one exceptional line

**Proposition (One residue and the density of trace discrepancies).**

Over a number field \(K\), assume geometric nonisogeny and full \(S_3\)
on \(E[2]\). Suppose given a \(G_K\)-isomorphism \(f:E[n]\to A[n]\)
for \(n=2^k,\ k\ge1\). Identify the residual planes by \(f\), and set
\(L=K(E[2])\). For any two distinct nonzero vectors \(P,Q\) on this
common plane, the following are equivalent.

* \(T(X)\) contains an element of order \(n\).
* The residue over \(L\) of the twisted cup for \(f\) at the exceptional
  line \((P,f(Q))\) is zero.
* The good odd primes where the two Frobenius traces differ modulo
  \(2n\) have natural density zero.

If the test fails, the density is \(1/6,\ 1/4\) or \(5/12\).
These three possibilities correspond respectively to degrees \(2,4,8\)
over \(L\) for the compositum cut out by all the residue characters
restricted to \(G_L\).

*Proof.* Use compatible bases at level \(2n\) lifting bases matched by
\(f\), and write \(s(g)\) for the common residual matrix. The cocycle
\[
 Z(g)=\big(\rho_A(g)\rho_E(g)^{-1}-I\big)/n\bmod 2
\]
takes values in \(M=\mathfrak{sl}_2(\mathbb F_2)\) by equality of
determinants, with action by \(s(g)\)-conjugation. On \(G_L\) it is a
homomorphism with \(S_3\)-stable image \(W\). The field of the chosen
line is \(L\) since the two vectors form a basis. By
[the residue formula, (2)–(3)](HECKE_KUMMER_BRAUER_DEPTH.md#a-residue-is-the-defect-of-a-lift)
its character is \(e_2(Z(g)P,Q)\) in additive notation.
If it vanishes, stability and transitivity on ordered bases give
vanishing on every such pair. The two possible second vectors for
each fixed first vector span the plane, so \(W=0\). Conversely \(W=0\)
kills all these characters and gives a lift by
[the vanishing (5)](HECKE_KUMMER_BRAUER_DEPTH.md#which-classes-extend).
More generally the intersection of the character kernels on \(G_L\)
is exactly the kernel of \(Z|_{G_L}\).

An isomorphism at \(2n\) always yields a lift of **this** \(f\).
Indeed the residual centralizer is scalar, and subtracting a scalar
and dividing by two inductively proves scalar centralizers at every
level. Multiply the higher isomorphism by an odd scalar to match its
restriction with \(f\). The first two conditions are now equivalent
by (6) of the depth calculation.

For the third condition we use the Faltings–Serre comparison, as in
[Dieulefait–Guerberoff–Pacetti, §4.1, (1) and Lemma 4.1](https://sweet.ua.pt/apacetti/papers/Mod.pdf).
Here we start with a marking and count the individual fibres. The
trace discrepancy divided by \(n\), modulo two, is
\(\operatorname{tr}(Z(g)s(g))\). In the finite image of
\(g\mapsto(Z(g),s(g))\) in \(M\rtimes S_3\), each fibre above \(s\)
is a coset of \(W\).

Write \(M=I_0\oplus V_0\), where \(I_0\) is the scalar line and
\(V_0\) consists of zero and the three transposition matrices. Two
different transpositions add to the third. The plane is simple by
transitivity, and averaging over the order-three subgroup projects
onto \(I_0\), so \(W\) is a sum of these summands. For \(s=1\) the
trace functional vanishes. For a three-cycle it detects the scalar
line and kills \(V_0\), since a transposition times a three-cycle is a
transposition. For a transposition it kills \(I_0\) and is nonzero on
\(V_0\), by the product of two different transpositions.

If the functional is nonzero on \(W\), it takes value one on half the
fibre. Otherwise it vanishes on the whole fibre. To see the latter
for \(s\) of order \(r=2,3\), take a lift \((Z,s)\). Its \(r\)-th
power has first component \(\sum_{i=0}^{r-1}s^i Zs^{-i}\in W\).
For \(r=3\) this sum is the scalar component of \(Z\). For \(r=2\)
it belongs to \(V_0\), hence is zero if \(W\subset I_0\). In that
case \(Z\) commutes with \(s\), so is in the span of \(I,s\), on
which the functional vanishes. Thus the scalar summand contributes
\((2/6)/2\) and the plane contributes \((3/6)/2\), on disjoint
fibres. Apply [Chebotarev, Theorem 3.1](sources/lenstra-chebotarev-density-notes.pdf#page=3)
to this conjugacy-invariant trace test. The omitted primes are finite.
This proves the claim without asserting realization of every possible
image by elliptic curves. \(\square\)

At \(n=32\) one starts with an order-16 surface class, or equivalently
a level-32 marking. The test asks whether the **level-32 cup on the
open** extends. A class already on the complete surface has zero residues. The trace criterion alone gives no absolute finite search limit.
In particular at residual split primes the traces always agree modulo
64, even though the residues there can detect failure.

For the [pair of conductors 431 and 228442499](HECKE_KUMMER_BRAUER_DEPTH.md#the-conductors-431-and-228442499),
take \(n=4\). The trace pairs \((2,-2)\) at 7 and \((7,3)\) at 19
both disagree modulo eight. The first has even residual trace,
and the discrepancy rules out a split prime, leaving a transposition.
The second has a three-cycle. Both summands of \(W\) therefore occur.
The residue compositum has degree eight over \(L\) and the discrepancy
density is \(5/12\).

## Degeneration at an odd prime

[Goel, Theorem B and §5, (16)–(19)](https://hexagonmath.org/pdf/2612.03335v2)
works over function fields of smooth projective complex curves of genus
\(b_0\). The absolutely simple principally polarized factors are
semistable everywhere, with bounded dimension, \(t_0>0\) toric-rank-one
fibres, \(s_0\) bad fibres and bounded \((2b_0-2+s_0)/t_0\).
The graph argument compares rank-one circuit matrices at many bounded
widths, then uses a global theta determinant estimate. Neither that
estimate nor the supply of places follows here. The local analogue
keeps a second equation, from Frobenius.

**Proposition (A marked lift at a Tate prime).**

Suppose \(E,A/\mathbb Q_p\), \(p\) odd, both have potentially
multiplicative reduction and \(F:E[32]\simeq A[32]\) is equivariant.
Let \(q_i\) be their Tate periods, \(m_i=v_p(q_i)>0\) their widths
and \(\psi_i\) their splitting characters. If \(16\nmid m_E\), then
\(\psi_E=\psi_A\) and \(v_2(m_E)=v_2(m_A)\).

Whenever the splitting characters agree, choose compatible Tate bases
at levels 64 and 32. After cancelling the common twist, use matrices
\[
 T_i=\begin{pmatrix}1&m_i\\0&1\end{pmatrix},\qquad
 S_i=\begin{pmatrix}p&t_i\\0&1\end{pmatrix}\pmod {64}
\]
for a common inertia element and arithmetic Frobenius lift as below.
Write \(F=\left(\begin{smallmatrix}u&v\\w&z\end{smallmatrix}\right)\)
using any integer representatives. It lifts locally to level 64 exactly
when both tests hold.

1. One of \(w,w+32\) annihilates each of
   \(m_E,m_A,t_E,t_A,p-1\) modulo 64.
2. In \(\mathbb F_2^2\),
   \[
   \frac1{32}\binom{u m_E-z m_A}{u t_E-z t_A-(p-1)v}
      \bmod 2\ \in\
   \operatorname{span}\left\{\binom{m_E}{t_E},\binom{m_A}{t_A}\right\}
      \bmod 2 .                                                     \tag{5}
   \]
   The displayed numerator is componentwise divisible by 32.

*Proof.* Use [Mazur–Rubin, Proposition 2.2 and the proof of Lemma 2.5](https://arxiv.org/pdf/1203.0620#page=3)
for twisted Tate uniformization. We take the positive-valuation
convention of that proof, \(v_p(q_i)=-v_p(j_i)\), as in
[Fukuda–Yoshikawa, §2.4](https://arxiv.org/pdf/1503.06449#page=5).
Use \(\zeta_{64},q_i^{1/64}\) and their squares. The upper right entry
of the untwisted representation at \(g\) is the exponent of \(\zeta_{64}\)
in \(g(q_i^{1/64})/q_i^{1/64}\). The 64th roots of units in this
construction are unramified by Hensel lifting. Choose inertia multiplying
\(p^{1/64}\) by \(\zeta_{64}\), possible by Eisenstein over the maximal
unramified extension. The two inertia actions without their signs
are then the indicated \(T_i\), and every inertia element gives powers
with a common exponent. Take \(t_i\) from a single lift of Frobenius.
These data suffice since Frobenius generates the unramified quotient
topologically.

At level 32 the inertia traces \(2\psi_i\) force equal signs on inertia.
The equation \(FT_E=T_AF\) gives \(wm_E=wm_A=0\) and \(um_E=zm_A\)
modulo 32. When \(16\nmid m_E\), it forces \(4\mid w\), hence \(u,z\)
are units and the valuations agree. Opposite Frobenius signs would
give \(wt_E+2z=0\bmod32\) by the bottom right entry, impossible
modulo four.

For equal characters, the diagonal and lower left comparisons
at level 64 are precisely test 1. The upper right entries require
the numerator in (5) to vanish modulo 64 for the lifted entries.
Adding 32 to \(u\) or \(z\) changes the binary defect by the
corresponding column, while changing \(v\) has no effect as \(p-1\)
is even. These choices are independent of the lift of \(w\).
Invertibility is automatic by reduction. \(\square\)

For example, take split Tate curves over \(\mathbb Q_{193}\) with
\(q_E=193\) and \(q_A=193\cdot 5^{32}\). Their widths both equal one.
Choose Frobenius fixing \(193^{1/64}\), adjusting by inertia. It negates
\(\sqrt 5\), since \(193\equiv3\bmod5\) and quadratic reciprocity
gives \((5/193)=-1\). Hence \(t_E=0,\ t_A=32\). The bases match at
32, but the defect for the identity is \((0,1)\) outside the horizontal
span. In fact at 64 Frobenius is the identity on one side and a
nonidentity shear on the other. Equal widths alone miss this obstruction.
This example is local only.

## The remaining cutoff

**Open question (Order 32).**

Do any geometrically nonisogenous elliptic curves over \(\mathbb Q\),
one with full \(S_3\) on two-torsion, have \(R_{64}\) in the rational
isogeny class of their product in the sense of (2)–(3)?

Equivalently, exclude or exhibit a level-32 marking for which the single
off-diagonal residue above vanishes. The [rational exceptional and CM
cases](HECKE_FREY_MAZUR_TWISTS.md#beyond-equal-j-invariants) are already
excluded. The Tate test can reject a proposed marking, but it does not
supply a global lift. No finite numerical survey is used here.
Independent review should check the regular trace convention, the
intersection argument for noninjective maps, the residue orbit and
the two simultaneous local equations. No local formalization,
independent replay or external review of these deductions is claimed.
