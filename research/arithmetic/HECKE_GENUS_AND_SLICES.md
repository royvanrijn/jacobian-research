# Quadratic class groups, Hecke algebras and lengths of quotients

How much of a congruence algebra can one recover from the directions
in which its operators can vary? The [two-prime proof](HECKE_SLICE_PROFILES.md#completeness-for-a-two-prime-family)
uses a single direction. For a negative squarefree discriminant there
is a whole space of them. The 4-rank of the quadratic class group
measures exactly how many fail to have independent square-zero
coordinates. When that obstruction vanishes, a condition on the cubic
unit gives a complete presentation with no bound on the number of
level primes in the statement.

There is a second question. How large a quotient can be detected by
one linear functional, or by \(s\) of them together? We first prove
a length formula that works in any characteristic. It describes what
happens to this information when we pass from the invariant algebra
to the full Hecke algebra, even in the obstructed case.

## Lengths of quotients under a free extension

Let \(B\) be a finite-dimensional commutative local algebra over a field
\(k\), with residue field \(k\). Put \(t(B)=\dim_k\operatorname{soc} B\).
For \(s\ge1\) write \(g_s(B;k)\) for the largest length of a quotient
of type at most \(s\), where type is socle dimension. Write \(g_s(B)\)
for the same maximum after extending to an algebraic closure. These
are ranks of explicit matrices. For \(\lambda_1,\ldots,\lambda_s\in B^*\)
stack the \(s\) matrices of the forms \(\lambda_i(xy)\) vertically.
The rank is the length of \(B/\bigcap_i\operatorname{Ann}_B(\lambda_i)\).
The dual of this quotient is generated over \(B\) by the \(\lambda_i\).
Conversely the minimum number of generators of the dual of a local
quotient is its type, by Nakayama and duality. Thus every quotient
under consideration occurs. In particular \(g_1\) is the
[maximum rank of a multiplication slice](HECKE_SLICE_PROFILES.md#slices-and-gorenstein-quotients).

**Theorem (Lengths under complete intersection extensions).**
Let \(A\) be another such algebra, free of rank \(q\) over \(B\), with
\(A/\mathfrak m_B A\) a complete intersection. Then
\[
 t(A)=t(B),\qquad
 qg_s(B;k)\ \le\ g_s(A;k)\ \le\ g_s(A)=qg_s(B)
 \quad(s\ge1).
\]
In particular equality holds throughout if the maximum for \(B\) is
attained over \(k\), for example over any infinite field. For the
geometric deficit \(\delta(B)=\dim B-t(B)+1-g_1(B)\) this gives
\[
 \delta(A)=(q-1)(t(B)-1)+q\delta(B).
\]

The comparison with [Iarrobino, Macias Marques and McDaniel, Theorems 2.1 and 2.5](https://arxiv.org/pdf/1806.02767)
is useful. Their graded free extensions deform the tensor product and
give an inequality for generic linear Jordan type over an infinite
field. Here we deform the algebra over the fixed base to a product of
copies of that base. We consider multiplication pairings with arbitrary
functionals and impose a complete intersection condition on the fibre.
See also [Stacks, Tag 0FKY](https://stacks.math.columbia.edu/tag/0FKY)
for the finite syntomic interpretation.

*Proof.* Write \(F=A/\mathfrak m_B A\). This Artin complete intersection
has socle dimension one. Indeed present it by a regular sequence of
length \(e\) in \(k[[X_1,\ldots,X_e]]\) with all terms in the maximal
ideal. The top Tor of \(F\) with \(k\) has dimension one by the
resolution on the equations, and equals the socle by the resolution
on the variables. By freeness the annihilator of \(\mathfrak m_B\)
in \(A\) is \(\operatorname{soc}(B)\otimes_k F\) as an \(F\)-module,
by multiplication of lifts. Taking its socle proves the type assertion.

Lift a functional nonzero on the socle of \(F\) to a \(B\)-linear
map \(\tau:A\to B\). The pairing \(\tau(xy)\) is perfect over \(B\)
since its reduction is perfect (every nonzero ideal of \(F\) meets
the socle). For any tuple on \(B\) with common annihilator \(I\),
the tuple \(\lambda_i\circ\tau\) has common annihilator \(IA\).
Indeed testing also on all \(B\)-multiples of an argument says that
\(\tau(xA)\subset I\), equivalent to \(x\in IA\) by perfectness.
This proves the lower bound and uses only a Gorenstein fibre.

For the upper bound we give the deformation in detail, including
inseparable characteristic. Lift the variables to \(\mathfrak m_A\)
and the equations to \(f_i\in B[[X]]\) vanishing in \(A\). Such lifts
exist since \(B[[X]]\to A\) is onto by Nakayama, and the kernel
reduces onto the kernel for \(F\) by flatness of \(A\). With independent
parameters \(t,S_1,\ldots,S_e\) use the local homomorphism
\[
 B[[t,S]]\longrightarrow B[[t,X]],\qquad S_i\longmapsto f_i(X)+tX_i .
\]
This makes the target free of rank \(q\) over the source. First reduce
modulo \(\mathfrak m_B\). A monomial basis of \(F\) generates the
target over the source by successive expansion in the parameters and
completeness, since \((t,\bar f_i+tX_i)\) has finite colength.
This sequence is regular by reducing first by \(t\), so the Koszul
resolution of the residue field gives vanishing of the first Tor.
The generating set is a basis by Nakayama. This is also
[miracle flatness, Tag 00R4](https://stacks.math.columbia.edu/tag/00R4)
for regular rings of equal dimension and zero-dimensional fibre.
Now lift the same basis over \(B\). On each successive quotient for
the finite filtration by powers of \(\mathfrak m_B\), the proposed
basis map is a direct sum of copies of the one just proved. Thus it
is an isomorphism. The fibre at \(t=S=0\) maps onto \(A\) and has
the same rank over \(B\), so equals \(A\).

Let \(K\) be an algebraic closure of the fraction field of \(k[[t,S]]\).
Modulo \(\mathfrak m_B\) the generic extension is separable. The
Jacobian determinant \(\det(\partial\bar f_i/\partial X_j+tI_{ij})\)
is monic in \(t\) inside \(k[[t,X]]\). It becomes a unit over the
generic point because the reduced-base target is a finite domain
over the source. Hence the relative differentials vanish there.
Indeed the monomial basis gives algebra generators and the differential
identities for formal series follow by continuity, since the finite
module of relative differentials is complete. After extending to \(K\)
we get \(K^q\) modulo \(\mathfrak m_B\). Lift these idempotents over
the nilpotent ideal. Each component is free of rank one over \(B_K\)
and its unit generates, so the geometric generic algebra is \(B_K^q\).

The stacked matrices have maximum rank \(qg_s(B)\) on that product,
by independence on the components. No larger minor can be nonzero
on the special fibre. In a free basis over \(k[[t,S]]\) each such
minor is a polynomial in the coordinates of the functionals and
vanishes identically over \(K\), hence also after specialisation.
Maximal ranks over algebraically closed fields are unchanged by further
field extension by the same polynomial test. This proves the formula.
Over an infinite field a nonzero minor polynomial has a rational
nonzero value. ∎

**Why the field matters.** Over \(\mathbb F_2\) take \(B\) with basis
\(1,x,y,z,a,b\) and only the products \(x^2=a,\ y^2=b,\ z^2=a+b\)
nonzero among radical basis elements. The middle matrix is
\(\operatorname{diag}(u,v,u+v)\) for \(u=\lambda(a),v=\lambda(b)\).
Its maximum ranks are 2 rationally and 3 geometrically, so the maximum
slice ranks are 4 and 5. For \(A=B[\epsilon]/(\epsilon^2)\) the
geometric maximum is 10. The rational maximum is **9**, strictly
between 8 and 10. In fact for slice matrices \(P,Q\) on \(B\),
\[
 \operatorname{rank}\begin{pmatrix}P&Q\\Q&0\end{pmatrix}
 =2\operatorname{rank}Q+\operatorname{rank}(P|_{\ker Q\times\ker Q})
\]
by eliminating a nonsingular complement of \(\ker Q\). If \(Q\)
has rank at most two this gives at most eight. Otherwise \(Q\) has
rank four and its radical lies in the maximal ideal with just one
direction outside the socle. The last contribution is at most one,
attained by detecting the square of this direction. The finite checker
below also enumerates all \(64+4096\) functionals.

## The square-zero coordinates detected by twists

Work in characteristic two. Let \(A\) be a finite local algebra with
residue field \(k\) and a grading by \(G=\mathbb F_2^d\), with a unit
\(v_g\) of residue 1 in every degree. Put \(B=A_0\),
\(\mathfrak n=\mathfrak m_B\), and \(\mathfrak m=\mathfrak m_A\).
For a basis \(g_i\) take \(v_i=v_{g_i}\). Multiplication by a unit
identifies \(B\) with the corresponding component, so
\[
 A=B[V_1,\ldots,V_d]/(V_i^2-v_i^2:1\le i\le d).
\]
Indeed the squarefree monomials form a basis on both sides. This is
a relative 2-basis. For background compare the Harper–Yuan theorem
in [del Buey de Andrés, Sulca and Villamayor, Theorem 2.4](https://arxiv.org/pdf/2211.09125)
for differentiably simple Noetherian rings in characteristic \(p\).
Here \(B\) can be nonreduced and far from a field.

Use the derivations \(D_\chi(v_g b)=\chi(g)v_g b\) for
\(\chi\in G^*\), \(b\in B\). Define the two linear maps
\[
 \pi:\mathfrak m/\mathfrak m^2\to k\otimes G,\quad
 \chi(\pi(y))=D_\chi(y)\bmod\mathfrak m,\qquad
 L:k\otimes G\to\mathfrak n/\mathfrak n^2,\quad
 L(g)=v_g^2-1\bmod\mathfrak n^2 .
\]
Changing \(v_g\) by a unit of \(B\) of residue 1 leaves \(L\)
unchanged. Products give additivity on \(G\). Setting \(W_i=V_i-1\)
in the presentation and keeping linear terms gives the exact sequence
\[
 k\otimes G\xrightarrow{L}\mathfrak n/\mathfrak n^2
 \longrightarrow\mathfrak m/\mathfrak m^2
 \xrightarrow{\pi} k\otimes G\longrightarrow0 .
\]
In particular \(e(A)=e(B)+d-\operatorname{rank}L\), where \(e\)
denotes embedding dimension. If \(y^2=0\) then
\(L(\pi(y)^{[2]})=0\) with \([2]\) squaring the coefficients.
Indeed square its expansion in the \(W_i\). All squares land in \(B\)
and only the linear \(W_i\) terms contribute modulo \(\mathfrak n^2\).

If \(y_1,\ldots,y_d\) square to zero and their images by \(\pi\)
are independent, then
\[
 B[Y_1,\ldots,Y_d]/(Y_i^2)\ \simeq\ A,\qquad Y_i\mapsto y_i .
\]
Their reductions generate the fibre by the cotangent test, and
Nakayama over \(B\) and equal free ranks give the assertion. With
only \(j\) independent images one can project the grading onto
\(j\) coordinates on which the images remain independent, obtaining
the same splitting over the invariants of that smaller grading.

## The arithmetic calculation

Let \(D=-N\) be odd squarefree, \(N\equiv7\bmod8\), and let \(K_3\)
be a cubic field of discriminant \(D\) in which 2 splits completely.
Put \(d=\omega(N)-1\), \(P=\operatorname{Cl}(\mathbb Q(\sqrt D))[2^\infty]\),
\(h_2=|P|\) and \(r_4=\dim_{\mathbb F_2} P^2/P^4\).
Let \(A\) be the full ordinary weight-two \(\Gamma_0(N)\) block
modulo 2 for the natural residual representation of the normal
closure. We use only the **even** quadratic characters of conductor
dividing \(N\). Identify their group with \(G^*\) using
\(G=P/P^2\) by genus theory. For \(a\mid N\) with \(a\equiv1\bmod4\)
write \(\chi_a\) for the corresponding additive character.

**Theorem (Class group and twist directions).**
For these fields \(A\) has a \(G\)-grading with units in every
degree, determined by the degrees \(\chi_a(p)\) of the \(T_p\)
for \(p\nmid N\), including 2. With \(B=A_0\) and \(\pi,L\) as above,
\[
 \begin{split}
 \pi\{y\in\mathfrak m:y^2=0\}
   &=\langle \pi(U_p-1):p\mid N\rangle
     =\operatorname{im}(P[2]\to P/P^2)=\ker L,\\
 \operatorname{rank}L&=r_4,\qquad e(B)=e(A)-d+r_4.
 \end{split}
\]
In particular exactly \(d-r_4\) independent twist directions can
be realised by square-zero elements. They can all be split off as
dual-number tensor factors over the invariants of a suitable
subgroup of the twists. This maximality concerns the directions
detected by these twists. It places no restriction on unrelated
derivations.

If \(M\) is the multiplicity at the corresponding full ideal on
\(J_1(N)\), then
\[
 t(A)=t(B)=2M-1\ge3,\qquad
 \dim A\ \ge\ 2h_2+2^d(2M-2),\qquad
 \delta(A)=(2^d-1)(2M-2)+2^d\delta(B).
\]
Here the deficit is geometric. The same formula holds over
\(\mathbb F_2\) if \(B\) attains its geometric maximum there.

*Proof.* **From one adjoint to all even twists.** We specify the
changes needed in the [two-prime proof](HECKE_SLICE_PROFILES.md#completeness-for-a-two-prime-family).
The theta construction, trace descent, finite flat argument and
ordinary identity use only the discriminant, splitting at 2 and
squarefreeness at the odd primes. In particular the good operators
including \(T_2\) generate \(A\), the residue-symbol corollary
applies, and all \(U_p^2=1\) for \(p\mid N\). No class number or unit
hypothesis enters these arguments. The ordinary multiplicity results
of [Wiese, Situation 1.1(II), Corollaries 4.2 and 4.4](https://arxiv.org/pdf/math/0612318)
apply to the same weight-one theta reduction and scalar Frobenius.

Let \(C\) be the 2-part of the effective diamonds
\((\mathbb Z/N)^\times/\{\pm1\}\). At least one prime of \(N\)
is 3 modulo 4. Its own 2-part has order two, so quotienting by the
diagonal sign eliminates one cyclic factor and \(C/2C\) has dimension
\(d\). Freeness of the action on the curve follows exactly as before
by testing involutions. The auxiliary prime congruent to 1 modulo
\(N\) with trace 1 exists for the same cyclotomic intersection
reason. The logarithmic differentials \(V\) on the special fibre
again have \(\dim V=|C|\dim V^C\). Here cyclicity of \(C\) is
unnecessary. The dual module has \(\dim V^C\) generators over the
local group algebra by coinvariants and Nakayama. The free cover
has the same dimension, hence is an isomorphism, and the dual of the
regular representation is regular. This works over the residue
extension used for the cusps, and freeness descends by the same
dimension test.

The residue calculation, localisation, coefficient duality and norm
argument in that proof now give a free upstairs Hecke factor \(R\)
over \(\mathbb F_2[C]\), with \(A=R/JR\) for the augmentation ideal
\(J\), and type equal to that of \(R\). In particular \(t(A)=2M-1\).
The full local algebra upstairs is generated integrally by diamonds
and good operators as before. Indeed modulo the augmentation ideal
and 2 this follows from good generation downstairs. Every full
residual system over the same good system and residual diamonds is
downstairs by the norm argument, hence unique since the level
operators there have residue 1. Nakayama gives the integral equality.
Thus the Petersson adjoint gives the involution \(\iota\) there and
after reduction.

Inversion on \(C\) acts trivially on \(J/J^2=C/2C\), identified
by \(c\mapsto c-1\). Freeness gives
\[
 JR/J^2R=A\otimes_{\mathbb F_2}J/J^2.
\]
As \(\iota\) fixes \(A\), it fixes this module pointwise. Consequently
\(y\mapsto\iota(\tilde y)-\tilde y\bmod J^2R\) is a well-defined
derivation of \(A\) into this module. Applying any even character
\(\chi_a\) gives a derivation with \(D_a(T_p)=\chi_a(p)T_p\) at
every good prime. Their commutators and \(D_a^2-D_a\) vanish on
these generators. Hence the simultaneous eigenspaces give the
claimed grading. The quadratic extensions belonging to the even
characters are real, and their compositum meets the normal closure
only in \(\mathbb Q\) since the unique quadratic subfield is imaginary.
Chebotarev gives a prime with trace 1 in each degree. This includes
the case \(d=0\) with the trivial grading.

**The obstruction from class groups.** Use the [dihedral quotient](HECKE_SLICE_PROFILES.md#comparison-with-deformation-results)
described in the earlier note (the proposition following the comparison
with deformation results). To specify its inputs here, the theta
characters in that proof all have order divisible by three, so
[Conrey and Iwaniec, §2](https://arxiv.org/pdf/math/0111012) applies at
our odd fundamental discriminant, including the principal theta series.
The coefficient lattice assertion follows by taking the full dual
of the integral Hecke ring under \(a_1\) as in the two-prime proof.
For genus theory use [Stevenhagen, Theorems 2.1 and 3.1, equations (15)–(16)](https://arxiv.org/pdf/1806.06250).
The narrow and ordinary class groups coincide in the imaginary case.
The prime discriminants \(p^*=(-1)^{(p-1)/2}p\) generate the genus
characters with the one relation given by their product \(D\).
Each class modulo this relation has a unique positive representative
since \(D<0\). These are precisely our even characters.

After extension to \(\mathbb F_4\), the quotient described there is
\[
 A_{\mathbb F_4}\twoheadrightarrow
 H=\mathbb F_4[P][Y]/((Y-c)(Y-c^{-1})),
\]
where \(c\) is the class in \(P\) of one prime above 2, written as a
group element. Indeed the cubic character is trivial there. The map
is graded for the cosets of \(P^2\), giving \(Y\) the degree of \(c\).
This follows on the good operators from the genus character formula
and suffices by generation. In particular \(U_p\) maps to the class
of the ramified prime over \(p\), since that class has order dividing
two. Evaluation at \(Y=c\) is a further graded surjection onto
\(\mathbb F_4[P]\). Thus \(\pi(U_p-1)\) equals this ramified class
modulo \(P^2\). The ramified classes generate \(P[2]\) by genus theory.
Equivalently, relative to the signed discriminants the column of
\(U_p-1\) is column \(p\) of the Rédei matrix. Off the diagonal the
entries are the nonsquare bits of \(l^*\) modulo \(p\), and each
column sums to zero. This uses the quotient for the degree **modulo
the maximal ideal** and makes no homogeneity assumption on \(U_p\)
at a ramified character.

The map to the group algebra surjects in degree zero onto
\(\mathbb F_4[P^2]\). In its cotangent space the image of \(L(g)\)
is \([\tilde g^2]-1\) for any representative \(\tilde g\in P\).
Indeed a change of homogeneous unit of residue 1 makes no linear
difference after squaring. For a finite abelian 2-group \(Q\) the
cotangent space of its group algebra is the scalar extension of
\(Q/Q^2\), by presenting each cyclic factor of order \(2^i\) with
variable \([q]-1\) truncated at \(2^i\). Thus the composite is just
the squaring map \(P/P^2\to P^2/P^4\), of rank \(r_4\). Its kernel
is the image of \(P[2]\), since \(g^2=h^4\) gives \((gh^{-2})^2=1\).
We already have square-zero lifts of this kernel from the level
operators. The exact sequence above proves all the claims on \(L\),
\(\pi\) and splitting.

Finally \(B_{\mathbb F_4}\) surjects onto \(H_0\), which is free of
rank two over \(\mathbb F_4[P^2]\) on \(1,Y/c\), with one monic
quadratic equation. Its length is \(2h_2/2^d\), and its type is one
by the complete intersection presentation. The image of the socle
of \(B\) has dimension at most one there. Hence the kernel has
length at least \(t(B)-1\). Apply the lengths theorem to \(A/B\),
whose fibre is a tensor product of \(d\) dual-number algebras.
This gives the dimension bound and deficit formula. ∎

## A complete presentation with more level primes

**Theorem (Complete blocks with elementary quadratic 2-class group).**
In the arithmetic setting above assume \(r_4=0\), the class number
of \(K_3\) is odd, and a fundamental unit of norm \(-1\) has three
distinct residues modulo 8 at the places over 2. Choose \(d\) level
primes whose Rédei columns are independent and put \(u_i=U_{p_i}-1\).
Then
\[
 A\simeq
 \frac{\mathbb F_2[u_1,\ldots,u_d]}{(u_1^2,\ldots,u_d^2)}
 \otimes_{\mathbb F_2}
 \frac{\mathbb F_2[x,b,h]}{(x,b,h)^2}.
\]
The three last variables can be taken in \(B\). The Hilbert series is
\((1+z)^d(1+3z)\), the dimension is \(4\cdot2^d\), the type is 3,
and \(M=2\). Over every field extension the maximum slice rank is
\(2^{d+1}\) and the deficit is \(2(2^d-1)\).

*Proof.* The splitting already proved identifies \(B\) with
\(A/(u_1,\ldots,u_d)\). We need only the quadratic relations on this
quotient. Write the level primes as \(p_1,\ldots,p_{d+1}\), with the
chosen ones first. In the notation of the [cotangent calculation](HECKE_SLICE_PROFILES.md#ordinary-descent-at-2),
\(X\) has basis \((-1,\eta,p_1,\ldots,p_{d+1})\) by odd class number.
The formal row space \(Y=(X/\langle D\rangle)^*\) has dimension \(d+2\).
Inside \(Y\) put
\[
 h=(1,0,([p_i\equiv3\bmod4])_i),\quad b=(0,1,0,\ldots,0),
 \quad z_0=(0,0,([p_i\equiv3,5\bmod8])_i).
\]
Here brackets denote indicator bits. The condition \(D\equiv1\bmod8\)
puts these rows in \(Y\). Both \(h,b\) kill all positive discriminantal
divisors. On these divisors the rows of the \(u_i\) restrict to the
independent genus columns. Indeed the residue symbol of a rational
divisor at the ramified prime over \(p\) is computed directly when
\(p\) does not divide it, and otherwise by replacing it modulo squares
by its complementary signed divisor using \(D\). Thus \(h,b\) and
the \(d\) chosen rows form a basis, before assuming anything about
the dimension of the actual cotangent space.

Put \(x=T_2-1+z_0\) in first order. Number the three places by the
values \(5,3,1\) of \(\eta\) modulo 8, forced up to order by its norm.
The inertia and Frobenius rows are \((h,h+b,h)\) and
\((z_0+b,z_0+b,z_0)\). The same two by two matrix product as at two
primes gives \(h^2,x^2+b^2,hx,hb,bx,hx+b^2\). These span all six
products of \(x,b,h\). In the quotient by the \(u_i\) the images of \(x,b,h\)
generate the cotangent space, so its radical \(\mathfrak n\) satisfies
\(\mathfrak n^2=\mathfrak n^3\), hence \(\mathfrak n^2=0\).
The type bound \(t(B)=2M-1\ge3\) forces \(\dim\mathfrak n=3\).
Transport the three classes back along \(B\simeq A/(u_i)\).
This gives actual invariant generators. One must take this step when
\(d>1\), since cubic terms in the full block can survive.

The Hilbert series follows by tensor product. The second factor has
maximum slice rank two over the ground field, so the lengths theorem
gives the claimed ranks. ∎

The lower bound \(2h_2+2^d(2M-2)\) is sharp here. More generally
\(\dim A=4\cdot2^d\) alone forces the same abstract presentation in
the negative-discriminant setting. Indeed the bound forces \(h_2=2^d\)
and \(M=2\). Then \(B\) has length four and type three, so its
radical is its socle and the splitting applies. This converse is a
structural characterisation. The forward theorem predicts the length
without using it as input.

## Examples from fields alone

The [checker](hecke-slice-profiles/replay/check_genus_splitting.py)
uses PARI/GP 2.15.4 and Python 3.12. It certifies the two class group
calculations, checks the field discriminant and splitting, reads the
norm-normalised unit locally and computes the signed Rédei matrix.
These examples illustrate the theorem. No new modular symbols or
independent blind tests enter this table.

| \(N\) | Polynomial for \(K_3\) | \(d\) | Predicted Hilbert function | Dimension | Maximum rank | Deficit |
|---:|---|---:|---|---:|---:|---:|
| 431 | \(X^3-X-8\) | 0 | \(1,3\) | 4 | 2 | 0 |
| 6167 | \(X^3-X^2-14X-32\) | 1 | \(1,4,3\) | 8 | 4 | 2 |
| 3471 | \(X^3-X^2+6X-24\) | 2 | \(1,5,7,3\) | 16 | 8 | 6 |
| 41615 | \(X^3-X^2+20X-160\) | 3 | \(1,6,12,10,3\) | 32 | 16 | 14 |
| 361335 | \(X^3+27X-692\) | 4 | \(1,7,18,22,13,3\) | 64 | 32 | 30 |

For example \(361335=3\cdot5\cdot13\cdot17\cdot109\).
Its quadratic class group has invariant factors \(54,2,2,2\)
in descending order. One can take the first four primes since
the Rédei matrix has rank four and the sole column relation is their
total sum over all five primes. Existence for arbitrarily many prime
factors is a separate arithmetic question.

At 5447, 7223, 13823 and 14351 the same checker finds \(d=r_4=1\).
Here no square-zero element has nonzero image under the twist
derivative at the residue field. The invariant subalgebra has the
same embedding dimension as the full algebra. The [measured even
parts](HECKE_SLICE_PROFILES.md#the-deficit-of-the-even-part)
at 7223, 13823 and 14351 have an extra deficit. The obstruction
explains why the square-zero splitting proof cannot decide it.
The 4-rank alone cannot force an extra deficit. At 5447 the
[16-dimensional presentation](HECKE_SLICE_PROFILES.md#full-reconstruction-at-5447)
gives a comparison. The functional extracting \(w^5\) has rank at
least 12. On the span of \(1,w,\ldots,w^5\) it gives the reverse
identity, and on \(a,aw\), \(b,bw\), \(E,Ew\) three further
orthogonal hyperbolic pairs by the displayed relations there.
The free extension bound gives at most \(16-2(3-1)=12\). Hence
there is no extra loss there. This comparison uses the presentation
verified at 5447, separately from the field-only checks.

From the repository root run

```sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_genus_splitting.py
```

## The unit patterns and the tensor bound

**Proposition (Unit patterns at fixed dyadic class).**
The pair \((P,c)\) does not determine the sorted residues of a norm
\(-1\) fundamental unit modulo 8, even with odd cubic class number
and \(c\) generating \(C_{16}\). In this last case all three patterns
compatible with odd cubic class number occur.

The product is seven. If two residues agree the remaining one
is seven. For three distinct residues the only possibility is
\(1,3,5\). In the cases \(3,3,7\) and \(7,7,7\), \(-\eta\) is a
positive nonsquare at the level of global units and is \(1\bmod4\)
at every dyadic place. Its quadratic extension is unramified at
all finite places and split at the real place. Class field theory
forces even cubic class number. The [exact field examples](hecke-slice-profiles/replay/check_residue_patterns.py)
and [Volume I, paper 1, §3.3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/local-equations.tex)
give all five patterns with trivial \(P\). The three examples
2631, 3095, 12599 have cubic class number one and a generator
in \(C_{16}\), with residues \(135,557,117\) respectively.

For the type-three tensor product \(E_j\otimes B\) the short
proof of Proposition I.3.5.2 needs only the space
\(E_j\otimes\operatorname{soc}B\). It has dimension \(3\cdot 2^j\)
and a slice imposes at most \(2^j\) equations there. This gives
rank at most \(\dim A-2^{j+1}\) after every field extension.
In the elementary case the quotient onto \(E_{d+1}\) attains it.
Thus 3471 has length 16, maximum eight and deficit six by the
[genus checker](hecke-slice-profiles/replay/check_genus_splitting.py)
and the arithmetic presentation. The decoded survey is a separate
comparison.

## Questions the reduction isolates

1. **Multiplicity.** [Kilford and Wiese, Question 1.9](https://arxiv.org/pdf/math/0612317)
   asks about multiplicity two at **prime** level, prime weight and
   scalar Frobenius for an irreducible representation. At \(d=0\)
   the theorem proves this for the stated characteristic-two fields,
   including 431. At composite levels it proves the analogous assertion
   for the family above. In general \(M=(1+t(B))/2\), so bounding the
   type of just the invariant algebra suffices. For example
   \(\dim A<2h_2+4\cdot2^d\) already forces \(M=2\).
2. **Cotangent spaces.** The embedding-dimension conjecture in the
   earlier note is equivalent here to
   \(e(B)=1+\dim\operatorname{Sel}_2(K_3)+r_4\). The extra \(r_4\)
   coordinates in \(B\) have a prescribed source, squares of units
   of independent degrees. A route to the remaining lower bound is
   to construct deformations of \(B\) modulo those square classes.
3. **Additional loss of rank.** For the geometric maximum all loss
   beyond \((2^d-1)(t-1)\) comes from \(B\), multiplied by \(2^d\).
   The [second socle criterion](HECKE_SLICE_PROFILES.md#the-second-socle)
   now compares \(\dim(\Sigma_2(B)/\Sigma(B))\) directly with
   \(e(A)-d+r_4\). A strict excess forces extra loss. The unanswered
   arithmetic problem is to compute that second socle from the fields.
   For a rational maximum one must also test whether a maximal minor
   is nonzero at a rational functional.
4. **Higher powers.** For \(j\ge1\) set
   \(V_j=\pi\{y\in\mathfrak m:y^{2^j}=0\}\).
   The group-algebra quotient proves
   \(V_j\subseteq\operatorname{im}(P[2^j]\to P/P^2)\).
   Indeed in the truncated polynomial presentation the linear terms
   in variables of truncation order greater than \(2^j\) cannot be
   cancelled in a \(2^j\)-th power. Equality holds for \(j=1\).
   Equality already fails for \(j=2\) at 5447. There \(P=C_4\),
   and the twist signs at \(2,3,5,11\) are \(-,+,-,-\).
   In the presentation just used only \(w=T_3T_{11}-1\) among
   \(w,a,b,E\) has nonzero image under \(\pi\).
   We have \(w^4\ne0\), \(w^6=0\) and \(a^4=b^4=E^4=0\),
   so fourth powers of elements of \(\mathfrak m^2\) vanish.
   Every \(y\) with \(\pi(y)=1\) satisfies \(y^4=w^4\).
   Thus \(V_2=0\) whereas \(V_3=G\). Predicting this delay requires
   arithmetic beyond the exponent of the quadratic class group.
   The [higher-power theorem](HECKE_ONE_CYCLIC_FACTOR.md) reduces
   this question to the square of a kernel for a family of 4-rank
   one. At 38519 the exponent is 32 and the first vanishing power
   of two for the twist direction is 64.
5. **Beyond complete intersections.** The quotient-length lower bound
   holds for every Gorenstein fibre. The upper bound used a deformation
   over the given base to a product of copies of that base. Does the
   same length identity hold for a free extension with a Gorenstein
   fibre that admits no such deformation? This asks for a test on
   a finite algebra, independently of any modular interpretation.

These are internal proofs and examples. The literature comparisons
specify the results used and do not establish priority. No formal
verification or independent review is claimed.
