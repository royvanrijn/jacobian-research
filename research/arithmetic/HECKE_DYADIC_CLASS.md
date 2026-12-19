# The position of the dyadic class in the quadratic class group

[Paper, §§11–12](../../unpublished/hecke-blocks/main.tex) · [PDF](../../unpublished/hecke-blocks/hecke-blocks.pdf) · [Field and theta certificate](hecke-slice-profiles/replay/check_index_two_14351.py) · [Stored table comparison](hecke-slice-profiles/replay/check_index_two_tables.py)

Write \(P\) for the 2-primary part of the imaginary quadratic class
group and \(c\) for the projection of the class of a prime above 2.
In the weight-two cubic setting let \(C\) denote the algebra generated
by good odd traces and \(A=C[T_2]\) the full ordinary block over
\(k=\mathbb F_2\). The dihedral quotient contributes \(|P|\) to
\(C\) and \(2|P|\) to \(A\). The position of \(c\) matters for
everything beyond these contributions.

## Arbitrary complementary factors

**Theorem (Arbitrary complementary factors).**

Take a cubic field of
negative odd squarefree discriminant \(-N\) split at 2, of odd class
number and with a norm \(-1\) fundamental unit having residues
\(1,7,1\) in the chosen order. Suppose \(P=\langle c\rangle\times Q\)
with \(m=|c|\ge4\). Require a subset of the level primes whose
quadratic classes multiply to \(c^{m/2}\) and at an odd number of
whose ramified cubic places the unit is nonsquare. The group \(Q\)
may have any cyclic elementary divisors \(n_i\). Then
\[
  \dim C=|P|+8|Q|,\qquad \dim A=2|P|+8|Q|,\qquad t(A)=3 .
\]
The finite linear system of [§10](HECKE_TWO_CYCLIC_FACTORS.md)
extends by one prescribed trace per complementary generator and
determines both presentations. The [refined finite-flat ordinary
comparison](HECKE_DEFORMATION_COMPARISON.md) is an integral
isomorphism for this family, including the two-factor case.

The proof is in Theorem 11.1. In the notation of §10 the kernel
\(J\) in \(C\) is stable under \(T_2\). Its cube vanishes. Its two
layers have bases \(h,j\) and \(hj,j^2\) over
\(L=k[X,Y_i]/(X^2,Y_i^{n_i})\). Here \(X=1+1/\operatorname{tr}(FR)\),
and \(1+Y_i\) is the trace at an inert cubic prime giving the
chosen generator of the corresponding cyclic factor of \(Q\).
Thus the coefficient algebra for the layers has length \(2|Q|\).

The proof uses the upper bound also on deep finite quotients of
the refined deformation ring modulo 2. Products of level involutions
aligned with a basis of \(P[2]\) act freely on \(A\) and on the
dihedral quotient separately. Splitting over their group algebra
gives freeness of \(J\). The first sign shift identifies the two
layers. For each of the remaining factors of order at least four,
pass to invariants and test freeness for the half-power of its
squared trace parameter. Reducing modulo the other parameters gives
full Jordan blocks. Lifting a basis and comparing dimensions extends
freeness one variable at a time. The type bound forces rank two.
This proves equality in the deformation bound. The proof does not
assume that freeness passes to arbitrary ideals.

## Index two in a cyclic group

**Theorem (A length criterion at index two).**
Keep the negative odd squarefree discriminant, splitting of 2 and
odd cubic class number. Suppose \(P=C_m,\ m\ge8,\ |c|=m/2\),
and a norm \(-1\) fundamental unit has residues \(1,7,1\) or
\(5,7,5\). Require a level prime with nontrivial ramified class
and nonsquare residue of this unit at the ramified cubic place.
For a good odd prime \(\ell\) inert in the cubic field whose
projected class generates \(P\), set \(Y=T_\ell+1\).
The odd kernel \(J\) is stable under \(T_2\), with cube zero.
Write \(r=\dim Y^3J^2\). Then
\[
 r\in\{1,2\},\quad
 \dim C=m+8+4r,\quad \dim A=2m+8+4r,\quad t(A)=3 .
\]
For \(r=2\) the refined integral comparison is an isomorphism.

The proof is in [Theorem 12.1](../../unpublished/hecke-blocks/main.tex).
Use \(F\) or \(F(I+H)\) to make the first-order Frobenius scalar.
The dyadic trace has order four in \(Y\). The ordered equations
bound \(Y^8J\) by \(\mathfrak m_C^2J^3\). The sign square is
\(Y^m\) and \(m\ge8\) now forces \(J^3=0\). Splitting over the sign
algebra makes \(J\) free over it. Its shift identifies the layers.
The socle bound forces two Jordan blocks on \(J^2\). Interleaving
the invariant chains for \(Y^2\) with their \(Y\)-multiples gives
length two or four for each chain. The number of length-four chains
is \(r\).

The integral trace excludes rank zero. In fact
\[
             Y^{m+3}=Y^3j^2\ne0,\qquad
             r=2\ \Longleftrightarrow\ Y^3hj\ne0 .
\]
Thus the full length is \(2m+12\) or \(2m+16\). The Fricke cancellation below rules
out the smaller length. Both 14351 and 345991 have \(r=2\).

### Why the first product survives

Lift the free sign basis from Theorem 1.1 over the integral
group ring. Nakayama gives surjectivity and the two free
\(\mathbb Z_2\)-modules have equal rank. Hence the quotient
\(\Lambda=\mathcal T/(U_p-1)\) has no 2-torsion. Write \(u=U_p+1\)
modulo 2. Since the dihedral quotient is free over the same sign
ring, the sign sequence splits and \(J\cap uA=uJ=J^2\).
Consequently the image of \(J\) in \(\Lambda/2\) is \(M=J/J^2\).
For its inverse image \(I\) and \(\mathfrak a=(I,Y)\) in \(\Lambda\),
\[
 I^2+Y^4 I\subset 2\Lambda,\qquad
 \Lambda/\mathfrak a=\mathbb F_2[T_2]/(T_2+1)^2 .
\]
The last statement uses the free ordinary dihedral quotient at \(Y=0\),
where the sign is already trivial and Frobenius at 2 is the identity.

With integral matrices \(H=(h,k;j,-2-h)\) and \(F'=(a,l;g,d)\)
in row order, the ordered ordinary identity gives
\(F'H=\lambda H\) for \(\lambda=\pm\alpha^{-1}\), since
\((1+H)H=-H\). Taking the trace gives
\[
 2(d-\lambda)=(a-d)h+lj+gk\equiv Y^4(h+j)\pmod{2\mathfrak a}.
\]
Indeed \(k\in YI+2\Lambda\), and \(a-d,l,g\) are each \(Y^4\)
modulo \(Y^5\Lambda+YI+2\Lambda\). The error terms times \(I\)
land in \(2\mathfrak a\). After division the left side gives
\(1+T_2^{-1}\ne0\) in the dual numbers. If \(Y^3(h+j)=0\) in
\(M\), the right side belongs to \(2\mathfrak a\), a contradiction.

Also \(Y^3j\ne0\) in \(M\), since otherwise \(Y^3\) kills both
generators of \(J^2\), contradicting the sign isomorphism
\(M\to J^2\). The two surviving elements map to \(Y^3j^2\) and
\(Y^3(j^2+hj)\) in some order. This proves the equivalence above.
Squaring the sign row identifies the first product with \(Y^{m+3}\).

## Separating the two products

**Proposition (A scalar twist detecting the mixed product).**
Under the index-two hypotheses above put \(k=\mathbb F_2\),
\(L=Y^3j^2,\ W=Y^3hj\). The target is \(W\bmod kL\) in
\(Y^3J^2/kL\). Both products are in the same kernel layer.
The genus grading also gives each the same parity pattern,
since \(hj,j^2\) are invariant and \(Y^3=Y^2+(1+Y)Y^2\).
In the radical filtration \(L\) has order \(m+3\), whereas
a nonzero \(W\) has order \(5+\epsilon\) by the Hilbert
calculation below. Thus \(W\ne0\) suffices.

Put \(S=k[z]/z^4,\ E=S[\delta]/\delta^2\) and truncate the
dihedral trace model to \(S\) using \(Y\mapsto z\). Write
\(a_n(z)\) for its ideal sums. On the polynomial ring in the good
odd prime operators let \(\mathcal I\) be the ideal of relations
in \(C\). For the additive character \(\xi\) of \(\mathbb Q(i)\)
set
\[
  \Phi(X_v)=(1+\delta\xi(v))a_v(z),\qquad
  \xi(v)=(v-1)/2\bmod 2 .
\]
Then \(\Phi(\mathcal I)=(\delta z^{2r})\). Thus the coefficient
\([\delta z^2]\) alone tests descent. If it vanishes on the
relations, the descended map gives
\[
  \lambda(jx)=[\delta z^3]\Phi(x)\quad(x\in J),\qquad
  (\lambda(L),\lambda(W))=(0,1).
\]

**Proof.** The detailed proof is in [§12.4](../../unpublished/hecke-blocks/main.tex).
Modulo \(\delta\) the trace is dihedral. Modulo \(z^2\) the
cotangent class of \(-1\) and the genus grading give the map
on \(C\). For \(r=1\) a relation expressing \(Y^2h\) in
\(J^2\) maps to \(\delta z^2\), since the scalar twist reads
\(h=\delta,j=0\). The simultaneous trace lifts of \(Y,h,j\)
generate \(E\) on the twisted side. For \(r=2\) use the refined
integral comparison. The scalar twist of the truncated induction
has scalar unramified part of square one at 2. Its ramified part
has a finite flat model with components \(x^2=(-1)^i\),
\(i=0,1\), and product \((i,x)(j,y)=(i+j,(-1)^{ij}xy)\)
using binary addition. The ordinary equations hold since
\(\delta^2=0\). Thus the twist descends. Multiplication by
\(j\) identifies \(J/J^2\) with \(J^2\) by the generators and
equal lengths. This gives the stated functional.

Equivalently, one asks for a weight-two cusp form in the block
with odd coefficients \(\xi(n)[z^2]a_n(z)\). The good indices
suffice by the Hecke recursions and the perfect pairing. When
\(r=2\) the unramified twist on level coinvariants gives the
other odd indices as well. This prescription does not involve
\(T_2\). Weight four always realises it. With \(a=\Theta_0\)
the principal norm theta series, \(f\) the integral weight-one
lift from the class order, and \(\partial=q\,d/dq\), use
\[
 B=(a\partial f-f\partial a-a^3 f+f^4)/2 .
\]
The even part of \(\bar f\) is \(\bar f^4\) by the vanishing
weight-one trace at 2, giving integrality. At odd indices the
numerator agrees with \(\partial f-f\) modulo 4. Section 12.4
proves both assertions and reduces verification of a proposed
weight-two lift to [Stein, Theorem 9.18](https://wstein.org/books/modform/modform/newforms.html)
in weight eight. Section 12.7 proves descent to weight two under
the field hypotheses. In particular a finite-flat deformation in the
larger ring by itself does not prove that the prescription is
modular in weight two.

### What relative reciprocity reads

With \(\rho_z\) held fixed, the coefficient of \(\delta\) in
\((1+\delta\xi(g))\rho_z(g)\rho_z(g)^{-1}\) is \(\xi(g)I\)
even after restriction. The projection of §10 kills scalars.
Equivalently the pullback of \([-1]\) from the base goes to zero
under the norm-kernel projection for a cubic extension. The
positive powers of \(z\) in the relative cocycle have zero
coefficient. The mixed trace coefficient comes from the trace
of the base representation. Furthermore the cyclic extensions
of degrees four and eight cut out by these class groups have
dyadic residue degrees two and four respectively. They fail the
complete splitting assumption in Theorem 10.5. Restricting this
cocycle and pairing its projection therefore leaves the weight
lowering problem untouched.

### The two separating columns

In both examples \(D_1=L,\ D_2=L+W\) for the ordered operators
listed below. The row of \(T_b\), for \(b=7,3\) respectively,
is \(j\). It kills rational classes and reads a nonsquare on
the unit at the degree-two prime by norm \(-1\) and the simple
residue. The other factor has row \(h+j\) from the degree-three
norm and its trivial genus bit. Its possible dihedral error
in \((Y^4)\) dies since \(Y^7J=0\). Thus the column
\((0,f)\) reads \(0,1\) on \(L,W\), respectively.
Here is the extra residue check with PARI/GP 2.15.4, using the
same norm normalisation as the field checkers.

~~~gp
{
for(i=1,2,
  P=[x^3-x^2-20*x-92,x^3-x^2+46*x-208][i]; b=[7,3][i];
  K=bnfinit(P,1); u=lift(-norm(K.fu[1])*K.fu[1]);
  if(!bnfcertify(K)||nfeltnorm(K,u)!=-1,error("unit"));
  if(polrootsmod(P,b)!=[Mod(1,b)]~||Mod(subst(u,x,1),b)!=1,error("simple"));
  w=select(t->t.f==2,idealprimedec(K,b))[1];
  if(nfmodpr(K,u,w)^((b^2-1)/2)!=-1,error("degree two"));
  print([-K.disc,b,1,-1]))
}
~~~

The outputs are \([14351,7,1,-1]\) and \([345991,3,1,-1]\).
This identifies the rows without measuring either product.
Existence of the separating theta column is a separate input.

### Field-only prediction at 345991

For \(x^3-x^2+46x-208\), \(N=345991=31\cdot11161\),
the [field checker](hecke-slice-profiles/replay/check_residue_patterns.py)
certifies \(h_K=1\), residues \(5,5,7\), quadratic class group
\(C_{312}\), \(m=8\), \(|c|=4\), the sign at 11161 and generator
at 11. The original prediction considered 24, 28 and 32. The
integral trace now leaves 28 or 32. The prediction **32** was
[recorded in this section](https://github.com/royvanrijn/jacobian-research/blob/d546ae437ea37b3b58f6a185c929d8ed2392c88f/research/arithmetic/HECKE_DYADIC_CLASS.md#L84-L93) before the Hecke
calculation. This fixed the claim that \(Y^3hj,Y^3j^2\) are
independent. The operators and witnesses below were chosen afterwards.

## The top layer at 345991

**Theorem (The top layer at 345991).**

For this cubic, set \(Y=T_{11}+1\). Then \(Y^3hj,Y^3j^2\)
are independent. Consequently \(\dim C=24,\ \dim A=32\)
and the refined integral comparison is an isomorphism.

**Proof.** By the index-two criterion \(J^2\) is generated over
\(k[Y]/Y^4\) by \(hj,j^2\). To test its last layer take
\[
 D_1=Y^{11},\qquad D_2=Y^3T_3(T_{37}+T_{11}^5).
\]
The sign gives \(Y^8=(U_{11161}+1+Y^4)^2\in J^2\).
The prime 3 is inert in the quadratic field, so \(T_3\in J\).
The dihedral trace factors through the cubic character and the
projection to \(C_8\). The prime classes above 11 and 37 have
exponents \(\{13,11\}\) and \(\{1,23\}\) in the same \(C_{24}\)
quotient. The move \(13\to1\) preserves the cubic character
and multiplies the projected class \(d\) by the involution \(d^4\).
Thus \(t=\theta(T_{11})=\zeta d+\zeta^2 d^{-1}\) satisfies
\(t^4=d^4\) and \(\theta(T_{37})=d^4t=t^5\).
Both operators therefore belong to \(Y^3J^2\).

The [checker](hecke-slice-profiles/replay/check_index_two_345991.py)
uses the two [masks](hecke-slice-profiles/replay/masks_345991.txt)
in the theta construction of [§12.2](../../unpublished/hecke-blocks/main.tex).
In order of triples \((1,2,0),(5,-6,0),(5,10,-4)\), take one
bit per line of \(\mathbb P^1(\mathbb F_{11161})\), low bit first,
slopes \(0,\ldots,11160,\infty\). Use row \((-4,1)\) and
\((T_{11}-12)\Theta/2\). The [similarity checks](hecke-slice-profiles/replay/check_arithmetic_lower_bound.py)
justify applying \(T_3,T_{11},T_{37}\) directly to the masks.
The [norm count](hecke-slice-profiles/replay/theta_345991.cpp)
then computes the four output expansions simultaneously.
Against the residual eigenform \(f\) the pairs are \((f,0),(0,f)\)
through the Sturm bound 59530. Section 12.1 gives the modularity,
cusp and localisation arguments. This proves independence, and
Theorem 12.1 gives the lengths and comparison.

Run from the root with Python 3.12, PARI/GP 2.15.4 and g++ with OpenMP.

```sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_index_two_345991.py
```

The search filtered sums of line labels using the residual eigenvalues
at 3, 5 and 11. The checker retains both masks. The second alone
suffices because \(Y^{11}\) is nonzero by Theorem 12.1. A change
of the left row from \((-2,1)\) to \((-4,1)\) separated the two
images in the search. A rank drop for a particular choice of forms
would give no upper bound on the layer. The certificate uses neither
modular symbols nor a multiplication table. Its replay is internal.

## Level 14351

**Theorem (Level 14351).**

For \(x^3-x^2-20x-92\), put \(Y=T_3+1\).
Here \(P=C_{16}\) and \(|c|=8\). The odd and full kernels coincide.
Their common cube is zero and each successive layer is free of
rank two over \(k[Y]/Y^4\). Thus \(\dim C=32\) and \(\dim A=48\).
The same refined integral comparison is an isomorphism. The
positive-genus invariant algebra \(B\) has length 24, embedding
dimension four and second socle dimension eight. Both algebras
\(B,A\) have type three and their maximum slice ranks are 20 and
40 over every field extension.

The [one-factor theorem](HECKE_ONE_CYCLIC_FACTOR.md) requires
a generator and unit residues \(1,1,7\). The residues \(5,7,5\)
at 14351 give equal off-diagonal first-order inertia and Frobenius
readings. Changing the Frobenius lift to \(F(I+H)\) removes this
term. The dihedral trace \(c+c^{-1}\) has order four in \(Y\)
because \(c\) is a square with exponent 6 in \(C_{16}\).
The ordered equations give \(Y^4J\subseteq\mathfrak m_CJ^2\).
The sign at 113 gives a square equal to \(Y^{16}\) and forces
the cube to vanish. These bounds give at most eight dimensions
per layer, hence at most 48 in the full block.

The original lower bound uses the two operators
\[
              Y^{19},\qquad Y^3T_7(T_{11}+T_3^2).
\]
They belong to \(Y^3J^2\). The stored table suggested this pair.
Two sums of cuspidal projections of positive quaternary theta series
give images \((f,0),(0,f)\) for the residual eigenform \(f\).
The field and theta checker verifies the lattice conditions and
Hecke substitutions and compares through coefficient 2432.
The second column alone suffices since \(Y^{19}\ne0\) by Theorem 12.1.
Theorem 12.2 gives the cusp calculation and applies Rouse §2 and
Stein Theorem 9.18 for theta transformation and Sturm comparison.
There is no modular-symbol input to this certificate.
Independence gives dimension eight for \(J^2\), and the free
sign action identifies it with \(J/J^2\).

With \(q=Y^2\), \(I=B\cap J\) and \(Z\) the ordinary coordinate
for the changed lift, the second socle is
\(I^2+\langle qh,qj,q^6Z,q^7Z\rangle\). A zero-product
subspace of dimension 14 and a rank-20 restriction give the sharp
rank in \(B\). The free basis \(1,Y\) doubles both certificates.

## Supersingular correction at 14351

**Theorem (Supersingular correction at 14351).**

For \(N=14351\)
let \(A_1\) be the mod 2 Hasse invariant, \(\Sigma\) its simple
zero divisor and \(e\) the projector for the good odd residual
system. For the divided bracket \(B\) above there exist weight-two
cusp forms \(H,G\) in the summand with
\[
                   e\bar B+H^2=A_1^2G .
\]
This gives \(Y^3hj\ne0\bmod \mathbb F_2Y^3j^2\) by the scalar
twist criterion. The proof uses the field hypotheses and the
index-two theorem, independently of the quaternary theta column,
the length and the multiplication table at 14351. The original
weight-one dihedral class series still enter the argument.

**Proof.** See [§12.5 of the manuscript](../../unpublished/hecke-blocks/main.tex)
for the full argument. A weight-four cusp form with zero odd
coefficients is a square. Divide by the fourth power of the
Hasse invariant and take the square root in the function field.
The root has poles of order at most two at the supersingular
points, so multiplying it by \(A_1^2\) gives the weight-two
cusp form. Good odd Hecke operators commute with the corrections.
The question is therefore restriction of squares to \(2\Sigma\).

In the local family \(y^2+txy+y=x^3\) the Hasse coefficient is
\(t\). Write Kodaira–Spencer as \(dt/D(t)\) in the invariant
differential frame. The order-three symmetry gives \(D(t)\) in
the power series ring in \(t^3\). Differentiating the bracket
numerator at zero gives a multiple of 4. In particular
\(a''(0)\) is divisible by 4 since \(a\equiv t\bmod 2\).
The linear term of \(\bar B\) on the doubled divisor is zero.

Write \(K_x=(Da')(x)\) at each supersingular point. The values
admit a global square correction if and only if
\(\sum_x\bar B(x)g(x)^2/K_x^2=0\) for every weight-one test
form \(g\), by residues and Riemann–Roch. Moving the good
operators across the pairing reduces to the prescribed system.
There the weight-one forms are cuspidal. The Hasse and square
copies are disjoint, and \(T_2\) sends the square copy to the
Hasse copy. Because \(T_2J\subset C\), the ideal \(J\) kills
weight one. Thus the dihedral class series exhaust this space
and supply integral lifts. As a module it is dual to
\(\mathbb F_2[Y]/Y^{16}\).

At the lifted zeros of \(a\), sum residues of
\(f\tilde g^2/a\) and \(f^2\tilde g/a\) before dividing by two.
The remaining obstruction is the second elementary symmetric
function of \(r_x=\bar f(x)^2g(x)/K_x\). The common nonzero
factor \(1/K_x\) can be omitted. For a list of sum zero over
\(\mathbb F_4\), vanishing is equivalent to equality modulo 4
of the counts of \(1,\zeta,\zeta^2\), by lifting the nonzero
values to cube roots of unity.

The [supersingular checker](hecke-slice-profiles/replay/check_supersingular_14351.py)
uses only the 1216 orbits of pairs of lines at 113 and 127 under
the projective automorphism group of \(y^2+y=x^3\). It forms
the degree-3 and degree-7 correspondences from integral
quaternions, retaining the weight-one differential multiplier.
On these functions put \(V=\ker T_7\cap\ker Y^{16}\),
\(U=Y^{13}V\). The test forms evaluate in \(V\) since 7 is inert
in the quadratic field. The form reading \([z^2]\) evaluates in
\(U\) since it is obtained by applying \(Y^{13}\) to the reading
of \(Y^{15}\). The dimensions of \(\ker T_7,V,U\) over
\(\mathbb F_4\) are 101, 20 and 3. For all 240 binary basis
pairs \(u,v\) in \(U,V\), the list \(u_x^2v_x\) sums to zero
and its three counts agree modulo 4. The 9600 basis triples give
\(\sum_x u_xv_xv'_x=0\). These identities kill both polarisations
since \(u_x^4=u_x\) and \(U\subset V\). Thus the obstruction
vanishes on the required spaces.

Only after descent do we use the resulting length 48. Restriction
of squares in the localised space to \(2\Sigma\) has kernel of
dimension 16 from the Hasse copy in weight two. The image has
dimension 32 and the corrections form an affine space of
dimension 16.

Run from the root with Python 3.12 and PARI/GP 2.15.4.

~~~sh
(cd research/arithmetic/hecke-slice-profiles/replay && python3 -c 'from check_index_two_14351 import fields; fields()')
python3 research/arithmetic/hecke-slice-profiles/replay/check_supersingular_14351.py
~~~

Both checks passed internally. This uses the arithmetic of level
structures on the supersingular curve. The argument below proves the
required vanishing for the actual test forms at both levels.

## Hilbert series and the kernel filtration

**Corollary (Hilbert series of the two reconstructions).**

Write \([a]=1+z+\cdots+z^{a-1}\). Under the direct-factor
hypotheses above, let \(n_0=m\), let \(B_i^2=Y_i^{n_i}\) be the
level power relations of Theorem 11.1, and take \(\mathfrak l\) the
radical of the layer ring \(L\). With nonpositive powers meaning \(L\),
put \(V_i=\mathfrak l^{i-2}J^2+\sum_b\mathfrak l^{i-n_b}B_b^2\).
Then
\[
 H_A=(1+z)\prod_{i\ge0}[n_i]+2z[2]\prod_{i>0}[n_i]
       +\sum_{i\ge0}(\dim V_i-\dim V_{i+1})z^i ,
\]
where the products run over the chosen cyclic factors only.
At 26855 and 231519 the complementary orders are \(n=4,8\),
respectively. Both power relations are in one summand generated
by \(X^{16}\). Thus the series is
\((1+z)[16][n]+(2z+z^2+z^{16})[2][n]\).

At index two under Theorem 12.1 let \(a=2r\). Set \(\epsilon=1\)
if \(Y^a h\) or \(Y^4j\) survives modulo the \(Y^m\)-chain in \(J^2\)
and zero otherwise. Then
\[
 H_A=(1+z)[m]+z([a]+[4])+z^2[a]+z^m[4]+\epsilon(z-1)z^a[2].
\]
The proof in [§§11–12](../../unpublished/hecke-blocks/main.tex)
counts the words entering \(J^2\) with their original degrees.
In the first case these are the two quadratic generators and
the level powers, so \(V_i=\mathfrak m_A^i\cap J^2\). In the
second case the last two places on the \(hj\)-chain each move
up one degree exactly when \(\epsilon=1\). These are formulas
for the radical filtration, which can differ from the filtration
obtained by giving both generators of \(J^2\) degree two throughout.

## Comparison of the three tables

The following is a finite computation on the named operator tables.
The first checker verifies the field hypotheses separately. The
second checker identifies the quotients by their generators and
dimensions and checks the ordinary equation, products and rank
certificates. Put \(J_A=AJ_C\) for the extension of the odd kernel.
The character defining \(B\) has conductor \(233,601,113\)
respectively.

| Level | Cubic class number | Orders of P and c | Unit residues | \(\dim J_C,\dim J_A\) | \(\dim J_C^2,\dim J_A^2\) | \(\dim J_A^3\) | Rank in \(B\) / type bound |
|---:|---:|---:|---|---:|---:|---:|---:|
| 7223 | 1 | 4, 2 | 5, 5, 7 | 16, 16 | 8, 8 | 4 | 8 / 10 |
| 13823 | 2 | 4, 2 | 3, 3, 7 | 40, 44 | 30, 32 | 24 | 22 / 24 |
| 14351 | 1 | 16, 8 | 5, 5, 7 | 16, 16 | 8, 8 | 0 | 20 / 22 |

At 7223 the numerical agreement with the one-factor length formula
coexists with a nonzero cube. At 13823 the odd kernel is not an
ideal of the full block. In all three tables the [second-socle
certificate](HECKE_SLICE_PROFILES.md) attains the extra deficit of
two. Recovering the first two rows from the fields and predicting
the extra deficit more generally remain open.

Run from the repository root with Python 3.12 and PARI/GP 2.15.4.

```sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_index_two_14351.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_index_two_tables.py
```

Internal proofs and replays only. No independent review or formal verification.

## A square in a cyclic direct factor

**Theorem (A square in a cyclic direct factor).**

Keep the split cubic of negative odd squarefree discriminant,
odd cubic class number and norm \(-1\) unit pattern 117 or 557
from the index-two case. Suppose \(P=\langle d_0\rangle\times Q\)
with \(c=d_0^2\), \(m=|d_0|\ge8\). Write \(Q=\prod_{i>0}\langle
d_i\rangle\) with orders \(n_i\). Choose sets of level primes
representing the half-powers as in §11, with odd nonsquare sum
for \(d_0^{m/2}\). For good inert primes representing these
generators up to inversion write \(Y,Z_i\) for the corresponding
trace shifts. Put \(D=\mathbb F_2[Z_i]/(Z_i^{n_i})\) and
\(V_*=V/(Z_i)V\). Then \(T_2J\subset J\), \(J^3=0\) and the two
layers \(J/J^2,J^2\) are isomorphic over \(D[Y]\), free of rank
\(4+2r\) over \(D\) for \(r=\dim Y^3(J^2)_*\in\{1,2\}\).
The lengths are
\[
  \dim C=|P|+(8+4r)|Q|,\qquad
  \dim A=2|P|+(8+4r)|Q|,\qquad t(A)=3 .
\]
In the fibre \(Y^{m+3}=Y^3j^2\ne0\) and \(r=2\) precisely
when \(Y^3hj\ne0\). Rank two implies the refined integral comparison.

The [proof in §12.6](../../unpublished/hecke-blocks/main.tex) uses
the order-four estimate in the first factor and the sign group
in all factors. The exact sequence splits because the quotient
has a coset basis over the sign algebra. Passing from the
complementary half-powers to the variables proves freeness on
the layers. The socle bound counts chains after killing the
complementary variables, via the top monomial of \(D\).

The point requiring a separate proof is that the integral
trace survives this last operation. Fix only the first sign in
\(\Lambda\). Let \(I\) lift the image of \(J/J^2\) there modulo
2 and \(\mathfrak a=(I,Y,Z_i)\). Then
\[
 2\Lambda\cap\sum_i Z_i I\subset 2\mathfrak a .
\]
Expand in lifts of a free \(D\)-basis. Terms with an overflowing
power lie in \(2I\) because \(Z_i^{n_i}\) vanishes after reduction
and the sign quotient. Ambiguity of the lifts contributes
\(2Z_i\Lambda\). The remaining nonconstant monomials times basis
vectors are independent modulo 2. This keeps \(Y^3(h+j)\)
nonzero in the fibre by the divided trace argument.

For \(x^3-x^2+14x+248\) at \(433223=7\cdot199\cdot311\)
the [field checker](hecke-slice-profiles/replay/check_index_two_complement.py)
certifies class numbers 1 and 432, quadratic invariant factors
216 and 2, the unit pattern 557, generators at 83 and 251, the
square relation above 2, and the two ramified classes at 7 and
311 with the required nonsquare bit at 7. The full length is
56 or 64. The checker also tests the unit at
the degree-two place at 13 and the trivial projected class of
the inert cubic prime 359. Writing \(Y=T_{83}+1,\ Z=T_{251}+1\),
the rows in §12.6 and the identification of the fibre by
multiplication by \(Z\) give
\[
 ZY^3T_{13}^2=ZY^{11}\ne0,\qquad
 \dim A=64\iff ZY^3T_{13}(T_{359}+1+T_{13})\ne0 .
\]
The second product survives by the Fricke cancellation below.

## Arithmetic prediction at 546431

Before a Hecke computation, take \(x^3-x^2-22x-280\) and
\(N=17\cdot32143=546431\). The [field input check](hecke-slice-profiles/replay/check_fricke_546431.py)
gives class numbers 1 and 840, \(P=C_8\), a dyadic class
generating \(P^2\), residues 117 and the required sign at 17.
Set \(Y=T_3+1\). The prediction is
\[
 Y^3T_{31}^2=Y^{11}\ne0,\qquad
 Y^3T_{31}(T_{83}+1+T_{31})\ne0 .
\]
The two products should be independent, the odd and full lengths
24 and 32, and the refined integral map an isomorphism. The
first product follows from the index-two trace bound. For the
second, the proposed cancellation pairs the supersingular
residues by Fricke and transfers their half sum to ordinary
fixed points. The weight-one trace at 2 vanishes on the
truncated class series. No modular symbols, modular-form
coefficients or Hecke tables at this level entered this prediction.

## Fricke cancellation and survival

**Theorem (Survival from the dyadic class).**

Under the hypotheses of Theorem 12.6, including the cyclic case
of Theorem 12.1, the rank is always two. The complementary fibre
has independent classes \(Y^3hj,Y^3j^2\). The lengths are
\[
  \dim C=(m+16)|Q|,\qquad \dim A=(2m+16)|Q|.
\]
The refined integral comparison is an isomorphism. The proof uses
no modular-form computation at the target level.

The [proof of Theorem 12.7](../../unpublished/hecke-blocks/main.tex)
uses the following reduction of the weight-four obstruction.

1. Work modulo squares, precisely the forms with zero odd terms.
   Pass to the odd-degree diamond cover obtained after quotienting
   by the 2-Sylow subgroup. This handles order-three stabilisers
   at 345991. The first derivative vanishes and the remaining
   pairing with weight-one forms is the second elementary symmetric
   function of the residues of \(\bar f^2g/A_1\) on the Hasse divisor.
2. The Fricke involution pairs the supersingular points. The
   obstruction is the square of a half sum. The ordinary fixed
   points supply the entire half sum by residues on the quotient.
   At such a point the Serre–Tate coordinate is inverted, so
   the descended Hasse differential has a simple pole. Its
   Cartier invariance gives residue one.
3. On the fixed points put \(v_g=g/A_1\). Nonstable isogeny kernels
   occur in cancelling pairs. Split ideal kernels act by mutually
   inverse permutations. For a prime representing the dyadic class
   these are Frobenius \(F\) and its inverse. The half sum is the
   dot product of \(Fv_{\bar f}\) with \(v_g\).
4. Split the operator for the chosen generating prime into its two
   orientations by the generalised eigenspaces for the primitive
   cube roots of unity. Each part is isotropic. The two cross
   pairings with \(F^{\pm1}\) are balanced over the class algebra,
   hence symmetric on its cyclic dual. Thus the sum uses
   \((F+F^{-1})v_{\bar f}\), zero because \(c=c^{-1}\) in the
   truncation. For a complementary factor the scalar twist kills
   \(Z_iJ\) as well as \(J^2\), so the coefficient detects
   nonvanishing in the fibre.

The localised correction dimensions at 14351 and 345991 are
16 and 8, with restriction ranks 32 and 24. The 14351
supersingular calculation and the theta columns at both levels
are separate controls. For 433223 this proves the second product
above and full length 64. It proves the
[546431 prediction](https://github.com/royvanrijn/jacobian-research/blob/8fbe53198fe78e87e76c0198d414ca0725a309f8/research/arithmetic/HECKE_DYADIC_CLASS.md#arithmetic-prediction-at-546431)
from the field inputs, including the operator names. There is no
independent Hecke computation in either new example.

### Limits of the comparison

The unramified data for the trace come from the \(C_3\times P\)
quotient over the quadratic field with conjugation by inversion.
Add the scalar character of \(\mathbb Q(i)\) and the conjugate
Kummer extensions of the unit for the local bits. Mark the primes
in the formula and retain the class-number and unit hypotheses.
In the cyclic case the full unramified pro-2 tower over the
normal closure has no additional nonabelian layer. Each
transposition acts by inversion on its 2-class group by norm
to a cubic field of odd class number. The order-three subgroup
acts trivially, so transfer from the quadratic field gives the
same cyclic 2-class group. Every finite 2-group quotient with
cyclic abelianisation is cyclic.

The first relative test with fixed trace lifts is the map on
the conormal module of the odd trace relations into
\(D=(\delta z^2)\), a square-zero ideal of the test ring.
Its first coefficient modulo \(zD\) is the descent test.
This comparison does not establish a derived Hecke action.
