# The position of the dyadic class in the quadratic class group

[Series guide](../../unpublished/hecke-algebras-and-arithmetic-at-2/README.md) · [Volume I, paper 3, §§2–5](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/products.pdf) · [Field and theta certificate](hecke-slice-profiles/replay/check_index_two_14351.py) · [Stored table comparison](hecke-slice-profiles/replay/check_index_two_tables.py)

Write \(P\) for the 2-primary part of the imaginary quadratic class
group and \(c\) for the projection of the class of a prime above 2.
In the weight-two cubic setting let \(C\) denote the algebra generated
by good odd traces and \(A=C[T_2]\) the full ordinary block over
\(k=\mathbb F_2\). The dihedral quotient contributes \(|P|\) to
\(C\) and \(2|P|\) to \(A\). The quotient on which the Frobenius trace
at 2 vanishes controls both kernel layers. See also the
[mixed class at 893751](#a-mixed-dyadic-class-at-893751),
[trivial-group controls](#trivial-dyadic-group-at-5791-and-2351) and
[order-five character](#an-order-five-class-character-at-6527).

See [the odd order theorem](#odd-order-class-characters) for the extension beyond cubic fields.

## Reconstruction in every position

**Theorem (Reconstruction in every position).**
In the split-at-2 cubic setting with negative odd squarefree
discriminant, assume odd cubic class number, norm −1 unit pattern
117 or 557 and \(m=|c|\ge4\). Require a subset of level primes
whose classes multiply to \(c^{m/2}\) and whose ramified unit bits
sum to one. Then the odd kernel \(J\) is stable under \(T_2\),
its cube vanishes and
\[
  J/J^2=Lh\oplus Lj,\qquad J^2=Lhj\oplus Lj^2,\qquad
  L=\mathcal D/(c+c^{-1})\simeq k[P/\langle c^2\rangle].
\]
Here \(\mathcal D=C/J\) has descent by coefficient conjugation
and inversion. The binary group algebra identification uses a
choice of cyclic trace parameters. The lengths are
\[
   \dim C=|P|+8|P|/m,\qquad \dim A=2|P|+8|P|/m .
\]
The type is three and the refined integral comparison is an
isomorphism. The block is determined by a finite linear calculation.

**Proof.** [Corollary I.3.2.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/dihedral.tex)
uses independent generators \(d_i\) of orders \(n_i\) for the
trace shifts \(Y_i\), and separately the parameter
\(X=1+1/\operatorname{tr}(F'R)\) of the cyclic subalgebra for \(c\).
Use \(F'=F\) or \(F(I+H)\) for 117 or 557 respectively. The sign
power for \(c^{m/2}\) gives the square \(X^m\) without making
\(X\) a member of the generating tuple. The ordered equations
bound \(X^2J\) by \(\mathfrak n J^2\), so \(m\ge4\) suffices for
the cube to vanish. The quotient is free over the single sign
by the cosets of this involution. Splitting gives freeness on \(J\)
and the sign shift identifies the two layers.

The [scalar descent proof](#fricke-cancellation-and-survival)
uses \(T_2J\subset C\) and \(c^2=1\) on the quotient.
It gives an \(L\)-linear map \(J/J^2\to L\) sending \(h,j\)
to \(1,0\). Thus in \(ah+bj=0\) one has \(a=0\).
Then \(b\) kills the generators of \(J^2\), hence the first
layer too, so \(b=0\). This proves both bases and meets the
deformation upper bound.

For the presentation let \(\tilde x\) be the reduced polynomial
in the trace parameters for the image of \(X\) in \(\mathcal D\).
The sign powers give \(Y_i^{n_i}\in J^2\), so the trace parameters
split \(C/J^2\to\mathcal D\). In this split extension \(X^2\)
is exactly \(\tilde x^2\), killing the first layer. Thus the
square-zero system works over \(L\oplus J/J^2\).
Prescribe all the \(Y_i\), then read \(X-\tilde x\) on the first
layer. In \(C\) itself use
\(X^2=\tilde x^2+\mu(X-\tilde x,X-\tilde x)\) with layer
multiplication \(\mu\). This restores the missing quadratic term.
The determinant, ordered equations and dimension count are in
the [full proof in Volume I, paper 3, §2.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/dihedral.tex).

## Transfer from marked finite quotients

**Theorem (Transfer from marked finite quotients).**
Within Corollary I.3.2.2 the following two finite comparisons hold.

* Adjoin all square roots with even valuations outside \(2N\) to
  the field cut out by the truncated dihedral model. The marked
  group of [Theorem I.3.2.4](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/dihedral.tex)
  determines the presentations with \(Y_i,h,j,Z\) named. Keep the
  full dihedral trace orientations, the truncated representation,
  the normalising elements, level inertia and Frobenius, chosen
  signs, good traces, dyadic lifts and the unit-character subspace.
  Matching these data identifies the two linear systems, hence the
  presentations by uniqueness.
* Start with the full dihedral model and take two successive such
  Kummer steps. Keep the model, level inertia and the actual local
  map at 2 up to conjugacy. The universal representation modulo 2
  factors through this group, since \(1+M_2(J)\) has elementary
  abelian successive quotients at \(J^2,J^3=0\). Transporting it
  with its refinement preserves finite flatness and both ordered
  equations. Universality gives inverse maps, preserving \(T_2\),
  the odd trace algebra and operators for matched Frobenius elements.

These are sufficient data for the mod-2 block. No integral transfer
or recovery of the whole quotient is claimed.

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
The finite linear system of [the two-factor calculation](HECKE_TWO_CYCLIC_FACTORS.md)
extends by one prescribed trace per complementary generator and
determines both presentations. The [refined finite-flat ordinary
comparison](HECKE_DEFORMATION_COMPARISON.md) is an integral
isomorphism for this family, including the two-factor case.

This is a specialisation of Corollary I.3.2.2. In the notation of Volume I, paper 3, §3 the kernel
\(J\) in \(C\) is stable under \(T_2\). Its cube vanishes. Its two
layers have bases \(h,j\) and \(hj,j^2\) over
\(L=k[X,Y_i]/(X^2,Y_i^{n_i})\). Here \(X=1+1/\operatorname{tr}(FR)\),
and \(1+Y_i\) is the trace at an inert cubic prime giving the
chosen generator of the corresponding cyclic factor of \(Q\).
Thus the coefficient algebra for the layers has length \(2|Q|\).

An alternative argument uses the upper bound also on deep finite quotients of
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

The stronger conclusion and the local bound are in [Corollary I.3.2.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/dihedral.tex).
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

Lift the free sign basis from Theorem 2.1 over the integral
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

**Proof.** Compare [Volume I, paper 1, §2.8](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/fricke.tex) and [Volume I, paper 3, §4.2.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/higher-products.tex).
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
numerator agrees with \(\partial f-f\) modulo 4. Section 2.8
proves both assertions. For an integral candidate \(G_0\) set
\(D_k u=a\partial u-ku\partial a\). Compare \(aD_4 B\) and
\(a^3D_2G_0\) modulo 2. They have trivial character and retain
only the odd coefficients. Apply [Stein, Theorem 9.18](https://wstein.org/books/modform/modform/newforms.html)
in weight eight. Theorem 2.11 proves descent to weight two under
the field hypotheses. In particular a finite-flat deformation in the
larger ring by itself does not prove that the prescription is
modular in weight two.

### What relative reciprocity reads

With \(\rho_z\) held fixed, the coefficient of \(\delta\) in
\((1+\delta\xi(g))\rho_z(g)\rho_z(g)^{-1}\) is \(\xi(g)I\)
even after restriction. The projection of Volume I, paper 3, §3 kills scalars.
Equivalently the pullback of \([-1]\) from the base goes to zero
under the norm-kernel projection for a cubic extension. The
positive powers of \(z\) in the relative cocycle have zero
coefficient. The mixed trace coefficient comes from the trace
of the base representation. Furthermore the cyclic extensions
of degrees four and eight cut out by these class groups have
dyadic residue degrees two and four respectively. They fail the
complete splitting assumption in Theorem 3.2. Restricting this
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

### The two theta controls

The following control is independent of the weight-lowering proof.
The choices of triples and masks are part of the individual checkers.
At 14351 the two operators \(Y^{19},Y^3T_7(T_{11}+T_3^2)\) give
image pairs \((f,0),(0,f)\) on the two masks, with \(f\) the
normalised residual eigenform.

Take \(p=127,\ r=113\). For each triple \((d,a,b)\) in the list
\[
 \begin{gathered}
 (1,2,0),\ (5,6,\pm4),\
 (13,22,-16),\ (13,-18,0),\ (13,\pm10,-4),\\
 (17,-10,\pm32),\ (17,2,24),\ (17,-6,0)
 \end{gathered}
\]
take the lattice with rows
\((4d,0,0,0),(0,4d,0,0),(a,b,2,0),(-b,a,0,2)\) and form
\[
 Q(x)=\frac{x_1^2+x_2^2+p(x_3^2+x_4^2)}{16d}.
\]
Let \(i\) be the least positive square root of \(-1\) modulo
\(r\). For each line \(L\) of \(\mathbb F_r^2\) take the sublattice
cut out by
\[
 (-2,1)
 \begin{pmatrix}
 x_1+i x_2&-p(x_3+i x_4)\\
 x_3-i x_4&x_1-i x_2
 \end{pmatrix} L=0 .
\]
The checker verifies even integral Gram matrices of determinant
\(N^2\) with \(N\) times the inverse even integral. Thus the
1254 theta series \(\Theta\) have weight two, level dividing
\(N\) and trivial character by Rouse §2.

Use \(H_\Theta=(T_3-4)\Theta/2\). Each positive coefficient
is integral by pairing opposite vectors. At every cusp \(T_3\)
acts on the constant by 4. Indeed the four determinant-three
representatives preserve the gcd of the cusp denominator with
squarefree \(N\), hence its cusp class. This classification
follows by choosing the translation between two scaling matrices
prime by prime. On a primitive column one representative gives
content 3 and the others content 1. The weight-two factors
are \(3,1/3,1/3,1/3\). Thus \(H_\Theta\) is cuspidal.

For \(s=3,7,11\) the checker exhibits \(s+1\) integral
similarities into each original lattice, multiplying the form
by \(s\). Their images have index \(s^2\), contain \(s\)
times the lattice and partition the nonzero isotropic vectors
modulo \(s\) into planes with the origin removed. They transport
the line conditions by invertible matrices modulo \(r\).
Consequently summing the corresponding theta series gives
\(T_s\Theta\). Indeed in counting norm \(sn\), a nonzero
residue occurs once and a zero residue occurs \(s+1\) times,
giving exactly the extra \(s\) copies of the norm \(n/s\)
coefficient. The same calculation works after imposing the
line condition since \(s\ne r\).

The two binary masks specify sums of the \(H_\Theta\) in the
lattice and line order recorded in the checker. Counting one sign of each nonzero vector and
applying the verified substitutions gives the two asserted
pairs through
\((p+1)(r+1)/6=2432\). The coefficients of \(f\) use the
cubic splitting test at good odd primes, coefficient one at
\(2,p,r\), and the weight-two recursions. The polynomial has
index four, so reduction suffices at the good odd primes.
The weight-two Sturm bound proves both identities. Localisation
preserves the residual eigenform. See [Rouse in Volume I, paper 2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/level-raising.pdf) and
[Stein in Volume I, paper 1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/reconstruction.pdf). At 345991 use the same argument with
\(p=31,\ r=11161,\ i=4045\). The cusp factors are 11 and
eleven copies of \(1/11\). The index of the cubic polynomial is two.
After transporting the masks a vector with left row \((a,b)\)
contributes to the line \(a+bX=0\) in the projective line, or to
all lines if the row is zero.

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
in [the construction above](#the-two-theta-controls).
In order of triples \((1,2,0),(5,-6,0),(5,10,-4)\), take one
bit per line of \(\mathbb P^1(\mathbb F_{11161})\), low bit first,
slopes \(0,\ldots,11160,\infty\). Use row \((-4,1)\) and
\((T_{11}-12)\Theta/2\). The [similarity checks](hecke-slice-profiles/replay/check_arithmetic_lower_bound.py)
justify applying \(T_3,T_{11},T_{37}\) directly to the masks.
The [norm count](hecke-slice-profiles/replay/theta_345991.cpp)
then computes the four output expansions simultaneously.
Against the residual eigenform \(f\) the pairs are \((f,0),(0,f)\)
through the Sturm bound 59530. The same modularity and cusp arguments apply. This proves independence, and
Corollary I.3.2.2 gives the lengths and comparison.

Run from the root with Python 3.12, PARI/GP 2.15.4 and g++ with OpenMP.

```sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_index_two_345991.py
```

The search filtered sums of line labels using the residual eigenvalues
at 3, 5 and 11. The checker retains both masks. The second alone
suffices because \(Y^{11}\) is nonzero by Corollary I.3.2.2. A change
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
The second column alone suffices since \(Y^{19}\ne0\) by Corollary I.3.2.2.
See [the two theta controls](#the-two-theta-controls) for the modularity and cusp calculation.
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

**Proof.** See [the geometric part of Theorem I.1.2.11](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/fricke.tex)
for the reduction to residues. A weight-four cusp form with zero odd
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

On the curve \(E_0:y^2+y=x^3\), level structures
are pairs of lines in
\(\mathbb P^1(\mathbb F_{113})\times\mathbb P^1(\mathbb F_{127})\) modulo
\(\operatorname{Aut}(E_0)/\{\pm1\}\).
The automorphisms preserving the differential are
\[
       (x,y)\mapsto(x+s^2,y+sx+b),\qquad
       s\in\mathbb F_4,\quad b^2+b=s^3 .
\]
The Weierstrass changes of variables give these eight maps and
their translates by \(x\mapsto\zeta x\). The eight form the
quaternion group. Choose generators \(i,j\) and put \(k=ij\).
Then \(w=(1+i+j+k)/2\) acts projectively by an order-three
automorphism. Indeed the order-three automorphism cycles the three
pairs of noncentral units. Choose \(i,j\) successively in its
orbit, changing both signs if needed so that \(j\) goes to \(ij\).
Conjugation by \(w\) gives the same cycle. The ratio commutes
with \(i,j\), which span the full matrix algebra with \(1,ij\)
on an odd Tate module over its fraction field. The ratio is
scalar with determinant one, hence \(\pm1\). Choose the notation
\(\zeta\) for the differential multiplier of \(w\).

At each odd prime used, represent \(i,j\) by
\[
   \begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad
   \begin{pmatrix}a&b\\b&-a\end{pmatrix},
             \qquad a^2+b^2=-1 .
\]
The four basis matrices \(1,i,j,ij\) are independent under
the trace pairing at odd primes. Thus the abstract quaternion
algebra modulo the prime is the full matrix algebra, and
its action on the two-dimensional torsion is unique up to basis. For each orbit keep one
representative \(x\). The value at \(w^d u x\), for
\(u=1,i,j,k\), is \(\zeta^{-d}\) times its value at \(x\).

For \(v=3,7\) enumerate integral quaternions of norm \(v\)
and take one for each kernel line modulo \(v\). Their degrees
are the sums of four squares by duality, and their differential
multipliers are one since the sum of the coefficients is odd.
All \(v+1\) lines occur. Each isogeny therefore identifies the
quotient by its kernel with \(E_0\) in the prescribed differential
frame. Summing the values at the transported level structures
gives \(T_v\).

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
level power relations of Corollary I.3.2.2, and take \(\mathfrak l\) the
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

In the cyclic index-two bound let \(a=2r\). Corollary I.3.2.2 gives \(a=4\). Set \(\epsilon=1\)
if \(Y^a h\) or \(Y^4j\) survives modulo the \(Y^m\)-chain in \(J^2\)
and zero otherwise. Then
\[
 H_A=(1+z)[m]+z([a]+[4])+z^2[a]+z^m[4]+\epsilon(z-1)z^a[2].
\]
The proof in [Volume I, paper 3, §2.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/dihedral.tex) and [Volume I, paper 3, §4.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/higher-products.tex)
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
coexists with a nonzero cube. The [integral comparison at 7223](HECKE_DEFORMATION_COMPARISON.md#integral-comparison-at-7223)
now establishes the ring presentation by a separate computation
on full relative homology and an integral sign argument. At 13823 the odd kernel is not an
ideal of the full block. In all three tables the [second-socle
certificate](HECKE_SLICE_PROFILES.md) attains the extra deficit of
two. The same checker gives ranks \(8,22,8\) for \(1+W_N\) and
dimensions \(8,8,32\) for its kernel modulo image. The latter
are twice the respective orders of \(P\), as proved by the
[Fricke quotient](HECKE_COTANGENT_DIRECTIONS.md#the-fricke-quotient).
At 13823 multiplication by \(T_2\) takes
\(1,y,y^2,y^3,y^4,y^5,b,yb\) to a basis modulo \(C\),
where \(y=T_7+1,\ b=T_5\). It sends \(y^2b,b^2+y^4\)
and \(1+W_N+yb+y^5\) into \(C\). Thus the
[conductor quotient](HECKE_COTANGENT_DIRECTIONS.md#inertia-and-the-conductor)
has dimension eight. Its ideal \((b)\) has basis \(b,yb,y^4,y^5\)
and accounts for the jump from 40 to 44. This gives
\(52=44+8=2\cdot4+2\cdot22\). Recovering the first two rows
from the fields and predicting the extra deficit remain open.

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
representing the half-powers as in Volume I, paper 3, §2, with odd nonsquare sum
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

The earlier bound uses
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
311 with the required nonsquare bit at 7. This leaves 56 or 64 before weight lowering. The checker also tests the unit at
the degree-two place at 13 and the trivial projected class of
the inert cubic prime 359. Writing \(Y=T_{83}+1,\ Z=T_{251}+1\),
the rows in Volume I, paper 3, §4.2.1 and the identification of the fibre by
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

Under [the preceding field hypotheses](#a-square-in-a-cyclic-direct-factor),
including the cyclic case, put \(L=D[Y]/Y^4\). Both layers are free
over the full \(L\) with bases \(h,j\) and \(hj,j^2\).
The complementary fibre
has independent classes \(Y^3hj,Y^3j^2\). The lengths are
\[
  \dim C=(m+16)|Q|,\qquad \dim A=(2m+16)|Q|.
\]
The refined integral comparison is an isomorphism. The proof uses
no modular-form computation at the target level.

The [proof of scalar descent in Theorem I.1.2.11](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/fricke.tex)
uses the following reduction of the weight-four obstruction.
We describe its cubic specialisation. For a character of any odd
order \(n>1\) as in §2.5, the proof takes binary readings on the
whole trace orbit first. Only the bilinear pairing extends to the
splitting field, where the distinct trace components are orthogonal.
The trace pairing then recovers the reading on a chosen component.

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
   truncation. The argument works simultaneously for every binary
   linear reading of \(L\), since the complementary variables do
   not enter the trace of the dyadic class.
5. The sign for \(I_0\) is free on the kernel by splitting off
   its free quotient. Its shift identifies \(M=J/J^2\) with
   \(J^2\). The scalar twist gives an \(L\)-linear map \(M\to L\)
   sending \(h,j\) to \(1,0\). In a relation \(ah+bj=0\)
   first \(a=0\). Then \(b\) kills \(hj,j^2\), hence all of
   \(J^2\) and thus \(M\). Evaluating on \(h\) gives \(b=0\).
   This bypasses both Jordan counting and the integral trace.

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

For fixed good trace lifts in \(E=L[\delta]/\delta^2\) take the
polynomial presentation \(\mathcal P\to C\) with kernel \(\mathcal I\).
The extension \(0\to\delta L\to E\to L\to0\) gives the boundary
\[
 \operatorname{Tor}^{\mathcal P}_1(C,L)=
 (\mathcal I/\mathcal I^2)\otimes_C L\longrightarrow\delta L,\qquad
 [a]\otimes v\mapsto \Phi(a)\tilde v .
\]
At \(v=1\) every binary reading tests the corresponding weight-two
descent on good coefficients by duality. The boundary vanishes here.
The [two-factor calculation](HECKE_TWO_CYCLIC_FACTORS.md#recovering-the-dyadic-restrictions)
has nonzero boundaries by the same construction. This comparison does
not establish a derived Hecke action.

## Trivial dyadic group at 5791 and 2351

**Prediction before inspecting Hecke data.** For the weight-two
trivial-character local block over \(\mathbb F_2\) singled out by
the cubic splitting traces, predict the following full lengths,
including \(T_2\). The inputs are from the fields alone.

| \(N\) | polynomial | cubic class number | quadratic class number | sorted norm −1 unit residues | predicted length |
|---|---|---|---|---|---|
| 5791 | \(x^3-11x+118\) | 5 | 33 | 117 | 10 |
| 2351 | \(x^3-28x+304\) | 1 | 63 | 557 | 10 |

This tests the numerical extrapolation \(2|P|+8|P|/|c|\) at
\(P=1\). There is no prediction of two free layers here. In this
case \(k[P]/(c-1)^2=k\) has dimension one, whereas \(2|P|/|c|=2\).
A result other than 10 at either level refutes this extrapolation.

**Result.** Both extrapolations fail. They were [recorded](https://github.com/royvanrijn/jacobian-research/blob/88580f2fd8ff2b187e359ff5a1b640c5014243c5/research/arithmetic/HECKE_DYADIC_CLASS.md#trivial-dyadic-group-at-5791-and-2351)
before consulting the tables in this calculation. Both levels were
already in the stored survey. They are retrospective controls.

**Proposition (Trivial dyadic group).**
The full lengths at 5791
and 2351 are 8 and 6 respectively. The [checker](hecke-slice-profiles/replay/check_dyadic_position.py)
verifies field isomorphisms to the survey cubics and independently
calculates the following sign-plus modular symbol data.

| Level | Residues at successive primes from 2 | Dimensions after restriction | Ranks of shifted \(T_3\) powers from exponent zero |
|---|---|---|---|
| 5791 | 1,0,1 | 17,9,8 | 8,6,4,2,0 |
| 2351 | 1,1 | 7,6 | 6,4,2,0,0 |

The evaluation basis is integral and saturated at 2. Intersect
generalised eigenspaces until the indicated dimensions. There are
two equal Jordan blocks. Any proper local summand would have one
block and hence a monogenic algebra by multiplicity one in
characteristic zero, contradicting Theorem 5.1. See [Volume I, paper 1, Appendix B](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/modular-symbols.tex).

The additional Fricke check uses \(x=T_3-\bar T_3,\ u=1+U_N\).
In order 2351, 5791 the ranks of \(ux^i\) are \(2,1,0\)
and \(3,2,1,0\). The matrices \(x^i\) for \(0\le i<r\),
\(ux^i\) for \(0\le i<r-1\) and \(T_2-1\) together have
rank \(2r\) as vectors. This certifies faithfulness and the
[normal forms](HECKE_COTANGENT_DIRECTIONS.md#a-prime-level-normal-form)
with zero power correction. The two Jordan blocks refer to
symbols. The regular algebra has three blocks of sizes
\(r,r-1,1\).

## A mixed dyadic class at 893751

**Field-only prediction.** For \(x^3-x^2+94x+72\), discriminant
\(-893751=-3\cdot29\cdot10273\) of the field, put
\(Y=T_{23}+1,\ Z=T_{131}+1\). The cubic class number is one and
the norm −1 unit has pattern 557. In \(P=C_8\times C_2\) take
the trace primes to read \(d=(7,0), f=(0,1)\) up to inversion.
The dyadic class is \(c=d^2f\) up to inversion. It has order four
and generates no direct factor. It is not a square.
The sign at 10273 reads \(c^2\) with nonsquare unit bit one.

Predict odd and full lengths 48 and 64, type three and the
following independent elements of the second kernel layer.
\[
 Y^3 Z T_{59}^2=Y^{11} Z,\qquad
 Y^3 Z T_{59}(T_{67}+1+T_{59}).
\]
Here 59 reads the unit on the degree-two prime, and 67 is inert
in the cubic with trivial projected class. This prediction uses
no Hecke data at the level.

**Corollary (A mixed class at 893751).**
The [prediction](https://github.com/royvanrijn/jacobian-research/blob/7deb1e6243e1e15a49ebe91e22499a3bc215f217/research/arithmetic/HECKE_DYADIC_CLASS.md#a-mixed-dyadic-class-at-893751)
follows from Corollary I.3.2.2. In \(L=k[Y,Z]/(Y^4,Z^2)\),
\(Y^3Z\) generates the socle. The two rows for \(T_{59}\)
and \(T_{67}+1\) are \(j,h+j\). Since the sign at 10273
gives \(Y^8=j^2\) modulo the radical times \(J^2\), the two
products read precisely the two socle vectors in the free
second layer. The [checker](hecke-slice-profiles/replay/check_dyadic_position.py)
verifies only the field inputs at this level. No modular symbols
or independent Hecke calculation enter this conclusion.

## An order-five class character at 6527

**Prediction before inspecting modular symbols.** The quadratic
field of discriminant \(-6527=-61\cdot107\) has cyclic class
group of order 80. The dyadic class has order 16. Induce either
primitive order-five class character up to inverse and use its
modulo-2 traces over \(\mathbb F_4\), with residual \(T_2=1\).
Test the numerical prediction of full length \(2\cdot16+8=40\)
over this residue field. The two choices are conjugate over
\(\mathbb F_2\). This extrapolates only the numerical formula.
No analogue of the cubic unit or sign hypotheses is assumed.

**Proposition (Order-five character at 6527).**
The [predicted](https://github.com/royvanrijn/jacobian-research/blob/2b769a643d795abd7d65f0b792048082bafdd8c0/research/arithmetic/HECKE_DYADIC_CLASS.md#an-order-five-class-character-at-6527)
length is 40 over \(\mathbb F_4\). The symbol proof is given here as a separate check on the
field proof in [Volume I, paper 3, §2.6](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/dihedral.tex).
The two copies
of the dual class algebra over a splitting field, constructed in
§2.5 using all coefficient conjugates, give at least
32 dimensions per conjugate system. Both level primes carry
residual inertia, so there are no old contributions. On binary
sign-plus symbols the successive generalised kernels of
\(T_2+1,T_3^2+T_3+1\) have dimensions 118,80. Put
\(D=T_7^2+T_7+1,\ U=T_5\). On the intersection,
\(D^{18}=0,\ \operatorname{rank}D^{17}=4,\ \operatorname{rank}D^2=64\),
\(U^2=D^{16}\) and \(\operatorname{im}U=\ker D^2\).
A complement has dimension at most 16, so all four long chains
are outside it and \(D^2\) kills it. Then \(U\) is surjective
and nilpotent there, proving there is no complement. This is
a length calculation. Corollary I.3.2.6 proves the square identity in the reduced order
from field data. The symbol calculation alone would not justify
that inference.

Run the three symbol checks and the field-only calculation at
893751 from the root with PARI/GP 2.15.4 and Python 3.12.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_dyadic_position.py
~~~

## An order-seven prediction at 17831

**[Prediction from the fields alone](https://github.com/royvanrijn/jacobian-research/blob/3b880b4101fa3e59ba3132cd56f9b3df7a8b8630/research/arithmetic/HECKE_DYADIC_CLASS.md#an-order-seven-prediction-at-17831).** At \(N=17831=11\cdot1621\)
induce a primitive order-seven character of the cyclic class group
of order 140 of \(\mathbb Q(\sqrt{-N})\). The projected class of 2
generates \(P=C_4\), and the class of 2 is killed by the character.
Use the reflection field
\[
 x^7-2x^6+38x^5-140x^4+217x^3+14x^2-128x-1408.
\]
Let \(t\in\mathbb F_8^\times\) be the residual value at 17, and
put \(Y=T_{17}/t+1\) and \(B=U_{1621}+1+Y^2\).
Predict odd length 12, full length 16, type three and
\[
  Y^2J=J^2,\qquad Y^5,\ Y^3 B\ \text{linearly independent}.
\]
Here \(J\) is the dihedral kernel of the odd trace algebra.
The unit gives nonproportional dyadic matrices. Its upper right
Frobenius coefficient differs from the sign coefficient at 1621.
This prediction uses no Hecke data at this level.

[Corollary I.3.2.6](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/dihedral.tex)
proves the prediction. The field argument uses no modular symbols.
The [separate symbol test](#the-symbol-pencil-at-17831) checks
the prediction and a further coefficient.

## Odd order class characters

**Theorem (Dihedral reconstruction).**
Let \(-N\equiv1\bmod8\) be a negative squarefree discriminant,
\(N>4\), and \(\psi\) a class character of odd order \(n>1\)
trivial above 2. Take its residual induction in characteristic
two. Suppose the degree-\(n\) reflection field has odd class
number. Use the matrices \(D,G\) obtained from the two dyadic
bits of a unit by summing against the reflection matrices in
[Volume I, paper 3, §2.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/dihedral.tex). Assume
\(a^2=\det D\ne0\) and put \(\lambda=\operatorname{tr}(DG)/a^2\).
Use a set of level primes representing \(c^{m/2}\), where
\(m=|c|\). Its coefficient \(b\) is the sum of the weighted
nonsquare readings divided by \(a\), corrected by the sum of
the bits of the character of \(\mathbb Q(i)\). Require
\(b\ne\lambda\) when \(m=4\), or \(b\ne0\) when \(m\ge8\).

Theorem I.3.2.1 gives the two free rank-two layers over the trace-zero
class quotient, cube-zero odd kernel stable under \(T_2\), type
three, lengths \(|P|+8|P|/m,\ 2|P|+8|P|/m\) and the refined
integral comparison. Length is measured over the residue field
of a single system. In general the finite linear system gives
a presentation after scalar extension. If \(P=\langle c\rangle\),
the two coefficients and \(m\) give the entire presentation.

**Proof mechanism.** The plane of off-diagonal matrices is a
summand of the reflection permutation module. On restriction
to the dihedral field its unit contribution has dimension at
most one by the rotation action on the logarithm lattice.
The two ordered equations give, modulo the radical times \(J^2\),
\[
 X^2h=\lambda hj,\qquad X^2j=\lambda(hj+j^2).
\]
Thus \(X^4\) acts by \(\lambda^2j^2\) on the generators modulo
the radical times \(J^3\). Compare this with the sign square
\(X^m\) acting by \(b^2 j^2\). This explains the different
condition at \(m=4\). The binary Fricke argument applies to
the entire orbit of coefficient conjugates before separating
the reciprocal eigenlines. In the cyclic case the genus grading
turns the two congruences into equalities.

The equality case \(m=4,\ b=\lambda\) is outside the proof.
When the two coefficients agree, comparing the fourth powers
gives no bound on \(j^2J\) modulo the radical times \(J^3\).

## Multiplication for three dihedral images

**Corollary (Four dihedral blocks).**
For the four fields in [Volume I, paper 3, §2.6](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/dihedral.tex)
put \(Y=T_v/\bar T_v+1\).

| Level | Image order | \(v\) | \(m\) | Full length | \(Y^2J\) |
|---|---:|---:|---:|---:|---|
| 2631 | 6 | 5 | 16 | 40 | \(J^2\) |
| 12599 | 6 | 3 | 16 | 40 | 0 |
| 6527 | 10 | 7 | 16 | 40 | 0 |
| 17831 | 14 | 17 | 4 | 16 | \(J^2\) |

The two cubic patterns 135 and 117 give \(\lambda=1,0\)
respectively, both with \(b=1\). Their radical Hilbert functions
differ in degree two, with values 4 and 5. Over \(\mathbb F_{16}\)
rescaling \(j\) in the cyclic presentation identifies 12599 and
6527 as algebras. This does not identify their named operators.

At 6527 the dyadic residues in polygon order are \(1,3,7,7,3\).
Writing \(t=\bar T_7\) gives \(\lambda=0,\ b=t^2\) at 61.
The nonsquare degree-two pair at 5 is adjacent to the fixed
vertex, giving coefficient \(t\) for \(T_5\). Thus with
\(D_7=T_7^2+T_7+1\) we have \(T_5^2=D_7^{16}\).
The scalar bit at 107 separates \(D_7T_5(U_{107}+1)\)
from \(D_7^{17}\).

At 17831 the residues are \(1,3,7,7,3,3,3\) and the nonsquare
bits at 1621 are \(0,1,1,0\) in order of distance. Hence
\(\lambda=t_2+t_3\) and \(b=t_1+t_2\) are nonzero and distinct.
The second layer reads the two predicted products as
\(b^2Yj^2,\ b\lambda Y(hj+j^2)\).

Run the [field checker](hecke-slice-profiles/replay/check_dihedral_fields.py)
with PARI/GP 2.15.4 and Python 3.12. It certifies the class
groups, local marks and residue orderings. The proof of the
relations from those inputs is mathematical.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_dihedral_fields.py
~~~

## The symbol pencil at 17831

**Proposition (The pencil at 17831).**
The prediction above passes a separate calculation starting
from the integral plus symbols. The ranks of \(Y^5,Y^3B\)
over the coefficient field are both two. Among
\(Y^5+cY^3B\) for \(c\in\mathbb F_8\) only \(c=t^4\) has
rank one, and none has rank zero. With \(B'=U_{11}+1+Y^2\)
one has
\[
             Y^3B=t^6YBB'+t^5Y^5 .
\]

Run the [symbol checker](hecke-slice-profiles/replay/check_17831_symbols.py)
with PARI/GP 2.15.4 and Python 3.12. It uses no stored table
or unit readings. The binary ranks are as follows.

| Calculation | Rank |
|---|---:|
| Integral plus lattice on 3245 paths, reduced modulo 2 | 1624 |
| Stable kernel of \((T_3^3+T_3^2+1)^3\) | 48 |
| Images together, and dual images together, for \(Y,W_{1621}+1\) | 42, 42 |
| \(Y^5+t^i Y^3B\) for \(1\le i\le7\) | 6, 6, 6, 3, 6, 6, 6 |
| Algebra on \(Y,B,B'\), then also \(T_2\) | 36, 48 |

As explained in [Volume I, paper 3, Appendix B](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/pencil.tex),
a splitting of the primary part would force two exceptional
ratios counted with multiplicity. Coincidence would give rank
zero. Thus the desired system exhausts this part. The degree
of the residue field is three, giving full length 16.
The last line checks faithfulness before inferring the identity
of operators. The two matrices alone already prove independence.

## An automorphic connecting map at 17831

**Proposition (The squared trace on odd expansions).**
Quotient the weight-two block by the even expansions and
then by the odd class expansions. Take the common kernel of
\(B,B'\) inside this quotient. Applying \(1+t^{-2}T_{17}^2\)
to lifts from the remaining quotient into that kernel gives
a connecting map of rank four over \(\mathbb F_8\). It is dual
to the relation boundary for \(Y^2\) on the two layers of \(J\).

The coefficient pairing identifies this filtration with the
dual of \(J^2\subset J\). The checker above verifies
\(Y^4J=0\) and computes binary dimension 12 for each of
\(Y^2J,J^2\) and their sum. Thus the correspondence is defined
before using the predicted action. For the arithmetic comparison
the square of Frobenius at 17 moves one polygon edge. Only
distance three has nonsquare unit at 11. The
[field checker](hecke-slice-profiles/replay/check_dihedral_fields.py)
verifies both marks. The two readings are \(bj,h+b'j\) with
\(b=t^4+t,\ b'=1+t^2\). The coefficients
\(\lambda,\lambda(1+b')/b\) are exactly \(t^6,t^5\) as in
the matrix identity. This compares one relation on filtered
forms. The next calculation supplies an action on group cochains.

## The full derived Hecke image on group cohomology

There are two different sources of degree in the calculation at
17831. In the two-term complex above we chose a differential.
In the following theorem the complex is fixed before specifying
the operator. A stabiliser supplies the degree and the ordinary
Hecke algebra supplies the coefficient.

**Theorem (Central restriction on modular group cohomology).**
Let \(N\) be odd squarefree and \(k\) a finite field of
characteristic two. Set \(G=\mathrm{GL}_2(\mathbb A_f)\),
\(U=K_0(N)\), \(\Gamma=\Gamma_0(N)\), \(\Delta=\{\pm I\}\),
\(P=k[G/U]\). There is a model of \(R\Gamma(\Gamma,k)\) with a
right action of a differential graded algebra computing
\(\mathcal H^*=\operatorname{Ext}^*_{G,\mathrm{sm}}(P,P)\).
All finite places are included. Localise cohomology at a system
\(\chi\) of good eigenvalues over \(k\) with \(\chi(T_q)\ne0\)
for infinitely many good \(q\equiv3\bmod4\). Absolute
irreducibility and unramifiedness at 2 suffice by disjointness
from \(\mathbb Q(i)\) and Chebotarev.

Write \(V=H^1(\Gamma,k)_\chi\) and \(\mathbb T_\chi\) for the
degree-zero image on \(V\). Then the localised cohomology is
\(V[z]\) starting in degree one, with graded image
\(\mathbb T_\chi[z]\), \(|z|=1\). On a degree-\(i\) label
\(\alpha\) of a double coset, restrict to \(\Delta\) and
multiply the ordinary operator by \(\alpha|_\Delta=a z^i\).
For \(\Gamma/\Delta\) the localised cohomology is concentrated
in degree one.

[Volume I, paper 2, Theorem P3.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P3.tex)
uses the following construction.

1. Restrict a smooth injective resolution \(I\) of \(P\) to
   the discrete group \(\Lambda=\mathrm{GL}_2^+(\mathbb Q)\).
   For an injective resolution \(E\) of the trivial
   \(\Lambda\)-module use \(\operatorname{Hom}^\bullet_\Lambda(I,E)\)
   with precomposition by \(\operatorname{End}^\bullet_{G,\mathrm{sm}}(I)\).
   Transitivity with stabiliser \(\Gamma\) gives the arithmetic
   cochains. Evaluation on finite compact-subgroup orbits gives
   pullback, cup with the restricted label and transfer.
2. Multiplication by the central subgroup gives
   \(\Gamma\times\Delta\to\Gamma\). In the pullback of a
   degree-\(n\) class read the coefficient \(p_n\) of \(z^{n-1}\).
   The coefficient of \(z^n\) vanishes on the invertible part
   of \(T_q\) since the transfer index \(q+1\) is even.
3. At \(Nq\) the lower right entry character splits off
   \(\Delta\). The complementary group acts on the modular
   tree with odd stabilisers. This makes \(p_n\) injective
   where \(T_q\) is invertible. Conversely the \((n-1)\)-st
   cup power of that character on the single \(T_q\) coset
   maps \(V\) to classes with \(p_n\)-value \(T_q V\).
   Projection to \(\chi\) proves surjectivity. For an arbitrary
   label choose such a \(q\) away from its finite support.
   Commutation at \(q\) and injectivity identify the answer
   in every degree and show stability of the localised part.

This uses [Venkatesh, §§2.2–2.5 and Lemma 2.11](https://arxiv.org/pdf/1608.07234v3#page=12),
including the central restriction observation after (23).
The argument keeps \(-I\) and uses injectives so it does not
require averaging at 2. The image calculation is on cohomology.
It says nothing about formality, or about a strict differential
graded splitting of an ordinary projector.

**Corollary (The degree-one operation at 17831).**
Let \(\theta_3\) be the degree-one class on the \(T_3\) coset
from the lower right entry modulo 3. In the order-seven system
the graded cohomology has a subquotient \(W_0[z]\). In each
successive pair of degrees the operator
\[
  \theta_3 T_3^{27}(1+t^{-2}T_{17}^2)
\]
kills \(W_1 z^j\) and gives an isomorphism
\((W_0/W_1)z^j\longrightarrow W_1z^{j+1}\) of rank four over
\(\mathbb F_8\).

The [symbol replay](hecke-slice-profiles/replay/check_17831_symbols.py)
uses one 48-dimensional binary plus space. The forgetful map
from relative cohomology is injective there since \(T_3\)
annihilates the cusp contribution. For the first coordinate
\(\ell\), send \(v\) to \(a\mapsto\ell(av)\) on \(J\).
The row ranks on \(C,J,J^2,Y^2J\) are \(36,24,12,12\).
Thus the map to \(J^\vee\) is onto by binary duality and the
field trace. The checker also verifies \(J+T_2J=J\),
\(T_3^{28}=1\) and \(T_3 T_3^{27}(1+t^{-2}T_{17}^2)=Y^2\).
[Corollary I.3.B.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/pencil.tex)
identifies the resulting coefficient with the transpose of the
relation boundary. The checker verifies the module and ordinary
coefficient. The degree shift is proved by central restriction.

This action supplies no additional independent dual Selmer
operator on localised cohomology. Removing the central
stabiliser leaves no degree-two target. The coherent weight-one
construction of [Harris and Venkatesh, §§2.4 and 3](https://arxiv.org/pdf/1706.03417v1#page=4)
uses the Shimura class and assumes coefficient prime at least
five. [Khare and Thorne, §6.5](https://arxiv.org/pdf/1409.7007v2#page=37)
consider the image of ordinary operators in a derived category
over a coefficient algebra. Identifying an operation independent
of the central shift with a marked Galois obstruction in either
of those settings at 2 remains open.

## Two characters at 354871

**Theorem (Two actions at one level).**
The cyclic class group of order 476 at discriminant \(-354871\)
has two orbits of order-17 characters up to inversion and
coefficient Frobenius. The same extension, polygon, unit, dyadic
class of order four and ramified prime 32261 serve for both.
Let \(t=\bar T_7,\ Y=T_7/t+1\).

| Polynomial of \(t\) | Full length over \(\mathbb F_{16}\) | Rank of \(Y^2:J/J^2\to J^2\) | Second radical coefficient |
|---|---:|---:|---:|
| \(T^4+T+1\) | 16 | 0 | 5 |
| \(T^4+T^3+T^2+T+1\) | 16 | 4 | 4 |

In both cases the odd length is 12 and the type is three.
Changing the character changes whether the projected unit
has \(\lambda=0\). In the second orbit \(\lambda=\det D\ne0,1\)
and \(b=1\). In the first \(b\ne0\). Apply Theorem I.3.2.1
including its cyclic presentation. In degree two it kills
\(hj\) only in the second row, so no change of coordinates
or common coefficient extension erases the distinction.
In the second row \(hj\) has radical order exactly three.
On the polynomial ring truncated after degree three send
\(hj,X^2h,X^2j\) to \(1,\lambda,\lambda\) respectively and
all other monomials to zero. This functional kills the defining
ideal by the cyclic presentation, so detects \(hj\bmod\mathfrak m^4\).

[Volume I, paper 3, §2.5](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/dihedral.tex) and [Appendix A](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/field-certificate.tex) give the
polynomial, odd class number proof and projected coefficients.
The [field checker](hecke-slice-profiles/replay/check_order17_orbits.py)
checks the 17-gon by symmetric divisibility. It certifies the
unit subgroup has odd index and identifies this index with the
class number by an interval calculation using the
[first limit formula](sources/duke-imamoglu-toth-kronecker.pdf)
and [analytic class number formula](sources/sutherland-analytic-class-number.pdf).
The degree-17 class number reported by a conditional class
group routine is not a premise. The field argument uses no Hecke space at 354871.

A [separate symbol computation](hecke-slice-profiles/replay/check_354871_symbols.py)
now checks the quadratic dimensions directly. The cuts at 2, 3
and 7 have binary dimensions 1369, 265 and 256. Each quartic at
7 selects 128 dimensions and the generated operator algebra has
dimension 64 over the binary field. In the order of Theorem I.3.2.5
the radical layers over the residue field have dimensions
\((1,4,5,3,2,1)\) and \((1,4,4,3,3,1)\).
This internal check does not identify the marked kernel ranks.
Use Sage 10.9 with Python and Pillow for the symbol script.

Run from the repository root with PARI/GP 2.15.4, Python 3.12
and python-flint 0.9.0 for the last command.

~~~sh
sage -python research/arithmetic/hecke-slice-profiles/replay/check_354871_symbols.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_17831_symbols.py
.venv/bin/python research/arithmetic/hecke-slice-profiles/replay/check_order17_orbits.py
~~~

## Prime densities of squared traces

For \(\ell\nmid2N\) let \(D_\ell=(T_\ell-\bar a_\ell)^2\) in
the good trace algebra. Use the rank \(R_\ell\) on
\(J/J^2\to J^2\) when the multiplier sends \(J\) into \(J^2\)
and kills \(J^2\). Write \(\bot\) when it fails this test.
All ranks are for a single residual system over its trace field.

**Corollary (The rank-four primes at 354871).**
The first orbit in the table above always gives zero. The second
gives four exactly when \(\bar a_\ell\ne0\) and
\((\ell/11)=-1\), and zero otherwise. The density of rank four
is \(4/17\). Conditional on each occurring nonzero residual trace
it is \(1/2\). The least governing Galois field is
\(\Omega(\sqrt{-11})\) of degree 68 over \(\mathbf Q\).

The [cyclic proof](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/distributions.tex)
works under Theorem I.3.2.1 with \(P=\langle c\rangle\). If the class
at a split prime has projection \(c^e\), its shifted trace is
\((e\bmod2)\bar a_\ell X\) modulo \((X^2,J)\). Thus \(D_\ell\)
acts on \(J\) by \((e\bmod2)\bar a_\ell^2 X^2\), since
\(J^3=X^4J=0\). Inert traces lie in \(J\). The coefficient
of \(c-1\) in the class theta series gives the support test.
Compare [Charlton, Mauth and Medvedovsky, (4.2) and Theorem 4.6](https://arxiv.org/pdf/2411.17638#page=18)
on coefficient densities and Bellaïche's dihedral basis at level
one. The support has density \((n-1)/(4n)\). The unit invariant
\(\lambda\) determines whether that support produces a nonzero
action. At 354871 the unramified quadratic class extension is
\(k_0(\sqrt{-11})\) by the coprime discriminant factorisation.

For example, the norm of \((419+\sqrt{-354871})/2\) is
\(2^9\cdot7\cdot37\). Both odd primes split. Since the character
kills the dyadic classes, the corresponding character values
are inverse. Thus \(7,37\) have the same nonzero residual trace
in each system. Their ranks are \(0,0\) in the first and \(4,0\)
in the second by the two Legendre symbols.

The [finite check](hecke-slice-profiles/replay/check_354871_ranks.py)
builds the matrix on all eight dimensions of \(J\) from the cyclic
presentation and the unit in the [field certificate](hecke-slice-profiles/replay/check_order17_orbits.py).
It tests each of the 952 group elements in both character orbits
and the rotation periods of the support. The second row gives 224
rank-four and 728 zero maps. This is an enumeration inside the
proved presentation. The density uses Chebotarev. From the repository
root with Python 3.12 and PARI/GP 2.15.4 run

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_354871_ranks.py
~~~

**Corollary (Squared traces and their least field).**
Under Theorem I.3.2.1 set \(r_*=\operatorname{rank}(X^2:J/J^2\to J^2)\).
Take \(B=P^2/\langle c^4\rangle\) for \(r_*>0\) and
\(B=P^2/\langle c^2\rangle\) otherwise. Write \(\gamma\) for the
image of \(c^2\). Inert primes give zero. For split primes put
\(u=[g^2]\in B\) for the projected class \(g\in P\), and \(a\)
for the character value. Set \(v=u\) for \(a\ne1\), \(v=u^2\)
for \(a=1\). The answer is zero for \(v=1\), \(r_*\) for
\(v=\gamma\ne1\), and \(\bot\) otherwise. For
\(z\in\langle\gamma\rangle\) the split contribution at \(v=z\)
to the natural density among all primes is
\[
             \frac{n-1+\#\{u\in B:u^2=z\}}{2n|B|}.
\]

The [proof](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/distributions.tex)
uses the section into \(C/J^2\), where all lifts of the same
class have equal squares. On \(J\) the square acts by
\(a^2(u-1)+a^{-2}(u^{-1}-1)\), a unit times \(v-1\).
Both layers are free over the group algebra of
\(P/\langle c^2\rangle\). For nontrivial \(B\), the class field of
the joint quotient \((\psi,g\mapsto[g^2])\) therefore suffices even
for the whole endomorphism. It is minimal already for the rank
including \(\bot\). The positive-rank event, or the \(\bot\) event
when \(r_*=0\), has trivial translation stabiliser. For trivial
\(B\) the entire square action is zero.

**Corollary (A norm bit from a density).**
For the [matched pair in Volume I, paper 3, §3.4](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/units.tex)
the rank-eight density equals \(\alpha/12\). The [norm calculation](hecke-slice-profiles/replay/check_two_factors.py)
gives \(r_*=8,0\) at 165783 and 67802599 respectively. Thus
\(B=C_2^2,C_2\) in that order. With inducing order three, the
law gives two rank-eight elements out of 24 at 165783 and none
out of 12 at 67802599. The undefined outcome has density \(1/6\)
at both levels. The least field degrees for all outcomes are 24
and 12.

## Geometric classification and its limit

**Corollary (Cyclic classification and a two-factor obstruction).**
For cyclic \(P=\langle c\rangle\) in Theorem I.3.2.1 the geometric
algebra depends only on \(m,\lambda,b\). For \(m\ge8\) and
fixed \(m\), precisely the vanishing of \(\lambda\) matters.
Scale \(X\) by \(d\) and \(h,j\) together by \(v\).
The coefficients change to \(d^2\lambda/v,d^{m/2}b/v\).
Scale \(Z\) by the unit ratio of the two \(W\) polynomials
after removing \(X^2\). The second Hilbert coefficient
distinguishes the cases, both realised at \(m=16\).

For general \(P\) the proposed data fail even after forgetting
all markings. The [two fields with matching abelian marks](HECKE_TWO_CYCLIC_FACTORS.md#recovering-the-dyadic-restrictions)
at 165783 and 67802599 have \(P=C_4^2,\ c\) the first
generator, \(\lambda=0,\ b=1\). The minimum rank of
multiplication by \(a^2\) over radical elements with \(a^4\ne0\)
is 28 and 24 respectively over every coefficient extension.
[Corollary I.3.3.5](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/units.tex) bounds
the rank using the class quotient and two kernel layers.
The minimum is attained by \(X\) since
\(X^2 A\cap J=j^2L+X^2J\). This distinguishes the unmarked
algebras using the previously computed relative norm bits.
