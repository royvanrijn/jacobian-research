# Integral classes on powers of the square quartics

For \(X=S(-3)\), one cycle on \(X^{21}\) controls every power.
At an odd prime the only question is whether cycles over the field of
definition hit the **primitive volume tensor**. Higher tensor powers
introduce no further index. A single relative rational cycle, if available,
also controls the index as the surface varies.

Use the [quartic pencil and rank certificate ZQ1](ZHENG_QUARTIC.md).
The certified square subfamily consists of
\[
 t=1-m^2,\qquad m\in\mathbf Q,\quad
 m\text{ integral at }5,7,\qquad m^2\equiv4\pmod{35}.
\]
It contains \(m=2\). The proofs also work at any rational \(m\ne0,\pm1\)
for which the primitive rational Hodge group is full \(\mathrm{SO}_{21}\).
No assertion of fullness for all smooth parameters is needed.

Write \(R=\mathbf Z[1/2]\). Use \(H^{2a}(-,R(a))\) for Betti cohomology,
and \(\mathrm{Hdg}^a_R\) for its intersection with the rational Hodge
classes. For a number field \(K\) and a product \(Y\) over \(\mathbf Q\), put
\[
 \mathrm{Tate}^a_{\ell,K}(Y)=
 H^{2a}_{\mathrm{\acute et}}(Y_{\overline K},\mathbf Z_\ell(a))^{G_K}.
\]
We ask for cycles in \(\mathrm{CH}^a(Y_K)\otimes\mathbf Z_\ell\).
Here Chow groups before tensoring have integer coefficients.
The Tate conclusion below also covers classes fixed over some finite
extension. All cycle maps are to cohomology. No integral section of
Chow rings is asserted.

**Theorem ZI1 (the exact obstruction on one surface).**
For any such \(X\) and every odd prime \(\ell\), cycle surjectivity over
\(K\) on all powers in all codimensions is equivalent to hitting the
volume tensor \(\epsilon_X\) in \(\mathrm{Tate}^{21}_{\ell,K}(X^{21})\).
The analogous assertion holds for Hodge classes over \(R\).
More precisely the ideal of coefficients attainable on this line is the
common annihilator of all the cycle cokernels, in the sense of (3) below.
In particular all powers below 21 satisfy surjectivity away from two
without any determinant-cycle hypothesis.

**Theorem ZI2 (uniform powers, conditional on a generic cycle).**
Assume (D) below, a consequence of the quartic part of
[Zheng, Theorem B](https://hexagonmath.org/pdf/2612.07734v1#page=3).
There is an integer \(M>0\) such that, simultaneously for every member
\(X\) above, every \(n\ge1\) and \(0\le a\le2n\),
\[
 \begin{split}
 M\,\mathrm{Hdg}^a_R(X^n)
 &\subseteq \mathrm{cl}_B(\mathrm{CH}^a(X^n)\otimes R),\\
 M\,\mathrm{Tate}^a_{\ell,K}(X^n)
 &\subseteq \mathrm{cl}_\ell(\mathrm{CH}^a(X^n)\otimes\mathbf Z_\ell)
 \qquad(\ell\ne2).
 \end{split}                                                     \tag{1}
\]
The right sides use cycles over \(\mathbf Q\), even for arbitrary
number fields \(K\). Thus one can take the primes dividing \(2M\) as
the exceptional set. Betti surjectivity holds over \(\mathbf Z[1/(2M)]\).

The last section extends surjectivity, with a possible enlargement of
this set, to arbitrary mixed products. Only that extension uses the
uniform image bound.

## The lattice and its orientation

Use cup product \(b\) on \(L=H^2(X,\mathbf Z(1))\), with the usual
intersection-number convention. Write \(h\) for the hyperplane class
and \(T=h^\perp\). The K3 lattice is even unimodular of signature
\((3,19)\). As \(h^2=4\), evenness rules out a nontrivial division of
\(h\) in \(L\). Thus \(b(h,L)=\mathbf Z\) and
\([L:\mathbf Zh\oplus T]=4\). It follows that \(\det b_T=-4\).
The lattice \(T\) is primitive in \(L\). For any basis \(e_1,\ldots,e_{21}\)
of \(T\), define
\[
 \epsilon_X=\sum_{\sigma\in\mathfrak S_{21}}\mathrm{sgn}(\sigma)
 e_{\sigma(1)}\otimes\cdots\otimes e_{\sigma(21)}.
\]
It changes at most by sign. Extending the basis to \(L\) exhibits a
coordinate equal to 1. Künneth is integral since K3 cohomology is free
and even, so the tensor stays primitive in \(H^{42}(X^{21},\mathbf Z(21))\).
Its self-pairing is \(21!\det b_T=-4\cdot21!\) by determinant expansion.
The map from the top exterior power here is the signed sum. Composing
it with the exterior quotient multiplies by \(21!\). The normalized
alternating projector is unnecessary.

After inverting two, \(L_R=Rh\perp T_R\), where \(T_R=T\otimes R\).
Both summands are perfect. The remaining ambient generators are \(1\)
and \(o=h^2/4\). The cycle
\[
 P_X=\Delta_X-o\times X-X\times o-\tfrac14 h\times h                 \tag{2}
\]
acts as the projector to \(T_R\). As a tensor its class is the inverse
pairing \(c_X=b_T^{-1}\in T_R^{\otimes2}\). These assertions follow by
applying the diagonal to each Künneth summand. They hold also with
\(\mathbf Z_\ell\) coefficients at every odd prime by comparison.

### The Galois action on the line

We verify the sign independently of algebraicity, following
[Zheng, Proposition 2.1](https://hexagonmath.org/pdf/2612.07734v1#page=6).
For a smooth quartic surface in characteristic zero,
[Saito, Definition 2.2 and Theorem 3.5](https://arxiv.org/pdf/1110.1717#page=12)
give the square class of the determinant on \(H^2(1)\) as the
gradient resultant times \(4^{-20}\), with sign \((-1)^{2\cdot2}=1\).
The fixed hyperplane leaves the same character on \(T\).

For clarity let \(R_j(a,\lambda)\) be the gradient resultant of
\(a x_1^4+\sum_{i<j}x_i^3x_{i+1}+\lambda x_j^4\), normalized on the
ordered coordinate cubes. Set \(u=27/256\). For \(a\ne0\),
\[
 R_j(a,\lambda)=R_{j-1}(0,\lambda)^2(4a)^{3^{j-1}}
                 R_{j-1}(-u/a^3,\lambda),\qquad R_1=4(a+\lambda).
\]
Indeed factor the first partial as \(x_1^2(4ax_1+3x_2)\).
Elimination sets \(x_1=0\) twice and \(x_1=-3x_2/(4a)\) once.
In the last substitution the first partial vanishes, so the remaining
partials are the gradient of the substituted form. The exponent is
the degree of the resultant in the linear equation. Starting at
\(-1\) gives \(u,-u^{-2},u^7\). At \(\lambda=-u^7t\) the square class
is therefore \(1-t\). This holds both over the function field and at
every smooth parameter. In particular over the square cover \(t=1-m^2\)
the determinant is trivial. On an individual square fibre this fixes
\(\epsilon_X\) integrally for every \(\ell\).

By ZQ1 the weight-zero Hodge group on \(T_{\mathbf Q}\) is full SO.
The K3 Mumford–Tate theorem, for example
[Cadoret–Moonen, Theorem 6.6](sources/cadoret-moonen-integral-adelic-mt.pdf#page=16),
gives this same connected Zariski closure over \(\mathbf Q_\ell\).
Indeed an open subgroup of the integral group is Zariski dense in SO.
The sign calculation puts the whole image inside SO. Passing to any
finite extension preserves density, so the fixed lattices do not grow.
We need no prime cutoff for this step.

## Saturation in arbitrary tensor degree

**Lemma ZI3 (orthogonal tensors).**
Let \(A=\mathbf Z_\ell\) for an odd prime, \(F=\mathbf Q_\ell\), and
\(V\) a free rank-21 \(A\)-module with perfect symmetric form \(b\).
For \(r\ge0\), the intersection
\[
 I_r=V^{\otimes r}\cap
 ((V\otimes F)^{\otimes r})^{\mathrm{SO}(b_F)}
\]
is generated over \(A\) by permutations of products of \(b^{-1}\)
and at most one signed basis volume. Its reduction is exactly the
space fixed by the special orthogonal **algebraic group** over the
residue field.

*Proof.* Let \(D_r\) be the indicated span. A pair of volume blocks
on slots \(i_1,\ldots,i_{21}\) and \(j_1,\ldots,j_{21}\) equals
\(\det(b)\) times the signed sum of the matchings
\(i_k\leftrightarrow j_{\sigma(k)}\) using \(b^{-1}\).
This is the determinant identity after evaluating on covectors in
the chosen basis. In degree zero use the empty product.

The lattice \(I_r\) is saturated by intersection with a vector space.
Thus \(I_r/\ell I_r\) embeds in the reduced tensor space. Each of its
elements is fixed after extension to \(\overline{\mathbf F}_\ell\) by
the algebraic group. Indeed the tensor coaction identity over \(F\)
holds over \(A\) since the coordinate ring of \(\mathrm{SO}(b)\) is
flat. To see smoothness, over a square-zero extension a lifted isometry
matrix with symmetric error \(E=g^t b g-b\) is corrected on the right
by \(1-b^{-1}E/2\). Its determinant is then 1 if it reduced to 1,
since 2 is a unit. This gives the infinitesimal lifting criterion.

Over an algebraically closed field of characteristic different from
two, use [Lakshmibai–Raghavan–Sankaran–Shukla, §3 and Theorems
6.0.7–6.0.8(1)](https://arxiv.org/pdf/math/0604321#page=27).
Polynomial invariants on copies of the vector representation are
generated by scalar products and maximal determinants. Their Gram
minors expand in scalar products. One may pad the number of copies to
more than 21 by ignoring extra variables and then setting them to zero.
Identify tensors with multilinear polynomials by the perfect form.
Take the multidegree \((1,\ldots,1)\) part of a polynomial in the
generators. Each surviving monomial uses each slot exactly once.
Maximal determinants correspond to unit multiples of the signed volume,
and pairs reduce by the identity above. There is no polarization
division. Hence already \(D_r\) surjects onto the geometric invariants
after reduction and scalar extension. Since \(D_r\subseteq I_r\),
faithful scalar extension gives \(I_r=D_r+\ell I_r\).
Nakayama's lemma gives equality. This works even for \(r\ge\ell\).

For \(R\) the analogous conclusion follows by localization at all odd
primes and completion. Indeed intersecting a rational subspace with a
finite free lattice is taking a kernel of rational linear equations
with denominators cleared, compatible with flat base change. The same
holds for the invariant subspace by the coaction equations. \(\square\)

### Why residual Galois invariants are different

Let \(q=\ell\) and \(W=T/\ell T\). In degree \(r=22(q-1)\) take
\[
 u_r=\sum_{v\in W} v^{\otimes r}.
\]
It is fixed even by \(\mathrm{GL}(W)(\mathbf F_q)\). Choose a basis
starting with a hyperbolic pair, with the remaining vectors orthogonal
to the pair. Such a pair exists since a nonsingular ternary diagonal
form over \(\mathbf F_q\) has an isotropic vector. Indeed the sets
\(a x^2\) and \(-c-b y^2\) each have size \((q+1)/2\) for nonzero
\(a,b,c\). Pair the resulting vector with a dual vector and subtract
half the latter's norm times the first to make it isotropic.
A word with multiplicities \(2(q-1),q-1,\ldots,q-1\) has coefficient
\((-1)^{21}\) in \(u_r\), by summing powers over the field. Its weight
for the algebraic torus \(\mathrm{diag}(z,z^{-1},1,\ldots,1)\) is
\(q-1\ne0\). Thus \(u_r\) is a residual Tate tensor on \(X^r\) which
cannot lift to an integral Tate tensor. This persists even with the
largest possible residual orthogonal image.

## One ideal for all powers

For the Betti problem use \(A=R\) and cycles over a fixed subfield
of \(\mathbf C\) containing \(\mathbf Q\), including \(\mathbf C\)
itself if desired. For Tate use \(A=\mathbf Z_\ell\) and cycles over
\(K\). Denote the target by \(H_{n,a}\) and the image by \(C_{n,a}\).
All classes here have the indicated Tate twist. Then
\[
 J_X(A):=\{d\in A:d\epsilon_X\in C_{21,21}\}
 =\bigcap_{n,a}\operatorname{Ann}_A(H_{n,a}/C_{n,a}).              \tag{3}
\]

Indeed the integral splitting (2) reduces each Künneth summand to
ambient factors and a tensor of \(r\) primitive slots. Rationally
Hodge or Galois invariance on these slots is precisely SO invariance.
Intersecting with the lattice and using ZI3 gives the generators
integrally. Even \(r\) needs only pairings. Odd \(r\) needs exactly
one volume and is zero for \(r<21\). Hence if \(d\epsilon_X\) is
algebraic then \(d\) times every generator is algebraic by exterior
products and permutation of factors. Conversely take \(n=a=21\).
In fact \(H_{21,21}/C_{21,21}\simeq A/J_X(A)\), generated by
\(\epsilon_X\), since the other summands have fewer primitive slots.
This proves ZI1, including the case \(J_X(A)=0\).

For \(X=S(-3)\) alone, rational algebraicity over \(\mathbf Q\) of
any nonzero vector on the line suffices. Clear coefficients of the
cycle to get an integral cycle of class \(d\epsilon_X\). Primitivity
forces \(d\in\mathbf Z\setminus\{0\}\). Then \(2|d|\) gives the
prime support in (1). Conversely surjectivity over \(\mathbf Q\) at
even one odd prime gives rational algebraicity over \(\mathbf Q\).
Project to the primitive slots using (2). The projection of each
rational cycle is a rational Hodge class, hence a rational multiple
of \(\epsilon_X\), and at least one must be nonzero by comparison.

For comparison, [rStation 102 v1, Theorems A, D and §8](https://rstation.ai/problems/hodge_conjecture/papers/102/v1)
treats the diagonal lattice through transcendental rank and the first
determinant quotient, including bad lattice primes. The index there
concerns gluing to ambient classes. Equation (3) after inverting two
concerns cycle images in all tensor degrees.

## A single multiplier on the square cover

Let \(B'=\mathbf A^1_{\mathbf Q}\setminus\{0,1,-1\}\) with coordinate
\(m\), let \(\mathcal X\to B'\) be the pulled-back pencil and put
\(k=\mathbf Q(m)\). The input needed for ZI2 is

> **(D)** For an embedding \(k\hookrightarrow\mathbf C\) taking \(m\)
> to a transcendental number, the determinant of primitive \(H^2(1)\)
> on the resulting complex fibre is spanned by an algebraic class on
> the 21st power with rational coefficients.

The relative isomorphism of [Zheng, Theorem B and §3](https://hexagonmath.org/pdf/2612.07734v1#page=9)
immediately supplies a rational relative cycle on \(B'\) by splitting
the quadratic cover and including the alternating primitive summand.
In fact the generic conclusion of his Proposition 2.2 suffices.
That argument uses the torus relation \((27,-36,12,-4,1)\), the
compactification comparison and
[Zheng, Dwork preprint, Theorem 16.1](https://hexagonmath.org/pdf/2612.04681v1#page=35).
We retain (D) as an assumption. In particular the flag intersection
of magnitude \(21!\) in that construction measures nonvanishing on
the auxiliary model. It gives no integral normalization here without
tracking the character projections and comparison correspondences.

Here is the passage from (D) alone. Choose an integral cycle after
clearing coefficients. It descends to a finitely generated extension
of \(k\) in \(\mathbf C\). Spread it over a smooth integral finite-type
\(k\)-scheme with this function field, shrinking so its components
are flat of the required dimension. For a fixed auxiliary prime, the
fibrewise cycle class is a section of the smooth proper cohomology
local system. Its geometric generic value belongs to the determinant
line and is nonzero by comparison. These properties persist at every
geometric point because the line is a sub-local system and the base
is connected. Specialize at a closed point, of finite residue degree
\(d\) over \(k\). Transfer to \(k\) gives \(d\) times the geometric
class because the determinant character on \(G_k\) is trivial.
Thus the transfer is nonzero on the line. This uses no descent of
rational equivalences or finite-dimensionality of motives.

Take closures to get an integral cycle \(Z\) on
\(\mathcal X^{21}_{/B'}\) of codimension 21. Restrict by refined
pullback to each fibre. The total space is smooth, and the restrictions
of its global cohomology class give a flat section by smooth proper
base change. In particular the statement holds at the fibres omitted
when spreading. The Betti section belongs rationally to the signed
volume line by comparison at the chosen transcendental point and
parallel transport. Its integral lattice on this line is exactly
\(\mathbf Z\epsilon_X\) at each point, by primitivity. Since
\(B'(\mathbf C)\) is connected, parallel transport preserves the
absolute value of the coefficient. It is the same positive integer
\(M\) on every fibre, computable from **any one** restriction by
\[
                    M^2=-\frac{\deg(Z_2\cdot Z_2)}{4\cdot21!},
                    \qquad X_2=S(-3).                             \tag{4}
\]
Here \(Z_2\) is the pullback at \(m=2\). Equivalently, if the relative
rational class at 2 is \((a/b)\epsilon_X\) in lowest terms and \(N\)
clears its cycle coefficients, then \(M=N|a|/b\). Primes in the
numerator matter. There is no numerical value of \(M\) asserted here.

For each rational \(m\) the restricted cycle is over \(\mathbf Q\).
Comparison at all primes and (3) prove (1). The same proof after
localization gives the Betti assertion since intersection with a
rational subspace commutes with localization. Thus the exceptional
set comes from **one choice of relative cycle**. The argument leaves open whether the smallest possible
set for one special fibre suffices throughout the family.

### A terminating search for the prime set

There is even a search using just the pencil equation. It need not
implement Zheng's correspondences. Its termination uses (D), and its
size makes this a theoretical procedure.

Set \(Y=\mathcal X_k^{21}\) and \(C=(4P)^{\boxtimes21}\) on \(Y^2\),
with \(P\) from (2) on \(\mathcal X_k\). This correspondence has
integer coefficients. Enumerate finite lists of homogeneous equations
in a Segre embedding over the computable field \(k\), in order of
encoding length. Keep subschemes \(A\subset Y\) of dimension 21
and use their top cycles. Compute
\[
           N_A=4^{21}\deg\big(([A]\times[A])\cdot C\big).          \tag{5}
\]
Stop at the first nonzero value. Output the prime divisors of
\(2\sqrt{-N_A/(4\cdot21!)}\).

Indeed \(C\) is self-adjoint and its square acts as \(4^{21}C\).
Thus (5) is the self-intersection of \(C_*[A]\). Apply the relative
correspondence to the closure of \(A\). At \(m=2\) the resulting
class lies in the pure primitive tensor space and is Hodge, hence is
a multiple of the volume by ZQ1 and ZI3. Parallel transport gives
this on the whole base, and the degree at 2 equals the generic degree
by compatibility with restriction. Formula (4) proves that the square
root is an integer and the output works in (1). By (D) and the transfer
above there is a cycle over \(k\) with nonzero volume class. As \(C\)
acts by \(4^{21}\) on that class, at least one of its integral
components has nonzero projection. Its equations occur in the search.

Here are details on computing (5) without a proper-intersection
condition. Expand \(C\) using diagonals and products of linear sections
of the expected dimensions over \(k\). For each resulting subscheme
\(E\) of dimension 42 in the smooth projective 84-fold \(Y^2\), compute
\[
 \deg\big([A\times A]\cdot [E]\big)=
 \sum_{i=0}^{84}(-1)^i\chi\!\left(Y^2,
 \operatorname{Tor}^{\mathcal O_{Y^2}}_i
       (\mathcal O_{A\times A},\mathcal O_E)\right).
\]
In fact the two structure sheaves have Chern characters starting
in codimension 42 with their fundamental cycles, by the proof of
[Stacks, Tag 0FEW](https://stacks.math.columbia.edu/tag/0FEW)
and additivity over generic lengths. Their product in rational
\(K_0\) therefore has Chern character equal to the intersection
zero-cycle. By [Tag 0FEY](https://stacks.math.columbia.edu/tag/0FEY)
and [Tag 0FFF](https://stacks.math.columbia.edu/tag/0FFF) this
determines the product as the corresponding sum of point sheaves.
Taking Euler characteristics gives the identity, since the product
is represented by derived tensor product. For the calculation, use
graded syzygies over the homogeneous coordinate ring of \(Y^2\)
through position 85, tensor with the second module and take homology.
Sheafification is exact. Higher sheaf Tors vanish by regularity.
The resulting graded modules give the Euler characteristics by
evaluating their Hilbert polynomials at zero. These finite operations,
including the dimension test, use Gröbner bases over \(k\).
No search was run.

## Mixed products

Call two members linked when their rational primitive Hodge structures
are isomorphic. By simplicity this is equivalent to having a nonzero
Hodge map. The following uniformity concerns the cycles implementing
these identifications. It does not use (D).

**Proposition ZI4 (uniform correspondences for linked pairs).**
There is an integer \(B>0\) independent of the two rational parameters
such that for each linked pair \(X,Y\) every rational Hodge isometry
\(f:T_{X,\mathbf Q}\to T_{Y,\mathbf Q}\) has \(Bf\) represented on
primitive cohomology by an integral correspondence over \(\mathbf Q\).
A Hodge isometry exists for each linked pair.

### Bounded denominators on lattices

The Hom space is a rational line since the endomorphisms are scalars.
For a nonzero map the adjoint composite is scalar, say \(c\), so the
map is a similitude. Comparing the two Gram determinants \(-4\)
gives \(c^{21}=\det(f_0)^2\) for the initial map \(f_0\) in integral
bases. Thus \(c\) is a rational square. Rescale to an isometry \(f\),
unique up to sign.

Use [Commelin, Theorem 10.3 and Remark 10.4(iii)](https://content.algebraicgeometry.nl/2019-6/2019-6-028.pdf#page=26)
on the direct sum of the twisted second cohomologies and its primitive
summand. The K3 motives are among the abelian motives satisfying
Mumford–Tate, and this category is closed under direct sums and
summands. Thus the connected algebraic Galois group equals the joint
Hodge group after scalar extension. Its invariant Hom line is stable
under the whole Galois group. The resulting scalar on \(f\) has square
one by the form and 21st power one by the two trivial determinants.
Hence \(f\) is Galois equivariant at every prime. This is the odd-rank
argument of [Zheng, Proposition 4.3](https://hexagonmath.org/pdf/2612.07734v1#page=11).

We claim that one integer \(D>0\) makes \(Df\) integral for all such
pairs. Use the [uniform image theorem, (1)–(2)](K3_UNIFORM_IMAGE.md)
with degree bound one. Its hypotheses follow from the individual
full groups. All primitive lattices are isometric by integral parallel
transport in the smooth complex family. Fix a prime \(p\), write
\(V=T_X\otimes\mathbf Z_p\) and put \(U=f^{-1}(T_Y\otimes\mathbf Z_p)\).
These two lattices are stable under the same image and have equal
covolume. Take the least integer \(a\) with \(p^a U\subseteq V\).
Then \(a\ge0\), and the reduction of \(p^a U\) in \(V/pV\) is nonzero.

For all sufficiently large \(p\) the residual image contains
\(\Omega_{21}(\mathbf F_p)\), which acts irreducibly. Here is a direct
check. Up to scalar the form has an orthonormal basis by the finite
field classification, or by pairing nonsquare entries of a diagonal
form and writing every field element as a sum of two squares.
The commutator subgroup contains the sign change on any two axes.
Commute the sign change on \(i,k\) with an even permutation taking
\(i\) to \(j\) and fixing \(k\). It also contains transitive
permutations since the alternating group is perfect. The sign
characters on the axes are distinct and 2 is invertible, so a stable
subspace is a sum of axes. This proves irreducibility. Nakayama gives
\(p^a U=V\), whence \(a=0\).

At each remaining prime the image contains a fixed open congruence
subgroup of the integral SO stabilizer in these coordinates. Its
\(\mathbf Z_p\)-span contains \(p^{e_p}\operatorname{End}(V)\) for
some fixed \(e_p\). Indeed it is Zariski dense in rational SO by
openness, and the linear span of SO is the full matrix algebra, as
one sees over an algebraic closure using the same sign projections
and permutations. Applying the span to a primitive vector of \(p^aU\)
gives \(p^{e_p}V\subseteq p^aU\subseteq U\). Hence we can take
\(D=\prod p^{e_p}\) over this finite set. This argument uses uniform
depth at the small primes as well as irreducibility at the large ones.

### From bounded maps to bounded cycle multiples

Over \(B'_{\mathbf C}\times B'_{\mathbf C}\) use the integral variation
\(\operatorname{Hom}(T_1,T_2)\) of weight zero for the two primitive
lattices. A polarization is \(4\operatorname{Tr}(g^* f)\) on \(f,g\).
Indeed the two primitive polarizations are minus cup product, the
signs cancel, and the factor four clears the inverse Gram denominator.
The tensor \(Df\) has squared norm \(4\cdot21D^2\).
By [Cattani–Deligne–Kaplan, Theorem 1.1](https://arxiv.org/pdf/alg-geom/9402009#page=2)
the space of integral Hodge classes of at most this norm is algebraic
and finite over the base. The equation \(u^*u=D^2\,1\) selects a
union of connected components, since it is locally constant in flat
coordinates. Its image \(P\) is a closed complex algebraic locus
containing every linked rational pair under consideration.

Every complex point of \(P\), even one with larger Picard number,
has the rational Hodge isometry \(u/D\) on the primitive parts.
Extend by matching the hyperplanes. By
[Buskin, Theorem 1.1](https://arxiv.org/pdf/1510.02852#page=2)
the full isometry is algebraic with rational coefficients on this
product of projective K3 surfaces. We explain why the multiples and
field degrees needed at our rational points can be bounded together.

* Spread each such cycle after clearing coefficients over a smooth
  integral scheme \(W\) of finite type over \(\mathbf Q\) mapping to
  \(B'\times B'\). Concretely, take a finitely generated field in
  \(\mathbf C\) containing the parameters and cycle equations and a
  smooth affine model of it. Shrink to make the components flat.
  The original complex point is obtained via the given embedding of
  the function field. The primitive block \(v\) of the correspondence
  satisfies \(v^*v=b^2\,1\) for a positive integer \(b\) throughout
  \(W\). This equality holds at the geometric generic point by
  comparison and is an identity of sections of a lisse endomorphism
  sheaf, using the rational primitive projectors. It therefore holds after base change to \(\mathbf C\),
  including on all geometric components.
* There are only countably many such data over \(\mathbf Q\).
  Their constructible images over \(\mathbf C\) cover \(P(\mathbf C)\)
  and finitely many suffice. Indeed on every irreducible component
  some image is dense and contains a nonempty open subset. Otherwise
  countably many proper closed subsets would cover that component,
  impossible over \(\mathbf C\) by Noether normalization and induction
  on affine dimension. Continue on the proper closed remainder.
  This step imposes no field of definition on \(P\).
* For any one of these finitely many maps over \(\mathbf Q\), rational
  base points in its geometric image have a lift of bounded residue
  degree. On each irreducible component of the image closure choose a
  closed point of the nonempty generic fibre. Its closure in the
  source is finite flat of positive degree over a dense open after
  shrinking, by generic finiteness and generic flatness. Any fibre
  there has a point of at most that degree. Repeat over the closed
  complement by Noetherian induction.

At a linked rational pair choose such a lift of degree \(d\).
Its primitive block is \(\pm b f\) since the Hom space is a line.
The trace down to \(\mathbf Q\) has block \(\pm db f\) by Galois
equivariance, checked on étale realizations and hence on Betti classes.
Take \(B\) a common multiple of the finitely many possible \(db\).
This proves ZI4. After inverting \(2B\), compose with the projectors
(2) on both sides to isolate the pure tensor for \(f\).
The transpose gives its inverse.

**Corollary ZI5 (one prime set for mixed products).**
Under (D), the Hodge and Tate cycle maps for every finite product of
members of the square subfamily, with repetitions, are surjective over
\(\mathbf Z[1/(2MB)]\) and at every \(\ell\nmid2MB\), respectively.
Cycles over \(\mathbf Q\) suffice. For products with no linkage between
distinct members, \(2M\) suffices.

Choose a representative among the factors in each linkage class.
The [Hodge product argument for unrelated representatives](K3_SIMULTANEOUS_BRAUER_GROWTH.md#fixed-primes)
gives the product of their special orthogonal groups. Commelin gives
the same connected algebraic Galois group, and trivial determinants put
the entire image inside it. The isometries of ZI4 identify all other
copies with their representatives, equivariantly and integrally at the
allowed primes. Thus each group factor acts diagonally on its own
slots. On rearranging the slots, the invariant lattice is the tensor
product of the individual invariant lattices. Indeed each is saturated,
hence a direct summand as a module over the coefficient PID. The tensor
product of the summands is therefore saturated, and over the fraction
field one can take invariants one group at a time by expanding in a
basis of the other slots.

Now apply ZI2 to each representative, take exterior products and move
each primitive slot to its desired surface using the algebraic
correspondences. Ambient slots are supplied directly on their own
surfaces. For unrelated distinct members, including the
[separated sequence ZQ2](ZHENG_QUARTIC.md#an-infinite-sequence-using-good-primes-only),
no change of surface is required. This argument proves localized cycle
surjectivity. It does not bound the exponent of the mixed cokernels at
the excluded primes.

## Finite coefficients and the rational test

Here the finite cycle map means the map from
\(\mathrm{CH}^a(Y)\otimes\mathbf Z/\ell^n\) to geometric étale
cohomology, with \(Y\) defined over the indicated field.
[Cadoret–Pirutka, §1.1](https://webusers.imj-prg.fr/~anna.cadoret/TateOb.pdf#page=2)
formulate the rational and integral Tate questions using invariance
in characteristic zero and its integral lattice. Taking invariants
after reduction can add classes.

**Proposition ZI6 (Failure at every finite precision).**

For every odd prime \(\ell\), put \(s=20(\ell-1)\). For any of the
square fibres of ZI1, including \(S(-3)\), the primitive tensor summand
of \(H^{2s}(X_{\overline{\mathbf Q}}^s,\mathbf Z/\ell^n(s))\)
contains a class fixed over \(\mathbf Q\) outside the image of
geometric cycles for each \(n\ge1\). In that summand every
integral \(\ell\)-adic Tate class is algebraic over \(\mathbf Q\),
even when invariance is only required over a finite extension.

*Proof.* The summand is \(M/\ell^n M\), for
\(M=(T\otimes\mathbf Z_\ell)^{\otimes s}\), by the integral Künneth
splitting away from two. Contract \(\ell-1\) pairs in the earlier
\(u_{22(\ell-1)}\) using \(b\). This gives
\[
 w=\sum_{v\in W} b(v,v)^{\ell-1}v^{\otimes s}
   =\sum_{b(v,v)\ne0}v^{\otimes s}.
\]
It is fixed by the finite orthogonal group. Keep the hyperbolic pair
first and diagonalize its complement with diagonal entries \(b_i\).
Take the tensor word of multiplicities
\[
 (\ell-1)(2,\underbrace{1,\ldots,1}_{18},0,0).
\]
For a monomial to contribute to the coefficient after summation over
all vectors, each coordinate must occur with positive exponent
divisible by \(\ell-1\). The two missing
coordinates therefore use the entire degree \(2(\ell-1)\) of the
quadratic form power. With \(a=(\ell-1)/2\) the coefficient is
\[
 (-1)^{21}\binom{\ell-1}{a}(b_{20}b_{21})^a\ne0 \pmod\ell .
\]
This word has weight \(\ell-1\) for the algebraic torus scaling the hyperbolic pair inversely.
By ZI3 and the density over each number field, \(w\) has no invariant
integral lift over any finite extension.

For any lift \(\widetilde w\in M\), take
\(w_n=\ell^{n-1}\widetilde w\bmod\ell^n M\). This is well defined,
fixed and of order \(\ell\). A cycle with this projected class would
have an integral projected class \(y\in M\) fixed over a finite
extension, since the cycle is defined over one. A cycle with finite
coefficients can first be lifted by lifting its integer coefficients.
Then \(y/\ell^{n-1}\in M\) is fixed and reduces to \(w\), impossible.
On the other hand \(s\) is even, so ZI3 expresses every integral Tate
tensor in \(M\) by pairings alone, realized by (2). By construction
\(w_{n+1}\) reduces to zero at level \(n\). The examples do not form
a compatible system. \(\square\)

**Corollary ZI7 (One fixed class for both rational conjectures).**

Fix \(X=S(-3)\) and use the same primitive volume \(\epsilon_X\)
on \(X^{21}\) at every prime. The following are equivalent.

1. The rational Hodge conjecture fails on some power of \(X\).
2. The rational Tate cycle map fails on some power over some number
   field for some prime.
3. No nonzero integral multiple of \(\epsilon_X\) is represented by
   a cycle over \(\mathbf Q\).
4. For infinitely many odd \(\ell\), the reduction of \(\epsilon_X\)
   is outside the mod-\(\ell\) cycle image over \(\mathbf Q\).
5. For every odd \(\ell\), that reduction is outside even the
   geometric cycle image over \(\overline{\mathbf Q}\).

In case of failure the line on \(X^{21}\) witnesses both failures,
for Tate over every number field and at every prime.

*Proof.* A complex cycle representing a nonzero multiple specializes
to a cycle over a number field with the same class. Indeed spread its
components flatly over a smooth connected variety over
\(\overline{\mathbf Q}\) and take a closed point. The class on the
constant smooth proper family is locally constant, as in the
specialization argument for (4) above. Trace to \(\mathbf Q\) multiplies the
class by the degree because the determinant character is trivial.
Conversely a nonzero multiple over \(\mathbf Q\) suffices for all
powers by the rational pairing and volume argument of (3), also at
two since the rational projector (2) is then available over
\(\mathbf Q_2\). For any number field and any prime, if the line is
hit by a linear combination of cycle classes, at least one cycle has
nonzero projection by \(P_X^{\boxtimes21}\). The projector is a rational
algebraic correspondence. Each Betti projection is Hodge, hence in
\(\mathbf Q\epsilon_X\) by full SO in degree 21, and comparison
preserves the projection. Clear denominators
and trace as before. This proves the equivalence of 1–3.

If \(d\epsilon_X\) is algebraic for \(d\ne0\), reduction and division
work at every odd prime outside the divisors of \(d\). Conversely
one successful geometric reduction gives, over a finite extension,
an integral cycle whose projection is nonzero modulo that prime and
therefore nonzero rationally, since (2) is integral there. Trace after
passing to rational coefficients, where the extension degree is
invertible. This gives \(3\Rightarrow5\Rightarrow4\Rightarrow3\).
The argument does not assert any of 1–5. For the proposed cycle
in Zheng's Theorem B the orientation field is already \(\mathbf Q\)
since \(1-(-3)=4\). Its construction is a separate input. \(\square\)

## Scope of verification

The saturation, exact obstruction and uniform correspondence arguments
are written deductions. The fixed-fibre input ZQ1 has its own
[trace computation and limits](ZHENG_QUARTIC.md#checks-and-limits).
The additional mixed argument uses the internal uniform image theorem
with its stated endomorphism input. Independent review remains open.
The cycle conclusions ZI2 and ZI5 require (D). Auditing the comparison
in the Dwork determinant construction remains separate from deriving
the uniformity here. Neither a minimal exceptional set nor surjectivity
at 2 is claimed.

ZI6 and ZI7 use no generic determinant cycle. Review the torus weight,
division of an invariant lift and the field of definition of the
projected cycle. None of the equivalent failures in ZI7 is established.
