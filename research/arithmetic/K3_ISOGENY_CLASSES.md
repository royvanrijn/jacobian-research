# Polynomial uniformity of arithmetic K3 isogeny classes

Fix \(\overline{\mathbb Q}\subset\mathbb C\). Write \(T_X\) for the integral
orthogonal complement of the geometric Picard lattice in \(H^2(X,\mathbb Z)\), with
its Hodge structure and cup product. A **similarity** is a rational Hodge
isomorphism multiplying the pairing by a single rational scalar. The scalar
is positive by restriction to the period plane.

**Theorem (Uniform similarity count).**

For every complex projective K3 surface \(X\) and integer \(D\ge1\), let
\(\mathcal S_D(X)\) consist of the geometric isomorphism classes of K3
surfaces \(Y\) admitting a model over some number field of degree at most
\(D\) with \(T_{Y,\mathbb Q}\) similar to \(T_{X,\mathbb Q}\).
Let \(\mathcal H_D(X)\) allow any rational Hodge isomorphism on the
transcendental parts, with no pairing condition. Then
\[
             \#\mathcal I_D(X)\le \#\mathcal S_D(X)\le \#\mathcal H_D(X)
                 \le P(D)\le P(1)D^{A_*}.                         \tag{1}
\]
Here \(\mathcal I_D(X)\) imposes multiplier one. The polynomial and exponent
in (10) below are absolute and computable. No hypothesis on \(X\)'s field
of definition, Picard rank, endomorphism field or reduction is needed.
The count forgets models, twists, markings and maps. Complex isomorphism
of two projective varieties over \(\overline{\mathbb Q}\) suffices for
geometric isomorphism, by spreading an isomorphism and its inverse over a
finitely generated algebra and specializing at a closed point.

This gives [Valloni, Conjecture 1.4](https://arxiv.org/pdf/2206.02560#page=3)
as a written deduction using the geometric endomorphism theorem below.
Valloni's Theorem 1.6 proves finiteness for fixed \(X\) with integral Hodge
endomorphism ring \(\mathbb Z\), and the paragraph following it points to
the isogeny estimate and uniform Kuga–Satake strategy. For uniformity we
use one small-field member as the reference. On its abelian variety we
bound both the **kernel** and the **pullback Riemann form** of a map to
each target. This retains the polarization needed to recover the K3 data.

## Arithmetic inputs

Use the [fixed-level lift](K3_UNIFORM_POLARIZATIONS.md#one-lift-at-fixed-level)
and [degree theorem](K3_UNIFORM_POLARIZATIONS.md) with
\[
 \begin{gathered}
 n=2^{28},\qquad g=n/2,\qquad M=n^2,\qquad c=2\cdot3^{784},
 \qquad a_j=\operatorname{ack}(6,j+9),\\
 B=g^{56}n^M(a_g cD)^{a_g},\qquad
 Q_*=3^{40}\cdot4\cdot25^{19}\cdot3^{16000}B .
 \end{gathered}                                                    \tag{2}
\]
For each counted \(Y\), \(|\det\operatorname{Pic}(Y)|=|\det T_Y|\le B\),
and we may choose a primitive invariant ample class of square at most
\(Q_*\). We need only the geometric class for counting. The lift uses the
chosen primitive polarization class and costs relative degree at most \(c\).
Its abelian variety has dimension \(g\). We take the homology convention
throughout, dualizing uniformly if necessary.

The arithmetic estimate used in (2) and again on a **product** is
\[
  0<D_{\rm reg}(\operatorname{End}_{\bar F} Z)
           \le (a_j e)^{a_j}\quad
  (Z/F\ \text{abelian},\ \dim Z=j,\ [F:\mathbb Q]\le e).          \tag{3}
\]
Here the absolute discriminant uses the trace of left multiplication
on the rational endomorphism algebra. This is the first branch of
[Alpöge–Anonymous–Claude, project 01, UniformEndRings](sources/alpoge-project-01/AbelianVarietyEndomorphismRings.lean),
using Mathlib's Ackermann function. See the [statement and bridge comparison](K3_UNIFORM_POLARIZATIONS.md#the-endomorphism-input)
and [Sutherland's checks](https://math.mit.edu/~drew/alpoge-anon-claude/further/index.html#AbelianVarietyEndomorphismRings).
We use only the discriminant clause. In particular we need no control on
the change of basis to a small matrix representation of the abstract order.
The proof below also gives a reduction with any upper bounds in (3) in
dimensions \(g,2g\). With bounds \(U_j(e)\), replace \((a_g cD)^{a_g}\)
in (2) by \(U_g(cD)\) and take \(V(e)=(2n)^{2M}\sqrt{U_{2g}(e^2)}\)
in (5). Thus even qualitative Coleman finiteness suffices for qualitative
uniformity, since finitely many orders have bounded discriminants.
This argument uses neither an abelian height bound nor a Shafarevich counting theorem.

## The full Clifford lattice

Write \(L=U^2\oplus E_8^3\), even unimodular of signature \((26,2)\),
with bilinear form \(b\), quadratic form \(q(v)=b(v,v)/2\) and Clifford
lattice \(C=C(L,q)\). Write \(L_x\) for left multiplication.
The lift has \(H_1=C\) with complex structure \(J=L_{e_1 e_2}\) for an
oriented orthogonal frame of quadratic values \(-1\) on the negative period
plane. Use the same orientation convention for all periods. The embedding
of \(T_Y\) in \(L\) is primitive with form **minus** cup product, as in
[the discriminant comparison](K3_UNIFORM_POLARIZATIONS.md#two-discriminant-comparisons).
In particular its rational orthogonal complement in \(L\) is of Hodge
type \((0,0)\) after the twist by \(1\).

**Lemma (Principal normalization).**

On every such torus the form
\[
 E(x,y)=\pm m^{-1}\operatorname{Tr}_{C}(L_{x j y^*}),\qquad
 m=2^{14},\qquad j=(u_1-v_1)(u_2-v_2),                            \tag{4}
\]
is principal with the sign chosen so that \(E(x,Jx)>0\) for \(x\ne0\).
Here \(u_i,v_i\) are the standard isotropic pairs of the two hyperbolic
planes, and \(*\) reverses products.

*Proof.* Before division this is the Riemann form of the fixed-level
construction. We check that division gives an integral perfect pairing,
including at two. Over \(\mathbb C\), \(C_{\mathbb C}\simeq M_m(\mathbb C)\)
by the exterior algebra representation for 14 hyperbolic planes.
Thus \(t(z)=m^{-1}\operatorname{Tr}_C(L_z)\) is ordinary matrix trace.
For \(z\in C\) it is rational and an algebraic integer, since the eigenvalues
in the matrix representation occur in the integral regular representation.
So \(t(C)\subseteq\mathbb Z\).

In an orthogonal rational basis \(w_i\) of \(L_{\mathbb Q}\),
\(t(xy^*)\) on the ordered Clifford monomials is diagonal with entries
\(m\prod_{i\in I}q(w_i)\). Every nonconstant monomial has zero trace
by conjugation by a basis vector, inside its support for even length
and outside for odd length. The absolute Gram determinant is
therefore \(m^n\prod_i|q(w_i)|^{n/2}\). For a basis change \(U_0\) from
an integral basis, the change on monomials has absolute determinant
\(|\det U_0|^{n/2}\), by the exterior powers on the associated graded.
Since \(\prod_i|q(w_i)|=2^{-28}|\det U_0|^2\), the absolute determinant
in the integral basis is \(m^n 2^{-14n}=1\). Right multiplication by
\(j\) is an integral automorphism since \(j^2=-1\). This proves the claim.
Only the underlying abelian variety is needed over the small field.
We may use (4) over \(\mathbb C\). \(\square\)

**Lemma (Similar periods).**

Any two of these full Clifford abelian varieties for similar
transcendental structures are isogenous over \(\mathbb C\).

*Proof.* Put \(V=T_{Y,\mathbb Q}\) with quadratic form minus half
the cup square, \(t_0=\dim V\), and \(U'=V^\perp\subset L_{\mathbb Q}\).
For a similarity \(\psi:V\to V'\) of multiplier \(\lambda\), use
[Varesco, Proposition 3.1, Lemmas 3.2–3.3](https://arxiv.org/pdf/2304.02519#page=11).
On even words the map
\[
 v_1\cdots v_{2k}\longmapsto
       \lambda^{-k}\psi(v_1)\cdots\psi(v_{2k})
\]
respects every Clifford relation, since replacing two consecutive equal
factors by their quadratic value cancels one factor of \(\lambda\).
The inverse comes from \(\psi^{-1}\). The frame \(\psi(e_i)/\sqrt\lambda\)
is oriented by Hodge compatibility, so the map intertwines the two
complex structures. No square root is needed over \(\mathbb Q\).

For the change of representation, ordered monomials give
\(C(L_{\mathbb Q})=C(V)\otimes C(U')\) as vector spaces with complex
structure acting by left multiplication on the first factor.
Right multiplication by any rational \(v\in V\) with \(q(v)\ne0\)
identifies \(C^+(V)\) with \(C^-(V)\) and commutes with the complex
structure. Hence the full rational realization consists of
\(2^{29-t_0}\) copies of the even realization, on **both** sides.
This includes \(t_0=2\). Clearing denominators of the resulting rational
isomorphism gives a complex isogeny by
[Milne, I, Theorem 2.9](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf#page=20).
We require no extension of \(\psi\) to \(L\), no integral comparison of
the two decompositions and no bound on these denominators. \(\square\)

## Changing the transcendental pairing

**Lemma (Independence up to isogeny).**

The full Clifford abelian varieties are isogenous even given only
an isomorphism of rational transcendental Hodge structures.

*Proof.* Transport the second quadratic space to the first by the given
Hodge isomorphism, and write \(b_0,b_1\) for the two polar forms in
our negative convention. Both are negative definite on the same real
period plane and positive definite on its common Hodge complement of
type \((1,1)\) before twisting. Write
\[
                         b_1(x,y)=b_0(ax,y).
\]
The endomorphism \(a\) is rational, self-adjoint for \(b_0\) and commutes
with the Hodge circle by invariance of both forms. It preserves the
two real summands and acts by a positive scalar on the period plane
since it commutes with rotations and is self-adjoint there. Changing
the signs of both forms on that plane makes them positive definite,
so \(a\) is diagonalizable with all eigenvalues positive.
Compare [van Geemen, §§4.1–4.3, 4.7 and 5.1](https://arxiv.org/pdf/math/0609839#page=13)
on changing a polarization by a totally positive element in the real
multiplication case.

Take the splitting field \(K\) of the characteristic polynomial of
\(a\) evaluated at \(x^2\). All roots are real. Interpolation on the
distinct eigenvalues gives \(u=p(a)\) over \(K\) with \(u^2=a\).
For each embedding \(\sigma:K\to\mathbb R\), \(u^\sigma=p^\sigma(a)\)
is still self-adjoint, still squares to \(a\), and still commutes with
the **original** Hodge circle. Hence
\[
                 b_0(u^\sigma x,u^\sigma y)=b_1(x,y).
\]
On the plane it acts by a nonzero real scalar of either sign, so
preserves the orientation. Thus the induced even Clifford isomorphism
\(U\) from form 1 to form 0 over \(K\) has every coefficient conjugate
\(U^\sigma\) intertwining the same two complex structures. Here we
conjugate the coefficients in rational monomial bases, never the period.

For a rational basis \((\alpha_i)\) of \(K\), write \(U=\sum_i\alpha_i U_i\)
with rational matrices \(U_i\). The embeddings matrix
\((\sigma(\alpha_i))_{\sigma,i}\) is invertible by separability.
Each \(U_i\) is therefore a real linear combination of the \(U^\sigma\)
and intertwines the complex structures. Some rational combination
is invertible, since the determinant polynomial is nonzero at
\((\alpha_i)\) and \(\mathbb Q\) is infinite. We have descended an
isomorphism of rational vector spaces with complex structure. It need
not respect Clifford multiplication. The equal multiplicities and
denominator clearing from the preceding proof now apply. \(\square\)


## A short isogeny in the geometric Hom lattice

The next argument works in any dimension \(g\ge1\), writing \(n=2g\)
and \(M=n^2\). All Hom and End groups in it are geometric. For a complex
abelian variety \(Z\), let \(\Delta(Z)\) be the absolute discriminant of
its endomorphism ring for the pairing
\(\beta(x,y)=\operatorname{Tr}_{H_1(Z)}(xy)\).
Consider two principally polarized complex abelian varieties
\((A,\lambda_A),(B',\lambda_{B'})\) whose underlying varieties admit
models over fields of degrees at most \(e\), where \(e\ge1\).

We record the exact input needed for their product. It has a model over
the compositum of degree at most \(e^2\). Every complex homomorphism
of these abelian varieties descends to \(\overline{\mathbb Q}\). Indeed
spread the map as a homomorphism over a connected finite type base and
specialize at a closed point. Its restriction to each finite torsion
group is constant, and torsion is dense. By (3) and the
[regular to homology trace comparison](K3_UNIFORM_POLARIZATIONS.md#two-discriminant-comparisons),
\[
 \Delta(A\times B')\le (2n)^{4M}(a_{2g} e^2)^{a_{2g}}\le V(e)^2,
 \quad
 V(e)=(2n)^{2M}a_{2g}^{a_{2g}}e^{a_{2g}} .                       \tag{5}
\]
Indeed on each complex matrix block of size \(s\) the trace coefficient
changes from \(s\) to a homology multiplicity at most \(2n\), raised
in the determinant to the power \(s^2\). The sum of those powers is at
most \(4M\). No field of definition of a chosen isogeny enters (5).

**Proposition (Small map and polarized targets).**

If \(A\) and \(B'\) are isogenous, there is an isogeny \(f:A\to B'\)
satisfying
\[
  \operatorname{Tr}_{H_1(A)}(f^\dagger f)\le W,\qquad
  \deg f\le W^g,\qquad
  W=(nM)^2 M^M V(e) .                                             \tag{6}
\]
For fixed \((A,\lambda_A)\), the number of geometric principally polarized
targets in this unpolarized isogeny class, under the same field bound,
is at most
\[
                        W^{g(M+1)}(1+2W)^M .                     \tag{7}
\]
One may replace \(V(e)\) everywhere by any common upper bound at least
one for the square roots of the product discriminants.

*Proof.* Use \(f^\dagger=\lambda_A^{-1}f^\vee\lambda_{B'}\).
It is integral and bijects the two Hom lattices. On real homology it
is adjoint for the positive metrics \(E(x,Jy)\), since \(f\) commutes
with the complex structures and the polarized adjoint is the adjoint
for the alternating forms. Thus
\(\langle f,h\rangle=\operatorname{Tr}(f^\dagger h)\) is integral and
positive definite on \(\mathcal H=\operatorname{Hom}(A,B')\), with norm
the real Hilbert–Schmidt norm. Define covolume in the real span.

The four matrix blocks of the product endomorphism ring split integrally.
For \(\beta\) the two diagonal blocks pair separately, and the off-diagonal
ones pair only with each other. In a basis \(f_i\) and its reverse basis
\(f_i^\dagger\) the mixed matrix is the positive Gram matrix \(G\). Hence
\[
 \Delta(A\times B')=\Delta(A)\Delta(B')(\det G)^2,\qquad
 \operatorname{covol}(\mathcal H)^4
           =(\det G)^2\le\Delta(A\times B').
\]
The two diagonal determinants are nonzero integers in absolute value
by the same positive pairing and integral involution. This is the
principal case of the volume calculation in
[Gaudron–Rémond, Propositions 2.9 and 2.11 and p. 2068](https://lmbp.uca.fr/~gaudron/art13.pdf#page=11).
Compare the [mixed determinant in the Brauer argument](UNIFORM_K3_BRAUER.md#one-determinant-for-the-projection-and-the-graph).
For arbitrary polarizations the two directional volumes can differ.
For instance multiplying just the target polarization of a fixed pair
by \(k\) multiplies the squared norm by \(k\) without changing the order.
For bounded polarization degrees there is still an estimate. If the
reverse Hom lattice has rank \(r\) and the target polarization has
degree \(d\) as an isogeny, its reverse Gram matrix has entries in
\(d^{-1}\mathbb Z\), since \(d\lambda_{B'}^{-1}\) is integral. Thus the
reverse covolume is at least \(d^{-r/2}\). In arbitrary integral bases
the absolute mixed determinant is the product of the two covolumes
(the adjoint is an isometry between the real spans). Its square is
at most \(\Delta(A\times B')\) by the same block formula, so the forward
covolume is at most \(d^{r/2}\sqrt{\Delta(A\times B')}\).
With (4) we have the sharper fourth root above.

For clarity, a rank \(r>0\) Euclidean lattice of covolume \(v\) and
minimum at least one contains \(r\) independent vectors of lengths at
most \(r^{r/2}v\). Choose successively a shortest vector outside the span
of its predecessors, with nondecreasing lengths \(\ell_i\). Use orthonormal
coordinates adapted to this flag. The open box
\(|x_i|<\ell_i/\sqrt r\) contains no nonzero lattice vector, by considering
the last nonzero coordinate \(j\). Such a vector would lie outside the
preceding span with norm less than \(\ell_j\).
Half the box injects modulo the lattice, so
\(\prod_i\ell_i\le r^{r/2}v\). This proves the assertion.

Here \(1\le r=\operatorname{rk}\mathcal H\le M\) and the minimum is
at least one by integrality. Thus there are independent \(u_i\)
with \(\|u_i\|\le M^{M/2}\sqrt{V(e)}\).
They span rationally, so the determinant on first homology
\[
                       \det\left(\sum_i z_i u_i\right)
\]
is a nonzero polynomial of degree \(n\), since some isogeny exists.
It cannot vanish on \(\{0,\ldots,n\}^r\), by univariate interpolation
successively in each variable. A nonvanishing choice gives a full-rank
homomorphism, hence an isogeny with norm at most
\(nM\,M^{M/2}\sqrt{V(e)}\). This does not require simplicity. On the
square of a non-CM elliptic curve the matrix units can all be short
and singular, while the two diagonal units sum to the identity.

The principal metrics give homology lattices of covolume one
(\(\det E=\det J=1\)). Thus the absolute determinant in orthonormal
bases is the lattice index \(\deg f\). With singular values \(\sigma_i\),
\[
 \deg f=\prod_i\sigma_i\le\|f\|^{2g},\qquad
 \|f^\dagger f\|=\left(\sum_i\sigma_i^4\right)^{1/2}
                  \le\sum_i\sigma_i^2=\|f\|^2\le W .
\]
This proves (6). The endomorphism \(f^\dagger f\) determines the pullback
\(f^\vee\lambda_{B'}f=\lambda_A f^\dagger f\).
The integral Rosati lattice of \(\operatorname{End}(A)\) has minimum at
least one, so disjoint open balls of radius \(1/2\) give at most
\((1+2W)^M\) possible pullbacks. These are polarizations as homomorphisms,
with no choice of line bundle representative.

For degree \(k\) the kernel is a subgroup of
\(A[k]\simeq(\mathbb Z/k)^n\), generated by at most \(n\) elements
by lifting to \(\mathbb Z^n\). Counting ordered tuples gives at most
\(k^M\) choices. Summing for \(k\le W^g\) costs at most \(W^{g(M+1)}\).
The kernel determines the quotient and quotient map up to isomorphism
([Milne, I, Remark 8.12](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf)).
Pullback by that map is injective on polarizations, since it is invertible
on rational homomorphisms to the dual and Hom is torsion-free.
This proves (7). \(\square\)

[Rémond, Theorem 1.1 and Proposition 2.13(2)](https://www-fourier.univ-grenoble-alpes.fr/~remond/8573.pdf#page=11)
already obtains polynomial isogeny degree control from a discriminant
bound for all pairs in a field-isogeny class. The argument here uses just
the given geometric product and controls the norm for the given principal
forms. Degree alone would allow unbounded pullbacks, even for the
degree-one shears on a product of two copies of an elliptic curve.
Indeed the matrices with rows \((1,k),(0,1)\) give distinct transpose
products for the product polarization.

## Recovering the K3 surfaces

Return to (2) and the principal realization (4). We adapt the
[projector and discriminant argument](HYPERKAHLER_SHAFAREVICH.md#the-trace-determinant-without-reduction-hypotheses)
and [integral extension count](HYPERKAHLER_SHAFAREVICH.md#counting-the-geometric-fibers)
to the full representation. The first step follows the projector packing
in [Goel, Theorem 3.1, Step 3](https://hexagonmath.org/pdf/2612.01120v1#page=12).
We need to recover only the transcendental Hodge lattice from the projector.

**Lemma (Polarized geometric fibre).**

One fixed principally polarized target accounts for at most \(F_0\)
integral transcendental Hodge lattices up to isometry, where
\[
                        F_0=(1+12g)^{M^2}.                        \tag{8}
\]
For each such lattice, at most
\[
         F_1=Q_*(1+2R)^{190}(Q_* B R^{19})^{22},
         \qquad R=20^{20}Q_* B                                  \tag{9}
\]
geometric K3 pairs with ample class of square at most \(Q_*\) occur
under the discriminant bound in (2).

*Proof.* Write \(H\) for the integral homology of the fixed target and
\(\mathcal E=\operatorname{End}_{\mathbb Z}(H)\) for **all** integral
linear maps. Via any polarized identification with the Clifford torus,
transport \(i:L\to\mathcal E,\ v\mapsto L_v\). Its image is saturated
by evaluation at \(1\) and the ordered monomial basis. For
\(\beta(x,y)=\operatorname{Tr}_H(xy)\), cyclicity and the Clifford relation give
\(\beta(i(v),i(w))=g\,b(v,w)\).
Thus the trace-orthogonal projection \(\pi\) onto \(i(L_{\mathbb Q})\)
has \(g\pi\) integral. Indeed the coordinates of \(g\pi(x)\) are the
trace pairings of \(x\) with the images of a \(b\)-dual basis, integral
by unimodularity.

This projection is also orthogonal for the Hilbert–Schmidt metric on
\(\mathcal E_{\mathbb R}\) defined using \(E(x,Jy)\). In fact
the \(E\)-adjoint of \(L_v\) is \(L_v\) by trace cyclicity and \(v^*=v\)
in (4). Its metric adjoint is \(J^{-1}L_v J\), again in the vector
subspace since conjugation preserves the period plane and fixes its
orthogonal complement. Thus the subspace is closed under metric adjoint,
so the two orthogonal complements coincide.

Consequently \(g\pi\) has Hilbert–Schmidt norm \(g\sqrt{28}\) as
an operator on \(\mathcal E_{\mathbb R}\). Two distinct such operators
on the same polarized target differ by an integral self-adjoint operator
\(S\), so their squared distance is
\(\operatorname{Tr}_{\mathcal E}(S^2)\in\mathbb Z_{>0}\).
Packing in dimension \(M^2\) gives (8) since \(2\sqrt{28}<12\).

The rational image of the projection intersected with \(\mathcal E\)
recovers \(i(L)\), with form \(\beta/g\). It also recovers the full
Hodge structure. Conjugation by \(\cos\theta+\sin\theta\,J\) on this
image is the Hodge circle of the twisted lattice. In Clifford coordinates
it rotates the period plane by twice the angle and fixes its orthogonal
complement. For instance, \(e_1\) maps to \(\cos(2\theta)e_1+
\sin(2\theta)e_2\) by direct multiplication. The whole circle distinguishes
the two Hodge lines by their opposite characters.
The integral orthogonal complement in \(i(L)\) of the integral fixed
vectors is \(T_Y\) with reversed sign and Tate twist, by the primitive
embedding and Lefschetz \((1,1)\) as in (2). Undoing these two conventions
determines one integral Hodge isometry class per projector.

Fix that \(T=T_Y\), now with cup product. In \(N=\operatorname{Pic}(Y)\)
let \(h\) be the chosen ample class, \(s=h^2\) and \(K=h^\perp_N\).
The index of \(\mathbb Z h\oplus K\) in \(N\) is at most \(s\),
by pairing with \(h\) modulo \(s\). Thus \(|\det K|\le sB\).
For the positive lattice \(-K\) of rank \(k=21-\operatorname{rk}T\le19\)
the short vector argument above gives \(k\) independent vectors of
squared lengths at most \(k^k sB\le R\) when \(k>0\).
Use the empty list when \(k=0\). The rank is fixed by \(T\).
The integral Gram entries have absolute value at most \(R\), giving
at most \((1+2R)^{190}\) matrices. There are at most \(Q_*\) choices of \(s\).

Write \(K_0\subseteq K\) for their span over \(\mathbb Z\).
The data specify \(T\oplus\mathbb Z h\oplus K_0\) including its Hodge
structure and distinguished vector. The lattice has absolute determinant
at most \(B Q_* R^{19}\) by Hadamard. Each possible integral \(H^2\) is
an overlattice inside the dual and is determined by a subgroup of the
discriminant group. Every such subgroup has at most 22 generators by
lifting to the dual lattice. Counting tuples gives the last factor of (9).
Only realized data matter. Equal data induce a Hodge isometry on integral
second cohomology carrying one ample class to the other, so
[global Torelli, Huybrechts, Chapter 7, Theorem 5.3](https://www.math.uni-bonn.de/people/huybrech/K3Global.pdf#page=135)
gives an isomorphism of pairs. \(\square\)

## Putting the bounds together

If \(\mathcal H_D(X)\) is empty there is nothing to prove. Otherwise
choose **one counted member** \(Y_0\) and use its lift as \(A\). Every
other \(Y\) has rational transcendental Hodge structure isomorphic to
that of \(Y_0\) by composition. The two Clifford comparisons above
place every lift in the same unpolarized abelian isogeny class. Both
underlying abelian varieties have fields of
degree at most \(e=cD\). In particular the product costs at most
\(c^2D^2\), even if \(X\) has no model of degree at most \(D\).
Use (7) for all these fields together, then (8) and (9), and forget \(h\).
This gives (1) with
\[
 \begin{aligned}
 P(D)&=W^{g(M+1)}(1+2W)^M F_0 F_1,\qquad W=W(cD),\\
 A_*&=\big(g(M+1)+M\big)a_{2g}+1261a_g .
 \end{aligned}                                                       \tag{10}
\]
Indeed \(W\) has degree \(a_{2g}\), \(B,Q_*\) have degree \(a_g\),
and \(R\) has degree \(2a_g\). The degree in (9) is
\((1+190\cdot2+22(2+19\cdot2))a_g=1261a_g\).
All coefficients are nonnegative. Taking \(C=P(1)\) and \(A=A_*\)
gives the claimed polynomial estimate. \(\square\)

## Scope of verification

The constants are computable in the recursion-theoretic sense and far
too large for numerical use. This is an internal written proof using
(3) as an imported theorem. The retained Lean statement, proof bridge
and external check report were inspected without a local replay.
The full K3 deduction has no formal verification or independent review
here. The main review points are the chosen integral period lift at
level three, the normalization at two, the geometric product, the descent
for changing forms and reconstruction from a single projector. No priority
claim is made.
