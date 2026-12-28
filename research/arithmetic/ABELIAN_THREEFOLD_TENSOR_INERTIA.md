# The unramified orthogonal factor of an abelian threefold

Let \(p\) be prime and \(V=A[p](\bar K)\) for an abelian threefold
over a number field. In the tensor case write
\[
             V=U\otimes W,\qquad \dim U=2,\quad \dim W=3,
             \qquad G_K\longrightarrow
             \operatorname{GL}(U)\otimes\operatorname{GO}(W).
\]
Here \(W\) has a nondegenerate symmetric form. Its projective action
is intrinsic to the decomposition. In odd dimension every orthogonal
similitude \(w\) with multiplier \(\nu\) is uniquely a scalar
\(\det(w)/\nu\) times a special orthogonal element. Absorb the scalar
into \(U\) and denote the resulting action on \(W\) by \(\tau\).

**Theorem (Threefold uniformity with an unramified alternative).**

For every \(d\) there is a \(B(d)\) with the following property.
Let \([K:\mathbb Q]\le d\), \(\operatorname{MT}(A)=\operatorname{GSp}_6\)
and \(p>B(d)\). Either the image contains
\(\operatorname{Sp}_6(\mathbb F_p)\) or there is a tensor decomposition
as above over \(\mathbb F_p\) such that
\[
   \operatorname{PSL}_2(\mathbb F_p)\ \subseteq\
   \tau(G_K)\ \subseteq\ \operatorname{SO}(W)(\mathbb F_p)
                        \simeq\operatorname{PGL}_2(\mathbb F_p).
                                                                    \tag{1}
\]
The representation \(\tau\) is unramified at **every finite place of
semistable reduction**, including the places above \(p\).
For a prescribed \(m\ge1\), increasing the cutoff in terms of \(d,m\)
gives the same containment on \(G_L\) for every \([L:K]\le m\),
with unramifiedness wherever \(A_L\) is semistable.

In particular the residual conclusion of [Goel, Conjecture 8.1](https://hexagonmath.org/pdf/2612.04096v3#page=19)
holds uniformly for **everywhere semistable threefolds over
\(\mathbb Q\)** with full Mumford–Tate group. It holds more generally
when \(A\) becomes everywhere semistable over an \(L\) of bounded
degree admitting no finite Galois extension unramified at all finite
places with either group in (1). For \(\mathbb Q\) the exclusion follows
from Minkowski's discriminant bound. The general bounded-degree
conjecture remains open in this argument.

The [toric, modular and additive tests](ABELIAN_THREEFOLD_TENSOR_TESTS.md)
also give uniformity over \(\mathbb Q\) with at most one additive
prime below 127 and semistability everywhere else. They isolate the
exact component-group exceptions for toric ranks one and two, even
above \(p\), and give a weight-two modular form in the tensor case.

[Bisatt–Lombardo, v3, §§5 and 9.5–9.7](https://arxiv.org/pdf/1508.01293#page=33)
use relations on eigenvalues at a good place to test the tensor and
symmetric-fifth cases. A uniform small witness of that kind is not
assumed here. The invariant is a **matrix algebra** in endomorphisms,
with its trace projector. The two Hodge weights allow the whole grading
to be carried by \(U\). Integrality forces the full conjugation module
on \(\operatorname{End}(W)\) to have height zero. This also constrains
wild inertia, which a test on eigenvalues alone would miss.

## The local calculation

**Proposition (Inertia on a tensor factor).**

Let \(A\) be semistable over a finite extension \(L/\mathbb Q_p\)
of absolute ramification index \(e\), and \(p>\max(11,3e+1)\).
If \(A[p]\) has a Galois-stable \(2\)-by-\(3\) tensor structure over
\(\mathbb F_p\), then inertia acts trivially on the projective
three-dimensional factor. Here no form on the factors is needed.
Moreover the image cannot normalize a principal
\(\mathfrak{sl}_2\) acting by \(\operatorname{Sym}^5\), even over
\(\overline{\mathbb F}_p\).

### From semistability to six Smith exponents

We give the rank-six adaptation of [Goel, §§4.1–4.3](https://hexagonmath.org/pdf/2612.04096v3#page=9)
to specify the lattice and the action used. Let \(k\) be the residue
field, \(\pi\) a uniformizer, \(L_\infty=L(\pi^{1/p^\infty})\) for
compatible roots, \(R=k[[u]]\), \(P=k((u))\). Frobenius \(\varphi\)
modulo \(p\) is the \(p\)-power map. There is a matrix
\(B\in M_6(R)\cap\operatorname{GL}_6(P)\) with exponents
\[
                           0,0,0,e,e,e                              \tag{2}
\]
and, over \(P^{\rm sep}\), a comparison from \(B\varphi\) with
scalar \(G_{L_\infty}\)-action on coefficients to scalar Frobenius
on \(V^\vee\otimes P^{\rm sep}\) with diagonal Galois action.

Here are the inputs and the determinant check. The rational Tate
module is semistable of weights in \([0,1]\), with the cyclotomic
weight positive, by [Gunton, v3, Example 3.4](https://arxiv.org/pdf/1812.07936v3#page=12).
Use [Liu, revised manuscript, §2.1, Theorem 2.1.1 and Remark 2.1.2(1)](https://www.math.purdue.edu/~tongliu/pub/latticesnew2.pdf#page=4)
for the prescribed lattice. It is the module of Frobenius-compatible
forms on a free rank-six Kisin module over \(W(k)[[u]]\) restricted
to \(G_{L_\infty}\). Its linearized matrix \(\widetilde B\) has
cokernel killed by the Eisenstein polynomial \(E(u)\) of \(\pi\).
Thus its determinant is a unit times \(E^r\) for \(0\le r\le6\).
The cokernel is torsion-free over \(\mathcal O_L\) since reduction
of the matrix modulo \(p\) remains injective, so there is no
\(p\)-torsion. It is free of rank \(r\) by localizing at \((E)\).
Reduction gives \(r\) exponents \(e\) and the other exponents zero.

In Liu's notation the ring of values of the forms is the intersection
of the completed unramified integer ring with the Witt vectors of
the integral tilt. Reduction embeds its quotient by \(p\) in
\(P^{\rm sep}\), since vanishing there allows division by \(p\) in
both rings. The action identifies \(G_{L_\infty}\) with \(G_P\)
compatibly on residue fields by the field of norms, as in
[Bartlett, v2, §1.1 and proof of Proposition 4.1.5](https://arxiv.org/pdf/1811.10260v2#page=10)
(the setup there allows ramification). Reducing a basis of forms
gives independent rows over \(\mathbb F_p\) satisfying
\(\varphi(C)=CB\), where \(B=\widetilde B\bmod p\). Indeed a form
divisible by \(p\) on every basis vector is divisible as a form.
A shortest row dependence over \(P^{\rm sep}\), normalized to have
one coefficient 1, would by Frobenius and cancellation of \(B\)
have all coefficients fixed by Frobenius. Thus \(C\) is invertible
and evaluation yields the indicated comparison.

The determinant of the Tate lattice is cyclotomic cubed by the
rational polarization. For a reduced nonzero cyclotomic solution
\(z\), with Frobenius multiplier a unit times \(u^e\) by Liu,
Example 3.2.3, the ratio \(\det C/z^3\) lies in \(P^\times\).
Consequently \((r-3)e\) is divisible by \(p-1\), hence zero.
This proves (2).

### Transporting the algebra

Work on the dual, which preserves the tensor shape and inverts and
transposes the factors. Take the trace-orthogonal projector onto
\[
                    \mathcal A=\operatorname{End}(U^\vee)\otimes1 .
\]
The restricted trace form is three times the ordinary matrix pairing.
The projector is Galois fixed. Transport it by the comparison to
an operator \(Q\) on \(M_6(P)\). Galois descent gives the field \(P\),
and, writing \(D_B=\operatorname{Ad}(B)\), we have
\[
           QD_B=D_B\varphi(Q),\qquad
           p b\ge b-2e,\quad b=\min_{i,j}v_u(Q_{ij}).              \tag{3}
\]
Indeed \(D_B\) and its inverse have entries of valuation at least
\(-e\). Thus \(b\ge0\). The image in \(M_6(R)\) is a direct summand
of rank four with perfect trace form, since \(Q\) is self-adjoint
and idempotent. It is a unital algebra by saturation and the generic
identity.

After extending \(k\) to \(\bar k\) this algebra is integrally
conjugate to \(M_2\otimes1_3\). To see this, split off the scalars by
trace. Every traceless \(X\) satisfies \(X^2=(\operatorname{tr}X^2/6)1\)
by the generic identity. The trace form on this complement is perfect.
Choose an element of unit norm, then another orthogonal to it of unit
norm, by reduction and lifting. Scale by square roots of units so that
\(X^2=Y^2=1\). Polarization gives \(XY=-YX\). The idempotents
\((1\pm X)/2\) split the lattice into two summands interchanged by
\(Y\), hence of rank three. In the resulting bases \(1,X,Y,XY\)
span the standard algebra, which is saturated of the same rank.

Under this basis change \(B\) becomes \(B'=T^{-1}B\varphi(T)\).
It normalizes the standard matrix algebra by (3), so has shape
\(a\otimes b_3\) over \(\bar k((u))\). Indeed automorphisms of a
matrix algebra are inner by transporting matrix units, and the
centralizer is the other matrix algebra. The basis change can be made over one finite
constant extension of \(P\) by the square-root construction. Hence
both factors can be taken over that extension by the matrix-unit
argument. Write the two sets of Smith exponents as
\(x_1\le x_2\) and \(y_1\le y_2\le y_3\), allowing negative integers. Their six pairwise sums give (2).
If both lists vary there are at least three distinct sums.
If the first list is constant all multiplicities are even. Hence
\(y_1=y_2=y_3\). In particular \(\operatorname{Ad}(b_3)\) on the
centralizer is integral with integral inverse.

On that rank-nine centralizer the resulting Frobenius is \(D\varphi\)
with \(D\in\operatorname{GL}_9(\bar k[[u]])\). It has a full basis
of fixed vectors over the unramified constants and power series.
For the constant term solve \(v=D(0)v^{(p)}\). These equations
have \(p^9\) simple solutions over \(\bar k\), since after multiplying
by \(D(0)^{-1}\) the leading monomials are the separate \(p\)-th
powers and the Jacobian is invertible. An \(\mathbb F_p\)-basis of
solutions is linearly independent over \(\bar k\) by the shortest
dependence argument. Positive coefficients are determined successively
since \(\varphi(u)=u^p\). All coefficients lie in one finite residue
extension, as do the chosen bases above (square roots lift after
enlarging the constants once). The comparison therefore identifies
the fixed basis with vectors in \(\operatorname{End}(W^\vee)\)
fixed by inertia of \(G_{L_\infty}\). Indeed comparison carries
Frobenius-fixed vectors to matrices over \(\mathbb F_p\), and the
inertia action on the unramified coefficient field is trivial. This proves
trivial projective action there, including its wild part.

### Returning from the uniformizer tower

Let \(N=L^{\rm ur}\) in an algebraic closure. The tower
\(N(\pi^{1/p^\infty})/N\) contains no nontrivial finite Galois
subextension in this range. Indeed \(N\) lacks \(\mu_p\) since
\(e<p-1\), and \(X^p-\pi\) is Eisenstein. Its root field of degree
\(p\) cannot be normal since it would contain \(\mu_p\), of
nontrivial degree dividing \(p-1\). Thus \(\pi\) is not a \(p\)-th
power in \(N(\mu_{p^n})\), an abelian extension of \(N\).
Over this cyclotomic field adjoining \(\pi^{1/p^n}\) has cyclic
degree \(p^n\) (a proper subgroup of the root multipliers would
fix \(\pi^{1/p}\)). The splitting group over \(N\) is consequently
the semidirect product of the translations by the cyclotomic group,
the latter lifted to fix the chosen root by equality of the degrees.
The normal closure of that stabilizer contains all translations,
by commuting with a cyclotomic element nontrivial modulo \(p\).
This proves the assertion at each finite stage.

The kernel on inertia of the projective action is normal in \(G_N\)
and contains \(G_{NL_\infty}\). Its fixed field is finite over \(N\)
and inside the tower, hence trivial over \(N\). This completes the
tensor assertion.

### The symmetric fifth

For the principal algebra use the same projector argument. On the
standard \(\mathfrak{sl}_2\) triple \(H,X,Y\) the trace values
\(\operatorname{tr}H^2=70\), \(\operatorname{tr}(XY)=35\) are units.
For a finite coefficient extension use \(P\otimes_{\mathbb F_p}k_1\)
with Frobenius \(\varphi\otimes1\), and take the minimum in (3)
over all components. Over \(\bar k\) the arrows permute components.
The integral Lie summands are all conjugate to the standard one.
Indeed choose an element \(H\) of unit norm and scale to
\(\operatorname{tr}H^2=70\). The generic characteristic identities
give weights \(5,3,1,-1,-3,-5\) and adjoint weights \(2,0,-2\)
(evaluate on a diagonal element in the two-dimensional model).
They are distinct within each list modulo \(p\), so interpolation
splits the weight lines integrally. The zero adjoint line is generated
by \(H\). Generators \(X,Y\) of the two opposite lines pair by a
unit, so trace invariance permits normalization \([X,Y]=H\).
For a top vector \(v\), the relations
\(XY^jv=j(6-j)Y^{j-1}v\) for \(1\le j\le5\) give the full integral
lowering basis. Each Frobenius arrow now normalizes this algebra,
so is scalar times a symmetric fifth. Indeed every automorphism of
split \(\mathfrak{sl}_2\) is induced by \(\mathrm{GL}_2\) (diagonalize
the image of \(H\) in the two-dimensional model and adjust the root
lines by diagonal conjugation), and the module centralizer is scalar.
Smith exponents on the symmetric fifth form an arithmetic progression
by applying it to Smith decomposition. No translate gives (2).
This finishes the local proposition.

## The finite image in dimension six

We include the group reduction to handle arbitrary cyclotomic index
and descent of the tensor structure. The following asymptotic argument
uses characteristic-zero representation theory.

**Lemma (Six-dimensional alternatives).**

Let \(p_i\to\infty\) be primes and
\(H_i\subseteq\operatorname{GSp}_6(\mathbb F_{p_i})\). Suppose that
for each fixed \(r\), eventually every subgroup of \(H_i\) of index
at most \(r\) acts absolutely irreducibly. Then eventually each \(H_i\)
has at least one of the following properties.

1. It contains \(\operatorname{Sp}_6(\mathbb F_{p_i})\).
2. It normalizes a principal \(\mathfrak{sl}_2\) over the algebraic closure.
3. It preserves a tensor structure as in (1) over the prime field.

*Proof.* Suppose there is a sequence of exceptions. Take a nonprincipal
ultraproduct of the algebraic closures with their distinguished matrix
subgroups. The resulting field is algebraically closed of characteristic
zero. Let \(H\) be the resulting subgroup and \(J\) the identity
component of its Zariski closure. Then \(J\) acts irreducibly. In
fact a proper nonzero invariant subspace would have
\(H\)-orbit of size at most the number of components. This transfers
to the finite groups because a basis and representatives of the
finite orbit give matrices of sequences, and failure of orbit containment
on a set in the ultrafilter would supply a sequence of violating group
elements. The stabilizers contradict the hypothesis. This same transfer
of polynomial equalities, inequalities and quantified matrix conditions
will be used below.

The unipotent radical is trivial by irreducibility, and connected
central elements act by scalars. The semisimple derived group acts
irreducibly and symplectically. Its rank is at most three. Over the
algebraically closed field the possibilities for its Lie algebra
and module are
\[
  (\mathfrak{sp}_6,6),\qquad
  (\mathfrak{sl}_2,\operatorname{Sym}^5),\qquad
  (\mathfrak{sl}_2\oplus\mathfrak{sl}_2,2\otimes\operatorname{Sym}^2).
\]
Here is the small dimension check. For a simple factor the Weyl
dimension formula is increasing in the dominant coordinates. In
types \(A_2,A_3,B_2,G_2,B_3,C_3\) the fundamental dimensions are
respectively \((3,3),(4,6,4),(4,5),(7,14),(7,8,21),(6,14,14)\)
up to order. In \(A_2\) the two sixes are dual symmetric squares,
not self-dual, and the mixed weight already has dimension eight.
In \(A_3\) the six is an orthogonal exterior square. In \(A_3,B_2,C_3\)
the minima for sums of two fundamental weights with repetition are
\(10,10,21\) respectively. Type \(A_1\) gives the fifth power.
For several factors the dimensions have to be two and three and
the representations self-dual, leaving just the last case.

In the principal case \(H\) normalizes the derived Lie algebra.
Existence of a change of basis to the standard principal algebra
and normalization by all group elements transfer to a set in the ultrafilter.
In the product case \(H\) preserves the two-dimensional factor's
matrix algebra. Indeed the two simple ideals cannot be interchanged.
On one ideal the module restricts to three copies of the standard
two-dimensional module, on the other to two copies of the irreducible
three-dimensional module. The first ideal generates \(M_2\otimes1\) as a unital
associative algebra. This is the **unique** normalized subalgebra
conjugate to \(M_2\otimes1\). Any such algebra is normalized by \(J\)
and gives a factorization into projective actions of degrees two and
three. On Lie algebras these actions lift by traceless representatives.
The original derived action is the tensor action, since the difference
is scalar and a semisimple algebra has no characters. Both factors
must act irreducibly as modules. The two-dimensional one uses just one
simple ideal, and the three-dimensional one also uses just one since
three is prime. Faithfulness forces different ideals. Their dimensions
on restriction distinguish them, so the first generates exactly the
same subalgebra. Further, it is stable under symplectic adjoint, since
the first Lie ideal is skew-adjoint.

Existence, uniqueness and adjoint stability transfer because the
conjugating matrix witnesses the condition on subspaces and
normalization is tested on all group elements. On a set in the
ultrafilter the unique algebra is therefore stable under coefficient Frobenius. Row reduction descends it to the prime
field. It is central simple of dimension four, hence split by the
finite division ring theorem. Matrix units give \(V=U\otimes W\)
over this field. Adjoint stability makes the form a tensor product.
Indeed the induced adjoint on \(M_2\) is conjugate to transpose in
the sense \(x\mapsto C^{-1}x^t C\), by innerness of automorphisms.
The Gram matrix is then \(C\otimes D\) by the centralizer identity.
The relation \(C^t\otimes D^t=-C\otimes D\) gives opposite symmetries,
and dimension three rules out a nondegenerate alternating form on \(W\).
Every element of \(H_i\) is a tensor product because it normalizes
the algebra. Since it preserves the alternating form up to scale,
equality of nonzero pure tensors forces a similitude on each factor. Over the finite field \(\operatorname{SO}_3\simeq
\operatorname{PGL}_2\) via the adjoint on traceless matrices with
the determinant form. Indeed ternary forms are similar over finite
fields of odd characteristic, and the faithful action has the full
order \(p(p^2-1)\).
By [Faber, Theorem D](https://arxiv.org/pdf/1112.1999v4#page=4)
the projection contains \(\operatorname{PSL}_2(\mathbb F_p)\) or
has a subgroup of index at most 60 fixing a line on the three-space
over the algebraic closure. Indeed a projective point stabilizer
fixes a nilpotent line in the adjoint module, and cyclic, dihedral
and exceptional groups are handled as in the
[surface argument](ABELIAN_SURFACE_ADELIC_IMAGE.md#the-two-places-at-a-split-prime).
A fixed line contradicts absolute irreducibility. This yields case 3.

Finally suppose \(J^{\rm der}=\operatorname{Sp}_6\). We explain
why this forces finite containment. By
[Larsen–Pink, Theorem 0.4](https://people.math.ethz.ch/~pinkri/ftp/LP5.pdf#page=2)
a prime-to-\(p\) subgroup in degree six has an abelian subgroup of
absolutely bounded index, which is impossible here. For \(p>11\)
let \(L_i\) span the truncated logarithms of all elements of order
\(p\). The logarithms are nonzero nilpotents in
\(\mathfrak{sp}_6\) since the group elements are unipotent isometries
and adjoint takes their logarithms to their negatives. The spans over
\(\overline{\mathbb F}_p\) are stable under \(H_i\). Their ultraproduct is a nonzero \(J\)-stable subspace of
\(\mathfrak{sp}_6\), hence the full algebra by simplicity. Thus
on a set in the ultrafilter we have 21 independent logarithms \(N_j\).

The product \(\prod_{j=1}^{21}\exp(t_jN_j)\), in this order, takes
the prime-field grid into \(H_i\cap\operatorname{Sp}_6\), since each
factor is a power of its unipotent. Choose 21 matrix entries on which
the derivative at zero has full rank. These polynomials of total degree
at most 105 are algebraically independent by formal inversion.
Their monomials of total degree at most \(\lfloor(p-1)/105\rfloor\)
are independent even on the grid, since after substitution their
degrees are less than \(p\). Thus the image has at least
\(\binom{\lfloor(p-1)/105\rfloor+21}{21}\) points. As
\(|\operatorname{Sp}_6(\mathbb F_p)|=p^9\prod_{j=1}^3(p^{2j}-1)\),
the index is bounded absolutely, hence eventually less than \(p\).
The coset action then kills every transvection of order \(p\).
These generate the symplectic group, so the index is one. This
contradicts the exceptional sequence in the last case. \(\square\)

## From the local invariant to a global obstruction

Full Mumford–Tate group gives geometric endomorphism ring \(\mathbb Z\)
by the scalar centralizer. For each fixed \(r\) the
[residual splitting and lifting lemma](ABELIAN_SURFACE_ADELIC_IMAGE.md#uniform-control-of-subspaces-and-maps)
in dimension three, with field degree \(rd\), gives absolute
irreducibility on every subgroup of index at most \(r\) for
\(p>D_6(rd)\). There is a symplectic similitude model at such a
prime. Divide a \(K\)-polarization by the largest \(p\)-power
dividing it in \(\operatorname{Hom}_K(A,A^\vee)\). Its reduction is
nonzero by factorization through \([p]\), hence an isomorphism by
irreducibility. Symmetry and alternation persist by the integral
Weil pairing on Tate modules. The multiplier is cyclotomic.

Apply the six-dimensional alternatives by contradiction to any
sequence with unbounded exceptional primes. Locally at \(p\), adjoining
\(A[4]\) ensures semistability by
[Silverberg–Zarhin, Theorem 3.5](https://www.numdam.org/article/AIF_1995__45_2_403_0.pdf#page=4)
for odd \(p\), with ramification index at most
\(d|\operatorname{GL}_6(\mathbb Z/4)|\). Normalization of a principal
algebra persists on restriction, so the local proposition excludes
case 2 for all sufficiently large \(p\). This leaves case 3 if
the image is small. Its projection retains the simple subgroup after
any extension of relative degree at most \(m<p\), since the index is
at most \(m\) and \(\mathrm{PSL}_2(\mathbb F_p)\) is generated by
elements of order \(p\).

Over such an extension at any semistable place above \(p\), the local
proposition applies directly once \(p>3md+1\) and \(p>11\).
At a semistable place away from \(p\), the Grothendieck criterion
([Silverberg–Zarhin, Theorem 3.3](https://www.numdam.org/article/AIF_1995__45_2_403_0.pdf#page=3))
gives \((g-1)^2=0\) on \(V\) for inertia. If \(g=a\otimes w\) with
\(w\in\operatorname{SO}_3\), all eigenvalues of \(w\) coincide and
must be 1 by the orthogonal pairing and determinant. Restricting to
an eigenline of \(a\) tensored with \(W\) gives \((w-1)^2=0\).
Then \(w-1\) is skew-adjoint since \(w^{-1}=1-(w-1)\), so its rank
is even, and square-zero in dimension three gives rank at most one.
Hence \(w=1\). This proves the theorem.

For a concrete field condition, the conclusion holds for everywhere
semistable models over fields of degree at most \(d\) with root
discriminant at most any fixed \(R<\pi e_{\rm nat}^2/4\), where
\(e_{\rm nat}=\exp(1)\). A finite extension unramified at finite
places preserves the root discriminant, whereas Minkowski in degree
\(n\) gives a lower bound
\((\pi/4)(n^n/n!)^{2/n}\) tending to \(\pi e_{\rm nat}^2/4\).
The degrees in (1) tend to infinity. The same test applies over a
bounded-degree field of semistability with this root discriminant bound.

## What remains for arbitrary fields

One can take \(L=K(A[12])\) with \(m=|\mathrm{GL}_6(\mathbb Z/12)|\).
At each residue characteristic use 4 or 3 prime to it in Raynaud's
criterion. Thus a counterexample sequence requires extensions with
group \(\mathrm{PSL}_2(\mathbb F_p)\) or \(\mathrm{PGL}_2(\mathbb F_p)\)
unramified at every finite place over these \(L\). Their root
discriminants are uncontrolled. Even for \(K=\mathbb Q\) one cannot
apply Minkowski to the original field if the orthogonal factor
ramifies at a place of unstable reduction.

The tensor projector has rank four on a 36-dimensional space. It
distinguishes the normalized \(M_2\) inside
\(\operatorname{End}(V)\) from the full symplectic case, where
the traceless part of that algebra would be a three-dimensional
invariant subspace of the simple adjoint module. It is an element
of \(\operatorname{End}(\operatorname{End} V)\).
The [K3 Clifford argument](UNIFORM_K3_BRAUER.md#integral-spin-factors-over-a-bounded-extension)
has abelian varieties realizing the relevant maps on first cohomology.
Here the matrix algebra is only *stable*, its elements need not be
fixed, and no such abelian realization for the projector is given.
An additional global step must exclude the **occurring** unramified
orthogonal representations compatibly with the other factor and the
threefold. Mere existence of an abstract unramified quotient would
not give a counterexample.

Independent review should check the integral matrix units, the fixed
basis and return from \(L_\infty\), and the passage from characteristic
zero to a unique prime-field tensor algebra. The bounds here are
existence bounds apart from the stated local and residual tests.
