# Weil classes on the eightfold domain away from 2, 3, 5 and 7

We work over \(\mathbb C\). Write \(H\) for integral Betti cohomology,
\(D=\mathbb Z[1/210]\), \(K=\mathbb Q(\omega)\) with \(\omega\) a
primitive cube root of unity and \(O=\mathbb Z[\omega]\). Algebraicity
over a ring means membership in the image of the cycle class map with
coefficients in that ring. We allow signed cycles. This is an internal
proof pending independent review.

**Theorem W6 (Eightfolds).**

Let \(A\) run over the entire connected domain in [WT5](WEIL_PRYM_THETA.md) for \(n=4\), with the prescribed
action of \(O\) on the augmentation lattice tensored with a unimodular
symplectic lattice of rank eight. The polarization has type
\((1^4,3^4)\). On **every** member,
\[
 L_A=(\mathbb Q\theta^4+W_K(A))\cap H^8(A)
 \quad\text{is algebraic over }D,
\]
where the complexification of \(W_K\) consists of the two top exterior
lines of the embedding spaces in \(H^1\). On a **very general** member,
every integral Hodge class on every finite power is algebraic over
\(D\). Equivalently, each such class has an algebraic multiple by a
power of 210. For \(L_A\) one exponent works on the whole domain.
Over a finite étale cover of a dense open in level moduli there
are two relative signed cycles whose labelled theta coefficients
of norm one span the Weil lattice over \(D\). We give no numerical
bound on the exponent.

The exceptional classes in this result live on the fibres. The
homomorphism operations of [WT1](WEIL_PRYM_THETA.md) alone cannot
supply them on a very general fibre. The new input to those operations
is a collection of cycles from *labelled* lifts in cyclic subcovers of
a single curve. The triple Pryms alone have at most twelve parameters.

[Severn, Theorem A, §§3–9 and Appendix A](https://hexagonmath.org/pdf/2610.00387v2)
gives the rational split eightfold result, the reflection tuple and
the essential idea of combining cyclic sources via induction of
characters. We use that tuple and its nested intervals. We give a
separate dominance proof by integrating a holomorphic form over a
real torus and replace the rational Lefschetz-class step by maps on
exterior lattices. The resulting prime control requires both the
size of a cyclic period and a way to contract determinants without
multiplying by their factorials. The latter ranks can be far larger
than eight. No priority claim is intended.

## Integral correspondences on Jacobians

On a Jacobian \(J=JZ\) of dimension \(g\) use the curve pairing \(B\)
on \(H^1(J)=H^1(Z)\) and the principal class \(\Theta\).
Write \(x^{[i]}=x^i/i!\). All \(\Theta^{[i]}\) are integrally
algebraic. In fact push forward \(Z^{(g-i)}\) under Abel. Against a
product of \(2(g-i)\) one-forms, the value is their Pfaffian for \(B\).
On the ordered product the assignments of pairs to slots cancel the
ordering degree, and in a symplectic basis this Pfaffian is exactly
the pairing against \(\Theta^{[i]}\). Thus on \(J\times J\) the mixed
class
\[
 P=+^*\Theta-\mathrm{pr}_1^*\Theta-\mathrm{pr}_2^*\Theta
\]
has integral algebraic divided powers, by expanding the three terms.
Compare [Beckmann–de Gaay Fortman, Theorem 1.1, conditions 2 and 5](https://arxiv.org/pdf/2202.05230)
on the Poincaré kernel of a principally polarized abelian variety.

We will use coefficients in a characteristic-zero discrete valuation
ring \(R\) finite over \(\mathbb Z_\ell\), with field of fractions \(F\).
Here and below the \(R\)-image of cycles is the \(R\)-span of ordinary
cycle classes. Three useful operations follow.

* The correspondence \(P^{[k]}\) vanishes on degrees other than \(2g-k\)
  and identifies that degree with degree \(k\). It sends a functional
  on \(\bigwedge^k H^1\) to its exterior dual under the unimodular
  pairing \(B\), up to a sign. Indeed \(P\) is the inverse pairing tensor
  up to sign, and its divided power has matrix the minors of that
  tensor, up to the sign of moving the second entries past the first.
  In a symplectic basis complementary monomials show that the return
  map \(P^{[2g-k]}\) is inverse up to a common sign.
* On degree \(k\) we can apply \(\bigwedge^k T\) for **any**
  \(R\)-linear combination \(T=\sum a_i f_i^*\) of endomorphism
  pullbacks on \(H^1\), killing all other degrees. Apply \(P^{[2g-k]}\)
  followed by \((\sum a_i(1\times f_i)^*P)^{[k]}\) and correct the
  sign. The minors formula gives exactly the exterior action. Expanding
  the second divided power uses products of the individual divided
  powers with coefficients \(\prod a_i^{k_i}\). This also gives
  degree projectors.
* Two degree-\(k\) slots can be contracted by integration against
  \(P^{[2g-k]}\) on their product. On wedges the value is up to sign
  \(\det(B(x_i,y_j))\), by the same complementary minors. There are
  no pairings within either slot.

These operations act on slots of algebraic tensors even when individual
slots have odd degree.

## Primitive cyclic periods

**Lemma W7 (Cyclic source).**

Let \(Z\to X\) be a connected cyclic
cover of smooth projective curves, of degree \(m>2\) prime to \(\ell\).
Suppose all nontrivial inertia has order two. Let \(\chi\) be faithful
with values in \(R\), \(U_\chi=H^1(Z,R)_\chi\) and \(h=\mathrm{rk}\,U_\chi\).
Then \(h\) is even and \(\det U_\chi\subset H^h(JZ,R)\) has an
algebraic generator over \(R\).

Suppose \(X\) has genus \(q\). There are \(2r\) branch points since
the product of the local monodromies is one. On the complement take
the character local system, extended by zero at branch points.
The Euler characteristic is \(2-2q-2r\) by a cell decomposition.
The character is absent in degrees zero and two of \(Z\), so
\(h=2q-2+2r=2d\). For \(h=0\) use 1.

We spell out the construction of
[Schoen, Theorem 2.0 and Lemmas 2.3–2.8](https://www.numdam.org/item/CM_1988__65_1_3_0.pdf)
with a pairing computation. Write \(S=Z^{(h)}\), \(T=X^{(h)}\), and
\[
 S\xrightarrow{b}Y\xrightarrow{}T,\qquad
 Y=Z^h/\bigl(\ker((\mathbb Z/m)^h\xrightarrow{\sum}\mathbb Z/m)
                   \rtimes\mathfrak S_h\bigr).
\]
The finite maps have degrees \(m^{h-1}\) and \(m\). The cyclic map is
unramified except along the incidence divisors \(S_j=b_j+X^{(h-1)}\)
of branch points. Indeed permutation monodromies contribute zero
to the sum and a loop around an incidence divisor contributes the
order-two element. The \(S_j\) have normal crossings, using disjoint
coordinate discs at distinct support points and the constant coefficient
of the monic polynomial of each local divisor.

Pair the branch points. Inside \(|K_X+\sum b_j|\) take the projective
space \(Q\) of differentials with opposite residues in each pair.
If unramified take \(|K_X|\). This is \(\mathbb P^d\), by the residue
sequence (the only relation on all residues is their sum). Each pair
of incidence equations restricts to the same hyperplane, with
nonzero proportional linear forms. These \(r\) hyperplanes are
independent in the sense that their defining linear forms are.
Blow up the intersections of the two divisors in each pair, using
strict transforms. The transform \(Q'\) is still \(Q\), with a fixed
nonzero finite ratio in each exceptional direction, hence misses
every remaining branch divisor. The normalization \(Y'\) of the
pulled-back cover is unramified there since each exceptional
monodromy is zero. It contains \(m\) disjoint lifts of \(Q'\), permuted
regularly. Choose one, \(Q_0\).

For \(r>0\), \(T\) is a projective bundle over the Picard variety,
and \(Q\) has codimension \(r-1\) inside its fibre. The total Chern
class of its normal bundle is \((1+H)^{r-1}\) for the hyperplane
class \(H\). Each blowup divides this by \(1+H\). Indeed the map
from the new normal bundle to the old has cokernel
\(\mathcal O_{H_i}(1)\) on the common hyperplane. In local equations
\(x,y\) for the two divisors, \(y-cx\) on the normal directions
is replaced by \(y/x-c\), multiplying the normal map in this
direction by \(x\). The quotient line is the quotient of the two
incidence normal lines \(\mathcal O(1)\) by the line of the fixed
ratio. Other pairs meet transversely and their incidence lines
are unchanged. Use the resolution by \(\mathcal O\to\mathcal O(1)\)
of this cokernel. For \(r=0\), embed \(T\) in \(X^{(h+1)}\) by
adding a fixed point. The larger Abel fibre is exactly the image
of \(Q\), by Riemann–Roch. Its normal bundle is trivial and the
incidence normal line restricts to \(\mathcal O(1)\) (pull back
the incidence of a different point with the same cohomology class).
Thus in all cases the final normal Chern class is \((1+H)^{-1}\).
In particular \(Q_0^2=(-1)^d\), computed entirely in the smooth locus.

Here is why no additional character line appears in the modification.
Work for the moment over \(F\). On \(Y\), finite quotient cohomology is
invariant cohomology by averaging on the finite fibres. In character
\(\chi\) this gives just
\(\bigwedge^h U_{\chi,F}\) in degree \(h\). All slots must have
character \(\chi\), hence degree one, and permutations act with the
exterior sign. The same holds for the inverse character. Pullback
to \(Y'\) preserves these spaces isomorphically. To see this, on
the base use the character part of the finite direct image. It has
zero stalk on any remaining branch divisor by inertia. On the
exceptional divisor of a blowup, each projective line fibre either
lies over another branch condition or has two branch sections removed.
In the latter case the sheaf is extension by zero of a rank-one
system of monodromy \(-1\) on \(\mathbb C^\times\). Its compactly
supported cohomology vanishes by duality and the circle calculation.
Proper base change along the projective line bundle gives zero on
the exceptional divisor in this character. The exact sequences for
the complements now prove the assertion at each step. This is
[Severn's Lemma 4.4](https://hexagonmath.org/pdf/2610.00387v2),
including when \(4\mid m\). All these cohomology arguments can first
be made over a cyclotomic number field and then extended to \(F\).

Take generators \(\alpha,\beta\) of the exterior lines for \(\chi\)
and \(\chi^{-1}\) over \(R\), paired by determinant one for the curve
pairing. This is possible since the two summands are perfect duals
by the integral character idempotents. Their Abel pullbacks on \(S\)
descend over \(F\) from \(Y\). Indeed on the ordered product the
one-forms in each wedge must occupy distinct slots, since their
pairwise products on \(Z\) have nontrivial character \(\chi^{\pm2}\).
The descended classes pulled up to \(Y'\) will be denoted by \(a,b'\).
Then
\[
 \int_{Y'} a b'=\pm m^{1-h}.
\]
On \(S\) the value is \(\pm1\), by the ordered pairing calculation
above with no internal pairings. Divide by the degree of \(b\) and
use degree one for the modification.

Let \(e_\chi\) denote the cyclic idempotent and \(z=[Q_0]\) the
cohomology class from its Thom class in the smooth locus. Disjointness
and self-intersection give
\(\int_{Y'}(e_\chi z)(e_{\chi^{-1}}z)=(-1)^d/m\).
Since both character spaces are lines, multiplication yields
\[
 \left(\int_{Q_0}a\right)\left(\int_{Q_0} b'\right)=\pm m^{-h}.
\]
Push \(Q_0\) to \(Y\) and over the open away from all incidence
divisors pull back by the finite flat map \(b\), then take cycle
closure in \(S\). The image of \(Q_0\) meets this open densely,
and the pushforward of the resulting cycle is \(m^{h-1}\) times
that image with degree one from \(Q_0\). Flatness on this open follows
from smoothness and equal dimensions. Consequently, after Abel
pushforward to \(JZ\), the two evaluations on \(\alpha,\beta\) lie
in \(R\) and have product
\[
                         \boxed{\ \pm m^{h-2}\ }.                 \tag{8}
\]
Both are units. The correspondence \(P^{[h]}\) converts this
functional to degree \(h\). Project by \(\bigwedge^h e_\chi\)
using the exterior action above. The evaluation on the opposite
line is a unit, so this gives the claimed generator. This argument
never takes the class of a singular inverse image by an assumed
flat map across the branch locus.

## From cyclic covers to a single multiplicity space

**Proposition W8 (Transfer).**

Let a finite group \(G\) act faithfully
on a smooth connected projective curve \(C\), with nontrivial point
stabilizers of order two. Suppose \(\ell\nmid |G|\), and take \(F\)
large enough to split \(G\) and its subgroups and contain the roots
of unity of order \(|G|\). Write
\[
 H^1(C,R)=\bigoplus_\tau E_\tau\otimes M_\tau
\]
for the irreducible representations with stable lattices \(E_\tau\)
and their multiplicity modules. For an irreducible
\(\sigma\not\simeq\sigma^\vee\) the determinant of \(v\otimes M_\sigma\)
has an algebraic generator on \(JC\) over \(R\) for any primitive
\(v\in E_\sigma\). Rank zero means the unit class.

Here are the lattice details. Choose stable lattices by adding all
group translates. Then \(R[G]\to\prod_\tau\operatorname{End}_R(E_\tau)\)
is an isomorphism. The inverse for an elementary matrix in a block
of size \(d_\tau\) uses the transposed matrix coefficient of \(g^{-1}\)
times \(d_\tau/|G|\), by matrix coefficient orthogonality (average
an elementary homomorphism between two representations and apply
Schur's lemma). Thus the matrix units are integral, and their images
split the displayed module with free multiplicity modules. In
particular stable lattices in one irreducible are homothetic, by
applying all matrix units. We can use perfect invariant dualities
between opposite \(E\)'s, including a self-dual block by rescaling
the isomorphism to its dual. The perfect curve pairing pairs opposite
blocks and factors as this pairing times a perfect pairing on the
two \(M\)'s, again by the matrix units. We use a left action on
cohomology, taking inverse pullbacks if needed.

For a subgroup \(B_0\) and a linear character \(\lambda\), put
\(U=H^1(C,R)_{B_0,\lambda}\). For order \(>2\), use W7 on
\(Z=C/\ker\lambda\to C/B_0\). Pullback of curve cohomology identifies
the indicated spaces over \(R\) by trace and averaging, since all
degrees divide \(|G|\). This pullback on degree one is induced by
the norm \(JC\to JZ\) by functoriality of Abel maps. Hence \(\det U\)
has an algebraic generator. For order one or two the character
projector is self-adjoint and its image symplectic. Apply its
top exterior action to \(\Theta^{[\mathrm{rk}(U)/2]}\) to get
a generator, as is seen in a symplectic basis adapted to the
orthogonal summands.

For clarity, the induction identity used here is the integral one
\[
                \sigma=\sum_i n_i\,\mathrm{Ind}_{B_i}^G\lambda_i,
                       \qquad n_i\in\mathbb Z.                    \tag{9}
\]
We recall a proof of Brauer induction to specify the integer issue.
In the ordinary character ring the ideal generated by inductions
from subgroups \(B=A_0\times P_0\) with \(A_0\) cyclic of order
prime to a prime \(p\) and \(P_0\) a \(p\)-group, allowing all
\(p\), is the whole ring. Otherwise take a maximal ideal containing
it. This is evaluation on a group element modulo a prime over some
\(p\), by lying over in the product of cyclotomic integer rings
indexed by conjugacy classes (a finite integral extension of the
character ring). The \(p\)-part of the element can be removed since
its eigenvalues reduce to 1. For the resulting \(p'\)-element \(s\)
use \(A_0=\langle s\rangle\) and a Sylow \(p\)-subgroup of \(C_G(s)\).
The prime-to-\(p\) characters of \(A_0\), inflated to \(B\), span
the indicator of \(s\) on \(A_0\) over the residue field by Fourier
inversion. In the induced values at \(s\) this linear combination
gives \(|C_G(s)|/|B|\), a unit, since every conjugate of \(s\) in
\(B\) lies in \(A_0\). This contradicts the choice of ideal.
Multiplication by any character passes inside induction by restriction.
Irreducibles of a \(p\)-group are induced from linear characters.
Indeed pass to the faithful quotient. If nonabelian, a nonidentity
central element modulo the centre generates with the centre an
abelian normal subgroup acting nonscalarly. Its weight spaces are
transitively permuted, so induce one from its proper stabilizer
and iterate by order. Inflation and tensoring with a cyclic
character preserve this description. This proves (9).

Write \(a_{i\tau}=\mathrm{rk}(E_\tau)_{B_i,\lambda_i}\).
By reciprocity \(\sum_i n_i a_{i\tau}=\delta_{\sigma\tau}\).
We need these multiplicities **without** changing the integral
volumes. Indeed \(U_i\) is the sum of \(a_{i\tau}\) copies of
\(M_\tau\) over \(\tau\), using bases of the character images
in \(E_\tau\), extended to full bases by the projectors.
Pull its generator back by addition from one copy of \(JC\) per
positive-rank slot of this sum. On each factor project to the degree
of the slot and the prescribed copy by the exterior action of matrix
units. A wedge of a concatenated basis goes to the tensor of the
volume elements with coefficient \(\pm1\). Each basis vector can
survive in only one slot. The tensor is algebraic, without asserting
algebraicity of its individual factors.

For \(n_i>0\) take \(n_i\) external copies of this tensor. For
\(n_i<0\) use \(-n_i\) copies for \(\lambda_i^{-1}\), which exchanges
\(\tau\) with \(\tau^\vee\). For each non-self-dual pair the difference
of the counts is now
\(\delta_{\sigma\tau}-\delta_{\sigma,\tau^\vee}\).
For a self-dual block the count is even by (9) modulo two.
Discard zero-rank slots. Pair off the opposite slots, moving the
vectors in their \(E\)'s by matrix units so that the duality on them
is 1, also for self-dual blocks. Contract each pair of rank \(k\)
by \(P^{[2g-k]}\) on \(JC\times JC\), \(g=\dim JC\). This gives a
unit since the determinant pairing on the two multiplicity lattices
is perfect. The single surviving volume can be moved to the prescribed
copy by a matrix in \(R[G]\). This proves W8. In particular its
degree is even, also clear by counting degrees before and after
contraction.

## The sixteen independent period directions

**Proposition W9 (Reflection family).**

The doubled tuple of
[Severn, Appendix A](https://hexagonmath.org/pdf/2610.00387v2)
gives an eight-dimensional multiplicity factor with split rational
Hermitian space over \(K\). Its periods contain an analytic open of
the full sixteen-dimensional marked domain.

The [exact computation](check_weil_transfer.py) uses the ten vectors
in that appendix. Replace each of squared length six by \((2+\omega)/3\)
times itself. Denote the resulting vectors by \(v_i\), all of squared
length two, and write \(B=(\langle v_i,v_j\rangle)\) for their Gram
matrix with conjugation in the first variable. The script checks
integrality over \(O\), rank six, connectedness of the nonorthogonality
graph and a nonreal product \(B_{ij}B_{jk}B_{ki}\).
The reflections \(s_i x=x-v_i\langle v_i,x\rangle\) preserve the
positive definite lattice generated by the \(v_i\), so their group
\(G\) is finite. A nonzero invariant subspace contains some \(v_i\)
by applying \(1-s_i\), and then all, proving absolute irreducibility.
The nonreal product is the trace of
\((1-s_i)(1-s_j)(1-s_k)\), proving that the character field is \(K\)
and the representation is distinct from its dual. No prime
\(\ell>7\) divides \(|G|\). An element of such prime order would
require a primitive eigenvalue of degree \(\ell-1>6\) over \(K\),
since the compositum with \(K\) is the cyclotomic field of conductor
\(3\ell\). We need no classification or exact order computation.

Use the tuple \(s_1,s_1,\ldots,s_{10},s_{10}\) on the twenty-punctured
sphere. The regular cover is connected by generation, with product
one and inertia of order two. Concretely take the covering of the
complement given by this surjection of fundamental groups, with a
marked sheet at a base point, and fill by the maps \(z\mapsto z^2\).
This also gives holomorphic families locally as the disjoint punctures
vary, by pulling the complex structure to the covering and filling
in coordinates relative to each moving section.

Use the multiplicity space for the six-dimensional representation
or its dual, taking the convention in which the local system has
the matrices \(s_i\). The parabolic model of
[Severn, §§7–8](https://hexagonmath.org/pdf/2610.00387v2) can be
seen directly. On the complement take the regular sheet system and
extract the multiplicity for the deck action. The commuting regular
action on sheets gives this local system (the two irreducibles
are exchanged on dualizing). At each puncture the finite direct
image has the invariant stalk, with no higher direct images. Thus
degree one is the kernel of restriction of cohomology on the
complement to the punctured discs, by the low-degree sequence for
the open inclusion. In cocycle coordinates
\(u(xy)=u(x)+\rho(x)u(y)\), the values on the two loops of pair
\(i\) are \(\lambda_{2i-1}v_i,\lambda_{2i}v_i\), since vanishing
locally means lying in the image of \(1-s_i\). Put
\(d_i=\lambda_{2i-1}-\lambda_{2i}\). The product relation is
\(\sum_i d_i v_i=0\). Coboundaries add the same value in each
pair, with ten entries \((\langle v_i,x\rangle)_i\).
Consequently the multiplicity space \(M\) fits into
\[
  0\longrightarrow I=K^{10}/\operatorname{im}B
    \longrightarrow M \xrightarrow{d}\ker B\longrightarrow0.       \tag{10}
\]
Both ends have dimension four.

For each of the seventeen intervals of punctures in the checker,
twist twice around its boundary. They are nested or disjoint.
Let \(J\) index the complete pairs inside and \(t\) the single cut
pair, if present. With \(D_J\) the diagonal indicator, the action is
\(1+N_J\) up to inversion, where \(N_J:M/I\to I\) is
\[
       D_J(2B-B_{:,t} B_{t,:})D_J:\ker B\to K^{10}/\operatorname{im}B. \tag{11}
\]
Omit the correction if there is no cut pair. Indeed a full twist
conjugates the enclosed loops by their consecutive product \(\gamma\),
as seen by dragging the paths from the exterior base point.
Its matrix \(c\) is \(1\) or \(s_t\). The square fixes the tuple
and adds \((1-s_i)u(\gamma^2)\) to each enclosed value. Now
\(u(\gamma^2)=(1+c)u(\gamma)=(1+c)\sum_{j\in J}d_jv_j\).
A starting partial pair acts on the sum by \(c\), absorbed by
\(1+c\), and a partial value itself is killed. Thus there is no
change on the cut pair, giving (11).

Reduce at \((13,\omega-3)\). The Gram rank six there is maximal
already over \(K\) by construction. A unit minor therefore identifies
both the reduced right kernel and the reduced left annihilator
with reductions of free local bases. Evaluating (11) between these
two bases gives seventeen rows of length sixteen. The checker
finds rank sixteen, even deleting interval number eight. Thus
the maps span \(\operatorname{Hom}_K(M/I,I)\) over \(K\).

To interpret this calculation, the corresponding rational group
algebra block is \(M_6(K)\), by the matrix coefficient formula on
the two conjugate representations, adding conjugate coefficients.
The involution \(g\mapsto g^{-1}\) acts by Hermitian adjoint.
Take the projection to the first coordinate in the original
orthonormal ambient basis. The image of an integral multiple
on the Jacobian is an abelian subvariety \(A'\) with its restricted
polarization. Its degree-one rational space is the multiplicity
space over \(K\), up to exchanging embeddings, by the two conjugate
matrix blocks. The dimension is eight. The alternating polarization
with conjugate adjoint determines a nondegenerate Hermitian form
by taking the trace against a fixed purely imaginary scalar, say
\((\omega-\bar\omega)^{-1}\). This convention works on homology
or with the inverse alternating pairing on cohomology.
The operators \(1+N_J\) preserve this form. Their powers imply
that \(N_J\) is skew-adjoint by comparing linear terms. Since
\(N_J N_{J'}=0\), their images pair to zero even with one another.
They span \(I\) by the rank calculation. Thus \(I\) is a rational
maximal isotropic space and the form is split. In particular the
Hodge signature is \((4,4)\), since the two Hodge pieces on one
embedding have opposite definite signs by polarization.

Here is a short way to finish dominance. Realize the nested intervals
by clusters on a line. Recursively place disjoint children in small
discs in the coordinate of the parent, using \(z=c_j+q_j z'\) for
each proper cluster and distinct fixed positions for singletons.
For \(0<|q_j|<\epsilon\) this gives a holomorphic punctured polydisc
of configurations. Turning \(q_j\) once rotates its entire cluster,
giving the indicated full twist. Use the squares of the parameters
to fix the tuple with its marked sheet. The family of covers then
glues by the unique sheet-preserving identifications. The period map
on the universal cover is holomorphic, with these commuting actions
on the local system. The image factor varies holomorphically as well
by its fixed rational idempotent.

A definite Hodge plane is transverse to \(I_\mathbb C\) at the
chosen embedding. Using a fixed complement, write it as the graph
of a matrix \(Z\) from \(M/I\) to \(I\). Each loop translates \(Z\)
by \(\pm N_J\). Thus the sixteen entries of \(dZ\) are single-valued
closed holomorphic forms. On the product of sixteen small circles
for the independent intervals, keeping the other coordinate fixed,
the integral of their wedge is the determinant of their periods,
by the cohomology ring of a torus. This determinant is nonzero
by (11). The differential therefore has rank sixteen somewhere,
which proves W9. The calculation requires neither a choice of signs
for positivity of the twists nor a limiting filtration.

## Matching the lattice and reaching every period

Fix a prime \(\ell>7\). The coordinate projection defining \(A'\)
is in \(\mathbb Z_{(\ell)}[G]\). Indeed the normalized Gram matrix
gives a stable lattice, and more directly all reflection matrices
in the original coordinates have entries in \(O[1/3]\). In the
inverse matrix coefficient formula add the conjugate coefficient
to take the trace to \(\mathbb Q\). The same holds for the central
\(O\)-action on this block. On homology the projection is self-adjoint
and splits the unimodular \(\ell\)-lattice orthogonally. Its image is
exactly \(H_1(A',\mathbb Z_\ell)\), since the subtorus has the
intersection lattice in its rational space. In particular its
restricted alternating form is perfect there. On cohomology restriction
to \(A'\) is projection to the two conjugate copies. Over a splitting
\(R\) as in W8 these are primitive coordinate copies. The matrix-unit
calculation works in the original coordinates at this prime.

By W8 for both representations, the two exterior lines on \(A'\)
therefore have algebraic generators over \(R\). They give the full
Weil lattice after scalar extension. Indeed \(O\otimes R\) splits
étale and the two lines are direct summands in the exterior
decomposition. This descends to algebraicity of the integral Weil
lattice over \(\mathbb Z_{(\ell)}\). For any class test its image
in the quotient by the ordinary integral cycle image. This is a
finitely generated abelian group, and extension from
\(\mathbb Z_{(\ell)}\) to \(R\) is faithfully flat. In particular
the use of matrix units with local coefficients does not require
realizing them as actual morphisms.

Compare with the marked lattice of W6 on homology. It is also
perfect at \(\ell\), and rationally split by the span over \(K\)
of one handle generator from each symplectic pair in the tensor
description of WT2. Both Hermitian lattices are self-dual locally,
since \(O\) is étale here and the trace coefficient above is a unit.
There is a rational \(K\)-isometry matching the two \(\ell\)-lattices.
For each one, intersect a rational maximal isotropic space with the
local lattice. This is a primitive rank-four summand over
\(O\otimes\mathbb Z_\ell\) (use both components at a split prime).
Choose a basis in rational vectors by approximation in the rational
space tensored with \(\mathbb Q_\ell\), since the basis condition is
open. Perfectness gives integral vectors dual to them for the
Hermitian pairing. They too can be chosen rational by approximation
in the affine solution space of the duality equations, defined over
\(K\). Subtract half their Hermitian Gram matrix in the isotropic
directions to make them isotropic as well. This gives rational
hyperbolic bases integral and unimodular locally, proving the claim.

Use this one isometry throughout the marked open of W9, shrinking
to a simply connected chart. It identifies the period domains.
Clear the denominators of the lattice map by an integer prime to
\(\ell\). On corresponding complex tori this gives a \(K\)-linear
isogeny of degree prime to \(\ell\), since it induces an isomorphism
on the \(\ell\)-lattices. It is algebraic by projectivity. Pullback
and pushforward, whose composite is the degree, transfer the full
localized Weil lattice. Thus an analytic open of the target has
algebraic Weil lattice over \(\mathbb Z_{(\ell)}\). Here the open
may depend on \(\ell\).

For precision about extending this open, take the connected smooth
algebraic moduli component with universal family as in WT5, at
level five. On this component the integral Weil plane is a sublocal
system, by the exterior description and saturation. Take all pairs
of signed cycles in codimension four parameterized by finite products
of relative Hilbert schemes, allowing integer coefficients. There
are countably many choices of Hilbert polynomials, coefficients and
irreducible components. On each component the two integral classes
are parallel under transport in the pulled-back local system.
Indeed along a smooth curve this follows by intersecting the flat
families with a parameter fibre in the smooth ambient family, as
in WT5. Any two points in an irreducible parameter space can be
joined by chains of algebraic curves using projective sections and
normalization, or one can use specialization from a dense smooth
open to each point along such a curve. This argument allows the
parameter space to be singular.

Retain components where the classes form a basis of the localized
plane. This condition is invariant under transport, and clearing
denominators prime to \(\ell\) preserves it. Their images are closed
by projectivity and cover the analytic open. Baire's theorem gives
a component mapping onto the entire moduli component, since a
proper closed algebraic subset has empty interior. Thus every
period has the claimed localized generators. No degree of a
parameter cover has been divided out.

The joint lattice \(L_A\) adds just the line of \(\theta^{[4]}\)
locally at these primes, by the index-three calculation of WT2,
which concerns the marked lattice alone. This divided power is
algebraic over \(D\) since \(4!\) is a unit. Finally a class that
vanishes in the cycle quotient localized at every \(\ell>7\)
vanishes over \(D\), by the structure of finitely generated abelian
groups.

There is also a uniform, relative version for the middle lattice.
Repeat the Hilbert argument retaining pairs that are bases of
the Weil lattice **over \(D\)**. Such pairs of integral cycles
exist at every point by clearing denominators of two basis
representatives. On one component mapping onto the whole base
the index in the integral Weil plane is constant and has only
prime divisors in \(\{2,3,5,7\}\). It annihilates the corresponding
plane quotient at every point. Combining with \(4!\) and the
index three gives one power of 210 sufficient throughout for
\(L_A\). Choose a closed point of the generic fibre of that
component. Its finite field extension gives, after normalization
and shrinking the base, a finite étale cover with the two
relative signed cycles \(D_1,D_2\). The universal subschemes are
flat, and one can shrink to keep just their codimension-four
cycles with generic lengths.

In the notation of [WT3](WEIL_PRYM_THETA.md), form
\[
  \sum_{a\in 1+3O} q^{a\bar a}[a]_* D_j,\qquad j=1,2.
\]
Only \(a=1\) contributes at norm one, so the two coefficients
give the desired basis over \(D\). Summing instead over all
nonzero \(a\in O\) kills every coefficient in cohomology. On
the two exterior lines the pushforward acts by \(\bar a^8,a^8\),
and the eighth powers of the six units sum to zero. Thus keeping
the labels matters even on the full-dimensional family.

## Powers with no bound on the number of factors

At a very general period, on every power the rational Hodge classes
are invariant under \(\mathrm{SL}(V)\) acting on the two embedding
spaces by \(V,V^*\), with \(\dim V=8\). Here are details of the
genericity step. Apply the bounded Hodge locus argument of
[WT4](WEIL_PRYM_THETA.md), using
[Cattani–Deligne–Kaplan, Theorem 1.1](https://arxiv.org/pdf/alg-geom/9402009#page=2)
on each even degree twisted to weight zero on each power over the
level component, taking the union of the countably many exceptional
algebraic sets. A remaining Hodge class continues as a flat Hodge
class throughout the marked domain. In particular it restricts along
the marked triple Prym periods of genus-five bases. Its monodromy
orbit there is finite by the bounded norm argument. The connected
monodromy contains \(\mathrm{SL}(V)\) by the lifted twists in WT4
and acts diagonally on powers. This gives the asserted invariance
also over a splitting field \(F\) at \(\ell\), since the equations
for the split special linear action are defined over \(K\). On a
single fibre in this very general set the same argument for
endomorphisms gives \(\operatorname{End}^0(A)=K\), by the scalar
commutants on the inequivalent summands. Thus WT1 applies.

We give the integral tensor argument, since a rational spanning
statement alone could leave additional primes on high powers.
Fix \(\ell>7\) and extend scalars to \(R\) as above. Write \(V,V^*\)
also for the two free \(R\)-summands of \(H^1(A,R)\), identified
as duals by the perfect pairing
\[
           (x,y)\longmapsto\int_A xy\,\theta^{[7]} .
\]
It is perfect because in a basis for the polarization all elementary
divisors are units here. It pairs opposite summands by the conjugate
adjoint condition. The pairing is available on degree-one slots by
pulling back to the diagonal, multiplying by \(\theta^{[7]}\) and
integrating. A generator of each determinant yields the alternating
tensor on eight separate slots by addition pullback and keeping
multidegree \((1,\ldots,1)\). This part is algebraic by inclusion
and exclusion setting subsets of slots to zero, since the total
degree is eight. The tensor has the ordinary signed coefficients
\(1,-1\), without an extra factorial.

First consider an \(R\)-tensor in \(V^{\otimes b}\) invariant over
\(F\). We claim it is an \(R\)-combination of permutations of products
of these alternating tensors. For \(b=0\) use the unit. Otherwise
diagonal matrices require every index in each word to occur equally
often. Order words lexicographically in an ordered basis. In the first
nonzero word each prefix must have at least as many occurrences of
\(i\) as of \(i+1\), for each \(i\). To see this freeze the positions
and entries of all other letters. What remains is an invariant for
the two-letter special linear group. For length \(2s\) the space of
such invariants over a characteristic-zero field has dimension
\(\binom{2s}{s}-\binom{2s}{s-1}\). Indeed on weight zero the raising
operator onto weight two is surjective. Over the reals its transpose
is the lowering operator, injective on positive weight by
\([E,F]=H\) and the standard word inner product. The kernel of raising
on weight zero also lies in the kernel of lowering by the same norm
identity. These rank and kernel statements extend by rational matrices.
The dimension equals the number of balanced words satisfying the
prefix condition, by reflecting through the first violation. Each
of these words is the leading word of a product of two-letter
alternating tensors, pairing each second letter with an earlier
unused first letter. Distinct leading words give a basis, proving
the prefix assertion.

For eight letters group the first occurrences together, the second
occurrences together, and so on. The prefix inequalities put each
group in increasing order. The product of volume tensors in these
slots has that leading word with unit coefficient. Subtract the
appropriate multiple and iterate through the finite word order.
This proves the claim over \(R\).

For mixed tensors embed each dual slot into seven ordinary slots
by contraction with a generating volume tensor. There is an
equivariant retraction by contraction against seven entries of a
dual volume tensor, dividing by a unit times \(7!\), as a basis
calculation shows. The retraction is algebraic on the tensors
just constructed by the diagonal pairings. Therefore all mixed
tensors invariant over \(F\) and integral over \(R\) are algebraic
as degree-one slots. For a power of \(A\) decompose its exterior
algebra into exterior degrees **separately** on the two summands
of each copy. Each degree is at most eight. Lift each exterior
factor to tensor slots by antisymmetrization divided by its factorial,
a unit even if the total degree is large. Apply the mixed result and
pull back diagonally to the required copies, realizing the exterior
products. This yields the original class. Descent at each prime and
then over \(D\) is as above. This finishes W6.

## Remaining integral question and replay

For the middle lattice on the full domain it now suffices to work
at \(2,3,5,7\). These exclusions describe the proof. They do not
establish an obstruction at any of the four primes. At 5 and 7 the
polarization line and index three cause no loss. One specific test
is whether the two primitive volumes on the reflection multiplicity
space can be obtained on a locally matched factor without using
the full group averaging denominators. At 3 one must additionally
control the joint saturation. At 2 the divided polarization class
also requires attention. This argument starts on an open set and
gives no variational theorem from algebraicity at one CM point.

Run `python3 research/arithmetic/check_weil_transfer.py` at the
repository root, with CPython 3.12.3, standard library and assertions
enabled. The embedded data are the ten roots and seventeen intervals
of Severn's Appendix A, pp. 27–28. The internal run at
\(\omega=3\bmod 13\) gave Gram rank six and rank sixteen using rows
1–7 and 9–17. The script also evaluates the double loop word as
an affine action on zero for each of the fourteen cocycle basis
vectors (ten common values and four differences) and compares its
changes with (11) before quotienting by coboundaries. The computation
checks only the indicated finite
linear algebra. A review should reconstruct the cyclic evaluation
(8), the matrix-unit contractions in W8, the passage from twists
to (11), the local marking and the integral generation on powers
independently. No independent replay or formal verification is recorded.
