# Where a twentieth branch point can help at seven

The spare parameter gives a transverse divisor quite easily. Getting a
new Hodge tensor on it is much more restrictive. For the kernel volume
of [W10](WEIL_SYLOW.md) there are **only finitely many candidate
divisors**, all components of an explicit section jump on the pointed
sphere. The list may be empty. An extra isogeny factor requires a larger
jump than the residual determinant test does.

W31 reduces the two ideals on the marked curve with one moving label
to 80 columns. W32 excludes smooth jumps approaching a family of
paired limits with that label still free. W33 classifies local braid
orbits. W34 and W35 exclude two families with nonidentity disc
products. The unrestricted marked-curve test remains open.

Work on a connected finite marking of the smooth twenty-point space in
[W23–W26](WEIL_HURWITZ.md), modulo projective coordinates. Let \(D\)
be the branch divisor on the sphere and \(S\) the marked base. Write
\(X\) for the reflection representation, \(A\) for the eightfold
and \(T\) for parabolic cohomology, with the conventions of
[W13](WEIL_DESCENT.md). The representation \(Y\) defined below has
dimension 120. For a representation \(U\) write
\[
 E_U=(\pi_*\mathcal O_C\otimes U)^G,\qquad
 k_U=h^0(\mathbb P^1,E_U(1)).
\]
Here \(\pi:C\to\mathbb P^1\) is the regular cover, with the action
chosen to give coefficient system \(U\) off \(D\). Equivalently,
\(E_U\) is the bundle of equivariant functions on the cover.
We use both choices of embedding of the Eisenstein field.

**Theorem W27 (Two section jumps).**

Let \(B\subset S\) be an
irreducible algebraic divisor dominating the matched eightfold domain.
At a very general point the following tests apply.

* To improve the W10 valuation by an integral Hodge correspondence
  it is necessary that \(\max(k_Y,k_{Y^\vee})\ge1\).
* The extra copy of \(A\) relevant to that improvement must be sought
  in the rational pair \(T(Y),T(Y^\vee)\). If that pair contains a
  copy, then \(\max(k_Y,k_{Y^\vee})\ge2\). On a side attaining the
  necessary jump there are also at least four summands
  \(\mathcal O(-2)\) in \(E_U\). If the maximum is two, moving just
  one of the twenty points has zero eightfold period derivative
  for at least one choice of point.
* Both kinds of candidate must project dominantly on forgetting
  **each** label. Their conormal must be independent of the sixteen
  eightfold period differentials.

The first jump is a proper closed algebraic locus. Thus one need only
consider its divisorial components, and for the extra copy one can start
with the components of the second jump. No sufficiency is claimed.
The proof occupies W27–W30 below. The checks are internal.

[Severn, Theorem A, Lemma 9.1 and §9](https://hexagonmath.org/pdf/2610.00387v2)
give the rational construction, multiplicity and dominance for the
doubled tuple. We use the period directions of [W9](WEIL_TRANSFER.md).
For the derivative we use the multiplication description of
[Landesman–Litt–Sawin, Proposition 3.6](https://arxiv.org/pdf/2401.13906)
and give its local calculation below. Their large-genus monodromy
theorem does not apply on the sphere. The finiteness argument here
uses section counts, with no bound on the degrees of Hodge loci as
an input.

## One complementary representation suffices

Let \(H_r\) stabilize the first root vector of [W18](WEIL_ROOT_IMAGES.md).
On the right in W26 further average over \(H_r\). This is integral
over \(R=\mathbb Z_7\) since \(7\nmid |H_r|\). It commutes with
\(q=(1-s_1)p_z/2\) since \(H_r\) centralizes the reflection and \(z\)
is central. It fixes the entire chosen \(X\) row, since the negative
line and its dual are fixed pointwise. Thus this smaller lattice is
an integral direct summand, with the same \(M_0\) and \(7M_0\) as
W26. Restriction and extension by the projector give identical tests
on the primitive determinant. These maps come from deck operations
with coefficients in \(R\), also for algebraic correspondences.

In the 756-vector permutation module the right actions of \(s_1,z\)
give scalar permutations of the vectors by \(-1,\omega^2\).
Consequently the smaller coefficient module has one basis line per
root line, with multiplication of the root by a unit acting through
the chosen faithful character of the six units. Over \(K=\mathbb Q(\omega)\)
it is
\[
                         X\oplus Y,\qquad 126=6+120.               \tag{45}
\]
Indeed \(X\) occurs by the root evaluation map. A commuting
endomorphism is determined by the image of the first basis vector.
The first reflection forces its coefficients at all 45 orthogonal
lines to vanish. The 80 nonorthogonal neighbours form one orbit
under the line stabilizer, by the finite check. Equivariance leaves
at most one parameter there and one on the original line.
The commutant thus has dimension at most two even over \(\mathbb C\).
Semisimplicity gives (45) with absolutely irreducible \(Y\).
Its central character distinguishes it from its dual.

A reflection fixes 45 basis lines with sign plus and one with sign
minus, and exchanges 40 pairs. Removing \(X\) leaves negative
multiplicity 40. Hence \(T(Y)\) has rank \(20\cdot40-2\cdot120=560\).
The bundle \(E_Y\) has degree \(-400\), as does \(E_{Y^\vee}\).
Indeed in a coordinate \(x=u^2\) at a branch point its local
frame on the cover is constant on the plus space and \(u\) times
a constant frame on the negative space. Taking the determinant
of the evaluation into the trivial bundle upstairs gives degree
\(-20\cdot40/2\) downstairs. There are no constant sections by
irreducibility. The forms for the opposite representation are the
sections of \(E_Y^*\otimes\omega_{\mathbb P^1}\) by the same local
pairing. Riemann–Roch gives 280 forms on each side.

Take the two conjugate summands together for rational Hodge
statements. In particular a copy of \(A\) anywhere else in the
original complement cannot by itself improve the determinant.
With no copy in (45) the proof of W26 applies to this smaller
summand, even if the discarded part has extra copies. In (43)–(44)
use the projection of the smaller lattice to \(T(Y)\) for \(N_0\).
The restricted \(\delta\) is still onto since the new projector
fixes \(M_0\). Conversely extending by this projector recovers
the original congruence since it preserves the \(X\) projection
of every lift. A solution must therefore give a **nonzero** Hodge
functional on \(\bigwedge^8 T(Y)\) after scalar extension. This
condition alone does not impose its required reduction. As in W26
even a solution of (44) gives valuation seven, with algebraicity
still to be checked.

## A free label and the conormal

If forgetting label \(i\) is not dominant on \(B\), the image
downstairs has dimension 15, since fibres of forgetting have
dimension one. Over a general point of that image, \(B\) contains
a whole component of the fibre of the marked forgetful map.
The connected algebraic monodromy of this fibre is normal in that
of \(S\). Indeed before marking, forgetting is a topological fibre
bundle, by moving the remaining points in disjoint small discs.
In the finite covering, the image of the fundamental group of a
fibre component is the intersection of the marking subgroup with
the kernel downstairs, by path lifting. One can use the full fibre
for monodromy on the smooth open of the divisor, since deleting
finitely many points still surjects on its fundamental group.
Equivalently take a general smooth point of the image and pull
back a neighbourhood where the divisor is a union of fibre
components.

Transport the tuple to the W15 arrangement. The chosen label can
be put first in the repeated cluster. To see the freedom of labels
in the original doubled tuple, equal adjacent letters admit a
stabilizing half twist and letters with product of order three
admit its cube, both exchanging their labels. Doubled blocks
interchange without conjugating their entries. Bringing each block
next to block 1 and transporting back gives transpositions joining
all blocks, since every \(s_1s_j\), \(j>1\), has order three.
Together with the within-block transpositions these generate all
permutations. Passing to markings requires only powers of the
resulting pure loops.

The two-point full twist at the first pair is in the forgetful
kernel. Its logarithm on \(T(X)\) is nonzero by (18), and likewise
on the cluster of \(T(Y)\). Bracketing with each separate simple
algebra of W15 and using normality therefore puts that whole
cluster algebra in the fibre Lie algebra. Indeed the commutator
is nonzero since the logarithm on the cluster is nonscalar and
is zero on its chosen complement. On the conjugate representation
one has the dual action. The separate \(\mathfrak{sl}_8\) on
\(T(X)\) rules out any extra copy in the W26 complement by the
very general tensor argument of W13 applied on \(B\). The separate
\(\mathfrak{sl}_{320}\) on \(S(Y)\) rules out (44) by evaluating
on eight lifts in the cluster. Such lifts exist by (18), since
the cluster projection commutes with coefficient maps and is the
identity on \(T(X)\). An invariant on eight standard arguments
vanishes by the centre. This proves the assertion about forgetting.

At a general smooth point identify the cotangent with
\[
 \mathcal Q=H^0(\omega_{\mathbb P^1}^{\,2}(D))\simeq H^0(\mathcal O(16)).
\]
Write \(\eta\) for a generator of the conormal of \(B\).
Its value at a branch point, in this twisted bundle, is the
coefficient of the simple pole, paired with motion of that label.
Dominance of all the forgetful maps, now generically finite,
therefore says \(\eta(p)\ne0\) at **all twenty** labels.
The eightfold cotangent image has dimension sixteen and maps
isomorphically to \(\mathcal Q/\langle\eta\rangle\), by generic
smoothness of the dominant period map on \(B\). Equivalently
\(\eta\) is nonzero on the redundant tangent line. This last
condition concerns the derivative at a general point of the
divisor, not just at a general point of \(S\).

## The extra isogeny factor

For \(U=Y\) or \(Y^\vee\) put \(E=E_U,\ F=E_{U^\vee}\),
\(V=H^0(E^*(-2)),\ W=H^0(F^*(-2))\). Denote the odd subspace of
\(E_p\) in the frame described above by \(L_p(E)\). This is
intrinsically the kernel of evaluation upstairs. We use repeatedly
the inequality for a subbundle \(J\subset E\)
\[
                 \sum_{p\in D}\dim(J_p\cap L_p(E))\le -2\deg J.    \tag{46}
\]
It is strict for a nonzero proper subbundle of an irreducible
system. Pull back to \(C\), evaluate and saturate inside the
trivial bundle. At a ramification point the saturation adds one
degree per independent odd direction. This follows by reducing
the inclusion to the even and odd frame, whose evaluation has
elementary divisors 1 and \(u\). A subbundle of a trivial bundle
has nonpositive degree, with equality only for a constant subspace
by the Plücker map. Equivariance would make that subspace
\(G\)-invariant. This proves (46), including its weak version for
direct sums.

The period derivative, in cotangent form, is
\[
                       m: V\times W\longrightarrow\mathcal Q.     \tag{47}
\]
It is the contraction of the two vector-valued one-forms. Indeed
the infinitesimal change of a holomorphic differential under a
coordinate gluing vector field is represented in \(H^1(\mathcal O)\)
by contracting with that field, by differentiating a local
primitive. Moving \(p\) by \(a\) gives on the overlap the field
\(\pm a(2u)^{-1}\partial_u\) from \(x-p=u^2\). Serre pairing with
the second differential takes the residue of the contracted
product. Summing over sheets with normalized trace gives, up to a
common nonzero convention factor, evaluation of the coefficient of
the simple pole downstairs. This recovers (47) since movements of
the labels span. In the local frames the twisted pairing has blocks
\(x-p\) on even coordinates and 1 on odd coordinates, up to units.
In particular its image at \(p\) in the dual of the first bundle
is \(L_p(E)\) up to line twists. Off \(D\) the pairing is perfect.
We also have \(F^*(-2)\subset E(18)\), with value at \(p\) in
\(L_p(E)\), directly from the same frames.

**Proposition W28 (A four by four block).**

Suppose the copy in
W27 exists. For one of \(U=Y,Y^\vee\), let \(k=k_U\) and \(t\) be
the number of \(\mathcal O(-2)\) summands of \(E\). Then \(t\ge4\)
and \(k\ge2\). More precisely, for the rank \(r\) of the off-diagonal
pairing specified below one has
\[
\begin{array}{c|rrrrr}
 r & 0 & 1 & 2 & 3 & 4\\ \hline
 \text{lower bound on } k &2&8&14&20&25 .
\end{array}                                                       \tag{48}
\]

At a very general point on \(B\) take the constant local Hodge
maps witnessing the copy, as justified by W13 on the divisor.
The very general \(A\) is simple with endomorphism algebra \(K\)
by the full special linear action. On the \(A\)-isotypic part,
the coefficient \(K\)-action is by matrices over \(K\). Splitting
this quadratic action over \(K\) gives a copy with the two
\(K\)-actions agreeing or conjugate. Indeed the two idempotents of
\(K\otimes_{\mathbb Q}K\) split the space of maps from \(A\).
Take its polarization orthogonal complement, preserved by \(K\)
because its adjoint acts by conjugation. This gives projections
\(P:V\to V_1,\ Q:W\to W_1\) onto the two four-dimensional spaces of
forms of that copy. Write \(V',W'\) for their kernels.

Mixed products in (47) are multiples of \(\eta\) since the
splitting persists on \(B\). On \(V_1\times W_1\) the products
agree modulo \(\eta\) with the reflection products \(m_X\), up
to choices of bases and one scalar which we absorb. Indeed the
restricted polarization differs by a positive rational scalar,
since the self-adjoint field in \(K\) is \(\mathbb Q\).
Consequently the sixteen entries of \(m|_{V_1\times W_1}\) are
independent modulo \(\eta\).

Split \(E\) as a sum of \(\mathcal O(-a)\), \(a\ge1\), on the
sphere. To recall the splitting argument, take a line of maximal
degree \(b\) mapping in. Its image is saturated by maximality.
The quotient splits by induction and has no summand of degree
above \(b\), since after twisting by \(-b-1\) every section of
the quotient lifts. Thus the extension splits by vanishing of
\(H^1(\mathcal O(j))\) for \(j\ge0\). Negativity follows from the
absence of invariant vectors. Thus \(k\) counts the \(a=1\) terms. Write \(V_+\) for
the sections in the positive-degree summands of \(E^*(-2)\),
and likewise \(W_+\). Choose an affine coordinate \(x\) with
infinity off the zero divisor of \(\eta\). In polynomial frames
\(\deg\eta=16\). We claim
\[
                       P V_+=0\quad\text{or}\quad QW_+=0.         \tag{49}
\]
For \(v,xv\in V\) in a positive summand and \(z\in W_1\),
\[
             m(P(xv),z)-x m(Pv,z)\in\eta\,\mathbb C[x]_{\le1}
\]
by subtracting the two mixed errors. If \(Pv\) or \(P(xv)\) is
nonzero they must be independent. Otherwise multiplication of a
nonzero row by a fixed nonzero polynomial of degree at most one
puts four independent polynomials in a space of dimension two.
The same reasoning applies to \(w,xw\) on the other side. If
both projections are nonzero on positive sections, choose such
pairs using consecutive monomials. Subtract the two identities
with \(z=Qw\) and first argument \(Pv\), respectively. Then
\[
          m(P(xv),Qw)-m(Pv,Q(xw))\in\eta\,\mathbb C
\]
since the left side has degree at most sixteen. Injectivity
modulo \(\eta\) forces equality of the two simple tensors,
contrary to independence. This proves (49).

Exchange sides so that \(P V_+=0\). Then \(t\ge4\), and in fact
\(m(V_+,W_1)=0\) before taking the quotient. Both \(m(v,z)\)
and \(x m(v,z)\) must be constant multiples of \(\eta\).
On \(V'\times W_1\) write \(m=\eta C\), and let \(r\) be the
rank of \(C\). In the \(t\) constant coordinates of forms, the
columns of \(m(-,W_1)\) take values in a fixed space of dimension
at most \(4+r\), from \(P^* V_1^*\) and the image of \(C\)
extended by zero on \(V_1\). These covectors vanish on \(V_+\).
Use their span in the \(\mathcal O(-2)\) part of \(E\), together
with all \(k\) invisible \(\mathcal O(-1)\) summands, to form
\(J\). Its degree is at least \(-k-2(4+r)\).
At \(p\) the rank of \(m(-,W_1)(p)\) is at most
\(\dim(J_p\cap L_p(E))\). Indeed the values of the sections of
\(W_1\) inside \(E(18)\) belong to that intersection up to twist,
since the positive coordinates vanish and the invisible ones are
included.

Every label contributes at least \(r\), since \(\eta(p)\ne0\).
If \(r<4\), restrict to the \(4-r\) dimensional right kernel of
\(C\). On it the upper block gives \(4(4-r)\) independent
polynomials of degree at most sixteen. They have at most
\(17-4(4-r)\) common zeros, by division by the common factors.
At every other label this adds at least one rank. Therefore
\[
 20r+\begin{cases}19-4r&r<4,\\0&r=4\end{cases}
     \ \le\ \sum_{p\in D}\dim(J_p\cap L_p(E))
     \ <\ 2k+4(4+r).                                               \tag{50}
\]
Here \(J\) is proper since a bundle of rank 120 and degree
\(-400\) cannot consist solely of summands of degrees \(-1,-2\).
This gives the table.

If \(k=2\), the rank sum is exactly 19. At nineteen points the
upper block has rank one and at one it is zero. It differs from
\(m_X\) by \(\eta\) times a constant matrix \(C_0\).
All twenty evaluations of \(m_X\) have rank at most one since
\(X\) is a reflection representation. At the zero of the upper
block this forces \(\operatorname{rank} C_0\le1\). If it is one,
every nonzero rank-one evaluation of \(m_X\) must share its column
or row line with \(C_0\), since their sum with nonzero coefficient
has rank at most one. These matrices span at most \(4+4-1=7\)
dimensions. This contradicts independence of the sixteen entries
of \(m_X\), since evaluation at twenty points is injective.
Hence \(C_0=0\) and motion of the exceptional label is itself
the redundant direction. This concludes W28.

## The residual determinant

**Proposition W29 (Recovery from a hyperplane of directions).**
Suppose \(k_Y=k_{Y^\vee}=0\) and \(\eta\) is nonzero at every
label. Along a divisor with this general conormal, at a very
general point there is no nonzero Hodge functional on
\(\bigwedge^8 T(Y)\) or its conjugate. In particular (44) fails.

We give the argument because a statement only about absence of
extra endomorphisms would not justify this conclusion. Put
\(E=E_Y\oplus E_{Y^\vee}\), \(\mathcal V=E^*(-2)\) and
\(V=H^0(\mathcal V)\) for this proof. Both sides of the pairing
now use the same bundle. The hypothesis on \(k\) makes
\(\mathcal V\) globally generated. Use the symmetric contraction
\(m\) pairing opposite summands and zero on like summands.

First consider any two endomorphisms \(P,Q\) of \(V\) with
\[
           m(Pv,w)-m(v,Qw)=\eta C(v,w)                            \tag{51}
\]
for a constant bilinear form \(C\). They need not preserve the
two summands. We show that \(C=0\) and that \(P\) acts by scalars
on the two summands, with \(Q\) acting by the exchanged scalars.

For homogeneous coordinates \(x_0,x_1\) and a section
\(v\in H^0(\mathcal V(-1))\), use (51) twice. Set
\[
 d=x_0P(x_1v)-x_1P(x_0v),\qquad
 m(d,w)=\eta\big(x_0 C(x_1v,w)-x_1 C(x_0v,w)\big).
\]
The expression in parentheses factors through evaluation of \(w\)
as a bundle map to \(\mathcal O(1)\). Indeed it kills the kernel
of \(V\otimes\mathcal O\to\mathcal V\) away from the zeros of
\(\eta\), hence everywhere. This gives a section of \(E(3)\).
At all twenty points its value belongs to the odd subspace by
(47) and the nonvanishing of \(\eta\). Pulling back and evaluating
in the trivial coefficient bundle, it vanishes at all ramification
points. Their total degree is \(10|G|\), whereas the line twist
has degree \(3|G|\). Hence it is zero. Perfection off \(D\) gives
\(d=0\). The coefficients of \(x_0,x_1\) also show that \(C\)
kills all positive summands in its first argument. Interchanging
arguments proves the analogous assertions for \(Q\) and the
second argument.

The relations \(d=0\) say that \(P\) descends to a bundle map on
\(\mathcal V\). On a summand \(\mathcal O(n)\), the consecutive
monomial relations \(x_0 e_{j+1}-x_1e_j\) generate the kernel
of evaluation, as one sees on the two coordinate charts. The
same holds for \(Q\). Only the constant summands can support
\(C\), so (51) is now a bundle identity. Suppose \(C\) has rank
\(r>0\). Its two supporting covector spaces give rank \(r\)
subbundles \(J,J'\) of the \(\mathcal O(-2)\) part of \(E\).
At a label restrict both arguments to the radicals of the fibre
pairing. The left side vanishes. The annihilator of the radical
is precisely the odd space up to twist, so
\[
             r\le\dim(J_p\cap L_p(E))+\dim(J'_p\cap L_p(E)).
\]
Indeed quotienting the row and column spaces by those intersections
can lose at most the sum of their dimensions in rank. Summing and
using (46) gives \(20r\le8r\), impossible.

With \(C=0\), both bundle endomorphisms preserve the radicals at
every label. Their transposes on \(E\), untwisted, preserve the
odd subspaces. Such a map pulls back under evaluation to a regular
map of the trivial coefficient bundle on \(C\). In the local
frame conjugation by \(\operatorname{diag}(1,u)\) can only
introduce a pole in the odd-to-even block, which was divisible
by \(u^2\). The map is thus constant on the complete curve and
commutes with \(G\). Now apply (45), Schur's lemma and the perfect
pairing off \(D\). This proves the assertion about (51).

To pass to higher tensors, work at the point on
\(T=T(Y)\oplus T(Y^\vee)\). Generate a complex Lie algebra by
the Hodge grading (eigenvalues \(1/2,-1/2\)), the first derivatives
from the tangent hyperplane, viewed as lower blocks from forms
to their polarization duals, and their complex conjugates.
These are the two off-diagonal derivatives of the grading up to
sign. In flat coordinates the holomorphic derivative of the
holomorphic Hodge plane is the lower block, while the conjugate
plane has zero holomorphic derivative. This algebra kills every
flat Hodge tensor of weight adjusted to zero that persists on the
divisor, by differentiating the grading equation. At a very general
point use W13 on the divisor before extending scalars, including
for the rational tensor spaces defining the two conjugate tests.

The algebra preserves the alternating pairing, commutes with the
coefficient field and is closed under Hermitian adjoint for the
positive Hodge metric. For the last assertion the grading is
self-adjoint and the adjoint of a lower block is its conjugate
up to sign, by the infinitesimal polarization identity. Hence
invariant subspaces have invariant orthogonal complements.
An operator in the commutant preserves the grading and has blocks
\(P\) and \(Q^t\) under \(T=V\oplus V^*\). Commutation with the
lower blocks says exactly (51). Thus the commutant consists of
scalars on the two systems separately, since those operators do
commute. In particular the action on \(T(Y)\) is irreducible and
not isomorphic to its dual.

Here are details on the size of that action. Its image is
reductive by adjoint closure (complexify the skew-Hermitian part).
The generators on \(T(Y)\) are traceless since the signature is
\((280,280)\), so irreducibility kills the centre of the Lie
algebra. The image is simple. Indeed an irreducible module of a semisimple
algebra is a tensor product over the simple ideals. Two nonzero
grading projections would give at least three eigenvalues by
adding the weight sets. An ideal with zero projection could not
be generated, since all other generators have grading \(1\) or
\(-1\).

The representation is minuscule. Choose a Cartan containing the
grading. In each root length the roots span its dual by irreducibility
of the root system. Thus some root of each length has nonzero
grading, necessarily \(1\) or \(-1\). The corresponding root
operator squares to zero. Weyl conjugacy gives this for every
root of that length, so all root strings have length at most two
by \(\mathfrak{sl}_2\) theory. By the
[minuscule list, Etingof §§31.1–31.3](https://math.mit.edu/~etingof/lnlg.pdf#page=141)
a non-self-dual example of dimension 560 must be of type A.
The other possibilities are self-dual vector modules, spin modules
of dimension a power of two, or exceptional dimensions 27 and 56.
In type A the standard module and its dual remain, and the only
other numerical possibility is \(\bigwedge^3\mathbb C^{16}\)
or its dual. Indeed for \(2\le j\le n/2\) compare
\(\binom nj=560\) with the consecutive values at \(n=33,34\)
for \(j=2\), \(12,13\) for \(j=4\), \(11,12\) for \(j=5\),
and \(\binom{12}6>560\) thereafter. On the third exterior power
a grading with just two eigenvalues requires one exceptional
coordinate in the standard representation. Three distinct
coordinate weights give three sums by fixing two other indices,
and two weights both repeated at least twice also give at least
three sums. One exceptional coordinate gives multiplicities
105 and 455, impossible here. Thus the image is
\(\mathfrak{sl}_{560}\) in its defining action up to duality.
Its centre at group level excludes the eighth exterior functional.
This proves W29.

## Properness and a transverse test family

**Proposition W30 (Paired evaluation and transversality).**
Both \(k_Y\) and \(k_{Y^\vee}\) vanish on a nonempty Zariski
open. For the ordered W9 tuple set
\[
 f=\prod_{i=1,5,9,13,17}
 \frac{(p_i-p_{i+1})(p_{i+2}-p_{i+3})}
      {(p_i-p_{i+2})(p_{i+1}-p_{i+3})}.
\]
The joint differential of the eightfold periods and \(f\) has
rank seventeen on an open set. For general \(c\) the level
\(f=c\) has a dominating component and neither mechanism improves
the W10 valuation at a very general point of any dominating
component.

For properness coalesce the ten doubled pairs at \(a_i=i-1\).
Here is a direct local smoothing model, to specify the limiting
bundle. Outside ten disjoint discs use the trivial cover, since
each boundary product is one. On disc \(i\) glue in copies of
\[
                     u^2=(x-a_i)^2-\epsilon
\]
indexed by the two-sheet orbits of \(s_i\). On an annulus the
branch of the square root tending to \(x-a_i\) gives the two
sheet identifications. This family is finite flat, also at zero,
with the regular deck action by construction. At zero its
normalization consists of the sheets with the two values on each
orbit identified at the node. Thus a section of the twisted
coefficient bundle on the special fibre is exactly
\[
             A+xB,\qquad (1-s_i)(A+a_i B)=0\quad(1\le i\le10).
                                                                    \tag{52}
\]
Equivalently on odd coordinates the frame on the disc evaluates
on the annulus to \(x-a_i\) at zero. No derivative matching is
imposed. Averages over \(G\) in characteristic zero give vector
bundles in the family.

On the 126 lines of (45), reduce (52) modulo 13 with
\(\omega=3,9\) respectively. Use one equation for each interchanged
pair and one for the fixed negative line. The resulting
\(410\) by \(252\) matrices both have rank 250. This is a lower
bound in characteristic zero. The \(X\) part has at least two
kernel dimensions, since ten scalar conditions act on twelve
unknowns. This exhausts the kernel, proving vanishing on \(Y\)
and its dual. Upper semicontinuity gives vanishing on smooth
nearby covers and then on a Zariski open by algebraicity of the
marked family. The same semicontinuity makes both jump tests
closed. Together with W28 and W29 this proves finiteness in W27.

The jump tests on the smooth base have matrices of size only
\(840\) by \(680\). Indeed the determinant sign character of
\(X\) is odd at each point, so its function line is
\(\mathcal O(-10)\). Multiplication gives a perfect pairing of
\(E_U\) with \(E_{U^\vee\otimes\mathrm{sign}}\) into that line.
Locally each paired basis product contains precisely one factor
\(u\), the frame of the sign line. The second system has no
invariants either, so all summands of \(E_U\) have degrees from
\(-9\) through \(-1\). After normalizing three points choose a
fixed degree-seven divisor \(Z\) on the sphere and evaluate
\[
           H^0(E_U(8))\longrightarrow H^0(E_U(8)|_Z).
\]
The source has vanishing first cohomology and dimension
\(120\cdot9-400=680\), hence commutes with base change. The target
has dimension 840 and the kernel has dimension \(k_U\). In
codimension one test common vanishing of the 680-rowed minors
for (44), and the 679-rowed minors for an extra copy. This
description does not require the bundle to split in families.

For transversality append a column to the seventeen rows of W9.
For each interval let \(b_j\) be the indicator of membership of
label \(j\). The new entry is
\[
                 \sum_{i=1,5,9,13,17}(b_i-b_{i+3})(b_{i+1}-b_{i+2}).
\]
This counts the winding of \(f\) on the cluster loop before
squaring, since exactly the internal differences wind once.
The determinant is 2 modulo 13 with the W9 ordering and embedding
\(\omega=3\). On the squared loops the last column doubles.
Adjoin \(d\log f/(2\pi i)\) to the sixteen single-valued entry
differentials of W9. Their wedge integrates to a nonzero number
on the seventeen-torus, giving the asserted rank. On the algebraic
base the rank condition is open by (47). Its image under \(f\)
therefore contains an open set. The levels are smooth since one
can vary a single label in its cross-ratio. For general \(c\) no
component of the level is among the finitely many jump divisors.
This verifies the claimed failure despite transversality.

## One moving label on the marked space

Normalize three of the nineteen fixed labels. Take the function field
\(K_0=\mathbb C(M_{0,19})\), write \(t\) for the last label, and pull
the marking back to
\[
             \mathbb P^1_{K_0}\setminus\{p_1,\ldots,p_{19}\}.
\]
Write \(\Gamma\) for this finite étale cover. Use **all** components
after any further extension of constants. A geometric point on the
first jump on \(\Gamma\) lies over a closed point of this curve by W30.
Its closure on the original marked space is a divisor dominant on
forgetting this label, by transcendence degree. Conversely each such
jump divisor gives points here. The same holds for the second jump.
By W27 one choice of forgotten label suffices to detect every possible
improvement, although the converse Hodge implications need not hold.

For comparison, [Vermeulen, Theorem 38](https://arxiv.org/pdf/2306.05269#page=31)
bounds the *largest* scrollar invariant for an irreducible resolvent
of a cover of degree at least four in characteristic zero or characteristic
larger than the degree. Here we need the bottom of the splitting in
one representation. [Morris, Theorem 1.1](https://arxiv.org/pdf/2512.08620#page=2)
concerns persistence of a polarizable variation along an isomonodromy
leaf. Its codimension bound \(g-(r-\ell)^2-\ell\) is nonpositive on
the sphere. Neither bound decides these minors.

**Proposition W31 (Eighty columns).**

On \(\Gamma\), for each embedding, the W30 ideals of minors of sizes
680 and 679 equal those of sizes **80 and 79**, respectively, of a
locally defined \(240\times80\) matrix. The construction uses only
\(B=E_X,\ B'=E_{X^\vee}\), their pairing and the twenty pairs of odd
lines. It also works locally on the full smooth marked space, with
no balance assumption on either bundle.

### Eleven polar coefficients at a label

The map from (45) taking a root symbol to
\(v^2\otimes v^*\) in \(\operatorname{Sym}^2 X\otimes X^\vee\)
is an isomorphism. Here \(v^*\) is the Hermitian covector, so the
scaling by a unit is correct. The 126 tensors have rank 126 modulo
\((13,\omega-3)\) in the scaled W18 coordinates. This proves the
claim in characteristic zero. Contraction gives a nonzero multiple
of root evaluation, with kernel \(Y\).

Start with
\[
 L=\ker\left[(\operatorname{Sym}^2 B\otimes B')(1)
                   \longrightarrow B(1)\right]
\]
using contraction. This map is surjective even at a label, where the
pairing has rank five. Indeed in even and odd bases contracting a
product of an even basis vector and any basis vector against the
matching even dual recovers the latter vector up to a nonzero scalar.
We have \(H^0(L)=0\) by negativity. The untwisted tensor has rank 126
and degree \(-630\), since \(B,B'\) have rank six and degree \(-10\).
Thus \(\chi(L)=-378-2=-380\).

At \(p_i\) take odd generators \(l_i,l'_i\) of the two bundles.
Relative to the ordinary tensor bundle, equivariant tensors allow a
simple pole exactly on products containing at least two odd factors.
Indeed the frame upstairs has a factor \(u^m\) for \(m\) odd factors,
whereas equivariance only requires \(u^{m\bmod 2}\). In a local
coordinate the possible principal parts, suppressing the common
line factors, are
\[
 R_i=l_i^2\otimes d_i+(l_i b_i+b_i l_i)\otimes l'_i,\qquad
 d_i\in B'_{p_i},\quad b_i\in B_{p_i}/\langle l_i\rangle .          \tag{53}
\]
Here juxtaposition in the parenthesis denotes ordered tensor product.
Choose a lift of \(b_i\), absorbing changes into \(d_i\). All such
parts have regular contraction since the odd lines are radicals at
the label. Subtracting a regular tensor cancels that contraction.
Thus there is an exact sequence
\[
 0\longrightarrow L\longrightarrow E_Y(1)\longrightarrow
                 \bigoplus_i R_i\longrightarrow 0,                \tag{54}
\]
where on the right we mean the spaces of parts supported at the
labels, each of dimension eleven. The connecting map to \(H^1(L)\)
is a \(380\times220\) presentation, with kernel of dimension \(k_Y\).
It can be computed by lifting (53) with zero contraction on the
discs and taking the resulting Laurent classes on the overlaps.

### Removing 140 columns everywhere

Use an affine coordinate \(x\) finite at all twenty labels. Put
\[
 A_0=H^0(B^*(-1)),\quad V_0=H^0(B^*(-2))
\]
and likewise \(A'_0,V'_0\) for \(B'\). The dimensions are ten and
four on each side by negativity, splitting and degree. Evaluation
on \(l_i\) embeds \(A_0\) in \(\mathbb C^{20}\) on a complex fibre.
Indeed the kernel is \(H^0(B'(-1))=0\) by the local pairing.
Normalize \(l'_i\) so the inverse pairing has principal coefficient
\(l_i\otimes l'_i\) in these affine frames. The residue theorem for
the resulting differential of twist \(-2\) gives
\(A'_0=A_0^\perp\) for the coordinate dot product. The same
arguments work over geometric residue fields.

Write \(a_i\in A_0^*\) for the coordinate functionals, and
\(T=\operatorname{diag}(p_i)\). In the affine trivializations
\[
                V_0=\{f\in A_0:Tf\in A_0\},                       \tag{55}
\]
and similarly on the other side. In fact if \(xf\) has the same
odd evaluations as \(g\in A_0\), their difference as a section of
\(B^*\) belongs to \(H^0(B')=0\). Thus \(f\) has the required
vanishing at infinity.

The twenty squares \(a_i^2\) are independent. Otherwise a nonzero
diagonal matrix \(D_0\) would send \(A_0\) into \(A'_0\), and hence
\(V_0\) into \(V'_0\) by (55). Commuting with \(T\) then induces
a bundle map \(B^*(-1)\to B'^*(-1)\). Indeed these bundles are
globally generated and the relations of evaluation are the linear
relations between consecutive monomials used in W29. They are
preserved since both \(f,xf\) go to \(D_0 f,xD_0 f\) for \(f\in V_0\).
The transpose after untwisting sends \(l'_i\) to \((D_0)_{ii}l_i\).
It therefore extends upstairs to a constant equivariant map as in
W29. This contradicts the distinct central characters of \(X\) and
\(X^\vee\). Global generation ensures a nonzero diagonal entry
cannot act trivially.

Choose four indices \(I\) on which \(V'_0\) evaluates isomorphically
on the odd lines, possible by injectivity. Keep all \(d_i\) columns
and just the \(b_i\) columns with \(i\in I\) for the following
independence test. If these parts lift to a section, pair with any
\(f,g\in A_0,\ h\in A'_0\). The residue theorem gives
\[
 \sum_i f_i g_i\,h(p_i)(d_i)
   +\sum_{i\in I}\big(f_i g(p_i)(b_i)+g_i f(p_i)(b_i)\big)h_i=0.    \tag{56}
\]
Subscripts denote odd evaluations. For \(h\) zero on \(I\), independence
of the squares shows all \(h(p_i)(d_i)=0\). Thus each of these
functionals of \(h\) is a combination \(\sum_{j\in I}c_{ij}h_j\).
Applying this to \(h,xh\) with \(h\in V'_0\) gives
\((p_i-p_j)c_{ij}=0\) for each \(j\), by choice of \(I\).
Global generation now gives \(d_i=0\) outside \(I\) and
\(d_i=c_{ii}l'_i\) on \(I\). Taking the four coordinates of \(h\)
separately in (56) and setting \(g=f\) yields
\(f_i(2f(p_i)(b_i)+c_{ii} f_i)=0\) identically. Again by global
generation the parts are zero.

The injection on these \(120+20\) columns persists locally by a unit
minor. Quotient their image out of \(H^1(L)\) and use the remaining
sixteen blocks of five columns. The target of the connecting map commutes
with base change by \(H^0(L)=0\) and constant Euler characteristic.
Both this presentation and W30 present \(R^1\) of the same twisted
bundle over the parameter base. The two ideals are its Fitting ideals
of indices 160 and 161. Equivalently over a marked curve local ring,
diagonalize either presentation by unit row and column operations
and the elementary divisor algorithm. The free cokernel rank is 160
and the torsion factors are intrinsic. This proves W31, including
at jumps of \(B\) or \(B'\).

### Entries on a splitting chart

Here is a version using power sums. It works pointwise, or over a
chart carrying the indicated splittings. At a change of splitting
type use (54) over the local ring for orders of vanishing.

Take summands of \(B,B'\) of degrees \(-u_j,-v_k\), respectively.
For each symmetric tensor coordinate \(\alpha=(j,l,k)\) put
\(n_\alpha=u_j+u_l+v_k-1\). Given the parts (53) in the affine
frames, form
\[
 m_{\alpha,d}=\sum_i p_i^d R_{i,\alpha}.
\]
Use the 378 rows \(0\le d<n_\alpha-1\) and six more rows obtained
by contracting the vector \((m_{\alpha,n_\alpha-1})_\alpha\)
in the frames at infinity. Indeed the only possible affine section
with these parts and decay at infinity has coordinates
\(\sum_i R_{i,\alpha}/(x-p_i)\). The first rows impose decay
\(O(x^{-n_\alpha})\), and the next coefficient is the value at
infinity. Its contraction suffices since a regular section of
\(B(1)\) vanishing there belongs to \(H^0(B)=0\).

For the presentation statement let \(L_\infty\) impose contraction
zero just at infinity in the ordinary twisted tensor. Then
\(L_\infty/L\simeq B(1)(-\infty)\), so \(H^1(L)\) injects into
\(H^1(L_\infty)\) with four-dimensional cokernel. In the two-chart
description of \(H^1(L_\infty)\) at infinity, affine polynomials
remove the nonnegative powers of \(x\), and regular germs there
remove the terms starting at \(x^{-n_\alpha}\) subject to the six
contraction conditions at that order. This gives exactly the 384
rows above, up to sign. The lift with prescribed parts on the
affine chart needs no trace correction for \(L_\infty\). Thus the
rows compute (54) followed by that injection. One may keep the four
redundant rows when eliminating the 140 columns. This changes neither
ideal of minors.

### Reading a closed point

At each interior point let \(e_1\ge e_2\ge\cdots\ge e_{80}\ge0\)
be the valuations of the diagonal factors, padded by zeros. The two
orders of common vanishing are \(\sum e_j\) and \(\sum_{j>1}e_j\).
In particular a double zero of the first ideal alone need not give
the second jump. On the normalization of the completed marked curve
discard the entire inverse image of the nineteen collisions, or
saturate both ideals by its reduced ideal. Include the point at
infinity if smooth. On changing a pivot chart redo the elimination
where a pivot ceases to be a unit. Norms of individual minors on
the \(t\)-line can give false common zeros from different markings.

## Moving through nine paired collisions

**Proposition W32 (The paired limits of W9).**

In the W9 arrangement keep one pair \(s=s_h\) at \(c,t\) and
coalesce the other nine doubled blocks \(r_i=s_i,\ i\ne h\), at
generic distinct centres \(a_i\), with \(c\) also generic. Use
the sheets of the outer cover described below, allowing every sign
and every \(h\). On this limiting moving curve both jump loci are
empty off the collisions. Even at its ends **no smooth first jump
can specialize to these configurations**. Some limiting first
jumps at \(t=c\) have to be removed to obtain this last assertion.

The qualification on sheets matters. Outside the nine discs each
paired block has product one, the other two monodromies are \(s,s\),
and at the discs the two letters are \(r_i,r_i\) up to conjugation
by \(s\) from a choice of path. At a triple collision with disc \(j\)
we include internal braids of that cluster, retaining outer product
\(s\) and local subgroup \(\langle s,r_j\rangle\) in these frames.
The statement does not assert that every marked point above a
nine-pair degeneration has this form.

### Equations on the outer cover

Use \(U=Y\), with \(U^+,U^-\) the eigenspaces of \(s\), of
dimensions 80 and 40. On the outer double cover write
\(y^2=(x-c)(x-t)\). A twisted section is
\(A+xB+yC\), with \(A,B\in U^+,\ C\in U^-\), since the odd
function line has degree \(-1\). The nodal gluing of W30 requires
\[
  (1-r_i)(A+a_i B+q_i C)=0,\qquad
             q_i^2=(a_i-c)(a_i-t).                                \tag{57}
\]
The two signs encode the two choices of sheet, or equivalently
conjugation of the letter by \(s\). Simultaneous reversal changes
the sign of \(C\). At \(t=\infty\) use the homogeneous version,
so the right hand side is a nonzero constant times \(a_i-c\).
At \(t=c\) the odd frame becomes \(x-c\) and (57) includes the
matching at \(c\).

At \(t=a_j\) put \(q_j=0\). These equations are necessary for
smooth limits even when the three labels collide at different
rates. Here are details of the limiting argument. Normalize a
nonzero equivariant section upstairs to have supremum norm one
in a fixed metric on the twist and a unitary metric on \(U\).
On compact sets off the cluster centres take a converging
subsequence on the identified sheets by local boundedness.
The limit extends on the normalized outer cover by removability.
It is nonzero, since on each small disc a holomorphic trivialization
of the twist and the maximum principle bound the interior by the
boundary up to a fixed factor. For a cluster take any connected
piece over its disc. The limiting boundary values as the radius
shrinks form a finite set, one value per incident sheet. In each
coordinate apply the maximum principle to the product of the
differences from these finitely many coordinate values. First
choose a sufficiently small fixed radius, then go far enough in
the sequence. Throughout the piece each coordinate must lie in
disjoint small neighbourhoods of the possible values, thus in a
single one by connectedness. Consequently all incident values agree.
This imposes invariance under the whole local subgroup. At the
triple centre the outer value is already \(s\)-fixed and must
also be \(r_j\)-fixed, as asserted.

### A linear calculation independent of the square roots

First let every \(q_i\ne0\). The \(A,B\) map in (57) is injective.
On the 126-symbol module use \(1+s\) on each input to span its
plus space. The rank modulo 13 at \(a_i=0,\ldots,8\) in increasing
order of the nine indices is 169. At most nine come from \(X\),
leaving the full 160 on \(Y\).

Every simultaneous odd covector for \(s,r_i\) annihilates \(C\),
by (57). Sum the \(s\)-odd rows over powers of \(r_i s\) to obtain
these covectors, since the product has order two or three. Intersect
their kernels with \((1+s)C=0\) and the kernel of root evaluation
in (45). Call the result \(J\). If it is a line with generator
\(C_0\), let \(W\) be the space of multipliers \(q\) allowing (57)
with \(C=C_0\), now allowing arbitrary coordinates of \(q\).
Take \(W=0\) for \(J=0\). The checker gives the following upper
bounds and the indicated sign sets, in the original numbering.

| \(h\) | \(\dim J\) at most | \(\dim W\) at most | Minus signs | Free signs |
|---|---:|---:|---|---|
| 1 | 1 | 0 | | |
| 3 | 1 | 4 | 9 | 2, 6 |
| 4 | 1 | 5 | 2, 3, 7 | 6, 8, 9 |
| 9 | 1 | 5 | 3 | 4, 7, 8 |
| other | 0 | 0 | | |

For the first bound use rank modulo 13 at \(\omega=3\). If a
line survives in characteristic zero, a primitive generator local
at this prime reduces to a generator of the computed line. To
bound \(W\) append the nine columns for independent multipliers
of \(C_0\). Their rank increase over 169 is at least the modular
increase, since 169 is also the characteristic-zero upper bound on
the original rank. The codimension of \(W\) is that increase.
The conjugate embedding follows by conjugation of the identities
and nonzero minors.

For each of the three rows with positive bound on \(W\), take
signs \(\delta_i\) as in the table, positive elsewhere. Conjugate
\(r_i\) by \(s\) at each minus sign. The joint fixed space of these
nine letters on the symbols has dimension two. This is an exact
count. In the monomial action each connected orbit contributes one
if all cycle multipliers are one, zero otherwise, and the six units
remain distinct modulo 13. The changed normals span at least five
dimensions by modular rank. Hence there is a nonzero fixed vector
\(v\in Y\). Its minus part cannot vanish, since adjoining \(s\)
recovers the generating tuple. Now
\[
        A+xB=(b+dx)v^+,\qquad C=v^-,\qquad
        q_i=\delta_i(b+da_i)
\]
solve the linear equations. Taking general \(b,d\) puts \(v^-\)
in \(J\). Thus \(W\) contains all these signed affine vectors.
Varying a free sign gives the corresponding coordinate axis.
The dimension is already the upper bound in the table, so \(W\)
is exactly the space of vectors signed affine off the free indices,
unrestricted on them.

There are at least three indices off the free set. Agreement of
\((b+dx)^2\) with \((x-c)(x-t)\) at those centres gives a polynomial
identity, forcing \(t=c\) and excluding infinity as well. At \(t=c\)
the only first jumps are the listed sign patterns up to simultaneous
reversal. Each kernel has dimension exactly one by the bounds on
\(J\) and injectivity on \(A,B\). There is no second jump.

### The two ends of the calculation

At \(t=a_j\) the eight remaining radicands are independent modulo
squares as functions of \(c\) over the field of the centres. Each
has its own simple zero at \(c=a_i\). Thus it suffices to certify
one specialization of one sign choice for generic injectivity on
all branches. More explicitly, adjoining the square roots gives
degree \(2^8\), since a square root of an element of the base field
in a multiquadratic extension is an eigenvector for the sign group
and hence a scalar times a product of the previous radicals.
The monic equations are free over the base ring, so the resulting
integral family has no additional vertical component.

Specialize \(c=a_j\) in these equations. Writing \(y=x-a_j\)
identifies the test with (52) with coincident centres for \(h,j\).
Indeed the matching at \(a_j\) for \(s\) is built into
\(A+xB+(x-a_j)C\). The other signs conjugate the corresponding
letters by \(s\). Use centres \(i-1\) except that both special
centres are \(\min(h,j)-1\). Use positive signs except for the
unordered pair \(\{3,9\}\), where the sign at 1 is negative.
The rank is 250 modulo 13 for all these tests, including both
orderings in the signed case. The two unavoidable \(X\) dimensions
exhaust the kernel. This specialization tests equations only. It
does not identify the cover of a four-label collision with a smooth
cover.

Finally consider a listed kernel at \(t=c\). Use the smoothing
\(y^2=(x-m)^2-e\) of this last pair, keeping \(m=c\) fixed for
the transverse calculation. With the other nine pairs nodal the
equations are still (57) with
\[
 q_i=\delta_i\left(a_i-m-\frac{e}{2(a_i-m)}\right)\bmod e^2.
\]
The kernel vector does not lift modulo \(e^2\). The simultaneous
odd tests still put \(C\) in the constant line \(J\), since the
\(q_i\) are units. Rescale to \(C_0\). The derivative of \(q\)
does not belong to \(W\), since \(1/(x-m)\) cannot agree with
an affine function at three distinct centres. This is a first-order
test in \(e\), which is quadratic in the ordered label difference.

To check saturation, use the ten independent disc smoothings of
W30 with variable centres, before ordering the two labels in each
disc. On the divisor \(e=0\) there is always a section. Off the
last disc take \((x-m)v\) with the fixed vector for the changed
nine letters, which extends across their smoothings by invariance.
It matches at the last node by vanishing. Locally the section test
is a matrix of vector bundles by evaluation after a sufficiently
large twist, using vanishing of first cohomology there and nearby.
At our point eliminate a full rank block leaving just one column.
Every entry vanishes along \(e=0\), and at least one is a unit
times \(e\) by the failed lift. The local ideal is exactly \((e)\).
Thus no smooth jump approaches this point, even when the other
nodes smooth simultaneously. Pullback to ordered labels or a
further marking preserves this exclusion. This completes W32.

## Markings over nine discs

A single smooth braid orbit can split into very many local orbits.
For instance a square twist on the middle letters of
\((a,a,b,b)\) with \(ab\) of order three gives
\((a,bab,a,b)\). The two disc products are now mutually inverse
of order three. The distinction between braiding all the labels and
braiding inside the discs is essential. Compare
[Seguin, Propositions 2.4–2.5](https://beranger-seguin.fr/assets/pdf/articles/fielddef.pdf#page=6)
on products, generated groups and components under the ordinary
Hurwitz action, and Severn §9 on the choice of a particular tuple
and decomposition. We need the restricted actions and the actual
attachments, even over a fixed outer cover.

**Proposition W33 (Local orbits and their counts).**

Use ordered labels, fixed based paths and a reference sheet as in
W13. The following data classify the orbits of the nine independent
local **pure** braids with \(c,t\) distinct outside the discs.

* Keep both single letters. In each disc keep the actual product \(g\).
  For \(g=1\) also keep the repeated letter. For \(g\) of order two
  keep the order of its two commuting factors. For \(g\) of order
  three nothing else is needed.
* Require total product one in path order and closure size 126 as
  in W23, expanding any allowed factorization. For unbased inner
  data take the simultaneous conjugacy quotient. For unordered
  pairs also drop the order in the commuting case.

All these tuples occur in the W9 problem. W23 gives the full braid
statement, and the stabilizing permutations in W27 remove any
permutation of labels. Simultaneous conjugation by an entry of a
product-one tuple is also realized by pure braiding. First rotate it to the front,
which for product one just cyclically permutes the tuple, and
undo the rotation at the end. Apply the inverse block move twice
to the first letter and the remaining block. The first move
conjugates the block by the letter. The second conjugates the
letter by the inverse product of that letter, leaving it unchanged.
These conjugations suffice since the entries generate.

Indeed for \((a,b)\mapsto(b,bab)\) the orbit lengths on pairs are
1, 2 and 3 according to the product order. The W23 table gives 2835
distinct commuting products and 3360 distinct order-three products.
Already their permutations on the letters separate the lists of
factorizations, with fibre sizes 2 and 3, and fibre size 126 at the
identity. The orbit of the square thus has size three only in the
last nontrivial case. This proves the classification.

Here are two ways of using the data with more motion allowed.

1. To follow the moving point, braid the eleven outer blocks with
   their full decorations. An adjacent move on blocks \(U,V\) gives
   \(V,g_V^{-1}U g_V\), conjugating every letter. Use the loops
   taking the last block \(t\) next to each earlier block, squaring
   the adjacent move and undoing the approach. They generate by
   cutting the punctured sphere along the based paths. Reduce each
   disc as above after each loop. The least resulting list in the
   finite orbit, using the W23 letter order and sorting within each
   local orbit by taking its least word, is a complete key for this
   action. For pure motion of all centres use the same loops at
   every prefix length, by successively forgetting the last point.
   This gives a finite equivalence test. The counts below precede
   these additional identifications.
2. At \(t=c\) use the pair rule on these two letters too. At a triple
   use the least triple under the squares of the two adjacent moves
   and the full twist. They generate the three-strand pure group
   since the full twist is the product of the three pair loops.
   Keep the triple product and the other eight decorations. For a
   resolved inner collision use just the twists of the enclosing
   cluster and of the specified subpair in its adapted paths.
   The following check of the unsplit triple fixes the first
   letter by conjugacy and ranges over all \(126^2\) choices.
   The closure column counts reflection letters, not group order.
   The last column counts triples before imposing the exterior.

| Closure | Product order | Pure orbit size | Possible first-pair orders in orbit | Triples |
|---:|---:|---:|---|---:|
| 1 | 2 | 1 | 1 | 1 |
| 2 | 2 | 1 | 1 | 45 |
| 2 | 2 | 1 | 2 | 90 |
| 3 | 2 | 1 | 2 | 540 |
| 3 | 2 | 8 | 1, 3 | 320 |
| 4 | 6 | 3 | 2 | 2880 |
| 4 | 6 | 3 | 3 | 1440 |
| 6 | 4 | 16 | 2, 3 | 8640 |
| 9 | 6 | 24 | 3 | 1920 |

Group \(c,t\) as the tenth block for counting only. Let \(N(u,v,k)\)
count ordered generating product-one tuples with a prescribed sequence
of \(u,v,k\) blocks of orders 1, 2, 3. Block interchange gives the
same count for any sequence with those multiplicities. Of 66 profiles
summing to ten exactly three are empty, \((9,1,0),(9,0,1),(8,1,1)\).
For a prescribed list of **nine** orders with multiplicities \(n\)
and prescribed single-product order \(d\), the number of local pure
orbits is \(N(n+e_d)/3^{n_3}\), since the singles do not braid here.
Summing gives **370337615714713523555325523968000** based local
orbits, including 998672878442413278720 with all nine products
trivial. These are counts of monodromy tuples modulo the indicated
moves. Further level structures and stabilizers on forgetting the
reference sheet are not counted.

To reproduce \(N\), use the W23 forest with no discards. For counting
only, identify \(vrr,vss\) whenever both letters occur in \(v\).
This preserves product and generated subgroup. No braid equivalence
is inferred from that extra identification. The transition invariant
is now just that the stored conjugator carries the two invariants
to the representative's. It is preserved by the same edge and loop
compositions since appending a letter uses only those invariants
and the letter. For each representative and **every** ordered pair
\((r,s)\), append \(r\), transport \(s\) by the first transition's
conjugator and append it. Count the resulting destinations by order
of \(rs\). The transition totals are \(126,5670,10080\) respectively.
Conjugation permutes all suffix choices with each prescribed order.
Thus the counts propagate by addition and multiplication starting
with one empty word, even if several states represent equivalent
prefixes. Filter only at the end by closure and actual identity on
the six coordinate vectors. The checker prints all nonzero entries.

## One disc of nontrivial product

**Proposition W34 (The triangular outer covers).**

Choose **any two** of the W9 letters \(a=s_i,b=s_j\), \(i\ne j\).
Use them at \(c,t\), with the inverse product at one disc, in
compatible paths. In the eight other discs take the remaining eight
W9 letters doubled, independently conjugated by
\(H=\langle a,b\rangle\). Include all factorizations of the exceptional
product, both orders of the singles and all limiting inner braids.
For generic nine centres and fixed partner, neither W31 jump can
specialize from the smooth locus to any of these configurations.
The proof treats **45** choices and their sheets. W33 allows many
other choices of the eight letters.

### Omitting one equation block

Write \(g=ab\), \(d=2\) or 3, and \(U=Y\). By W33 the exceptional
disc generates \(H\). Normalize its centre to infinity and the two
singles to \(2,-2\). The outer cover on one connected piece has
\[
             x=z^d+z^{-d},\qquad g:z\mapsto\zeta z,\quad a:z\mapsto 1/z
\]
with a primitive \(d\)-th root \(\zeta\), up to reversing the rotation
convention. Indeed the quotient has just the indicated three branch
values and the two involutions can be taken to be \(a,b\), interchanging
the assignments as needed. For \(d=2\) use the sign of the coordinate
\(x\) that puts \(a\) at 2. By W32 the leading values at the poles
must be \(H\)-fixed. A Laurent polynomial of pole orders at most
\(d\) at zero and infinity, with this condition and equivariance, is
\[
 F(z)=B+xA+\sum_{l=1}^{d-1}(z^l C_l+z^{-l}aC_l),\quad
 A,B\in U^H,\qquad gC_l=\zeta^l C_l.                              \tag{58}
\]
At the ordinary centres impose \((1-s_k)F(z_k)=0\), absorbing all
conjugations into choices of \(z_k\). The eight \(z_k\) vary independently
on an irreducible product. A single generic rank test therefore
works for all choices above generic positions.

Deleting any one ordinary equation block leaves zero kernel
generically in 304 of the 360 tests. In the other 56 both 3 and 9
are ordinary and one of these is deleted. There is then at most
one dimension. The eight W9 letters outside \(3,9\) fix a nonzero
vector \(v\in U\), by the fixed-symbol count and normal rank as in
W32. Adding either omitted letter leaves zero invariants. Thus
the kernel after deletion is exactly \((x-x_k)v\) where \(k\) is the
other of \(3,9\). Restoring the deleted equation at **any** separate
centre kills this line, on every sheet.

Here is why this generic calculation controls special positions of
the moving label. In the product of the eight \(z_k\)-curves off the
collisions, the bad locus does not dominate on omitting **any** one
coordinate. It therefore has codimension at least two. Indeed a
hypersurface failing to dominate a seven-coordinate product must be
pulled back from it by dimension, and cannot be independent of all
eight variables. Equivalently take its irreducible equation in the
affine product before restricting to the open set. Projection to
the seven moduli left after forgetting \(t\) cannot be dominant.
This argument uses normalization by the three exceptional positions,
one of which is moving. It does not specialize \(t\) to a generic
value. When \(t\) hits an ordinary disc the other seven variables
are generic. The deleted condition still holds at the branch above
the centre by whole-cluster invariance in W32, so the very same
calculation applies.

More generally, for **any** one nonidentity disc the singles
must be distinct and determine its factors by W33. Hence (58)
applies with arbitrary attachments. A first jump over generic
fixed positions away from the two ends requires at least one
deletion for which the generic remaining kernel contains a
nonzero vector satisfying the omitted equation somewhere on the
outer curve, allowing the branch at the moving point. For the
second jump the intersection must have dimension at least two.
Indeed in the W32 limit first obtain one nonzero limiting section.
Choose a scalar evaluation on a fixed exterior sheet nonzero on
this limit. Normalize a second section in its kernel to supremum
norm one on each smooth fibre. Its subsequential limit is again
nonzero by W32 and independent by that evaluation.
For a collision with an ordinary disc use that disc as the
omission. This gives a test for other assignments without
identifying them with the W9 assignments.

### The two remaining ends

When the singles coincide there are two rotation centres. Put them
at zero and infinity, take \(x=z^d\) and replace the sum in (58)
by \(\sum z^l C_l\). Both end values are again \(H\)-fixed. At an
ordinary centre take all conjugates by \(H\) modulo conjugation
by \(\langle g\rangle\), since that conjugation varies the point
on the connected cyclic cover. All 325 lists give injectivity.

It remains to consider the exceptional disc meeting \(t\).
The three letters generate \(H\), with product the remaining
reflection, which we call \(a\). For order three all reflections of
\(H\) are conjugate. For order two test both choices. Put the triple
at zero and the remaining single at infinity, and write \(x=s^2\).
The local bundle calculation below gives the central test
\[
 F=B+xA+sC,\quad B\in U^H,\quad aA=A,\quad aC=-C,\qquad
 \begin{cases}
 bC=C & d=2,\\
 (1+g+g^2)C=0 & d=3 .
 \end{cases}                                                     \tag{59}
\]
Impose \((1-r_l)F(s_l)=0\) for the eight attachments \(r_l\),
now taken up to individual conjugation by \(a\). The counts here
and at the preceding end count lists after reducing **each**
letter, without a further simultaneous quotient.

| Test at the triple | Lists | Kernel dimension |
|---|---:|---:|
| Full column rank | 14121 | 0 |
| Fixed vectors times \(x\) | 75 | 1 |
| Fixed vectors times \(x\) | 1 | 2 |
| Two-dimensional coefficient space described below | 3 | 1 |

In particular discarding just the second jump on the central
fibre would already need care.

### A bundle across the triple

For \(d=2\) the triple consists of one \(a\) and two \(b\)'s,
since the only reflecting letters in the Klein group are those
two. Put the single \(a\) at zero by translation. Use independent
square roots \(s\) and \(\sqrt{(x-m)^2-e}\) for \(a,b\), multiplying
the frames for the two odd characters on the joint odd space.
At \(m=e=0\) the second frame gives \(x\). Thus a constant term
must be invariant, and the term in \(s\) must be \(b\)-even.

For \(d=3\) use the ordinary three-sheet permutation representation
of \(S_3\), removing the constant summand for its standard plane.
A connected local three-sheet cover with these three simple
branches can be completed outside the disc by one simple branch
at infinity with product \(a\). Its source has genus zero by
Riemann–Hurwitz. The double and simple poles can be put at infinity
and \(w\), then scaling and translating the source gives
\[
                  x=z^2+u+v/(z-w).                               \tag{60}
\]
Here \(v\ne0\) on smooth triples. All parameters tend to zero when
all three branch values do. In fact the critical points satisfy
\(2z(z-w)^2=v\) and the values are \(3z^2-2wz+u\). If necessary
rescale by \(\max(|w|,|u|^{1/2},|v|^{1/3})\), using weights
\(1,2,3\) on \(w,u,v\). A nonzero normalized limit with all critical
values zero is impossible. For \(v\ne0\) a degree-three fibre has
total ramification at most two, and for \(v=0\) the values include
\(u,w^2+u\). Translate the target to suppress \(u\) henceforth.

Use the free algebra of the monic cubic
\((z^2-x)(z-w)+v=0\) on the disc. Trace-free functions have basis
\[
                  z-w/3,\qquad z^2-(2x+w^2)/3.
\]
At zero parameters their three values on the annulus are
\(s(1,-1,0)\) and \(x(1,1,-2)/3\). For the sign representation
use the square root of the discriminant, which at zero gives
\(2s^3\). These modules give the associated bundles on simple
branches by the even and odd frames. On a fixed annulus the roots
near \(s,-s,0\) stay separate and give analytic gluing to the
outside. Taking sums of the trivial, sign and standard models
therefore gives a vector bundle also at zero parameters. At zero
the sign frame excludes the sign component of \(C\), giving (59).
At \(v=0\) the cubic is the union of the double cover and the
sheet \(z=w\) meeting at \(s=w\). In the standard plane its only
extra condition is equality of these two values there. In
particular on the \(a\)-even subspace the test there is invariance
under \(b\), since either of the other transpositions gives the
same condition. This description also follows by reducing a
function modulo the two factors, whose intersection has length one.

On the rest of the sphere use the W30 disc models with independent
smoothing parameters \(e_l\) at the eight ordinary centres. Before
imposing those eight modifications the central sections are
exactly (59), by polynomial growth at infinity on the double cover.
In the character or standard coordinates the allowed powers at
zero start at \(1,s,x\) or \(s^3\), meaning respectively orders
\(0,1,2,3\) in \(s\), and the twist allows order at most two at
infinity. This also explains why just imposing invariance on the
value of the function could overestimate the kernel.

### Removing all the triple kernels

Use a local matrix as in W32, eliminating a unit block so the
remaining columns correspond to the central kernel. For the
76 fixed-vector lists, every central section is \(xA\) where
\(A\) is fixed by \(a\) and all the attachments. On \(e=0\)
for the Klein group, or \(v=0\) for the cubic, these sections
persist as \((x-m)A\) or \((x-w^2)A\), even with the ordinary
pairs smoothed. This uses precisely the matching just described.
Thus every remaining entry is divisible by the indicated parameter.

The obstruction to lifting a kernel vector to first order in
that parameter is obtained by stacking the ordinary equations
applied to (61), modulo the columns of (59) and up to a
common nonzero factor.
\[
         \frac{(1-b)A}{x}\quad(d=2),\qquad
         \frac{(1-a)bA}{s}\quad(d=3).                             \tag{61}
\]
For the former differentiate the square root at \(m=e=0\).
For the latter differentiate the second trace-free basis vector
at \(w=v=0\). The changes at the three roots are
\((-1/s,1/s,0)\). On the standard plane \((1-a)b\) takes
\((1,1,-2)\) to a nonzero multiple of \((1,-1,0)\), with the
same normalization on every copy. Trivial components contribute
zero. These derivatives give functions on the outside regular
at infinity in the twist. Any other correction differs by an
unmodified central section, so the stacked test detects exactly
the obstruction. This calculation applies also to \(B+xA\) with
\(B\) invariant. The derivative columns are independent modulo
the central image in all the fixed-vector cases. After division
the remaining columns have full rank, also in the two-column
case. Thus no smooth jump specializes here.

For the other three lists \(d=3\). Two attachments \(r,k\) and
a plane \(M\subset U\) have the following properties. All letters
except \(r,k,b\) in the list of attachments and \(a,b\) fix
\(M\) pointwise. Each of \(1-r,1-k,1-b\) has rank one on \(M\)
and \(r\) preserves \(M\). The checker finds a nonzero vector fixed by
\(a\) and all attachments except \(r\), then takes its span with its
\(r\)-translate. It verifies the plane identities over the
Eisenstein integers. To project a fixed symbol vector into \(Y\)
it uses \(378 I-D^*D\) for scaled root evaluation \(D\), since
\(DD^*\) is scalar by irreducibility with trace \(126\cdot18\).

There is always a section on \(v=e_k=0\). Take values in \(M\).
Use an affine polynomial on its \(r\)-even line and a scalar
times the W30 square root for disc \(r\) on its odd line. This
gives three coefficients, including when that pair is nodal.
Matching at the node of \(k\) and at \(x=w^2\) costs at most one
condition each. All other attachments extend by invariance.
In particular the remaining single column belongs to \((v,e_k)\).

The two derivative columns are independent modulo the image in
(59). Here are details for the second column. Write the central
section as \(B+xA\), let \(s_k=z\), and put \(q=(1-k)A\).
Its odd part for \(k\) is \((x-z^2)q/2\) on that disc. The
first variation of the square root requires a simple pole in
\(x-z^2\) with coefficient proportional to \(q\) and zero odd
regular term. On the outside take
\[
 P(s)=\frac q{s-z}-\frac{a q}{s+z},\qquad
                  P(s)-P(0)-sP'(0).                              \tag{62}
\]
This has the required two principal parts up to scale, respects
\(s\mapsto-s\) and satisfies the central frame conditions at zero.
Apply all attachment equations to the second expression, taking
the regular part in **\(x\)** at \(k\). For the first fraction
this contributes \(q/(2z)\) since its principal part in \(x\)
is \(2zq/(x-z^2)\). As for (61) the freedom to add central
sections is exactly the image already tested. Independence of
(61) and (62) implies two entries generate \((v,e_k)\) locally
by an invertible coefficient matrix. This excludes the last
three kernels after saturation. The argument allows arbitrary
relative rates, since (60) covers all nearby smooth triples and
the matrices allow all the other smoothing parameters to vary.

## Two crossed discs

**Proposition W35 (A rotation commuting with the moving reflection).**

Take distinct W9 indices \(i,j,h\) with \(i<j\). Require
\(a=s_i,b=s_j\) to have product \(g=ab\) of order three and
\(s=s_h\) to commute with both. Use two disc products \(g,g^{-1}\),
the singles \(s,s\), and the remaining seven W9 letters doubled
up to independent conjugation by \(\langle g,s\rangle\).
All factorizations of the two products are included. Neither
jump specializes from smooth covers at generic centres and fixed
partner. There are 28 choices. This includes the square twist at
the start of W33 whenever the stated commutation holds.

Put the rotation centres at zero and infinity, \(x=z^3\), and
take \(y^2=(x-c)(x-t)\). The outer group is the direct product
of the two cyclic groups, with \(g:z\mapsto\omega z\) in the
chosen convention. For separate positions the only possibilities are
\[
 B+xA+zD_1+z^2D_2+yC,\quad A,B\in U^{\langle a,b,s\rangle},
 \quad gD_l=\omega^l D_l,\quad sD_l=D_l,\quad
                    gC=C,\quad sC=-C .                            \tag{63}
\]
Indeed in the character expansion \(z^l y^m\) for \(0\le l<3\),
\(0\le m<2\), coefficients have no finite poles by regularity
at each disjoint branch. The allowed pole order in \(x\) is
one, excluding mixed terms. At zero and infinity invariance
under \(a,b\) imposes the stated conditions on the even terms
and also requires the odd contribution there to be invariant
under \(a,b\), since \(s\) commutes with them. We allow all
\(C\) in (63) for an upper bound.

For clarity, these bounds still hold if \(t\) reaches a rotation
centre. A pole in a coefficient of a mixed term could otherwise
become regular on the normalized outer cover. Use a local
three-sheet model \(x-m=Z^3+eZ\) for the two distinct reflections.
Completing by a three-cycle at infinity gives a genus-zero
polynomial map, hence this form by translation and scaling.
The critical values determine \(m\) and \(e^3\), both tending to
zero in the local coordinate. As for (60), use trace-free
functions and the discriminant frame for the standard and sign
representations. At zero parameters the standard frames have
powers \(Z,Z^2\) and the sign frame has the factor \(x\).
Tensor the local frames on the \(s\)-odd part by
\(\sqrt{x-t}\), since \(s\) is independent and central in the
local group. This gives the correct frames on every smooth
configuration, checked separately at the simple branch points,
and analytic gluing on the annulus. At zero the mixed powers
are therefore \(x^{l/3+1/2}\), without reduction modulo integers.
This forbids an extra pole. At infinity use the reciprocal
coordinate \(u=1/x\). For \(t=\infty\) use \(y^2=x-c\).
For \(l=1,2\) the twisted mixed term \(uz^l y\) has order
\(1-l/3-1/2\) in \(u\), whereas its local frame requires
\(1-l/3+1/2\). Its coefficient must vanish at infinity, hence
is zero since it has no finite pole. These local bundle
models and upper semicontinuity justify the bound for all rates
of approach. They also give the two independent smoothings
needed at the rotation centres when \(t=c\).

At ordinary centres \(x_l=z_l^3\) use (63) with \(y=q_l\),
\(q_l^2=(x_l-c)(x_l-t)\), imposing invariance under \(s_l\).
The map without \(C\) is injective for generic \(z_l\) in all
28 cases. When all \(q_l\ne0\), as in W32, project \(C\) to
the invariants of \(s_l s\) for each \(l\). This projection must
vanish since on these invariants the two involutions agree and
the other terms are \(s\)-even. Call the resulting space in
(63) \(J\). For a surviving line let \(W\) be the allowed
multipliers for a generator with the seven \(q_l\) now independent.
The only nonzero cases are

| \((h,i,j)\) | \(\dim J\) | \(\dim W\) | Minus signs | Free signs |
|---|---:|---:|---|---|
| 3, 2, 6 | 1 | 2 | 9 | |
| 4, 6, 9 | 1 | 3 | 2, 3, 7 | 8 |
| 9, 4, 7 | 1 | 3 | 3 | 8 |
| 9, 7, 8 | 1 | 3 | 3 | 4 |

For the lower bounds, change each indicated letter by conjugation
by \(s\), including either choice at the free signs. The seven
changed letters together with \(a,b\) fix a nonzero \(v\in U\)
by the symbol and normal ranks. Its \(s\)-odd part is nonzero
since adjoining \(s\) gives all of \(G\). Both parts are fixed
by \(a,b\). As in W32 take an affine multiple of its even part,
zero rotation terms and \(C=v^-\). This puts every signed affine
vector in \(W\), with arbitrary values on the free indices by
subtraction. The upper bounds are the ranks in the checker.
Consequently the comparison of quadratics in W32 forces \(t=c\)
with exactly the displayed signs up to reversal. The sole kernel
then has dimension one. It persists wherever the last pair
remains nodal in the smoothing chart, because
the fixed vector extends through **both** rotation discs and
every ordinary disc on the corresponding sheets. The transverse
derivative is again proportional to \(1/(x_l-c)\) with those
signs. It fails the affine test on at least three indices.
Thus the local ideal is the last pair's unordered smoothing
parameter by the one-column argument of W32.

When \(t=x_l\) impose the ordinary equation with \(q_l=0\)
by the cluster argument of W32. Over the field of the \(z_k\)
the other six radicals are independent modulo squares as functions
of \(c\). For the rank test specialize \(c=x_l\) and take
\(q_k=x_k-x_l\), reversing the first sign in increasing remaining
W9 order if \(\{h,l\}=\{3,9\}\) (the first index is then 1).
All 196 matrices are injective. This is a specialization of the
equations, with irreducibility justified just as in W32.
This proves W35.

### Rank certificates for the new families

The [Python checker](check_weil_lifts.py) uses the W23 order
of the 126 lines, working in the kernel of scaled root evaluation
at \((97,\omega-35)\). Equations at a disc stack \(1-r\) on
the displayed values. The eigenspaces used here commute with
reduction. Indeed root evaluation is split by its adjoint divided
by 378, a unit, and group averages for the groups of orders
2, 3, 4 and 6 have unit denominators, including for the cyclic
character projections. This gives the same column dimensions
in characteristic zero. All rank tests give lower bounds there.
The fixed-symbol argument uses that the six units remain distinct
and subtracts at most six minus the modular normal rank. Thus
each positive kernel size used for a derivative computation is
bounded on both sides. A full rank increase on adjoining the
derivatives is a test over the generic field. For example, take
the invertible pivot block which realizes the central rank modulo
97. The same block works over the localization in the variables
at that test, so kernel bases and their obstruction matrices
reduce there. For (62) the fixed plane supplies the same two
exceptional attachments generically. All other letters fix the
plane exactly, and nonzero differences persist by reduction.
Complex conjugation gives the other embedding, allowing conjugate
roots of unity and sheet choices.

For (58) and the two ends use the eight test values
\(42,46,50,76,65,96,75,72\) for \(z\), using \(s=1/z\)
in (59). They are assigned in remaining W9 order for (58).
At either end replace each letter in its \(H\)-orbit by the
least in its remaining cyclic orbit, retaining distinct options.
Sort the eight slots by increasing option count, breaking ties
by W9 index. The [rank search](check_weil_lifts.cpp) visits the
product of lists, pruning only when a prefix already has full
rank. For example the two choices of row \((1,0),(0,1)\)
followed by \((1,0),(1,1)\) leave exactly the first-first
choice deficient by one. For (63) take the first seven values
in W9 order. Coinciding test values downstairs in polynomial
rank tests would be harmless for an upper bound on generic
nullity. In (62) the eight squares are checked distinct.

### How much of the marked fibre is excluded?

Count in exactly the based local convention of W33. Include
simultaneous conjugation, every placement of the exceptional
discs and every assignment of the ordinary discs. Use paths
with the nine discs first, and \(c,t\) last. There are
**1305300465333043200** distinct local orbits in this union
for separated outer labels. The end calculations above apply
to the corresponding collisions. This counts the specified
families only.

| Family | Ordered seed orbit size | Ordinary multisets at fixed seed | Based local orbits |
|---|---:|---:|---:|
| W32 | 126 | 259200 | 1516975423488000 |
| W34, order two | 5670 | 8064 | 67353708802867200 |
| W34, order three | 10080 | 19764 | 1039061797414502400 |
| W35 | 181440 | 954 | 197367983692185600 |

Here the ordered seed is \(s\), \((a,b)\) or \((a,b,s)\)
respectively. In W35 use \(ab\) at the earlier exceptional disc,
including both generator orders. Within each row the checker
reaches all starts in one seed orbit under the ten W9 conjugations.
Transport to a fixed seed along a spanning tree and replace each
ordinary letter by its orbit under the **outer** group
\(\langle s\rangle,H\) or \(\langle ab,s\rangle\), respectively.
Enumerate distinct unordered multisets under the seed stabilizer.
The loops going out along the tree, crossing a generator edge
and returning generate it by cancellation along paths. A multiset
with multiplicities \(m_O\) contributes
\[
              (\textstyle\sum m_O)!\prod_O \frac{|O|^{m_O}}{m_O!}
\]
ordinary lists. These lists are disjoint for different multisets.
Multiply the sum by the seed orbit size. In W34 also multiply
by nine for placement and by two for the commuting factor orders
only. In W35 multiply by \(\binom92\) and divide by three. The
three ordered factorizations of a given rotation differ by
simultaneous rotation, which fixes the single and acts inside
each ordinary orbit. Each yields exactly the same ordinary
lists and the same local pure class at each rotation disc.
The four rows have disjoint product data. In particular these
counts do not identify a divisor by its degree or presume any
equidistribution of its specializations.

## Evidence and remaining search

Run from the root with assertions enabled and CPython 3.12.3.
The second command also uses NumPy 1.26.4 and GCC 13.3.0 (C++17).

~~~sh
python3 research/arithmetic/check_weil_divisors.py
python3 research/arithmetic/check_weil_lifts.py
~~~

The [checker](check_weil_divisors.py) uses the W9 roots and the
W23 reflection table. It checks the orbit of 80, both 250 ranks,
the constant-section ranks 126 and the augmented determinant.
The zero-column control has determinant zero. It checks the tensor
basis of W31, the ranks and signed fixed spaces for W32 and all
triple specializations. These finite checks do not verify the bundle,
limiting or Hodge arguments. Independent review should check the
right averaging, moving one label, both uses of (46), recovery from
(51), the odd evaluations in (55)–(56) and saturation at the last
node. For W33–W35 also review transport on appending pairs in the
[counting mode](check_weil_braids.cpp), the projections after
deletion, the annulus frames, (61)–(62) and the mixed terms at a
rotation centre. The checks are internal.

The remaining problem is to compute the two interior ideals of W31
on the entire marked curve. W33 supplies the local classification,
but the large counts include arbitrary generating attachments.
Even for one exceptional product W34 uses the specified eight
remaining letters. With two inverse rotations the case where
the moving reflection fails to commute with the crossed letters
is outside W35. One next test is to apply the deletion argument
with seven ordinary discs and a four-point outer cover. There
one must also rule out a bad divisor pulled back from a special
outer cross-ratio. Higher numbers of nonidentity products and
unrestricted doubled lists need separate control. No unchecked
list is thereby known to support a smooth jump.

For surviving second jumps check (48), including the single-label
derivative test at two, then the actual rational isogeny and its
integral effect. For the other route check (44) on the smaller
lattice, then algebraicity of the correspondence. No qualifying
divisor has been constructed or excluded in full. These restrictions
concern the specified kernel volume and give no lower bound for
arbitrary cycles on the eightfold.
