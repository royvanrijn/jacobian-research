# Where a twentieth branch point can help at seven

The spare parameter gives a transverse divisor quite easily. Getting a
new Hodge tensor on it is much more restrictive. For the kernel volume
of [W10](WEIL_SYLOW.md) there are **only finitely many candidate
divisors**, all components of an explicit section jump on the pointed
sphere. The list may be empty. An extra isogeny factor requires a larger
jump than the residual determinant test does.

W31 reduces the two ideals on the marked curve with one moving label
to 80 columns. W32 excludes smooth jumps approaching a family of
paired limits with that label still free. Other marked lifts remain
open.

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

## Evidence and remaining search

Run from the root with CPython 3.12.3 and the standard library,
with assertions enabled.

~~~sh
python3 research/arithmetic/check_weil_divisors.py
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
node.

The remaining problem is to compute the two interior ideals of W31
on the entire marked curve. In particular W32 controls only the
specified sheets. Even above the same paired base a braid crossing
two adjacent distinct blocks can put distinct letters in a disc.
For example a pure square twist on the middle letters of
\((a,a,b,b)\) with \(ab\) of order three changes the middle
pair to \((bab,a)\). Neither outer block then has trivial product.
The marked curve can acquire several components in the limit.
Connectedness before specialization would not force a zero to
specialize on a tested component. The other outer products and
attachments still require control, or one can calculate the local
elementary divisors directly on the smooth marked curve.

For surviving second jumps check (48), including the single-label
derivative test at two, then the actual rational isogeny and its
integral effect. For the other route check (44) on the smaller
lattice, then algebraicity of the correspondence. No qualifying
divisor has been constructed or excluded in full. These restrictions
concern the specified kernel volume and give no lower bound for
arbitrary cycles on the eightfold.
