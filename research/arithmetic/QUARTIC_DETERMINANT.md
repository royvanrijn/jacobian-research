# The determinant on the 21st power of a quartic K3

For the proposed counterexample the question is whether **any** algebraic
cycle has nonzero primitive alternating component. Zheng's pencil gives a
test of proposed obstructions. Its construction uses a special presentation
of the full primitive cohomology. The global sign of the determinant
explains where the cycle could live, but supplies no construction by itself.

The pencil input remains [conditional](ZHENG_INTEGRAL_POWERS.md#a-single-multiplier-on-the-square-cover).
The results below on the universal family use no cycle conjecture or
determinant construction. They give an exact test over the orientation
cover, exclude a class of transfers even using arbitrary mixed Hodge
classes, and restrict the geometry of every possible irreducible witness.
They leave algebraicity on a very general quartic undecided.

## Audit of the pencil construction

The sources are Dongzhe Zheng's Hexagon preprints
[quartic, 2612.07734v1](https://hexagonmath.org/pdf/2612.07734v1)
and [Dwork, 2612.04681v1](https://hexagonmath.org/pdf/2612.04681v1).
For rational algebraicity on the pencil it suffices to reach quartic
Proposition 2.2. Theorem B gives a stronger identity in relative Chow
motives. It takes the nonzero cycle as input in its proof on p. 9.

### From five monomials to rank 21

In [the quartic equation](ZHENG_QUARTIC.md) take the five signed terms
in order as projective coordinates \(z_i\). On the torus \(w=1\), the
coefficient-free ratios to the last monomial have trivial kernel. Indeed
\(x^4=1,\ y=x^{-3},\ z=y^{-3},\ z^3=1\) force \(x=1\).
The unique primitive relation up to sign and the equation on this torus
are
\[
 \gamma=(27,-36,12,-4,1),\qquad \sum z_i=0,\qquad
 \prod z_i^{\gamma_i}=t\prod\gamma_i^{\gamma_i}
                    =t(27/256)^7 .
\]
The exponents cancel coordinate by coordinate, and the two minus signs
contribute positive sign. Thus this really is the open model of Dwork
(14.1), with \(d_\gamma=2\), gcd one and no opposite pair.

Cancel the common entries, with multiplicity, between
\(\mu_{27}\sqcup\mu_{12}\sqcup\mu_1\) and
\(\mu_{36}\sqcup\mu_4\). Write \(C_j\) for the roots of exact order \(j\).
The two remaining spectra are
\[
 R=C_1\sqcup C_3\sqcup C_{27},\qquad
 S=(\mu_4\setminus\{1\})(C_1\sqcup C_9).
\]
They have sizes \(1+2+18=3(1+6)=21\). Their products are \(1,-1\),
respectively. The quotient of reciprocal polynomials has linear
coefficient \(-1\) from the last entry of \(\gamma\), excluding any common
nontrivial rotation. The coprimality condition for a *Tate complement*
in Dwork Proposition 14.1 fails here, for example at \(27,36\).
Only the pure summand and its comparison are used.

Given the identification of this rank-21 summand with \(W_2H^2\) of
the open, restriction from the quartic is onto it by the weight
filtration for a smooth compactification. The hyperplane class restricts
to zero, so primitive restriction is an isomorphism by dimension. The
graph closure of the identity on the common open, followed by primitive
projection, realizes the isomorphism from the projective gamma summand
to the quartic. It agrees with the identity upon restriction. The
absolute irreducibility asserted in Dwork Lemma 13.1 and the indefinite
primitive pairing exclude finite monodromy, since an invariant positive
form would be proportional to the indefinite one. These are the checks
for the infinite orthogonal case of Dwork Lemma 15.1 used in Theorem 16.1.

### Where the odd tensor enters

[Dwork Theorem 16.1, pp. 35–37](https://hexagonmath.org/pdf/2612.04681v1#page=35)
uses 21 successive length-one modifications at \(t\) of bundles on
\(\mathbf P^1_z\) marked at \(0,1,\infty\). At the scalar composite
\((1-z/t)I/(1-1/t)\), the intermediate choices form the complete flag
variety \(F\) of \(\mathbf C^{21}\). In the triangular presentation
\(L+zU\), the endomorphism \(-L^{-1}U-t^{-1}I\) strictly lowers the flag.
This identifies a neighbourhood with an open in \(T^*F\) containing
its entire zero section. The finite character is constant along that
section. With dual coefficients its self-intersection, up to the
normalization of the lift, is
\[
 \int_F c_{210}(T^*F)=(-1)^{210}\chi(F)=21!
\]
by the Schubert cells. This detects a nonzero image **in ordinary
cohomology** before restricting to the open of standard intermediate
bundles. It does not compute the integral multiple on the quartic.

Write \(\rho_i,\sigma_i\in\mathbf Q/\mathbf Z\) for the exponents of
\(R,S\). The restriction needs an argument. At the first nonstandard
bundle, Lemma 3.2 produces a torus acting on the continuations with
character of exponent \(\rho_i-\sigma_j\ne0\). The claimed vanishing
of compact cohomology follows by comparing translation with that
nontrivial twist, fibre by fibre over the prefixes. Duality for the
inverse character gives ordinary restriction. On the standard locus
the steps separate into 21 systems \(E_l\), \(0\le l<21\), on
\(\prod_i u_i=t\), \(u_i\ne0,1\), with Kummer coefficients
\[
 \prod_i [u_i]^{\rho_i}[u_i-1]^{\sigma_{i-l}-\rho_i}.
\]
Indices are cyclic. Lemma 13.1 puts the cohomology of each character
in degree 20 and compares it with a projective root cover.

On the section the diagonal entries at the ends are \(t/(t-1)\) and
\(-1/(t-1)\). Around 1 the character is
\(\exp(2\pi i\sum_i(\sigma_i-\rho_i))=-1\). After identifying the
systems over \(\mathbf C\) by rigidity, the flat line is fixed by
\(\mathrm{SO}_{21}\) and negated by a reflection. In tensor degree 21,
individual sign changes force each index to occur once, and
permutations then force alternation. This identifies the line. It
remains essential to get there by algebraic correspondences.

### Which comparison has to be algebraic

Dwork Proposition 14.1 uses the permutation system \(V_f\) of
\(f(x)=\prod_i(x-p_i)^{\gamma_i}\) for distinct finite \(p_i\), with
the constant line removed. Its degree as a map is 40. The defect away
from 0 and infinity is
\((2\cdot40-2)-((40-3)+(40-2))=3\) by Riemann–Hurwitz.
Thus the unsuspended comparison in Proposition I.5 has
\(d=3,\ s=21,\ l_{\rm extra}=0\), both required lengths positive.
In (13.1) the weight-two summand for matching \(l\) is obtained from
\[
 E_l\otimes J\big(I(V_f),(\rho_i-\sigma_{i-l})_i\big)(21).
\]
Here \(I(V_f)\) is the list of nonzero interior inertia exponents,
stable under negation by the permutation representation. Each list
has length 24 and sum zero modulo one by the determinant relation.
Together the lists contain 21 copies of \(I(V_f)\) and **all** 441
cross differences once. The combined multiset is stable under
negation. There are no zeros, and the half entries occur an even
number of times by the sum. The inverse-pair and join correspondences
therefore give a joint Tate factor of twist
\(-504/2+21^2=189\) over the coefficient field. The degree check is
\(21\cdot20-2\cdot189=42\). No individual Jacobi line needs to be Tate.

On a common finite cover the comparisons, after choosing bases of
the constant lines, agree with the rigidity identifications up to a
common isomorphism and separate nonzero scalars. This follows by
Schur's lemma since the connected monodromy still acts irreducibly.
Thus the tested tensor lands in the required line. The primitive
alternating projector is rational, so a nonzero component in a rational
basis of the coefficient field suffices. The graph comparison then
lands on the quartic. Quartic Proposition 2.1 gives the cover
\(m^2=1-t\), also [checked by elimination](ZHENG_INTEGRAL_POWERS.md#the-galois-action-on-the-line).

**Audit limit.** The calculations check the application and signs
conditional on the cited geometric comparisons. A substantive point
for further verification is Dwork Appendix I, Lemmas I.2 and I.4 and
Proposition I.5, pp. 87–92. The central incidence must give a nonzero
map on the projected local vanishing cycles, with transposes inverse
after normalization, and the transported maps must survive on the
projective summands. A local system isomorphism by itself would leave
that step open. This audit does not certify the full thimble argument,
the independent Kimura input or the Chow lifting used for products.

Even allowing the five coefficients to vary freely gives only one
parameter after torus translations and overall scaling, since the
exponent configuration affinely spans dimension three. The primitive
periods of smooth quartics vary in 19 dimensions. The argument below
also obstructs combining many such families by correspondences.

## The universal test

Let \(U\subset\mathbf P^{34}_{\mathbf C}\) parametrize smooth quartic
equations and let \(\pi:\mathcal X\to U\) be the universal surface.
Write \(X=X_u,\ h=c_1(\mathcal O_X(1)),\ V=h^\perp\subset H^2(X,\mathbf Q)\).
Use this rank-21 **primitive** local system everywhere. It agrees with
the transcendental part at Picard rank one. At a Picard jump it also
contains the extra primitive divisor classes. Its Hodge numbers
\((1,19,1)\) make \(\det V(21)\) of type \((0,0)\), where the twist
is applied after taking the determinant.

The orientation cover \(p:U^+\to U\) is the square root of the divided
discriminant, a section of \(\mathcal O(108)\), with the root valued in
\(\mathcal O(54)\). Indeed [Saito, Theorem 3.5](https://arxiv.org/pdf/1110.1717#page=12)
gives sign \(+1\) for \(n=2,d=4\), the ambient line is fixed, and
comparison identifies the character with the Betti determinant.
The cover is étale here and connected, already by restriction to the
pencil. Write \(\iota\) for its involution. A flat generator \(\epsilon\)
on \(U^+\) changes sign under \(\iota\). This is the obstruction before
base change in [lelong_ridge, §4](https://rstation.ai/problems/hodge_conjecture/papers/77).
Over \(U^+\) the obstruction disappears.

Put \(n=21,\ o=h^2/4\), and use the relative correspondences given
fibrewise by
\[
 P=\Delta_X-o\times X-X\times o-\tfrac14 h\times h,\qquad
 A=\left(\frac1{n!}\sum_{\sigma\in\mathfrak S_n}
       \operatorname{sgn}(\sigma)\,\Gamma_\sigma\right)P^{\boxtimes n}.
\]
On fibre cohomology \(A\) is the self-adjoint idempotent onto the
alternating line in \(V^{\otimes n}\). This assertion only uses
fibrewise projectors. Choose the signed basis sum convention for
\(\epsilon\) on the integral primitive lattice. Its square is
\(-4n!\) by [the lattice calculation](ZHENG_INTEGRAL_POWERS.md#the-lattice-and-its-orientation).
If \(A\,\mathrm{cl}(Z)=c\epsilon\) for a codimension-\(n\) cycle on
\(X^n\), then
\[
             \deg(Z\cdot A_* Z)=-4n!c^2.                         \tag{1}
\]
In particular nonvanishing can be tested without choosing a sign.

**Proposition QD1 (equivalent tests for algebraicity).**
The following conditions are equivalent for cycles with rational coefficients.

1. The geometric generic fibre over \(\mathbf C(U)\) has a codimension-\(n\) cycle
   \(Z\) with \(\deg(Z\cdot A_* Z)<0\).
2. On \(\mathcal X^{\times_U n}\times_U U^+\) there is an
   anti-invariant rational cycle of codimension \(n\) whose fibre
   classes are \(\epsilon\), after a single rational normalization.
3. For one Hilbert polynomial in the Segre embedding a component of
   the relative Hilbert scheme dominates \(U\) and its top cycles have
   strictly negative (1).
4. The primitive determinant line is algebraic on a very general fibre.
   Equivalently, it is algebraic on every smooth fibre.

Here the generic test can be defined by the degree in (1), preserved
under field extension, or on complex fibres of a spread. This avoids
using a Betti fibre at a transcendental extension of \(\mathbf C\).

**Proof.** Assuming condition 1, descend the equations of the cycle to a
finite extension of \(\mathbf C(U^+)\), apply \(A\), and spread over a
connected finite étale cover of a dense open in \(U^+\). Such a cover
is obtained by normalizing and shrinking in characteristic zero.
After a further shrink the cycles are flat and the nonzero degree test
persists by compatibility of intersection with restriction. On this
cover the projected class is a fixed \(c\epsilon\) with \(c\ne0\).
Trace to the oriented open multiplies it by the degree since every
sheet sees the same generator. Take a closure over \(U^+\), apply
\((1-\iota^*)/2\) and divide by the nonzero scalar. The class of a
cycle on the smooth total space restricts to a flat section by smooth
properness, so the equality persists across the omitted fibres, using
refined restriction. Tracing all the way to \(U\) would give zero.
Conversely restriction to the generic point recovers the first test.
Condition 2 also implies algebraicity on every fibre.

For the converse from very general fibres, one integral subvariety
in the support of a rational witness already has nonzero projection.
For a fixed degree-\(n\) Hilbert polynomial the parameter scheme is
projective over \(U\) by [Nitsure, Theorem 5.3](https://arxiv.org/pdf/math/0504590#page=24)
with \(E=\mathcal O\) and the relative Segre embedding. On a resolution
of each reduced irreducible component pull back the universal family.
The ambient product over the resolution is smooth. By flatness a
locally free resolution of the structure sheaf restricts to one on
each fibre. Its degree-\(n\) Chern character there is the class of
the top cycle, including multiplicities
([Stacks, 0FEW](https://stacks.math.columbia.edu/tag/0FEW), proof,
and [0FEY](https://stacks.math.columbia.edu/tag/0FEY)).
Hence (1) is constant on the component, including specializations.
Its image in \(U\) is closed. There are only countably many polynomials
and finitely many components for each. A countable union of proper
closed subsets cannot contain very general complex points. Thus some
witnessing component dominates, and a closed point of its generic
fibre gives the first test over a finite extension. This proves QD1.

This specializes in the direction of
[Varesco, Proposition 2.22](https://arxiv.org/pdf/2203.09778v3#page=15).
At a jump one can contract the extra primitive divisors against a dual
basis to recover the smaller transcendental volume, and conversely
adjoin these divisors by exterior product. Compare also the bounded
Chow images for degree two in
[cm_symmetry_scout, §3](https://rstation.ai/problems/hodge_conjecture/papers/154/v1).
A dense supply of fibres with witnesses of uncontrolled Hilbert
polynomial does not imply condition 3.

In particular the proposed vanishing is **equivalent** to every
component with negative (1) having proper image. It would disprove
the rational Hodge conjecture on a very general \(X^{21}\). The
statement about a cycle-class image here always concerns restriction
to fibres. No vanishing of the total cohomology of the family is needed.

## What can be transferred from smaller families

**Theorem QD2 (mixed Hodge classes).**
Fix a countable list of smooth projective families over smooth complex
algebraic bases of dimension at most 18. For a very general quartic
\(X\), take any finite product \(Y=\prod_i Y_i\) of fibres from the
list, with repetitions and independently chosen parameters. Every
rational Hodge class on \(X^a\times Y\) is invariant under
\(\mathrm{SO}(V_{\mathbf C})\) acting on the primitive parts of the
\(X\) factors alone. If \(a<21\), it is invariant even under
\(\mathrm O(V_{\mathbf C})\). More generally this last conclusion
holds for cycle classes when either their dimension or codimension
is below 21, regardless of \(a\).

The list must be fixed before taking the very general point. The sum
of the base dimensions is unrestricted. In particular one may include
both Zheng pencils and smooth projective models of their auxiliary
families over open curves and finite covers.

**Proof.** The marked period of \(V\) has complex rank 19 on \(U\).
Indeed the normal sequence identifies the Kodaira–Spencer kernel
in \(H^0(\mathcal O_X(4))\) with the image of
\(H^0(T_{\mathbf P^3}|_X)\). These spaces have dimensions 34 and 15
respectively by the hypersurface and Euler sequences,
\(H^1(\mathcal O_X)=0\), and \(H^0(T_X)=0\) by contraction with
a holomorphic symplectic form. The period differential on deformations
is contraction by that form
([Huybrechts, Chapter 6, Propositions 2.4 and 2.8](https://www.math.uni-bonn.de/people/huybrech/K3Global.pdf#page=107)).
Thus the real oriented positive two-plane of the period ranges over
an open set in the Grassmannian of such planes in signature \((2,19)\).

Fix \(a\), the families and an even cohomological degree \(2q\).
Over \(U\) times the auxiliary bases use the integral degree-\(2q\)
variation modulo torsion, twisted by \(q\). This is polarizable by
relative hard Lefschetz and primitive decomposition, scaling a rational
polarization to be integral. After clearing denominators every rational
Hodge class is represented up to scaling on one of the finite algebraic
spaces of bounded integral Hodge classes from
[Cattani–Deligne–Kaplan, Theorem 1.1](https://arxiv.org/pdf/alg-geom/9402009#page=2).
On each there is a tautological locally flat class. Exclude from \(U\)
the closures of images of components not dominant over \(U\). There
are countably many exclusions over all choices, including the norm
bound. This use of algebraicity permits auxiliary parameters depending
on \(X\).

On a dominant irreducible component take a small smooth analytic ball
where projection to \(U\) is submersive. Trivialize the factor local
systems there. The class is one fixed tensor in the cohomology of
the product. At each point of the ball take the infinitesimal generator
of the joint Hodge circle, acting with exponents \(p-q'\) on types
\((p,q')\). It kills the tensor. Let \(\mathfrak g\) be the real Lie
algebra generated by all these tuples in
\[
          \mathfrak{so}(V_{\mathbf R})\oplus
                 \bigoplus_i\operatorname{End}(H^*(Y_i,\mathbf R)).
\]
The action on \(X^a\) is diagonal and fixes \(1,h,o\). The first
projection of \(\mathfrak g\) is surjective. Indeed these generators
on \(V\) are twice the infinitesimal rotations of the period planes.
Under \(\mathfrak{so}(V_{\mathbf R})\simeq\bigwedge^2 V_{\mathbf R}\)
their span contains \(x\wedge y\) for an open set of pairs \((x,y)\).
A linear functional vanishing on them vanishes identically by bilinearity.

For each auxiliary index \(i\) let \(\mathfrak k_i\) be the kernel
in \(\mathfrak g\) of projection to its endomorphisms. Shrink the ball
to the simultaneous constant-rank locus for its maps to the auxiliary
bases. On a local fibre of the \(i\)-th map the \(i\)-th Hodge circle
is constant. The quartic period varies there, since its differential
has rank 19 and that map has rank at most 18. The period plane is
recovered as the image of its infinitesimal rotation. Subtracting two
generators on this fibre therefore gives an element of \(\mathfrak k_i\)
with nonzero first projection. This projection is an ideal, hence the
whole simple \(\mathfrak{so}(2,19)\).

Now take the iterated bracket of all the \(\mathfrak k_i\). It lies
in their intersection because they are ideals, and still projects
onto the first factor because that factor is perfect. For one index
use the kernel itself, for none use \(\mathfrak g\). Thus the tensor
is killed by the full first Lie algebra acting alone. Complexifying
and using connectedness gives the asserted special orthogonal
invariance. This property persists throughout the component by
parallel transport, including its singular points, since the
primitive pairing and the factor decompositions are flat.

In a complex orthonormal basis the changes of two signs force all
21 index multiplicities of any nonzero coefficient in \(V^{\otimes m}\)
to have the same parity. If \(m<21\) some index is absent, so all are
even and a single reflection fixes the tensor too. A term with \(m\)
primitive slots requires at least \(2m\) degrees both in cohomology
and in complementary degree. This proves the final assertions.

Consequently any expression assembled from such orthogonally invariant
inputs by
linear combinations, exterior and cup products, permutations, coordinate
pullbacks and pushforwards, diagonals and composition of correspondences
is still orthogonally invariant. The orthogonal action on the K3
cohomology ring preserves multiplication and integration because the
product on \(V\) is the pairing times \(o\). This excludes even
unknown mixed cycles used in these operations below the indicated
threshold. In particular there is no nonzero Hodge map from \(V\) to
the cohomology of these auxiliary products with any Tate twist.

At exactly 21 primitive slots the parity argument allows each basis
index once. Signed transpositions of determinant one then force
alternation. The possible odd part is precisely the volume times an
auxiliary Hodge class, including the scalar when \(Y\) is a point.
The bound on the auxiliary bases is also essential to this argument.
A 19-dimensional slice transverse to the projective coordinate changes
can have full period rank, and the graph to another copy of the same
surface already correlates the two actions.

## A constraint on every witness

**Proposition QD3 (simultaneous exterior powers).**
Suppose the rational Hodge classes in \(V^{\otimes j}\) are
\(\mathrm{SO}(V_{\mathbf C})\)-invariant for \(1\le j\le21\),
with the appropriate twists. This holds for a very general quartic
by QD2, and for [the ZQ1 fibres](ZHENG_QUARTIC.md) by their Hodge
group calculation. Let \(Z\subset X^{21}\) be any integral subvariety
of dimension 21 with negative (1), and \(W\to Z\) any smooth projective
resolution. Then, for \(1\le m\le20\), pullback from the indicated
subsets of coordinates gives a Hodge injection
\[
  \bigoplus_{\substack{I\subset\{1,\ldots,21\}\\ |I|=m}}
       \bigwedge^m V\ \longhookrightarrow\ H^{2m}(W,\mathbf Q).
                                                                    \tag{2}
\]
Every such projection has dimension at least \(m+1\). In particular
each pair projection is either dominant onto \(X^2\) or has image a
divisor that does not have rational singularities.

**Proof.** Write \(f_i:W\to X\) for the maps to the factors. The functional
\[
        (v_1,\ldots,v_n)\longmapsto
          \int_W \prod_i f_i^*v_i
\]
is special orthogonal invariant by the projection formula and the
hypothesis for \(j=n\). By the last parity calculation it is alternating,
and (1) makes it a nonzero volume functional \(D\).
For \(I\) in increasing order let \(a_I\) be cup product of the
pullbacks after normalized antisymmetrization of the inputs.
Pair \(a_I(\alpha)\) with \(a_{J^c}(\beta)\), where \(|J|=m\).
For \(I=J\) integration gives \(D(\alpha\wedge\beta)\) up to the
sign of the slot shuffle, a perfect pairing.

For \(I\ne J\), each of the \(k=|I\setminus J|\) repeated factors
gives a scalar pairing times a point class. Before antisymmetrizing,
what remains is an algebraic functional on \(n-2k\) primitive slots,
by inserting those point classes and projecting away unused slots.
This number is odd and strictly between 0 and 21. The functional
vanishes by the same sign test. The pairing matrix is therefore block
diagonal with perfect blocks, proving (2). In particular
\[
 b_{2m}(W)\ge {21\choose m}^2,\qquad
 h^{m+1,m-1}(W)\ge {21\choose m}{19\choose m-1}.
\]
The second inequality counts wedges containing the holomorphic
two-form and \(m-1\) primitive classes of type \((1,1)\).

For an image \(Y_I\) take a resolution \(\widetilde Y_I\), then a
smooth common resolution of the graph of \(W\dashrightarrow\widetilde Y_I\).
Pullback from \(W\) stays injective by birational push-pull.
The \(I\)-th summand factors through \(H^{2m}(\widetilde Y_I)\), so
this group has nonzero type \((m+1,m-1)\). Hence \(\dim Y_I\ge m+1\).
Compare the individual alternating maps of
[cm_symmetry_scout, §3](https://rstation.ai/problems/hodge_conjecture/papers/154/v1).
Here the off-diagonal vanishing forces the copies to be independent.

For \(m=2\) a proper image \(Y\) has dimension three. Its resolution
has \(h^{3,1}\ge19\) from this one summand, and hence
\(h^{0,2}\ge19\) by duality. On the other hand \(X\) has Picard group
\(\mathbf Zh\), by the \(j=1\) hypothesis and primitivity of \(h\).
Künneth and \(H^1(X,\mathcal O_X)=0\) give
\(\mathcal O(Y)=\mathcal O(a,b)\) on \(X^2\). Both entries are positive
by effectivity and dominance onto each factor. For \(r>0\),
\(H^0(X,\mathcal O(-r))=H^1(X,\mathcal O(-r))=0\) by the quartic
hypersurface sequence. Künneth gives vanishing in degrees 2 and 3
for \(\mathcal O(-a,-b)\). Thus \(h^2(Y,\mathcal O_Y)=2\) by the
divisor sequence. Rational singularities would give the same number
on the resolution, a contradiction.

For example, (2) forces \(b_{20}(W)\ge352716^2=124408576656\).
Even a very large lower bound is compatible with algebraicity.
The proof also applies to the full-group members of Zheng's pencil
if its cycle input holds. It cannot by itself separate them from a
very general quartic.

## Deforming the pencil while retaining a rational orientation cover

**Proposition QD4 (a transverse family).**
Put \(u=27/256,\ c=u^7,\ A_s=1-u^2s\). Consider
\[
 F_{s,t}=-x^4+x^3y+y^3z+z^3w+s z^4-ctw^4.
\]
At each smooth point of \(s=0\) the two parameters have independent
period differentials. Nevertheless the primitive determinant character
over \(\mathbf C(s,t)\) is given by
\[
                         1-A_s^3t.
\]
In particular on \(A_s\ne0\) the parameter \(v=A_s^3t\) keeps the
orientation cover \(m^2=1-v\) unchanged as \(s\) varies. On a very
general member QD2 holds with auxiliary bases of dimension at most one.

**Proof.** For the gradient resultant of a length-\(j\) chain write
\(R_j\) with the diagonal coefficients as arguments. Set \(D=-ct\)
and use \(\doteq\) for equality up to a nonzero numerical constant.
The [first-variable elimination](ZHENG_INTEGRAL_POWERS.md#the-galois-action-on-the-line)
gives
\[
\begin{aligned}
 R_2(s,D)&\doteq D^2(s^3D-u),\\
 R_3(0,s,D)&\doteq R_2(s,D)^2D^3,\\
 R_3(u,s,D)&\doteq R_2(s,D)^2R_2(s-u^{-2},D),\\
 R_4(-1,0,s,D)&\doteq R_3(0,s,D)^2 R_3(u,s,D)\\
 &\doteq t^{20}(1+u^6s^3t)^6(1-A_s^3t).
\end{aligned}
\]
Indeed the first derivative for leading coefficient \(a\) factors
as \(x_1^2(4ax_1+3x_2)\). The double factor gives the square of the
tail resultant. For \(a\ne0\) the linear factor contributes
\((4a)^{3^{j-1}}\) and changes the next coefficient by \(-u/a^3\).
For \(a=0,j=3\) restriction to \(x_2=0\) leaves coordinate cubes
with coefficients \(1,4D\), giving the factor \(D^3\). The binary
identity at \(s=0\) follows by polynomial continuation. The square
class now follows by Saito as in QD1.

At \(s=0\), the functional \(4ct[z^4]+[zw^3]\) on quartic forms,
where brackets extract a coefficient, kills all \(x_i\partial_j F\)
and \(w^4\) but detects \(z^4\). Also \(w^4\) is outside the span
of the coordinate derivatives \(x_i\partial_j F\). Indeed in a
putative expression the coefficients of \(x\partial_y F\) and
\(y\partial_x F\) must vanish by the unique terms \(xy^2z,x^2y^2\).
Only the diagonal derivatives then affect the five original monomials.
Comparing \(x^4,x^3y,y^3z,z^3w\) in order forces their coefficients
all zero. The normal sequence and local Torelli calculation in QD2
give the rank claim.

For the transfer assertion use the same bounded Hodge loci as in QD2
over the smooth parameter open in \(\mathbf A^2\). On a dominant
component, the planes now vary in only two dimensions. Take
\(\mathfrak g\) to be the Lie algebra of the rational algebraic
stabilizer of the fixed tensor in the product of \(\mathrm{SO}(V)\)
and the general linear groups on the auxiliary cohomologies. It
contains the joint infinitesimal circles on the ball. Its group
projection to the first factor is a rational algebraic subgroup
containing the quartic Hodge circles on an open set. After marking
on the connected universal cover of the smooth parameter open, the
circle matrices vary real analytically. The defining equations thus
hold also over \((0,-3)\), where the Hodge group is full by ZQ1.
The projection is therefore surjective, also on Lie algebras in
characteristic zero. The rest of the kernel argument applies because
the period rank on a general ball is two and each auxiliary base
has dimension at most one.

This makes extension in \(s\) a specific test. For a fixed smooth
pencil parameter \(v\), the family \(t=v/A_s^3\) preserves the
orientation even before passing to a cover over \(\mathbf C\).
The second relation among the six monomials prevents a direct
application of the five-term identification above. One would need
a new comparison or a deformation of a witness. Success over this
two-dimensional base alone would still leave the universal case open.

There is still a product presentation. On \(y=1\) set
\(\phi=-x^4+x^3,\ p=z/\phi,\ q=w/z\). Away from zero denominators
and \(p=-1\) the equation becomes
\[
           \phi^3\,\frac{p^4}{1+p}\,(s+q-ctq^4)=-1,
\]
with inverse \(z=p\phi,\ w=qz\). This follows by dividing the original
equation by \(\phi(1+p)\). The determinant in Dwork Theorem I.1
and Proposition I.5 refers to a block made from repeated copies of
one finite local system, with the top alternating projection on its
local vanishing factors. This presentation has three different maps.
It supplies no such identification for the top exterior power of
the cohomology of the surface. Finding a comparison for this mixed
product is a concrete alternative to deforming the flag cycle.

### A larger family from the same elimination

The same argument reaches a family of period rank nine. Take an
arbitrary ternary quartic \(H(y,z,w)\) and put
\[
 G=H-u y^4,\qquad F_H=-x^4+x^3y+G.
\]
Write \(\Delta\) for the ternary gradient resultant. The first
derivative in \(x\) gives the identity
\[
                  \operatorname{Res}(\nabla F_H)
                   \doteq \Delta(G)^2\Delta(H),
\]
since the two restrictions are \(x=0\) and \(x=3y/4\). On the
smooth open both plane curves are smooth. The orientation field is
rational over \(\mathbf C\). Indeed in a coefficient chart write
\(H=\lambda H_0\) with one coefficient of \(H_0\) fixed to one.
The resultant has degree \(3\cdot3^2=27\), so the square class is
\(\lambda\Delta(H_0)\). Replace \(\lambda\) by a square root of this
product as a rational parameter.

To compute the period rank, a linear coordinate variation yielding a
ternary form has the shape
\[
 (ax+L)F_x+(bx+M)F_y+(cx+N)F_z+(dx+P)F_w
\]
where the four capital letters are ternary linear forms. Vanishing
of the terms of \(x\)-degrees \(4,3,2,1\) gives in turn
\(b=4a,\ M=4L-3ay,\ L=0,\ bG_y+cG_z+dG_w=0\).
The three partials of \(G\) have no common projective zero and hence
form a regular sequence. There are no constant or linear syzygies,
since the Koszul relations have cubic coefficients. Only
\(NG_z+PG_w\) remains, of dimension six. The Euler relation already
accounts for scalar changes of equation. Local Torelli gives rank
\(15-6=9\). This family contains the pencil, so the proof by
specialization of the Hodge circles in QD4 applies here too, with
auxiliary base dimensions at most eight. Rationality of the orientation
field gives no implication about rational cycles on the relative power.

### A three-point obstruction on the oriented base

**Proposition QD5 (radial pencils).**
Through every smooth Zheng member there is a pencil whose orientation
cover is rational but whose primitive local system, even projectively,
cannot be a rational pullback of a rank-21 system of the form in Dwork
Lemma 13.1. This holds on the radial \(\lambda\)-line itself and after
each power base change, including the orientation cover.
More generally a common cover must satisfy the genus bound (3) below.

Fix \(t\ne0,1\) finite. In the preceding family take
\[
 H=\lambda H_0,\qquad H_0=u y^4+y^3z+z^3w-ctw^4.
\]
At \(\lambda=1\) this is Zheng's equation. The direction is transverse
to the original pencil. At this member \(3[y^4]-[yz^2w]\) kills
\(w^4\) and each \(x_i\partial_j F\), and takes value \(3u\) on \(H_0\).
The orientation character over \(\mathbf C(\lambda)\) is \(\lambda\).

**Proof.** The binary form at \(y=0\) has simple roots. On \(y=1\),
\(h=H_0(1,z,w)\) has exactly nine critical points given by
\[
 w=-1/(3z^2),\qquad z^9=-4ct/27,\qquad
 \det\operatorname{Hess}(h)=-27z^4,\qquad h=u+3z/4 .
\]
The critical values are distinct and nonzero, since \(z=-4u/3\)
would force \(t=1\). This proves smoothness of \(H_0\). For finite
nonzero \(\lambda\) the only singularities therefore occur at \(x=0\)
and \(\lambda=u/h_{\rm crit}\) by the two restrictions in the
resultant. Each of these nine fibres has a single \(A_2\) point.
Indeed the local equation is \(x^3(1-x)+\lambda h-u=0\).
Absorb \(1-x\) by a cube root and use the Morse lemma in \(z,w\)
to get \(ab=\tau-X^3\) with \(\tau=u-\lambda h_{\rm crit}\).

Here is a local check of the monodromy. Cut out a small polydisc
\(|X|\le\delta,\ |a|,|b|\le R\) with \(R^2>2\delta^3\) and
\(|\tau|\ll\delta^3\). The boundary faces and their intersections
are transverse, so the outside and the boundary are locally trivial
over the whole small parameter disc by proper submersion. The central
boundary is a rational homology three-sphere. The parametrization
\((a,b,X)=(v^3,-w'^3,vw')\) identifies it with a star-shaped
three-sphere modulo the free action of \(\mu_3\) of weights \(1,-1\).
Thus local middle homology splits off by Mayer–Vietoris over
\(\mathbf Q\).

For \(\tau\ne0\) project the inside to the \(X\)-disc. Remove the
interiors of three small discs about the roots of \(X^3=\tau\),
each mapped isomorphically to a small disc by \(\tau-X^3\).
Over the remainder the fibre is an annulus with circle coordinate
\(\arg a\). Over each small disc the total piece contracts by scaling
\(a,b\) to zero. The three boundary tori generate the second homology
of the annulus bundle freely, by the three base loops times the circle.
Mayer–Vietoris identifies local \(H_2\) with the kernel on \(H_1\)
of the tori mapping to the bundle. This is the sum-zero space of
the three fibre circles. A turn of \(\tau\) cyclically permutes them,
as is also seen by rotating \(X\) by a third of the angle and \(b\)
by the full angle. Consequently the primitive spectrum is
\(1^{19},\zeta_3,\zeta_3^2\), with semisimple action. The hyperplane
class removed from full cohomology is fixed.

Put \(\lambda=r^k\) for any \(k\ge1\). Away from \(0,\infty\)
all local actions are trivial or of this same type. Suppose the
projective system were pulled back by a degree-\(d\) rational map
from the \(r\)-line, \(d>0\). The source matrices at \(0,\infty\)
in [Dwork Lemma 13.1](https://hexagonmath.org/pdf/2612.04681v1#page=29)
have one Jordan block per eigenvalue. For such an invertible matrix
\(M\), each eigenspace of \(M^e\) has dimension at most \(e\),
since each of the at most \(e\) roots contributes at most one
eigenvector in characteristic zero. Thus every point over either
end, except possibly \(r=0,\infty\), has ramification index
\(e\ge19\). At the source point 1 the difference from identity has
rank one, giving an eigenspace of dimension exactly 20. This agrees
projectively with neither local type, so points above 1 outside the
same exceptions have \(e\ge2\). The number of distinct preimages of
the three points is at most \(2+2d/19+d/2<d+2\), whereas
Riemann–Hurwitz gives at least \(3d-(2d-2)=d+2\).
A constant pullback cannot have the displayed nontrivial actions.

There is also a bound for a common cover. Let \(C\) be a smooth
connected projective curve of genus \(g\) mapping to the radial
line with degree \(N\ge1\) and to the hypergeometric line with
degree \(d\ge1\). If the two projective systems agree on a common
open, then
\[
                            53(g-1)\ge82N.                        \tag{3}
\]
Indeed let \(q\) count points over the nine \(A_2\) values with
radial ramification index indivisible by three. In counting these
points from the \(9N\) sheets, a point of index \(e\) costs
\(e-\mathbf1_{3\nmid e}\le3(e-1)/2\). Riemann–Hurwitz gives
\(q\ge9N-3(g-1+N)=6N-3(g-1)\). Such points must be over the two
hypergeometric ends. Indeed \(\operatorname{rank}(M^j-I)\le1\)
at 1 for every positive power by factoring out \(M-I\), leaving an
eigenspace of dimension at least 20. Thus \(19q\le2d\).
Counting preimages of the three hypergeometric points now gives
\[
 d-2g+2\le2N+2d/19+d/2,\qquad
 15q/4\le15d/38\le2(N+g-1).
\]
Combining the inequalities gives (3). In the excluded range \(q>0\)
also rules out a constant system. This proves QD5. Higher-genus
comparisons allowed by (3), larger systems with subquotients and
direct constructions on the 21st power are outside this obstruction.

## A deformation test through the pencil

Fix a smooth quartic \(X_0\), for example the member at \(t=-3\).
For each Hilbert polynomial let \(B_P\subset U\) be the closed union
of the witnessing images in QD1. A negative solution to algebraicity
would mean that every \(B_P\) is proper. At \(X_0\) one only needs
to consider those containing \(X_0\). For any such proper \(B_P\),
the directions of projective lines through \(X_0\) contained in its
projective closure form a proper closed subset of the space of
directions, by restricting defining equations to a line. Thus for
a very general direction, either some \(B_P=U\), or each \(B_P\)
meets the smooth part of the line in a finite set. In particular
a single fixed polynomial working at infinitely many parameters
of such a line would settle algebraicity positively.

Equivalently, test whether **any** witness on the fixed fibre can
occur as the top cycle of a flat Hilbert family along a very general
line through it, allowing finite ramified base change and reducible or
nonreduced limits. Indeed a dominant component gives a point over a
finite extension of the function field of the line by proper
surjectivity after base change. Properness extends it over the chosen
point of the normalized curve. Conversely such a deformation forces
the whole line into the corresponding closed image on its smooth
part. First-order failure for a particular representative is
insufficient, especially after ramification.

**Open question QD6.**
Does every component with negative (1) have
proper image in \(U\)? A proof must also treat cycles with all pair
projections dominant and arbitrary Hilbert polynomial. Neither the
failure of lower-dimensional transfers nor the existence of a
determinant on a special curve decides this.
