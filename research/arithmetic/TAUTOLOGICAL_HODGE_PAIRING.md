# The top Hodge pairing and the homomorphism conjecture

Work over \(\mathbb C\), with rational Chow groups of stacks.
Put \(d=g(g+1)/2\), \(s=d-g\), and \(\lambda_i=c_i(\mathbb E)\)
for the rank \(g\) Hodge bundle on \(\mathcal A_g\). Write
\(\epsilon_g(z)=\int_{\overline{\mathcal A}_g}\bar z\,\lambda_g\)
in codimension \(s\), using any extension to a smooth toroidal
compactification. By [Canning–Molcho–Oprea–Pandharipande (CMOP), v4,
Theorems 1 and 3 and Definition 4](https://arxiv.org/pdf/2401.15768),
this is well defined, and its pairing on the tautological ring \(R\)
is perfect in complementary codimensions adding to \(s\). The projection
\(\mathsf{taut}\) is characterized by this pairing against \(R\).

**Theorem H1 (Multiplicativity).**
For all \(g\ge1\) and \(x,y\in\mathrm{CH}^*(\mathcal A_g)\),
\[
 \mathsf{taut}(xy)=\mathsf{taut}(x)\mathsf{taut}(y)
 \quad\text{in }R^*(\mathcal A_g).
\]
This is Conjecture 8 of [Canning et al., v3](https://arxiv.org/pdf/2601.04353).
The argument below is an internal proof awaiting independent review.

**Corollary H2 (Ordered complementary threefolds).**
Let \(J=\mathrm{Tor}_*[\mathcal M_6^{\rm ct}]\),
\(P=[\mathcal A_3\times\mathcal A_3]\) by ordered pushforward, and
\(N_n=[\mathrm{NL}_{6,(n,n,n)}]\) with the same ordering. For all \(n\ge1\),
\[
 \mathsf{taut}(JN_n)=D_n\,\mathsf{taut}(JP),\qquad
 \epsilon_6(JN_n)=\frac{D_n}{60480^2},\qquad
 D_n=n^{21}\prod_{p\mid n}\prod_{i=1}^3(1-p^{-2i}).
 \tag{1}
\]
At two and three the values are \(1/2520\) and \(351/140\).
The \(n=2\) answer has no contribution from transverse smooth incidences.

The key is to **move only the top Hodge form**. It has a compactly
supported representative differing from the invariant form by the
differential of a bounded form. Algebraic classes admit square-integrable
harmonic representatives. After the move, exterior multiplication by the
invariant top Hodge form kills their entire nonconstant part, pointwise.
This deals with a product of two classes without forming a ring structure
on intersection cohomology. The projection of a single Noether–Lefschetz
cycle and the large-\(n\) distribution alone do not give this step.

## A bounded transgression at the cusps

Pass to a neat finite-index level \(\Gamma\subset\mathrm{Sp}_{2g}(\mathbb Z)\).
Write \(G=\mathrm{Sp}_{2g}(\mathbb R)\), \(K=U(g)\),
\(X=\Gamma\backslash G/K\), \(X^*\) for its Baily–Borel compactification
and \(Y\to X^*\) for a smooth projective toroidal resolution.
Use the invariant metric and the homogeneous Hermitian metric on \(\mathbb E\).
Let \(b_j=c_j(\nabla^0)\) be the Chern forms of the invariant Nomizu
connection, with the usual Chern–Weil normalization.

**Lemma H3 (Compact representative).**
There are a closed smooth compactly supported \(2g\)-form \(b_c\) on \(X\)
and a bounded smooth \((2g-1)\)-form \(T\) on \(X\) with
\[
 [b_c]_{Y}=c_g(\overline{\mathbb E}),\qquad b_c-b_g=dT .
 \tag{2}
\]
Here the first class uses extension of the form by zero.

*Proof.* Use the journal numbering of [Goresky–Pardon (GP),
*Chern classes of automorphic vector bundles*](https://www.math.ias.edu/~goresky/pdf/chern.jour.pdf).
The group is simple over \(\mathbb Q\) up to its finite center, the domain
is Hermitian and the defining \(U(g)\)-module (or its dual, according to
the realization) gives the automorphic Hodge bundle. Use GP's control
data of Lemma 9.6 and patched connection \(\nabla^p\) of Definition 11.2.
Theorem 11.8 gives **controlled Chern forms**, and Theorem 13.2 extends
this connection smoothly to the canonical extension on \(Y\), here the
extended Hodge bundle. We give the support and norm arguments since a
comparison just in ordinary cohomology on \(X\) would be insufficient.

On a proper stratum of genus \(h\) the module restricted to \(U(h)\)
splits as the Hodge module and \(g-h\) trivial coordinates. The patched
connection there preserves this splitting and is the trivial connection
on the latter coordinates. Indeed the Nomizu connection does so, and in
every further induction from genus \(k<h\) the linear Levi
\(\mathrm{GL}_{h-k}\) acts within the first \(h\) coordinates.
This follows from the block inclusion in the complexified compact group
in GP §8 and the induction formula (10.3.1). Equivalently, on the old
trivial summand one is inducing the trivial representation with its
trivial extension. Affine patching preserves the assertion. Thus the
degree \(g\) Chern **form** on each proper stratum vanishes. By control
(GP §4.1), \(b_c=c_g(\nabla^p)\) vanishes in a neighborhood of each
boundary point. Compactness of \(X^*\) gives compact support in \(X\).
The smooth extension of the form to \(Y\) must then be its extension by
zero, giving the first assertion.

We check that \(A=\nabla^p-\nabla^0\) and the patched curvature \(F_p\)
are bounded in the invariant metrics, including at intersections of
tubes. The following details strengthen the integrability needed for a
single form in GP Remark 16.6.

1. For a parabolic \(P=U G_h G_\ell\) attached to a boundary component
   the projection to its Hermitian factor has bounded differential.
   Indeed \(P\) acts transitively on the domain and the projection is
   equivariant for \(P\to G_h\). Its operator norm is therefore constant.
   There are only finitely many block sizes, and conjugation transports
   the metrics. The same applies on each lower domain.
2. Every partition coefficient \(B_Z^\epsilon\) used by GP has bounded
   differential on each stratum. Near a point of a lower stratum \(W\)
   it vanishes or is pulled back from a smooth function on \(W\) by
   \(\pi_W\), by (3.2.2)–(3.2.5) and comparability of intersecting tubes.
   Shrink around that point so the projection lies in a relatively
   compact chart of \(W\). Part 1 bounds the differential. A finite
   cover of the compact stratum closure proves the bound, for each of
   the finitely many parameters used in the construction.
3. Proceed inductively in genus. In the homogeneous frame over
   \(a=u a_h a_\ell\in P\), on a left-translated tangent vector with
   Lie algebra components \(U',H',L'\), the connection induced from
   the patched lower connection has matrix
   \[
     d\rho_\ell(L')+\omega_h^p((L_{a_h})_*H').
   \]
   In GP Proposition 10.3 the conjugation by \(\rho_\ell(a_\ell)^{-1}\)
   disappears by Proposition 12.2, also immediate here from the
   trivial block just described. This matters since the linear
   Levi is noncompact. Use a fixed bounded linear right inverse of
   \(\mathfrak p_P\to\mathfrak g_0/\mathfrak k_0\) at the base point,
   translated by \(a\), where \(\mathfrak p_P=\operatorname{Lie}(P)\).
   Translation gives isometric moving frames on the base and Hodge
   fibres. The lower connection matrix on such vectors is bounded
   by the inductive bound on its difference from Nomizu and the
   fixed Lie algebra projection for Nomizu. The same projection
   bounds the upper Nomizu matrix. Thus each induced connection
   differs from the upper Nomizu connection by a bounded tensor.
   Its curvature is bounded by the lower curvature bound and GP
   Corollary 10.5, using part 1. The induction begins with a point.
4. Write the affine combination as \(\nabla^0+\sum f_i A_i\), where
   \(A_i\) are the induced differences. The terms in its curvature
   use \(F_0\), \(df_i\wedge A_i\), \(f_i d_{\nabla^0}A_i\) and
   quadratic terms in the differences. All are bounded, since
   \(d_{\nabla^0}A_i=F_i-F_0-A_i\wedge A_i\). This proves both
   inductive bounds. Local lifts suffice, as the estimates are
   invariant and there are finitely many strata.

For \(\nabla_t=\nabla^0+tA\), the curvature is
\((1-t)F_0+tF_p+(t^2-t)A\wedge A\), uniformly bounded.
If \(Q_g\) is the polarized Chern polynomial for \(c_g\), take
\(T=g\int_0^1 Q_g(A,F_t,\ldots,F_t)\,dt\). Differentiating the Chern
form and applying the Bianchi identity gives (2). \(\square\)

## Harmonic lifts and the nonconstant part

**Lemma H4 (Lifts).**
The ordinary complex cohomology class on \(X\) of a cycle extending
to \(Y\) has a smooth closed and coclosed \(L^2\) representative.

*Proof.* The intersection complex on \(X^*\) is a direct summand of
the derived pushforward of the constant complex on \(Y\), with matching
shifts, by the decomposition theorem. See [Weber, Corollary 1.10 and
appendix](https://www.mimuw.edu.pl/~aweber/ps/pur.pdf). Here the proper
map is an isomorphism over \(X\), so the retraction can be normalized
to be the identity there. Applying it to the class on \(Y\) gives a
lift in \(IH^*(X^*)\). By [Looijenga, *L²-cohomology of locally
symmetric varieties*, theorem on p. 3](https://www.numdam.org/article/CM_1988__67_1_3_0.pdf),
the fine complex of locally square-integrable forms with square-integrable
differential **on the compactification**, for our Hermitian arithmetic
quotient and trivial coefficients, represents the intersection complex.
It restricts to the ordinary de Rham resolution on \(X\). This gives a
smooth closed \(L^2\) representative on \(X\).

Subtract its orthogonal projection onto the \(L^2\) closure of differentials
of compactly supported smooth forms. The result is distributionally closed
and coclosed, hence smooth by elliptic regularity. Its integrals against
closed compactly supported complementary test forms have not changed,
by Stokes and \(L^2\) continuity. Poincaré duality with compact supports
gives the same ordinary class. This avoids any need to lift the cycle
itself to an allowable intersection chain. \(\square\)

Let \(\mathfrak g=\mathfrak k\oplus\mathfrak p\) denote the
complexified Cartan decomposition. An \(L^2\) form of degree \(m\)
is an element of
\[
  (L^2(\Gamma\backslash G)\otimes \textstyle\bigwedge^m\mathfrak p^*)^K.
\]
Write \(\alpha_0\) for the projection of \(\alpha\) on constant
coefficient functions in this model. It is an invariant form, and
\(\alpha_\perp=\alpha-\alpha_0\).

**Lemma H5 (Pointwise annihilation).**
If \(\alpha\) is \(L^2\) harmonic on \(X\), then
\[
                         b_g\wedge\alpha_\perp=0 .                 \tag{3}
\]

*Proof.* We first specify exactly which \(K\)-types to consider.
In the irreducible unitary decomposition of the right regular
representation, a nonzero component of a harmonic form occurs only
where the Casimir acts by zero and the representation shares a
\(K\)-type with \(\bigwedge^m\mathfrak p\).

Here are details for the noncompact quotient. For orthonormal real
bases \(X_i\) of the noncompact and \(Y_a\) of the compact directions
(use the Killing form and its negative respectively), write \(R\)
for right differentiation, \(\varepsilon_i\) for exterior multiplication
by the dual of \(X_i\), and \(\iota_i\) for contraction. The exterior
derivative is \(\sum\varepsilon_i R_{X_i}\) since the horizontal bracket
has zero horizontal component. Its formal adjoint is
\(-\sum\iota_i R_{X_i}\) by Haar invariance. Consequently
\[
 \Delta=-\sum_i R_{X_i}^2-\sum_{i,j}\varepsilon_i\iota_j R_{[X_i,X_j]}
       =-\sum_i R_{X_i}^2+\sum_a R_{Y_a}^2 .
\]
Indeed the \(Y_a\)-coefficient of \([X_i,X_j]\) is
\(B(X_i,[Y_a,X_j])\) for the Killing form \(B\), so the corresponding
exterior algebra operator is the infinitesimal \(K\)-action, equal
to \(-R_{Y_a}\) on equivariant functions. Thus the Casimir kills each
coefficient distributionally. To pass to the unitary direct integral,
smooth a coefficient by right convolution with a compactly supported
smooth approximate identity. Centrality preserves the equation. For
each smoothing function \(f\), application of the Casimir to \(R(f)\)
is convolution by the Casimir derivative of \(f\), a bounded operator
which decomposes fibrewise. On irreducible fibres the Casimir acts by
a scalar, so a countable approximate identity puts the original vector
on the zero-scalar fibres. The \(K\)-invariance condition decomposes
by compact averaging. This argument includes residual contributions.

By [Vogan–Zuckerman, *Unitary representations with non-zero
cohomology*, Proposition 3.2, Theorems 2.5 and 4.1 and Corollary
3.7](https://www.math.utah.edu/~ptrapa/math-library/vogan/vogan-zuckerman-nonzero-composiio-53-1984.pdf),
such an irreducible has nonzero relative cohomology and Harish-Chandra
module \(A_{\mathfrak q}\) for a \(\theta\)-stable parabolic
\(\mathfrak q=\mathfrak l+\mathfrak u\). We use trivial coefficients,
connected semisimple \(G\) with finite center and connected \(K\).
Conjugate its defining element \(H\in i\mathfrak k_0\) to a real
diagonal in the compact Cartan, dominant for the compact positive
roots. Write \(\mathfrak p_+,\mathfrak p_0,\mathfrak p_-\) for the
positive, zero and negative eigenspaces of \(H\) on \(\mathfrak p\)
(these subscripts refer to \(H\), not holomorphic type).
Then \(\mathfrak p_+=\mathfrak u\cap\mathfrak p\).
The only common \(K\)-type has highest weight the sum \(\mu\) of
the weights in \(\mathfrak p_+\), with multiplicities. Indeed the
other possible highest weights in Theorem 2.5(c) have larger
\(H\)-value than the maximum in the entire exterior algebra.
If \(\mathfrak p_+=0\) the module is trivial and yields constants.

Identify \(\mathfrak p^*\) with \(\mathfrak p\) by the invariant
bilinear metric. Every vector of weight \(\mu\) in the exterior algebra
contains the whole top wedge of \(\mathfrak p_+\) and no negative
direction, by maximality of its \(H\)-value. The tensor factor of the
differential form uses the **dual** \(K\)-type. Its lowest weight is
\(-\mu\) and its lowest vectors likewise contain the whole top wedge
of \(\mathfrak p_-\). In a wedge with such a vector, only the part
of the invariant form \(b_g\) lying entirely in
\(\bigwedge\mathfrak p_0^*\) can survive. Indeed any term involving
nonzero weights must use both signs to have \(H\)-value zero. Since
wedge with \(b_g\) is \(K\)-equivariant, it suffices to show
\[
                   b_g|_{\mathfrak p_0}=0\quad(H\ne0).           \tag{4}
\]

For this, pass to the compact dual \(\mathrm{Sp}(g)/U(g)=\mathrm{LG}_g\),
where \(\mathrm{Sp}(g)\) denotes the compact symplectic group.
The invariant curvature on a symmetric space is given by the isotropy
action on \(-[u,v]_{\mathfrak k}\). Replacing real noncompact tangents
by \(iu,iv\) changes just the curvature sign. Hence it suffices to
restrict the compact-dual Hodge Chern form to the orbit of the identity
component of the centralizer of \(iH\) through the base point.
Its tangent complexifies to \(\mathfrak p_0\).

Here is the bundle on that orbit explicitly. In the ambient symplectic
space \(V\oplus V^*\), with base Lagrangian \(V\), the zero block of
\(H\) gives a smaller Lagrangian Grassmannian. For each distinct positive
absolute eigenvalue \(t\) on \(V\), put \(a=\dim V_t\), \(b=\dim V_{-t}\).
The weight-\(t\) space \(W=V_t\oplus V_{-t}^*\) pairs perfectly with
the weight-\((-t)\) space \(W^*\). The compact centralizer acts by
\(U(W)\) and its dual there. A Lagrangian in this orbit takes the form
\(S\oplus\operatorname{Ann}(S)\), \(S\in\mathrm{Gr}(a,W)\).
Thus the orbit is the product of those Grassmannians and the zero-block
factor. The corresponding bundle summand is \(\mathcal S\oplus\mathcal Q^*\)
for the universal subbundle and quotient (or its dual throughout).
Its top Chern class is
\[
 (-1)^b c_a(\mathcal S)c_b(\mathcal Q)
 =(-1)^b c_{a+b}(W\otimes\mathcal O)=0 ,
\]
including \(ab=0\). At least one such summand occurs. The restricted
top Chern form represents zero and is invariant on a compact symmetric
space. Average a primitive over the compact transitive group. The resulting
invariant primitive has zero differential by the symmetric bracket
relation, so the form itself vanishes. This proves (4), hence annihilation
on every nontrivial fibre. Invariant wedge acts on the finite exterior
factor and is bounded, so the result holds in \(L^2\) and by smoothness
pointwise. \(\square\)

## Proof of multiplicativity

For \(x,y\) of codimensions \(i,j\) and a tautological polynomial \(P\)
of codimension \(s-i-j\ge0\), lift the cycles to a smooth toroidal
compactification and pull back to a compatible neat level resolution.
The latter map to the compactified stack is proper of generic stack
degree \(e=[\mathrm{Sp}_{2g}(\mathbb Z):\Gamma]\), and the extended Hodge
bundle pulls back to its canonical extension (choose compatible cone
refinements, as in [Iribar López, v2, §2.3](https://arxiv.org/pdf/2411.09910)).
By the projection formula and (2), for the harmonic lifts \(\alpha,\beta\)
from H4,
\[
 \begin{aligned}
 e\,\epsilon_g(xyP)
   &=\int_X b_c\wedge\alpha\wedge\beta\wedge P(b)\\
   &=\int_X b_g\wedge\alpha\wedge\beta\wedge P(b)\\
   &=\int_X b_g\wedge\alpha_0\wedge\beta_0\wedge P(b).
 \end{aligned}                                                    \tag{5}
\]
The first equality uses ordinary de Rham representatives on the open
because \(b_c\) is compactly supported. For the second, the primitive
\(T\wedge\alpha\wedge\beta\wedge P(b)\) is \(L^1\) by H3, boundedness
of invariant forms and Cauchy–Schwarz. Its differential is also \(L^1\).
On the complete metric use compactly supported distance cutoffs equal
to one on radius \(R\), zero beyond \(2R\), with weak derivative bounded
by \(2/R\). Stokes with these Lipschitz cutoffs and dominated convergence
give zero integral of the differential. The last equality is (3).
No product of three unrestricted \(L^2\) forms is needed.

Invariant forms are polynomials in the \(b_i\) over \(\mathbb C\).
Indeed the compact dual identifies invariant forms with its cohomology
by averaging and the symmetric bracket argument. Its cohomology is
generated by the Chern classes of the tautological bundle (CMOP §3.2),
and the curvature sign above respects generation. Choose a polynomial
\(Q_x\) representing \(\alpha_0\) this way. Taking \(y=1\) in (5) and
applying the same formula to \(Q_x(\lambda)\), with the invariant
representative, gives identical pairings against every complementary
tautological class. Invariant forms are closed and coclosed, and \(L^2\)
by finite volume. Thus \(Q_x(\lambda)=\mathsf{taut}(x)\) in \(R_\mathbb C\),
independently of lift and polynomial. Likewise for \(y\). Applying (5)
to both polynomials now proves H1 by perfectness, then by descent of
the equality of rational classes. If \(i+j>s\) both sides vanish by
the socle bound. This proves the assertion for arbitrary Chow classes
by linearity. \(\square\)

## The genus-six intersection

Here \(d=21\), \(s=15\), \(\operatorname{codim}J=6\) and
\(\operatorname{codim}N_n=9\). The ordered gluing stack \(G_n\) consists
of two principally polarized threefolds \(A,B\) and an anti-isometry
\(A[n]\to B[n]\). Write \(\pi:G_n\to\mathcal A_3^2\) for forgetting
the anti-isometry and \(f:G_n\to\mathcal A_6\) for quotienting by its
graph. Addition of the two embedded factors recovers this presentation
from an ordered complementary pair. Indeed both restrictions are \(n\)
times principal polarizations, the two embeddings are primitive and
the isotropic kernel projects isomorphically to each \(n\)-torsion
group. Conversely the graph intersects each factor trivially and the
polarization descends to a principal one. Thus \(N_n=f_*1\), as in
Iribar López §2.2, Remark 11. When using level bases with a fixed
anti-isometry \(r\), the compatible simultaneous basis changes are
\(s\) and \(rsr^{-1}\). The actual graph is part of the data.

The finite étale degree of \(\pi\) is the torsor size
\(|\mathrm{Sp}_6(\mathbb Z/n)|=D_n\), also for \(n=1\). Over \(\mathbb F_p\)
successively choose a nonzero vector and a partner pairing to one, then
pass to their symplectic complement. This gives
\(p^9\prod_{i=1}^3(p^{2i}-1)\). Each further lift contributes \(p^{21}\)
by smoothness of the symplectic group of dimension 21, and CRT gives
(1). The isogeny identifies \(f^*\mathbb E_6\) with the pullback of
the sum of the two Hodge bundles. On a common smooth refinement of
toroidal compactifications of the gluing stack the same identities
hold by functoriality of canonical extension, as in Iribar López §2.3.
One can first take full symplectic bases so the graph is fixed, then
divide the pushforwards by the common covering degree. For every
tautological polynomial \(U\) of codimension six, projection along
\(\pi\) now gives
\[
  \epsilon_6(N_n U)=D_n\int_{\overline{\mathcal A}_3^2}
  \lambda_3^{(1)}\lambda_3^{(2)} U(\mathbb E_3^{(1)}\oplus\mathbb E_3^{(2)})
  =D_n\epsilon_6(P U).
\]
This recovers the specialization of Iribar López Theorem 3.
The exponents \(4,0,-4\) sum to zero, the
ratios of elementary divisors are one, \(d_{\rm pol}^7=(n^3)^7\), and
the last product gives the three stated Euler factors. Consequently
\(\mathsf{taut}(N_n)=D_n\mathsf{taut}(P)\). Iribar López Theorem 6 assumes
both cycles are supported on the nonsimple locus. Canning et al.
Theorem 7(iii) treats \(P=N_1\), via a stronger Torelli pullback
calculation in their §3.6. H1 supplies the remaining product
step for all \(n\), proving the first equality of (1).

For the number, H1 and the defining pairing give
\(\epsilon_6(JP)=\epsilon_6(\mathsf{taut}(J)P)\).
Use the pushforward convention of Canning et al. §1.3, p. 5,
\[
 \mathsf{taut}(J)=768\lambda_1\lambda_2\lambda_3
       -2304\lambda_2\lambda_4+\frac{948096}{691}\lambda_1\lambda_5 .
\]
[Faber, §4, pp. 9–11](https://arxiv.org/pdf/alg-geom/9706006)
uses **half** the compactified Torelli pushforward. Doubling his
formula and setting \(\lambda_6=0\) gives this expression by CMOP (7).
Only the first two coefficients enter here.

Pull back to the ordered product, using compatible toroidal refinements
as in Iribar López §§2.3–3.1. The top class pulls back to
\(\lambda_3^{(1)}\lambda_3^{(2)}\). Hence for the other factors one may
set both third classes to zero since each squares to zero. Write \(a,b\)
for the first classes. The two total Chern polynomials become
\(1+az+a^2z^2/2\) and \(1+bz+b^2z^2/2\), with \(a^4=b^4=0\) in
this calculation by Mumford's relation. In the product the coefficients
of \(z^3,z^4,z^5\) are \(ab(a+b)/2,a^2b^2/4,0\). The coefficient
of \(a^3b^3\) in the pullback of \(\mathsf{taut}(J)\) is therefore
\(768\cdot6/4-2304/4=576\). CMOP (4) gives
\[
 \int_{\overline{\mathcal A}_3} a^3\lambda_3
   =2\gamma_3=\frac{2}{24\cdot240\cdot504}=\frac1{1451520}.
\]
Thus \(\epsilon_6(JP)=576(2\gamma_3)^2=1/60480^2\).
Equivalently the projected class in (1) is
\((D_n/(60480^2\gamma_6))\lambda_1\cdots\lambda_5\).

| \(n\) | \(D_n\) | \(\epsilon_6(JN_n)\) |
|---:|---:|---:|
| 1 | 1 | \(1/3657830400\) |
| 2 | 1451520 | \(1/2520\) |
| 3 | 9170703360 | \(351/140\) |

## What the transverse measure sees

Form \(Z_n=\mathcal M_6^{\rm ct}\times_{\mathcal A_6}G_n\). The
intersection is the pushforward of the refined pullback by the diagonal
of \(\mathcal A_6\), of dimension \(15+12-21=6\). The normal bundle
of the locally immersed gluing branch is
\(\mathbb E_A^\vee\otimes\mathbb E_B^\vee\) of rank nine, by the
off-diagonal block of the period tangent. The same description
works on a level chart through a self-intersection, one branch at a
time. For a smooth clean component the excess factor is the top Chern
class of the cokernel of the curve tangent map to this normal bundle.
In general the refined class is the zero-section pullback of the
normal cone in the pulled-back normal bundle, locally cutting out the
branch. Equation (5) pairs the **whole** pushed-forward Chow product,
so includes these terms even on singular or intersecting components.

At a smooth transverse solution in [G6.2–G6.4](GENUS_SIX_COMPLEMENTARY_THREEFOLDS.md#the-joint-law),
fix the first threefold and its identification. In marked coordinates
the derivative in \((c,b)\) is the invertible \(21\)-by-\(21\) matrix
\([dt_c,-k_*I]\). Thus locally \(Z_n\) is étale over the first
threefold moduli space. The refined multiplicity is one, including
after fixing that first point. The squared absolute determinant in
G6.4 is the real change of variables for averaging such solutions.
It is not a factor in their local algebraic lengths.

For a fixed curve representative the maps \(q:J(C)\to A\) with
connected kernel and \(qq^\dagger=n\) label the ordered decompositions
with first factor identified with \(A\). The second factor and graph
are intrinsic once \(q\) is fixed. With this identification the stack
mass in a finite transverse fibre over the specified object \(A\) is
the sum of \(1/|\operatorname{Aut}C|\) over the maps. Forgetting the
identification at that isomorphism class further divides by
\(|\operatorname{Aut}(A,\lambda_A)|\), by groupoid cardinality.
This includes the two signs of \(q\) before division. There is no
additional division for a basis of \(B\), nor for the exchange of
factors. Passing to an unordered image cycle would halve \(N_n\)
and \(P\). Replacing \(J\) by the reduced Torelli image would
independently halve \(J\).

The insertion \(\lambda_3^{(1)}\lambda_3^{(2)}\) has bidegree
\((3,3)\), whereas fixing the first factor has bidegree \((6,0)\).
Even where one can use the étale chart
above, integration of such an insertion involves the variation of
the second factor as the first moves. G6.4 is a compact-window limit
with one target fixed. H3 and (5) remove the noncompact ends for the
pairing at **each** \(n\). They give no tightness assertion for the
positive transverse measures. Separating nodes are still in compact
type and contribute through the refined product. At \(n=1\) the
entire intersection lies over singular curves, since a smooth
Jacobian is indecomposable.

**Proposition H6 (Excess at two).**
At \(n=2\) the mixed period derivative at any smooth incidence has
rank at most seven. In particular no smooth point is transverse even
with both factors variable.

*Proof.* The sign change on just one factor preserves the graph
because it acts trivially on 2-torsion. It induces a polarized
involution of \(J(C)\) with eigenspaces of dimension three each.
By [strong Torelli, Milne, Theorem 12.1](https://jmilne.org/math/xnotes/JVs.pdf#page=38),
up to the global sign it comes from a curve automorphism \(\sigma\).
This is an involution by faithfulness on canonical forms (in the
hyperelliptic case the deck involution acts by \(-1\)). Its quotient
\(D\) has genus three by invariant differentials, with two branch
points by Riemann–Hurwitz. Invariant quadratic differentials descend
to quadratic differentials on \(D\) with at most simple poles along
the branch divisor, as is seen in \(z\mapsto z^2\). Their dimension
is \(8\) by Riemann–Roch. Thus the anti-invariant part has dimension
\(15-8=7\). The target mixed tangent block is entirely anti-invariant
and the curve derivative is equivariant. Duality gives the bound.
The directions from varying either diagonal block project to zero in
the mixed block, so fixing the first block cannot restore surjectivity. \(\square\)

There really are eight-dimensional smooth families in this intersection.
Choose a smooth genus-three curve, two distinct branch points and a
square root \(L\) of their divisor bundle (finitely many choices).
For the associated double cover \(\pi_C:C\to D\), pullback on Jacobians
has trivial kernel. Indeed for nontrivial degree-zero \(M\) we have
\(H^0(C,\pi_C^*M)=H^0(D,M\oplus ML^{-1})=0\) since \(\deg L=1\).
Norm composed with pullback is multiplication by two, hence the induced type is
\((2,2,2)\). The dimension is \(6+2\) since the automorphism group of
each covering curve is finite. Thus the nonzero number at two cannot
be obtained by counting isolated transverse maps.

## Separating the prime Hecke branches

**Proposition H7 (Prime correspondence).**
Let \(T_p\) be the unnormalized correspondence of multiplier \(p\),
pulling back by the source and pushing by the target, as in Iribar
López §4. Write \(L_r=\prod_{i=1}^r(p^i+1)\), \(L_0=1\), and
\(P_r=[\mathrm{NL}_{6,(1^r,p^{3-r})}]\) by ordered pushforward.
For every prime \(p\), in Chow,
\[
                  T_p P=\sum_{r=0}^3 L_r^2 P_r .                 \tag{6}
\]
In particular \(P_0=N_p\), \(P_3=P\).

*Proof.* Over a product the kernel is a Lagrangian \(H\subset V\oplus W\)
of two symplectic six-spaces over \(\mathbb F_p\), with the sum pairing.
Let \(I=H\cap V,\ I'=H\cap W\). The projections have images
\(I^\perp,{I'}^\perp\) by self-orthogonality. Dimensions give
\(\dim I=\dim I'=r\). Modulo \(I\oplus I'\) we have precisely a graph
of an anti-isometry between the two reduced spaces. The two images
of the factors are quotients by \(I,I'\) with type \((1^r,p^{3-r})\).
Indeed the lattice of the first factor is enlarged by the lifts of
\(I\) divided by \(p\), with form multiplied by \(p\). In an adapted
symplectic basis this makes \(r\) elementary divisors one. The
discriminant pairing is that on \(I^\perp/I\), and similarly on the
other side.

Conversely, for either ordered image with lattice \(\Lambda\) and
form \(E\) of this type, the original isogeny onto it amounts to a
sublattice \(\Lambda'\) of index \(p^r\) on which \(E/p\) is integral
and unimodular. Modulo \(p\), its image has dimension at least \(6-r\)
by the index and at most \(6-r\) by isotropy for a rank \(2r\) form.
Equality forces \(p\Lambda\subset\Lambda'\), and the image contains
the radical and chooses a Lagrangian in the symplectic quotient.
Every such choice works by the determinant. There are \(L_r\) choices,
by counting pairs of a line and a Lagrangian containing it and using
the symplectic quotient by the line. The choices on the two images
are independent. Composing with their given addition isogeny yields
a multiplier-\(p\) map and recovers \(H\). These inverse descriptions
work locally with torsion marked and descend, so give stack degrees
\(L_r^2\), proving (6). \(\square\)

More precisely, put
\[
 C_r=\prod_{i=0}^{r-1}\frac{p^{6-i}-p^i}{p^r-p^i},\qquad
 m_r=C_r^2\,|\mathrm{Sp}_{6-2r}(\mathbb F_p)|.
\]
Counting independent orthogonal vectors and dividing by the number
of ordered bases gives \(C_r\) choices of \(I\). Thus the source degree
of branch \(r\) is \(m_r\), with \(\sum m_r=L_6\). On that branch the
source and target Hodge bundles agree by isogeny, also on compatible
toroidal refinements. Pushing forward tautological tests with the
top insertion gives \(L_r^2\,\mathsf{taut}(P_r)=m_r\mathsf{taut}(P)\).
One can now test **each** branch against \(J\). By (5) first replace
\(J\) by its invariant polynomial, then pull the polynomial and
insertion through the isogeny. This gives
\[
                 L_r^2\epsilon_6(JP_r)=m_r\epsilon_6(JP).
\]
For \(r=0\) the source degree is \(D_p\) and the target degree is one.
This is the prime correspondence proof. The full Hecke degree alone
only controls a sum and cannot isolate this branch. For composite
\(n\), the graph cover \(G_n\) gives the same direct calculation
without assumptions on iterating \(T_p\).

### A discrepancy for unequal elementary divisors

For the mixed branches use the degree quotient in the **proof** of
Iribar López Theorem 3, §3.1, p. 15. There is a discrepancy with the
displayed formula in the statement, also visible in the
[journal version](https://www.cambridge.org/core/journals/forum-of-mathematics-pi/article/noetherlefschetz-cycles-on-the-moduli-space-of-abelian-varieties/C8676ACD8A2CB8DE0E028D7644505B57).
In equal dimensions put \(\delta=(1^r,p^{3-r})\) and
\[
 F=\deg\varphi_\delta=p^{7(3-r)}
       \prod_{j=r+1}^3(1-p^{-2j}),\qquad
 S=|\mathrm{Sp}_{6-2r}(\mathbb F_p)|.
\]
Here \(F\) is Proposition 25, while \(S\) is simply the number of
symplectic bases of the polarization kernel. The degree quotient is
\(F^2/S\). Indeed \(F/S=C_r/L_r\) by cancellation of the finite
products, so it equals \(m_r/L_r^2\) by the independent proof of H7.
The prefactor before \(d_{\rm pol}^7\) in the printed Theorem 3 is
\(S/F\) by Proposition 27. The degree quotient needs its reciprocal.
For instance at \((1,2,2)\) one has \(F=15120,\ S=720\).
The stated expression gives \(720\), whereas
\(15120^2/720=2857680/9=317520\). For \((n,n,n)\) the prefactor
is one, so this issue does not affect H2.

## Checks and review scope

The formulas above are written proofs. Run
`python3 research/arithmetic/check_hodge_pairing.py` from the repository
root with Python 3.12 (standard library). The internal run on CPython
3.12.3 gives the table above. One computation uses the split Hodge
bundle, the other uses the product projection on p. 4 of Canning et al.
and reduces the compact top monomials by
\(\lambda_i^2=2\sum_{j=1}^i(-1)^{j+1}\lambda_{i-j}\lambda_{i+j}\)
with \(\lambda_0=1,\ \lambda_{>6}=0\). The check also compares the
four branches with the degree quotient, the printed expression and
the total Lagrangian count at two and three. It only tests arithmetic
consequences of the formulas.

Independent review should focus on the uniform metric estimates in
H3, the passage from harmonic forms to the dual extremal weights in
H5, the two \(L^2\) factors in (5), and the stack degrees of (1) and
(6). The result computes the total refined pairing. It supplies neither
a component-by-component excess decomposition nor a bound for escape
of the counting measures. No priority claim, external review, formal
verification or independent replay is implied.
