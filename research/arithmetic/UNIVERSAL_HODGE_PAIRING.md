# Tautological projection on powers of the universal abelian variety

Work over \(\mathbb C\) with rational Chow groups of stacks. Let
\(p:\mathcal X_g^s\to\mathcal A_g\) be the fibre power of the universal
principally polarized abelian variety, with \(\mathcal X_g^0=\mathcal A_g\).
Write
\[
 d=g(g+1)/2,\qquad f=gs,\qquad D=d+f-g .
\]
Use the Hodge classes \(\lambda_i\) pulled back from the base, the
symmetric theta classes \(\theta_i\) rigidified at zero, and the Poincaré
classes \(\eta_{ij}\) rigidified on both axes. They generate \(R_s\).
Write \(\epsilon_s(z)=\epsilon_g^{\rm base}(p_*z)\) in codimension \(D\),
where the base evaluation integrates an extension against \(\lambda_g\)
on a smooth toroidal compactification. This is the evaluation of
[Canning et al., arXiv:2601.04353v3](https://arxiv.org/pdf/2601.04353)
(hereafter C), (46). Indeed one can push an extension down first.
Any boundary error pairs to zero by [Canning–Molcho–Oprea–Pandharipande
(CMOP), Theorem 3](https://arxiv.org/pdf/2401.15768). By C, Definition 42 and
Theorem 43, \(R_s\) has perfect pairing in degrees adding to \(D\).
Define \(\mathsf{taut}_s(x)\) as the unique element of \(R_s\) with
the same pairings as \(x\) against \(R_s\). In degrees above \(D\)
the projection is zero.

**Theorem U1 (Universal homomorphism).**
For \(g\ge1,\ s\ge0\) and
all \(x,y\in\mathrm{CH}^*(\mathcal X_g^s)\),
\[
 \mathsf{taut}_s(xy)=\mathsf{taut}_s(x)\mathsf{taut}_s(y).
 \tag{1}
\]
In particular the kernel is the radical of the full Chow pairing.
For \(s=0\) this is [H1](TAUTOLOGICAL_HODGE_PAIRING.md).
Definition 46 in C formulates (55) for a pair. The discussion there
gives the case of one factor from the base assuming
the base homomorphism conjecture, and Corollary 54 gives a particular
Abel–Jacobi pair. The statement here concerns the universal space.
Projection on a fixed special fibre can behave differently (C, Proposition 39).

**Corollary U2 (Speculation 53, P1).**
Let \(g\ge2,\ n,s\ge0\), and
let \(A\in\mathbb Z^{s\times n}\) have every row sum zero. Use the proper
Abel–Jacobi map \(a=\mathrm{aj}_A:\mathcal M^{\rm ct}_{g,n}\to
\mathcal X_g^s\) of C, (56). Let \(z=[\mathrm{PR}_{g,s}]\) be the
pushforward over \(\mathcal A_1\times\mathcal A_{g-1}\) with a single
chosen elliptic factor and all \(s\) elliptic coordinates zero. Then
\[
 \Delta_{g,A}=a^*(z-\mathsf{taut}_s(z))
 \in K_{g,n}\cap R^{g-1+s}(\mathcal M^{\rm ct}_{g,n}).
 \tag{2}
\]
More generally the pullback difference lies in the kernel for any cycle
\(z\) for which \(a^*z\) is tautological. In particular it applies to
the whole family in C, Theorem 51. If the convention
\(\mathcal A_0=\mathrm{pt}\) is used for \(g=1,\ n\ge1\), the product
cycle is already tautological and (2) is zero. No rank condition is
imposed on \(A\).

The product convention in (2) is the one computed in C, §5.7 and
used in §6.3. In the repeated product printed over \(\mathcal A_g\)
in (18), it is essential to retain the **same** splitting throughout,
as in the family over \(S\) on p. 48. A literal independent choice of
splitting for each coordinate can give extra loci, for instance on a
product with two different elliptic factors. The variant in the
stated codimension is discussed below.

These are internal written proofs. They use the bounded transgression
and compact-dual calculation of [H3 and H5](TAUTOLOGICAL_HODGE_PAIRING.md).
The main additional point is that even a pair of mutually dual nontrivial
coefficient systems contributes zero. Exterior multiplication on the
**base** kills each such harmonic factor before the fibre contraction.
We also obtain a compactified cohomology identity below. No generation
statement as in P2 or nonvanishing of the individual differences follows.

## The first square beyond Theorem 52

For \(g=5,\ s=2\) one has \(d=15,\ f=10,\ D=20\). On the fibre the
\([m]^*\)-eigenspace with eigenvalue \(m^q\), \(m\ge2\), is
\[
 E_q=\bigoplus_{\substack{a+b=q\\0\le a,b\le10}}
             \bigwedge^a V\otimes\bigwedge^b V,\qquad V=H^1(B,\mathbb C)
\]
for a fivefold \(B\). For example \(E_2\) has three invariant lines
\(\theta_1,\eta_{12},\theta_2\), three primitive alternating summands
and one symmetric square. Pairing two copies of a primitive summand
can produce a scalar in linear algebra. Separating degrees by \([m]^*\)
alone cannot discard it.

A borderline case of the vanishing argument occurs for a compact
Cartan element with entries \((1,1,-1,-1,0)\), in the Weyl orbit of
the fourth fundamental weight up to scale. This weight occurs in
\(\bigwedge^4 V\). Among the weights \(e_i+e_j\), \(i\le j\), of
\(\mathrm{Sym}^2\mathbb C^5\), five vanish on that element. Including
the dual gives a zero space of complex dimension ten, exactly the
degree of the top Hodge form. Its restriction vanishes even here.
On the compact dual the orbit is
\(\mathrm{LG}_1\times\mathrm{Gr}(2,4)\), and the Grassmannian factor
contributes \(c_2(\mathcal S)c_2(\mathcal Q)=c_4(\mathcal O^4)=0\).
This illustrates the local test, without assuming occurrence in the
automorphic spectrum.

For the product cycle, C, Theorem 12 gives, with
\(\kappa_{5,2}=5(5+1/2)=55/2\) and \(B_{10}=5/66\),
\[
 \mathsf{taut}_2([\mathrm{PR}_{5,2}])
 =\frac25\lambda_4\left(\theta_1\theta_2-\frac14\eta_{12}^2\right).
 \tag{3}
\]
Thus for **any** two admissible rows the pullback of the difference
lies in \(K_{5,n}^6\), pairing to zero against degree \(n+1\).
The two disjoint differences in (58) give \(n=4\) and tests of degree
five. C, Theorem 52(ii) stops at \(g=4\) for that matrix.

## Splitting and lifting the fibre degrees

Take a neat principal level with group \(\Gamma\) and stack degree \(e\).
Write \(G=\mathrm{Sp}_{2g}(\mathbb R),\ K=U(g)\),
\(X=\Gamma\backslash G/K\), \(X^*\) for Baily–Borel, \(Y\) for a
smooth projective toroidal resolution, and \(\pi:T\to X\) for the
level fibre power. Choose a smooth projective compactification
\(\bar\pi:Z\to Y\) with \(\bar\pi^{-1}X=T\). One may take a projective
embedding over \(X\), close over \(Y\) and resolve away from \(T\).
The abelian scheme is projective, for example by the rigidified
polarization doubled using the Poincaré bundle. Write
\(\mathbb E_q=R^q\pi_*\mathbb C\), associated to
\(E_q=\bigwedge^q(V\otimes\mathbb C^s)\) for the standard symplectic
representation (identified with its dual).

**Lemma U3 (Compatible lifts).**
In the canonical decomposition
\[
 H^N(T,\mathbb C)=\bigoplus_{q=0}^{2f}H^{N-q}(X,\mathbb E_q)
 \tag{4}
\]
each component of a class restricted from \(Z\) has a smooth, closed
and coclosed \(L^2\) representative in the homogeneous metrics.
Multiplication in (4) uses the exterior product of coefficients, with
the Koszul sign for moving a fibre degree past a base degree. Fibre
integration takes the top fibre component and applies its orientation trace.

*Proof.* The marked family as a real torus bundle is the quotient of
\(G/K\) times a fixed real torus by the diagonal action of \(\Gamma\).
One uses real coordinates \(x+\tau y\) on each marked abelian variety.
The changes in \((x,y)\) are constant integral linear transformations.
Forms with translation-invariant vertical factors therefore give a
subcomplex
\[
 \bigoplus_q \Omega^{\bullet-q}(X,\mathbb E_q)
                   \longrightarrow \Omega^\bullet(T)
\]
with flat differential, base factors written first. It is a multiplicative
quasi-isomorphism. Locally over a contractible chart this follows by
retraction to the torus and its invariant de Rham complex. Both sides
as sheaves on the base are fine degree by degree. The right side
models \(R\pi_*\mathbb C\) because smooth forms are acyclic on the
preimage of every open. This proves the product and trace descriptions. The summands are precisely the
\([m]^*\)-eigenspaces \(m^q\), \(m\ge2\), and identify with the Leray
graded pieces via the identity on fibre cohomology.

Here is a direct check that the correct components lift. For a class
\(u\) restricted from \(Z\), its projection on the open to degree \(q\) is
\[
 u_q=\prod_{0\le r\le 2f,\ r\ne q}
             \frac{[m]^*-m^r}{m^q-m^r}\ u .
\]
This still extends to \(Z\). For cycles take closures after the
algebraic pullbacks. For general cohomology use the closure in
\(Z\times Z\) of the graph of \([m]\) on \(T\), acting by pullback
from the second factor and pushforward to the first. Over \(T\) in
the first factor it is exactly the original graph since \(Z\) is
separated. Iterate on extensions. No extension of \([m]\) as a map
on \(Z\) is needed.

Apply the decomposition theorem to the projective map \(h:Z\to X^*\).
See [de Cataldo–Migliorini, Theorem 1.6.1 and Remark 1.5.1](https://arxiv.org/pdf/0712.0349).
In the convention that \(IC\) restricts to its local system in degree
zero, \(Rh_*\mathbb C_Z\) has the full-support summands
\(IC_{X^*}(\mathbb E_q)[-q]\). Indeed over \(X\) the ordinary
cohomology sheaves are local systems, so the perverse cohomology
sheaves there are these systems shifted by \(d\), with no summands of
smaller support. Normalize projection to the indicated summand to give
the identity on \(R^q\) over \(X\). On the inclusion of the \(q\)-th
summand of our de Rham splitting followed by this projection, the
composite over \(X\) is an endomorphism of \(\mathbb E_q[-q]\) inducing
the identity on its only cohomology sheaf. It is the identity. Thus
projecting an extension of **\(u_q\)** gives the required lift in
\(IH^{N-q}(X^*,\mathbb E_q)\). Projecting an arbitrary extension of the
unsplit \(u\) could mix degrees.

Equivalently, [Peters–Saito, Theorem 3.7, p. 14](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/12952BFFED86B0372F753CF583AA6DD3/S0027763000010503a.pdf)
identifies the image here with \(W_N H^{N-q}(X,\mathbb E_q)\).
The base is smooth with projective compactification \(X^*\), and these
rational polarizable variations of weight \(q\) are the cohomology of
a smooth projective family. They have quasi-unipotent boundary monodromy
by the monodromy theorem (on a smooth normal crossings refinement).
The weight check can be made on the Leray graded pieces. The restriction
from \(Z\) has weight \(N\) in the sense of lying in \(W_N\), and the
algebraic eigenprojectors preserve that filtration. For this smooth
projective morphism the Leray filtration agrees up to indexing with
the perverse one, with graded mixed Hodge structures those of cohomology
with these variations (de Cataldo–Migliorini, §1.9, items 3–6). Thus
each projected class has the required weight. The graph argument above
also proves the lift without a comparison of mixed Hodge structures.

Finally [Looijenga, theorem on p. 3](https://www.numdam.org/article/CM_1988__67_1_3_0.pdf)
applies to the Hermitian arithmetic quotient and **finite-dimensional**
\(G\)-coefficients. The fine complex on \(X^*\) of smooth forms on
the interior locally \(L^2\) together with their differential represents
\(IC\), with ordinary de Rham restriction. Compactness gives a closed
\(L^2\) lift in each degree. Use a Hermitian metric at the origin
invariant under the compact real form, transported homogeneously.
Any two homogeneous choices are uniformly equivalent. Project away
the closure of flat differentials of compactly supported smooth forms.
As in H4 this leaves a distributionally closed and coclosed form, smooth
by ellipticity. Pairing with closed compactly supported complementary
forms in the **dual** system is unchanged by Stokes and continuity.
Poincaré duality identifies its ordinary class. This proves U3.
\(\square\)

## The coefficient version of H5

Write \(b_i\) for the invariant Hodge Chern forms of H3. A form of
base degree \(k\) with coefficients in a finite-dimensional algebraic
\(G\)-module \(F\) is represented in the moving frame by
\[
 (L^2(\Gamma\backslash G)\otimes
              \textstyle\bigwedge^k\mathfrak p^*\otimes F)^K
\]
when square-integrable. Use the complexified Cartan decomposition of H5.
Take orthogonal irreducible coefficient summands, using the compact real
form to choose the metric.

**Lemma U4 (Pointwise annihilation with coefficients).**
If \(\alpha\) is a smooth \(L^2\) form with \(d_F\alpha=d_F^*\alpha=0\)
for the flat differential and homogeneous metric, let \(\alpha_{\rm inv}\) be its part in
\((\bigwedge^k\mathfrak p^*)^K\otimes F^G\) with constant functions on
\(\Gamma\backslash G\). Then
\[
             b_g\wedge\alpha=b_g\wedge\alpha_{\rm inv}.
 \tag{5}
\]
In particular the entire left side vanishes for nontrivial irreducible
\(F\).

*Proof.* The trivial coefficient summands are H5. Suppose \(F\) is
irreducible and nontrivial. Let \(\tau\) denote its infinitesimal action.
In the real orthonormal bases \(X_i,Y_a\) of H5 for the Killing form
on the noncompact directions and its negative on the compact ones,
\(\tau(X_i)\) is Hermitian and \(\tau(Y_a)\) skew-Hermitian.
In the moving frame the flat derivative and its formal adjoint are
\[
 d_F=\sum_i\varepsilon_i(R_{X_i}+\tau(X_i)),\qquad
 d_F^*=\sum_i\iota_i(-R_{X_i}+\tau(X_i)).
\]
Indeed the frame change from a flat vector to its coordinates at \(uK\)
is by \(\rho_F(u)^{-1}\), giving the displayed plus sign on differentiating
the original vector. The mixed first-order terms in the Laplacian
cancel. The bracket term is
\(\sum_{ij}\varepsilon_i\iota_j(\tau-R)([X_i,X_j])\).
Writing \(\sigma\) for the exterior action of \(\mathfrak k\),
this equals \(\sum_a \sigma(Y_a)(\tau-R)(Y_a)\). The two actions
commute, and \(\sigma(Y_a)=-R_{Y_a}-\tau(Y_a)\) on equivariant
vectors. Consequently, with \(\Omega=\sum X_i^2-\sum Y_a^2\),
\[
                     \Delta_F=\tau(\Omega)-R(\Omega).
 \tag{6}
\]

Apply the convolution argument of H5 to the scalar equation
\(R(\Omega)v=c_F v\) on each coefficient, where \(c_F=\tau(\Omega)\).
Right convolution by a countable smooth approximate identity gives
vectors annihilated by \(R(\Omega)-c_F\), and the differentiated
convolutions are bounded and decompose fibrewise. Hence almost every
contributing irreducible unitary \(\Pi\) has Casimir \(c_F\).
Compact averaging imposes \(K\)-invariance fibrewise. A contributing
\(K\)-type of \(\Pi\) must occur in \(F^*\otimes\bigwedge^k\mathfrak p\).
Such types also occur on smooth \(K\)-finite vectors by density and
compact isotypic projection. By [Vogan–Zuckerman (VZ), Proposition
5.4(a,c)](https://www.math.utah.edu/~ptrapa/math-library/vogan/vogan-zuckerman-nonzero-composiio-53-1984.pdf)
the corresponding cohomology with coefficients \(F\) is nonzero.
Here \(G\) is connected semisimple with finite center and \(K\) connected.

Use the weight statement in VZ Proposition 5.7, proved on pp. 75–77
in their classification with twisted coefficients. For every such common
highest weight \(\mu\) there are two positive systems with the same
highest weight \(\lambda\) of \(F^*\), and
\[
                 \mu=\lambda+\rho_n+\rho_n',
\]
where each \(\rho_n\) is half the sum of the corresponding positive
noncompact roots. The compact Cartan is a Cartan of \(G\). Take
\(H=\lambda^\sharp\in i\mathfrak t_0\) under the Killing form.
It is nonzero since \(F\) is nontrivial. Dominance of \(\lambda\)
for **both** systems makes every root of strictly positive \(H\)-value
positive for both. In particular
\[
 \mu(H)=\max\mathrm{wt}_H(F^*)+
   \sum_{\beta\text{ noncompact},\ \beta(H)>0}\beta(H)
   =\max\mathrm{wt}_H(F^*\otimes\textstyle\bigwedge^\bullet\mathfrak p).
 \tag{7}
\]
There is no sign choice to make for roots of value zero.

In the form factor \(F\otimes\bigwedge^k\mathfrak p^*\) the corresponding
type is **dual**. Its lowest weight \(-\mu\) attains the full minimum.
Therefore every lowest vector has its coefficient in the minimum
eigenspace of \(F\), and its exterior factor contains the full top
wedge of the negative eigenspace and no positive direction. This
holds for every copy of the type, also when the zero eigenspace
has large multiplicity. Identify \(\mathfrak p^*\) with
\(\mathfrak p\) by the invariant bilinear form. The weight-zero form
\(b_g\) can wedge with this vector only through its restriction to
\(\mathfrak p_0=\ker H|_{\mathfrak p}\), since any other term uses
both signs. This restriction is zero by H5 (4). In brief, on the
compact-dual orbit, any nonzero absolute eigenvalue on the defining
\(g\)-space gives a summand \(\mathcal S\oplus\mathcal Q^*\) or its
dual on a Grassmannian. Its top class is up to sign the top class of
a positive-rank trivial bundle. The invariant restricted form is then
zero by averaging a primitive on the compact symmetric orbit. The
curvature sign on passing back does not affect the vanishing.

Invariant wedge is \(K\)-equivariant, so killing lowest vectors kills
each entire type. It acts boundedly on the finite tensor factor and
therefore vanishes on the harmonic form in \(L^2\), hence pointwise.
\(\square\)

### A second proof for nontrivial coefficients

One can check the crucial weight bound without classifying the unitary
spectrum. Write \(d_F=A+B\), separating right derivatives from the
algebraic operator \(B=\sum\varepsilon_i\tau(X_i)\). Both operators
preserve equivariance. The mixed terms cancel in
\[
 \Delta_F=AA^*+A^*A+BB^*+B^*B .
\]
For a compactly supported cutoff \(\chi_R\), equal to one on the ball
of radius \(R\) with \(|d\chi_R|\le 2/R\), apply the quadratic identity
to \(\chi_R\alpha\). Smooth approximation allows Lipschitz cutoffs.
Closedness and coclosedness bound the total energy by
\(O(R^{-2})\|\alpha\|_2^2\), hence \(B\alpha=B^*\alpha=0\).

On an exterior \(K\)-summand of highest weight \(\xi\) tensored with a
\(K\)-summand of \(F\) of highest weight \(\nu\), consider a constituent
of highest weight \(\delta\). With the same Killing normalization,
write \(c_K(\gamma)=\|\gamma\|^2+2(\rho_K,\gamma)\), including the
central direction, and likewise \(c_G\). These Casimir formulas follow
by commuting each positive root vector past its opposite on a highest
vector, with the Cartan squares giving the norm term. Expanding
\(BB^*+B^*B=\sum_i\tau(X_i)^2+\sum_a\sigma(Y_a)\tau(Y_a)\)
and the diagonal compact Casimir gives eigenvalue
\[
 c_F-\tfrac12\big(c_K(\delta)+c_K(\nu)-c_K(\xi)\big)
 \ \ge\ c_F-c_K(\nu)-(\xi,\nu).
\]
Indeed \(\delta\le\xi+\nu\) in compact dominance, with strict Casimir
inequality for unequal weights, by pairing the difference with
\(\delta+\xi+\nu+2\rho_K\).

Choose positive roots of \(G\) containing the compact positives and
making \(\nu\) dominant, by a small regular perturbation towards the
compact chamber. The highest weight \(\Lambda\) of \(F\) dominates
its weight \(\nu\), so \(c_F\ge c_G(\nu)\), with equality only if
\(\nu=\Lambda\) by the same strict inequality. Thus the last lower
bound is at least
\[
                 (2(\rho_G-\rho_K)-\xi,\nu)\ \ge\ 0 .
\]
The last inequality is the exterior maximum at \(H=\nu^\sharp\).
In the kernel all inequalities are equalities. Thus \(\nu=\Lambda\ne0\),
\(\delta=\xi+\nu\), and the highest exterior vector attains the full
maximum. In this fixed tensor product the highest line of weight
\(\xi+\nu\) is the tensor of the two highest lines. It contains every
positive direction in its exterior factor. The same restriction of
\(b_g\) kills this line and its \(K\)-span. This proves the nontrivial
case of (5) directly, here taking a highest vector on the form side.

## The pairing and its radical

**Proposition U5 (Compactified cohomology).**
For \(x\) on the stack
as in U1, take any cohomology extensions to \(Z\) of the indicated
level cycle classes. Then
\[
  \bar\pi^*\lambda_g\ \cup\
   \big(\overline{\mathrm{cl}(x)}-
         \overline{\mathrm{cl}(\mathsf{taut}_s(x))}\big)=0
                      \qquad\text{in }H^*(Z,\mathbb Q).
 \tag{8}
\]
The Hodge class here is that of the canonical extension on \(Y\).
This assertion concerns singular cohomology.

*Proof of U5 and U1.* Write \(\alpha=(\alpha_q)\) for U3 lifts of
\(x\), and \(\beta\) for lifts of the restriction of any complementary
class on \(Z\) for the integral with \(\bar\pi^*\lambda_g\). Use
\(\mathrm{Tr}\) for the fibre trace in (4), zero away from degree
\(2f\). The operator norm of every trace pairing
\(E_q\otimes E_{2f-q}\to\mathbb C\) is uniformly bounded because it
is \(G\)-invariant and the metrics are transported from one point.
This remains true with any fixed invariant fibre tensors inserted.

Take \(b_c-b_g=dT_0\) as in H3. Since \(b_c\) has compact support
and \(\pi\) is proper, its pullback has compact support in \(T\) and
represents \(\bar\pi^*\lambda_g\) after extension by zero. With
\(u\) the class on \(Z\) lifting \(\beta\), we have
\[
 \begin{aligned}
 \int_Z\bar\pi^*\lambda_g\,\overline{\mathrm{cl}(x)}\,u
   &=\int_X b_c\wedge\mathrm{Tr}(\alpha\beta)\\
   &=\int_X b_g\wedge\mathrm{Tr}(\alpha\beta)\\
   &=\int_X b_g\wedge\mathrm{Tr}(\alpha_{\rm inv}\beta).
 \end{aligned}                                                    \tag{9}
\]
The first step uses ordinary cohomology on the open. For the second,
the primitive \(T_0\wedge\mathrm{Tr}(\alpha\beta)\) is integrable
by the uniform bound, H3 and Cauchy–Schwarz on the base. Its derivative
is integrable since the trace is flat, the factors are closed, and
both Hodge forms are bounded. Apply the complete-metric cutoffs of H1
(5) and let the radii grow. The third step is U4 on each factor of
\(\alpha\). Thus even a permissible trace between two nontrivial
systems contributes zero. There is no use of cup products of arbitrary
intersection cohomology lifts.

The invariant part is represented by a homogeneous tautological
polynomial \(Q_x\) with complex coefficients. On the base this follows
from the compact dual as in H1. On the fibre, C, (39), Theorem 35 and
Proposition 36 identify
\[
 \left(\textstyle\bigwedge^\bullet(V\otimes\mathbb C^s)\right)^G
       =\mathbb C[\theta_i,\eta_{ij}]\quad
           \text{inside the exterior algebra}.
\]
In particular only even fibre degrees survive. The normalized universal
divisors really give these pure vertical representatives. They have
\([m]^*\)-weight two by symmetry and rigidification (C, (42) and
Remark 45). In total degree two the eigenspace is
\(H^0(X,\mathbb E_2)\), so restriction to one fibre determines them.
Invariant base forms with flat invariant fibre tensors are closed and
coclosed on the base and \(L^2\) by finite volume. Thus for the level
class of \(Q_x\) we may use the very form \(\alpha_{\rm inv}\) in (9).
Consequently the left side is unchanged on replacing \(x\) by \(Q_x\)
for **all** \(u\). In other degrees the equality of top integrals is
automatic.

For any stack cycles \(x,y\) of complementary codimensions adding to
\(D\), the left side of (9) with \(u\) extending \(y\) is
\(e\,\epsilon_s(xy)\). Indeed integrate first over the fibre. On \(X\)
the resulting class is the level pullback of \(\mathrm{cl}(p_*(xy))\)
by proper base change and compatibility of cycle classes with pushforward.
Apply H3 and the base comparison in H1 (5), using compatible toroidal
refinements for the level map as in [Iribar López, §2.3](https://arxiv.org/pdf/2411.09910). This avoids assigning a stack degree
to a chosen compactification of the total space.

Testing first against tautological \(y\) gives
\(Q_x=\mathsf{taut}_s(x)\) in \(R_s\otimes\mathbb C\) by perfectness,
also in degrees above \(D\) where \(R_s\) is zero. Now Poincaré duality
on \(Z\) for arbitrary \(u\) proves (8), and rationality gives it over
\(\mathbb Q\). In particular the Chow evaluation is unchanged on
replacing either factor by its projection, even if the other factor
is arbitrary. For every complementary tautological \(P\),
\[
 \epsilon_s(xyP)=\epsilon_s(\mathsf{taut}_s(x)yP)
    =\epsilon_s(\mathsf{taut}_s(x)\mathsf{taut}_s(y)P).
\]
Here one can group \(yP\) as a single class. There are never three
unrestricted \(L^2\) factors. Perfectness proves (1), with the socle
bound taking care of higher degrees. The same replacement proves the
radical assertion in one direction, and testing against \(R_s\) proves
the converse. \(\square\)

## Abel–Jacobi pullback

*Proof of U2.* For \(w\) on the fibre power and \(v\) on compact type,
write \(\epsilon_{\rm ct}\) for top Hodge evaluation on
\(\overline{\mathcal M}_{g,n}\), in codimension \(2g-3+n\) before
insertion. We use
\[
 \epsilon_{\rm ct}(a^*w\cdot v)=\epsilon_s(w\cdot a_*v).
 \tag{10}
\]
Indeed \(p a=\mathrm{Tor}_n\), proper by forgetting markings and the
proper compact-type Torelli map. The target of \(a\) is separated over
the base, so the graph factorization gives properness of \(a\).
By the open Chow projection formula it remains to compare the two
evaluations for pushforward by \(\mathrm{Tor}_n\).

We give the comparison in a form that also allows us to pull back (8).
Take the
compact-type stack with the above level on its Jacobian, of degree \(e\),
and its map to \(T\) induced by \(a\). Normalize
\(\overline{\mathcal M}_{g,n}\) in this finite étale cover of its open,
then take the closure of the graph of the map to \(Z\) over that
normalization. In this way we retain the identification of the
Jacobians even in the presence of automorphisms. Resolve away from the
smooth open to obtain a smooth proper stack \(W\) with maps
\(r:W\to\overline{\mathcal M}_{g,n}\) and \(t:W\to Z\).
Sum over components. The map \(r\) has generic stack degree \(e\).

The generalized Jacobian of the unmarked stabilization and the pullback
of the toroidal semiabelian family via \(\bar\pi t\) are canonically
identified on this open. Here \(g\ge2\). Forgetting the markings and
contracting rational tails and bridges preserves \(H^1(\mathcal O)\)
by the normalization sequence, hence the Hodge bundle by base change.
It also preserves the first Betti number of the graph.

The isomorphism and inverse extend by [Faltings, §2,
Example and Lemma 1, pp. 10–11](https://www-fourier.univ-grenoble-alpes.fr/~lefourns/contenu/Zywina/Faltings.pdf),
applied on normal charts with descent by uniqueness. Both families
are semiabelian, including at the boundary. Their cotangent spaces at
zero give the Hodge bundles by relative duality
\((R^1\pi_{\rm curve,*}\mathcal O)^\vee=\pi_{\rm curve,*}\omega\)
and the definition in CMOP §2.4. Hence
\(r^*\lambda_g=t^*\bar\pi^*\lambda_g\). Also \(t^{-1}T\) is exactly
the open above compact type. Indeed the generalized Jacobian has
torus rank the first Betti number of the dual graph, by the gluing
sequence for line bundles on the normalization. The gluing scalars
give one copy of \(\mathbb G_m\) per edge modulo rescaling on vertices.
The toroidal boundary has positive torus rank.

For any Chow extension of \(a^*w\cdot v\) to the stable curve stack, pull
it back by \(r\) and push it to \(Y\) by \(\bar\pi t\). On \(X\) this
is the level pullback of \(\mathrm{Tor}_{n,*}(a^*w\cdot v)\) by flat
base change. Integrating against \(\lambda_g\) on \(Y\) gives \(e\)
times each of the two evaluations in (10), as required.

Put \(w=z-\mathsf{taut}_s(z)\). By U1 the right side of (10) is zero
for **every** complementary Chow class \(v\). To conclude membership
in the tautological kernel one also needs \(a^*w\) to be tautological.
For the projected part this follows from C, (59), and pullback of the Hodge
bundle. For \(z\) it is C, Theorem 51, with elliptic insertion
\(\theta_1\cdots\theta_s\), since on the universal elliptic curve the
zero section has this normalized divisor class in degree one (the
base \(\lambda_1\) vanishes rationally). Their first proof on pp. 54–55
uses only the row sums in passing to the matrix (67) on the elliptic
root. This gives all \(n\ge1,\ s\ge1\). With \(s=0\) use the
tautological Torelli pullback of \([\mathcal A_1\times\mathcal A_{g-1}]\)
from C, §6.3, first proof, and forget the markings. For \(n=0,\ s>0\)
the map factors through the zero section. In the product family the
elliptic zero conditions pull back to
\((-\lambda_1^{(1)})^s=0\) by self-intersection and proper base change
for refined pullback. Equivalently add a zero-weight marking, then
descend tautologicity by multiplying by \(\psi_1\) and pushing down,
which multiplies the original class by \(2g-2\). This proves (2).
\(\square\)

In fact for **any** \(z\) the cycle \(a^*w\) has a stronger
vanishing on the stable curve stack for any extension of its class, namely
\[
         \lambda_g\cup\overline{\mathrm{cl}(a^*w)}=0
             \quad\text{in }H^*(\overline{\mathcal M}_{g,n},\mathbb Q).
 \tag{11}
\]
Pull the left side back by \(r\). On \(t^{-1}T\) the second factor
agrees with the pullback by \(t\) of an extension of \(\mathrm{cl}(w)\).
One may make this substitution after multiplying by the first factor
since it has representative \(t^*\bar\pi^* b_c\) compactly supported
in that open. The result vanishes by (8), and pushing down divides
out the nonzero degree. Equation (11) gives no Chow vanishing of the
compactified product. In particular P1 does not require the stronger
Chow identity of C, (71) for their one-row case.

### The product convention in the stated codimension

Even if one takes the top-dimensional part of the literal fibre
product over \(\mathcal A_g\) in (18), kernel membership still holds.
To see the distinction, a polarized elliptic direct factor gives an
orthogonal projector for the product polarization. Two different such
factors are orthogonal. In fact projection of one onto the other and
onto its complement splits the degree one of the source polarization
as a sum of nonnegative integral degrees. If the first projection is
nonzero it has degree one and the other is zero, giving the same factor.

For \(s>0\), stratify the choices by the partition of the \(s\)
positions among \(k\) distinct elliptic factors, ordered by first
occurrence. These conditions are locally constant on the space of
choices, since the projectors are integral endomorphisms of a local
system. This can also be seen scheme-theoretically by rigidity of
homomorphisms of abelian schemes. Orthogonal projectors split off the
ordered product, with the remaining principally polarized complement
given by the complementary projector. Thus each partition has base
\(\mathcal A_1^k\times\mathcal A_{g-k}\) and fibre dimension
\(s(g-1)\). Compared with \(k=1\) the dimension drops by
\((k-1)(2g-k-2)/2\). For \(g\ge3\) only the common splitting contributes
in codimension \(g-1+s\).

For \(g=2\) a mixed choice still has the same dimension. Order the two
elliptic factors by the first position and its complement. On their
product family the class imposes one zero condition per position,
represented by the relevant elliptic theta divisor. The second elliptic
theta at position \(i\) is the pullback of the total \(\theta_i\) minus
the first elliptic theta by the rigidified product polarization.
Expanding and pushing to the universal square or higher power therefore
gives a sum of products of total theta classes with the pushforwards
in C, Theorem 51. Hence its Abel–Jacobi pullback is tautological as
well, so U2 applies term by term. Formula (3) uses only the common
splitting.

## Checks and review scope

Two separate internal AI reviews examined the scalar inputs, one for
H3 and one for H5. Neither found an obstruction. The following points
record the checks that matter for reuse here.

* **H3.** In [Goresky–Pardon, §§3, 7–12 and 14](https://www.math.ias.edu/~goresky/pdf/chern.jour.pdf)
  the cutoff on a half tube about \(W\) vanishes for a higher or
  incomparable indexing stratum, and factors through \(\pi_W\) for
  \(W\) or any lower indexing stratum (§14.1). On a relatively compact
  chart downstairs the resulting derivative is bounded, since the
  equivariant projection has constant differential norm. For uniformity
  over lifts of a given parabolic type, use the Levi chosen with the
  basepoint Cartan involution and transport the Lie algebra right
  inverse by \(U(g)\). An orthonormal real isotropic frame extends to
  a unitary frame, so this covers every lift of that type. In (10.3.1)
  the lower vertical component of a lifted tangent acts by the fixed
  compact differential, and the horizontal one uses the inductive
  difference bound. Proposition 12.2 removes conjugation by the
  noncompact linear factor. These checks cover intersections of tubes.
  For control at the level of forms, the polarization implicit in
  §12.10 works because (12.9.1)–(12.9.3) put the curvature errors at
  the point in a common nilradical image commuting with the lower
  curvature. Apply their Lemma 6.4 to linear combinations of curvature
  values, then extract the multilinear coefficient. The controlled
  form is zero near the boundary by the trivial block in H3. Theorem
  13.2 supplies the extension on \(Y\). The bounded transgression is
  the additional estimate of H3.
* **H5.** The scalar Casimir computation is (6) with \(\tau=0\).
  The density argument after (6) and compact averaging work also for
  nondiscrete spectrum. VZ, Theorems 2.5 and 4.1, Proposition 3.2 and
  Corollary 3.7 give the extremal common type. Its dual uses the
  negative eigenspace on the form side. In the compact centralizer
  orbit even an unpaired nonzero eigenvalue gives a positive-rank
  trivial block over a point. The invariant primitive argument uses
  the compact transitive group of that symmetric orbit. The second
  proof of U4 is a separate check for nontrivial coefficients only.

For the square, run
`python3 research/arithmetic/check_universal_hodge_pairing.py`
from the repository root with CPython 3.12.3, standard library only.
The [checker](check_universal_hodge_pairing.py) expands the exterior
products in five ordered four-dimensional blocks. On one block the
two top products have integrals \(1,-2\) for \(\theta_1\theta_2,\eta^2\).
The internal run agrees with the exponential generating polynomial
\((uv-w^2)^g\) for \(g=4,5\) (C, Lemma 38). The exact ranks of the
complementary monomial matrices in fibre codimensions \(0,\ldots,10\)
are
\[
            1,3,6,10,15,21,15,10,6,3,1 \qquad(\text{sum }91).
\]
For all 45 degree-eight test monomials the integral against
\((\theta_1\theta_2-\eta^2/4)/(55/2)\) equals the integral on the
square of the fourfold complement. For instance the test
\(\theta_1^4\theta_2^4/(4!)^2\) gives \((25+10/4)/(55/2)=1\).
The base coefficient in (3) is imported. This tests the finite
fibre normalization only.

Independent mathematical review remains open for the two scalar
inputs, compatibility of (4) with restriction from \(IC\), both
proofs of (5), the compactified tests in (9) and the passage to
(10)–(11). No external review, independent replay, formal verification
or priority claim is implied.
