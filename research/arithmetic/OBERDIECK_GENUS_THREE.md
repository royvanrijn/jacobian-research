# Genus-three quotient invariants over the universal principally polarized sixfold

Work over \(\mathbb C\) with rational Chow groups of stacks. Use the
unmarked quotient convention (3.1) of
[Oberdieck, arXiv:2608.16737v1](https://arxiv.org/pdf/2608.16737)
(O), including degree zero. Put \(q=e^{2\pi i\tau}\),
\(\lambda_i=c_i(\mathbb E)\) for the Hodge bundle of the indicated
abelian variety, and \(P=\lambda_5\lambda_4\lambda_3\) on \(\mathcal A_6\).
The question is the specialization of O, Theorem 1.7 and Example 4.9,
after tautological projection. Theorem 1.7 assumes Conjectures A and B.
Theorem 1.8 proves the projected formula in genus two.

**Theorem GW1 (Reduction to polarized endomorphisms).**

There is a scalar series \(A=\sum A_d q^d\), \(A_0=1\), with
\[
 \mathsf{taut}\, F_3^{\mathcal A_6}(1)=2\gamma_3 P A,\qquad
 \gamma_j=\prod_{i=1}^j\frac{|B_{2i}|}{4i},\qquad 2\gamma_3=1/1451520 .
\]
For \(d>0\), the contributions of image dimensions one, two and three
in that order are
\[
 A_d=\frac{1375920\,U_d+363242880\,V_d+8302694400\,W_d}{691}.
 \tag{1}
\]
Here (3), (5) and (8) below give \(U,V,W\). The first two are finite
arithmetic sums. The last uses top Hodge integrals on moduli of
principally polarized threefolds with one specified positive symmetric
endomorphism and finite counts in its polarization kernel. No
stable-map integrals remain in (1).

**Theorem GW2 (Two coefficients beyond the dimension bound).**

In the normalization of GW1 the unique possible level-one weight-36
form is
\[
 M=E_4^9+\frac{-116640\,E_4^6\Delta+
       1216166400\,E_4^3\Delta^2+591224832000\,\Delta^3}{691}.
 \tag{2}
\]
The geometric calculation gives \(A=M\bmod q^6\). In particular
the actual coefficients at \(q^4,q^5\) of the projected quotient series
are \(27369023773\,P/66336\) and \(955054325303\,P/11056\), respectively.
Theorem GW3 below proves the all-degree identity \(A=M\) by a single
[theta period](HOMOMORPHISM_THETA_PERIOD.md). This is an internal
proof awaiting independent review.

The distinction between two Torelli maps matters. The
[ordered intersection H2](TAUTOLOGICAL_HODGE_PAIRING.md#the-genus-six-intersection)
concerns a product with the **genus-six** Torelli cycle of codimension
six. The [branch calculation H7](TAUTOLOGICAL_HODGE_PAIRING.md#separating-the-prime-hecke-branches)
also applies to the present problem. Here a genus-three source gives a virtual class of codimension
twelve on the target. Its rank-three part uses the **genus-three**
Torelli pushforward of degree two. Applying the genus-six product
pairing would land in codimension fifteen. Multiplicativity H1 is
unnecessary for (1) and cannot supply the source weights or the excess
classes. Even the whole list of scalar Hecke correspondences misses
the discriminant-five contribution at degree four.

## Pairings and the rank decomposition

Write \(\epsilon_j(z)=\int\lambda_j\bar z\) on a compatible smooth
toroidal compactification, with an arbitrary extension of the cycle.
We use [Canning–Molcho–Oprea–Pandharipande, v4](https://arxiv.org/pdf/2401.15768)
(CMOP), Theorems 1 and 3, Definition 4 and (4). The socle on the open
has degree \(\binom j2\), the square-free monomials in the first
\(j-1\) classes form a basis, and
\(\epsilon_j(\lambda_1\cdots\lambda_{j-1})=\gamma_j\).
It suffices to test against \(\lambda_1\lambda_2,\lambda_3\).
For \(P\) the answers are \(\gamma_6,0\) by Mumford's relation
\(c(z)c(-z)=1\) and \(\lambda_6=0\) on the open. In fact
\(\lambda_5^2=\lambda_5\lambda_4^2=
\lambda_5\lambda_4\lambda_3^2=0\) there.

For a type \(\delta=(d_1|\cdots|d_j)\) let
\[
 f_j(\delta)=(\textstyle\prod d_i)^{2j+1}
           \prod_{i=1}^j\prod_{p\mid d_i}(1-p^{-2i}),\qquad
 S_\delta=|\operatorname{Sp}(K(\delta))|.
\]
Here \(K\) is the symplectic polarization kernel. By
[Iribar López, v2](https://arxiv.org/pdf/2411.09910) (IL),
Theorem 1, Remark 11, §§2.3–3.1 and Propositions 26–27, a Hodge
integral of a polynomial on \(\mathcal A_{j,\delta}\) scales from
principal type by \(f_j(\delta)/S_\delta\). Indeed the same full
kernel level cover has these two degrees to principal and polarized
moduli, and the Hodge bundles agree by isogeny on refinements.
The ordered gluing of an image \(B\) of dimension \(u\) and its
complement \(C\) has \(S_\delta\) choices over the product, with
complementary type \(\tilde\delta=(1^{6-2u},\delta)\).
Consequently an integral already taken on **unlevelled** \(B\)-moduli
acquires just \(f_{6-u}(\tilde\delta)\) times the principal integral
on \(C\). This follows by the projection formula on the same
refinements, also for cycles on the first factor, as in O (5.12).
For such cycles the top Hodge pairing on polarized moduli can equally
be defined by pulling back to level, pushing to principal moduli and
dividing the integral by \(S_\delta\). Boundary vanishing follows
by the same finite cover.

O, [p. 42, proof of Lemma 8.3](https://arxiv.org/pdf/2608.16737#page=42),
already identifies the typo in IL Theorem 3 and uses the corrected
surface multiplier. The higher-rank point of H7 is the direct branch
count. In equal dimensions the degree is \(f_3(\delta)^2/S_\delta\).
For \((1,2,2)\) this gives \(317520\). The one-sided factor \(15120\)
will occur below because the source integral has already been taken.
There is no claim here of first noticing the typo.

Let \(\mu_i=c_i(\mathbb E_{\rm curve})\). By O (3.1) we may use one
mark with \(\psi_1\,\mathrm{ev}_1^*[0]/4\). Our domains are stable as
curves since rational components are contracted and the genus is three.
At degree zero O Lemma 2.18 and the dilaton equation give
\(\int_{\overline{\mathcal M}_3}\mu_3\mu_2\mu_1=2\gamma_3\) times \(P\).
Here and below we use the proper compact-type Torelli pushforward
\(\mathrm{Tor}_*[\mathcal M_3^{\rm ct}]=2[\mathcal A_3]\) and its
Hodge integral interpretation in
[Canning et al., v3, §1.3, (8)–(9) and the table on p. 5](https://arxiv.org/pdf/2601.04353).
Equivalently the generic Jacobian has two choices of sign for an
identification modulo curve automorphisms.

For \(d>0\), O Lemmas 5.3–5.4 and Proposition 5.5 reduce the maps to
those generating \(B\), where \(1\le u\le3\). On the ordered branch
use the virtual class for the universal \(B\), with extra Euler class
\[
 e(Q^\vee\otimes\mathbb E_C^\vee),\qquad
 Q=\mathbb E_{\rm curve}/\mathbb E_B .
\]
Indeed in the marked formula before passing to the quotient the
translation in \(C\) is free to vary. Pulling back the zero section
under addition gives the graph of the gluing on the two kernels.
Each of its \(|K(\delta)|\) sections gives the same answer by translating
the map to \(B\). This cancels the isogeny denominator in (5.8).
The remaining simultaneous level quotient has order \(S_\delta\),
even when \(u=3\). The exponent \((3-u)(6-u)\) is even in all three
cases.

Mumford's relation holds for \(Q\) by division. The Euler classes
for \(u=1,2,3\) are respectively
\[
 \mu_1\mu_2\,\lambda_4(C)\lambda_3(C),\quad
 (\mu_1-\lambda_1(B))\lambda_3(C),\quad 1 .
\]
For the first, \(\lambda_1(B)=0\). With roots \(x,y\) of \(Q\),
factor \(xy\) using \(\lambda_5(C)=0\). The constant inside is zero
by \(\lambda_4(C)^2=0\), the linear term is as displayed and all
higher terms vanish since \((xy)^2=0,\ (x+y)^2=2xy\).
For the second, \(c_1(Q)^2=0\) and \(\lambda_4(C)=0\).

After the marked integral and Euler factor on the first side the
codimension on \(B\)-moduli is \(3u-6+\binom{4-u}{2}=\binom u2\)
(the three values are \(0,1,3\)). Thus every positive-degree part
of either test on \(B\) vanishes in the top pairing by dimension.
On \(C\), the factors left by the Euler class are
\(\lambda_4\lambda_3,\lambda_3,1\), respectively. Multiplying by
\(\lambda_3(C)\) gives zero in all cases by the same relations.
Multiplying by \(\lambda_1(C)\lambda_2(C)\) gives the socle each
time. This proves the claimed line of values in \(R^{12}\), which
itself has dimension two.

## Elliptic and surface terms

For \(u=1\) take the fibre integral over a general elliptic curve,
as the pushforward has codimension zero.
[Oberdieck–Pixton, v1, Proposition 6.8 and Example 6.9](https://arxiv.org/pdf/2312.13188#page=18)
give \(C_3(\mathrm{pt})\mu_2=-\mu_3\mu_2 E_6\) for the elliptic
target, with normalized \(E_6=1-504\sum\sigma_5(m)q^m\).
Pair with \(\mu_1\psi_1/4\). A degree \(m\) cover has ambient
degree \(nm\) when the restricted polarization has degree \(n\).
The result after division by \(2\gamma_3\gamma_6\) is
\(504\gamma_1\gamma_5 U_d/\gamma_6\), where
\[
 U_d=\sum_{n\mid d}f_5(1,1,1,1,n)\sigma_5(d/n).
 \tag{3}
\]

For \(u=2\) write \(\delta=(a,ab)\) and divide the polarization by
\(a\), obtaining \(\theta\) of type \((1,b)\). Identify a curve class
\(\beta\) with its divisor class and put \(s=\beta^2/2>0\).
Positive square and positive degree give the ample cone on an abelian
surface by the two eigenvalues. The numerical reduced integral needed
over its Hodge locus is
\[
 \frac14\langle \tau_1(\mathrm{pt})\,\mu_1\rangle^{\rm red}_{3,\beta}
  =\frac{\langle \mathrm{pt},\mathrm{pt}\,;\mu_1\rangle^{\rm red}_{3,\beta}}{2s}
  =\frac1{12}\sum_{k\mid\operatorname{div}\beta}k^5\sigma_3(s/k^2).
 \tag{4}
\]
For the first equality use the translation quotient. The proof of
[Bryan–Oberdieck–Pandharipande–Yin (BOPY), v3, Lemmas 17–18](https://arxiv.org/pdf/1506.00841#page=79)
works here with the invariant insertion \(\mu_1\). In detail the
one-marked space splits off the surface by evaluation. The reduced
class pulls back from the zero fibre by translation equivariance
of semiregularity, also BOPY (19). Pushing the pointed class with
\(\psi_1/4\) to the quotient and pulling back to unmarked maps
recovers the reduced class by the Cartesian square of Lemma 17
and dilaton. Adding marks gives flat pullback. Over a quotient
object the two evaluations are \((t+f(x),t+f(y))\) on the surface
times two copies of the curve, with the two-mark compactification
pushing to their product with degree one. Imposing the first point
eliminates \(t\), and the difference has degree
\(\beta\cdot[-1]_*\beta=2s\). This argument keeps translation stabilizers.

For primitive \(\beta\) the fixed-linear-system integral of \(\mu_1\)
is \(s^2\sigma_3(s)/12\) by BOPY Theorem 1(i), (2) and the computation
in Lemma 14. Proposition 2 at zero extra points gives the two-point
integral by multiplying by \(2/s\). For general \(\beta\) apply
[Oberdieck–Pandharipande, v1, Theorem 3, §§2.2, 3.4 and (51)](https://arxiv.org/pdf/2605.30008)
with \(g=3,m=2\), hence \(\lambda_{g-m}=\mu_1\).
The exponent is \(2g-3+2m=7\) and the primitive square parameter
is \(s/k^2\). This gives (4) without assuming the general descendent
multiple cover conjecture.

### Why the surface family has the Humbert weight

We spell out the comparison behind O §8.4.3 for this Hodge insertion.
Keep the class labelled, so a period point with several choices
contributes one branch per class. These are the polarized-pair
stacks in O §8.3, locally a Hodge equation for a flat section.
For fixed degree and square the map to polarized surface moduli is
finite onto its image. Indeed the graph of the corresponding symmetric
homomorphism has bounded Hilbert polynomial (the eigenvalues are fixed),
the homomorphism is rigid, and it extends over good reduction by the
extension property of abelian schemes. Locally the labels lie in a finite subset of the
flat lattice on a relatively compact period chart, by the Hodge norm
bound. Each label occurs only on its own Hodge locus. Maps to the family
factor through the labelled Hodge condition also on Artin tests,
by the de Rham cycle-class argument in
[Kool–Thomas, v4, Proposition 2.2](https://arxiv.org/pdf/1112.3069#page=9).
The class is intrinsic to the map. One can recover its relative
divisor class from the determinant of the derived pushforward of
the structure sheaf of the source curve.

For independent \(\beta,\theta\) the local Hodge equation is smooth
of codimension one. In period graph coordinates the condition is
that the symmetric tangent matrix commute with the self-adjoint
operator of \(\beta\) relative to \(\theta\), which has two distinct
eigenvalues. To push to a divisor it suffices to compute the
coefficient over the generic point of each labelled divisor.
Cut the smooth base by a smooth curve transverse there. The ordinary
family class restricts by refined pullback, using the relative stable
map theory and [Behrend–Fantechi, Proposition 7.2](https://arxiv.org/pdf/alg-geom/9601010).
On this branch the maps over the slice are scheme-theoretically maps
to the one fibre. Their virtual tangent is the ordinary fibre virtual
tangent plus the one base direction. By transversality this direction
maps isomorphically to \(H^2(\mathcal O_B)\) by cup product with
\(\beta\). The reduced theory has exactly this virtual tangent in
K-theory by Kool–Thomas Theorem 2.4, (15)–(24). Hence the classes
agree by O (A.1). On that fibre \(\lambda_1(B)\) restricts to zero.
This computes the desired coefficient (4). The argument on the
labelled branch discards no lower-dimensional term in a divisor
pushforward.

For \(\beta\) proportional to \(\theta\) there is one class if the
multiple is integral and none otherwise. The Hodge condition holds on
the entire base. The ordinary theory then contributes the Euler
factor of the obstruction line \(L=R^2\pi_*\mathcal O_B=
\det\mathbb E_B^\vee\) times the reduced class. Here are details
to justify using the family version. Pass to fine level and pull
back by an affine space bundle with affine total space (Jouanolou
on the smooth quasi-projective level base). The two pullbacks are
injective on rational Chow by transfer and homotopy invariance.
Over this affine base choose a splitting of
\(R^1\pi_*T_{B/{\rm base}}\xrightarrow{\cup\beta}L\). The map is
surjective since the alternating form of \(\beta\) is nondegenerate.
The splitting gives a relative first-order deformation with base ideal
\(L^\vee\), since the splitting is a section of
\(R^1\pi_*T_{B/{\rm base}}\otimes L^\vee\) and the higher coherent
cohomology of the affine base vanishes. It is thus a class in
\(H^1(B,T_{B/{\rm base}}\otimes\pi^*L^\vee)\), classifying a lift
over the split square-zero thickening. Its Hodge equation cuts out the original base
scheme-theoretically since the linear term is the identity.
Thus Kool–Thomas (18)–(24) apply over the affine ground ring, as in
their Remark 3.1. In particular the ordinary relative obstruction
complex maps to \(L^\vee[1]\) with a section from dual
semiregularity, whose composite is the identity by (23)–(24).
The complementary summand maps to the relative cotangent complex
as a reduced theory. Append a zero obstruction \(L\) to the reduced
theory. It has the same virtual tangent as the ordinary theory,
so (A.1) gives the same class, while zero-section intersection
gives \(c_1(L)\) times the reduced class. For this comparison one
may use (A.1) over a smooth base by including its tangent in both
virtual tangents. In a smooth ambient embedding relative to the
base the normal cone is unchanged and the two ambient Chern
factors differ by precisely the base tangent. The reduced class
restricts to the reduced fibre class by the same construction
and refined pullback. After extracting \(c_1(L)\) the pushforward
is in codimension zero, so again only the fibre number (4) enters.
The term \(-\lambda_1(B)\) in \(c_1(Q)\) contributes zero by the
projection formula and negative pushforward codimension on the labelled
base before multiplication by that term and the obstruction-line factor.

### The arithmetic sum

Let \(c^{(b)}\) be the coefficients of O §8.3, normalized by
\(c^{(b)}(0,\gamma)=\mathbf1_{\gamma=0}\), and put
\[
 H_b(r,i)=-b^2\prod_{p\mid b}(1+p^{-2})\,
 c^{(b)}\left(\frac{r^2-4bi}{4b},\frac r{2b}\right).
\]
The factor before \(c^{(b)}\) in absolute value is
\(f_2(1,b)/S_{(1,b)}\). Thus the Humbert divisor integral against
\(\lambda_2\) is \(\gamma_2 H_b(r,i)\), by O Lemma 8.5, with the
collinear convention of (8.2)–(8.3). Only this degree is needed.
In (4) write \(\beta=k\beta'\). Summing over the classes divisible
by \(k\) amounts to summing **all** \(\beta'\) of degree \(r=d/(ak)\)
and square \(2i=2s/k^2\) for \(\theta\). This gives
\[
 V_d=\sum_{ak\mid d}\ \sum_{\substack{b,i\ge1\\4bi\le r^2}}
 f_4(1,1,a,ab)\ k^5\sigma_3(i)H_b(r,i),\qquad r=d/(ak).
 \tag{5}
\]
The first sum runs over positive pairs. The bound is the Hodge index
inequality. The coefficient of \(V_d\) in (1) is
\(\gamma_2\gamma_4/(24\gamma_3\gamma_6)\).

For clarity the checker implements O–Williams Theorem B.2 with
\(D=r^2-4bi\). Sum
\(\mu(x)y^2 H_1(r/(xy),bi/(xy)^2)\) over
\(x^2\mid b,\ x\mid r,\ y\mid\gcd(i,r/x,b/x^2)\).
Here \(H_1\) depends only on discriminant \(D/(xy)^2\) and its
matching parity. By O Example 7.1 its value for discriminant \(D\) is
\[
 24\sum_{t^2\le D,\ t^2\equiv D\bmod4}
       \sigma_1((D-t^2)/4)+12D\,\mathbf1_{D\text{ square}},
 \qquad \sigma_1(0)=-1/24 .
\]
Thus \(H_1\) at \(D=0,1,4,5,8,9,12,13,17,21\) is
\(-1,10,70,48,120,250,240,240,480,480\).
At \(d=4\), \(H_4(4,1)=0\) while \(H_2(4,2)=-5\). Retaining
every zero-discriminant index as an actual class would be incorrect.

## The full-rank virtual class

For a principally polarized threefold \((J,\Theta)\) let \(T\) be
a Rosati-symmetric integral endomorphism with positive eigenvalues,
of trace \(d\) on the tangent space. Write \(\Theta T\) for the
polarization with homomorphism \(\phi_\Theta T\).
Let \(Z_d\) parametrize these pairs, retaining the endomorphism.
The reduced characteristic polynomial is monic integral of degree
three, since it is the Pfaffian ratio for the two alternating forms,
and its square is the polynomial on \(H_1\). Work by components \(Z\)
with fixed polynomial and type. For any polarization type \(\rho\)
of \(\Theta T\) put
\[
 K_3(\rho)=\sum_{H\subset K(\rho)\ {\rm isotropic}}
                f_3(\operatorname{type}(H^\perp/H)).
 \tag{6}
\]
Append leading ones to make the type length three. The zero subgroup
is included. These are labelled subgroups of a fixed symplectic group,
without division by its automorphisms.

To see the geometry of this formula, a generating map to the
threefold \(B\) has compact-type domain. The sum of genera of the
normalizations must be at least three, so the dual graph is a tree.
After translation to take a marked point to zero it factors uniquely
through an isogeny \(v:J(C_{\rm curve})\to B\). The construction
works for families, including nilpotent bases. Compose with the
pointed compact-type Abel map in one direction. In the other, dualize
pullback of degree-zero line bundles and use the canonical principal
polarization on the Jacobian. These maps are inverse on geometric
fibres by the componentwise Albanese property and the tree condition.
Equality lifts across square-zero thickenings since differences of
lifts of a fixed map with fixed marked value are sections of the
trivial tangent bundle vanishing at the mark, hence zero. For
homomorphisms use the origin similarly. Compare
[Greer–Lian, v3, Proposition 3.12](https://arxiv.org/pdf/2404.10826#page=12)
for an elliptic target.

Now \(v^*\theta_B=\Theta T\) and the degree of the map is
\(\int_J\Theta^2 v^*\theta_B/2!=\operatorname{tr} T\).
Indeed the Abel image has the minimal cohomology class, also on a
tree by summing component classes on the product (equivalently,
pair two one-forms using the defining Jacobian symplectic form).
Every such \(v\) up to target isomorphism is the quotient by an
isotropic \(H\subset K(\rho)\), with the descended polarization of
kernel \(H^\perp/H\). This follows by enlarging the integral
polarization lattice by the inverse image of \(H\) in its dual.
Integrality is exactly isotropy and the new dual corresponds to
\(H^\perp\). This is finite étale data over \(Z\). Integration
over it gives (6) by the complement factor already proved, even
if monodromy permutes the subgroups.

Here are the deformation and excess details. The stack \(Z_d\)
is finite unramified over \(\mathcal A_3\). Homomorphisms are rigid
and extend over a DVR with good reduction. Their graphs have bounded
degree in the product polarization since the eigenvalues are at
most \(d\) and the graph polarization represents \(1+T^2\).
This gives finite type by the Hilbert scheme of graphs (the Hilbert
polynomial on an abelian variety is determined by the polarization
degree). The polynomial is constant in families and positivity for
a symmetric endomorphism is detected by its roots. The infinitely
many possible lattice markings introduce no local accumulation,
since their positive metric norms are uniformly bounded on a compact
period chart.

In a marked neighbourhood, \(T\) is fixed on the lattice. Its
Hodge locus is smooth with period domain the product of the
Siegel domains of the real eigenspaces. Indeed distinct eigenspaces
are symplectically orthogonal. A deformation of a Hodge plane in
a Lagrangian graph chart is a symmetric matrix, and stability under
\(T\) requires zero off-block entries. These equations also give
the scheme structure: the marked torus homomorphism exists precisely
when its linear extension preserves the varying Hodge plane, by the
quotient construction of the analytic family of tori from the flat
lattice. This description uses the same linear equations over Artin
bases. The normal bundle \(N\) of the forgetful map to \(\mathcal A_3\)
therefore has one \(\mathbb E_i^\vee\otimes\mathbb E_j^\vee\)
per pair of distinct eigenblocks. Write
\[
 D_Z=\bigoplus_i\wedge^2\mathbb E_i^\vee,\qquad
 [D_Z]=[\wedge^2\mathbb E_J^\vee]-[N].
 \tag{7}
\]
These splittings are algebraic over \(\mathbb C\) by the polynomial
spectral projectors. If the eigenvalue multiplicities are \(m_i\)
then \(\dim Z=\sum m_i(m_i+1)/2=3+\operatorname{rk}D_Z\).

Let \(Z'\) also remember \(H\) of a fixed quotient type \(\delta\).
The full-rank pointed zero fibre of stable maps is
\(\mathcal M_{3,1}^{\rm ct}\times_{\mathcal A_3} Z'\).
Before imposing the zero section take the product over this stack
with the universal \(B\). Compare the refined fibre-product theory
with the actual stable-map theory on this same stack. The former
has virtual tangent \(T\mathcal M_{3,1}^{\rm ct}-N+\mathbb E_B^\vee\),
using the smooth diagonal intersection and the translation factor.
The latter has virtual tangent
\[
 T\mathcal M_{3,1}^{\rm ct}
 +\operatorname{Sym}^2\mathbb E_B^\vee
 +\mathbb E_B^\vee
 -\mathbb E_J^\vee\otimes\mathbb E_B^\vee .
\]
These are the curve, polarized target, translation and \(H^1\)
terms of the usual family map theory. Identify the two Hodge
bundles by \(v^*\). The difference is exactly \(-D_Z\).
Appending the zero-map obstruction summand \(D_Z^\vee[1]\) to
the refined theory multiplies its class by \(e(D_Z)\) by the
zero-section formula. The resulting virtual tangent agrees in
K-theory, so O Appendix A (A.1) identifies the virtual classes.
Here the refined theory comes from the diagonal in the smooth
\(\mathcal A_3^2\), as in Behrend–Fantechi Example 7.6. In particular
this argument does not require the Torelli preimage to be reduced
or of expected dimension.

Evaluation at the mark removes the translation factor. Push
\(\psi_1/4\) down the universal curve and use proper pushforward
commuting with refined pullback along the diagonal. The answer
on \(Z'\) is \(2e(D_Z)[Z']\), by the genus-three Torelli degree.
In particular the factor two persists on loci with decomposable
Jacobians and on the ramification divisor. This is a statement
about the pushed virtual class. A count of geometric fibres would
not give it.

Define \(\int_Z\lambda_3 e(D_Z)\) by pushing \(e(D_Z)[Z]\) to
\(\mathcal A_3\) and applying \(\epsilon_3\). This gives
\[
 W_d=\sum_{Z\subset Z_d}K_3(\rho_Z)
         \frac{\int_Z\lambda_3 e(D_Z)}{\gamma_3}.
 \tag{8}
\]
The contribution to \(A_d\) is \(\gamma_3 W_d/\gamma_6\), proving
GW1. All sums are finite degree by degree.

### Scalar and mixed branches

For \(T=nI\) the Euler class is
\(-\lambda_1\lambda_2+\lambda_3\), giving \(-1\) in units of
\(\gamma_3\). For \(n=p\) prime, use \(C_r,L_r,m_r\) of H7,
where \(C_r\) counts isotropic \(r\)-planes in the six-space,
\(L_r=\prod_{j=1}^r(p^j+1)\), and
\(m_r=C_r^2|\operatorname{Sp}_{6-2r}(\mathbb F_p)|\). Then
\[
 K_3(p,p,p)=\sum_{r=0}^3 C_r f_3(1^r,p^{3-r})
           =\sum_{r=0}^3 m_r/L_r .
\]
Indeed \(f_3/S_\delta=C_r/L_r\) by cancellation. The two-sided
target degree in H7 is \(L_r^2\). Here the quotient map on the
image side is retained and only the other side is integrated out.
In particular the graph term alone is insufficient even for a
scalar pullback. The small non-scalar types needed below give
\[
 K_3(1,1,p)=p^7-p+(p+1)=p^7+1,\qquad
 K_3(1,2,2)=15120+15\cdot126+15=17025 .
 \tag{9}
\]
The latter kernel is a symplectic four-space over \(\mathbb F_2\)
with fifteen lines and fifteen Lagrangians.

## Small spectra and their integrals

For the polynomial \(X^3-dX^2+bX-c\) test
\(1\le b\le\lfloor d^2/3\rfloor,\ 1\le c\le\lfloor d^3/27\rfloor\)
and nonnegative discriminant. These bounds follow from the positive
roots, and the alternating signs exclude nonpositive real roots.
There are none for \(d<3\). The complete list through five follows.
Write \(e=\gamma_1\gamma_2/\gamma_3=21\).
The third column is the sum of the **source** integrals in (8)
in units of \(\gamma_3\) before the fourth-column weight.

| \(d\) | Polynomial | Source | \(K_3\) |
|---:|---|---:|---:|
| 3 | \((X-1)^3\) | \(-1\) | 1 |
| 4 | \((X-1)(X^2-3X+1)\) | \(48e\) | 1 |
| 4 | \((X-2)(X-1)^2\) | \(-e\) | 129 |
| 5 | \((X-1)(X^2-4X+1)\) | \((240+6\cdot240)e\) | 1 |
| 5 | \(X^3-5X^2+6X-1\) | \(17280\) | 1 |
| 5 | \((X-1)(X^2-4X+2)\) | \(120e\) | 129 |
| 5 | \((X-2)(X^2-3X+1)\) | \(48e\) | 129 |
| 5 | \((X-3)(X-1)^2\) | \(-(1+30)e\) | 2188 |
| 5 | \((X-1)(X-2)^2\) | \(-e\) | 17025 |

For \(c=1,2,3\) the type follows from its product \(c\).
The last row is a product with twice principal on the surface,
giving \((1,2,2)\). We justify all source weights next.

### Rational elliptic eigenvalue

Write the polynomial as \((X-l)Q(X)\) with \(l\) simple.
Its eigen-elliptic curve and complementary surface have types
\(m,(1,m)\). Write \(\phi\) for the surface polarization and
\(S\) for the restriction of \(T\) to the surface. The ordered
gluing description gives exactly the constraint
\[
 (S-l)|_{\ker\phi}=0.
\]
Indeed \(T\) must respect the gluing graph, and every anti-isometry
works if this holds. Thus \(m\mid Q(l)\) by Cayley–Hamilton on
the kernel. If \(S=jI\) the sharper condition is \(m\mid j-l\).
These factors are intrinsic to the specified \(T\), so no
permutation quotient occurs.

If \(m=1\) and \(Q\) has distinct roots, writing
\(Q=X^2-rX+i\) identifies \(\phi S\) with a class of degree \(r\)
and square \(2i\). This is the ordinary labelled Humbert integral
\(H_1(r,i)\gamma_2\) by the surface Pfaffian polynomial. The excess
is zero. For \(S=jI\) the excess is \(\det\mathbb E_{\rm surface}^\vee\)
and the resulting integral for each \(m\) is
\(-f_2(1,m)\gamma_1\gamma_2\). Indeed the ordered source gluing has
\(S_{(1,m)}\) choices, cancelling that denominator on the surface,
and the elliptic polarization scales a principal one.
Here \(f_2(1,2)=30\).

The remaining nonscalar gluing has \(Q=X^2-4X+1,\ l=1,\ m=2\).
Set \(R=S-I\), of trace two and determinant \(-2\) on the tangent
space. Killing \(\ker\phi\) means exactly \(R=Z\phi\) for an integral
symmetric map \(Z:B^\vee\to B\), now writing \(B\) for the source
surface. Set \(\theta'=2\phi^{-1}\), of type \((1,2)\) on its dual.
Relative to \(\theta'\) the class \(Z\) has operator conjugate to
\(R/2\), so degree \(2\) and half-square \(-1\).
Thus \(Z+\theta'\) has degree \(6\) and half-square \(3\).
Conversely such a class recovers \(S\) by subtraction and composition
with \(\phi\), with the prescribed positive roots. The duality
\(\phi\mapsto2\phi^{-1}\) is involutive and preserves Hodge integrals
by isogeny. Hence the surface gives \(H_2(6,3)=240\) in units of
\(\gamma_2\), and the gluing multiplies by
\(|\operatorname{Sp}_2(\mathbb F_2)|=6\).

### The cubic of discriminant 49

Put \(w=T-2\). Then \(w^3+w^2-2w-1=0\).
Use [Borisov–Gunnells, v1, §§2–4](https://arxiv.org/pdf/1108.1820)
(BG). The maximal order \(\mathcal O=\mathbb Z[w]\) is a PID,
the prime \(\mathfrak p=(2-w)\) has norm seven, and the codifferent
is \(\mathfrak p^{-2}\) with a totally positive generator.
The lattice \(H_1\) is free of rank two over this order. The
unimodular alternating form is balanced by self-adjointness, hence
is the trace of a perfect alternating pairing into the codifferent:
represent \(a\mapsto\langle ax,y\rangle\) by the trace dual, and
use unimodularity for perfection. An \(\mathcal O\)-basis change
therefore gives the determinant form times that generator. The
centralizer preserving it is \(\mathrm{SL}_2(\mathcal O)\).
All three eigenvalues of \(2+w\) are positive. We obtain the single
stack \([\mathbb H^3/\mathrm{SL}_2(\mathcal O)]\), retaining the
specified action, with no division by field automorphisms.
There is no excess. Compare CMOP Appendix A.2.2. We give the
top-degree comparison here to avoid assuming their Conjecture F.

On the smooth level \(\Gamma(\mathfrak p)\) of BG the determinant
of the Hodge bundle is the parallel weight-one line \(L\).
BG Proposition 4.4 gives \(L^3=12\) on their smooth toroidal model.
We need the top Chern class, which integrates to \(L^3/6\).
Here are details of the boundary comparison.

* The Hodge bundle splits into eigenlines with first Chern classes
  \(x_i\). Over the interior each has the metric of the corresponding
  elliptic Hodge line (squared norm a constant times \({\rm Im}\,z_i\)).
  Its curvature is pulled from one half-plane, so \(x_i^2=0\) in
  ordinary real cohomology there.
* At a cusp use the torus coordinates of BG §3. The eigenframes
  of invariant differentials are fixed by translations. Diagonal
  units rescale them by constant factors. They extend in these
  frames over the torus embedding, giving flat lines on a cusp
  neighbourhood, with determinant the extension of \(L\).
  Indeed a parabolic upper triangular change of period coordinates
  has factor \(c_i z_i+d_i=d_i\) for the \(i\)-th line, and the
  rule for their product is the parallel weight automorphy factor.
  A power of this product has trivial cusp character, giving the
  pullback from the minimal compactification as in BG Definition 4.1.
* These extensions compute the pullback of the Siegel Hodge
  bundle. To see the compatibility, choose a symplectic basis
  adapted to the cusp isotropic lattice. The translations act on
  Siegel periods by the symmetric trace forms of the translating
  elements, since the polarization is the trace determinant.
  Thus on the cusp tori the period map is monomial up to constants.
  Every nonzero rational ray of the Hilbert fan maps to a positive
  definite form, by total positivity. Intersect each cone with
  preimages of the Siegel fan cones and refine smoothly. Only
  finitely many cuts are needed per cone by local finiteness on
  the projectivized positive definite cone and compactness of the
  projectivized image of a closed cone. Use translates of the
  subdivisions, passing to further neat finite level if necessary.
  This extends the map by the torus embedding criterion. In these
  charts the Siegel Hodge frame is the invariant \(d\log\) frame
  of the uniformizing torus at a full-rank cusp. Its comparison
  with the three eigenframes is the constant change of basis to
  the real embeddings, so it remains invertible on the boundary.
  Further finite level multiplies both integrals by the same degree.

On this common model \(x_i^2\) therefore lifts to cohomology
supported on the boundary, whereas every \(x_j\) vanishes on a
neighbourhood of the boundary. Their cup product integrates to
zero. Expansion of \((\sum x_i)^3\) now gives \(6x_1x_2x_3\) in
top degree. Finally BG §3 gives level index
\(|\mathrm{SL}_2(\mathbb F_7)|=336\), including the central sign
for the stack. The desired source integral is
\(12/(6\cdot336)=1/168=17280\gamma_3\).

## The coefficient test

The three columns here are the unscaled sums of (3), (5) and (8).
The final column uses (1).

| \(d\) | \(U_d\) | \(V_d\) | \(W_d\) | \(691 A_d\) |
|---:|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 | 691 |
| 1 | 1 | 0 | 0 | 1375920 |
| 2 | 2079 | −1 | 0 | 2497294800 |
| 3 | 177388 | 5238 | −1 | 2138435208000 |
| 4 | 4258783 | 1161985 | −1701 | 413819639447760 |
| 5 | 48831246 | 267465598 | −1274241 | 86642528391488160 |

For example \(V_2=-1\) is entirely collinear, and
\(V_3=48+9\cdot10+510\cdot10\). At four the principal surface
terms including the double cover give
\(240+9\cdot120+28\cdot70-73-32\). Add
\(510(120-5\cdot9)+(3^9-3)70-257040\) for the other types.
The independent threefold contribution is
\(W_4=21(48-129)=-1701\). At five it is
\(21(1680+168\cdot129-31\cdot2188-17025)+17280\).

The four forms \(E_4^{9-3j}\Delta^j\), \(0\le j\le3\), start
with \(q^j\) with coefficient one. They span by the valence bound
\(\operatorname{ord}_\infty\le36/12\) for a nonzero holomorphic
level-one form. With \(\Delta=(E_4^3-E_6^2)/1728\), triangular
elimination in degrees zero through three gives (2). In particular
the first prediction is
\[
 [q^4]M=6218175600+57093088 A_1+194184 A_2-72 A_3 .
\]
This and \([q^5]M=86642528391488160/691\) agree with the geometric
table, proving GW2. The valence bound applies to the candidate
comparison **only once modularity is known**.

## One period for all three ranks

**Theorem GW3 (Projected weight 36).**

In every degree,
\[
       \mathsf{taut}\,F_3^{\mathcal A_6}(1)
                    =2\gamma_3 P M .
\]
Equivalently, for all \(d>0\),
\[
 8302694400\,W_d=691[q^d]M-1375920\,U_d-363242880\,V_d.
 \tag{10}
\]
This is a statement after tautological projection. We do not identify
the unprojected stable-map class with a compactified Hom class or
prove the general anomaly equation.

The point of [the homomorphism period HT](HOMOMORPHISM_THETA_PERIOD.md)
is to integrate along all of \(\mathcal A_3\) while retaining the
curvature on the connected kernel of a homomorphism. The localized
period has no residual measure at the source boundary. The lower
ranks come from the **interior excess integrated up to the boundary**.
For example the elliptic kernel in image rank two contributes
\(\int_{\overline{\mathcal A}_1}\lambda_1=1/24\), even though
\(\lambda_1=0\) in rational Chow on the open. This addresses the
open-product difficulty in O §1.10(ii) at the level of this period.

### Which period to take

Use [Lemma H3](TAUTOLOGICAL_HODGE_PAIRING.md#a-bounded-transgression-at-the-cusps)
on the target to represent the extended \(\lambda_6\) by a compactly
supported smooth form \(b_c\), using neat level and averaging. Take
\(\eta=b_c\, b_1 b_2\), with \(b_j\) the invariant Hodge Chern
forms. Its real degree is 18. Pairing this test with a proper
algebraic pushforward to \(\mathcal A_6\) gives precisely the
\(\epsilon_6\) test with \(\lambda_1\lambda_2\). Indeed extend the
cycle to the compactification and use compact support to take the
other representatives on the open, as in the first equality of H1
(5). This uses neither multiplicativity nor harmonic lifts.

On a free factor of genus \(k\) we also use
\[
           \int_{\mathcal A_k} b_1\cdots b_k=\gamma_k .
 \tag{11}
\]
Replace \(b_k\) by its compact representative using H3 and Stokes
with distance cutoffs. The primitive times the other forms is
bounded on a complete finite-volume quotient, so the error tends
to zero. Apply CMOP (4). The invariant forms satisfy Mumford's
relation as forms, for instance by compact duality as in H1 (5)
(invariant forms on the compact dual are closed and inject into
cohomology, and curvature changes sign). In polarized type \(\rho\)
the integral scales by \(f_k(\rho)/S_\rho\) by the level comparison
above. The invariant connections agree on this comparison since
the isogeny identifies the real polarized spaces up to scale.

Apply HT with \(g=3,h=6\). The rank-72 lattice has signature
\((36,36)\). The form has complex degree 18 before integration
and 12 afterwards. Write \(I_d\) for the integral in HT (1).
We show
\[
 \begin{split}
 I_0&=\gamma_3\gamma_6,\\
 I_d&=\gamma_2\gamma_1\gamma_5 U_d
       +\gamma_1\gamma_2\gamma_4 V_d+\gamma_3^2 W_d
                    \qquad(d>0).
 \end{split}
 \tag{12}
\]
The Torelli factor two in GW1 lies **outside** this period.

For \(f:J\to A\) write \(K=(\ker f)^0\), \(B=\operatorname{im} f\),
\(C=B^\perp\), \(u=\dim B,\ k=3-u\). The excess in HT is
\[
    \mathbb E_K^\vee\otimes\mathbb E_C^\vee\quad\oplus\quad
                          \bigoplus_i\wedge^2 E_i^\vee ,
 \tag{13}
\]
where \(E_i\) are the positive source eigenblocks. The second
summand depends only on the active part of the map.

Here is why integration over \(K\) can be done first. Let \(\beta\)
be the pushforward to \(B\) of the principal curve class
\(\Theta^2/2\) of \(J\). In lattice terms, on \(H^1(B,\mathbb Z)\)
its alternating form is
\[
          (\alpha,\alpha')\longmapsto
          \int_J f^*\alpha\wedge f^*\alpha'\wedge\Theta^2/2 .
 \tag{14}
\]
It is nondegenerate and positive for the Hodge structure. Evaluating
the restricted target polarization on the bivector gives \(Q(f)\)
of HT, by summing on a symplectic basis of the source. Fix the
label \((B,\beta)\) in \(A\). The pullback embeds this lattice into
the unimodular symplectic \(H^1(J,\mathbb Z)\). Its saturation is
an integral overlattice \(L'\) in the same rational Hodge space.
Every such overlattice works if the discriminant pairing can be
matched with the opposite pairing for a polarized \(k\)-fold. Thus
its nontrivial elementary divisors must fit in \(k\) places. Denote
the resulting length-\(k\) type by \(\rho\).

In detail, in a unimodular lattice the projections to the two
discriminant groups of the gluing subgroup are injective by
primitivity, and its order squared is the product of their orders.
It is therefore the graph of an anti-isometry. Conversely the
inverse image of any such graph in the dual direct sum is integral
and unimodular. On homology the orthogonal lattice is precisely the
saturated kernel with the restricted symplectic form, using principal
duality to pass between the two descriptions. The complex structure
on \(L'\) is fixed. The resulting principally polarized torus gives
a unique map to \(B\) by dualizing the original lattice inclusion,
with no choice of origin or marking. These constructions are inverse
on marked domains and equivariant under changes of marking. Over
the stack of kernel factors there are \(S_\rho\) identifications
for each \(L'\), since the active map is fixed. This cancels the
denominator in (11) and gives the weight \(f_k(\rho)\). No further
quotient by automorphisms of the discriminant group is taken.

After dropping the free factor these are proper labels over the
target for fixed \(d\). Indeed \(f f^\dagger\) on \(A\) is symmetric
semipositive of tangent trace \(d\). It records the image and the
bivector pushed to \(A\), by composing the bivector with the
principal symplectic identification, with the sign fixed by (14).
The lattice of the connected image is saturated, so this recovers
\(\beta\) on \(B\).
The bounded graph and extension argument for \(Z_d\) before (7)
works also for this semipositive endomorphism. The overlattice
choices are finite étale on each fixed type. Thus the remaining
test is on a proper pushforward, as required above. Equivalently
one can use the ordered target gluing of GW1. The target Hodge
splitting and all active data are constant along the kernel domain.
The projection connections respect the splitting. Absolute branch
integrability in HT permits fibre integration.

### The Euler factors

For the first summand of (13) use the roots \(x_i\) of the kernel
Hodge bundle. The sign \((-1)^{k(6-u)}\) is positive. We take
degree \(n_k=k(k+1)/2\) in the \(x_i\) in
\[
             \prod_{i=1}^{k}\sum_{j=0}^{6-u}
                       x_i^{6-u-j}\lambda_j(C).
\]
Here the kernel variables use invariant forms, and after fibre
integration the \(C\) variables can be taken in ordinary cohomology
on the remaining labels, so \(\lambda_{6-u}(C)=0\).
The results, before the gluing multiplier \(f_k(\rho)\), are
\[
\begin{array}{c|c|c}
 u& \text{kernel integral}&\text{positive-block Euler factor}\\ \hline
 0&\gamma_3 P&1\\
 1&\gamma_2\lambda_4(C)\lambda_3(C)&1\\
 2&\gamma_1\lambda_3(C)&
     1\ \text{or}\ -\lambda_1(B)\\
 3&1&e(D_Z).
\end{array}
\]
For \(k=3\) the positive exponent partitions of six are
\((4,1,1),(3,2,1),(2,2,2)\). The first has a factor
\(\lambda_5(C)^2\) and the last contains the square of the top
kernel class. For the middle one the symmetric sum is
\(\lambda_3(K)(\lambda_1(K)\lambda_2(K)-3\lambda_3(K))\).
For \(k=2\) the exponents are \(2,1\) in either order. The
positive-block line at \(u=2\) occurs for equal eigenvalues,
exactly the case \(\beta\) proportional to the polarization.
In a unitary basis the bivector has coefficients the squared
singular values on the two symplectic planes. Via Poincaré
duality on a surface the two coefficients are interchanged.
In this case the exterior square gives the indicated minus sign.
For distinct eigenvalues the labelled locus in \(B\)-moduli is the
Humbert divisor. Indeed keeping the two real eigenplanes Hodge
imposes exactly the off-block equation of GW1.

The zero row proves the constant in (12). For \(u=3\) there is no
free factor, and the same isogenies \(J\to B\) and ordered target
gluings as in (6)–(8) occur, each with the excess (7). The test
supplies \(\gamma_3\) on the complement, leaving the sum (8)
times \(\gamma_3\) on the source. This gives \(\gamma_3^2 W_d\),
including every nonmaximal order. For \(u=1,2\), the complement
test again gives \(\gamma_{6-u}\) times the target gluing multiplier
of GW1. It remains to calculate the source weights for each \(\beta\).

### Elliptic and surface multiplicities

For \(u=1\) write \(\beta=m[B]\). An overlattice of index \(l\)
is integral just when \(l\mid m\), and then has type \(m/l\).
There are \(\sigma_1(l)\) such lattices by triangular bases.
Consequently the source count is
\[
             \sum_{l\mid m}\sigma_1(l) f_2(1,m/l)=\sigma_5(m).
\]
Indeed at prime powers \(f_2(1,p^j)=p^{5j}-p^{5j-4}\) for \(j>0\),
so the factor \(1-pX\) cancels in the generating functions.
The target elliptic integral contributes \(\gamma_1\).
This gives (3) and the first positive-degree term of (12).

For \(u=2\) let the elementary divisors in (14) be \(b_1\mid b_2\).
They have product \(s=\beta^2/2\) and first divisor
\(\operatorname{div}\beta\), by the exterior square pairing in
dimension four. We claim the exact identity
\[
  \sum_{\substack{L'\ \mathrm{integral}\\
                   \operatorname{type}(L')=(1,m)}} f_1(m)
         =\sum_{k\mid b_1} k^5\sigma_3(b_1 b_2/k^2).
 \tag{15}
\]
On the left sum over all \(m\) and all actual overlattices. In
particular type \((p,p)\) itself cannot glue to an elliptic kernel.
Its mass is \(1+p^3+p^5+p^6\), coming from the lines and Lagrangians
of the symplectic four-space over \(\mathbb F_p\).

Here is a local proof valid also at two. Both sides factor by primes
since integral overlattices are isotropic subgroups of the finite
discriminant group. At \(p\) put \(a=v_p(b_1)\le b=v_p(b_2)\),
\(x=p^{-1}\), \(S_j=\sum_{l=0}^j x^{3l}\). Let \(G\) be the
alternating matrix with plane coefficients \(p^a,p^b\) after
absorbing units. Take four independent Haar-uniform columns in the
standard symplectic \(\mathbb Z_p^6\), and let \(\alpha(G)\) be the
density of their alternating Gram matrix at \(G\). This is the limit
of \(p^{6N}\) times the probability of agreement modulo \(p^N\).

First compute it by saturation. If the columns are primitive jointly
(independent modulo \(p\)), the differential to the six entries is
onto modulo \(p\). Indeed pair the variations with the independent
columns to prescribe an arbitrary matrix, then take its alternating
difference, using a strict triangle. Thus the density restricted
to primitive tuples is \(p^6\) times the corresponding probability
modulo \(p\), by lifting one digit at a time. It is zero if both
divisors are nonunits (a four-dimensional isotropic subspace is
impossible). For type \((1,p^j)\) it is
\[
              (1-x^6)(1-x^4)
                   \begin{cases}1&j=0,\\1-x^2&j>0.\end{cases}
\]
Indeed the first symplectic pair gives \(1-x^6\) after normalizing
its entry. The four cross equations project the remaining pair
to its four-dimensional complement. For zero pairing modulo \(p\)
the last vector must avoid the line of the preceding one inside
a three-space, giving \(1-x^2\).

For each saturated enlargement of index \(p^l\) write the original
columns as a primitive tuple times its fixed inclusion matrix.
The column measure scales by \(p^{-6l}\) and the six-entry measure
by \(p^{-3l}\) (the exterior square determinant), giving \(p^{-3l}\)
in the density. To justify this partition for congruences, for
\(N>a+b\) the Gram Pfaffian has valuation \(a+b\), hence every
such tuple has full rank and \(l\le a+b\). There are only finitely
many candidate overlattices, inside \(p^{-a-b}\mathbb Z_p^4\).
In their bases the transformed neighbourhoods shrink to the
transformed Gram matrix. Nonintegral centres disappear and the
primitive density is constant on each residue class by the lifting
argument. For type \((1,p^j)\) we have \(l+j=a+b\). Thus the local
left side of (15) equals
\[
                 p^{3(a+b)}\alpha(G)/((1-x^6)(1-x^4)).
 \tag{16}
\]

Now condition on the content \(p^j\) of the first column, \(0\le j\le a\).
By a symplectic basis change make it \(p^j e\) in a first pair \(e,f\).
The probability factor is \((1-x^6)x^{6j}\) and the three pairings
incident to it contribute \(p^{3j}\) to the density. Writing
\(c=a-j\), the remaining columns after imposing them are
\[
            y e+p^c f+z,\qquad y_1e+u,\qquad y_2e+v
\]
with independent uniform variables, the vectors in the symplectic
four-space. These conditionings can be made by disintegrating Haar
measure in the three coordinates along \(f\). The formula at their
specified values is justified below.

Let \(D_r(b)\) be the density at \(p^b\) of the pairing of two
uniform four-vectors for a form of type \((1,p^r)\), \(0\le r\le b\).
The row pairing with the first vector has content divisible by
\(p^l\) with probability \(x^{2l+2\max(0,l-r)}\). For exact
valuation \(l\le b\) the density is \(p^l\). Taking differences gives
\[
 D_r(b)=(1-x^2)\sum_{l<r,\ l\ge0}x^l+
                        x^r(1-x^4)S_{b-r}.
\]
If \(z\) has content \(p^i,\ i<c\), put \(z=p^i e'\) in the
four-space. The two equations with the second column each solve
for the coordinate dual to \(e'\), at density cost \(p^i\),
making that coordinate uniform in \(p^{c-i}\mathbb Z_p\).
The last pairing thus has density \(D_{c-i}(b)\). If \(p^c\mid z\)
the equations instead solve for \(y_1,y_2\) with cost \(p^c\) each,
leaving \(D_0(b)\). All density computations here work on sufficiently
small congruence neighbourhoods. In particular if the first three
entries vary modulo \(p^N\), the coefficient \(p^c\) varies by
\(p^{N-j}\) and the other two \(f\)-coordinates are divisible by
\(p^{N-j}\). Subtract multiples of column two from the last two
to kill those coordinates. This preserves uniformity of the free
variables and changes the prescribed remaining pairings by quantities
divisible by \(p^{N-j-c}\). For \(N\) large these leave the solved
coordinate cosets unchanged and preserve the valuation \(b\) of the
last entry. Equivalently, condition also on the two cross pairings
with column two and integrate their densities over the small boxes.

Write \(J_c\) for the conditional density for the last three entries divided by
\(1-x^4\). Since the probability of content \(p^i\) is \((1-x^4)x^{4i}\), we have
\[
 J_c=x^{2c}S_b+\sum_{i=0}^{c-1}x^{2i}D_{c-i}(b)
     =\sum_{l=0}^{c-1}x^l+x^c S_{b-c}.
\]
The second equality follows from \(J_0=S_b\) and
\(J_c-x^2J_{c-1}=D_c(b)\). Consequently
\[
 \frac{\alpha(G)}{(1-x^6)(1-x^4)}
    =\sum_{j=0}^a x^{3j} J_{a-j}
    =\sum_{k=0}^a x^k S_{a+b-2k}.
\]
For the last equality subtract \(x^3\) times the expression at
\(a-1\) with \(b\) fixed, using \(S_n-x^3 S_{n-1}=1\).
Multiplication by \(p^{3(a+b)}\) gives (15) by (16).

Combining (15) with the kernel integral \(\gamma_1=1/24\)
gives half the reduced quotient weight (4), just as required
before the Torelli factor two. Summing the labelled classes
divisible by \(k\) now gives exactly the Humbert sum (5), including
the collinear sign and the factor \(\gamma_2\) on the image.
This proves (12).

### Conclusion

By (12) and (1), \(I_d/(\gamma_3\gamma_6)=A_d\), using
\(\gamma_2/\gamma_3=504\). HT proves modularity of this entire
series. GW2 now identifies it with \(M\) by degrees zero through
three. This proves GW3 without an order-by-order trace formula.
The analytic period works also for larger source genus when the
target genus is greater. The comparison with quotient invariants
here uses GW1 and the genus-three Torelli pushforward. It gives no
such comparison in larger genus.

## Replay and review

Run `python3 research/arithmetic/check_oberdieck_genus_three.py`
from the repository root with CPython 3.12.3 and the standard
library. The [checker](check_oberdieck_genus_three.py) uses
[the Hodge arithmetic routines](check_hodge_pairing.py). It
enumerates the bounded spectra by the cubic discriminant, the
surface sums by integer divisors, and the kernel sizes by finite
symplectic counts. It checks both socle tests, compares scalar
prime kernels at two and three with H7, and uses only the first
four geometric entries for interpolation. The internal run
reproduced the table and both predictions. Omitting the extra
discriminant-twelve gluing or halving the ordered threefold
contribution at four changes the corresponding test.

For GW3 the checker tests the elliptic identity for \(1\le m\le24\).
It also computes (15) directly for types \((1,1),(1,4),(2,2),(2,4)\),
\((2,6),(3,3),(4,4)\), obtaining masses \(1,73,105,873,2940,1000,8041\).
For index \(l\mid b_1 b_2\) it takes every upper triangular row
Hermite form \(H\) of determinant \(l\) with entries above each
pivot reduced modulo that pivot. These represent inclusions up
to change of overlattice basis. Solve \(H^tG'H=G\) in increasing
column order, retaining integral \(G'\) of content one. Its second
divisor is then \(b_1 b_2/l\). For \((2,2)\) the counts at second
divisor \(4,2,1\) are \(0,15,15\), giving \(15\cdot6+15=105\).
Allowing the unenlarged lattice here would fail the type check.

The Fourier test uses the geometric weights as inputs. It does
not verify the obstruction theory, Hodge comparison or cited theorems.
Independent review should audit the semiregularity comparison in
families, the diagonal virtual tangent comparison at decomposable
Jacobians, the source gluing and the cusp eigenframes at discriminant
49. For GW3 audit in particular the Wick contractions, the averaging
and uniform tail bound HT (5), the compact Hodge test, the labelled
saturation degrees and both computations of (15). The checker does
not establish the theta estimates or the all-prime identity. Neither
independent replay nor external review is recorded.
