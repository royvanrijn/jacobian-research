# Two supersingular intersections for the Lehmer problem

The [integral and boundary tests](LEHMER_ELLIPTIC_CYCLES.md) leave a
specific cancellation to exclude. For a prime \(p\), the embedded
elliptic curves of polarization degree \(p\) must contribute something
other than \(-(p+1)\) after killing Hodge polynomials and normalizing
the degree-one class to one.

Here are two complete families in characteristic two. They have identical
Hodge integrals. The numbers of branches over them at degree one are
**30 and 6**. At every odd degree the intersections on each family have
one sign, including their excess multiplicities. Their difference gives
a test on the complex moduli space. It proves non-tautologicity directly
for \(p\not\equiv-1\bmod512\) with \(p\) odd. Combined with L2 this
leaves \(p\equiv-1\bmod353792\) for these geometric arguments.

The arithmetic exclusion is weaker than classical congruences. The point
is to compute the two geometric counts separately and to see what can
control their difference. We give an exact remaining equality of positive
divisor sums, including a test at a prime passing both 691 and \(2^{14}\).
The all-prime inequality remains open.

The closest Hecke calculation used for comparison is
[García–Greer–Iribar López, §4, Proposition 4.4 and (38)–(39)](https://arxiv.org/pdf/2611.37860).
It stratifies a prime correspondence by the kernel on elliptic torsion
over the complex moduli stack. We use a related marking at every odd
degree to obtain a smooth model at two. Computing its intersection
with a positive-dimensional supersingular family requires the
infinitesimal and excess calculations below.

## The families

Use the notation of [L1](LEHMER_ELLIPTIC_CYCLES.md#an-odd-prime-divisibility-test).
Work over \(k=\overline{\mathbb F}_2\) with \(E:y^2+y=x^3\),
\(F^2=[-2]\), \(F^\dagger=-F\) and \(E[F]=\alpha_2\). The dagger uses
product principal polarizations. Put \(O=\operatorname{End}(E)\),
\(N(a)=\deg a\) for \(a\ne0\) and \(N(0)=0\).
The map \(a\mapsto\partial a\) on the tangent line identifies
\(O/FO\) with \(\mathbb F_4\). Indeed \(Fa=a^{(2)}F\), and commuting
with \(F^2\) gives \(a^{(4)}=a\). Zero differential means factoring
through the quotient by \(E[F]\), so the kernel is \(OF=FO\).
Scaling \(x\) by a primitive cube root \(\omega\) gives a lift of
\(\omega\) on the tangent parameter \(x/y\). Duality induces squaring
on the residue field, since it preserves the ideal and inverts this
automorphism. In particular \(N(a)\bmod2=(\partial a)^3\).

Take \(g=2m\), \(m\ge1\). Let \(D\) be an \(m\)-by-\(m\) matrix over
\(\mathbb F_4\) with \(\bar D^t D=1\), where the bar denotes squaring.
Write \(C=\{(x,Dx)\}\) and lift entries to zero or powers of the chosen
automorphism, obtaining \(\widetilde D\). On \(A=E^{2m}\) set
\[
 u(x,y)=(x,\widetilde D x+Fy),\qquad \mu=u^\dagger u .
\]
The kernel of \(\mu\) is \(A[F]\). Indeed its entries vanish modulo
\(FO\) by the unitary condition, and the orders agree by
\(\deg u=2^m\). Its Cartier pairing on the tangent space is alternating
in the sense required in L1. To check the diagonal, let \(Q_i\) act
by \(F\) on just coordinate \(i\). We have \(\mu=Q_i^\dagger M_i Q_i\)
with \(M_i\) integral symmetric. The off-diagonal entries in the affected
row or column admit the required division by \(-F\) or \(F\), and the
diagonal entry is an even integer scalar, to be divided by two.
The middle matrix is an isogeny. By [BookAV, Proposition 11.25](https://www.math.ru.nl/~bmoonen/BookAV/PolWp.pdf)
each coordinate \(\alpha_2\) is isotropic. This proves zero diagonal,
and perfection gives a symplectic space.

Let \(G=\mathrm{LG}(m,2m)\) for this form, \(S\) its universal bundle,
\(s_i=c_i(S^\vee)\) and \(H_S\subset A[F]\) the height-one subgroup
with Lie algebra \(S\). As in L1, form
\[
 q:A_G\longrightarrow B=A_G/H_S,\qquad
 q^*\nu=\mu,\qquad h:B\longrightarrow A^{(2)}_G,\qquad hq=F_A .
\]
Here \(\nu\) is principal. Also \(h^*\mu^{(2)}=2\nu\), by pulling
back along \(q\) and using \(F_A^*\mu^{(2)}=2\mu\). The identification
of the twists of \(E\) uses the prime-field model, including when
\(D\) itself has nontrivial twist. Choose full level three by transport
through \(q\). Denote the map to the special fibre of the level scheme
\(Y\) by \(b_C\). The Lie sequence of L1 gives
\[
 0\longrightarrow S^\vee\longrightarrow\operatorname{Lie} B
       \longrightarrow \operatorname{Fr}_G^*S\longrightarrow0 . \tag{1}
\]
Thus all Hodge polynomials have the same pullback under symplectic
identification of the Grassmannians.

Fix an odd prime \(\ell\). Write \(I_C\) for pullback from the complex
stack to level three, specialization as in L1 with rational
\(\ell\)-adic coefficients, pullback by \(b_C\), multiplication by
\(\prod_{1\le i\le m-2}s_i\) and integration on \(G\). Empty products
are one. In particular \(I_C(\lambda_{g-1})=(-2)^{m-1}\).
For \(d>0\) set
\[
 r_C(d)=\#\{a\in O^{2m}:\ \partial a\in C,\quad
                               \textstyle\sum_i N(a_i)=2d\}.
\]
These are exactly the columns \(v:E\to A\) with \(v^\dagger\mu v=[2d]\),
by \(a=uv\). The congruence permits unique division of the last \(m\)
differences by \(F\) on the left.

**Theorem S1 (Odd-degree intersections).**
With the all-homomorphism convention for \(Z_d\), for every odd \(d>0\)
\[
                 I_C(Z_d)=\frac{(-2)^{m-1}}{24}\,r_C(d).          \tag{2}
\]
No modularity of cycles is used. Even \(d\) is excluded both in the
marking argument and in the deformation argument.

### A finite model at two

Use the strictly henselian trait and the smooth quasi-projective level
scheme of L1, with [Olsson, Theorem 2.1.11 and proof](https://library.slmath.org/books/Book59/files/65olsson.pdf).
For a principally polarized target \(J\), mark a subgroup \(K\subset J[d]\)
equal to its own orthogonal for the \(d\)-Weil pairing. Allow all group
types. These choices are finite étale since \(d\) is invertible. The
quotient \(\pi:J\to J'=J/K\) has principal polarization pulling back to
\(d\) times the original one, by Proposition 11.25. For the universal
family the fibrewise descent gives descent over the reduced marking
scheme by the factorization argument of L1. The adjoint satisfies
\(\pi^\dagger\pi=[d]\), \(\pi\pi^\dagger=[d]\). Its kernel on \(J'\)
is also self-orthogonal, since its pullback polarization is again scaled
by \(d\). Exchanging the two isogenies is inverse to itself. Hence the
marked space maps étale to the moduli stack of \(J'\) as well, including
the finite étale choice of level on \(J\).

For \(f:L\to J\) from a principally polarized elliptic curve with
\(f^\dagger f=[d]\), mark only \(K\) containing \(f(L[d])\). The latter
is isotropic by functoriality of the pairing. Such \(K\) exist fibrewise.
Enlarge the isotropic subgroup until maximal, since any element of its
orthogonal can be adjoined by alternation. Their number \(e(f)>0\) is
locally constant in families, by finite étale trivialization of the
torsion. There is an equivalence
\[
      \pi f=j[d],\qquad f=\pi^\dagger j,\qquad j^\dagger j=1.   \tag{3}
\]
Indeed the containment allows the first factorization, which gives
the other equalities by cancellation. Conversely a degree-one \(j\)
gives the required \(f\) and containment.

A degree-one \(j\) is exactly a labelled polarized product splitting
\(J'=L\times M\) by the projector \(jj^\dagger\). The product map
from \(\mathcal A_1\times\mathcal A_{g-1}\) is representable and finite
unramified also over the trait. Here are details for the extension
and infinitesimal assertions. A splitting is determined by its
self-adjoint idempotent on a fixed target, with no stabilizer over
that target. An endomorphism lifts at most uniquely across nilpotents
by rigidity. For a square-zero extension of Artin local rings with
ideal killed by the maximal ideal, a difference reducing to zero maps
the proper connected closed fibre to the additive tangent space and
vanishes at zero. Induct on the length. For a DVR, a generic
endomorphism extends on an open containing the generic fibre and the
generic point of the special fibre by properness of the abelian scheme
and regularity at that point. Differences of two points of this open
cover the scheme smoothly and surjectively, since each geometric fibre
is irreducible. The differences of their images descend, as the two
pullbacks agree generically on the smooth overlap and the target is
separated. Idempotence and self-adjointness extend by density. The
complementary kernels split the abelian scheme as a product, are
smooth by retraction, proper with connected fibres, and have constant
dimensions. The polarization is block diagonal, so both restrictions
are principal. This proves existence and uniqueness in the valuative
criterion. The product map is of finite type by the finite-type
moduli presentation, and proper and quasi-finite implies finite.

Consequently the model \(t:W\to Y\) of marked maps in (3) is finite
unramified, with \(W\) smooth over the trait of relative codimension
\(g-1\) compared to \(Y\). It is the pullback of that product map
along the étale map to the stack of \(J'\), followed by forgetting
\(K\). In characteristic zero push its components with weights
\(1/e(f)\) to recover exactly the pullback of \(Z_d\). The markings
are a finite étale cover of the all-map functor by (3). An automorphism
of \(L\) fixing \(f\) differs from the identity by a map into a finite
kernel, so there is no further stabilizer over the level target.

### The normal bundle and the class that specializes

On the special fibre the normal bundle \(N_t\) of this unramified
map is, in the notation of (3),
\[
  \operatorname{Lie} L\otimes\operatorname{Lie} M
  \simeq \operatorname{Lie} L\otimes
              (\operatorname{Lie} J / df(\operatorname{Lie} L)).   \tag{4}
\]
Indeed the markings are étale on both sides and \(d\pi^\dagger\)
identifies the tangent spaces at the origins by the prime-to-two
isogeny. Here and below a differential of a homomorphism acts on Lie
algebras. For the product map the transverse deformation is the
restriction of the Kodaira–Spencer class to \(L\) projected to
\(H^1(L,\mathcal O_L)\otimes\operatorname{Lie} M\).
The principal polarization identifies the first factor with
\(\operatorname{Lie} L\).

To verify this description in characteristic two, the indicated map
on tangent spaces kills the deformations of products. Conversely,
if this component vanishes, choose the deformation of the smooth
curve \(L\) specified by the remaining component in \(H^1(L,T_L)\).
The inclusion then lifts. Explicitly, on smooth affine charts a
first-order deformation is obtained by gluing trivial lifts by
derivations, giving the indicated \(H^1\) classes. Differences of local
lifts of the inclusion on overlaps represent the target cocycle
restricted to \(L\) minus the source cocycle mapped by the differential.
Vanishing of this difference in cohomology permits adjusting the
lifts by a zero-cochain. Lift the origin on the deformed genus-one
curve and translate the lifted map to preserve it. Its additivity
defect is infinitesimal and zero by the same rigidity argument on
the square of the source. Its pulled-back polarization is principal
by rigidity, so the splitting lifts. By smoothness and the relative
dimensions \(g(g+1)/2\) and \(1+(g-1)g/2\) (computed on the complex
fibre), the resulting injection on the normal bundle is an
isomorphism. The restriction and projection are natural in families.
This avoids any division by two in the symmetric tensors.

For specialization, work separately on the open and closed pieces
of \(W\) with fixed \(e(f)\). On \(Y\) the coherent sheaf
\(t_*\mathcal O_W\) has a finite locally free resolution since \(Y\)
is regular, finite dimensional and quasi-projective over the trait.
It is flat over the trait by finiteness of \(t\) and smoothness of
\(W\). Hence the resolution restricts to a resolution of the analogous
sheaf on either fibre. On the smooth complex fibre the degree
\(g-1\) part of its Chern character is \(t_*[W_\mathbb C]\), by
[Borel–Serre, §7, p. 113](https://www.numdam.org/article/BSMF_1958__86__97_0.pdf)
applied componentwise to this proper map of smooth quasi-projective
varieties. All lower components vanish by dimension. Chern classes
from the total space specialize as in L1. Thus on \(G\) we can compute
the required class from this same resolution pulled back to \(G\)
in the derived sense. This argument only needs rational coefficients
and makes no assumption that the special-fibre incidence has the
expected dimension.

### The actual incidence scheme

First omit the marking. At a geometric point of \(G\), take a map
\(f:L\to B\) of degree \(d\). At least one projection of \(hf\) is
an isogeny to \(E\). Thus \(L\) is supersingular and isomorphic to
\(E\). Indeed a nonzero geometric two-torsion point would give
arbitrarily large two-power orders mapping into the trivial geometric
two-primary group of \(E\). In a Weierstrass equation the absence of
such a point forces \(a_1=0\) by the negation formula, hence \(j=0\)
in characteristic two, which determines the geometric isomorphism class.

Choose \(L=E\) and write \(w=hf\). Its degree for \(\mu^{(2)}\) is
\(2d\). Every column into \(A^{(2)}\) has even polarization degree
because the polarization kills the Frobenius kernel. If
\(\partial w=0\), factoring \(w\) through \(F_E\) would make this
degree divisible by four. Thus some projection \(w_i\) is an
odd-degree isogeny.

This argument also controls the moving source. Over any local Artin
\(k\)-algebra deforming the point, the same projection is an isogeny
of odd degree to the constant curve (its differential is invertible,
and the proper étale map is finite étale). Its dual has kernel a
subgroup of constant odd torsion on \(E\), uniquely lifted from the
closed point. Taking the quotient fixes the source with the chosen
identification, and then \(w\) is constant by rigidity. In particular
the source contributes no infinitesimal parameters.

Let \(v\) be the unique constant column with \(v^{(2)}=w\), using
the perfect ground field. Its degree for \(\mu\) is \(2d\). We have
\[
                        fF_E=qv .                               \tag{5}
\]
Indeed after composition with \(h\) both sides are \(wF_E\), and
a homomorphism from an elliptic scheme into the finite \(\ker h\)
vanishes, since global functions on the source come from the base.
Conversely \(qv\) factors uniquely as in (5) if and only if
\(v(E[F])\subset H_S\). The resulting \(f\) has degree \(d\) and
satisfies \(hf=w\) by cancellation. These assertions hold over the
Artin bases just considered. The condition is precisely
\[
                         \partial v\in S ,
\]
using the linear description of maps on products of \(\alpha_2\)
in L1. Testing only whether \(\partial w\) lies in the Frobenius
twist of \(S\) would miss the scheme structure.

For a fixed label \(v\), this is the smooth Grassmannian
\(G_v=\mathrm{LG}(m-1,2m-2)\) inside \(G\) cut out by pairing the
nonzero \(\partial v\) with \(S\). Its normal bundle is
\(S^\vee|_{G_v}\), as in L1. Precomposition on \(v\) by
\(\operatorname{Aut}(E)\) induces precomposition on \(f\) by the
twisted automorphism. The action on labels is free by finiteness
of the kernel of any nonzero projection. Its order is 24. Indeed
the changes \(x\mapsto u^2x+r,\ y\mapsto u^3 y+s x+t\) preserving
the equation have \(u^3=1,\ s^2=u^4 r,\ s=u^2 r^2,\
t^2+t=r^3\), giving three, four and two choices of \(u,r,t\).

There is one copy of \(G_v\) per orbit before marking. On it \(B[d]\)
is constant via \(q\), and the map on \(d\)-torsion is constant by
(5), since \(F_E\) is invertible there. Hence the markings give
\(e(f)\) disjoint copies. More explicitly, choose one \(v\) per
orbit, use (5) to map these marked copies to \(W_k\times_{Y_k}G\),
and apply the calculation on geometric points and Artin rings. This
map is finite (the sources are closed over \(G\) and the target
separated over \(G\)), bijective on geometric points and an
isomorphism on completed local rings. Thus it is an isomorphism.
Finiteness of the list of columns also follows from the count below.

### Excess on each branch

The injection \(N_{G_v/G}\to N_t|_{G_v}\) follows dually from the
surjection of conormals for this Cartesian intersection, working
étale locally on the unramified map. Let \(Q\) be the quotient, of
rank \(m-1\). On this copy the elliptic source is constant and its
Lie line is a trivial subbundle via \(df\) by (3). Equations (1) and
(4) give
\[
         c(Q)=\frac{c(\operatorname{Lie} B)}{c(S^\vee)}
              =c(\operatorname{Fr}_G^*S)|_{G_v}.
\]
The contribution to the pulled-back Chern character in codimension
\(g-1\) is the pushforward of \(c_{m-1}(Q)\). To see the excess
formula directly, the homology sheaves of the pulled-back resolution
are the pushes of \(\bigwedge^i Q^\vee\) in Tor degree \(i\).
Locally split the finite unramified branches over a strict henselization
into closed immersions (each local factor is generated by \(1\) as
a module by Nakayama). The smooth source and target give regular
equations. After pullback, select \(m\) of them generating the smooth
incidence ideal and subtract their multiples from the rest. The
Koszul complex gives precisely the exterior algebra on the kernel of
the conormal map, canonically in degree one and hence in every degree.
This description glues. Apply the same §7 Riemann–Roch formula to
\(G_v\hookrightarrow G\). The alternating exterior sum has character
\(\prod(1-\exp(-x_i))\) for the roots of \(Q\), with lowest term
\(c_{m-1}(Q)\), so no positive Todd degree enters.

Consequently each branch gives
\[
 \int_{G_v} c_{m-1}(Q)\prod_{i=1}^{m-2}s_i
       =(-2)^{m-1}\int_{G_v}\prod_{i=1}^{m-1}s_i=(-2)^{m-1}.
\]
Here \(S|_{G_v}\) has a constant line and the smaller universal
bundle as quotient. This includes \(m=1\), where \(G_v\) is a point.
The markings cancel their weights and the orbit factor is \(1/24\).
This proves (2).

## A difference that kills Hodge polynomials

Take \(m=3\). Use \(C_0,C_H\) given respectively by
\[
  D_0=1_3,\qquad
  D_H=\begin{pmatrix}1&1&1\\1&\omega&\omega^2\\
                      1&\omega^2&\omega\end{pmatrix}.
\]
Both are unitary over \(\mathbb F_4\). The weight enumerators, with
\(X\) for a zero coordinate and \(Y\) for a nonzero coordinate, are
\[
 W_0=(X^2+3Y^2)^3,\qquad
 W_H=X^6+45X^2Y^4+18Y^6 .
\]
Indeed all weights are even by isotropy, and a word of weight two
is impossible for \(C_H\) since any input of weight one has output
of weight three. Each coordinate is nonzero 48 times among the 64
words, giving the two multiplicities by total weight.

Let \(A_0\) count endomorphisms of residue zero, and \(B_1\) those of
one specified nonzero residue, with a formal variable \(z\) recording
half the norm. These series are
\[
 A_0=1+24\sum_{n\ge1}\sigma_1(n_{\rm odd})z^n,\qquad
 B_1=8\sum_{n\ {\rm odd}>0}\sigma_1(n)z^{n/2},                 \tag{6}
\]
where \(n_{\rm odd}\) is the odd part. To count endomorphisms of
odd norm \(n\), the kernel is a subgroup of order \(n\) in
\((\mathbb Z/n)^2\), and every such subgroup works. The quotient is
again supersingular and isomorphic to \(E\). Index-\(n\) sublattices
of \(\mathbb Z^2\) give exactly these subgroups, with \(\sum_{a\mid n}a\)
choices by triangular normal form. Each quotient has 24 identifications
with \(E\), distributed equally over the three nonzero residues.
For even norm, division by \(F\) halves the norm bijectively and can
be repeated until odd. This proves (6).

**Theorem S2 (A normalized difference).**
On genus-six classes put \(\mathcal T=(I_{C_0}-I_{C_H})/96\).
It annihilates all Hodge polynomials in codimension five,
\(\mathcal T(Z_1)=1\), and for every positive odd \(d\)
\[
 \mathcal T(Z_d)=\frac{r_{C_0}(d)-r_{C_H}(d)}{576}
            =[z^d]\,\frac{B_1^2}{64}(A_0^2-B_1^2)^2.            \tag{7}
\]
Indeed the two \(r_C(d)\) are the coefficients of \(W_C(A_0,B_1)\)
by definition. Their difference factors as \(9B_1^2(A_0^2-B_1^2)^2\).
At degree one the common six single-coordinate contributions give
\(6\cdot24=144\), and the nine extra words give \(9\cdot8^2=576\).
Thus the counts are 720 and 144, or 30 and 6 after the free quotient.
Use (1) and (2) to conclude. In particular S2 detects the degree-one
defect without an input from complex cusp forms or Torelli.

For prime \(p\) the imprimitive maps are precisely degree-\(p\) source
isogenies followed by degree-one inclusions. Each degree-one branch
has \(p+1\) such maps, by the lines of the \(p\)-torsion of its source
and duality. Equivalently, on the labels they are obtained by
precomposing \(v\) with endomorphisms of norm \(p\), up to the
source isomorphisms in (5). Thus the normalized primitive intersection
is the right side of (7) minus \(p+1\). Nonnegativity on the two
families separately does not imply a sign on their difference.

## Divisibility without genus-six modularity

Write \(R_j=\sum_{n\ge1}\sigma_j(n)z^n\), \(R=R_3\),
\(G_j=R_j(z^2)\), \(H_j=R_j(z^4)\), \(U_j\) for the odd part of
\(R_j\), and \(G=G_3,H=H_3,U=U_3\) in the rest of the calculation.
Symbols for the Grassmannian and the subgroup are no longer used.
These are formal records of finite counts in each degree.

We need three elementary divisor identities
\[
 A_0^2=1+48R+192G,\qquad B_1^2/64=R-G,\qquad
                         R^2=(R_7-R)/120 .                    \tag{8}
\]
For explicit inputs use [Huard–Ou–Spearman–Williams,
(3.10), (3.17), Theorem 2 and Corollary 1](https://people.math.carleton.ca/~williams/papers/pdf/249.pdf).
Write \(P=R_1\), \(P_2=P(z^2)\). By (6),
\(A_0=1+24(P-2P_2)\). In \(P^2,PP_2\) the degree-\(n\)
coefficients are respectively
\[
 \frac{5\sigma_3(n)+(1-6n)\sigma_1(n)}{12},\qquad
 \frac{2\sigma_3(n)+8\sigma_3(n/2)+(1-3n)\sigma_1(n)
                          +(1-6n)\sigma_1(n/2)}{24}
\]
with zero at nonintegral arguments. Expanding proves the first formula.
Corollary 1 at \(2n\) gives the second, since the linear divisor part
vanishes and
\((5\sigma_3(2n)-21\sigma_3(n)+16\sigma_3(n/2))/24
=\sigma_3(n)-\sigma_3(n/2)\).
The last identity is (3.17). These identities have finite-sum proofs.

**Corollary S3 (Direct dyadic exclusion).**
For any odd prime \(p\) with \(t=v_2(p+1)<9\),
\[
                       v_2(\mathcal T(Z_p))=t .
\]
In particular a Hodge polynomial cannot represent \(Z_p\) at any
such prime. Here the valuation is on the rational integer in (7).
No comparison at \(\ell=2\) is being made.

Indeed (6) alone gives \((A_0^2-B_1^2)^2\equiv1\bmod32\).
Thus \(\mathcal T(Z_p)\equiv1+p^3\bmod32\) by (8), sufficient
if \(t<5\). For the rest put
\[
 W=(R-G)(1-16R+256G)^2 .
\]
This is the count in (7) by (8). Modulo 512 it is
\((R-G)(1-32R+256R^2)\). For the primes still under consideration
we have \(p\equiv7\bmod8\). The coefficient of
\((R-G)R^2\) is then even. Modulo two \(R-G\) is supported on odd
squares by divisor pairing, and \(R^2\) on twice numbers with odd
part a square. Thus their product has exponents \(1+\{0,2,4\}\)
modulo eight. Also \([z^p]UH\) is even since an odd square is one
modulo four. Taking odd parts, denoted by a subscript \({\rm o}\),
and using \(R-U=9G-8H\) gives
\[
 (R^2)_{\rm o}=2U(9G-8H),\qquad
 ((R-G)R)_{\rm o}=\tfrac{17}{18}(R^2)_{\rm o}-\tfrac89 UH.
\]
We obtain the congruence in \(\mathbb Z_{(2)}\)
\[
 \mathcal T(Z_p)\equiv 1+p^3-\tfrac{34}{135}(p^7-p^3)
                                                  \pmod{512}.  \tag{9}
\]
The first term \(1+p^3\) has valuation \(t\), and the correction
has valuation \(t+3\) since \(v_2(p-1)=1\) and \(v_2(p^2+1)=1\).
This proves S3. For example \(1381=2\cdot691-1\) passes the
denominator test and has \(t=1\).

## The residual equality with two summation variables

Define three positive-weight sums over **positive** integers by
\[
 X_n=\sum_{a+2b=n}\sigma_3(a)\sigma_7(b),\qquad
 Y_n=\sum_{a+4b=n}\sigma_7(a)\sigma_3(b),\qquad
 Z'_n=\sum_{a+4b=n}\sigma_3(a)\sigma_7(b).
\]
An empty sum is zero. Put \(J_n=9X_n-8Y_n-128Z'_n\) and
\(L_n=119\sigma_3(n)+16\sigma_7(n)\).

**Proposition S4 (An exact test at variable precision).**
For all positive odd \(n\),
\[
                135\mathcal T(Z_n)= L_n-480J_n .               \tag{10}
\]
In particular a prime with \(t=v_2(p+1)\ge5\) can be a zero only if
\(v_2(J_p)=t-5\). More precisely at any \(k\ge1\) one must have
\[
                     15J_p\equiv L_p/32\pmod{2^k}.             \tag{11}
\]
This test uses only two-variable sums with positive summands and the
indicated subtraction between them. The valuation condition follows
since \(v_2(L_p)=t\) by oddness of the exponents and of 119.

To prove (10), take even parts in the third identity of (8) using
\(R_7-U_7=129G_7-128H_7\) and subtract \((9G-8H)^2\). This gives
\[
 U^2=G-H+48G^2+144GH-192H^2.
\]
Expansion then yields
\[
\begin{aligned}
 W_{\rm o}
  &=U\big((1+112G+128H)^2-256(G-H)(1+112G+128H)+256U^2\big)\\
  &=U(1+224G+256H-3840G^2+61440GH)\\
  &=U+256U(G+H)-32UG_7+61440UGH .
\end{aligned}
\]
Eliminate \(UG\) via
\(UG=(U_7-U)/2160+8UH/9\), also in \(UGH\), and replace
\(H^2=(H_7-H)/120\). The \(UH\) terms cancel, leaving
\[
  135W_{\rm o}=119U+16U_7-4320UG_7+3840U_7H+61440UH_7 .
\]
This proves (10). For \(n=3\) only \(X_3=1\) contributes to the
three sums, giving \((38340-4320)/135=252\).

### Cancellation beyond both congruences

**Proposition S5 (A finite check).**
Take \(p=22642687=2^{15}\cdot691-1\), a prime by trial division.
The denominator test and (9) both give zero residues. The exact
[checker](check_lehmer_shells.cpp) gives, modulo \(65536\),
\[
      (X_p,Y_p,Z'_p,J_p)\equiv(2048,45440,14976,31744).
\]
Thus \(v_2(J_p)=10=t-5\), exactly the valuation required for a
zero. Even (11) at \(k=11\) holds. At \(k=12\) it fails, since
\(L_p-480J_p\equiv983040\bmod 2^{21}\).
Hence \(v_2(\mathcal T(Z_p))=16\). This example rules out the
strategy of always separating the two valuations in (10).

Run from the repository root with GCC or Clang and signed 128-bit
integer support.

~~~sh
mkdir -p .scratch
g++ -std=c++17 -O3 -Wall -Wextra -pedantic research/arithmetic/check_lehmer_shells.cpp -o .scratch/check_lehmer_shells
.scratch/check_lehmer_shells
~~~

The checker sums over all multiples of every divisor below \(p\)
and then over every admissible \(b\), using unsigned arithmetic.
The low 16 bits of each sum suffice after multiplication by 480.
All sieve indices and loop increments are below \(2p\).
It also exhausts the two codes and compares the original count (7)
against (10) at all odd degrees through 63. Here signed 128-bit
integers suffice. Since \(\sum_{j\le N}\sigma_1(j)\le N^2\) by
summing multiples, each truncated coordinate series through half-norm
63 has coefficient sum at most \(\max(24\cdot63^2+1,8\cdot126^2)
<128000\). The two code counts are bounded by \(64\cdot128000^6\).
For the binary sums use \(\sigma_j(n)\le63^{j+1}\), at most 63 terms
and total multipliers below \(10^5\). These bounded checks
test arithmetic only. They do not test the specialization or replace
any unrestricted argument.

## Relation to the prime problem

Only now use [L2–L3 and (5)](LEHMER_ELLIPTIC_CYCLES.md#the-exact-cancellation-to-exclude).
They identify \(\mathcal T(Z_n)\) with \(\tau(n)\) by its two
normalizations. In particular this test agrees numerically with
the existential compact-type test on these classes. The construction
takes place on the abelian moduli space. It does not construct
Mayer–Vietoris fillings on compact-type curves.

For perspective, [Bennett et al., §2, (11)](https://personal.math.ubc.ca/~bennett/BeGhPaSi-MathAnn-2022.pdf)
record the stronger classical Swinnerton-Dyer congruences. For
\(p\equiv7\bmod8\) one has
\(\tau(p)\equiv705(1+p^{11})\bmod 2^{14}\). This sharpens the
remaining progression to \(-1\bmod(2^{14}\cdot691)\) using a cusp
coefficient input. The geometric proof through (11) does not assume
this congruence, and S5 survives even that stronger filter.

**Open question (uniform inequality).**
For primes left by L2 and S3 can one show
\[
 4320X_p\ne119(1+p^3)+16(1+p^7)+3840Y_p+61440Z'_p\,?
\]
This is equivalent to excluding the primitive intersection \(-(p+1)\).
A proof would have to control cancellation, for example by finding a
mismatch in (11) at a precision depending on \(p\). By L3, any fixed
finite collection of congruences testing nonzero residues of (10)
misses a positive-density set of primes. The identity (10) alone
is a reformulation, and S5 is a single instance.

The proofs and replay here are internal. In particular the unramified
model, the Artin-ring argument at two, the excess calculation and the
coefficient normalization need independent review. No priority claim
or new arithmetic range for Lehmer's conjecture is inferred.
