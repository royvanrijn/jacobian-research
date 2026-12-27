# A uniform open image theorem for rank-one K3 surfaces

Let \(K\) be a number field of degree at most \(D\) and \(X/K\) a
projective K3 surface with geometric Picard rank one and
\(\operatorname{End}_{\rm Hdg}(T_{\mathbb Q})=\mathbb Q\). Use
\(H=H^2(X(\mathbb C),\mathbb Z(1))\), \(b=-\cup\), \(q(x)=b(x,x)/2\),
and \(T=v^\perp\) for the primitive ample generator \(v\). This generator
is Galois fixed. Write \(T_p=T\otimes\mathbb Z_p\) with the étale action,
\(K_p=\operatorname{SO}(T_p)\) for the integral stabilizer inside
\(\operatorname{SO}(T_{\mathbb Q_p})\) and \(K_p(j)\) for its kernel
modulo \(p^j\). Denote the joint image on the \(T_p\) by \(\Gamma_X\).
The Tate twist makes the actions orthogonal.

**Theorem (Uniform residual and adelic image).**

There are constants
\(C_{\rm im}(D),I(D)\), independent of \(X\) and its polarization, such that

\[
 \begin{split}
 \bar\rho_{X,\ell}(G_K)&\supseteq\Omega(T/\ell T)
                         &&(\ell>C_{\rm im}(D)),\\
 \left[\prod_p K_p:\Gamma_X\cap\prod_p K_p\right]&\le I(D).
 \end{split}                                                     \tag{1}
\]

Here \(T/\ell T\) is nondegenerate in the stated range and \(\Omega\)
is the commutator subgroup of the finite special orthogonal group.
In fact the closed commutator of \(\Gamma_X\) contains
\[
 \prod_{p\le C_{\rm im}(D)} K_p(j_p(D))\ \times\
 \prod_{\ell>C_{\rm im}(D)} K_\ell^+,\qquad
 K_\ell^+=\operatorname{red}_\ell^{-1}\Omega(T/\ell T)\subset K_\ell .
                                                                    \tag{2}
\]
The exponents for the finitely many small primes are uniform existence
bounds. The large-prime threshold has polynomial growth in \(D\) with
the endomorphism input below. No numerical adelic bound is supplied.

[Cadoret–Moonen, Theorem B](https://arxiv.org/pdf/1508.06426#page=2)
gives adelic openness for an individual K3 after the field adjustment
in their introduction. [Goel, Theorem 1.1](https://hexagonmath.org/pdf/2612.09259v1#page=3)
treats a fixed finite collection with indices uniform in the prime.
Here both the field and the surface vary. We adapt the torsion,
compactness and product arguments of [Goel on abelian surfaces,
Theorem B, §§6.1–6.4](https://hexagonmath.org/pdf/2612.04096v3#page=14).
In this representation the classification of connected subgroups
already excludes every proper possibility. This works also for the
characteristic-zero group obtained as a limit at a fixed prime.

## The spin module and two torsion tests

Use the [integral spin factors](UNIFORM_K3_BRAUER.md#integral-spin-factors-over-a-bounded-extension)
over \(F/K\) of degree at most \(c=4\cdot3^{484}\). Put \(A=A_+\),
\(S=H^1(A(\mathbb C),\mathbb Z)\), of rank 1024. The action over \(F\)
on \(S\) at each prime comes from \(\operatorname{GSpin}(T_{\mathbb Q_p})\),
with vector action on \(T_p\) and Clifford norm the cyclotomic character
or its inverse, by the [similitude calculation](K3_FREY_MAZUR.md#from-an-isometry-to-an-integral-lift).
In particular its vector image lies in \(K_p\). We use the same field
at all primes.

The rational map \(C^+(T_{\mathbb Q})\to\operatorname{End}(S_{\mathbb Q})\)
is an isomorphism. The even algebra in odd dimension 21 is central simple
of dimension \(2^{20}\), and the action on the parity summand is unital.
The same proof works modulo every odd prime away from \(d=-b(v,v)\),
using the integral Clifford action and the orthogonal splitting there.
Over an algebraic closure this is the spin module of type \(B_{10}\).
The isomorphism is Hodge for the natural action on the Clifford algebra
by functoriality on vector generators.

By [Zarhin's theorem as stated in Huybrechts, Chapter 3, Theorem 3.9](https://www.math.uni-bonn.de/people/huybrech/K3Global.pdf#page=55)
the Hodge group of \(T_{\mathbb Q}\) is \(\operatorname{SO}(T_{\mathbb Q})\).
Indeed the untwisted structure is polarized and irreducible. A summand
missing the period line would consist of rational Picard classes, and
the Hodge endomorphism field is \(\mathbb Q\). The twist leaves the
Hodge circle unchanged. The only invariants in the even Clifford algebra
are scalars. In an orthogonal basis over an algebraic closure the even
sign changes distinguish every nonempty even monomial from 1, since
the full set has odd size. Thus \(\operatorname{End}_{\bar F}A=\mathbb Z\)
by the faithful Hodge realization and integrality on the lattice.

For a degree bound \(e\) put
\[
 a=\operatorname{ack}(6,1033),\qquad
 R(e)=\left\lfloor\sqrt{2^{2048}(ae)^a}\right\rfloor .
\]
We use the ground-field dimension-1024 [uniform endomorphism discriminant
input](UNIFORM_K3_BRAUER.md#the-import-and-the-existing-implication),
with the [trace comparison and graph estimate](UNIFORM_K3_BRAUER.md#one-determinant-for-the-projection-and-the-graph).
In particular \(d\le512 R(cD)\) by the rank-one Picard estimate.
Any uniform bound in place of \((ae)^a\) suffices for existence.

**Lemma (Two torsion tests).**

Over any extension \(L/F\) with
\([L:\mathbb Q]\le e\), either of the following at \(p^m\), \(m\ge1\),
implies \(p^m\le R(e)\).

- A \(G_L\)-stable nonzero proper free direct summand of \(A[p^m]\).
- A \(G_L\)-equivariant endomorphism of \(A[p^m]\) nonscalar modulo \(p\).

For the first test let \(\alpha:A\to B\) be the quotient by the summand.
There is \(\beta:B\to A\) with \(\beta\alpha=[p^m]\). Both Hom lattices
over \(L\) have rank one since \(\operatorname{End}_{\bar F}A=\mathbb Z\).
The maps generate them. Any prime dividing either map must divide
\(p^m\). Divisibility of \(\alpha\) by \(p\) would put all of \(A[p]\)
in the summand, impossible by reduction in a basis adapted to the
summand. Divisibility of \(\beta\) would force \([p^{m-1}]\) to kill
the summand, which contains a point of order \(p^m\). Thus the mixed
trace determinant is \(1024p^m\), whose square divides \(\Delta(A\times B)\)
by the opposite-block pairing. This proves the bound. For the second
test the obstruction modulo scalar maps has exact order \(p^m\)
by primitivity modulo \(p\). Its square divides the trace discriminant
of the graph quotient of \(A^2\), giving the same bound. Both tests
apply equally on \(S/p^m\) by duality, using annihilators for summands.
\(\square\)

In particular for \(p>R(e)\), \(S/p\) is irreducible with scalar
commutant over \(L\), hence absolutely irreducible. Indeed the image
algebra of an irreducible representation with scalar commutant is the
full matrix algebra by the finite-dimensional density theorem. The
same reasoning will be used over \(\mathbb Q_p\). For qualitative
semisimplicity and the residual commutant compare
[Orr–Skorobogatov–Zarhin, Theorem 4.1(b,c)](sources/orr-skorobogatov-zarhin-1809.01440v3.pdf#page=15).

## Connected subgroups and the finite image

**Lemma (Connected spin obstruction).**

Over an algebraically closed
field of characteristic zero or odd characteristic, no proper closed
connected subgroup of \(\operatorname{Spin}_{21}\) acts irreducibly on
the spin module.

Apply the corrected connected classification in
[Burness–Testerman v2, Theorem 4.1 and Table 3, pp. 26–28](https://arxiv.org/pdf/1803.01174#page=11).
The ambient group is simply connected simple. Its spin module is the
irreducible module of fundamental highest weight \(\lambda_{10}\)
(the weights are the half sums of the ten signed orthogonal coordinates,
each once in the exterior model). It is restricted in positive
characteristic and tensor indecomposable, since highest weights add
and a fundamental weight cannot split into two nonzero dominant weights.
It is distinct from the natural module and its dual. Its image has
type \(B_{10}\) and the central involution acts by \(-1\).
Reading the **ambient** type in the table, the III rows have \(B_3\),
the B-type S rows have \(B_3,B_6,B_{12}\) in characteristic 3, and
the variable \(B_m\) row MR5 requires characteristic 2. There is no
applicable row. This is the classification input, including in
characteristic zero. \(\square\)

Connectedness matters even with both modules. For example, take the
inverse image of the special orthogonal stabilizer of an **unordered**
orthogonal decomposition \(7+7+7\) over the algebraic closure. It is
proper, disconnected and positive dimensional. In an orthonormal basis
the even sign changes have distinct coordinate characters, and signed
permutations preserving the block system and of determinant one are
transitive on the coordinates. This gives irreducibility on vectors.
Lifts of the even sign changes include, up to scalar, all even Clifford
monomials, which span the full spin matrix algebra. Thus spin too is
irreducible. The inverse image of the finite signed permutation subgroup
alone gives a finite example.

Fix once for all a split simply connected group of type \(B_{10}\)
with a faithful rational representation and an integral model away
from finitely many primes. By [Finis–Lapid v4, Proposition 3.3](https://arxiv.org/pdf/1308.3604#page=21)
there are absolute integers \(b_0,J\) such that at \(\ell>b_0\) each
proper subgroup of its finite group of points has a subgroup of index
at most \(J\) contained in a proper connected algebraic subgroup
defined over \(\mathbb F_\ell\). This packages
Nori's theorem, the normalizer argument and the prime-to-\(\ell\)
Jordan step in their §3.2. Enlarge \(b_0\) to exceed 23 and cover
their (2.1) and Lemma 5.13(1,4) for this same split group. We may take
\[
 C_{\rm im}(D)=\max\{b_0,512R(cD),R(2JcD)\}.                      \tag{3}
\]
For \(\ell\) above (3), the local unimodular rank-21 lattice is split
up to a unit scaling. Indeed the residual form splits off ten hyperbolic
planes over the finite field, and the splitting lifts by lifting
primitive isotropic vectors with a unit pairing by Hensel and adjusting
their partners. The remaining line has unit norm. Unit scaling leaves
the orthogonal group and its simply connected cover unchanged. Thus
one fixed split model suffices. The reduced spin action lies in
\(\operatorname{GSpin}(T/\ell)\) by the integral spin level and the
nondegenerate orthogonal splitting.

Write \(V=T/\ell T\) and \(\pi\) for the Spin cover of \(\operatorname{SO}(V)\).
Its image on finite points is the kernel of the spinor norm, of index
two. Indeed by Cartan–Dieudonné a special isometry lifts to an even
Clifford product, unique up to scalars as a GSpin lift. Its norm
modulo squares is the obstruction to rescaling into Spin, and a
hyperbolic plane represents both unit square classes. By Finis–Lapid
Lemma 5.13(4) every proper normal subgroup of the finite spin group is
central and the center is the covering kernel. Thus its image is
nonabelian simple (already the hyperbolic planes give a copy of
\(\operatorname{SL}_{10}\) acting on two dual spaces, with trivial
spinor norm by generation by elementary matrices of odd prime order).
It follows that the image is perfect and equals \(\Omega(V)\).

Let \(B\subset\operatorname{SO}(V)(\mathbb F_\ell)\) be the vector
image over \(F\). Use the full inverse image
\[
       P=\pi^{-1}(B\cap\Omega(V))\subset\operatorname{Spin}(V)(\mathbb F_\ell).
\]
If proper, take \(P'\subset P\) of index at most \(J\) inside a proper
connected algebraic subgroup as above. Pulling \(\pi(P')\) back in
\(G_F\) costs index at most \(2J\). On this subgroup every actual
GSpin matrix is a scalar times a member of \(P'\), since their vector
actions agree. By the connected spin obstruction there is a proper
nonzero invariant spin subspace over \(\overline{\mathbb F}_\ell\).
This contradicts absolute irreducibility over the resulting field of
degree at most \(2JcD\). Therefore \(P\) is full and \(B\supseteq\Omega(V)\).
This proves the residual assertion, without assuming that the given
Galois representation lifts to Spin over the ground field.

## Integral images

Write \(\Gamma\subset\prod_p K_p\) for the image over \(F\) and
\(\Delta\) for its closed commutator, with local projections \(\Delta_p\).
For \(\ell>C_{\rm im}(D)\) we have
\[
                            \Delta_\ell=K_\ell^+ .                 \tag{4}
\]
Indeed the residual commutator is \(\Omega\), by perfectness and the
abelian spinor quotient. The image of integral Spin equals \(K_\ell^+\).
To see this, lift a residual Spin point by smoothness. The remaining
special isometry reduces to 1 and lifts near 1 through the étale double
cover over \(\mathbb Z_\ell\) by Hensel. The inverse image of
\(\Delta_\ell\) in integral Spin now surjects on residual Spin since
it includes the central signs. By [Finis–Lapid (2.1), p. 11](https://arxiv.org/pdf/1308.3604#page=11)
it is the whole group. Their statement for proper open subgroups
applies since every proper closed subgroup of a profinite group is
contained in a proper open subgroup. This proves (4). The same proof
applied to the closed commutator of \(K_\ell^+\) shows it is topologically
perfect. Its only possible nontrivial finite simple quotient is
\(\Omega(V)\), since the congruence kernel is pro-\(\ell\).

**Lemma (Uniform depth at a fixed prime).**

For fixed \(p,D\) there is
\(h(p,D)\ge2\) such that \(\Delta_p\supset K_p(h(p,D))\) for all these
surfaces, including at 2 and primes dividing \(d\).

Suppose otherwise and take a sequence failing containment at depths
tending to infinity. We first put the spin and vector actions in fixed
coordinates. Mark the full Betti lattices by the K3 lattice. Pass to a
subsequence with \(d\) fixed by its bound and \(v_i\to v_*\) in the
marked \(p\)-adic lattice by compactness. All have square \(-d\),
including the primitive limit. The product of reflections
\(s_{v_*}s_{v_i+v_*}\) takes \(v_i\) to \(v_*\) and tends to 1, so it
and its inverse are integral for large \(i\), even at a bad prime.
It identifies the orthogonal complements as lattices. It also transports
the spin lattices. Indeed the full Clifford algebras are integral matrix
algebras, and an isomorphism of them is implemented by a lattice
isomorphism by transporting matrix units. The even algebra is the
product of the two parity endomorphism rings, so after a subsequence
the chosen summands all transport to the same parity. Conjugation
transports left multiplication and the spin cover of the vector action.
Thus we may use one fixed \(T_p\), spin lattice and rational GSpin
representation throughout.

Pass diagonally to a subsequence with the **joint** spin and vector
images over the corresponding fields \(F_i\) eventually constant modulo
each \(p^m\). Let \(H_\infty\) be the inverse limit of these finite
images. The transition maps are surjective by eventual agreement, so
its reductions are precisely the stabilized images. It lies in the same
rational graph of GSpin and its vector representation, a closed group
in the two general linear groups. Indeed the even Clifford action
identifies the rational even algebra with the spin matrix algebra and
the action on vectors is conjugation.

Every open subgroup \(U\subset H_\infty\) acts absolutely irreducibly
on the rational spin module. It is the inverse image of a subgroup at
one finite level. Use that subgroup at the same level for the late
terms of the sequence, costing absolute field degree at most
\(e=cD[H_\infty:U]\). The reductions of the resulting subgroups at any prescribed higher level
eventually agree with those of \(U\). A proper nonzero invariant
\(\mathbb Q_p\)-space intersects the lattice in a saturated submodule,
giving stable free direct summands at every level. A nonscalar
commuting map can be made integral and nonscalar modulo \(p\) by
subtracting a scalar and scaling (use the quotient lattice by the
primitive scalar line). Either contradicts the torsion tests at
\(p^m>R(e)\), taking the level sufficiently high. The density argument
after the tests proves the assertion.

Take the identity component \(J_0\) of the geometric Zariski closure of
\(H_\infty\). Its intersection with \(H_\infty\) has finite index and
is closed, hence open. Thus \(J_0\) acts irreducibly on spin over
\(\overline{\mathbb Q}_p\). Pull it back under the central isogeny
\(\mathbb G_m\times\operatorname{Spin}\to\operatorname{GSpin}\).
The identity component of the preimage still maps onto \(J_0\) by
dimension. Its projection to Spin is closed and connected and acts
irreducibly, since the other factor acts by scalars. The characteristic-zero
connected spin obstruction forces this projection to be full. In
particular the limiting vector image is Zariski dense in special
orthogonal.

For clarity we give the passage from density to uniform depth, following
the logarithm argument in [Goel, §6.3](https://hexagonmath.org/pdf/2612.04096v3#page=16).
Let \(C\) be the closed commutator of the limiting vector image and put
\[
 \mathfrak l=\mathfrak{so}(T_{\mathbb Q_p})\cap
                    \operatorname{End}_{\mathbb Z_p}(T_p).
\]
For \(a\ge2\) logarithm and exponential identify \(K_p(a)\) and
\(p^a\mathfrak l\). The series converge and are inverse at this depth.
Taking adjoints over \(\mathbb Q_p\) converts inversion to negation
under logarithm, and the converse exponential has determinant one.
This argument needs no perfect integral pairing. The successive
quotient at depth \(a\) identifies with \(\mathfrak l/p\mathfrak l\)
by subtracting 1 and dividing by \(p^a\), since \(\mathfrak l\) is
saturated.

The rational span of \(\log(C\cap K_p(2))\) is nonzero. Otherwise
\(C\) would be finite, whereas the commutator morphism and density
give the full derived algebraic group in its Zariski closure. This
span is invariant by conjugation under the limiting image, hence under
special orthogonal. It is therefore an ideal of the simple Lie algebra
of type \(B_{10}\), and is the whole Lie algebra. Choose finitely many
such logarithms \(X_j\) whose integral span contains \(p^b\mathfrak l\)
for some \(b\ge2\). For each basis element \(Y\) of \(\mathfrak l\)
write \(p^bY=\sum a_j X_j\) over \(\mathbb Z_p\). With \(m=b+2\),
\[
 \prod_j\exp(p^m a_j X_j)\equiv 1+p^{m+b}Y\pmod{p^{m+b+1}}.
\]
The product lies in \(C\) by continuity of integral powers. Terms of
degree at least two have valuation at least \(2(m+2)-1\), using
\(v_p(n!)\le n-1\). These same directions at depth \(m+b\) occur
in every sufficiently late \(\Delta_p\), since closed commutators
commute with projection to a finite group. Taking \(p\)-th powers
propagates them one level at a time by the binomial formula at depth
at least two. Successive approximation and closedness give all of
\(K_p(m+b)\) in those images, a contradiction. \(\square\)

## Simultaneous containment and index

Set \(\Sigma=\{p:p\le C_{\rm im}(D)\}\). First project \(\Delta\) to
\(\Sigma\) and intersect the projection with \(\prod_{p\in\Sigma} K_p(2)\).
This costs index at most \(B=\prod_{p\in\Sigma}p^{2\cdot21^2}\).
The intersection is the product of its projections, since the groups
are pro-\(p\) for distinct primes. Indeed powers chosen by Chinese
remainders isolate any one coordinate in each finite quotient. Each
projection has index at most \(B\) in \(\Delta_p\) and so contains
all \(B!\)-th powers by the coset action. By logarithms we may use
\(j_p=h(p,D)+v_p(B!)\) in the small-prime projection.

Now add any finite list of larger primes in increasing order. At a
new prime \(\ell\) the only possible common nontrivial finite simple
quotient of the previous projection and \(K_\ell^+\) is \(\Omega(V)\)
by (4). This group has order divisible by \(\ell^{100}\). In a Witt
basis the stabilizer of a maximal isotropic ten-space contains the
upper unitriangular subgroup of its \(\operatorname{GL}_{10}\) Levi
factor of order \(\ell^{45}\). The unipotent radical has order
\(\ell^{55}\). In coordinates with Gram blocks
\(\left(\begin{smallmatrix}0&0&I\\0&1&0\\I&0&0\end{smallmatrix}\right)\)
after scaling, its elements have diagonal blocks \(I,1,I\) and upper
blocks \(x,Z-xx^t/2,-x^t\) in positions \(12,13,23\), with \(x\)
a column and \(Z\) skew. Their semidirect product maps trivially under
the spinor norm.

On the other hand a nonabelian simple quotient of a closed subgroup
of the product at the preceding primes must be a section of some
\(\operatorname{GL}_{21}(\mathbb F_p)\) with \(p<\ell\). The kernel
of simultaneous reduction has only solvable finite quotients, and
filtering the finite image by successive coordinate kernels gives
factors embedded in the individual matrix groups. If \(r\) is the
order of \(p\) modulo \(\ell\), only \(i\) divisible by \(r\) contribute
to the \(\ell\)-valuation of \(\prod_{i=1}^{21}(p^i-1)\). For
\(i=rj\le21<\ell\) the valuation is \(v_\ell(p^r-1)<r\) by the
geometric sum and \(p<\ell\). The total is at most 21, excluding
the proposed section. Goursat's lemma now gives the entire product
with the new factor, since any nontrivial common profinite quotient
has a nontrivial finite simple quotient. All quotients here are continuous.
Passing to the limit proves
(2) already over \(F\).

Finally the remaining large-prime quotients \(K_\ell/K_\ell^+\) are
the spinor square classes. On \(\Gamma\) their simultaneous map is
the cyclotomic character modulo squares by the spin norm comparison.
Its image has index at most \([F:\mathbb Q]\le cD\) in the product,
since the cyclotomic image over \(\mathbb Q\) is
\(\widehat{\mathbb Z}^{\,\times}\) and reduction to these square
classes is surjective. Thus (2) gives, even allowing dependence
between the small images and the square classes,
\[
 [\prod_p K_p:\Gamma]\le
                cD\prod_{p\in\Sigma}p^{21^2j_p}.
\]
This proves (1), since \(\Gamma\subseteq\Gamma_X\cap\prod_p K_p\).
One cannot simply replace all large \(K_\ell^+\) in (2) by \(K_\ell\).
Even for the full image over \(F\), adjoining the quadratic subfield
of \(\mathbb Q(\mu_\ell)\) kills that spinor coordinate at degree cost
at most two, with the surface unchanged.

## Scope of review

The proof uses the dimension-1024 endomorphism input and the integral
spin construction also used for [K3 recognition](K3_FREY_MAZUR.md).
It does not assume a uniform Mumford–Tate theorem. The fixed-prime
argument yields no effective depths. Independent review should check
the integral spin realization and its norm, the two torsion tests,
the ambient types in Table 3, the transport of bad-prime lattices and
the passage from stabilization to the adelic product. This is an
internal written proof. The external endomorphism development was
not replayed and no formal verification, external review or priority
claim is made here.
