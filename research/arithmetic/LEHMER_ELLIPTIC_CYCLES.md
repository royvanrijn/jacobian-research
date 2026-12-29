# An integral test for elliptic cycles and the genus-six boundary

Let \(Z_d\) count all homomorphisms from elliptic curves with pulled-back
polarization of degree \(d>0\), with the pushforward convention of the
[even-genus period theorem](EVEN_GENUS_ELLIPTIC_PERIODS.md). Work in ordinary
rational cohomology on the complex stack \(\mathcal A_g\) unless otherwise
specified. Write \(\sigma_k(d)=\sum_{a\mid d}a^k\).

**Geometric conclusion.** In genus six \(Z_d\) is non-tautological whenever
\(691\nmid\sigma_{11}(d)\). For primes this excludes every residue except
\(-1\bmod 691\) from a possible zero of Ramanujan's \(\tau\). The arithmetic
exclusion is classical. The argument below tests the integrality of a
hypothetical tautological class without evaluating any cusp coefficient.
It also explains exactly when that integrality test stops. Lehmer's
conjecture remains open here.

The second result concerns degeneration. The degree-one defect vanishes
on the **union** of the separating divisors, even though restrictions to
individual divisors need not in general determine a class on the union.
We identify the entire two-dimensional space of degree-ten tautological
classes on compact type invisible on that union, and locate a test in
the homology of a punctured neighborhood.

## An odd-prime divisibility test

**Theorem L1 (Hodge class on full level three).**
Let \(g=2m\ge2\), and let \(Y\) be the fine moduli scheme of principally
polarized abelian \(g\)-folds with full level three (a basis of the
three-torsion). For every odd prime \(\ell\) there is a homomorphism
\[
 I_\ell:H^{2g-2}(Y(\mathbb C),\mathbb Z)/{\rm tors}
              \longrightarrow \mathbb Z_\ell,\qquad
 I_\ell(\lambda_{g-1})=(-1)^{m-1}2^{m-1}.                         \tag{1}
\]
In particular no odd prime divides this Hodge class modulo torsion.
The proof uses the same family in characteristic two for all odd \(\ell\).

### The polarized quotient

Over \(k=\overline{\mathbb F}_2\) take \(E:y^2+y=x^3\) and its
Frobenius over the field of two elements \(F\), identifying the twist via the prime-field model.
There are three points over \(\mathbb F_2\), so the trace is zero,
\(F^2=[-2]\) and the dual \(V=-F\). Thus \(E\) is supersingular and
\(\ker F=\alpha_2\) (the connected order-two group with connected dual).
On \(E^2\) pull the product principal polarization back by
\(u(x,y)=(x,x+Fy)\). Its symmetric homomorphism in product coordinates is
\[
 M=u^\vee u=\begin{pmatrix}2&F\\V&2\end{pmatrix}.
\]
It kills \((\ker F)^2\), and this is its full kernel since
\(\deg u=2\). Use \(m\) orthogonal copies on \(A=E^{2m}\) to get a
polarization \(\mu\) with kernel \(A[F]\).

The perfect Cartier pairing on this kernel gives an ordinary
**alternating** form on \(k^{2m}\). Here the distinction between
skew symmetry and zero diagonal matters. Indeed \(\alpha_2\) identifies
with its dual via \(1+xy\), and the pairing on a product is the product
of the coordinate pairings \(1+b_{ij}x_i y_j\). Maps between these
height-one vector groups are matrices on their Lie algebras. Transposing
the pairing transposes the matrix, and inversion leaves it unchanged.
Both coordinate axes in each block are isotropic. For the second,
\(u\) factors through \(1\times F\). For the first use
\[
 M=\operatorname{diag}(V,1)
    \begin{pmatrix}1&-1\\-1&2\end{pmatrix}\operatorname{diag}(F,1).
\]
The middle matrix is a unimodular change of the product polarization.
In both cases use the necessity in [Polarizations and Weil pairings,
Proposition 11.25](https://www.math.ru.nl/~bmoonen/BookAV/PolWp.pdf).
Thus every diagonal entry is zero. Perfection gives nondegeneracy.

Let \(G=\mathrm{LG}(m,2m)_k\) be its Lagrangian Grassmannian,
\(S\subset\mathcal O_G^{2m}\) the universal subbundle, and
\(H\subset A[F]_G\) the corresponding Frobenius kernel of the vector
group of \(S\). It is finite flat of rank \(2^m\) and isotropic, as can
be checked on local frames by restricting the matrix. The quotient
\(q:A_G\to B=A_G/H\) carries a principal polarization \(\nu\) with
\(q^\vee\nu q=\mu\). For clarity about families, first factor
\(\mu=wq\). On \(A[F]\), \(w^\vee\) takes values in
\(\ker q^\vee=H^D\), by \(q^\vee w^\vee=\mu\). There it is the Cartier
pairing restricted in one slot to \(H\), up to sign, by functoriality
of isogeny duality (equivalently apply Proposition 11.25 on each
geometric fibre to see that \(w^\vee|_H=0\)). Fibrewise zero suffices
for this last equality since \(H\) is finite locally free and \(G\)
reduced. Thus \(w^\vee\) factors through \(q\), giving the asserted
descent. Symmetry and positivity hold on each fibre by uniqueness and
the same proposition. The degree is \(2^{2m}/(2^m)^2=1\).
The three-torsion is identified by \(q\) with a constant group, so a
choice of basis gives \(b:G\to Y_k\).

### A unit intersection

Put \(s_i=c_i(S^\vee)\), \(s_0=1\). There is an exact sequence
\[
 0\longrightarrow S\longrightarrow \mathcal O_G^{2m}
   \xrightarrow{dq}\operatorname{Lie}(B/G)
   \longrightarrow \operatorname{Fr}_G^* S\longrightarrow 0 .
\]
This is the height-one construction of [Rössler–Schröer, §1,
Proposition 1.1 and Theorem 1.2](https://people.maths.ox.ac.uk/rossler/mypage/pdf-files/MoretBaillyFamilies.pdf).
Indeed \(A\) has zero restricted square and the map \(B\to A^{(2)}_G\)
factoring Frobenius has kernel \(A[F]_G/H\). Its differential has
kernel \(\mathcal O^{2m}/S\) and image inside the Frobenius twist of
\(S\), by composing with \(q^{(2)}\). Equality follows by ranks on
every fibre. Since \(\mathcal O^{2m}/S=S^\vee\), dualizing gives
\[
 c(b^*\mathbb E)=\Big(\sum_i(-1)^i s_i\Big)\Big(\sum_i 2^i s_i\Big),
 \qquad b^*\lambda_{2m-1}=(-1)^{m-1}2^{m-1}s_{m-1}s_m .
\]
The sign and the factor of two come from the two complementary
indices \((m-1,m)\) and \((m,m-1)\). For \(m=1\) this reads \(b^*\lambda_1=s_1\).
Also \(\int_G s_1\cdots s_m=1\). A fixed nonzero vector defines a
section of \(S^\vee\) by symplectic pairing. Its zero scheme consists
of Lagrangians containing that vector and is the smaller Lagrangian
Grassmannian in the orthogonal quotient. It is smooth of codimension
\(m\), and \(S\) restricts to an extension of the smaller bundle by
a trivial line. This proves the integral inductively. Thus pairing
with \(\prod_{1\le i\le m-2}s_i\) gives the right side of (1). In
genus six this is just \(\int_G s_1 b^*\lambda_5=4\).

### Why an intersection in characteristic two tests an integral class

Use the strict henselization of \(\mathbb Z_{(2)}\) with residue field
\(k\), and embed an algebraic closure of its fraction field in \(\mathbb C\).
The scheme \(Y\) is smooth over this trait by
[Olsson, Theorem 2.1.11 and its proof](https://library.slmath.org/books/Book59/files/65olsson.pdf)
with polarization degree one and level three. Reduce a Betti class
modulo \(\ell^a\), use Artin comparison and
[invariance over separably closed fields](https://stacks.math.columbia.edu/tag/0F0A)
on the generic fibre, with twist \(g-1\) normalized by compatible complex
roots of unity. Use the compatible finite coefficient maps
\[
 H^i(Y_{\bar\eta},\Lambda)\ \longrightarrow\
 H^i(Y_k,i_k^*Rj_*\Lambda)=H^i(Y_k,\Lambda),
 \qquad \Lambda=(\mathbb Z/\ell^a)(g-1).
\]
Here \(j\) is the geometric generic fibre map and \(i_k\) the closed
fibre map. Restrict \(Rj_*\) to the closed fibre. The equality follows
by [smooth base change, Tag 0EYU](https://stacks.math.columbia.edu/tag/0EYU)
for the smooth structural map and the quasi-compact separated geometric
generic point map. On the strictly henselian base the corresponding
closed stalk is the cohomology of a separably closed point. This
construction respects classes from the total space by adjunction,
in particular Chern classes. No properness of \(Y\) or specialization
isomorphism on global cohomology is required.

Pull back by \(b\), multiply by the stated Schubert classes and take
the trace on the smooth proper \(G\). Compatibility in \(a\) gives (1)
and torsion maps to zero. This uses no lifting of \(B\) and no assertion
about flatness of a special-fibre homomorphism locus.

## The denominator and the primitive part

**Corollary L2 (A geometric exclusion).**
For even \(g\ge2\), let \(D_g\) be the odd part of the denominator in
lowest terms of \(c_g=g/(6|B_{2g}|)\). If a finite integral combination
\(\sum n_d Z_d\) is tautological in cohomology, then
\[
                  D_g\mid \sum n_d\sigma_{2g-1}(d).              \tag{2}
\]
Indeed [Iribar López, v2, Theorem 3 and Corollary 4, §3.1 and (9)](https://arxiv.org/pdf/2411.09910)
give its tautological projection as \(c_g\sum n_d\sigma_{2g-1}(d)\)
times \(\lambda_{g-1}\). The primitive multiplier in Theorem 3 is
\(d^{2g-1}\prod_{p\mid d}(1-p^{2-2g})\), and summing over source
isogenies gives the divisor sum. The projection comparison passes
to ordinary cohomology. Indeed the pairing defining it uses a top
Hodge class vanishing on the toroidal boundary by
[CMOP, Theorems 1, 3 and Definition 4](https://arxiv.org/pdf/2401.15768).
On a smooth compactification with normal crossings boundary, vanishing on
the components already gives cohomological vanishing on their union
for this pure class, by the weight filtration on the intersections.
Thus the top class lifts to compact supports and the defining integrals
factor through ordinary cohomology. The pairing on Hodge polynomials
is perfect in the stated complementary degrees.

On \(Y_\mathbb C\) the pulled-back cycles are integral. The source
automorphism of a map fixing its marked target differs from the identity
by a homomorphism into a finite kernel and hence is the identity. The
proper pushforward therefore has integral multiplicities on full level.
Apply (1) to the claimed equality, after clearing denominators and
discarding torsion, for each odd prime in the denominator. This proves
(2) without modularity of the cycle series.

Now take \(g=6\). Write \(c=2730/691\), since \(B_{12}=-691/2730\),
and \(D=Z_1-c\lambda_5\). For any class \(z\) in the rational span of
the positive coefficients define
\[
 L(z)=691 I_{691}(z-\mathsf{taut}(z)),
\]
using pullback to level three and the rational extension of (1). Then
\[
 L(Z_d)\equiv -4\cdot2730\,\sigma_{11}(d)\pmod {691},\qquad
 L(Z_1)\in\mathbb Z_{691}^\times .                             \tag{3}
\]
This test kills tautological classes. Its reduction only needs the integrality of
\(I_{691}(Z_d)\), with no formula for that number. For prime \(p\),
\(1+p^{11}\) vanishes modulo 691 exactly for \(p\equiv-1\), since
\(\gcd(11,690)=1\). This includes the check \(p=691\), where the
divisor sum is a unit. Conversely on the exceptional progression
\(c(1+p^{11})\lambda_5\) is itself an integral polynomial in a Hodge
class. Its denominator alone can give no contradiction.

Let \(P_p\) count embeddings of polarization degree \(p\). The image
of a non-injective map has degree one. There are \(p+1\) index-\(p\)
sublattices of its lattice, so
\[
 Z_p=P_p+(p+1)Z_1,\qquad
 \mathsf{taut}(P_p)=c(p^{11}-p)\lambda_5 .                      \tag{4}
\]
In particular (2) detects \(P_p\) when \(p\ne691\) and
\(p^{10}\not\equiv1\bmod691\). On the exceptional progression both
summands of \(Z_p\) in (4) pass the denominator test.

## The exact cancellation to exclude

By [García–Greer–Iribar López, v1, Theorem A, (2), (5) and §4](https://arxiv.org/pdf/2611.37860)
the full series has constant \(\lambda_5/24\) and weight twelve in
cohomology. Subtract the projected series. The result is cuspidal
with initial coefficient \(D\), so the level-one identity
\(S_{12}=\mathbb Q\Delta\) over the rationals gives
\[
 Z_d=c\sigma_{11}(d)\lambda_5+\tau(d)D,\qquad
 (1-\mathsf{taut})P_p=(\tau(p)-p-1)D .                         \tag{5}
\]
Thus (3) recovers Ramanujan's congruence by division by \(L(Z_1)\).
The proof that \(D\ne0\) in (3) did not use the genus-six Torelli
calculation. Detecting a nonzero primitive part alone would allow
the value \(-(p+1)D\). Likewise any linear test of (5) vanishing on
Hodge polynomials gives a constant multiple of \(\tau(d)\). One must
control that value independently.

For completeness, prime degrees suffice. Multiplicativity and the
prime-power recursion follow from the weight-twelve Hecke formula
in [the period note](EVEN_GENUS_ELLIPTIC_PERIODS.md#unfolding-and-central-periods)
and the one-dimensional cusp space. If \(\tau(p^a)=0\), \(a\ge1\),
the roots \(\alpha,\beta\) of \(X^2-\tau(p)X+p^{11}\) are distinct
since \(4p^{11}\) is not a square, and the recursion gives
\[
  0=\tau(p^a)=\frac{\alpha^{a+1}-\beta^{a+1}}{\alpha-\beta}.
\]
Thus \((\alpha/\beta)^{a+1}=1\).
Then \(\tau(p)^2/p^{11}=2+\alpha/\beta+\beta/\alpha\) is a rational
algebraic integer in \([0,4]\). A positive value must be divisible
by \(p\) by parity of the valuation, leaving only \(p=2,3\), where
\(\tau(2)=-24,\ \tau(3)=252\) give nonintegral ratios. Thus a zero
already occurs at \(p\).

**Proposition L3 (Obstruction to fixed congruence tests).**
For every integer \(M\ge1\), on a set of primes of positive relative
natural density, \(Z_p,P_p\) and their projections all belong to
\(M(\mathbb Z Z_1+\mathbb Z\lambda_5)\) in rational cohomology.
In particular even testing all integral linear functionals on this
lattice modulo finitely many fixed moduli cannot certify nonvanishing
for every prime by finding a nonzero residue.

Put \(n=691M\). There is a positive-density set with
\(p\equiv-1\bmod n,\ \tau(p)\equiv0\bmod n\). Indeed take the
compositum of the cyclotomic field of order \(n\) and the finite
Galois extensions cut out by reduction of the representations of
\(\Delta\) modulo each \(\ell^{v_\ell(n)}\), using stable lattices.
By [Deligne, Exp. 355, §4 and (5.7) with \(k=10\)](https://www.numdam.org/item/SB_1968-1969__11__139_0.pdf)
the two-dimensional representations have trace \(\tau(p)\) and
determinant \(p^{11}\) at unramified arithmetic Frobenius, and determinant
the eleventh cyclotomic power. Complex conjugation has eigenvalues
\(1,-1\) in characteristic zero. Apply Chebotarev to its conjugacy
class in this one finite extension, as in [Serre, §§1, 4.6–4.7](https://www.numdam.org/item/SDPP_1974-1975__16_1_A15_0.pdf).
Taking the compositum imposes the congruences simultaneously. Now
\(p+1,\sigma_{11}(p),\tau(p)\) are all multiples of \(691M\).
Substitution in (4)–(5) proves the claim. This says nothing about
torsion discarded by rationalization, unbounded moduli or exact
signed counts.

## The full decomposable locus

Let \(R\subset\mathcal A_6\) be the reduced locus of decomposable
principally polarized abelian varieties, including all intersections of
the product loci. This section uses ordinary rational cohomology, with
its mixed Hodge structure.

**Proposition L4 (Restriction and relative lifting).**
The map from \(H^{10}(R)\) to the direct sum of \(H^{10}\) of the
three ordered binary products of dimensions \(1+5,2+4,3+3\) is
injective. Moreover \(H^9(R)=\mathbb Q(-7)\). Both \(\lambda_5\)
and \(Z_1\) vanish on \(R\) and each has a unique lift in
\(W_{10}H^{10}(\mathcal A_6,R)\).

Resolve \(R\) by strict chains of nontrivial unordered product
decompositions, ordered from coarser to finer. The space \(R_a\) of
chains of length \(a+1\) is a disjoint union of products of the
\(\mathcal A_i\) for the finest blocks, modulo the finite permutations
preserving the whole chain. Each map to \(R\) is finite by
[Canning–Oprea–Pandharipande (COP), v3, §2.3](https://arxiv.org/pdf/2408.08718).
Over a marked point there is a finest decomposition. One can see
compatibility directly. Two integral orthogonal projections \(e,f\)
defined by polarized splittings act on integral homology and are
self-adjoint for the positive Hodge metric. All eigenvalues of \(efe\)
lie in \([0,1]\), including their conjugates. By taking the product
of the nonzero eigenvalues, an integer, all nonzero ones are one.
Hence on the image of \(e\), \(f\) fixes the corresponding one-space
and kills the zero-space, by equality in the orthogonal projection
norm bounds. Thus \(e,f\) commute. Refining until each block is
indecomposable gives the terminal object (also COP Proposition 16).

The augmented alternating sheaf complex is therefore exact on stalks,
by proper base change and contractibility of the nerve. One may work
at full level and take finite group invariants over \(\mathbb Q\).
The resulting spectral sequence is
\[
 E_1^{a,b}=H^b(R_a)\ \Longrightarrow\ H^{a+b}(R),               \tag{6}
\]
with differential the alternating sum of pullbacks. It respects mixed
Hodge structures by [Deligne, Théorie de Hodge III, (8.1.22) and
§8.2](https://www.numdam.org/item/10.1007/BF02685881.pdf), using
the simplicial scheme with repetitions and normalizing away degeneracies.
Quotients by the finite permutation groups take invariants, with no
orientation sign for a chain of strictly ordered refinements.

Here are the cohomology inputs. For \(\mathcal A_1\) only degree zero
occurs. For \(\mathcal A_2\) only degrees zero and two occur, and for
\(\mathcal A_3\) the degrees are \(0,2,4,6\). In degree six the
weight-six line of \(\lambda_1^3\) has quotient \(\mathbb Q(-6)\),
by [Hain, Theorem 1 and §6.1](https://arxiv.org/pdf/math/0203057).
For \(\mathcal A_4,\mathcal A_5\) all cohomology through degree nine
is tautological by [Ji–Payne, v1, Theorems 1.1–1.2 and §6,
(3)](https://arxiv.org/pdf/2612.28902).

For \(a=1\) there are at least three finest blocks and no odd
cohomology. For \(a=2,3,4\) there are at least four, five, six blocks
respectively and the largest possible cohomology degrees are \(6,2,0\).
Thus all positive columns on total degree ten vanish. Even without
the degree-nine input for \(\mathcal A_4\), the only possible term
in bidegree \((1,9)\) comes from \(4+1+1\). Its two copies of
\(H^9(\mathcal A_4)\) are filled by the diagonal from \(4+1+1\)
and pullback from \(4+2\) on the first factor, which is zero on
\(3+2+1\). Thus the injectivity assertion alone needs only the
cohomology in genera at most three. In column zero
compatibility with the two ends of each arrow determines the class
on every finer product from a binary coarsening. Here one may pull
to ordered blocks since transfer is injective. This proves injectivity.

On total degree nine only \(E_1^{1,8}\) can contribute. Its only
possible higher targets are \((3,7),(4,6)\), both zero. Its \(d_1\)
target is also zero. To compute the cokernel from column zero, only
two finest partitions matter.

* On \(4+1+1\) the arrows from binary partitions have two orbits,
  from \(4+2\) and \(5+1\). Each gives \(H^8(\mathcal A_4)\).
  The finest term maps diagonally and \(H^8(\mathcal A_4)\otimes 1\)
  from \(4+2\) fills the other direction. This last class restricts
  to zero on \(3+2+1\) since \(H^8(\mathcal A_3)=0\).
* On \(3+2+1\) each of the three coarsenings contributes a copy of
  \(V=H^6(\mathcal A_3)\otimes H^2(\mathcal A_2)\). Divide by the
  diagonal from the finest term. The \(3+3\) term fills its copy of
  \(V\) by symmetrizing \(x\otimes\lambda_1\), since \(x\) restricts
  to zero on \(2+1\) and \(\lambda_1\) restricts to the generator
  there. The \(4+2\) and \(5+1\) terms have weight eight in degree
  eight, so in the one remaining copy they can only hit \(W_8V\).
  The class \(\lambda_1^3\otimes\lambda_1\) on \(4+2\) hits this
  line and vanishes on \(4+1+1\).

Consequently \(H^9(R)=V/W_8V=\mathbb Q(-7)\).
On a binary product \(\lambda_5\) vanishes by splitting and top
Hodge vanishing. For \(Z_1\), the elliptic factor lies on just one
side. The excess bundle is the tensor product of its dual Hodge line
with the dual Hodge bundle of the other side. Its Euler class vanishes
by the same top Hodge vanishing, on each labelled branch, including
the equal-dimensional split (COP §2.3, calculation of (14), and §3.3).
Thus injectivity gives vanishing on the union. Both classes have
weight ten. Strictness in the relative exact sequence gives the lifts,
and \(W_{10}H^9(R)=0\) gives uniqueness.

## Which compact-type classes can a degeneration detect?

Write \(X=\mathcal M_6^{\rm ct}\), \(U=\mathcal M_6\), \(B=X\setminus U\),
\(j:X\to\mathcal A_6\) for Torelli, \(\lambda=j^*\lambda_5\)
and \(K=j^*D\). Use \(RH^{2i}\) for the image of the tautological
Chow group of codimension \(i\) in cohomology.

**Theorem L5 (The kernel on the separating boundary).**
\[
 \ker\big(RH^{10}(X)\longrightarrow H^{10}(B)\big)
      =\mathbb Q\lambda\oplus\mathbb Q K .                      \tag{7}
\]
Every class in this plane restricts to zero on \(U\) as well.
The projection of \(j^*Z_d\) to its second summand is \(\tau(d)K\).
In particular the Gorenstein defect cannot be detected even by a
homology class supported on the whole separating boundary.

For the degree-one input use [COP, Theorems 3–5, §§3.3 and
6.2](https://arxiv.org/pdf/2408.08718), [Canning et al., v3,
§6.4 and Theorem 52(iii)](https://arxiv.org/pdf/2601.04353) and
[Canning–Larson–Schmitt, v2, Theorem 7, Proposition 28 and
§6.4](https://arxiv.org/pdf/2607.02249). These give \(K\ne0\) and
the one-dimensional kernel \(\mathbb Q K\) of the \(\lambda_6\)
pairing against \(RH^8(X)\). There is a numerical transposition in
COP v3 Theorem 5 and the end of §6.2. The definition in §1.6 and
the authors' [Delta6 notebook](https://github.com/src2165/abelian/blob/main/Delta6.ipynb)
give \(2730/691\). The two displays print \(2370/691\). The assignment to
Delta6 in blob 71231ebd76943c5a1ee8de0bc917025c2758bbdc checks this
normalization. A rank-one matrix with a known kernel vector as its
second row does not by itself certify a nonzero first row. We import
the nonvanishing theorem, without claiming a replay of that calculation.

The boundary maps into \(R\) because a separating node splits the
Jacobian into two positive-dimensional factors. L4 places both
classes in the kernel. By [Looijenga, Theorem 1.2](https://arxiv.org/pdf/alg-geom/9501010),
\(R^5(U)=0\) and \(\dim R^4(U)\le1\). If \(a\in RH^{10}(X)\)
vanishes on \(B\), it lifts to \(H^{10}(X,B)\).
Hence \(a\cup b=0\) for \(b\in RH^8(X)\) vanishing on \(U\), by the
relative cup product for the excisive pair of subsets \(U,B\) after
replacing \(B\) by a retracting open neighborhood. Such neighborhoods
exist by compatible semialgebraic triangulation on coarse spaces.
The rational cohomology agrees with that of the stacks by finite
stabilizers. Thus the socle functional of \(a\) factors through a
space of dimension at most one. Since the pairing kernel has dimension
one, the left side of (7) has dimension at most two. Finally \(\lambda\)
pairs nontrivially with \(\lambda_4\), since
\[
  \int_{\overline{\mathcal M}_6}\lambda_6\lambda_5\lambda_4
       =\tfrac12\int_{\overline{\mathcal M}_6}\lambda_5^3\ne0
\]
by Mumford's relation and [Faber–Pandharipande, Theorem 4 and
§4.3](https://arxiv.org/pdf/math/9810173). This proves (7).
Equation (5) gives the asserted coordinates. They are tautological
on \(X\) even though \(D\) is non-tautological on \(\mathcal A_6\).

### A test across the boundary

Take a retracting open neighborhood \(N\) of \(B\) and \(V_N=N\cap U\).
Mayer–Vietoris identifies the plane in (7) with a subspace of
\[
 \frac{H^9(V_N)}{\operatorname{im}H^9(U)+\operatorname{im}H^9(N)}
 \quad\text{by the inverse connecting map}.                    \tag{8}
\]
Dually, consider nine-cycles in \(V_N\) bounding both in \(U\) and
in \(N\). Glue the two fillings with opposite orientations to get a
ten-cycle \(T\) on \(X\). Its evaluations on (7) are independent of
the fillings, since the classes vanish on both opens. Every linear
functional on (7) occurs this way over \(\mathbb Q\), by the universal
coefficient theorem and the homology Mayer–Vietoris sequence.
Thus one can normalize by \(\langle\lambda,T\rangle=0\),
\(\langle j^*Z_1,T\rangle=1\). This is an existence argument for
a test, with no assertion of a constructed transverse representative.

**Open question (prime-degree cancellation).**
For primes \(p\equiv-1\bmod691\), can the geometry of the embedded
degree-\(p\) locus rule out
\[
                        \langle j^*P_p,T\rangle=-(p+1) ?        \tag{9}
\]
By (4)–(5) an independent exclusion in (9) would finish the prime
case. A concrete next step is to construct fillings for (8) and
control the primitive intersections on both sides of their common
nine-cycle, including the excess at reducible curves. Counting only
smooth covers or evaluating the same Hecke period gives no such control.
The ordinarity estimate of [Wang–Yi–Zhang, Theorem 1.1](https://arxiv.org/pdf/2612.16169)
concerns a positive proportion of primes. Here even a nonordinary prime
can have a nonzero coefficient, as at two.

### Verification scope

These are internal written arguments. Priority, external review, formal
verification and independent computational replay are unclaimed.
Review should check the alternating form in characteristic two, the
direction of specialization, the descent calculation (6), and the
compact-type input with its coefficient convention. None of the
nonvanishing statements on \(\mathcal A_g\) requires Chow modularity.
