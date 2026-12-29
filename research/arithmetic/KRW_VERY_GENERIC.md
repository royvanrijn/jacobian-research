# Strong eigenforms for very generic reducible local representations

**Theorem KRG1 (Localized strong finiteness).**
Fix \(p\ge11\) prime, \(N\ge1\) prime to \(p\), a \(p\)-adic embedding
and \(m\ge1\). Take the normalized cuspidal newforms on \(\Gamma_1(N)\)
of all weights whose semisimplified residual representation
\(\bar\rho\) of \(G_{\mathbb Q}\), after a finite residue field
extension, satisfies
\[
 \bar\rho|_{G_{\mathbb Q_p}}\simeq
 \begin{pmatrix}
 \mathrm{unr}(\alpha)\omega^{a+b+1}&*\\
 0&\mathrm{unr}(\beta)\omega^b
 \end{pmatrix},\qquad 2\le a\le p-5.                         \tag{1}
\]
Here \(\omega\) is the mod \(p\) cyclotomic character, \(\alpha,\beta\ne0\)
and either local extension type is allowed. There is **no global
irreducibility hypothesis**. Semisimplification above is global,
before restricting to the decomposition group. Use the Tate-module convention
with arithmetic Frobenius trace \(a_\ell\) at good primes.

There are only finitely many **full** \(q\)-expansions in this set modulo
\(p^m\overline{\mathbb Z}_p\). There is no bound on slope or on the
ramification of the coefficient fields in the hypotheses.
For every prime \(p\ge11\) split in \(\mathbb Q(\sqrt{-7})\), already
level seven supplies a single residual system covered by the theorem
with unbounded finite \(T_p\)-slopes.

This is an internal written proof for a restricted family in
[Kiming–Rustom–Wiese, v4, Definition 1 and Conjecture 1](https://arxiv.org/pdf/1408.3249#page=3).
Write \(v(p)=1\). Literal precision \(v\ge m\) implies their precision
\(v>m-1\). On this family the strong weight bound follows by choosing
one newform for each class. Their weak weight and fixed-weight intersection
finiteness assertions follow immediately, and the Galois trace assertion
follows by density of good Frobenius classes and continuity (their §1.4).
The unrestricted conjecture and a uniform bound on actual field degrees
do not follow.

There are two distinct reductions. To allow globally reducible
systems we keep the boundary of the modular curve. Its inertia
calculation gives the same two weights as the cuspidal part.
To relax the local estimates, [KRG3](#transfer-with-projection-losses)
allows displaced block bounds \(B(s)\) with
\(\sum_j 2^j/B(2^j)=\infty\) and quantified projection losses.
[Weighted shifts](#sharpness-for-abstract-blocks) show the limit of
a criterion based on block size alone. [KRG4](#a-reduction-without-residual-hypotheses)
reduces the unrestricted problem to separate tame Hecke operators.

## The local statement and strategy

Throughout, [LTXZ](https://arxiv.org/pdf/2302.07697) means Liu, Truong,
Xiao and Zhao, *Slopes of modular forms and geometry of eigencurves*,
arXiv:2302.07697v4. Use their right modules, \(G=\mathrm{GL}_2(\mathbb Q_p)\),
\(K=\mathrm{GL}_2(\mathbb Z_p)\), upper Iwahori \(I\) and coefficient
DVR \(\mathcal O\) of a finite extension \(E/\mathbb Q_p\), enlarged
when necessary. Write \(\sigma_{a,b}=\mathrm{Sym}^a\mathbb F^2\otimes\det^b\)
over its residue field, with determinant exponents taken modulo \(p-1\).

Let \(H\) be a continuous compact right \(G\)-module over \(\mathcal O\)
whose restriction to \(\mathcal O[[K]]\) is a sum of \(M>0\) projective
envelopes of
\[
             \sigma=\sigma_{a,b},\qquad
             \sigma'=\sigma_{p-3-a,a+b+1}.                     \tag{2}
\]
Either multiplicity may vanish. Assume \(2\le a\le p-5\), which also
holds for \(p-3-a\). Fix a relevant character \(\varepsilon\) as in
LTXZ §2.4(5), the same for the two types. Put
\(w_k=\exp(p(k-2))-1\). Throughout, weights are algebraic points
of \(v(w)\ge1\), and norms at a point use a finite extension containing
that point. The progression for \(\varepsilon=\omega^{b-r}\times
\omega^{a+b+r}\) consists of \(k\ge2\) with \(k-2\equiv a+2r\bmod(p-1)\).

**Theorem KRG2 (Integral slope projections).**
On the lattice of power series in \(p^{1/2}z\) in the Iwahori model
below, every finite initial group of entire \(U_p\)-slope spaces has
a contractive spectral projection. The projections commute with every
operator induced by an integral \(G\)-endomorphism of \(H\). At
\[
             w=w_k+p^s\eta,\qquad s\ge2\text{ integral},\qquad
             \bar\eta\in\mathbb F_{p^2}\setminus\mathbb F_p,
             \quad v(\eta)=0,                                 \tag{3}
\]
each slope space has dimension at most \(2Ms\). For integral \(k\) in the ghost
progression there are arbitrarily large common cuts at \(w_k\) and all
weights (3) whose projectors differ from those at \(w_k\) by valuation at least
\(s-1\).

Here a slope space always means a finite slope and includes generalized
eigenvectors. In (3) take \(k\ge2\) integral. For example \(M=1,s=2\) forces
\(L\le1\) in (12), so a repeated positive slope at that displacement
can only have dimension two. The theorem concerns finite projections.
Density of the finite-slope vectors in the Banach space will play no role.

The global polygon statement in LTXZ Theorem 8.7
gives multiplicities in its arithmetic setting. It does not bound
projection norms. The essential extra input is Theorem 5.2, **for
primitive modules**. We first get an inverse of norm at most one on
circles between the slopes. To pass to arbitrary multiplicity we take a
surjection from projective envelopes for \(G\). A formal variable on
an envelope acts by a shift on a sequence of values of a form. Bounded
inverse coefficients therefore transfer without any division. We give
the rank argument too, to specify exactly which module hypotheses are
used. Finally we adapt [KR1, Resolvents at successive radii](KRW_TWO.md#resolvents-at-successive-radii)
using a generic linear combination of Hecke operators.

## The lattice

Adjoin \(\sqrt p\) and fix \(\eta\) in the unramified quadratic field.
Put \(u=\sqrt p\,z\), \(A=E\langle u\rangle\) with the Gauss norm,
\(W=w/p\). As in LTXZ (2.4.4), an Iwahori matrix with rows
\((\alpha,\beta),(\gamma,\delta)\) acts by substitution and multiplier
\[
 u\longmapsto {\alpha u+\sqrt p\,\beta\over
                         \delta+(\gamma/\sqrt p)u},\qquad
 \varepsilon(\bar\alpha,\bar\delta)
 \exp\left({\log(1+pW)\over p}
   \log{ \delta+(\gamma/\sqrt p)u\over\omega(\bar\delta)}\right). \tag{4}
\]
In characteristic zero the symbol in the denominator denotes the
Teichmüller lift. For the monoid in §2.4 use the unit part of the
determinant divided by \(\bar\delta\) in the first character slot.
The logarithm of the last quotient has valuation at least \(1/2\)
in the two-variable Tate algebra, since \(v(n)\le(n-1)/(p-1)\).
This exceeds \(1/(p-1)\), so (4) is integral and analytic in \(W,u\).
The substitutions have norm at most one. For \(I\) the inverses do too.

The action of \(I\) is norm continuous, even with \(W\) variable.
Indeed on monomials the difference of two substitutions is bounded
by the norm of the difference of the arguments, uniformly in the
exponent. The multipliers are continuous by uniform convergence.
Consequently \(\mathcal O[[I]]\) acts by contractions with compact
image in the operator norm. Modulo any precision the action factors
through a finite group ring over a finite ring, by taking a sufficiently
small open normal subgroup.

Use continuous \(I\)-equivariant maps \(H\to A\), with norm the supremum
on \(H\). The restriction in LTXZ (2.11.1) gives two generators per
copy with diagonal Teichmüller characters, and the norm is the maximum
on these generators. Indeed every element is an integral Iwahori-algebra
combination of them. The restriction formula applies to the \(K\)-projective
envelopes by reduction and projective lifting, or by taking one primitive
realization of each type as below. Thus this space is \(c_0\) in the
allowed monomials \(u^d\), independently of \(w\). For type \(\sigma\),
write \(\varepsilon=\omega^{b-r}\times\omega^{a+b+r}\),
\(0\le r<p-1\), and \(\{j\}\) for the least nonnegative residue mod
\(p-1\). The degrees are all nonnegative integers congruent to
\(r,\{a+r\}\), respectively, by (2.11.2). The companion has residues
\(\{a+r+1\},\{r-1\}\).

Every integral continuous \(G\)-endomorphism acts by precomposition,
commutes with \(U=U_p\) of LTXZ (2.4.6), and gives a matrix \(T(w)\)
with
\[
 v(T(w))\ge0,\qquad v(T(w)-T(w'))\ge v(w-w')-1.                 \tag{5}
\]
Here matrix valuation is the infimum of the entry valuations.
There are only finitely many such **whole matrix functions** modulo
each precision, since only finitely many entries in \(\mathcal O[[I]]\)
are needed to describe the images of the generators and we proved
compactness above.

The matrix of \(U\) is a norm limit of finite squares uniformly in \(W\).
In (2.4.6) first expand the translates of the generators in the Iwahori
algebra. Each resulting substitution is by an element of
\(I\left(\begin{smallmatrix}p&-j\\0&1\end{smallmatrix}\right)\).
Its argument in (4) has norm at most \(p^{-1/2}\), so degree \(d\)
input costs at least \(d/2\). For fixed input the output tails tend
uniformly to zero by compactness, including after integration against
integral measures. In particular all these matrices are analytic in
operator norm (for \(T\), use the same uniform convergence of the
multiplier in \(W\)). The Fredholm determinant of \(1-tU\) agrees
with the original one in LTXZ §2.4. On finite squares the change
\(z^d\mapsto p^{d/2}z^d\) leaves principal minors unchanged, and
both limits converge. This argument makes no bounded-inverse claim
for the diagonal change between the two infinite spaces.

## From arbitrary minors to a resolvent

First take a primitive module in LTXZ Definition 2.2. The normalization
of Hypothesis 2.10 is harmless. Twisting by a determinant character
removes \(b\) while changing \(\varepsilon\) accordingly. An unramified
twist makes the central \(p\) act trivially after adjoining a square
root of a unit. The former identifies the two Iwahori models by (4),
and the latter multiplies \(U\) by a unit. Changes of integral Iwahori
generators preserve the norm in both directions.

Let \(P_w\) be the lower polygon of the corresponding ghost series
\(\sum g_n(w)t^n\) (LTXZ Definition 2.5). For row and column sets
\(R,C\) of size \(n\), the actual minor in our basis is
\[
 D_{R,C}=p^{(\deg C-\deg R)/2}\det U^\dagger(R\times C),
 \qquad                 v(D_{R,C}(w))\ge P_w(n).              \tag{6}
\]
Degrees of sets are summed. To see the inequality, expand the left
side by [LTXZ (5.1.2), Theorem 5.2 and Proposition 5.5(1)](https://arxiv.org/pdf/2302.07697#page=54).
The quotient term is \(h g_n\) with \(h\in\mathcal O\langle W\rangle\).
For a ghost root \(w_j\) of multiplicity \(q>0\), the remaining
summands are
\(A_{j,i}(w-w_j)^i g_n(w)/(w-w_j)^q\), \(0\le i<q\), with the quotient
interpreted polynomially. Write \(D=d_j^{\rm new}/2\) in their notation.
The coefficient bound is
\(v(A_{j,i})\ge\Delta_{j,D-i}-\Delta'_{j,D-q}\), positive by (2.22.2).
This meets **both** hypotheses on \(A\) in Proposition 4.7(1), so
each summand lies on or above \(P_w(n)\). This proves (6).
Theorem 2.8 identifies the Fredholm polygon with \(P_w\).

Suppose \(v(t)=-h\) with \(h\) rational distinct from every ghost
slope. Then
\[
                      \|(1-tU)^{-1}\|\le1.                     \tag{7}
\]
In fact the valuation of the determinant is
\(B=\min_n(P_w(n)-nh)\), by the unique minimizing vertex.
On every finite leading square, each entry of the adjugate is a signed
sum of \(t^j\) times \(j\)-minors, by expanding along identity entries.
All have valuation at least \(B\), including the constant terms.
The finite determinants tend to the nonzero Fredholm value. Hence
the finite inverses, extended by identity on the tail, are eventually
contractive. Norm convergence of the matrices and the geometric
series give (7). For comparison, the triangular matrix with rows
\((p^l,1),(0,p^{l+1})\) has the same polygon as its diagonal, but
its lower-slope projection has an entry of valuation \(-l\).

## Passing to arbitrary multiplicity

We need two representation-theoretic facts about the source of a
surjection. We spell out their use because a \(K\)-splitting of \(H\)
need not be a \(G\)-splitting.

First, the Pontryagin dual \(V=H^\vee\) is locally admissible.
For every open subgroup of \(K\), its invariants killed by any fixed
power of the uniformizer are finite by finite generation of \(H\).
Each vector generates a representation killed by such a power.
The \(G\)-socle is essential by
[Caraiani–Emerton–Gee–Geraghty–Paškūnas–Shin (CEGGPS), v2, Lemma 4.6](https://arxiv.org/pdf/1609.06902#page=18).
It has finite length, since every simple submodule contributes a
nonzero \(K\)-socle in \(V[\varpi]\), and the latter socle is finite
by (2). Here dualizing a right weight gives the usual left weight
with the same exponents, as in LTXZ §1.28 (symmetric powers in
degrees less than \(p\) have the perfect symmetric tensor pairing).

After finite scalar extension the simple submodules are generic principal
series. Here are details including the residue-field issue. In any
nonzero submodule take an occurring \(K\)-weight
\(\mathrm{Sym}^d\otimes\det^e\) in its \(\varpi\)-torsion. On its
finite-dimensional multiplicity space take an eigenvector for central
\(p\), twist by a character of the determinant to reduce to central
\(p=1\) and weight \(\mathrm{Sym}^d\), and take an eigenvector for
the spherical compact-induction operator on this subspace.
The extensions needed are fixed in advance by the finitely many
ambient multiplicity spaces, central eigenvalues, square roots and
Hecke polynomials. Formation of these Hom spaces commutes with finite
residue extension, and the same split polynomials work on every
invariant subspace.

By Frobenius reciprocity this gives a nonzero map from the quotient
\(\pi(d,\lambda)\) of compact induction in
[Paškūnas, v3, §4, Definition 4.2 and (7)–(8)](https://arxiv.org/pdf/0710.1053#page=7).
We use there the Barthel–Livné and Breuil classification. This quotient
is absolutely irreducible since \(2\le d\le p-5\). For \(\lambda=0\),
(8) supplies also the weight \((p-1-d,d+e)\) after untwisting.
It differs from \((d,e)\) by the determinant exponent and from
the allowed companion by the symmetric degree. This contradicts
(2). For \(\lambda\ne0\), (7) gives the principal series induced
from characters restricting to \(\omega^e,\omega^{d+e}\) in that
order. This proves the assertion by applying the argument to each
simple submodule. The scalar extension changes neither the norm
estimates sought nor the list of allowed weights.

Second, for each such principal series take its dual's projective
envelope \(\mathcal P\) in the category dual to locally admissible
representations. We use the following specific description.

* Choose a **nonsplit** local representation with characters
  \(\bar\chi_1,\bar\chi_2\) as in LTXZ §7.14 so the inducing characters
  are \(\bar\chi_2,\bar\chi_1\omega^{-1}\). The unramified factors
  are free here. The ratio on inertia is \(\omega^{d+1}\), outside
  \(1,\omega^{\pm1}\), so the nonsplit extension exists and has scalar
  endomorphisms (LTXZ Notation 7.2). This auxiliary choice works also
  for a split system in (1).
* By [LTXZ Theorem 7.15(3), Remark 7.16(1) and §7.21](https://arxiv.org/pdf/2302.07697#page=90),
  \(\mathcal P\) is a projective envelope of the indicated \(K\)-weight
  over \(S[[K]]\), with \(S=\mathcal O[[y_1,y_2]]\), and the \(G\)-action
  is \(S\)-linear. In their notation set the three framing variables
  to zero and take \(y_1=u_{\rm tw},y_2=x\). The pro-\(p\) unit twist
  is absorbed in \(K\). The unrestricted central character envelope
  here is precisely [CEGGPS Theorem 6.18](https://arxiv.org/pdf/1609.06902#page=34)
  applied to the fixed-character envelope tensored with the universal
  character through determinant, as specified by LTXZ. The excluded
  cyclotomic extension in CEGGPS Assumption 2.2 cannot occur.
  Every specialization \(y\in\mathfrak m_{E'}^2\) over a finite
  extension is primitive in Definition 2.2 of LTXZ, including its
  two central conditions, by §7.21.

Embedding the socle in the sum of its injective envelopes and extending
to \(V\) gives an injection by essentiality. Dually there is a continuous
\(G\)-equivariant surjection
\[
                        \bigoplus_\nu\mathcal P_\nu\twoheadrightarrow H.
                                                                    \tag{8}
\]
The sum is finite. We impose no action of \(S\) on \(H\).

Fix algebraic \(w,t\) in (7), with \(h\) avoiding the slopes of both
types. For one envelope choose the two Iwahori generators over
\(S[[I]]\) by extension of the \(K\)-projective model from \(\mathcal O\)
(completed scalar extension of the projective cover is projective
with the same simple top). Let \(B\) denote its power-coordinate
\(c_0\) space over a finite field extension containing \(w,t\).
With these generators (2.4.6) gives a formal series
\[
 U(y)=\sum_{\beta\in\mathbb N^2}U_\beta y^\beta,\qquad
                    \|U_\beta\|\le1.
\]
Indeed the translated generators have coefficients in
\(S[[I]]=\mathcal O[[I]][[y_1,y_2]]\), and (4) applies coefficientwise.
Each \(U_\beta\) is a norm limit of finite squares with the same
uniform tail estimates. Specializing gives the matrices used in (7),
possibly in different isometric coordinates.

**Bounded inverse coefficients.** Write \(F(y)=1-tU(y)\). Its formal
inverse \(\sum A_\beta y^\beta\) at zero satisfies \(\|A_\beta\|\le1\)
for **all** \(\beta\). To justify this, on any closed polydisc of
rational radii strictly less than one, \(F\) is analytic and its
pointwise inverse is contractive by (7). Truncate \(U(y)\) to finite
squares uniformly so the error after multiplication by \(t\) has norm
less than one and tends to zero. The finite matrices extended by
identity have contractive inverses at every algebraic point by
perturbation. Their determinants are units in the polydisc algebra
by the Tate algebra maximal ideal theorem. Thus the finite inverses
are analytic, with Gauss norm at most one by the maximum principle.
They converge in Gauss norm by the inverse difference formula.
The resulting Taylor coefficients are the formal ones by uniqueness.
Let the radii increase to one.

For a map \(\phi:H\to A\) pull back along (8) and evaluate on each
\(y^\alpha e_i\), where \(e_1,e_2\) are the chosen generators. This
gives, for each \(\nu\), a sequence \(b=(b_\alpha)\in c_0(\mathbb N^2,B)\).
It tends to zero by continuity in the compact module topology.
The embedding \(J\) into this finite sum of sequence spaces is
isometric. One inequality follows by evaluation, the other by
expanding arbitrary lifts in the generators, using contractions for
\(\mathcal O[[I]]\) and surjectivity. In these coordinates
\[
       J(1-tU_H)\phi=F(L)J\phi,\qquad
       (L^\beta b)_\alpha=b_{\alpha+\beta},                     \tag{9}
\]
with a separate \(F\) on each summand. This follows by expanding the
translate of \(y^\alpha e_i\) as \(y^\alpha\) times the translate of
\(e_i\). A bounded-coefficient operator series acts on these sequences
by the indicated sum, since the supremum of the tail tends to zero.
Products are the formal products, first on finite-support sequences
and then by continuity. Hence \(F(L)^{-1}\) is contractive.

We get \(\|(1-tU_H)\phi\|\ge\|\phi\|\). This gives surjectivity too.
Approximate \(tU_H\) within norm less than one by a finite square.
The lower bound survives, so the finite-section inverse extended by
identity is contractive. Perturb back. This proves (7) on \(H\)
without assuming the image in (9) is invariant under a formal
parameter. In particular every finite slope on \(H\) occurs on one
of the two ghost polygons. Indeed a determinant zero gives a failure
of invertibility, by finite-dimensional elimination of the invertible
tail of \(1-tU_H\) (the tail determinant is a unit). The argument
also identifies \(J(1-tU_H)^{-1}\) with \(F(L)^{-1}J\).

## Spectral cuts and their ranks

For any rational \(h\) in a gap of the combined ghost slopes take
the Laurent constant term on \(|t|=p^h\) to define
\[
            P_{<h}=1-\operatorname{CT}_t(1-tU_H)^{-1}.          \tag{10}
\]
This is a contraction by (7) and the Gauss norm. It commutes with
every commuting bounded operator. For clarity, write \(C(t)\) for
the Fredholm determinant and \(Q(t)=C(t)(1-tU_H)^{-1}\). Both are
entire, with \(Q\) operator valued. Indeed the finite determinants
and extended adjugates converge coefficientwise by the determinant
expansion and the recurrence \(Q_j=C_j1+U_H Q_{j-1}\), \(Q_0=1\).
The \(j\)-minor bounds from the column costs \(d/2\) grow at least
quadratically up to linear terms, uniformly in weight. Thus convergence
is uniform on bounded discs, also in operator norm for \(Q\).
The denominator has a unique dominant term on the circle. Consequently
(10) is the norm limit of the finite-square formulas. On a finite
Jordan block the constant term of the inverse is identity for slope
greater than \(h\) (including eigenvalue zero), zero for slope less
than \(h\). This follows by expanding in \(t\) or \(t^{-1}\).
The finite cut ranks stabilize at the dominant index of \(C\).
Idempotents at distance less than one have isomorphic images by
projection in each direction (the composites differ from identity
by norm less than one). This proves the rank and projection assertions,
including nesting by passage to the limit. On each generalized
eigenspace the same Jordan calculation applies directly. Equivalently
on the finite image all slopes are below the cut, since (10) restricts
there as identity. All these statements hold over the field of
definition of the matrix, since the Laurent expansion by its dominant
term uses only that field.

Here is a rank calculation parallel to LTXZ §8, Step II, using only
(2) and the transfer above. By LTXZ Proposition 2.15 the positive
ghost slopes coincide, including multiplicities. Write \(\delta_\tau\)
for the number of zero slopes for type \(\tau\), equal to one if
the first residue in its degree list is zero and zero otherwise
(Definition-Proposition 2.13(4)). For a cut after \(i\) positive
slopes of the common list, including any ordinary part, the rank is
\[
             Mi+\sum_{\tau=\sigma,\sigma'} M_\tau\delta_\tau,
             \qquad M_\tau=\text{multiplicity in (2)}.           \tag{11}
\]

First, this rank is independent of the weight as long as that cut
is available. A vertex at index \(n=i+\delta_\tau>0\) persists
outwards from a weight \(w_0\) to the Gauss point of \(v(w)\ge1\).
Indeed the vertex criterion [LTXZ Proposition 2.20(2)–(3)](https://arxiv.org/pdf/2302.07697#page=28)
excludes finitely many conditions \(v(w-w_j)\ge b_j\). On the
outward path of Gauss depth \(d\) about \(w_0\) replace each distance
valuation by \(\min(d,v(w_0-w_j))\). Index zero needs no condition.

For detail, use algebraic centres. At rational depths the Gauss norms
of any finite list of nonzero coefficients (ghost and actual) are
realized simultaneously at an algebraic point, by avoiding finitely
many residual roots. On a compact depth interval and bounded range
of slopes only finitely many coefficients matter, by uniform
entireness, also for the ghosts by 2.13(4). The common gap has
continuous piecewise affine endpoints with rational data. Indeed
the ghost coefficient valuations use the displayed minimum, and
a tie destroying the vertex at a real depth would also occur at
a rational depth by piecewise rational linearity. One may truncate
uniformly here since the fixed ghost coefficient and some later
coefficient have bounded Gauss valuations. The actual dominant
index at the midpoint of the gap is locally constant. A tie would
again occur at a rational depth (Gauss valuations of nonzero analytic
coefficients are locally minima of finitely many rational affine
functions), contradicting slope inclusion at a simultaneous realization.
For the cut before all positive slopes use zero as the left endpoint.
At sufficiently large depth the index is that at the centre, by strict
dominance and continuity. This proves constancy by comparison at depth
one. It also works if a type has multiplicity zero.

To compute the rank, choose as reference the type with a zero slope
if present in the two ghost lists, otherwise either one. Relabel
\((a,b,r)\) accordingly. If \(n=i+\delta_{\rm ref}=0\) the rank is
zero by inclusion. Otherwise let \(d_n<d_{n+1}\) be consecutive degrees
for the reference type, numbered from one. Choose \(l=k-2\) in
\([d_n,d_{n+1}-1]\), avoiding residues
\[
                     a+r,\quad r-1,\quad a+2r\pmod{p-1}.
\]
From residue \(r\) to \(a+r\) there are \(a\ge2\) choices before
excluding the last forbidden residue. From \(a+r\) to \(r\) the
gap is \(p-1-a\ge4\), so at least two choices remain after deleting
the first and last integers. The forbidden set is the same for
the companion. Counting its degrees through \(l\) gives
\(n-\delta_{\rm ref}+\delta_{\rm comp}\). Indeed the two progressions
move by \(-1,+1\). The only endpoint changes left are the wraps at
zero. This is \(i+\delta_{\rm comp}\).

At \(w_k\) the circle \(h=k-1\) separates exactly the polynomial
part of each primitive space. In LTXZ Proposition 2.12 and the proof
of Proposition 4.1(2), the last exclusion makes the two Iwahori
characters distinct. The classical slopes are at most \(k-1\) by
Atkin–Lehner, with equality possible only for \(l\equiv a+r\).
The tail starts at or above \(k-1\), with equality possible only
for \(l\equiv r-1\), by the theta formula and the ordinary criterion.
These statements include the empty polynomial part by the tail
formula. Hence (10) has image precisely the polynomials of degree
at most \(l\), for each primitive specialization.

The same image description passes to \(H\). On the circle the
coefficients \(A_\beta(t)\) used in (9) are analytic in \(t\), by
formal inversion starting with \(F(0,t)^{-1}\), and bounded by one.
Taking constant terms commutes with acting on a sequence since
the sequence tails tend to zero uniformly in this bound. The resulting
projector coefficients are the Taylor coefficients of the primitive
projector in \(y\), by uniform convergence on every smaller closed
polydisc. All output rows above degree \(l\) vanish and the restriction
to polynomials is identity, since these identities hold at every
algebraic specialization. On pullback, having polynomial values on
the generators at every sequence index is equivalent to having
polynomial values on all of \(H\), by (8) and stability under (4)
at \(w_k\). Thus (10) on \(H\) projects onto exactly this polynomial
space. Counting its basis proves (11).

## Moving a cut

By (11) a positive slope has multiplicity \(M\) times its ghost
multiplicity. In the notation of LTXZ Definitions 2.18–2.19, (2.22.2)
and \(\Delta'\ge\Delta\) give
\[
              \Delta_{j,L}-\Delta_{j,L-1}\ge L+1/2
                       \quad(1\le L\le d_j^{\rm new}/2).       \tag{12}
\]
Every nonsimple ghost slope occupies a maximal near-Steinberg interval
of length \(2L\), by Proposition 2.20(2),(4). Indeed interiors are
nested or disjoint, have integral endpoints and their integer points
are exactly the nonvertices. At (3) the valuation of \(w-w_j\) is
\(\min(s,v(w_k-w_j))\) for every integer \(j\). Hence \(L\le s-1\).
Simple slopes and the ordinary part also satisfy the claimed bound.

Keeping the slope count fixed under displacement needs extra care.
An arbitrary vertex at \(w_k\) can be lost elsewhere on a small
disc. We construct cuts for which **all the excluded discs are small
compared with their distances from the centre**.

Use the reference type in the proof of (11). Let
\(j=k_\varepsilon+(p-1)j_\bullet\), \(j_\bullet\ge0\), run through
the ghost progression, \(k_\varepsilon=2+\{a+2r\}\), and take \(k\)
in that progression. Write \(c(j)=d_j^{\rm Iw}/2=j_\bullet+1-\delta_\varepsilon\)
as in 2.13(2), where \(\delta_\varepsilon=\lfloor(r+\{a+r\})/(p-1)\rfloor\)
is unrelated to the ordinary count. For large \(A\) use the reference
index
\[
                        n=c(k)+(p^A-1)/2.                       \tag{13}
\]
Consider just the \(j\) for which \(w_j\) is a zero of \(g_n\), that
is \(d_j^{\rm ur}<n<2c(j)-d_j^{\rm ur}\).
Then \(j\ne k\) for \(A\) large and
\(j_\bullet\le(p+1)n/2\) by 2.13(5). Thus
\(0<|j_\bullet-k_\bullet|<p^{A+1}\) in ordinary absolute value.
Put \(d_j=v(w_k-w_j)=1+v(j_\bullet-k_\bullet)\le A+1\).
Since \(p^{d_j-1}\) divides \(j_\bullet-k_\bullet\),
\[
 |n-c(j)|\ \ge\ (p^{d_j-1}-1)/2 .
\]
By (12) the threshold for losing this vertex to \(w_j\) is at least
\(|n-c(j)|+3/2>2d_j-1\), even at \(d_j=1\). Hence the cut of
rank \(R\) given by (11) survives on
\[
 \mathcal D=\{v(w)\ge1,\quad v(w-w_j)\le D_j=2d_j-1
                                  \text{ for all these }j\}.    \tag{14}
\]
Both \(w_k\) and (3) belong to it. Overlapping open holes may be
replaced by the larger one. All retained holes have the stated
centres and depths.

We show that every entry of the rank \(R\) projector \(P(w)\) is a
pointwise limit on \(\mathcal D\) of rational functions bounded by
one there, with poles off \(\mathcal D\). This avoids any assumption
of a single supporting slope valid on the whole domain. At each
algebraic point choose a separating circle as in (10). With \(C_R\)
the coefficient of \(t^R\), use
\[
  1-\operatorname{CT}_t
  \left[{Q(w,t)\over C_R(w)t^R}
  \sum_{j=0}^{J}\left(1-{C(w,t)\over C_R(w)t^R}\right)^j\right]. \tag{15}
\]
The term in parentheses has norm strictly less than one there, and
the first quotient has norm at most one by (7). Thus the expressions
are bounded by one and converge pointwise to \(P\). Each constant
term uses finitely many coefficients and is independent of the chosen
circle. Its entries are quotients of analytic functions on the closed
disc by powers of \(C_R\). This last function is bounded away from
zero on (14), by one-variable Weierstrass preparation, since every
zero on the disc lies in one of the removed open discs. Uniform
polynomial approximation of numerator and denominator thus gives
the stated rational approximations. It suffices throughout to work
at algebraic points, using finite extensions of the coefficient field.

Here is the required estimate for such a rational function. Split it
by partial fractions into a part analytic on \(v(w)\ge1\) and principal
parts grouped by holes. The analytic part has Gauss norm at most
one on the outer disc and each group has Laurent norm at most one
on its own boundary. To see the second assertion, use the coordinate
\(x=(w-w_j)/p^{D_j}\). The rational Gauss norm at radius one is at
most one, since a generic residue direction realizes the norm and
avoids all the holes. Write the group as \(A/B\) with \(B\) monic
of degree \(b\), \(\deg A<b\), and the rest as \(C/D\) with \(D\)
of Gauss norm one. The roots of \(B\) have norm less than one,
so \(\bar B=x^b\). The roots of \(D\) have norm at least one, so
\(D(0)\) is a unit. Now \(AD+BC\) is integral by the Gauss bound.
Modulo \(B\), multiplication by \(D\) has an integral inverse, as
one sees by reduction modulo the uniformizer. Monic division thus
gives \(A\) integral. This works even if other poles lie on the
circle. Expanding \(A/B\) at infinity gives integral negative-power
coefficients in \(x\), tending to zero. Each group is bounded by one
outside its hole, so subtraction and the outer Gauss norm give the
assertion for the analytic part.

The analytic part changes by valuation at least \(s-1\).
A negative-power term \(b_q/(w-w_j)^q\) has \(q\ge1\),
\(v(b_q)\ge qD_j\). For \(s\le d_j\) its two values have valuation
at least \(q(D_j-d_j)\ge s-1\). For \(s>d_j\) their difference has
valuation at least \(q(D_j-d_j)+s-d_j\ge s-1\), by the difference
of powers. Passing to limits yields
\[
                 v(P(w_k+p^s\eta)-P(w_k))\ge s-1.              \tag{16}
\]
Together with (10)–(12) this proves KRG2.

## Transfer with projection losses

The next result separates the use of small blocks from their construction.
The key is to spend only part of the accuracy at a given depth. A block
of size \(B\) allows the Gauss valuation of the variable to increase by
\(u/B\) at a cost of at most \(u\) in the inverse. The cost of the
projections is paid **once per depth**, independently of the number of
blocks. We give the statement with maps to blocks so that one can also
work without matching spectral cuts.

**Theorem KRG3 (Transfer at successive depths).**
Fix a finite extension \(E/\mathbb Q_p\). Consider any collection of
finite-dimensional normed spaces over \(E\) with lattice norms and
commuting contractions \((T_i)_{i\in I}\) on each. Call these the
centres. All spaces have lattice norms, with the corresponding
supremum norms in lattice bases after scalar extension. Centre
dimensions may be unbounded. For each centre and each
sufficiently large dyadic depth \(s=2^j\) suppose there are test spaces
over \(E\), called blocks, with commuting contractions \((S_i)\) and
dimensions at most \(B(s)\ge1\). All uniformity below includes the
starting depth. The blocks may depend on the centre.

For each \(s\), let \((V,A_i)\) be either the centre or **any one**
of its blocks at any later depth \(t>s\). Require finitely many
contractions \(F_b:V\to W_b\) to blocks at depth \(s\), independent
of \(i\), with
\[
 \max_b\|F_b v\|\ge p^{-L_s}\|v\|,\qquad
 \|F_b A_i-S_{b,i}F_b\|\le p^{-D_s}\quad(i\in I).              \tag{T1}
\]
Here \(L_s\ge0\). It suffices to test the first inequality over \(E\).
One may instead start with individual joint eigenlines over finite
extensions at the centres, using (T1) on those lines with the
targets extended to the same fields.
The **blocks** must still be defined over the fixed field.

Suppose that along a sequence of available increasing depths there
are positive rational increments \(h_s\) with divergent sum and
\[
 c_s=\sum_{u\le s}\big(B(u)h_u+L_u\big)<D_s,                 \tag{T2}
\]
where only selected depths enter the sum. At any precision \(m>0\),
stop at the first selected depth \(s\) with \(\sum_{u\le s}h_u\ge m\).
Every joint eigencharacter \((x_i)\) at a centre agrees to valuation
at least \(m\) in **all** coordinates with one joint eigencharacter
of a block at this depth. The latter generates an extension of \(E\)
of degree at most \(B(s)\).

In particular it suffices that, uniformly for large dyadic \(s\),
\[
 D_s\ge d s-O(1),\qquad L_s\le l s+O(1),\qquad
 0\le l<d,\qquad \sum_j\frac{2^j}{B(2^j)}=\infty .           \tag{T3}
\]
We take integer dimension bounds. To see this, choose a rational
\(a>0\) and an integer \(q\ge1\) with
\((l+a)/(1-2^{-q})<d\). Some residue class of \(j\bmod q\)
retains divergence. There use \(h_s=as/B(s)\). The geometric
sum bounds \(c_s\) by \((l+a)s/(1-2^{-q})+O(\log s)\), so deleting
a finite prefix suffices. In particular \(B(s)=O(s\log s)\) works,
even for a fixed positive fractional loss strictly below the available
linear accuracy. No regularity of \(B\) is used.

*Proof.* First restrict to finitely many indices. Fix the centre and
its joint character, adjoin the eigenvalues, and use independent
indeterminates \(Z_i\) of Gauss norm one. Write
\(x=\sum Z_i x_i\), \(A=\sum Z_i A_i\), and similarly \(S_b\).
The \(x_i\) are integral by contraction. Use the Gauss valuation with \(v(X-x)=r\) over the Gauss field
in the \(Z_i\). The lower bound in (T1) persists. Indeed the matrix
stacking the maps has full column rank, and its largest Smith exponent
in valuation units is at most \(L_s\). Integral basis changes and their
inverses remain isometries after extension. The error bound also
persists for the generic linear combination.

At \(r=0\), every inverse \((X-A)^{-1}\), including those on all
blocks, has norm at most one by the integral adjugate and monic
determinant. Inductively, just before depth \(s\) let \(r\) be the
sum of the preceding increments and \(c\) the preceding cost
(initially zero). The inverses on **all remaining blocks** have
norm at most \(p^c\). On an \(s\)-block, increasing \(r\) by \(h_s\)
gives
\[
             \|(X-S_b)^{-1}\|\le p^{c+B(s)h_s}.                \tag{T4}
\]
Indeed, in powers of \(X-x\) each adjugate entry can only decrease
in norm. A coefficient realizing the old determinant norm loses
at most \(B(s)h_s\) in the exponent. This uses the old bound on
the quotient of the two norms, so there is no new cost proportional
to the old radius.

For a vector in any later block or at the centre, (T1) now gives
\[
 p^{-c_s}\|v\|\le\max_b\|(X-S_b)F_bv\|
 \le\max\{\|(X-A)v\|,p^{-D_s}\|v\|\}.
\]
The strict inequality in (T2) eliminates the error term for nonzero
vectors. This proves the claimed induction bound \(p^{c_s}\).
Only finite-dimensional inverses were used.

At the stopping step, suppose every character \((\xi_i)\) on the
chosen blocks for the centre misses the required precision. By
simultaneous triangularization, the determinants in (T4) are products
of factors \(X-\sum Z_i\xi_i\). Each factor retains its norm on
setting \(X=x\), since \(v(\sum Z_i(x_i-\xi_i))=\min_i v(x_i-\xi_i)<m\).
The adjugate norms can only decrease under evaluation. Thus (T4)
still holds, and the same lower bound at the centre contradicts
the eigenvector. There are finitely many candidate full characters on
the finitely many chosen blocks, even for infinite \(I\). Indeed
their commuting algebras are finite-dimensional and generated by
finite subfamilies. Triangularize the full algebras so that every
character on a restricted tuple extends. If all full characters fail,
one failing coordinate per candidate gives a finite contradiction.
All conjugates over \(E\) occur on the same block, proving the degree
bound. This proves KRG3.

**A smaller degree parameter.** One can replace the dimension
bound by a bound \(B(s)\) for the degree of the minimal polynomial
of each generic linear combination on an \(s\)-block, for every
finite subfamily. The blocks must still be finite-dimensional.
Indeed, for the minimal polynomial \(q\) over \(E(Z_i)\),
\(q(X)(X-S_b)^{-1}\) is polynomial by \(q(S_b)=0\) and the
difference of powers. In (T4) use this numerator and \(q\) as
denominator. All its roots are eigenvalues, so evaluation still
works. For the degree conclusion choose a finite subfamily
generating the block algebra. The distinct conjugates of a joint
character give distinct generic linear factors of \(q\).
Thus repeated copies of the same block cost nothing extra.

**How to verify (T1).** On a fixed space suppose the commuting tuples
at depth \(s\) approximate the centre to valuation \(D_s\), with
\(D_s\) nondecreasing. Suppose they split into invariant blocks with
projections of norm at most \(p^{L_s}\). Restrict the projections
to the centre or any later block, with inherited norms, after scaling
each projection to norm one. Before scaling at least one image has
norm at least that of the vector, since the projections sum to one.
The scaled maps have error at most \(p^{-D_s}\) by subtraction of
the two tuples. This proves (T1). The scaling factors exist by the
lattice norms. The tuples at different depths need not commute.

In an ambient Banach space the same proof only needs, for each
source in (T1), finitely many block projections commuting with the
tuple at depth \(s\) whose unscaled images detect the source norm
up to a factor
\(p^{-e_s}\). Add \(e_s\) to the projection loss. For instance, a
finite sum of such projections differing from the identity by norm
less than one on the source gives \(e_s=0\). This requires neither
a common rank at every depth nor a density assertion. One must still
check detection on the later blocks, not just on the original line.

Here is a sufficient minor estimate in the compact setting of
(6)–(10). At a separating circle of slope parameter \(h\) put
\(b_h=\min_n(v(C_n)-nh)\) for the **actual** Fredholm determinant.
If for all sizes \(n\) and all minors at that point
\[
                 v(D_{R,C})-nh\ge b_h-\lambda_s,              \tag{T5}
\]
with \(\lambda_s\ge0\), the finite adjugate argument of (7) gives
inverse norm at most \(p^{\lambda_s}\). Take the constant term as
in (10) to bound the projection by the same number. It suffices
even to bound the Gauss norm of the entire adjugate \(Q\) by
\(p^{-b_h+\lambda_s}\). Use this only at the two ends of each
chosen block. Differences of projections cost the maximum, so
\(L_s=\lambda_s+e_s\) suffices when the operators vary to
accuracy \(D_s\). This allows grouping consecutive slopes. It
does not infer (T5) or detection from the polygon.

## Sharpness for abstract blocks

For every integer bound \(B(2^j)\ge1\) with **convergent** series in
(T3), even contractive decompositions at accuracy \(D_s=s\) allow
infinitely many centre eigenvalues modulo one fixed power of \(p\).
These matrices need not come from a single analytic family or
from modular forms.

Write \(n_j\) for the greatest power of two at most
\(\min_{i\ge j} B(2^i)\). These sizes divide one another, tend to
infinity and satisfy
\[
 \sum_{j\ge1}\frac{2^j}{n_j}
 \le 2\sum_{j\ge1}2^j\sum_{i\ge j}\frac1{B(2^i)}
 \le 4\sum_{i\ge1}\frac{2^i}{B(2^i)}<\infty .
\]
For each \(J\) use the cyclic shift on \(n_J\) orthonormal vectors
over \(\mathbb Q_p\), with arrow from \(i\) to \(i+1\) (cyclically)
weighted by
\[
                p^{a_i},\qquad a_i=\sum_{j\le J,\ n_j\mid i}2^j,
                   \qquad 1\le i\le n_J .
\]
At \(s=2^j\), \(j\le J\), erase the arrows leaving multiples of
\(n_j\). The error has valuation at least \(s\), and the consecutive
blocks have size \(n_j\). For \(j>J\) keep the whole matrix as
one block. Every eigenvalue of the centre has valuation
\(\sum_{j\le J}2^j/n_j\), by taking the \(n_J\)-th power.
These valuations increase strictly to a finite limit. Choose an
integer \(m\) with \(m-1\) larger than the limit. The ultrametric
inequality separates eigenvalues from different \(J\) even at
precision \(v>m-1\).

Block dimensions alone are insufficient even with the divergent
bound \(B(s)=s\). Take \(n_j=4^j\) in the construction and increase
the wrap exponent \(a_{n_J}\) by \(n_J\). This adds one to every
centre eigenvalue valuation. At \(s\le n_J\), erase multiples of
\(n_j\) if \(j\le J\), and otherwise just erase the wrap. All chains
now have length \(b\le s^2\). On each chain add the diagonal
\(p^s(1,2,\ldots,b)\). This triangular perturbation still has
accuracy \(s\) and splits into rational eigenlines. For \(s>n_J\)
keep the centre as a single block of size at most \(s\).
The projections need not be well conditioned. For example, on a
chain of length \(b=4^j\), \(j\le J\), the entry from first to last
of the projection for eigenvalue \(p^s\) is the product of the
\(b-1\) internal arrow weights divided by
\(\prod_{i=2}^b(p^s-i p^s)\), by polynomial interpolation.
The numerator valuation is at most \(b\sum_{u<j}2^u/4^u<b\).
The denominator has valuation at least \(s(b-1)\).

## Simultaneous approximation

Fix a classical centre in the progression and a finite-slope vector
which is an eigenvector for a commuting family of operators as in
(5). More generally it can lie in any finite initial slope space.
Take one cut (13) sufficiently far out to include it. Such cuts
tend to infinity since the ghost coefficients have quadratic growth
in valuation. Set \(P=P(w_k)\), \(P_s=P(w_k+p^s\eta)\),
\(V_0=\operatorname{im}P\). The isometry
\(J_s=P_s|_{V_0}:V_0\to\operatorname{im}P_s\) is onto by (16) and
equal rank. Transport the shifted operators back by \(J_s\).
For each operator the resulting \(T_s\) satisfies
\[
              v(T_s-T_0)\ge s-1.                              \tag{17}
\]
Indeed subtract \(P_s T(w_k)\) from \(T(w_k+p^s\eta)P_s\) on
\(V_0\) and use (5) and commutation at the displaced weight.
The norm on \(V_0\) is the original one. Every shifted family splits
simultaneously as an orthogonal sum of integral blocks of sizes
at most \(2Ms\), by differences of the nested contractive projections.
Over the fixed finite field extension \(E\) the unit balls are free
lattices with orthonormal bases (reduce an integral basis modulo the
uniformizer in the ambient unit ball, using saturation).

Apply KRG3 on \(V_0\) with \(D_s=s-1,\ L_s=0,\ B(s)=2Ms\).
At step \(j\ge1\) use \(s=2^{j+1}\) and \(h_s=1/(4M)\). Then
\[
       \sum_{u\le s}h_u=j/(4M),\qquad
       c_s=2(2^j-1)=s-2<s-1.                                \tag{18}
\]
At step \(4Mm\) one joint character \((\xi_i)\) on a displaced block
therefore approximates the original eigenvalues \((x_i)\) with
\[
                         v(x_i-\xi_i)\ge m\quad\text{for all }i. \tag{19}
\]
Its field has degree over \(E\) at most
\[
                              4M\,2^{4Mm}.                      \tag{20}
\]

By (5) choose finitely many representatives of the operator
functions modulo \(p^m\) across all centres in this model.
Congruent matrices have congruent values on a common eigenvector
of norm one, so just the reductions at these representatives
determine the full tuple. There are finitely many possibilities.
For each degree
\(d\) up to (20), keep one monic lift for each coefficient tuple of
degree \(d\) over \(\mathcal O/p^{md}\). At an integral root of the
original polynomial its lift has valuation at least \(md\), so some
root of the lift is within precision \(m\). Apply this to the finitely
many representatives. The original eigenforms may have
larger character fields.

## The modular input

We give details for \(\Gamma_1(N)\), since both the residual restriction
and the bad Hecke operators matter. For now take \(N\ge5\).
Use the modular tower of [LTXZ §1.28 and Example 8.4](https://arxiv.org/pdf/2302.07697#page=99),
with the full Betti homology (both signs) and principal congruence
levels \(K_t\) at \(p\). For the tame group \(K^p\) take the integral
matrices invertible away from \(p\) with first column \((1,0)^t\)
modulo \(N\). Its determinant-one group gives \(\Gamma_1(N)\).
Example 8.4 assumes
absolute irreducibility. We use its tower and prove the needed
properties below for (1) without that assumption. In the indefinite case
the freeness needed for the tower is freeness on the upper and lower
half-planes. The literal trivial-intersection description of neatness
in Example 8.4 would exclude even the infinite torsion-free congruence
groups. We use that \(\Gamma_1(N)\) is torsion-free and has no central
\(-1\), which follows also by inspecting finite-order traces modulo
\(N\). The open curves at each principal level give finite free
\(K/K_t\)-covers of the base, including all determinant components.

Localize at the good Hecke traces of \(\bar\rho\) in (1), with residue field
enlarged to contain those values. Use inverse double cosets as in
LTXZ §1.28, with the classical \(T_\ell\) normalization. Let
\[
        H=\varprojlim_t H_1(Y(K^p K_t),\mathcal O)_{\bar\rho}
\]
with pushforward maps. Localization here takes the direct summand
for the residual system in the finite Hecke image at each level.
These summands are functorial for maps commuting with the good
operators, by the decomposition of finite algebras over a complete
DVR into their local factors. The right action of \(G\) is obtained
by translation of the tower, allowing all compact open levels at
\(p\) (the principal levels are cofinal). Tame Hecke correspondences
including the operators at primes dividing \(N\) act integrally
and commute with it. These are pushforward and transfer for the
two finite covering maps, compatible with changing \(p\)-level.
The same applies to the double cosets defining \(T_h\) for
\((h,p)=1\), or their integral sums and products in the classical
normalization. Away from the level the prime-power recurrence uses
the central double coset acting by \(\ell^{k-2}\langle\ell\rangle\)
and a factor \(\ell\). Thus the normalization is uniform in \(k\).

Here are the projectivity and specialization details.

1. For a finite right coefficient module \(D\) over
   \(\mathcal O[K/K_t]\) the local-system cohomology on the base
   is computed by equivariant Hom from the chains upstairs to \(D\).
   The curves retract to finite graphs, and the lifted cellular complex
   is free over the finite group ring in degrees zero and one.
   In the spectral sequence
   \(\operatorname{Ext}^i_{\mathcal O[K/K_t]}(H_j,D)
    \Rightarrow H^{i+j}(Y,D)\)
   the good operators act by precomposition with the lifted
   correspondences. The \(H_0\) row vanishes on localization.
   Indeed the components are indexed by determinants modulo
   \(p^t\), by strong approximation and the full tame determinant.
   On \(H_0\) the operator \(T_\ell\) acts by \(\ell+1\) times
   determinant translation (by \(\ell\) on the component labels
   obtained by clearing the denominator of the inverse coset). Each residual
   character of the translation group factors through
   \(\mathbb F_p^\times\), since the kernel is a \(p\)-group.
   Even allowing generalized eigenspaces, the good eigensystems
   therefore have the form \(\ell^u(1+\ell)\) for a fixed \(u\)
   modulo \(p-1\). Chebotarev would give inertia exponents
   \(u,u+1\), impossible in (1). Here and below equal residual
   traces determine the semisimplification, since \(p>2\) gives
   the determinant from the traces of \(g,g^2\), and we use
   Brauer–Nesbitt. The exclusion holds also for Ext from \(H_0\),
   since annihilators in the source still act by zero.
   Thus the localized \(H_1\) represents localized \(H^1\) and its
   \(\operatorname{Ext}^1\) to every simple module vanishes. It is
   projective. Indeed in a finite projective cover over this semiperfect
   ring the kernel lies in the radical, and any nonzero kernel would
   admit a simple quotient contradicting the vanishing.
2. Applying the same argument over the intermediate curves gives
   coinvariant descent from level \(t'\ge t\) to \(t\), by the
   representing property on all finite coefficients. Consequently
   \(H\) is finite projective over \(\mathcal O[[K]]\). More explicitly,
   lift the finite projective cover of its top at \(K_1\) (the first
   principal \(p\)-level) by idempotent lifting. The kernels to that
   level are pro-\(p\) and lie in the radical in the sense that their
   augmentation ideals do. The maps of this lift to the finite
   levels lifting a fixed isomorphism at level one can be chosen
   compatibly by projectivity. They are isomorphisms by Nakayama
   and splitting. The same Hom comparison holds with \(I\) at the
   base and for finite free coefficients by taking inverse limits
   modulo powers of \(\varpi\) (finite modules satisfy Mittag-Leffler).
   The comparison respects the \(p\)-correspondences by pullback
   and transfer, giving exactly the sum (2.4.6) on \(I\)-equivariant
   maps at a polynomial weight.
3. At \(K\), use \(D=\mathrm{Sym}^{d}\mathcal O^2\) in the right
   convention of (4), and at \(I\) use the polynomial part with
   trivial finite level character, \(\varepsilon=1\times\omega^{k-2}\).
   In characteristic zero the cuspidal pieces give the classical
   Hecke systems in weight \(d+2\) or \(k\), respectively. We use
   [Edixhoven §5.1, (5.1.3)](https://arxiv.org/pdf/math/0312019#page=20)
   and [Andreatta–Iovita–Stevens Theorem 1.1](https://arxiv.org/pdf/1303.4878#page=2)
   for the two Eichler–Shimura comparisons. The right action on
   degree \(d\) polynomials is the symmetric power on row vectors,
   giving the local system from \(R^1\) by inverse action as in
   LTXZ §1.28. We detail the identification of double cosets below.
   At \(K\) we use parabolic cohomology for the cusp forms
   and retain the boundary quotient. At \(I\) we need only
   existence of the classical cuspidal systems.

**Double cosets on the classical subspace.** Use the upper half-plane
coordinate with the usual fractional linear left action. On right
polynomials of degree at most \(d=k-2\), the action extends over the
field to \(P|g=(cX+e)^dP(gX)\) for bottom row \((c,e)\). With the
adelic level \(J=K^p K\) or \(K^p I\), write \(JvJ=\coprod_i v_i J\).
In the cochain model each summand translates by \(v_i\) and acts on
values by \(v_{i,p}^{-1}\), as in (2.4.6). On the component with
finite coordinate 1 choose rational \(\gamma_i\) of positive determinant
with \(\gamma_i v_i\in J\). This is possible by strong approximation
for \(\mathrm{SL}_2\) and the full unit determinant of \(J\).
Left rational invariance and right equivariance give on a chain \(C\)
\[
 \phi(C,v_i)|v_{i,p}^{-1}
       =\phi(\gamma_i C,1)|(\gamma_i v_{i,p})v_{i,p}^{-1}
       =\phi(\gamma_i C,1)|\gamma_i .
\]
Thus one uses the left arithmetic cosets of rational matrices in
\(Jv^{-1}J\). In fact inversion interchanges the finite right cosets
and these left cosets, since the rational choices differ on the left
by the arithmetic group. On the differential
\(f(\tau)(X-\tau)^d\,d\tau\) this pullback with coefficient action
gives the classical multiplier
\(\det(\gamma_i)^{d+1}(c_i\tau+e_i)^{-d-2}\), by the difference
formula for a fractional linear map.

For \(\ell\ne p\) take \(v=\operatorname{diag}(1,\ell^{-1})\) at
\(\ell\) and identity elsewhere. The rational matrices have determinant
\(\ell\), first column \((1,0)^t\bmod N\) and the imposed level at
\(p\). These conditions characterize the coset set by elementary
divisors away from the level. At a prime dividing \(N\) the upper
left entry is a unit, so elimination by a lower unipotent on the left
and an upper unipotent on the right gives the same characterization.
This is the classical \(T_\ell\) correspondence. At \(\ell\mid N\)
the left representatives \(\left(\begin{smallmatrix}1&j\\0&\ell\end{smallmatrix}\right)\)
for \(0\le j<\ell\) give Fourier extraction, as is also seen by
summing \(\ell^{-1} f((\tau+j)/\ell)\).

At \(p\) keep track of the two opposite Iwahori cosets. The one in
(2.4.6) uses \(v=\operatorname{diag}(p^{-1},1)\). On the polynomial
space over the field, \(\phi(x)\mapsto\phi(xW_p)|W_p^{-1}\) with
\(W_p=\left(\begin{smallmatrix}0&1\\p&0\end{smallmatrix}\right)\)
is invertible, normalizes the level and commutes with the tame
operators. Conjugation interchanges this coset and the one with
\(v=\operatorname{diag}(1,p^{-1})\). For the latter the classical
representatives are exactly the preceding triangular matrices with
\(\ell=p\). Thus (2.4.6) has the joint classical systems for Fourier
\(U_p\), including the eigenvalues on oldforms. This conjugation is
only used for existence of eigenvectors in characteristic zero.
No integral estimate uses its inverse.

**Boundary at tame level.** For the \(K\)-level argument it suffices
to know the action on the quotient by parabolic cohomology at
primes \(\ell\nmid Np\) with \(\ell\equiv1\bmod N\). In weight
\(d+2\) it is scalar
\[
                               1+\ell^{d+1}.                     \tag{B}
\]
We give the calculation to include weight two and avoid any
semisimplicity assumption on the full cohomology.

Work in characteristic zero and put \(\Gamma=\Gamma_1(N)\). By
[Edixhoven §5.1, after (5.1.3)](https://arxiv.org/pdf/math/0312019#page=20),
restriction to the cusp stabilizers has parabolic kernel. At a cusp
\(g\infty\), \(g\in\mathrm{SL}_2(\mathbb Z)\), use coordinates
transported by \(g\), writing \(n(x)\) for upper unipotent translation
by \(x\). Restrict further to the translation \(n(N\ell)\). This
detects the restriction because the subgroup has finite index and
we are in characteristic zero. In the coinvariants of polynomials
of degree at most \(d\) the top coefficient is a coordinate. Indeed
differences by any nonzero translation span precisely the polynomials
of degree less than \(d\). On any positive multiple of the cusp
width the top coefficient of a cocycle value is proportional to the
translation length, by the cocycle identity.

In these coordinates use the representatives
\[
 A_j=\begin{pmatrix}1&Nj\\0&\ell\end{pmatrix}\quad(0\le j<\ell),
 \qquad A_\infty=\begin{pmatrix}\ell&0\\0&1\end{pmatrix}.
\]
Their conjugates \(gA_i g^{-1}\) are integral of determinant \(\ell\),
identity modulo \(N\), and have distinct kernels modulo \(\ell\),
so give all \(\ell+1\) left cosets. For diagonal entries \(u,v\)
of \(A_i\) one has
\(A_i n(N\ell)=n(N\ell u/v)A_i\), with both lengths multiples of
\(N\). Thus the coset permutation at this translation is identity.
In the cocycle formula the corresponding term evaluates on the new
translation and acts on the value by \(A_i\), as also follows by
lifting the cusp loop in the double coset calculation above.
The top coefficient is multiplied by \((u/v)u^d\), including the
length change. Summing gives (B). This determines the scalar on
the quotient even if the boundary restrictions satisfy relations.

**Simple \(K\)-quotients.** For \(\sigma_{d,e}\), \(0\le d\le p-1\),
any nonzero quotient lifts by projectivity to a nonzero map into
the integral symmetric power twisted by \(\det^e\). Take a
nonnegative representative of \(e\). On the base curve the twist
multiplies the good \(T_\ell\) action by \(\ell^e\), since each
positive determinant representative has determinant \(\ell\) in
the polynomial action. The twist is trivial on the determinant-one
arithmetic group. Thus some characteristic-zero system in this
twisted cohomology reduces to the prescribed good traces. Indeed
the nonzero localized Hom lattice is torsion-free, and over a
splitting field the commuting good operators have joint composition
factors. Such a factor occurs in the parabolic part or in the
boundary quotient.

* In the parabolic part, a cuspidal system of weight \(d+2\), possibly
  old, twisted by the \(e\)-th cyclotomic power, reduces to
  \(\bar\rho\) up to semisimplification by good Frobenius comparison.
  By the Deligne and Fontaine–Edixhoven alternatives as stated in
  [Buzzard–Gee, Theorem 1.2(2)–(3)](https://www.ma.imperial.ac.uk/~tsg/Index_files/slopes.pdf#page=2),
  the nonordinary case in weights \(2,\ldots,p+1\) has irreducible
  local reduction and is impossible. In the ordinary case the residual
  inertia exponents are \(e,d+1+e\).
* In the boundary quotient (B) gives traces
  \(\ell^e+\ell^{d+1+e}\) for \(\ell\equiv1\bmod N\).
  Chebotarev in the compositum of the residual field cut out by
  \(\bar\rho\) with \(\mathbb Q(\mu_{Np})\) gives the same trace
  identity on inertia at \(p\). Indeed every such inertia element
  fixes \(\mu_N\), so its conjugacy class can be tested using these
  primes. Distinct characters of \(\mathbb F_p^\times\) are linearly
  independent over \(\overline{\mathbb F}_p\) and \(p>2\). Hence
  the same unordered exponents \(e,d+1+e\) occur.

In both cases the pair must be \(b,a+1+b\) modulo \(p-1\).
The very generic range forces exactly (2), since neither difference
is \(0,1,-1\) modulo \(p-1\). Multiplicity zero for one of the
two weights causes no difficulty. This argument also proves
finiteness of the possible residual systems at fixed tame level.
Every nonzero localization supplies a simple quotient, and only
finitely many weights \(d+2\), twist residues and characteristic-zero
systems in **full** cohomology in those weights occur. Conversely
a form under consideration of weight at least two gives a nonzero
localization by the Hom comparison at \(I\) and stabilization below.
This verifies the hypotheses used above without requiring a
multiplicity-one assertion or a deformation-ring action on \(H\).

## The full expansions

For \(k\ge2\) take the old space at Iwahori level of the given form
\(f\) with nebentypus \(\chi\). The vectors \(f(q),f(q^p)\) give
both roots (with algebraic multiplicity) of
\[
                         Y^2-a_pY+\chi(p)p^{k-1}               \tag{21}
\]
for \(U\), by the Fourier recurrence. In particular a stabilized
eigenvector exists with nonzero eigenvalue and all the original
\(a_h\), \((h,p)=1\). Its character \(\varepsilon=1\times\omega^{k-2}\)
is relevant by the determinant in (1), and \(k\) is in its ghost
progression. Apply (19). This proves simultaneous finiteness at all
indices prime to \(p\), including those divisible by bad tame primes.

For \(a_p\) itself, the uniform column bound gives a constant \(B_m\)
for the number of slopes below \(m\) at any weight, counting
multiplicity. Indeed the \(j\)-th Fredholm coefficient has valuation
at least half the sum of the \(j\) smallest degrees, growing
quadratically, whereas the vertex after \(j>0\) such slopes has
height less than \(mj\). At an integral weight each root of (21)
of valuation below \(m\) has all its conjugates over the fixed
coefficient field among these slopes, hence degree at most \(B_m\).
The other roots vanish to this precision. The monic-lift argument
therefore gives only finitely many sums \(a_p\). The same holds for
\(\chi(p)p^{k-1}\), so all remaining coefficients follow from
\[
 a_{p^{i+1}}=a_pa_{p^i}-\chi(p)p^{k-1}a_{p^{i-1}},\qquad
 a_{p^ih}=a_{p^i}a_h\quad (i\ge1,\ (h,p)=1).
\]
Weight one adds a finite set.

For \(N<5\), apply the argument at two levels \(Nq_1,Nq_2\ge5\)
for distinct auxiliary primes \(q_i\nmid Np\). The proof at such
levels uses only eigenvectors and the old space at \(p\). At level
\(Nq_i\) take a stabilization from \(f(q),f(q^{q_i})\) at \(q_i\),
retaining all coefficients prime to \(q_i\). Equivalently only ask
for the operators away from \(q_i\) there. The two finite lists of
restricted systems together determine the expansion by multiplicativity
at coprime indices. This proves KRG1.

## A globally reducible example

At level one and \(p=691\) the residual system of \(\Delta\)
is \(1\oplus\omega^{11}\), so (1) holds with \(a=10,b=0\).
Indeed the normalized level-one Eisenstein series satisfy
\(691(E_4^3-E_{12})=432000\Delta\), by their first coefficients
and the one-dimensional cusp space. Since
\(691E_{12}=691+65520\sum_{n\ge1}\sigma_{11}(n)q^n\), reduction
gives Ramanujan's congruence, hence the residual assertion by
good Frobenius comparison.

This example persists through all weights \(12+690t\), \(t\ge0\).
The series \(E_{690}\) is \(691\)-integral and congruent to one.
Indeed the Bernoulli recursion
\(\sum_{i=0}^n\binom{n+1}{i}B_i=0\) for \(n\ge1\)
gives integrality through \(n=689\) and
\(691B_{690}\equiv-1\bmod691\), so use the Fourier multiplier
\(-1380/B_{690}\). The form \(\Delta E_{690}^t\) reduces to a
nonzero eigenvector for all good primes by the Fourier Hecke formula.
Use the lattice of forms integral in their \(q\)-expansions, so
reduction embeds into series. The corresponding local factor of the
finite integral good Hecke algebra acting on this lattice is
nonzero and torsion-free, hence survives in characteristic zero.
The full Hecke algebra preserves this nonzero summand, so a
simultaneous eigenform there gives the asserted residual system.
All level-one cusp eigenforms are new. KRG1 thus applies
at every precision across an unbounded set of weights with globally
reducible residual representation.

## A fixed level for infinitely many primes

Let \(F=\mathbb Q(\sqrt{-7})\). Its class number is one by the
Minkowski bound \(2\sqrt7/\pi<2\), and its units are \(\pm1\).
Thus \((\alpha)\mapsto\alpha^4\) gives a conductor-one Hecke character.
By the Hecke–Shimura theorem in
[Schütt, v5, Theorem 1.4](https://arxiv.org/pdf/math/0511228v5#page=3)
the ideal theta series is a weight-five newform of level seven with
quadratic nebentypus. For \(p\ge11\) split in \(F\), reduce the ideal
character on ideals prime to \(p\) at one prime over \(p\). This
factors through the ray class group there. On local units its
Galois character has exponent four for \(\omega\) (arithmetic
Frobenius takes the ideal value, so units act by inverse fourth
power under arithmetic reciprocity), and it is unramified at
the other prime. The two conjugate characters are distinct.
Induction to \(\mathbb Q\) is absolutely irreducible, since the two
lines over \(F\) are exchanged. Its Frobenius traces at good primes
are the reduced ideal sums, zero at inert primes. Chebotarev and
Brauer–Nesbitt identify this induction with the residual system
(the determinant follows also from traces of squares). Locally
it is split with \(a=3,b=0\). Infinitely many such primes exist.
If a finite list exhausted the odd split primes other than seven,
take \(x\) divisible by twice seven and all listed primes. Then
\((x^2+7)/7>1\) has an odd prime divisor outside the list and
different from seven, at which \(-7\) is a square.

For example \(11=(2+\sqrt{-7})(2-\sqrt{-7})\). Thus the first
weight-five example at \(p=11\) has
\(a_{11}=(2+\sqrt{-7})^4+(2-\sqrt{-7})^4=-206\equiv3\bmod 11\),
as expected for an ordinary form. Its two local inertia exponents
are \(4,0\), and its two possible weights are \(\sigma_{3,0}\)
and \(\sigma_{5,4}\).

Fix the residual system for any of the split primes above.
For \(k=5+(p-1)t\), \(t\to\infty\),
its \(K\)-level cuspidal dimensions tend to infinity. Indeed the
Hom dimensions sum the \(M_\tau d_k^{\rm ur}(\tau)\) by restriction
to \(K\) and LTXZ 2.13(3),(5), with trivial determinant twist on the
target, and passing from full homology to one cusp copy costs a
factor two. Here \(M>0\) by the weight-five example. All these forms
are new at seven, since the weights are odd and level one contributes
nothing. For any fixed \(m\) and \(k-1>2m\), every eigenform with
\(v(a_p)<m\) contributes an independent stabilized line of slope
below \(m\), by (21) and linear independence of the good eigensystems
of newforms. There are at most \(B_m\) such lines.

In fact \(a_p\ne0\) throughout these weights. Otherwise (21) would
supply slope \((k-1)/2\), excluded on both ghost lists by LTXZ
Proposition 2.17(1),(3)–(5). The first \(d_k^{\rm ur}\) slopes
are at most \((k-1)/(p+1)\), their partners sum with them to
\(k-1\), the intervening slopes equal \((k-2)/2\), and the tail
starts at least at \(k-1\). Apply slope inclusion from (9).
Thus even the finite slopes in this one residual system are
unbounded.

## A reduction without residual hypotheses

**Theorem KRG4 (Separate Hecke operators suffice).**
Fix any prime \(p\) and \(N\) prime to \(p\), and any subset of the
normalized cuspidal newforms on \(\Gamma_1(N)\) across all weights.
At every literal precision \(m\ge1\)
there is a finite list of primes \(\ell\ne p\), depending only on
\(N,p,m\), such that finiteness of the values of each \(a_\ell\)
modulo \(p^m\) separately implies finiteness of the full expansions
to that precision. In particular it suffices to realize KRG3
separately for each fixed \(\ell\ne p\), uniformly in the forms
being studied. The fields, spaces and estimates can depend on
\(\ell\), and the approximations need not be simultaneous.

Here is a proof on a single tame modular curve. It is related to
the finite Hecke quotient in
[KRW §2.7, Lemma 7, Proposition 8 and Lemma 9](https://arxiv.org/pdf/1408.3249#page=12).
We use the integral cocycle matrices directly, and also bound \(T_p\)
on them. First suppose \(N\ge5\), and take \(k=d+2\ge2\).
Use the same parabolic comparison and right polynomial convention
as in the modular input. Choose \(r\) generators for \(\Gamma_1(N)\).
A cocycle is determined by its \(r\) values. For each prime \(\ell\),
the coset formula defines an integral operator on the ambient space
of \(r\) polynomials of degree at most \(d\), preserving cocycles and
coboundaries. In detail, for each generator \(\gamma\) write
\(A_i\gamma=\gamma_i A_{j(i)}\) using the left representatives
of determinant \(\ell\). The output is the sum of the values at
\(\gamma_i\) acted on by \(A_{j(i)}\), for the convention
\(c(gh)=c(g)|h+c(h)\). This follows by the cocycle identity, or
by lifting paths. Expand each \(\gamma_i\) in a fixed word in the
generators and inverses, independently of \(d\). This defines
the claimed extension also on arbitrary input tuples. In particular
the classical systems occur on a subquotient. Here \(p\) plays
no role in the choice of tame-level cosets, including for \(\ell=p\).

For \(\ell\ne p\), each of the \(r^2\) entries is the action of
a finite integral sum of matrices in \(\mathrm{GL}_2(\mathbb Z_p)\),
independent of \(d\). Reducing this sum in the group ring of
\(\mathrm{GL}_2(\mathbb Z/p^m)\) over \(\mathbb Z/p^m\) suffices
for its action to precision \(m\) in **every** symmetric degree.
Choose one prime per resulting matrix of group-ring elements. Equal
reductions induce congruent actions on the saturated subquotient
lattices. Indeed the difference divided by \(p^m\) preserves the
ambient lattice and the rational subspaces defining the subquotient.
On a common eigenvector of norm one the eigenvalues are congruent.
This includes the tame bad primes.

For \(\ell=p\), each of the \(r(p+1)\) terms on generator outputs
ends with the action of a determinant-\(p\) representative. By
integral Smith form its symmetric power has elementary divisors
\(1,p,\ldots,p^d\). Thus the ambient matrix is within valuation
\(2m\) of an integral matrix of rank at most \(R=2mr(p+1)\).
Every size \(j>R\) minor has valuation at least \(2m(j-R)\)
by multilinearity in the columns. If \(j>0\) eigenvalues have
valuation less than \(m\), counting multiplicity, the coefficient
of index \(j\) in the reverse characteristic polynomial has
valuation less than \(mj\), by the unique product of least valuation.
Consequently \(j<2R\). Every \(a_p\) visible to precision \(m\)
has all its conjugates among these eigenvalues. The monic-lift
argument following (20) proves finiteness for \(a_p\).

There are finitely many nebentypus characters. For integers \(u\) prime
to \(p\), all the powers \(u^{k-1}\bmod p^m\) are determined by
\(k-1\bmod\varphi(p^m)\). For \(u=p\) the powers
eventually vanish. Hence the prime-power recurrences and
multiplicativity determine only finitely many expansions. Add
weight one separately. For \(N<5\) use the two auxiliary levels
as above, choosing representatives away from the auxiliary prime at
each level. This proves KRG4.

Thus one possible sufficient input at any prime is the following
purely finite-dimensional estimate. For each fixed \(\ell\ne p\)
on the required classical Hecke subquotients, approximate the
single operator to accuracy \(s-O(1)\) in lattice norm by operators
split over a fixed finite extension of \(\mathbb Q_p\) into invariant
blocks of minimal polynomial degree \(O(s\log s)\) with projection
norms at most \(p^{(1-\epsilon)s}\) for some
\(\epsilon>0\). Apply (T1)–(T3) and the minimal polynomial variant.
Alternatively one can verify (T1) directly. These are **open inputs** beyond
the instances proved here. Congruence of two actions in the group
ring gives the finite list, but gives no such block splitting.

For precision \(m\), KRG3 would give a uniform bound on the degrees
of approximants to each of the finitely many required \(a_\ell\).
Apply the monic-lift argument separately at each prime, then KRG4.
Thus it suffices to establish (T1)–(T2) on forms outside KRG1,
including small primes. Union with KRG1 would give literal finiteness
and hence KRW Conjecture 1. This implication imposes no requirement
that the test blocks themselves consist of classical systems.

### Comparison with slope results

[Bergdall–Pollack, arXiv:2609.12281v2, Theorems A and B](https://arxiv.org/pdf/2609.12281#page=4)
compare the ordered slopes of local ghost series and combine global
slope lists. Theorem A orders the local slopes in opposite directions at odd
and even indices and allows ratios \(\omega^{\pm2}\) in its
generic range. Theorem B and its [§8.3 application](https://arxiv.org/pdf/2609.12281#page=47)
assume global irreducibility and exclude these ratios as well as
\(1,\omega^{\pm1}\). The slope inequalities do not bound (T5),
as the triangular example after (7) shows. For KRG1 the global
hypothesis is removed by the homology and boundary arguments,
independently of the direct-sum slope comparison.

[LTXZ §§5–6](https://arxiv.org/pdf/2302.07697#page=54) control
arbitrary minors by interpolation and cofactor expansion. The
restriction in Proposition 5.5(1) enters already in the halo
estimate (Remarks 2.9 and 5.15). For the transfer one could instead
bound the adjugate relative to the actual determinant at selected
circles, prove a divergent size bound for the resulting groups and
verify detection. A bound on the loss growing with the **position**
of a block would require a new uniformity argument. In particular
a logarithm of the slope index cannot simply be substituted for a
logarithm of the displacement depth.

## Scope of review

The proof is analytic and algebraic. No finite computation is an input.
Independent review should check the two-sided norm in (9), Taylor
coefficient bounds before substituting shifts, both degree lists
in (11), the distances to the holes in (13)–(16), the later-block
quantifier in (T1), the specialization in (T4), the component and
cusp actions including (B), and the cochain bounds in KRG4.
KRG1 still assumes \(p\ge11\) and (1). In particular it does not
settle the locally irreducible case or the exceptional inertia
differences. KRG3 and KRG4 provide sufficient conditions for further
cases. Unrestricted KRW Conjecture 1 remains open here.
