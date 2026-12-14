# Counting rational primes of nonordinary reduction with real multiplication

Let \(K\) be a real quadratic field and \(A/K\) an abelian surface with
a unital embedding \(K\hookrightarrow\operatorname{End}^0_K A\).
Both occurrences of \(K\) matter. A prime inert in the base field is
also inert in the multiplication field. Assume \(A\) is **not of CM
type** over \(\overline K\), i.e. its geometric rational endomorphism
algebra contains no commutative étale algebra of dimension four.

For \(t=\mathrm{split},\mathrm{inert}\) let \(B_t(X)\) count rational
primes \(p\le X\) of type \(t\) for which at least one place of \(K\)
above \(p\) fails to give good ordinary reduction. For large \(X\) put
\[
 E(X)=\frac{\log X}{(\log\log X)^2\log\log\log X}.
\]

**Theorem (rational primes).** With constants allowed to depend on the surface,
\[
 B_t(X)\ll_A \frac{\operatorname{Li}(X)}{E(X)^{\beta_t}},
 \qquad \beta_{\rm split}=\tfrac14,\quad \beta_{\rm inert}=\tfrac27 .
\]
In particular the total is \(O_{A,\epsilon}(X/(\log X)^{5/4-\epsilon})\)
for every \(\epsilon>0\). Under Serre's GRH hypothesis for the finite
levels of the two representations below one may replace \(E(X)\)
by \(\sqrt X/(\log X)^2\).

[Sawin, Theorem 2.1](https://www.numdam.org/item/10.1016/j.crma.2016.01.025.pdf)
uses the normalized middle coefficient to count prime ideals. The
degree-two places up to norm \(X\) see only \(p\le\sqrt X\). We count
the split primes over \(K\), then switch to a representation over
\(\mathbf Q\) for the inert primes. At the latter primes a failure
forces finite order in a projective group. This saves more than a
single equation. The proof allows isogenies between the constituents
and between the two conjugate surfaces.

## The counting input

Use [Serre, §§3–5, Theorems 8, 10 and 12, (65), (67), (100)–(102R)](https://www.numdam.org/item/PMIHES_1981__54__123_0.pdf).
For a compact \(\ell\)-adic Lie image \(G\) of dimension \(N>0\)
of a number field Galois group, unramified outside finitely many
places, take a nonempty closed conjugation-invariant subset \(C\)
of Minkowski dimension at most \(d<N\) in Serre's sense. Write
\[
 r=\inf_{g\in C}\operatorname{rank}(\operatorname{Ad}g-1)
   \quad\text{on }\operatorname{Lie}G.
\]
The bound for unramified prime ideals of norm at most \(X\) mapping
into \(C\) is the displayed bound with exponent
\((N-d)/(N-r/2)\). A closed analytic locus of local dimension at
most \(d\) has the required dimension bound. We use only finite
unions. The representations below come from Tate modules by passage
to quotients and induction through a finite extension, so have the
required finite ramification.

For comparison, the [earlier density criterion](CM_NEWTON_QUARTER_DENSITY.md#a-density-argument-for-rational-primes)
already gives exponent \(1/21\) in its own setting. Its compact
induced image has dimension at most \(2\cdot11-1=21\) by the common
similitude. On each component either failure lies in the finite
union of normalized middle-coefficient levels there. The union is
conjugation invariant and analytic, with empty interior since any
open subgroup has the same connected Zariski closure. Hence it has
dimension at most \(N-1\). Take the weaker \(r=0\) estimate.
This route needs the earlier component and local tests, with no
extra real multiplication assertion. The following proof uses real
multiplication directly and dispenses with the two special-fiber
tests and uniform open image.

## The projective Lie algebras

Choose an auxiliary odd prime \(\ell\) inert in \(K\). Put
\(F=K\otimes\mathbf Q_\ell\), a field. The rational Tate space is
a two-dimensional \(F\)-space. Its two planes after scalar extension
are orthogonal symplectic planes for a suitable polarization over
\(K\). Indeed, for \(K=\mathbf Q(\sqrt a)\), \(a>0\) integral,
and \(T\) the action of \(\sqrt a\), replace any polarization
\(\lambda\) by \(a\lambda+T^\vee\lambda T\), clearing denominators.
It is a polarization making \(T\) self-adjoint by \(T^2=a\).
The determinant on each plane is the cyclotomic character.
Write \(\rho:G_K\to\mathrm{PGL}_2(F)\) for the projective action,
where \(G_K\) is the absolute Galois group.

**Lemma (projective factors).** For \(\rho\) and for the pair
of \(\rho\) and its conjugate by a lift of the nonidentity automorphism
of \(K\), the Lie algebra of the compact image over
\(\overline{\mathbf Q}_\ell\) is a product of \(m\) copies of
\(\mathfrak{sl}_2\), diagonally embedded on disjoint blocks of
the two or four coordinates, up to conjugacy. Thus \(1\le m\le2\)
or \(1\le m\le4\), respectively.

**Proof.** Pass to a finite extension defining the geometric
endomorphisms and making the algebraic monodromy connected.
This preserves the compact Lie algebra. By Faltings
([Milne, IV §§1–2 and §8](https://www.jmilne.org/math/CourseNotes/AV.pdf))
the representation is semisimple and its commutant is the geometric
endomorphism algebra with scalars extended. The connected algebraic
group is reductive since it acts faithfully and semisimply.
If one plane is reducible both are, since the two embeddings of
\(F\) are conjugate over \(\mathbf Q_\ell\). Then all four lines
can be diagonalized simultaneously and the commutant contains all
diagonal matrices. In particular there is an endomorphism with
four distinct eigenvalues, already in the rational algebra since
the discriminant condition is open and rational points of a vector
space are Zariski dense. Its characteristic polynomial is rational
by the Betti realization, so it generates a four-dimensional étale
algebra. This contradicts the hypothesis.

An irreducible connected reductive subgroup in dimension two
projects onto \(\mathrm{PGL}_2\), since a proper connected subgroup
there is solvable. The projection of the compact Lie algebra is
stable under this whole projective group by Zariski density.
It is nonzero, since a compact image of Lie dimension zero is
finite. Simplicity gives the full Lie algebra in each coordinate.
A subalgebra surjecting to every simple factor has the asserted
form by induction. The kernel of forgetting the last factor is
an ideal in that factor. If zero, the last projection is a
surjection from the previous product, hence an isomorphism on
one factor and zero on the others. If full, the new factor is
independent. Automorphisms of \(\mathfrak{sl}_2\) are inner,
as one sees by choosing a basis for a standard triple in the
two-dimensional representation. \(\square\)

## Split primes

At a good degree-one place away from \(\ell\) let the polynomial be
\(X^4-a_pX^3+cX^2-pa_pX+p^2\). The two plane traces \(t_i\)
give \(c=2p+t_1t_2\). Use the usual Weil bounds, semisimplicity
of finite-field Frobenius and slope multiplicities
([Milne, I §10 and II §§1–2](https://www.jmilne.org/math/CourseNotes/AV.pdf)).
Nonordinarity implies \(p\mid c\) by the Newton polygon. On the
projective image use the regular function
\[
 P(g)=\prod_{i=1}^2\frac{\operatorname{tr}(g_i)^2}{\det(g_i)}
      = (c/p-2)^2
 \quad\text{at this Frobenius}.
\]
It is independent of the lifts of the projective matrices. At failure
it belongs to \(\{0,1,4,9,16\}\) since \(|t_i|\le2\sqrt p\).

Here \(N=3m\) with \(m\le2\). The connected algebraic projective
group is the full product or a diagonal after conjugation. Indeed
the product case follows by dimension, and in the diagonal case
the entire image normalizes the diagonal Lie algebra, whose normalizer
in the product is the diagonal by faithfulness of the adjoint action.
In either case \(P\) is nonconstant already on the diagonal and no
level contains a compact open subset. Thus a level has dimension
at most \(N-1\).

At levels other than 16 neither coordinate can be the identity,
since the two are conjugate under scalar extension and
\(P(1)=16\). Each nonscalar matrix has a two-dimensional matrix
centralizer, leaving one dimension in the projective Lie algebra.
Hence \(r=2m\), giving exponent \(1/(2m)\ge1/4\).
At level 16 for a Frobenius both traces must attain the Weil bound.
Semisimplicity then makes both matrices scalar, so count just the
identity, of dimension zero and exponent one. Counting all prime
ideals meeting these tests bounds the rational split primes with
even one failure.

## Inert primes

At a good inert prime the geometric étale rational \(p\)-Tate
module of the reduction has dimension equal to its \(p\)-rank.
If nonzero it is a vector space over \(K\otimes\mathbf Q_p\)
by specialization of the unital endomorphism action. The rank
is therefore zero or two. In the nonordinary case it is zero.
Slope symmetry and divisibility of slope multiplicity by the
reduced denominator force all four slopes to be \(1/2\).
Indeed any slope strictly between zero and \(1/2\) and its
complement would require at least six dimensions.

Thus the roots of the Frobenius polynomial over \(\mathbf F_{p^2}\)
have valuation one at every prime over \(p\), with \(v(p)=1\).
They are units away from \(p\) by the Weil pairing. Every ratio
is an algebraic unit of absolute value one in every embedding,
hence a root of unity by Kronecker's argument (the monic integral
polynomials of all its powers have bounded coefficients and degree).
The splitting field of a quartic has degree at most 24. Put
\(M=\operatorname{lcm}\{n:\varphi(n)\le24\}\). Semisimplicity now
gives projective order dividing \(M\).

Use the induced projective action of \(G_{\mathbf Q}\) in
\(\mathrm{PGL}_2(F)^2\rtimes S_2\). Explicitly choose representatives
\(s_i\) for the two cosets modulo \(G_K\). The arrow from \(i\)
to \(j\) for \(\gamma s_iG_K=s_jG_K\) is
\(\rho(s_j^{-1}\gamma s_i)\). At an inert prime a rational
Frobenius exchanges the two spaces. Its square on each is the
corresponding local Frobenius, up to conjugacy. Thus every inert
failure has image in \(C=\{g:g^{2M}=1\}\) of the compact induced
image, away from the finite exclusions.

**Lemma (finite order locus).** In this induced image the counting
exponent for \(C\) is at least \(2/7\).

**Proof.** Here \(N=3m\) with \(m\le4\) by restriction to \(G_K\).
An element of \(G_K\) preserves the support of each simple ideal
in the four coordinates. Hence the permutation on the ideals
by any \(g\) has cycles of length at most two. Each cycle contributes
at least one fixed dimension to \(\operatorname{Ad}g\). Indeed a
fixed vector is prescribed by a vector fixed by the composite
around the cycle, an inner automorphism of \(\mathfrak{sl}_2\).
Thus the fixed dimension \(h\) is at least \(m/2\).

On \(C\), \(h\) is the trace of the averaging projector
\((2M)^{-1}\sum_{a=0}^{2M-1}(\operatorname{Ad}g)^a\).
It takes finitely many values continuously, so its strata in
\(C\) are compact and relatively open. Up to translations the
differential of the power map is the same sum without the
normalizing factor. Its rank is \(h\). The implicit function
theorem bounds the local dimension of each stratum by \(N-h\)
(use \(h\) independent equations). This gives \(d=N-h\) and
\(r=N-h\) in Serre's theorem, and
\[
 \frac{2h}{N+h}\ \ge\ \frac{2(m/2)}{3m+m/2}=\frac27 .
\]
This proves the lemma and completes the rational-prime theorem.
\(\square\)

## Simultaneous consequences

**Corollary (avoiding bad prime factors).** For any fixed finite
list of such surfaces, possibly over different real quadratic fields,
let \(\mathcal B\) be the union of the rational bad sets, including
bad reduction. Then
\[
 \sum_{p\in\mathcal B}\frac1p<\infty,\qquad
 \operatorname{dens}\{n\ge1:\ p\mid n\Rightarrow p\notin\mathcal B\}
    =\prod_{p\in\mathcal B}(1-1/p)>0 .
\]
Serre’s Corollary 2 to Theorem 10 already gives convergence.
Here partial summation gives a reciprocal tail
\(O_\epsilon((\log X)^{-1/4+\epsilon})\) for \(0<\epsilon<1/4\).
The finite products give the densities after truncation by the
Chinese remainder theorem. The upper density of the remaining
multiples is bounded by the reciprocal tail. One may exclude
any additional fixed finite set of primes.

**Corollary (Taylor prefixes).** Use either
[quotient family](CM_NEWTON_PADE_TERMINATION.md#the-two-quintics-and-their-equations)
at a fixed regular \(K_D\)-center \(b\) with \(U(b)V(b)\ne0\),
excluding only the [CM center for 13](CM_NEWTON_CM_CENTERS.md).
For either label take the slope-one Taylor series \(Z\) and
\(c_m=b^{m-1}z_m\) of the
[local denominator calculation](CM_NEWTON_QUARTER_DENSITY.md#smaller-primes).
Omit the fixed exceptional primes there, including those where
\(b\) is a nonunit at some place. With \(v(p)=1\),
\(\nu_v=[K_v:\mathbf Q_p]/2\), the logarithmic denominator
of a prefix satisfies
\[
 \sum_{p\text{ of type }t}\sum_{v\mid p}\nu_v\log p\
 \max_{0\le m\le N}\{0,-v(c_m)\}
 =\frac N2+O_b\!\left(\frac{N}{E(N)^{\beta_t}}\right).
\]
In all it is \(N+O_b(N/E(N)^{1/4})\).
The count of primes where some eligible Taylor block vanishes
or the first pole fails, at any place and for either label, is
also bounded by the corresponding rational-prime estimate.

**Proof.** The [CM calculation](CM_NEWTON_CM_CENTERS.md) supplies
the real multiplication and non-CM hypotheses. At good ordinary
places the [fixed-center tests](CM_NEWTON_PADE_TERMINATION.md#divisibility-away-from-the-singularities)
and [first pole formula](CM_NEWTON_QUARTER_DENSITY.md#smaller-primes)
give \(v(c_p)=-1\) and a nonzero block \(z_n,\ldots,z_{n+j+1}\)
modulo the place for every \(k_j<n\le p-j-2\). For the short
label take \(j=2\) at split primes and \(j=1\) at inert primes.
The prefix bound \(\lfloor\log_p(2N)\rfloor\) costs
\(O(\sqrt N\log N)\) through \(\sqrt{2N}\), and at most one
power above that cutoff. Primes above \(N\) cost zero by the
recursion. Between the cutoff and \(N\) the weights sum to one
over every retained prime, and missed contributions are bounded
by \(B_t(N)\log N\). The fixed quadratic Chebotarev estimate
([Serre, §2](https://www.numdam.org/item/PMIHES_1981__54__123_0.pdf))
and partial summation give \(N/2\) per type with error smaller
than any fixed logarithmic saving. This proves the assertion.
\(\square\)

These conclusions are pointwise. They give no effective uniform
constant in the center, no assertion about an infinite intersection,
and no estimate for a single failed label in the independent
real cubic threefold question. The prefix uses a maximum over
orders. A single short block has different denominator support.
