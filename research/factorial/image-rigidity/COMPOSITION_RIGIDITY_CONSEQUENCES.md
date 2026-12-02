# Polynomial composition rigidity and its consequences

Liqsweep's *Polynomial composition rigidity via critical values* is deposited by
Sayed Barez as Hexagon 2611.01318v1. Lemmas 2.1 and 3.1, Theorem 1.2 and
Corollary 5.1 give the same argument as the pinned Typst source already checked
in [the internal critical-value proof](RIGIDITY_CRITICAL_VALUES.tex).
The attracting-basin proof uses a bounded full basin and inverse branches over a
simply connected disk. For \(F(z)=z+cz^{k+1}+O(z^{k+2})\), the nonzero fixed
points of \((1+\delta^k)F\) have multiplier \(1-k\delta^k+O(\delta^{k+1})\),
so their distinct basins supply at least \(k\) distinct critical values of \(F\).
The chain rule gives the composition bound with the sum of the actual
critical-value counts. These proofs apply over \(\mathbb C\), and the algebraic
contact and inverse-coefficient statements descend to every characteristic-zero
field by embedding the finitely generated coefficient field in \(\mathbb C\).
The deposit reports a Lean development in its provenance. That development and
its assumptions were outside this written proof check.
[Hexagon deposit](https://hexagonmath.org/2611.01318v1).
[Versioned proof](https://hexagonmath.org/pdf/2611.01318v1).

## Two-factor rigidity

For \(m,n\ge 1\), let \(a=z+\sum_{i=1}^{m}a_i z^{i+1}\) and
\(b=z+\sum_{j=1}^{n}b_j z^{j+1}\). If \(a\circ b=z+O(z^{m+n+2})\),
the contact bound forces \(a\circ b=z\), since a nonidentity composition has
contact order at most \(m+n+1\). Degree multiplicativity and the normalizations
then force \(a=b=z\). This is Corollary 1.3, Furter's \(R(m,n)\) for every
pair. The inverse formulation in the internal proof indexes the window by its
first inverse coefficient, and remains valid for an affine truncation.

The finite \(R(3,n)\) certificate project states \(1\le n\le299\)
in Theorem 1 of its version 0.1.0 manuscript, using exact special fibers.
It identifies \(n=d-1\) for the block \(g_{d,3},g_{d+1,3},g_{d+2,3}\)
of inverse coefficients. The analytic route gives the characteristic-zero
radical equality for every \(d\ge2\), independently of the certificates.
The three forms have weights \(d,d+1,d+2\) in a polynomial ring with
variable weights \(1,2,3\), so the origin-only zero set gives a weighted
complete intersection of length \(\binom{d+2}{3}\) and socle weight \(3d-3\).
This does not require the proposed Euler–socle identity or availability of
good reductions at a prescribed prime.
[Finite manuscript, Theorem 1 and Lemma 2](https://github.com/ipitchford/furter-r3-through-299/blob/main/manuscript/paper.md).
[Versioned finite deposit](https://doi.org/10.5281/zenodo.21939362).

## Finite flat composition map and sharp contact

Write \(a\circ b=z+\sum_{j\ge1}c_jz^{j+1}\) and \(M=m+n\).
In Corollary 6.1, \((a_i,b_j)\mapsto(c_1,\ldots,c_M)\) is a finite
flat surjection of degree \(\binom{m+n}{m}\) over \(\mathbb C\).
The normalized coefficients have positive weights \(\mathrm{wt}(a_i)=i\)
and \(\mathrm{wt}(b_j)=j\), and \(c_j\) has weight \(j\). Two-factor rigidity
gives a zero-dimensional homogeneous quotient by \(c_1,\ldots,c_M\).
Lifts of a homogeneous basis generate the polynomial source ring over
\(\mathbb C[c_1,\ldots,c_M]\) by induction on weight. Finiteness and dimension
then give algebraic independence of the \(M\) generators. The source ring is
Cohen–Macaulay, so these parameters form a regular sequence. The Hilbert
series of the quotient shows the graded generating map is an isomorphism,
of rank \(\binom{m+n}{m}\) by taking the limit at weight variable \(1\).
Every fiber has that scheme length. Separability in characteristic zero
gives that many distinct points over geometric points of a dense open.

For Corollary 6.2, the fiber at \((0,\ldots,0,1)\) supplies contact \(M+1\).
The upper bound then forces both degrees to attain their caps \(m+1,n+1\).
Degree-one cases follow by taking the identity as the corresponding factor.

## Length-two multidegree closures

Furter's published Theorem B on p. 183 (proof in §4) assumes precisely
\(R(m,n)\) over \(\mathbb C\) and concludes that the ind-Zariski closure of
the stratum \(G_{(m+1,n+1)}\) in \(\mathrm{Aut}(\mathbb A^2_{\mathbb C})\)
is the union of all \(G_e\) with \(e\preceq(m+1,n+1)\). Consequently, for
\(d_1,d_2\ge2\), the closure is the union of the affine stratum, the
singleton strata \((s)\) for \(2\le s\le d_1+d_2-1\), and all pair strata
\((u,v)\) for \(2\le u\le d_1\) and \(2\le v\le d_2\), as in Corollary 7.2.
The order permits componentwise decrease and replacing adjacent entries
\(p,q\) by \(p+q-1\). Both operations preserve or decrease the sum of entries
minus the length, giving the singleton cutoff. In Furter's Lemma 4.4, if either top triangular
coefficient of the constructed arc vanishes, adding a sufficiently high
positive power of the arc parameter to that coefficient preserves the
limit and puts the generic arc in the exact-degree stratum. The composed
coordinates are polynomial expressions in finitely many Laurent coefficients,
so the added terms can all be made to have positive valuation.
This is the two-entry closure formula. A general equality for higher-length strata fails even in
length three, as Furter notes in the discussion preceding Theorem B.
[Furter's published article](https://doi.org/10.1112/jlms/jdu064).
[Full text](https://deserti.perso.math.cnrs.fr/biblio/Furter_polynomialcompositionrigidityandplanepolynomialautomorphisms.pdf).

## Factorial windows and simplex Taylor coefficients

For each \(r\ge1\) and \(\mu\in\mathbb C^r\setminus\{0\}\), put
\(f=(\prod_{i=1}^r X_i)\sum_{i=1}^r\mu_i X_i\), and let \(s\) be the number
of nonzero \(\mu_i\). Every block of \(s\) consecutive positive integers
contains a \(k\) with \(\mathcal L(f^k)\ne0\), where
\(\mathcal L(X^\alpha)=\prod_i\alpha_i!\).
Barez's Corollary 8.2 applies Edo–van den Essen's Theorem 2.25(5).
Their Lemmas 2.26–2.27 identify the inverse coefficients with factorial
moments up to nonzero scalars and remove inactive variables with factors
\((k!)^{r-s}\). This gives the actual term count \(s\). The internal
critical-value note also derives the stronger window using the number of
distinct critical values of \(z\prod_i(1-\mu_i z)\).
[Edo–van den Essen, Theorem 2.25 and its proof](https://arxiv.org/pdf/1304.3956v2).

Long–Le Blanc, Paper VI, Hexagon 2612.00058v2, §8.1 Corollary 8.7,
uses this window for \(P(z)=\int_{\Delta_{r-1}}\exp(z f(t))\,dt\),
where \(dt\) is the standard barycentric measure of mass \(1/(r-1)!\).
Homogeneity and the Dirichlet moment formula give
\(P^{(k)}(0)=\mathcal L(f^k)/\Gamma((r+1)k+r)\), so the window carries
over to the Taylor coefficients. This agrees with equation (2) of the
internal note, where the uniform Dirichlet measure has mass one.
For \(r=2,\ \mu=(1,-1)\), interchanging the coordinates kills every odd
moment, and every even moment is positive. All-start windows thus allow
infinitely many zeros. This result concerns the product-times-linear family
and supplies no general factorial-window or arbitrary-simplex nonvanishing
implication.
[Long–Le Blanc, Paper VI v2](https://hexagonmath.org/2612.00058v2).

The [common-power transfer](POWER_DIAGONAL_LINEAR_SFC_TRANSFER.md) also
proves every support-size window when all monomial exponents are a common
positive integer. The [weighted radial transfer](WEIGHTED_RADIAL_LINEAR_SFC_TRANSFER.md)
covers proportional exponents and matching positive integer Gamma shapes.
For unequal exponents with the ordinary factorial functional, the
[monomial–linear contact bound](SFC_MONOMIAL_LINEAR_CONTACT_BOUND.md)
uses \(H\circ a^{-1}\) with a generally nontrivial primitive \(H\).
The inverse rigidity theorem alone does not give the sharp support-size
window at every start for that wider family.
