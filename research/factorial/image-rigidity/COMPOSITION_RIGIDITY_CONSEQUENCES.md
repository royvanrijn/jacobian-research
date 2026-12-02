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

## Descent of the marked composition

Let \(K\) have characteristic zero and let \(a,H\in K[z]\) satisfy
the normalization \(a(0)=H(0)=0\), \(a'(0)=H'(0)=1\). Assume each
root of \(H'\) is a zero of \(a\), as in the aligned polynomial
[monomial–linear frame](SFC_POINTED_PENCIL_AND_CAUSTIC_DESCENT.md#1-the-actual-positive-exponent-frame).
Then every polynomial \(b\) with \(b'(0)\ne0\) satisfies
\[
 K(H,b(a))=K(H,a).
\]

Take polynomial Lüroth generators \(g,h\) for \(K(H,b(a))\) and
\(K(H,a)\), respectively, using the single-pole argument in the
[caustic proof](SFC_POINTED_PENCIL_AND_CAUSTIC_DESCENT.md#3-a-proved-nonlinear-certificate-for-genuine-pullback-descent).
Write \(g=U(h),\ a=V(h),\ H=H_0(g)\) and \(b(a)=F(g)\) with
polynomial outer functions, since a finite pole of an outer function
would lift to a finite pole of the composition. We have
\(K(U(w),V(w))=K(w)\) because \(K(g,a)=K(H,a)\).
If \(\deg U>1\), choose a critical point \(\beta\) of \(U\) in
\(\overline K\) and a preimage \(\alpha\) under \(h\). Then
\(H'(\alpha)=0\), so \(V(\beta)=a(\alpha)=0\).
In the local variable \(w-\beta\), the series \(u=U(w)-U(\beta)\)
has order \(e\ge2\). The identity
\(b(V(w))-b(0)=F(U(\beta)+u)-F(U(\beta))\) and formal inversion at
zero give \(V(w)\in\overline K[[u]]\). Thus every nonzero rational
expression in \(U,V\) over \(\overline K\) has order divisible by \(e\).
This contradicts \(w-\beta\in\overline K(U,V)\), of order one.
Therefore \(U\) is affine and the two fields coincide.

In particular the marked germ \(b(a(H^{-1}(u)))\) is rational precisely
when \(a\in K[H]\). A rational function of \(H\) that is polynomial
in \(z\) has no finite pole in the \(H\) coordinate, by surjectivity
over the algebraic closure. In a primitive aligned frame with
\(\deg H>1\), replacing \(a\) by a normalized truncation \(b(a)\)
therefore leaves a genuinely multivalued germ on the \(H\) plane.
The derivative assumption matters even for ordinary frames. For
\(c=(1,1,1/2), r=(1,2,1)\), writing \(w=z-1\) gives
\(a=(w^5-w^3)/2\) and \(H=(1-w^2)/2\). Here \(a\notin K[H]\),
whereas \(a^2\in K[H]\).

When descent does hold, write \(b(a)=F(H)\) and assume \(b(0)=0\),
\(b'(0)=1\), \(\deg b\le n\). The germ \(F\) is a normalized
polynomial self-map and is nonidentity because \(\deg a>\deg H\)
in the ordinary frame. Write \(\mathrm{CV}_{\ne0}(g)\) for the
distinct nonzero critical values of a polynomial \(g\). By surjectivity
of \(H\) and the chain rule,
\[
 \mathrm{CV}_{\ne0}(F)\subseteq \mathrm{CV}_{\ne0}(b\circ a)
 \subseteq \mathrm{CV}_{\ne0}(b)\cup
   \bigl(b(\mathrm{CV}_{\ne0}(a))\setminus\{0\}\bigr).
\]
Under Barez's perturbation in Lemmas 2.1 and 3.1 the origin is fixed
and repelling, so the basins of the split attracting fixed points
cannot contain the critical value zero. Thus in the descended case
\[
 \operatorname{ord}_0(H-b(a))=\operatorname{ord}_0(u-F(u))
 \le n+\#\mathrm{CV}_{\ne0}(a)\le n+s.
\]
The last inequality follows from \(a'=H'D\), with \(\deg D=s\)
and the roots of \(H'\) mapping to zero. The same coefficient-field
embedding gives this bound in characteristic zero. Taking the degree-\(n\)
truncation of \(H\circ a^{-1}\), a zero block of \(s\) moments starting
at \(n\) would give contact at least \(n+s+1\) by the
[moment coefficient formula](SFC_MONOMIAL_LINEAR_CONTACT_BOUND.md#1-setup-and-exact-identities).
For a primitive frame with \(\deg H>1\), pursuing the pencil route
requires branch control on the normalization of the
[pointed caustic](SFC_POINTED_PENCIL_AND_CAUSTIC_DESCENT.md#6-two-precise-closing-targets-and-what-is-actually-missing).

## Maximal descent and the resulting moment windows

The derivative observable gives a maximal descent even when \(H\) is
only a formal primitive. Use the notation of the
[monomial–linear frame](SFC_MONOMIAL_LINEAR_CONTACT_BOUND.md#1-setup-and-exact-identities),
allowing all \(r_i\ge0\), and set \(Q=zP=aD/a'\).
Take a normalized polynomial Lüroth generator \(v\) of \(K(a,D)\)
and write \(a=a_0(v)\), \(D=D_0(v)\). Thus \(v(0)=0,\ v'(0)=1\)
and \(e=\deg v=[K(z):K(a,D)]\). The normalization is possible
because \(a'(0)=1\). Put \(Q_0=a_0D_0/a_0'\). The identity
\(Q_0(v)=Qv'\) rules out any finite poles of \(Q_0\), since a
preimage of a finite pole would also be a pole. Its degree is
\(1+s/e\), from \(\deg(Qv')=s+e\), and \(Q_0(0)=0\), \(Q_0'(0)=1\).

Each root \(\beta\) of \(Q_0\) lies in \(K\). Indeed, at any
preimage \(\alpha\) of local degree \(l\) under \(v\), a root of
multiplicity \(p\) gives \(\operatorname{ord}_{\alpha}Q=lp-(l-1)\ge1\).
The polynomial \(Q\) splits over \(K\), so \(\alpha\in K\)
and \(\beta=v(\alpha)\in K\). Also every root of \(a_0\) is a
root of \(Q_0\): lift it to a root of \(a\) and use that \(Q\)
vanishes there. Since \(a_0(0)=0,\ a_0'(0)=1\), the nonzero
roots of \(Q_0\) with multiplicities \(p_\beta\) specify coefficient
groups \(1/\beta\) of an ordinary frame. Allocate the multiplicity
of each such root of \(a_0\), possibly zero, among the \(p_\beta\)
variables as nonnegative exponents. The resulting frame has
support \(s_0=s/e\), and its polynomials \(a,Q,D\) are
\(a_0,Q_0,D_0\). Its field \(K(a_0,D_0)=K(z)\) is primitive
because \(v\) generates the original field.

The normalized local inverses give
\(D(a^{-1}(t))=D_0(a_0^{-1}(t))\), so all normalized moments
are preserved. This also preserves the formal series \(H(a^{-1})\),
by integrating its derivative with constant term zero. The exact
algebraic degree of the derivative observable is \(\deg a/e\).
If \(H\) is polynomial, \(H'=(a_0'/D_0)(v)v'\) implies that
\(a_0'/D_0\) has no finite pole. A pole of order \(j\ge1\) would
give a pole of order \(l(j-1)+1\) after the derivative pullback
at a preimage of local degree \(l\). Thus the seed has polynomial
primitive \(H_0\) and \(H=H_0(v)\). Conversely \(D=da/dH\)
belongs to \(K(a,H)\) by extension of the derivation \(d/dH\)
to a finite separable extension. Hence \(K(a,D)=K(a,H)\) in
this case, agreeing with the polynomial caustic descent.

For any such seed let \(d_r=\deg\operatorname{rad}(D_0)\), and let
\(T_0\) count the finite zeros and poles of \(H_0'\) outside
\(\operatorname{rad}(D_0)\). Applying the
[reduced divisor bound](SFC_REDUCED_DIVISOR_CONTACT_BOUND.md#1-exact-statement)
to the seed gives a nonzero moment in every window starting at \(n\)
of length \(d_r+(n-1)(d_r+T_0-1)\). This is at most
\((2s_0-1)n-s_0+1\).
Theorem A of the [algebraic window bound](SFC_ALGEBRAIC_UNIFORM_WINDOWS.md)
also gives the fixed length
\(d_0(s_0-\lceil s_0/d_0\rceil)+s_0d_0(d_0+1)/2\) with
\(d_0=\deg a_0\), including nonpolynomial primitives and every
positive start. If the derivative observable is rational, then
\(e=\deg a\) and \(a_0=z\). All seed exponents are then zero,
and the first-order equation for \(1/P_0(t)\) in Section A.6
of that proof gives the number of distinct seed coefficient
values as a valid window, even with repeated coefficients.

In the polynomial case let \(d_0=\deg a_0\) and let \(c_*\)
count distinct nonzero critical values of \(a_0\). These are
exactly the nonzero critical values of the original \(a\).
The chain rule gives the inclusion in both directions since \(v\)
is surjective over the algebraic closure and its critical points
are roots of \(H'\), hence map to zero under \(a\).
If \(H_0\) is affine, the descended Barez bound above gives a
nonzero moment in every \(c_*\)-term window. If \(H_0\) is nonlinear,
zero is a critical value of \(a_0\), as a root of \(H_0'\)
is a critical point mapping to zero. Theorem B of the
[trace-centered bound](SFC_ALGEBRAIC_UNIFORM_WINDOWS.md#b1-a-trace-centered-polynomial-observable-bound)
then has \(m=\epsilon=0\) and \(c-1=c_*\) on the seed.
It gives a nonzero moment in every window of length
\(c_* q(q+1)/2\), where \(q\le d_0-1\) is the order of the
minimal scalar differential operator there. The bounds apply
over every characteristic-zero field by embedding the finitely
generated coefficient field in \(\mathbb C\). In particular
the original \(s\)-term window holds at every start if
\(s\ge c_* d_0(d_0-1)/2\), which holds whenever
\(e\ge d_0(d_0-1)/2\) since \(c_*\le s_0\).

For the full polynomial family, proving the open sharp contact
bound for primitive aligned pairs with nonlinear \(H\) would
therefore give the sharp support-size windows. A hypothetical
failure descends to a failure at the seed's own support size,
as \(s_0\le s\) and the normalized moment sequence is unchanged.
For a nonpolynomial primitive, the same descent reduces the
support but still requires a sharp bound for the rational derivative
observable.
