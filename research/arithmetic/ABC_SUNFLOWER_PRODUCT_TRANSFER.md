# Additive product transfers of abc sunflower tuples

A quadratic identity in the three products of the input letters
preserves the full prime powers from all roles of a sunflower tuple.
It has degree two in each input row, the first degree at which a
universal role-preserving identity can use all the rows after
normalization. In the small-budget near-saturation regime its
three residual factors each have a substantial new radical. Their
prime supports survive the primitive normalization separately.

## Universal identities with the original divisibility

Fix \(r\ge2\) and independent pairs \(x_i,y_i\), and set
\(z_i=x_i+y_i\) for \(1\le i\le r\). Write
\[
 P=\prod_i x_i,\qquad Q=\prod_i y_i,\qquad R=\prod_i z_i .
\]
Consider an identity \(\mathcal A+\mathcal B=\mathcal C\) of
polynomials over \(\mathbb Q\), multihomogeneous in the \(r\)
pairs of the same multidegree for the three outputs. Require
\(P\mid\mathcal A,\ Q\mid\mathcal B,\ R\mid\mathcal C\) in the
polynomial ring. When the degree in some pair is zero, all three
polynomials vanish. If the degree in pair \(i\) is one, write
\((\mathcal A,\mathcal B,\mathcal C)=(x_i F,y_i G,z_i H)\) with
\(F,G,H\) independent of that pair. Comparing the coefficients of
\(x_i,y_i\) gives \(F=G=H\). Thus every nonzero such output
reduces to the input row \(i\) upon dividing by the common factor.

In multidegree \((2,\ldots,2)\) the full space of identities is
\[
 \mathcal A=P(\alpha Q+\beta R),\qquad
 \mathcal B=Q(-\alpha P+\gamma R),\qquad
 \mathcal C=R(\beta P+\gamma Q),                                 \tag{SP1}
\]
with \(\alpha,\beta,\gamma\in\mathbb Q\).
Indeed, for \(i\ne j\) reduce in the ideal \((x_i,y_j)\).
Both \(\mathcal A,\mathcal B\) vanish there, while the image of
\(R\) is nonzero in the polynomial quotient domain.
The quotient \(\mathcal C/R\) therefore lies in every such ideal.
Its multidegree is \((1,\ldots,1)\). A monomial in it chooses
one variable from each pair. A mixed monomial choosing \(y_i\)
and \(x_j\) fails membership in \((x_i,y_j)\), so only \(P,Q\)
can occur. Applying the same argument in coordinates \(y_i,z_i\)
and \(z_i,x_i\) gives the spaces \(\langle Q,R\rangle\) for
\(\mathcal A/P\) and \(\langle P,R\rangle\) for \(\mathcal B/Q\).
The three polynomials \(PQ,PR,QR\) are independent, as follows
by setting \(z_i,y_i,x_i\) to zero in turn. Comparing their
coefficients yields (SP1).

With nonzero \(\alpha,\beta,\gamma\), the three outputs are positive
on all positive inputs exactly when \(\beta,\gamma>0\) and
\(-\beta\le\alpha\le\gamma\). In fact \(P/R,Q/R\) are in
\((0,1)\) and can approach either endpoint. The signs of the first
two outputs are the signs of \(\alpha(Q/R)+\beta\) and
\(\gamma-\alpha(P/R)\), and the third is their output sum.

This polynomial problem prescribes which input boundary factors
survive. The separate configuration-space classification in the
repository prescribes the entire set of allowed divisors and
yields cross ratios. The residual linear forms in the three
products in (SP1) are allowed to contribute other divisors here.
[Universal cross-ratio classification](ABC_CROSS_RATIO_FRESH_PRIME_OBSTRUCTION.md#classification-of-the-universal-identities)

## Arithmetic specialization and the common gcd

Specialize at \(r\) distinct positive primitive triples
\((a_i,b_i,c_i)\) whose full prime supports form a
[role-consistent sunflower](ABC_PRIME_SUPPORT_SUNFLOWERS.md).
Products \(P=\prod_i a_i,\ Q=\prod_i b_i,\ R=\prod_i c_i\)
are pairwise coprime. Fix positive-output parameters as above,
clearing denominators to take \(\alpha,\beta,\gamma\) integral.
Let \(\mathcal S\) be any prescribed prime pool of polynomial
height containing the primes of \(\alpha\beta\gamma\). Put
\[
 U=\alpha Q+\beta R,\qquad V=\gamma R-\alpha P,\qquad
 W=\beta P+\gamma Q,\qquad D=\gcd(PU,QV,RW).
\]
The output is the positive primitive triple \((PU,QV,RW)/D\).
For \(p\nmid\alpha\beta\gamma\) the following residues are units.

| Old prime location | Residues of the other two multipliers modulo \(p\) |
| --- | --- |
| \(p\mid P\) | \(V\equiv\gamma R,\ W\equiv\gamma Q\) |
| \(p\mid Q\) | \(U\equiv\beta R,\ W\equiv\beta P\) |
| \(p\mid R\) | \(U\equiv\alpha Q,\ V\equiv-\alpha P\) |

Thus the full old prime power survives in its own role, with any
extra power supplied by its multiplier, and does not divide \(D\).
This holds for core primes as well as private primes, with all
original valuations on the core added in the corresponding role.
For example, the rows \((3,5,8)\), \((9,7,16)\) have common
core \(\{2,3\}\) and private primes \(5\) and \(7\).
The coefficients \(\alpha=\beta=\gamma=1\) give the primitive
output \((4401,3535,7936)\), with \(3^3\mid4401\),
\(5\cdot7\mid3535\) and \(2^7\mid7936\).

Let \(g\) be the entire divisor of \(D\) supported outside
\(\mathcal S\). For any omitted slot \(i\), denote the complementary
products by \(P_i,Q_i,R_i\). Then
\[
       g\mid E_i=\gamma R_iQ_i-\beta R_iP_i-\alpha P_iQ_i.         \tag{SP2}
\]
Indeed \(P,Q,R\) and the parameters are all units modulo \(g\).
The relations \(V=W=0\bmod g\) give
\(a_i/c_i\equiv\gamma R_i/(\alpha P_i)\) and
\(b_i/c_i\equiv-\beta R_i/(\alpha Q_i)\bmod g\).
Their sum is \(1\bmod g\), which gives (SP2) with the full
prime-power divisibility. At primes outside \(\mathcal S\) and
\(PQR\), the common output divisor equals the common divisor of
the multipliers. The relation \(\gamma U=\beta V+\alpha W\)
then ensures that after division by \(D\) at most one multiplier
has positive valuation at each such prime.

## The fresh radical at near saturation

Fix \(r\), the integral parameters above, and a bound on the
polynomial height of the product of \(\mathcal S\).
For \(n=X^L\), let \(F\) have \(N\ge n^{1/3-\tau}\) distinct
positive primitive rows in \(X/2<c\le X\), with total radical at
most \(n\) and each role's radical at most \(n^{1/3+\tau}\).
Define fresh primes to exclude \(\mathcal S\) and the primes of
all original letters. For every fixed \(0<\delta<r/3\), take
\(\tau\) and fixed \(L>0\) sufficiently small. Outside at most
\(O_\varepsilon(N^r n^{-c}X^\varepsilon)\) ordered distinct
role-consistent sunflower tuples, each primitive output letter
has fresh radical greater than \(n^{r/3-\delta}\).
Here \(c>0\) and the threshold choices may depend on the fixed
parameters and \(\delta\), uniformly in the prescribed pool.

First choose a small \(\sigma>0\). The light-core argument bounds
the number of sunflower tuples with core radical above \(n^\sigma\)
by a power-smaller fraction. For \(U,V,W\), respectively, an
old prime outside the core and \(\mathcal S\) can divide that
multiplier only if its role is \(a,b,c\), respectively, by the
unit tests above. For a private prime of slot \(i\) in the
respective role, reduction of the input addition shows that it
divides the respective complementary integer
\[
 \alpha Q_i+\beta R_i,\qquad
 \gamma R_i-\alpha P_i,\qquad
 \beta P_i-\gamma Q_i .
\]
The first two are positive by the parameter bounds and
\(P_i,Q_i<R_i\). The last vanishes on \(O_r(N^{r-2})\)
complements for each \(i\). To see this, fix all but one
complementary row and use its ratio \(t=a_j/c_j\). After
division by fixed constants the equation is linear with
nonzero slope, and \(t\) identifies the primitive row.
For each nonzero complementary integer its prime support is
a fixed pool of polynomial height for the free row. The count
(EB5) removes a power-smaller fraction of tuples where that
row shares radical \(>n^\sigma\) in the pool. After these tests
each multiplier's radical on old primes outside \(\mathcal S\)
is at most \(n^{(r+1)\sigma}\).
[Light-core estimate](ABC_PRIME_SUPPORT_SUNFLOWERS.md#light-cores-at-the-small-budget-endpoint)
· [Prescribed-pool count (EB5)](ABC_EFFECTIVE_RADICAL_BUDGET.md#fixed-supports-and-polynomial-prime-prices)

Each \(E_i\) is nonzero outside \(O_r(N^{r-1})\) full tuples.
Fixing all but one complementary row \(j\), write
\(P_i/R_i=s t,\ Q_i/R_i=u(1-t)\) with \(s,u>0\).
The expression \(E_i/R_i^2\) has quadratic coefficient
\(\alpha s u\ne0\) in \(t\), and each of its at most two
roots determines at most one original row. On the retained
tuples (SP2) gives \(X^{o_X(1)}\) possible values of \(g\)
for every coordinate deletion, uniformly since the \(E_i\)
have polynomial height. If a family of bad tuples for one
multiplier has size at least \(N^r n^{-\omega}\), the
projection inequality (TN2) gives one fixed \(g\) with at
least \(N^r n^{-r\omega-o_X(1)}\) such tuples.
[Omission and divisor projection (TN2)](ABC_TENSOR_NORM_FRESH_RADICALS.md#fixing-a-common-radical-by-the-omitted-rows)

In this fibre prescribe the pool \(\mathcal S\) together with
the primes of the fixed \(g\). If the selected normalized
output has fresh radical at most \(n^{r/3-\delta}\), its raw
multiplier \(U,V\), or \(W\) has radical outside this enlarged
pool at most \(n^{r/3-\delta+(r+1)\sigma}\), by the old-overlap
bound. Each multiplier comes from an additive comparison of
two distinct role products, for example \(W=\beta P+\gamma Q\).
Use the positive integer comparison of the two scaled products
and the multiplier, rearranging for a minus sign. Its
normalizing divisor divides the product of the fixed scaling
coefficients by coprimality of the two role products. The height
is at most a constant times \(X^r\) and at least a constant
times \(X\). The comparisons containing \(R\) use \(R>X/2\),
and the comparison of \(P,Q\) uses \(\max(a_1,b_1)>X/4\).
The normalizing divisor uses only prescribed coefficient
primes and belongs to a bounded list.

Fix each letter's part supported on the enlarged pool at
height-subpower cost. The two original product caps are
\(r(1/3+\tau)\), and the third cap is
\(r/3-\delta+(r+1)\sigma\). Apply the two-cheapest-dictionary
bound (MCB2), using the uniformly polynomial height of the
fixed coefficients, to get an upper exponent
\[
 \frac r3+\frac{r\tau-\delta+(r+1)\sigma}{2}+\eta
\]
up to \(X^\varepsilon\), for arbitrarily small fixed
\(\eta>0\). This counts the input tuples as well at
height-subpower cost. The comparison and its normalizing
divisor give the two exact role products. Each has
\(X^{o_X(1)}\) ordered factorizations into \(r\) positive
integers. These determine two letters in each input row,
and addition gives its remaining letter. Taking
\(\tau,\sigma,\eta,\omega,\varepsilon/L\) sufficiently small
in terms of \(r,\delta\) makes the upper bound smaller than
the lower size of the fixed-\(g\) fibre. Summing over the
three choices of multiplier gives the asserted exception
bound. The use of MCB2 is the same linear-form mechanism as
in (GP1), with the product identities and (SP2) permitting
the simultaneous primitive normalization.
[Two-cheapest-dictionary bound (MCB2)](ABC_MULTIPLE_SHORT_COFACTOR_BOUNDARY.md#bounded-group-dictionaries-with-arbitrary-fixed-coefficients)
· [Primitive pair linear comparison (GP1)](ABC_GENERIC_PAIR_FRESH_BINARY_FORMS.md#an-ordinary-radical-floor-for-every-fixed-comparison)

The three fresh supports are disjoint by the unit coefficients
in the relation between the multipliers after normalization.
The original radical of a typical input row exceeds \(n^{1-\sigma}\) by (EB4), and the
light core removes at most \((r-1)\sigma\) from the sum of the
\(r\) normalized old radical masses. All those old primes
except the finitely many parameter primes survive in the
primitive output. Consequently, for every fixed
\(\kappa>0\), after choosing the tolerances sufficiently
small the output radical exceeds \(n^{2r-\kappa}\) outside
a power-smaller fraction of tuples. The light-core sunflower
count guarantees a full product exponent of such tuples.
The output height is at most a constant times \(X^{2r}\).
If \(c'\) is the primitive output height, then
\(\log\operatorname{rad}(a'b'c')/\log c'\) is at least
\(L(1-\kappa/(2r)+o_X(1))\) on the retained tuples. Thus any
selection retaining the full product exponent in this
fixed-parameter degree-two transfer has the same lower
threshold as \(\kappa\) tends to zero.
[Effective radical bound (EB4)](ABC_EFFECTIVE_RADICAL_BUDGET.md#counting-by-a-sublogarithmic-prime-partition-sum)
