# Minimal Gaussian-moment failures in three real variables

## 1. Scope and the first classified island

Let \(X,Y,T\) be independent standard real Gaussians and put

\[
 Z=\frac{X+iY}{\sqrt2},\qquad W=\frac{X-iY}{\sqrt2}.
\]

Then

\[
 \mathbb E(W^rZ^sT^q)
 =\delta_{r,s}r!\,\mathbb E(T^q).
\]

Long's witness is

\[
 P=W+WZ-T^2-\frac32ZT^2-\frac12Z^2T^2.
\]

In circular coordinates the unique five-term quartic failure up to complex
orthogonal equivalence and scaling is the displayed witness. The current
[dimension-degree manuscript](../../../results/gaussian-boundary/manuscript.tex)
separately proves that every pure ternary cubic is safe, giving global
degree-four minimality for a failure. That manuscript is unpublished and
awaits independent mathematical review. Sections 7–8 classify every five-term quartic failure in a circular
frame. [FT](GAUSSIAN_FOUR_TERMS_ALL_DEGREES.md) handles four terms in every degree. Denser quartics remain open.

Consider the rank-one quadratic ansatz

\[
 P=W h(Z)+v(Z)T^2,\qquad
 h(Z)=1+aZ,\quad
 v(Z)=b_0+b_1Z+b_2Z^2.                         \tag{1}
\]

The coefficient of \(W\) has been normalized to one.  The chart \(a\ne0\)
is the first chart in which the circular pair and the real Gaussian genuinely
interact.

> **Theorem 1 (rank-one classification).**  On \(a\ne0\), the following are
> equivalent:
>
> 1. \(\mathbb E(P^m)=0\) for every \(m\ge1\);
> 2. \(\mathbb E(P^m)=0\) for \(m=1,2,3\);
> 3.
>    \[
>    b_0=-a,\qquad b_1=-\frac32a^2,\qquad
>    b_2=-\frac12a^3.                              \tag{2}
>    \]
>
> Every such polynomial is a GMC failure, since
> \[
> \mathbb E(ZP^m)=m!a^{m-1}\ne0\qquad(m\ge1).       \tag{3}
> \]
> It has exactly five monomials and total degree four.  Consequently five
> terms and degree four are minimal **inside (1)**.

The exact checker is
[`verify_three_real_gmc_rank_one_classification.py`](../scripts/verify_three_real_gmc_rank_one_classification.py).

## 2. Bounded sparse exclusion

The rank-one result extends to every small support in a Gaussian circular
frame.

> **Theorem 2 (bounded sparse exclusion).**  Let
> \[
> P=\sum_{s\in S}c_sW^{i_s}Z^{j_s}T^{k_s},
> \qquad i_s+j_s+k_s\le4,\qquad |S|\le4.            \tag{4}
> \]
> If \(\mathbb E(P^m)=0\) for every \(m\ge1\), then \(P\) satisfies GMC:
> for every polynomial \(Q\),
> \(\mathbb E(QP^m)=0\) for all sufficiently large \(m\).
> Consequently a failure of degree at most four requires at least five
> monomials in this circular Gaussian frame; Long's five-term quartic
> attains this support bound. This simultaneous bounded exclusion alone
> does not establish product-order Pareto minimality, because a denser
> cubic lies outside its support bound.

The exhaustive exact checker is
[`verify_three_real_gmc_sparse_pareto.py`](../scripts/verify_three_real_gmc_sparse_pareto.py).
It enumerates all \(59{,}535\) raw supports with at most four terms in
\(\mathcal M_4\), quotients by \(W\leftrightarrow Z\), rejects supports
having a moment with a unique coefficient monomial, and computes the
remaining saturated moment ideals over \(\mathbb Q\).

For four-term supports, \(5{,}718\) active coefficient-torus ideals reach the
exact Gröbner pass.  Moments through order \(20\) leave three supports.
Orders \(21\) through \(24\) remove two finite-cutoff artifacts.  Across all
term counts, the genuine active survivors are the following three families,
plus their \(W/Z\) reflections and coefficient rescalings:

\[
\begin{array}{c|c|c}
\text{support}&\text{coefficient condition}&\text{interpretation}\\ \hline
\{T,Z,W\}&1+2ab=0&\text{isotropic linear form}\\
\{Z,WT,W^3\}&P=Z+aWT-\frac12a^2W^3&
 \text{Gaussian triangular shear of }Z\\
\{ZT,Z^2,WT,W^2\}&
 P=ZT+aZ^2+\frac1{2a^2}WT-\frac1{4a^3}W^2&
 \text{orthogonal product with an isotropic factor}.
\end{array}                                        \tag{6}
\]

The second family is

\[
 P=\exp(-aW D)(Z),\qquad
 D=W\partial_T-T\partial_Z.                         \tag{7}
\]

Here \(D(2WZ+T^2)=0\), \(D(W)=0\), and \(W D\) is locally nilpotent and
Gaussian-skew.  Thus its exponential is a polynomial Gaussian-preserving
automorphism.  It transports the one-sided coordinate \(Z\), so it satisfies
GMC.

The last family factors as

\[
 P=
 \left(Z+\frac1{2a^2}W\right)
 \left(T+aZ-\frac1{2a}W\right).                     \tag{8}
\]

The second factor is isotropic and orthogonal to the first.  In an
orthogonal Witt frame, every power \(P^m\) therefore contains the \(m\)-th
power of one strictly one-sided isotropic coordinate.  A fixed \(Q\) can
balance that weight only for finitely many \(m\).

Supports whose moments vanish termwise through the circuit bound are also
strictly one-sided: their nonzero charges \(i_s-j_s\) all have the same
sign.  They satisfy GMC by the same bounded-weight argument.  These
observations prove the all-order and mixed-moment part of the theorem; the
finite Gröbner cutoff alone would not.

The scope of Theorem 2 is exact but bounded. It does not itself treat a
dense cubic or exclude a four-term failure of degree greater than four.
The separate dimension-degree manuscript treats all ternary cubics.
Theorem 2 proves the necessity of five terms among failures of degree at
most four. Any unrestricted degree-minimality conclusion uses the separate
all-cubic theorem, not this sparse exclusion alone.

## 3. Finite coefficient certificate

Direct Wick contraction gives

\[
\begin{aligned}
\mathbb E(P)&=a+b_0,\\
\mathbb E(P^2)&=
2a^2+2ab_0+3b_0^2+2b_1,\\
\frac13\mathbb E(P^3)&=
2a^3+2a^2b_0+3ab_0^2+4ab_1\\
&\hspace{25mm}+5b_0^3+6b_0b_1+2b_2.
\end{aligned}                                      \tag{9}
\]

Saturating these three equations by \(a\), equivalently adjoining
\(\alpha a-1\), gives the lexicographic Gröbner basis

\[
 a\alpha-1,\qquad
 2b_2+a^3,\qquad
 2b_1+3a^2,\qquad
 b_0+a.                                             \tag{10}
\]

Thus the first three moments already give (2) scheme-theoretically on this
normalized chart, where the coefficient of \(W\) is fixed to one.  Adding
any remaining deletion equation
\(a=0,b_0=0,b_1=0\), or \(b_2=0\) gives the unit ideal after saturation.
The equation \(b_2=0\) is also the degree-at-most-three subchart.  This proves
both minimality assertions within the ansatz without relying on a numerical
search.

## 4. All-order certificate

For polynomials \(h,v,A\) with \(h(0)\ne0\), expansion according to the number of
\(v(Z)T^2\) factors gives

\[
 \frac1{m!}\mathbb E\!\left(A(Z)P^m\right)
 =
 [z^m]\,
 A(z)h(z)^m
 \left(1-\frac{2zv(z)}{h(z)}\right)^{-1/2}.         \tag{11}
\]

For (2),

\[
 v(z)=-\frac a2(1+az)(2+az)
\]

and hence

\[
 1-\frac{2zv(z)}{h(z)}=(1+az)^2.                   \tag{12}
\]

The formal square root has constant term one, so (11) becomes

\[
 \frac1{m!}\mathbb E\!\left(A(Z)P^m\right)
 =[z^m]A(z)(1+az)^{m-1}.                            \tag{13}
\]

Taking \(A=1\) and \(A=z\) proves the all-order pure and mixed statements.
This is the necessary second half of a symbolic certificate: a finite
moment ideal finds a component, while (12) proves that the component survives
all moments.

The same formal-square mechanism has a complementary Hopf-coordinate
classification in
[`HOPF_LIFT_CLASSIFICATION.md`](HOPF_LIFT_CLASSIFICATION.md).  There the
polynomiality condition becomes endpoint contact, and the adjacent mixed
moment extends to a full binomial ladder.  Neither classification enlarges
the scope of the other: the present theorem is scheme-theoretic inside the
Gaussian rank-one ansatz (1), while the Hopf theorem treats one affine phase
profile with arbitrary endpoint polynomial \(R\).

## 5. Equivalence and the unique template

The complex orthogonal change

\[
 Z'=aZ,\qquad W'=a^{-1}W
\]

preserves the Gaussian contraction pairing
\(\mathbb E(W^rZ^s)=\delta_{r,s}r!\).  Under this change,

\[
 P_a=a\left(
 W'+W'Z'-T^2-\frac32Z'T^2-\frac12Z'^2T^2
 \right).                                          \tag{14}
\]

Therefore the nonzero family (2) is one orbit under complex orthogonal
changes and nonzero scaling of \(P\).  If equivalence is restricted to the
compact real group \(O(3)\), this normalization is too coarse and the
modulus of \(a\) must be treated separately.  A global classification must
state explicitly which of these two equivalence relations it uses.

## 6. Support circuits

For a circular monomial \(W^iZ^jT^k\), record

\[
 \operatorname{charge}(i,j,k)=i-j,\qquad
 \operatorname{parity}(i,j,k)=k\bmod2.              \tag{15}
\]

A Wick contraction can contribute only when the total charge is zero and
the total \(T\)-parity is even.  Thus every support \(S\) has a relation
semigroup

\[
 R_S=\left\{
 n\in\mathbb N^S:
 \sum_{s\in S}n_s\operatorname{charge}(s)=0,\ 
 \sum_{s\in S}n_s\operatorname{parity}(s)=0\bmod2
 \right\}.                                         \tag{16}
\]

The primitive support circuits are the support-minimal elements of the
Hilbert basis of \(R_S\).  They are a useful first combinatorial filter, but
they do not by themselves classify moment cancellation: factorial Wick
weights and collisions between several relations of the same total length
are essential.  Long's support has charge multiset

\[
 \{1,0,0,-1,-2\};
\]

its two zero-charge atoms cancel at the first moment, while the positive and
negative circuits propagate that cancellation through all orders via (12).

## 7. Exact classification at five terms and degree four

**Theorem SQ1.** Suppose \(P\) has **exact** total degree four and
exactly five nonzero monomials in \(W,Z,T\). Over \(\mathbb C\), the
first 24 positive pure moments vanish if and only if either

* every charge has the same strict sign, or
* up to interchange of \(Z,W\), \(P=cP_a\), where \(c,a\ne0\) and
  \[
    P_a=W+aWZ-aT^2-\tfrac32a^2ZT^2-\tfrac12a^3Z^2T^2.
  \]

Both alternatives have all positive pure moments zero. Only the second
gives a failure. The number 24 is a sufficient cutoff. No optimality of
this cutoff is asserted.

**Proof.** The conclusion on the second support follows from Theorem 1
by dividing by the coefficient of \(W\). In particular
\(\mathbb E(Z(cP_a)^m)=c^m m!a^{m-1}\).
This agrees with [Long, Theorem 5.1](https://arxiv.org/abs/2607.18186)
at \(a=c=1\). On a strict sign support, charge alone proves vanishing
and safety. We give the exclusion of every other support, including
the justification for using a finite residue field.

### Enumeration and rational test

The [exact checker](../scripts/verify_three_real_gmc_quartic_orbits.py)
runs from the repository root with CPython 3.12.3 and Singular 4.3.2.

    python3 research/foundations/scripts/verify_three_real_gmc_quartic_orbits.py

For \(s=(i_s,j_s,k_s)\), put \(q_s=i_s-j_s\). In order \(m\) sum over
all count vectors \(n\ge0\) of sum \(m\), charge zero and even
\(K=\sum k_s n_s\). The coefficient of \(\prod c_s^{n_s}\) is
\[
           \binom m{(n_s)}\left(\sum i_s n_s\right)!(K-1)!!,       \tag{19}
\]
with \((-1)!!=1\). With two distinct charges, two chosen counts are
determined by the sum and charge after enumerating the others.
For charge zero throughout, use all compositions. The code checks
both methods against direct compositions on small controls.

Normalize coefficients of two different charges to one by overall
scaling and \(W\mapsto uW,\ Z\mapsto u^{-1}Z\). This only requires
extracting a root of a nonzero coefficient ratio over an algebraically
closed field. With only charge zero normalize one coefficient. Remove
the common monomial and integer content from each nonempty equation.
All variables originally represent nonzero coefficients. At any test
we reject a support only when the standard basis of the resulting
ideal contains a nonzero monomial, including the case of a constant.
Such an element of the ideal cannot vanish on that torus. Completeness
of this rejection test is unnecessary. The checker requires one
decision per support and rejects unexpected output.

There are \(\binom{35}5-\binom{20}5=309128\) supports.
Interchanging \(W,Z\) leaves 155388 representatives.

* For 24927 representatives the nonzero charges form one nonempty
  sign class. Only terms of charge zero can contribute. If present,
  these form a nonempty subset of size at most four of the nine
  neutral monomials. All 255 such subsets are excluded over
  \(\mathbb Q\) through order eight. Otherwise the sign is strict.
* For 91353 more representatives some order through ten has just one
  count vector, so (19) cannot cancel.
* Of the remaining 39108, including supports entirely of charge zero,
  the rational ideal test through order eight leaves 688. One is
  Long's support after reflection. All other 687 have both signs
  and no zero charges.

### Reduction including loss of support

Fix one of these 687 supports. If a complex solution through order
24 exists on its coefficient torus, the same finite equations,
including inverses, have a solution over \(\overline{\mathbb Q}\)
by the weak Nullstellensatz. Embed its number field into
\(\overline{\mathbb Q}_p\) for \(p=32003\).

For each rational \(\lambda\), the smallest of
\(v_p(c_s)+q_s\lambda\) on the positive charges and the corresponding
minimum on the negative charges vary continuously and strictly in
opposite directions on the real line. Their graphs cross at a rational
point. Use the torus action with \(v_p(u)=\lambda\) there and subtract
the common minimum by scalar multiplication. Every coefficient is
now integral and the unit coefficients include both signs.
Reduction therefore gives a solution on **some subset with both signs**
of the original support. A unit ideal on the full support modulo
one prime alone would leave this step unjustified.

Enumerate all such subsets, deduplicating equal subsets, and apply
(19) and the monomial test on their own coefficient tori over
\(\mathbb F_p\). These equations are formed anew after reduction.
Since \(4m\le96<p\), their nonzero Wick coefficients are units at \(p\).
A monomial obstruction works over the algebraic closure as well.

| Orders used up to | Size 2 | Size 3 | Size 4 | Size 5 |
|---|---:|---:|---:|---:|
| Before testing | 98 | 387 | 686 | 687 |
| 12 | 0 | 11 | 39 | 125 |
| 16 | 0 | 1 | 4 | 21 |
| 20 | 0 | 1 | 2 | 0 |
| 24 | 0 | 1 | 0 | 0 |

The remaining subset is \(\{Z,WT,W^3\}\). Normalize the unit
coefficients of \(Z,WT\) to one, still over the valued field.
The normalizing factors are units since both coefficients are units.
For \(Z+WT+bW^3\) the fourth moment is \(12+24b\), hence the
remaining unit reduces to \(-1/2\).

### Lifting at the three-term shear

Exactly 13 of the original 687 supports contain this triple. For
each write the normalized phase as
\[
        Z+WT+(-1/2+x)W^3+yM+zN ,
\]
where \(x,y,z\) have positive valuation (allowing \(x=0\)), and
\(y,z\ne0\). Use the equations through order 16 on the original
five-term support, removing monomial factors **before** translating
the \(W^3\)-coefficient. This division is valid at the hypothetical
lift, even when the removed factors are nonunits. The resulting
polynomials \(F_j\) in \(x,y,z\) are integral at \(p\).

Form a row for every \(x^a y^b z^c F_j\), \(a+b+c\le3\), truncated
to total degree three, using the 20 monomials in increasing degree.
Let \(r_3\) denote the rank and \(r_2\) the rank on the first ten
columns. The checker computes the following by rational and modular
row reduction.

| Number of supports | \(r_3\) over \(\mathbb Q\) | \(r_3\) modulo \(p\) | \(r_2\) over \(\mathbb Q\) |
|---:|---:|---:|---:|
| 4 | 20 | 20 | 10 |
| 4 | 19 | 19 | 9 |
| 4 | 18 | 18 | 8 |
| 1 | 17 | 17 | 7 |

Since \(r_3-r_2=10\), the rational row span contains every pure
degree-three monomial vector. The rank equality modulo \(p\) gives
an \(r_3\)-minor invertible over \(\mathbb Z_{(p)}\). Its rows
are a rational basis, and restriction to the pivot columns followed
by inversion expresses each such monomial vector using coefficients
integral at \(p\). Hence each of \(x^3,y^3,z^3\) agrees with a
polynomial combination of the \(F_j\) up to terms of degree at least
four integral at \(p\). At the proposed solution put
\(v=\min(v_p(x),v_p(y),v_p(z))\), finite and positive. The cube of a
coordinate attaining it would have valuation at least \(4v\) and
exactly \(3v\), a contradiction. This finishes the exclusion in
characteristic zero. The checker compares count vectors with direct enumeration and tests
a corrupted shear coefficient and a matrix whose rank drops modulo the
chosen prime. The internal run gave all tables as displayed. Replacing
32003 by 65521 in the same code gave the same decisions by count.
Neither run is independent review or formal verification.

## 8. Orthogonal equivalence and scope

**Corollary SQ2.** Up to nonzero overall scaling and \(O(3,\mathbb C)\)
there is exactly one five-term quartic failure orbit meeting the
specified circular support condition. With \(O(3,\mathbb R)\) and
scaling the orbits are indexed by \(|a|>0\). Without overall scaling
the complex invariant is \(ca\), and the real invariants are \(ca\)
and \(|c|\).

**Proof.** Reflect first if necessary. The linear part of \(cP_a\)
forces any equivalence between normalized orientations to preserve
the line of \(W\), say \(W\mapsto uW\). The top part is a nonzero
multiple of \(Z^2T^2\). Its two linear factors cannot be interchanged
since only \(Z\) is isotropic. Preservation of the contraction form
now forces \(Z\mapsto u^{-1}Z,\ T\mapsto\pm T\). This acts by
\((c,a)\mapsto(cu,a/u)\). The real subgroup allows exactly the
unit-modulus \(u\). This proves necessity and sufficiency, including
the variants with scaling. Orthogonal images need not have sparse
support in the original coordinates.

**Corollary SQ3.** Among failures of degree at most four with at
most five terms, the same classification holds. Indeed Theorem 2
removes smaller supports and the separate all-cubic theorem removes
lower degrees. SQ1 and SQ2 themselves do not use that cubic theorem.
In particular Long's pair (degree four, five terms) is minimal
for the product order. The separate [all-degree theorem FT](GAUSSIAN_FOUR_TERMS_ALL_DEGREES.md)
makes five terms necessary for failure in a circular frame without a
degree bound. No classification of denser quartics follows.
