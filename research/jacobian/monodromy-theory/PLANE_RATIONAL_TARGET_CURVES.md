# Rational target curves and intermediate covers of a plane Keller map

Let \(F=(A,B)\) be a complex polynomial plane map with
\(J(A,B)\in\mathbb C^\times\). Write
\[
 K_0=\mathbb C(A,B),\qquad L=\mathbb C(x,y),\qquad N=[L:K_0].
\]
The following extension of the
[line obstruction](PLANE_EXACTNESS_AND_PUNCTURE_RELATIONS.md#a-case-where-polynomial-curves-force-a-relation)
has no bound on \(N\) or on the degrees of the rational functions.

**Theorem PlanePositiveSliceGenus.**
For every \(K_0\subsetneq E\subseteq L\), the smooth projective curve
with function field \(E\) over \(\mathbb C(B)\) is geometrically
integral and has **positive genus**. This holds in
every polynomial coordinate system on the target.

In particular it is impossible to have
\[
                    A=h(B,s),\qquad s\in L,\qquad
              h\in\mathbb C(B)(Z),\quad \deg_Z h>1.               \tag{1}
\]
Thus a rational function upstairs cannot select a member through
\(F(x,y)\) of a family of rational graphs \(a=h(b,s)\) of order
greater than one. The order counts choices of the parameter at a
general target point. The degree of the individual curves is
unrestricted. Denominators in both variables are allowed.

Two rationality conditions must be distinguished. A general
**member** is obtained by fixing \(s\) and varying the target
point. A **slice** of the incidence surface fixes a target
coordinate and varies \(s\). For (1) the latter is rational too,
since its field is \(\mathbb C(B)(s)\). We give a further descent
test for general rational members at the end. Excluding all rational
members of order greater than one, with no slice hypothesis, would
already give the plane Jacobian conjecture.

### What the pole count detects

Suppose an intermediate slice is rational. The function \(A\)
then gives a family of rational maps of a sphere, with all poles
labelled over the parameter line. The proof uses the following
three facts.

* With three labelled poles we can fix them at \(0,1,\infty\).
  The growth of a rational function of the level at a general
  point has integer exponent. After a triangular change the finite
  critical values all have the same **nonintegral** exponent.
  On either side of this scale one disk would separate fixed poles.
* With two poles, use \(0,\infty\) and a Laurent polynomial.
  A valuation on a finite level at which its logarithmic derivative
  could blow up would trap a zero between two circles in a single
  exterior disk. This turns the differential identity on the plane
  into a unit equation.
* With one pole, normalization to a monic centred polynomial and
  boundedness of finite critical values remove the possible
  denominators.

For comparison, [Nguyen Van Chau, Theorems 1–4 and §5](sources/chau-rational-pairs-0804.3172v3.pdf)
states Razar's result for a rational component with all its fibres
irreducible and proves inversion for two rational components.
Section 5 discusses two polar branches in the one-rational-component
case. We give the pole reduction and the two-pole argument below,
including when \(E\) is a proper subfield of \(L\). No assumption
on irreducibility of the special \(B\)-fibres enters the proof.

## The scale of the nonproper values

Let \(S_F\) consist of limits in the target along sequences escaping
every compact subset of the source. We include the degree ratio
argument so the exact estimates needed later can be checked here.
Compare [Chau, *Note on the Jacobian condition and the non-proper
value set*, Theorem 1 and §§3–5](https://www.impan.pl/shop/en/publication/transaction/download/product/85283)
for the stronger parametrization with prescribed leading coefficients.

**Lemma PlaneCriticalScale.**
In any such coordinates put \(\lambda=\deg A/\deg B\), using total
degrees on the source. The set \(S_F\) is a finite union of polynomially
parametrized curves (possibly empty). It is finite over the \(b\)-line,
and for some \(c,C,R>0\),
\[
 (a,b)\in S_F,\quad |b|>R
       \quad\Longrightarrow\quad
          c|b|^\lambda\le |a|\le C|b|^\lambda .                   \tag{2}
\]
For \(N>1\) we may replace \(A\) by \(A-f(B)\) for a polynomial
\(f\) so that the resulting \(\lambda\) is not an integer.

Choose linear source coordinates so \(A,B\) have constant nonzero
leading coefficients in \(y\) and their \(y\)-degrees are their
total degrees \(a_*,b_*\). For large \(|x|\) the \(y\)-roots of
\(A=0\) have convergent Laurent series in a common fractional
power of \(x^{-1}\), with growth at most \(O(|x|)\). Indeed the
roots are simple off a finite set since \(A=0\) is reduced and
monic up to a constant. Kill the permutation around infinity by
a power substitution and use the root bound on \(y/x\) to remove
the possible singularities after dividing by \(x\).

Fix a sequence giving a limit in \(S_F\). Necessarily
\(|x|\to\infty\), by the leading coefficient of \(A\). Choose a
nearest \(y\)-root \(\alpha(x)\) of \(A\), passing to a subsequence
and choices of fractional powers with the same root label. Write
\(\deg_x\) for the largest exponent of \(x\) in such a series.
For the substitution
\[
                 y=\alpha(x)+x^\mu u
\]
let \(a(\mu)\) and \(b(\mu)\) be the largest exponents for
\(A\) and \(B\), with \(u\) indeterminate. Equivalently take
maxima of the coefficient degrees in the Taylor expansions plus
\(j\mu\) for power \(j\) of \(u\), ignoring zero coefficients.
These are continuous piecewise linear functions. Since the
constant term for \(A\) vanishes, \(a\) is strictly increasing
with a unique zero \(\mu_0\). Its value is also
\[
            a(\mu)=\sum_{\beta}\max(\mu,\deg_x(\alpha-\beta))
\]
by the product formula, counting \(\beta=\alpha\) with difference
degree \(-\infty\).

The chosen sequence has \(y-\alpha(x)=O(|x|^{\mu_0})\).
In fact writing \(r=|y-\alpha|\), each distance \(|y-\beta|\)
is at least \(r\) and at least \(|\alpha-\beta|/2\) by nearestness.
If \(r\ge |x|^{\mu_0}\), the product over the other roots is
bounded below by a positive constant times \(|x|^{-\mu_0}\)
by the displayed sum. Boundedness of \(A\) gives the assertion.

On any open linearity interval with \(\mu>\mu_0\) and both
\(a=a(\mu)\) and \(b=b(\mu)\) positive, take a rational interior \(\mu\)
away from slope changes. The leading polynomials \(p(u),q(u)\)
in the substituted \(A,B\) both vanish at zero. For \(B\) this
uses the sequence just found, with \(u\to0\) and \(B\) bounded.
The Jacobian in \(x,u\) is \(J(A,B)x^\mu\). At the largest
possible exponent \(a+b-1\) its coefficient is
\[
                           a p q'-b p' q .
\]
This vanishes at \(u=0\), so cannot be the nonzero constant
Jacobian coefficient. Hence it vanishes identically (a smaller
largest possible exponent than \(\mu\) would itself be impossible).
Comparing highest powers of \(u\) gives
\(a\deg q=b\deg p\). Since the two degrees are the slopes of
\(a,b\), the ratio \(a/b\) is constant on each such interval.
For \(\mu>1\) the ratio is \(a_*/b_*\). By continuity, coming
down from there, \(b\) cannot first reach zero while \(a>0\).
Thus the ratio persists down to \(\mu_0\), where both vanish.

At \(\mu_0\) the leading polynomials \(p_0,q_0\) have degrees
the respective right slopes. Both slopes are positive with ratio
\(\lambda\). The sequence has a subsequence with \(u\) converging
at that scale, so its image limit is on
\((p_0(u),q_0(u))\). Conversely every fixed \(u\) gives such a
limit for a root label obtained this way. There are finitely many
labels. The nonconstant polynomials \(q_0\) make these maps finite
over \(b\), and their degree ratios give (2), uniformly over all
the curves. In particular \(|a|\) is bounded on \(S_F\) for bounded
\(|b|\).

If \(\deg A=j\deg B\) and \(N>1\), the highest homogeneous
parts satisfy \(A_{\rm top}=c_0 B_{\rm top}^j\). Indeed their
Jacobian vanishes by degree, and the Euler identities give zero
differential of their quotient \(A_{\rm top}/B_{\rm top}^j\).
The case of two linear coordinates has degree one in sheets.
Subtract \(c_0 B^j\) and repeat when needed. The positive degree
of the first coordinate strictly decreases, proving the last
assertion.

## Passing to an intermediate sphere

**Lemma PlaneSlicePoles.**
Let \(K_0\subseteq E\subseteq L\) have index
\(n=[E:K_0]\). The field \(\mathbb C(B)\) is relatively
algebraically closed in \(E\). Every pole of \(A\) on the smooth
projective slice of \(E\) is rational over \(\mathbb C(B)\).
On a general level \(B=b\) every finite critical value of the
degree \(n\) map induced by \(A\) lies in
\(\{a:(a,b)\in S_F\}\).

Here are details including the passage through possible special
levels. Off \(S_F\) the original map is a degree \(N\) covering.
Indeed absence of an escaping sequence gives a neighbourhood
with bounded inverse image, and the map is a local isomorphism.
The sheet count follows on the connected complement by looking
over the dense open of a generically finite morphism where the
map is finite étale. Such an open is obtained by clearing
denominators in monic field equations.

A general line \(B=b\) punctured at \(S_F\) surjects on the
fundamental group of that complement. As in the
[directional ramification argument](KELLER_DIRECTIONAL_RAMIFICATION_AND_POLAR_ENDS.md#meridians-and-polar-ends),
omit finitely many \(b\)'s to have a bundle of punctured lines.
Its group surjects onto the full group by perturbation of loops.
The generators from the punctured base lift at one sufficiently
large constant \(a\) over a disk containing the loops, by the
boundedness in PlaneCriticalScale. Those lifts contract in the
full complement. The bundle sequence therefore gives the
surjection from the fibre. Its cover is connected because the
cover of the complement is connected, being a nonempty Zariski
open of the plane. No component of \(B=b\) can be lost entirely
in the punctures since the Keller map is quasi-finite. Thus the
general affine fibre is smooth irreducible.

This gives geometric integrality over \(\mathbb C(B)\).
For instance, a factorization over an algebraic extension of
the parameter field would specialize, after spreading the
finitely many coefficients over a finite cover of an open of
the line, to factorizations on general fibres. Thus the relative
algebraic closure assertion holds for \(L\) and for \(E\).
In characteristic zero the intermediate curve is geometrically
integral as well.

On the smooth projective curves over \(\mathbb C(B)\) there is
a tower from the full curve onto the intermediate curve and
then onto the \(A\)-line completed by infinity. These finite
maps of smooth projective curves extend over an open of the
\(b\)-line. One may take projective models, remove finitely many
parameters for smoothness and extend the graphs of the morphisms,
discarding the images of their exceptional loci over the base.
The degrees and ramification profiles over infinity persist after
shrinking, by spreading the finite divisors with their multiplicities
and separating their supports on a finite cover. Likewise the
affine source curves are the original levels there. A finite
critical value for the intermediate map remains critical upstairs
by multiplication of local degrees. At any finite value outside
\(S_F\) the covering already has all \(N\) distinct affine sheets.
This proves the assertion about critical values.

For the poles on the full curve, each loop in the open base lies
in a closed disk of finite \(b\)'s. Over this disk and \(|a|>R_0\)
for sufficiently large \(R_0\) the covering is classified by
the permutation around a large circle in \(a\), since the disk
is contractible. Each cycle gives one end over infinity and
each end stays fixed along the base loop. These ends are exactly
the poles, by completing the punctured disk covers. This
identification also computes the continuation on the algebraic
pole marking, using small neighbourhoods of the marked poles
and increasing \(R_0\) along the compact loop if necessary.
Every intermediate pole is the image of a full pole. Thus the
finite étale marking of distinct poles downstairs has trivial
monodromy as well. A connected finite cover of the ordinary
base with trivial monodromy has degree one, proving rationality
of every pole over the parameter field.

## Three pole tests

We prove PlanePositiveSliceGenus. Suppose that \(n>1\) and the
slice of \(E\) has genus zero.
There is at least one pole and it is rational by PlaneSlicePoles.
Riemann–Roch at this point gives a degree-one coordinate \(s\)
over \(\mathbb C(B)\). Write
\[
          E=\mathbb C(B)(s),\qquad A=h(B,s),\qquad
          \deg_s h=n,\qquad
          D=\frac{J(-,B)}{J(A,B)} .
\]
Then \(D\) is a polynomial derivation, \(D B=0\) and
\[
                         h_s(B,s)D s=1.                          \tag{3}
\]
Conversely (1) gives just such an intermediate field, since \(B,s\)
must be algebraically independent. Let \(h_b\) denote specialization
at a general \(b\). We can make Möbius changes of \(s\) over
\(\mathbb C(B)\). The number of distinct poles will be denoted by
\(r\). All restrictions on the level parameter below omit only
finitely many values.

If the finite critical values of a nonconstant rational function
on a sphere have modulus at most \(M\), the inverse image of
\(\{|a|>M\}\cup\{\infty\}\) is a union of disjoint open disks,
each containing **exactly one** pole. Remove infinity, classify
the finite covers of a punctured disk by cycles, then fill one
point per cycle. We may always increase \(M\) to avoid critical
values on the boundary. Each disk then has a simple closed
boundary and connected complement on the sphere. The same
connected-complement property holds for each disk over a round
disk with no critical values, by the unbranched covering there.

### Three or more poles

Use a Möbius coordinate with three poles at \(0,1,\infty\).
Replace \(A\) by \(A-f(B)\) as in PlaneCriticalScale, also
subtracting \(f\) from \(h\). This preserves the poles and the
intermediate field. We now have a nonintegral \(\lambda\).
By (2) and PlaneSlicePoles the finite critical values of \(h_b\)
lie in an annulus
\[
                     c |b|^\lambda\le |a|\le C |b|^\lambda
\]
for all sufficiently large general \(b\).

On the other hand \(b^{-j}h_b(s)\) tends to a nonzero rational
function of \(s\) for some **integer** \(j\), locally uniformly
off a finite set. Indeed take the difference of the two degrees
in \(b\) in a polynomial numerator and denominator and avoid
the zeros of their leading coefficients. Delete small disjoint
open disks in the \(s\)-sphere around the exceptional points,
the zeros and poles of the limit and the three fixed poles.
Let \(K\) be the remaining connected compact set. On \(K\),
\(|h_b|\) is bounded above and below by positive multiples of
\(|b|^j\) for large \(b\).

If \(j<\lambda\), \(K\) lies in the preimage of the critical-value
free disk \(|a|<c|b|^\lambda/2\). If \(j>\lambda\), it lies over
the exterior \(|a|>2C|b|^\lambda\). In either case it lies in
one disk of the preimage containing at most one pole. The connected
complement of this disk would contain at least two of \(0,1,\infty\)
and be contained in the disjoint deleted disks about individual
points. This is impossible.

### Two poles

Move the poles to \(0,\infty\). Now \(h\) is Laurent in \(s\).
The two rational functions on the original affine plane
\[
                      U=\frac{D s}{s},\qquad V=s h_s(B,s)
\]
have product one. We prove that both are polynomials, including
at exceptional levels of \(B\).

At a prime divisor of the source dominating the \(B\)-line,
\(s\) can have neither a zero nor a pole. Otherwise the extreme
Laurent term of \(h\) gives a pole of \(A\), since every nonzero
coefficient in \(\mathbb C(B)\) has order zero there. This gives
regularity of \(U,V\) at all such divisors.

At any component of \(B=b_0\), \(z=B-b_0\) has order one by
submersivity. In the local discrete valuation ring put
\(s=z^k u\) for \(k\in\mathbb Z\) and a unit \(u\). Since \(D z=0\),
\(U=D u/u\) is regular. To treat \(V\) consider the Laurent
polynomial in an indeterminate \(w\)
\[
                     g_z(w)=h(b_0+z,z^k w).
\]
We claim all its coefficients are regular at \(z=0\).
If not, for some \(l>0\),
\[
                   z^l g_z(w)\longrightarrow G(w)\ne0
\]
coefficientwise with \(G\) Laurent. Substitution of \(u\) in the
valuation ring and reduction gives \(G(\bar u)=0\), since \(A\)
is regular. In particular \(G\) has a root \(\gamma\in\mathbb C^*\).
This conclusion is valid over the residue field because \(G\)
has complex coefficients and \(\bar u\ne0\).

Choose two circles about zero of radii \(r_1<|\gamma|<r_2\)
free of zeros of \(G\), and join them by an arc avoiding zero
and all roots. On this connected compact set \(|g_z|\) tends
uniformly to infinity. But all finite critical values of \(g_z\)
are uniformly bounded for small general \(z\), since the change
of variable is a scaling and \(S_F\) is bounded over bounded
\(b\)-disks. Thus both circles and the arc are in **one** disk
over a fixed exterior, containing one of \(0,\infty\).
Its connected complement contains the other pole and avoids
both circles. The whole annulus between the circles must therefore
lie in the exterior disk. This contradicts the existence of a
zero of \(g_z\) near \(\gamma\) for small general \(z\), by
Rouché on a small circle about \(\gamma\).

This proves the claim. It gives regularity of
\(V=(w\partial_w g_z)(u)\) at the divisor. Since the affine
plane is normal, \(U,V\) are now polynomial units and hence
constants. Yet the Laurent polynomial \(s h_s\) has zero
constant coefficient in \(s\), and cannot be a nonzero constant
by algebraic independence. This excludes two poles.

### One pole

Put the pole at infinity. Write \(h\) as a polynomial of degree
\(n\) with leading coefficient \(a_n(B)\). Translate the variable
by a rational function of \(B\) to kill degree \(n-1\), writing
the translated coordinate as \(v\). Take
\(\alpha^n=a_n(B)\) temporarily in an algebraic extension and
put \(u=\alpha v\). We have
\[
                   A=u^n+\sum_{j=0}^{n-2} c_j u^j .              \tag{4}
\]
Here \(c_0\in\mathbb C(B)\), and \(c_j\) is a rational function
of \(B\) times \(\alpha^{-j}\).

Monic centred polynomials of fixed degree with bounded critical
values have bounded coefficients. Indeed if
\(R=\max_{j<n-1}|c_j|^{1/(n-j)}\) tends to infinity, replace
the polynomial \(H\) by \(R^{-n}H(Rw)\) and take a coefficientwise
limit. It is monic centred with at least one lower coefficient
of modulus one, but all critical values zero, by convergence of
the derivative roots. A degree \(n\) polynomial with all critical
points over zero has only one distinct root, since the total
derivative multiplicity is \(n-1\). Centring forces the limit
to be \(w^n\), a contradiction.

Thus every \(c_j\) is integral at every place above each finite
\(b_0\), by the boundedness of finite critical values. Take any
component of \(B=b_0\) and extend its order to the field with
\(\alpha\), keeping \(\operatorname{ord}(B-b_0)=1\). By (4)
\(u\) cannot have a pole. Nor can it have positive order, since
\(A\) would then have constant residue \(c_0(b_0)\), whereas \(A\)
is nonconstant on each component by quasi-finiteness. Hence
\[
               0=\operatorname{ord}(v)
                       +\frac{\operatorname{ord}_{b_0}(a_n)}{n}.
\]
The first order is integral by reducedness of \(B=b_0\).
Every finite level is nonempty, so all finite orders of \(a_n\)
are multiples of \(n\). Factoring the rational function over
\(\mathbb C\) gives a choice \(\alpha\in\mathbb C(B)\).
Now all \(c_j\) belong to \(\mathbb C[B]\), and (4) makes \(u\)
integral over the normal polynomial ring, hence a polynomial
on the source plane. Applying \(D\) to (4) gives
\[
              1=\left(nu^{n-1}+\sum_{j=1}^{n-2}j c_j u^{j-1}\right)Du .
\]
Both factors are polynomials, while the first is nonconstant
because \(n>1\) and \(B,u\) are algebraically independent.
This final contradiction proves PlanePositiveSliceGenus.

## Consequences for one rational component and for graphs

**Corollary PlaneOneRationalComponent.**
If the general fibre of one coordinate of a complex plane Keller
map is rational, the map is an automorphism. More generally, for
\(N>1\), on every intermediate cover of degree \(n>1\) including
the full cover, the sum of the ramification indices minus one
over the **finite** values of \(A\) on a general \(B\)-slice is
at least \(n+r\), where \(r\) is its number of poles.

Indeed Riemann–Hurwitz gives \(2g-2+2n\) in all, of which
\(n-r\) is over infinity. The theorem gives \(g\ge1\), and
taking \(E=L\) excludes a rational component for \(N>1\).
Here one can equally use general complex slices or the geometric
generic slice, by the smooth projective family over an open as in
PlaneSlicePoles. For degree one, any reduced denominator of an
inverse coordinate must be constant. An irreducible target factor
of such a denominator pulls back to a nonconstant polynomial
by dominance. A component of its zero set maps densely onto the
target factor by quasi-finiteness, and the numerator would vanish
there too. This contradicts coprimality.

For a concrete family test let \(H(a,b;S_0,S_1)\) be irreducible
over \(\mathbb C[a,b,S_0,S_1]\), homogeneous of degree \(n>1\)
in the parameter variables and of total degree \(d\) in \(a,b\).
We require the target point to vary, and use \(s=S_0/S_1\).
The incidence field
\[
        E_H=\operatorname{Frac}
        \big(\mathbb C[a,b,s]/(H(a,b;s,1))\big)
\]
has degree \(n\) over \(\mathbb C(a,b)\) by primitivity. A
selection is a root of \(H(A,B;s,1)=0\) in \(L\). This is
equivalent to an embedding of \(E_H\) into \(L\) over \(K_0\).
PlanePositiveSliceGenus requires every target coordinate slice
of the incidence field to be geometrically integral of positive
genus.

For example, any family linear in \(a\),
\[
                p(b,s)a+q(b,s)=0,\qquad p\ne0,
\]
is excluded for \(n>1\), since \(E_H=\mathbb C(b,s)\).
This includes graphs with moving asymptotes, such as
\((b-s)a=s^n+1\), as well as polynomial graphs of arbitrarily
large degree. Geometrically it includes irreducible degree \(d\)
members with a common point of multiplicity \(d-1\) at infinity.
In coordinates putting that point at \([1:0:0]\), the multiplicity
is \(d-\deg_a H\) for the general member. The test can be used
after any fixed polynomial change of target coordinates.

## A test without a rational slice

There is another restriction even when both coordinate slices
have positive genus. For positive integers \(p,q\), let
\(H_{p,q}\) be the terms of largest weight, giving \(a,b\)
weights \(p,q\) and the parameter weight zero.

**Proposition PlaneParameterAtInfinity.**
If the family admits a selection, the following binary forms split
into linear factors over \(\mathbb C(u)\), allowing multiplicities.
\[
 \begin{array}{ll}
 H_{p,q}(1,u;S_0,S_1), & p/q>\deg A/\deg B,\\
 H_{p,q}(u,1;S_0,S_1), & p/q<\deg A/\deg B .
 \end{array}                                                       \tag{5}
\]
In particular the ordinary top target part splits in the parameter
over the field of target directions, including when
\(\deg A=\deg B\).

For the first case take \((a,b)=(T^p,T^q u)\) for positive
real \(T\) large. For \(u\) in any given bounded closed disk
the image misses \(S_F\), since \(|a|\le C'(1+|b|^\lambda)\)
there by PlaneCriticalScale. For the second case take
\((a,b)=(T^p u,T^q)\) and use the lower bound in (2).
Thus over a slightly enlarged disk the \(N\) inverse sheets of
\(F\) continue individually. Evaluating the selected rational
function on them gives single-valued meromorphic functions of \(u\).
Take general \(T\) to avoid lines contained in any exceptional
locus. In particular at a general point of the line all \(n\)
roots occur. Indeed over a dense target open the finite étale
cover factors through the distinct-root cover of the minimal
polynomial, surjectively by dominance and finiteness. One can
also see this by specializing the characteristic polynomial
of the selected element, a power of its monic minimal polynomial.

Divide \(H\) on these lines by \(T\) to the largest weight.
The binary forms converge uniformly in coefficients on each
disk to the indicated form. Remove from the finite \(u\)-line
the finite exceptional set where the limit vanishes identically
or its distinct projective roots fail to form a covering.
Along any loop in the remaining line the distinct roots continue
in separated small neighbourhoods in the parameter sphere.
For large \(T\) the roots of the approximating form cluster in
these neighbourhoods with the indicated multiplicities, by
continuity of the roots of binary forms. Each cluster at a
general starting point contains an individually returning root,
since the selected functions are single-valued on the disk
containing the loop. Hence the loop fixes each limiting cluster.
One can choose the starting point outside the additional finite
exceptional set for the approximating line, changing the loop
by a short connecting path if necessary. This argument needs no
squarefreeness of the leading form. The distinct-root cover
therefore has trivial monodromy, proving (5).

For ordinary directions take \(p=q=1\). If the coordinate degrees
are equal, subtract a constant multiple of one coordinate from
the other as in PlaneCriticalScale to lower its degree. A linear
change just reparametrizes the field of directions and multiplies
a dehomogenized top form by a nonzero scalar in that field.

For example, for every \(n\ge3\) the family
\[
                       s^n a^2+sab+b^2=1                           \tag{6}
\]
has smooth rational general conics, with no common point at
infinity. The general quadratic part has nonzero determinant,
and \((0,1)\) is a rational point. The equation is irreducible
by geometric integrality over \(\mathbb C(s)\) and primitivity.
In direction \((1,u)\) the top parameter equation is
\(s^n+us+u^2=0\). It has no rational root. A root would be
polynomial in \(u\) by monicity. Positive degree \(j\) gives
\(nj>\max(j+1,2)\), and a constant root is impossible as well.
There is no root at infinity. This excludes (6) by a different
mechanism from the common point test.

The same test works simultaneously for every \(d,n\ge2\) on
\[
           a^d s^n + a^{d-1} b(s+1)+b^d=a^{d-1}.
\]
The general member has a point of multiplicity \(d-1\) at the
**finite** origin. On \(a\ne0\) take \(u=b/a\) to obtain the
birational parametrization
\[
          a=(s^n+u(s+1)+u^d)^{-1},\qquad b=ua .
\]
There is no component on \(a=0\) since the restriction there
is \(b^d\), and no common point at infinity. The top equation
\(s^n+us+u+u^d=0\) is Eisenstein at \(u=0\), so splitting fails.

## On the geometric generic fibre

Suppose now that the general member of \(H\) is geometrically
integral and rational. We can bound the shear needed to test a
geometric selection without knowing the order \(n\) of the family.

**Theorem PlaneRationalMemberDescent.**
Let \(d\ge1\) be the total target degree of \(H\) and put
\[
 P=A-f(B),\qquad t=P,\qquad K=\overline{\mathbb C(t)},\qquad
 k=\deg f>\max\{6d,(2N-2)d\}.
\]
If \(H(t+f(B),B;s,1)=0\) has a root in the geometric generic
fibre field \(LK\) of \(P\), then \(n\mid N\) and the root is
in \(L\). Consequently all the preceding obstructions apply
over \(K\) as well. In particular for any prescribed degree
bound on members, one sufficiently large shear works for
**all** such families in that target frame.

The main point is geometric irreducibility over the new parameter,
before bounding \(n\). On the incidence field use
\(t=a-f(b)\). If \(b\) is constant along the general member,
geometric integrality implies that the member is a line \(b=b(s)\)
with \(b(s)\) rational, and \(E_H=\mathbb C(s,t)\). Otherwise
we show that \(\mathbb C(t)\) is relatively algebraically closed
in \(E_H\) by a differential estimate.

Over \(M=\overline{\mathbb C(s)}\) parametrize the general member
birationally on \(\mathbb P^1_z\) by
\[
                      a=U/W,\qquad b=V/W ,
\]
where \(U,V,W\) are binary forms of degree \(d\) in the curve
coordinates without a common zero. Indeed the pullback of a line
to the normalization has degree \(d\). Use the extension of
\(\partial_s\) to \(M\), holding \(z\) fixed, and write subscripts
for derivatives. The relative differential
\[
              \eta=(a_s b_z-a_z b_s)\,dz
                   =(t_s b_z-t_z b_s)\,dz                         \tag{7}
\]
is nonzero since \(a,b\) are algebraically independent and
the extension is algebraic separable. The derivations
\(\partial_s,\partial_z\) form a basis over \(M(z)\) since
\(M(z)\) is algebraic over \(\mathbb C(s,z)\).
The poles of \(\eta\) have total degree at most \(3d\). In fact the first
coefficient is the determinant of the rows
\((U,V,W),(U_s,V_s,W_s),(U_z,V_z,W_z)\) divided by \(W^3\)
in the affine chart. In the reciprocal chart \(1/z\) the same
calculation uses the other dehomogenizations, since the coordinate
change is independent of \(s\). Thus \(\eta\) has at most
\(3d-2\) zeros counted with multiplicity.

A nontrivial finite subextension over \(\mathbb C(t)\) would give
a nonconstant map from this projective \(z\)-line to its smooth
projective curve after extending scalars to \(M\). Indeed \(t\)
has degree at least \(k\) on this line. At each pole of \(b\)
of order \(j\), \(f(b)\) has pole order \(kj>d\), too large
to cancel with \(a\). Hence the intermediate curve has genus
zero by Riemann–Hurwitz, and over \(\mathbb C\) we can write
\[
                   t=h(\ell),\qquad \deg h=e>1,
                   \qquad h\in\mathbb C(Z),\quad \ell\in E_H .
\]
On the \(z\)-line the degree of \(\ell\) is at least \(k/e\).

The sum of \(e_c(h)-1\) over points \(c\) with \(h(c)\) finite
is at least \(e-1\), by Riemann–Hurwitz and the contribution
at infinity. For every such ramified \(c\), every point of
\(\ell^{-1}(c)\) has \(b\) regular because \(t\) is finite there.
In a fractional linear coordinate \(v\) on the intermediate
line vanishing at \(c\), (7) reads
\[
          \eta=\frac{dh}{dv}(v)\,(v_s b_z-v_z b_s)\,dz .
\]
The second factor is regular there, using a local chart on the
\(z\)-line. Differentiating a rational function regular at a point
with moving coordinates still gives a regular function there,
by writing it with denominator nonzero at that point. The first
factor thus contributes at least \(e_c(h)-1\) times the pullback
multiplicity. Summing over the disjoint fibres gives at least
\((e-1)k/e\ge k/2>3d-2\) zeros. This contradiction proves the
relative algebraic closure assertion.

Therefore \(E_H\) is regular over \(\mathbb C(t)\), so extending
constants to \(K\) preserves the degree \(n\) over \(K(b)\).
The same regularity for \(L\) follows from PlaneSlicePoles in
the target frame \((B,P)\), and \([LK:K(B)]=N\). A root gives
\(n\mid N\). The nonzero binary discriminant of \(H\) in the
parameter has target degree at most \((2n-2)d<k\).
The [geometric root argument](PLANE_EXACTNESS_AND_PUNCTURE_RELATIONS.md#testing-the-line-equation-on-the-geometric-generic-fibre)
now descends the root. To make clear its use for this choice of
shear, no graph \(A=f(B)+c\) lies in the discriminant. Each
component of \(P=c\) is reduced and dominates that graph. At
its generic point the parameter equation is finite étale after
moving infinity off the roots, so the extension of \(L\) by
the root is unramified there. In \(LK\) this extension is induced
by a finite extension of \(\mathbb C(t)\) by regularity and
Galois correspondence. A ramified point over \(c\) would retain
its index on every component after base change of the smooth
map \(P\), since a uniformizer upstairs cuts out a reduced fibre.
All finite levels are nonempty. This leaves an unramified cover
of the affine line, which must be trivial for a connected cover.
This argument only needs reducedness at the special levels.

## What an unrestricted extension would require

**Corollary PlaneRationalMemberReduction.**
Complex plane inversion is equivalent to the following assertion.

**Open question PlaneRationalMemberSelection.**
For every complex plane Keller pair, exclude a selection in \(L\)
of any irreducible family \(H\) as above of order \(n>1\) and
target degree \(d\ge2\) with geometrically integral rational
general member. It suffices to do this when the member has a
birational polynomial parametrization over \(\mathbb C(s)\),
the parameter selected is a linear source coordinate, and the
incidence field passes the positive genus and splitting tests.

Indeed an automorphism leaves no nontrivial extension. Conversely
if \(N>1\), choose a linear coordinate \(s=x+c y\) generating
\(L\) over \(K_0\). For each pair of distinct embeddings over
\(K_0\) at most one \(c\) fails to separate them, so a general
\(c\) works. Clear denominators in the minimal polynomial of
this \(s\), remove content and homogenize in the parameter.
This gives an irreducible \(H\) of order \(N\). Over \(\mathbb C(s)\)
its general member has function field exactly \(\mathbb C(s)(y)\)
and the polynomial parametrization
\[
                 y\longmapsto
          \big(A(s-cy,y), B(s-cy,y)\big).
\]
In particular it is geometrically integral and rational.
A line family would give a rational slice by solving for a
coordinate occurring linearly, contradicting PlanePositiveSliceGenus.
Thus \(d\ge2\), and both necessary tests hold by the preceding
results. This proves the reduction.

The unresolved case therefore includes images of general source
lines with **positive genus in every target coordinate slice**.
Rationality in the direction of the family parameter does not
supply rationality in the other direction. The three pole tests
use a sphere in that other direction.
