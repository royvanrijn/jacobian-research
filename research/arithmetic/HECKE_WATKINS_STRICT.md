# Watkins divisibility and canonical differentials on the strict deformation ring

**Theorem (Wild bound for global S3).**

Let \(E/\mathbf Q\) have image \(S_3\) on \(V=E[2]\), with potentially
good reduction of defect \(e=4,8\) or \(24\) at 2. Use the
[odd sets](HECKE_WATKINS_ADDITIVE.md#comparison-with-unrestricted-odd-places)
of **this curve**, \(N_E=2^n M\), \(s=\dim_{\mathbf F_2}\operatorname{Sel}_2(E)\),
and \(j\) the number of nonsplit multiplicative primes in \(Q\).
Put
\[
 b=k+u+t-j+\sum_{p\in R}(a(p)-1).
\]
With the inputs specified below, the least modular degree satisfies
\[
                         v_2(m_E)\ge s+b-1\ge s.                 \tag{1}
\]
Here \(k,u,t,r\) count respectively the odd multiplicative primes
of odd discriminant depth, odd additive primes, and odd multiplicative
primes of even depth with transvection or trivial Frobenius.
Indeed \(k+u\ge1\) by the
[ramification argument](HECKE_WATKINS_ADDITIVE.md#additive-reduction-at-two)
applied to the residual field, and \(a(p)\ge1\).
We give up the \(\sum_{Q\cup R}m_p\) in the earlier \(\beta\).
This permits a single cut with new signs at every multiplicative prime.

**Corollary (Watkins rank divisibility).**

For every elliptic curve over \(\mathbf Q\),
\(2^{\operatorname{rank} E(\mathbf Q)}\mid m_E\).
For \(E(\mathbf Q)[2]=0\) the bound holds with \(s\) in place of rank.

This is a proposed internal proof. It depends on the earlier proofs,
the stated local and global compatibility, deformation and duality inputs,
the [lengths needed for the rank bound](#lengths-needed-for-the-rank-bound),
Kato's CM case and the two-isogeny argument. The [standalone paper](../../unpublished/watkins/watkins.pdf#page=2)
uses these results within the proof. Its [dependency inventory](../../unpublished/watkins/README.md#theorem-obligations)
separates that argument from the stronger multiplicity assumptions
in the older calculations below. There has been no independent review.
[Allen, Theorem 1.2](https://patrick-allen.github.io/research/watkins.pdf#page=2)
requires \(2\parallel N_E\) and odd depth at all multiplicative primes.
[Tang, Theorem 1.1](https://hexagonmath.org/pdf/2611.00285v1#page=1)
covers nonzero rational two-torsion. Neither statement gives (1).

The idea is to count the powers of two visible to **one** integral
functional. At split quaternionic two the cyclic calculation already
gives the requisite form. At a quadratic point even multiplicities
of the special fibre allow division of an ordinary volume by two
using the trace. At seven, a square parameter also kills the trace
on a possible odd-length component. One row of multiplicity one
needs a Kummer test.
At defect four there is no separate sign to count. The unramified
involution either gives another division or supplies a scalar
tangent direction. We also address the possible loss in passing
from dualizing to Néron differentials.

## A strict comparison using a canonical class

For the strict comparison restrict to the seven rows in the
[concluding table](#conclusion). At defect 24 this means quadratic
local image. We retain the earlier bounds at the other local
images of that defect.

Take \(O\) a sufficiently large finite unramified extension of
\(\mathbf Z_2\), residue field \(k_0\). Use fixed cyclotomic determinant
and weights \(0,1\). Use the reduced flat framed potentially crystalline
closure \(D\) at the actual residual representation. Fix the inertial
type of \(E\). If inertia is irreducible fix also the Weil extension
of \(E\) and set \(h=1\). Otherwise put \(h=0\). For \(h=1\) the
**global** problem uses
\[
        D[a]/(a^2-1),\qquad \rho(g)\longmapsto a^{\nu(g)}\rho(g)
                                                                  \tag{2}
\]
with \(\nu\) unramified parity. There are exactly two extensions
since an inertia intertwiner is scalar and determinant is fixed.
They are distinct. For \(h=0\) use \(D\) itself. The unramified
quadratic twist fixes the induced representation at defect four
and preserves the whole principal series condition there.

We use [Kisin, Corollary 2.7.7 and Theorem 3.3.8](https://doi.org/10.1090/S0894-0347-07-00576-0)
for finite coefficient algebras and formal smoothness of the entire
framed potentially crystalline generic fibre. Its dimension is
\(2^2+1=5\) since the two Hodge weights are distinct. The determinant
divided by the cyclotomic character is crystalline of weight zero
at every coefficient point by the type and weights, hence unramified.
On inertia the same equality holds on the whole generic ring by
reducedness and density. At a fixed determinant point the Frobenius
value of the ratio on Artin lifts has a unique square root reducing
to 1 in characteristic zero. Untwisting splits off a formal disk and
leaves a formally smooth germ of dimension four.

Write \(A\) for the fixed-determinant generic ring before specifying
the extension. Over a finite Galois \(L/\mathbf Q_2\) killing the
inertial type, with maximal unramified subfield \(L_0\),
[Kisin, Theorem 2.5.5(2), Proposition 2.7.2 and proof of Theorem 2.7.6](https://doi.org/10.1090/S0894-0347-07-00576-0)
give the period module over \(L_0\otimes_{\mathbf Q_2}A\) in the dual convention,
with commuting semilinear Frobenius \(\varphi\) and descent action.
For a geometric Frobenius lift \(w\), the Weil operator \(U_w=w\varphi\)
is linear because the two actions on \(L_0\) cancel. Its trace lies in
\(A\) since it commutes with \(\varphi\). Likewise for \(U_{iw}=i U_w\)
for inertia elements \(i\).

For absolutely irreducible inertia the inertia matrices span the
matrix algebra over a splitting field. Since \(U_w\) is invertible,
some \(t=\operatorname{tr}(U_{iw})\) has nonzero elliptic value \(t_E\)
by the trace pairing. The two extensions above give only \(t_E,-t_E\).
By density and reducedness \(t^2=t_E^2\), so the generic loci are cut
out by the idempotents \((1\pm t/t_E)/2\). The elliptic specialization
defines \(t_E\) over the ground field. It depends only on the
chosen extension, so we may use the same value at another
residual completion of that type.
These rings are equidimensional by flatness and the generic dimensions.

Write \(\mathcal T\) for the lattice in the generic tangent cut out
by integral ambient coordinates at \(E\), \(W\) for its reduction
and \(c\) for the cost on Kummer-plane cocycles in
[(D)](HECKE_WATKINS_WILD_TWO.md#the-tangent-cost-and-the-role-of-the-lattice).
Here the tangent is taken before (2). In an ambient smooth formal
power series ring \(L\) of relative dimension \(d\) put
\[
 \omega_D=\operatorname{Ext}^{d-4}_L(D,L)\otimes
                                      \det\widehat\Omega_{L/O}.
\]
Suppose a class in \(\omega_D\) evaluates on a basis of
\(\mathcal T\) with valuation \(-g\).
For the comparison we will obtain
\[
                  v_2(m_E)\ge s+1+b+g+h-c .                      \tag{3}
\]
This is the analogue of (9) with \(b\) replacing \(\beta\),
the valuation gain \(g+h\) replacing the exact top index, and
no loss on differentials. It suffices to have \(c-g-h\le2\).
The argument uses the special-fibre support and the Néron comparison
proved below. For principal series it uses the specified trace class.

### Finiteness and packets

Use the strict one-frame presentation of the
[additive comparison](HECKE_WATKINS_ADDITIVE.md#the-equation-count),
with \(U\) unrestricted and the signed **new** factors at \(Q,R\).
The mark in (2) is supplied locally, so at fixed mark the matching
is a framed quotient by untwisting. The relative dimension is
unchanged. When \(U\) is empty use the
[deferred sign at \(P\)](HECKE_WATKINS_SEMISTABLE.md#the-comparison-with-the-full-hecke-order).
The obstruction bound counts equations over the local factors
without using their depths. In a regular ambient ring \(L_{\rm glob}\) of relative
dimension \(l\), the number of remaining equations plus the
codimension of \(D\), plus \(h\) and three per scalar odd cone,
is at most \(l\). Here the real and odd trace and sign equations
outside the cone ideals and (2) are included among the remaining
equations. Use the three strict slice equations. There is no
remaining diagonal orbit. The deferred equations at \(P\) are
counted together with the global relations, using the single
reciprocity saving of the cited argument. No designated square
at \(P\) needs to be a separate Koszul factor.

Denote the quotient by \(A\). All reduced dyadic special points
below have an unramified semisimple pair specializing to \(1,1\),
or in the local \(S_3\) case have the supersingular crystalline
support of the [exceptional chart](HECKE_WATKINS_WILD_TWO.md#the-two-blocks-with-a-three-cycle).
Thus the [unmarked propagation argument](HECKE_WATKINS_ADDITIVE.md#finiteness-and-generic-comparison)
with the modular seed of \(E\) proves finiteness over \(O\).
Allow 11 before choosing the fields. On a nonconstant vertical
curve the monic signs alone cannot vary, so traces vary by the
matrix basis argument. The unmarked intersection count and
[Lemma 11.4](../../unpublished/watkins/watkins.pdf#page=78)
give support after solvable totally real base change split at 2.
Use (Prod) for constant dyadic pseudo and the
[single compact-open test](HECKE_WATKINS_TAME_TWO.md#a-single-compact-open-test)
for a varying unramified pair or supersingular disk. The
auxiliary inverse cyclotomic determinant puts all the tests in
the same integral block. Nilpotents and changes of lattice do
not enter the local trace on the curve.

Generic global representations are absolutely irreducible by
residual absolute irreducibility, including for principal series.
Use [modularity at the coefficient points](HECKE_WATKINS_ADDITIVE.md#modularity-at-the-coefficient-points)
with [the monodromy comparison](HECKE_WATKINS_ADDITIVE.md#monodromy-in-the-retained-charts). The dyadic conductor
is exactly \(n\), \(U_2=0\), and each odd new condition forces
nonzero monodromy by the excluded pair test in that comparison. At \(U\) the Swan bound gives level
dividing the target and the depleted vector realizes \(U_p=0\).
Infinitesimal differences lie in adjoint \(H^1_f\), by the odd
place calculation there and by restriction to a crystalline
extension and corestriction at 2. Use Newton–Thorne Theorem 5.4(1)
at non-CM points.

For clarity there is a separate argument at **every CM point**.
Newton–Thorne Theorem 5.4(2) would omit CM fields in the
two-power cyclotomic tower. Write the Tate-convention representation
as \(\operatorname{Ind}_K^{\mathbf Q}\psi\) from the imaginary
quadratic CM field. The trace-free adjoint is the quadratic
character of \(K\) plus \(\operatorname{Ind}(\psi/\psi^c)\), by
the diagonal and off-diagonal matrices. The first summand has
zero finite Selmer group over the coefficient field by restriction
to \(K\) and class field theory (the finite condition on a trivial
character is unramified). Since \(\psi\psi^c=\chi_{\rm cyc}|_K\),
the second is \((\operatorname{Ind}\psi^2)^\vee(1)\). The square of the ideal
character in [§12.2](../../unpublished/watkins/watkins.pdf#page=89)
gives the weight-three CM form by Hecke–Shimura. Its polynomial
at good primes is that of \(\operatorname{Ind}\psi^2\) at arithmetic
Frobenius, and its two lines have distinct weights zero and two.
Kato (13.13.1) uses this polynomial at geometric Frobenius.
Thus the adjoint summand is \(V_\lambda(f)(1)\) in his convention.
Use [Kato, §§14.1, 15.10–15.11 and Theorem 14.2(1)](https://www.numdam.org/article/AST_2004__295__117_0.pdf#page=120)
over \(\mathbf Q\), \(k=3,r=1\), at a place above 2. The theorem
asserts finiteness for any finite place at this noncentral twist,
including CM (§15, in particular §§15.14–17, 15.23). Rational
\(H^1_f\) modulo the image of integral cohomology maps injectively
into that finite Selmer group by the lattice exact sequence and
the local conditions. It is divisible, hence zero, and a vector
space equal to a finitely generated lattice image is zero.

This rules out infinitesimal motion after the strict slice, since
all marks are simple signs in characteristic zero. Thus \(A[1/2]\)
is a product of fields. Full Hecke operators map into the image of
\(A\) there by the traces, signs and zero operators just described.
The elliptic packet occurs once since its traces determine its
strict class and its local data determine the marks. We need
neither flatness of \(A\) nor generation of the marked order by
Hecke operators.

### Determinant at the elliptic projector

Impose \(D\) and the independent odd two-by-four cones in
separate variables. Use the [integral functional](HECKE_WATKINS_CYCLIC.md#the-integral-functional)
on their product with the remaining formal variables. In (C4)
use the endpoint giving the square of a minimum-valuation pivot.
A strict slice has no weight constraint. Combine these forms with
the degree \(d-4\) class on \(D\), including when its resolution
continues. Keep (2) when present and the other equations in the
Koszul cut. The count is exact since otherwise the generic tangent
at the elliptic point would be nonzero. The sum of codimension
and number of equations is \(l\). The Ext argument following
(C3) applies directly over the ambient power series ring of
relative dimension \(l\), with no orbit or invariant quotient.
Since \(A\) is finite it gives an integral functional
\(\Lambda:A\to O\), irrespective of positive Koszul homology.

At the generic elliptic point use saturated dyadic conormal
rows, three pivot minor rows divided by \(2^{a(p)}\) per \(R\),
and the remaining differentials, all at fixed dyadic sign.
Call the square matrix \(J\). By comparison with the transverse
Koszul resolution as in (C4)–(C5),
\[
 -v_2\Lambda(e_E)=v_2(\det J)+g+h+\sum_R a(p).
\]
Indeed the canonical numerator has valuation \(-g\) in saturated
coordinates. The sign row is \(2\,da\) and expansion deletes
its column regardless of the matching. At each cone the three
divisions gain \(3a(p)\) and the squared pivot costs \(2a(p)\).
The determinant is nonzero by generic rigidity.

The [odd tangent construction](HECKE_WATKINS_SEMISTABLE.md#tangents-after-the-odd-cuts)
gives binary nullity at least
\[
          s-j+(k+r+u+2)+(t+r)-1-c-3r .
\]
Indeed retain the toric pairing kernel at \(Q\), prescribe the
scalar inertia there, add the other scalar characters and the
free \(Q,R\) signs, and lose at most one dimension under strict
conjugation. There is no real cost. Imposing \(W\) costs at most
\(c\) and the divided odd rows at most three each. Before the
divided rows these are lifts to the presentation because the
framed coordinates at fixed sign are recovered from the local
representation and \(W\) satisfies all integral differentials.
This proves the right side of (3) as a lower bound for
\(-v_2\Lambda(e_E)\).

## Trace and division of a volume form

**Lemma (Trace divisions).**

For the reduced flat framed ring \(D\) above, suppose all
multiplicities in \(Z(D/2)\) are even. Then one can take \(g=1\).
Suppose further that the reduced fibre is smooth at the closed
point, with a single component and multiplicity divisible by four,
and the unramified quadratic twist preserves \(D\). If its scalar
cocycle \(\nu I\) belongs neither to \(W\) nor to the tangent of
the reduced fibre, one can take \(g=2\). In either construction
multiplication of the class by \(2^g z\) still gives a canonical
class for **any** \(z\in D[1/2]\) integral over \(D\), also after
finite coefficient extension.

*Proof.* Choose four functions \(t_i\) giving a finite map from
\(B=O[[t_1,\ldots,t_4]]\) to \(D\) whose differentials are
independent on \(W\). For the first assertion take general linear
forms in ambient variables centred at the section. Avoid the
projectivized tangent cone of the special fibre by the common
kernel and impose the open determinant condition on \(W\).
A finite residue extension suffices. Finiteness follows by
completeness since the linear forms are parameters modulo 2.
Equidimensionality and flatness give dominance on each component.

In the second assertion take invariant functions. With \(x\) a
unit matrix entry on a Frobenius lift, write \(P\) for the invariant
ring. As in [(3) of the quaternionic calculation](HECKE_WATKINS_QUATERNIONIC.md#the-integral-self-twist-quotient)
we have \(D=P\oplus xP,\ x^2\in P\), using the entries normalized
by \(x^{\nu(g)}\). On binary matrix variations their differentials
have common kernel exactly the scalar unramified variation.
Consequently general linear combinations of the normalized entries
work on both four-spaces. On the smooth reduced special fibre
these parameters even give an isomorphism by formal inversion.

For a finite map as above, finite duality gives
\[
             \omega_D=\operatorname{Hom}_B(D,B)\,dt_1\wedge
                                      dt_2\wedge dt_3\wedge dt_4 .
\]
For example present over \(B[[Y_1,\ldots,Y_m]]\), with \(D\)
finite over \(B\). Resolve the commuting variable actions on
\(D[[Y]]\) by the Koszul complex of the differences, exact by
successive evaluation. The derived dual of \(D[[Y]]\) is obtained
by extending a finite free \(B\)-resolution and dualizing. On
its Ext modules the transposed differences again give cohomology
only in Koszul degree \(m\), by the same evaluation (the actions
are topologically nilpotent by finiteness and completeness).
In total degree \(m\) this gives the displayed Hom. Adjoining
the \(t_i\) with their graph equations preserves adjunction by
the unit pivots. On the étale open the trace corresponds to the
ordinary pullback volume, as one sees after splitting into sections.

The total trace to \(B\) lands in \(B\) by normality, also for
integral \(z\) times elements of \(D\). For its divisibility on
\(D\) localize at \((2)\). The module is now free over a DVR.
Modulo two its trace is the sum of the residue-field traces
multiplied by the lengths at the generic vertical points, by
filtering the Artin algebra. Thus it is even. The same holds
if every odd length has inseparable field extension, since its
field trace vanishes. In the invariant
case the trace is twice the trace on \(P\) of the constant
coefficient. The generic special fibre of \(P\) over \(B\) has
one residue field equal to \(\operatorname{Frac}(B/2)\), since
this holds upstairs and \(P/2\hookrightarrow D/2\). Its length
is half the upstairs length by freeness, hence even. This gives
divisibility by four. These divisibilities hold in \(B\) itself.
The divided trace therefore gives \(dt_1\wedge\cdots\wedge dt_4/2^g\)
on the generic étale open, which includes the section by the
differential test. The undivided integral trace proves the last
assertion. \(\square\)

## The exceptional disk at a quadratic residual point

Use the [signed order (A)](HECKE_WATKINS_WILD_TWO.md#the-family-order-at-exponent-three)
and the [equations (R), charts (Z) and volume (U)](HECKE_WATKINS_WILD_TWO.md#the-framed-closure-and-its-top-tor-index)
at exponent three, transported by fixed twist at four and six.
Here we must complete at the **actual** nonzero triple. Use an
upper triangular binary basis with residual action
\(1+\xi E_{12}\). Write \(B_0,C,F\) for the three generators over
\(-1,5,2\) of the [pro-two calculation](HECKE_WATKINS_QUATERNIONIC.md#three-generators),
so that \(\xi(C)=v_2(\Delta_E)\bmod2\) by the Hilbert symbol.

### Which completions occur

Over \(q=0\bmod2\) the triples are common square-zero multiples
by the equations. In particular at the residue they have the
form \(X=xN,Y=yN,Z=zN,\ N=E_{12}\), with \(X=F-dI\) in
the notation of (A). Here are details ensuring that the split
calculation applies away from its vertex.

* The calculations of (V), flatness and (U) work before completion
  over \(O[[q]]\) at all these triples. The monomial argument is
  polynomial on the \(Z\)-ideal, the two-nilpotent dimension bound
  is global, and \(D_m\) is smooth away from its vertex by the
  line and amplitude coordinates. Thus the same depth and
  associated-prime proofs apply. Alternatively the special-fibre
  rings are homogeneous at \(q=0\) in that argument. The
  \(q\)-open and nonzero off-diagonal \(Z\)-opens still contain
  all height-one points needed for (U).
* Evaluating the order on common nilpotent triples sends any group
  element to \(I+\lambda_g N\) with \(\lambda_g\) linear in
  \(x,y,z\). Indeed all products of two of the nilpotents vanish,
  the scalar constant is 1 by the split section, and the same
  order substitution as for (R) is continuous. The three
  \(\lambda_{B_0},\lambda_C,\lambda_F\) form a basis. The generators
  determine the additive character and the matrices \(X,Y,Z\)
  themselves belong to the span of the group over the trace base.
  Read the coefficient for \(C\) directly in (A).
  On the disk write \(C=I+2D\) by (E). Then
  \[
    C-I=2D_{22}I+2D_{21}X+
       (D_{11}-D_{22}-rD_{21})Y+2jE_{12},
           \quad j=D_{12}-qD_{21}\in(4,q).
  \]
  The \(Y\)-coefficient vanishes modulo \((2,q)\), since
  \(r\) does and \(\det C\equiv1\bmod4\) makes
  \(\operatorname{tr}D\) even. In the last term the two
  generators \(8E_{12}=Z\) and \(2qE_{12}=YX-rY\) evaluate
  to \(zN\) and zero respectively. Hence \(\lambda_C\) is
  a multiple of \(z\), necessarily nonzero by the basis assertion.
* This identifies the unique residual triple even for a
  representation for which no exponent-three elliptic lift was
  specified. Substitution gives continuous matrices in its
  completion. In detail the disk order is finite and compact,
  and its linear evaluation in the complete local algebra is
  continuous by the finite presentation. Generic conjugacy gives
  multiplicativity by flatness. The matrix entries recover \(q\)
  and all variables. Conversely any coefficient lift of that
  sign has the signed disk trace, hence gives the integral triple
  by the same order expressions and has the indicated residue.
  The density and generic conjugacy proof for (R) now identifies
  the framed closure. The unramified-pair support follows from the
  disk as at split residue.

In particular for \(\xi(C)=1\) the special fibre is smooth,
of multiplicity one, with reduced tangent the common nilpotent
tangent, by (Z). We denote this smooth germ by \(D_{\rm nil}\).
This description is in the actual Galois coordinates by the
invertible linear change of amplitudes above and conjugation
of the common line.

### The two charts with zero residual Z

Suppose \(Z=0\) residually. If \(Y\ne0\) residually, write,
after a lower shear,
\[
 Y=\begin{pmatrix}2&l\\0&0\end{pmatrix},\quad
 X=\begin{pmatrix}r_0-u&b_0\\2u/l&u\end{pmatrix},\quad
 Z=zE_{12},
\quad uz=4l,\qquad q=u(u-r_0+2b_0/l).
\]
Here \(l\) is a unit and \(r_0=a-d\) is the disk function in
(A). The second column of \(Y\) gives the shear, the trace of
\(XY\) determines the lower left entry, and \(ZY=0,ZX=4Y\)
give the remaining equations. Substitution verifies (R).
Eliminate \(q\) by its unit pivot. Both \(u,z\) have valuation
one at the section, so the hypersurface gradient has depth one.
Adjunction gives \(g=1\).

Otherwise \(X\ne0\) residually and \(Y/2\) at the section is an
integral idempotent. Diagonalize it with \(Y_E=2E_{11}\).
Then \(X_{22}=0\) at the section by the mixed trace. Either
off-diagonal unit gives a cyclic basis, with two free frame
parameters given by the image of the chosen cyclic vector.
Normalize the unit to one using diagonal scaling at the section.

* For \(X_{21}\) a unit take \(X=\left(\begin{smallmatrix}r_0&q\\1&0\end{smallmatrix}\right)\).
  Write \(Y_{22}=y,Y_{21}=p\). Then \(Y_{12}=r_0y-qp\).
  The determinant gives \(dy=0\) at the section in characteristic
  zero. From \(ZX=4Y\) we get \(qZ_{21}=4y,\ Z_{11}=r_0Z_{21}-4p\)
  and \(Z_{12}=4(2-y)-r_0Z_{11}\). Here \(Z_E=8E_{12}\),
  and \(ZY=0\) gives \(dZ_{21}=0\) even at \(q_E=0\).
  Thus \(dq,dp\) are free on the saturated tangent beside the
  two frame entries. The first-row residue volume \(\omega_0\)
  of (T) is \(dq\wedge dp/2\) up to a unit and frame volume,
  by the determinant derivative in \(y\). This formula continues
  across \(q_E=0\) since the first-row pivots after inverting 2
  are still units there.
* For \(X_{12}\) a unit take \(X=\left(\begin{smallmatrix}r_0&1\\q&0\end{smallmatrix}\right)\).
  Write \(Y_{22}=y,Y_{12}=l\). Then \(Y_{21}=r_0y-ql\),
  \(Z_{11}=4l,\ Z_{21}=4y,\ qZ_{12}=4(2-y-r_0l)\).
  Put \(z=Z_{12}\), \(i=v_2(q_E)\). As \(q_Ez_E=8\)
  with both entries even, \(i=1,2\). Again \(dy=0\) and
  \(q_E dz+z_E dq+4r_{0,E}dl=0\) is the only further
  restriction, by generic dimension. The index of the integral
  projection to \(dq,dl\) has valuation \(\max(0,2i-3)\).
  Here \(\omega_0\) gives \(dq\wedge dl/2\) up to a unit
  and frame volume. Use \(\omega_0\) at \(i=1\) and
  \((z/4)\omega_0\) at \(i=2\) by (U).

These changes of coordinates have unit Jacobian because the
cyclic basis is recovered integrally with unit determinant, and
the mixed trace eliminates one entry with unit coefficient.
In each case \(g=1\), which suffices since \(c\le4\) and \(h=1\).

### Odd discriminant and the Kummer test

We record two facts for a quadratic local image. At \(n=8\)
the discriminant valuation is odd. At defect 24 in the twist
family of exponent three, if the valuation is odd then one can
write the **actual** curve as
\[
 y^2=x\big((x+D_0 A)^2-32 D_0^2 d_0\big),\qquad
 A,d_0\in\mathbf Z_2^\times,\qquad D_0=1\ \text{or}\ 2 .             \tag{4}
\]

Here are the details. Move the rational root to zero and write
\(x(x^2+a x+B)\). Up to quadratic twist normalize \(v(B)=0,1\).
Then \(2v(a)\ge v(B)\), since otherwise the discriminant of the
quadratic is square. The unit twists can be absorbed into the
parameters. Use [Tate's steps as in the triples](HECKE_WATKINS_WILD_TWO.md#exact-support-of-the-local-triples)
and the twist rules there.

* If \(v(B)=1\) the origin gives III by \(v(b_8)=2\). The
  discriminant valuations are 8 for \(v(a)=1\), 9 otherwise,
  giving \(n=7,8\) respectively.
* If \(B\) is odd and \(a\) odd the image is unramified, already
  covered by the triples. For \(a=2A\) with \(A\) even, translate
  \(x\) by 1. The constant \(1+2A+B\) gives II if 2 modulo
  four, otherwise \(B\equiv3\bmod4\) and \(3+4A+B\) gives
  III by \(v(b_8)=2\). The discriminant valuation is six.
* For \(A\) odd let \(m=v(A^2-B)\ge1\). At \(m=1\)
  the same constant gives II and \(n=7\). At \(m=2\) take
  \(A\equiv1\bmod4\) by a unit twist. Then \(B\equiv5\bmod8\).
  Translating by 1 and replacing \(y\) by \(y+x\) gives
  \(2\mid a_1,\ 4\mid a_2,\ a_3=0,\ 4\mid a_4,\ 8\mid a_6\).
  Thus the algorithm reaches at least the starred cubic test,
  and with discriminant valuation eight gives \(n\le4\)
  (at least five components from \(I_0^*\) onwards).
* At \(m\ge3\), \(B\) is square. The local quotient by the
  rational point has roots \(0,2(A\pm\sqrt B)\) by the
  [two-isogeny calculation](HECKE_WATKINS_WILD_TWO.md#stable-lattices-at-split-two).
  Dividing roots by four gives minimum distance valuation zero
  and closest depth \(m-2\). The split list rules out exponent
  eight even after twisting. For defect 24 the depths are two
  and three. The discriminant valuation of the original model
  is \(6+m\), so odd parity forces \(m=5\).

These calculations use \(v(\Delta)=4+2v(B)+v(a^2-4B)\).
Quadratic twisting preserves its parity, and twisting an exponent
at most six cannot give seven or eight by the break bound. This
proves both assertions.

When \(z\) is a unit the chart (Z) gives \(g=0\). Its binary
tangent is exactly the tangent of \(D_{\rm nil}\). Variation of
the common line is conjugation. Varying the amplitudes gives
cocycles in \(\mathbf F_2 E_{12}\), which project to the fixed
line \(L\subset V\). The image of \(H^1(L)\) in \(H^1(V)\)
has dimension two (the connecting kernel is generated by \(\xi\)).
It is the kernel of pairing with the rational two-torsion point.
On the Kummer plane that pairing is the class of \(x\) by
[the halving formula](HECKE_WATKINS_RAMIFIED_TWO.md#supersingular-chart-and-its-kummer-line),
with \(D_0^2(A^2-32d_0)\) at zero, a square. The latter value
also follows by taking a sufficiently close nonzero point.

In (4) at \(D_0=1\), nonzero valuations of \(x\) must be even,
and factoring out the dominant square from the parenthesis
forces \(x\) square. For unit \(x\), depth one of \(x+A\)
again forces square class 1, depth two fixes \(x\equiv4-A\bmod8\),
and greater depth gives odd valuation five of the parenthesis.
At \(D_0=2\), for \(v(x)\ne1\) the same dominant-square
argument works since \(v(x+2A)\le1\). For \(x=2w\) with \(w\)
a unit, the valuation of \((w+A)^2-32d_0\) must be odd, so
\(w\equiv-A\bmod8\). Thus in either case the pairing has rank
at most one. The two-dimensional Kummer plane intersects the
fixed-line image in dimension at least one, so (D) gives \(c\le3\).
Together with \(h=1\) this suffices at the smooth point too.

## Multiplicities at five, seven and eight

### Lengths needed for the rank bound

For five and seven use (Pair) in [Appendix A](../../unpublished/watkins/watkins.pdf#page=126)
at the actual framed point. The whole fixed-determinant cycles are
twice and four times the exponent-three cycle respectively. The two
signs have equal reductions at each exponent. Cancel two and transport
to six by twisting in the quaternionic case. At eight the common cone
has length divisible by two for defect eight and by four for defect
four, by the normalized matrices of [§9.3](../../unpublished/watkins/watkins.pdf#page=57).
These are all the length conclusions used by the paper.

The numerical and geometric arguments below remain conditional on
the [stronger inputs](../../unpublished/watkins/README.md#why-the-old-multiplicity-input-is-dispensable).
In particular the exact total length at eight does not follow from the
divisibility calculation.

### Numerical calculation

**Proposition (Numerical wild multiplicities).**

Use the actual framed residual point and [the compact types below](#the-compact-type-on-the-tree).
Numerical Breuil–Mézard for varying determinant suffices for all
of the following conclusions at fixed determinant.

* At five, the one-sign lengths at split residue are two on
  both components. The single length at local \(S_3\) is two.
  At quadratic residue every length is even. This transports
  to six at defect eight.
* At seven, the common cone has even one-sign length. If the
  other length is odd, either \(c\le3\) or one can arrange
  zero field trace on that component.
* At eight the only component is the common cone. Its length
  before sign selection is \(2b\) for compact class
  \(a\mathbf1+b\mathrm{St}\).

**Proof.** Here is the calculation of [§§9–10](../../unpublished/watkins/watkins.pdf#page=50).
Write \(e_\tau=e(A_\tau/\pi)\) in the notation of (Det) below.
Use [Emerton–Gee, (8.3.4) and §8.5](https://www.math.uchicago.edu/~emerton/pdffiles/moduli.pdf#page=216)
with the inverse cyclotomic twist as below. The class for trivial
inertia is \(\mathbf1\), and at three it is
\(\mathbf1+\mathrm{St}\). Thus
\[
 e_\tau=(a-b)e_0+be_3,\qquad
 2e_\tau=\sum_P m_P e(J,P[[z]]) .
\]
The second equation follows from the free quadratic cover
(Det). In particular setting \(z=0\) gives \(A_\tau/d=D_\tau\)
integrally. Flatness over the determinant disk follows by
faithfully flat descent from \(D_\tau[[z]]\) over the \(z\)-disk.
The extended maximal ideal \(J\) is generated by the differences
between twisted and residual matrix entries. Powers have twice
the downstairs colength. Take leading coefficients along a prime
filtration of the cover. Lower-dimensional factors disappear
and a formal variable preserves generic length \(m_P\). For two
signs the lengths agree, so the factor two on the left cancels
when we count just one sign on the right.

**Support.** Compact projectivity filters the reduction of
the type coinvariants by the spherical module modulo two.
Indeed the trivial weight gives it directly. The plane gives
another copy by the decomposition \(J^I=J^K\oplus wJ^K\)
on the smooth dual in (E) of the paper. Hence the central
support reduces into the same trace disk by Nakayama. The
evaluation pairing in §6 detects all irreducible coefficient
lifts. In the principal series the reducible lifts have a
finite list of inertia characters, trivial on reduction.
Each pair gives a closed trace family since the free Frobenius
value satisfies the monic trace quadratic. Density now puts
the entire reduced special fibre on the disk. At local \(S_3\)
the smooth framed KW space is the only possibility and has
length one at three. The compact class doubles at five, giving
length two.

For trivial or quadratic image, use the three generators
of (Cup) in §8. On the trace disk the zero-trace locus in
characteristic two lies on the common cone. On the distinct
locus inertia adds on one nilpotent line. In the elementary
abelian inertia quotient of the maximal pro-two group, let
\(T\) act by conjugation by \(F\) minus one. The generators
\(B,C\) have a relation \(T(C-H_*(T)B)=0\) with
\(H_*(0)=0\). Indeed the constant relations vanish. The
annihilator of the linear coefficients consists of functionals
lifting to crossed maps into \(\mathbf F_2[T]/T^2\) with
unramified action \(1+T\), by restriction to inertia and
extension by zero on the Frobenius splitting. The obstruction
is cup product with unramified parity, hence evaluation at
\(C\). Dividing a relation by the unit in its \(TC\) coefficient
gives the assertion. Thus on the distinct locus, where \(T\)
acts invertibly on the nilpotent line,
\[
 C-I=H_*(\operatorname{Ad}F-1)(B-I).
\]
The right hand side converges and vanishes at the residual
point. With \(Y=B-I\) this leaves just the chart
\[
 \det F=1,\qquad \operatorname{tr}Y=\det Y=\operatorname{tr}(FY)=0.
\]

**Weights.** At the vertex write \(Y=(y,p;q,y)\) in row order.
Eliminating one diagonal Frobenius entry gives initial forms
\(y^2+pq,F_{12}q+F_{21}p\). This regular sequence defines a
domain since inverting \(p\) eliminates \(q,F_{21}\), and
setting \(p=0\) drops dimension. Thus a four-dimensional
component must fill the chart. With \(F'=(1+z)F\), the extended
maximal ideal is generated by \(F'-I,Y\). The covered chart is
free quadratic over the ring with arbitrary \(F'\) since
\(z^2=\det F'-1\). The latter ring is a homogeneous complete
intersection of two quadrics after eliminating the trace of
\(Y\), giving weight \(2\cdot4=8\). On the cone,
\(z^2=\det(F'-I)\in J^2\), so adjoining \(z\) to \(J\) does
not change multiplicity. The degree-\(j\) dimension
\((2j+1)\binom{j+2}{2}\) gives weight six. Both lengths at
three are one, so \(e_3=14\) and at five \(8r+6s=28\).
The unique nonnegative solution is \(r=s=2\). At quadratic
residue at five use only the free [self-twist quotient](HECKE_WATKINS_QUATERNIONIC.md#the-integral-self-twist-quotient)
and equality of generic residue fields, giving even lengths.

At seven the residue is ramified. One nonzero inertia entry
recovers the line on the cone, and \(F'\) acts on it by
\(1+z\). Thus the smooth cone chart has weight one. If
\(C\ne I\) residually only this cone occurs, with one-sign
length four. Otherwise \(Y\) has a unit entry and gives the
line and an amplitude. Arbitrary triangular \(F'\) leaves a
smooth chart before the quadratic extension, hence weight two.
Both components have length one at three by the chart
\(uz=4l\). Now \(2r+s=4(2+1)=12\).

If \(r\) is odd and \(c=4\), \(W\) cannot be tangent to the
distinct component. Indeed normalize \(Y=E_{12}\) and replace
\(F\) by \(FB^{-1}\) if necessary to make its reduction the
identity. The linearized determinant and mixed trace equations
kill the two lower entries. The variation of \(C\) is zero
by the power series above. The upper entry on \(B\) is a
coboundary, leaving at most one plane class, contrary to (D).
Choose a first parameter vanishing on that component with
nonzero differential on \(W\), then add a general square and
complete to parameters independent on \(W\) by prime avoidance.
The first parameter acquires a square root in the component
field, so the field trace vanishes. The cone length is even.
This gives the required division by the [trace calculation](#trace-and-division-of-a-volume-form).
For \(c\le3\) take the undivided form.

At eight \(C\ne I\) residually. The finite flat obstruction
below gives \(e_0=0\). Here \(e_3=1\), proving the last assertion.
All divisions are performed over the unramified ground ring
after computing the lengths over splitting coefficients.
\(\square\)

### The geometric comparison

An alternative gives the whole cycle by using a stronger input.
Both calculations use the determinant cover and type identifications
that follow.

Write \(\chi\) for the cyclotomic character. Fix the actual binary matrices, including their extension class.
Use [Emerton–Gee, §§1.12, 8.2, (8.3.2) and 8.5](https://www.math.uchicago.edu/~emerton/pdffiles/moduli.pdf#page=218). The last section affirms Conjecture 8.2.2 for
\(\mathrm{GL}_2(\mathbf Q_p)\), including \(p=2\), using
[Tung v3](sources/tung-1908.06174v3.pdf) for the final numerical cases. In their convention
\(\chi\) has weight \(-1\). Apply their formula to
\(\rho\otimes\chi^{-1}\), of Hodge type \((1,0)\), so the algebraic
highest weight is \((0,0)\). This crystalline twist preserves
inertial type and induces the identity on the entire framed
special fibre since \(\chi\bmod2=1\). Thus the five-dimensional
cycles for our unrestricted determinants satisfy every integral
linear relation among the reductions of the compact types.

For the types here the same relations hold for the four-dimensional
cycles with determinant \(\chi\), before choosing a sign.

Work over a splitting DVR \(O'\) with uniformizer \(\pi\).
Write \(A_\tau,D_\tau\) for the varying and fixed determinant
rings of type \(\tau\), both before sign selection.
Use the common framed space where the determinant ratio
\(\det\rho/\chi\) is unramified, as it is on every ring in
question by [the determinant calculation](HECKE_WATKINS_TAME_TWO.md#local-models-and-the-weil-extension). Put
\(1+d=(\det\rho/\chi)(F)\) for a Frobenius lift \(F\).
Adjoin a square root \(1+z\) of \(1+d\). Untwisting by the
unramified character of value \(1+z\) identifies this cover
with the fixed-determinant space times a formal disk. On the
respective type quotients this gives
\[
 A_\tau[[z]]/\big((1+z)^2-1-d\big)
                   \simeq D_\tau[[z]].                         \tag{Det}
\]
Indeed the cover is free quadratic, étale after inverting two.
Both sides are therefore reduced and flat over \(O'\).
Twisting and untwisting preserve type on coefficient points,
so descend by density and remain inverse.

Modulo \(\pi\) the cover is \(z^2=d\). Above a generic
prime \(P\) of a five-cycle there is just one prime, of
residue degree \(f_P=1\) or 2. On the right it is the
extension of a generic prime \(Q\) of the four-cycle.
Writing \(m\) for generic length gives
\[
                 f_P\,m_Q(D_\tau/\pi)=2m_P(A_\tau/\pi).
\]
Indeed a disk preserves generic length by flatness with
field fibre at the extended prime. On the left of (Det),
compute length over the lower ring by freeness or by counting
each upper composition factor \(f_P\) times. Both the prime
correspondence and \(f_P\) come from the common ambient
cover. Thus every cycle relation survives, even when the
residue extension is inseparable. Finite coefficient extension
commutes with the reduced flat closures by the same point
criterion and characteristic-zero separability. Equality
descends along the resulting separable residue extension.

### The compact type on the tree

**Lemma (The compact type on the tree).**
For a primitive supercuspidal representation \(\pi\) of
\(G=\mathrm{GL}_2(\mathbf Q_2)\) of conductor exponent
\(2m\) or \(2m-1\), every irreducible smooth characteristic-zero type for
\(K=\mathrm{GL}_2(\mathbf Z_2)\) detecting its unramified
twists with multiplicity one and no other irreducibles equals \(\pi^{K(m)}\).
At odd exponent this is induction from \(I=K_0(2)\)
of the restriction of the edge representation. For an
arbitrary supercuspidal, twist to a primitive one and
then untwist the type.

*Proof.* Write \(Z\) for the centre and \(H\) for the
[edge stabilizer](HECKE_WATKINS_WILD_TWO.md#a-signed-compact-calculation-at-conductor-eight).
For a supercuspidal representation \(\pi\) here the inertia
determines one unramified twist class. For irreducible
inertia use Schur's lemma. For two lines exchanged by
Frobenius, match the Frobenius squares and rescale one
line. Thus the crystalline type \(\sigma\) in
[Emerton–Gee, Theorem 8.2.1](https://www.math.uchicago.edu/~emerton/pdffiles/moduli.pdf#page=214), occurs once in each member
of this class and nowhere else.

Here is a tree proof of the case of [Paškūnas, Theorem 1.3](https://arxiv.org/pdf/math/0306124v1#page=3) we need. Twist both \(\pi\)
and \(\sigma\) to make \(\pi\) primitive. Let \(K(m)\)
be the principal congruence subgroup of level \(2^m\).
For conductor exponent \(2m\) or \(2m-1\) we claim
\[
                        \sigma=\pi^{K(m)}.                       \tag{KType}
\]
Work over algebraically closed coefficients of characteristic
zero. By [Loeffler–Weinstein, Theorems 3.3, 3.5–6 and Proposition 3.4](https://math.stanford.edu/~conrad/JLseminar/refs/LW.pdf#page=6), \(\pi\) is compactly induced
from \(\lambda\) on the vertex stabilizer \(ZK\) or the
edge stabilizer \(H\), respectively. The right side \(V\)
is irreducible. In the vertex case it is the fibre at
the base vertex \(o\). In the edge case it is the sum of
the three incident fibres, \(\operatorname{Ind}_I^K(\lambda|_I)\).
Indeed these spaces are fixed by \(K(m)\) by the inducing
level, and are \(K\)-stable.

First compare dimensions. Extend both types to \(ZK\)
by the central character of \(\pi\). Their compact inductions
to \(G\) are isomorphic. For \(V\) the induction is \(\pi\)
in the vertex case and the sum of \(\pi\) and its unramified
quadratic twist in the edge case, by inducing from \(ZI\)
back to \(H\). These exhaust the unramified twists with
that centre since the quadratic twist is trivial on \(ZK\).
The edge summands are distinct since reciprocity gives
\(\dim\operatorname{Hom}_K(V,\pi)=1\) by irreducibility
at level \(K(m)\). The induction of \(\sigma\) has exactly the same
simple quotients with the same multiplicities. They are
projective at fixed centre by compact induction and averaging
modulo the centre. Split them off. Any nonzero remainder
would have a simple quotient since it is a summand of a
finitely generated module.

Write inverse intertwiners \(A,B\) in vertex blocks, with
\(A\) going from the induction of \(\sigma\) to that of
\(V\). For each vertex \(y\),
\[
 \operatorname{tr}(B_{oy}A_{yo})
     =\operatorname{tr}(A_{yo}B_{oy})
     =\operatorname{tr}(A_{oy}B_{yo})
\]
by equivariance under an element of \(G\) exchanging
\(o,y\) (swap the two axes and rescale in elementary
divisor coordinates).
Summing gives \(\dim\sigma=\dim V\), since a vertex fibre
is finite dimensional and its image has finite support.

This dimension is \(2^{m-1}\) or \(3\cdot2^{m-2}\),
strictly less than \(2^m\). Thus the upper translations
by \(2^m\mathbf Z_2\) act trivially on \(\sigma\). A character
of higher conductor would have at least \(2^m\) conjugates
under diagonal units. The same holds for all \(K\)-conjugates
of this subgroup.

In the vertex case a vertex at distance \(j>0\) lies
in the \(K\)-orbit of \(\operatorname{diag}(2^j,1)o\).
On its fibre the translations just tested include, in
base coordinates, upper translations by \(2^{m-1}\mathbf Z_2\).
They have no fixed vector since the upper characters of
\(\lambda\) all have conductor \(2^m\). In the edge case
move the base edge from \(o\) to \(\operatorname{diag}(1,2)o\)
out by \(\operatorname{diag}(1,2^j)\), \(j>0\).
These orbit descriptions follow by elementary divisors,
using the farther endpoint for edges. Use lower translations
instead. The lower translations by
\(2^{m-1}\mathbf Z_2\) on the base fibre are exchanged by \(w\)
with upper ones by \(2^{m-2}\mathbf Z_2\), again without invariants
by [the calculation on p. 8](https://math.stanford.edu/~conrad/JLseminar/refs/LW.pdf#page=8). Thus in either case the copy of
\(\sigma\) in \(\pi\) is supported on \(V\), proving (KType). \(\square\)

Let \(Z_0\) be the crystalline cycle with trivial inertia and
\(D_3\) the one-sign exponent-three ring. Use [sign twisting](HECKE_WATKINS_QUATERNIONIC.md#cycle-comparison) to add the two equal cycles. The compact type
for the first is trivial. Indeed it must occur in the trivial
representation by [Emerton–Gee, Theorem 8.2.1](https://www.math.uchicago.edu/~emerton/pdffiles/moduli.pdf#page=214).
For the second, before selecting a sign we found
\(\mathbf1+\mathrm{St}\).
Thus by the calculation with (Det) a compact class
\(a\mathbf1+b\mathrm{St}\) gives the cycle
\[
           (a-b)Z_0+2b\,Z(D_3/2).                               \tag{5}
\]
The quadratic chart constructs \(D_3\) even without an elliptic
lift of exponent three. For split or local \(S_3\) use the
earlier charts.

At odd exponent the pro-two group \(I\) has only trivial
simple reductions. Induction therefore gives
\(a=b=2^{m-2}\) by the permutation representation on three
letters. After separating the signs we obtain
\(2Z(D_3/2)\) at exponent five and \(4Z(D_3/2)\) at seven.
At six for \(e=8\) untwist to five. A quadratic twist acts
trivially on the entire framed special fibre.

These cycles give the support used in the global comparison
and the trace lemma gives \(g=1\). At quadratic residue \(c\le4\), and at
local \(S_3\) even \(c\le3\) by the dimension of all cocycles.
At **split** residue take instead \(g=2\) by the
[quaternionic volume form](HECKE_WATKINS_QUATERNIONIC.md#the-fourth-direction-and-a-weight-zero-form)
in a conjugate slicing basis, transporting the class by the
integral change of frame. Here \(c\le5\). This proves
\(c-g-h\le2\) throughout these rows.

### The common cone at exponent eight

Here \(\xi(C)=1\) by odd discriminant valuation, so
\(D_3/2=D_{\rm nil}\) locally. Moreover \(Z_0=0\).
Indeed the crystalline type would give a finite flat binary
representation by [Liu, Theorem 2.2.1](https://www.math.purdue.edu/~tongliu/pub/2BT.pdf#page=5) and [the finite flat argument](../../unpublished/watkins/watkins.pdf#page=16). After any coefficient
extension take the binary copy in the reduction modulo the uniformizer by schematic
closure. The finite flat test there makes the extension of
the two trivial characters a unit Kummer class, contradicting
the odd valuation. Thus there are no coefficient points.

**A parity test for both supercuspidal cases.**
At exponent eight the formula is now simply
\(2b[D_{\rm nil}]\) before sign selection. Here \(b>0\),
since the elliptic point gives a nonempty flat closure.
We need only that \(b\) is even.

For \(e=8\) use the ramified self-twist from [the three-division calculation](HECKE_WATKINS_QUATERNIONIC.md#finding-the-ramified-self-twist).
At \(e=4\) inertia is cyclic since its only involution is
\(-I\). In the supercuspidal case Frobenius must exchange
the two inverse characters of order four, by irreducibility.
Their common square is nontrivial and Frobenius invariant,
so extends to a quadratic character by giving a Frobenius lift
value one. Twisting exchanges the two inertia characters.
In either case the compact type is therefore fixed by a
twist \(\eta\circ\det\) with \(\eta\) nontrivial quadratic
on units, by uniqueness.

**Lemma (Even plane multiplicity).**

Let a finite-dimensional smooth characteristic-zero representation of
\(K=\mathrm{GL}_2(\mathbf Z_2)\) be isomorphic to its twist by
\(\eta\circ\det\) for a nontrivial quadratic character \(\eta\)
of the units. Then the multiplicity \(b\) of the two-dimensional
simple in its mod-two reduction is even.

*Proof.* Take \(w\) of order three acting by multiplication by a
primitive cube root in the unramified quadratic ring.
Its centralizer contains a unit \(t\) with
\(\eta(\det t)=-1\), since the norm on units is onto.
The twist intertwiner commutes with \(w\)
and conjugates the action of \(t\) to its negative.
Each primitive \(w\)-eigenspace has dimension \(b\), since the
cube roots stay distinct on reduction and only the plane weight
contains them, once each. Taking determinants there gives
\((-1)^b=1\). \(\square\)

Applied to the two compact types, this shows that the one-sign
cycle for \(e=8\) is even, and the full cycle for \(e=4\)
is divisible by four. At defect eight the trace lemma therefore gives
\(g=1\), which suffices since \(c\le4\) and \(h=1\).

**The principal series.**
For \(e=4\) the other possibility is the pair of unit
characters \(\mu,\mu^{-1}\) of order four. Their equal conductor
exponents sum to eight. Twist by \(\mu\) on the determinant.
This preserves reduction and gives \(1,\psi\) with
\(\psi=\mu^2\) of conductor 8, since 5 generates
\((\mathbf Z/16)^\times/\{\pm1\}\). We allow any detecting type.

The compact restriction is the union by local constancy of
\(V_j=\operatorname{Ind}_{K_0(2^j)}^K\psi(d)\), \(j\ge3\),
with \(d\) the lower-right entry. For unit characters
\(\alpha\beta=\psi\), the dimension of Hom from \(V_j\)
to the principal series of \(\alpha,\beta\) is
\[
             \max(0,j+1-c(\alpha)-c(\beta))
\]
where \(c\) is the conductor exponent. Indeed upper triangular
orbits on lines modulo \(2^j\) have representatives
\([1:-2^i]\), \(0\le i\le j\), by the truncated valuation of the lower
entry. Conjugate an upper triangular matrix with entries
\(a,b,d\) by the lower shear of entry \(2^i\). Its new
lower-right entry is \(u=d+2^i b\), and the lower-left
entry is \(2^i(a-u)\). Thus \(a/u\) and \(d/u\) range
independently over units congruent to 1 modulo \(2^{j-i}\)
and \(2^i\), respectively. The orbit contributes one precisely
when \(\alpha(a/u)\beta(d/u)\) is identically one,
giving the formula.

For \(1,\psi\) the count \(j-2\) is \(\dim\operatorname{End}_K V_j\)
since \(V_j\) is exactly the \(K(j)\)-fixed space.
Thus \(V_3\) and all successive layers are irreducible
and distinct by semisimplicity. For \(\theta,\theta\psi\)
with \(\theta\) primitive modulo four the count is
\(\max(0,j-4)\). Hence every layer from \(j=5\) occurs
also for this different inertial pair. Only \(V_3\) and
\(V_4/V_3\) remain. Both reduce to four copies of
\(\mathbf1+\mathrm{St}\) in the Grothendieck group, by
induction through \(I\) of index \(2^{j-1}\) over \(K_0(2^j)\).
Thus the cycle is \(8[D_{\rm nil}]\).

**Exact multiplicities as a separate check.**
One can recover the numbers without using them in the inequality.
By [CNS, (3.1.1) and Lemma 3.7](sources/cesnavicius-neururer-saha-manin-degree.pdf)
the minimal supercuspidal twist has exponent six or seven
and the twisting character has conductor exponent four.
The compact reduction is unchanged since the twisting character
on units has two-power order. Even minimal exponent gives
induction from centre times maximal compact, hence an unramified
quadratic self-twist. This is impossible for irreducible inertia.
Conversely such a self-twist splits the Weil representation
on the unramified quadratic subgroup by the two eigenspaces of
the intertwiner, hence forces even conductor by induction.
The self-twist persists under twisting. Thus for defect eight
the minimal exponent is seven, giving \(b=4\) by the odd
calculation and one-sign cycle \(4[D_{\rm nil}]\).
For supercuspidal defect four the minimal exponent is six.
The inducing representation on centre times maximal compact
restricts to the irreducible space of \(K(3)\)-invariants
of dimension four by [Loeffler–Weinstein, Theorems 3.5–6](https://math.stanford.edu/~conrad/JLseminar/refs/LW.pdf#page=7).
It detects precisely the unramified twists by reciprocity,
after matching the central character. Hence \(2b\le4\)
and evenness and positivity give \(b=2\), with full cycle
\(4[D_{\rm nil}]\).

For the supercuspidal case the minimal type has dimension four
by the same Gee–Geraghty and Loeffler–Weinstein theorems, now
with the four primitive upper characters modulo 8. We check its
Brauer character at order three. The abelian kernel modulo 8
of reduction modulo 4 has characters
\(1+4X\mapsto(-1)^{\operatorname{tr}(HX)}\).
Each occurring \(H\) pairs nontrivially with every conjugate
of \(E_{12}\), by the primitive upper characters. Thus \(H\)
has no binary eigenline. There are exactly two such matrices,
conjugate, the two order-three elements. Each character space
has dimension two. An order-three lift \(w\) of either commutes
modulo two with both. It cannot be scalar on either space.
Indeed the kernel of reduction modulo two preserves each space.
If \(w\) were scalar, the commutator of \(w\) with \(1+2X\)
would act trivially there. Commuting again with \(1+2Y\) would
give
\(\operatorname{tr}(H[\operatorname{Ad}(\bar w)X-X,Y])=0\)
for all \(X,Y\). This is impossible since the image of
\(\operatorname{Ad}(\bar w)-1\) is complementary to the
centralizer of \(H\) by odd order and the trace pairing is perfect.

On each space the eigenvalues must be the two primitive cube
roots. Indeed coefficient conjugation interchanging them and
fixing all two-power roots of unity preserves the compact type
and each character label. For the type this follows already
before minimal twisting from the rational elliptic local packet
and the multiplicity-one type characterization, and the twisting
character on units is fixed. Equivalently take the conjugation
over the totally ramified two-power cyclotomic extension of
\(\mathbf Q_2\). Hence the total trace is \(-2\), giving
two copies of the simple two-dimensional weight and cycle
\(4[D_{\rm nil}]\).

### Defect four

For both types of defect four the unramified twist preserves \(D\). The only
scalar characters in the common nilpotent tangent are multiples
of \(\xi\), from varying the common line. Indeed variations of
the amplitudes alone have just the upper entry, and the lower
shear gives \(\xi I\) in matrix variations. Thus \(\nu I\)
in cocycle coordinates is outside that tangent. If it is outside
\(W\) too, use \(g=2\) by the trace lemma. Otherwise it adds
a third independent vector to the kernel of plane projection
to cohomology on \(W\). The two framing coboundaries are there
already. Indeed the centralizer of the transvection has dimension
two. Commutators from \(E_{11}\) and \(E_{21}\), written as
cocycles, give \(\xi E_{12}\) and \(\xi(I+E_{12})\), respectively.
Both project to coboundaries in \(V\) and vanish on the kernel of \(\xi\), unlike \(\nu I\).
Now (D) gives \(c\le3\) and \(g=1\) suffices. This proves the
numerical test with \(h=0\).

## The middle cusp for principal series

For \(h=1\) use the [sign functional (I)](HECKE_WATKINS_WILD_TWO.md#an-integral-functional-for-both-signs)
through its **dualizing** conclusion. For the unramified-field
supercuspidal at defect four, Frobenius interchanges the two
inertial lines, so fixed determinant determines the packet.
Use the same argument with the single functional, as in
[(8)](HECKE_WATKINS_ADDITIVE.md#additive-reduction-at-two).
Indeed \(\Lambda\) kills torsion and so composes with the Hecke
map into the torsion-free image. The coefficient pairing gives
a cusp form whose elliptic projection has coefficient
\(\Lambda(e_E)\). As there, project \(O\) to \(\mathbf Z_2\)
preserving this valuation.

**Lemma (Variable principal series at conductor 256).**

The same dualizing conclusion holds at \(e=4\) for principal
series when using the divided trace class above.

*Proof.* Write the normalized characters as
\(\mu|\cdot|^\sigma,\mu^{-1}|\cdot|^{-\sigma}\) with \(\mu(2)=1\)
and a fixed choice of the order-four character. Put
\[
                 \alpha=2^{1/2+\sigma},\qquad
                 \alpha'=2^{1/2-\sigma}.
\]
These two parameters, with their labels determined by inertia,
lie in \(D[1/2]\) after finite coefficient extension and are
integral over \(D\). We detail both assertions since pointwise
integrality of newforms does not suffice.

Use the same period module as in the [strict comparison](#a-strict-comparison-using-a-canonical-class).
After adjoining the character values, project onto the two
inertial lines by the usual character averages in the finite
inertia quotient. Each character extends to the Weil group,
so \(U_w\) preserves the lines. For either idempotent \(P\),
\(\operatorname{tr}(P U_w)\) belongs to the generic ring by
the trace calculation there. Choose the lift of geometric
Frobenius corresponding to \(2\) by reciprocity. In the
weight-two normalization these traces are the two inducing
characters evaluated at \(2\), multiplied by \(\sqrt2\).
They are \(\alpha',\alpha\), respectively, with product 2.
Both have nonnegative valuation at every coefficient point.
Indeed choose \(a>0\) such that \(w^a\) acts trivially on \(L\).
Then \(U_w^a=\varphi^a\). On each inertial line the induced
filtration has nonnegative Hodge numbers in the dual convention.
Weak admissibility gives nonnegative Newton number on that line,
so the valuation of its \(\varphi^a\)-eigenvalue is nonnegative.
Divide by \(a\).

To pass to integral dependence, take the characteristic polynomial
of multiplication over the fraction field of the finite parameter
base \(B\) of the trace lemma. Its coefficients lie in \(B[1/2]\)
after extending the constants, by normality there. On a dense
open where the algebra is finite free and étale they specialize
to integral values at every coefficient point. A power series
with bounded denominators on the open unit polydisk with this
property is integral. Indeed clear a minimal denominator. For
a primitive series specialize the variables to units times a
common uniformizer of arbitrarily small positive valuation,
choosing residues avoiding cancellation in the first nonzero
homogeneous piece modulo the coefficient uniformizer. One can
also avoid the finitely many vanishing conditions defining the
excluded closed set by the same test. The resulting valuation
can be made arbitrarily small. This proves the assertion.

Use [CNS, §§3.1–5, 3.16, Type 5, pp. 606–608, and Lemma 4.5](sources/cesnavicius-neururer-saha-manin-degree.pdf).
The normalized Whittaker function comes from the unique
conductor line by CNS §3.1. The central character is trivial,
so adjoining scalar units to their subgroup gives the full
\(K_0(256)\) without changing the fixed space.
We check **independence** of the whole factor away from the
middle cusp, including the root of unity. Use the basic identity
after (3.5.1) for denominator exponent \(i\) and unit character
\(\chi\) of conductor exponent at most \(i\). Only \(r=0\) on
the right contributes by the diagonal values in the proof of
Proposition 3.4. Thus \(G(2^{-i},\chi^{-1})=0\) forces the
entire coefficient series to vanish. Here one can cancel a
nonzero Laurent polynomial since the series has a lower bound
in \(t\). Indeed for the finitely many right factors
\(g_{0,i,v}\) their translates of the new vector are all fixed
by a common open subgroup of the upper unipotents, so the
Whittaker character forces vanishing for sufficiently negative \(t\).

At \(i<4\) both \(a(\chi\mu),a(\chi\mu^{-1})\) equal four.
At \(i>4\) a nonzero Gauss sum requires \(a(\chi)=i\) by
(2.1.1), so both exponents equal \(i\). In either case both
local \(L\)-factors in the identity are 1 and the powers of
\(2^\sigma\) in the two character epsilon factors cancel by
equality of conductors. The sole possible \(t\) is
\(-2\max(i,4)\). All coefficients and hence the whole dyadic
factor are independent of the varying parameter. The bounds
in (8) therefore apply to the sum of packets at these cusps.

For \(i=4\) the width is one. At index \(2^j m\), \(m\) odd,
put \(t=j-8\). Up to the common phase the factor is \(2^j W\).
In the unit-character expansion of CNS the terms form a
polynomial in \(\alpha,\alpha'\) over the integers of a finite
extension. Explicitly the following table gives the valuation
of the constant after replacing \(2^{\pm d\sigma}\) by
\(2^{-d/2}\alpha^{d}\) or \(2^{-d/2}(\alpha')^d\), \(d\ge0\).
The unit arguments and epsilon factors for primitive dyadic
characters here have valuation zero by CNS Corollary 2.7(ii).

| Character | Nonzero range | \(d\) | Constant valuation including \(2^j\) |
|---|---|---:|---:|
| \(\chi\ne\mu^{\pm1}\), primitive modulo 16 | \(t=-5\) | 1 | \(3-1-1/2=3/2\) |
| \(\mu^{\pm1}\) | \(t=-4\) | 2 | \(4-3/2-1=3/2\) |
| \(\mu^{\pm1}\) | \(t\ge-3\) | \(t+6\) | \(t+8-(t+7)/2-(t+6)/2=3/2\) |

Indeed in the first row the product conductors have exponents
2 and 3, and in the other two \(a(\mu^2)=3\). All other
characters have zero coefficient. Only nonnegativity is needed.

For this integral polynomial \(z\), the class \(2^g z\) times
our local form is integral by the trace lemma. Use it in the
**same** Koszul cut. On every generic packet the functional
is multiplied by \(2^g z\), by localization of the Ext pairing.
Thus the coefficient after summing the packets is integral
after multiplication by \(2^g\), evaluating the modified
functional at a lift of the odd operator \(T_m\). This uses the
odd tensor factorization of (8), also on depleted vectors.
An integral coordinate projection on \(O\) is a trace against
an integral element since \(O\) is unramified. Apply the same
argument on each conjugate of the complex with the chosen local
character labels, then sum with these integral weights. The bound
\(-g\ge-2\) is sufficient for the required \(4-8+1=-3\) of
CNS Proposition 5.14. This proves the lemma. \(\square\)

## Removing the possible Néron loss

An auxiliary prime inert in \(\mathbf Q(i)\) as in (8) cannot
have odd trace when the quadratic resolvent is \(\mathbf Q(i)\).
Here is a comparison that includes split primes too.

**Lemma (Hecke action on the differential quotient).**

Write \(N=2^n M\) with \(M>1\) odd. For every prime \(q\nmid 2N\),
\(T_q\) takes the dualizing lattice on \(X_0(N)_{\mathbf Z_2}\)
into the Néron lattice of its Jacobian.

*Proof.* One application suffices because the two
exceptional branches agree on the scheme where the extra
automorphism lifts. We explain why that scheme sees the whole
obstruction.

By CNS Proposition 6.2 it suffices to extend the differential
to a regular resolution of the normal coarse model. Test this on
completed strictly local rings of the special fibre, as in the
proof of [CNS Proposition 6.10](sources/cesnavicius-neururer-saha-manin-degree.pdf). By Theorem 6.12(c)
we may assume \(n\ge3\). Write \(W=W(\overline{\mathbf F}_2)\)
and use relative dualizing modules over \(W\).

Both finite maps in the correspondence are étale on the elliptic
stacks by unique lifting of prime-to-two level and the dual
isogeny. Pullback on coarse curves preserves dualizing forms.
Indeed on the generic fibre this is ordinary pullback, and at
vertical generic points the stabilizers are the common
\(\{\pm1\}\), so both maps are étale there. These tests suffice
by normality. Trace is evaluation at 1 under finite duality.
Thus pullback followed by trace gives the usual \(T_q\) on
differentials, with no division by the degree.

At a complete local ring \(B'\) of the target, any trace from a
finite regular cover extends to the resolution. Indeed normalize
the resolution in the covering field and resolve again. The
result dominates the regular source. Forms on that source pull up by
birational duality (a regular surface has rational singularities).
Trace down to the normalization, then to the resolution by finite
duality. This extends the field trace. Normalization is finite by
excellence.

By CNS (6.10.1) the local ring is the invariant ring of a regular
deformation ring. Odd stabilizer order modulo signs gives rational
singularities by Lemma 6.8. Otherwise the curve \(E_0\) is
supersingular. A 2-Sylow before dividing by signs embeds into
the units on a preserved odd prime line as in Lemma 6.9, since
\(M>1\). The stabilizer modulo signs is therefore a subgroup of
\(A_4\) with nontrivial cyclic 2-Sylow, hence of order two.
Lift its generator to \(\iota\), with \(\iota^2=-1\), and write
\(\sigma\) for its action on the regular deformation ring \(A\)
of the pair. Thus \(B'=A^\sigma\).

*The fixed scheme.*
Use the universal pair over \(A\) from an étale chart of the
stack. For regular parameters \(u,v\) put
\(r=u-\sigma u,\ t=v-\sigma v\). They cut out the fixed scheme
since \(u,v\) topologically generate \(A\) over \(W\). On this
scheme \(\iota\) lifts preserving the level, by the definition
of a marked deformation. The lifts over Artin quotients are unique
by rigidity and give an automorphism over \(A/(r,t)\) since the
automorphism scheme is finite. The square is still \(-1\) by rigidity.
There is no characteristic-zero
point, since the square of a unit on the cyclic subgroup of order
four cannot be \(-1\). In characteristic two such an automorphism
forces \(j=0\), and the level map to the \(j\)-line is finite.
Thus \(r,t\) form a regular sequence.

Write \(A^-=\ker(1+\sigma)\) and \(L=(1-\sigma)A\). Restriction gives
\[
           H=A^-/L\ \hookrightarrow\ A/(r,t).
\]
Indeed if \(z=ra+tb\) is anti-invariant, then
\(r(a-\sigma a)+t(b-\sigma b)=0\). By regularity
\(a-\sigma a=ht,\ b-\sigma b=-hr\), with \(\sigma h=h\).
Hence
\[
             z=(1-\sigma)(ua+vb-h(\sigma u)v).
\]
Thus \(H\) has finite length, and \(2H=0\) since \(2z=(1-\sigma)z\) for \(z\in A^-\).

*Why restriction suffices.*
The cokernel of \(\omega_A\to\omega_{B'}\) under trace is
canonically dual to \(H\). Indeed dualize
\[
 0\longrightarrow B'\longrightarrow A\xrightarrow{1-\sigma} L
 \longrightarrow0,\qquad
 0\longrightarrow L\longrightarrow A^-\longrightarrow H
 \longrightarrow0 .
\]
Both \(A\) and \(A^-\) have depth two over \(B'\), the latter
since \(A/A^-\) embeds in \(B'\). Thus the cokernel is
\[
 \operatorname{Ext}^1_{B'}(L,\omega_{B'})
 =\operatorname{Ext}^2_{B'}(H,\omega_{B'})
 =\operatorname{Ext}^1_W(H,W).
\]
These identifications respect automorphisms over \(W\) commuting
with \(\sigma\). To see the normalization, take a finite parameter
map \(W[[s]]\to B'\). By finite duality as in [the trace calculation](#trace-and-division-of-a-volume-form),
compute Ext over \(W[[s]]\) with target \(W[[s]]\,ds\).
The depth-two modules are free there. For \(H\) resolve the
action \(S\) of \(s\) by \(s-S\) on \(H[[s]]\). Dualizing
leaves \(\operatorname{Ext}^1_W(H,W)\) in degree two by
evaluation at the transpose action. This identification is
independent of \(s\). To compare two parameters use both graph
equations as in [the trace calculation](#trace-and-division-of-a-volume-form). Interchanging them gives
the same sign on the Koszul determinant and the volume form.

*The branches.*
Nonfixed orbits of lines in \(E_0[q]\) give regular branches,
since their stabilizers modulo signs are trivial. This accounts
for every line if \(q\equiv3\bmod4\). Otherwise write \(q=a^2+b^2\).
The action of \(\iota\) has characteristic polynomial \(X^2+1\)
by the Weil pairing. The fixed lines are the distinct kernels of \(a\pm b\iota\),
dual isogenies of degree \(q\). Both preserve the level subgroup
since \(\iota\) does and \(q\nmid N\). Both branches therefore
return to the same point and induce automorphisms of \(A\)
commuting with \(\sigma\), since the isogenies intertwine
\(\iota\) and both stack maps are étale. The maps downstairs are
isomorphisms on the completed rings by taking invariants.
On the fixed scheme the lifted \(\iota\) gives the same two
endomorphisms of the deformed pair. Their kernels are the unique
lifts of the two lines. Hence both quotient operations are the
identity there, including on nilpotents. Both act identically on
\(H\), so their sum vanishes on the trace cokernel. Thus the form is a
trace from the regular ring \(A\) and extends as claimed. \(\square\)

## Local algebra checks

The following input to PARI/GP 2.15.4 checks the substitution on
the \(Y\)-unit chart over the rational function field, then the
two first-order substitutions with \(t^2=0\) at the \(X\)-unit
points. In the first of those \(q\) may specialize to zero.
Here \(s,d\) stand for independent variations of \(r_0,q\).
The last loop checks the three conjugations in Mackey's test.
The output is three occurrences of "ok" followed by the three
matrices with bottom rows \((0,5),(-8,5),(-16,5)\).
These are internal algebra checks only. They do not establish the
integral closures, saturation, interpolation or the global argument.

```gp
res(X,Y,Z,q,r) = [matdet(X)+q,matdet(Y),trace(X*Y)-2*r,matdet(Z),Y*Z-2*Z,Z*Y,Z*X-4*Y,X*Z-r*Z-4*(2*matid(2)-Y),q*Z-4*Y*(X-r*matid(2))];
chk(v) = {for(i=1,#v,if(v[i]!=0,error([i,v[i]])));print("ok")};
chk(res([r-u,b;2*u/l,u],[2,l;0,0],[0,4*l/u;0,0],u*(u-r+2*b/l),r))
t=Mod(t,t^2);
X=[r+s*t,q+d*t;1,0];Y=[2,-q*p*t;p*t,0];Z=[-4*p*t,8+4*r*p*t;0,4*p*t];
chk(res(X,Y,Z,q+d*t,r+s*t))
X=[r+s*t,1;q+d*t,0];Y=[2,l*t;-q*l*t,0];Z=[4*l*t,8/q-(8*d/q^2+4*r*l/q)*t;0,-4*l*t];
chk(res(X,Y,Z,q+d*t,r+s*t))
for(i=0,2, g=if(i==0,[0,1;-1,0],[1,0;2^i,1]); u=if(i==0,[5,0;0,1],[1,2^(2-i);0,1]); v=g*u*g^(-1); if(v[2,1]%8 || v[2,2]%8!=5,error(i)); print(v))
```

## Conclusion

Choose an odd good prime \(q\) with three-cycle Frobenius on
\(V\) by Chebotarev. Then \(a_q(E)\) is odd. Apply the lemma to the dualizing form obtained
above. The elliptic projection is multiplied by a unit. Pullback
by the dual of the least-degree quotient as in (8) gives (3),
since the pullback of \(f_E\) is \(m_E/c_E\) times a minimal
differential and \(v_2(c_E)\ge0\).

For clarity the choices in the new cases are as follows.

| Local condition | \(c\) at most | \(g\) | \(h\) |
|---|---:|---:|---:|
| Split \(e=8\) | 5 | 2 | 1 |
| Local \(S_3,\ e=8\) | 3 | 1 | 1 |
| Quadratic \(e=8\) | 4 | 1 | 1 |
| Quadratic \(n=7,\ c\le3\) | 3 | 0 | 1 |
| Quadratic \(n=7,\ c=4\) | 4 | 1 | 1 |
| Quadratic \(e=24,\ n=3,4,6\), even discriminant valuation | 4 | 1 | 1 |
| Same, odd discriminant valuation | 3 | 0 | 1 |
| \(e=4,\ \nu I\notin W\) | 4 | 2 | 0 |
| \(e=4,\ \nu I\in W\) | 3 | 1 | 0 |

All satisfy \(c-g-h\le2\). The [earlier exceptional bounds](HECKE_WATKINS_WILD_TWO.md#global-consequences-and-remaining-rows)
and [split exceptional bound](HECKE_WATKINS_WILD_TWO.md#the-global-bound-at-split-exceptional-two)
give (1) in the other defect-24 rows since \(b\le\beta\).
The [triples](HECKE_WATKINS_WILD_TWO.md#exact-support-of-the-local-triples)
exhaust the list. This proves (1).

For the corollary, a transitive two-division group is \(S_3\)
or cyclic cubic. In the first case combine (1) with
[semistable two up to twist](HECKE_WATKINS_ADDITIVE.md)
and [defect three or six](HECKE_WATKINS_TAME_TWO.md).
The bound in the former case gives at least \(s\) since
nonsplit multiplicative reduction at two with even depth
requires an odd bad prime. For cyclic cubic use the
[cyclic theorem](HECKE_WATKINS_QUATERNIONIC.md), with at least
one ramified prime. For rational two-torsion the
[separate descent, twist and translation calculation](HECKE_WATKINS_UNIVERSAL_SELMER.md)
gives \(v_2(m_E)\ge s(E)-\dim_{\mathbb F_2}E(\mathbb Q)[2]\)
at every conductor. Together these give the adjusted bound of
[Corollary 1.2](../../unpublished/watkins/watkins.pdf#page=2).
The rank inequality follows by Kummer theory.
\(\square\)

Independent verification should test the trace normalization
and the CM input, the change of residual completion and Kummer
calculation, the order-three compact character and principal
series Frobenius parameters, and the two local branches on the
fixed scheme and the duality for the trace cokernel. No global complete-intersection or
Cohen–Macaulay assertion follows from this argument.

## Keeping more Selmer classes in the twist argument

[Corollary on dyadic twists in the paper](../../unpublished/watkins/main.tex)
strengthens the transitive bound when twisting at two takes
\(E\) from additive reduction to a base \(F\) of good,
multiplicative or defect-three reduction. Use the odd count
\(b\) of the paper, taking the signs of \(E\). Write \(h\)
for the valuation of the twisting discriminant, \(A\) for the
change in minimal discriminant valuation divided by six and
\(G=v_2(m_E)-v_2(m_F)\). The norm calculation in Section 14 gives
\(G=A+2h-3\) plus \(v_2(9-a_2(F)^2),0,1\) respectively.
The additive lifting proof there applies to the target as well
as to a base of defect three, so both Manin constants are odd.

Under the same inputs \(v_2(m_E)\ge s(E)+b-1+G-\kappa\).
For \(H\) the binary image at two the losses are

| Reduction of the base | \(h=2\) | \(h=3\) |
|---|---:|---:|
| Ordinary | 1 | \(1+[H=1]\) |
| Supersingular | 0 | 1 |
| Multiplicative | 0 | \([\text{global image }C_3]\) |
| Defect three | \([H=S_3]\) | \([H\ne C_3]\) |

The savings come from keeping unit classes in the ordinary and
toric tests and comparing the unramified or supersingular Kummer
line before and after the twist by \(-1\). The proof with the
local coordinates and the definition of \(b\) is in the article.
The [verification code](../../unpublished/watkins/verification/verify.py)
checks the stronger inequality and the odd square in the norm
formula separately. These checks are finite only.
