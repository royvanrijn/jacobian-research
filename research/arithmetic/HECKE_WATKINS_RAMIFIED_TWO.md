# The Selmer bound when the two-division field ramifies at 2

The [local defect argument](HECKE_WATKINS_LOCAL_DEFECT.md#statement)
treats odd cubic discriminant. There are two further cases at good
reduction. In the ordinary case the residual extension can be
ramified. In the supersingular case the local residual representation
is absolutely irreducible. Both have smooth dyadic deformation rings.
In the latter case one must determine **which line** is the projection
of the crystalline tangent. Comparing the cyclic order-four subgroups
of two good lifts does that explicitly.

This is an internal proof using the October 2026 preprint
[OpenAI, *Fontaine–Mazur modularity at the prime 2*](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf),
abbreviated FM. The dependence includes the characteristic-two
component argument and local compatibility in completed forms.
We take these as inputs. No independent verification of those
preprint results or of the proof here is claimed.

## Statement

**Theorem (Selmer divisibility for odd squarefree conductor).**

Let \(E/\mathbb Q\) have odd squarefree conductor \(N'\) and
image \(S_3\) on \(V=E[2]\). Write \(m_E\) for the modular degree
of the optimal curve. With the cited inputs,
\[
               2^{\dim_{\mathbb F_2}\operatorname{Sel}_2(E)
                              +\omega(N')-1}\mid m_E .
\]
There is no restriction on the cubic class number or on the
discriminant of the cubic field.

More precisely use the following notation at odd bad primes.

* \(n_p=v_p(\Delta_{\min})\). Let \(P\) consist of those with
  \(n_p\) odd, and \(A=Q\cup R\) of those with \(n_p\) even,
  separated by residual Frobenius a transvection or the identity,
  respectively. Put \(k=|P|,t=|Q|,r=|R|\), and \(m_p=v_2(n_p)\)
  for \(p\in A\).
* At \(p\in R\) let \(a(p)\) be the largest \(a\) such that
  inertia is trivial and Frobenius acts by the multiplicative
  sign \(a_p(E)\) on \(E[2^a]\). Then \(1\le a(p)\le m_p\).
  Put \(j=\#\{q\in Q:a_q(E)=-1\}\).

For **all** the curves in the theorem the bound is
\[
 v_2(m_E)-\dim\operatorname{Sel}_2(E)
 \ \ge\ k-1+t+\sum_{q\in Q}m_q-j+
              \sum_{p\in R}(m_p+a(p)-1)\ \ge\ \omega(N')-1 .
 \tag{1}
\]
The case unramified at 2 is the local defect theorem, since the
action on the three roots is faithful. In the rest of the proof
assume \(V\) **ramified** at 2. Retain all Hecke operators, including
\(T_2\). Write \(\mathcal T\) for the full integral block and \(B\)
for its simultaneous new image at \(A\), keeping both signs.
We will prove
\[
 \delta(\mathcal T)=\delta(B)=2\sum_{p\in R} a(p),\qquad
 \ell(2\Phi_B)\ge 3\sum_{p\in R}(a(p)-1).
 \tag{2}
\]
Here \(\Phi\) is the elliptic cotangent module and \(\delta\) is
its length less the congruence exponent. At minimal level the defect
vanishes in both ramified cases.

## The local problems

Put \(M=\prod_{p\in P}p\). This is the odd Artin conductor since
odd ramified inertia is a transvection by Tate uniformisation.
In the ordinary case the connected–étale sequence gives a ramified
quadratic upper extension of trivial characters on \(V\), given
by a unit square class by flat Kummer theory. In the supersingular
case the local splitting field is the splitting field of \(X^3-2\),
with inertia of order three, as proved below.

In particular \(k\ge1\). Otherwise in the supersingular case the
quadratic resolvent is everywhere unramified at finite places.
In the ordinary case it must be one of
\(\mathbb Q(\sqrt{-1}),\mathbb Q(\sqrt{2}),\mathbb Q(\sqrt{-2})\).
The cyclic cubic extension above it is unramified at every finite
place since all inertia has order at most two. This is impossible
by class field theory, since all three quadratic fields have class
number one by Minkowski and real ramification has order two.

We use fixed cyclotomic determinant, written \(\chi\), and the
weight-two crystalline condition of
[Khare–Wintenberger II, §§3.2.2–5](sources/khare-wintenberger-serre-ii.pdf)
(KW). The Serre weight at 2 is two by good reduction. We give
the framed charts and the binary tangent calculations needed here.

### Ramified ordinary chart

Use the [triangular family](HECKE_WATKINS_LOCAL_DEFECT.md#the-two-dyadic-charts)
with unramified quotient \(\psi(F)=\alpha=1+T\), upper entries
\(u f_g(T)+v h_g(T)\) and lower shear of slope \(s_0\).
The parameters \(u,v\) are the upper entries on \(\tau,F\)
before shearing. The character of the residual upper extension
is \(c\), with \(c(\tau)=1\) since the ramified unit class
is \(-1\) or \(-5\). Put \(u=1+u'\), \(v=c(F)+v'\) using
the binary lift \(0,1\). The same linearity proof gives the
representation over \(\mathbb Z_2[[T,u',v',s_0]]\).
This time the second column of \(\rho(\tau)-I\) recovers the
line, with a unit top entry. In particular the unramified quotient
is already determined by the matrices. The chart is stable under
change of frame for the same reason as in the unramified case.
Scaling both upper parameters by 2 and cancelling on lattices
gives exactly the ordinary crystalline points, including after
coefficient extension. The ordinary shape here also follows from
KW Lemma 3.5 and Proposition 3.6. The ring is smooth of relative
dimension four.

Here is the precise binary test used below. Write \(N_0=E_{12}\)
and \(\bar\rho=1+cN_0\). For any two quadratic **unit** characters
\(A_0,B_0\) the deformation
\[
          (1+\xi(A_0 I+B_0 N_0))\bar\rho,\qquad \xi^2=0 ,
 \tag{3}
\]
lies in the chart. Indeed the variation of the mark contributes
the unramified diagonal bit and the shear contributes \(c\) on
the diagonal. These span the unit characters. To check the upper
entry, divide the triangular representation by its quotient.
The upper cocycle then has twisting character \(\chi\psi^{-2}\).
On inertia the \(T\)-linear terms of the two upper coefficients
vanish modulo two. Twisting the triangular family by the unramified
quadratic character sends \((\alpha,u,v)\) to
\((-\alpha,u,-v)\) and fixes inertia, by the determining property
of the scalar chart. Thus \(f_i(T)=f_i(-2-T)\) for inertia \(i\).
Comparing linear coefficients gives \(2f_i'(0)\equiv0\bmod4\)
since \(n(-2)^{n-1}\) is divisible by four for \(n\ge2\).
Thus \(f_i'(0)\equiv0\bmod2\). For \(h_i\) use the identical vanishing
modulo two proved in the cited chart. Over the binary dual numbers
the twisting character is trivial, so the resulting normalized
upper variation is a character with zero inertia for a pure mark
change. The shear adds \(c\) to the normalized upper variation
per unit slope, since \(c^2=c\). Finally the two upper variables
give the two unit characters by their values on \(\tau,F\)
and the scalar finite flat test. They correct the upper variation
to any desired \(B_0\), proving (3).

### Supersingular chart and its Kummer line

Use KW §§3.2.3–4. In the irreducible case of weight two at \(p=2\)
they give the unframed smooth crystalline ring
\(\mathbb Z_2[[\lambda]]\) with determinant fixed and framed
relative dimension four. In the displayed filtered module of
§3.2.3 the trace of crystalline Frobenius is the integral parameter
\(\lambda\), in the contravariant convention giving the weight-two
Hecke eigenvalue. Equivalently take the dual when using the Tate
module convention. This integral trace will supply \(T_2\).
There is no ordinary mark.

**Lemma (The supersingular crystalline tangent projects onto the Kummer line).**

Under \({\rm ad}^0 V\to V\) with scalar kernel, the local unframed
fixed-determinant crystalline tangent maps onto the image of
\(E(\mathbb Q_2)/2\) in \(H^1(\mathbb Q_2,V)\).

*Proof.* Take a good integral model, with \(a_1\) even and
\(a_3\) odd by supersingularity and nonsingularity modulo two.
Completing the square gives \(y^2=f(x)\) with
\[
 f(x)=x^3+A_2 x^2+A_4 x+A_6+1/4,\qquad A_i\in\mathbb Z_2 .
\]
In fact \(a_3^2\equiv1\bmod8\). Write \(\pi^3=2\) and
\(L=\mathbb Q_2(\pi)\). Substituting \(x=z/\pi^2\) and multiplying
by four gives \(z^3+1\) modulo \(\pi^2\). The simple root \(-1\)
lifts to \(z=-1+O(\pi^2)\). The resulting root \(r_0=z/\pi^2\)
of \(f\) has valuation \(-2/3\), so generates \(L\). The splitting
field is its normal closure with group \(S_3\), as asserted.
This gives absolute irreducibility and identifies all such
two-torsion modules by matching the root in \(L\).

Pairing with the point \(v=(r_0,0)\) over \(L\) identifies local
cohomology with the square-norm subgroup of \(L^\times/L^{\times2}\)
by the cubic permutation description. For a point \(P_0\) its
Kummer coordinate is \(x(P_0)-r_0\). Indeed, putting
\(X=x(H)-r_0\) for \(2H=P_0\) gives
\[
 x(2H)-r_0=\left((X^2-f'(r_0))/(2y(H))\right)^2 .
\]
Translation by \(v\) fixes this square root. Its sign character
under translations by \(V\) is nontrivial since \(x-r_0\) is
not a square on the elliptic curve (its half-divisor is nonprincipal).
This is precisely pairing with \(v\).

The local quotient by doubling has dimension one by the open
formal subgroup and absence of rational two-torsion. Choose the
point of formal parameter \(-x/y_{\rm original}=2\).
Then \(4x(P_0)\equiv1\bmod4\) by the formal expansion
\(x(t)=t^{-2}-a_1 t^{-1}+O(1)\). Hence its square class is represented by
\[
                4(x(P_0)-r_0)\equiv 1+\pi^4
                             \pmod{\pi^6}.
\]
After division by \((1+\pi^2)^2\) this becomes \(1+\pi^5\)
modulo \(\pi^6\). It is nonsquare. The first nonzero valuation
of \((1+h)^2-1\) below six must be even. Moreover two square-norm
representatives agreeing modulo \(\pi^6\) among units have the
same class. Their quotient is in \(1+4\mathcal O_L\), representing
at most the unramified quadratic character by the equation
\(Y^2+Y=(u-1)/4\). Its nontrivial class is the restriction of the
unramified class over \(\mathbb Q_2\), with nonsquare norm by odd
degree.

Now compare the good supersingular curves
\[
              E_i:\quad y^2+y=x^3+i x^2,\qquad i=0,1 .
\]
Their discriminants are \(-27,-43\). Choose bases of the Tate
modules matching the residual representations. The difference
of their two maps to \(\mathbb Z/4\) on the crystalline ring,
divided by two, is a binary derivation since the maps agree modulo
two. Its cocycle is \((\rho_1\rho_0^{-1}-I)/2\bmod2\).
On \(G_L\) the pairing of its plane projection with \(v\)
is the lower left entry in a basis starting with \(v\), by the
[plane section](HECKE_WATKINS_LOCAL_DEFECT.md#from-descent-to-cotangent-length).
This is the difference of the two permutation characters on the
pairs of cyclic order-four subgroups over \(v\). Indeed such
subgroups are the two lift lines generated by \(e_1+2b e_2\)
modulo four, and the change in \(b\) is the lower left entry
divided by two.

For each model the halves of \(v\) modulo sign have coordinates
\(x=r_i\pm\sqrt{f_i'(r_i)}\) by the same duplication identity,
where \(r_i\) is the root in \(L\). The resulting difference
therefore has square class
\[
 \frac{3r_1^2+2r_1}{3r_0^2}
       \ \sim\ 1+\frac{2}{3r_1}
       \ \equiv\ 1+\pi^5 \pmod{\pi^6}.
\]
It has square norm since it comes from the plane. Thus the
projection is exactly the nonzero Kummer class. Changing a frame
does not affect it in plane cohomology. Indeed trace-zero
coboundaries give plane coboundaries, and conjugation by a
trace-one matrix of order three gives the scalar sign cocycle.
The one-dimensional crystalline tangent therefore has the claimed
image. \(\square\)

## The minimal comparison

**Proposition (Minimal comparison at ramified two).**

For the charts above at level \(M\), the strict fixed-determinant
minimal ring with the original tame and real conditions of
[the integral comparison](HECKE_WATKINS_LOCAL_DEFECT.md#finiteness-and-the-integral-comparison)
is finite flat over \(\mathbb Z_2\) and equals the full integral
Hecke block. It is a regular parameter quotient of the framed
dyadic ring with auxiliary variables.

*Proof.* The integral equation count in that comparison uses only
the transvection primes \(P\), the residual \(S_3\) image,
the odd real chart, and an actual framed local ring of relative
dimension four at 2. Here take the real indicator to be one
when complex conjugation acts trivially, zero otherwise.
In particular the same invariant saves the last tame equation.
No restriction on \(D\bmod8\) enters that count. It suffices to
prove finiteness of the special fibre. We do this **before**
requiring a characteristic-zero eigenform at level \(M\).

If there is a curve in the special fibre, its global trace is
nonconstant by absolute irreducibility. In the ordinary case
the mark is determined by the matrices and in the supersingular
case there is no mark. Apply the argument
[getting into completed forms](HECKE_WATKINS_LOCAL_DEFECT.md#the-split-imaginary-case-and-characteristic-two-support)
using \(V_2(E)\) for the modular seed, all bad primes of \(E\)
in the allowed set, and the same FM §§6–7. The seed is
non-virtually-solvable by multiplicative inertia. The residual
image is absolutely irreducible, so again there are no marks
in FM's transverse chart. The argument through Lemmas 7.4–5,
including the starting curve supplied by FM §7.4, makes this
family pro-modular after restriction to a totally real solvable
extension \(F\) of even degree split completely at 2. The trace
stays nonconstant as in that proof. Use the completed forms at
the resulting fixed tame level.

In the ramified ordinary case the residual semisimplification
at 2 is scalar and in characteristic two the local **trace**
is unramified with roots \(\alpha,\alpha^{-1}\). The extension
itself need not be unramified. The scalar-block argument there
works verbatim. It uses only these traces and determinants
in the central action, so excludes the curve.

### Supersingular support in completed forms

We give the replacement argument for the irreducible local
residue. Use \(R_v,E_v,P_v,R,E_{\rm loc},M_F,L\) as in the
[proof for scalar blocks](HECKE_WATKINS_LOCAL_DEFECT.md#the-split-imaginary-case-and-characteristic-two-support),
with the corresponding local blocks at \(v\mid2\). In particular
\(L\) is the projective-generator module for \(M_F\), finite
and faithful over the Hecke summand and finite over \(R\).
We use FM Propositions 4.1–2 and
[Paškūnas–Tung (PT)](https://arxiv.org/pdf/2104.08948v2)
with the cyclotomic twist in FM §4.2.

First \(R_v\to E_v\) is surjective in this case. Indeed the
residual block is supersingular (PT §4.1, case (i)), with a single
absolutely split simple after residue extension. The ring \(E_v\)
is local with residue \(k\) by PT §4.1. By PT Proposition 4.18
the completed group algebra maps onto \(M_2(E_v^{\rm op})\),
with \(g+\det(g)g^{-1}=T(g)\) by PT Proposition 6.6. Reduce
this matrix algebra modulo the maximal ideal of \(R_v\).
It is finite-dimensional by PT Corollary 6.4 and maps onto
\(M_2(k)\) by reducing further modulo the radical of \(E_v\).

For an element \(x\) of this last kernel and any \(y\), choose
group algebra lifts. Write \(*\) for the linear anti-involution
\(g\mapsto\det(g)g^{-1}\) on lifts. The image of \(w+w^*\)
is scalar, equal to the matrix trace of the final reduction
of \(w\), by the group element formula and linearity. Thus
\(x^*=-x\) and \(yx+(yx)^*=0\) in the first reduction.
So \(yx=x y^*\). Comparing \((yz)x\) with \(y(zx)\)
gives \(x[z^*,y^*]=0\), where brackets are additive commutators.
Choose lifts of the two opposite matrix units. The resulting
commutator maps to an invertible matrix and is itself invertible
since the last kernel lies in the radical. Thus \(x=0\).
The central fibre of \(E_v\) has dimension one, proving the
surjection by Nakayama. In particular \(E_v\) is commutative.

For an open compact subgroup \(J\subseteq\mathrm{GL}_2(\mathbb Z_2)\)
and a lattice \(W\) in an algebraic representation let
\[
                        C_v(J,W)=(P_v\otimes_{\mathcal O} W)_J
\]
be the compact coinvariants, taking closed relations. These
are finite \(R_v\)-modules. Indeed \(P_v\) modulo the maximal
ideal of \(E_v\) is the compact dual of the admissible simple
by the one-simple block equivalence. After the finite twist its
coinvariants are finite-dimensional (shrink \(J\) to trivialize
the reduced twist). Apply compact Nakayama. Here the submodules
given by the maximal ideal are closed since it has finitely many
generators and the modules are compact.

For some **fixed** \(J,W\) the support of \(C_v(J,W)\) contains
the entire local crystalline locus of KW above, twisted as in
FM. To see this take the uncountable set of coefficient points
\(\lambda\in 2\mathbb Z_2\). They give absolutely irreducible
regular crystalline representations by the residual irreducibility.
For each, PT Proposition 6.11 gives the irreducible unitary Banach
representation with the prescribed central pseudorepresentation.
It has locally algebraic vectors by
[Colmez, Theorem 0.20](https://webusers.imj-prg.fr/~pierre.colmez/kirilov.pdf#page=17)
and [Colmez–Dospinescu–Paškūnas, Theorems 1.1 and 1.3](https://webusers.imj-prg.fr/~pierre.colmez/PCD.pdf),
with the normalization of FM §§4.2 and 8.8. Thus some algebraic
type has a nonzero map into it on an open compact subgroup.
After scaling take this map into a stable lattice. The dual
lattice is a compact block object; its generator module is
finite after inverting 2 and has this central point. By the
block equivalence, taking compact coinvariants after twisting
therefore gives a nonzero fibre of \(C_v(J,W)\). Here the
dual of a map from \(W\) pairs the compact module tensored
with \(W\) to the coefficients. Finite coefficient extension
does not affect nonvanishing. Equivalently map a copy of the
projective generator into the compact dual lattice on which
the pairing is nonzero, using that these images topologically
generate. The central action is the specified one on the
lattice by torsion-freeness.

There are only countably many principal congruence subgroups
and standard algebraic types \(\mathrm{Sym}^a\otimes\det^b\).
One pair works on infinitely many of these points. Their density
in the integral disk follows since a nonzero power series over
the coefficient DVR has only finitely many zeros in
\(2\mathbb Z_2\) by Weierstrass preparation. The closed support
therefore contains the image of the whole crystalline disk,
including its special fibre. In particular it contains the local
central point of our putative characteristic-two curve. This
step uses the integral disk of KW and explains why a statement
only about the global characteristic-zero points would be inadequate.

Take such pairs at all dyadic places. Let \(C\) be the completed
external tensor of the \(C_v\), \(J_*\) the product of their groups
and \(W_*\) the tensor of their lattices. Then
\[
               (M_F\otimes W_*)_{J_*}
                     \simeq L\otimes_{E_{\rm loc}} C .
\]
Indeed \(M_F=L\widehat\otimes_{E_{\rm loc}}\widehat\otimes_v P_v\)
by the product equivalence. Coinvariants commute with these
completed tensor products by taking the closed relations,
or by using finite presentations of \(L\) and right exactness.
On the right all modules are finite over \(R\). At the curve
point the \(L\)-fibre is nonzero by faithfulness, finiteness
and Nakayama. Each \(C_v\)-fibre is nonzero, so their tensor
over the common residue field is nonzero. Since \(R\to E_{\rm loc}\)
is surjective, the fibre of the displayed tensor product is
also nonzero.

On the other hand the left side is finite over \(\mathcal O\)
by admissibility of completed forms, FM Proposition 4.1, reducing
the finite lattice modulo the uniformiser first. It cannot support
a nonconstant characteristic-two central point. A constant
central point is impossible by finiteness of the completed Hecke
algebra over \(R\) in FM Proposition 4.2. This excludes the curve
and proves finiteness of the original special fibre.

### Generic fibre and the integral order

The integral count now gives a finite flat parameter presentation,
in particular characteristic-zero points. Each point is absolutely
irreducible, odd, crystalline of weights \(0,1\) and unramified
outside \(2M\), hence modular by FM Theorem 1.1. The tame inertia
at each prime of \(P\) is nontrivial unipotent. Local compatibility
as in the [generic comparison](HECKE_WATKINS_LOCAL_DEFECT.md#finiteness-and-the-integral-comparison)
gives exactly level \(M\), weight two and trivial character.
The points are non-CM by multiplicative inertia.
For dual-number points at 2 use
[Kisin, Theorem 1.2.2](https://people.math.harvard.edu/~kisin/dvifiles/licm.pdf#page=7)
with trivial inertial type. The crystalline quotient for finite
local coefficient algebras maps to the charts since its kernel
vanishes on the dense crystalline coefficient points there.
Consequently the tangents are crystalline. The rest of the
generic argument, including Newton–Thorne adjoint vanishing,
applies unchanged. Thus the generic fibre is reduced.

Conversely every eigenpacket in the block gives a point, by
the same tame basis and the crystalline condition. In the
supersingular case the integral \(T_2\) is supplied by the
trace in KW §3.2.3. In the ordinary case it is
\(\alpha+2/\alpha\). Thus the trace descent map onto the
integral order is surjective, with generic isomorphism.
Flatness proves the proposition. \(\square\)

## Proof of the degree bound

Use the [mixed parameter argument](HECKE_WATKINS_LOCAL_DEFECT.md#lifting-the-comparison-and-measuring-the-defect)
with the smooth framed chart at 2 in either case. For clarity,
the [integral new quotient lemma](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/old-and-new.tex)
requires odd level and absolute irreducibility, and explicitly
allows nonordinary blocks. At all sublevels the dyadic character
or crystalline trace used above gives \(T_2\). The all-old
problem adds just the monic roots at \(A\). The old and full
ambient types are now both one. The same injection of the old
socle, lifts of the common equations and determinant calculation
therefore prove (2) and
\[
                 v_2(m_E)=\ell\Psi_B+\sum_{p\in A}m_p .
 \tag{4}
\]
The only matrices in the determinantal calculation are at \(R\).
The [congruence-number comparison](HECKE_WATKINS_SCALAR_AT_TWO.md#allens-chain-with-a-defect)
applies since the level is odd.

It remains to show
\[
 e(B)\ \ge\ \dim\operatorname{Sel}_2(E)-j+k-1+t+2r .
 \tag{5}
\]
Use the [tangent construction](HECKE_WATKINS_LOCAL_DEFECT.md#from-descent-to-cotangent-length)
with the same section \(v\mapsto N_v+I\) for \(v\ne0\).
The [odd local Kummer equations](HECKE_WATKINS_SPLIT_PRIMES.md#the-local-equations)
are unchanged. At \(P\) the class is unramified, at \(Q\)
imposing \(w_q=0\) costs at most \(j\) and one prescribes the
scalar inertia bit \(z_q\), and at \(R\) the two matrices impose
no binary condition. All \(t+r\) added marks are free. The
full scalar character space before the prescribed inertia bits
is generated by the primes in \(P\cup A\) and \(-1,2\).
There is no extra real condition and passage to strict conjugacy
costs at most one dimension as in the cited construction.

* In the ordinary case impose zero connected pairing at 2.
  This costs at most one dimension. Indeed the Kummer class
  extends over \(\mathbb Z_2\) by good reduction. Its pairing
  with the connected point is the image in the constant étale
  quotient, hence unramified. If this vanishes then the flat
  class comes from \(H^1(\mathbb Z_2,\mu_2)\) by exactness,
  since the unramified character injects into generic cohomology.
  Consequently locally the plane cocycle can be represented by
  \(\theta v\) for a unit character and the connected vector \(v\).
  The remaining changes of representative are coboundaries.
  Use only odd primes and \(-1\) for the scalar characters. At
  2 all these are unit classes, so (3) permits the lifted cocycle.
  This leaves \(k+r+1\) free scalar choices in dimension after
  fixing the bits at \(Q\). Subtracting the connected test and
  the conjugacy loss gives (5).
* In the supersingular case the local Kummer class lifts to
  the crystalline tangent by the lemma. The difference from
  the chosen global lift at 2 can be corrected by a scalar
  character up to conjugacy, by the equivariant splitting.
  The unramified scalar character is already a coboundary in
  the full matrix module. Conjugate infinitesimally by the
  matrix of a three-cycle. It commutes with inertia and gives
  the identity difference at a transposition, which is exactly
  the unramified sign character here. Thus it suffices to
  correct modulo the unramified character. The classes of
  \(-1,2\) span that quotient of the local square-class space
  and change none of the odd inertia bits. There remain \(k+r\)
  scalar choices in dimension with no loss of a plane test.
  Subtracting at most one for conjugacy again gives (5).

Combining (2), (4) and (5) with
\(\ell\Phi_B=e(B)+\ell(2\Phi_B)\) gives (1). Indeed each
completely split prime contributes at least
\(2+3(a(p)-1)-2a(p)+m_p=m_p+a(p)-1\), and
\(\sum_Q m_q\ge t\ge j\). This finishes the proof. \(\square\)

## Scope and checks

The proof uses the preprint results identified above for both
ramified cases. The special-fibre support argument and the
projection of the supersingular tangent are separate steps.
Neither the finite examples in the odd-discriminant calculation
nor a characteristic-zero modularity theorem by itself proves
the required finiteness. The proof does not cover even conductor,
nonsquarefree conductor, or other mod-two images.
