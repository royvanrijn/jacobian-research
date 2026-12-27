# Bounded-degree points on Noether–Lefschetz and Hassett divisors

At fixed primitive polarization square, the geometric Picard discriminant
bound puts **all** bounded-degree K3 Picard jumps into an explicit finite
union of divisors. The total projective degree of that union gives a bound
linear in the degree of any curve of generic Picard rank one, including
open curves. The same argument applies to special smooth cubic fourfolds.

There are two steps. In the quotient by the distinguished class, squared
length measures the discriminant of a rank-two lattice. In the orthogonal
period space, one row of the modular transformation law bounds the sum of
the degrees of all divisors up to a given length. Positivity avoids any
need for coefficient estimates for individual cusp forms.

Work in characteristic zero with a complex embedding. All lattices and
ranks are geometric. Degrees of arithmetic points mean absolute residue
degrees over \(\mathbb Q\), with \(D\ge1\) integral. We give both the
bound when a model of degree at most \(D\) is supplied and the bound for
points on the **coarse** moduli space. These written deductions use the
same geometric endomorphism input as the two discriminant results.
Independent review remains open.

## A short saturated plane

**Lemma (Projected minimum).**

Let \(P\) be a nondegenerate integral lattice of rank \(j+1\ge2\) with
primitive \(u\) of square \(H>0\). Suppose \(u^\perp_P\) is definite
of either sign. If \(|\det P|\le T\), there is a saturated plane in \(P\)
containing \(u\) of absolute discriminant
\[
  0<\Delta\le R_j(H,T):=\left\lfloor j H^{1-1/j}T^{1/j}\right\rfloor .
                                                               \tag{1}
\]
For \(1\le j\le J\), one can use \(R(H,T,J)=\max(T,J^2H)\)
for integral \(T\). If \(j=1\) the only plane is \(P\).

*Proof.* Project \(x\) to \(x'=x-(x,u)u/H\), identifying
\(P/\mathbb Zu\) with a positive definite lattice after reversing sign
if needed. Extend \(u\) to a basis. The Schur complement of \(H\) in
the Gram matrix gives determinant \(|\det P|/H\) for this lattice.
In orthonormal coordinates a cube of half-side
\(s>(|\det P|/H)^{1/(2j)}\) has volume greater than \(2^j\) times
its covolume. Two points of the half-sized cube agree modulo the
lattice by integration over a fundamental domain. Their nonzero
difference has squared length at most \(js^2\). Let \(s\) decrease
to the threshold, using discreteness.

A shortest nonzero projection is primitive. Lift it to \(x\). The quotient
by \(\mathbb Zu+\mathbb Zx\) is torsion-free, and
\[
 \Delta=|H x^2-(u,x)^2|=H\,|(x')^2|.
\]
This proves (1). For \(j\ge2\), \(j\le (J^2)^{1-1/j}\), so the bound is
at most the weighted geometric mean of \(J^2H\) and \(T\).
\(\square\)

In both applications \(P\) is primitive in a unimodular cohomology
lattice \(V\). Thus the plane stays saturated in \(V\). Put
\(M=u^\perp_V\). Restriction gives \(V/\mathbb Zu\simeq M^\vee\)
by unimodularity and primitivity of \(M\), so \(x'\) is primitive
**in the dual**. The gluing identifies \(M^\vee/M\) with
\(\mathbb Z/H\) via \((x,u)\bmod H\). Indeed the kernel consists
of \(M+\mathbb Zu\) and \(u\) has divisibility one in \(V\).
The hyperplane of \(x'\) has positive Fourier index
\[
                         m=\Delta/(2H).                          \tag{2}
\]
We use the form of signature \((2,n)\) on \(M\), reversing the
ambient sign in the cubic case, so \(m=-(x',x')_M/2\).

## The K3 list

For a K3 surface over a number field of degree at most \(E\) use the
[geometric discriminant proposition](K3_UNIFORM_POLARIZATIONS.md#two-discriminant-comparisons)
and its [endomorphism input](K3_UNIFORM_POLARIZATIONS.md#the-endomorphism-input).
With Mathlib's Ackermann function set
\[
 n_0=2^{28},\quad g_0=2^{27},\quad c_0=2\cdot3^{784},\quad
 a=\operatorname{ack}(6,g_0+9),\qquad
 B(E)=g_0^{56} n_0^{n_0^2}(a c_0 E)^a .
\]

**Theorem (K3 divisors).**

Fix an even square \(H>0\). Take \(E=D\) for surfaces given over
fields of degree at most \(D\), or \(E=3^{484}D\) for all coarse
points of degree at most \(D\) in primitively polarized K3 moduli.
Set \(R_K=\max(B(E),361H)\). Every such point with \(\rho>1\) lies on
one of the following primitive Noether–Lefschetz divisors. Enumerate
\[
 0\le b\le H/2,\qquad 1\le\Delta\le R_K,\qquad
 \Delta\equiv b^2\pmod{2H},
 \qquad
 \begin{pmatrix}H&b\\ b&(b^2-\Delta)/H\end{pmatrix}.            \tag{3}
\]
Take the locus of saturated copies with the first vector the polarization.
Omit empty loci. There are at most
\((H/2+1)\lceil R_K/(2H)\rceil\) divisors. On the stratum
\(\rho=1+j\) one may replace \(R_K\) by \(R_j(H,B(E))\).

*Proof.* First address descent. A coarse point over \(k\) specifies
a Galois-stable isomorphism class of polarized pairs over \(\bar k\).
Use the moduli convention of [Madapusi Pera, §§2.1–2.3 and 2.10,
Propositions 2.2 and 2.11](https://arxiv.org/pdf/1301.6326v3).
Attach an arbitrary ordered frame of \(H^2_{\mathrm{et}}(X_{\bar k},
\mathbb F_3(1))\). There are at most
\(|\mathrm{GL}_{22}(\mathbb F_3)|<3^{484}\) isomorphism classes
of framed lifts over this point. Polarized automorphisms form a finite
group (separated Deligne–Mumford moduli). They act faithfully on
integral cohomology by [global Torelli, Huybrechts, Chapter 7,
Theorem 5.3](https://www.math.uni-bonn.de/people/huybrech/K3Global.pdf#page=135).
Comparison and torsion-freeness of \(1+3M_{22}(\mathbb Z_3)\)
by the logarithm give trivial stabilizers of frames.

The stabilizer of a framed isomorphism class therefore gives a field of
degree at most \(3^{484}\) over \(k\) with a model. Indeed the unique
isomorphisms from its conjugates satisfy the cocycle condition and are
defined over a finite extension after enlarging a field of definition
of the framed object. Descent is effective by the stack property.
Equivalently, a tensor product over the finite descent group of translates
of an ample bundle is equivariantly ample and descends the projective
surface. The invariant polarization class suffices. No universal family
on the coarse space or descent of its primitive line bundle is assumed.

Apply (1) to the geometric Picard lattice with \(u\) the polarization.
It is primitive in \(H^2(X,\mathbb Z)\) by Lefschetz \((1,1)\), even,
of signature \((1,j)\) with \(j\le19\), and has discriminant at most
\(B(E)\). Replacing \(x\) by \(\pm x+tu\) gives the displayed range
of \(b\). Evenness is exactly the congruence in (3).

For the period interpretation use [Maulik–Pandharipande,
§4.4, Lemma 3](https://arxiv.org/pdf/0705.1653#page=30) with
\(l=H\) and degree \(b\), and [Bruinier–Möller, §2, (13)–(14),
§4 and Lemma 4.3](https://arxiv.org/pdf/1705.05534).
The ample moduli space is open in the discriminant-kernel quotient
for \(M=U^2\oplus E_8(-1)^2\oplus\langle-H\rangle\).
Conversely an integral lift of a dual vector orthogonal to the period
has type \((1,1)\). Primitivity in the dual imposes saturation as above.
The two hyperbolic planes give a single orbit for each primitive
norm and residue, with opposite signs defining the same hyperplane.
This gives irreducibility on the open when nonempty. For each \(b\)
there are at most \(\lceil R_K/(2H)\rceil\) positive integers in
the prescribed residue class. \(\square\)

For example, the lattice generated by a quartic polarization and a
line has \(H=4,b=1,x^2=-2\), giving \(\Delta=9\) and \(m=9/8\).
For a nonprimitive polarization of fixed square \(H\) the same
procedure applies separately to its primitive roots of even square
\(H/q^2\), \(q\ge1\). The root is unique in the torsion-free Picard
group and the operation on isomorphism classes is Galois equivariant.

## Cubic fourfolds

Use the [hyperkähler trace projection proposition](HYPERKAHLER_SHAFAREVICH.md#the-trace-determinant-without-reduction-hypotheses)
for \(K3^{[2]}\), with \(b_2=23,\delta=2\). Its constants are
\[
 t=186,\quad s=188,\quad g=2^{186},\quad m_0=192^{529},\quad
 c_g=\operatorname{ack}(6,g+9),\qquad
 Z(E)=g^{188}(2g)^{(2g)^2}(c_g m_0 E)^{c_g}.
\]
Thus \(P_0(E)=2Z(E)\). Neither good reduction nor a field of
definition of additional algebraic classes is required.

**Theorem (Least Hassett discriminant).**

Here special means \(A\) has rank at least two in the following notation.
Let \(Y\) be a smooth special cubic fourfold over a number field of
degree at most \(D\). Put \(E=D\). For a coarse moduli point of degree
at most \(D\) one can instead use \(E=3^{35}D\). Write
\(A=H^4(Y_{\mathbb C},\mathbb Z)\cap H^{2,2}\), of rank \(1+j\).
Then
\[
 \det A\le Z(E),\qquad
 Y\in\mathcal C_d\quad\text{for some}\quad
 6<d\le R_j(3,Z(E))\le Z(E),\quad d\equiv0,2\pmod6 .            \tag{4}
\]
For \(j=1\), \(d=\det A\) is the unique label.

*Proof.* For the coarse assertion consider the orbit of a geometric
equation in \(\mathbb P^{55}\). It is Galois stable over the residue
field, since isomorphism here is projective equivalence
([Hassett, §2.2](https://doi.org/10.1023/A:1001706324425)).
Its closure of dimension \(r\le35\) has degree at most \(3^r\).
Indeed the orbit is parametrized by invertible matrices in
\(\mathbb P^{35}\) by substituting linear forms, a rational map given
by cubics. Restriction to a general \(r\)-plane remains dominant and
generically finite, since it meets a general fibre of dimension
\(35-r\) away from the boundary. Intersect the image with \(r\)
general hyperplanes. Each intersection point has at least one isolated
preimage away from the base locus, and projective Bézout bounds these
by \(3^r\). A general complementary linear section of the orbit closure
over the infinite residue field avoids its smaller-dimensional boundary
and supplies an equation over an extension of degree at most \(3^{35}\).

Let \(u=h^2\) be the square of the hyperplane class. It is primitive
since \(u^2=3\). The Fano variety \(F(Y)\) is defined over the equation
field and is of type \(K3^{[2]}\). By [Beauville–Donagi, Propositions
1, 2, 4 and 6, §§2–3](https://math.univ-cotedazur.fr/u/beauvill/pubs/bd.pdf)
the incidence map gives an integral Hodge isomorphism after twist,
sending \(u\) to the Plücker class of square 6 and reversing the pairing
on primitive cohomology. See also [Hassett, Propositions 2.1.1–2.1.2](https://doi.org/10.1023/A:1001706324425).
In particular \(A\) maps onto \(\mathrm{NS}(F(Y)_{\mathbb C})\)
by Lefschetz \((1,1)\). In the rational splitting along \(u\) the
form changes by a factor 2 on that line and by \(-1\) on the other
\(j\) dimensions. The determinant ratio is basis independent, giving
\[
                  |\det\mathrm{NS}(F(Y))|=2\det A.
\]
There is no integral splitting assumption here. Equivalently, the
orthogonal complement of \(A\) maps anti-isometrically onto the
transcendental lattice of \(F(Y)\), and \(H^4(Y,\mathbb Z)\) is
unimodular. Both calculations give the first bound of (4).

The lattice \(A\) is positive definite, saturated and has rank at most
21 by the Hodge numbers and Hodge–Riemann relations. Apply (1) with
\(H=3\), \(J=20\), observing that \(Z(E)\ge1200\).
The resulting saturated plane is exactly a labelling in the sense of
[Hassett, Theorem 1.0.1, §§3.1–3.2 and 4.2–4.4](https://doi.org/10.1023/A:1001706324425).
This gives the stated range and congruences. In the cubic period
quotient the primitive lattice with sign reversed is
\(U^2\oplus E_8(-1)^2\oplus A_2(-1)\). The group fixing \(u\)
restricts to the discriminant kernel by unimodular gluing, with the
component-preserving condition on a connected domain. The period map
is an algebraic open immersion by Hassett, Theorem 2.2.1 and Proposition
2.2.2. Formula (2) puts \(\mathcal C_d\) in the Heegner divisor
at \(d/6\), with zero residue for \(3\mid d\) and one of the opposite
nonzero residues otherwise. Only inclusion is needed, as in
[Agostini–Barros–Lai, (3.1)](https://arxiv.org/pdf/2011.11025#page=8).
\(\square\)

A cubic containing a plane has the matrix with rows \((3,1),(1,3)\)
for \(u\) and the plane class (Hassett, §4.1.1). Its determinant 8
corresponds to absolute determinant 16 on the image of that sublattice.
The bound concerns the **least** label. It controls neither all labels
in higher rank nor the existence of an associated untwisted K3 surface.

In particular, on any \(\mathcal C_d\) with \(d>Z(3^{35}D)\), all
coarse points of degree at most \(D\) lie in the finite union
\[
  \bigcup_{\substack{6<e\le Z(3^{35}D)\\ e\equiv0,2\bmod 6}}
                    (\mathcal C_d\cap\mathcal C_e).
\]
Each intersection is proper in \(\mathcal C_d\). At a very general
period of its labelling hyperplane only the rational span of that
plane is algebraic, since every independent integral class cuts a
proper hyperplane section and there are countably many. Saturation
then forces the unique label \(d\). This non-density statement also
applies on the admissible divisors considered in the OpenAI preprint.

## The degree of all the relevant divisors

Let \(X=\Gamma\backslash\mathcal D\) be either full period quotient
above, with \(M\) of signature \((2,n)\), discriminant group
\(G=M^\vee/M\) of order \(H\), and \(\Gamma=\widetilde O^+(M)\).
Use the Baily–Borel compactification \(\bar X\) and fix an embedding by
a very ample power \(w\) of the positive weight-one automorphic
bundle \(\lambda\). Write \(V_X=\deg\bar X\) in that embedding.
The numbers \(w,V_X\) are fixed geometric data, independent of the
curve and field. Write \(Z(m,\gamma)\) for the full Heegner divisor
from all \(v\in M+\gamma\) with \(v^2=-2m\), including imprimitive
vectors. Use the convention of summing over vectors on the domain,
so both signs count when \(\gamma=-\gamma\).

**Proposition (Total Heegner degree).**

For every \(L>0\) the reduced union of the closures of all \(Z(m,\gamma)\)
with \(0<m\le L\) has projective degree at most
\[
  \frac{2 e^{2\pi} V_X}{w}
      \left(1+\sqrt H\, L^{1+n/2}\right).                       \tag{5}
\]

*Proof.* First work at neat normal level, for instance the kernel
of reduction modulo three in \(\Gamma\). Its eigenvalues lie in
\(1+3\overline{\mathbb Z}_3\), which has no nontrivial torsion by
the logarithm. Write \(p:X'\to X\) for the finite quotient of degree
\(f\) on the underlying varieties. By [Looijenga, §2, before
Definition 2.2 and Theorem 2.4](https://arxiv.org/pdf/math/0201218),
the boundary consists of points and modular curves, and the weight
bundle is ample as a rational line bundle. The finite map extends
to the compactifications (take the finite group quotient upstairs,
or take invariants of the automorphic section ring).

Contract divisor classes on \(X'\) by
\[
  \ell(D)=f^{-1}\big(\overline D\cdot
                 (p^*\mathcal O_{\bar X}(1))^{n-1}\big).
\]
Normality and boundary codimension at least two identify the Weil
class groups before and after compactification, so the functional is
well-defined even if a closure fails to be Cartier. The projection
formula gives \(\ell(\lambda)=V_X/w=:h_X\). This is the degree
construction of [Agostini–Barros–Lai, §2.4, Corollary 2.5](https://arxiv.org/pdf/2011.11025#page=7).
Their §2.3 assumes even dimension. We use the metaplectic theorem
also for \(n=19\).

Specifically use [Maulik–Pandharipande, §§4.2–4.3, theorem on
pp. 29–30](https://arxiv.org/pdf/0705.1653#page=29) and the
finite-index formulation [Bruinier–Möller, §4, (16)](https://arxiv.org/pdf/1705.05534#page=10)
with lattice \(-M\). These give the Borcherds–McGraw modularity
statement in the vector-sum convention. In (16) the coefficient at
zero corresponds up to sign to the weight-one class, and all other
constant entries vanish. Equivalently, the zero term in
Maulik–Pandharipande is dual to the tautological period line. See
also [Borcherds, §4, Theorems 4.1 and 4.5](https://arxiv.org/pdf/alg-geom/9710002)
for the domain divisor convention and the Galois-span qualification
removed by McGraw as explained in Maulik–Pandharipande.
The contracted series has weight \(k=1+n/2\), type \(\rho_M^*\),
and components
\[
 F_\gamma(\tau)=-h_X\,{\bf1}_{\gamma=0}+
      \sum_{m>0} a(m,\gamma)e^{2\pi i m\tau},\qquad
 a(m,\gamma)=\ell(Z'(m,\gamma))\ge0 ,
\]
where the prime denotes the same domain sum at neat level. To see the
sign directly, the zero row of \(S\) gives, for \(y>0\),
\[
 F_0(i/y)=-\frac{y^k}{\sqrt H}\sum_{\gamma\in G}F_\gamma(iy).
\]
Indeed the phase is \(i^k\exp(2\pi i(2-n)/8)=-1\) for the standard
square root. A positive constant term would contradict this identity
at \(y=1\). Since \(F_0(i/y)\ge-h_X\),
\[
 \sum_{\gamma\in G}\sum_{m>0} a(m,\gamma)e^{-2\pi my}
             \le h_X(1+\sqrt H\,y^{-k}).                         \tag{6}
\]
Take \(y=1/L\). Each desired exponential is at least \(e^{-2\pi}\).

For a reduced component downstairs, the sum upstairs contains every
component above it with multiplicity at least one. Generic ramification
along a domain hyperplane has order at most two. Indeed an isometry
fixing an open part of the hyperplane projectively acts by a scalar
on the spanning orthogonal space (its isotropic lines lie in a finite
union of eigenspaces and the quadric is irreducible). The scalar and
the action on the normal line are each \(\pm1\). Modulo projective
scalars there are at most two possibilities. Thus the pushforward
of the reduced inverse image has multiplicity at least \(f/2\).
The projection formula now bounds the degree of the reduced union
by twice the sum in (6) without exponential weights up to \(L\).
This proves (5), including possible branch divisors. \(\square\)

## Counting points on curves

**Theorem (Arithmetic jump count).**

Let \(C\) be a geometrically integral algebraic curve in either
smooth moduli space, of generic geometric Picard rank one for K3,
or generically nonspecial for cubics. Use the degree of its projective
closure in the chosen period embedding. With the coarse choices of \(E\)
above, the number of geometric points on \(C\) of absolute residue
degree at most \(D\) with \(\rho>1\), respectively special, is at most
\[
 \frac{2e^{2\pi}V_X}{w}\deg(C)
       \left[1+\sqrt H\left(\frac{R_*}{2H}\right)^k\right],
 \qquad
 \begin{array}{c|c|c|c}
       &H&k&R_*\\ \hline
  \mathrm{K3}&\text{polarization square}&21/2&R_K\\
  \mathrm{cubic}&3&11&Z(E)
 \end{array}                                                     \tag{7}
\]
The bound also applies to the number of closed points over \(\mathbb Q\)
on a curve defined over \(\mathbb Q\). One may take \(E=D\) when
counting only points with models over fields of degree at most \(D\).

*Proof.* By (2)–(4) every point counted belongs to the union in (5)
with \(L=R_* /(2H)\). Its intersection with smooth moduli consists
of jumps, since each hyperplane gives an extra integral Hodge
direction after clearing denominators. Thus no component contains
\(C\). Projective Bézout bounds the number of points by the product
of the degrees even in an ambient projective space of higher
dimension. Explicitly, for each divisor component of dimension
\(n-1\), project generically to \(\mathbb P^n\) so its image is a
hypersurface of degree at most the component degree and misses the
image of a chosen point of \(C\) outside that component. This is
possible because a general projection centre misses the join of
the point and component, of dimension at most \(n\). Pulling the
hypersurface equation back cuts a nonzero section on the curve.
Sum over the components. The same proof counts points on the
normalization. A nonconstant parametrization from a smooth curve
costs its generic degree onto the image, by pulling those sections
back to the smooth projective completion. For parameters of degree
at most \(D\) the map must preserve that bound on image points,
as it does for a map over \(\mathbb Q\). \(\square\)

In particular (7) has the proposed form \(C_0\deg(C)D^A\). Use
\(A=21a/2\) for K3 and \(A=11c_g\) for cubics, and take \(C_0\)
to be the factor multiplying \(\deg(C)\) in (7) at \(D=1\).
Indeed \(R_*(D)\le R_*(1)D^{a}\) or \(R_*(1)D^{c_g}\),
respectively. For rank exactly \(1+j\) replace the cutoff in (7)
by (1) with \(T=B(E)\) or \(Z(E)\), obtaining exponent \(A/j\)
using the unrounded expression for the constant. These estimates
are explicit relative to \(w,V_X\). No numerical embedding of the
compactification is computed here.

## Comparison and review scope

* [Valloni, Theorems 1.1 and 1.3](https://arxiv.org/pdf/2210.07375#page=2)
  uses covers on a universal-family open for non-2-elementary \(L\).
  The Bombieri–Lang application treats a restricted subset in ranks
  1 through 11 and the whole jumping locus in rank 3 over a fixed
  field. Here (3) concerns rank-one polarization, including square
  two, and ranges over fields of bounded degree. It gives non-density
  because the listed divisors are proper.
* [Cadoret–Tamagawa, Theorem 1.1](https://webusers.imj-prg.fr/~anna.cadoret/UOI2.pdf)
  gives finiteness of bounded-degree non-open specializations for
  geometrically Lie perfect representations on a curve. Its bound on
  image indices outside the exceptional set is a different quantity
  from (7). [Goel, Theorem 1.1(2)](https://hexagonmath.org/pdf/2612.01229v1#page=4)
  uses announced pure Shimura inputs and bounds atypical intersections.
  Under the specified generic special-closure hypothesis it covers
  jumps of at least two on a curve without restricting point degrees.
  Equation (7) includes ordinary jumps of one with a degree restriction
  and needs no generic endomorphism-field hypothesis.
* [Maulik–Pandharipande, Corollary 3](https://arxiv.org/pdf/0705.1653#page=31)
  contracts against a family. [Li–Zhang, §§2–3, Theorem 2](https://arxiv.org/pdf/1203.1373)
  use weight 11 for cubic periods. We contract on the ambient quotient
  and bound reduced supports, so a curve may run to the boundary.
  The inclusion in a full Heegner divisor avoids identifying all
  imprimitive contributions with one saturated label.
* The [OpenAI preprint, introduction](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Irrational-cubic-fourfolds-with-geometric-K3-categories-September-24-2026/build/sections/introduction.tex)
  concerns very general complex cubics for sufficiently large
  admissible discriminants. A very general assertion can exclude
  every algebraic point. No rationality conclusion or input is used
  here.

The arithmetic inputs are internal written results using the geometric
branch of project 01. No replay of that input, independent mathematical
review, formal verification or novelty claim is made. Review should
check descent at coarse points, primitive dual vectors, the factor two
in the incidence comparison, the constant term and ramification in
(5), and the degree convention for a parametrized curve.
