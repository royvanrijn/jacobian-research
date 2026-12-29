# Conditional uniformity on Siegel threefold moduli

Write \(\mathcal A_3\) for the stack
of principally polarized abelian threefolds and \(A_3\) for its coarse
space of dimension six. On a fixed fine level the log canonical bundle is \(4\lambda\),
where \(\lambda\) denotes the Hodge determinant in additive notation.
The divisor of \(\chi_{18}\) pays more than the truncated cost of every
semistable contact of toric rank three. Two issues arise in descending
the estimate. A marking can ramify even at a point of potential good
reduction, and a rank-three contact can have fractional length. We treat
both on the smooth cover, including the cost of the field of definition.

## Result

Fix a number field \(F\) and an arbitrary finite set \(S_*\) of finite
places of \(F\). Use the absolute Hodge line height \(h_\lambda\)
on the minimal compactification, computed at the fixed level below.
It is defined up to \(O(1)\). A finite change of marking changes it by
\(O(1)\) since the line bundle is preserved.

**Theorem (Moving places on Siegel moduli and uniform image).**

Assume the bounded-degree truncated height inequality in (8). There
is a nonempty Zariski open \(U\subset A_3\) over \(F\) such that every
principally polarized \(A/F\) in \(U\) has a place in the following
set \(T_A\). Count only places outside \(S_*\) of residue characteristic
\(q>7\). Use the geometric toric rank \(t\) after semistable reduction
and the order \(m\le30\) of the finite inertia quotient by unipotent
inertia. Include either of the following types.

* For \(t=1,2\), the first Smith entry \(d_1\) of the geometric
  monodromy pairing over an extension of semistability of ramification
  index \(m\) satisfies \(t d_1<3m\). In particular \(d_1\le89\).
* For potential good reduction, the six descent eigenvalues of a tame
  generator, up to simultaneous multiplication by \(-1\), are
  \(1,1,1,1,\xi,\xi^{-1}\) for a primitive sixth root \(\xi\).

For every additional fixed finite set \(S\supset S_*\),
\[
 \sum_{v\in T_A\setminus S}\frac{\log {\rm N}v}{[F:\mathbb Q]}
       \ \ge\ \frac34 h_\lambda(A)-O_{F,S}(1).                    \tag{1}
\]
If \(A\) is semistable outside \(S_*\), only the first type occurs,
with \(d_1\le2\) in rank one and \(d_1=1\) in rank two.

Assume also the [threefold alternative](ABELIAN_THREEFOLD_TENSOR_INERTIA.md)
with its arithmetic inputs. There is a single \(B(F,S_*)\) such that
for every such \(A\) in \(U\) with \(\operatorname{MT}(A)=\operatorname{GSp}_6\),
**without any reduction assumption**,
\[
  \bar\rho_{A,p}(G_F)=\operatorname{GSp}_6(\mathbb F_p)
                    \quad\text{for all primes }p>B(F,S_*).
\]
In particular take \(S_*=\varnothing\) to have only \(F\) as parameter.
The alternative uses the
[uniform endomorphism-ring input](ABELIAN_SURFACE_ADELIC_IMAGE.md#uniform-control-of-subspaces-and-maps)
in dimension six over fields of bounded degree for residual splitting
and lifting. The witness assertion is independent of that input and of
Mumford–Tate.

[Abramovich and Várilly-Alvarado, Theorem A and §4](https://arxiv.org/pdf/1604.04571)
use Vojta and boundary ramification to exclude arbitrarily large full
level over a fixed field. Here the level used for heights stays fixed and the residual
prime varies. A proper residual tensor image would still allow large
torsion fields. We seek a local test of the tensor. The
[unmarked hyperelliptic argument](ABELIAN_THREEFOLD_UNMARKED_UNIFORMITY.md)
supplies a method for accounting for the field of a marking. The height,
the stabilizer representations and the interior modification below are
specific to the Siegel space. The open can avoid the entire hyperelliptic
divisor, where the previous argument remains useful.

## The fixed cover and the boundary order

Take \(N=47\). Over a fixed number field \(F_0\supset F\) containing
\(\mu_N\), fix the symplectic full level \(N\) space \(Y^o\) and use
the perfect cone compactification \(Y\) with reduced boundary \(\Delta\).
We allow further fixed finite enlargements of \(F_0\) for charts and
roots of unity. The symplectic component is geometrically integral
by the complex uniformization by Siegel space. Changing the basis
gives the action on the base of
\(G=\operatorname{Sp}_6(\mathbb F_N)/\{\pm I\}\), since negation
identifies opposite bases. The map \(Y^o\to (A_3)_{F_0}\) is the finite
quotient. We use the universal family with its full marking before
dividing the acting group by signs.

Here are the model facts and normalizations used in the proof.

* Use [Lan, revised dissertation, 14 March 2021](https://www.kwlan.org/articles/cpt-PEL-type-thesis-revision-dense.pdf),
  Remark 1.4.1.9, Theorems 1.4.1.11, 6.4.1.1(1)–(5),
  7.2.4.1(1)–(3) and 7.3.3.4, and Propositions 6.4.2.9 and 6.4.3.4.
  Principal level is neat. The fan below is invariant under integral
  change of cusp basis. The level action extends, \(Y\) is smooth
  projective, \(\Delta\) has simple normal crossings and the universal
  family extends as a semiabelian scheme, over the integers away from
  fixed primes. For its rank-three bundle \(\mathbb E\) of invariant
  differentials, logarithmic Kodaira–Spencer gives
  \[
     \Omega^1_Y(\log\Delta)\simeq\operatorname{Sym}^2\mathbb E,
     \qquad K_Y+\Delta\sim4\lambda,\qquad
     \lambda=\det\mathbb E .                                    \tag{2}
  \]
  In the principally polarized Siegel case the polarization identifies
  the two Hodge factors and the symmetry relations give the symmetric
  square. The isomorphism respects change of marking by naturality on
  the dense interior. The sign acts trivially on the square.
  The determinant line \(\lambda\) pulls back from an ample line on
  the minimal compactification, which contains \(Y^o\) as an open.
* For admissibility and projectivity of the perfect fan see
  [Shepherd-Barron, Theorems 1.1–1.2 and proof](https://arxiv.org/pdf/math/0502362#page=3),
  including relative ampleness on level covers. In rank \(r\le3\)
  every cone is, in a suitable basis, generated by a subset of
  \[
           x_i^2,\qquad (x_i-x_j)^2\quad (1\le i<j\le r),        \tag{3}
  \]
  with the first list running over all \(i\). These symmetric matrices
  form a lattice basis by inspection of their off-diagonal entries.
  In particular the fan is smooth. For Lan's Condition 6.2.5.25, if a
  congruence translate meets a cone in a common face, each ray of the
  face comes from a ray of the cone congruent to it modulo \(N\).
  The displayed primitive matrices are distinct modulo \(N\). Hence
  the translation fixes these rays and its square fixes the span of
  their defining vectors pointwise, as required on the minimal face
  of the positive semidefinite cone containing the intersection.

For completeness, the supporting functional taking \(u u^t\) to
\((\sum u_i^2+(\sum u_i)^2)/2\) has minimum one on nonzero integral
vectors, attained precisely on the vectors in (3) up to sign. This
gives a full cone by the convex hull description. To see coverage in
rank three, for a positive definite form take four lattice vectors
summing to zero, any three a basis, minimizing the sum of squared
lengths. Such a minimum exists by finiteness in bounded balls.
If \(b_i\cdot b_j>0\), negate \(b_i\), keep \(b_j\), and add the old
\(b_i\) to the other two. This preserves the basis condition and
changes the sum by \(-2b_i\cdot b_j\). Hence all off-diagonal products
are nonpositive. In the basis omitting \(b_0\) the coefficients on
(3) are \(-b_i\cdot b_0\) and \(-b_i\cdot b_j\).
In rank two take a shortest primitive vector, reduce its basis
complement by multiples of it and choose sign so their product lies
between minus half the first squared length and zero. Appending minus
their sum does the same job. Rank one is immediate. Rational radicals
are handled by taking the lattice quotient and adjoining a basis for
the radical.

Let \(a\in Y^o\) be given by a geometric symplectic basis of \(A[N]\). Work locally outside fixed exclusions,
using \(v(F_v^\times)=\mathbb Z\) even after extension. Pass first to a
field giving the actual marking. At a boundary specialization the
degeneration chart has torus rank \(t>0\) and parameters \(z_i\) for
the rays \(P_i\) of its cone as in (3). The monodromy matrix and the
total contact in **level-one** units are
\[
           Q_v=\sum_i N v(z_i)P_i,\qquad
           b_v=N v(\Delta)=\sum_i N v(z_i).                     \tag{4}
\]
Indeed the level-one character lattice of the parameter torus is
\(\operatorname{Sym}^2\mathbb Z^t\), and level \(N\) replaces it by
\((1/N)\operatorname{Sym}^2\mathbb Z^t\). See
[Madapusi Pera, Appendix A.4–A.7](https://arxiv.org/pdf/1604.04571#page=20),
including (A.4) for a nonzero abelian part. Thus the primitive
cocharacters become \(N P_i\). A character has order given by its
pairing with each such ray. Lan, Proposition 6.2.5.8(3),
(6.2.5.9)–(6.2.5.10), Remark 6.2.5.12 and (6.3.1.2) identify these
character ideals on the original lattice with the period ideals of
the degenerating family. Their valuations are precisely the integral
monodromy pairing for the integral valuation of a semistability field
([Gunton, (2.5)–(2.6), (2.22) and Proposition 2.27](https://arxiv.org/pdf/1812.07936v3#page=7)).
These formulas also give scaling by ramification under base change.
Uniqueness of the semiabelian extension and the degeneration data
(Lan, Proposition 3.3.1.5 and Corollary 4.5.5.5) allows comparison
over a common extension. Thus \(m Q_v\) is integral positive definite
of rank \(t\), up to integral basis change, over the minimal tame
extension of semistability. Interior specialization is equivalent to
potential good reduction. We use the
[finite inertia description](ABELIAN_THREEFOLD_TENSOR_TESTS.md#additive-reduction-and-inertia-orders)
for \(m\le30\) and tameness when \(q>7\). The extension can be taken
after an unramified extension, by taking a tame root of a uniformizer.

The gcd of the entries of \(m Q_v\) equals the gcd of its coefficients
in (3) by unimodularity. At least \(t\) coefficients are positive by
rank. Thus
\[
                        t d_1\le m b_v.                         \tag{5}
\]
A product of three split Tate curves of unit lengths gives \(b_v=3\)
in these units, independently of the ramification used for the level.

[Cléry, Faber and van der Geer, §3, (2)–(3)](https://arxiv.org/pdf/1908.04248#page=5)
give \(\operatorname{div}(\chi_{18})=H+2D_\infty\) at level one.
Only the vanishing order two at the rank-one cusp is needed.
All rays in (3) have rank one. At level \(N\) the cusp parameter
pulls back with order \(N\), so there is an effective rational divisor
\[
     L\sim_{\mathbb Q}4\lambda,\qquad L\ge(4N/9)\Delta,
     \qquad W_v:=v(L)\ge(4/9)b_v .                              \tag{6}
\]
Indeed multiply the divisor of the pulled-back form by \(2/9\).
Alternatively the nonzero complex section of
\(18\lambda-2N\Delta\) gives a nonzero section over \(F_0\) by flat
base change for global sections. Add back \(2N\Delta\) and scale.
This suffices without choosing an arithmetic normalization of the form.
The effective inequality spreads away from finitely many places.

## Cost over the field of a marking

Let \(K/F_0\) be the field cut out by the action on \(A[N]\) modulo
\(\{\pm I\}\). It is Galois of degree at most \(|G|\), and
\(a\in Y^o(K)\) since opposite markings give the same point. The
universal object at this point can differ from \(A_K\) by a sign
twist. All comparisons of families are made after adjoining the
actual basis. For every inertia element \(\gamma\) we have
\(\gamma a=\sigma a\) for the corresponding change of basis \(\sigma\).
We exclude primes dividing \(|G|\), primes ramifying in \(F_0/F\),
and fixed model exclusions. These lists are independent of \(A,p\).
Take \(\gamma\) a tame generator, and \(e\) the ramification index in
\(K/F_0\), equivalently the order of \(\sigma\) in \(G\). In general
\(e\) can include ramification from unipotent inertia on the level.

On a smooth projective modification \(\pi:X\to Y\) isomorphic over
a dense open, put \(D=(\pi^{-1}\Delta)_{\rm red}\), with simple normal
crossings, and take the relative log Jacobian divisor \(R\) so that
\[
           K_X+D=\pi^*(K_Y+\Delta)+R,\qquad R\ge0.               \tag{7}
\]
Pulling back logarithmic differentials and taking determinants proves
effectivity. Only the inverse boundary is in
\(D\). Write \(x\) for the unique lift on the isomorphism open and
\(R_v=v(R(x))\) for its model order at a chosen place above \(v\).

We assume [OpenAI, 11 December 2026, Theorem A (1.1)](sources/openai-vojta-2026-12-11.pdf#page=2)
on this fixed pair over \(F_0\), degree bound \(|G|\), big bundle
\(\pi^*\lambda\) and tolerance \(1/4\). It is big by the map to the
minimal compactification. By (2) and (7), off a proper closed subset,
\[
  4h_\lambda(A)+h_R(x)
    \le d(K)+N_K^{(1)}(D,x)+\tfrac14 h_\lambda(A)+O(1),
  \qquad d(K)=\frac{\log|\operatorname{disc} K|}{[K:\mathbb Q]}.   \tag{8}
\]
This form over \(K\) follows even when \(F_0(x)\subsetneq K\).
Locally the different exponent under enlargement is at least the
ramification index minus one, covering any decrease in the truncated
term, as in the proof of Corollary 1.1 of that source.

Normalize local contributions by \(\log {\rm N}v/[F:\mathbb Q]\)
and average over lifts with weights \([K_w:F_v]/[K:F]\).
Apart from the constant \(d(F_0)\), the local cost on the right is
\[
             c_v=1-1/e+{\bf1}_{a\bmod w\in\Delta}/e .
\]
This uses tame different exponent \(e-1\), transitivity of discriminants,
and one count even at a crossing. The reductions of \(x\) on \(D\)
and \(a\) on \(\Delta\) agree as contact tests by properness and the
inverse image definition. At excluded places the total cost is bounded
because the local degrees are bounded and there are only finitely many
extensions of bounded degree of a fixed local number field.

**Semistable case.** Already on \(X=Y\), at a good place \(K\) is
unramified on account of good reduction and \(q\nmid N\). At a bad
semistable place the cost is one even if the marking ramifies.
Now \(m=1\), so either \(b_v\ge3\) and \(3W_v/4\ge1\), or (5)
gives the claimed semistable witness. Thus in this case
\(c_v\le 3W_v/4+{\bf1}_{v\in T_A}\). The summation below proves
the semistable version using this pair alone.

## A modification for finite inertia

We construct a single \(X\) for the unrestricted theorem. The
discrepancy to be recovered is a cost for a quotient singularity,
measured upstairs on a smooth space. At a boundary point we may use
logarithmic poles. At an interior fixed point there can be a loss of
one in the ordinary Jacobian order.

First make the equivariant blowups of boundary intersections,
deepest first, as in the
[boundary discrepancy proof](ABELIAN_THREEFOLD_UNMARKED_UNIFORMITY.md#inertia-at-the-boundary).
In a chart the old parameters are successive products of the new ones
in some order. The logarithmic change has determinant a unit, so (2)
pulls back and this step contributes zero to \(R\). On the resulting
\(Y'\), boundary components through a point correspond to a chain
of subsets, hence each is fixed by the point stabilizer. The lift \(a'\)
still satisfies \(\gamma a'=\sigma a'\), and its specialization is
fixed by \(\sigma\). The log cotangent fibre has the ordinary
stratum cotangent as subspace and the residue space on the local
components as quotient. The quotient now has trivial action.

Here is a common chart construction for interior and boundary.
On each invariant open stratum and the interior take the fixed locus
of each \(\sigma\). Near each fixed point choose regular functions
\(u_i\) on an invariant ambient neighbourhood whose differentials on
the stratum form a basis for the sum of nontrivial eigenspaces there,
with \(\sigma^*u_i=\xi_i u_i\). Lift stratum parameters and use the
projectors \(e^{-1}\sum_{k=0}^{e-1}\xi_i^{-k}(\sigma^*)^k\).
One can start at geometric closed points, shrinking to preserve
independence and the character ranks, which are locally constant
on the fixed locus by the projectors. Choose a finite cover by
quasi-compactness, for every stratum and element, and take the charts
and the roots of unity over one fixed enlargement \(F_0\).
On a boundary chart the \(du_i\) together with the local boundary log
differentials can be completed to a log basis by the residue sequence.
On interior charts use an ordinary basis.

For a uniformizer \(\varpi\) of \(K_w\), let
\(\zeta=\overline{\gamma(\varpi)/\varpi}\), of order \(e\).
Write \(\bar\xi_i=\zeta^{j_i}\), \(0<j_i<e\). At a lift on the
chart
\[
             v(u_i(a'))\ge j_i/e .                               \tag{9}
\]
Indeed a nonzero value has order \(n/e\) with \(n\equiv j_i\bmod e\)
by dividing by \(\varpi^n\) and reducing. Zero gives infinite order.
Allow unramified extensions for the charts.

We specify the ideals to be principalized below. For every possible
choice of primitive root, use the corresponding exponents. Extend
ideals from charts by scheme closure, and principalize their product
together with the boundary ideal on \(Y'\) by
[Bierstone–Milman, Theorem 1.10](sources/bierstone-milman-resolution-9508005v2.pdf#page=7).
Each factor becomes invertible, since locally its product with the
remaining factors is invertible. This gives (7) with \(D\) a union
of components of a normal crossings divisor. Equivariance after
\(Y'\) is unnecessary because (9) is evaluated on \(Y'\).
All charts, coverings, basis conditions, ideal identities and
effective divisor inequalities used here spread outside fixed
exclusions. For example, the part of a fixed stratum missed by the
charts is constructible with empty generic fibre, so its image on the
arithmetic base is finite. We remove the generic support of the
tested ideals from the open on which we use the estimates.

### Boundary

On each boundary chart use all \((u_i,b^e)\) for \(b\) a local
equation of the reduced boundary of \(Y'\). For a prime divisor \(E\)
over this boundary the relative log Jacobian has order at least
\(\sum_i\operatorname{ord}_E u_i\). In a log volume form write
\(du_i=u_i\,d\log u_i\). At the generic point of \(E\) the remaining
wedge has at most one logarithmic pole, absorbed by \(D\). Elsewhere
the chart ideals are units. Thus \(R\) dominates the sum of the
divisors of these ideals on the chart. Since \(e v(b)\ge1\), (9) gives
\[
                  R_v\ge\sum_i j_i/e .
\]
For a cyclic representation define its age to be the sum of its least
nonnegative exponents divided by the cyclic order. Thus the right
side is the age of the **whole** log cotangent action, by
the residue calculation and the logarithmic pullback from \(Y\).

In rank three the special semiabelian fibre is a torus. By (2)
the action here is the symmetric square of the integral toric action
on characters, reduced in the residue field. To see the identification,
over the field of the full basis identify the pulled-back family with
\(A\) generically. Change of marking and Galois descent identify the
two generic fibres. Their identification extends uniquely over the
valuation ring by Lan, Proposition 3.3.1.5. At the fixed specialization
it therefore gives the inertia action on the special fibre, up to
inverting the generator by convention and up to the sign of the
representative of \(\sigma\). The sign disappears on the square.
Invariant differentials of a torus are its characters tensored with
the residue field, by \(d\log\). Finite toric orders divide \(m\),
so reduction preserves the orders here.

If the toric action is nonscalar, its symmetric square is nontrivial
and has determinant one, since the determinant on the toric lattice
is \(\pm1\) and the exponent in (2) is four. Thus its age is a
positive integer and \(R_v\ge1\). If the action is scalar, its only
possibilities are \(I,-I\). In the second case twist locally by a
ramified quadratic character, which induces the unique tame sign on
inertia. On the auxiliary Tate module the two toric pieces exhaust
the graded representation, so the resulting inertia is unipotent.
The twist is semistable by the unipotent inertia criterion used in the
[finite inertia description](ABELIAN_THREEFOLD_TENSOR_TESTS.md#additive-reduction-and-inertia-orders).
It has the same normalized pairing up to basis change, by comparison
over the splitting field of the twist. Consequently \(Q_v\) is integral
already in base units, and \(b_v\ge3\) by (3)–(4) and rank.
This also holds for \(I\) without twisting.

In ranks one and two, \(b_v<3\) gives the first witness by (5).
Thus every boundary contact costs at most
\(R_v+3W_v/4+{\bf1}_{v\in T_A}\).

### Interior

Here \(c_v=1-1/e\). For \(e=1\) there is nothing to recover.
We justify carefully which characters can occur for \(e>1\).
Over the field of the full basis there is good reduction. The
auxiliary inertia action is finite of order \(m\le30\). Its reduction
on \(N\)-torsion retains this order since the kernel of reduction in
\(\operatorname{GL}_6(\mathbb Z_N)\) is pro-\(N\). Let \(h\) denote
the actual matrix of the generator on \(A[N]\). Thus \(h\) has order
\(m\), and its class modulo signs has order \(e\).

Lift the fixed point of the marking change to characteristic zero.
The interior model is smooth, and the cyclic group is tame. Over
successive unramified infinitesimal thickenings a nonempty torsor
of lifts under the tangent space has a fixed lift by averaging the
orbit of any lift. Work over Witt vectors of the geometric residue
field. Completeness in an affine neighbourhood gives a fixed section.
Fixing the marked point for \(h\) gives a polarized automorphism
realizing \(h\) on the basis, up to inversion. It has order \(m\)
by rigidity of a full marking. The eigencharacters on the Hodge
bundle for this representative specialize with their multiplicities
by the integral cyclic projectors. For this comparison one may work
over the full marking field as in the boundary argument.

In characteristic zero the eigenvalues on first cohomology are those
on the Hodge space and their inverses, by complex realization of
the point and automorphism over a finitely generated field. They
give a characteristic polynomial in \(\mathbb Z[X]\). This polynomial
agrees with that of actual finite descent. Indeed both reduce to the
polynomial of \(h\) modulo \(N\) by comparison with the marked torsion
(inversion preserves reciprocal spectra), and both have coefficients
of absolute value at most \(\binom63=20\). Thus \(N=47>40\) suffices.
This step compares finite descent, including when \(v\mid p\).

**Lemma (Interior character inequality).**

For \(1\le m\le30\) take \(0\le a_1\le a_2\le a_3<m\) with
\(\gcd(m,a_1,a_2,a_3)=1\) and multiset \(\{\pm a_i\}\) invariant
under the units modulo \(m\). Form the six least nonnegative residues
\(k_{ij}=a_i+a_j\bmod m\) for \(i\le j\), put \(g=\gcd(m,(k_{ij}))\),
\(e=m/g\), and let \(J\) list the positive \(k_{ij}/g\), with repeats.
For \(e>1\),
\[
          \sum_{j\in J}\lceil s j\rceil-1\ \ge\ (e-1)s
                    \qquad(s>0)                               \tag{10}
\]
except for \(m=6\) and triples \((0,0,1),(3,3,4)\), both with
\(J=(1,1,2)\).

**Proof.** The [exact enumeration](verify_threefold_siegel.py) gives
the following counts before the inequality test.

| \(e\) | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 12 | 15 | 20 | 24 | 30 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Triples | 2 | 6 | 18 | 12 | 8 | 42 | 16 | 16 | 16 | 8 | 72 | 16 | 16 | 16 | 16 |

Enumerate the indicated sorted triples, testing unit invariance by
multiplication. Equivalently assemble whole primitive root orbits
of orders dividing \(m\), pairing inverse roots and taking the real
roots in pairs, with either choice of sign per pair. The two
enumerations agree as sets. For each triple with \(e>1\) it
suffices to check \(s=i/j\), \(j\in J,\ 1\le i\le j\). The slack
decreases to each right endpoint on the corresponding left-open
interval of constancy of the ceilings. Passing at 1 implies
\(\sum J\ge e\), so translating by any nonnegative integer cannot
decrease slack. Exact rational comparison leaves the two stated
failures, of slack \(-2\) at 1. \(\square\)

This enumeration applies to the Hodge exponents by the preceding
comparison. The order of the symmetric square is exactly the order
modulo signs, since its kernel on diagonalizable matrices is
\(\{\pm I\}\). Given \(\zeta\) in (9), one can take a primitive
\(m\)-th root whose \(g\)-th power gives \(\zeta\), since reduction
of units from modulus \(m\) to \(e\) is onto. Hence \(J\) gives
exactly the nonzero weights in (9) by (2). The two failures have
the second witness spectrum up to sign.

On each interior chart with weights satisfying (10) take the ideal
\[
             I=(u_i^{\,M/j_i}:i),\qquad M=\operatorname{lcm}_i j_i .
\]
For a prime divisor \(E\) over this chart put
\(s=\operatorname{ord}_E(I)/M\). If positive, then
\(\operatorname{ord}_E u_i\ge\lceil s j_i\rceil\).
In pulling back an ordinary volume form, writing
\(du_i=u_i\,d\log u_i\) can now lose one order in the single normal
direction. Thus
\[
 \operatorname{ord}_E R\ge \sum_i\operatorname{ord}_E u_i-1
                  \ge(e-1)\operatorname{ord}_E(I)/M.
\]
At \(s=0\) use effectivity for the last bound. This is a divisor
inequality after principalization. Evaluating and applying (9) gives
\(R_v\ge(e-1)v(I)/M\ge1-1/e\). This handles the interior quotient
cost on one fixed model even when the ordinary age estimate loses a
normal direction. At the two exceptional triples use the witness.

## Summation and image

We have proved at every lift outside the fixed exclusions
\[
                c_v\le R_v+\tfrac34 W_v+{\bf1}_{v\in T_A}.
\]
Remove the generic supports of \(L,R\). For an effective divisor the
sum of the retained finite model orders with the above normalizations
is at most its absolute height plus \(O(1)\). Indeed the remaining
good model orders are nonnegative, and local functions at the fixed
excluded and archimedean places are bounded below by using bounded
metrics on the projective model. Average over the lifts and sum once.
Writing \(\ell\) for the normalized log norm of the witness places
outside all exclusions, we get
\[
 d(K)+N_K^{(1)}(D,x)\le h_R(x)+3h_\lambda(A)+\ell+O(1)
\]
by (6). Inserting this in (8) cancels \(h_R\) and proves (1).
Discarding further fixed places costs at most their log norm sum.

In the level interior remove the images under \(\pi\) of the excluded
closed sets, including the exceptional set in (8) and the complement
of the isomorphism locus. They have dimension at most five by
properness and birationality. Remove their images in the finite
quotient and all conjugates over \(F\). On what remains, points without
a witness outside the initial exclusions have bounded \(h_\lambda\).
The level points have bounded absolute degree and the map to the
minimal compactification restricts to an open immersion on the interior, so Northcott gives
only finitely many such geometric level points. Remove their images
and conjugates too. The resulting open is nonempty and defined over
\(F\). This step only needs finiteness of moduli points, allowing
infinitely many twists. It is independent of \(p\) and any further
list \(S\).

For full Mumford–Tate group apply the threefold alternative with
\(d=[F:\mathbb Q]\). Increase its cutoff past \(90d+1\).
In the tensor case the
[toric test](ABELIAN_THREEFOLD_TENSOR_TESTS.md#the-exact-toric-test)
requires \(t-\dim_{\mathbb F_p}\Phi[p]\) to be zero or three over
the extension of semistability, where \(\Phi\) is the geometric
component group. At a first-type witness \(p>d_1\) forces this
number to be one or two. The absolute ramification index at \(p\)
is at most \(30d\), so the test applies also above \(p\).

By the [inertia test](ABELIAN_THREEFOLD_TENSOR_TESTS.md#reading-a-reduction-type)
and [tame descent at the residual prime](ABELIAN_THREEFOLD_TENSOR_TESTS.md#recovering-the-same-orders-at-the-residual-prime),
the second type would require six additive descent exponents in
\(\mathbb Q/\mathbb Z\) of the form
\(\pm x,\pm(x+y),\pm(x-y)\). A common sign shifts \(x\) by \(1/2\).
Four zeros force two of the three expressions to vanish, leaving
only zero or \(1/2\) for the third. This excludes the primitive sixth
roots. At \(v\mid p\) this uses the descent calculation on the
finite flat pieces, without identifying generic \(p\)-inertia with
finite descent.

Thus the image contains \(\operatorname{Sp}_6(\mathbb F_p)\).
Increase the cutoff past all rational primes ramified in \(F\).
Total ramification at \(p\) gives \(F\cap\mathbb Q(\zeta_p)=\mathbb Q\),
so the cyclotomic multiplier gives equality. \(\square\)

## Scope and verification

Run `python3 research/arithmetic/verify_threefold_siegel.py` from
the repository root. The internal check uses Python 3.12.3 and
only its standard library. It checks all 280 triples, both failures,
the signed tensor exclusion, a compatible order-two control and
a nonrational spectrum. As a check on the breakpoint logic, the
artificial weights \(e=5,J=(2,3)\) pass at 1 but fail at \(1/3\).
For a sharp geometric example \(m=2,(0,0,1)\) gives \(J=(1,1)\)
and equality at 1. The computation concerns the character lemma
only. The moduli, extension, discrepancy and image arguments are
written deductions. The imported arithmetic statements remain
hypotheses. Independent replay and mathematical review remain due.

The open does not control its complementary subvarieties, even for
fixed \(F\). Varying \(F\) with degree bounded also introduces its own
discriminant in (8). No uniform absorption of that term is supplied.
[Goel, Conjecture 8.1](https://hexagonmath.org/pdf/2612.04096v3#page=19)
for general bounded-degree fields and abelian threefolds remains open
in this argument.
