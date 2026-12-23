# Common twists and the Brauer obstruction on Kummer varieties

Two equations from the same elliptic curve can impose incompatible
conditions on a common quadratic twist, even when they have simultaneous
solutions in every completion. For example take the smooth Kummer
model of
\[
 \begin{split}
 z^2&=17447\,q F(x)G(y),\\
 F(x)&=-55x^4+106x^3+1323x^2+1262x-1323,\\
 G(y)&=-23y^4-537y^3-2274y^2+11435y-821 .
 \end{split}                                                       \tag{1}
\]
At \(q=937\) an algebraic Brauer class of order two obstructs every
adelic point. At \(q=15193\) a rational point gives Zariski density
by the product construction. Neither example requires a rank
converse. Using the low-corank converse specified below, each
alternative occurs with relative density one half in the
[prime family](#two-quartics-from-the-431-graph).

In fact the same equation can test **either** value of a
Cassels–Tate bit. Multiplying the input by \(937\) interchanges
yes and no on the admissible squareclasses. The three rational
witnesses are unrestricted. See [the two predicates](#two-existential-tests-with-no-conditions-on-the-witnesses).

The construction uses the same two-dimensional Galois module
on every factor. For comparison, [Harpaz–Skorobogatov, Theorem A](https://arxiv.org/pdf/1504.02343#page=2)
and [Colliot-Thélène–Skorobogatov, Theorem 2.1 and Remark 2.2](https://arxiv.org/pdf/2612.02859#page=7)
use separate discriminant primes for the two quartics. Their
hypotheses force disjoint splitting fields. Here both quartics have
the **same** cubic resolvent field up to isomorphism. The overlap
lets a class from one factor test a point on another.

## The setting

Let \(E/\mathbb Q\) have full \(S_3\) image on \(V=E[2]\).
Use the canonical markings of the two-torsion on quadratic twists.
Write \(e\) for the additive Weil pairing. Take \(l\ge2\) twists
\(E_i=E^{m_i}\) and nonzero \(a_i\in H^1(\mathbb Q,V)\). Let
\(Y_i\to E_i\) be the two-covering with this class. Geometrically it
is doubling with the source twisted by translations by \(a_i\).
Negation on the source descends, with fixed scheme the \(V\)-torsor
of \(a_i\). Put
\[
 Y=\prod_i Y_i,\qquad X=\operatorname{Kum}(Y).
\]
Blow up the fixed scheme \(Z\) of simultaneous negation and quotient
by the lifted involution. This gives a smooth projective variety.
Off the exceptional divisors the map is a double cover. Twisting
the whole source by simultaneous negation for a squareclass \(d\)
gives the same quotient and the coverings of \(E^{d m_i}\) marked
by \(a_i\). See the [product construction](https://arxiv.org/pdf/2612.02859#page=6)
and [Skorobogatov–Zarhin, §2](https://arxiv.org/pdf/1612.05993#page=5).

No exceptional point can be rational, since it would give a
rational point of \(Z\). Elsewhere a rational point lifts on
one common quadratic twist, classified by its double-cover fibre.
Conversely rational points on all those coverings give a point on
\(X\). Thus the question is whether one can realise all the
\(a_i\) by rational points modulo doubling with **no restriction**
on \(d\). On the soluble twist each covering has infinitely many
rational points. Indeed a nonzero mark cannot come from torsion
since the elliptic curve has no rational two-torsion. Taking their
product gives Zariski density on \(X\).

## Brauer classes from pairs of factors

**Lemma (The cross terms on the exceptional divisors).**
For \(i<j\) there is a class \(\mathcal B_{ij}\) in
\(\operatorname{Br}_1(X)/\operatorname{Br}_0(X)\) killed by two.
If \(X\) is everywhere locally soluble, representatives can be
chosen killed by two in the full Brauer group. For a symmetric
binary matrix \(R\) with zero diagonal put
\[
 \mathcal B_R=\sum_{i<j}R_{ij}\mathcal B_{ij},\qquad
 b_i=\sum_j R_{ij}a_j.
\]
Write \(S_i(d)=\operatorname{Sel}_2(E^{d m_i})\) and
\(\beta_i^d\) for the binary Cassels–Tate form on it. If
\(a_i,b_i\in S_i(d)\) for every \(i\), then on the image of
**any** adelic point of the blown-up product for \(d\),
\[
            \sum_v\operatorname{inv}_v\mathcal B_R
                 =\tfrac12\sum_i\beta_i^d(a_i,b_i)
                  \quad\text{in }\mathbb Q/\mathbb Z.                \tag{2}
\]

**Proof.** Choose geometric origins to write \(Z(\overline{\mathbb Q})=V^l\)
with affine Galois action \(z\mapsto\sigma z+a(\sigma)\). Let \(D_z\)
be the corresponding exceptional divisor on \(\bar X\). We use two
facts about the geometric Picard group.

* It is torsion-free by [Skorobogatov–Zarhin, Proposition 2.3](https://arxiv.org/pdf/1612.05993#page=6).
* For any affine binary function on \(Z\), half the sum of the
  \(D_z\) on its support is integral in this Picard group. On the
  free open its pullback to the product represents the linear part
  in \(\operatorname{Pic}^0(\bar Y)[2]\) under Weil duality. This is
  [Harpaz, Lemma 3.12 and Remark 3.13](https://www.math.univ-paris13.fr/~harpaz/Kummer_second_descent.pdf#page=16),
  on geometric points, before the assumption of rational two-torsion.

Take \(Q(z)=e(z_i,z_j)\), lift its values to zero and one and set
\(L=\tfrac12\sum_z Q(z)D_z\) in the rational Picard group. Then
\(\sigma L-L\) is integral. Indeed \(\sigma Q+Q\) is affine with
linear part
\[
           e(z_i,a_j(\sigma))+e(z_j,a_i(\sigma)).
\]
Whole exceptional divisors restrict to zero on the free open.
Changing origins also changes \(L\) by an integral class. The
cocycle \(\sigma L-L\) thus defines a canonical class killed by
two in \(H^1(\mathbb Q,\operatorname{Pic}\bar X)\), hence in
\(\operatorname{Br}_1(X)/\operatorname{Br}_0(X)\) by Hochschild–Serre
and \(H^3(\mathbb Q,\overline{\mathbb Q}^{\,*})=0\).

On any simultaneous twist the same fixed points and the same
linear parts occur. The pullback of the sum for \(R\) on the free
open therefore comes from the tuple of cocycles \(b_i\) in the
dual abelian variety via the product principal polarisation.
Removing the finite fixed scheme from the smooth product changes
neither its Picard nor its Brauer group by purity in codimension
at least two. The equality modulo constants holds on the blow-up
as well by restriction to the generic point. For locally soluble
coverings the adelic sum for this pullback is the Cassels–Tate
pairing of the product torsor with the image of the tuple \(b_i\),
by the [homogeneous-space definition, Harpaz, Definition 3.9](https://www.math.univ-paris13.fr/~harpaz/Kummer_second_descent.pdf#page=13).
Additivity gives (2).

Finally, if twice a representative is constant, evaluation at local
points gives local halves of that constant. Take them zero almost
everywhere. Their invariant sum is zero or one half. In the latter
case change one finite-place half by the class of invariant one half.
Brauer reciprocity now gives a global half to subtract, as in the
[Brauer tower](HECKE_BRAUER_TOWER.md).

## An adelic test for rational points

Suppose henceforth that the discriminant of \(E\) is negative.
Let \(S\) consist of infinity, two and the bad primes of \(E\).
Assume the \(m_i\) are distinct squareclasses, each square at \(S\).
No initial Selmer condition on the nonzero \(a_i\) is required.

**Lemma (Matching a finite list of Brauer evaluations).**
Given an adelic point of \(X\) and a finite list in \(\operatorname{Br}X\),
there is a single \(d\) such that \(a_i\in S_i(d)\) and
\(\dim S_i(d)\) is odd for every \(i\). There is an adelic point
lifted from this twisted product with all the original local
evaluations on the list.

**Proof.** Enlarge \(S\) to \(T\) containing all ramification of
the labels and marks and all places where some evaluation might
be nonzero. The latter set is finite by spreading out over the
integers with finitely many primes inverted and using properness.
At the places in \(T\) we may move the local points into the free
open without changing evaluations, by smoothness and local constancy.
The double cover then specifies local squareclasses \(d_v\) giving
lifts.

At infinity either sign is available with the same evaluations.
Complex conjugation is a transposition on \(V\), so its fixed line
is also the image of \(1+\mathrm{conj}\). Thus \(H^1(\mathbb R,V)=0\)
and a real fixed tuple exists. For either sign all the covering
curves have connected real loci, by the negative discriminant.
Their product stays connected on blowing up the finite fixed set.
Indeed the complement of the real centres is connected in dimension
at least two and is dense in the real blow-up. Both images contain
the exceptional projective space above our fixed tuple, since the
involution acts by a scalar on the tangent space. Local constancy
therefore gives the same evaluations on both images.

For either sign put
\[
  c=\pm\prod_{v\in T,\ v<\infty}v^{\,v(d_v)\bmod 2},\qquad d=cp
\]
with \(p\) a fresh prime. At the finite places of \(T\) the
required unit parts prescribe a reduced residue class for \(p\)
modulo \(8\prod_{v\in T,\ 2<v<\infty}v\). Start with an element
of the absolute Galois group in this cyclotomic class. By
[Mazur–Rubin, Lemma 3.5](https://arxiv.org/pdf/0904.3709#page=9)
one can retain the cyclotomic and residual actions and set all
evaluations on the span of the \(a_i\) to zero in
\(V/(\mathrm{Frob}-1)V\). Chebotarev in the finite extension
recording these actions and cocycles supplies \(p\). Hence the
marks vanish locally there. Elsewhere outside \(T\) they are
unramified at good odd primes and satisfy the Kummer conditions.
This gives the required adelic lift for either choice of sign.

By the [local distance parity formula](HECKE_SELMER_SPECTRUM.md#the-two-local-choices)
all the new dimensions agree modulo two. Indeed compare with \(E\).
At \(S\) the local conditions agree across the list. Outside \(S\)
a ramified twist costs one modulo two precisely at a transposition.
For each \(m_i\) the number of such primes in its support is even,
by reciprocity with the discriminant character since \(m_i\) is
square at \(S\). Counts add modulo two even on overlapping supports.
Changing the sign of \(c\) negates the prescribed residue of \(p\).
The discriminant character is odd and its conductor divides our
modulus. Hence the transposition bit at \(p\) flips. The old finite
conditions stay fixed and the real cohomology is zero. Exactly one
choice gives odd dimensions.

**Theorem (The algebraic Brauer test for a common residual module).**
Under these hypotheses the following are equivalent.

1. \(X(\mathbb Q)\) is Zariski dense.
2. \(X(\mathbb Q)\ne\varnothing\).
3. \(X(\mathbb A_{\mathbb Q})^{\operatorname{Br}X}\ne\varnothing\).
4. There is an adelic point orthogonal to the \(\binom l2\)
   classes \(\mathcal B_{ij}\).

In the last implication to rational points we use the
[low-corank Selmer converse, OpenAI, Theorem 1.1](https://raw.githubusercontent.com/openai/math/301488868beec11bfd897168433b0a64f5258559/preprints/The-Selmer-converse-for-elliptic-curves-at-every-prime-October-7-2026/main.pdf#page=3)
(preprint). Alternatively it suffices to assume finiteness of
primary Sha on the final corank-one twists. No converse enters
the obstruction to rational points.

**Proof.** Density implies existence, and rational points pass both
adelic tests by reciprocity. Starting from the last condition, use
the matching lemma with representatives of the displayed classes.
Set
\[
           D=\langle a_1,\ldots,a_l\rangle,\qquad
           M_i=D\cap S_i(d).
\]
We need precisely the [first pairing test (11)](HECKE_SELMER_SPECTRUM.md#the-obstruction-when-other-old-classes-must-stay)
applied to \(E^d\), enlarging the old set to contain \(T\) and
\(p\). Indeed the labels are distinct even modulo the discriminant
squareclass, since they are positive and that class is negative.
Parity has just been arranged. It remains to show
\[
 \sum_i\beta_i^d(a_i,b_i)=0
 \quad\text{if } b_i\in M_i,\qquad \sum_i a_i\wedge b_i=0.          \tag{3}
\]

Write \(A,B\) for the matrices with columns \(a_i,b_i\) in a
basis of \(D\). The wedge condition says \(AB^t\) is symmetric.
This is equivalent to \(B=AR\) for a symmetric matrix \(R\).
Indeed choose \(P\) with \(AP=[I\ 0]\). The first square block
of \(BP^{-t}\) is symmetric, so the latter matrix extends by
rows to a symmetric \(R'\). Take \(R=PR'P^t\). Removing its
diagonal changes each \(b_i\) at most by \(a_i\), preserving
membership in \(M_i\) and the pairing by alternation. Equation
(2) now gives (3). In particular we need only **the sums** \(b_i\)
in their corresponding Selmer groups. Individual terms of these
sums need not belong.

The sufficiency proof of (11) gives a further common multiplier
square at the enlarged old set. It pairs off all the surplus
classes at the first step, leaving precisely the prescribed line
as radical on each curve. Such a line survives all higher pairings
by alternation. Thus each primary Selmer group has corank one.
The converse, or the indicated finiteness hypothesis and Kummer
theory, makes each mark rational on the resulting twist. The
product argument gives density. This uses the first pairing
prescription of G, with no distribution theorem for higher lifts.
We make no assertion about weak approximation.

## When the ratios use only three-cycles

Call a label admissible if it is square at \(S\) and its squarefree
representative is supported on good odd three-cycle primes.
Include \(1\). Take distinct admissible labels and nonzero
\(a_i\in U=\operatorname{Sel}_2(E)\). Then \(S_i(1)=U\), since
local cohomology vanishes at those three-cycles. In particular
\(X\) has adelic points.

**Proposition (A constant sum of invariants).**
On every adelic point of \(X\) the sum for \(\mathcal B_{ij}\)
equals
\[
        \tfrac12(\beta_i^1+\beta_j^1)(a_i,a_j).                     \tag{4}
\]
A nonzero bit rules out every common multiplier, including those
ramified at the primes of the labels.

**Proof.** Match the adelic evaluations as above. All marks lie
in all \(S_i(d)\), since the local conditions for this \(d\) are
identical across the list. At any good odd prime outside \(S\)
dividing \(d\), each old class retained from \(U\) is locally zero.
At a three-cycle this is automatic. Otherwise the new condition is
transverse to the old unramified space.

Compare curves \(i,j\) via the character \(\chi\) of \(m_i m_j\),
first with common multiplier \(d\), then with multiplier \(1\).
Use the same cocycles \(x=a_i,y=a_j\) and a primitive \(\gamma\)
of their Weil cup in both computations. It exists since the cup
is locally zero everywhere on \(U\), hence globally zero. Take it
unramified outside \(S\) by subtracting quadratic characters of
the finitely many extra odd primes where it ramifies.

Use [Morgan–Smith, §8.2, (8.2)–(8.4)](https://arxiv.org/pdf/2206.13403#page=35)
and the calculation of [Morgan, (3.5)–(3.6)](https://arxiv.org/pdf/2309.02374#page=11)
on the intersection of the two Selmer groups. The comparison is
for the **sum** of the two pairings. At \(S\) the character is
trivial and the split local lift gives zero. At good places
unramified for all twists, unramified local lifts give zero.
At every remaining place \(x,y\) are locally zero as classes
for both calculations. Write \(x(g)=(g-1)P_x\) locally. In the
induced module use the coboundary of \(1\otimes P_x\) as local
lift. Its difference from the section applied to \(x\) is the
kernel cochain \(\chi\cup P_x\). The term is therefore
\[
             \operatorname{inv}_v\big(\chi\cup
                      (\gamma+e(P_x,y))\big).
\]
The inner character is unramified and independent of the twist.
This also covers primes dividing both \(d\) and \(m_i m_j\), where
one cannot simply start with a good-reduction hypothesis on the
curve already twisted by \(d\). Thus the sums of pairings agree.
Equation (2) and symmetry give (4).

**Corollary (Frequency for a list of marks).**
Fix the marks, and write \(r=\dim\langle a_1,\ldots,a_l\rangle\).
Among ordered distinct admissible prime labels up to a common bound,
the limiting proportion giving Zariski dense rational points is
\[
                         2^{\binom r2-l(r-1)}.                       \tag{5}
\]
The answer is unchanged if the first label is fixed to \(1\).
Every other tuple is obstructed by a class of order two.

Indeed [Theorem G](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex)
makes the alternating form on \(U\) uniform at a single admissible
prime. Independent samples have collisions of probability tending
to zero. Restrict the \(i\)-th form to \(a_i\wedge D\) in
\(\bigwedge^2 D\), with \(D\) the span of the marks. Each restriction
has \(r-1\) independent bits. The pairwise tests (4) say precisely
that these restrictions come from one functional on
\(\bigwedge^2 D\). Indeed the symmetric matrix argument in (3)
expresses every relation as a sum of the pairwise ones. The
subspaces span, so this costs all but \(\binom r2\) of the bits.
The projection of the compatible tuples to the first component
is surjective, so fixing the first form does not change the
proportion. Apply the adelic test. This counts distinct labels
sampled separately, not products ordered by conductor.

## Two quartics from the 431 graph

Take as base curve \(A=E^{(-17447)}\) with \(E=[1,-1,1,-9,-8]\)
and \(\Delta_E=-431\). Use \(K=\mathbb Q(u)\), \(u^3-u-8=0\),
\(\alpha=(3u^2+7u)/8\). The marks
\[
           a=73(9-4u),\qquad b=239(2u^2+2u-13)
\]
are norm-square classes in \(K^\times/K^{\times2}\).
They give the basis with ramified parities \(10,01\) of the
[plane from two rational points](HECKE_PRIME_PAIRING.md#the-plane-from-two-rational-points).
Indeed if \(P,Q\) are the two points there, the abscissae of
\(P-Q,Q\) minus \((-17447)\alpha\) give \(a,b\) modulo squares,
as checked below. Thus the original pairing is zero.

**Proposition (A one-root test).**
Take a prime \(q\equiv1\bmod8\) which is a nonzero square modulo
\(73,239,431\) and for which \(u^3-u-8\) is irreducible modulo
\(q\). Put
\[
 B(x)=52603020 x^2+499770936 x+1001493943 .
\]
Then \(F\) in (1) has a unique root \(x_q\) modulo \(q\), and
\[
             (-1)^{\beta_{A^q}(a,b)}
                         =\left(\frac{B(x_q)}q\right).               \tag{6}
\]
The two factors of (1) are the coverings of \(A,A^q\) with marks
\(a,b\). A minus sign obstructs rational points on the smooth
surface by (4).

**Proof.** Write \(D=-17447\) and put
\[
  A_2=-3D/4,\quad A_4=-17D^2/2,\quad A_6=-31D^3/4 .
\]
The monic model of \(A\) is \(Y^2=X^3+A_2X^2+A_4X+A_6\).
For \(P=(h,k)\) on this model and \(c=3h+A_2\), use the three
quartics
\[
 g_1=-239F,\quad
 g_2=x^4-2cx^2+8kx+c^2-4(3h^2+2A_2h+A_4),\quad
 g_3=-73G .
\]
Their invariants \(I,J\) are \(c_4(A),2c_6(A)\). The coordinates
\(36X+12A_2,216Y\) identify the curve with Fisher's model.
In [Fisher, §§2–3, in particular Theorem 3.1](https://arxiv.org/pdf/2208.14977#page=3)
identify \(\phi\) with \(-12D\alpha-4A_2\). The cubic invariants
\(z_i=z(g_i)\) give \(a,a+b,b\), respectively. Here the addition
of classes is multiplication of representatives. To see the
normalisation, for the quartic of a rational point as in \(g_2\)
one gets \(z_2=16(h-D\alpha)\). Equivalently, setting \(x\) equal
to the slope of a line through \(P\), the discriminant of the
residual quadratic in \(X-h\) is \(g_2(x)\). Its involution
interchanges the two remaining intersections whose sum is \(-P\).
The same construction for \(P-Q,Q\) gives soluble representatives
of the other two invariants.

Here the invariant also identifies the fixed-point torsor before
one knows solubility. For leading coefficient \(a_0\), quadratic
coefficient \(c_0\) and a partition \(12|34\) of the roots \(r_i\),
put \(\phi=3a_0(r_1r_2+r_3r_4)-c_0\). The three such values
satisfy \(\phi^3-3I\phi+J=0\) by expansion, and
\[
           z(g)=a_0^2(r_1+r_2-r_3-r_4)^2 .
\]
An origin among the four roots chooses the pair containing it
in each partition. Translation by a two-torsion element changes
that choice precisely when it pairs nontrivially with the
difference of the two roots in the pair. Thus the three signs of
the square roots give the Weil image of the torsor cocycle. The
cubic module identification is unique since the centraliser of
the full binary image is trivial. This proves the claimed marking
also for \(g_1,g_3\). Multiplying \(g_3\) by \(q\) twists the
covering with its mark unchanged. Taking the product of the
square roots gives the invariant coordinate in (1).

We compute the pairing on \(A^q\) using **all three** \(qg_i\).
They are locally soluble since the classes remain in the common
Selmer plane. For \(m^2=z_1z_2z_3\), Fisher's coefficient of
\(\phi^2\) in \(H_1 m/z_1\) is \(2B/10850193\) before twisting,
with \(m\) specified below. Under twisting, \(\phi,z_i,H_1,m\)
scale by \(q,q^2,q^2,q^3\), respectively. The coefficient therefore
scales by \(q\). The leading coefficient of \(qg_2\) is \(q\).
Fisher computes the pairing of \(a\) with \(a+b\), which by
alternation suffices. By Hilbert reciprocity we can discard the
common rational factor \(2q/10850193\) from the second argument.
The result is the product of \((q,B(x_v))_v\), where \(qg_1(x_v)\)
is square. Homogeneous changes of scale do not affect the symbol.

At the old places \(q\) is square. The discriminant of \(F\) is
\(-2^8 73^6\cdot431\). At any remaining prime \(p\ne q\) of size
at least eleven, the smooth double cover for \(qg_1\) has more
than four points modulo \(p\) by Hasse. At most four lie above
zeros of the primitive quadratic \(B\). Lift a point with \(B\)
a unit, using primitive homogeneous coordinates. At three and
seven use the simple root zero modulo the prime. At five only
the nonsquare case matters and then \(qg_1(0)\) is a square unit
with \(B(0)\) a unit. These contributions are trivial.

At \(q\) the affine action on the four roots has linear part of
order three, so fixes exactly one root. It is finite and simple
since \(q\nmid 55\) and the discriminant is a unit. Moreover
\[
  \operatorname{Res}(B,g_1)=(5\cdot73^2\cdot239^2\cdot2195879972119)^2
\]
with last prime \(7\bmod8\). Thus \(B\) is a unit above \(x_q\).
Lift the branch point and, if necessary, perturb on the smooth
local curve. This leaves exactly the symbol (6).

**Proposition (A rational point without a converse).**
At \(q=15193\) take
\[
           x=-13940271/8661661,\qquad y=1747/5.
\]
Then
\[
       qg_1(x)=\left(\frac{3884036340784513071}{75024371278921}\right)^2,
       \qquad
       g_3(y)=\left(\frac{129217008}{25}\right)^2.
\]
Multiplying the two square roots gives \(z\) in (1). This uses
the multiplier \(d=q\), moving the twist to the first factor.
Both marks are nonzero, so the product argument already proves
density. To find \(x\), take the [known point](HECKE_PRIME_PAIRING.md#a-point-and-a-pencil)
at 15193. Its abscissa minus \((-17447q)\alpha\) is \(a\) times
a square. Applying the inverse of the
[conic parametrisation](HECKE_SELMER_SPECTRUM.md#a-polynomial-test-at-431)
to the coefficients of that square root gives \(x\).
The replay checks this Kummer class as well as both displayed
squares. In particular this gives the two rational marks directly
on \(A^{15193},A\), without claiming rank one for either twist.

**Corollary (A pair of surfaces).**
In (1) every allowed \(q\)
gives local points everywhere. Rational points are Zariski dense
precisely for symbol \(+1\), by the adelic test with labels \(1,q\).
Each sign has relative density one half by (5) with \(r=l=2\).

| \(q\) | \(x_q\) | \(B(x_q)\bmod q\) | Symbol | Conclusion |
|---:|---:|---:|---:|---|
| 937 | 303 | 767 | \(-1\) | Brauer–Manin obstruction |
| 2393 | 1374 | 532 | \(+1\) | Zariski dense |
| 3593 | 2323 | 1235 | \(-1\) | Brauer–Manin obstruction |
| 15193 | 1679 | 870 | \(+1\) | Explicit rational point |

This test concerns the first pairing. It gives no distribution
for the second pairing on the positive half.

## Two existential tests with no conditions on the witnesses

**Corollary (Complementary point predicates).**
For any admissible squareclass \(t\) for \(A\), put
\(\epsilon(t)=\beta_{A^t}(a,b)\). For \(s\in\mathbb Q^\times\)
let \(\Phi(s)\) be the assertion
\[
        \exists x,y,z\in\mathbb Q,\qquad
                   z^2=17447\,s F(x)G(y).
\]
Then, with the same converse input,
\[
 \begin{aligned}
           \epsilon(t)=0&\iff \Phi(t),\\
           \epsilon(t)=1&\iff \Phi(937\,t),\\
      \epsilon(t)=\epsilon(t')&\iff \Phi(tt')
              \qquad(t,t'\text{ admissible}).
 \end{aligned}                                                       \tag{7}
\]
There are no local predicates on the three witnesses. The
restriction to admissible **inputs** is essential to this proof.

Indeed the quartics have no rational roots since their marks
are nonzero. Thus an affine solution lies in the free open, and
density gives an affine solution whenever the adelic test passes.
This proves the first assertion for \(t\ne1\) as a squareclass.
For the identity both coverings already have rational points.
By the comparison proving (4) with labels \(1,t\) and common
multiplier \(t'\), one has
\(\beta_A+\beta_{A^t}=\beta_{A^{t'}}+\beta_{A^{tt'}}\) on the
plane. Thus \(\epsilon\) is additive on the admissible squareclass
group, including when prime supports overlap. Use (6) at 937.

More generally, on any list of distinct admissible labels assign
one of \(a,b,a+b\) to each. If all assignments are the same,
there is always a common multiplier. As soon as two assignments
differ, the condition is precisely that **all** the bits agree.
Indeed (4) tests equality across each pair of different marks.
The resulting complete multipartite graph is connected in this
case. Thus one may test a list of any size using (7), even though
the existence conclusion concerns a single common multiplier.

For a polynomial of degree four replace \(x^2,y^2\) by new
variables, represent \(F,G\) by their values using two more
variables, and impose the last product using one intermediate
variable for \(sF\). Sum the squares of the six quadratic
equations. This uses eight rational witnesses. Unlike the
[local square formulation](HECKE_SELMER_SPECTRUM.md#an-exact-point-predicate-under-the-parity-hypothesis),
the common twist can vary at all places. The comparison with
[Bhargava–Burungale and the comparator](HECKE_SELMER_SPECTRUM.md#checks-and-comparison)
still applies. Both predicates factor through squareclasses and
by themselves give no bound on denominators.

### Exact replay

From the repository root, pipe this block to `gp -fq` (PARI/GP 2.15.4). The rational points,
the three squareclass tests, Fisher's polynomial, the small local
choices and the rows of the table use only exact arithmetic.

```gp
ck(t) = if(!t,error("failed check"))
F=-55*x^4+106*x^3+1323*x^2+1262*x-1323;
G=-23*x^4-537*x^3-2274*x^2+11435*x-821;
g1=-239*F; g3=-73*G;
D=-17447; A2=-3*D/4; A4=-17*D^2/2; A6=-31*D^3/4;
A=ellinit([0,A2,0,A4,A6]);
P=[160997901231293566/1453415902929,125099808920106905122795433/3504409568010870066];
Q=[4957841435300389/195827490576,44872575794082658367927/86658364439653824];
ck(ellisoncurve(A,P)&&ellisoncurve(A,Q))
R=ellsub(A,P,Q); [h,k]=P; c=3*h+A2;
g2=x^4-2*c*x^2+8*k*x+c^2-4*(3*h^2+2*A2*h+A4);
f=y^3-y-8; u=Mod(y,f); alpha=(3*u^2+7*u)/8;
a=73*(9-4*u); b=239*(2*u^2+2*u-13);
ck((R[1]-D*alpha)/a==((1115351773*u^2+2548886257*u+4780053508)/250218780)^2)
ck((Q[1]-D*alpha)/b==((790781*u^2+1577567*u+2951445)/442524)^2)
invs(g)={my([a,b,c,d,e]=Vec(g));[12*a*e-3*b*d+c^2,72*a*c*e-27*a*d^2-27*b^2*e+9*b*c*d-2*c^3]}
[i,j]=[A.c4,2*A.c6]; L=y^3-3*i*y+j; t=Mod(y,L);
for(n=1,3,ck(invs([g1,g2,g3][n])==[i,j]))
phi=-12*D*alpha-4*A2; ck(subst(L,y,phi)==0)
tr(z)=subst(lift(z),y,phi)
zin(g)={my([a,b,c,d,e]=Vec(g));(4*a*t+3*b^2-8*a*c)/3}
[z1,z2,z3]=apply(zin,[g1,g2,g3]);
ck(tr(z1)/a==(2151*u^2+5019*u+10516)^2)
ck(tr(z3)/b==(292*u^2+584*u+1095)^2)
ck(tr(z2)==16*(h-D*alpha))
m=1298840/133953*t^2-54231137005604/3616731*t-8381165415972700372/1205577;
ck(m^2==z1*z2*z3)
hes(g)={my([a,b,c,d,e]=Vec(g));(3*b^2-8*a*c)*x^4+4*(b*c-6*a*d)*x^3+2*(2*c^2-24*a*e-3*b*d)*x^2+4*(c*d-6*b*e)*x+(3*d^2-8*c*e)}
H1=deriv(deriv((4*t*g1+hes(g1))/3))/12+2*(i-t^2)/9;
B=52603020*x^2+499770936*x+1001493943;
ck(polcoef(liftall(H1*m/z1),2,y)==2*B/10850193)
ck(poldisc(F)==-256*73^6*431&&poldisc(G)==-256*239^6*431)
l=2195879972119; ck(isprime(l)&&l%8==7)
ck(polresultant(B,g1)==(5*73^2*239^2*l)^2&&content(B)==1)
ck(gcd(subst(B,x,0),105)==1&&kronecker(subst(g1,x,0),5)==-1)
ck(subst(g1,x,0)%21==0&&gcd(subst(deriv(g1),x,0),21)==1)
q=15193; xp=84200653749315980885109535570/214702930203232529601;
zv=[4*29619646812503,71358679733147,35023446627743]~/58610979204;
ck(xp-D*q*alpha==a*([1,u,u^2]*zv)^2)
ck(issquare(xp^3+q*A2*xp^2+q^2*A4*xp+q^3*A6))
cv=[44,48,-152;21,3,-119;9,-1,-59]^-1*zv;
ck(cv[1]/cv[2]==-13940271/8661661&&cv[1]*cv[3]==cv[2]^2)
ck(15193*subst(g1,x,-13940271/8661661)==(3884036340784513071/75024371278921)^2)
ck(subst(g3,x,1747/5)==(129217008/25)^2)
{for(n=1,4,
  q=[937,2393,3593,15193][n];
  ck(isprime(q)&&q%8==1&&polisirreducible(Mod(1,q)*f));
  for(j=1,3,ck(kronecker(q,[73,239,431][j])==1));
  roots=polrootsmod(g1,q); ck(#roots==1);
  u0=lift(roots[1]); v0=subst(B,x,u0)%q;
  row=[u0,v0,kronecker(v0,q)];
  ck(row==[[303,767,-1],[1374,532,1],[2323,1235,-1],[1679,870,1]][n]);
  print(q," ",row))}
```
