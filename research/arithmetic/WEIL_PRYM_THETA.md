# Homomorphism theta sums and integral Weil classes on triple-cover Pryms

Work over \(\mathbb C\), with Betti cohomology. An integral algebraic
class here is the class of a cycle with **integer** coefficients, allowing
differences. All lattice statements concern one abelian variety at a time.

The [homomorphism period HT](HOMOMORPHISM_THETA_PERIOD.md) integrates on
moduli. A positive-degree base class restricts to zero on a fibre. Adding
graphs and theta divisors to that recipe still leaves a symmetry which
kills the Weil component when the field is the full endomorphism algebra. A way to break the symmetry is to label the
**components** of a norm fibre on a symmetric power of a curve before
mapping to the abelian variety. Summing the components forgets exactly
what one needs.

For very general covers this gives the integral Hodge conjecture in
every codimension on the Prym. In dimensions four and six the argument
also reaches a full period domain with the same integral data.

The geometry is Schoen's. The point of the calculation below is to keep
the integral classes, including the index between the determinant plane
plus the polarization line and their joint saturation. This is an internal
proof, pending independent review. There is no priority claim.

## What the homomorphisms can supply

Let \(N=2n,\ n\ge2\). For a polarized abelian \(N\)-fold \(A\) of Weil
type for an imaginary quadratic field \(K\), the action on holomorphic
one-forms has multiplicities \((n,n)\) and Rosati acts by conjugation.
Write \(H^1(A,\mathbb C)=V\oplus\bar V\) for the two embedding spaces,
each of dimension \(N\). The rational Weil plane \(W\) has complexification
\(\det V\oplus\det\bar V\) inside \(H^N\), of type \((n,n)\). The
projection onto these two summands in the exterior decomposition is
rational by conjugation. We call it the Weil projection.

**Proposition WT1 (Fibrewise obstruction).**

Suppose \(\operatorname{End}^0(A)=K\). On products of abelian varieties allow divisor classes, unit
classes, graphs of homomorphisms, arbitrary algebraic classes on factors
having no simple factor isogenous to \(A\), exterior and cup products,
pullback and proper pushforward by homomorphisms, translations and rational
linear combinations. Every output on \(A\) has zero Weil projection.
This applies coefficient by coefficient to finite weighted sums over
homomorphisms. If the Hodge group on \(A\) complexifies to
\(\mathrm{SL}(V)\) acting by the standard and dual representations,
one may even use arbitrary algebraic classes on any abelian products,
provided each such input has **codimension less than \(n\)** or **dimension less than \(n\)**.

Indeed \(A\) is simple, since a proper nonzero abelian subvariety and
its polarization complement would give a nontrivial rational idempotent.
Up to isogeny write the product as \(A^r\times B\) with no \(A\) in
\(B\), by successively taking complements. Act on degree one by \(z\)
on each \(V\), by \(z^{-1}\) on each \(\bar V\) and trivially on \(B\).
Isogenies identify rational cohomology. Every homomorphism intertwines
these actions because the mixed Hom groups vanish and the \(A\)-block
is a matrix over \(K\). Divisors are fixed. In fact their alternating
forms come from composing a product polarization with a rational
endomorphism (apply the inverse polarization to the homomorphism to
the dual defined by the line bundle). The polarization pairs opposite
spaces. The action fixes top cohomology, so pushforward is equivariant
by duality, including graph pushforward of 1. Translation acts trivially.
The two determinant weights are \(N,-N\). Thus the output, fixed
under every \(z\in\mathbb C^\times\), projects to zero.

Here are details for the stronger assertion, to address possible
correlations with auxiliary factors. Use the connected rational Hodge
group, the smallest rational algebraic group containing the Hodge circle.
It is reductive in degree one. Indeed every rational invariant subspace
is a Hodge substructure with invariant polarization complement, so the
faithful representation is completely reducible. The group for \(A\times B\)
projects onto that of \(A\) by minimality. Its complex Lie algebra is
a sum of an ideal \(\mathfrak{sl}_N\) mapping isomorphically to the
target and a commuting kernel. Normalize the circle differential to
weights \(1,-1\). Its first projection on \(V\) is
\(D=\operatorname{diag}(1^n,(-1)^n)\).

On any irreducible tensor factor for these two ideals in \(H^1(B,\mathbb C)\)
the first ideal can act nontrivially only by the standard or dual module.
In fact write its dominant highest weight as \(\sum m_j\varpi_j\).
Permuting coordinates gives extreme \(D\)-values
\(\pm\sum m_j\min(j,N-j)\) in the Weyl orbit (the \(j\)-th fundamental
weight sums the first \(j\) entries). Their difference is at most two,
since the other factor only shifts these values. Thus only \(\varpi_1\)
or \(\varpi_{N-1}\) is possible and the shift is zero for every eigenvalue
of the other factor. The kernel part of the circle differential is
semisimple and hence acts by zero there. Moreover the kernel is rational
and so is its complementary simple ideal, obtained from the derived
algebra by taking the complementary ideals.
If the first ideal acted nontrivially on \(H^1(B)\), the space
of intertwiners from \(H^1(A)\) to \(H^1(B)\) for that ideal would
be nonzero after complexification, hence over \(\mathbb Q\) by linear
equations. This rational space is stable under the group since the
ideal is normal. The circle acts trivially on the space by the
zero-shift calculation, hence the whole group does by minimality.
A nonzero rational intertwiner would give a Hodge map, hence a
nonzero homomorphism up to isogeny
by clearing denominators on the lattices of the complex tori. This
contradicts the choice of \(B\).

Consequently \(\mathrm{SL}(V)\) acts independently of \(B\) and diagonally
on the copies of \(A\). Its scalar centre forces every invariant weight
to be divisible by \(N\). In degree \(<N\) only weight zero is possible,
and the same holds within \(<N\) of the top by duality. This proves WT1.
Compare [Milne, Proposition 5.4 and Corollaries 5.5–5.6](https://www.jmilne.org/math/articles/1999aP.pdf)
for the Lefschetz closure, and [Moonen–Zarhin, (3.1), Lemmas 3.3–3.4](https://arxiv.org/pdf/math/9901113)
for the splitting argument. We used the balanced circle explicitly,
without assuming uniqueness among all minuscule representations.

A correspondence or stratum supported over a proper closed subset of
a base disappears over its complement. On a dominating branch WT1
applies if the fibre calculation uses the listed operations. It does
not apply to choosing individual components of an intersection, or to
an unrestricted family of auxiliary cycles with a joint evaluation map.
In particular a fixed CM source cannot map nontrivially to this simple
non-CM \(A\). Even a varying source of dimension \(<N\) cannot surject
onto it. The range \(g<h\) in HT therefore gives no nonzero Hom label
over such a target. The positive construction below changes the source
and the cycle input. It uses no convergence or modularity claim from HT.

## The three cycles

Take a connected étale cyclic triple cover \(p:C\to X\) of smooth
projective curves of base genus \(n+1\), with generator \(\rho\).
Put \(P=\ker(\operatorname{Nm}:J C\to J X)^0\), let \(\theta\) be
the restriction of the principal Jacobian polarization, and put
\(\omega=e^{2\pi i/3},\ O=\mathbb Z[\omega]\). We let \(\rho\)
act on the Jacobian by sending points forward. The two nontrivial
eigenspaces of holomorphic forms have dimension \(n\) by Riemann–Roch
on \(X\) for the canonical bundle twisted by the two nontrivial
order-three lines of the cover. Thus \(P\) has dimension \(N\) and
Weil type for \(K=\mathbb Q(\omega)\). Write
\(\theta^{[j]}=\theta^j/j!\) and \(W_{\mathbb Z}=W\cap H^N(P,\mathbb Z)\).

Use \(S=C^{(N)},\ T=X^{(N)}\), where the parentheses mean symmetric
power. Factor the norm on degree-\(N\) Picard varieties through the
quotient by \(P\). The second map is an étale isogeny of torsors of
degree three. Indeed on integral homology the image of \(p_*\) is the
kernel of the surjection \(H_1(X,\mathbb Z)\to\mathbb Z/3\) defining
the cover, by lifting loops. Pull this degree-three map back along
the Abel map of \(T\) to obtain
\[
           S\xrightarrow{b}Y\xrightarrow{e}T.
\]
The composite sends a divisor to its direct image, and \(b\) records
also its line bundle modulo \(P\). Over distinct points the choices
of lifts with given total sheet label number \(3^{N-1}\), since
moving one lift by \(\rho\) changes that label by a generator. This
last assertion follows by lifting a loop of monodromy \(\rho\) in
the Abel map to the degree-three torus cover. Equivalently a path
from \(c\) to \(\rho c\) projects to precisely such a loop.
The map \(b\) is finite (the composite is finite) and flat, being
between smooth equidimensional varieties. The three lifts
\(Q_0,Q_1,Q_2\) of \(Q=|K_X|\simeq\mathbb P^n\) in \(Y\) are disjoint.
Put \(D_i=b^*Q_i\) with flat multiplicities. The Abel map on \(D_i\)
lands in a single translate of \(P\). Translate back and push forward
the fundamental cycle, calling the result \(Z_i\) and its class \(z_i\).
Translations do not affect cohomology. These are effective integral
cycles. In families one labels the lifts by finite étale base change
and chooses origins étale locally in the torsors. The same construction
then gives relative cycles with these fibre classes. Indeed the \(Q_i\)
are relative projective spaces locally and the finite flat pullbacks
commute with specialization, as does proper pushforward of cycles. The last statement concerns
fibre classes and uses compatibility of proper pushforward with
intersection by a parameter fibre.

**Theorem WT2 (Integral middle lattice).**

For every such cover,
\[
 \begin{split}
 z_0+z_1+z_2&=\theta^{[n]},\\
 d_1=z_1-z_0,\quad d_2=z_2-z_0,\qquad
 \left(\int_P d_i d_j\right)_{1\le i,j\le2}
   &=(-1)^n 3^{n-1}\begin{pmatrix}2&1\\1&2\end{pmatrix},\\
 \mathbb Z d_1+\mathbb Z d_2&=W_{\mathbb Z},\\
 \sum_{i=0}^2\mathbb Z z_i
   &=(\mathbb Q\theta^{[n]}\oplus W)\cap H^N(P,\mathbb Z).
 \end{split} \tag{1}
\]
The direct sum of the two separate integral lattices has index three
in the last line. In particular every \(z_i\) has nonzero Weil projection.

[Schoen, Theorem 2.0 and Corollary 3.1](https://www.numdam.org/item/CM_1988__65_1_3_0.pdf)
apply with empty branch tuple. [Patel–Zhang, Propositions 3.1, 3.2, 3.4 and §§4–5](https://arxiv.org/pdf/2506.13729)
identify the exceptional fibres and recover algebraicity over \(\mathbb Q\).
Here it matters that the maps to \(P\) use the actual translates.
Projecting the Jacobian by \(1-\rho\) in the middle degree would
introduce an isogeny factor.

### The two pairings

Here is the integral homology model. Choose handles so the cover
character is nonzero only on the first generator of one handle.
This is the usual symplectic basis change on a surface, obtained
by taking a primitive lift of the dual mod-three vector, representing
it by a nonseparating curve and completing it by a transverse curve
and handles in the complement. One can choose a primitive lift with
entries \(0,\pm1\), and band together the corresponding disjoint
primitive curves on the separate handles. The inverse image of the
distinguished punctured torus has genus one and three boundary circles.
Each circle is attached to one copy of the remaining genus-\(n\)
surface with one boundary. Capping the pieces gives an orthogonal
sum on homology, since each seam separates. The genus-one contribution
maps injectively to the first handle after capping. On the other
handles the map sums three copies. Thus
\[
 H_1(P,\mathbb Z)=I\otimes\mathbb Z^{2n},\qquad
 I=\ker(\mathbb Z^3\xrightarrow{\sum}\mathbb Z).
\]
Here one takes the integral kernel, since a connected subtorus has
the intersection lattice. The form is the dot product on \(I\) times
the standard symplectic form. In the basis \(e=(1,-1,0),\rho e\)
the dot product is
\(M=\left(\begin{smallmatrix}2&-1\\-1&2\end{smallmatrix}\right)\).
Hence the polarization has elementary divisors \(1^n,3^n\) and
\(c=\int_P\theta^{[N]}=3^n\).

Lift \(H^1(P,\mathbb Q)\) uniquely to the nontrivial part of
\(H^1(J C,\mathbb Q)=H^1(C,\mathbb Q)\), writing \(L\) for this lift.
Let \(B(a,b)=\int_C La\,Lb\). In symplectic coordinates with
\(\theta=\sum t_j x_j y_j\) it pairs \(x_j,y_j\) by \(1/t_j\),
with different pairs orthogonal. Indeed the curve pairing is dual
to the homology intersection pairing, and the lift annihilates the
orthogonal invariant summand. Consequently for \(2k\) one-forms,
\[
 \operatorname{Pf}(B(a_i,a_j))=
 c^{-1}\int_P\theta^{[N-k]}a_1\cdots a_{2k}. \tag{2}
\]
This follows on basis monomials by removing \(k\) pairs from the
product of the \(t_j\).

Let \(G:H^N(P,\mathbb Q)\to H^N(S,\mathbb Q)\) be the exterior
lift followed by Abel pullback. For any \(\beta\) of degree \(N\),
\[
                  \int_P z_i\beta=\int_S [D_i]\,G\beta . \tag{3}
\]
Indeed the lift restricts to the original forms on each translate.
On the ordered product \(C^N\), every lifted one-form pulls back to
the sum over slots. To integrate the product of \(2N\) such sums
one must pair the slots. Each pairing occurs \(N!\) times, with the
exterior sign, cancelled by the ordering degree. By (2),
\[
             \int_S G\alpha\,G\beta=c^{-1}\int_P\alpha\beta . \tag{4}
\]

For the **sum** in (3) pull \(Q\) back on the ordered product via
\(p^N\) and \(X^N\to T\). Push the expansion of \(G\beta\) along
\(p^N\). A slot with a single lifted form dies by trace. A double
slot gives its \(B\)-pairing times the point class, and each of the
\(n\) empty slots contributes 3. On \(X^N\), the ordered pullback of
\(Q\) meets \(n\) prescribed general point conditions in \(n!\)
points counted with multiplicity. Indeed on \(|K_X|\) each condition
is a hyperplane and the remaining \(n\) slots have ordering degree
\(n!\). Equivalently push the point conditions to \(T\) by the
addition map with these \(n\) fixed distinct points. For each pairing
there are \(N!/n!\) assignments to slots, and we divide by \(N!\).
The sum in (3) therefore gives \(3^n\operatorname{Pf}(B)\) on a
decomposable \(\beta\). This proves the first line of (1).

For the **differences**, the normal bundle of \(Q\) in \(T\) is
\(\Omega^1_{\mathbb P^n}(1)\). At a divisor \(D\) the differential
of Abel is the connecting map for
\(0\to\mathcal O_X\to\mathcal O_X(D)\to\mathcal O_D(D)\to0\).
Its kernel is the tangent space to the complete linear system and
its image annihilates the canonical section cutting out \(D\), by
Serre duality. Globally this is the kernel of evaluation from
\(H^0(K_X)^*\otimes\mathcal O_Q\) to \(\mathcal O_Q(1)\).
The self-intersection is \((-1)^n\) by the top Chern class, also on
each étale lift.

Write \(\delta_i=[D_i]-[D_0]\) for \(i=1,2\). Their Gram matrix on
\(S\) is \((-1)^n3^{N-1}\left(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\right)\)
by disjointness and the degree of \(b\). Moreover they span \(G(W)\).
To verify this, pull back to \(C^N\), which is injective on rational
cohomology by the degree formula. The two nontrivial Fourier combinations
of the three classes transform by a common nontrivial character across
all slots for each combination, because changing any one sheet shifts the label by one.
Only \(H^1(C)\) has these characters. Permutation invariance in odd
degree imposes alternation, so each combination lies in the top
exterior power of a single \(N\)-dimensional eigenspace. Conversely
\(G\) takes each determinant to this alternating line. Two forms
of the same character cup to zero on the curve, so expanding the
sums gives exactly the alternating tensor. Independence follows from
the Gram matrix. This slot argument works also when \(3\mid n\)
and the simultaneous deck action cannot separate the two lines.

By (3) and (4), \(d_i=c^{-1}G^{-1}\delta_i\), and their Gram matrix
is the one on \(S\) divided by \(c\), as claimed. In particular for
\(n=2\) it has diagonal 6 and off-diagonal 3, whereas for \(n=3\)
these numbers are \(-18,-9\).

### Saturation

Use the \(N\) copies of the free rank-one \(O\)-module \(I\) above.
With dual integral coordinates \(x_j,y_j\) on the \(j\)-th copy,
\(\lambda_j=x_j+\omega y_j\) has eigenvalue \(\omega\). Write
\[
           \Omega=\prod_{j=1}^N\lambda_j=u+\omega v .
\]
The coefficients of \(x_1\cdots x_N\) and \(y_1x_2\cdots x_N\)
in \((u,v)\) form the identity matrix. Thus \(u,v\) are a saturated
basis of \(W_{\mathbb Z}\). From \(\Omega^2=0\) one has
\(u^2=v^2=2uv\), and \(\left|\int_P\Omega\bar\Omega\right|=3^n\)
by pairing the coordinates. Thus \(\left|\int_P uv\right|=3^{n-1}\).
The absolute discriminants for \(u,v\) and \(d_1,d_2\) coincide, so
the latter already generate \(W_{\mathbb Z}\).
Compare the principal fourfold calculation in
[hexagon:2612.00468v2, Theorem 3 and §4](https://hexagonmath.org/pdf/2612.00468v2).
The polarization here is different.

In these coordinates \(\theta\) couples the two copies of \(I\)
for each handle by \(M\). In \(\theta^{[n]}\) take both coordinates
on each side of one handle, neither on a second, and one on each
side in every remaining handle, selecting off-diagonal entries.
The coefficient has absolute value \(\det M=3\). Both \(u,v\)
vanish on this monomial. Therefore an integral element of
\(\mathbb Q\theta^{[n]}\oplus W\) has polarization coefficient in
\(\frac13\mathbb Z\). The identity
\(3z_0=\theta^{[n]}-d_1-d_2\) attains \(1/3\).
Subtracting a multiple of \(z_0\) leaves an integral Weil class.
This proves (1), including the index since \(\theta^{[n]}\) is
primitive by the elementary divisors. Keeping just the differences
and the sum would miss the last coset generator.

## A theta series with cycle coefficients

For each \(D=Z_i-Z_0\), \(i=1,2\), label homomorphisms by the relative
endomorphisms \(a\in O\). With \(q=\exp(2\pi i\tau)\) set
\[
        \mathcal T_{D,r}=\sum_{a\in r+3O,\ a\ne0}
               q^{a\bar a}\,[a]_* D,\qquad r\in O/3O . \tag{5}
\]
These are formal series of algebraic cycles on the family where the
origins and labels are chosen. The norm is the trace degree of HT
divided by \(N\), since \([a]^\dagger[a]=[a\bar a]\).
The construction uses equal-dimensional Hom spaces. It gives a
positive-definite theta series after taking fibre classes.

**Proposition WT3 (Detection and cancellation).**

The two coefficients
of \(q\) at \(r=1\), one for each difference, give an integral basis
of \(W_{\mathbb Z}\). The unlabelled sum of the nine series has zero
fibre class if \(3\nmid n\). If \(3\mid n\) its first coefficient
has class \(6\,\mathrm{cl}(D)\).

Indeed the only norm-one element congruent to 1 modulo 3 is 1.
Writing \(\mathrm{cl}(D)=w_++w_-\) in the two lines, the class of
the summand without \(q\) is \(\bar a^N w_++a^N w_-\), since
push-pull multiplies by \((a\bar a)^N\). Summing over the six units
gives the claimed cancellation. This is a failure even after a
nonzero input if the labels are forgotten.

For precision about modularity, let \(L=3O\) with inner product
\(2\operatorname{Re}(a\bar b)\). For either homogeneous harmonic
polynomial \(F(a)=a^N,\bar a^N\), include all cosets \(s\in L^*/L\)
in the scalar theta vector \(T_s=\sum_{a\in s+L} F(a)q^{a\bar a}\).
It converges normally in the upper half-plane. Translation multiplies
\(T_s\) by \(e^{2\pi i s\bar s}\). Inversion gives
\[
 T_s(-1/\tau)=\frac{(-i)\tau^{N+1}}{\sqrt{|L^*/L|}}
        \sum_{t\in L^*/L} e^{2\pi i(s,t)}T_t(\tau).
\]
In self-dual measure the Fourier transform with negative sign of
\(F(x)e^{\pi i z(x,x)}\) is
\((-iz)^{-1}z^{-N}F(y)e^{-\pi i(y,y)/z}\). Differentiate the
two-dimensional Gaussian along the complex isotropic linear form,
whose self-contractions vanish. Apply shifted Poisson summation at
\(z=-1/\tau\) and use even \(N\). This gives weight \(N+1\)
for the enlarged cohomological vector, with no assertion of a Chow
transformation law. Formula (5) transports a geometric input, and
its modularity supplies no cycle outside that input's range.

## Other degrees and very general covers

**Theorem WT4 (Integral Hodge classes on the Prym).**

For every \(n\ge2\)
the integral Hodge conjecture holds in every codimension on the Prym of
a very general connected étale cyclic triple cover as above. Its middle
Hodge lattice is (1). In codimension \(k\ne n\) it is generated by
\[
           h_k=3^{-\max(0,k-n)}\theta^{[k]} . \tag{6}
\]
The displayed classes are algebraic for **every** cover. This does
not classify additional Hodge classes on special fibres or on powers.

First, the gcd of the products of \(k\) distinct elementary divisors
of the polarization is \(3^{\max(0,k-n)}\). Thus (6) is primitive.
For \(k\le n\) restrict the Abel pushforward from \(C^{(g_C-k)}\)
to \(P\), where \(g_C=3n+1\). On \(J C\) its class is the divided
power of the principal polarization in codimension \(k\). Indeed
integrating complementary products of one-forms gives the Pfaffian
by the same ordering argument as (4), now with all elementary
divisors 1. Restrict in integral Chow by the smooth subvariety
pullback, or intersect with a general translate.

For \(k>n\), put \(l=N-k\). Push \(C^{(l)}\) to \(P\) by the Abel
map followed by \(1-\rho\) (use a base point). Its class is
\(3^l c^{-1}\theta^{[N-l]}=h_k\) by (2). In the Pfaffian each pair
is multiplied by 3 since \((1-\rho)(1-\rho^{-1})=3\) on the
nontrivial part. For \(l=0\) this gives a point. This explains why
the same isogeny which is inefficient in the middle works here.

### Monodromy and the invariant count

We include the needed lower bound for monodromy. Compare
[Landesman–Litt–Sawin, Theorem 1.3 and Corollary 1.10](https://arxiv.org/pdf/2401.13906)
for base genus at least four in this case. Here the handle argument
also includes genus three.

Choose the surface decomposition used above and denote the symplectic
space from the \(n\) undistinguished handles by \(U\). On either
nontrivial complex homology eigenspace the projection to the coordinates
of one sheet identifies the space with \(U_\mathbb C\). The other
sheets have the same coordinates multiplied by \(\omega,\omega^2\)
in some order. We show that the connected complex Zariski closure
contains \(\mathrm{SL}(U_\mathbb C)\), acting dually on the other
eigenspace. The two eigenspaces pair perfectly by intersection.

A twist around a simple curve of trivial covering monodromy lifts
to the product of twists about its three lifts. This action, or a
positive power, occurs in the family. Indeed the twist preserves the
cover character. Join a marked complex structure to its pullback by
the twist by a path of marked structures (interpolate metrics on the
oriented surface), giving a loop in the moduli of covers. A choice
of lift differs only by a deck transformation, killed on taking a
third power. Finite level and any further finite étale labelling
only require taking further powers. The twist adds the intersection
number times the curve to each homology class, as follows by cutting
each crossing arc in an annular neighbourhood. The lifts are disjoint,
so the resulting logarithm is the sum of these rank-one operators
and belongs to the Lie algebra of the closure. Indeed the powers
are Zariski dense in the additive one-parameter group if this sum
is nonzero.

Curves in the undistinguished subsurface give
\(x\mapsto\langle x,v\rangle v\) for the symplectic basis vectors
and their pairwise sums. The latter are represented by band sums
on different handles and slopes on a single handle. These operators
span \(\mathfrak{sp}(U_\mathbb C)\) by polarization. Now band together
two disjoint basis curves \(a,b\) on different handles by an embedded
arc passing once through the distinguished handle with sheet change
one. Such an arc is obtained by joining the two curves to distinct
points of the separating circle by disjoint arcs and connecting the
points inside the punctured torus along the cut-open generator of
nonzero character. The band goes out and back, so the resulting
curve has trivial total character. Its lifts have classes
\(a_j+b_{j+1}\) with indices modulo three, orienting \(b\) accordingly.
The two long sides of each lifted band cancel in homology. On the
chosen eigenspace the logarithm is therefore, up to a common sign,
\[
 x\longmapsto
 (\langle x,a\rangle+\epsilon\langle x,b\rangle)
              (a+\epsilon^{-1}b),\qquad
 \epsilon=\omega\ \text{or}\ \omega^2 .
\]
Under \(U\otimes U\simeq\operatorname{End}U\) via intersection,
subtract its symmetric part. This leaves a nonzero multiple of
\(a\wedge b\). Its symplectic translates span the kernel of contraction
in \(\wedge^2 U_\mathbb C\). Indeed they include all independent
orthogonal pairs by completing symplectic bases. Besides the
off-handle wedges they span \(a_i\wedge b_i-a_j\wedge b_j\) by
expanding \((a_i+a_j)\wedge(b_i-b_j)\) in a symplectic basis.
Together with the symmetric part this gives all trace-zero matrices.
Here stability under the symplectic Lie algebra gives stability under
the connected symplectic group. This proves the lower bound.

Work on a smooth fine level of the cover family. For the polarized
integral variation \(H^{2k}(k)\) take an integral multiple of a
rational polarization. By [Cattani–Deligne–Kaplan, Theorem 1.1](https://arxiv.org/pdf/alg-geom/9402009#page=2)
the bounded-norm Hodge pairs form a finite algebraic space over the
base for each bound. Discard the images of the nondominating
components for every integer bound. A class at a remaining point
continues as a Hodge class on a neighbourhood, since locally the
space is a finite disjoint union of closed analytic loci of flat
sections and its component has full dimension. Analytic continuation
on the universal cover keeps it Hodge everywhere. Its orbit is finite
by the same norm bound. Hence it is fixed by connected monodromy.
This gives the usual very general assertion outside a countable union
of proper algebraic subsets.

Now \(\wedge^a V\otimes\wedge^b V^*\) has a single invariant for
\(a=b\), and otherwise only for \(\{a,b\}=\{0,N\}\), again a line.
Indeed diagonal determinant-one matrices require equal index subsets
or the two opposite extremes, and signed permutations identify all
diagonal entries of an intertwiner. The polarization powers and the
two determinant lines realize all these invariants and are Hodge.
This proves WT4. In particular only the polarization line in degree
\(N\) comes from divisors at a very general point. The same
monodromy argument on endomorphisms (or degree two on the square)
gives \(\operatorname{End}^0(P)=K\), since the standard and dual
modules are inequivalent and have scalar commutants. Thus the cycles
really escape the operations of WT1.

## Transport to the full fourfold and sixfold domains

**Theorem WT5 (Fixed integral lattice).**

For \(n=2,3\) take the full connected domain of compatible polarized complex structures of signature
\((n,n)\) on \(I\otimes\mathbb Z^{2n}\) with the action and alternating
form above. On every member the entire integral lattice in the last
line of (1) and the classes (6) are algebraic. The integral Hodge
conjecture holds on a very general member, in every codimension.
This is the Prym lattice of type \((1^n,3^n)\). Changing the lattice
by isogeny preserves the rational conclusion about the Weil plane,
but the proof gives no such integral transfer.

We give the rank and specialization steps. On the marked space the
period domain is the space of positive \(n\)-planes for a Hermitian
form of signature \((n,n)\), a connected matrix ball of dimension
\(n^2\). The choice of positive plane in one character determines the
other holomorphic plane by annihilation for the polarization. The
cotangent map of the Prym period map from the cover family is, up to
a nonzero scalar,
\[
 H^0(K_X\eta)\otimes H^0(K_X\eta^{-1})
              \longrightarrow H^0(K_X^2),\qquad s\otimes t\longmapsto st ,
 \tag{7}
\]
where \(\eta\) is the order-three line defining the cover. Indeed
the tangent directions on \(X\) are \(H^1(T_X)\) and lift uniquely
to invariant deformations of the étale cover. In a deformation given
by a Beltrami differential \(\mu\), the first-order change of the
holomorphic subspace modulo itself sends \(s\) to the class of
\(\pm\mu s\) in \(H^{0,1}\), by the linearized type condition on
one-forms. Pairing with \(t\) by integration gives
\(\pm3\int_X\mu st\). These pairings exhaust the cotangent directions
by the Grassmannian description. Compare [Schoen, Addendum, §§12–13,
especially (13.1)](https://doi.org/10.1023/A:1000566205021) for the
sixfold dominance argument.

* For \(n=2\) take the plane quartic
  \(z^3(x+y)+xy(x^2+y^2)=0\). At \(z=0\) the binary quartic has
  simple roots. Elsewhere a singular point would have \(x+y=0\)
  by the \(z\)-derivative, forcing \(x=y=0\), a smooth point.
  The two coordinate lines through this last point cut it plus
  three times \(p=[1:0:0]\) or \(q=[0:1:0]\).
  Thus \(p-q\) has exact order three (a degree-one map to the
  line is impossible). The pencils of \(K_X+p-q\) and \(K_X+q-p\)
  are the pencils of lines through \(q,p\) with the fixed points
  \(p,q\) added respectively, by dimension. After cancelling
  these fixed points in the product, the four conics are
  \(xy,xz,yz,z^2\), independent on the quartic.
* For \(n=3\) take the fibre product in \(\mathbb P^1\times\mathbb P^1\)
  of two degree-three maps to \(\mathbb P^1\) with disjoint branch
  values, for example \(x^3\) and \((y^3+1)/(y^3-1)\).
  The curve is smooth by disjoint branching, and connected since
  two distinct cyclic cubic extensions are linearly disjoint.
  It has bidegree \((3,3)\), genus four and \(K_X=\mathcal O_X(1,1)\).
  The line \(\eta=\mathcal O_X(1,-1)\) cubes to the trivial line
  by the fibre product and has no sections by restriction from the
  surface (\(H^1(\mathcal O(-2,-4))=0\)). The two spaces in (7)
  are the quadratics on the two lines. Their nine products restrict
  independently, by bidegree.

### Specialization with no division by a degree

Work with smooth fine moduli of polarized abelian varieties of this
type at full level five. The component with action can be taken as
the connected component of the fixed locus of the prescribed order-three
change of level. Indeed at a fixed point a unique polarized automorphism
induces that change, since level removes automorphisms. Its cube is the
identity, and its integral action is locally constant up to marking.
The fixed locus is smooth by local linearization of a finite group.
Equivalently the component is the quotient of the connected marked
domain by the level group preserving the action. Thus this algebraic
base \(M\) is irreducible, with a universal abelian scheme. Take the
component containing the rank example, choosing the marking to agree
with the lattice above. All marked periods in the statement occur since
the domain is connected.

In each case (7) is injective, so an analytic open of \(M\) is reached.
The Prym construction is algebraic on the fine cover space with the
induced markings modulo five. Indeed it is the identity component of
the relative norm kernel of the Jacobians with the restricted polarization.
The norm is smooth by the pullback splitting up to 3, with component
group finite étale as in the construction of \(Y\). The level choices
are finite étale. The Prym map is therefore dominant, so its image
contains a dense Zariski open. We can retain a dominant parameter space
with all three cycles and the representatives of (6) defined relatively,
after the étale choices above. For the Jacobian restrictions one can
take general translates at the generic point after a finite extension,
then shrink to the locus of proper intersection and flatness. This
suffices since only a dense open is needed. The classes in (1) and
(6) define a sublattice local system on \(M\), by their intrinsic
description in terms of the action and polarization.

Through an arbitrary point of \(M\) take an irreducible curve meeting
that dense open and normalize it. For example, in local étale coordinates
take a general line through the point avoiding the tangent cone of the
closed complement, then close up the corresponding branch. Over the
generic point of the curve the parameter fibre is nonempty, so a
closed point on it lifts the curve after a finite extension of function
fields. Normalize in that extension and choose a point above the target.
Over an open of this smooth curve the three middle cycles and the other
generators are now available. Take the closures of their components
with the same integer coefficients in the pulled-back abelian scheme.
Each reduced irreducible horizontal component is flat since it is
torsion-free over the local discrete valuation rings. Intersection with
a parameter fibre gives its fundamental cycle with generic lengths, by
the Cartier divisor formula. The cycle class restricts to that of
this intersection in the smooth total space, so these integral classes
are parallel along the curve by local topological triviality. Thus a
basis on a general fibre stays a basis of the indicated sublattice
at the chosen point. There is no pushdown along the finite cover and
no division by its degree. This argument also works at ramification.
Compare the analytic Hilbert approach over an open set in
[OpenAI, Proposition 8.3, pp. 88–91](https://github.com/openai/math/blob/main/preprints/Weil-classes-and-Hodge-classes-on-abelian-powers-October-6-2026/paper.pdf).

For the very general assertion use the same bounded Hodge locus
argument as in WT4 on \(M\). A dominating Hodge class must persist
on the period domain and hence at a very general cover, where WT4
leaves only (1) and (6).

## Scope of the variational question

[Milne, Theorem 3 and Remarks 2–3](https://arxiv.org/pdf/2010.08857)
use transport of flat classes from **one** algebraic fibre, even
restricting the needed variational principle to abelian schemes over
smooth complete curves. The specialization argument here starts from an **open**
set of algebraicity. [OpenAI's CM manuscript, Theorem 1.1 and §3](https://github.com/openai/math/blob/main/preprints/The-rational-Hodge-conjecture-for-CM-abelian-varieties-October-6-2026/paper.pdf)
uses a nonzero surface period for a four-factor tensor. Its CM source
maps do not follow from HT. Neither its theorem nor the split-sixfold
theorem of [Markman, Theorem 1.5.1](https://arxiv.org/pdf/2502.03415)
is a premise here.

For \(n\ge4\) the base dimension \(3n\) is smaller than \(n^2\).
In particular a theta identity on this cover family cannot by itself
give an open set in the full domain. [Severn, Theorems A–B](https://hexagonmath.org/pdf/2610.00387v2)
report rational algebraicity for split eightfolds over this field
and all sixfold discriminants via a different cover construction.
The lattice here is rationally split by the isotropic summand from
one curve in each handle. A rational result does not control (1).

The next precise question is whether, for \(n=4\), the joint saturated
middle lattice in (1) is algebraic on the full fixed-lattice domain.
One sufficient test is to find Hilbert families of signed representatives
of the three classes dominating an analytic neighbourhood in that
domain. At a smooth point of a parameter space over a marked chart,
surjectivity onto all sixteen tangent directions would suffice. The
curve construction can account for at most twelve. First-order lifts
at a singular parameter alone would not prove dominance. No claim is
made here about arbitrary Weil varieties or the general Hodge conjecture.

## Replay and review

From the repository root run
`python3 research/arithmetic/check_weil_prym_theta.py`
([source](check_weil_prym_theta.py)). CPython 3.12.3, standard library,
integer arithmetic, no random input. The internal run for \(n=2,3,4\)
gave the signed Gram multipliers \(3,-9,27\), index 3 in each case,
unlabelled norm-one sums \(0,6,0\) and labelled sum 1 throughout.
The script multiplies exterior forms on the handle lattice, checks
all divided-power gcds, eliminates the two determinant columns and
checks the Gram bases against the required congruence for \(3z_0\).
Of the twelve ordered Gram bases, six pass and six fail in each
dimension. It also checks the unit cancellation through norm 36
when \(3\nmid n\). These checks concern the linear algebra only.

An independent review should reconstruct the finite flat degree,
the normal bundle, both ordered-product factors, the distinction
between a translate and an isogeny, and the saturation in (1). Check
the auxiliary Hodge group splitting, the lifted band and the
specialization on the fixed integral moduli component separately.
