# Finite monodromy orbits and units on a geometric plane fibre

Suppose \(F:\mathbb A^2_{\mathbb C}\to\mathbb A^2_{\mathbb C}\) has
Jacobian one and generic degree \(N>1\). We obtain a necessary
condition for **every** such degree. After choosing polynomial
coordinates on the target, the ordinary affine fibres of the first
coordinate have no nonzero rational class in degree one with a finite
monodromy orbit. In particular even after algebraic extension of the
parameter field, **no nonzero degree-zero divisor of punctures is
torsion in the Jacobian**.

There is a more precise calculation. Delete also the affine points
over a curve outside which \(F\) is finite. We determine all the units
of this smaller geometric generic fibre. They come from factors on the
source plane and individual linear factors on the target line. The
calculation distinguishes a single moving puncture from the sum over
its orbit.

The key is to vary a polynomial graph with many free coefficients.
Fixing a few values leaves just ordinary tangencies in codimension one. A
cluster of \(N+1\) intersections provides twists testing every local
cycle length. Marking one end of the affine curve then turns its
stabilizer into the fundamental group of an explicit incidence space.
Finally a single pencil realizes the monodromy needed for both tests.

For comparison, [Parameswaran and Tibăr, Theorem 5.3](https://publications.mfo.de/bitstream/handle/mfo/1053/OWP2013_03.pdf?isAllowed=y&sequence=1)
assume trivial monodromy for a map from an \(H^2\)- and \(H^3\)-pure
surface onto an affine curve, with irreducible fibres. With reduced
fibres they deduce local triviality. Here the issue is whether even
one class becomes invariant on a finite cover. The
[plane coinvariant argument](PLANE_VERTICAL_PERIOD_COMPLETENESS.md#no-trivial-quotient)
alone concerns invariance on the original base.

## Choice of graph and pencil

Write \(X=\mathbb A^2_{\mathbb C}\). Use \(A,B\) for target
coordinates of Jacobian one and also for their pullbacks. Choose a
reduced curve \(\Delta=\prod_j\Delta_j=0\) off which \(F\) is finite
étale, with distinct irreducible factors. Such a curve comes from
clearing denominators in monic field equations for the source
coordinates. Enlarge by a line if necessary.

**Lemma PlaneGraphPencil.**
For every integer \(L\ge N\) we can first arrange that \(\Delta\)
is monic in \(A\) and every \(B\)-fibre in \(X\) is smooth and
irreducible. Choose a nonempty finite set \(I\) of \(B\)-values as
specified below. For sufficiently large multiples \(k\) of \(N!\)
and sufficiently large real \(T>0\), put
\[
 V=\{ f(z)=-Tz^k+\textstyle\sum_{i=0}^{k-1}c_i z^i\},\qquad
 X_f=\{A=f(B)\},\qquad X_f^*=X_f\setminus F^{-1}(\Delta).
\]
Let \(V^o\) require simple roots of \(\Delta(f(z),z)\) and no root
in \(I\). Over \(V^o\) we have connected curves, locally topologically
trivial together with their completions and the two sets of deleted
points. There is a line \(f=f_0+t\) in \(V\) with
\[
 \pi_1(\{t:f_0+t\in V^o\})\twoheadrightarrow\pi_1(V^o)             \tag{1}
\]
such that \(P=A-f_0(B),\ Q=B\) have all the conclusions of
[PlaneShearedGonality](PLANE_TIME_POLES_AND_GONALITY.md#normalizing-a-hypothetical-counterexample)
for \(L\), including those on **every** finite level.

To start, apply the construction of PlaneShearedGonality once in
linear coordinates \(\xi,\eta\) in which \(\Delta\) is monic in
\(\xi\). Take \(B=\xi+T_1(\eta^h+\rho_1\eta)\) as there and
\(A=-\eta\). The leading term calculation there gives a nonzero
constant leading coefficient for each \(\Delta_j\) in \(A\), so
rescale the factors to be monic. This first shear will ensure
connectedness of the divisors \(B=b\) used in the incidence argument.

Include in \(I\) the zeros of the discriminant of \(\Delta\) in
\(A\). Over the remaining \(B\)-line, the curve consists locally
of disjoint smooth graphs. For every \(j\) factor on the source
\[
                \Delta_j(A,B)=\prod_{\nu} H_{j\nu}(x,y).        \tag{2}
\]
The product is nonempty since the pullback is nonconstant. Each
component dominates \(\Delta_j\) because \(F\) has finite point
fibres. Each multiplicity is one by étaleness over the smooth locus.
Enlarge \(I\) so each of these component maps is finite étale and
onto over the remaining part of \(\Delta_j\). Indeed the maps are
generically finite and one can clear denominators in monic equations
on each curve and omit finitely many points. Add a regular value
if necessary to make \(I\) nonempty.

Over a small bidisk at a remaining point, the cover off the smooth
branch is a disjoint union of cyclic covers of a punctured normal
disk times a disk, by the fundamental group of this product.
A cycle of length \(e\) gives the completed model \(w^e=A-d(B)\)
where \(A=d(B)\) is the branch. Exactly the cycles of length one
selected by the affine lifts are filled in \(X\). Indeed local
inverses at the lifts give these sheets, and the number of lifts
is locally constant by (2). All cycles are filled in the completed
transverse curve. Their labels therefore move in finite covers of
the smooth target branches, preserving the choice of affine lifts.

For \(|B|\) large write \(O(|B|^p)\) for a common bound on the
\(A\)-roots, given by monicity. Require \(k>p+1,\ k-2>2L\) and
\(k-|I|\ge N+4\). Then \(\Delta(f(z),z)\) has degree
\(k\deg_A\Delta\) and fixed leading coefficient. Near infinity the
graph lies outside the roots, uniformly on compact parameter sets.
Its large circle is homotopic off the curve to \(A=-Tz^k,\ B=0\)
by first dropping lower terms and then shrinking \(B\) at fixed
\(A\). The resulting permutation is trivial since \(N!\mid k\).
This gives \(N\) simple poles fixed individually even along parameter
loops, using a large circle over a disk spanning the loop in \(V\).
At finite distance move the simple intersections in the \(z\)-line
by isotopy over small parameter balls. Off them the lifted finite
cover is a product after this isotopy, by homotopy lifting. The
cyclic models extend the trivializations over the selected ends
and over all ends in the completion.

Here are details on (1). The reduced bad set \(V\setminus V^o\)
is a hypersurface finite over \(c'=(c_1,\ldots,c_{k-1})\).
Indeed for bounded \(c'\) and \(|c_0|\) large, use disks of radius
\(\epsilon R\) around the roots of \(Tz^k=c_0\), with
\(R=|c_0/T|^{1/k}\) and \(\epsilon>0\) small. They are disjoint
and avoid \(I\). Each holomorphic branch \(d\) there gives one
simple root of \(f-d\) by Rouché, since the leading binomial on
the circles dominates the lower nonconstant terms and \(O(R^p)\).
These account for every intersection. In particular the bad set
has finite fibres and is proper over compact coefficient sets.
Equivalently its defining polynomial in \(c_0\) has constant
nonzero leading coefficient, since a degree drop would send some
roots to infinity. Off the projection discriminant the complement
is a bundle of punctured lines. Its group surjects on that of
\(V^o\) by perturbing loops. Over a ball containing any given
finite collection of base loops and their spanning disks in
coefficient space, one large constant \(c_0\) lifts them all
into \(V^o\). These lifts contract there. The bundle sequence,
with a connecting path in the base fibre to change base point,
proves (1) on every general line of this direction.

Finally the line used in PlaneShearedGonality, now in coordinates
\(A,B\), can be perturbed in \(c'\). For bounded \(t/T\), the
finitely many systems of loops in its compactness argument keep
their transitivity in disjoint disks under small perturbation.
For large \(|t/T|\) the same inverse branch argument works uniformly
for bounded perturbations of the coefficients at fixed \(T\).
More explicitly, on the circles just
used, \(f(z)-v a\) has one simple zero inside per disk for
\(0\le v\le1,\ |a|\le C R^p\), taking \(C\) larger than twice the
root bound there. Denote the zero by \(z_v(a)\). The intersections
\(a=d(z_v(a))\) move without collision by Rouché in \(a\).
Transport the meridians from the vertical line at \(v=0\) to the
graph at \(v=1\). The vertical line acts transitively by the
punctured line argument in PlaneShearedGonality. Thus choose a
general \(c'\) near the original one, retaining the disk count
for every \(t\). The pole, degree and orbit arguments there apply
unchanged since the leading term is fixed. Connectedness on
\(V^o\) follows from this line and local triviality.

## Invariants after marking one end

Choose \(g_i\) off \(\Delta\) at each \(b_i\in I\), meaning
\(\Delta(g_i,b_i)\ne0\). Put
\[
 W=\{f\in V:f(b_i)=g_i\text{ for all }i\},\quad
 W^o=W\cap V^o,\quad D=W\setminus W^o,\quad n=k-|I|.
\]
This is an affine space of dimension \(n\), with differences of
graphs equal to \(\prod_i(z-b_i)\) times arbitrary polynomials of
degree \(<n\). Away from \(I\) we can prescribe jets of total
length at most \(n\), by polynomial interpolation with multiplicity.
Write \(\ell(u)\in H^1(-,\mathbb Q)\) for the winding class
\(du/(2\pi i u)\) of a nowhere vanishing function.

**Lemma PlaneMarkedGraphInvariants.**
For \(f\in W^o\) the invariants of \(\pi_1(W^o)\) on
\(H^1(X_f^*,\mathbb Q)\) are spanned by the \(\ell(H_{j\nu})\).
For the stabilizer of any one end above a finite root \(b\) of
\(\Delta(f(z),z)\), add just \(\ell(B-b)\) to the spanning set.
The ends at infinity are fixed already.

We first describe \(D\). It has one irreducible hypersurface per
\(\Delta_j\). The incidence of a tangency to a local graph \(d\)
requires
\[
                  f(b)=d(b),\qquad f'(b)=d'(b).
\]
It is an affine space bundle over the part of \(\Delta_j\) above
\(\mathbb C\setminus I\). Projection to \(W\) is finite since the
intersection polynomial has constant leading coefficient and no
roots over \(I\). A triple contact imposes three conditions with
one moving point, and two double contacts impose four with two
moving points, by interpolation. Distinct contacts have distinct
\(B\)-coordinates. Thus \(W^o\) is nonempty and a general point of
each component has just one double contact. There the hypersurface
is smooth, since the critical point of \(f-d\) moves holomorphically
and its critical value varies submersively.

The affine curve \(X_f^*\) stays connected at such a general
contact. Here and below a useful way to arrange transitivity is
to prescribe a jet of length \(m\le N+1\) at \(b\notin I\) and
use a second point \(b'\notin I\cup\{b\}\). Add to one solution
a large multiple of
\[
             \prod_i(z-b_i)(z-b)^m(z-b').
\]
This variation is allowed by the bound on \(n\). Near \(b'\) the
graph has an inverse over any fixed compact disk in the \(A\)-line,
tending uniformly to \(b'\) by the simple zero there. Therefore
generating loops of the vertical line off \(\Delta\) deform onto
the graph, retaining transitivity. For a double contact take \(m=2\)
and perturb inside the prescribed jets to ensure all other
intersections are simple and this one has order two. This is
possible by the same dimension count, and transitivity persists.
The open stratum with a single ordinary tangency on that component
is connected by irreducibility. Its punctured lines and their finite
covers are locally trivial by isotopy, now moving one double root
as a single deleted point. This proves connectedness throughout
that stratum.

For a finite mark use a connected component \(E\) of the cover of
\(\Delta_j\) over \(\mathbb C\setminus I\) labelling the cycles
of transverse monodromy described above. Write its coordinates
as \((a(r),b(r))\) and set
\[
 M=\{(r,f)\in E\times W:f(b(r))=a(r)\},\qquad M^o=M|_{W^o}.
\]
It is an affine space bundle over \(E\). Over \(W\) it is finite
as a complex analytic map, first taking a root and then its finite
cover of labels. It is unramified over \(W^o\). The complement
of a proper analytic subset in a connected complex manifold is
path connected, so \(M^o\) realizes the stabilizer of the chosen
mark. In the unmarked argument take \(M=W,\ M^o=W^o\) and omit
\(E,r\) and the extra equation.

Write \(X^*=X\setminus F^{-1}(\Delta)\) and let \(Y\to M\) have
fibres \(X_f^*\), with restriction \(Y^o\to M^o\). It is a
submersion even over the discriminant, since \(A,B\) are local
coordinates. There is a section on all of \(M\), given by any
one lift of a fixed \((g_i,b_i)\). We claim
\[
 H_1(Y^o,\mathbb Q)/s_*H_1(M^o,\mathbb Q)
       \ \simeq\ H_1(Y,\mathbb Q)/s_*H_1(M,\mathbb Q).           \tag{3}
\]
Indeed removal of a divisor induces a surjection on \(H_1\) whose
kernel is generated by meridians, by perturbing loops and bounding
chains transverse to its smooth part and off the higher codimension
strata. Each divisor of \(M\setminus M^o\) lies generically above
an ordinary contact since \(M\to W\) is finite. Upstairs take
meridians over such generic points, possible by submersivity.
Each is homologous to a section meridian by joining its centre to
the section in the connected fibre and moving small transverse
disks along that path. This uses the reduced divisor even when
the marking map ramifies. Surjectivity also for \(M^o\to M\) on
\(H_1\) now gives (3). Over \(M^o\) the bundle and its section
split the fundamental group sequence, including injectivity of
the fibre group since the section lifts spheres. Thus the left
side is the coinvariant quotient of fibre homology. Dually all
invariant classes come by restriction from \(Y\).

To compute these restrictions, first omit the loci \(B(x)=b_i\)
in \(Y\). In the marked case \(B(x)=b(r)\) is already impossible,
since then \(F(x)\in\Delta\). The remaining space is an affine
space bundle over
\[
 \{(x,r)\in X^*\times E:B(x)\notin I,\ B(x)\ne b(r)\}.
\]
Indeed solve the independent evaluations of \(f\) at \(B(x)\)
and \(b(r)\), or just the first in the unmarked case. Compute
first homology by starting with \(X\times E\) and removing the
divisors in this description. Besides classes from \(E\), the dual
is spanned by winding classes of \(H_{j\nu}\), \(B-b_i\), and,
when marked, \(B-b(r)\). To check this, the meridian argument
gives generators of the kernel on homology. Each listed function
has winding one on its own generic meridian and zero on the others.
The divisors \(B=b_i\) are irreducible by the first shear. The
diagonal \(B(x)=b(r)\) in \(X\times E\) is smooth and connected
since it projects submersively onto \(E\) with connected fibres.
Removing intersections with the other divisors preserves the
connectedness of its smooth open part.

The classes of \(B-b_i\) cannot occur with nonzero coefficient in
a class from \(Y\). At the section over \((g_i,b_i)\), \(B-b_i\)
is a local fibre coordinate, so this meridian bounds a disk in
\(Y\) on which all the other functions are nonvanishing. Classes
from \(E\) restrict to zero on a fibre. Restriction to the open
part used in the calculation detects \(H^1(Y)\) by the same loop
perturbation. The remaining winding classes extend over \(Y\),
proving the lemma.

## Collisions on the compact curve

**Lemma PlaneGraphCompactOrbits.**
Let \(C_f\) be the smooth completion for \(f\in W^o\). The only
vector of \(H^1(C_f,\mathbb Q)\) with finite \(\pi_1(W^o)\)-orbit
is zero.

The local calculation concerns the same braid action that appears
in cyclic covers. For comparison, [Venkataramana, Theorem 2](https://arxiv.org/pdf/1205.6543)
proves arithmeticity of the reduced Burau image at all primitive
\(d\)-th roots for \(d\ge3\) and at least \(2d+1\) strands.
Here we have several local covers in one surface, possibly just
\(e+1\) strands for a cycle of length \(e\), and need control of
the image of their homology after gluing. We give the calculation
directly.

Fix a component of \(D\) and take a smooth graph \(d\) of the
corresponding target branch over \(b\notin I\). Make a contact of
order \(m=N+1\) by prescribing the first \(m\) Taylor coefficients.
As in the preceding proof choose exact order \(m\) and all remaining
intersections simple, using the \(m+1\) and \(m+2\) evaluation
conditions. In a sufficiently small disk about \(b\) only this
branch meets the graph. Small perturbations realize the full braid
group on \(m\) nearby roots. Indeed prescribe \(m\) distinct nearby
roots and correct the graph by \(\prod_i(z-b_i)\) times the
polynomial of degree \(<m\) interpolating
\((d-f)/\prod_i(z-b_i)\) there, starting at the contact graph \(f\).
This depends symmetrically and continuously on the roots and tends
to zero as they coalesce at \(b\), by the divided difference formula
(or Cauchy's integral formula on the disk boundary). The other
roots stay simple and distinct outside. The exterior family
trivializes over a small coefficient ball including the collision,
by the same isotopy and covering argument as before.

Over this disk the compact curve is a disjoint union of pieces
indexed by transverse cycles. A piece of cycle length \(e\) has
model
\[
                        w^e=\prod_{j=1}^m(z-r_j).
\]
The nonzero factor admits an \(e\)-th root over the disk and small
parameter ball, since the quotient after removing the roots is a
holomorphic unit there. For instance the power sums of the roots
are contour integrals of the logarithmic derivative times powers
of \(z\), so the monic product has holomorphic coefficients. Divide
on the boundary circle and use the Cauchy integral inside. Braid actions lift with the exterior fixed,
as is also seen by lifting the moving punctured disk relative to
its boundary and filling the ramification points.

Let \(\alpha\) have finite orbit, transporting it along any path
into this family. For a subdisk containing \(l\) of the roots,
take a positive full twist of these roots. Its \(N!\)-th power
acts by a product of positive Dehn twists on the lifts \(\gamma\)
of the subdisk boundary. In fact rotate the inner disk once with
an interpolating annular collar and fix the outside. On a collar
lift of degree \(h\) the twist lifts through angle \(2\pi/h\)
at the inner rim, and on the inside its final lift is a deck
transformation on each cyclic piece. Taking the power kills these
deck actions and leaves \(N!/h\) twists on that collar. Here \(h\)
divides the cycle length, and the same sign applies to all pieces.

On compact homology the action has the form
\[
     u\longmapsto u+\sum_\gamma c_\gamma
                          (u\cdot\gamma)\gamma,\qquad c_\gamma>0
\]
with a consistent intersection convention, by counting crossings
of the collars. Its difference from the identity squares to zero
by disjointness. A positive power fixes \(\alpha\), so
\(\sum_\gamma c_\gamma (u\cdot\gamma)\alpha(\gamma)=0\) for
every \(u\). Choose \(u\) representing \(\alpha\) under the compact
intersection pairing. The sum of squares forces
\(\alpha(\gamma)=0\) **on each lift**, even in the presence of
homology relations between the lifts. This applies also to their
braid translates.

For clarity we show that on the \(e\)-piece, \(e>1\), just the
lifts for \(l=e\) and their translates span its first homology.
Retract the punctured disk to a bouquet of \(m\) ordered meridians.
In its cyclic cover the edges for each generator run from sheet
\(h\) to \(h+1\) modulo \(e\). Filling each branch point kills
the sum of the \(e\) edges for that generator. Thus the invariant
part vanishes. For a nontrivial deck character with shift acting
by \(\zeta\), the complex homology is
\[
              \{(v_1,\ldots,v_m):\textstyle\sum_j v_j=0\},
\]
since the edge boundary is multiplication by \(\zeta-1\).
The circle about the first \(e\) roots is the product of those
meridians and has a closed lift projecting, up to scale, to
\[
                 (1,\zeta,\ldots,\zeta^{e-1},0,\ldots,0).
\]
All deck translates are among the lifts, so we may project onto
each character separately. A braid generator takes consecutive
meridians \(x,y\) to \(xyx^{-1},x\), choosing one of the two
directions. Following the edges gives columns
\((1-\zeta)u_i+\zeta u_{i+1},u_i\) in the corresponding coordinate
vectors. Subtract the original vector after applying generator
\(i=e\). The result is a nonzero multiple of \(u_e-u_{e+1}\).
Applying neighbouring generators and taking differences propagates
to every \(u_i-u_{i+1}\), since \(\zeta\ne0\). This proves the
span, including for nonprimitive characters. For \(e=1\) the
piece is a disk. For example, with \(e=2,m=3\) the starting
vector is \((1,-1,0)\), and the last generator adds a multiple
of \((0,1,-1)\).

It follows that \(\alpha\) vanishes on the image of the entire
interior homology. A simple half twist of two roots in the cluster
therefore fixes \(\alpha\). Indeed cutting a cycle at the boundary
shows its change is represented inside the pieces, since the
exterior and the boundary are fixed. Such a half twist is a
meridian at an ordinary tangency on the chosen component. Locally
the discriminant parameter for this pair is the square of their
difference times a unit, by factoring off all other roots. A half
twist winds that parameter once. All conjugates
fix \(\alpha\) since the argument applies to every transport of
a finite-orbit vector. The smooth general stratum of each component
is connected and these meridians normally generate
\(\pi_1(W^o)\), by intersecting spanning disks in \(W\) transversely
with \(D\). Hence \(\alpha\) is invariant.

Finally compact cohomology embeds into \(H^1(X_f^*,\mathbb Q)\)
as the classes evaluating to zero on all end circles, by filling
disks. No nonzero combination of the unmarked invariants above
has this property. Each \(H_{j\nu}\) has a simple zero at an
affine lift of a transverse root on \(\Delta_j\) where all other
factors are nonzero. This proves the lemma.

## The finite orbits and the unit group

**Theorem PlaneGraphFiniteOrbits.**
Use the pencil of PlaneGraphPencil. On an ordinary level write
\(R_j\) for the roots of \(\Delta_j(f(z),z)\). For monodromy in
\(t\) the finite-orbit subspace on the smaller open curve is
\[
 H^1(X_f^*,\mathbb Q)_{\rm fin}
 =\operatorname{span}_{\mathbb Q}
     \{\ell(H_{j\nu}),\ \ell(B-b): b\in R_j,\ \text{all }j,\nu\}.
                                                                    \tag{4}
\]
On the actual affine fibre
\[
                        H^1(X_f,\mathbb Q)_{\rm fin}=0.             \tag{5}
\]
These statements persist after any finite base change, over an
ordinary open of the new base. In (5) equivalently the rational
homology coinvariants vanish for **every** finite-index subgroup.

First work over \(W^o\). The vectors with finite orbit form a
subspace \(U\) with finite group action, by taking a basis and
intersecting its stabilizers. Evaluations on small positive circles
at the ends embed \(U\) into the permutation space of ends by
PlaneGraphCompactOrbits. The subspaces of \(U\) fixed by individual
end stabilizers together span \(U\). Indeed choose an invariant
positive definite inner product by averaging. A vector perpendicular
to all those subspaces averages to zero under each stabilizer
(using its finite image). That average preserves the corresponding
circle evaluation, so the vector is zero. PlaneMarkedGraphInvariants
now gives (4) over \(W^o\).

A finite orbit over \(V^o\) restricts to a finite orbit over \(W^o\),
after transport to a common base point. Conversely the displayed
generators have finite orbits over \(V^o\), since the polynomials
are fixed and the roots permute. The description transports along
any path by the winding classes themselves. Surjection (1) gives
(4) on the pencil. Shrinking the ordinary open further does not
change the image, by perturbation of loops. A finite dominant base
change gives a finite-index image after shrinking away from branch
values, and finiteness of an orbit is unchanged on passing to a
finite-index subgroup.

Write the coefficients in (4) as \(p_{j\nu},q_b\). At an affine
point on \(H_{j\nu}=0\) over \(b\in R_j\) the evaluation is
\[
                             p_{j\nu}+q_b.                        \tag{6}
\]
Both functions have simple zeros there by transversality and
étaleness. Every such pair occurs by the choice of \(I\). Thus
vanishing on the circles that are filled in \(X_f\) requires all
\(p_{j\nu}\) for a fixed \(j\) to be the same and all \(q_b\) in
that group to be their negatives. These are precisely the relations
\[
        \prod_\nu H_{j\nu}|_{X_f}
           =c_j\prod_{b\in R_j}(B-b),\qquad c_j\in\mathbb C^* ,    \tag{7}
\]
by substitution in (2). This proves (5) and gives all linear
relations in (4).

**Corollary PlaneGeometricUnits.**
Let \(K=\overline{\mathbb C(t)}\), let \(C\) be the smooth projective
completion of the geometric generic fibre, and write \(U\subset C\)
for its affine part, \(U^*=U\setminus F^{-1}(\Delta)\). Then
\[
 \begin{split}
 \mathcal O(U^*)^\times/K^\times
    &=\langle H_{j\nu}, B-b\ (b\in R_j)\mid
                \text{relations (7) modulo constants}\rangle_{\rm ab},\\
 \mathcal O(U)^\times&=K^\times.
 \end{split}                                                       \tag{8}
\]
In particular \(\operatorname{Div}^0(C\setminus U)\to
\operatorname{Pic}^0(C)\) is injective with torsion-free image.
Among rational differentials of any fixed tensor power of the
canonical bundle with divisor supported on the punctures, any two
nonzero ones are proportional.

Indeed a unit on \(U^*\), its inverse and the finitely many marked
points are defined over a finite extension of \(\mathbb C(t)\).
Over an open of the corresponding finite base change the unit and
its inverse extend as regular functions on the open curves, by
clearing parameter denominators in their coordinate expressions.
The completed curves with marked ends can be spread out there as
in PlaneShearedGonality. Shrink to remove vertical components of
the divisor and intersections of distinct marked sections.
The orders at the geometric ends now equal the windings on one
ordinary fibre. The winding class has finite orbit on the original
base since it is invariant on this finite cover. By (4) the divisor
is a rational combination of the displayed divisors, with the
chosen labels.

There is no saturation issue. For each \(j\) subtract a multiple
of (7) in additive divisor notation to set one \(p_{j\nu}\) to
zero. By (6) every \(q_b\) in that group is then integral and so
is every other \(p_{j\nu}\). This uses the existence of at least
one source factor over each component and all its ordinary lifts.
Dividing by the indicated product leaves divisor zero on \(C\),
hence a constant. Formula (6) also proves integrally that (7)
generates the relations. Filling the affine points gives the second
line of (8). If a multiple of a degree-zero puncture divisor is
principal, its function is a unit on \(U\), proving the claim about
torsion. Taking the ratio proves the differential assertion.

For example, if \(v,w\) are different conjugate punctures, the
trace of \(v-w\) to the parameter field is zero. Nevertheless
(8) excludes every relation \(m(v-w)=\operatorname{div}(u)\)
with \(m\ne0\). The elementary
factorization argument in \(\mathbb C[x,y]\) for a polynomial
with irreducible fibres only gives the unit assertion over
\(\mathbb C(t)\). In the
[cyclic example on a punctured source](PLANE_TIME_POLES_AND_GONALITY.md#why-the-curve-and-its-monodromy-alone-are-insufficient)
the divisor of \(v\) has order one at each finite root and order
\(-k/N\) at each pole. That example violates (8) already over the
original field.

## What remains for the time differential

**Corollary PlaneFiniteOrbitReduction.**
Complex plane inversion is equivalent to the following assertion.

**Open question PlaneFiniteOrbitDeficit.**
Take the hypotheses of
[PlaneAffineRamification](PLANE_TIME_POLES_AND_GONALITY.md#a-single-boundary-point-would-suffice)
with \(L(N)=N\). Impose also (5) for the ordinary affine fibres.
Must there be a finite level and a nonpolar puncture \(v\) with
\[
   a_v=1+\operatorname{ord}_v\omega\ge2,\qquad
                       \mathcal L(D_t-a_vv)=0?                    \tag{9}
\]
Here \(dP\wedge\omega=dx\wedge dy\) and \(D_t\) is the reduced
divisor of the \(N\) double poles of \(\omega\).

Indeed inversion implies this restricted assertion by
PlaneAffineRamificationReduction. Conversely a counterexample
admits the pencil of PlaneGraphPencil with \(L=N\), hence (5).
On each level \(dQ=\omega\), so \(Q-Q(v)\) is a nonzero section
of the space in (9) at every candidate puncture. This would
contradict the assertion. The same reduction works with just
injectivity of the geometric puncture divisor map in place of (5),
by PlaneGeometricUnits.

The new constraint is global. Even after labelling all punctures,
no nonzero vector of rational circle evaluations lifts to an
invariant affine cohomology class. A possible way to force a
contradiction would be to construct such a lift, or a principal
puncture divisor, from the equality of the prescribed and actual
ramification orders. The equality alone gives the same canonical
divisor twice. In particular \(\omega/dQ\) is constant and yields
no relation between distinct divisors. No implication producing a
nonzero relation or forcing (9) is proved here.
