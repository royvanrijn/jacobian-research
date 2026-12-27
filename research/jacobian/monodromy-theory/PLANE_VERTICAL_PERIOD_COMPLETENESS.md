# Which periods at infinity suffice for a plane polynomial?

Let \(P:\mathbb C^2\to\mathbb C\) be a polynomial submersion with
**every fibre irreducible**. Write \(J(P,H)=P_xH_y-P_yH_x\), and on the
fibres put \(\omega=dy/P_x=-dx/P_y\) wherever defined. We give a finite
test, for each fixed polynomial \(G\), for the existence of a polynomial
\(H\) with \(J(P,H)=G\). For the Jacobian problem take \(G=1\).

The [single chart test](PLANE_PERIODS_AT_INFINITY.md#escaping-cycles-and-the-full-sequence-of-coefficients)
leaves a topological question. A cycle can pass between several charts,
and the form could have a period on such a cycle even when its integrals
inside each chart vanish at one degeneration. We use **all finite
degenerations and all continuation paths**. With this convention loops
carried by individual boundary components suffice. Most of the invariant
part of each local test can also be dropped.

For comparison, [Neumann and Norbury, *Unfolding polynomial maps at
infinity*, Theorems 2.2–2.3](https://arxiv.org/abs/math/9910054) describe
vanishing homology using variation of relative cycles in Milnor fibres.
Here we need closed loops already on one cyclic cover in a resolution,
since it is on those curves that we can test exactness algebraically.

## The model and the loops

Resolve the pencil of \(P\) on the projective plane by point blowups
over the line at infinity. Write \(p:X\to\mathbb P^1\) for the resulting
projective morphism and \(D=X\setminus\mathbb C^2\) for the reduced
boundary. Take a finite set \(\Sigma\subset\mathbb C\) containing all
finite critical values of \(p\), values of vertical boundary curves,
branch values of the horizontal boundary maps and images of boundary
crossings. These sets are finite by generic smoothness and finiteness
of the nonconstant maps of projective curves. Resolve the reduced union
of the boundary and the fibres over \(\Sigma\) to simple normal crossings,
retaining the notation. We use
[Bierstone and Milman, Theorems 1.10 and 1.6](https://arxiv.org/abs/alg-geom/9508005v2)
for principalization of the base ideal and embedded resolution. The base
ideal is the unit ideal on the plane, and the indicated fibres there are
smooth and disjoint. Only points at infinity require modification, and
in the second step only above \(\Sigma\). In dimension two the smooth
centres of codimension one have trivial blowup. In particular \(D\) is
a tree of smooth rational curves, since each point blowup adds a leaf
or subdivides an edge of the boundary.

Over \(B=\mathbb C\setminus\Sigma\) we have smooth compact curves with
a finite étale set of marked points. They give a bundle of pairs in the
classical topology. Indeed locally lift base vector fields along the
marks and extend the lifts by a partition of unity. Properness supplies
flows over small base disks. The affine curves are the complements of
the marks. Fix \(b\in B\) and use rational homology
\[
 V=H_1(P^{-1}(b)),\qquad \bar V=H_1(p^{-1}(b)),\qquad
 R=\ker(V\twoheadrightarrow\bar V).
\]
Capping small circles around the marks shows that these circles span \(R\).

At \(c\in\Sigma\) the fibre has one component \(C_c\) meeting the affine
plane, of multiplicity one. It is the smooth closure of the irreducible
affine fibre in the resolved surface. All other components \(E\) are
vertical boundary curves. For each such \(E\), use rational coordinates
\(z,w\) near a dense open with \(E=(z=0)\) and
\[
                p-c=z^e f(z,w),\qquad f_0(w)=f(0,w)\ne0.
\]
These coordinates come from the line or a blowup chart at the creation
of \(E\), deleting finitely many points for later blowups, crossings and
units. The nearby piece over the open is described on compact subsets by
\[
                  \theta^e=f_0(w)^{-1},\qquad
                  z=s\theta+O(s^2),\qquad s^e=t-c .
\]
Use all sheets, allowing a disconnected cover. Loops on this cover give
cycles on the nearby level. One positive turn acts there by the deck
permutation \(\tau_E:\theta\mapsto \exp(2\pi i/e)\theta\) at the limit.

Form the incidence graph of the reduced fibre, counting each node as an
edge. The vertical subgraph is a forest. For each connected component of
this forest retain one edge to \(C_c\) in the forest and call the other
edges to \(C_c\) **extra edges**. Such an attachment exists by connectedness
of the fibre. Indeed the nearby compact fibres are connected, and a
disconnected central fibre would have disjoint neighbourhoods exhausting
the nearby fibres by properness, each met by openness of the local map.
The retained edges and the forest give a spanning tree. A node on an
extra edge has multiplicities \(e,1\), hence a single nearby annulus.
Its core is a small loop on the cyclic cover around the unique point
over that node.

## Generation by boundary cycles

**Theorem PlaneVerticalCycleGeneration.**
The following cycles, transported to \(b\) along all paths in \(B\)
from sufficiently near all \(c\in\Sigma\), span \(V\).

1. On each vertical cover take the image of \(\tau_E-1\) on first
   homology of the open cover.
2. Take one core circle for each extra edge.

In particular no paths crossing between pieces of the nearby fibre are
needed as test cycles. The path in the **base** used to transport a
test cycle can matter.

### No trivial quotient

The monodromy coinvariants of \(V\) vanish. In fact
\(P^{-1}(B)\) is the complement in the plane of the disjoint smooth
connected fibres above \(\Sigma\). Its first homology is generated by
one meridian per deleted fibre. Bound a loop by a disk in the plane,
perturb the disk relative to its boundary to be transverse, and remove
small disks around the finitely many intersections. Meridians along
one fibre are homologous by transport along it. Their images under \(P\)
are the corresponding positive meridians of \(B\) by submersivity.
Thus \(H_1(P^{-1}(B))\to H_1(B)\) is an isomorphism. The bundle sequence
on fundamental groups is short exact since \(\pi_2(B)=0\), and splits
by lifting free generators of \(\pi_1(B)\). In the abelianization of
this semidirect product the kernel on rational first homology is exactly
the fibre coinvariants, proving the assertion. This includes empty
\(\Sigma\).

### Local monodromy and the nodes

Fix a based meridian about \(c\) and denote its action by \(T\). We
describe the compact nearby fibre, keeping the marks. Remove small
open coordinate disks at the fibre nodes on each component. Over a
remaining compact piece of multiplicity \(m\) the nearby surface is the
cover of normal directions given by the \(m\)-th roots of the inverse
leading coefficient of \(p-c\). For clarity, take a smooth tubular
projection with complex linear normal identification, the coordinate
projection near the collars and near each horizontal mark, with the
horizontal curve there a normal disk. Such a tube comes from a metric
product in those disjoint charts and Hermitian elsewhere. In a normal
fibre substitute the normal vector \(s v\), \(s^m=t-c\). After division
by \(s^m\) the equation tends in \(C^1\) in bounded \(v\) to
\(f_0 v^m=1\) in a local normal frame. This follows by factoring a
holomorphic local equation of the component to the power \(m\) and
using the complex linear first derivative of the tube. All solutions
in a small tube have bounded rescaled norm and stay away from zero by
the same factorization. The simple roots continue uniquely and uniformly
by compactness. This identifies the cover and its permutation under one
turn, also at the marks. On the main piece the permutation is the
identity. Changing to algebraic chart projections on compact loops
gives the same cycles by the normal identification and small isotopy.
Deleting any further finite set on a piece still allows representatives
of all its first homology classes.

A node has local equation \(u^m v^n=t-c\) after absorbing a holomorphic
unit into a coordinate. The intervening bidisk gives \(g=\gcd(m,n)\)
annuli, by the modulus equation and the kernel of the angle map on
the two-torus. These pieces and tubes exhaust the nearby surface by
properness. Measure angles in turns. During one base turn interpolate
the shifts \((1/m,0)\) and \((0,1/n)\) across the modulus interval.
This realizes the indicated monodromies on both collars and permutes
the annuli transitively. After \(M\) turns, for \(M\) a common multiple
of all component multiplicities, the pieces return pointwise and the
relative shift is
\[
             (M/m,-M/n)=\frac{Mg}{mn}(n/g,-m/g).
\]
The primitive vector on the right runs once around one annulus.
Consequently \(T^M\) acts by twists of integral multiplicity \(Mg/(mn)\)
along its cores. All signs agree, since on every annulus the radius
of \(u\) increases from the first collar to the second and its argument
increases in the indicated core direction. One can choose the product
projections above in these unit-adjusted coordinates.

Write \(\delta_i\) for all oriented cores on the compact surface.
Counting the added turns of crossing arcs gives
\[
 (T^M-I)x=\pm\sum_i d_i\langle x,\delta_i\rangle\delta_i
       \quad(x\in\bar V),\qquad d_i=Mg_i/(m_i n_i)>0
\]
with a single overall orientation sign. The annuli are disjoint.
If \(T^M x=x\), intersection with \(x\) gives a sum of positive
multiples of rational squares equal to zero. Hence every signed
crossing number vanishes, even for dependent core classes. Such an
\(x\) is a sum of classes supported on the pieces. Indeed in homology
relative to the union of the pieces the image in each annulus relative
to its two ends is exactly that crossing number, by excision.

### Removing redundant circles

Let \(W\subset V\) be the span in the theorem and \(\bar W\) its image in
\(\bar V\). These spaces are monodromy stable by the path convention.
Every core belongs to \(\bar W\) in compact homology. To see this,
orient annuli consistently along each edge from one end to the other.
At least one end is vertical. Consecutive cores over the same node
differ by an image of \(\tau_E-1\) on the boundary loops of that piece.
Thus modulo \(\bar W\) all \(g\) cores over the node agree. For each
central component sum the boundary relations of all its nearby pieces,
capping the marks in compact homology. This gives the signed incidence
relation with coefficient \(g\) on the common class for each incident
edge. The signs are opposite at the two ends. Extra edges are already
zero in the quotient. Removing leaves of the resulting tree now kills
each remaining edge class over \(\mathbb Q\).

It follows that \((T^M-I)\bar V\subset\bar W\). Also
\[
         T^M x=x\quad\Longrightarrow\quad (T-I)x\in\bar W .
\]
Indeed use the decomposition into piece classes just proved, lift them
away from the marks, and apply the identity on the main piece and the
deck differences on the others.

### Passing to global homology

The compact monodromy representation is semisimple over \(\mathbb Q\).
Here the input is [Deligne, *Théorie de Hodge II*, Proposition 4.2.5
(i), (iii) and Theorem 4.2.6, pp. 44–46](https://www.numdam.org/item/PMIHES_1971__40__5_0.pdf).
The base \(B\) is smooth, connected and separated over \(\mathbb C\),
and \(p^{-1}(B)\to B\) is smooth and projective. Thus its rational
cohomology is an algebraic family in the proposition, with semisimple
monodromy by the theorem. Take degree one and dualize. This is a
statement about the full base group. A single local operator may have
a nontrivial unipotent part.

Take a monodromy-stable complement \(U\) of \(\bar W\) in \(\bar V\).
For each meridian, \((T^M-I)U\subset U\cap\bar W=0\). The second
inclusion above then gives \((T-I)U=0\). The finite meridians generate,
so \(\bar V/\bar W\) is a trivial quotient of \(V\), necessarily zero.

Finally \(V=W+R\). Each puncture circle over the main piece is fixed
locally, and the difference of a puncture circle on a vertical piece
and its translate lies in \(W\). Hence \((T-I)R\subset W\) for every
meridian. This makes \(V/W\) trivial as a representation, so again it
vanishes. No semisimplicity of affine homology is used.

## A finite test for the polynomial Jacobian equation

Choose a polynomial vector field \(X\) with \(X(P)=1\), possible by
the Nullstellensatz. In this section \(X\) denotes the field on the
plane. Put \(\alpha=\iota_X(dx\wedge dy)\), so \(dP\wedge\alpha=dx\wedge dy\)
and \(\alpha|_{P=t}=\omega\). For a nonzero polynomial \(G\) define
\[
 G_0=G,\qquad G_{i+1}=X(G_i)+(\operatorname{div}X)G_i.
\]
Let \(b_1=2g+q-1\) for the genus \(g\) and number \(q>0\) of punctures
on a regular level over \(B\).

**Lemma PlanePeriodOperator.**
There are polynomials \(p_i(t)\), \(0\le i\le r\le b_1\), with
\(p_r\ne0\), and a polynomial \(K(x,y)\) satisfying
\[
                \sum_{i=0}^r p_i(P) G_i=J(P,K).
\]
For any such identity the nonzero scalar operator
\(L=\sum_i p_i(t)\partial_t^i\) annihilates every period of \(G\omega\)
over \(B\).

Indeed the Lie derivative of \(G_i\alpha\) along \(X\) is
\(G_{i+1}\alpha\), since contraction by \(X\) commutes with its Lie
derivative. The holomorphic flow exists for short complex times on
each compact loop and translates \(P\) by that time. Integration gives
holomorphic period germs and this derivative formula on each continuation
path. An identity as displayed then integrates to zero on every loop.

For existence, on the smooth affine generic curve over \(\mathbb C(t)\)
regular differentials modulo differentials of regular functions have
dimension \(b_1\). Here is the dimension calculation. On its smooth
projective completion the reduced puncture divisor \(S\) has degree
\(q\). These invariants agree with those on \(B\) by smooth projective
constancy of genus and the finite étale marking. The generic curve is
geometrically connected, since the smooth projective family has connected
fibres over \(B\) (equivalently apply Stein factorization there).
Over the algebraic closure, for large \(N\) the differentials with poles
bounded by \(NS\) have dimension \(g-1+Nq\) by Riemann–Roch. Exact ones
among them form \(dL((N-1)S)\), of dimension \((N-1)q-g\), since each
pole of a function increases in order by one on differentiation. Thus
these quotients inject into the full quotient and stabilize with the
stated dimension. Their union exhausts it. The calculation descends
since extension of the constant field commutes with taking the quotient
of affine differentials by exact ones.

Consequently the first \(b_1+1\) classes of \(G_i\alpha\) satisfy a
nonzero dependence over \(\mathbb C(t)\). A regular primitive on the
generic affine curve belongs to the localization of \(\mathbb C[x,y]\)
at nonzero polynomials in \(P\). Wedge with \(dP\) and clear denominators
in \(P\) to obtain the identity. It can also be found by increasing
simultaneous bounds on the degrees of the \(p_i,K\) and solving linear
systems with a nonzero projection to the \(p_i\). Order zero is allowed.

### The selected coefficients

For each \(c\in\Sigma\) set
\[
 \sigma_c=\min_{p_i\ne0}(\operatorname{ord}_c p_i-i),\qquad
 I_c(\lambda)=
 \sum_{\operatorname{ord}_c p_i-i=\sigma_c}
 \operatorname{lc}_c(p_i)\,\lambda(\lambda-1)\cdots(\lambda-i+1),
\]
using the first nonzero Taylor coefficient and the empty product \(1\).
The summands have distinct degrees, so \(I_c\ne0\). A nonzero convergent
Laurent–Puiseux solution with first exponent \(\lambda\) forces
\(I_c(\lambda)=0\), by taking the coefficient of exponent
\(\lambda+\sigma_c\). This works even if some derivatives of the first
term vanish. Compare the [ordinary series calculation, §1](../../foundations/extended-geometry/FORMAL_INDICIAL_PURITY_CERTIFICATES.md).
We require no regular singular hypothesis.

On each \(E\) use the chart above and write
\[
 G\,dx\wedge dy=z^{a-1}h(z,w)\,dz\wedge dw,\qquad
 a=1+\operatorname{ord}_E(G\,dx\wedge dy).
\]
Shrink the open to avoid zeros and poles of the leading units. Define
\[
 \eta_{E,j}=\frac1e[z^j]\big(h(z,w)f(z,w)^{-(a+j)/e}\big)\,dw,\qquad
 \lambda_{E,j}=\frac{a-e+j}{e},\qquad j\ge0 ,
\]
using \(\theta^{a+j}\) for the constant power. Select only indices with
\(I_c(\lambda_{E,j})=0\). There are at most \(r\le b_1\) such indices
per vertical component. This bounds their **number**, without bounding
the largest index by \(b_1\).

**Theorem PlaneFiniteVerticalTest.**
For \(P\) as above, \(G\ne0\), and any operator from the lemma,
\(J(P,H)=G\) has a polynomial solution if and only if both tests below
pass at every finite exceptional value, for all selected indices.

* If \(\lambda_{E,j}\notin\mathbb Z\), require rational exactness of
  \(\eta_{E,j}\) on each component of the normalized complete cyclic cover.
* If \(\lambda_{E,j}\in\mathbb Z\), require zero residue of \(\eta_{E,j}\)
  at the point above each extra edge incident to \(E\). If none is
  incident there is no test at this index.

For \(G=0\) a constant solution suffices. For a coordinate \(P\) one
can integrate any \(G\) in the other coordinate after constant rescaling.
The test agrees, since then \(b_1=0\).

To implement the first test let \(m_v\) be the pole order at \(v\),
zero for a regular differential, and
\(D'=\sum_v\max(0,m_v-1)v\). The test is membership in \(dL(D')\)
by the pole calculation, hence finite linear algebra on a curve.
Equivalently all loop integrals on the open cover vanish. Path integration
then gives a single-valued primitive there, and zero residues give
meromorphic extension by Laurent integration at every omitted point.
A meromorphic function on a smooth complex projective curve is rational.
One way to see the last step is to interpolate its values in a primitive
element on a general fibre of a finite map to the line. The interpolation
coefficients are single-valued and meromorphic on the sphere, since
local branches at the exceptional values have convergent Puiseux
expansions with finite principal parts. The coefficients are therefore
rational.

For a loop \(\gamma\) on the cover the nearby integral is
\[
 \int_{\gamma_s}G\omega=
         \sum_{j\ge0} s^{a-e+j}\int_\gamma\eta_{E,j},\qquad s^e=t-c .
\]
This is the [vertical period expansion](PLANE_PERIODS_AT_INFINITY.md#escaping-cycles-and-the-full-sequence-of-coefficients)
with \(G\) absorbed into the density. In fact at fixed \(s\) the
coefficient of \(dw\) is \(z^{a-1}h(\partial z/\partial s)/(e s^{e-1})\).
Extract Laurent coefficients by changing uniformizer from \(s\) to
\(z\), uniformly on the compact loop. The formula applies also to
differences of loops on different sheets.

On a deck difference the integral coefficient is multiplied by
\(\exp(2\pi i(a+j)/e)-1\), which is zero exactly at integral exponents.
A core over an extra edge is fixed in homology under the deck action
because the point over the node is unique. Only integral exponents
can contribute there, and their coefficients are \(2\pi i\) times
the indicated residues up to orientation. Thus if the tests pass,
every period germ on the generating cycles of the theorem vanishes.
Otherwise its first nonzero term would be among the selected indices
by the indicial equation. Continuing these zero germs along all paths
and using generation proves vanishing of every period on every fibre
over \(B\). Conversely a polynomial solution kills all period germs,
so all the required coefficients vanish on the indicated cycles.

To finish sufficiency, on each such affine fibre path integration as
above gives a rational primitive regular on the affine part. Hence it
is represented by a polynomial \(H_b\) and
\[
                 J(P,H_b)-G=(P-b)S_b
\]
for a polynomial \(S_b\), by reducedness. Some common degree bound for
\(H_b,S_b\) works at infinitely many \(b\), since \(B\) is uncountable.
At that bound this is a linear system polynomial in the parameter.
The two ranks of the coefficient and augmented matrices are each
generic off finite sets. They therefore agree over \(\mathbb C(t)\).
Clear denominators and substitute \(t=P\). Derivatives of the substituted
parameter make no contribution to \(J(P,-)\), so this gives
\(J(P,H)=a_0(P)G\) with \(a_0\ne0\). At each root \(c\) of \(a_0\),
\(H\) is constant on the smooth irreducible fibre \(P=c\). Subtract
the constant and divide by \(P-c\), thereby removing one factor of
\(a_0\). Iterate and rescale to obtain the required polynomial solution.

## The remaining universal assertion

**Corollary PlaneSelectedPeriodReduction.**
Complex JC(2) is equivalent to the following open assertion.

> For every noncoordinate complex plane polynomial submersion with
> all fibres irreducible, at \(G=1\) at least one selected nonintegral
> coefficient is nonexact or one selected extra-edge residue is nonzero.

Existence of a choice of model, spanning tree as above and operator
with this failure is equivalent to failure for every such choice.
Indeed for each choice the finite test is equivalent to existence of
a companion, which is equivalent to generic rational exactness by
[PlaneTimePrimitive](PLANE_PERIODS_AT_INFINITY.md#reduction-to-one-differential).
Apply PlanePeriodReduction there. This supplies coverage of periods,
leaving the problem of **forcing** a nonzero one. In particular,
positive genus by itself says nothing about whether this particular
differential is exact.

## Forcing a period from the orders alone

Here is a sufficient condition for failure of the test without finding
an operator. On the parameter line of any vertical chart write the
leading coefficient as a multivalued differential
\[
        \eta=\eta_{E,0}=\rho(w)\,dw,\qquad
        \rho=h_0 f_0^{-a/e}/e .
\]
In a local parameter \(u\) at \(v\) write it as
\(u^{\delta_v-1}\) times a unit times \(du\), with a choice of branch.
The rational orders are unambiguous. Mark the \(s\) points with
\(\delta_v\ne1\).

**Lemma PlaneVerticalIntegerBudget.**
Rational exactness on the cover requires
\[
     \delta_v\ne0 \text{ for all }v,\qquad
     \sum_{\substack{v\ {\rm marked}\\ \delta_v\in\mathbb Z_{>0}}}
                           \delta_v \ \ge\ s-2 .
\]
In fact it is equivalent to existence of a rational vector field
\(R(w)\partial_w\) on the line satisfying
\[
                 R'+(\rho'/\rho)R=1 .
\]
The vector field must vanish simply at marked points outside the sum
and may have poles of order at most \(\delta_v-1\) at points in the sum.
It is regular elsewhere.

Indeed the cover carries the full cyclic deck action even if disconnected.
A primitive on one component gives primitives on all by transport and
scaling. Project a primitive to the character of \(\eta\) by averaging
against that character. Its ratio to \(\rho\) is then invariant, hence
rational on the line, and transforms as a vector field. Differentiation
gives the equation and conversely \(\rho R\) is a primitive. A zero
\(\delta_v\) gives a nonzero residue upstairs. Otherwise, in the local
coordinate the operator on a leading term \(b u^m\) of the field starts
with \(b(m+\delta_v-1)u^{m-1}\) unless this coefficient vanishes.
Thus \(m\le1\), and \(m<1\) requires \(m=1-\delta_v\). The divisor
of a nonzero rational vector field on the line has degree two. Summing
the lower bounds on its orders gives the inequality. A violation yields
a nonzero nearby period by the vertical expansion, including when a
higher pole prevents the holomorphic differential argument.

### A consequence for branching in the resolved tree

Now take \(G=1\). Root each connected vertical tree at its unique
horizontal attachment, regarding the horizontal as the parent of the
first vertical vertex. Indeed the connected fibre over infinity lies
in \(D\) and every horizontal meets it. Two attachments would make
a cycle in \(D\), and connectedness of \(D\) requires at least one.
For any incident component \(D_i\), including the main curve at each
of its incidences, put \(e_i=\operatorname{ord}_{D_i}(p-c)\) and
\(a_i=1+\operatorname{ord}_{D_i}(dx\wedge dy)\). Write \(r=a/e\) at
\(E\). Then
\[
                \delta_i=a_i-r e_i,\qquad \sum_i\delta_i=n-2
\]
where \(n\) counts all incidences before dropping the ones with
\(\delta_i=1\). The local normal crossings calculation is that of
[PlaneVerticalMinimum](PLANE_PERIODS_AT_INFINITY.md#a-criterion-on-the-resolved-fibre).
At every other point the exponent is one. The sum follows by taking
the divisor degree of the \(e\)-th tensor power of \(\eta\) on the line.
Compare [Segers and Veys, §2.3, equation (3)](https://doi.org/10.1112/S0010437X03000344)
for the numerical relation in a local resolution. Here the area orders
at infinity can have either sign.

**Corollary PlaneVerticalBranchPeriod.**
At any vertex with \(a>0\) and \(s\ge3\), a polynomial companion requires
\[
               a_{\rm parent}-r e_{\rm parent}
                       \in\mathbb Z_{\ge \max(2,s-2)} .
\]
In particular a vertex with at least three marked incidences and
positive area order \(a\) whose slope strictly increases from its
vertical parent forces a nonzero time period. This also applies if
some neighbours have strictly smaller slope, where the minimum test
is inconclusive.

To prove this, every outward incidence has \(\delta_i\le1\).
For a main branch it is \(1-r<1\). For a vertical child consider
its whole descendant tree with negative intersection matrix \(B'\)
(the negative of the intersection pairing). This matrix is positive
definite. In fact for a vector \(x_i=e_i y_i\) supported there,
extend \(y\) by zero to the whole fibre. Intersecting the full fibre
with its components gives
\[
           x^\mathsf{t}B'x=\sum_{i\text{--}j}e_i e_j(y_i-y_j)^2 ,
\]
summing the fibre edges with multiplicities of incidence. Connectedness
and the omitted parent give strict positivity for \(x\ne0\).

On these descendants set \(d_i=a_i-r e_i\), using the **same** \(r\)
throughout. If \(b_i=-D_i^2\), the equations are
\[
 b_i d_i-\sum_{\text{vertical neighbours in the subtree}}d_j
               =1-k_i-r m_i ,
\]
where \(k_i\) counts vertical children and \(m_i\) counts main incidences.
Indeed the order sum at \(i\) gives \(b_i a_i=\sum_{j\sim i}a_j+2-n_i\)
using \(b_i e_i=\sum_{j\sim i} e_j\). The omitted parent at the top
has \(d=0\), and each main incidence contributes \(1-r\).

For each subtree solve its equations with exterior parent value zero.
If its determinant is \(D_0\) then its top value is at most \(1/D_0\).
For a leaf this follows from \(b_i d_i=1-r m_i\). For \(k\) child
subtrees with determinants \(D_j\) and top values \(u_j\) at zero
parent value, elimination gives the top value
\[
          \frac{\prod_j D_j}{D_0}
                    \left(1-k-rm_i+\sum_j u_j\right).
\]
Indeed the Schur complement of the child blocks is
\(D_0/\prod_j D_j\). Now all determinants are positive integers and
\(1-k+\sum_j 1/D_j\le\prod_j 1/D_j\), by the union bound
\(1-\prod_j x_j\le\sum_j(1-x_j)\) on \([0,1]\). This proves the
induction and the outward bound. Only the parent can therefore
contribute to the sum in the lemma. Its contribution must be at least
\(s-2\), and a marked positive integer is at least two.

## A degeneration with a late first period

**Proposition PlaneDelayedNeckPeriod.**
For every integer \(\ell\ge1\) there is a polynomial submersion as
above of generic genus \(2\ell\) whose time form is holomorphic on the
generic completion and has a neck period of exact order \(\ell\) at a
finite degeneration. In the chart below \(\eta_0\) is exact and
\(\eta_1\) has nonzero residue. In particular every operator for this
time form has \(\ell\) as an indicial root here. The assertion concerns
this degeneration and loop, with no lower bound for other periods.

Set \(k=2\ell+1,\ \beta=1/(2k),\ L_0=(1-\beta)^{-k}\), and take
\[
 s_0=xy+1,\quad w=xs_0+1,\quad A=w^{2k-1},\quad
 B_0=-L_0(w-\beta)^k,\quad C=(A+B_0)/(w-1),\quad
 P=yA(w)+s_0 C(w).
\]
Here \(C\) is polynomial since \(A(1)+B_0(1)=0\). This is a subfamily
of the [quadratic chart](PLANE_PERIODS_AT_INFINITY.md#a-family-containing-the-briançon-polynomial).
On \(s_0(w-1)\ne0\) one has \(x=(w-1)/s_0,\ y=s_0(s_0-1)/(w-1)\),
\[
 dx\wedge dy=\frac{dw\wedge ds_0}{w-1},\qquad
 P=\frac{A s_0^2+B_0s_0}{w-1},\qquad
 (2As_0+B_0)^2=B_0^2+4tF,\quad F=(w-1)A
\]
on \(P=t\) for the last equation. For \(t\ne0\) the right side has
no roots at \(0,1,\beta\). Its other finite roots are simple since
\[
 \frac{(B_0^2/F)'}{B_0^2/F}
       =\frac{-(2k-1)\beta}{w(w-1)(w-\beta)} .
\]
Its degree is \(2k\) except at \(c=-L_0^2/4\), where the two highest
terms cancel and the degree is \(2k-2\). Thus the double cover is smooth
and irreducible on the chart with \(w\ne0,1\). On level zero the open
part is the graph \(s_0=-B_0/A\) with \(s_0\ne0\). The omitted curves
\(x=0,\ s_0=0,\ w=0\) have restrictions \(y+C(1),-1/x,-B_0(0)s_0\)
in their respective parameters, all with nonzero derivative. This rules
out additional components and critical points. Generically the double
cover of the sphere branches simply at \(2k\) points, so has genus
\(k-1\). Its differential \(\omega=-dw/(2As_0+B_0)\) is holomorphic
at simple branch points and vanishes to order \(k-2\) at infinity.

Near \(c\) put \(T=1+4t/L_0^2,\ z=1/w,\ Y=(2As_0+B_0)/(L_0w^k)\).
Then
\[
 Y^2=R(z)+T(1-z),\qquad
 R(z)=(1-\beta z)^{2k}-(1-z)=c_2z^2-c_3z^3+\cdots ,
 \qquad c_3/c_2=(k-1)/(3k),\quad c_2>0.
\]
At \(T=0\) the two branches at \(z=Y=0\) belong to one irreducible
curve. Blow up by \(Y=zv\). This separates the branches, meeting the
exceptional line at \(v=\pm\sqrt{c_2}\). On compact subsets of the
finite \(v\)-line, \(s_0=(L_0/2)z^{k-1}(Y+(1-\beta z)^k)\), so
\(x=(1-z)/(zs_0)\) escapes. The chart has
\[
 T=z^2\frac{v^2-R(z)/z^2}{1-z},\qquad
 dx\wedge dy=-\frac{L_0}2\frac{z^{k-1}}{1-z}\,dz\wedge dv.
\]
Compute for the scaled base \(T\), whose time form is
\((L_0^2/4)\omega\). Write \(D=v^2-c_2,\ n=(k+1)/2\).
Up to the common factor \(-L_0/4\), the first two coefficients are
\[
       D^{-k/2}\,dv,\qquad
       \big((1-n)D^{-n}-n c_3D^{-n-1}\big)\,dv .
\]
The first is exact on the genus-zero double cover \(\theta^2=1/D\).
It is regular at infinity and has only even Laurent powers multiplying
the differential in a square-root parameter at either branch point,
so has no residue. For the second, put
\(r_n=\operatorname{Res}_{v=\sqrt{c_2}} D^{-n}dv\). Expanding the other
linear factor gives
\[
 r_n=(-1)^{n-1}{2n-2\choose n-1}(2\sqrt{c_2})^{1-2n},
 \qquad r_{n+1}/r_n=-(2n-1)/(2n c_2).
\]
The residue before pullback is
\(r_n(1-n+(2n-1)c_3/(2c_2))=-(k-1)r_n/3\), nonzero. Pullback doubles
it. Thus the small loop on the cover has first nonzero term at exponent
\((k-2+1)/2=\ell\) in \(T\). The change back to \(t-c\) and to
\(\omega\) only rescales this term. This is a residue on the limiting
cover even though all residues of the original generic form vanish.

One can also check the integer bound on this family in a case with a
higher pole. For the equation \(J(P,H)=x\) take the degeneration over
zero in the chart \(w=\beta+z,\ s_0=z^k v\). Now \(e=2k,\ a=1\)
since \(x\,dx\wedge dy=dz\wedge dv/v\), and
\[
      f_0=v(A(\beta)v-L_0)/(\beta-1).
\]
The three exponents at \(0,L_0/A(\beta),\infty\) on the \(v\)-line
are \(-1/(2k),1-1/(2k),1/k\). None contributes to the sum, so there
is a nonzero period of \(x\omega\) and no polynomial solution.
The pole has zero residue because the local exponents after pullback
at zero start at \(-2\) and increase by \(2k\). This check uses the
weighted equation only.
