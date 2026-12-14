# From the Orevkov boundary data to a polynomial Jacobian

Work over \(\mathbb C\). Write \(e\ge1,\ n=3e+1,\ d=4e,\ h=d+1=n+e\).
We use the definitions of [Adachi I, §§2, 5](sources/adachi-2612.00809v3.pdf)
and [Adachi II, Definitions 2.10, 2.16, 3.1, 3.6 and 4.1](sources/adachi-2612.01005v1.pdf).
The three reductions below follow the geometry of II, Proposition 3.7,
Theorem 4.3 and §5. We give the arguments here to identify precisely
which data enter. In particular one can recover rationality of the
critical curve from a simple pole, and one can locate the extra
exceptional curve from the adjoint linear system.

**Theorem (series reduction).** If a complex plane Orevkov map has the
full data \(\mathfrak S(e)\) of II, Definition 3.1, then there is a
solution of [the polynomial equation (1)](OREVKOV_SERIES_JACOBIAN_OBSTRUCTIONS.md#the-polynomial-equations)
with \(\deg g=d\), \(\psi\) monic of degree \(e\) and \(C\ne0\).
Here \(3\nmid e\). The reductions starting at the eleven-curve model
allow every positive index. Combining the implication with the
[uniform obstruction](OREVKOV_SERIES_JACOBIAN_OBSTRUCTIONS.md#uniform-obstruction)
excludes the series. Neither \(N=9e\) nor the component degrees alone
supply the hypotheses.

The proof is given backwards from the last reduction. All models are
smooth projective surfaces except for finite normalizations
before resolution and the open sets specified below. Pole and zero orders along curves are divisorial.
We distinguish the original affine source from the affine plane obtained
by contracting sections.

## Surface facts

We use point blow-ups, adjunction, Serre duality and Stein factorization.
For the surface operations see the Stacks Project on
[birational factorization, Lemmas 54.17.1–2](https://stacks.math.columbia.edu/tag/0C5Q)
and [contraction, Lemmas 54.16.8–9](https://stacks.math.columbia.edu/tag/0C2I).
In particular a smooth rational curve of square \(-1\) on a projective
surface can be blown down to a smooth point, also over the base of a
projective morphism if the curve maps to a point.

On a smooth projective rational surface \(Y\),
\(H^1(\mathcal O_Y)=H^2(\mathcal O_Y)=0\) and
\(\operatorname{rank}\operatorname{Pic}(Y)+K_Y^2=10\).
Indeed these hold on the plane and are preserved under point blow-ups
in either direction. The Picard group gains the exceptional generator
\(E\) orthogonal to pullbacks, \(E^2=-1\), and the canonical class
becomes the pullback plus \(E\) by the Jacobian in a blow-up chart.
For the structure sheaf, direct image is unchanged by normality and
higher direct images vanish. Locally over an affine neighborhood with
center ideal \((x,y)\), the two affine charts adjoin \(y/x,x/y\)
respectively, so Laurent monomials on their intersection split between
the two charts and Čech \(H^1\) vanishes.

Consider a fibration over \(\mathbb P^1\) with connected fibers,
a section and smooth genus-one general fiber \(F\) on such a surface.
The adjunction sequence for \(F\) and the vanishings above give
\(h^0(K_Y+F)=h^0(K_F)=1\). Its unique effective representative \(Z\)
is vertical since \((K_Y+F)F=0\). For any fiber \(\sum m_i C_i\),
the square of its part \(\sum a_i C_i\) in \(Z\) is
\[
 -\sum_{i<j} m_i m_j(C_i C_j)(a_i/m_i-a_j/m_j)^2.
\]
This follows on using \(F C_i=0\). Equality forces proportionality
by connectedness. A section ensures one multiplicity is one, so
a nonzero proportional part would contain a whole fiber, which can
move, contradicting uniqueness. Thus \(Z\ne0\) implies \(Z^2<0\)
and \(K_Y C=Z C<0\) for some vertical component \(C\).
It has negative square by the same calculation, so
\(2p_a(C)-2=C^2+K_Y C\) makes it a smooth rational \((-1)\)-curve.
In particular \(K_Y\sim-F\) if the fibration is relatively minimal
or if \(K_Y^2=0\).

## From the elliptic surface to the polynomial

**Lemma (elliptic reduction).** Under II, (Cf1)–(Cf5) and the
incidence and multiplicity assertion of (Cf6), equation (1) has a
solution of the stated degrees for every index for which such data
exist. The projective normalization in (Cf6) follows as well.

For clarity, the relatively minimal rational elliptic surface \(Y\)
has fiber
\[
 F_\infty=3T+2\sum_{i=1}^3 B_i+\sum_{i=1}^3 A_i
\]
of type \(\mathrm{IV}^*\). These are smooth rational \((-2)\)-curves
with arms \(T,B_i,A_i\) meeting successively and transversely.
Disjoint sections \(S_1,S_2,S_3=O\) meet the three respective tips
\(A_i\). Off this fiber the poles of \(g\) are bounded by
\(d(S_1+S_2)+eO\). For a nowhere vanishing regular volume form there,
the quotient of \(dg\wedge dt\) by that form has divisor
\[
             R-h(S_1+S_2)-(e+1)O .
\]
Here \(R\) is reduced irreducible, misses \(S_1\), and meets \(O\)
only at \(s_0\) with curve multiplicity \(e\). At infinity its closure
meets just \(T\), away from the arms, at one unibranch point \(r_0\)
of multiplicity \(n\), intersection \(n\) with \(T\) and type
\((n,h)\). We use the same letter for the closure.

Each section has square \(-1\) by adjunction since \(K_Y\sim-F\).
Let \(H\) be the quotient above, \(p_i\) its pole orders along
\(S_i\), and \(o\) its signed pole order on fiber components.
Intersecting its principal divisor with the sections and the arms gives
\[
 o(A_i)=p_i+R S_i,\qquad
 o(B_i)=2o(A_i)-p_i,\qquad o(T)=2o(B_i)-o(A_i).
\]
Since \(R S_1=0\), this gives \(o(T)=h,\ R S_2=0,\ R O=e\).
In particular at \(s_0\) each branch of \(R\) has intersection with
\(O\) equal to its own multiplicity. Indeed every such intersection
is at least that multiplicity and both sums equal \(e\).

Contract \(S_i,A_i,B_i\) in this order on each arm. Each successive
curve has become a \((-1)\)-curve. On the resulting rational surface
the image \(L_\infty\) of \(T\) is smooth rational of square one and
the Picard rank is \(10-9=1\). It is a line in a plane. In detail the
sections of \(\mathcal O(L_\infty)\) restrict onto those of
\(\mathcal O_{\mathbb P^1}(1)\) since \(H^1(\mathcal O)=0\).
Together with the section cutting out the line this gives a base-point
free map to \(\mathbb P^2\) of degree one by the square, with no
contracted curves by rank one and ampleness of some divisor. A finite
birational map to the plane is an isomorphism.

The complement of the fiber and the three sections is now an affine
plane. Its coordinates have volume form with pole order three along
the line. Reversing the contractions gives orders \(-2,-1,0\)
of this form on \(B_i,A_i,S_i\), respectively, since each center is
off the preceding double point. Thus this volume form is a constant
multiple of the chosen one. Their ratio is already an invertible
regular function on the affine plane. There \(g,H,t\) are polynomials.
The degree of \(H\) is \(h\) and its zero divisor is the reduced
irreducible affine part of \(R\). The degree of \(t\) is three.
A general finite fiber meets the three sections and misses the fiber
at infinity, so its plane cubic passes through all three distinct
contraction points \(r_i\) on the line. These account for its entire
intersection with the line.

Choose linear coordinates \(x,z\) sending the three directions to
\(x=z,\ x=-z,\ z=0\), respectively. A common rescaling makes the
leading cubic \(z(x^2-z^2)\). Translate \(z\) to remove the \(x^2\)
term of degree two. Write \(u=(x/z)(r_0)\), finite and different
from \(\pm1\). Translate \(x\) to make \(a=x-uz=0\) the tangent
at \(r_0\). Indeed in parameters \(1/z,x/z-u\) the first has order
\(n\), and subtracting the linear term in \(1/z\) from the second
leaves order \(h\) since \(n<h<2n\) and the type is \((n,h)\).
Thus \(a\) has order \(e\) on the branch. This tangent accounts for
all \(h\) intersections with the plane curve \(H=0\), by Bézout.
In particular \(a\) has no affine zero on that curve. After subtracting
the constant of \(t\) we have exactly
\[
 t=z(x^2-z^2)+2z(cx-\lambda z)+v z-mx
   =a^2 z+2az(uz+c)-ma+\phi(z),\qquad \phi(0)=0.
\]

### The point on the third section

Put \(\theta=1/a\). In the plane at \(r_3\) the coordinates are
\(\theta,z\theta\). The first blow-up has chart \((\theta,z)\)
away from the proper transform of the line. The next center lies
there, and the third center is off the previous crossing. Hence \(z\)
is regular near \(s_0\) and \(\theta\) cuts out \(O\) simply there.
In its local ring
\[
 \theta^2t=z+2\theta z(uz+c)-m\theta+\theta^2\phi(z)
 \quad\Longrightarrow\quad
 z=m\theta+(t-2cm)\theta^2\bmod\theta^3 .
\]
Indeed first \(z\in(\theta)\), then \(z=m\theta\bmod\theta^2\).
Set \(b=t(s_0)-2cm\). The function
\[
 \beta=a^3z-ma^2-ba=\frac{t-t(s_0)}{\theta}+\text{a regular function}
\]
has no pole on any branch of \(R\) over \(s_0\). The numerator
vanishes to at least the branch multiplicity, which is the order of
\(\theta\) there. This uses equality of the total intersection and
multiplicity, even when there are several branches.

On the projective normalization of \(R\), both \(\beta,\theta\) now
have no possible poles except over \(r_0\). There \(\theta\) has pole
order \(e\), and \(\beta\) has a simple pole since \(3e-n=-1\)
and the two other terms are regular. Thus \(\beta\) gives a degree-one
map to \(\mathbb P^1\), an isomorphism. Consequently \(\theta\)
is a polynomial in \(\beta\) of degree \(e\), say \(\psi(\beta)/C\)
with \(\psi\) monic and \(C\ne0\). The polynomial \(a\psi(\beta)-C\)
vanishes on the affine curve and has degree \(h=\deg H\). Irreducibility
gives equality up to a nonzero scalar. Absorb the scalar and the volume
normalization into \(g\) to obtain (1). If the top form of \(g\)
commutes with the leading cubic, its cube is proportional to a power
of that cubic by Euler's identity and vanishing Jacobian. The cubic is
squarefree, so subtracting a multiple of the corresponding power of
\(t\) lowers the degree. Repeating leaves degree \(h-1=d\), because
the top Jacobian is then nonzero. This also proves the normalization
assertion without a genus computation.

## From eleven boundary curves to the elliptic surface

**Lemma (eleven curves).** Suppose that a Keller pair \(P,Q\) admits
a compactification with (A1)–(A4) of II, Definition 3.6. Then it gives
(Cf1)–(Cf5) and the incidence and multiplicity assertion of (Cf6).

Here \(X\) contains the original source \(\mathbb A^2\). Use checks
on letters for curves before the contraction. The infinity fiber of
\(Q\) has the seven components and multiplicities of \(F_\infty\)
above, and three disjoint smooth rational curves \(\check S_i\) of
squares \(-1,-1,-2\) meet just the respective tips once.
The remaining boundary curve \(\check R\) meets only \(\check T\)
at the prescribed point of intersection \(n\), with multiplicity
sequence \(n,e,e,e,1,\ldots\). The polar orders of \(P\) at the
three sections are \(d,d,e\), with no pole along \(\check R\).
These are the hypotheses used here.

The fiber intersection one makes each \(\check S_i\) a section
and forces connected fibers by Stein factorization. Adjunction on
the seven components gives \(K_X F=0\). Thus a smooth general fiber
has genus one. The eleven boundary curves freely generate the Picard
group because the affine plane has trivial Picard group and only
constant units. Consequently \(K_X^2=-1\). The surface facts give a
vertical \((-1)\)-curve \(G\). It is away from the fiber at infinity,
and it meets the affine plane since the four other boundary curves
are horizontal (in particular \(F\check R=3n\)). Contract it over the base. The resulting rational
surface \(Y\) has \(K_Y^2=0\), hence \(K_Y\sim-F\) by the same
argument. Adjunction excludes any further vertical \((-1)\)-curve.
The formula \(K_X\sim-F+G\) gives
\[
 G\check S_i=-1-\check S_i^2,\qquad
 (G\check S_1,G\check S_2,G\check S_3)=(0,0,1).
\]
Thus the sections remain disjoint, the center \(s_0\) is on \(O\),
and the required polar bound on \(g=P\) follows on pushing down.

The divisor of \(dP\wedge dQ\) on \(X\) is supported on the boundary
by the Keller hypothesis. At a general point of each section \(Q\)
is a parameter along it, so normal differentiation gives orders
\(-h,-h,-(e+1)\), respectively. If the order on \(\check R\) is
\(j\), intersection with \(F\) gives \(3nj-2h-e-1=0\), hence \(j=1\).
Pushing this divisor down and using a form of divisor \(-F_\infty\)
gives the claimed quotient divisor. The point at infinity is unchanged.
For a unibranch point of multiplicity \(n\) with transverse parameter
of order \(n\), the order \(l\) of its tangent satisfies
\(\min(n,l-n)=e\) by the first blow-up, so \(l=h\).
Since \(\gcd(n,h)=1\) this gives the specified type, including \(e=1\).

Finally intersect the same canonical divisor with \(G\). The result
\(-1=\check R G-(e+1)\) gives \(\check R G=e\), the multiplicity
of its image at \(s_0\). The proper transform missed \(\check S_3\),
so this is the only intersection with \(O\). It also missed
\(\check S_1\) and its image still misses \(S_1\). This verifies
every input to the elliptic reduction.

## From the actual series data to eleven curves

**Lemma (boundary reduction).** An Orevkov map with the actual data
\(\mathfrak S(e)\) admits the model of the eleven-curve lemma.

We give details because the numerical relations among determinants
alone do not specify a map. The input here consists of the following
parts of [II, Definitions 2.10–2.11, 2.16 and 3.1](sources/adachi-2612.01005v1.pdf).
Indices of restrictions to curves refer to their normalizations.
Use \(M=3e+2,\ q=hM\). Our \(n=3e+1\) is II's \(d_2\), distinct
from the ramification index called \(n\) in (Sh1).

* The branch curve has one place at infinity and two characteristic
  pairs. Its four range chain determinants are \(3,4e,q,n\), in the
  order \(\gamma_R,\gamma_D,\gamma_Q,\gamma_2\). The field degree
  is \(9e\). There is one dicritical curve, of degree one over the
  branch curve and transverse ramification index two, with \(d_H=1\).
* Over \(L_1\) there is one divisor with transverse index one.
  The restriction indices are \(3\) repeated \(3e\) times at
  \(p_R\), \(e,4e,4e\) at \(p_D\), and \(M\) once with \(6e-2\)
  ones at \(p_Q\). Each list accounts for all \(9e\) sheets.
* Among the divisors over \(L_2\) there is one of transverse index
  one and restriction degree \(M\) with indices \(1,n\) over \(q_2\).
  We do not assume there are no other divisors over \(L_2\).

These are the meanings of the entries in (Sh1)–(Sh3), (Sh5)–(Sh6)
used to define the data. In particular no classification of which
Keller maps have those entries is being imported. We spell out the
needed reconstruction, comparing [I, §§4–5](sources/adachi-2612.00809v3.pdf)
and [II, Tables 4–6](sources/adachi-2612.01005v1.pdf).

### The affine part

Take the finite normalization of the resolved target in the source
field. The source embeds as an open set by
[Zariski's main theorem](https://stacks.math.columbia.edu/tag/02LQ)
since the Keller map is étale, quasi-finite and separated. Here the
integral closure inside the field equals that inside the source ring
over the affine target, by normality of the source. Away from the
boundary and the branch curve this is an étale cover. Indeed only the
dicritical divisor can add divisorial ramification over the affine
plane, and [purity](https://stacks.math.columbia.edu/tag/0BMB)
applies to the finite normal cover of a smooth surface.

Here is why \(d_H=1\) leaves no contracted tail over the affine target.
Resolve the two polynomial functions as a map from the projective
source plane to \((\mathbb P^1)^2\) by blowing up indeterminacies
([elimination on a regular surface](https://stacks.math.columbia.edu/tag/0C5H)).
One can take centers only where the map is undefined, since a blow-up
over a point where it is regular and all its descendants there can
be omitted. The boundary stays a tree of smooth rational curves
with simple crossings. Call a component polar if either function has
a pole. At the end these polar components form a connected subtree.
For each function separately, in its Stein factorization the finite
curve over the base is rational by restricting to a general source
line. There is only one point above infinity, since otherwise the
affine source would carry a nonconstant unit. Thus each polar support
is connected and both contain the original line at infinity.

At every stage the existing polar vertices are connected, since
subsequent edge subdivisions and leaf additions cannot connect two
separated polar parts through a persistent nonpolar vertex. A center
must lie on a polar component, since otherwise both functions are
regular there. A new nonpolar vertex therefore either starts a chain
at a smooth point of a polar component or extends a chain at its
only attachment to the polar subtree. Inserting a polar vertex at
such an attachment just moves the attachment. This proves by induction
that each nonpolar part is a chain attached at one end. That end is
dicritical since it takes an infinite value at the attachment and
finite values generically. The other curves map to points by properness.
There is just one such chain.

Over the affine target this resolution factors properly and
birationally through its finite normalization. The only possible
exceptional curves are in the tail beyond the dicritical end. Indeed
the original affine source is quasi-finite, and every contracted
complete curve lies in the boundary. Passing to the minimal resolution
contracts \((-1)\)-curves in that tail, preserving the linear chain
and the smooth end, by the point blow-up description. Indeed,
contract until there is no exceptional smooth rational curve of
square \(-1\). This gives the same surface over the affine target
as the minimal resolution used in the definition of the data. To see
uniqueness, take a common smooth resolution of two such models and
remove any common exceptional \((-1)\)-curves. If either projection
still has a last exceptional \((-1)\)-curve, its image under the
other projection is an exceptional curve of square at least \(-1\).
Negativity forces equality, so no center hit that curve and it is
still smooth rational, a contradiction. Here negativity follows by
the index theorem on a projective completion using the pullback of
an ample class on the finite normalization. The remaining exceptional
chain is \(H\) of (Sh1). Its curves have
squares at most \(-2\) by negativity and minimality. The determinants
of initial subchains start at \(1,b_1\) and satisfy
\(D_j=b_j D_{j-1}-D_{j-2}\), with \(b_j\ge2\) the negative squares.
They strictly increase, so \(d_H=1\) means the chain is empty.
There is no isolated exceptional fiber with no curve, by finiteness
of a proper quasi-finite morphism and normality. In particular the
normalization over the affine target is smooth and its added boundary
is just the smooth affine part of the dicritical curve. Indeed the
resolution was surjective, and a point off the original affine source
must come from this chain. Its image cannot meet the open source,
since the resolution is an isomorphism there (the source already
gives a section on that open set, closed by separatedness).

### Coordinates on the target

In affine target coordinates \(U,V\) adapted to the point at infinity,
with \(V\) of smaller pole order, take \(P=U\circ F,\ Q=V\circ F\)
for the Keller map \(F\). Put \(\xi=1/U,\ \eta=V/U\) at infinity.
In a lattice of orders use the oriented determinant \(\wedge\).
A blow-up at a crossing inserts the sum of neighboring vectors.
In a regular chain the neighbors of an inner vector \(v\) sum to
\(b v\), with self-intersection \(-b\). This follows by intersecting
the divisor of a character with the compact inner curve. The same
tridiagonal recurrence as above gives the determinant of the chain
as the wedge of its end vectors in lattice units.

For completeness let the orders of \(\xi,\eta\) be \(r,s\), with
\(0<s<r\), and \(l=\gcd(r,s)>1\). The first sequence of blow-ups
follows the primitive vector \(w=(r/l,s/l)\). Indeed in each chart
the two orders subtract as in the Euclidean algorithm until they are
equal, when the next blow-up gives a point off the crossings with
transverse order \(l\). These blow-ups are forced. Before equality
the branch is tangent to the only boundary axis present, passes
through a crossing, or is singular. The side containing the original
line ends against \(c=(-1,-1)\), the direction of \(U=0\). The other
side ends against \(b=(0,1)\), the direction of \(V=0\).
Thus the two determinants are \(c\wedge w=(r-s)/l\) and
\(w\wedge b=r/l\), the smaller first. This gives
\(w=(4e,4e-3)\). The last boundary ray toward \(b\) is \((1,1)\)
from the first blow-up. The pencil \(V\) is already a morphism
after this blow-up.

At the point \(p_Q\) on the first new distinguished curve \(L_1\),
choose a transverse parameter \(X\) for \(L_1\) and a parameter \(Y\)
along it. Their orders on the branch can be taken to be \(l,q'\)
with \(\gcd(l,q')=1\). To see this write
\(\xi=\tau^r,\ \eta=\tau^s B(\tau)\), \(B(0)\ne0\).
Take \(X=\xi^i\eta^j\) with \(ir+js=l\) and take
\(Y=\eta^{r/l}/\xi^{s/l}-B(0)^{r/l}\) initially. These are coordinates
by the unimodular determinant. Subtract powers of \(X\) from \(Y\)
to remove the terms before the first index \(q'\) of \(B\) not
divisible by \(l\). Its coefficient survives since every subtracted
power has positive order and \(r/l\ne0\) in characteristic zero.
The two characteristic pairs say precisely that this index is
coprime to \(l\). The same subtraction algorithm now gives \(L_2\)
at \((l,q')\), with transverse intersection one at a point \(p\)
off the crossings. The chain determinants from \((1,0)\) to this
ray and from it to \(b\) are \(q',l\). Thus \(l=n,\ q'=q\).
Near \(p_Q\), \(U X^{4e},V X^3\) are units by the first chart.
Consequently the pole orders of \(U,V\) on a ray \((i,j)\) are
\(i,i-j\) in the first fan and \(4ei,3i\) in the second.

### Lattices of the covers

Use the chains just described, one at a time, with a small piece
of each end divisor. Away from the chain crossings on \(L_1,L_2\)
and the point \(p\) the only possible local branch locus there
is a single smooth divisor. The transverse punctured disk has cyclic
coverings, extended by taking a root of its parameter. Thus the
restriction maps are unramified away from the listed points.

We recall the local argument behind I, Lemma 5.6. For a regular fan
between two rays, a neighborhood of the compact inner chain and the
two end crossings can be chosen with torus part of fundamental group
\(\mathbb Z^2\) in the original order coordinates. Indeed take small
bidisks at crossings and thin disk tubes over the intermediate annuli
on the compact components. On removing the axes the crossing charts
and the tubes are products of punctured disks or annuli. The overlaps
in order along the chain induce isomorphisms on the two circle
generators up to the integral monomial changes of basis. Van Kampen
gives the assertion. The tubes can be chosen this way because the
charts are the two blow-up charts at each subdivision, with monomial
transition functions. They avoid the branch curve in the target.
At \(p\) use the two axes \(L_2\) and the transverse branch curve
instead.

A connected cover there corresponds on the torus part to an index
\(I\) sublattice \(\Xi\). Its extension as a finite normal surface is
unique. In each cone it is obtained by using the same cone with lattice
\(\Xi\). Indeed the monomials with exponents in the dual lattice
nonnegative on that cone are integral over the original chart
(raise to the \(I\)-th power), and their ring is normal by saturation,
or by intersecting the two order valuation rings in the Laurent
polynomial ring. The finite normal extension also agrees on analytic
neighborhoods by uniqueness of normalization, as can be seen in the finite
fiber product. The graph over the complement is a component there.
Take the component dominating it in the reduced product. An
irreducible component remains connected on its smooth locus after
removing analytic divisors, so generically this is just the graph.
Both projections are finite birational and hence isomorphisms by
normality. The torus part is connected in a connected
normal cover since one removes only analytic divisors.

In particular a ray \(v\) has one lift in that component, of transverse
index \(a\) given by the first positive multiple \(av\in\Xi\).
The index along the end divisor at the crossing is \(I/a\), by the
index on the quotient lattice modulo the ray. In coordinates this
is a power map on the remaining circle. These statements also hold
at singular crossings by normalizing the curves. A regular subdivision
in \(\Xi\) resolves the charts. We can work with any common regular
refinement of the lifted fan and the desired fan, leaving specified
rays in place. In dimension two, a cone of determinant greater than
one can be split using a nonzero lattice point in its half-open
fundamental parallelogram, decreasing both determinants after taking
the primitive ray. A regular subdivision of a regular cone is obtained
by point blow-ups. In the basis of the cone, a nontrivial subdivision
must contain \((1,1)\), since two nonnegative primitive vectors strictly
straddling it have determinant greater than one unless they are the
basis itself. Induct on the two sides. Thus one can pass from the common
refinement to the desired regular fan by contractions of compact
\((-1)\)-curves.

Here is an explicit way to obtain this common refinement on a
projective surface, even if different points above a crossing need
different subdivisions. Use algebraic parameters \(x,y\) for the
two axes on the target there. The toric charts above come from
algebraic coordinates and point blow-ups. For an extra ray with
positive orders \(a,b\) of \(x,y\), use the rational map
\([x^b:y^a]\) pulled back near that particular point upstairs.
The ideal is supported just at the point locally, so its graph
modification glues to the identity elsewhere. Take all the maps
at that point together and normalize the graph closure. This is
projective, for instance by blowing up the product ideal and using
the Segre embedding, followed by finite normalization. In the toric
germ each chart adjoins one of \(x^b/y^a,y^a/x^b\) for each map,
then saturates the exponents. The order cone is therefore cut by
the corresponding half-planes, exactly the requested subdivision.
Indeed a lattice exponent in the generated rational cone has some
positive multiple in the monoid and is integral, while the order
valuations exclude every exponent outside. This also computes the
analytic germ, since the finite normal toric charts map finitely
and birationally to the corresponding graph charts. The regular
cones give smooth charts. The inner divisors are compact rational
curves, with the two coordinate parameters along each related
by inversion.

Over \(p_R,p_D,p_Q\) the transverse index on \(L_1\) is one, so
the listed restriction indices are the cover indices \(I\).
For the first two chains the outer end is unramified, so the lattice
contains \(c\) or \(b\), respectively. An ambient primitive vector in a
sublattice of index \(I\) determines the sublattice by requiring
wedge with it divisible by \(I\).

At \(p\) the only ramification over the branch curve comes from the
one dicritical divisor, of transverse index two and degree one.
It has just one point above \(p\) on its normalization, by degree
one and smoothness of the target branch there. The corresponding
local cover therefore has degree two. Over a divisor above \(L_2\)
of transverse index one, the restriction ramification at \(p\)
can only be one simple ramification in total. Indeed all other
components of the local cover containing such a germ have both
primitive axes in their lattices.

On the marked degree-\(M\) divisor over \(L_2\), the total ramification
over \(q_2\) is \(n-1=M-2\). At the other chain end \(q_Q\) it is
at most \(M-1\). Together with \(p\) this gives at most \(2M-2\).
Riemann–Hurwitz forces equality, genus zero, a unique point above
\(q_Q\), and the simple ramification at \(p\). The lattice at \(p\)
is therefore generated by \((1,0),(0,2)\), so the surface is smooth
there and the dicritical curve meets this divisor transversely.
The connector over \(q_Q\) has index \(M\), hence is exactly the
one of index \(M\) over \(p_Q\). Its lattice contains \((1,0)\)
and has \(j\equiv0\bmod M\). Each remaining connector has degree
one, whence every other divisor above \(L_2\) has transverse index
one. Its restriction can ramify only over \(q_2\), so has degree
one by Riemann–Hurwitz. Each such sheet is a copy of the second
modification along its entire exceptional tree. Every crossing on
that sheet has index one, the open components map isomorphically
and the transverse disks have degree one. The local inverses thus
agree along the curves, including their normal bundles, and the
blow-ups can be reversed down to the point on the lift of \(L_1\). The lift of \(L_1\) itself has
genus zero since its three ramification totals \(6e,9e-3,3e+1\)
sum to \(18e-2\).

### The retained chains

Write \(W=(n,q),\ a_0=(1,4e+2)\),
\(u_j=j a_0+b\), \(a'=(1,M),\ b'=(0,M)\), and
\(w'_k=(3k+1)a'+kb'\), so \(w'_e=W\).
The following list gives the interiors after contraction. End vectors
are in the target coordinates, with each vector taken primitive in
the indicated lattice.

| Ends | Lattice condition | Interior in order |
|---|---|---|
| \(c,w\) | \(i=j\bmod 3\) | empty |
| \(w,b\) | \(e\mid i\) | \((3e,3e-2),(2e,2e-1),(e,e)\) |
| \(w,b\), twice | \(4e\mid i\) | \((4e,4e-2),(4e,4e-1),(4e,4e)\) |
| \((1,0),W\) | \(M\mid j\) | \(w'_0,\ldots,w'_{e-1}\) |
| \(W,b\) | \(n\mid i\) | empty |
| \(W,b\) | unrestricted | \(u_3,u_2,u_1\) |

Indeed consecutive wedges in the rows are \(3,e,4e,M,n,1\),
respectively. The last two lattices follow from the indices at
\(q_2\) and the unramified outer ray \(b\). Each deleted inner ray lies in
the polar locus of \(Q\). In the first row \(i-j\) is positive in
the interior. In the next two rows we keep the lifted diagonal and
the cone from there to \(b\) is already regular without subdivision,
so only \(i>j\) is deleted. In fact the original cone at
the outer end lifts to the cone from the lifted diagonal to \(b\),
and we take no extra rays there. In the second modification \(3i>0\)
for interior rays. The same holds for the degree-one copies just
removed. Thus \(Q\) remains a morphism throughout.

Denote the two distinguished lifts by \(L'_1,L'_2\). From \(L'_1\)
the three retained first-fan chains give \(B_i,A_i,S_i\), with
\(S_3\) from the index-\(e\) row. The neighbor sums are twice the
middle vector except at the two index-\(4e\) tips where they are
once that vector. These give exactly the arm and section squares
of the eleven-curve model. The pole orders of \(Q\) are \(2,1,0\)
on each chain and those of \(P\) at the tips are \(4e,4e,e\).
The connector curves \(C_k\) have squares \(-5\) for \(k=0\) and
\(-2\) otherwise, since \((1,0)+w'_1=5w'_0\) and the \(w'_k\)
form an arithmetic progression. The curves \(T_j\) on \(u_j\)
have squares \(-(e+1),-2,-2\) in order, since
\(W+u_2=(e+1)u_3,\ u_3+u_1=2u_2,\ u_2+b=2u_1\).
The pole orders of \(Q\) are \(3,3n,3(3k+1),3j\) on
\(L'_1,L'_2,C_k,T_j\) respectively. Intersection with the polar
fiber gives
\[
 3(L'_1)^2+6+3=0,\qquad 3n(L'_2)^2+3(3e-2)+9=0.
\]
There are no other boundary curves. Over smooth open boundary
strata the transverse disk description adds none, all special points
have been covered, and the affine part contributes just the
dicritical curve \(D'\), along which \(P\) has no pole.

Contract \(L'_2,C_{e-1},\ldots,C_1\) in order, with only \(L'_2\)
in this list when \(e=1\). The next connector curve toward \(C_0\)
and \(T_3\) each meet the curve being contracted once. The image of
\(D'\) does too, starting from the transverse point over \(p\).
Thus the next square rises by one and the intersection of \(T_3\)
with \(D'\) rises by one at every step. This uses the blow-down
formula adding \((U E)(V E)\) to \(UV\) when contracting \(E\).
At the end \(T_3^2=-1,\ T_3 D'=e,\ C_0^2=-4,\ C_0 D'=C_0 T_3=1\).
Now contract \(T_3,T_2,T_1\). Each has become a smooth \((-1)\)-curve,
meets \(C_0\) once, and meets \(D'\) with intersection \(e\), passed
to the next tip by the same formula. Each raises \(C_0^2\) by one
and \(C_0 D'\) by \(e\). Hence \(C_0^2=-1,\ C_0 D'=n\).

Contracting \(C_0\) raises \((L'_1)^2\) to \(-2\) and gives the
required central component. The image of \(D'\) meets it with
intersection \(n\) away from the arms. It is unibranch there since
the whole contracted locus originally met \(D'\) in one transverse
point. Reading the intersections with the successive exceptional
curves in reverse gives the multiplicities \(n,e,e,e,1,\ldots\).
All contractions were in the polar fiber and preserved the original
source plane. This proves (A1)–(A4), and finishes the series reduction.
