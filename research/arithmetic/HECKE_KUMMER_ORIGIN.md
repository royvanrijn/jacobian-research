# The two origin branches with unit operations

Work on the smooth 431 Kummer model, in the
[shifted coordinates](HECKE_KUMMER_DENSITY.md#the-regions-on-a-split-or-nonsplit-reduction).
Take sufficiently large good primes \(p\). On the branch with second
point at the origin write \(a=X_1\). The graph \(G_*\) identifies it
with the branch of the opposite orientation by \(q=f/a\). Remove the
rational common roots \(a=b_i\) and retain \(0,\infty\). Write \(L_p\)
for this punctured projective line. Every value gives two elliptic
orders, on \(E\) at \(a\) and on \(A\) at \(f/a\), using in each
case the unique unit row admitting the point, up to sign. Give an
origin order one. For finite nonzero \(a\) use the additional order
of
\[
                        z=a^3/f\quad\text{in }\mathbb F_p^*.
\]

Use these moves on \(L_p\).

* Apply either elliptic unit law, changing orientation by the graph
  as necessary. Use odd scalars invertible on both orders of that
  factor and at the characteristic.
* For \(i>0\), \(n=1+12i\) prime to \(p(p-1)\), use
  \[
                 a\longmapsto a z^{4i},\qquad z\longmapsto z^n .
  \]
  Use this only between finite nonzero members of \(L_p\). This is
  the [gluing cubic operation (9)](HECKE_KUMMER_DENSITY.md#changing-the-class-by-a-conic-and-a-line).
  Its inverse on a given edge is realized by \(i'>0\) with
  \(i+n i'\equiv0\bmod p-1\), choosing \(1+12i'\) prime to \(p\).

These moves biject whole residue disks. The second move is a partial
bijection. In particular no regularity of that map at a deleted point
is required. Call the resulting connected components orbits. Replacing
\(i\) by any positive integer in its class modulo \(p-1\) leaves the
reduction move unchanged. The new \(n\) can be required to avoid any
additional finite set of primes by CRT, since it is already prime to
\(12(p-1)\). The same flexibility holds for elliptic units by lifting
their residues modulo the group exponents. The lifts still have to be
units at \(p\).

**Proposition (Unit operations on an origin branch).**
Fix
\(\epsilon>0\). For all sufficiently large \(p\) there is a single
orbit containing every value for which at least one of the three
orders is \(\ge p^\epsilon\). In particular if on every value of
\(L_p\) at least one of the two elliptic orders is \(\ge p^\epsilon\),
one axis disk above the origins supplies both punctured branches in
full, with preimages at the two exceptional Brauer places and any
finite list of other places already having their full local factors.

The proof uses the toric order in both directions. An elliptic
cyclic subgroup of size close to the maximal order in a short orbit
cannot fit into the few possible groups of roots of unity. Conversely
a long multiplicative orbit can use **either** elliptic twist, so it
can seek out the smaller of the two first invariant factors.

## A mixed subgroup estimate

Let \(C\) be an elliptic curve over \(\overline{\mathbb F}_p\) and
\(w:C\to\mathbb P^1\) a nonconstant rational function of bounded
degree. For an elliptic subgroup \(K\) of size \(h_1\) and an integer
\(h_2\ge1\) with \(p\nmid h_1h_2\), \(h_1h_2\le p^{7/5}\), we have
\[
 \#\{P\in K:w(P)^{h_2}=1\}\ll (h_1h_2)^{1/3}.                    \tag{1}
\]
Here and below constants may depend on the fixed maps. We give
the details adapting the
[elliptic subgroup estimate](HECKE_KUMMER_BOUNDARY.md#a-subgroup-intersection-bound-on-the-correspondence).

Put \(H_0=(h_1h_2)^{1/3}\). We may suppose \(H_0\) large and
\(\min h_i\ge H_0\), by projection. Take \(D_1=C/K\) and
\(D_2=\mathbb P^1\). On \(V=C\times D_1\times D_2\) take the graph
of \(g=(g_1,g_2)\) with \(g_1\) the quotient isogeny and
\(g_2=w^{h_2}\). For the three point pullbacks \(P_0,P_1,P_2\)
use
\[
 M=dP_0+b_1P_1+b_2P_2,\qquad
 d=\lfloor H_0/8\rfloor,\quad
 b_1=\lfloor h_2/H_0\rfloor,\quad b_2=\lfloor h_1/H_0\rfloor .
\]
Choose \(P_1\) away from the elliptic origin, \(P_2\) at infinity.
In particular \(h_i b_i\le H_0^2\) and \(b_1b_2\ge H_0/4\).

Take a nowhere zero invariant vector field \(\partial\) on \(C\).
Over \(w\ne0,\infty\) use the change of variables
\[
     \Phi(t,v,u)=(t,v+g_1(t),u g_2(t)).
\]
The pushforward of \((\partial,0,0)\) is tangent to the graph. Its
last component is \(h_2(\partial w/w)u\,\partial/\partial u\), with
\(u\,\partial/\partial u\) regular on the whole projective line.
The middle component is invariant. Thus poles are bounded by the
pullback of a divisor \(J\) of bounded degree supported at zeros and
poles of \(w\).

No nonzero section of \(M\) vanishes identically on the graph. Indeed
suppose a component \(Z\) of the zero divisor contains the graph. In
the nontangent case differentiation modulo the equation of \(Z\)
gives the same contradiction as in the elliptic proof,
\[
 h_1\le Z\cdot(Z+J)\cdot P_1
      \le M\cdot(M+J)\cdot P_1=(2d+\deg J)b_2<h_1 .
\]
Here the graph lies in the derivative divisor, and the second
inequality follows by writing the zero divisor as \(eZ+W\) with
\(W\) effective and without \(Z\), then using nefness of \(M,J,P_1\).

In the tangent case take the closure \(Z_0\) of \(\Phi^{-1}Z\) from
the open above. It is integral and dominates \(C\). If it dominates
\(D_1\times D_2\), its geometric generic fibre is a nonempty divisor
away from the omitted base points, since the special fibres there
have dimension at most one. Every multiplicity is divisible by \(p\)
by invariance under \(\partial\), differentiating with the other
coordinates held fixed. But its degree is at most
\[
               d+h_1 b_1+(\deg w)h_2 b_2=O(H_0^2)<p
\]
for large \(p\), by restricting the original section to the moving
section \((t,v+g_1(t),u g_2(t))\) for generic constants \(v,u\).

Otherwise \(Z_0=C\times W_0\) for a curve \(W_0\) in
\(D_1\times D_2\). It contains \((0,1)\) on that factor, hence is
neither toric boundary curve. For a generic constant section of
\(V\) the intersection with \(Z\) over the open is the intersection
of \(W_0\) with
\[
                      (v-g_1(t),u/g_2(t)).
\]
No points are lost at the omitted base values, since \(W_0\)
meets the toric boundary in a finite set and \(v\) is generic.
Divisor classes on an elliptic curve times a projective line are
numerically combinations of the two point pullbacks, and these
coefficients for \(W_0\) are nonnegative, at least one positive.
Thus this intersection has degree at least \(\min(h_1,h_2)>d\),
contradicting the degree of the original section.

Finally impose vanishing of the first \(\lfloor cH_0\rfloor\)
derivatives, starting with derivative zero, along
\(C\times\{(0,1)\}\) in the lifted field. Represent sections by
functions with poles bounded by \(M\). Base pole degrees after \(j\)
derivatives are \(O(d+j)\), and vertical derivatives introduce no
new pole locations. Hence the number of linear conditions is
\(O(cH_0^2)\), below the dimension \(\gg H_0^2\) for fixed small
\(c>0\). Restriction to the graph is nonzero and has pole degree
\(O(H_0^2)\). At the desired points off the fixed exceptional set
it vanishes to order at least \(\lfloor cH_0\rfloor<p\), since the
field restricts to \(\partial\). This proves (1).

## Counts between the two kinds of orders

On either elliptic description let \(B\) denote one of the two
unit twists over \(\mathbb F_p\), and \(v\) its shifted abscissa,
so \(v=a\) or \(v=f/a\). For \(K\le B(\mathbb F_p)\) of index \(b\)
and a coset \(cU\) of a subgroup of index \(d\) in
\(\mathbb F_p^*\), the count of points is
\[
   \#\{P\in K:v(P)\in cU\}=\frac{p+1}{bd}+O(\sqrt p).           \tag{2}
\]
For clarity, quotient the Lang cover by \(K\), as in the
[cyclic subgroup count](HECKE_KUMMER_INFINITE.md#counting-in-cyclic-subgroups).
This is a geometrically connected étale cover of \(B\) of degree
\(b\), since Frobenius minus identity is a separable isogeny.
This applies even for index \(p\). On it adjoin a \(d\)-th root of
\(v/c\). The abscissa has two simple geometric zeros since the
constant cubic coefficient is nonzero. At every point over either
zero the extension is totally ramified, so the composite is
geometrically connected of degree \(bd\). Ramification is tame and
supported above the bounded zero and pole set. Riemann–Hurwitz
gives genus \(O(bd)\). Off that set the rational fibre has \(bd\)
points exactly for the tested conditions and zero otherwise.
Hasse–Weil followed by division proves (2). The coset condition
can equivalently be given on \(a\) in either description.

A cyclic subgroup of order \(k\) can be restricted to generators
by inclusion-exclusion in (2), replacing \(1/b\) by
\(\varphi(k)/\#B(\mathbb F_p)\) and multiplying the error by
\(2^{\omega(k)}\). On the toric side fix a value \(a_0\) with
\(z_0=a_0^3/f\) of order \(t\). The accessible values
\(a_0 z_0^{4i}\) are indexed injectively by \(i\) modulo
\(t'=t/\gcd(t,4)\), subject just to \(1+12i\) prime to \(t\).
Indeed CRT removes any other prime obstruction. At each prime
\(r\ge5\) dividing \(t\) one residue of \(i\bmod r\) is excluded.
Thus this set, before at most three deleted roots, has size
\[
            t'\prod_{r\mid t,\ r\ge5}(1-1/r)=t^{1-o(1)}
\]
as \(t\) grows. Inclusion-exclusion expresses its indicator as at
most \(2^{\omega(t)}\) signed multiplicative coset indicators.
Consequently in (2) we may replace \(1/d\) by the fraction of
this set in \(\mathbb F_p^*\) with the corresponding error factor.
All estimates count elliptic points before division by signs,
costing at most a factor two when passing to abscissae.

## From intermediate orders to one orbit

Let \(H\) be the largest order in an orbit with \(H\ge p^\epsilon\).
All possible orders are divisors of the four elliptic orders and
\(p-1\), hence number \(p^{o(1)}=H^{o(1)}\). Suppose
\(H\le p^{0.51}\). If the maximum is toric, vary its values as
above. The outputs in the \(E\) description of order \(j<H^{0.85}\)
on a fixed twist are in a subgroup of size at most \(j^2\). By
(1) with \(w=z\), at most
\[
                  O((Hj^2)^{1/3})=O(H^{0.9})
\]
are possible per test, since \(H^{2.7}\le p^{1.377}\).
Thus some elliptic order \(k\ge H^{0.85}\) occurs. This holds
also if the maximum is itself elliptic.

Vary that elliptic coordinate through all generators, inside the
orbit. Except at \(0,\infty\) the order of \(z\) is some
\(j\le H\). On either elliptic curve \(z\) is a nonconstant
function of bounded degree. Now (1) with the input cyclic group
and \(h_2=j\) costs \(O(H^{2/3})\) per test, contradicting
\(\varphi(k)/2\ge H^{0.85-o(1)}\). The subgroup sizes in both
uses are prime to \(p\), as each tested elliptic order is below
\(p\). This proves \(H>p^{0.51}\).

If an elliptic order \(k>p^{0.51}\) occurs, vary the generators
again. Testing \(z^j=1\) costs at most
\(O(k j/p+\sqrt p)\) by (2) without imposing generation on the
input, since \(a^{3j}=f^j\) cuts out a coset of size at most
\(3j\), or the empty set. Summing over \(j\mid p-1\) up to
\(p^{0.95}\) costs \(o(\varphi(k))\). Thus in either case the
orbit contains toric order \(t>p^{0.51}\).

Choose once and for all a twist of \(E\) whose smaller invariant
factor \(m\) is \(O(p^{1/4})\). This follows from
\(m_+m_-\ll\sqrt p\) in the
[Frobenius calculation (V)](HECKE_KUMMER_LARGE_ORDERS.md#the-reduction-for-large-orders),
using just divisibility and the Hasse bound. Count the accessible
toric values on this twist by (2) with \(K\) the whole group.
There are \(t^{1-o(1)}\) points. Those of elliptic order
\(j\le p^{0.70}\) cost \(O(tjm/p+\sqrt p)\) per divisor by
testing the full kernel of \(j\) and the enclosing single toric
coset. The sum is negligible. Hence we obtain elliptic order
\(>p^{0.70}\), and by the preceding generator argument toric
order \(>p^{0.95}\).

Fix a cyclic subgroup of maximal order on the chosen twist,
of size \(\gg p^{3/4}\). By (2) with both inclusion-exclusions
every such last toric orbit meets its generators. The main term
is \(\gg p^{0.70-o(1)}\), the error \(p^{1/2+o(1)}\). All those
generators are joined by elliptic units. This proves uniqueness of
the orbit.

## Preimages at the other places

When the order hypothesis holds pointwise, start from the available
axis at \(a=\infty\). A finite path gives each required disk. At the
other places keep the product of the
[two complete Brauer diagonals](HECKE_KUMMER_FOUR.md) and any
earlier full factors. Graph isomorphisms preserve this product, by
continuity and rational density at the exceptional pair in both
directions. Elliptic scalars can be chosen units on all the relevant
finite quotients and at the residue characteristics, with inverse
approximated by integers, as in the
[simultaneous disk argument](HECKE_KUMMER_DENSITY.md#from-exceptional-place-approximation-to-whole-main-disks).

For the gluing map choose dense passive targets on smooth gluing
fibres first. Require \(1+12i\) to be a unit on the finite quotients
of their local Jacobians by open pro-\(\ell\) subgroups at each
passive prime \(\ell\), and at those primes. This is possible by the
freedom above. The map on the cubic fibre is
\(R\mapsto R+4i[3R-L_x]\). Taking \(j\) with \(i+(1+12i)j\)
tending to zero modulo the finite orders times increasing powers
of the respective characteristics gives its inverse by limits.
At the exceptional pair the same approximating rational maps
preserve the union of the two diagonals on these fibres by rational
density and continuity. This gives the required preimages. For a
finite path take such preimages one move at a time, retaining the
whole passive product by closedness after each move. This proves
the proposition. No assertion about a small orbit below the stated
threshold is needed for it. \(\square\)

## Elliptic preimages away from a fixed modulus

**Proposition (Origin branches with a fixed set of earlier places).**
Fix a positive integer \(M\), enlarging it by 2 if necessary.
For every sufficiently large \(p\) depending on \(M\), suppose all
ordinary disks and the axis disks over the pair of origins are
available. Allow the unit operations above and also **forward**
elliptic multiplications by integers prime to \(pM\), between disks
where these are bijections. Then every disk on the two punctured
origin branches is available. If all axes are available this includes
the removed roots and gives both entire branches.

Availability here can mean simultaneous availability in the closure
of rational chart points against the full earlier product in
[Preimages at the other places](#preimages-at-the-other-places).
In that case take \(M\) divisible by the earlier finite characteristics
and by the prime divisors of the finite elliptic quotients on every
local twist at those places, including the two exceptional places.
The extra multiplications then admit preimages throughout that product.
The conclusion uses only **unit** exponents for the gluing map.
The argument supplies no bound uniform in \(M\).

The point is that we need few possible *elliptic* orders. Even if
the exponent \(p-1\) has too many small divisors, three low-degree
power maps on the branch let us test three elliptic orders at once.

### Three maps from a curve

We record the auxiliary estimate over \(k=\overline{\mathbb F}_p\)
in the range \(H\to\infty,\ H=p^{o(1)}\). Let \(C\) be a smooth
projective connected curve of genus at most \(H^{o(1)}\)
with three nonconstant maps \(f_i:C\to E\) of degrees
\(\le H^{o(1)}\). Suppose there are automorphisms of \(C\) inducing
each separate sign change on the triple of maps. For integers
\(H^{0.99}\le j_i\le H\), we have
\[
      \#\{s\in C(k):[j_i]f_i(s)=0\ (1\le i\le3)\}
                         \ll H^{1.28+o(1)} .                     \tag{3}
\]

Here are the changes to the
[graph nonvanishing proof](HECKE_KUMMER_SMALL_ORDERS.md#a-graph-nonvanishing-estimate)
including the dependence on the varying base. Use \(A_0=E^3\)
and a product polarization \(Q\), the sum of three pullbacks of
\(6[0]\). Choose an effective divisor \(D\) on \(C\) of degree
\(O(1+g_C)\) at least \(4g_C+10\) containing the pole divisor of a
nonzero rational field \(\partial\) having only \(O(1+g_C)\)
zeros and poles counted with multiplicity. For positive genus take
the dual of a regular differential, and on the line use the affine
coordinate field. Put
\[
 b=\lfloor H^{0.36}\rfloor,\quad d=b^3,\quad
 V=C\times A_0,\quad L=dD+bQ,\quad g=([j_i]f_i)_i .
\]
Write \(\Gamma\) for the graph of \(g\) and
\(\Phi(s,y)=(s,y+g(s))\). The field \(v=\Phi_*(\partial,0)\)
is tangent to \(\Gamma\), with poles bounded by \(D\).
Indeed the coefficients of its invariant vertical fields are
\(j_i\) times pullbacks of regular invariant differentials evaluated
on \(\partial\).

Suppose a nonzero section of \(L\) vanishes along \(\Gamma\).
Use the induction of
[Cutting the limiting tangent planes](HECKE_KUMMER_SMALL_ORDERS.md#cutting-the-limiting-tangent-planes)
with this single field. It gives an integral \(Z\supset\Gamma\)
generically tangent to \(v\), of codimension \(1\le c\le3\), a
component of a flat limit of complete intersections in bounded
multiples of \(L\). For \(e=4-c\) the resulting bounds are
\[
        Z\cdot Q^e\ll (\deg D)d b^{c-1},\qquad
        Z\cdot D Q^{e-1}\ll(\deg D)b^c.                           \tag{4}
\]
They follow by expanding \(L^c\) and retaining the indicated
component against nef products.

For precision about that induction, start by perturbing the
asserted section and selecting a component through the generic point
of \(\Gamma\). At each step over the generic point of \(C\) the
complete intersection has dimension \(3-c\), and its Gauss graph
in the fixed fibre embedding has degree \(O(b^3)\) since the equations
have classes \(O(b)Q\) there and so does the conormal determinant
dual giving the Plücker coordinates. This is \(o(p)\), independent
of the curve genus. The two limiting-plane assertions in the linked
proof apply with the same bound. In detail the degree bounds both
the generic degree over \(Z\) of a dominating special Gauss component
and the degree needed to choose a plane over the graph point, by
linear sections on the generic-base fibre. Slicing by \(3-c\)
hyperplanes through either chosen point after residue extension
gives a lifting branch of degree \(O(b^3)\). Thus the extensions in
the two steps are separable and the parameter extension is tame.
Coefficientwise differentiation of the lifted coordinates gives
the tangent plane of \(Z\) generically and a plane containing
\(T\Gamma\) over the graph point, as there.

If \(v\) is not generically tangent, the resulting Plücker test
using \(v\) is nonzero generically and zero at that plane over
the graph. Use \(D+Q\) as ample twist for fields. It clears the
poles and generates the twisted tangent bundle globally, since
\(\deg(TC(D))>2g_C\) and the vertical bundle is trivial.
For intersection classes \(k_j L\) one may take
\(k_{c+1}=\sum_{j\le c}k_j+5\). The extra class
\(5L-c(D+Q)\) is very ample. The Koszul restriction in the
linked proof needs only vanishing of higher cohomology of positive
multiples of \(L\), which follows by the degrees on the curve and
elliptic factors and Künneth. Thus the perturbation of the Plücker
test by a general test of smaller positive parameter valuation
applies unchanged. In particular its graph construction with
\(u=t/\beta^n\), for the ratio \(\beta\) of the two tests, is
local on the degenerating family and uses no bound on the genus
or the parameter change. This ensures a new special component
through \(\Gamma\) even if some other component is annihilated
by the test. At \(c=3\) the selected component equals \(\Gamma\).
These are the uniformity and dimension requirements of the induction.

Now \(\Phi^{-1}Z\) is tangent to the horizontal field. If its
projection to \(A_0\) is generically finite onto its image, that
degree is divisible by \(p\), since the differential has a
nonzero kernel. The degree against \(Q^e\) is therefore a positive
multiple of \(p\). Yet pulling back by subtraction, the test
polarization is bounded in nef order by \(2Q+2g^*Q\) by the
parallelogram identity. We have \(\deg g^*Q\le H^{2+o(1)}\).
By (4) and the vanishing of squares of base classes, the degree
in question is at most \(H^{2+o(1)}b^3=o(p)\).

It follows that \(\Phi^{-1}Z=C\times W\) for an integral
\(W\subset A_0\). By independent signs the numerical class
\(g_*[C]\) is the sum of the three coordinate axes weighted by
\(j_i^2\deg f_i\). Indeed in Künneth cohomology the mixed terms
involving degree one on an elliptic factor change sign on that
factor and vanish. Apply addition to the product with \(W\).
Each axis contributes nonnegatively to \(Z\cdot Q^e\), and at
least one contributes positively, since some axis direction at
a smooth point of \(W\) is transverse to its tangent space in
the sense of lying outside it. Addition from that axis times \(W\)
is then generically finite onto its image. This gives
\(Z\cdot Q^e\ge H^{1.98}\), contrary to (4), whose upper bound
is \(H^{1.80+o(1)}\). This proves nonvanishing on \(\Gamma\).

Finally impose the first \(\lfloor\kappa d\rfloor\) vanishing
conditions, starting at order zero, in the field \(v\) along
\(C\times\{0\}\). Represent \(Q\) off zero by linear equivalence.
As in (1), the allowed pole degree on the base in derivative
order \(j\) is \(O((d+j)\deg D)\), because vertical differentiation
adds no vertical pole locations and each base derivative raises
pole orders only at the existing poles and poles of the field.
Thus the cost is \(O(\kappa d^2\deg D)\), less than the dimension
\(\gg d b^3\deg D\) for small fixed \(\kappa\). Restriction to
\(\Gamma\) gives a nonzero section of degree
\(d\deg D+b\deg g^*Q\le H^{2.36+o(1)}\). At the desired points
away from the base divisor and the exceptional points of the
field it vanishes to order at least \(\lfloor\kappa d\rfloor<p\).
Dividing by this and adding \(H^{o(1)}\) exceptions proves (3).

### Excluding small sets on the branch

Suppose \(U\subset L_p\) is nonempty and closed under the unit
moves. Let \(H\) be its maximum order across all three descriptions.
We show that no sequence can satisfy
\[
  p,H\longrightarrow\infty,\qquad H=p^{o(1)},\qquad
  \#\{\text{elliptic orders occurring in }U\}=H^{o(1)} .         \tag{5}
\]
There is no assumption on the number of toric orders.

First \(U\) has an elliptic order \(k=H^{1-o(1)}\). If its maximum
is toric, vary that input by the toric unit law. For every fixed
\(\eta>0\), output \(E\)-orders \(j\le H^{1-\eta}\) account for
at most \(H^{1-2\eta/3+o(1)}\) values by (1) with \(h_2=H\) and
the full \(j\)-kernel, summed using (5). This is negligible among
the \(H^{1-o(1)}\) inputs. Letting \(\eta\) decrease gives the claim.

Vary an elliptic input of order \(k\) through all generators,
and use the other elliptic description as output. The two
square roots are independent, with three shared roots and
respective fourth branches \(0,\infty\), as in the
[boundary correspondence](HECKE_KUMMER_BOUNDARY.md#two-actions-on-one-boundary-line).
By the
[elliptic subgroup estimate](HECKE_KUMMER_BOUNDARY.md#a-subgroup-intersection-bound-on-the-correspondence)
on its normalization, the number with order \(j\) in one output
group is \(O((k j^2)^{1/3})\). Restricting to one cyclic output
subgroup improves this to \(O((k j)^{1/3})\). Thus again all but
a negligible fraction have order \(H^{1-o(1)}\), taking the
thresholds tending to one sufficiently slowly. They use at least
\(H^{1/3-o(1)}\) distinct cyclic output subgroups. The generator
abscissae of these subgroups are disjoint, since a nonbranch
abscissa determines the twist and the group generated. Their
union \(U_*\subset U\) therefore satisfies
\[
                       |U_*|\ge H^{4/3-o(1)}.                  \tag{6}
\]
All generator sets now use the same elliptic description, though
their twists may differ.

Let \(\mathcal N\) consist of \(n=r^2\) for primes
\(\log H<r<10\log H\), \(r\ge5\). For each such \(n\) put
\[
           a_n=a^n/f^{(n-1)/3}=a z^{(n-1)/3}.
\]
For \(a\in U_*\) finite nonzero, at least three of these \(r\)
do not divide \(\operatorname{ord}(z)\le H\). Indeed the sum
of their logarithms before exclusion is \((9+o(1))\log H\) by
the prime number theorem. For each such choice the power is a
permitted move whenever \(a_n\) is not a removed root. To see
this take \(i\equiv(n-1)/12\bmod\operatorname{ord}(z)\) and
make \(1+12i\) prime to \(p(p-1)\) by CRT. The actual exponent
may differ from \(n\), but gives exactly the desired value at
this input. Discard \(0,\infty\) and all inputs for which some
\(a_n\) is a removed root. These cost only \(H^{o(1)}\) values.

For each \(n\in\mathcal N\) compare the generator description
of \(U_*\) with the \(E\)-point at \(a_n\). Its cubic squareclass
has \(3n\) simple nonzero zeros, so is independent of the input
squareclass, whose odd support has size four. The normalization
of the two-root cover has genus and map degrees \(O(n+1)\), by
Riemann–Hurwitz and the abscissa maps. Its independent sign
involutions allow the same elliptic subgroup estimate. On each
generator set of order \(k'=H^{1-o(1)}\) the count for a given
output order \(j\) is
\[
                   O\big((k' j^2)^{1/3}H^{o(1)}\big).
\]
Here the polynomial dependence on genus and degrees is justified
in the [uniform estimate for powers](HECKE_KUMMER_ORDERS.md#the-endpoint-near-the-square-root).
In that proof the cube root of the product of subgroup sizes is
at most \(H\), so its square times any fixed polynomial in these
degrees is \(o(p)\). All subgroup sizes are prime to \(p\).

Count only permitted moves. The possible output orders are then
the elliptic orders in (5). For \(j<H^{0.99}\) the last display
saves a fixed power of \(H\) relative to the generator set, even
after summing over orders, twists and \(n\in\mathcal N\).
Thus for all but \(o(|U_*|)\) inputs one can choose three
distinct \(n_i\) giving orders \(H^{0.99}\le j_i\le H\). There
are only \(H^{o(1)}\) possibilities for these six integers.

For fixed such choices take the normalization of the cover of
the \(a\)-line adjoining the three square roots of the \(E\)
cubic at \(a_{n_i}\). For distinct \(n_i,n_j\) their zero sets
meet in at most nine points, since for each ordered pair of roots
the two power equations have at most one common nonzero solution
by coprimality. Each squareclass therefore has a private odd
place. The cover is connected geometrically with independent
signs, and its genus and all three projection degrees are
\(H^{o(1)}\). Over the geometric field twists disappear. Each
counted input lifts to a point where the three elliptic maps
are killed by the indicated \(j_i\). Applying (3) and summing
gives \(O(H^{1.28+o(1)})\) inputs, contradicting (6). This
proves the exclusion (5).

### Starting from the ordinary disks and the axes

Let \(\mathcal O\) be the unit orbit containing every order
\(>p^{0.51}\), which exists by the generator subgroup of size
\(\gg p^{3/4}\) above. Every sequence of nonempty unions of unit
orbits disjoint from \(\mathcal O\) has maximum order
\(H=p^{o(1)}\), by the first proposition applied for each fixed
\(\epsilon\). Also \(H\to\infty\), by the
[origin torsion test](HECKE_KUMMER_DENSITY.md#excluding-small-components).
Only the characteristic-zero exclusion there is used. For bounded
orders there are just finitely many geometric pairs of torsion
points, with nonzero homogeneous determinant for \(q=f/a\) away
from the removed roots. Good reduction of those fixed torsion
schemes and exclusion of finitely many primes suffice, including
at \(0,\infty\).

If some elliptic group on one row has a prime divisor
\(r\nmid pM\), take a point of order \(r\) on this factor.
Since \(M\) is even this is an ordinary reduction. Pair it with
an arbitrary ordinary point on the other factor on that row.
Multiplication by \(r\) on the first chosen factor gives the
origin there and supplies the corresponding whole branch disk.
Indeed the other point is not two-torsion, so the simultaneous
sign quotient is étale there and the elliptic derivative is a
unit. This supplies every ordinary survivor on that row. In
particular some supplied value has order \(>p^{0.51}\) in the
toric description. There are \(\gg p\) survivor abscissae, and
at most
\[
                2+3p^{0.51}\tau(p-1)=o(p)
\]
have zero or infinite abscissa or toric order at most \(p^{0.51}\).
Hence \(\mathcal O\) is available.

If no such divisor exists, all four orders have prime divisors
in the fixed support of \(M\) or equal to \(p\). For a hypothetical
union disjoint from \(\mathcal O\), the elliptic orders up to
\(H=p^{o(1)}\) then number at most
\((1+\log_2 H)^{\omega(M)}=H^{o(1)}\). This contradicts (5).
Thus the unit orbit is the whole line in this case and an axis
above the origins supplies it.

Finally suppose a nonempty set \(U\) of missed disks remains for
an unbounded sequence of primes. By the unit moves the two
orientations agree on availability and \(U\) is a union of
orbits disjoint from \(\mathcal O\). Thus \(H\to\infty\) and
\(H=p^{o(1)}\). The two axes at \(0,\infty\) in this identification
are already available. On each elliptic group occurring in \(U\)
write \(N\) for its exponent. For a missed coordinate \(P\),
take a scalar preimage whose order contains every prime divisor
of \(N\) outside \(pM\). At every such prime where \(P\)
has zero primary component insert one of prime order. Leave all
other components unchanged. Choose the multiplier zero modulo
each inserted prime, one modulo every untouched primary exponent
and one modulo \(pM\), by CRT.
The preimage is still ordinary on the surviving side, since its
multiple is. Its branch disk is missed by the same étale disk
argument, now keeping the opposite origin fixed. The exponent
cannot be divisible by \(p\), since the group would have order
\(p\) by Hasse and the surviving point would have order \(p\).
Consequently
\[
                    \operatorname{rad}(N)\le M H .
\]
For every fixed \(\eta>0\), the number of divisors of \(N\) up
to \(H\) is at most \(H^\eta(1-2^{-\eta})^{-\omega(N)}\), and
\(\omega(N)=o(\log H)\) by the radical bound and fixedness of
\(M\). The four groups together therefore have \(H^{o(1)}\)
occurring orders. This is the final contradiction to (5).
\(\square\)
