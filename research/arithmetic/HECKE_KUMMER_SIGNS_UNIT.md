# Simultaneous signs after unit scalings on the 431 surface

This estimate concerns the two unit rows and the
[graph involution](HECKE_KUMMER_DENSITY.md#the-regions-on-a-split-or-nonsplit-reduction).
It bounds the number of input pairs that stay on a prescribed
row after many different unit scalings followed by the graph.

**Lemma (Prescribed graph signs).**
Let \(p\) be sufficiently large
and \(B\) either unit twist of \(E\) over \(\mathbb F_p\).
There are \(r=\lceil\log_2 p\rceil\) distinct odd primes \(k\)
of size \(O((\log p)^{30})\), prime to \(p\) and the four unit
group orders, with the following property. For \(P\in B(\mathbb F_p)\)
put \(X_k=X([k]P)\) in the shifted abscissa. Use the fixed
polynomials
\[
 F_0(X)=X^3+gX^2+hX+f,\qquad P_0(q)=q^3+hq^2+gfq+f^2,
 \qquad
 D_k(P,q)=(X_kq-f)\prod_{F_0(b)=0}(X_k+g+b-q/b).
\]
For any prescribed signs \(\epsilon_k=\pm1\), the number of
\((P,q)\in B(\mathbb F_p)\times\mathbb F_p\) with all \(D_k\)
defined and \(\chi(D_k(P,q))=\epsilon_k\) is
\[
                          O(p(\log p)^{C})                       \tag{1}
\]
for an absolute \(C\), where \(\chi\) is the quadratic character.
The multipliers work for both choices of \(B\).

Indeed the first output of the graph after scaling is
\[
 X'=\frac{f X_k+q^2+hq+fg}{X_kq-f},
 \qquad
 F_0(X')=\frac{fP_0(q)D_k(P,q)}{(X_kq-f)^4}.                    \tag{2}
\]
To verify this, the numerator for \(X'-b\) factors as
\((f-bq)(X_k+g+b-q/b)\) by the cubic, and
\(\prod_b(f-bq)=fP_0(q)\). Thus prescribed ordinary input and
output rows give prescribed signs in (1), off the poles.
Lifting back from abscissae costs only a bounded factor.

The key is to arrange isolated collisions of moving branch
points. In any product of two or more tests these force the
absence of invariant vectors in the first cohomology of a family
of hyperelliptic curves. This saves a full factor \(p\) in the
complete two-variable sum, up to powers of the logarithm.

## Choosing the multipliers

Write
\[
 u_0(X)=f/X,\qquad u_b(X)=b(X+g+b)\quad(F_0(b)=0).
\]
The four roots in \(q\) of each test over the function field
are \(u_i(X_k)\), with \(i\) ranging over the four displayed
labels. All geometric arguments in the choice of \(k\) are
over \(\overline{\mathbb F}_p\).

We record two properties of these fractional linear maps.
For distinct labels \(i,j\), the twelve \(u_i^{-1}u_j\) are
distinct and none preserves the four branch values
\(\mathcal R=\{\infty\}\cup\{b:F_0(b)=0\}\).
It suffices to check these fixed assertions in characteristic
zero. The cubic is irreducible over \(\mathbb Q\) since before
the shift it is \(x^3-139x-634\), identically \(-1\) on
\(\mathbb F_3\) after reduction.
In particular no root is \(0\) or \(-g\).
For two finite labels \(b,c\) the affine map has slope \(c/b\).
These six ratios are distinct. Opposite roots would leave
the third root rational, and a relation \(b^2=cd\) with the
other two roots would give \(b^3=-f\), hence \(gb+h=0\),
also impossible since \(g\ne0\). The three maps
\(u_0^{-1}u_b\) have distinct nonzero finite poles, whereas
the three \(u_b^{-1}u_0\) have pole zero and distinct residues.
Finally \(u_0(\mathcal R)\) omits infinity. Each \(u_b(\mathcal R)\)
contains infinity and the two values \(f/c\) for the other roots
\(c\), and omits \(f/b\) since
\(b(2b+g)-f/b=F_0'(b)\ne0\). This proves both properties.

Set \(M=\lceil(\log p)^{30}\rceil,\ L=\lceil(\log p)^6\rceil\).
Use candidate primes in \([M,2M]\) avoiding all four orders.
There are \(\gg M/\log M\) by the prime number theorem, as at most
\(O(\log p)\) primes were forbidden. We may thin these candidates
by a bounded factor as follows.

For distinct candidates \(k,l\) and \(i\ne j\), consider
\[
                     u_i(X_k)=u_j(X_l).                         \tag{3}
\]
At a geometric two-torsion point \(P_*\) of \(B\), both odd
multipliers fix \(P_*\). If the two values agree there, in a
common target parameter the first nonconstant terms have order
two and coefficients \(c_i k^2,c_j l^2\), for nonzero constants
depending on \(P_*,i,j\). This follows from simple branching
of the abscissa and the tangent maps of multiplication.
Exclude the bounded list of ratios \(k/l\) making them equal
in the field, in both orientations. For each candidate this
disallows only boundedly many others since \(2M<p\), so a greedy
selection retains \(\gg M/\log M\) candidates. The twists are
geometrically isomorphic preserving the abscissa.

The two maps in (3) have different degrees \(2k^2,2l^2\), so
(3) has \(2(k^2+l^2)\) solutions counted with multiplicity by
the diagonal class. All multiplicities are bounded absolutely.
If exactly one map is ramified the contact is simple. If both
are ramified then \(2kP=2lP=0\), hence \(2P=0\), already
treated. In the unramified case use \(x=X_l\) as local parameter
up to a constant and write \(\beta=u_i^{-1}u_j\).
Both abscissae are finite there. Contact of order \(e>1\)
gives vanishing to order at least \(e-1\) of
\[
              k^2 F_0(\beta(x))-l^2\beta'(x)^2 F_0(x).
\]
Indeed differentiate the congruence \(X_k=\beta(X_l)\)
through that order and use the square of the invariant
differential on \(B\). The resulting rational function has
bounded degree and is nonzero since otherwise \(\beta\)
would preserve the odd divisor support \(\mathcal R\)
of \(F_0\). This bounds the contact.

We can therefore fix a solution of (3) of order \(>L\) at which
the eight values for the two multipliers are finite and pairwise
distinct except for this equality, and both abscissae are
finite and nonzero. Orders at most \(L\) cost \(O(L^3)\) points
by counting torsion. Exceptional abscissa values and equalities
within one list give only boundedly many possible pairs
\((X_k,X_l)\) subject to (3). A second cross equality also
gives only boundedly many such pairs, by distinctness of the
twelve maps and their difference from the identity. Each pair
determines at most four \(P\)'s since \(P\mapsto([k]P,[l]P)\)
is injective. This proves existence since \(L^3=o(M^2)\).

Choose \(r\) candidates uniformly without replacement. Conditional
on including \(k,l\), at the fixed witness for (3) expose the
other candidates successively. To keep all new values finite
and distinct and the new abscissa finite and nonzero, at most
\(O(r)\) abscissa values must be avoided per step. For each such
value there are \(O(1+M/L)\) forbidden integers in the interval,
by the order of the witness and the degree-two abscissa.
Hence the probability of failure at a step is
\(O(r\log M/L)\). Summing over the other steps, the ordered
pairs of positions in the sample and the twelve tests gives
\(O(r^4\log M/L)=o(1)\). This yields a choice with the required
isolated collisions for every ordered pair and all distinct
labels. The same witnesses work in any subcollection containing
the specified two multipliers.

## No invariant vector

For a subset \(I\) of the chosen multipliers, \(s=|I|\ge2\),
use the family of projective hyperelliptic curves
\[
                        y^2=\prod_{k\in I}D_k(P,q)               \tag{4}
\]
over an open \(U\) of \(B\). Delete the poles and zeros of
the \(X_k\) and every collision among the \(4s\) sections.
The union is defined over \(\mathbb F_p\) and has
\(O(r^2 M^2)\) geometric points by the degrees above.
One may delete the corresponding points for the entire chosen
list. The leading coefficient is a unit on \(U\), the roots
are disjoint there, and the chart at infinity obtained with
\(y/q^{2s}\) gives a smooth proper family of genus \(2s-1\).
Write \(J\) for the Jacobian of the generic fibre and
\(K=\overline{\mathbb F}_p(B)\).

All \(4s\) Weierstrass points are rational over \(K\).
The group \(J[2]\) is the space of even subsets of these points
modulo complementation. Indeed assign to each such subset a
degree-zero combination of Weierstrass points whose coefficient
parities specify the subset. Differences of two of the points are
killed by two, using the quotient of their linear factors.
A principal divisor supported on these points has an equation
invariant or anti-invariant under the hyperelliptic involution,
since its transform differs by a constant. The function therefore
lies in \(\bar K(q)\) or in \(y\bar K(q)\), giving
uniform parity. The all-ones parity occurs by dividing \(y\)
by the \(2s\)-th power of one linear factor. The resulting space
has dimension \(4s-2\), the full dimension of \(J[2]\).

We claim
\[
                   (T_2 J)^{\operatorname{Gal}(\bar K/K)}=0.    \tag{5}
\]
Otherwise divide an invariant vector by its largest common
power of two to obtain an invariant vector nonzero modulo two.
The resulting nonzero point of \(J[2](K)\) is divisible in
\(J(K)\) by every power of two, by its compatible lifts.

Consider one of the isolated collisions for two multipliers of
\(I\) with distinct labels. Complete at its witness, with base
uniformizer \(t\), and let \(e\ge1\) be the contact order of the
two roots \(a_1,a_2\). The projective model of (4) has one node
on the special fibre and is otherwise smooth over the base there.
That fibre is irreducible since its remaining simple roots are
nonempty. In the completed local ring absorb the unit from the
leading coefficient and all other factors by a square root.
The equation becomes \(z^2=(q-a_1)(q-a_2)\). Thus taking the
sum and difference of \(z\) and \(q-(a_1+a_2)/2\), and absorbing
a unit, gives
\[
                              uv=t^{2e}.
\]
Both Weierstrass sections have orders \((e,e)\) in \(u,v\).

For clarity, resolving this point inserts \(2e-1\) rational
components, giving a cycle of length \(2e\) including the strict
transform labelled zero. Indeed blowing up the singular point
of \(uv=t^n\) for \(n>2\) inserts two lines with the middle chart
\(u_1v_1=t^{n-2}\), \(u=t u_1,\ v=t v_1\), and regular outer
charts with normal crossings. For \(n=2\) one smooth conic
completes the chain. All components have multiplicity one, as
seen from \(t\) in these charts. The two sections in question
meet component \(e\), by subtracting one from each order in
the middle charts until they meet the final conic away from the
nodes. The other sections meet component zero.

For a degree-zero divisor on the generic curve take the degrees
\(d_j\) on the components of an extension of its line bundle to
this regular model. Such extensions exist by closure of divisors,
and classes of the generic Jacobian are represented by line
bundles since there is a rational point. The homomorphism
\[
                      \sum_{j=0}^{2e-1} j\,d_j\bmod 2e
\]
is independent of the extension. A change by a vertical divisor
adds a combination of rows of the cycle intersection matrix,
with entries \(-2\) on the diagonal and \(1\) for each adjacent
edge, counting the two edges for length two. This follows by
intersecting with the total fibre, and each row has weighted
sum zero modulo \(2e\). Hence a two-torsion class divisible by
every power of two has zero image. On the Weierstrass representative
its image is \(e\) times the sum of the two colliding parities,
so these parities agree.

The graph on the \(4s\) labels joining different multipliers
with different root labels is connected. Even with two multipliers
the bipartite graph with the matching removed is connected, and
every further vertex has a neighbor there. Thus all parities
agree, contrary to a nonzero class. This proves (5).

## The complete sums

For (4) let \(\mathcal F\) be the lisse \(\mathbb Z_2\)-sheaf of
first cohomology on \(U\) from smooth proper base change.
It has rank \(4s-2\). Over the geometric base its Tate twist
is the Tate module of the Jacobian by the Kummer sequence,
so its reduction modulo two is geometrically constant.
The rational sheaf and its dual both have zero geometric
invariants by (5) and the cup-product pairing. Here the
Tate twists are geometrically constant, and the function
field Galois action on the generic stalk factors through
the fundamental group of \(U\).

We spell out the uniform cohomological bound. Write \(d\)
for the number of geometric points removed from \(B\).
The compactly supported cohomology of
\(\mathcal F\otimes\mathbb Q_2\) on the geometric curve is
zero in degrees zero and two by nonproperness and duality.
Its first dimension is at most \((4s-2)(d+1)\). Indeed the
integral cohomology modulo two injects into cohomology of the
reduction by the multiplication-by-two exact sequence, so
the latter bounds the rank. For the constant \(\mathbb F_2\)
sheaf the dimension in degree one with compact support is
\(d-1+2\) by the exact sequence of the punctures on the
genus-one curve. This avoids any conductor estimate at
multiple collisions.

For the compact support formulas and trace identity see
[Deligne, *La conjecture de Weil II*, §1.4, especially
(1.4.1.2)–(1.4.1.3) and (1.4.5.1)](https://publications.ias.edu/sites/default/files/Number40.pdf#page=26).
The rational sheaf is pure of weight one by the Weil theorem
on each smooth proper fibre, including over extension fields.
Hence [Corollary 3.3.4](https://publications.ias.edu/sites/default/files/Number40.pdf#page=70)
bounds the absolute values on first compactly supported
cohomology by \(p\). Taking the degree-one term of the trace
formula bounds the sum of the fibre traces by
\(O(p r(d+1))\). Each fibre trace is minus the character sum
over finite \(q\), up to a term of absolute value at most one
for infinity, by counting points of (4). Thus uniformly for
\(|I|\ge2\),
\[
 \left|\sum_{P\in U(\mathbb F_p)}\sum_{q\in\mathbb F_p}
                  \chi\left(\prod_{k\in I}D_k(P,q)\right)\right|
                       \ll p r(1+r^2 M^2).                       \tag{6}
\]

Finally majorize the required indicator on this common open by
\[
                        2^{-r}\prod_k(1+\epsilon_k\chi(D_k)).
\]
The empty term contributes \(O(2^{-r}p^2)\), and even the
trivial bound on singletons costs only \(O(r2^{-r}p^2)\).
All other terms together cost at most the uniform bound in
(6), since their absolute coefficients sum to at most one.
Restoring the omitted parameters costs \(O(pr^2M^2)\).
This proves (1). \(\square\)

This is an internal written argument. The isolated collisions,
the local multidegree test and the geometric invariants and
weight comparison require review. The lemma alone says nothing
about how many sign tests an orbit satisfies.
