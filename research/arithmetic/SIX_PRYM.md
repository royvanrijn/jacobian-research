# Six identical elliptic factors in a double cover of an elliptic curve

Work over \(\mathbb Q\) with smooth projective geometrically connected curves.
For a ramified double cover \(\pi:C\to T\) of an elliptic curve let \(P\)
be the Prym, with its polarization induced by \(J=J(C)\). The construction
problem is open here. The following restrictions allow the target \(E\)
and the base \(T\) to vary independently.

* **SP1.** If \(P\sim E^6\), both elliptic curves have rational
  points of order two. The twelve branch points split over
  a multiquadratic field. There is no compatible smooth reduction at
  3, 5 or 7.
* **SP2.** In this minimal case no rational isogeny \(F^6\to P\)
  for any elliptic curve \(F\) has kernel killed by two. The obstruction uses
  the images of ramification points to bound a larger degree lattice.
* **SP3.** In the same case \(P[2]\) cannot be entirely rational.
  Also \(C\to T\to\mathbb P^1\) cannot be a Klein four cover over
  \(\mathbb Q\) with all branch values rational. For non-CM \(E\) the
  geometric automorphism group is rational of order dividing 48.
* **SP4.** A different construction in genus nine gives six elliptic
  quotients in the Prym and a genus-two Jacobian. With all six branch
  values on the line rational, the multiplicity of any one rational
  isogeny class is at most five. An explicit positive-rank example
  has multiplicity four.

Here and below isogenies and multiplicities are rational unless indicated.
The threshold in [Park–Poonen–Voight–Wood, §8.3, first table](https://arxiv.org/pdf/1602.01431#page=22)
is a prediction of finiteness above five in a fixed quadratic twist family.
[Long, Theorem 1 and Proposition 2](sources/long-quadratic-twists-2612.01930v1.pdf)
gives five, and [LT16](LONG_ISOGENIES.md) fixes the geometric rank on his
étale tower. Neither result requires the new covers here to lie on that tower.
[Ikeda, Theorem 1.2](https://arxiv.org/pdf/1812.07837#page=2) gives injectivity
of the complex Prym map in our range of double covers of elliptic curves.
It leaves the image problem for a proposed polarization.

## Theorem SP1 (Branch points and counting)

Let \(\iota\) be the deck involution. If \(C\) is obtained by adjoining
\(\sqrt h\), the rank of the twist \(E^{(h)}\) over \(\mathbb Q(T)\)
is the rank of \(\operatorname{Hom}(P,E)\). Indeed untwisting gives odd
maps whose constant subgroup is killed by two. Taking differences induces
homomorphisms on the Jacobian. Conversely the map \(x\mapsto[x-\iota x]\)
realizes twice the identity on the odd part. Rational endomorphisms of
an elliptic curve are integers by the differential and period lattice,
so complete reducibility identifies the rank with multiplicity.
See [Milne, I Proposition 10.1 and III Proposition 6.1](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf).
For \(2n\) branch points Riemann–Hurwitz gives \(g(C)=n+1\)
and \(\dim P=n\). Six copies require \(n\ge6\).

Suppose \(n=6\) and \(P\sim E^6\). The norm has connected kernel.
Indeed pullback on \(\operatorname{Pic}^0\) is injective since its kernel
is killed by two and a nonzero kernel class would give an étale double
cover of \(T\) through which \(\pi\) factors. Dualizing gives connectedness.
Thus \(P=\ker\pi_*\) and its perpendicular for the principal polarization
is \(\pi^*T\) by adjunction. Their intersection
\(D=\pi^*T[2]\) is the kernel of the Prym polarization, of type
\((1,1,1,1,1,2)\). Addition \(T\times P\to J\) glues along this common
two-torsion. On \(P[2]\) the radical of the restricted Weil pairing is
\(D\), by functoriality and perfect duality with \(P^\vee[2]\).

For the set \(B\) of twelve ramification points there is a Galois isomorphism
\[
 P[2]/D \simeq W=\{\text{even subsets of }B\}/\langle B\rangle
 \tag{1}
\]
with symmetric difference. For an even subset \(S\) subtract from its
divisor the pullback of a divisor class whose double is the pushforward
of \(S\). The resulting class lies in \(P[2]\), and the half is unique
modulo \(T[2]\). This prescription is additive modulo \(D\) since twice
a ramification point is a fibre. An invariant divisor linearly equivalent
to a pullback differs from it by the divisor of an eigenfunction. An even
function has even orders at all ramification points, an odd one has odd
orders at all of them, by a local odd uniformizer. These are the only
possible relations, and the dimensions force exactly the full-set relation.

Every Galois element on the rational 2-adic Tate module of \(P\)
satisfies its elliptic quadratic polynomial on \(E\), hence so does
its reduction on \(P[2]\). If it acts with order three on \(E[2]\)
this polynomial reduces to \(X^2+X+1\), so there are no fixed vectors
on \(W\). The permutation action on \(W\) is faithful since pairs
remain distinct. A permutation of order three has at least four orbits
and hence a nonzero fixed even subset modulo complements. This contradiction
forces a common fixed nonzero point on \(E[2]\), since
\(\mathrm{GL}_2(\mathbb F_2)=S_3\). Now the polynomial always reduces to
\((X+1)^2\). The permutation group on \(B\) has exponent dividing two,
so is elementary abelian. The same polynomial on \(D\) gives a nonzero
rational point of \(T[2]\).

At an odd prime \(p\) of good reduction of both elliptic curves and
smooth reduction of the double cover with distinct branch points, put
\(a=a_p(E), b=a_p(T)\). Over \(\mathbb F_q\) for \(q=p^k\) let
\(b_q^\mathrm{ram}\) count the rational branches. Since every other
rational fibre has zero or two rational points,
\[
  6|a_q(E)|\le \#T(\mathbb F_q)-b_q^\mathrm{ram}.
\]
Indeed the discrepancy of the two point counts is the negative Prym
trace by [Milne, III Theorem 11.1](../foundations/extended-geometry/sources/milne-abelian-varieties-v2-2008.pdf)
and good reduction on prime-to-\(p\) Tate modules. The branches specialize
bijectively and all split over the quadratic extension by (1). Thus
\[
 6|a|\le p+1-b,\qquad
 6|a^2-2p|\le (p+1)^2-b^2-12. \tag{2}
\]
Both traces are even. Testing even integers in the Hasse intervals gives
no pairs at 3, 5, 7 and only \((|a|,b)=(0,0),(2,-4),(2,-2),(2,0)\)
at 11. This proves SP1. For example take
\(E:y^2=x(x-1)(x+3)\), \(T:y^2=x^3-25x\).
Already the first inequality excludes compatible reduction at
11, 19, 23, 31, 41, 101 and 113 among primes from 7 to 149.
Good reduction of \(E,T\) alone does not justify discarding the pair.
With extra Prym factors one must include their traces.

## The degree lattice

Put \(L=\operatorname{Hom}(F,P)\) for any rational elliptic curve
\(F\sim E\). Give it the integral symmetric pairing \(u^\dagger v\)
using the inclusion into \(J\). Its norm is the degree of the map
\(C\to F\) obtained by following Abel–Jacobi by \(u^\dagger\).
In fact the induced pullback is \(u\) by duality and push-pull multiplies
by the degree. Use a ramification point as geometric origin, making
the map odd. The twelve ramification points map to \(F[2]\), so
\[
 \|u\|^2\ge3\quad(u\ne0),\qquad
 \|u\|^2\ge6\quad\text{if }u\ne0,\ u(e)\in D
 \text{ for some nonzero }e\in F[2]. \tag{3}
\]
For the second assertion subtract two ramification points and correct
by a pullback as in (1). The adjoint kills the correction, and its value
on the corrected difference pairs trivially with \(e\) by functoriality.
The labels therefore lie in a subgroup of order two. In particular
\[
  u(F[2])\subset D,\quad u\ne0 \quad\Longrightarrow\quad
  \|u\|^2\ge12. \tag{4}
\]
Indeed orthogonality to every \(e\in F[2]\) forces all twelve labels
to be zero. The same degree bound holds when \(u\) is divisible by two,
by (3).

A basis gives an isogeny \(f:F^6\to P\) with kernel \(K\) and pullback
matrix \(M=f^\dagger f\). The rank and isogeny follow by composing
with an isogeny back to \(F^6\). Taking degrees gives
\[
 \det M=2|K|.
\]
For any prime \(l\), \(K\) contains no copy \(v F[l]\) for a nonzero
column modulo \(l\), since that combination would factor through
multiplication by \(l\). In complex periods the form on \(L\oplus L\)
pairs the two rows by \(M\) with opposite signs in opposite order.
The discriminant group is \((L^*/L)^2\), using the dual lattice for \(M\).
The period lattice of \(P\) is the overlattice specified by \(K\), so
\(K\) is isotropic and \(K^\perp/K=D\). This follows by testing
integrality of pairings with the enlarged lattice. Compare the
[lower-dimensional principal case in LT3](LONG_TWIST_OBSTRUCTIONS.md#the-polarization-lattice).

### Small determinant estimates

Here are details of the geometry of numbers used below. Write \(\gamma_j\)
for the supremum of minimum squared length divided by the \(j\)-th root
of Gram determinant. These suprema are finite by the disjoint balls
of half the shortest length modulo the lattice. We use
\[
 \gamma_2\le2/\sqrt3,\quad\gamma_3\le2^{1/3},\quad
 \gamma_4\le2^{1/2},\quad\gamma_5\le2^{2/3},\quad\gamma_6\le2^{5/6}.
\]
For the first two choose a basis lexicographically minimizing the
diagonal \(a\le b\le c\). Pairwise reductions bound off-diagonals
by half the earlier diagonal, giving the binary bound. In rank three
normalize \(a=1\) and change signs so \(r=M_{12},s=M_{13}\ge0\).
For \(M_{23}\ge0\) the determinant divided by \(abc\) is
\(1-x^2-y^2-z^2+2xyz\) in the three correlations, each in \([0,1/2]\).
By separate strict concavity its minimum is at vertices and at least
\(1/2\). For \(M_{23}=-u<0\), replacing \(c\) by \(b\) only decreases
this ratio. Reduction of the third vector by the first two gives
\(r+s+u\le(1+b)/2\). To maximize the loss
\((r^2+s^2)/b+(u^2+2rsu)/b^2\), concentrate \(r+s\) as far as possible
in one coordinate by convexity and maximize \(u\le b/2\) subject to
that inequality. For \(r+s\le1/2\) the loss is at most \(1/4+1/(4b)\).
Otherwise take \(r=1/2,s=h,u=b/2-h\), giving
\(1/4+(1/4+h^2-h/2)/b\le1/2\).
At equality for the ternary Hermite bound with minimum two the basis
has diagonal two and either a path of two unit edges or all three
unit edges with positive product. Both give \(A_3\), using successive
differences or the three differences from a common coordinate in
\(\mathbb Z^4\).

For larger dimensions use the section perpendicular to a shortest
dual vector. For determinant \(d\) this section has determinant
\(d\min(L^*)\) by primitive spacing. Thus
\(\gamma_j\le\gamma_{j-1}^{(j-1)/(j-2)}\) by applying both bounds and
taking suprema. Equality in the displayed rank-six bound requires
equality for the dual too. In particular an integral rank-six form
of determinant two cannot have minimum two, as the dual minimum would be
\(2^{2/3}\). Also an integral rank-six form of minimum at least three
has determinant greater than 32. Otherwise a shortest vector has norm
three by the bound. Projecting away from it leaves determinant at most
\(32/3\) and minimum at least \(3-1/3\) by integral rounding of the pairing.
This violates the rank-five bound.

## Theorem SP2 (Kernels killed by two)

If any isogeny from \(F^6\) has kernel killed by two then so does the
basis isogeny, since the former factors through the latter by a surjective
integral matrix. Assume this condition. Write \(R\subset L/2L\) for the
radical modulo two, and \(S\subset R\) for classes lifting into the
kernel modulo four. Let \(r,s\) be their dimensions. The discriminant
has no odd part since \(\det M=2|K|\).
The half periods from \(S\) pair integrally with all half periods from
\(R\), hence with \(K\subset R^2\). No elementary divisor is divisible
by eight. Indeed a column of order eight in \(L^*/L\) would give
quarter periods in \(K^\perp\) on both rows by doubling, since \(2K=0\).
Their doubles would belong to \(K\) since \(2D=0\), a forbidden copy.

Thus the elementary divisors have \(s\) fours and \(r-s\) twos.
The half periods from \(S\) map to \(D\) in **both** rows.
Enlarge the lattice to
\[
    L_+=\{v/2:v\in L,\ v\bmod 2L\in S\}.
\]
It is integral. For two representing columns choose lifts \(v,w\) with
\(Mv,Mw\) divisible by four. Then \(v^tMw/4\) is integral and changing
either lift by twice a vector preserves integrality. By (4) every
nonzero vector in \(L_+\) has norm at least three. But
\[
       \det L_+=\det M/4^s=2^{r-s}.
\]
The rank-six estimate forces \(r=6,s=0\). Then \(M/2\) is integral
of determinant one and minimum at least two, again impossible. This
proves SP2. The enlargement here uses the Jacobian realization in (4).
Merely knowing that a polarized sixfold has kernel of order four
does not give the degree bound.

In particular, discard any class with a representative \(F\) having
no rational odd-prime isogeny and with the integral 2-adic span of Galois
containing \(2M_2(\mathbb Z_2)\). At an odd prime the module \(F[l]\)
is simple with scalar commuting ring, by Schur's lemma and the distinct
eigenvalues of complex conjugation. A nonzero kernel there would contain
a forbidden copy by projection from a simple submodule. An order-four
element would also give one by applying the doubled matrix units to a
primitive row. These are sufficient tests for exclusion, without any
assumption of surjectivity at every prime.

## Theorem SP3 (Full rational two-torsion)

Suppose \(B_0\sim E^g\) and \(B_0[2]\) is rational. Then, ignoring
polarizations, \(B_0\) is **isomorphic** over \(\mathbb Q\) to a product
of elliptic curves with rational full two-torsion. Here is a lattice
proof avoiding an assumption that all isogenous powers are products.
Transport its Tate lattices to \(V_l(E)^g\) by a rational quasi-isogeny.
Complex conjugation \(c\) has eigenlines of signs \(+,-\) by the Weil
pairing. Both projectors \((1\pm c)/2\) preserve the transported lattices,
including at two since \(c\) acts trivially modulo two. In eigenbases
these are pairs of lattices in \(\mathbb Q_l^g\), standard almost
everywhere. Each family is the localization of a global lattice in
\(\mathbb Q^g\), by clearing denominators and applying the Chinese
remainder theorem between two scalar lattices. Simultaneous diagonalization
of the two global lattices by elementary divisors now gives rational
rank-one coordinate projectors preserving the Tate lattices at every
prime. They belong to \(\operatorname{End}(B_0)\). Indeed after clearing
a denominator \(m\) the resulting endomorphism kills \(B_0[m]\) by
integrality on the Tate lattices, so factors through \([m]\).
These complementary idempotents give the asserted product.

By [Chiloyan–Lozano-Robledo, Theorem 1.2 and §6, pp. 17–19](sources/chiloyan-lozano-robledo-isogeny-graphs-2001.05616v3.pdf#page=17),
the full-two vertices in one class are a singleton, an adjacent pair
of degree two, three successive vertices of a two-isogeny path, or a
pair of degree three. Indeed full two is equivalent to three outgoing
two-isogenies. This uses the classification including CM. Between any
two vertices the rational Hom is generated by a cyclic isogeny, since
it has rank one and removing full prime torsion gives a primitive map.
In the three-vertex path the end-to-end degree is four. Thus for any
full-two vertex \(F\) the degree lattice of maps into this product has
determinant
\[
           \sqrt{\deg\lambda_{B_0}}\prod_i n(F,F_i),\tag{5}
\]
where \(F_i\) are the factors and \(n\) the primitive degrees, by
using the coordinate generators as basis.

### Applying (5) to the Prym

If \(P[2]\) were rational, in the two-primary cases one could choose
a central vertex mapping by degrees one or two to every factor.
This contradicts SP2. For the degree-three pair take \(F\) to be the
more frequent vertex. Determinant greater than 32 forces three factors
of each kind, giving determinant 54. Modulo three the Gram matrix has
its last three rows and columns zero since all compositions there
factor through the three-isogeny and its dual. Its rank is exactly
three by the determinant. Every nonzero vector in the lattice reducing
into this radical has norm at least nine. Indeed its first three
coordinates are multiples of three, so the map factors through the
degree-three isogeny, and (3) applies on the other vertex.

Consequently the norm-three vectors up to sign inject into the isotropic
lines of a nonsingular ternary space over \(\mathbb F_3\). Two distinct
pairs mapping to the same line would have inner product zero by
divisibility and strict Cauchy–Schwarz, giving a norm-six sum or
difference in the radical. There are at most four such lines, as is
seen by diagonalizing with entries \(\pm1\) and counting. If their
real span has dimension at most three, expand that span by \(2/\sqrt3\).
The resulting minimum is at least four and determinant at most
\(54(4/3)^3=128\), forcing equality in the rank-six bound. This is
impossible since the new Gram matrix is rational (the projection is
rational) and the dual minimum would be \(2^{-1/3}\).

Thus there are four independent shortest vectors. Their pairings off
the diagonal are \(\pm1\), by minimality and because no two distinct
isotropic lines are orthogonal in dimension three. After sign changes
their matrix is \(2I+\mathbf1\mathbf1^t\). Indeed make the first row
positive. With one or two negative edges left the determinant is 32,
impossible modulo three, and with three it is zero. The four vectors
span a primitive sublattice of determinant 48. Successive rounding in
their span bounds the squared remainder by
\[
    B=(3+8/3+5/2+12/5)/4<3
\]
from the Gram–Schmidt lengths, proving primitivity. Projection away
from this span therefore gives a binary lattice of determinant \(54/48\)
and minimum at least \(4-B\), since every vector outside the span has
norm at least four. This exceeds \((2/\sqrt3)\sqrt{54/48}\), a contradiction.

### Hyperelliptic quotients with split branch sets

For a hyperelliptic curve with rational branch points the Jacobian has
rational two-torsion in full, by the even-subset argument of (1) with
base the line. In genus three or four its Jacobian cannot be isogenous
to an elliptic power. In genus three choose a repeated vertex in (5)
if one occurs, otherwise the middle one. The determinant is at most
four. Minimum one is impossible by genus, so equality in the ternary
estimate forces \(A_3\). Every root gives a degree-two map, hence a
rational deck involution, taking a rational branch point as origin.
On the degree lattice it acts by the negative root reflection, since
\(1+\sigma^*\) is pull-push for the double quotient. Projectively
these actions generate \(S_4\), the coordinate permutations on
the sum-zero space modulo scalars. The hyperelliptic involution acts
by a scalar, so this is a quotient of a finite subgroup of
\(\mathrm{PGL}_2(\mathbb R)\) acting on the hyperelliptic line.
Such a subgroup has cyclic subgroup of index at most two, by the
cyclic order on an orbit with trivial stabilizer. This excludes \(S_4\).

In genus four the determinant is at most 16 by choosing a central
vertex for the two-primary cases and a majority vertex for degree
three. The rank-four estimate forces minimum at most two. But the ten
branch points would then all map to the four two-torsion points of
an elliptic curve in degree two, impossible.

For a Klein four extension over the line containing \(T\), the two
other double quotients have genera summing to six, with both Jacobians
isogenous to powers of \(E\), by the character decomposition on
differentials and the corresponding pullbacks. At the four branch
values for \(T\) exactly one of the other two characters branches,
and elsewhere they branch together. Their genera differ by at most
two, so one is three or four.

### Automorphisms in genus seven

There is only one bielliptic involution, even geometrically. Two of them
would each negate a six-dimensional subspace of differentials. Their
product would fix at least five independent differentials. In characteristic
zero these descend to the quotient by the product, since locally at a
stabilizer of order \(m\) an invariant differential has the form
\(z^{m-1}f(z^m)\,dz\). A nontrivial quotient of genus at least five
is impossible by Riemann–Hurwitz. Here the automorphism group is finite
since the genus is greater than one.

Thus \(\iota\) is central, and the geometric automorphism group modulo
\(\langle\iota\rangle\) acts faithfully on \(T\), preserving the branches.
Restriction of the full group to \(P\) is faithful too, by the same
differential argument with six fixed forms. For non-CM \(E\) all these
automorphisms are rational. Indeed the Galois action on
\(\operatorname{End}^0(P_{\overline{\mathbb Q}})=M_6(\mathbb Q)\)
is trivial by the rational isogeny, and restriction is equivariant.

In this non-CM case the reduced group consists of translations and
possibly a coset of maps \(x\mapsto a-x\), since a rational origin-fixing
automorphism of \(T\) is \(\pm1\). Its translation subgroup \(H_0\)
has order dividing twelve by freeness on the branches, and
\(H_0\subset T(\mathbb Q)[6]\). In fact the odd summand of
\(\pi_*\mathcal O_C\) is a line bundle of degree \(-6\) by Euler
characteristic. It is preserved by every lifted translation, which
therefore translates a divisor of degree six to a linearly equivalent
one, forcing six times the translation point to vanish. In particular
the full group has order dividing 48. A reduced reflection whose lift
has order two gives exactly a Klein four cover as above (the quotient
of \(T\) has genus zero and a rational point). If instead the lift has
order four it squares to \(\iota\), so all four fixed points of the
reflection must be branches. On a two-point unramified fibre no
permutation squares to the swap. Each of these four ramification points
then has residue field containing \(\mathbb Q(i)\), since the derivative
of the rational lift there squares to \(-1\). This proves SP3.

## Theorem SP4 (A genus-nine construction)

Take distinct nonzero rationals \(v_1,\ldots,v_4\), and nonzero
multipliers \(c_i,d\). Over the \(x\)-line take
\[
 T:\quad z_i^2=c_1c_i(x-v_1)(x-v_i)\quad(2\le i\le4),\qquad
 C=T(\sqrt{d x}).
 \tag{6}
\]
We use the curve symbols also for the smooth models of the indicated
fields. This is the construction with all four marked and both
additional branch values rational, after moving the latter to zero and
infinity and choosing the odd character branched only there.
The three squareclasses are geometrically independent by their unique
marks, with inertia two at each of the four marks. Thus \(T\) has genus
one by Riemann–Hurwitz. The sixteen points above zero and infinity
give genus nine upstairs. When \(T\) has a rational point we use it
as origin.

The full sign group has order sixteen. Pulling back from the quadratic
quotients gives independent character spaces, and their genera account
for the whole Jacobian. Specifically the odd part consists of six
elliptic edges and one genus-two factor
\[
 E_{ij}:\ y^2=dc_ic_jx(x-v_i)(x-v_j),\qquad
 H:\ y^2=d\Big(\prod c_i\Big)x\prod(x-v_i).
 \tag{7}
\]
The remaining odd character has genus zero. Reaching six copies
requires at least four edges in one isogeny class.

### A positive-rank base

Set all multipliers to one and take
\[
 (v_1,v_2,v_3,v_4)=(1,u,v,uv),\qquad
 u=t^4,\quad v=((1+t^2)/(2t))^2,\quad w=t(1+t^2)/2
\]
for rational \(t\ne0,\pm1\) with the marks distinct. Infinity splits
on \(T\). The edges for \((1,u),(1,v),(u,uv),(v,uv)\) are all in
the class of \(E:y^2=x(x-1)(x-u)\). Scaling by \(u,v\) uses squares,
and quotienting \(E\) at zero gives roots \(0,-(1-t^2)^2,-(1+t^2)^2\).
Translate and scale by \(4t^2\) to obtain the edge for \((1,v)\).
Here the quotient formula for \(y^2=x(x^2+ax+b)\) has coefficients
\((-2a,a^2-4b)\) by substitution of \(x+a+b/x,y(1-b/x^2)\).

For \(t=2/3\), take the quartic quotient \(Y^2=\prod(x-v_i)\)
and put \(D_0=\prod_{i>1}(1-v_i)\). The coordinates
\(X=972^2D_0/(x-1), Z=972^3 D_0Y/(x-1)^2\) give
\[
 Z^2=(X-126000)(X+582400)(X-131625).
\]
The point \((132600,2145000)\) has orders 8 and 3 in the good groups
of orders 16 and 24 at 17 and 19. It cannot be torsion since a
three-part would inject at 17. The map from \(T\) becomes an isogeny
after translation, so the dual proves positive rank on \(T\).

In fact the multiplicity throughout this family is exactly four.
The remaining two edge ratios are \(uv,u/v\). Since \(w^2=uv\),
on \(H\) the maps \(X=x+w^2/x,\ Y_\pm=y(x\pm w)/x^2\) have equations
\[
 Y_\pm^2=(X\pm2w)(X-1-w^2)(X-u-v).
\]
They have independent differentials, proportional to
\((x\mp w)dx/y\), so exhaust its Jacobian. The additional ratios
are \((1\pm w)^2/(u+v\pm2w)\). The third row of the next table is
the full list for this isogeny class, since the central curve has two
distinct full-two neighbours (the two different kernels at its extreme
roots). Comparing all four extra ratios to its 18 entries gives no
rational root outside \(0,\pm1\).

### Testing all six edges

For a Legendre parameter use its orbit
\[
 {\cal O}(r)=\{r,1-r,1/r,1-1/r,1/(1-r),r/(r-1)\}.
\]
It records the possible cross ratios of the four branches and hence
all parameters with the same \(j\). In (7) the edge parameter is
\(v_i/v_j\) up to this orbit. For any one rational isogeny class the
full-two vertices have parameters among the orbits of **one row**,
with the same rational \(t\) throughout the row.

| Full-two vertices | Parameters before taking orbits |
|---|---|
| One | \(t\) |
| Two joined by a 2-isogeny | \(t^2,\ ((1-t)/(1+t))^2\) |
| Three on a path | \(t^4,\ ((1-t)/(1+t))^4,\ (2t/(1+t^2))^2\) |
| Two joined by a 3-isogeny | \(\lambda=(1+2t)/((1-t)(1+t)^3),\quad \mu=(1+2t)^3/((1-t)^3(1+t))\) |

Indeed for a two-isogeny at zero the new roots split exactly when
the other two roots have square ratio, by the quotient formula above.
At a central vertex order the real roots and normalize to \(0,r,1\).
Two split neighbours require both \(r,1-r\) squares, since the middle
root gives negative product of differences. Parametrizing the unit circle
gives the third row by the same quotient formula.

For a three-isogeny normalize the cubic roots to \(0,1,\lambda\),
allowing a scalar twist. The rational kernel abscissa \(U\) satisfies
\[
 3U^4-4(1+\lambda)U^3+6\lambda U^2-\lambda^2=0
\]
by doubling. The discriminant in \(\lambda\) is \(16U^3(U-1)^3\),
so \(U=1/(1-t^2)\), and a choice of sign of \(t\) gives the displayed
\(\lambda\). For a kernel generator \(Q\), the function
\(x(R)+x(R+Q)+x(R-Q)-2U\) descends to an even degree-two function
on the quotient by its poles. At a cubic root \(r\) with other roots
\(s,w\) it takes the value \(r+2(r+(r-s)(r-w)/(U-r)-U)\) by addition.
The normalized ratio of the images in the original order is \(\mu\).
This also specifies the correspondence on two-torsion used below.

Five edges force a triangle. Its directed ratios multiply to one.
For each row take all unordered triples with repetition of the orbit
functions. No product is identically one. Factoring the numerators
of their products minus one over \(\mathbb Q\) leaves only row two with
\[
              t=\pm2,\ \pm3,\ \pm1/2,\ \pm1/3 .
\]
Poles and zero or unit parameters throughout the row are excluded since
these vertices must be smooth. Normalize a mark of valency three to one
by common scaling, which gives a common twist on all edges. The other
three marks are distinct entries of this same orbit union, at least
two of their three pair ratios also in the union. Testing triples leaves
\(\{-3,-1/3,9\}\) and its inverse. Inverting all marks preserves the
family (6) by \(x\mapsto1/x\) and changing the multipliers, since
\(1/x\) and \(x\) have the same squareclass.

For \(1,-3,-1/3,9\) the four-cycle of edges \(13,23,14,24\) must
contribute. Their traces without multipliers at 11 are respectively
\(-4,-4,4,-4\). The multipliers \(dc_ic_j\) around the cycle have
square product. If one ramifies at 11 then all four must ramify,
since on prime-to-11 Tate modules the original curves have trivial
inertia and twisting acts by a scalar character. Remove a common
twist by 11 in that case. The product of traces still has negative
sign, precluding a single rational isogeny class. Thus at most four
edges contribute.

### Can the sextic contribute twice?

Suppose \(J(H)\) contributes twice to the class of even one edge.
Its two-torsion is rational in full. By the product argument write
\(J(H)\simeq F_1\times F_2\) as unpolarized varieties, with both
vertices full-two. The degree lattice from \(F_1\) has determinant
\(n=n(F_1,F_2)\in\{1,2,3,4\}\) by (5), and minimum at least two by
genus. The binary bound forces \(n\ge3\) and a vector of norm two.
For \(n=4\) reducing the second vector against this one gives a
diagonal form \(2I\), since \(2b-r^2=4,\ |r|\le1\). Yet in the product
basis the matrix has shape
\(\left(\begin{smallmatrix}a&4h\4h&4b\end{smallmatrix}\right)\)
by composition with the cyclic isogeny. Determinant four forces \(a\)
odd. Hence \(n=3\).

The degree-two map to \(F_1\) gives a rational involution \(\sigma\)
using a rational branch point. Its product with the hyperelliptic
involution gives the complementary genus-one quotient, since the signs
on the two differentials are exchanged. Write \(G\) for its Jacobian.
Both pullbacks are embeddings by ramification, so \(G[2]\) is rational.
The two elliptic subvarieties meet in their full two-torsion by the
norm argument of SP1. In product coordinates their maps on two-torsion
are binary columns using the three-isogeny to identify the two copies
of the common module. In fact \(G\) is isomorphic to \(F_1\) or
\(F_2\), the only full-two vertices, and every component map is an
integer multiple of the corresponding generator. A three-isogeny and
its dual act inversely on two-torsion. Equal images therefore give
identical nonzero columns under these identifications.

On the hyperelliptic line the induced involution has two rational fixed
points. Its fixed points are outside the branch set (at a branch a lift
would square to \(-1\) on the tangent), and the two lifts each fix a
pair by Riemann–Hurwitz, distinguishing the two fibres rationally.
Putting these at zero and infinity gives \(y^2=c\prod_{i=1}^3(x^2-r_i)\)
with rational square roots of the \(r_i\). The two elliptic cubics
use \(x^2,y\) and \(1/x^2,y/x^3\). Their roots \(r_i,1/r_i\) match in
the common two-torsion, since the pullbacks of differences between
roots are identical (and the three pair differences label the three
nonzero classes). If \(G\simeq F_1\) the identified roots would have
to be affinely related, impossible for reciprocal triples. Thus
\(G\simeq F_2\) and their matching is the three-isogeny's matching.

Order the roots so \((r_3-r_1)/(r_2-r_1)=\lambda\) with the matching
ratio \(\mu\) for the reciprocals, using the fourth row. Then
\[
 \frac{r_1}{r_3}=\frac{1-\mu}{1-\lambda}
   =\left(\frac{(t+1)(t+2)}{t(t-1)}\right)^2,\qquad
 \frac{r_2}{r_3}=\frac{\mu}{\lambda}
   =\left(\frac{(t+1)(2t+1)}{t-1}\right)^2 .
\]
So after scaling, the six branches are the two signs of each of the
displayed square roots and of one. Each edge in (7) is branched at
four of the six. Compare each of the 15 four-subsets' cross ratios
with the 12 orbit functions in row four. None of the 180 differences
vanishes identically or has a rational zero giving six distinct branches
and smooth cubics. This excludes the required edge and proves SP4.

## Replay and open construction

Run from the root with SageMath 10.9.

~~~sh
sage -python research/arithmetic/verify_six_prym.py
~~~

The [checker](verify_six_prym.py) uses exact arithmetic, including
rational roots of univariate polynomials with no height cutoff. It
checks (2) at the stated primes, the example's first-count failures,
the three-isogeny formulas, the triangle and signed-cycle tests,
180 deletions, 72 further comparisons in the rectangular family and
the two point orders. All assertions passed locally. The lattice,
descent and Jacobian arguments are written proofs awaiting independent
review.

The objective remains a positive-rank \(T/\mathbb Q\) and a double
cover with six copies of some \(E/\mathbb Q\) in its Prym. For genus
seven the next test is to take a rational three-isogeny between
full-two curves, allow **nontrivial** Galois action on \(P[2]\), and
match \(P[2]/D\) to a twelve-letter permutation module as in (1)
before testing the polarization. In genus nine, replacing zero and
infinity in (6) by a conjugate quadratic pair changes the edge
classification and the rationality of the sextic two-torsion. The
split calculation does not address that case. No infinitude at
rank six or general finiteness follows here.
