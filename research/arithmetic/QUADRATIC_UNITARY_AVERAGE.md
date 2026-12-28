# An upper bound for the mixed cubic moment by unitary averaging

Use the notation and the preprint inputs of the
[mixed moment reduction](QUADRATIC_MIXED_CUBIC_MOMENT.md). The group will be
\(H=\mathrm{PGU}(J)\) for the antidiagonal matrix \(J\) with entries 1
over \(E=\mathbf Q(\sqrt2)\). The quadratic space \(V\) consists of the
trace-zero self-adjoint endomorphisms, with \(q(Z)=-\mathrm{Tr}(Z^2)/2\).
Use the [fixed-group identification and Witt decomposition](QUADRATIC_MIXED_CUBIC_MOMENT.md#one-projective-unitary-group).

**Theorem (Unitary upper bound).**

For odd positive fundamental
discriminants \(1<D\le X\),
\[
 \limsup_{X\to\infty}\mathbf E_X M(D)M(8D)\le 1/36 .
\]
This is an internal written argument using the cited v1 preprint.
There is no matching lower bound here.

Hereafter [B](sources/bhargava-ternary-cubic-2612.02815v1.pdf) means
Bhargava, *Ternary cubic forms and the second moment of 3-torsion in
class groups of quadratic fields*, 2612.02815v1. We use its split
estimates only for their stated objects. In particular B, Theorem 6
does not count the Hermitian pencils. The strategy is to remove high
prime powers of the **mark** with the untwisted estimates before doing
orthogonal averaging. We can then treat a fixed finite set of places by
local sections, do the moving inert calculation at exponent one, and
omit the large-prime discriminant sieve by positivity.

## Cutting the level

Take a nonnegative smooth \(\Phi\) of compact support in \((0,\infty)\),
\(D\asymp Y^4\), and use the summands in \(T_R\) with the extra weight
\(\Phi(D/Y^4)\), without dividing by the family size. Write \(S(Y)\)
for this sum. Keep \(R,W,\Phi\) fixed until the end. On the support
\(c\asymp Y,\ x\asymp Y^2,\ |y|\asymp Y^3\). Take a fixed large \(P\),
then a fixed \(b\ge2\), and retain
\[
  v_p(c)< b\quad(p\le P),\qquad v_p(c)\le1\quad(p>P).
                                                               \tag{8}
\]
The cost divided by \(Y^4\) has limsup
\(O_{R,W,\Phi}((P^{-1}+\sum_{p\le P}p^{-b})^{1/2})\).

Indeed if \(N_D\) counts discarded marks in the support before the
multiplicity \(A\), then \(N_D\ll_R h(8D)\) by the primitive triangle
bound in (5) of the reduction. Use Cauchy–Schwarz with the second
moment of \(A\), then \(N_D^2\ll_R h(8D)N_D\).
For the unweighted sum of \(N_D\), the congruence count in the proof
of (6) costs \(O_R(Y^3)\) per \(c\), by covering the \(x,y\) intervals by
boxes modulo \(c^2\). Sum over the discarded multiples. For the weight
\(h(8D)-1\), apply B, Proposition 8, **at discriminant \(8D\)** with a
fixed nonnegative smooth majorant of the support in
\((8D/Y^4,c/Y,x/Y^2)\). B, Corollary 7 bounds the large squares. For
each remaining fixed prime apply B, Theorem 6 with \(p^b\mid c\),
dropping fundamentality. The local integral in B, §5.2 restricted
to \(e\ge b\) is \(O(p^{-b})\) times the unrestricted one, uniformly
by the geometric series there. These are iterated limits.

## The local lattices and their weights

Put \(\mathcal O=\mathbf Z[\sqrt2]\), \(S=\mathcal O^3\), and
\(L=V\cap\mathrm{End}_{\mathcal O}(S)\). At a finite prime write
\(K_p\) for the image of the isometries of \(S_p\). Every local or
global projective similitude lifts to an isometry. Indeed the
multiplier \(m\) satisfies \(N(\det g)=m^3\), so \(\det g/m\) has norm
\(m\). We use homothety classes of column lattices in split matrix
coordinates. Over a nonsplit place a unitary translate of \(S_p\)
is the unique self-dual representative of its homothety class.

For \(p>P\) and \(p\nmid c\) use \(L_p\) with weight one. At split
\(p\mid c,\ p>P\), project onto one component and use B, (10),
each lattice with weight one. In either case require a saturated
pair. The total weights at split primes dividing \(c\) are \(p^3-1\).
Here and below saturation means that the span of the given basis over
\(\mathbf Z_p\) is primitive in the indicated lattice.

At inert \(p\mid c,\ p>P\), put \(O=\mathcal O_p\), \(k=O/pO\).
Choose an isotropic line in \(S_p/pS_p\) and take \(T\) to be the
inverse image of its perpendicular plane. There is a basis of \(S_p\)
with Gram matrix \(1\perp J_2\), where \(J_2\) is the antidiagonal
matrix of size two with entries 1, in which
\[
   T=\langle e_1,e_2,p e_3\rangle .
\]
Indeed lift the line to a primitive null vector by smooth lifting,
split off a hyperbolic plane and normalize the remaining unit using
the unramified norm. In this basis of **\(T\)** take the self-adjoint
part for \(1\perp pJ_2\) of the traceless graph
\[
 \begin{pmatrix}a&r\\p^{-1}v&B_0\end{pmatrix},\qquad
 v\equiv \kappa J' r^t\bmod p,\qquad
 J'=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\qquad
 \kappa\bar\kappa=1\text{ in }k.                              \tag{9}
\]
All blocks before the displayed denominator are integral. Take all
\(p+1\) values of \(\kappa\), give each weight \(1/(p+1)\), and
require a saturated pair. There are \(p^3+1\) lines, by counting
in the chart with last coordinate 1 using the trace map, plus the
point at infinity. Thus the total weight is \(p^3+1\). These weighted
families are \(K_p\)-invariant.

Here is the verification of the graph rule. Over the unramified
extension the local proof of B, Proposition 10 works with uniformizer
\(p\) and residue field \(k\). More explicitly, the discriminant has
valuation 0 or 1, so the index-square test makes the cubic order
maximal. The trace-dual normal form and the graph equations (14)–(16)
are unchanged. In the unramified cubic cases the cycle products are
realized by arbitrary unit ratios in the split case or the surjective
unit norm and Hilbert 90 for the unramified cubic field. For a linear
times quadratic algebra the three entries are given by the last
displayed construction on p. 16 of B. In the ramified case the
valuation alternatives there use only that the quadratic different is
generated by \(\sqrt D\) and that 2 is a unit. The input ideal test
persists under unramified extension by (7) of the reduction since
\(\sqrt2\) is a unit. In particular for each admissible rational pair
there is a **unique** column vertex and graph containing it. In fact
existence in some coordinates and integral transitivity follow from
that proof, and the geometric stabilizer is trivial by B, Lemma 9.
The vertex for exponent zero is characterized by ordinary integrality.

For a graph at \(T\) let \(T'\subset T\) be the sublattice of
colength one given by the kernel of its defining row modulo \(p\).
Conjugate transpose for the Hermitian form carries the vertex to
\((T')^\#\), where \(\#\) is Hermitian duality. In ordinary transpose
coordinates change the vertex by \(\mathrm{diag}(p^{-1},1,1)\).
The new upper row is \(v^t\) and the new lower numerator is \(r^t\),
so the new graph parameter is \(-1/\kappa\) before conjugation of
coefficients and transport by the Gram matrix. At exponent zero
the new vertex is \(T^\#\). Thus the graph of a self-adjoint pair is
stable. At exponent zero one can scale \(T\) to be self-dual, since
its Gram determinant has even valuation. At exponent one
\(T^\#\) is homothetic to \(T'\). If \(T^\#=p^jT'\), then
\(-v_p(\det h_T)=3j+1\), so \(j\) is odd. Scale to \(j=-1\).
The Gram exponents are then \(0,1,1\), and \(T'=pT^\#\).
Splitting off the unit line and reducing the other unimodular
binary block gives the form in (9). The row is forced by \(T'\).
Here \(v=J_2\bar r^t\) for a fixed matrix, and stability of the graph
is exactly \(\kappa\bar\kappa=1\). Indeed the interchange by
\(J_2\) contributes a second minus sign after transposition.
Explicitly \(\bar r_1=\kappa r_1,\ \bar r_2=-\kappa r_2\)
modulo \(p\). Changing the adapted basis
permutes these graphs by B, §4.2 and stability. Unramified descent
recovers the whole graph after tensoring its fixed lattice with \(O\)
(split into fixed and anti-fixed parts using the unit \(\sqrt2\)).
This also proves saturation and the integrality of \(c\det\) on the
lattice. Each such \(T\) has exactly \(p+1\) self-dual overlattices,
the isotropic lines of the hyperbolic plane \(T^\#/T\) with pairing
multiplied by \(p\). They are all isometric to \(S_p\). Conversely
each incidence with \(S_p\) occurs in (9). This proves the claimed
weight after unfolding over \(H(\mathbf Q_p)/K_p\), including the
case \(p\mid D\).

In particular, writing \(dh_p\) for an invariant measure, the integral
over \(H(\mathbf Q_p)\) of the weighted pair indicator on any required
fibre is \(\mathrm{vol}(K_p)\). The assertion at split places follows
directly from B, Proposition 10. At inert places the vertex argument
also shows that any element stabilizing a graph lattice preserves
its column vertex. For this last assertion one can work after scalar
extension, using a pair in the graph with unit discriminant. Such a
pair exists by taking a separable cubic, \(x_0=1\) and a square root of
\(4+Dc^2\) for exponent one, then using transitivity on graphs by
integral conjugation (the lower block determinant supplies every unit).
At exponent zero the assertion follows from elementary divisors.


At \(p\le P\) use the compact set of invariants with (8), integral
\(F\) of locally fundamental discriminant, odd at two, and the local
primitive ideal test on \(\beta\) in (3). The equation is
\(y^2=4x^3+8Dc^2\). At odd \(p\) the quadratic algebra for \(8D\)
has maximal basis from this discriminant (the factor 8 is a unit).
At two use \(1,\sqrt{2D}\). These tests extend to compact open
conditions on the invariant space. In a split quadratic algebra,
one component of \(\beta\) must be a unit and the other integral,
with the cube valuation automatic from the norm, allowing zero by
closure. In a field the valuation is zero or, for a ramified quadratic,
possibly three in uniformizer units. In all cases \(x,y\) are
integral. There is a local point throughout this set. At nonsplit
places use the anti-invariant Brauer argument of the reduction locally,
including \(x=0\) by B, Lemma 9, and the unique local similarity class.
At split places use B, Proposition 10 and compactness for the closure
(or approximate a zero component by varying \(x\) on the smooth
sheet with \(y\ne0\)). The quotient is an \(H\)-torsor since this
holds after splitting.

On a clopen partition choose continuous local sections by the
\(p\)-adic implicit function theorem. Over each piece take the
\(K_p\)-translates of the section, with weight one. This is compact
open in the pair space with parameter \(c\), by the torsor charts.
Average over \(\mathrm{SL}_2(\mathbf Z_p)\) on the two variables.
The resulting locally constant function still has orbital integral
\(\mathrm{vol}(K_p)\), since the invariant tests are unchanged.
All these tests are on a bounded enlargement of \(L_p\), with bounded
pair index in its saturation by compactness and independence. This
gives finite lattice data at fixed cutoffs. There is no assertion
of a finite list of column positions uniform in unrestricted \(v_p(c)\).

## Unfolding and the compact part

The finite adelic class set for the \(K_p\) is trivial. Glue the
local isometric images of \(S_p\) to a self-dual lattice over the PID
\(\mathcal O\) (round both coefficients to prove norm Euclideanity).
Take a primitive generator \(e\) on a rational null line and \(f\)
pairing to 1 with it. Their plane is unimodular, and the orthogonal
line has a generator of norm \(\pm1\), necessarily a unit of
\(\mathbf Z\). If the norm of \(f\) is odd add this generator.
Subtract a multiple of \(e\) to make \(f\) null, then normalize the
last sign by \(N(1+\sqrt2)=-1\). This also gives transitivity on
rational null lines. A rational isometry projectively in all \(K_p\)
can be made integral by a norm-one scalar. Indeed its image of \(S\)
is an ideal multiple of \(S\) of ideal norm one, and a generator has
norm \(\pm1\). Thus the arithmetic group \(\Gamma\) is the projective
image of the integral isometries.

Choose rational volume coordinates on \(V\), integral bases at all
sufficiently large primes. On independent isotropic pairs use
\[
 d\mu=\left|\frac{dU\,dV'}{dq(U)\,d(U,V')\,dq(V')}\right|
     = |c|^{-3}\,dh\,dF\,|dx/y| .                              \tag{10}
\]
Here \(V'\) denotes the second matrix and \((\, ,\, )\) is the polar
pairing. This **defines** the normalization of the rational group
differential \(dh\). Indeed B, Lemma 11 after scalar extension, with
\(x=2x_0,\ y=2\sqrt2\,y_0\), gives a constant invariant differential
on the group. The ratio descends over \(\mathbf Q\) by rationality,
and \(dx/y\) is a relative differential. At sufficiently large primes
these are unit changes of integral coordinates after unramified
splitting. In particular
\[
 \mathrm{vol}(K_p)=(1-p^{-2})(1-\chi_8(p)p^{-3})\qquad (p>P),
\]
where \(\chi_8(p)=(2/p)\). This follows by smooth lifting the unitary
group modulo its scalar torus, or the ordinary projective linear group
at split places. In the inert case an orthonormal basis is counted by
successively choosing norm-one vectors in dimensions \(3,2,1\),
with \(p^{n-1}(p^n-(-1)^n)\) choices in dimension \(n\) by the norm
fibres, and dividing by \(p+1\). Lifting is smooth by correcting
a Hermitian error by half of it.

The global normalization is
\[
       \mathrm{vol}_{dh_\infty}(H(\mathbf R)/\Gamma)
                  \prod_p\mathrm{vol}_{dh_p}(K_p)=1.             \tag{11}
\]
Indeed the Tamagawa number is one by
[Kottwitz's formula as stated by Gross after Theorem 2.1](https://people.math.harvard.edu/~gross/preprints/cusp.pdf#page=13).
For this absolutely simple adjoint group the dual center is the
cube roots of unity with the nontrivial diagram action by inversion,
so its fixed subgroup is trivial. This is where the split calculation
has a 3. We also use the simply connected Tamagawa theorem there and
[Kneser–Platonov strong approximation, Rapinchuk Theorem 3.1](https://uva.theopenscholar.com/files/andrei-rapinchuk/files/lyon.pdf#page=11)
away from infinity for \(\mathrm{SU}(J)\) and \(G=\mathrm{Spin}(q)\).
Both are absolutely almost simple simply connected with noncompact
real points.

Use oriented pairs modulo \(\mathrm{SL}_2(\mathbf Z)\), dividing the
sum by two. At infinity use a nonnegative test on their wedge as
in B, (38), with \(t=c/Y\). Its integral over \(H(\mathbf R)\) is
\[
 \Psi(d,t,u)=\Phi(d) R^{-2}
 W\left(u/(R^2\sqrt{8d}),t/(R^3(8d)^{1/4})\right),\quad
 d=D/Y^4,\quad u=x/Y^2.
\]
Indeed projection to one real embedding is the split action.
On the support the invariants at \(c=1\) range over a compact subset
of the smooth locus with \(y\ne0\), and the real stabilizer of the
wedge has order 3. Take smooth sections, compact group-coordinate
bumps of integral one averaged over the finite stabilizer, and a
partition of unity. This yields bounded smooth tests in a common
compact annulus, including both signs of \(y\).

On \(H(\mathbf R)/\Gamma\) integrate the plane sum with the above
finite weights, retaining only rational planes with irreducible
determinant and the desired fundamental \(D\). Each admissible
rational orbit has trivial stabilizer, by the non-Galois cubic and
B, Lemma 9. Its total finite weight modulo \(\Gamma\) is one.
In fact the integral over the finite adeles of the test along that
orbit divided by \(\prod_p\mathrm{vol}(K_p)\) is one by the local
calculations. Class number one identifies the cosets with translates
modulo \(\Gamma\). Unfolding the real translates now gives exactly
the retained sum with measure \(dh_\infty\), by the two orientations
and the marked bijection of the reduction. Use a fixed integer
enlargement \(L_p\mapsto m^{-1}L_p\) at \(p\le P\) containing the
supports. We call the global lattice assembled with these fixed factors
and the moving graph choices \(\Lambda\). Its polar integrality has
bounded denominators and its covolume is fixed.

For clarity we give details of the orthogonal averaging step. At
\(p>P\) each moving lattice is isometric to \(L_p\) by \(G(\mathbf Q_p)\).
Indeed its scalar extension is the orthogonal graph shear in B, §4.2,
so it is unimodular. Unimodular forms of the same determinant class
are isometric by finite-field classification and lifting at odd \(p\).
For a spin lift adjust determinant by an integral reflection and
the unit part of the spinor norm by two integral unit reflections
in a hyperbolic plane. Its valuation is even, as follows. At split primes the shear is unipotent. At inert
primes over the unramified quadratic the isometry is an integral
isometry composed with a conjugation and a shear, up to left or right
integral factors. Projective conjugation lifts to Spin since the
kernel of the simply connected cover has order three. The spinor norm
therefore has even valuation after extension, hence already over
\(\mathbf Q_p\). Integral isometries have unit spinor norm by
successively matching orthogonal unit vectors with reflections in
their sums or differences. This proves the assertion.

Strong approximation thus puts the lattices on the same real
congruence quotient for \(G\), with fixed level for the small-prime
tests. More explicitly take the finite spin translations and use a
rational element in their coset modulo the base compact subgroup,
with identity congruence at the small primes. The rational element
carries the base lattice to \(\Lambda\) with the required small-prime
marking. The \(H(\mathbf R)\)-orbits are closed by arithmeticity.
Their volumes are \(\gg_{P,b,\epsilon}c^{1-\epsilon}\).
Indeed the full rational stabilizer fixes the local column vertex
at every moving prime. At split primes dividing \(c\) it fixes also
the row modulo \(p\), recovered by the graph. At inert primes dividing
\(c\) its intersection with \(K_p\) fixes one of \(p^3+1\) lines, and
its index over that intersection is at most \(p+1\) by the self-dual
overlattice count. At small primes the lattice stabilizers in \(H\)
are fixed compact open groups and cost a bounded index. The index
inside \(\Gamma\) of the common stabilizer is at least the product
of the line counts (at split places \(p^2+p+1\)), by strong
approximation for \(\mathrm{SU}\). Special unitary transitivity follows
by the adapted bases above, correcting determinant on the unit line.
The reverse index is bounded by the product of the local reverse
indices, by injection on cosets. This proves the volume bound, also
on covers. Real stabilizers here are rational because the action is
a faithful closed rational embedding and the lattice is rational.


Apply [Einsiedler–Margulis–Venkatesh, §§1.2–1.3](https://arxiv.org/pdf/0708.4040#page=3).
The real \(H\) is connected without compact factors, with trivial
Lie centralizer and maximal connected in \(G(\mathbf R)\) by the
identical real representation and bracket calculation of B, §6.1.
It lifts to Spin by the same odd-kernel argument. Hence with volume
parameter \(c^{1/2}\) the intermediate orbit must be the whole
connected quotient for large \(c\). For each finite \(\Gamma\)-orbit
of choices, combining its translates of the fundamental domain gives
the closed-orbit probability integral times the orbit size, with the
constant weight of the choices. One can first pass to the common
finite-index subgroup preserving all markings. If the smaller marked
orbit covers the one on the congruence quotient, pushing its probability
forward gives the same probability. This uses the finite test only at
the fixed primes, where it is invariant by \(K_p\).

Let \(A_0\ge B_0\ge E_0\ge1\) be the first three inverse minima of
\(h\Lambda\), truncated below at one. Use the smooth height cutoff of
B, §6.3 at \(A_0\le c^\eta\), supported on \(A_0\le2c^\eta\). For
an upper bound drop all remaining global arithmetic restrictions
inside this cutoff. The Sobolev norm is \(O_{P,b}(c^{M\eta})\) for
fixed \(M\), since a reduced basis and inverse are polynomially bounded
in height and the count in its exterior square is polynomial.
Each nonprimitive wedge has bounded index on the support, with only
boundedly many sublattices per saturation. The finite functions
are of fixed level, with finitely many possibilities as \(c\) varies.
Thus for small fixed \(\eta>0\) the replacement by Haar probability
costs \(o(Y^4)\) after summation, since the total graph weight is
\(O(c^3)\). Enlarge the Haar integral by removing the cutoff.
The estimate needed on the discarded **closed-orbit** tail is
\[
  \mathbf E_{\Lambda,h}\#\{\text{retained planes in the annulus}\}
                 \mathbf1_{A_0>c^\eta}=o(1),                     \tag{12}
\]
where the indicator is inside the expectation and the graph weights
and real measure are normalized to probabilities. We prove it below,
uniformly under (8).

## A self-dual cubic lattice estimate

We give the local counting detail needed in both cusp estimates.
Over \(F=\mathbf Q_p\) with \(E_p/F\) a field let \(C\) be an étale
cubic \(F\)-algebra, \(S_C\) its maximal order, \(R_0\) an order
of index \(p^a\). We need monogenic orders, and at odd primes also
the orders with basis \(1,z,z^2/p\) when these are closed under
multiplication. Put \(B=CE_p=C\otimes_F E_p\), with maximal order
\(S_B\), and use a Hermitian pairing
\(\mathrm{Tr}_{B/E_p}(\gamma\bar x y)\), \(\gamma\in C^\times\).
For a fixed fractional \(S_B\)-ideal \(I\) the number of self-dual
\(R_0\mathcal O_p\)-stable lattices \(T\) with \(S_BT=I\) is
\[
                      \ll (1+a)^{O(1)}p^a .                    \tag{13}
\]
It is at most one for \(a=0\) and \(p\) odd. The constant is absolute.
At split primes use B, Lemma 18 on the first component, the second
being fixed by duality.

To prove (13), scale \(I\) to \(S_B\), absorbing the norm of the
generator into \(\gamma\). Use additive volume one on \(S_B\), and
write \(\mathrm{vol}(T)=p^{-2j}\). Then \(0\le j\le 3a+O(1)\),
since \(p^a S_C\subset R_0\) and \(S_C\mathcal O_p=S_B\) up to
bounded index at 2 only. The latter follows from the discriminant
of the tensor basis and the finitely many local cubic algebras at
2 (or the different bound from the derivative of an Eisenstein
polynomial of degree at most three). The dual of \(S_B\) is
\(\gamma^{-1}\mathfrak D_{B/E_p}^{-1}\), with \(\mathfrak D\)
the different. Comparing determinants gives
\[
 v_p(N_{C/F}\gamma)+v_p(\mathrm{disc}\, S_C)=-2j+O(1),
\]
with zero error away from 2. In particular \(j\) is fixed.

Integrate over \(\xi\in T\) which are units in every factor of
\(S_B\), allowing bounded valuations at 2. Their volume is
\(\gg p^{-2j}\). Indeed each projection contains a unit and a bad
residue has probability at most \(1/p^2\) for odd inert \(p\).
At two exclude membership in \(4S_B\) in each separate factor,
of probability at most \(1/4\) per factor by a surjective integral
coordinate. For fixed \(\xi\) the lattice
\(M=\xi R_0\mathcal O_p\) must be integral and contained in \(T\).
Its Gram matrix in the order basis \(r_i\) is
\[
   (\ell(r_i r_j)),\qquad \ell(r)=
        \mathrm{Tr}_{C/F}(\gamma\,\xi\bar\xi\,r).
\]
On the selected elements of \(S_B\), the pushforward to the three
coordinates \(\ell(r_i)\) has density \(\ll p^{a-2j}\) for additive
measure giving \(\mathbf Z_p^3\) volume one. In fact on units the
norm to \(S_C\) has bounded density by multiplicative Haar measure
and unit norm surjectivity in the unramified or split factors. At 2
the unit norms contain squares and the valuation choices and their
volume changes are bounded. The trace map from \(S_C\) to these
coordinates has determinant of valuation
\(a+v_p(\mathrm{disc}\,S_C)+v_p(N\gamma)\). We may integrate over
all integral functionals subject to the following elementary bounds.

Let the three Smith exponents of the integral Gram matrix over
\(\mathbf Z_p\) be \(f\le g\le l\). Their sum is \(2(a-j)+O(1)\)
by the determinant formula for \(M\). The measure of such functionals
is at most \(p^{-3f-(g-f)}\). Indeed divide out \(p^f\). If \(g>f\),
the primitive matrix is rank one modulo \(p^{g-f}\) in the sense
of all minors of size two. Its first row is primitive since it lists
the functional, so its first entry is a unit by symmetry and the
minors. After normalizing that entry to 1, the functional is
multiplicative modulo \(p^{g-f}\). In a power basis the value on
\(z^2\) is forced by the value on \(z\). In the second kind of
basis \(x=\ell(z),y=\ell(z^2/p)\) in normalized coordinates must
satisfy \(x^2=py\bmod p^{g-f}\), with at most \(p^{g-f}\) solutions
since \(p\mid x\).

We detail the bound for self-dual overlattices of \(M\), without
requiring stability in this step. It is
\[
                      \ll (1+l)^{O(1)}p^{2f+g}.                \tag{14}
\]
Diagonalize the symmetric Gram matrix over \(\mathbf Z_p\) at odd
primes. At 2 one may replace \(M\) by a sublattice of bounded index
with orthogonal basis, which changes Smith exponents by \(O(1)\).
Indeed a primitive basis vector or a sum of two has norm of valuation
at most one above the least entry valuation. Project the remaining
basis vectors orthogonally after doubling them and repeat.
Put \(\rho=e(E_p/F)\), let \(\pi\) be a uniformizer, and use lengths
over \(\mathcal O_p\). The discriminant module \(M^\#/M\) has three
orthogonal cyclic summands of lengths \((F_1,G_1,L_1)=\rho(f,g,l)\)
in tuple notation, up to the bounded adjustment at 2.

A self-annihilating subgroup (always an \(\mathcal O_p\)-module)
meets the first summand in a unique subgroup of some length \(i\).
Quotient its perpendicular by that subgroup. The remaining first
summand has length \(s=F_1-2i\), and the new subgroup projects onto
it by self-duality. Its intersection \(K\) with the other two has
length \((G_1+L_1-s)/2\). The remaining data are an anti-isometry
of the first summand with \(K^\perp/K\) in the last two, by the
graph description of a maximal isotropic subgroup with zero first
intersection. There are \(O(p^{s/\rho})\) such maps since the ratio
of two is a norm-one unit modulo \(\pi^s\).

If \(K\) projects to length \(i'\) on the middle summand and meets
the last in length \(j'\), then \(i'+j'=(G_1+L_1-s)/2\). A fixed
generator of the projection lifts to the last summand modulo that
intersection, in its perpendicular quotient of length
\(m'=L_1-2j'=2i'-G_1+s\le G_1+s\). Its norm is prescribed modulo
integral values. This costs \(O(p^{m'/\rho})\) choices. Indeed in a
cyclic quotient the condition fixes \(v\bar v\) modulo \(\pi^{m'}\)
for \(v\bmod\pi^{m'}\). For zero norm this follows by divisibility,
and otherwise the valuation of \(v\) is determined. Removing it
reduces to the unit count, with the free top digits restoring the
same bound. The unit count follows from the unit norm image above
and \(\pi^m\mathcal O_p\cap F=p^{\lceil m/\rho\rceil}\mathbf Z_p\).
This proves (14) by summing the polynomially many lengths. Combining
(14) with the functional measure cancels \(p^{2f+g}\). Dividing
the resulting integral by the lower volume per \(T\) proves (13).


## Short vectors

Write \(n=\prod_{p>P,\ p\mid c}p\asymp_{P,b}c\). In the rest of the
proof constants may depend on the fixed cutoffs. For \(U_0\ge1\)
we claim the following estimate with the polynomial height
truncation specified below, setting the count to zero outside it.
\[
 \mathbf E_{\Lambda,h}\#\{0\ne Z\in\Lambda:q(Z)=0,\
        \|hZ\|\le U_0^{-1}\}
 \ll_\epsilon c^\epsilon(U_0^{-6}+c^{-1}U_0^{-2}).              \tag{15}
\]
Here \(h\) acts by conjugation. Clear the fixed small denominators
and write \(mZ=(u/d)A\), \(A\in L\) primitive, \(u,d>0\) coprime,
\(d\mid n\). At each \(p\mid d\) classify \(A\bmod p\) by matrix
rank over the splitting ring (one component at split primes).
Let \(d_1\) be the product for rank one and \(d_2\) for rank two.
Then \(d_1\mid A^2\), by the adjugate formula. The probability of
containment for these data is
\[
                   \ll_\epsilon c^\epsilon
                       \frac{(u,n)}{n\,d^2d_2}.                 \tag{16}
\]
For split primes this is B, Lemma 16 at exponent one. For inert
primes, in the \(S_p\)-basis ordered \(2,1,3\) from (9), \(pZ\)
reduces to a strictly upper triangular matrix with simple upper
entries \(-\kappa r_2,r_2\). This follows by conjugating from \(T\)
by \(\mathrm{diag}(1,1,p)\) before reordering. In rank two the flag
and \(\kappa\) are recovered, costing \(O(p^{-4})\). In rank one
only the extreme upper entry survives, so the image determines
the line, costing \(O(p^{-3})\). For \(p\nmid ud\) the extreme
lower entry of \(A\) must vanish modulo \(p\). This says
\(h_J(v,Av)=0\) on the chosen null line \(v\), where \(h_J\)
denotes the Hermitian pairing. This condition costs \(O(1/p)\).
In the affine chart with last coordinate 1 parametrize the middle
coordinate by two ground-field coordinates and the first by minus
half its norm plus a trace-zero element. The polynomial has degree
at most four and is nonzero. After splitting, its identical vanishing
would give \(wAv=0\) whenever \(wv=0\) for a row and column, by
density of the chart, forcing \(A\) scalar. Trace and primitivity
exclude this. Polynomial root counting proves (16).

Here is the integral over \(h\) for fixed \(N=\det A\ne0\) in
the ball of radius \(B=md/(uU_0)\), with \(d_1\mid A^2\). It is
\[
                     \ll_\epsilon (2|N|)^\epsilon B^3/d_1 .     \tag{17}
\]
We include the global class accounting, since simply counting all
lattices over \(E\) loses a power. Set \(C=\mathbf Q[z]/(z^3-N)\),
\(B'=CE\), \(R_0=\mathbf Z+\mathbf Zz+\mathbf Z z^2/d_1\).
Here \(d_1^2\mid N\) by the minors. The discriminant of the order is
\(-27N^2/d_1^2\). The rank-one \(B'\)-module description identifies
\(A\) with multiplication by \(z\), the form with the trace pairing
of (13) for some \(\gamma\in C^\times\), and the column lattice
with a self-dual stable \(T\). Indeed self-adjointness moves elements
of \(C\) between arguments and the trace pairing is perfect over
the fields. Two identifications differ by \(B'^\times\) acting on
the lattice and inversely by norm on the coefficient. Thus counting
these data up to that action bounds integral conjugacy classes.

Let \(I=S_{B'}T\) for the maximal order \(S_{B'}\). The ideal
\[
                 \gamma I\bar I\,\mathfrak D_{B'/E}
\]
has \(O_\epsilon((2|N|)^\epsilon)\) possibilities. In fact
\(I^\#\subset T\subset I\) and a fixed multiple of
\([S_C:R_0]I\) lies in \(T\) by stability, with the fixed factor
needed only at 2. Dualizing bounds the elementary divisors between
\(I^\#\) and \(I\) by the square of this multiplier. The divisor
bound gives the claim. For each such ideal the norm class of \(I\)
in \(\mathrm{Cl}(C)\) is prescribed, by dividing two such equalities
and using injectivity of extension on fractional ideals. The ideal
class norm has index bounded by 4, by
[Milne, V, Theorem 3.5](sources/milne-cft403.pdf#page=158)
on each quadratic field extension of the factors, passing from ray
to ordinary classes. Thus there are \(O(h_{B'}/h_C)\) choices up to
scaling, using products for étale algebras. For fixed \(I\) the
remaining unit ambiguity of \(\gamma\) modulo unit norms is bounded
since norms contain squares. For each choice apply (13) at all
places to bound the number of lattices by
\(\ll_\epsilon (2|N|)^\epsilon [S_C:R_0]\).

In summing stabilizer volumes this last count is taken **before**
dividing by norm-one units. In the real centralizer, the norm-one
units of the maximal order modulo the norm-one units of \(E\)
have covolume \(O(\mathrm{Reg}_{B'}/\mathrm{Reg}_C)\) in logarithmic
and angular coordinates. Indeed on logarithms the unit norm has
image of bounded index since it contains squares. Its fixed linear
map adds the two places over each place of \(C\). Kernel covolume
is therefore comparable to the indicated ratio by projecting a
lattice basis, with bounded corrections for roots of unity.
Quotienting by the fixed central direction removes a fixed period.
This applies also when \(N\) is a cube, where
\(C=\mathbf Q\times\mathbf Q(\sqrt{-3})\), and the norm-one
units still span the noncompact direction after quotient. Passing
to units preserving \(T\) multiplies the bound by at most their
orbit size on the lattices. Unfolding the classes thus costs in all
\[
 \ll_\epsilon (2|N|)^\epsilon
  \frac{h_{B'}\mathrm{Reg}_{B'}}{h_C\mathrm{Reg}_C}[S_C:R_0]
 \ll_\epsilon (2|N|)^\epsilon |N|/d_1 .
\]
For the last step use [bounded-degree Brauer–Siegel, stated in
Griffon, Theorem 1.1](https://arxiv.org/pdf/1612.08721#page=1)
on the fields, \(|\mathrm{disc}\, B'|\ll|\mathrm{disc}\, C|^2\)
by the tensor basis, and the order discriminant. Bounded discriminants
cost a constant. The real orbital integral is \(O(B^3/|N|)\) by
B, §8.2.2, (25) and the Vandermonde disintegration, since the real
action is the identical split action. This proves (17).

For nilpotents the corresponding integrated bounds are
\[
       \ll_\epsilon c^\epsilon B^3/d_1\quad(\text{rank two}),
       \qquad \ll B^2\quad(\text{rank one}),                    \tag{18}
\]
where in rank two we retain a polynomial cutoff on the content of
\(A^2\) and \(u\). We explain the cutoff and its use below.
Unfold the unique null line \(\ker A\) in rank two and
\(\mathrm{im}\,A\) in rank one. Self-adjointness gives the other
member of the flag by perpendicularity. For the standard flag the
matrix has upper entries \(a,\bar a\) in positions \(12,23\) and
\(b'\in\mathbf Z\) in position 13, with \(a\in\mathcal O\).
The unfolded real group coordinates are orthogonal, positive
diagonal and upper unipotent, as in B, §8.3. With simple diagonal
ratios \(r,s\) the density is a constant times
\((rs)^2d^\times r\,d^\times s\) times Lebesgue measure on
the unipotent. Integral unipotents have entries \(w,-\bar w\)
and upper corner of trace \(-Nw\). They contain a full lattice
in the two simple coordinates (use \(w\in2\mathcal O\)) and a
central period \(\sqrt2\). Diagonals
\((\epsilon,1,\bar\epsilon^{-1})\) for a positive norm-one unit
give a compact log interval for \(r/s\) at fixed \(rs\).

If \(a=0\), primitivity gives \(b'=\pm1\), and \(rs\ll B\) proves
the second bound. Otherwise sum \(a\) modulo the indicated unit
action, unfolding the ratio interval to the whole positive axis.
For each fixed pair of simple unipotent coordinates integrate after
summing \(b'\), using the average over their period parallelogram.
The shift \(n_{12}\bar a-n_{23}a\) is a nonzero real linear functional
integral on the period lattice, hence uniform modulo 1. This gives
\(O(B/(rs))\). The two remaining restrictions
\(r|a|,s|\bar a|\ll B\) give \(O(B^3/|Na|)\) after integration.
The content of \(A^2\) is \(|Na|\), divisible by \(d_1\). There
are divisor-boundedly many unit orbits for each absolute norm by
ideal factorization, giving (18) up to the polynomial cutoff.

For (15) choose any measurable representatives of the real quotient
and take the determinant-one real lift, acting on the two embeddings
by the first component and its Hermitian contragredient. Require that
the first minimum of \(hS\) in both real embeddings together be at
least \(c^{-K}\), for a sufficiently large fixed \(K\). This
truncation may depend on the representatives. The upper estimates
after unfolding drop it, and it includes every contributing plane
for every choice of representatives. Indeed a reduced basis of the plane
has lengths \(\asymp J_0^{-1},\asymp J_0\) with
\(1\le J_0\ll c^{1/3}\), since \(c\det\) is integral and nonzero
on its first vector. A very short nonzero \(v\in hS\) has norm
zero by integrality. For either basis matrix \(Z'\) in real coordinates,
\(mcZ'\) preserves \(hS\). Thus the pairings of \(v\) with \(mcZ'v\)
and of \(mcZ'v\) with itself vanish by smallness. Over \(E\) the
Hermitian Witt index is one, so both matrices preserve the resulting
line, contradicting irreducibility even over the quadratic extension.
On this truncation a reduced \(\mathbf Z\)-basis of \(hS\) and inverse
have polynomial size by fixed covolume. Therefore every nonzero
integral endomorphism in these coordinates has norm at least
\(c^{-O(1)}\). Apply this also to \(A^2/\mathrm{cont}(A^2)\)
when \(A^2\ne0\), using \(\|h(A^2)\|\ll (md/u)^2\).
This bounds \(A_0,u\) and the nonzero content of
\(A^2\) by fixed powers of \(c\) in the ranges in use, using
\(d\le c\). The cutoff on \(u\) is used only for vectors of length
at most a fixed constant.

Finally there are \(O(cU_0^{-3})\) possible nonzero determinants of
\(Z\) since \(c\det Z\) is integral up to fixed factors. Each fixes
\(N\) for fixed \(u,d\). Multiply (16) and (17) or (18), using
\(d=d_1d_2\). In rank one \(d_2=1\). Sum over divisors and over
\(u\), using \((u,n)\le u\) and the polynomial cutoff. This gives
(15) with the stated truncation.


## Short three-planes

For a primitive oriented isotropic three-vector \(w=X_1\wedge X_2
\wedge X_3\) of \(\Lambda\) put
\[
  \theta=\mathrm{Tr}([X_1,X_2]X_3),\quad
  A_w=\sum_{\mathrm{cyc}}[X_1,X_2]X_3-\theta I,\quad
  d_w=\det A_w,\quad \Delta_w=27d_w-8\theta^3 .
\]
Below write \(\Delta'\) for \(\Delta_w\) to avoid confusion with
\(8D\). All three scalars lie in \(\sqrt2\,\mathbf Q\), since reversing
the alternating triple negates it, so \(A_w\) is skew-adjoint.
We claim for \(U_0\ge1\)
\[
 \mathbf E_{\Lambda,h}\#\{w:d_w\Delta'\ne0,\
               \|hw\|\le U_0^{-1}\}
                \ll_\epsilon c^\epsilon U_0^{-3}.               \tag{19}
\]
If \(d_w\Delta'=0\) and the three-space contains a retained plane,
then \(U_0\ll_{P,b}1\) whenever \(\|hw\|\le U_0^{-1}\).

We specify the descent and counting details of B, §§9–10 needed for
these claims. Work over \(E(\omega)\) with \(\omega\) a primitive
cube root of unity. By B, Lemma 20 the injective linear tensor map
on three-vectors sends \(w\) to \(u_1\otimes u_2\), primitive factors
up to a scalar at each local place. Its products satisfy
\[
 q(u_i)=0,\quad\mathrm{Tr}(u_1u_2)=\theta,\quad
 u_1u_2=\theta I/3-\omega A_w/2,\quad
 u_2u_1=\theta I/3-\omega^2 A_w/2,\quad
 \det u_1\det u_2=-\Delta'/216 .
\]
Conjugating \(\omega\) exchanges the two factors. The semilinear
Hermitian adjoint fixing \(\omega\) exchanges the two lines as well.
Indeed reversing matrix products interchanges left and right Okubo
multiplication, hence sends \(L_X R_Y L_Z\) to \(R_X L_Y R_Z\)
on self-adjoint inputs, the negative trace transpose by alternation.
This gives a descended two-dimensional span on the regular locus.
The fixed left inverse in B, Lemma 20 bounds all tensor content
losses at fixed exceptional primes, included in \(P\).

For the exceptional assertion one may work **over \(E\)** in B,
§9.2 with the following qualifications. The binary restriction stays
irreducible and has nonsquare discriminant there since \(D\) is
odd squarefree \(>1\). If \(d_w\ne0,\Delta'=0\), the two cyclic
eigenlines of conjugation by \(A_w\) are interchanged over
\(E(\omega)/E\). As one consists of singular matrices, both do, so
the fixed coordinate divides the cubic. If \(d_w=0\) and either
\(A_w=0\) or \(\theta=0\), the nilpotent and Hessian computations
of B, (31)–(32) show the Hessian is proportional to the cubic.
Indeed at \(\theta=0\) the two nilpotent spinors commute up to a
cube root and are simultaneously strictly triangular. Their product,
if nonzero, is supported at \(13\), and the Okubo annihilator
equation forces entry \(31\) of every member to vanish. The ternary
normal form in B, §9.2 now gives either three independent linear
factors with square discriminant on separable binary sections, or
a cone with a unique vertex line. In the latter case the vertex
generator \(Z\) can be taken rational in \(V\), by uniqueness.
Its square is self-adjoint, traceless, isotropic and perpendicular
to the three-space, hence belongs to it by Witt index **over
\(\mathbf Q\)**. If nonzero it would be a second singular point
of rank one. Thus \(Z\) has rank one, and the final common invariant
subspace argument on p. 32 of B applies over \(E\).
In the remaining case \(A_w\) is nonzero nilpotent and \(\theta\ne0\).
The spinors preserve its distinguished line by the product identities,
so their determinants are cubes in \(E(\omega)\). At moving primes
the two determinant valuations are each at least \(-1\) before
redistributing scalar content, by the rank-one shear of B, Lemma 20
in the graph coordinates over the unramified splitting ring.
Conjugating from \(T\) does not change determinants. As explained
next, one takes primitive factors **before** the shear, so the cube
property forces both valuations nonnegative. At all fixed primes
the denominator loss is bounded. Thus \(\Delta'=-8\theta^3\)
has bounded denominator, proving the assertion since
\(|\theta|\ll\|hw\|\).

For (19) write \(w_0=m_0 w\) for the positive rational multiple
primitive in \(\bigwedge^3 L\), and subscript its invariants by 0.
At a moving prime \(p\mid n\) put
\[
    \ell=v_p(m_0),\qquad t=-v_p(\theta),\qquad v=-v_p(\Delta'),
\]
omitting \(t\) for \(\theta=0\). For valuations of the scalars use
either splitting embedding. Over the unramified splitting ring take
a basis of the saturated three-lattice in graph coordinates and
undo the shear. The resulting primitive wedge has a primitive
tensor, by the integral left inverse, with two primitive factors by
Smith reduction. Restoring the shear applies the same graph with
parameter multiplied respectively by \(\omega,\omega^2\) to the
factors, in some order, by B, Lemma 20. Then change from the column
vertex to \(S_p\). If the two resulting minimum entry valuations
are \(-\ell_i\), then
\[
     \ell_i\le1,\qquad \ell=\ell_1+\ell_2,\qquad
     t\le\ell,\qquad v\le\ell .                                \tag{20}
\]
Indeed in split coordinates only one column acquires denominators.
In inert coordinates the same explicit basis change as for (16)
puts the reduction after multiplying by \(p\) in the form
\[
      \begin{pmatrix}0&-\omega^j\kappa r_2&*\\
                       0&0&r_2\\0&0&0\end{pmatrix}
\]
for each factor, now over the splitting ring. Determinants have
valuation at least \(-1\) by the rank-one update. When a factor
is integral in \(S_p\) its determinant valuation is at least
\(-3\ell_i\). This proves (20) by taking contents, trace and product.
The \(\ell_i\) are also bounded below by an absolute constant
from the inverse changes. At fixed primes \(m_0\) has bounded
valuation by comparison of lattices.

For a fixed \(w_0\), if \(\ell>0\) the probability of the indicated
local event is \(O(p^{-3})\). In the split case a factor with
\(\ell_i=1\) recovers the row and parameter by B, (36).
In the inert case its primitive reduction recovers the line by
its image in rank one or its kernel in rank two, exactly as for
(16). Rank two recovers the parameter as well, giving \(O(p^{-4})\).
The reductions are fixed up to units by \(w_0\), since a primitive
rank-one tensor determines its primitive factors up to units.
For \(\ell=2\), unless we have the \(p^{-4}\) bound, both primitive
factors have a common row modulo \(p\). This follows from the
extreme upper entry in the inert case and the defining row in
the split case.

For completeness we justify the class bounds for \(w_0\). The
geometric orbit and its cyclic stabilizer of order three are as in
B, §10.1 by scalar extension. Rational classes for these invariants
number \(O_\epsilon(c^\epsilon)\). Indeed their cocycles restrict
over \(E\) to characters of the constant cyclic group generated by
the class of \(A_{w_0}\). Restriction is injective on cohomology by
coprimality with two (or average a cocycle on the order-two quotient).
The integral eigenbasis argument of B, §10.1 applies over \(E\)
away from \(6d_0\Delta_0\). There \(A_{w_0}\) splits with distinct
residual eigenvalues over unramified integers, the three-space splits
by the three characters and its cyclic entries are units by the
determinant product. The required cube roots of units are unramified.
Thus the characters are unramified off these primes. By Milne,
V.3.5 and the ray group description, the class number one of \(E\)
bounds the number by the product of the local unit cube indices,
at most three per place away from 3 and bounded at 3. All scalar
numerators and denominators have polynomial size by (20),
integrality elsewhere up to fixed factors, and the real bounds
\(|\theta|\ll U_0^{-1},\ |d_w|,|\Delta'|\ll U_0^{-3}\). This
gives the claimed divisor bound.

In one rational orbit the count of integral translates modulo
\(\Gamma\) is bounded by the product of the numbers of local
column choices, counting conjugators before quotient by the finite
stabilizer. For each prime the bound, up to polynomial factors
in \(1+v_p(d_0\Delta_0)\) and fixed losses at small primes, is
\[
               p^{\lfloor\min(3v_p\theta_0,v_p\Delta_0)/2\rfloor-g},
                                                                  \tag{21}
\]
where \(g=1\) when the common row above is imposed, zero otherwise.
It is one when \(d_0\Delta_0\) is a unit outside the fixed primes.
At split places this is B, Lemma 21. At nonsplit places we detail
the changes.

Fix the content of the transported tensor (bounded, zero away from
fixed primes), then the relative scaling valuations of its factors
making both integral primitive after extracting the content.
There are polynomially many choices by the determinant product.
For fixed scaling the formal span of these two generators over
the local splitting ring has the descent action by permutation
and units, since adjoints and field automorphisms preserve the
primitive matrix lattice for any admissible self-dual column lattice.
Choose a local self-adjoint combination \(Z\) integral on every such
lattice with
\[
        v_p(\mathrm{disc}(\mathrm{char}\,Z))
               \le\min(3v_p\theta_0,v_p\Delta_0)+O(1).
\]
Indeed the binary discriminant polynomial of the combination
\(a_1u_1+a_2u_2\) is
\(4a_1^3a_2^3\mathrm{Tr}(u_1u_2)^3
 -27(a_1^3\det u_1+a_2^3\det u_2)^2\)
for the rescaled factors, by B, (34). Its two pure coefficients
and the middle coefficient give the bound on its content.
An integral descended basis costs only bounded denominators. To
see this, sum the Galois translates of each generator multiplied
by elements of an integral basis of the splitting field. Inverting
the embedding matrix recovers each generator, with unit determinant
loss at unramified places. Select two sums by minors and interpolate
on \(\{0,\ldots,6\}^2\). All losses vanish for sufficiently large
primes.

The common row gives integral \(Z^2/p\) since all minors of size
two vanish modulo \(p\) and \(Z\) is traceless. For \(g=1\) the
order spanned by \(1,Z,Z^2/p\) is closed since \(p\mid q(Z)\)
and \(p^2\mid\det Z\). For \(g=0\) use the power basis. Its
index exponent in the maximal cubic order is bounded by the
exponent in (21) up to fixed losses. The rank-one module pairing
is as in (13). Only polynomially many extended ideals \(I\) occur.
Indeed the nine products \(u_1^i A_{w_0}^j\), \(0\le i,j\le2\),
span a matrix lattice of index valuation \(O(1+v_p(d_0\Delta_0))\)
in every endomorphism order after extension. This follows by the
three Vandermonde blocks of B, Lemma 21, whose determinant is a
constant times \((\det u_1)^3 d_0^3\). The elementary divisor
differences between two column lattices are thus bounded by this
valuation, and self-duality fixes their sum. Extending to the
maximal order leaves at most six ideal exponents in these bounded
intervals. If the determinant is a unit the endomorphism orders
coincide. Applying (13) proves (21).


The real integral per regular orbit is
\(O_\epsilon(c^\epsilon(U_0^3|\Delta'|)^{-1/2})\) by B, §10.3,
(37). Its argument uses the real split matrices, complex conjugation
on \(\omega\) and polynomial lower bounds on nonzero invariants.
Here those follow from bounded denominators times powers of \(c\).
One can start at any point in the ball if the intersection is nonempty.
The tensor then bounds both conjugate factors after balancing, and
the determinant of the nine products bounds the centralizer ranges
as there.

Fix the exponents at moving primes and put
\(D_1=\prod p^t,\ D_2=\prod p^v\) there. The spacings for
\(\theta,\Delta'\) are at least constant multiples of \(1/D_1,1/D_2\)
by dividing by \(\sqrt2\) and clearing fixed denominators. Away from
the level (21) costs at most the largest square divisor's square
root in the nonzero integer proportional to \(D_2\Delta'\), times
\(O_\epsilon(c^\epsilon)\). The sum of this weight through \(N\)
is \(O(N\log(2N))\) by summing \(j\) over \(j^2\mid n'\).
Partial summation with (37) of B gives a total
\(O_\epsilon(c^\epsilon D_2 U_0^{-3})\). Nonzero \(\theta\) costs
\(O(D_1/U_0)\), and \(\theta=0\) one choice. The remaining exponent
at a moving prime including spacings is bounded by
\[
 t+v+\left\lfloor(3\ell-\max(3t,v))/2\right\rfloor
          -\begin{cases}0&\ell\le0,\\3&\ell=1,\\4&\ell=2.\end{cases}
\]
The last saving includes \(g\) from (21). For \(\ell>0\) the
unrounded expression is at most \(\ell/3\), by maximizing in \(t\)
at \(v/3\) and using (20). Thus the integer exponent is nonpositive.
For \(\ell\le0\) use \(t,v\le\ell\). At \(\theta=0\) omit \(t\)
and use \(v\) in the maximum, again giving at most zero. Positive
exponents and local polynomial factors cost divisor powers. Negative
exponents have product of absolute prime powers polynomial in \(c\)
by the height bounds, giving \(O_\epsilon(c^\epsilon)\) choices by
inserting an arbitrarily small inverse power of this product and
using \(\prod_{p\mid n}(1-p^{-\epsilon})^{-1}\ll_\epsilon c^\epsilon\).
This proves (19).

## Finishing the cusp bound

Here is why B, §7 works with this quadratic lattice. Polar
determinants and denominators are bounded, also on the orthogonal
quotients by primitive null sublattices. First scale the form
by a fixed integer for integrality. In a basis starting with a
primitive null vector, take a basis of its perpendicular modulo
the vector and a last vector pairing by the positive generator
\(r\). The absolute determinant is \(r^2\) times that of the
quotient. Repeating gives bounded determinants and rational Witt
indices reduced by the number of steps. The induced polar forms
in Euclidean quotient metrics have uniformly bounded norms and
inverses by compactness of the real isotropic Grassmannians.
Thus duality gives successive minima comparable to
\(A_0^{-1},B_0^{-1},E_0^{-1},1,1,E_0,B_0,A_0\). Four very short
vectors would span a forbidden totally isotropic four-space.

The isotropic lattice count in B, Lemma 15 in ranks \(k=4,6,8\)
is \(O_\epsilon(J_0^{k-2+\epsilon})\) here when the inverse first
minimum \(a\) truncated at one is \(O(J_0)\). Take a primitive null
vector of length \(\asymp1/a\), using a shortest vector for large
\(a\) and a bounded reduced Gram matrix otherwise. Split a rational
hyperbolic plane through it using a partner pairing to 1, making
the partner null by subtraction. All denominators are bounded by
the determinant argument above. Projection along this plane involves
only the two pairings and the two vectors, so the projected
coordinates lie in a bounded enlargement of the perpendicular
quotient lattice. That quotient has first minimum \(\gg1/a\) by
reducing lifts along the short vector, and last minimum \(O(a)\)
by transference. At fixed nonzero pairing \(v\), \(|v|\ll J_0/a\),
the transverse coordinates lie in a translate of a ball of radius
\(O(J_0)\) by projecting differences. They determine the last
unknown coordinate by isotropy, and after clearing fixed factors
their quadratic value vanishes modulo \(|v|\). In dimension \(m'=k-2\)
there are \(O_\epsilon(M^{m'-1+\epsilon})\) such residues modulo
\(M\). Indeed at good primes use smooth lifting for primitive
zeros and divide imprimitive vectors by \(p\) as in B, Lemma 15.
At each bad prime the gradient valuation at a primitive vector
is bounded by the determinant valuation \(b'\). In a fixed class
modulo \(p^{b'+1}\) choose a derivative of minimal valuation.
With all other coordinates fixed two roots in that class coincide
modulo \(p^{j-b'}\) for modulus \(p^j\), by differencing. Thus the
primitive bound has a fixed constant there, and summing over content
costs at most \(j+1\) times that constant. This proves the residue
bound. Counting cells per residue gives \(O((J_0/|v|)^{m'})\)
since \(|v|a\ll J_0\), and summation proves the desired estimate.
For \(v=0\) induct on the quotient with \(O(aJ_0)\) lifts, ending
with the definite binary space. One can shrink \(\epsilon\)
throughout.

Now group the three minima and the reduced basis lengths
\(J_0^{-1},J_0\) dyadically, counting bounded index subplanes with
bounded multiplicity. Suppose \(k\) minima are shorter than
\(1/(K'J_0)\) for a sufficiently large constant \(K'\).
Both basis vectors are perpendicular to these directions.
For \(k=3\) they belong to the short three-space by Witt index.
Put \(U_0=A_0 B_0 E_0\). Its primitive wedge has size
\(\asymp U_0^{-1}\), and its exterior square permits \(O(U_0^2)\)
bounded two-vectors by a reduced basis. The exceptional case is
excluded at large height and (19) costs \(O_\epsilon(c^\epsilon/U_0)\).

For \(k\le2\), let \(P_k\) be the product of those inverse minima.
There are \(O(P_k/J_0^k)\) choices of first vector. In the
perpendicular quotient the inverse minimum is \(O(J_0)\) by
bounded orthogonality defect of a reduced basis. Each projected
second vector has \(O(P_k J_0^k)\) lifts. Divide by \(J_0^2\)
since adding multiples of the first gives that many bases in a
fixed enlargement. The preceding count gives
\(O_\epsilon(c^\epsilon P_k^2 J_0^{4-2k})\) planes. As in B, §7.3,
\(P_k J_0^{2-k}\ll A_0\min(A_0,c^{1/3})\). For \(k=2\) the two
orthogonal planes meet by Witt index, so the determinant is nonzero
on some direction of the short plane. Testing four fixed directions
in its reduced basis gives \(B_0\ll c^{1/3}\). For \(k=0,1\) use
\(J_0\ll\min(A_0,c^{1/3})\). A shortest vector is null at large
height, so (15) bounds the expected contribution by
\(O_\epsilon(c^\epsilon(A_0^{-2}+c^{-1/3}))\). The polynomial
truncation permits only \(O(\log^4(2c))\) ranges. Choosing
\(\epsilon\) small compared with \(\eta\) proves (12).


## The constant

For the Haar integral use B, §6.2 with \(G=\mathrm{Spin}(q)\).
Explicitly, rational and local ordered independent null pairs form
one orbit by Witt extension, adjusting determinant and spinor norm
on the remaining four-space containing a hyperbolic plane.
The pointwise stabilizer is an extension of its simply connected
spin group by a split unipotent, both of Tamagawa number one.
Unfolding the pair orbit thus gives the product of (10) at all
places, by the product formula for the rational change of volume
forms. This uses strong approximation for \(G\) as above. At good
primes primitive pairs split two integral hyperbolic planes and
their complements are unimodular and isometric. The remaining
finite level is fixed. For oriented bases modulo
\(\mathrm{SL}_2(\mathbf Z)\) insert a real fundamental domain in
the basis variable over each wedge, giving the factor \(\zeta(2)\)
with B's determinant-one residue measure. Nonnegative exhaustion
justifies this also for the bounded-index tests.

At \(p\le P\), multiply the local pair integral by \(|c|_p^3\)
and divide by \(\mathrm{vol}(K_p)\) from (11). By (10) and the
orbital normalization, integrating in \(c\) gives at most
\[
   \begin{cases}
       (1-p^{-2})^3 &p\text{ odd},\\
       (1-2^{-1})(1-2^{-2})^2 &p=2 .
   \end{cases}                                                  \tag{22}
\]
Indeed drop the level cutoff on the invariant side. The binary
cubic factor is \((1-p^{-2})^2\) at odd primes and just the
separable reduction factor \((1-2^{-1})(1-2^{-2})\) at two by
B, Lemma 11. For fixed \(F\) the mark measure \(dc\,|dx/y|\)
summed over the sheets is the residue of \(d\beta\,dx\) by
\(N\beta-x^3\), since \(d\beta=|1/2|_p\,dy\,dc\) also in the
basis \(1,\sqrt{2D}\) at two. Its mass is \(1-p^{-2}\) in every
splitting type. For a primitive ideal generated by \(j\) put
\(\beta=j^3 u',\ x=(Nj)v',\ u'=v't'\). The residue becomes
\(|Nj|_p\,dt'\) on units with \(v'=Nt'\), giving the volume of
\(j(\mathcal O_K\otimes\mathbf Z_p)^\times\) in the quadratic algebra of the mark.
These sets partition the primitive elements up to null sets. In
particular the normalized factor at two is \(9/32\).

For \(p>P\) the primitive pair volume \(J_p\) is independent of
the graph and equals
\[
  \frac{(1-p^{-6})(1-p^{-4})(1-\chi_{-6}(p)p^{-4})}
       {1-\chi_{-6}(p)p^{-2}},\qquad \chi_{-6}(p)=(-6/p).
\]
Indeed the binary anisotropic part over \(\mathbf Q\) splits modulo
\(p\) according to this symbol. The vector and perpendicular
quotient count of B, (19) applies to these nonsingular reductions.
Dividing by \(\mathrm{vol}(K_p)\), the factor including \(|c|_p^3\)
is \(1+O(p^{-2})\) uniformly for (8), since for \(p\mid c\) the
extra multiplier is \(1-\chi_8(p)p^{-3}\). We can bound the product
by \(1+O(1/P)\) and now ignore the large-prime restrictions in
the nonnegative real sum. The remaining factors with their cutoffs
are bounded periodic functions of \(c\) by compact openness.
Consequently the weighted Riemann sum uses their \(p\)-adic means
by the Chinese remainder theorem.

For precision, extracting \(\prod_p |c|_p^{-3}=c^3\) gives \(Y^4\)
times the integral with weight \(t^3dt\). At infinity B, §11.2
gives \(dF_*=d\mathrm{SL}_2\,dD_*/2\) in local coordinates for
\(F_*=F/c,\ D_*=D/c^4\), dividing by 3 for the real stabilizer.
The two sheets of \(y_*=y/c^3\) cancel this \(1/2\), and the
orientation factor \(1/2\) remains. Changing from \(D_*,x_*=x/c^2\)
to \(d,u\) cancels \(t^3\) against the differential. Thus on
letting \(Y\) tend to infinity, then \(b\), then \(P\), (8)–(12)
and (22) give
\[
 \limsup_Y S(Y)/Y^4
 \le \frac{\zeta(2)}6\,\frac{2}{3\zeta(2)^3}
   \int \Psi(d,t,u)\frac{dd\,dt\,du}{\sqrt{4u^3+8dt^2}}
 = \frac1{6\zeta(2)}\int\Phi(d)\,dd .
\]
For the last equality substitute \(u=R^2\sqrt{8d}\,x'\),
\(t=R^3(8d)^{1/4}c'\). The resulting integral of
\(W(x',c')/\sqrt{4x'^3+c'^2}\) is \(3\zeta(2)/2\) by its
normalization, since the product and cube-difference map has two
real preimages and absolute Jacobian three times the radical.

Smooth majorants on successive dyadic intervals give the same upper
constant through \(X\) by geometric summation (a fixed initial range
is negligible). The family density is \(1/(3\zeta(2))\) by the
squarefree sieve in \(1\bmod4\). Thus \(\limsup_X T_R(X)\le1/2\)
for every fixed \(R\). Apply (4) of the reduction and let \(R\)
increase to obtain \(1/3+6\limsup_X\mathbf E_X AB\le1/2\).
This proves the upper bound. The discarded positive terms would
need separate control for equality. In particular no asymptotic
for the mixed moment or higher-plane comparison follows here.
