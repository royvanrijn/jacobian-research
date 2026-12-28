# Exact mixed cubic moments by unitary averaging

For odd positive fundamental \(D>1\), the mean of \(M(D)M(8D)\)
tends to \(1/36\). The [inert conductor count](#the-inert-conductor-count)
and [lower bound](#the-matching-lower-bound) complete the upper
estimate below. The [fixed multiplier theorem](#fixed-positive-multipliers)
uses the fundamental discriminant of the partner field and allows
a nontrivial auxiliary class group. [Reflection at three](#reflecting-the-marked-field-at-three)
gives the mixed mean \(8/3\) for the first real field and the
imaginary mirror of the marked field when \(\Delta\equiv3\bmod9\).
These are internal written
arguments using the indicated preprint results. Independent review
of the transfer and the analytic estimates remains open.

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

Hereafter [B](sources/bhargava-ternary-cubic-2612.02815v1.pdf) means
Bhargava, *Ternary cubic forms and the second moment of 3-torsion in
class groups of quadratic fields*, 2612.02815v1. We use its split
estimates only for their stated objects. In particular B, Theorem 6
does not count the Hermitian pencils. The strategy is to remove high
prime powers of the **mark** with the untwisted estimates before doing
orthogonal averaging. We can then treat a fixed finite set of places by
local sections, do the moving inert calculation at exponent one, and
omit the large-prime discriminant sieve by positivity for this upper bound.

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
This proves the upper bound. We next recover the lower bound by a
sieve on the invariant discriminant. Higher-plane comparisons remain
separate.

## The inert conductor count

We give the missing estimate before doing the lower bound. In this
section \(D=df^2\) can be nonfundamental, with \(d>1\) fundamental.
At \(p>P\) dividing \(f\) put \(e=v_p(f), k=v_p(\mathrm{cont}\,F)\)
and \(t=v_p(c)\in\{0,1\}\). Then \(2k\le e\). Fix the ordered pair
in its rational orbit. Its local multiplicity is the orbital integral
of the weighted lattice indicator divided by \(\mathrm{vol}(K_p)\).
We may drop saturation for an upper bound.

For comparison, subtract \(2e-2\) from
\[
 2\lceil4k/3\rceil+\lfloor e/3\rfloor+\lfloor(e-2k)/3\rfloor .
\]
This excess is nonincreasing in \(e\) for fixed \(k\). For \(k=0\)
it starts at zero at \(e=1\). At \(e=2k\) it is at most
\((10-2k)/3\) and for \(k=1,2,3,4\) equals \(2,1,0,0\).
For \(k=1\) the next two excesses are \(1,-1\), and for \(k=2\)
the next is \(-1\). This verifies exactly the three exceptions
to the provisional inequality. The next estimate bypasses that
transfer altogether.

**Proposition (Inert conductor multiplicity).**

At an inert prime this multiplicity is
\(\ll (1+e)^3 p^{b_t(k)}\), with an absolute constant, where
\(a(l)=l-\mathbf1_{3\nmid l}\) for \(l\ge0\), and
\[
 b_0(k)=2a(k),\qquad
 b_1(k)=\begin{cases}
 0&k=0,\\
 2&k=1,2,\\
 2a(k-1)+3&k\ge3 .
 \end{cases}                                                     \tag{23}
\]
In particular the exponents for the proposed exceptions are

| \((e,k)\) | \(t=0\) | \(t=1\) | permitted |
|---|---:|---:|---:|
| \((2,1)\) | 0 | 2 | 2 |
| \((3,1)\) | 0 | 2 | 3 |
| \((4,2)\) | 2 | 2 | 5 |

*Proof.* Write \(O\) for the unramified quadratic integers and
\(h\) for the Hermitian form. For \(t=0\) count self-dual column
lattices \(T\). For \(t=1\) count vertices \(T\) of Gram exponents
\((0,1,1)\) with graphs (9). The row kernel modulo \(p\) is
\(pT^\#/pT\), so there is no further row choice. Indeed in unfolding
one first chooses a self-dual lattice, then the line and graph
there. Conversely, for a given \(T\) and graph, **all** self-dual
overlattices give incidences. They correspond to null lines in
\(T^\#/T\) with form \(p h\), so number \(p+1\). In each case
\(T\) is the inverse image of the perpendicular to the corresponding
null line in the overlattice modulo \(p\) (use \(pT^\#\) modulo
\(p\) times the overlattice). The adapted bases give the same graph
family by (9). Thus the \(p+1\) weights \(1/(p+1)\) give one per
graph, even when \(p^2\mid D\). This argument uses no uniqueness
for nonfundamental invariants. A nonintegral member at \(T\)
determines the parameter since its lower numerator and upper row
are both nonzero modulo \(p\). If the pair is integral we allow
all \(p+1\) parameters.

As in B, Proposition 27, choose the same \(\mathrm{SL}_2(\mathbf Z_p)\)
basis \(X,Y\) for all lattices so that
\[
 \det(sX+wY)=m_0s^3+A sw^2+B_0 w^3,\qquad v_p(m_0)=k-t=l.
\]
A nonzero cubic modulo \(p>3\) has a nonzero value, and the shear
eliminating the second coefficient is integral after removing
content. We have \(X^3=m_0\). In (9) all products of two denominator
parts vanish. Thus \(pX,pY,pX^2\) preserve \(T\). If \(l=-1\),
\(X^{-1}=X^2/m_0\) preserves \(T\) and generates the maximal order
of an Eisenstein cubic over the quadratic field. There are at most
three fractional ideals up to homothety, and the Gram determinant
fixes the scale. The matrix \(X\) is nonintegral by its determinant,
giving the first case of \(b_1\).

For \(l\ge0\) put \(R=O[X]\) and let \(S_X\) be the maximal order
of its fraction algebra. This algebra is étale of degree three,
acting in its regular representation. The length of \(S_X/R\)
is \(a(l)\). Indeed the power discriminant has valuation \(2l\).
For \(3\mid l\) the scaled unit root has separable polynomial modulo
\(p\). Otherwise the cubic is totally tamely ramified of discriminant
exponent two (put \(z=p^{-\lfloor l/3\rfloor}X\) and use
\(z\) or \(z^2/p\) as uniformizer according as \(l\) is 1 or 2
modulo three).

Put \(I=RT\). At \(t=0\), \(I=T\). At \(t=1\) we claim
\[
 pI\subset T\subset I,\qquad h(I,I)\subset O,\qquad
 I=T\ \text{or}\ \bigl(I=I^\#,\ \mathrm{length}_O(I/T)=1\bigr).
                                                                    \tag{24}
\]
The first assertion follows from the power basis. Since \(R\) is
closed under adjoints,
\(h(I,pI)\subset h(T,pI)O\subset O\), where we take spans of
pairing values. Thus \(pI\) is totally isotropic modulo \(p\)
in \(T/pT\). The latter form has rank one, so every null vector
is in its radical. Consequently \(h(T,pI)\subset pO\), and moving
the order across the pairing again gives integrality on \(I\).
The Gram determinant valuation there is
\(2-2\,\mathrm{length}_O(I/T)\), proving (24).

We include the count of \(I\), since a split estimate over
\(\mathbf Q_p\) alone would not give it. Write \(J_X=S_X I\),
\(a=a(l)\). We have \(p^a J_X\subset I\) and \(p^2YI\subset I\),
so \(p^{a+2}YJ_X\subset J_X\). There are \(O((1+e)^2)\) possible
\(J_X\) up to homothety. This is immediate in the totally ramified
case. Otherwise use an unramified splitting ring, where the three
coordinate ideals have exponents \(u_i\), determining the original
ideal by descent. In this eigenbasis of \(X\), with eigenvalues
\(\rho_i\), \(Y\) has zero diagonal by the vanishing of the traces
of \(Y,XY,X^2Y\). Each
\(v_p(Y_{ij})+u_j-u_i\ge-a-2\). If \(v_p(B_0)\le2e+2\), one of
the two directed three-cycle products in \(\det Y\) has valuation
at most \(2e+2\). Thus each of the three left sides on that cycle
is also bounded above by \(2e+2+2(a+2)\). Otherwise
\[
 D/c^4=-4m_0 A^3-27m_0^2 B_0^2
\]
forces \(v_p(A)\le2e+1\). The three products \(P_i=Y_{jk}Y_{kj}\)
for complementary indices sum to zero and
\(A=-\sum\rho_iP_i\). At least two have valuation at most \(2e+1\).
The opposite inequalities on these edges again confine two independent
differences of the \(u_i\) to intervals of length \(O(1+e)\).
This proves the claim uniformly in the mark.

For fixed \(J_X\) the argument of B, Lemma 18 gives
\(O((1+a)Q^a)\) possibilities for \(I\), with **\(Q=p^2\)**.
Scale \(J_X\) to \(S_X\). In a lattice of colength \(j\) a fraction
at least \(1-3/Q\) consists of units of \(S_X\), since each projection
contains a unit. For such \(\xi\in I\), \(\xi^{-1}I/R\) is a
submodule of length \(a-j\) in \(S_X/R\), which has at most two
cyclic factors since \(1\) is primitive. Project to one factor.
For projection length \(r\) the kernel is fixed by length, and
there are at most \(Q^r\) lifts as graphs into the other factor
modulo the kernel. Sum over \(r\), then integrate over \(\xi\)
with \(S_X\) of volume one. Each \(I\) contributes
\(\gg Q^{-j}\), proving the estimate after summing \(0\le j\le a\).
Counting up to simultaneous homothety suffices since the allowed
Gram determinant valuations of \(I\) are 0 or 2 and scaling by
\(p\) changes that valuation by 6. This proves the bound for \(b_0\).

For \(t=1,\ I=T\) there is only the possible parameter cost
\(p+1\). If \(I\ne T\), \(X\) is nonintegral on \(T\), so the
parameter is forced. In the self-dual \(I\) the lattice \(T\) is
specified by a null line \(v\) modulo \(p\). In a basis
\(e_1,e_2,e_3\) as in (9) with \(e_2\) lifting \(v\), the lower
block of \(X\) on \(e_1,e_2,p e_3\) is integral. Hence
\[
                         h(v,Xv)=0\pmod p.                       \tag{25}
\]
If \(l=0,1\), \(X\) is nonscalar modulo \(p\) on \(I\), by trace
zero and \(v_p(\det X)<3\). The polynomial count in (16) gives
\(O(p^2)\) such lines. Explicitly the affine chart has three
ground-field parameters, and (25) has degree at most four there.
After splitting the Hermitian form, identically zero would imply
\(wXv=0\) on the dense chart of \(wv=0\), hence on the entire
incidence variety, forcing \(X\) scalar. The missing chart adds
one line. For \(l\ge2\) allow all \(p^3+1\) lines. This proves
(23). \(\square\)

## Removing large conductor primes

Keep the small-place tests and (8), but now require only that \(F\)
be irreducible of nonsquare discriminant, with no fundamentality test
above \(P\). On the support of the real test the **total weighted
contribution with \(f>1\)** is
\[
                          \ll_{R,W,\Phi} Y^4/P .                 \tag{26}
\]
Here and below the weight for a fixed rational orbit includes all
finite incidences. The constant in (26) is independent of \(P,b\).
Indeed \(F\) is integral everywhere and \(D\) is odd and positive,
so \(D=df^2\) with \(d>1\) odd fundamental and all primes of \(f\)
above \(P\). At those primes \(c\) times each matrix product is
integral in graph coordinates, after unramified extension if necessary.
This makes \(x,y\) integral by the trace and commutator formulas.
At \(p\nmid f\) the small tests or Proposition 10 and (9) give the
primitive cube ideal condition in the field of discriminant \(8d\),
and local multiplicity one on admissible fibres. Indeed off \(f\)
the generator is \((y+cf\sqrt{8d})/2\), and unramified extension
detects integrality, divisibility of ideal valuations by three and
primitivity. The normalized orbital integrals at the small places
are one even when the sections are averaged.

For fixed \(d,f\) and content exponents, B, (62) counts the possible
\(\mathrm{SL}_2(\mathbf Z)\)-classes of \(F\). Use B, Proposition 28
**with fundamental discriminant \(8d\) and the same \(f\)** to count
the marks. Its size bounds (56) hold with \(8D\) and a fixed enlarged
constant. For each such choice there is at most one rational orbit
by the torsor, whether or not a point exists. Its real integral
is bounded, and the finite integral factors by unfolding. At split
conductor primes use B, Proposition 27 directly. Thus after summing
over content, the cost is at most
\[
 C h(d)h(8d)\prod_{p^e\Vert f} C_1(1+e)^{C_2}p^{L(e)},\qquad
 L(e)=\begin{cases}
 0&e=1,\\
 2&e=2,\\
 e&e=3,4,\\
 \lfloor 4e/3+1\rfloor&e\ge5 .
 \end{cases}
\]
In fact the two additional exponents from B, (62) and (63) are
\(\lfloor(e-2k)/3\rfloor+\lfloor e/3\rfloor\le(2e-2k)/3\).
For \(k=0\) the lattice exponent vanishes, and
for \(k=1,2\) it is at most 2 and 3 respectively, including the
split bound. For \(k\ge3\) it is at most \(2k+1\), giving a total
at most \(4e/3+1\) since \(2k\le e\).
For \(1\le e\le4\) the resulting maxima, using the
actual floors for \(0\le k\le\lfloor e/2\rfloor\), are \(0,2,3,4\).
For \(e\ge5\) we have \(4e/3+1\le 2e-2\).

Cauchy–Schwarz and B, Theorem 4 give
\(\sum_{d\le Z}h(d)h(8d)\ll Z\) on the odd fundamental family,
using the two separate ranges \(Z,8Z\). Use \(Z\ll Y^4/f^2\).
The sum of the local costs divided by \(p^{2e}\) over \(e\ge1\)
is \(O(p^{-2})\) uniformly, since the excess saving grows linearly.
The Euler product over \(p>P\) minus one is \(O(1/P)\). This proves
(26) without using a mixed asymptotic.

## The matching lower bound

**Theorem (Exact mixed moment).**

On the odd positive fundamental family,
\[
 \lim_{X\to\infty}\mathbf E_X M(D)M(8D)=1/36,\qquad
 \lim_{X\to\infty}\mathbf E_X h(D)h(8D)=16/9 .                    \tag{27}
\]
The second expression averages the size of the class group three-torsion of
\(\mathbf Q(\sqrt2,\sqrt D)\) in this parametrization.

*Proof.* Keep (8) and the finite tests, including saturation at
every moving prime. Take two disjoint finite sets of good odd
primes below \(P\), of sizes \(n_3,n_{12}\). Require type (3) at
some prime of the first set and separable type (1,2) at some prime
of the second. Use the same nonnegative wedge test, with **no**
further global tests on the plane. An irreducible reduction rules
out a rational linear factor by primitive reduction. Type (1,2)
forces the discriminant to be a nonsquare by the Frobenius action
on the Vandermonde. Thus we can unfold this entire sum, say
\(S_{\rm aux}(Y)\), without any reducible or cyclic stabilizers.
For \(f=1\) the local ideal criterion and the orbital weights
identify the sum with a subsum of \(S(Y)\), including the factor
\(1/2\) for the two orientations. By (26)
\[
                     S(Y)\ge S_{\rm aux}(Y)-O(Y^4/P).            \tag{28}
\]
The auxiliary tests are clopen and invariant under local basis
change. They can be imposed as a union of disjoint local patterns.

We need only a lower estimate for \(S_{\rm aux}\). Insert the
smooth height cutoff of the compact part with values in \([0,1]\).
All remaining restrictions now belong to the theta function, so
(10)–(11) and compact equidistribution give its Haar main term
up to \(o_{P,b}(Y^4)\). We can restore the full **Haar** integral
in this estimate. Indeed after transport to the fixed congruence
quotient, the finite tests range over a finite list for fixed
\(P,b\), and the real family is bounded by a common smooth
annulus majorant. Its plane sum with the bounded local indices is
integrable by the ordered-pair unfolding in [the mass calculation](#the-constant). Dominated
convergence as \(c^\eta\to\infty\) is therefore uniform, and the
sum of graph weights is \(O(Y^4)\). No estimate of the closed-orbit
cusp for nonfundamental \(D\) is needed.

Over \(p>P\) the product of the normalized factors lies between
\(1-O(1/P)\) and \(1+O(1/P)\) on allowed levels. In the lower
estimate retain the condition \(p^2\nmid c\) for all these primes.
Within each fixed small-place residue class the allowed levels have relative density
\(\prod_{p>P}(1-p^{-2})=1+O(1/P)\) by CRT through a fixed
\(Q>P\), since at most \(CY\sum_{p>Q}p^{-2}\) levels up to \(CY\)
are lost to larger primes. For this last limit the fixed periodic
weight is bounded and \(P,b\) stay fixed. The same proof applies to
the continuous real Riemann weight. Thus no uniform bound on the
small-place functions as \(P,b\) vary is necessary.

Now let \(b\to\infty\) at fixed \(P\). The normalized small-place
integrals increase on the invariant side to the exact masses (22)
with the stated splitting restrictions, by monotone convergence
and the unit orbital integrals. The factor \(1-p^{-2}\) from the
mark is independent of \(F\). By B, Lemma 11 and §11.3 the two
success probabilities at a test prime are
\[
             \frac{p}{3(p+1)},\qquad \frac{p}{2(p+1)}
\]
respectively. Hence the fraction lost in the product is at most
\((3/4)^{n_3}+(5/8)^{n_{12}}\) for \(p\ge3\).
Let \(P\to\infty\) with both sizes tending to infinity. The product
of the unrestricted small masses tends to \(2/(3\zeta(2)^3)\).
Using exactly the real integral in [the mass calculation](#the-constant), (28) now gives
\[
 \liminf_Y S(Y)/Y^4\ge
          \frac{1}{6\zeta(2)}\int\Phi(d)\,dd .
\]
This holds for every fixed \(R\). Smooth minorants of
\([\epsilon,1]\) at \(Y=X^{1/4}\), followed by
\(\epsilon\downarrow0\), give \(\liminf_X T_R(X)\ge1/2\).
Together with the upper estimate this proves \(T_R(X)\to1/2\).
By (4) of the reduction, letting \(R\to\infty\) gives
\(\mathbf E_X(2A+6AB)\to1/2\). Since \(\mathbf E_X A\to1/6\)
this gives the first limit. Expand \((1+2A)(1+2B)\) and use the two
means \(1/6\) for the second assertion. \(\square\)

## Fixed positive multipliers

**Theorem (Fixed positive quadratic twist).**

Fix a positive nonsquare rational multiplier, represented modulo
squares by the squarefree integer \(m>1\). For positive fundamental
\(D>1\) set
\[
 E=\mathbf Q(\sqrt m),\qquad \Delta=\mathrm{disc}\,\mathbf Q(\sqrt{mD}).
\]
Omit the possible \(D=\mathrm{disc}\,E\). In the family \(D\le X\),
also with any fixed positive-density congruence restrictions on \(D\),
\[
 \mathbf E_X M(D)M(\Delta)\longrightarrow 1/36,\qquad
 \mathbf E_X|\mathrm{Cl}(E(\sqrt D))[3]|
       \longrightarrow \tfrac{16}{9}|\mathrm{Cl}(E)[3]| .          \tag{29}
\]
Here \(D\) is the sampling parameter. In particular there is no
requirement that \(mD\) already be fundamental. For a square
multiplier the two variables coincide and the mixed mean is \(7/36\)
by B, Corollary 29(i) and the first moment.

*Proof.* We detail the changes to the preceding argument. All fixed
constants can now depend on the multiplier and the local family.

### The two discriminants and the mark

Partition the family by sufficiently fine residue classes at primes
dividing \(2m\) and the given modulus. On each cell of positive
density write
\[
 \Delta=rD,\qquad r=m a^2,\qquad a\in\mathbf Q_{>0},\qquad
 \lambda=\sqrt m,\qquad c'=(a/m)c .
\]
Indeed at odd primes remove squares from the radicand and at two
multiply its squarefree part by 4 unless it is \(1\bmod4\). These
choices involve only bounded valuations and finitely many unit
digits. Away from the prescribed primes \(r\) is a unit. The map
to \(\Delta\) is injective and its image, with the rescaled cutoff,
is another fixed local family, by applying the same twist twice.
Thus both first moments are \(1/6\) for \(M\), by the congruence
Davenport–Heilbronn input in the reduction (see also the proof
of B, Corollary 29). The separate second-moment bounds still apply.

Use (3)–(6) of the reduction with \(\Delta\) throughout the marked
side, so the two real arguments of \(W\) now use \(r\) in place
of 8. The only residue count to recheck is at 2. If \(2^i\Vert c\)
with \(i\ge1\) then \(\beta\) is scalar modulo 2 in a maximal
integral basis. Even norm forces \(\beta\in2\mathcal O_K\), so
primitivity of the cube root ideal forces ramification and
\(v_2(x)=1\). For \(i\ge2\) this gives \(v_2(4x^3)=5\) and
\(v_2(\Delta c^2)\ge6\), impossible for \(y^2\). At \(i=1\)
use the bounded count, and for odd \(x\) divide by four as before.
Thus the short-mark argument and the cost of (8) hold on the cell,
using B at \(\Delta\) and still cutting the **integer** \(c\).

In the torsor use
\[
 F=c'\det(sU+wV'),\qquad x=m x_0,\qquad y=\lambda^3 y_0,
\]
where \(x_0,y_0\) use \(c'\) in B, Lemma 9. Then
\(\lambda^3 c'=c\sqrt r\) and
\((y_0+c'\sqrt D)/2=\beta/\lambda^3\). At a split finite place
of \(E\), \(m\) is a unit and \(D,\Delta\) have the same local
quadratic algebra and fundamental discriminant valuation. Hence
\(a\) is a unit there too. Proposition 10 supplies the split local
points exactly as before. At nonsplit places the anti-invariant
Brauer class vanishes, and the same Hermitian classification gives
one group \(H=\mathrm{PGU}(J)\). The real place splits. The displayed
coordinates of the reduction now give
\(\mathbb H^3\perp\langle-3,-m\rangle\), still of rational Witt
index three. At the fixed primes use local sections on the cell
with the maximal basis for \(\Delta\), allowing the fixed rational
denominators of \(c'\). At good moving primes (9), (23) and the
fundamental calculation are unchanged, with splitting determined
by \(E\). In (10) the factor is \(|c'|^{-3}\) and we define \(dh\)
using \(dx/y\) as there. This is again a rational normalization,
a unit change at all good primes.

### Summing the arithmetic quotients

Use \(S=\mathcal O_E^3\) and \(L\) as before. It is important to
sum over the finite double cosets
\[
 H(\mathbf A_f)=\coprod_i K g_i H(\mathbf Q),\qquad
 K=\prod K_p,\qquad
 \Gamma_i=H(\mathbf Q)\cap g_i^{-1}K g_i .
\]
Here is a finiteness argument. Lift to the isometry group as in
the local construction. Its determinant maps onto the norm-one
torus, split by acting on the middle coordinate. Norm-one finite
ideles modulo integral units map to fractional ideals with opposite
exponents at split places and zero exponents elsewhere. Each is
\(\mathfrak a/\bar{\mathfrak a}\), and changing \(\mathfrak a\)
by a principal ideal changes this ratio by an element of
the rational norm-one torus. Thus finitely many determinants suffice,
since the integral section preserves \(S_p\). For each remaining
determinant representative, strong approximation for \(\mathrm{SU}\)
absorbs the special unitary factor into a conjugate compact open
subgroup and rational points. Projection gives the asserted
finiteness. Take representatives trivial outside a fixed finite set
and include that set below \(P\).

Use the finite tests pulled back by \(g_i\) on the \(i\)-th real
quotient, and integrate with \(dh_\infty\), summing the integrals.
For a rational orbit, the cosets enumerated this way are precisely
\(K\backslash H(\mathbf A_f)\), once each, since
\(K g_i\gamma_1=K g_i\gamma_2\) exactly when
\(\gamma_1\gamma_2^{-1}\in\Gamma_i\). The finite orbital integral
is therefore still divided by \(\mathrm{vol}(K)\). For the main
term the replacement for (11) is
\[
        \sum_i\mathrm{vol}_{dh_\infty}(H(\mathbf R)/\Gamma_i)
                      \prod_p\mathrm{vol}_{dh_p}(K_p)=1.         \tag{30}
\]
Indeed the dual center still has the nontrivial inversion action.
The pulled-back local integrals on the orthogonal side are identical
by invariance. The embedding of \(H\) lifts over \(\mathbf Q\)
to Spin by the odd central kernel, so the additional finite changes
can themselves be used in the spin translations. Equivalently
one can use a fixed enlarged base lattice and deeper fixed level
at these finitely many places for all \(i\). For each \(i\) the
volume argument after (11) applies since the special unitary
subgroup with the prescribed compact conditions at the fixed
places still realizes all moving line choices by strong approximation.
The reverse indices there are unchanged and the other indices
are bounded. Thus compact equidistribution, the Haar unfolding and
the argument of (28) have exactly the normalization (30).

### Uniformity of the upper cusp estimate for fixed \(E\)

We give the arithmetic details for (12), which is needed on the
upper side only. For estimates by nonnegative majorants one may
pass from each \(\Gamma_i\) to its intersection with the projective
image of the integral isometries of \(S\), at bounded index in both.
Indeed the compact subgroups are commensurable. For the standard
compact, a rational isometric lift sends \(S\) to \(\mathfrak b S\)
for a norm-one ideal \(\mathfrak b\). Its class modulo principal
ideals generated by norm-one elements has finitely many possibilities
as in the determinant argument. The kernel consists of projectively
integral isometries. Enlarge the fixed local supports by a common
integer denominator, so (15), (19) can be estimated with the standard
\(L\) at the fixed places. In detail the resulting lattice and the
original are between fixed integer multiples of each other, uniformly
in the moving choices. Lengths of primitive generators on any rational
line or exterior line differ by bounded factors by intersection with
that line. Membership counts for vectors are bounded by scaling
into the enlargement. For primitive three-vectors take the primitive
generator on the same line in the enlargement. There is at most one
per orientation and regularity is unchanged. The polynomial truncation
uses \(hS\) for the standard \(S\), with enlarged fixed denominators
in the endomorphism test. The resulting majorants summed over moving
choices are invariant under the standard integral isometries.
For the truncation one may use their actual isometric lifts as
representatives, or drop it after the content bounds as in (18).

* In (13) use the same proof at all unramified places. At the
  finitely many ramified places allow the fixed losses used at two.
  The determinant of the tensor basis bounds the index of
  \(S_C\mathcal O_{E,p}\) in \(S_B\) by a constant depending on
  \(E,p\), since cubic maximal discriminant valuations are bounded
  for fixed \(p\). This follows also by splitting into fields and
  using the different of the totally ramified part, generated by
  the derivative of an Eisenstein polynomial of degree at most
  three (its nonzero derivative terms have distinct valuations
  modulo the ramification degree). Each projection avoids
  \(p^2\) times its maximal order simultaneously on a fraction
  at least \(1-3/p^2\). On these bounded valuation strata the unit
  norm image contains squares, of bounded index by lifting, so the
  density estimate and the cyclic norm counts in (14) hold up to
  fixed factors with \(\rho=2\). In the latter counts the unit
  quotient has size \(O(p^{2s/\rho})\) and the norm image size
  \(\gg p^{s/\rho}\) modulo the indicated powers. All changes to
  \(j\) and Gram determinant valuations are bounded. The proof of
  (17) thus uses a fixed multiplier at every ramified place.
  Its ideal comparison takes place in \(C\) and \(CE\), using
  the norm class and the ratio of regulators. It never requires
  principality of ideals of \(E\). The central unit period is fixed
  and \(|\mathrm{disc}(CE)|\ll_E|\mathrm{disc}(C)|^2\).
* For (18) there are finitely many rational null-line orbits under
  the integral group. To see this, let \(P_0\) stabilize the standard
  line in \(H\). Witt extension identifies the rational lines with
  \(H(\mathbf Q)/P_0(\mathbf Q)\). Their orbits for the standard
  projective compact intersected with rational points inject into
  \(K\backslash H(\mathbf A_f)/P_0(\mathbf Q)\). Locally the flag
  variety is compact and the compact-open orbits are open. At good
  primes there is one orbit by adapted bases (ordinary flags at
  split primes). Thus only finitely many cosets occur with
  \(P_0(\mathbf A_f)\) on the right. Replacing it by \(P_0(\mathbf Q)\)
  still gives finitely many, since the Levi in projective coordinates
  is \(z\mapsto\mathrm{diag}(z,1,\bar z^{-1})\) for \(z\in E^\times\),
  with finite ideal class group and finite extra residue choices at
  fixed level. The upper unipotent has dense rational points at the
  finite adeles by additive approximation in the two coordinates
  of \(w\) and the trace-zero coordinate of the corner. After fixing
  a Levi representative this absorbs its unipotent factor modulo
  any compact open subgroup.
  Move each of these finitely many flags rationally to the standard
  one. The matrix conditions in (18) then have bounded denominators,
  cleared by one fixed integer. Primitivity bounds the content after
  clearing by a constant, so the rank-one corner has boundedly many
  values. In rank two the norm of the cleared simple entry is still
  divisible by \(d_1\) outside the fixed places, and polynomially
  bounded. The stabilizer contains a congruence subgroup of the
  standard integral flag group by commensurability. Take a sufficiently
  divisible period lattice in \(\mathcal O_E\), a central trace-zero
  period and a totally positive norm-one unit power in this subgroup.
  The corner shift for a nonzero simple entry is a nonzero linear
  functional integral on the period lattice in cleared coordinates.
  Its uniform average and the finite-index unit orbit count therefore
  give exactly (18) with changed constants.
* In (19) replace \(\sqrt2\) by \(\sqrt m\) in the scalar spacings.
  The ray character count gains at most the fixed factor
  \(|\mathrm{Cl}(E)[3]|\) by restriction to the local unit images.
  Primes of ramification of \(E\) are fixed exceptions in the descent
  and interpolation estimates of (21), just as above. Counting
  integral translates by local homotheties costs at most the fixed
  index of the integral image in the projective arithmetic group.
  The exceptional three-space argument applies because a fundamental
  \(D\) on the upper side is nonsquare over \(E\) after the stated
  omission. Also \(\omega\notin E\) and the rational Witt index
  remains three. Thus (20), the prime exponents following (21)
  and the final minima argument are unchanged.

This proves (12) in the required finite sum. No uniformity as
\(m\) varies is asserted.

### Sieve and normalization on a cell

In (28) choose the primes for type (1,2) split in \(E\), outside
the prescribed places. Infinitely many exist already by taking
prime divisors of \(mN^2-1\) with \(N\) divisible by any list of
excluded primes. Thus a surviving \(D=df^2\) has square class
neither 1 nor \(m\). Since \(f\) is prime to the prescribed places,
\(d'=rd\) is fundamental, by the same local discriminant tests,
and \(d'>1\). The mark in the sieve uses \(d',f,c\). Formula (26)
now uses \(h(d)h(d')\), bounded in sum by Cauchy–Schwarz on the
two ranges \(Z,rZ\). In the local cubic count when \(D\) is even
use (62) as stated for either parity. For odd \(p>P\) the unit
factor \(c'/c\) has no effect on (23) or the split bound.

Let \(\delta\) be the relative density of the cell within **all**
positive fundamental discriminants. B, Lemma 11 and the calculation
in the proof of Corollary 29 give local binary mass
\((1-p^{-2})^2\) times the additive fraction within locally
fundamental discriminants, including at two. Indeed the action
by unit determinants distributes within unit square classes,
the two unramified classes have equal mass, and the ramified
classes at two have discriminants \(8,12\bmod16\) with equal
masses, together one third of the local total. The mark mass
is \(1-p^{-2}\) in a maximal basis at every prime, since the
coefficient of \(\sqrt\Delta\) in \(\beta\) is \(c/2\) and the
residue calculation in (22) uses \(dc\). Hence the limiting
finite factor is \(\delta/\zeta(2)^3\). This includes the odd
family by taking its relative density \(2/3\).

For the real integral put \(t'=c'/Y=(a/m)t\). Extracting the
finite factors \(|c'|_p^{-3}\) gives \((c')^3\) by the product
formula. The real invariants for pencil scale one are now
\(d/(t')^4,u/(t')^2\) in the real variables of [the mass calculation](#the-constant).
The differential \(dD_*\,dx_*/|y_*|\) contributes
\((t')^{-3}\,dd\,du/\sqrt{4u^3+rdt^2}\), cancelling the
whole \((t')^3\). The level sum still uses \(dt\). Substituting
\(u=R^2\sqrt{rd}\,x'\), \(t=R^3(rd)^{1/4}c_1\) cancels \(r\)
in the normalized mark integral. Consequently the smoothed
coefficient on the cell is
\[
 \frac{\zeta(2)}6\frac{\delta}{\zeta(2)^3}
 \frac{3\zeta(2)}2=\frac{\delta}{4\zeta(2)}.
\]
The cell has density \(\delta/(2\zeta(2))\) among integers, by
the squarefree sieve (the full factor at two is \(3/8\)).
Thus the same upper and lower arguments give marked mean \(1/2\).
Removing the mark proves the first assertion of (29) on every
cell and hence on the union. For the second, the three nontrivial
characters of the biquadratic group split the three-torsion into
the three quadratic contributions, by extension and norm as in
the [biquadratic decomposition](QUADRATIC_TORSION_FIELD_COUNTS.md#biquadratic-3-torsion-summed-by-field-discriminant).
The fixed field contributes its full factor and
the other two give \(1+2/6+2/6+4/36=16/9\). \(\square\)

## Reflecting the marked field at three

**Corollary (Reflected mixed moment).**

In (29) suppose the marked discriminant satisfies
\(\Delta\equiv3\bmod9\) throughout the positive-density family.
Put \(t=-\Delta/3\), a negative fundamental discriminant, and write
\(h(u)=|\mathrm{Cl}(\mathbf Q(\sqrt u))[3]|\). Then
\[
 \mathbf E_X M(D)(h(t)-1)\longrightarrow\tfrac16,\qquad
 \mathbf E_X h(D)h(t)\longrightarrow\tfrac83.                    \tag{31}
\]
In particular, for negative squarefree \(t\equiv5\bmod12\), take
\(D=-24t,\ m=2,\ \Delta=-3t\). The inverse map \(t=-D/24\)
identifies this progression with positive fundamental
\(D\equiv168\bmod288\) up to 24 times the original cutoff.
Indeed \(D/4=6(7+12k)\) is squarefree in this class.
The first cubic is at the larger real discriminant. The pencil uses \(r=1/8,\ a=1/4\)
and \(c'=c/8\), while the primitive mark still uses \(c\).

*Proof.* The idea is to select entire lifts in the real field
\(L=\mathbf Q(\sqrt\Delta)\). The local filter has mass one third
on marks, while the identity belongs to the selected lifts with
certainty. We first identify the selected set.

Write \(K=\mathbf Q(\sqrt t)\). Removing the factor \(-3\) preserves
fundamentality, since \(-3\equiv1\bmod4\) and occurs just once.
Three is inert in \(K\). Among the \(3h(\Delta)\) lifts
\((I,\alpha)\) of the [marked reduction](QUADRATIC_MIXED_CUBIC_MOMENT.md#transferring-the-mark-in-the-second-moment-method),
exactly \(h(t)\) have \(\alpha\in L_3^{\times3}\). Indeed use the
Galois module \(\mathbf F_3(\chi_t)=\mu_3\otimes\chi_\Delta\),
with unramified conditions off 3 and zero localization at 3.
Restriction across a quadratic field identifies the classes with
the corresponding eigenspace by restriction and corestriction.
It detects vanishing on inertia as well, since the index divides two.
Over \(K\) this gives the unramified cubic characters by
[Milne, V.3.5–6 and Example 3.9](sources/milne-cft403.pdf#page=167).
Conjugation acts by inversion on ideal classes and the prime
over 3 is principal, so every such character qualifies. Over \(L\)
Kummer theory gives the virtual units trivial at 3, since away from
3 the unramified condition is divisibility of valuations by three.
Their norms are cubes, so the minus projection is automatic.
The argument works also for even discriminants. The mark
\(\beta=\alpha z^3=(y+c\sqrt\Delta)/2\) has the same local cube class
for every primitive vector of a given lift. In particular there is
no additional residue restriction on the vector once the lift qualifies.

**Local mass.** Fix the first cubic on the cell. Put
\(\pi=\sqrt\Delta,\ \pi^2=3n,\ n\equiv1\bmod3\) and
\(O=\mathbf Z_3[\pi]\). The cube-root ideal of \((\beta)\) is
primitive precisely for the two generators \(j=1,\pi\) up to units,
since \(3O=\pi^2O\). In the residue measure of [(22)](#the-constant)
(see also B, Lemma 11, p. 18), write
\[
 \beta=j^3 uNu,\qquad x=(Nj)Nu,\qquad u=A+B\pi\in O^\times .
\]
Indeed \(u=(\beta/j^3)/(x/Nj)\) and the measure is \(|Nj|_3\,du\)
with additive volume one on \(O\). Thus \(A\) is a unit and \(B\)
is uniform on \(\mathbf Z_3\) in **both** strata.

We have \(uNu=A^3(1+B\pi/A)(1-3nB^2/A^2)\), a cube exactly when
\(3\mid B\). For necessity, a unit cube has zero \(\pi\)-coefficient
modulo 3 by direct expansion. For sufficiency, after dividing by
\(A^3\) the displayed product lies in \(U_3\), where
\(U_i=1+\pi^iO\). Now \(U_2^3=U_4\) by the logarithm, and cubing
\(1+v\pi\) gives coefficient \(v/n+v^3\) in \(U_3/U_4\), surjective
over \(\mathbf F_3\). Hence \(U_1^3=U_3\).

| \(j\) | Unfiltered mass | Local cube test | Retained mass |
|---|---:|---|---:|
| \(1\) | \(2/3\) | \(3\mid c\) | \(2/9\) |
| \(\pi\) | \(2/9\) | \(27\mid y\) | \(2/27\) |

Indeed \(c=2B Nu\) for \(j=1\). For \(j=\pi\) we have
\(c=6nA Nu,\ y=18n^2 B Nu\), so
\(3\Vert c\) even for a failed test. The two rows are distinguished
by \(v_3(x)=0,1\). The total mass changes from \(8/9\) to \(8/27\).
This ratio is for the integral including the level variable \(c\),
after removal of its valuation cutoff.

**Inserting the test.** On each cell in (29), multiply the
[fixed-prime test](#the-local-lattices-and-their-weights) at 3 by
the indicated row condition. This is clopen on the admissible
invariants and unchanged by the two orientations, which replace
\(\beta\) by \(-\bar\beta\) upon reversal. It is constant on each
unitary orbit and invariant under the local determinant-one basis
changes. Thus the same local sections have the same orbital integral
on surviving fibres. This step uses the invariant tests in the
unitary proof. B, Theorem 6 specifies only \(F,c\), which would
miss the trace condition on the ramified row.

More explicitly, apply the compact lower estimate (28) to this test
and separately to its complement, taking the auxiliary primes away
from 3. Both conductor errors are bounded by the unrestricted error
in (26). At fixed cutoffs the two tests have fixed finite level.
Let the valuation cutoff tend to infinity before the prime cutoff
as in the [cell normalization](#sieve-and-normalization-on-a-cell).
By monotone convergence the only change in the main term is the
computed mass fraction, independent of \(F\). Thus at every fixed
\(R\) the two normalized marked sums have lower limits at least
\((1/3)(1/2)\) and \((2/3)(1/2)\). Their sum tends to \(1/2\) by
the proof of (29), so these lower bounds are exact limits.

Finally the absolute errors (5)–(6) of the marked reduction still
bound the errors on a subset of lifts. The identity is a local cube
but contributes no marks at fixed \(R\) for large \(\Delta\), since
rational vectors have \(c=0\) and nonrational integers have conjugates
separated by at least \(\sqrt\Delta\). Thus the first sum differs from
\(\mathbf E_X M(D)(h(t)-1)\) by \(O_W(R^{-2/3})\) in limsup.
Let \(R\) increase. The means of \(h(D),h(t)\) tend to \(4/3,2\)
by B, Corollaries 29–30 and their proofs, since on each cell both
changes of discriminant are bijections to fixed congruence families
with rescaled cutoffs. Expanding the first limit gives the second.
\(\square\)
