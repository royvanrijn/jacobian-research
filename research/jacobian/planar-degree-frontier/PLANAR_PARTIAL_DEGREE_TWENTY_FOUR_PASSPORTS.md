# The two partial-degree-twenty-four profiles

**Theorem PlanarPartialTwentyFourResidual.**
Over a characteristic-zero field there is no noninvertible
planar Keller pair with partial degrees \((18,24)\) in one
source variable. Consequently the only possible reduced
profile under a common partial-degree bound of \(24\)
is \((16,24)\). The same reduction leaves only \((16,24)\)
for a nongenerating rank-one Weyl pair of common differential
order at most \(24\).

**Theorem PlanarEightTwentyEightLeadingPassports.**
Suppose a noninvertible planar Keller pair has partial degrees
\((16,24)\) and its common monic leading factor has degree \(28\).
Translate its high root and take the standard frame with partial
degrees in \(x\). The primitive edge has normalized endpoints
\((1,0),(8,28)\). Its common factor is proportional to
\(x(xy^4-c)^7\) with \(c\ne0\).
After a fractional shift at a root of that edge, the next
slope is \(3/8\) and the top Jacobian is scalar. The two
coefficient polynomials on that edge are
\(p(\xi)=A(\xi^2),\,q(\xi)=\xi B(\xi^2)\), where
\(\xi=x^{3/8}y\). After scalar normalization, \(A,B\)
are monic of degrees \(7,10\), and
\[
 AB+2tAB'-3tA'B\in K^\times,
 \qquad t=\xi^2.
\]
Over \(\mathbb C\), this leading system has exactly five
classes up to rescaling \(t\), and \(35\) solutions when
\(A(0)=1\) in the monic normalization. It is the same leading
system for both Laurent polygons in GGHV Proposition 4.3.
This is a classification of leading pairs. Admission of their
extensions requires the lower bracket equations.

## A norm and its Jacobian identity

We use the formal expansion from the
[partial-degree-twenty proof](PLANAR_PARTIAL_DEGREE_TWENTY.md)
with a norm of arbitrary coprime quotient degrees. Work
over an algebraic closure, where invertibility detects
invertibility over the original field by faithful flatness.

Consider partial degrees \(au,bu\) in \(y\), with \(u\ge4\)
and coprime \(a,b>1\), and leading coefficients \(h^a,h^b\)
after rescaling. Suppose a root of \(h\) has been translated
to zero and has multiplicity \((u-1)\rho\), with \(\rho\ge3\).
Suppose the highest pair at \((-1,\rho)\) is proportional
to \(R^a,R^b\), where
\[
 R=x^{-\rho}r(z),\qquad z=x^\rho y,\qquad
 r(z)=zH(z),\quad \deg H=u-1,\ H(0)\ne0.
\]
These are the initial edges used below. Write
\(\kappa=J(P,Q)\ne0\), \(M=(a-1)b-a\), and
\(w_*=(M+1)\rho-1\).

In the formal Laurent field at \(y=\infty\), put
\(T=P^{1/(au)}\) with leading term \(h^{1/u}y\).
Adjoin the algebraic function \(h^{1/u}\) to the
coefficient field if needed. Substitution of \(T\) for \(y\)
is invertible formally. In \(Q=\sum c_jT^j\) the coefficient
\(c_{bu}\) is \(1\), and all \(c_j\) with \(j>1-au\)
are constant since
\[
             \left.\partial_x Q\right|_T=-\kappa/P_y.
\]
The right side has degree \(1-au\), and the algebraic
function field over the algebraically closed ground field
has that ground field as its constant field.

Let \(U=T^u\) and let \(F_+(U)\) collect the nonnegative
powers of \(T\) whose exponents are divisible by \(u\).
Take the norm
\[
 G_+(P,Q)=\prod_{\zeta^a=1}\bigl(Q-F_+(\zeta U)\bigr),
 \qquad P=U^a .
\]
It is polynomial in \(P,Q\). Its highest terms for abstract
weights \((a,b)\) are \(Q^a-P^b\), since the top term
of \(F_+\) is \(U^b\). In particular
\(J(P,G_+)=\kappa\,\partial_QG_+\) has top proportional
to \(Q^{a-1}\) at \((-1,\rho)\). The same argument applies
after either source shift used below at any direction
with positive weights in the ratio \(a:b\).

Suppose \(Q-F_+\) has nonnegative degree \(j\) in \(T\).
Then \(u\nmid j\). The other \(a-1\) factors in the norm
have degree \(bu\) each and nonzero constant leading
coefficients as \(T\)-series, by coprimality. Thus the
\(y\)-degree is \(n=(a-1)bu+j\), and its leading coefficient
is a nonzero constant times \(h^{n/u}\).
This gives weight at least \(\rho n/u\) at \((-1,\rho)\),
which exceeds \(w_*\).
A higher weight than \(w_*\) forces the top of the norm to
commute with \(R\), since the bracket would otherwise
have weight greater than that of \(Q^{a-1}\).
For a top \(x^{-w}V(z)\), the commutation equation is
\(\rho r V'=w r' V\). The simple root at zero forces
\(w/\rho\) integral and \(\deg V=uw/\rho\).
The \(y\)-degree bound and the lower weight bound force
\(w/\rho=n/u\), contradicting \(u\nmid j\).
Therefore all nonnegative terms of \(Q\) belong to \(F_+\).

Now let \(F\) also include the terms \(c_jT^j\) with
\(1-au<j<0\) and \(u\mid j\).
The norm is Laurent in \(P\) and polynomial in \(Q\).
Let \(W\) be its part with nonnegative powers of \(P\).
The omitted terms, of shape \(P^{-l}Q^i\) with \(l\ge1\)
and \(i\le a-1\), have \(y\)-degree at most
\((a-1)bu-au\), strictly below that of the norm.
Indeed \(Q-F\) has degree \(j\) with \(1-au\le j<0\)
and \(u\nmid j\). The lower bound follows by differentiating
at fixed \(T\), and within this range every multiple of \(u\)
has been included. As before the degree of the norm is
\(n=(a-1)bu+j\).

The polynomial \(W\) still has top \(Q^a-P^b\)
in abstract weights \((a,b)\). This holds because
every term of \(F\) below \(U^b\) has strictly smaller
weight and the discarded negative powers of \(P\)
have weight below \(ab\). Thus
\[
 J(P,W)=\kappa\,\partial_Q W(P,Q)
\]
has top \(a\kappa Q^{a-1}\) at any tested direction
where \(P,Q\) have positive weights in ratio \(a:b\).
Here \(\partial_Q\) denotes the derivative of the
abstract polynomial before evaluating it at \(P,Q\).
If \(n>u w_*/\rho\) then \(j>1-au\), since
\(u(\rho-1)/\rho>1\). Its leading coefficient has
the same form as for \(G_+\), and the commutation
argument again gives a contradiction. So
\(\deg_y W\le\lfloor u w_*/\rho\rfloor\).
A weight strictly above \(w_*\) would force a commuting
top with \(y\)-degree at least \((M+1)u\), impossible.
A lower weight could not produce the required bracket.
Writing the actual top as \(x^{-w_*}w(z)\) gives
\[
               \rho r w'-w_* r' w=C r^{M+1},\qquad C\ne0 .
\]
At a root of \(r\) of multiplicity \(l\), a term of order
\(v\le Ml\) in \(w\) would have nonzero leading multiplier
\(\rho v-w_*l\) and make the bracket order too small.
An order larger than \(Ml+1\) makes it too large.
Hence the order is \(Ml+1\) at each root. In particular
\[
          \deg\frac{w}{z r^M}\le
          \left\lfloor\frac{u(\rho-1)}{\rho}\right\rfloor-1 .
\]
This polynomial vanishes at all roots of \(H\).
Its degree is less than \(u-1\), so some such root
has multiplicity \(m\ge2\).

## From the norm identity to a scalar edge

Swap axes so the capped variable is \(x\). In
\(K[x^{1/\rho},x^{-1/\rho}][y]\) put
\(\eta=x^{1/\rho}y\) and shift \(y\) by \(\lambda x^{-1/\rho}\)
at a root \(\lambda\) of \(H(\eta^\rho)\) of multiplicity \(m\).
The three smallest-\(y\) terms on the shifted faces
of \(P,Q,W\) are nonzero multiples of
\[
 x^a\eta^{am},\quad x^b\eta^{bm},\quad
 x^{M+1-1/\rho}\eta^{Mm+1}.
\]
For \(s>1/\rho\), while the first two anchors remain
highest at \((1,-s)\), write \(\Delta=s-1/\rho\).
Their weights are \(d_P=a(1-m\Delta)\),
\(d_Q=b(1-m\Delta)\).
The third anchor supplies a lower bound
\(\omega_0=M+1-1/\rho-(Mm+1)\Delta\).
A term of larger \(y\)-degree than \(Mm+1\) cannot
match the weight of the third anchor at a larger slope.

There must be a first tie at a slope before
\(1/\rho+1/m<1\). Otherwise the anchor weights vanish
there and a nonzero scalar bracket is impossible.
At a commuting tie the first two tops are powers of
a common polynomial \(f(x^s y)\) of degree \(m\)
times their respective powers of \(x\).
Writing the top of \(W\) as \(x^\omega V(x^s y)\),
we have \(\deg V\le Mm+1\). A weight strictly above
\(\omega_0\) would force commutation with the top of
\(P\), since
\(d_P+\omega_0-(1-s)=(a-1)d_Q\).
Then degree comparison gives
\[
      \omega=\frac{d_P}{am}\deg V
      \le\omega_0-(1-1/\rho-1/m)<\omega_0 .
\]
It follows that \(\omega=\omega_0\). The bracket gives
\[
          V'-\frac{a\omega_0}{d_P}(f'/f)V=C_1 f^M,
          \qquad C_1\ne0.
\]
At each root of multiplicity \(l\) in \(f\), \(V\)
must have order at least \(Ml+1\), since
\(a\omega_0/d_P>(Mm+1)/m\). The degree bound forces
one distinct root, necessarily nonzero since there is
a tie, and \(V\) vanishes there to order \(Mm+1\).
Adjacent powers in the binomial show that \(\rho s\)
is integral. Shifting that root preserves all
three exponent anchors and strictly increases the
next slope. There are finitely many such steps below one.

There is therefore a scalar tie. Write \(N=a+b\).
Its slope satisfies \(d_P+d_Q=1-s\), which gives
\[
                \rho s=\frac{(N-1)\rho+Nm}{Nm-1}.
\]
The reduced denominator divides each difference of
\(y\)-exponents on either face. A tie requires that
denominator to be at most \(bm\) if \(a<b\).
Both tops would vanish at \(y=0\) if it divided
neither \(am\) nor \(bm\). In that event the top bracket
would vanish there, so a scalar tie is also impossible.

## Excluding (18,24)

The [small-gcd corner theorem](SMALL_PARTIAL_GCD_STANDARD_CORNERS.md)
and its proof show that at any chosen high root in
the order-six frame, the primitive corner is either
\((6,15)\) or \((6,30)\). Its other endpoint is \((1,0)\),
and the direction is respectively \((3,-1)\) or \((6,-1)\).
These give precisely the initial edges for the norm argument
with \(u=6, (a,b)=(3,4), \rho=3,6\).
The norm has cubic degree in the second output. Here \(N=7\)
and \(2\le m\le5\). The scalar-tie denominator is \(7m-1\):
any cancellation must divide \(6\rho+1\), which is \(19\)
or \(37\), and neither divides \(13,20,27,34\).
This is greater than \(4m\), a contradiction. This proves
the planar exclusion. The prior bound at twenty-three
leaves only \((16,24)\), and the
[Weyl-to-plane axial transfer](PARTIAL_DEGREE_FOURTEEN_AND_WEYL_TRANSFER.md#the-weyl-to-plane-transfer-with-partial-degrees)
gives the claimed Weyl reduction, with the same power
subtractions as in the
[order-twenty-three result](PLANAR_PARTIAL_DEGREE_TWENTY_THREE.md).

## The degree-28 leading factor in (16,24)

The same axial residue equation used for the small-gcd theorem
works at \(u=8\). There is a polynomial \(B_0\) satisfying
\(B_0'-(h'/8h)B_0=1\), with a simple zero at each
root of \(h\). If \(h\) has several roots, \(\deg B_0\ge2\)
and the comparison at infinity forces \(\deg B_0=d/8\).
Thus degree \(28\) forces one root. Translate it and
standardize after the [triangular normalization](PARTIAL_DEGREE_FOURTEEN_AND_WEYL_TRANSFER.md#simultaneous-triangular-normalization).
The right face is a singleton at \((8,28)\), and the
total degrees are \(72,108\).

If the primitive corner has first coordinate \(i<8\),
its mate denominator divides \(i\) and \(8\), is
greater than one, and cannot be two. With \(4\le i<8\)
this forces \(i=4\), \(q_0=4\), and corner \((4,12)\)
in direction \((4,-1)\), by GGV Propositions 6.5,
6.7 and Theorem 7.11. By Theorem 7.6 the first
subsequent edge has common power exponent divisible
by four. Its next endpoint differs from \((4,12)\)
by coordinates divisible by four. Its first coordinate
is strictly larger, since a vertical edge at \((1,0)\)
could only occur at the extreme \(8\). Therefore that
first coordinate is \(8\). The next direction has
slope \(s<1/4\) in weights \((1,-s)\), so the second
coordinate has increased by more than \(16\).
This contradicts total degree \(8+28\) at normalized
first coordinate \(8\). [GGV, primary text](https://arxiv.org/pdf/1401.1784v3)

The primitive corner is now \((8,28)\), since it lies
on the right face. In Proposition 6.4 the integral
mate coordinates are \(f_2=7f_1/2\),
\(2\le f_1<8\). The case \(f_1=4\) has denominator two.
For \(f_1=2\) the direction is \((6,-1)\) and the other
endpoint would have to satisfy \(20/6\le i'<4\) with
\(i'\) integral, impossible. The case \(f_1=6\)
gives direction \((4,-1)\) and other endpoint \((1,0)\).
This is the initial edge of the norm argument with
\(u=8,(a,b)=(2,3),\rho=4\). Here \(2\le m\le7\).
The scalar denominator is \(5m-1\) unless it is
divisible by \(17\). The only possible case is \(m=7\),
when \(4s=3/2\). Thus \(H(t)=(t-c)^7\) up to scalar,
and there is no intermediate commuting shift because
there is no integer strictly between \(1\) and \(3/2\).

The scalar weights are \(1/4,3/8\).
At that slope the denominator on the \(1/4\)-lattice
is two, so the top coefficient polynomials
have respectively even and odd exponents, of
degrees \(14,21\). The leading Jacobian in
\(\xi=x^{3/8}y\) is a nonzero multiple of
\(2p q'-3p'q\), which proves the equation for \(A,B\).

## The five covers and the Laurent bands

The scalar equation makes \(p,q\) squarefree and
coprime. In particular \(A(0)B(0)\ne0\), and all
roots of \(A,B\) are simple and disjoint. Normalize
the leading coefficients to one. For
\(S=t B^2/A^3\), differentiation gives a nonzero
constant times \(B/A^4\). Thus the degree-21 map
has the following three marked fibres.

| Value | Partition |
|---|---|
| \(0\) | \(2^{10}1\) |
| \(\infty\) | \(3^7\) |
| \(1\) | \(17\,1^4\) |

Indeed \(S-1\) vanishes to order \(17\) at infinity
because the derivative has degree \(-18\) there.
All other points over \(1\) are simple. Equivalently
\(\deg(tB^2-A^3)=4\), the Davenport–Zannier minimum.
Conversely a cover with that passport can be normalized
so its unique simple zero is \(t=0\) and the point
of index \(17\) is \(t=\infty\). It then has this form
with \(A,B\) monic. Its derivative, with simple zeros
at the roots of \(B\) and fourth-order poles at the
roots of \(A\), is a nonzero constant times \(B/A^4\).
This recovers the scalar equation.

Apply the
[weighted-plane-tree correspondence](https://arxiv.org/pdf/1509.07973v2)
to the polynomials \(A^3,tB^2\), with black weighted
degrees \(3^7\) and white weighted degrees \(2^{10}1\).
A plane tree has \(17\) edges and total weight \(21\).
Exactly four edges have weight two. Remove each such
edge and its white leaf. The adjacent black vertex is
then a leaf, since its original weighted degree was
three. Suppress the remaining white vertices of
degree two, keeping the unique white vertex of degree
one as a marked leaf. The resulting plane tree has
five leaves including that mark and three trivalent
vertices. This construction is reversible by subdividing
each edge joining black vertices and restoring a
weight-two white leaf at each unmarked black leaf.
Such trees are dual to triangulations of a pentagon
with one marked side, up to rotation. There are
\(C_3=5\) classes. The simple zero at \(0\) and the
index-\(17\) point at infinity leave just rescaling
of the source variable. Each class has seven monic
representatives with \(A(0)=1\), since the action is
\(A(t)\mapsto \lambda^{-7}A(\lambda t)\),
\(B(t)\mapsto\lambda^{-10}B(\lambda t)\).
The action is free since \(S\) has a simple zero
at \(0\). This gives \(35\) pairs in that gauge.
The common bracket value is allowed to be nonzero.
A prescribed bracket value fixes the scalar of \(B\)
instead of its monicity.

The same leading equation can be read directly in both
Laurent polygons of
[GGHV Proposition 4.3](https://arxiv.org/pdf/2204.14178v1).
Put \(t=xy^2,\ z=y^{-1}\), so \([t,z]=-1\) and
the bracket equation becomes
\(J_{t,z}(\widehat P,\widehat Q)=-t^2z^4\).
The highest bands are \(z^2 t A(t)\) and \(z^3t^2 B(t)\).
The coefficient of \(z^4\) gives the same scalar equation.
For instance the complete band ranges follow by
sending \((i,j)\) to \((i,e)=(i,2i-j)\).

| Bands | Allowed \(t\)-exponents of \(\widehat P\) | Allowed \(t\)-exponents of \(\widehat Q\) |
|---|---|---|
| \(e\le0\), larger polygons | \(0,\ldots,8+e\) for \(-8\le e\le0\) | \(0,\ldots,12+e\) for \(-12\le e\le0\) |
| \(e=0\), smaller polygons | \(0,\ldots,8\) | \(0,\ldots,12\) |
| \(e>0\), both cases | \(1,\ldots,8\) for \(e=1,2\) | \(1,\ldots,12\) for \(e=1\), and \(2,\ldots,12\) for \(e=2,3\) |

For a band \(z^n\) the equation is the sum of
\(j\,P_i'Q_j-i\,P_iQ_j'\) over \(i+j=n+1\).
It is zero except for \(-t^2\) at \(n=4\).
Thus, for example, the next band is
\[
  2(tA)'Q_2-2tA Q_2'+3P_1'(t^2 B)-P_1(t^2 B)'=0.
\]
The two polygon systems have \(61,125\) and \(25,47\)
support coefficients before normalization, and \(302\) and
\(92\) coefficient rows, respectively. These counts use
only exponent pairs with nonzero bracket determinant.
They agree with the larger support encoding and leading
degree \(35\) in [Santibáñez-Leal v0.38, Sections 6.2 and 6.6](https://zenodo.org/records/24358296).
That source also reports elimination of the lower systems.
The next theorem verifies exclusion in those exact supports
via Helali's certificates.

## Excluding both exact Laurent polygon systems

**Theorem PlanarEightTwentyEightLaurentBandsExcluded.**
Neither of the two exact Laurent polygon pairs in Proposition 4.3
of Guccione–Guccione–Horruitiner–Valqui admits a pair with bracket
\(x^2\) over an algebraically closed characteristic-zero field.
The specified vertices have nonzero coefficients.

The full band encoding is the preceding table and coefficient
identity. Write the top bands as \(z^2 A_0(t),z^3 D_0(t)\), with
\(A_0=tA,D_0=t^2 B\). The coefficients of \(t,t^8\) in \(A_0\)
and of \(t^8\) in the \(z^0\) band of \(\widehat P\) are
nonzero by their vertex conditions. One can make all three
coefficients one using \(t\mapsto\lambda t,\ z\mapsto\nu z\)
and target scaling. First choose \(\lambda^7\) equal to the
ratio of the two coefficients of \(A_0\). Then choose the target
scale of \(\widehat P\) to make both equal one and use \(\nu^2\)
to normalize the \(z^0\)-band coefficient. The free scaling of
\(\widehat Q\) restores \(J_{t,z}=-t^2z^4\).
Subtract constants to clear the two constant terms. None of
these changes alters the necessary support bounds.

Use the [Helali exact certificate archive](https://github.com/bilLkarkariy/jc2-72-108-exact-certificates)
v1.0.1 in this gauge. Its first-block formulas provide a degree-35
irreducible polynomial in the coefficient of \(t^7\) in \(A_0\).
Every root gives an exact leading solution, as checked by substitution
into the six residual equations and verifying that the top coefficient
of \(D_0\) is nonzero. These \(35\) solutions exhaust the leading
possibilities by the five-class count and its seven gauge choices.
The constant bracket normalizes the scalar of \(D_0\) uniquely.
This exhaustiveness argument does not require the reverse implication
from the serialized triangular solutions to the original ideal.

The next two bands are the same in both systems. The bracket formula
gives the coefficient matrices of the archive's `high_layers`
directly for \(z^3,z^2\). Solving them leaves three parameters.
In the smaller polygons, the \(z^1\) row determines the constant
band of \(\widehat Q\) through its derivative. Its consistency
and the \(z^0\) equation give the \(25\) residuals of the archived
generator. The exact unit-ideal certificate uses a subset of those
residuals.

In the larger polygons the negative bands supply additional
unknowns. For each successive row \(z^e\) from \(e=1\) down
to \(e=-3\) the new bands are \(P_{e-2}\) and \(Q_{e-1}\).
Their coefficient matrices pair only with the top bands
in that row. The remaining terms are known from previous
rows. Regenerating from these supports and the shared upper
solution gives exactly the archived Case 1 checkpoint, byte
for byte. The consistency equations have counts \(0,2,2,4,5\)
in those five rows and depend on six parameters.
In the regenerated system a nonzero equation is a scalar
times the square of the product of the two indicated linear
factors in \(s\). Both roots lie in the coefficient field.
On each branch, a linear combination of two equations is
a nonzero scalar times the square of the indicated affine
equation in \(r\). The supplemental checker verifies these
identities directly against the regenerated equations.
Consequently the sign branches and affine substitutions
used by the replay are necessary for every solution.

The main replay regenerates the branch equations after these
substitutions. Its exact characteristic-zero identities force
the designated parameter \(h\) to vanish in each branch, using
the checked involution for the branch exchange. The archived
unit-ideal identities then exclude both \(h=0\) specializations.
All these computations take place in the separable degree-35 field
and apply after each of its \(35\) embeddings. This proves exclusion
in the two stipulated polygons.

For the degree-124 implication, retain the two GGHV inputs.
Their degree reduction supplies a candidate of degrees \(72,108\)
if a counterexample of degree below \(125\) exists. Their
Proposition 4.3 admission puts the surviving normalized
candidate in one of the two systems excluded here. This leaves
the scope and exhaustiveness of the global reduction as separate
premises, while supplying the Laurent-system exclusion.

### Replay

The tagged release asset is `jc2_72_108_exact_replay_v1.0.1.zip`.
Its SHA-256 is `232204bdb598cc2ea0368e154c8573e18bbfdc69fa631c8878de4b884b38bb18`.
The archived scripts and their inputs are the ones in this
asset. The exact replay in Ubuntu 24.04 used Python 3.12.3,
SymPy 1.14.0, python-flint 0.9.0, gmpy2 2.2.1 and NumPy
1.26.4. Every printed archive checksum matched. A data-only
unpickler admitted the serialized arithmetic payloads while
disabling loading classes and persistent objects.
The full archived `exact_replay/verify_all.sh` run ended
with `JC2_72_108_EXACT_REPLAY_PASS`. The two hard-identity
passes included \(13{,}410\) products in the coefficient field
per replay. The supplementary checkpoint was regenerated
by copying `case1_descent_checkpoint.py`, `exact_core.py`
and `firstblock_Q_exact.out` into an empty working directory
and running `case1_descent_checkpoint.py` there. Its
`case1_checkpoint.pkl` has SHA-256
`2dcf13d924530cdc9a8728e943efdc73d003ce1c187d5cec273f6f701e0240ba`,
the archived digest.
The [supplemental checker](verify_partial_twenty_four_bands.py)
takes the extracted `exact_replay` directory and the regenerated
checkpoint as its two arguments. This was an internal exact
replay and a mathematical audit of the stated support and
normalization interface.

## A residue passport for the mixed gcd-six family

**Proposition PlanarSixMixedLeadingFactorPassport.**
For a noninvertible planar Keller pair of nondividing
partial degrees with gcd \(6\), suppose the common leading
factor \(h\) has several roots. Let \(r\) count its roots
of multiplicity \(15\) and \(s\) those of multiplicity \(3\).
Then \(r\ge1\), \(5r+s\) is even, and \(s\le r+2\).
For each fixed \(r,s\), the axial residue condition gives
a finite set of affine classes of such leading factors
over \(\mathbb C\), up to a nonzero scalar. In particular
at \(\deg h=24\) its only possible class is
\(h=x^{15}(x^3+1)^3\).

The small-gcd theorem supplies those multiplicities.
Write \(h=L^3\) with \(L\) monic. The axial equation
\(B_0'-(L'/2L)B_0=1\) gives a polynomial solution of
degree \(D=(5r+s)/2\). It vanishes simply at every
root of \(L\), and its remaining \(D-r-s\) roots
are simple since \(B_0'=1\) there. The residue map
\(S=B_0^2/L\) has degree \(3r\) and
\(S'/S=2/B_0\). This is the same construction used
in the [Weyl residue ramification theorem](../../dixmier/dixmier-formal-lifting/POLYNOMIAL_WEYL_LEADING_FACTOR_RESIDUE.md#a-rational-map-from-the-residue-equation).
Its fibres over \(0,\infty,S(\infty)\) have partitions
\[
        2^{D-r-s}1^s,\qquad 3^r,\qquad
        (D-1)1^{3r-D+1},
\]
respectively. The first two follow from the roots
of \(L,B_0\). The differential rules out further finite
ramification and gives order \(D-1\) for \(S-S(\infty)\)
at infinity, since \(S(\infty)\) is finite and nonzero.
The last partition forces \(D-1\le3r\), or \(s\le r+2\).
Normalize \(S(\infty)=1\). The three fixed values and
the passport determine a finite set of covers by the
finite permutation description of three-point covers.
The marked point over \(1\) at infinity has index
\(D-1\ge2\) and distinguishes the affine source frame.
The zeros and poles of the cover recover \(h\) from
their multiplicities. At degree \(24\) the counts
must be \(r=1,s=3,D=4\), and the degree-three map
has the form \(1+C/(x-\alpha)^3\). Translation and
scaling give the asserted class. This controls the
leading factors in any mixed gcd-six family with
fixed root counts. The norm exclusion of \((18,24)\)
holds uniformly as those counts vary.
