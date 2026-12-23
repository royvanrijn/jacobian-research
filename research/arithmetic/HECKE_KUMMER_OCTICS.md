# Opposite parities on the two 431 quartics

The [Brauer calculation](HECKE_KUMMER_SIGNS.md#a-sign-test-for-all-rational-parameters)
leaves two ways for rational points to escape the simultaneous
rank-one construction. We treat **negative** prime parameters by
comparing the pairings at many fixed rational points. Although the
third Selmer class moves with the prime, the *differences* we need
are Frobenius functions on one fixed finite extension. We then
give a reduction for **arbitrary** parameters to prime values of
irreducible binary octics. One case needs an extra Frobenius bit.

All passages from primary corank one to rational points use
[the low-corank converse preprint, Theorem 1.1](https://raw.githubusercontent.com/openai/math/301488868beec11bfd897168433b0a64f5258559/preprints/The-Selmer-converse-for-elliptic-curves-at-every-prime-October-7-2026/main.pdf#page=3).
The prime-density bound needs no conjecture on polynomial values.
The reduction does **not** prove the Hasse principle modulo Brauer
for every parameter.

Use the [quartics and local table](HECKE_KUMMER_NORMS.md#the-two-marks-and-the-local-test).
Write \(A=[1,-1,1,-9,-8]^{-17447}\) in twist notation,
\(V=A[2]\), \(\Delta=-431\), \(S=\{2,73,239,431,\infty\}\).
The two quartics \(g_1=-239F,\ g_3=-73G\) mark the basis \(a,b\)
of \(S(1)\), where \(S(s)=\operatorname{Sel}_2(A^s)\).
Write \(\beta_s\) for the binary Cassels–Tate form there. We want
\(a\) rational on \(A^d\), \(b\) rational on \(A^{dt}\).
An explicit value of either quartic supplies one point. If on the
other side the radical is just the desired line, it supplies the
other point by the converse. Indeed the primary corank is odd by
alternation on the finite quotient and at most one by the radical
bound. Rational points then give [Zariski density](HECKE_KUMMER_VARIETIES.md#the-setting).

## The negative transpositions

**Theorem (Negative parameters with one transposition).**
Let \(t<0\) be squarefree, prime to \(2\cdot73\cdot239\cdot431\),
with one transposition \(q\) on \(V\) and only three-cycles otherwise.
Suppose \(X_t\) passes the full Brauer test.

* If just one of \(F,G\) has a projective root at \(q\), there are
  rational points for **every** such \(t\).
* For common \(q\) there is one exceptional set of primes of upper
  natural density at most \(\frac38(3/4)^{640}\) among all primes.
  Outside it there are points simultaneously for all these \(t\),
  with no restriction on the number of three-cycles.

In particular the upper prime density of
\(X_{-q}(\mathbb A)^{\rm Br}\ne\varnothing,\ X_{-q}(\mathbb Q)=\varnothing\)
is bounded by
\[
             \frac38(3/4)^{640}+\frac{2^{-255}}{192}.                \tag{1}
\]
The bound does not imply density zero.

### Three local conditions at two

Use the [local Lagrangian rules](HECKE_SELMER_SPECTRUM.md#the-two-local-choices)
throughout. First omit \(q\). In global cohomology impose the
conditions of \(A\) except at two. The image \(W\) at two is a
Lagrangian of dimension three. The strict kernel is zero since
\(a_2,b_2\) are independent. The three dyadic conditions \(L_1=L_5\),
\(L_3,L_7\) of unit twists meet pairwise exactly in \(\langle b_2\rangle\).
Indeed in the [ordered cubic coordinates](HECKE_PRIME_PAIRING.md#the-plane-from-two-rational-points)
on the monic twist by \(j\), take the abscissae
\[
 \begin{array}{c|c}
 j&\text{generators besides } b_2\\\hline
 1&0,2\\
 3&1,55\\
 7&1,7
 \end{array}
\]
as checked below. For \(j=3,7\) the intersection of \(W\)
with \(L_j\) has dimension two, by distance parity from \(L_1\).
Thus the three global spaces are the three planes through \(b\)
in the relaxed space. Modulo \(b\) their three directions satisfy
\(a=c_3+c_7\), where \(c_j\) denotes the other direction for \(L_j\).

At \(q\) ramification interchanges the two lines. If the current
plane has nonzero evaluation there, the new space is its kernel
by the distance-one rule. If \(a_q=0,\ b_q\ne0\), take \(dt=1\)
for \(t\equiv1\bmod4\) and \(dt=3\) otherwise. Both supply \(b\),
the latter by \(g_3(-1)=3\cdot584^2\). Then \(d\equiv1\bmod4\)
in unit squareclasses and the first space drops to \(a\).
If \(b_q=0,\ a_q\ne0\), take \(d=1\) for \(t\equiv1\bmod4\).
Otherwise at least one of \(c_3,c_7\) evaluates nontrivially at
\(q\). Use \(d=1\) or \(13469\) to put \(dt\) in that dyadic
class. The latter is a three-cycle prime congruent to five modulo
eight and
\[
             g_1(-784/5)=13469(122129/5)^2.
\]
Thus the second space drops to \(b\). At 431 both unit choices
always give the same line. At 73 and 239 the ramified lines
are unchanged. Three-cycles have zero local cohomology. These
observations justify omitting all other changes in this argument.

### The two differences at a common transposition

Now \(a_q=b_q=0\). Use \(dt=p_i\) with \(p_i\) a positive
three-cycle prime represented up to squares by \(g_3\). Take
\(p_i\equiv t\bmod4\), so \(d_i=t p_i\) leaves the first
local conditions unchanged except at \(q\). The first space is
\[
             S(d_i)=\langle a,b,z_q\rangle .
\]
Indeed the old plane is strict at \(q\), so the change adds one
dimension. Choose \(z_q\) outside that plane. Its tame inertia
value is the unique nonzero fixed vector \(v_q\) of Frobenius.
It cannot be unramified by transversality. We seek
\[
 \beta_{d_i}(a,b)=0,\qquad
       (\beta_{d_i}(a,z_q),\beta_{d_i}(b,z_q))=(0,1).                \tag{2}
\]
The two bits in (2) are independent of the representative of
\(z_q\) when the first equation holds.

Extend the product defining [\(\eta\)](HECKE_KUMMER_SIGNS.md#a-sign-test-for-all-rational-parameters)
to signed common support away from \(S\) by the same multiplicative
expression, denoted \(\eta_*\), without a restriction modulo four.
Only on inputs \(1\bmod4\) do we use it as a pairing. For
\(t\equiv1\bmod4\) we have \([t]_{431}=1\), so passing Brauer
requires \(\eta_*(t)=1\). For \(t\equiv3\bmod4\) allow either sign.
Use one of three lists of distinct \(p_i\) indexed by
\[
       (p_i\bmod8,\eta_*(p_i))=(1,+1),(7,+1),(7,-1),
\]
matching \(t\) modulo four and matching its sign \(\eta_*(t)\).
Then the first equation in (2) holds throughout that list.
Within each list require identical squareclasses at \(S\). The
[certificate](#exact-checks) gives \(p_0,\ldots,p_{640}\) in each.

Fix one list and let \(r_i=p_i/p_0,\ i>0\). We have
\(S(r_i)=S(1)\) with identically zero form on both, since
\(\eta(r_i)=1\). For \(x=a,b\), the difference
\[
 \beta_{d_i}(x,z_q)+\beta_{d_0}(x,z_q)
\]
is an evaluation of a **fixed** lift of \(x\), constructed before
choosing \(q\). We give the local argument because treating the
individual pairings as independent random bits would not suffice.

Write \(\chi_i\) for the additive character of \(r_i\).
[Morgan–Smith, §8.2, (8.2)–(8.4) and Theorem 8.4](https://arxiv.org/pdf/2206.13403#page=35)
identify the sum pairing with the pairing for
\[
  0\longrightarrow V\longrightarrow
     V\otimes\mathbb F_2[\operatorname{Gal}(\mathbb Q(\sqrt{r_i})/\mathbb Q)]
     \longrightarrow V\longrightarrow0
\]
with middle local conditions from restriction of scalars. On \(A\)
the zero sum pairing gives a global Selmer lift of \(x\) to the
middle term. In kernel and quotient coordinates write it as
\((u_{ix},x)\), adjusting by a coboundary to use the same cocycle
\(x\) throughout. Thus
\[
 u_{ix}(gh)=u_{ix}(g)+g u_{ix}(h)+\chi_i(g)\,g x(h).                \tag{3}
\]
On \(A^{d_0}\) the sequence of modules is unchanged. At \(S\) the
quadratic algebra of \(r_i\) splits, so the middle condition is
two copies of the unchanged binary condition. At good places
unramified for all twists the lift stays unramified. At every
other place except \(q\) it still works by vanishing at three-cycles,
also over quadratic extensions.

Let \(\sigma\) be a Frobenius at \(q\), and write
\(x(g)=(g-1)P_x\) locally. Lift \(x\) locally by the coboundary
of \((0,P_x)\). Subtracting it leaves the unramified kernel
cocycle with Frobenius value
\[
           U_{ix}=u_{ix}(\sigma)+\chi_i(\sigma)\sigma P_x.
\]
By [Morgan–Smith, Definition 3.2](https://arxiv.org/pdf/2103.08530v3#page=11)
the difference sought is \(e(U_{ix},v_q)\), with \(e\) the binary
Weil pairing. Indeed the global lift is a cocycle, so the correction
cochain can be zero. The only local term pairs an unramified
class against tame inertia by local duality. Equivalently, the
perfect pairing between the unramified line and the quotient by
it is the unique nonzero binary pairing. Changing \(P_x\) by a
fixed vector does not change the answer.

Condition on a common transposition in the joint affine field.
The \(1280\) differences are jointly uniform. To see this, over
\(\mathbb Q(V)\) the two cocycles \(a,b\) give all translations
\(V^2\) by independence and simplicity. This module has no
trivial quotient. The characters \(\chi_i\) are independent there
by valuations at \(p_i\), and are independent of those translations.
For \(g,h\) fixing \(V\), (3) gives
\[
        u_{ix}([g,h])=\chi_i(g)x(h)+\chi_i(h)x(g).
\]
Choose \(g\) with one character bit set, both translations zero,
and \(h\) with no character bits and a translation in one slot
pairing to one with \(v_q\). Left multiplication of \(\sigma\)
by their commutator flips exactly the desired difference. It
preserves the affine data and all abelian characters. All these
calculations take place in the finite Galois quotient of the
listed actions and cocycles, including the lifts. The resulting
bits are conjugation invariant on this locus by the local pairing
description (transport the local coboundary as well).
Chebotarev gives the assertion. No field for \(z_q\) was used.

If the difference vectors cover the binary plane, the unknown
initial vector cannot prevent (2). Zero is already present at
index zero. Each other vector is missed with relative density
\((3/4)^{640}\). Common transpositions have density \(1/8\), giving
the asserted bound. For (1) the only additional case after the
[rank-one and three-cycle tests](HECKE_KUMMER_SIGNS.md#using-the-opposite-parity)
is a common split prime \(q\equiv3\bmod4\). It has density \(1/192\).
Use the third row of the [256-point split-prime test](HECKE_KUMMER_SIGNS.md#prime-densities-and-a-finite-supply-of-first-points),
since \([-q]_{431}=-1\). This gives the second term.

## Putting the remaining problem on a conic

A way to break the parity constraint is to make the even-side
point literal, keeping *all* extra ramification invisible to the
binary Selmer conditions on the odd side. Here is a reduction to
one irreducible form at a time. We specify the prime-value inputs
separately. Neither is proved here.

Use (HH1) in the sense of [Harpaz–Wittenberg, §9.2.1](https://arxiv.org/pdf/1409.0993#page=34)
over \(\mathbb Q\) for **one irreducible binary octic**. Given
local pairs at a finite set containing infinity and the fixed
divisors, it gives a rational pair integral elsewhere, approximating
the finite pairs and the real direction, with value a unit outside
the set except for valuation one at a single further prime.
We call the restriction to the forms below \(H_8\).

**Lemma (A quartic with only three-cycle changes).**
Let \(g=g_1\) or \(g_3\) as a binary quartic. Fix a finite set
\(T\supset S\) and local projective arguments with nonzero
values there. At infinity allow the sign to be chosen as below.
Assuming \(H_8\), one can approximate all the finite arguments
arbitrarily closely by a rational argument \(x\) such that **every**
prime of odd valuation in \(g(x)\) outside \(T\) is a three-cycle.
The preliminary step excluding transpositions needs no \(H_8\).

**Proof.** Set \(m=\pm\prod_{\ell\in T,\ \ell<\infty}
\ell^{v_\ell(g(x_\ell))\bmod 2}\). At infinity choose the sign
of \(g\) to match \(m\), possible since the torsor of roots has
two real points. Choose the sign of \(m\) making
\((g(x_{431})/m,\Delta)_{431}=1\), possible since \(-1\)
is a nonsquare unit. At every other finite place of \(T\)
the norm condition is automatic by even valuations and the
unramified or split quadratic algebra. Outside \(T\) one can
take a unit value on primitive pairs by good reduction. At three
there is just one projective root and for larger primes the
degree suffices.

Thus the Châtelet surface
\[
                        U^2-\Delta V^2=g(x)/m
\]
is locally soluble. The quartic is irreducible, since the mark has
the full affine translation group. By the irreducible-quartic
case of Colliot-Thélène–Sansuc–Swinnerton-Dyer
([Theorem 8.11](https://geodesic.mathdoc.fr/item/JRAM_1987__374_152896/),
also [Skorobogatov, Theorem 3.5 and discussion](https://wwwf.imperial.ac.uk/~anskor/arith_geom_files/TCCnotes.pdf#page=20))
there is a rational \(x_0\) approximating all the arguments.
Outside \(T\) all transposition valuations are now even.

Move \(x_0\) to infinity by a rational coordinate change and
divide the transformed quartic by its leading coefficient, obtaining
\(f=X^4+A_3 X^3+A_2 X^2+\cdots\). Put
\[
 U=X^2+A_3 X/2+C,\qquad
 C=(\Delta l^2+A_2-A_3^2/4)/2,\qquad
                     \Delta Z^2=U^2-f .
\]
This is a smooth conic for generic rational \(l\). The right side
has leading coefficient \(\Delta l^2\) in degree two and discriminant
with leading term \(-8C^3\) as a polynomial in \(C\).
It has rational points at infinity. At the finitely many split-in-
\(\mathbb Q(\sqrt\Delta)\) primes outside \(T\) where \(g(x_0)\)
has odd valuation, prescribe instead a finite \(X\) giving an
original unit value. Taking \(l\) sufficiently large in each of
these local absolute values makes \(U^2-f\) a nonzero square there.
At all other places needing approximation use the point above
infinity. This includes any additional bad primes of the parametrisation.

Parametrise the conic by a projective line. The map back to the
original line has degree two. Over a root \(\theta\) of \(f\)
the two lifts have \(Z=\pm U(\theta)/\sqrt\Delta\).
Here \(U(\theta)\ne0\). The quartic root field \(B\) does not
contain \(\sqrt\Delta\), since a point stabiliser in the affine
\(S_4\) contains odd permutations. Thus pulling back \(g\) by a
coprime pair of binary quadratics gives an irreducible octic with
root field \(L=B(\sqrt\Delta)\). Its splitting field \(M\) is
the original \(S_4\) field, with \(\operatorname{Gal}(M/L)=C_3\).

There is one more step. A root of the octic would only force
**even** Frobenius. Write the octic as a rational constant times
\(N_{L/\mathbb Q}(u-\omega v)\) for projective coordinates \(u,v\).
Enlarge the old set to include all bad reductions, denominators,
ramification and small primes, using the local choices just given.
Add a fresh large three-cycle prime \(r\) by Chebotarev.
Its one quartic root has two octic lifts. Prescribe valuation one
at \(r\), using either lift. The two degree-one primes of \(L\)
have inverse nonidentity Artin symbols in \(M/L\), since the
involution above \(B\) inverts \(C_3\).

By [Artin reciprocity](https://www.jmilne.org/math/CourseNotes/CFT.pdf)
on \(u-\omega v\), the symbol at the sole further prime \(P\)
of (HH1) is forced by the local choices. Indeed outside the
enlarged set and \(r\) the linear factor is integral and its
ideal has norm \(P\) there. At old primes the local symbols are
constant on sufficiently small neighbourhoods, and \(L\) is
totally imaginary. Of the two choices at \(r\) at most one forces
identity at \(P\). Use the other. The rational Frobenius at \(P\)
is then a three-cycle. Both \(r,P\) have odd valuation, and all
other valuations outside \(T\) are even. This proves the lemma.

## Reduction for all parameters

**Proposition (Separating the two marks).**
Assume \(H_8\) and the low-corank converse. Then
\[
 X_t(\mathbb A)^{\rm Br}\ne\varnothing\ \Longrightarrow\
 X_t(\mathbb Q)\ne\varnothing
\]
unless the following conditions hold together, in the
[notation of the signed test](HECKE_KUMMER_SIGNS.md#a-sign-test-for-all-rational-parameters):
\[
          \tau=1,\quad h=-1,\quad (4),\quad\eta(t)=+1.              \tag{3a}
\]
Even counting (3a), failures have upper prime density zero on
each of \(q,-q,431q,-431q\) under the same assumptions.

**Proof.** By the rank-one result, apart from the two known ratios
\(1,-431\), we need only treat the two rows of (7) there.
For the second row, Brauer feasibility forces \(\tau\ne1\).
Choose \(dt=-431\) locally at 431 to exclude \(a\) from the
second space. For the first row outside (3a), condition (4)
fails. Hence some place excludes at least one mark from the
other space. These assertions follow from the local table.
In either case designate the side missing the other mark as
the side on which to force a line. On the other side we will
supply an explicit quartic value.

Start with \(T\) containing \(S\) and all primes of \(t\), and
choose compatible local multipliers throughout \(T\). On the
line side impose the resulting Kummer conditions there and
unramified conditions elsewhere. Its global space intersects
\(\langle a,b\rangle\) in precisely the required line.
While it is larger, choose a class outside that plane in the
space. By [Mazur–Rubin, Lemma 3.5](https://arxiv.org/pdf/0904.3709#page=9)
and Chebotarev, choose a fresh transposition where the two
marks vanish but that class does not. Add it to \(T\) with
both multipliers ramified. This cuts the space by exactly one
dimension and leaves the required line. The argument uses the
common quadratic refinements and localisation duality, so it
works before the local choices come from one global twist.

Once only that line remains, take local arguments for the explicit
quartic and use the lemma. Either real sign works. The resulting
squareclass (or its product with \(t\) if the explicit side is
second) gives \(d\). New ramification outside \(T\) does not
change any Selmer condition. This proves the assertion.

Only negative common transpositions \(t=-q\equiv1\bmod4\)
remain among prime families. For this case the first list in
(2) can be arbitrarily long under \(H_8\). Start with \(dt=1\)
as a target for the **second** quartic, using a rational argument
on that covering, and apply the lemma to \(g_3\) with local
values square throughout \(S\) and at all previously used primes.
The prescribed sign is positive by the norm test at 431.
Each new squareclass has fresh three-cycle primes and is
independent of the preceding ones. Its pairing on \(a,b\) is
zero because \(b\) is rational. Use these classes in place of
the primes in that list, starting with 1. The proof of (2) uses
only those properties, so the exceptional density tends to zero
by first fixing any list length and then taking the upper density.
This is not a uniform assertion about any individual \(q\).

## The last Frobenius bit

We spell out the extra input for (3a). In particular it is not
legitimate to prescribe arbitrary Frobenius at a prime divisor
of a polynomial by Chebotarev.

Take a transposition \(q\mid t\) in (3a), necessarily common.
Such a prime exists by \(h=-1\). Write \(q^*=\pm q\equiv1\bmod4\).
The space \(S(q^*)\) is \(\langle a,b,c\rangle\) with \(c\)
ramified at \(q\), as above. Use cocycles for this basis and
primitives \(\gamma_{jc}\) of the Weil cups \(j\cup c\)
for \(j=a,b\), unramified outside \(S\cup\{q\}\).
One may remove any extra odd ramification of a primitive by
adding a quadratic character of signed prime discriminant.
For a three-cycle \(\sigma\), let \(P_j\) be the unique vector
with \(j(\sigma)=(\sigma-1)P_j\), and set
\[
             \psi_{jc}(\sigma)=\gamma_{jc}(\sigma)+e(P_j,c(\sigma)).
\]
By [Morgan, Definition 3.1 and Proposition 3.3](https://arxiv.org/pdf/2309.02374#page=10)
these are class functions on that locus. Twisting \(A^{q^*}\)
by a squareclass locally trivial at \(S\cup\{q\}\) supported
elsewhere on three-cycles adds their sums over the new prime
support to the respective pairings.

Here is the extra prime-value hypothesis \(H_8'\). In the
construction of the lemma for \(g_1\) in (3a), after fixing the
old neighbourhoods and the choice at \(r\) forcing a three-cycle,
the further prime \(P\) of (HH1) can be required to give either
value of \(\psi_{bc}(\operatorname{Frob}_P)\). We only ask for
the two systems of neighbourhoods constructed below.

This condition survives a necessary compatibility test. Even
fixing the action over the maximal abelian extension of the octic
root field \(L\) does not determine the bit on three-cycles.
Indeed, over \(\mathbb Q(V)\) take two elements with \(a=0\),
one translating only \(b\) and one only \(c\), by vectors with
Weil pairing one. They fix \(M\), hence \(L\).
Their commutator fixes the affine data and \(L^{\rm ab}\) and
changes \(\gamma_{bc}\) by one by the cup equation. Multiplying
a three-cycle lift by this commutator flips the desired bit.
The test does **not** establish \(H_8'\).

**Proposition (A one-bit refinement suffices).**
Under \(H_8,H_8'\) and the low-corank converse the full
Brauer–Manin obstruction is sufficient for every nonzero
rational parameter of these two quartics. In (3a) the second
curve can be taken to have rank one with rational mark \(b\)
and primary Sha of order four.

**Proof.** Set \(T=S\cup\{\ell:\ell\mid t\}\). For the first
quartic prescribe \(d_v=q^*/t\) at all finite places in \(T\).
This is allowed by (4) and the unit condition at 431.
The sign in the Châtelet construction is the sign of \(q^*/t\),
since that number itself already has the required valuations
and 431 class. Thus for any output \(d=g_1(x)\), the multiplier
\(dt/q^*\) is square at \(T\) and is supported elsewhere only
on the two new three-cycles. Consequently \(S(dt)=S(q^*)\).
The mark \(a\) is rational on \(A^d\), where \(b\) also belongs
to Selmer by the local rules. Hence \(\beta_{dt}(a,b)=0\) by
\(\eta(t)=1\). We need
\[
                \beta_{dt}(a,c)=1,\qquad \beta_{dt}(b,c)=0.          \tag{4}
\]

The first entry of (4) can be selected **before** seeking a
prime value. We prove this using reciprocity on the original
quartic root field \(B\). Label the roots by \(z\in V\) with
\(g*z=gz+a(g)\). The functions
\[
           \xi_z(g)=\gamma_{ac}(g)+e(g*z,c(g))
\]
satisfy \(\xi_z(gh)=\xi_{h*z}(g)+\xi_z(h)\) by the cup equation.
Thus on the stabiliser of a chosen root \(\theta\) they define
a quadratic character \(\xi\) of \(B\), with the other stabiliser
characters its conjugates. At a three-cycle prime outside \(T\),
the character at the unique degree-one root evaluates to
\(\psi_{ac}\). Further, the transfer to \(\mathbb Q\) is trivial,
since summing the four \(\xi_z(g)\) gives zero. Equivalently,
on each orbit of a decomposition element the sum telescopes
to the stabiliser value of its orbit-length power. This proves
the transfer assertion also for ramified places by functoriality
of local reciprocity. Hence rational scaling contributes nothing
to the local product over \(B\).

Apply quadratic reciprocity in \(B\) to \(u-\theta v\), for the
**original** projective argument \(x=(u:v)\) of \(g_1\).
Outside \(T\) use primitive pairs locally. In the case of good
projective reduction a positive valuation comes from just one
simple degree-one root, and its valuation is that of the binary
form. If the root is at infinity use \(v-\theta^{-1}u\) instead,
accounting for the fixed factor \(-\theta\). Thus in comparing
two arguments the difference of the sums of \(\psi_{ac}\) at
the new primes is exactly the difference of the local character
products at \(T\), written additively. Even valuations make no
contribution. The same conclusion follows by taking the ratio
of the two linear forms, cancelling all fixed chart factors.
Consequently the first pairing in (4) is constant for sufficiently
small specified neighbourhoods at \(T\).

We can reverse it by changing the argument just at \(q\).
Locally the roots have degrees \(1,1,2\). Choose the affine
origin at the first fixed root. Inertia fixes all roots, and
\(c\) on tame inertia is the nonzero invariant vector \(v_q\).
The three character ramification bits are therefore
\(\epsilon,\epsilon,\epsilon+1\), since the two fixed vectors
are \(0,v_q\) and the other two pair to one with \(v_q\).
The quadratic component here is unramified of degree two as a
field. For primitive arguments with \(g_1\) in the prescribed
unit squareclass, the valuations at both linear roots are even
(after primitive normalisation of each root form). The quadratic
factor is a unit. Thus on ratios the common bit cancels by the
fixed squareclass of the whole quartic, and what remains is the
residue character of the ratio of the two quadratic-factor
values. Indeed the quadratic character of a residue unit upstairs
is the character of its norm. Equivalently this tests the ratio
of the products of the two linear factors.

Both readings occur. Send the two fixed roots to \(0,\infty\)
by integral projective coordinates. On the smooth local covering
\(Y^2=g_1(x)/d_q\) this tests the squareclass of the new coordinate
\(z\), up to a constant. On the special fibre its divisor is
\(2(P_0-P_\infty)\), so adjoining \(\sqrt z\) gives a geometrically
connected étale double cover of a genus-one curve. The associated
two-torsion divisor is nonzero because the two points differ.
There are rational points of the special fibre with both possible
fibre types. Indeed the cover and its nonsquare twist are smooth
genus-one curves over the finite field and each has a point by
Hasse. Lift by smoothness, and move off the two branch points
in the same local residue discs. The étale fibre type is locally
constant. This proves the claimed reversal, including at small
odd primes.

Of these two systems choose the one giving the first entry of
(4). The other entry now follows from \(H_8'\), using Morgan's
formula and the already fixed prime \(r\). The radical is exactly
\(b\), and the pairing has rank two on the three-space. The
converse gives rank one. The remaining two binary classes pair
perfectly, so neither admits a further lift in Sha, giving
\((\mathbb Z/2)^2\). This finishes the reduction.

In particular the extra bit is needed here only for common
support with incompatible parities. The argument does not show
that a prime-value conjecture is necessary for the surface
theorem. Even the octic step only uses the new prime to avoid
uncontrolled split-prime conditions. A construction allowing
many further three-cycles with the right sum of bits would do.

## Exact checks

PARI/GP 2.15.4. The following code checks the three local
planes, the small witnesses and the three lists, each in increasing
denominator order. The stopping denominators are \(12270,35035,18624\)
and the sums of the distinct prime multipliers are respectively
23332414514835534361, 423310423325188789375 and
162344482210392856159. The calculation does not test a conjecture
on primes or compute a sample distribution of pairings.

```gp
ck(t)=if(!t,error("failed sign check"))
R=polrootspadic(y^3-y-8,2,24);R=vector(3,i,select(t->lift(t)%32==[24,13,27][i],R)[1]);al=apply(y->(3*y^2+7*y)/8,R)
C(d,m)=apply(t->[valuation(t,2)%2,lift(t/2^valuation(t,2))%8],vector(3,i,m-d*al[i]))
mul(a,b)=vector(3,i,[(a[i][1]+b[i][1])%2,(a[i][2]*b[i][2])%8])
gen(a,b,c)=Set([a,b,c,mul(a,b),mul(a,c),mul(b,c),mul(mul(a,b),c),mul(a,a)])
for(k=1,6,U=[[1,0],[1,2],[3,1],[3,55],[7,1],[7,7]][k];ck(issquare(prod(i=1,3,U[2]-U[1]*al[i]))))
b=[[0,5],[0,1],[0,5]]
L=[gen(C(1,0),C(1,2),b),gen(C(3,1),C(3,55),b),gen(C(7,1),C(7,7),b)]
for(i=1,3,ck(#L[i]==8);for(j=1,i-1,ck(setintersect(L[i],L[j])==Set([b,mul(b,b)]))))
f=y^3-y-8;
F=-55*x^4+106*x^3+1323*x^2+1262*x-1323;
G=-23*x^4-537*x^3-2274*x^2+11435*x-821;
g1=-239*F; g3=-73*G;
B=52603020*x^2+499770936*x+1001493943;
ev(g,r)=subst(g,x,r)
three(p)=isprime(p)&&gcd(p,2*17447*431)==1&&#polrootsmod(f,p)==0
sgnF(p)=my(z=lift(polrootsmod(F,p)[1]));kronecker(ev(B,z),p)*kronecker(p,239)
ck(three(13469)&&13469%8==5&&ev(g1,-784/5)==13469*(122129/5)^2)
ck(three(3)&&ev(g3,-1)==3*584^2&&sgnF(3)==1)
profile(p)=[p%8,kronecker(p,73),kronecker(p,239),kronecker(p,431)]
{batch(j)=my(P=Set([]),R=73,T=g3,rr=[32,72],X,M,d);
 for(v=1,65000,
  if(gcd(v,R)>1,next);
  for(l=1,2,
   X=rr[l]*v%R;
   forstep(i=X-5*R,X+4*R,R,
    if(gcd(i,v)>1,next);
    M=ev(T,i/v)*v^4; if(M<=0,next);d=M/R^2;d=d/2^(2*(valuation(d,2)\2));
    if(denominator(d)!=1||d<=431||d%8!=if(j==1,1,7)||profile(d)!=[d%8,-1,1,1]||!three(d),next);
    if(sgnF(d)!=if(j<=2,1,-1),next);
    ck(issquare(M/d)); P=setunion(P,[d]); if(#P==641,return([P,v])))));
 error("too few witnesses")}
for(j=1,3,X=batch(j);P=X[1];print([j,#P,P[1],P[#P],sum(i=1,#P,P[i]),X[2]]))
```
