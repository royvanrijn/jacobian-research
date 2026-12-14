# Simultaneous cubic specialization at a rational Weierstrass point

A single curve with three independent rational three-torsion classes
and a rational Weierstrass point would give **both** real and imaginary
quadratic class rank at least three on the same mirror pairs. Its other
torsion and the simplicity of its Jacobian are immaterial for this
application. In genus three there is an additional incentive to allow
rational two-torsion. A reducible degree-seven polynomial lets the
binary-form count dispense with a logarithmic loss.

The starting comparison is [Gillibert–Levin, Corollary 3.2](sources/gillibert-levin-torsion-line-bundles.pdf)
and [Kulkarni–Levin, Theorem 1.3](sources/kulkarni-levin-hilbert-irreducibility-2111.15582.pdf).
For rational Jacobian three-rank \(r\), the latter gives separate
imaginary and real counts with ranks at least \(r\) and \(r-1\).
Here we specialize first to an imaginary field. The unit kernel there
vanishes outside a single exception. We obtain the real field by
descending the same radicals, as in the
[marked mirror argument](QUADRATIC_MIRROR_RANK_TWO_FROM_MARKED_MESTRE_TWISTS.md#the-common-local-conditions-and-the-mirror-classes).
A cubic trace polynomial for each line in the marked space controls
independence on a fixed set of congruences.

## Specializing all directions on one set of local conditions

**Theorem W1.** Let \(C/\mathbb Q\) be a smooth projective
hyperelliptic curve of genus \(g\ge2\) with a rational Weierstrass
point \(W\). Choose \(r\ge1\) independent classes in
\(J_C(\mathbb Q)[3]\). Write \(C\) in odd degree as
\(y^2=f(t)\), with \(f\) squarefree of degree \(2g+1\) and \(W\)
over infinity. Fix a finite set \(S\) of rational primes containing
three. One may prescribe any squareclass of \(f(t)\) in
\(\mathbb Q_p^\times/\mathbb Q_p^{\times2}\) for each \(p\in S\).

There are rational functions \(h_i\) representing the classes by
their divided divisors, an open real interval with \(f<0\), and
finitely many nonempty open local balls imposing these prescriptions,
with the following properties for **every** rational \(t\) in them.
At \(P=(t,\sqrt{f(t)})\), put \(K=\mathbb Q(P)\).

* The \(h_i(P)\) have valuations divisible by three at every finite
  prime of \(K\), and are local cubes above \(S\).
* They are independent in \(K^\times/K^{\times3}\) and their norms
  are rational cubes.

**Proof.** Move the rational branch value to infinity in the
degree-two quotient. The quotient has a rational point and hence is
a projective line. Removing square factors gives the stated odd degree.
For each class choose a rational divisor \(D_i\) of degree zero away
from \(W\). Indeed, adding \(eW\) for the least \(e\ge0\) admitting
an effective representative gives a unique such representative.
Existence for large \(e\) follows from Riemann–Roch. Two independent
sections would allow one vanishing at \(W\), contrary to minimality.
Uniqueness gives rationality. Subtract \(eW\), then use a power of
a rational local parameter to move the coefficient at \(W\) to zero.
Since \(3D_i\) is principal, take
\[
             \operatorname{div}(h_i)=3D_i,\qquad h_i(W)=1.
\]
The normalization makes the function unique and rational. With
\(\iota\) the hyperelliptic involution, \(h_i\iota h_i=n_i(t)^3\)
for some \(n_i\in\mathbb Q(t)^\times\). Indeed the divisor of the
norm on the line is three times the pushforward of \(D_i\), and
that degree-zero divisor is principal. Normalize its function to
take value one at infinity.

There is a fixed finite set of primes \(B\supset S\) outside which
all valuations of every defined nonzero evaluation are multiples of
three. To see this, on a finite open cover trivializing each \(D_i\)
write \(h_i=s_i^3 u_i\) with \(s_i\) a local equation of \(D_i\) and
\(u_i\) a regular unit. On a projective integral model these charts,
identities and inverses of the units extend after inverting finitely
many primes, by clearing denominators. The charts still cover after
deleting finitely many more primes since the image of the closed
complement is closed by properness and misses the generic point.
At a prime of \(K\) of residue characteristic outside \(B\) the point
extends by properness. Use a chart containing its reduction. The unit
has valuation zero.

At each \(p\in B\) take \(|t|_p\) sufficiently large. Both branches
approach \(W\), since \(z=1/t\) and \(y/t^{g+1}\) both tend to zero.
Thus \(h_i(P)\to1\) simultaneously, including at the split places.
For normalized \(v_p(p)=1\) require
\(v_p(h_i(P)-1)>2v_p(3)\), which gives a cube by Hensel's lemma.
If \(A\) is the leading coefficient of \(f\), its local squareclass
there is that of \(At\), since \(f(t)/(At^{2g+1})\to1\).
Every squareclass can be attained arbitrarily far out by multiplying
\(t\) by inverse even powers of \(p\). This works also at two.
Choose a real interval in the negative range avoiding all zeros,
poles and branch values in use.

For a nonzero vector \(e\in\mathbb F_3^r\) take representatives
\(0,1,2\), and put \(h=\prod h_i^{e_i}\), \(n=\prod n_i^{e_i}\).
The function \(h\) is not a cube even on the geometric curve,
by independence of the divided-divisor classes. The cubic
\[
           R_e(Z)=Z^3-3n Z-(h+\iota h)\in\mathbb Q(t)[Z]
\]
is irreducible. If \(z^3=h\), then \(z+n/z\) is a root and
\(z\) has degree three over \(\mathbb Q(C)\). A quadratic equation
recovers \(z\) from \(z+n/z\), so the latter generates the same
cubic extension over \(\mathbb Q(C)\). This proves irreducibility
even over that larger base field.

If the specialized \(h(P)\) were a cube \(b^3\) in \(K\), then
\(\operatorname{N}(b)=n(t)\), by uniqueness of the rational cube
root. Thus \(\operatorname{Tr}(b)\) would be a rational root of the
specialized cubic. To exclude this on a fixed ball, first choose a
rational specialization at which \(R_e\) is irreducible. Such a
parameter exists by [Kulkarni–Levin, Theorem 1.2](sources/kulkarni-levin-hilbert-irreducibility-2111.15582.pdf)
applied to the map \(C\to\mathbb P^1\), excluding the thin image
of the rational points of the degree-three cover \(R_e=0\) and its
finitely many exceptional fibres. A reducible cubic has a rational
root. The transitive cubic group contains a three-cycle. By
[Chebotarev, Fact 2.1 and Theorem 3.1](sources/lenstra-chebotarev-density-notes.pdf)
choose a fresh prime of irreducible reduction outside \(B\) and all
denominator and discriminant exceptions. On a sufficiently small
ball about the chosen specialization the coefficients are integral
and have the same reduction. A rational root of the monic polynomial
would be integral there, which is impossible.

One such prime per projective line suffices, hence at most
\((3^r-1)/2\) additional primes. Choose them distinct. The resulting
local conditions and the interval are simultaneous by weak
approximation. This proves W1.

## Counting the two fields together

**Theorem W2.** Under W1, there are
\[
                \gg_{C,S,\mathrm{conditions}}
                   X^{1/(g+1)}/(\log X)^2
\]
distinct pairs \(K=\mathbb Q(\sqrt D)\), \(k=\mathbb Q(\sqrt{-3D})\)
with \(D<0\) fundamental, \(|D|\le X\), and
\(|\operatorname{disc} k|\le3X\), satisfying the prescribed local
conditions on \(K\). Both ordinary class groups have three-rank at
least \(r\). The real field \(k\) has an everywhere unramified
\(C_3^r\)-extension split at all primes over \(S\).
If all rational irreducible factors of \(f\) have degree at most
six, one can replace the displayed lower bound by \(\gg X^{1/(g+1)}\).

**Proof.** Omit \(K=\mathbb Q(\sqrt{-3})\). Send a virtual element
\(\alpha\) to the class of the unique fractional ideal
\(\mathfrak a\) with \((\alpha)=\mathfrak a^3\). A principal
\(\mathfrak a\) makes \(\alpha\) a cube times a unit. The unit group
of this imaginary field has order prime to three, so W1 gives
\(r\) independent classes in \(\mathrm{Cl}(K)[3]\).

In \(M=K(\zeta_3)\) these elements remain independent modulo cubes
by the degree-two norm. Adjoining their cube roots gives
\(N/M\) with group \(C_3^r\) by
[Milne, Fields and Galois Theory, Theorem 5.30](sources/milne-fields-galois-510.pdf).
Away from three divide out the cubed uniformizer powers. The remaining
unit gives an étale cubic algebra, so the extension is unramified.
It splits above \(S\) by W1. The involution of \(M/k\) inverts
\(\zeta_3\) and acts by inversion on each marked class by the norm
identity. Consequently \(N/k\) is Galois and the two inversions
cancel in its action on the radical group. The resulting central
extension by an involution splits. Indeed the square of a lift can
be canceled by the square of an element of the odd-order kernel.
Taking the fixed field of this involution gives a \(C_3^r\)-extension
of \(k\). Its finite ramification indices, and its local degrees
above \(S\), divide both two and \(3^r\). Real places stay real
by odd degree. [Unramified reciprocity, Milne, Theorem 0.4](sources/milne-cft403.pdf)
now gives the real class-rank bound.

Multiplying \(f\) by a fixed square makes it integral. For coprime
\(a,b\), the field at \(t=a/b\) is given by the squareclass of
\[
                   F(a,b)=b^{2g+2} f(a/b).
\]
The homogenization has one simple root at infinity and no multiple
root. Rational height \(H\) gives \(|D|\ll_C H^{2g+2}\).
Apply [Kulkarni–Levin, Theorem 1.2](sources/kulkarni-levin-hilbert-irreducibility-2111.15582.pdf)
to the fixed W1 balls and interval. A rational translation by weak
approximation puts a smaller ball at zero at every chosen place,
changing heights by at most a constant factor. The count
\(\gg H^2/(\log H)^2\) gives W2. Multiplication by the squareclass
of \(-3\) is injective, and the discriminant of the mirror is
\(-3D\) or \(-D/3\) according as three does not or does divide \(D\).

For the stronger count use
[Stewart–Top, Theorem 1 and Section 6](sources/stewart-top-ranks-of-twists.pdf),
with squarefree exponent two. Choose two distinct rational numbers
inside the interval with positive denominators, and use their
numerator-denominator columns as a nonsingular integer substitution
in \(F\). Positive arguments then give parameters inside the interval.
The transformed form has nonzero discriminant, nonzero end coefficients
and the same factor degrees. Choose rational arguments meeting all
finite local conditions by weak approximation under the projective
substitution. Represent them by a primitive integral pair. One fixed
congruence class of pairs about this pair preserves the conditions by
continuity. The theorem and its positive-coordinate proof give
\(\gg X^{2/(2g+2)}\) distinct signed squarefree values up to size
\(X\) after dividing out the fixed square divisor. All are negative
and give distinct squareclasses, as the denominator power is even.
Adjust the size bound by a factor of four for discriminants. This
uses W1 on every parameter in the slice, without subtracting an
exceptional set from a count of distinct fields.

## Applications and the remaining genus-three problem

**Corollary W3a.** For any fixed \(S\) and prescriptions as in W1,
there are \(\gg X^{1/3}\) pairs as in W2 with three-rank at least
two on both sides.

Indeed \(y^2=(x^3-1)(x^3-4)\) is smooth of genus two and has the
rational branch point \(x=1\). Its two independent classes are
[Gillibert–Levin, Lemma 3.3](sources/gillibert-levin-torsion-line-bundles.pdf)
with \(m=3,b=-5,c=2\). Sending \(1\) to infinity gives degree five.

Here is an explicit choice of balls for \(S=\{2,3\}\) without
prescribing the two squareclasses. Write
\[
     h_1=(x^3+2-y)/3,\qquad h_2=y-x^3+2.
\]
Both norms are \(x^3\). Take \(1<x<\sqrt[3]4\) and impose
\[
 x\equiv1\pmod{2^2 3^6},\qquad x\equiv7\pmod{13},\qquad
 x\equiv11\pmod{31}
\]
on rational numbers integral at these primes. Above two, \(v_2(y)\ge1\),
and above three, \(v_3(y)\ge4\), since \(v_3(x^3-1)\ge7\) and
\(v_3(x^3-4)=1\). Hence both functions are sufficiently close to one
for the cube test in W1. At other primes where \(x\) is integral the
two conjugate values of each function are integral. They cannot both
vanish in the residue field, since that would force \(x=0\) and then
their sum would be nonzero. Where \(x\) has a pole, divide the
functions by \(x^3\). These normalized values are integral, with
nonzero conjugate sums modulo the prime and norm \(x^{-3}\). In
either case the product has valuation a multiple of three at each
place and one factor is a unit.

At 13 take \(y=2\) in the residue field and at 31 take \(y=7\).
These are simple roots of the respective fibre equations. The
residues \((h_1,h_2)\) are \((6,12)\) and \((8,11)\).
Raising each pair to \((p-1)/3\) gives \((9,1)\) and \((1,5)\).
The two off-diagonal ones and the two nontrivial diagonal entries
force both exponents of any cube relation to vanish modulo three.
These balls therefore work for every parameter in the indicated
intersection. For the class group conclusion omit
\(\mathbb Q(\sqrt{-3})\) as in W2.

**Corollary W3b.** Each fixed
[HG11 curve](GENUS_THREE_MARKED_TORSION_DEFORMATIONS.md#a-rational-weierstrass-family-with-two-marked-directions)
supplies \(\gg X^{1/4}/(\log X)^2\) pairs as in W2 with three-rank
at least two on both sides from its own parameter line.
Use its two rational marked directions and the point at
infinity directly. The independence asserted here is on W1's
restricted parameter set. [HG12](GENUS_THREE_MARKED_TORSION_DEFORMATIONS.md#two-simultaneous-all-prime-virtuality-conditions)
by itself proves virtuality on a different integer progression.

**Corollary W4.** For a smooth genus-three hyperelliptic curve over
\(\mathbb Q\) with a rational Weierstrass point, three independent
rational three-torsion classes suffice for simultaneous all-prime
virtuality with independence and for the paired rank-three bound
\(\gg X^{1/4}/(\log X)^2\). The virtuality construction problem
requiring these three rational directions is therefore equivalent
to finding the curve with these directions. The converse simply
forgets the specializations.

The [four equations of HG23e](GENUS_THREE_GLOBAL_MARKED_OBSTRUCTIONS.md#hg23e-four-explicit-remaining-equations-for-another-construction)
offer a sufficient target. Find rational parameters on its chart
giving a squarefree septic, with three independent marked order-three
classes. The point at infinity is then rational Weierstrass. The
additional geometric simplicity and exact full torsion requirements
of the stronger HG23e question would also solve the marked-norm
construction of a simple Jacobian with exact torsion \(C_3^3\).
A solution in either scope need not lie in the HG21 congruence
family or give infinitely many geometric curve classes.

For the field count it would be especially useful to find such
a curve with **reducible** degree-seven polynomial, in any chart.
Every factor then has degree at most six, so W2 gives
\(\gg X^{1/4}\) pairs. This objective is incompatible on the same
curve with full torsion \(C_3^3\). A reducible septic has an
irreducible factor of degree \(1\le d\le3\). The sum of its branch
points minus \(dW\) is rational and twice that divisor is principal,
by the factor itself. It is not principal. A function regular away
from \(W\) has the form \(A(t)+B(t)y\) with polynomial \(A,B\).
The pole orders of its terms have opposite parity, and \(y\) has
pole order seven. Thus a pole of order at most three forces \(B=0\),
whereupon all zeros at finite branch points have even order.

Conversely, any nonzero rational two-torsion forces reducibility.
The seven branch point differences generate a group of order \(64\).
Their sum is principal by \(y\), and every other relation would,
on taking a complement if necessary, contradict the degree-at-most-three
argument above over the algebraic closure. This accounts for all
\(2^{2g}\) geometric two-torsion points. The unique representative
of a nonzero class by at most three finite branch points must be
Galois stable for a rational class. In particular the
[two-torsion obstruction for split gluings](GENUS_THREE_MARKED_TORSION_DEFORMATIONS.md#a-rational-two-torsion-obstruction-to-exact-odd-full-torsion)
would give the stronger count for any such gluing meeting the
rational branch point and three-direction hypotheses.

The rank-three constructions and counts in W4 remain conditional on
finding the specified curve. Neither the genus-two example nor the
two independent directions in HG11 furnish it.
