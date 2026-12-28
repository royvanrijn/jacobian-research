# Separating primes with one cubic translation

Use the [431 surface and invariant](HECKE_KUMMER_BRAUER_DEPTH.md#the-brauermanin-set).
The two multipliers on \(E,A\) are independent integers, each used at
every place. The only other maps needed here are the
[matched-root translation](HECKE_KUMMER_INFINITE.md#three-curves-over-the-exceptional-line)
\(T\) on the cubic pencil and its inverse.

**Theorem (Independent permutations).**
Take any subset of \(19,53,59,227,503\). On each special fibre keep
the *core* consisting of the pairs with neither factor the origin
modulo simultaneous sign on the two unit twists, together with the
non-axis directions over the two origins. Write \(m_p\) for the number
of pairs of core points interchanged by the remaining sign involution
\(\tau\) (negate just one factor). Unit multipliers and \(T^{\pm1}\)
induce a group containing, independently at each selected prime,

* all even permutations of the \(m_p\) pairs on the quotient, and
* in the kernel on the quotient, flips of any even number of pairs.

In particular the simultaneous action on the cores is transitive.
An operation supported at one prime here can be implemented with
identity action to arbitrary precision at the other primes.
For this last assertion take the other local inputs in the core disks,
or in a dense open as explained below. The sign pairs are genuine
blocks. The two origin curves require separate operations.

**Theorem (Shared orders on the nonzero diagonal).**
Every nonempty product of opens in
\[
 X_{61}^{1/2}\times X_{8689}^{1/2}\times X(\mathbb R)
            \times\prod_{p\in\{19,53,59,227,503\}}X(\mathbb Q_p)
\]
contains rational chart points on infinitely many distinct common
twists of positive rank on both sides. One can include \(9491\)
and then infinitely many full factors using the recursive
[prime tests](HECKE_KUMMER_INFINITE.md#a-finite-test-for-adding-a-prime)
with this enlarged initial list. In particular 19 and 503 share
divisors on \(E\), while 19 and 227, and 227 and 503, share divisors
on \(A\). At 53 and 59 the two nonsquare second orders are both 65.

**Corollary (Three extra factors on the zero regions).**
The [simultaneous zero regions](HECKE_KUMMER_ZERO.md), including
the extra ramified cases with square twist at 61, admit the three
full factors at 53, 227 and 503 simultaneously with the real place
and infinitely many twists. This does not include the separate
corollary with additional Selmer marks.

[Goel, v2, main theorem and §§8–9](https://hexagonmath.org/pdf/2612.04117v2)
uses automorphisms of a CM self-product, including shears giving a
projective action on exceptional lines. Here we have a cyclic action
on non-axis directions. We use a single intersection **after dividing
by the sign**, then recover the signs separately. No permutation
theorem for a self-product is needed. Translations on the same smooth
genus-one pencil alone commute and preserve the parameter. In this
construction the moving supports come from conjugating by multipliers.

## The supported cycles

Use the [resolved coordinates](HECKE_KUMMER_19.md#the-non-axis-directions)
\(b=h^2,s=k/h\), with \(h,k\) the odd parameters at the origins.
Use depressed abscissae \(x,v=u+5/12\) with cubics \(F,G\) and
\(G(v)=t^2F(x)\). The core is exactly the union of the projective
cubics for \(t\in\mathbb F_p^\times\). Indeed both original cubics
are irreducible. A finite solution therefore gives a unique point
with that \(t\), and at infinity \(v/x=s^{-2},t=s^{-3}\) identify
the directions bijectively (use \(s=(v/x)/t\)). All these pencil
members are smooth by the checks below. These identifications hold
on entire residue disks by the unit Jacobian at infinity and the
free sign action on the affine chart.

Here are the orders for the square and nonsquare unit twists.
The last two columns concern the sign quotient.

| \(p\) | \(E_+,E_-\) | \(A_+,A_-\) | \(m_p\) | intersecting multiplier pair |
|---:|:---|:---|---:|:---|
| 19 | 13,27 | 17,23 | 200 | 2,1 |
| 53 | 67,41 | 43,65 | 1359 | 1,6 |
| 59 | 71,49 | 55,65 | 1742 | 1,4 |
| 227 | 245,211 | 253,203 | 26090 | 1,6 |
| 503 | 501,507 | 497,511 | 126766 | 1,5 |

A unit multiplier on a side is prime to all selected residue
characteristics and all the displayed orders on that side at the
selected primes. These maps biject whole core disks by the formal
law, also at infinity where the two linear coefficients are units.
The same is true of \(T\) by smoothness. All commute with \(\tau\),
which sends \(t\) to \(-t\) and is free here. Quotient points are
thus abscissa pairs, and the directions \(D\) on the quotient are
labelled by \(s^{-2}\).

No selected characteristic divides any order in the table. Hence
there are scalar actions \(U_p\) fixing all ordinary reductions
everywhere and all other selected directions, acting on \(s\) at
\(p\) by any nonzero ratio. Use 1 modulo all orders and the Chinese
remainder theorem on the characteristics. On \(D\) this gives a
regular cyclic group. The normal closure of \(U_p\) contains the
conjugates supported on \(B=T(D)\) and on \(M B\) for the intersecting
pair \(M\) in the table. Local units used for conjugation always
lift to simultaneous units. Impose the required residues modulo the
local orders and characteristic, then avoid any remaining prime
divisors. No restriction is needed on their action elsewhere.

The two supports intersect in one quotient point \(z\). Commutators
of elements moving \(z\) on the two supports yield the three-cycles
on \(z\), any second point of \(B\), and any second point of \(M B\),
by direct application of the four factors. They generate the
alternating group on the union. Indeed alternating groups on two
sets of size at least three meeting in a point generate the alternating
group on the union. For a single common point use these same
commutators to get crossing triples. With two common points, triples
through those two and every other point suffice by conjugation.
This also proves the assertion for a connected family of triples.

Consider the equivalence classes generated by taking all translates
of that union under the full permutation group. Each nonsingleton
class carries its alternating group in the projected normal closure.
The class \(C\) containing \(B\) is stable under every generator
whose image of \(C\) meets \(C\). Here is a small certificate of
connectivity.

1. Starting with \(B\), take the successive scalar pairs in the
   checker. Each sends some point of \(B\) into the set already
   obtained. Close under the scalars accepted so far. The resulting
   sizes in table order are \(200,1293,1647,25186,124293\).
2. On each unit twist both elliptic groups are cyclic. For each
   ordered pair of point orders represented in the affine part of
   \(B\), the entire row of that twist with those orders has been
   reached. This makes \(C\) stable under **all** unit scalars,
   since at least one such row exists and each is preserved.
   Also some point of \(B\) maps by \(T\) into the reached set.
   Thus \(C\) is stable under \(T^{\pm1}\) and contains \(D\).
3. There are \(0,1,3,8,12\) further affine rows, respectively.
   In each, some point maps by \(T\) into the reached set. Unit
   scalars are transitive on each row by cyclicity and lifting of
   local units. This proves \(C\) is the entire quotient.

On the core itself the element of \(U_p\) with ratio \(-1\) flips
exactly the pairs in \(D\). Conjugating realizes every subset of
that size since the alternating group is transitive on such subsets.
Two subsets differing by one exchange give a flip on any two pairs.
All these words are supported at \(p\). This proves independence
including the sign assertion. A product of alternating groups on
the undivided cores would contradict commutation with \(\tau\).

## From permutations to full factors

We detail the passage to the closure of rational points. A fixed
rational operation may be applied to chart approximants on its
domain, then one can take limits. For a word in the normal closure,
at places to be kept fixed take the central supported multiplier
arbitrarily close to the identity there, imposing 1 modulo the
respective orders times high powers of the characteristics. At the
two Brauer places use the [return table](HECKE_KUMMER_19.md#operations-and-separation-of-places).
For conjugating scalars use units also at these places. None of the
five new characteristics divides a required old return modulus.
The inverses of such scalars are realized to any finite precision
by integer units, by inverting on the finite quotients and on the
formal parameters. This works at the old primes on all unit and
ramified twists at the five new places, and on the nonzero loci at
61 and 8689. For the latter, \(T^{\pm1}\) preserve the locus by the
[starred-root calculation](HECKE_KUMMER_DIAGONAL.md#moving-between-disks).

More explicitly a generator of the normal closure is a conjugate
by a finite word. At the active prime the conjugator and its inverse
need only have the specified permutations and be disk bijections.
At a place already treated, the conjugator is locally invertible
on a dense open, and we undo it there in the limit. One may use
positive integral scalar conjugators, replacing inverses in the
finite permutation group by positive powers. Each such fixed word
is dominant and étale on a dense open in characteristic zero.
Its intermediate chart conditions thus cost only a proper closed
set. Undo \(T\) exactly and each scalar by the preceding limiting
procedure in reverse order. Continuity at the finitely many
intermediate points suffices. This argument also applies off the
core at a treated place. Shrink to this dense open and use closedness
afterwards. At the active prime an initial *whole* disk remains a
whole disk under each approximating word, so input lifts can be
chosen separately for each word.

### Entering all five cores

Use the [six seeds and sixteen labels](HECKE_KUMMER_DIAGONAL.md#filling-the-first-disks)
in the proof of nonzero density. Keep that proof's flexibility at
61 and 8689. On the first factor the reduction orders at all five
places are coprime to \(8608\cdot61\cdot8689\). Thus the coefficients
of the point combination can also give the first listed point
\(P_0\) on reduction at all five places. Take \(49P_0\) instead
in the row \(-177661\). On the second side take the listed \(Q\).
In forming the old formal cosets choose the coefficient increments
on the first side divisible by all five first orders, and on the
second side divisible by all five second orders. For the latter
take an lcm with the old formal multiplier. The added factors
are units at 61 and 8689, so the two formal steps are unchanged
up to units.

All six twists are units at the five primes. All these points
have affine reduction with one exception. On the distinguished
row the orders of \(P_0\) are \(27,41,49,211,501\) in table order,
and \(Q\) reduces to the origin at 59 only. Our choice puts both
reductions at the origin there. For an actual rational point in
the required old disks both factors are nontorsion by the invariant.
Equalize the two finite formal valuations at 59 by multiplying
the shallower coordinate by a scalar of the required 59-adic
valuation. Impose returns at the old pair and units on the four
other reductions. No order has factor 59. This gives a non-axis
direction.

In [moving between the old disks](HECKE_KUMMER_DIAGONAL.md#moving-between-disks),
the first scalars can always be units at the five places by the
same coprimality. Each cubic map preserves the core because it
preserves \(t\), and every member there is smooth. Thus rational
points meeting any old opens can start simultaneously in all
five cores. In particular no return congruence requiring a
multiple of 5 on the second factor has been used.

### Filling the disks from arbitrary lifts

First move the five input reductions to the direction \(s=1\)
independently. At \(s=1\) the derivatives of the two abscissae
after \(T\) are
\[
 (3,5),\ (7,46),\ (14,17),\ (226,11),\ (233,260).
\]
We can take preimages at the Brauer places for this one common
\(T\). Before applying it, multiply the second factor by
\(1+pc\bmod p^2\) at each place, returning on the old disks.
This changes \(s\) by \(pcs\bmod p^2\) and fixes \(b\).
Indeed the reduced multiplication series for \(p\) starts in
degree at least \(p\), so the assertion follows on dividing by
the odd parameter as in the [digit calculation](HECKE_KUMMER_19.md#starting-at-every-lift).
The two derivatives are therefore valid even with arbitrary
\(b\equiv0\bmod p\). Since the reduction orders are prime to
\(p\), at most two choices of \(c\bmod p\) fail one of the first
formal generator tests. Multipliers 1 modulo all orders on their
side, with independent characteristic-adic digits, now fill one
whole disk at each place simultaneously. The independent
permutations give every product of whole core disks. Equivalently
one can work throughout with prescribed finite depths, choosing
the input lift to a disk bijection after fixing its word.

### Boundary order

Give a unit target with exactly one origin on reduction the label
of the factor to be killed. Use a scalar divisible by the following
prime divisor of its reduction order. Columns are in table order
within each row, with the two twists on each side.

| \(p\) | \(E_+,E_-\) | \(A_+,A_-\) |
|---:|:---|:---|
|19|13,3|17,23|
|53|67,41|43,13|
|59|71,7|11,13|
|227|5,211|23,29|
|503|167,13|71,73|

Start in the core with reduction of exactly this prime order
on the indicated side. Take the scalar a unit at all selected
characteristics. It sends a suitable whole affine disk onto
the desired disk. It can affect a previously finished boundary
target only when the surviving side there is the side now
being killed and its order is divisible by the chosen prime.
In that case do the killing **before** finishing that other
target. The checker verifies acyclicity by removing vertices
with no incoming arrow for each of the \(5^5\) patterns (four
side and twist choices or no such target). In particular the
shared order 65 never requires killing by 5, which would
interfere with the second return modulus at 61.

Process the boundary targets in this order. Earlier achieved disks
admit preimages since on a killed side the reduction is already
the origin and on a surviving side the scalar can be taken invertible.
At waiting places use full disks over non-axis directions, preserved
as a collection by any scalar units at the characteristics. After
each step restore all core disks there by the supported words above.
All killing scalars can return at the two Brauer places. Thus this
procedure gives arbitrary products of the boundary disks and core
disks. Finally a chart target reducing to both origins, including
any ramified target, has nonzero formal parameters whose valuations
differ by an integer. Divide the deeper one locally by the necessary
power of the characteristic in the formal group to equalize them.
This gives a core preimage. Use CRT to implement that power to
arbitrary precision with returns elsewhere. No other selected
characteristic or order interferes. This finishes the finite proof.

### Inserting 9491

The [two translated directions at 9491](HECKE_KUMMER_INFINITE.md#exact-inputs)
give both unit generator disks and an inverse passage to a full
direction disk for ramified targets. There is one extra overlap:
the orders on \(E\) are \(9527=7\cdot1361\) and
\(9457=49\cdot193\). The orders on \(A\) are \(9511,9473\).
Among the five-prime orders and old return factors, only 7
interferes on the same side. Insert this local construction
during the boundary step as follows.

* First finish 53 if labelled \(A\), then 59 if labelled \(E\).
  These have no predecessors left in this order: the first
  surviving orders are 67 or 41, and the second are 55 or 65,
  where only the kill by 13 at 53 could interfere.
* Now process 9491. Its scalar requirements can return on the
  surviving sides just listed and on the two Brauer places.
  On killed sides only formal returns matter. At waiting primes
  keep non-axis direction disks during each scalar move and
  allow the entire core during translations. As before one can
  restore all core disks with returns also at 9491, since no
  small characteristic divides any of the four orders there.
* Finish the other boundary requirements in a compatible order.
  No remaining kill on \(E\) uses 7, and all can return at 9491.

For the middle step, \(T^{\pm1}\) preserve the already finished
one-origin regions as sets, which permits taking preimages there.
Indeed with first coordinate formal and second ordinary nonzero,
\(t\) has positive valuation. Over an extension put
\(X=t^{2/3}x\). The reduction \(H(u)=X^3\) is smooth and the
three matches specialize to the line \(X=0\). Translation
specializes to the identity, so \(X\) remains a unit and the
second reduction stays ordinary and unchanged. With the sides
reversed use \(t^{-2/3}u\) and the analogous argument. This holds
for both signs and the inverse. The argument on waiting disks can
be made on rational approximants just as in the next paragraph:
place them over directions before killing into the formal groups
at 9491 and before each subsequent nonunit scalar there. For entry
at 9491 both coordinates are nontorsion by the old invariants.
The same formal-ratio limits then give the required directions.

With this prefix the
[finite tests and sieve](HECKE_KUMMER_INFINITE.md#supplying-the-primes)
apply with this prefix. The proof there only needs the full old
product and three-cycle reduction at the old extra primes.
[Real approximation](HECKE_KUMMER_DIAGONAL.md#adding-the-real-place)
and the genus-seven argument give the remaining claims.

### Keeping three cores during the zero construction

For the corollary keep 53, 227 and 503. On the old side use as
return moduli powers of \(61\cdot8689\) times the products of
\(60,64,8772,8608\) on \(E\) and \(4,62,60,8690,8688\) on \(A\).
These cover every local twist by the [zero-region tables](HECKE_KUMMER_ZERO.md#from-cubic-disks-to-elliptic-targets)
and the formal and ramified arguments there. None of the three
new characteristics divides either modulus. Thus supported words
still return on a dense old open: even if \(T\) changes an old
region, its inverse undoes that move. Use conjugating scalars
invertible on all old twists.

In the initial approach to the two old infinity inputs, multiply
into the formal groups at the three new primes too. This time
there is no old return condition on those first multiples.
Prescribe non-axis directions at all five places independently.
Every subsequent cubic move preserves the three cores. Before
any elliptic move, restore non-axis directions there by supported
words. The elliptic multiplier may be chosen prime to the three
new characteristics, so it preserves those directions as a set
even if it kills other reductions. This maintains core entry
throughout the zero proof.

For precision about limits, carry out each old approximation on
rational chart approximants with core reductions at the new primes.
One can always require avoidance of any proper closed set, since
the initial independent multiples in the required opens are
Zariski dense and each fixed operation is dominant. More formally,
retain as old limits those for which every neighborhood contains
a Zariski dense set of such approximants. This condition is closed.
It is preserved by each continuous dominant move with core output,
after shrinking the input neighborhoods. For a supported return,
first choose rational inputs avoiding the finitely many intermediate
exceptional loci, then select sufficiently accurate inverse multipliers
and shrink again around these inputs. At a chart input with both
coordinates nontorsion every small neighborhood still contains
Zariski dense independent return multiples. Such inputs suffice
since there are only finitely many torsion abscissae on quadratic
twists, as in the [real and infinitude argument](HECKE_KUMMER_LOCALIZATION.md#precision-real-points-and-infinitude).
This permits the same argument even for old limits on the boundary.

Fill the three disks using the supported
conjugate \(T U_p T^{-1}\) to keep the old places fixed.
Use a supported word to put each input over the translated direction
at \(s=1\). On that disk the conjugated
second scalar \(T[1+pc]T^{-1}\) changes the two abscissa digits
by the displayed nonzero derivatives times \(c\), by the same
Taylor calculation. The central scalar can return everywhere
else. Thus from any lift in that disk we obtain both primitive
coordinates, which is all that the disk argument needs.
Use the boundary table with 7 replacing 5 on \(E_+\) at 227.
The chosen primes avoid the corresponding old return moduli
and the other two orders on the same side. The boundary and
real arguments now apply unchanged.

## Evidence and limits

Run the [checker](hecke-slice-profiles/replay/check_kummer_permutations_431.py)
from the root with Python 3.12.3, standard library and assertions enabled.

    python3 research/arithmetic/hecke-slice-profiles/replay/check_kummer_permutations_431.py

The checker compares the two critical-value quadratics for every
nonzero parameter, generates the cyclic rows by addition, and
computes chords in the cubic ring with basis \(1,\alpha,\alpha^2\).
A residual point at infinity uses the chord slope as
\(v/x\). For affine witnesses a failed unit division discards that
candidate only. For the derivatives it repeats the direction
calculation modulo \(p^2\), where units in the unramified cubic
ring have exponent dividing \(p(p^3-1)\). As a size check, at 19
the quotient has \(12\cdot16/4+26\cdot22/4+9=200\) points.

The checker also imports the six-seed checker and checks the entry
denominators, the five orders on the exceptional row and the boundary
choices. The internal run passed all five degrees and 3125 precedence
patterns. Replacing the intersecting pair at 53 by the identity or
incrementing the degree at 227 caused rejection. The calculation
does not show connectivity at
unbounded primes. The enlarged recursion still has density zero.
In particular one needs a uniform replacement for the finite row
and intersection checks, a treatment of more general boundary
conflicts and control of the primes with rational two-torsion for
a density-one result. Independent review and replay remain open.
