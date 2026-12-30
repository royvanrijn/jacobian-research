# Initialization at one further prime on the 431 surface

Let \(X=\operatorname{Kum}(E\times A)\) for the curves of conductors
\(431,228442499\). Use the [chart, orientations and generators](HECKE_KUMMER_DIAGONAL.md#coordinates-on-the-whole-nonzero-locus).
Write \(\ell=61,8689\) for the old primes and \(p\) for the new prime.
On V at both places, \(U=(u+r)/\ell\) is a unit, the common twist is
locally \(D=-101\), and the oriented first reductions are
\[
             iG+jT,\qquad hG'+lT',\qquad
             (i,j,h,l)\bmod(32,2,4304,2).
\]
Here \(l\) is a bit. Use \(\chi_\ell\) for the quadratic character.
Compatibility means \(i\equiv h\bmod2\). Call a first reduction
**regular** when it is outside the two-torsion. Write \(T_{\rm m}\)
for matched translation on the ratio cubic, to distinguish it from
the short generator.

The [one-prime criterion](HECKE_KUMMER_SIMULTANEOUS.md#one-arbitrary-sufficiently-large-prime)
asks for a rational chart point in each primitive old open reducing
into the supported orbit \(\Omega_p\). Call such a reduction **entry**.
There are two different issues. On the regular disks used below we
can supply formal primitivity from the reduction. The reductions themselves
retain finite information even after all the indicated unit moves.

**Theorem (Old labels with one further full factor).**
For all sufficiently large \(p\) the following hold, with the same
low-corank converse input as in [the exceptional-place theorem](HECKE_KUMMER_FOUR.md).

1. The full one-prime criterion is equivalent to entry in **122**
   old opens specified below. Of these, 114 require only regular
   reduction data. On the nonzero diagonal alone the exact test is
   the sixteen labels \((j,l,h/i\bmod8)\) with \(269\nmid h\).
2. For every choice of \(j,l,\chi_{8689}(U)\) and odd ratio modulo
   **four**, at least one of its two lifts modulo eight works with
   \(269\mid h\). For that lift one has all odd first indices with
   this ratio and \(269\mid h\), all first units \(U_{61}\), all
   second units \(U_{8689}\) of the stated character and **all**
   higher digits. There is also a regular even-index conclusion
   [below](#what-the-ramified-starts-give).
3. If neither unit twist of \(A\) over \(\mathbb F_p\) has a point of
   order four, the entire nonzero diagonal works, as do all pairs of
   regular V disks. If moreover
   \(61\nmid N_{A,+}(p)N_{A,-}(p)\), both complete diagonals work.

Here “works” means simultaneous approximation with **all** of
\(X(\mathbb Q_p)\) and \(X(\mathbb R)\), on infinitely many distinct
common twists of positive rank on both sides. Part 3 requires no test
of membership in the simultaneous theorem's set \(S\).
No assertion is made that the 122 opens are minimal. The graph does
not prove entry in all of them for arbitrary \(p\).

## Keeping the new factor available

Use \(B^\circ,B\) in [the proof of (6)](HECKE_KUMMER_SIMULTANEOUS.md#the-old-targets-accompanying-the-supported-orbit).
An old open meets \(B\) exactly when it admits entry. In one direction
use (6) and an open disk of the orbit. In the other, work inside
the open on nontorsion lifts. Neither curve has nontrivial
rational torsion on any rational quadratic twist. The two orders at
19 are 13 and 27 for \(E\), 17 and 23 for \(A\). At 53 the pairs
are 67 and 41, 43 and 65 by the [order table](HECKE_KUMMER_PERMUTATIONS.md#the-supported-cycles).
At a ramified prime the reduction upstairs is killed by two, and
prime-to-characteristic torsion injects there. The orders exclude
every odd prime including 19 and 53. Rational two-torsion is absent
on both curves. Independent multiples therefore give a product of
small opens about a chart witness and supported restoration applies.

We give the precise permissions used inside \(B\).

* \(T_{\rm m}^{\pm1},G_*\) preserve it. For separate elliptic
  multipliers avoid \(p\), waiting on the origin directions.
  This permits arbitrary prescribed residues at a fixed finite set
  of other primes.
* Write \(N_b(R)=R+a[3R-L]\) on the ratio cubic, \(b=1+3a\).
  Whenever \(a\) is specified modulo integers supported on a fixed
  finite set of primes, we may impose \(a=0\) modulo \(p\) and
  the order of a [good ratio fibre](HECKE_KUMMER_PENCIL.md#a-supply-of-cyclic-fibres)
  through an origin direction. Its prime factors tend uniformly
  to infinity. Thus we can return on that disk. This applies also
  to limits of indices at the old pair, including a prescribed
  integer index on a good old fibre by congruences to increasing
  depth. The special reductions used below and in the old tables
  have bounded orders, with growing precision costing only powers
  of the old characteristics.
* For the gluing map \(R\mapsto R+4a[3R-L_x]\) use the good
  auxiliary fibre in (6). In the old inverse steps the prescribed
  \(1+12a\) is a unit on the active modulus, and the passive
  congruence is a return. At any remaining prime dividing the
  auxiliary order or equal to \(p\) we can take \(a=0\) locally.
  Some disk of \(\Omega_p\) then maps into another.

These are forward operations on closed sets. On the smooth opens
they send neighborhoods to neighborhoods, so one first applies
fixed rational maps to approximants in \(B^\circ\), restores the
supported orbit and takes limits. At boundary inputs use the stated
cubic coordinates or limits from the chart. All precision choices
here use a single integer on both old factors for each operation.
Once old targets lie in \(B\), use (6) and the [real and infinitude argument](HECKE_KUMMER_LOCALIZATION.md#precision-real-points-and-infinitude).

## Supplying the formal digits

On a regular V disk put \(t=w/y=\ell s\), \(k=5/4-3r\) and
\(\gamma^2=k/D\) with the prescribed sign. In projective coordinates
\([X:Y:Z]\) with \(x=X/Z,\ Y/Z=\gamma U/s\), the ratio cubic
modulo \(\ell^2\) is
\[
 D Y^2 Z+\ell aY^3+\ell bYZ^2=X^3+A_1XZ^2+A_0Z^3,\quad
 a=s/\gamma^3,\quad b=H'(-r)/(\ell^2s\gamma),\quad
 (A_1,A_0)=(-139,-634).
\]
This follows from \(v_\ell(H(-r))=4\). Make the linear change
\[
 X'=X,\qquad Z'=Z+\ell aY/D,\qquad
 Y'=Y+\frac{\ell}{2D}\left(bZ+\frac aD(2A_1X+3A_0Z)\right).
\]
Expansion gives exactly \(D(Y')^2 Z'=(X')^3+A_1 X'(Z')^2+A_0(Z')^3\)
modulo \(\ell^2\). It preserves the line class, so \(N_m\)
becomes multiplication by \(m\) in these coordinates. In particular
the transformed abscissa is
\[
              x'=x-\ell xU/k\pmod{\ell^2}.                       \tag{1}
\]
This works over the ring of length two, since both plane cubics
are smooth there and the group operation with the line class
commutes with base change.

Measure the first digit \(d\) of \(P\) by subtracting the abscissa
of the unique prime-to-\(\ell\) torsion lift of \(\bar P\), dividing
by \(\ell\) and reducing. This is a unit multiple of the corresponding
formal digit since \(y\) is a unit. Use \(m=1\bmod 32\cdot269\)
and \(m=1\bmod3\). Then \(N_m\) fixes the reductions including
\(\bar U\). With \(e=-\bar x\bar U/\bar k\) the new digit is
\[
                         m(d+e)-e.                               \tag{2}
\]
Indeed the torsion lift is fixed, the tangent action is \(m\)
and the inverse change subtracts the same \(e\). When \(\bar x\ne0\)
choose \(m\) a unit making (2) nonzero. Even \(d=0\) is allowed.
The two choices are independent by CRT.

The zero abscissa at 8689 has \(h=\pm1076\), so is absent with
\(269\nmid h\) and also in the two applications with \(269\mid h\)
below. At 61 it has \((i,j)=(\pm8,1)\). Here use the
[graph involution](HECKE_KUMMER_FOUR.md#all-units). Put
\(X_1=x-c,\ q=(u+r)/634,\ f=F(c),\ H_0=3c^2-139,\ g=3c\).
The abscissa after translation by the actual starred torsion point
is \(c+H_0/X_1\bmod61^2\), since \(61^2\mid f\).
The graph abscissa differs from this by
\[
 \frac{61}{634X_1}\left(U+\frac K U\right)\bmod61^2,\qquad
 K=634^2(f/61^2)F(x)/X_1^2\bmod61 .
\]
Expand \((q^2+H_0q+f(X_1+g))/(X_1q-f)\) to obtain the formula.
At zero \(K=25\). If \(U^2=-K\) on reduction, first apply the
second scalar 5, which sends \(U\) to \(48U^5\) and avoids the two
bad residues. Thus if the first digit was zero the graph makes it
nonzero. These moves preserve the vertex defined below. At 8689
the output remains regular with nonzero 269-component. Use (2)
there, taking \(m=1\bmod61\).

Once the first digits are nonzero, separate return multiples on
\(E\) fill both first disks. The [starting-disk derivative argument](HECKE_KUMMER_FOUR.md#the-starting-disks)
now applies without an explicit second point. For \(m=2\bmod\ell\)
with the same reduction congruences, the derivatives in \(x\) at
fixed second point are \(m\) and \(U(m-1)F'(x)/(2F(x))\).
Both are units by the finite test. Avoid at most two digits at each
place and use the two independent elliptic multipliers to fill all
four disks. We can do this at 8689 alone whenever the operations
can return at 61. This proves the claimed upgrade from a single
reduction.

## The directed graph

Keep \(269\nmid h\). On regular V pairs use the following vertices
\[
  (i,j,h\bmod16,l,u),\qquad
  u=\begin{cases}0&i\text{ odd},\\ \chi_{61}(U)&i\text{ even},\end{cases}
\]
identifying \((i,h)\) under
\((bi+16e,bh+8e)\bmod(32,16)\) for odd \(b\) and \(e=0,1\).
Here \(16\nmid i\) and \(h\bmod16\) is unrestricted apart from
parity. These identifications are reversible. Use first scalars
and \(T_{\rm m}\), and choose the nonzero component modulo 269 by
CRT. To vary the units use the [odd-index ratios](HECKE_KUMMER_DIAGONAL.md#moving-between-disks)
and [even-index ratios and graph commutator](HECKE_KUMMER_FOUR.md#all-units).
They give exactly the unit freedom needed for this quotient.
Together with the digit argument, one entry at a vertex supplies it
in full.

For each representative and \(b\bmod32\), form
\((bi,bj,bh,bl)\) in the respective groups, discarding nonregular
outputs at 61. Use any lift of \(b\) prime to 269 and the old
characteristics. Add edges keeping the 61 character or multiplying
it by
\[
                   \chi_{61}(y(b\bar P)/y(\bar P)).
\]
For \(u=0\) use both input characters. These are first multiplication
and \(N_b\), respectively, with \(b=1\bmod3\) for the latter.
The [disk bijections](HECKE_KUMMER_DIAGONAL.md#moving-between-disks)
only require regular endpoints and unit derivative, so the even
edges are allowed. The graph involution is already internal to a
vertex by its negative starred translation and the square character
of \(K\). Odd second multipliers preserve the binary class and change
the two orientations together according to their residue modulo four
by the [smooth subgroup test](HECKE_KUMMER_FOUR.md#all-units).

There are 128 vertices, of which 16 odd and 98 even have no incoming
edge from another vertex. They reach the entire graph. For example
the vertex represented by \((2,0,2,0,+1)\) follows by doubling
\((1,0,1,0,0)\), whereas \((2,1,2,1,+1)\) requires a source.
Even edges kill both short bits and strictly increase the two-part
of \(\gcd(i,32)\). The sixteen odd sources alone reach 24 vertices.

On the odd diagonal there is a stronger negative test. In the regular
graph a path ending on it has to stay there, since even multipliers
give even long indices. Every odd multiplier scales
both indices together and matched translation adds \(16,8\) on
the two-primary parts. Thus \(h/i\bmod8\) cannot change. Allowing
multipliers divisible by 269 can erase the 269-component, and no
regular edge can create it. Even adding gluing steps between regular
V endpoints cannot create it. Indeed the preserved gluing parameter
reduces to \(H_0(X_1^2+gX_1+H_0)/X_1\) by the
[gluing calculation](HECKE_KUMMER_FOUR.md#ramification-against-v).
The two possible output abscissae are \(X_1,H_0/X_1\), so the first
point changes only by a sign and possibly the star. This last test
allows independent signs and hence preserves the ratio only up to
sign. None of these tests is an obstruction to rational points.

## Two additional families of opens

For the remaining eight opens always take regular V at 8689,
\(269\nmid h\), with \(h\) even. Record
\[
                 (g_2,l)=(\gcd(h,16),l).
\]
There are eight types. Within a type odd first multipliers give
every \(h\) with nonzero 269-component. The ratio adjustments
\(b=1\bmod32\) and first inverse multipliers give every second
unit there. We describe why these and the digit argument can
retain the required condition at 61.

* **Four finite starts.** Use \((2,0),(2,1),(4,1),(8,1)\).
  At 61 take a fixed ramified twist with representatives the first root above
  13 and the simple second root above 11. No digit conditions.
  Odd scalar limits approaching these representatives can return
  at 8689. Both parameters are nonzero on the chart and generate
  open subgroups, so one can approach with any prescribed unit
  ratio \(t\), as in [supplying the inputs](HECKE_KUMMER_ZERO.md#supplying-the-inputs).
  Use \(t=5\bmod61\). At the resulting root pair the ratio cubic
  has good reduction of order 59. In the 8689 digit and unit
  arguments take the ratio indices zero modulo \(59\cdot61^a\)
  and the elliptic scalars tending to one at 61. The restrictions
  are coprime to \(4304\cdot8689\) apart from the compatible
  parity condition on scalars. At the root itself one may evaluate
  the odd scalars on the translated formal groups, with the ratio
  scaled by the quotient of their linear terms. This supplies
  every 8689 disk above the type against the root input at every
  lift of \(t\). Apply the [order-59 row](HECKE_KUMMER_ZERO.md#opening-the-pencil),
  returning at 8689 by multiples of \(4304\cdot8689^a\).
  The tangent and its two unit derivatives give the entire row.
  At 61 matched translation preserves that full row since it
  preserves the parameter and acts on good cubics. At 8689 it
  adds 8 modulo 16, supplying \((16,1)\) from \((8,1)\).
  For the three other types \((4,0),(8,0),(16,0)\) start
  from the full regular disks with \(i=8,j=0\) and an even
  half of \(h\) at 8689. Doubling the first point supplies the
  full 61 star disk on V and the desired 8689 disk. Indeed two
  is a unit on the formal groups and the halved long index still
  has nonzero 269-component. Now use the [order-59 exit from the star](HECKE_KUMMER_FOUR.md#leaving-v-at-one-place)
  with every input unit available.
* **Four origin starts.** Take the same four types.
  At 61 take V with first point reducing to \(O\)
  and first formal parameter of valuation one, with arbitrary
  second unit. Doubling the first point successively from \((2,0)\)
  gives the other three types with \(l=0\), since two is a unit on
  the formal group at 61. To get \((16,1)\) from \((8,1)\) use an
  odd power of matched translation returning at 61. In the scaled
  flex model its divisor class reduces to zero. Indeed the three
  matches lie on the line \(X_1=0\) on reduction, two distinct
  finite points from the close roots and the infinity flex from
  the simple root. Thus powers of 61 give the required returns. For each type the 8689 operations return at
  61 since \(3R-L\) there is formal in the
  [scaled flex model](HECKE_KUMMER_FOUR.md#the-origin-at-61).
  For each type separately, with all its 8689 disks available,
  apply \(G_*\). It bijects the type onto another (possibly the same)
  type at 8689 and gives a minimal starred finite–\(O\)
  at 61 by [the valuation calculation](HECKE_KUMMER_FOUR.md#ramification-against-v).
  Odd scalar multiples returning at 8689 now fill the two ramified
  translates for that twist. On going back by \(G_*\), this
  supplies all first parameters of valuation one against every
  unit of one character. Indeed for \(v(X_1)=-2,\ v(q)=1\)
  the graph gives \(X_1'\sim f/q\) and
  \(F(c+X_1')\sim H_0 f/q\), so precisely the character of \(U\)
  selects the ramified class. The flex model changes the unit
  by any inverse cube while retaining valuation one, by taking
  \(1+3a\) any unit modulo 61 and returning at 8689. A nonsquare
  cube exchanges the two characters. The full disk assertion
  there applies to every leading first parameter, and first
  multipliers fill the rest of the origin disk by closure.

This proves sufficiency as follows. The sixteen odd sources give
the nonzero diagonal by the graph and final multiplication by 269
on the first side. The [zero regions](HECKE_KUMMER_ZERO.md#coordinating-the-two-places)
start from any nonzero witness by taking multiples into both
formal groups and approaching the origins. The 112 regular even
vertices, the origin starts and the order-59 row now give all the
inputs of [the rest of the exceptional-place proof](HECKE_KUMMER_FOUR.md#leaving-v-at-one-place).
Specifically, with 61 regular, multiplication by 269 supplies
the 8689 root preimages for the exit of order 8539. With 8689
regular and nonzero on the 269-part use the order-59 row above,
then the two rows of order 77. These give the finite roots and
the input disks for full unit coverage. The remaining origin
and ramified cases use the graph and the gluing returns there.
For two ramified places use [the opposite returns](HECKE_KUMMER_TRACE.md#one-integer-at-both-places),
and [ordinary elliptic doubling for the same types](HECKE_KUMMER_UNIFORM.md#what-changes-at-the-two-old-places).
All these operations have the permissions above, including the
varying congruences in the gluing inverse. Thus \(B=Y\).
Conversely all 122 conditions describe nonempty relatively open
subsets of \(Y\), so the full conclusion gives entry in each.
This proves part 1.

## What the ramified starts give

Fix the additional prime and prescribe a ramified twist with both
binary classes zero there. This can be done at any fixed finite
list of extra good primes in the following arithmetic argument.
Take the old twists nonsquare units and choose the character at
431 to give odd–odd parity. Use the [localized distribution](HECKE_KUMMER_LOCALIZATION.md#the-distribution-with-localization-retained),
including the extra primes in the relaxed set. Extend any old
singular Lagrangian used below by a singular complement to the
common local Kummer plane at each extra prime. Such complements
exist by a hyperbolic basis, also in dimension zero. Thus both
intersections are unchanged, with zero new coordinates. For
each fixed list the masses remain positive by (3) there. No
uniform lower bound for these masses is required.

In particular the [marked generator theorem modulo four](HECKE_KUMMER_FOUR.md#reading-the-next-bit-with-the-other-curve)
holds with these extra zeros. Extend its \(x_0,y_1,y_2\) by zero.
Its strict dimension and both intersections are unchanged and
the extra local tests contribute zero. In its signed count use
the enlarged full basis. There are only boundedly many additional
conditions for the fixed list, leaving the same linearly many
disjoint nonzero polar blocks and the same translation test on
the three-dimensional second space. This gives either short bit,
both even long indices prescribed modulo four, and either second
binary choice on V at each old prime.

### An extra bit on the odd diagonal

For odd long indices one can prescribe \(h/i\bmod4\) as well.
Fix the two short bits and both second binary classes on V.
Write \(x_0\in U_E,y_0\in W_A\) for the corresponding binary
localizations in the notation of the localized distribution,
and \(I=U_E\cap W_A\). They pair to zero in total since each
old pairing is one. On the old space their images in
\(U_E/I,W_A/I\) are nonzero and annihilate one another. Choose a
singular Lagrangian meeting the two planes in precisely these two
lines. Indeed in \(U_E+W_A\) complete \(x_0,y_0\) to two
hyperbolic pairs with duals in \(W_A,U_E\) respectively, adjusting
one dual by \(x_0\) or \(y_0\) to make the duals orthogonal.
Adjoin a singular complement of \(I\) in the orthogonal complement
of the two pairs. Extend at the extra places as above.
Take strict dimension zero. Both Selmer spaces are lines and
have rational generators by the [radical argument](HECKE_KUMMER_LOCALIZATION.md#from-radicals-to-points).

Let \(\phi:E[4]\simeq A[4]\) lift the binary marking by the
[four-congruence](HECKE_KUMMER_BRAUER_DEPTH.md#the-conductors-431-and-228442499).
For the rational generators \(P,Q\) on their common twist put
\[
 c_v=4\operatorname{inv}_v(\phi_*\delta_4 P\cup_{e_4}\delta_4 Q)
        \quad\text{in }\mathbb Z/4
\]
where \(n/4\) is read as \(n\bmod4\). This is a calculation on
the twist. It does not assert descent of an order-four class to
the surface. Reduction modulo two gives the binary pairing, and
changing either lift by twice a point adds twice its binary pairing
with the other input, by compatibility of Weil pairings.

Away from the old pair \(c_v\) is even and \(c_v/2\) is a bilinear
function of the binary localizations by the [vanishing for all local pairs](HECKE_KUMMER_BRAUER_DEPTH.md#the-brauermanin-set).
We claim the sum \(D_*\) of these bits is uniform in the limit
in the family just selected. Here are details since neither of
the two global classes need belong to the other Selmer group.

Use the [signed count for (5)](HECKE_KUMMER_LOCALIZATION.md#the-difference-on-the-intersection)
with the lifts \(x,y\) of \(x_0,y_0\). At a moving ramified prime the
binary labels are represented by invariant two-torsion points
\(n_x,n_y\) by inertia and the odd formal kernel. Subtract the
\(A\) four-Kummer lift of \(n_x\) from the transported first lift.
The subtracted term pairs to zero. Indeed its inclusion into
\(H^1(A[16])\) vanishes since \(4n_x=0\), and the other argument
lifts to level sixteen, as in the [residue calculation](HECKE_KUMMER_BRAUER_DEPTH.md#a-residue-is-the-defect-of-a-lift).
The difference is the inclusion of the unramified binary class
with Frobenius value \(Z(\sigma)n_x\), by the same fourth-root
calculation as in (5). Testing against the second binary class
gives \(e(Z(\sigma)n_x,n_y)\). Indeed the binary coboundary of a
half of \(n_y\) on the twist differs from the original unramified
one by the ramified twist character times \(n_y\). Cup with the
unramified class therefore evaluates its Frobenius value against
\(n_y\), also for nonidentity Frobenius. Unramified pairs elsewhere outside
the fixed set give zero. This also defines the sum on partial
frames before requiring strict dimension zero.

Use the entire prescribed localization basis starting with
\(x_0,y_0\), followed by any fixed number of zeros in moment (4).
The fixed terms have bounded polar rank. At linearly many positions
given by the Frobenius cube at 19, \(Z(\sigma)=1\) and the two free
blocks give \(e(n_x,n_y)\). These disjoint blocks give unbounded
polar rank even after the fixed-codimension slice. The subset
estimate in (4) and the quadratic sum bound give signed mean zero
in the limit. The signed inversion following (5) with \(t=0\)
applies unchanged. In fact the sign depends only on the first two
lifts, and the absolute masses are bounded by the unsigned masses
in (3) of one strict parity. This proves the claim at strict dimension
zero.

At an old prime take the oriented second lift. Two such lifts in
one binary class differ by \(2R\) with \(R\) off V. Indeed their
difference has smooth reduction. For distinct unit residues the
slope reduces to \(\gamma(U_1+U_2)/(U_1-U_2)\ne\pm\gamma\),
and for equal residues use the formal coset. But the
[double of a V point](HECKE_KUMMER_LOCALIZATION.md#the-disks-reached-at-the-switching-prime)
reduces to the node. Thus changing this second lift has no effect
on \(c_\ell\) by the local binary formula (1) there. At fixed short
bit increasing the odd index by two adds exactly two to \(c_\ell\),
since the first long generator pairs to one with the prescribed
second class. Consequently the two old terms sum to a fixed constant
plus \(i+h-2\bmod4\). Global reciprocity makes this sum equal to
\(-2D_*\). For odd indices \(i+h=0\bmod4\) precisely when
\(h/i=3\bmod4\). Both ratios therefore occur. Simultaneous local
negation does not affect the calculation.

### Passing to disks

At the extra prime the two rational points reduce upstairs to the
origins since they are doubles on a ramified twist. Make their
depths equal by the [ramified entry argument](HECKE_KUMMER_SIMULTANEOUS.md#binary-initialization),
choosing multipliers with the required \(p\)-valuations and
returning to the prescribed old precision. We can now multiply the
first point by 269 in \(B\). This imposes \(269\mid h\) while
preserving both short bits and the relative ratio for odd indices.
The digit argument applies.

For odd indices use \(T_{\rm m}\) and odd first scalars to reach
all pairs with the attained ratio modulo eight and zero 269-part.
Translation preserves the second character since \(-F'(\alpha_*)\)
is a square on reduction. At fixed reductions use \(N_b\) and the
inverse first scalar on reduction, varying \(b\) through all odd
residues modulo 32. The two ordinate ratios generate
\[
              \mathbb F_{61}^{\times}\times
                        (\mathbb F_{8689}^{\times})^2 .
\]
This is the index-two check below. It proves part 2. In particular
at least half the relative ratios occur on this slice for each
choice of the two short bits and second character at 8689.

For example, on the even diagonal take both indices \(2\bmod4\)
in the marked theorem. For every choice of short bits and the two
unit characters there is an attained pair with these indices and
\(269\mid h\). At those first reductions one obtains all digits
and at least one coset of a unit subgroup of index at most 24 by
the same two-multiplier construction. The precise indices in this
test are 8 and 24. Neither calculation gives a nonzero 269-component.

## A sufficient test at the new prime

Assume both groups of \(A\) at \(p\) have two-primary exponent
dividing two. We will force entry from fixed rational witnesses.

### Mixed lines with a fixed return

On the [gluing family](HECKE_KUMMER_DENSITY.md#opening-the-mixed-lines)
write \(D_a^x R=R+4a[3R-L_x]\). For any fixed \(M>0\), on
each rational mixed line \(E_{i0}\) some \(a\in\{M,2M,\ldots,7M\}\)
takes \(p-O_M(1)\) directions into the main set for all large \(p\).
The resulting points on that line's image are distinct. Hence some
direction enters \(\Omega_p\).

Indeed the section \(R_i=(b_i,1/b_i)\) has
\(4[3R_i-L_x]\) of infinite order generically. Use a root at 61
with \(b_i\equiv23\), and specialize at \(s=1,3\), giving
\(k=53,50\bmod61\) respectively. Both fibres are smooth in
characteristic zero by the [discriminant](HECKE_KUMMER_TRACE.md#return-at-the-other-prime).
The [nodal group calculation](HECKE_KUMMER_TRACE.md#moving-the-originclose-demand)
applies to both. The discriminant
\((31\cdot39-k)^2-4\cdot39^3\) has signs \(-,+\) respectively.
The section is smooth on reduction since \(J(b_i)=0\bmod61\)
and \(39J(b_i)-k b_i\ne0\bmod61\). The first group has order
62, and the indicated fourth multiple moves 23 to 29, so has
order 31. The second group has order 60. If the generic order
were finite, it would be unchanged at either characteristic-zero
specialization by finite étaleness of torsion over the smooth base.
It would be divisible by 31 at the first specialization, impossible
at the second since the smooth reduction kernel is pro-61.
Conjugacy treats the other roots.

The seven images are therefore distinct generically. At most six
can be mixed and no fixed branches meet the chosen open of the
base. After excluding finitely many primes and a bounded number
of parameters, a chosen main image stays main. This is just
spreading out finitely many inequalities over the splitting field.
The base coordinate \(s\) on the line has degree one and is
preserved, so the images are distinct as \(s\) varies. Only
\(p^{o(1)}\) main points miss the supported orbit by the
[unit-orbit theorem](HECKE_KUMMER_SIMULTANEOUS.md#which-main-orbits-can-be-missed).

### From ordinary points to the branches

For each of the 114 source vertices choose a rational chart point by
[approximation at the exceptional pair](HECKE_KUMMER_FOUR.md).
Under the extra hypothesis \(61\nmid N_{A,+}(p)N_{A,-}(p)\)
also take witnesses for the eight additional starts. In the
finite starts at 61 choose the two translated formal parameters
small, with \(t\equiv5\), and on a smooth gluing fibre. This is
possible since the pair of roots is unmatched, so \(X_1 q-f\)
is nonzero there and \(k\) is arbitrarily small and nonzero.
Fix sufficiently small compact open neighborhoods there.
All these choices precede \(p\). Outside a finite set the witnesses
reduce to ordinary points at \(p\).

Multiply the second factor by an integer \(b=1\bmod4\) divisible
by the odd parts of both group orders of \(A\) at \(p\).
At regular V places this preserves orientation and character,
with the first point unchanged. In the eight additional cases
also take \(b=1\bmod61^m\) for a sufficiently large fixed \(m\).
On the ramified translates at 61 this gives arbitrary prescribed
closeness to the identity by the [ramified group description](HECKE_KUMMER_LOCALIZATION.md#starting-near-torsion).
In the origin starts the second point remains on V. At \(p\) the
second reduction is now a branch value. Use the
[branch actions](HECKE_KUMMER_DENSITY.md#the-regions-on-a-split-or-nonsplit-reduction)
as follows.

* If it is finite, the first abscissa is finite. Translate by a
  power of \(T_{\rm m}\) to the axis above two finite roots.
  There is a rational first root by matching. The exponent can
  be divisible by a fixed old return modulus since it only needs
  one residue modulo \(p\). Equalize depths at this centre.
  Every resulting non-axis direction is in \(\Omega_p\).
* If it is the origin, apply \(G_*\), which exchanges origin
  branches. The first point now reduces to the origin. Multiply
  the second by another integer with the same requirements as
  \(b\). On a unit twist this gives a two-torsion reduction, and
  on a ramified twist inertia already implies this. We have two
  origins or a mixed centre \(E_{0i}\). Equalize depths, then
  apply \(G_*\) again. For two origins this suffices by stability
  of \(\Omega_p\). Otherwise we can set **any** direction on
  \(E_{i0}\) since \(G_*\) exchanges the two lines and their
  non-axis parts. Use the preceding mixed-line argument with
  the old return modulus.

All points can stay in the rational chart over \(\mathbb Q\).
Before any fixed step one can perturb inside the prescribed opens
by return multiples avoiding proper closed subsets, by the
nontorsion argument above. At a centre use nonzero translated
odd parameters on both factors over the common twist field.
The positive valuations are integral on a unit twist and half
odd integral on a ramified twist. Multiply the shallower side
by an integer of valuation the difference, prescribing the unit
part modulo \(p\) as well. The leading parameters scale by that
integer by the formal logarithm, so we can prescribe the direction
even at equal depths. These scalars can simultaneously return to
any old precision by CRT on the fixed finite old group exponents
and powers of the old characteristics.

### Uniformity of the old returns

At regular places the two graph operations with the intervening
second multiplier restore the first reductions, by the regular
formula above. At 61 in the finite starts the first graph takes
the limiting pair of roots to the interchanged pair. Indeed on
\(X_1=b_i\) it gives \(X_1'=q/b_i-b_i-g,\ q'=f/b_i\), and at
\(q=f/b_j,\ j\ne i\), the first value is \(b_j\) by the root
product. Thus after shrinking, its images on local lifts are
close to two-torsion. On such translates of the formal groups
the second multiplier can return as closely as required by
\(1\bmod 4\cdot61^m\). In the origin starts the first graph
gives ramified starred finite–\(O\) throughout the compact
input set. The same congruence returns there uniformly.
Consequently the second graph restores the required 61 open
in both cases. This uses continuity on compact sets and allows
us to fix \(m\) independently of \(p\).

For the translation return the ratio cubics are smooth on all
these compact inputs by the regular model, the order-59 model
or the scaled flex model. For the mixed return the gluing
cubics are smooth on the finite starts by construction. At the
origin starts \(v_{61}(k)=-2\), giving smoothness by the
discriminant. At regular places use the
[gluing discriminant on V](HECKE_KUMMER_FOUR.md#ramification-against-v).
The nonzero 269-component ensures smoothness at 8689. At 61
displace the possible exceptional residues \((41,\pm8),(0,\pm5)\)
by first applying the second multiplier 17 if necessary. This
retains the vertex and permutes the directions on the mixed
line at \(p\), so account for it when choosing the direction.
The choice depends only on old reductions, fixed before the
depth adjustment.

On a compact set of smooth local fibres one fixed modulus
suffices for each required precision. Locally take a multiple
killing the translating section modulo a sufficiently small
formal subgroup, then shrink by continuity. All multiples
return since this is a subgroup, and a finite cover gives a
common multiple. This applies to both translations and to
\(4[3R-L_x]\) with the input point as parameter. Take the least
common multiple over the finitely many old requirements. Thus
the mixed-line argument uses a fixed \(M\), even though the
initial second scalars depended on \(p\). This proves part 3
by the graph and multiplication by 269.

## Finite replay and remaining question

Run from the repository root with assertions enabled.

~~~sh
python3 -B research/arithmetic/hecke-slice-profiles/replay/check_kummer_initialization_431.py
~~~

The [checker](hecke-slice-profiles/replay/check_kummer_initialization_431.py)
imports the [exact group tables](hecke-slice-profiles/replay/check_kummer_diagonal_431.py).
It enumerates the quotient and directed edges, tests the three
doubling types and checks the derivative and exceptional residues.
For the zero 269-component it normalizes the first long index to
1 or 2 and runs through every possible second index after this
normalization. In the two cyclic unit groups the gcd of the minors
of the log columns, including both period columns, gives the index.
It also checks the two nodal discriminant signs. The internal run
with Python 3.12.3 gave the counts and indices above. Withholding
even edges, restricting the supplied halves to multiples of four,
changing \(K=25\) to 24 or requiring index one on the odd slice
each failed its assertion in separate tests.

The calculations do not certify the local maps, signed Selmer
count or simultaneous approximation argument. These need independent
review, including the use of (6) on boundary limits. See the
[comparison with the approximation conjecture](HECKE_KUMMER_DIAGONAL.md#comparison-and-remaining-question)
and the [simultaneous theorem](HECKE_KUMMER_SIMULTANEOUS.md#remaining-obligations)
for the scope of the earlier results.

For an arbitrary large \(p\) we still lack entry with nonzero
269-component in the sixteen odd sources, including control of
the lift from four to eight. The 98 even sources and the eight
special starts also need entry. An odd scalar on the second
curve cannot in general force a branch when a reduction has
order divisible by four. An even scalar loses the valuation-one
condition on V. These are restrictions of the present constructions.
The full one-prime assertion and the unrestricted simultaneous
problem remain open here.
