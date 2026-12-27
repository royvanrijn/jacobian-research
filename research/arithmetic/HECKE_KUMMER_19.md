# Adding 19 to the nonzero Brauer diagonal at 431

**Theorem (Simultaneous approximation with the full factor at 19).**
Let \(X=\operatorname{Kum}(E\times A)\) for the curves of conductors
\(431,228442499\) and use the [normalized invariant](HECKE_KUMMER_BRAUER_DEPTH.md#the-brauermanin-set).
Every nonempty product of relatively open sets in
\[
 X_{61}^{1/2}\times X_{8689}^{1/2}\times X(\mathbb Q_{19})
                 \times X(\mathbb R)
\]
contains rational chart points on infinitely many distinct common
quadratic twists, with positive rank on each factor.

More precisely, there are 440 reductions at 19. Above 400 of them
we prove transitivity at every finite depth by paths of disk
bijections. The other 40 require separate treatment at the boundary.

The new step is local. The exceptional line above the two origins
supplies a point at infinity on a plane cubic. Taking the tangent
once and twice gives generating pairs on **different** unit twists.
Independent multiplication fills both disks. A return to infinity
then fills an entire disk of the resolution, including points of
both ramified classes. The argument starts with the
[two-place density theorem](HECKE_KUMMER_DIAGONAL.md), so it needs
no additional Selmer distribution hypothesis.

## Operations and separation of places

Use the [models and pencil](HECKE_KUMMER_DIAGONAL.md#two-global-witnesses)
\[
 \begin{aligned}
 F(x)&=x^3-139x-634,\\
 H(u)&=u^3+\tfrac54u^2-\tfrac{14279023}2u-\tfrac{1122817707359}4,\\
 d y^2&=F(x),\qquad d w^2=H(u),\qquad z=dyw,\qquad t=z/F(x)=w/y.
 \end{aligned}
\]
On \(z\ne0\) the lift is unique up to simultaneous sign for a fixed
representative \(d\) of the common squareclass. Use independent
nonzero integer multipliers on the two elliptic curves and, on the
smooth projective cubic \(C_t:H(u)=t^2F(x)\), use
\[
 D_j(R)=R+j B_R,\qquad B_R=[3R-L],\qquad L=\text{a line section}.
\]
Thus \(D_j=N_{1+3j}\) in the diagonal proof. The degree-one class
specifies a unique point, compatibly in the smooth family. The third
point on the tangent at \(R\) is \(D_{-1}(R)\). For \(R_i=R+iB_R\)
one has \(B_{R_i}=(1+3i)B_R\), so a second tangent gives \(R_1\).
All maps are rational over \(\mathbb Q\).

Fix a pair of chart points in the two invariant-\(1/2\) loci at 61 and 8689. By the
[local coordinates](HECKE_KUMMER_DIAGONAL.md#coordinates-on-the-whole-nonzero-locus)
and [rescaled good cubics](HECKE_KUMMER_DIAGONAL.md#the-cubic-and-infinitely-many-twists),
at either old prime \(q\) the following multipliers put the respective
points into pro-\(q\) formal subgroups.

| Point | Common multiplier at the two old primes |
|---|---:|
| first factor | \(L_E=\operatorname{lcm}(32,4304)=8608\) |
| second factor | \(L_A=4\operatorname{lcm}(60,8688)=173760\) |
| \(B_R\) on the cubic Jacobian | \(L_E\) |

Indeed the first and third reductions use the same elliptic group.
On the second side four times the point has smooth reduction in the
split torus, by the [doubling calculation](HECKE_KUMMER_LOCALIZATION.md#the-disks-reached-at-the-switching-prime)
at \(v_q(u+r)=1\). Thus the factor \(q-1\) suffices after doubling twice.

Put \(p=19,\ M=61\cdot8689\). The orders computed below give
\[
 \gcd(L_E M,13\cdot27\cdot21\cdot p)=
 \gcd(L_A M,17\cdot23\cdot p)=1.                              \tag{1}
\]
To perform an operation at 19 while fixing the old points in the limit,
choose each multiplier congruent to \(1\bmod L_E M^a\) or
\(1\bmod L_A M^a\), respectively, and \(j\equiv0\bmod L_E M^a\)
for a cubic operation. At 19 simultaneously prescribe the desired
integer modulo \(13\cdot27\cdot p^a,\ 17\cdot23\cdot p^a\) or
\(21\cdot p^a\), respectively. Let \(a\) grow. We use only cubics
of good reduction with 21 points at 19. On unit twists the first
two moduli include both reduction orders. On ramified twists the
groups are pro-19 as shown below. This proves convergence by (1)
and the formal group filtrations. Keeping the two factor moduli
separate matters since \(3\mid L_A\) and \(3\mid27\).

More precisely, take the closure of rational chart points at the
three finite places. In its fibre over the fixed old pair we may
apply these local operations wherever they are continuous in the
coordinates used below. For each fixed integer choice, first apply
the rational maps to approximating chart points, then pass to the
limit in the integers. At the old places the outputs eventually stay
in the chart. Thus rational outputs are defined there and belong to
the chart globally. At 19 the local maps may pass through the
exceptional line. We verify their extension there, and never apply
a map at an unresolved base point.

## Reductions and transitivity

Take the good integral model at 19 given by blowing up the two-torsion
of the product and dividing by simultaneous negation. Both cubics
are irreducible modulo 19. In particular Frobenius acts by a
three-cycle on each nonzero two-torsion set. Only \((O,O)\) gives a
rational exceptional line. Off the exceptional curves a rational
reduction lifts to a pair fixed by Frobenius up to common sign.
These are exactly the two unit twists modulo simultaneous sign,
with \((O,O)\) omitted on both. The table gives cyclic groups and
generators in the displayed twist equations.

| \(d\) | \(n=\# E^d(\mathbb F_{19})\) | \(r'=\# A^d(\mathbb F_{19})\) | \(P\) | \(Q\) |
|---:|---:|---:|---|---|
| 1 | 13 | 17 | \((17,4)\) | \((7,4)\) |
| 2 | 27 | 23 | \((2,2)\) | \((12,2)\) |

There are \(96+286=382\) points with neither coordinate the origin,
\(38\) with exactly one origin, and \(20\) exceptional directions.
Call the first 382 together with the 18 non-axis directions \(S\).
We prove transitivity on \(S\) by maps carrying whole disks
bijectively to disks. All 440 reductions are reachable from \(S\).
We treat passage back from the boundary using lifts.

### The non-axis directions

Write \(Y=\sqrt d\,y,\ W=\sqrt d\,w\) on the original curves, and
\(h=-x/Y,\ k=-u/W\) at the origins. These are odd parameters.
The resolved quotient has coordinates \(b=h^2,\ s=k/h\) on one
blow-up chart, with the other chart obtained by exchange. For unit
\(s\), on the exceptional line
\[
             u/x=s^{-2},\qquad t=s^{-3}.
\]
Indeed \(x=h^{-2}+O(1),\ u=k^{-2}+O(1)\), and \(t=(u/x)/s\).
These formulas also identify the full disk with the disk of the
cubic family at \([1:s^{-2}:0]\) over \(t=s^{-3}\) whenever the
reduced cubic is smooth. In that family \(1/x,t\) are coordinates
since the derivative in \(u/x\) is \(3s^{-4}\) at infinity.
Here \(1/x=b+O(b^2)\) and \(\partial t/\partial s=-3s^{-4}\)
on \(b=0\). All expansions are integral by the monic equations and
odd parameters. The unit Jacobian gives the identification by Hensel.
In particular the cubic maps used there are regular on the disks.

Factor multiplication by units modulo 19 acts on directions by
the quotient of the second multiplier by the first. It is transitive
on the 18 directions. Take \(s=7\), giving
\[
                   t=1,\qquad I=[1:7:0].
\]
In the depressed coordinate \(V=u+5/12\), the equations modulo 19
are \(F=x^3+13x+12,\ H=V^3+2V+10\).
Both \(C_1,C_5\) are smooth with 21 points each. In fact simultaneous
critical points would have \(x^2=2,\ V^2=12\), both nonsquares.
Taking traces to the prime field would force \(10=12t^2\), impossible
at either parameter. Infinity is smooth by the unit derivative.
The affine and infinite counts are \((18,3)\) and \((21,0)\).

The tangent to \(C_1\) at \(I\) is \(V=7x\), giving \(x=2,u=12\).
A second tangent, of slope 6, gives \(x=17,u=7\). These are precisely
the two rows of generators above since \(t=1\). Conversely \(D_{10}\)
takes \(I_{-1}\) to \(I\) and \(D_5\) takes \(I_1\) to \(I\) on
reduction. The resulting indices are \(-1-2\cdot10=-21\) and
\(1+4\cdot5=21\). The order of \(B_I\) divides 21 by the point count.

### The affine reductions

From the two generating pairs independent multiplication reaches all
382 pairs. Choose multipliers prime to 19 even when prescribing
nonunits modulo 27. In the reverse direction each pair of generators
can be moved to its row. The only other first orders are 9 and 3
on \(d=2\). Move the first point to the sixth or eighteenth multiple
of \((2,2)\), respectively, and set the second as indicated.

| First order | \(P\) | \(Q\) | \(t\) | \((x,u)\) after \(D_{-1}\) |
|---:|---|---|---:|---|
| 9 | \((0,5)\) | \((14,6)\) | 5 | \((11,1)\) |
| 3 | \((6,1)\) | \((3,5)\) | 5 | \((7,7)\) |

Both outputs have square \(F(x)\), so are generating pairs on \(d=1\).
This gives directed paths both ways throughout \(S\).
All factor moves here are étale on the disks by the formal law
and the free sign action, or by the two unit linear coefficients
at an exceptional direction. On each smooth cubic \(D_j\) is
translation composed with multiplication by \(1+3j\) in a choice
of origin, with \(t\) unchanged. The four indices \(-1,1,5,10\)
all give units modulo 19. Thus each step bijects disks by Hensel,
also for a varying lift of \(t\).

From a generating pair one may kill just one reduction and prescribe
the other nonzero point, reaching the 38 remaining ordinary disks.
The two axis directions are reached from \(I\) by multiplying one
factor by 19. This last assertion concerns reductions only.

## Two directions modulo 361

For the digit calculation start at the actual point over \(t=1\) at infinity with \(V/x\)
the cube root of unity congruent to 7, equal to 292 modulo 361.
Use \(D_{-1}\) and \(D_1\) as local maps in the closure. The following
table uses \(y=w\) and gives the abscissae of the last nonzero
multiples in each reduction cycle, all lifted modulo 361.

| \(d\) | \((x,u,y)\) | \(x([n-1]P)\) | \(u([r'-1]Q)\) | two displacements divided by 19, modulo 19 |
|---:|---|---:|---:|---|
| 1 | \((74,7,194)\) | 264 | 197 | \((10,0),(0,10)\) |
| 2 | \((192,259,211)\) | 40 | 31 | \((11,0),(0,7)\) |

Indeed \(x,u\) are local parameters after fixing the signs, since
both ordinates are units. Multiply just the first point by \(1-n\)
or just the second by \(1-r'\). Negation leaves the abscissa
unchanged. The determinants are 5 and 1 in \(\mathbb F_{19}\).
For example \((40-192)/19=-8\equiv11\).
The global multipliers can have these effects modulo 361 and
be odd at the old primes by (1).

Consequently \([n]P,[r']Q\) belong to the first formal groups and
are nonzero modulo the second. Translation identifies the first
digit at a point with the digit at the origin since the group is
smooth. A parameter of valuation one generates the first formal
group topologically. In fact multiplication by 19 raises each
positive integral valuation by exactly one, by the linear term
and the divisibility of the quadratic coefficient by 19. Thus
successive powers generate every next quotient. Multipliers in
\(1+n\mathbb Z\) and \(1+r'\mathbb Z\) therefore fill the product
disk in the closure, independently. This is a calculation at the
specified lifts. We do not assume that the same displacements
work uniformly at every lift.

In particular the return \(D_5\) from the first row gives the entire
disk above \(I\) by the disk bijection. This passage is important.
Approaching the exceptional line using only unit twists would give
even valuations of \(b=h^2\) in its punctured disk.

### Starting at every lift

**Proposition (Transitivity above the 400 reductions).**
For every \(a\ge1\), any lift modulo \(19^a\) above \(S\) can be
sent to any other by a path of rational operations inducing disk
bijections at 19. One can simultaneously return an arbitrary fixed
chart pair at 61 and 8689 of invariant \(1/2\) to any prescribed precision.

Call a lift in the \(d=1\) generator disk primitive if both
\([13]P,[17]Q\) are nonzero in their first formal quotients.
First work locally. For the primitivity test take lifts through
at least depth two. From *any* lift in the disk over \(I\) we
can reach a primitive lift in that generator disk. Keep \(b\)
fixed and multiply the second factor by \(1+19c\). Modulo 361
this changes \(s\) by \(19c\bar s\), where \(\bar s=7\).
Indeed the multiplication series divided by its argument has
constant \(1+19c\) and its quadratic coefficient is zero modulo
19. This follows by adding the identity series to the formal
multiple by \(19c\), which starts in degree at least 19 on
reduction by vanishing of the differential.

Follow this by \(D_1\). Along \(b=0\) the branch \(V/x\equiv7\)
at infinity satisfies \((V/x)^3=t^2\). At \(t=1+19\) its value
modulo 361 is 140. The second tangent now gives
\((x,u)=(226,330)\) in place of \((74,7)\). Thus the derivative
along \(t\) is \((8,17)\bmod19\). Since \(dt/ds\) is a unit
on the line, both output abscissae run bijectively through their
next digits as \(c\bmod19\) varies. This holds for every fixed
lift of \(b\equiv0\), by the integral Taylor expansion on the disk.
Each primitivity condition excludes exactly one digit, since
multiplication by the respective order is étale. At least 17 choices
remain.

Two primitive lifts in this generator disk are connected to any
finite precision by factor multipliers in \(1+13\mathbb Z\) and
\(1+17\mathbb Z\), as above. These can be taken prime to 19.
Indeed after multiplying by the reduction order, matching the
nonzero first formal digits forces a nonzero multiplier modulo 19.

The path from the disk over \(I\) to a primitive lift can also
be reversed to any finite precision. For \(D_1\) choose \(j\)
with \(1+4j\equiv0\bmod 21\cdot19^a\). Then \(D_j D_1(R)\)
has index \(1+4j\) relative to \(R\), hence agrees with \(R\)
to the required precision. Here \(1+3j\) is a unit modulo 19.
The preceding second-factor move permutes the finite lifts of
the disk over \(I\), so a positive power gives its inverse there.

Now carry the starting disk to the disk over \(I\). Take a path
from that disk to the target disk and pull back the desired target
lift along its bijection. Connect the two lifts over \(I\) by
passing to primitive lifts, matching them, and reversing the
second path to primitivity. Finally (1) realizes every step to
the required precision with the old congruences. For cubic moves
the index can be matched modulo \(21\cdot19^a\), and the factor
moves use the corresponding group orders. On exceptional disks
with unit multipliers, congruent integers modulo \(19^a\) give
the same action at depth \(a\). Indeed in either odd parameter \(T\)
with \(T^2\in19\mathbb Z_{19}\), the series \([19](T)/T\) is
divisible by 19, and iteration gives divisibility by \(19^a\)
for \([19^a](T)/T\). The addition law gives the same congruence
for the difference of the two ratios of multiplication series
to \(T\), including at zero. This proves the proposition.

## Entering the disk and covering the boundary

On a ramified twist with \(d=19\) or \(38\) both points reduce to
the origin over \(\mathbb Q_{19}(\sqrt d)\). Indeed inertia acts
by negation, so reduction is a rational two-torsion point over the
unchanged residue field. There is only the origin. Each formal
parameter ranges over exactly \(\sqrt d\,\mathbb Z_{19}\) by
anti-invariance and oddness. This is a pro-19 group with successive
quotients of order 19 under the filtration by \(19^a\sqrt d\).

A parameter of valuation \(1/2\) generates this whole group.
The multiplication series for 19 is odd, with linear term \(19T\)
and cubic coefficient divisible by 19. For the latter, reduction
of the differential of multiplication by 19 vanishes at the origin
and hence everywhere by translation. Terms of degrees at least five
have valuation at least \(5v(T)>1+v(T)\) for \(v(T)\ge1/2\).
Thus the valuation increases by exactly one as before. This also
proves that doubling is onto in the ramified case. On a unit twist
doubling is onto by the odd reduction orders and the formal law.
Thus the two local Kummer coordinates vanish for each of the four
twist classes. The twist class itself is still part of the local data.

**Entry.** Take any rational chart point with both old invariants
\(1/2\). Both elliptic coordinates are nontorsion by the
[nonzero cup product argument](HECKE_KUMMER_DIAGONAL.md#the-cubic-and-infinitely-many-twists).
At 19 on a unit twist we can multiply into the two formal groups
using the respective orders. On ramified twists we are already
there. The two nonzero parameters now have valuations differing
by an integer. Multiplying one by a power of 19 in the formal group
equalizes them. This puts the lift over a non-axis direction,
so the proposition applies. The entry multipliers can be chosen
to this finite precision while preserving any old precision by (1).
The ratios are taken at nonzero parameters, where they are continuous.

**Exit.** We now have the two full generating disks, hence all
unit-twist chart targets by independent multiplication. Indeed
the indicated points generate the entire local elliptic groups
topologically, using both the reduction and the first formal step.
For each ramified \(d\), take \(h=\sqrt d,\ k=7\sqrt d\).
The point has \(b=d,\ s=7\) and so belongs to the full disk above
\(I\). Each coordinate generates its ramified group. Independent
multiplication again gives all chart targets. In particular this
fills the required neighborhoods of both axis directions, including
arbitrarily unequal valuations. Smoothness gives density of chart
targets in the whole local surface.

Thus even from any local chart lift with nontorsion coordinates
one can reach any prescribed open at 19 with arbitrary simultaneous
return precision at the old pair. Such lifts occur in every disk
by smoothness and finiteness of local torsion. For a local starting
tuple the same closure argument applies to its orbit under these
operations. Each fixed word is used on its domain of continuity.
For a rational starting point the orbit consists of rational points.

There is a distinction from transitivity by permutations of the
special fibre. In fact the two curves with one coordinate the origin
are preserved individually wherever the indicated generators reduce
as regular maps there. For the cubic operations this follows at
the generic point of the curve \(x=\infty\) by putting \(t=\lambda^3\)
and \(X'=\lambda^2 x\). The limiting cubic is \(H(u)=X'^3\),
smooth, and the generic point lifts to a generic point on it.
Indeed hold \(u\) transcendental and lift a nonzero cube root of
\(H(u)\) by Hensel in \(\lambda\). The rescaling is projective
linear away from zero and preserves the line class. Hence \(D_j\)
specializes to a translation followed by multiplication by the
nonzero integer \(1+3j\), a dominant map even for inseparable
multiplication. The image still has generically nonzero \(X'\),
so \(x\) still tends to infinity. For
\(u=\infty\) use \(t=\lambda^{-3}, U'=\lambda^2u\) and
\(F(x)=U'^3\). Factor multiplications preserve the same curves.
Closedness extends the assertion to every point of regularity on
each curve. The entry argument can use multipliers at lifts whose
reductions would map both factors to the origin and leave the
direction undefined. It avoids any assertion of a transitive
everywhere-defined action on the 440 points.

## Global conclusion and scope

Choose the starting rational point in the prescribed two old opens
by [nonzero-diagonal density](HECKE_KUMMER_DIAGONAL.md#moving-between-disks).
Entry and exit give a rational chart point in all three finite opens.
The [real approximation argument](HECKE_KUMMER_DIAGONAL.md#adding-the-real-place)
applies unchanged with one more finite return condition. Independent
multiples are dense on the connected real factors even in fixed
progressions. To cross signs, the cubic class \(B_R\) is nontorsion
by the two old reductions and a progression of its multiples
preserves the three finite opens. Finally the
[genus-seven argument](HECKE_KUMMER_DIAGONAL.md#the-cubic-and-infinitely-many-twists)
gives infinitely many twists inside the four opens, as asserted.

This also adds the entire factor at 19 to the
[zero-diagonal images](HECKE_KUMMER_DIAGONAL.md#the-zero-diagonal)
for \(([2],[1])\) or \(([1],[2])\), since doubling is surjective
on all four local twists. This does not cover the full zero diagonal.

[Goel, v2, main theorem and §§7.1, 8.1–8.3](https://hexagonmath.org/pdf/2612.04117v2)
uses automorphisms of the self-product for \(y^2=x^3-x\), separating
primes and translating digits at a crossing. Here rational maps
suffice for approximation with the extra prime. The two quotient
coordinates at infinity, the return through a smooth cubic and the
two independent scalar steps replace the use of shears in this
particular local argument. No orbit theorem from that work is assumed.

For reuse, at another good prime \(p>3\) with both cubics irreducible,
the same entry and exit proof suffices under the following tests.

* From a non-axis direction on a smooth reduced cubic, find paths
  by the indicated operations to a generating pair on each unit
  twist, with nonzero first formal steps at the actual lifts.
  Use maps continuous on the disks in question, with smooth good
  reduction for each cubic used.
* Return from a filled disk to a non-axis exceptional disk by a path
  of disk bijections. Only the return needs this bijectivity for
  the density argument.
* Separate the three kinds of integers as in (1). For several
  old places take, for each operation, a common annihilator modulo
  open pro-\(q\) subgroups at each old prime \(q\) and
  include the old residue characteristics. Require coprimality with
  \(p\) and the corresponding reduction orders used at the new
  prime, on each side separately. Use smooth cubics at the old
  chart points for the return congruences.

Indeed after entering the formal groups, each nonzero parameter
generates its filtration subgroup by the valuation argument. Thus
one can approach any required non-axis direction \(s_0\) on the
exceptional line by taking \(h\) arbitrarily small and approaching
\(s_0 h\) in the second parameter to increasing relative precision.
The two generating pairs cover the unit twists, and a single
non-axis disk supplies both ramified
generators by taking \(k/h\) equal to any unit lifting its direction.
These are sufficient conditions. A density-one argument would have
to accommodate primes with rational two-torsion, noncyclic groups
and shared divisors of the return moduli, or bypass these tests.
We obtain neither density-one simultaneous approximation nor
density in the full Brauer–Manin set.

## Finite certificate

Run from the repository root with Python 3.12.3, standard library only.

    python3 research/arithmetic/hecke-slice-profiles/replay/check_kummer_19_431.py

The [checker](hecke-slice-profiles/replay/check_kummer_19_431.py)
imports and runs the [two-place checker](hecke-slice-profiles/replay/check_kummer_diagonal_431.py).
It verifies (1), the critical-value and point counts, tangent
intersections, the derivative along infinity and both tables of
generators and digits. For a line
\(V=l x+f\) through a finite tangency with abscissa \(x_0\),
the third abscissa is \(-3l^2 f/(l^3-t^2)-2x_0\).
The code uses only unit denominators modulo 361. It enumerates the
multiples up to order minus one, reduces them, and checks equality
with the entire affine point set by direct enumeration. The last
sum is checked over the field. The internal run gave the counts
\(382,38,20\), both cubic orders 21 and determinants \(5,1\)
in the table order. Changing a digit, the lifted direction, a group
order, a tangent output or a cubic count separately caused rejection.
These checks cover finite arithmetic only.
Independent replay, mathematical review and formal verification
remain outstanding.
