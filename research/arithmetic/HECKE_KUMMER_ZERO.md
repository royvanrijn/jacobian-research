# Full disks on the zero Brauer diagonal at 61 and 8689

Use the [models and pencil](HECKE_KUMMER_DIAGONAL.md#two-global-witnesses)
for \(X=\operatorname{Kum}(E\times A)\) of conductors 431 and 228442499.
Work on the chart \(d y^2=F(x),\ d w^2=H(u),\ z=dyw\ne0\) up to
common sign. Write \(t=w/y\), \(r=-75313433/10144\) and \(D=-101\),
a nonsquare unit at both places. The [invariant](HECKE_KUMMER_BRAUER_DEPTH.md#the-brauermanin-set)
can be nonzero only for \(d=D\) modulo squares with
\(\operatorname{ord}_p(u+r)=1\). Call this the valuation-one region.

For a ramified twist record the two local two-torsion representatives,
including the origins. Write \(O\) for an origin, *finite* for a
nonidentity representative, and *simple* for the representative
above the simple root of \(H\bmod p\). These labels are intrinsic
by the [torsion calculation](HECKE_KUMMER_LOCALIZATION.md#starting-near-torsion).

**Theorem (Simultaneous zero regions).**
Take the following sets of local chart targets \(Z_p\). Each entry
allows arbitrary precision.

| Local twist | \(Z_{61}\) | \(Z_{8689}\) |
|---|---|---|
| square | all | all |
| \(D\), outside valuation one | all | all |
| \(D\), valuation one | \(\bar P\in E^D[2]\), including \(O\) | \(\bar P\) a finite two-torsion point |
| either ramified class | all | finite–finite, \(O,O\), or \(O,\mathrm{simple}\) |

Every nonempty product of opens in
\(Z_{61}\times Z_{8689}\times X(\mathbb R)\) contains rational chart
points on infinitely many distinct common twists of positive rank
on both sides. If the twist at 61 is square, one can also take
**all** ramified targets at 8689. The conclusion extends to the
closures of the stated chart regions.

This is a geometric result. A disk over infinity on a good cubic
opens up all its residue disks. Two different integral models of
the pencil then give the smooth and the close-root components on
the second factor. The binary prescription theorem is needed only
for the following additional constraint.

**Corollary (Retaining additional binary conditions).**
For the square twist at 61 and any target in \(Z_{8689}\) one can
include any finite list of primes \(\ell>9000\), prescribing a
ramified twist and both binary classes at each, provided at least
one class there is nonzero. This uses the
[marked rank-one theorem](HECKE_KUMMER_LOCALIZATION.md#from-radicals-to-points)
with its imported converse. The final twists need not have rank one.
No full precision at the extra places is claimed.

## Opening the pencil

Let \(p\) denote the active prime. Use \(C_t:H(u)=t^2F(x)\) with
\(B_R=[3R-L]\) for a line section \(L\) and
\(D_j(R)=R+j B_R\). On a smooth cubic the linear part is \(1+3j\),
and \(D_{-1}\) takes the third tangent point. Use either model
\[
 \begin{array}{c|c|c|c}
 i&t&V&G_i(V)=s^2F(x)\\ \hline
 0&s&u&H(V)=s^2F(x)\\
 1&p^2s&(u+r)/p^2&H(p^2V-r)/p^4=s^2F(x).
 \end{array}                                                     \tag{1}
\]
The second polynomial reduces to a quadratic with distinct roots
and nonsquare leading coefficient \(k=-3r+5/4\). The simple root
of \(H\) and its two close roots all lift over \(\mathbb Q_p\).
For a close root \(\beta\), translation by its two-torsion point
on \(A^d\) has abscissa
\[
              u'=\beta+H'(\beta)/(u-\beta).                     \tag{2}
\]
Here \(H'(\beta)\) has valuation two. Thus the disk
\(u+r\in p^2\mathbb Z_p\) corresponds to the smooth reduction
subgroup under this translation, including the origin by continuity.
Indeed outside the node \(u'-\beta\) has valuation at most zero,
and the converse follows from (2). Where \(G_1(V)\) is a unit the
coordinate \(V\) changes to \(u'\) with unit derivative. The two
parts of the unit locus outside valuation one are consequently the
smooth subgroup and its translate by this root. Their union is a
subgroup. For the square twist this exhausts the group, since the
leading coefficient at valuation one is nonsquare.

The table describes **whole** disks above each indicated value of
\(s\bmod p\). In every row we will reach the full inverse image of
the entire reduced projective cubic as \(s\) ranges over its disk.
The input for an infinity row is \([1:z_0:0]\) with \(z_0^3=s^2\),
lifted by Hensel. For a finite row take the actual two roots with
the given reductions in (1). The derivatives are with respect to \(s\).

| \(p\) | \(i\) | \(s\) | order \(N\) | input \(z_0\) or \((x,V)\) | tangent output | derivatives |
|---:|---:|---:|---:|:---|:---|:---|
|61|0|11|77|14|52,21|48,10|
|61|0|5|59|13,11|56,60|6,48|
|61|1|11|77|13,50|29,37|10,11|
|61|1|17|59|13,50|0,36|21,16|
|61|1|23|62|13,50|37,26|32,11|
|8689|0|8|8539|4|7532,7681|3624,2525|
|8689|1|8|8527|927,281|6204,2087|6359,1751|
|8689|1|9|8677|927,281|470,1094|8240,7108|

First work locally in the closure, with the permissions on integers
justified [below](#coordinating-the-two-places). For every input
\(R\) the reduction of \(B_R\) generates the entire group of order
\(N\), by the [certificate](#exact-check). For odd \(N\) it suffices
to reach the input point at each \(s\). The tangent output has both
\(F(x)\) and \(G_i(V)\) units. Each abscissa varies with unit
derivative, and determines the corresponding signed elliptic lift
on its disk. The second assertion uses (2) in model 1 and
\(w/p^2\) as scaled ordinate there. Both reduction orders modulo
the first formal subgroup are prime to \(p\), by the groups below.
Multiplying each point by its order, at most one next digit of \(s\)
per side gives zero first formal digit, since multiplication is
étale there. Choose a simultaneous good lift. Multipliers congruent
to 1 modulo the orders and with arbitrary \(p\)-adic digits fill
both disks independently, by the [formal group argument](HECKE_KUMMER_DIAGONAL.md#filling-the-first-disks).
These two elliptic disks give the full cubic-family disk since \(t\)
is recovered by the signed ratio and \(F(x)\) is a unit.

At the tangent point \(B_{D_{-1}R}=-2 B_R\), still a generator
for odd \(N\). Choose \(j\) in any required class modulo \(N\)
with \(1+3j\) a unit at \(p\). For each \(s\) the map \(D_j\)
carries a full disk onto its image disk, by smooth reduction and
the formal law. This reaches every disk including the original one.
For even \(N=62\) we use a **full input disk** instead, thus avoiding
division by two modulo \(N\).

### Supplying the inputs

The infinity inputs at the two primes can be chosen independently
and simultaneously. Start with the [rational witness](HECKE_KUMMER_DIAGONAL.md#two-global-witnesses)
of nonzero invariant, with nontorsion coordinates. A common multiple
on each side brings it into the two formal groups. Their nonzero
parameters give open subgroups, independently by CRT. Approach the
origins with any prescribed unit ratios of the odd parameters.
The [infinity formulas](HECKE_KUMMER_19.md#the-non-axis-directions)
give \(v/x=\sigma^{-2},t=\sigma^{-3}\) for the limiting ratio
\(\sigma\), unchanged by using the unshifted \(u\). In particular
\(\sigma=z_0/s\) works. These limits can also be taken at one
place while fixing the direction at the other.

After the infinity row at a prime we may approach **any** two
finite roots with **any** fixed nonzero \(t\) as a limit on the
pencil. To see this, first fix a lift of the infinity row's parameter
\(t_0\) and approach the given two roots on that full member by
taking \(y\) very small and \(w=t_0 y\), on a square twist for
example. The two roots are simple in characteristic zero. In small
neighborhoods of two-torsion, independent odd multiples contain
products of arbitrarily small neighborhoods of the representatives
in their closure. Indeed translate by the representatives and use
nonzero formal logarithms, choosing the two integers independently
in \(\mathbb Z_p\) subject to the stated away-from-\(p\) restrictions.
Now approach again with \(w=t y\). This supplies the remaining
odd-order inputs, including those in model 1.

For the row of order 62 use the full model 1 disk at the same root
pair for \(s\equiv11\). On this disk both roots in the reduced
equation are simple. For any target lift with \(s\equiv23\), take
a preimage by multiplying the second factor by an odd unit at 61,
leaving the first fixed. More explicitly near the close root use
\(w/p^2\) as coordinate after translation to the origin by (2).
It is a parameter up to a unit: \(V-V_\beta\) is a unit times
\((w/p^2)^2\) to leading order, and (2) gives an abscissa pole of
order two with unit leading term. Thus a multiplier \(a\) fixing the
two-torsion point scales this coordinate by \(a\bmod p\) to first
order, also in the ratio to the original nonzero coordinate throughout
the disk. Take \(a\equiv23/11\bmod61\) and pull back the target by
the formal inverse. Its ratio then reduces to 11. This works also
for ramified lifts: the parameters have positive valuation and the
odd series divided by its argument reduces to its linear coefficient.
Chart density gives the whole input disk. Apply \(D_j\) from this
disk as above.

## From cubic disks to elliptic targets

Write the finite group modulo the first formal subgroup in the form
\(\mathbb Z/n\times\mathbb Z/2\) for the first curve, and
\(\mathbb Z/m\times\mathbb Z/2\) for the union of the two second-curve
parts outside valuation one. The second bit there is the close-root
translate. For \(E\) take the independent two-torsion point used by
the checker.

| \(p\) | \(n\) square | \(n\) nonsquare | \(m\) square | \(m\) nonsquare |
|---:|---:|---:|---:|---:|
|61|30|32|62|60|
|8689|4386|4304|8690|8688|

For the first curve use good reduction. For the second, smooth
reduction on the nodal cubic gives the smooth group, and (2)
identifies its other coset. The checker verifies the cyclic tables
and exhausts the smooth abscissae. A point in a full disk can be
multiplied to any indicated reduction with **every** lift by using
an integer prime to \(p\). This also works for images reducing to
two-torsion by taking limits on the elliptic lifts. The two signs
can be set independently by choosing opposite scalar residues.

Here is the finite coverage test. For a cyclic coordinate \(j\)
record \(g=\gcd(j,n)\) and the additional bit \(b\). To reach
\((j',b')\) with \(G=\gcd(j',n)\) by a multiplier coprime to \(L_0\)
requires
\[
               g\mid G,\qquad
       \gcd(G/g,\gcd(n/g,L_0))=1.                                \tag{3}
\]
These suffice for the cyclic part by solving the divided congruence.
If \(b=0\) require \(b'=0\). Otherwise the parity of the multiplier
must be \(b'\), forced to \(G/g\bmod2\) for even \(n/g\), and free
for odd \(n/g\) unless \(L_0\) is even, when it must be odd.
Use the same test for \(m\). We keep the second-curve bit equal
to \(i\) throughout the test for model \(i\).

For every finite solution of a table row with \(F(x)\ne0\bmod p\),
the full disk gives signed elliptic residue disks on the indicated
twist. In model 1 the smooth abscissa after (2) is
\(-r+\bar G_1'(V_\beta)/(V-V_\beta)\) on reduction. Testing (3)
gives the following coverage **for each** \(i\).

* At 61 all 64 square types occur with odd multipliers using only
  \(s=11\). With unrestricted multipliers on \(D\) we get 120
  types, omitting only the demand for the two first-factor roots
  outside the long cyclic subgroup. More precisely the test skips
  \(b=1,\ g=16,32\).
* At 8689 all 512 square types and all 400 nonsquare types occur
  with multipliers prime to \(2\cdot3\cdot5\cdot31\cdot61\).
  The full scalar residue on the cyclic coordinate is prescribed
  only at 8689. At 61 we will take preimages.

### Completing the two root disks at 61

In fact at 61 we can fill the disk of **any** first root \(\alpha\)
against the whole smooth subgroup or the close-root coset on \(D\).
We give the local argument since simple counting of affine inputs
with unit ordinates misses these disks.

First fix \(\operatorname{ord}_p(t)=-1\). Put
\(\lambda=t^{-2/3}\) in a totally ramified cubic extension, using
a cube root of \(t^{-1}\). With \(V=\lambda u\) the equation
\(F(x)=\lambda^3H(V/\lambda)\) has smooth reduction \(F(x)=V^3\)
and a flex at \((\bar\alpha,0)\). For every integral \(u\) there
is a unique \(x\) reducing to \(\bar\alpha\). For the two inputs
\(R_1,R_2\) at \(\alpha\) and a simple and a close second root,
both \(B\)'s reduce to zero. Their difference is \(3(R_1-R_2)\)
of formal valuation \(2/3\), measured in the parameter \(V\).
Both have valuation at least \(2/3\): in the smooth family over
\(\mathbb Z_p[[\lambda]]\) the section at \(\lambda=0\) is a flex
already in characteristic zero, so the formal coordinates of the
two classes are divisible by \(\lambda\). Choose one of valuation
exactly \(2/3\).

Its integer translates of the input fill the entire integral
\(u\)-disk. Indeed in this residue disk formal difference has the
valuation of the difference of \(V\)'s by the unit differential.
Increasing the index by \(p^j\) changes \(V\) by valuation
\(2/3+j\), by the formal law. The translates are rational over
\(\mathbb Q_p\) in \(x,u\) and stay in the indicated ball, so
the first \(p^a\) indices give every \(u\bmod p^a\).
This realizes arbitrary smooth second points with unit ordinate
and first ordinate of valuation one, by taking \(t=w/y\).
One such second reduction generating the smooth group suffices.
The first ordinate at a simple root is a formal parameter up to
a unit. Odd multiplication on that side and arbitrary multiplication
on the second now fill the asserted product.

Next take \(t=ps\) with \(s\) a unit. The good model with
\(U=(u+r)/p\) reduces to \(kU^2=s^2 F(x)\).
The two inputs over \(\alpha\) and the close roots reduce to
the same two-torsion point. Their \(U\)'s differ by valuation one.
Thus both \(2B\)'s are formal and their difference has valuation
one. One generates the first formal subgroup. Using even \(j\)
from that input fills the entire cubic disk reducing to
\((\bar\alpha,0)\) for every \(s\). This includes any second point
in the close coset with \(\operatorname{ord}_p(w)=2\) and any first
point at the root with ordinate of valuation one. Use this for **every** reduction of the smooth part except its two-torsion,
since those and only those have nonunit ordinate on the smooth
reduction. For the two excluded reductions use the full model 1
disks at \(\alpha\) and each close root for \(s\equiv11\).
There one can take both \(y,w/p^2\) of valuation one on \(D\).
Odd multiples fill both formal cosets independently. This finishes
the claimed unit coverage outside valuation one.

### Valuation one and ramified targets

In model 0 over the infinity row take \(u+r\) of valuation one
and let \(x\) reduce to any finite root. Hensel's lemma gives
this \(x\) for every such \(u,t\) with the stated \(t\)-residue.
Then the twist is \(D\) and \(y\) has valuation one. Fix the
second point and vary the first by odd multipliers to fill its root
disk. At 61 one can also double on the first side to fill the
origin disk.

On a ramified twist, over the ramified quadratic extension use
the original ordinates \(Y=\sqrt d\,y,W=\sqrt d\,w\).
On \(E\) all points are in translates of the formal group by
two-torsion, by reduction and inertia. On \(A\), a point with
nonintegral abscissa is formal and a smooth finite reduction must
be at the simple root by inertia. Valuation one of \(u+r\) is
impossible since \(H(u)\) would have even valuation. In the
remaining case apply (2) to reduce to the smooth subgroup.
This gives exactly the four translates, and the two close roots
differ by the simple two-torsion point. The anti-invariant formal
parameters range over \(\sqrt d\,\mathbb Z_p\). Valuation \(1/2\)
generates by the [formal calculation](HECKE_KUMMER_19.md#entering-the-disk-and-covering-the-boundary).
At a finite first root use \(Y\), at the simple second root use
\(W\), and at a close root use \(W/p^2\) by (2). These are local
parameters up to units on the translated disks.

Use model 0 for finite–simple pairs and model 1 for finite–close
pairs. In each case at the two roots choose \(Y\) of valuation
\(1/2\) and \(W/p^{2i}=sY\). The full disk and independent odd
multipliers give the entire product of the two translates.
For \(O,O\) use the full infinity disk with both odd parameters
of valuation \(1/2\). For \(O,\mathrm{simple}\) choose the first
formal parameter of valuation \(1/2\), so \(x,Y\) have valuations
\(-1,-3/2\), and put \(W=p^2sY\) near the simple root.
In model 1 this gives \([0:1:0]\) on reduction since \(V\)
has valuation \(-2\). Again both steps are minimal. At a place
with unrestricted scalars either finite representative can be
sent to \(O\) by doubling, with the full formal subgroup retained.

## Coordinating the two places

In all the preceding arguments take the closure of rational chart
points. For each fixed rational map, apply it first on approximants
and then take the indicated local limits, including limits on
smooth pencil members at a root or at infinity. The maps are regular
in the smooth cubic coordinates there. An intermediate elliptic
operation at a pair of torsion points is used only via nonzero
nearby lifts. Congruences imposed to increasing depth can be taken
after the fixed-map limits. These conventions avoid evaluating
a scalar at an indeterminacy on the resolution.

First process 61, keeping 8689 at its infinity input with \(t=8\).
Scalars can be 1 to arbitrary 8689-adic precision. For \(D_j\)
take \(j\equiv0\bmod 8539\cdot8689^a\) for growing \(a\).
All 61 rows have orders prime to this modulus. The two formal
arguments at 61 require just powers of 61 and possibly even indices.
This proves the product assertion at 61 with the direction at
8689. Vary that direction over its disk by scalar ratios returning
at 61.

For the reverse constraint, **every** chart point at 61 has a
cubic acquiring good reduction over an extension with residue
field \(\mathbb F_{61}\). For valuations 0 and 2 of \(t\) use
(1): \(F'\) has no rational root and all critical points of the
other polynomial on reduction are rational, so there is no common
critical value (the two critical values of \(F\) are nonrational).
For valuation 1 use the good \(U\)-model above. For negative
valuation use the \(\lambda\)-model, adjoining a cube root of a
uniformizer if necessary and leaving the unit in the equation.
For valuation \(>2\) put \(s=t/p^2\) in model 1 and scale
\(x\) by a factor of valuation \(2\operatorname{ord}_p(s)/3\),
again using a cube root of a uniformizer. The limit equates a
separable quadratic to a unit times a cube, a smooth projective
cubic. The Hasse bound gives order at most 77. Thus all required
8689 cubic operations can return at 61 by taking \(j\) divisible
by \(\operatorname{lcm}(1,\ldots,77)61^a\), coprime to the three
8689 row orders and to 8689.

For an 8689 scalar use a unit at 61 and on its finite groups, as
in (3). Such multipliers permute \(Z_{61}\) surjectively on the
lifts, including the torsion reductions and the valuation-one
region. Indeed on the latter, four times the second point has
smooth reduction by the [doubling calculation](HECKE_KUMMER_LOCALIZATION.md#the-disks-reached-at-the-switching-prime),
and odd units preserve the two-part and the valuation parity
character. Take **preimages** at 61 before applying each scalar.
If a preimage on a lift falls off the chart use chart density
and continuity. This proves the product with \(Z_{8689}\).

For the extra ramified cases with square twist at 61, process 8689
first with unrestricted scalars, keeping the 61 infinity input
by \(j\equiv0\bmod77\cdot61^a\). It remains to keep minimal
ramified representatives at 8689 of types finite–\(O\) and
\(O\)–close. Their \(t\)-valuations are \(-2,4\), respectively.
In the first case use the negative-valuation model above, and
in the second use the rescaled model 1. Inertia of the totally
ramified cubic extension acts on the smooth reduction by a
nontrivial cube-root scaling of the cube coordinate. The fixed
points are the three branch points of projection to the other
coordinate (including infinity in the quadratic case). Each is
a flex by the line over its branch value. Hence the rational
input reduces to a flex and \(B_R\) is formal. Taking \(j\)
divisible by \(8689^a\) suffices. At 61 only the two \(s=11\)
rows and odd scalars are required, so all these returns are
possible. Finally vary the two minimal parameters independently
at 8689 by odd scalars returning at 61. This also reaches higher
valuations there.

## Prescribed marks and the real place

For the corollary start on square twists at 61 and 8689 with
both binary classes zero. At each extra prime use the prescribed
ramified classes. Choose the character at 431 to give odd–odd
parity as in the [localization proof](HECKE_KUMMER_LOCALIZATION.md#the-local-planes-and-the-parity-test).
The local pairings vanish. The marked theorem supplies nontorsion
points with all these data. At the two square twists the two-primary
subgroups are elementary by the tables, so odd multiples can
approach both origins. At the extra primes odd multiples give
products of neighborhoods of the prescribed representatives by
the [same formal argument](HECKE_KUMMER_LOCALIZATION.md#starting-near-torsion).
There choose chart points with \(B_R\) in a pro-\(\ell\) subgroup
by the [flex construction](HECKE_KUMMER_LOCALIZATION.md#keeping-the-other-primes-fixed),
using the nonzero mark. Keep them fixed to growing precision
by factors \(\ell^a\) in the return congruences. These primes
exceed all table orders. All elliptic multipliers in the forward
construction for a square target at 61 are odd and can be taken
\(1\bmod\ell^a\). This proves the asserted combination. The
cubic operations can change the global twist.

In both results use [real approximation and infinitude](HECKE_KUMMER_LOCALIZATION.md#precision-real-points-and-infinitude)
inside the finite opens. In particular avoid the finitely many
torsion abscissae, arrange a nontorsion cubic class using an
auxiliary good reduction, and use the real sign change and the
genus-seven covers. Extra binary conditions are open and can
be retained. This proves the stated real and twist assertions.

## Exact check

Run the [checker](hecke-slice-profiles/replay/check_kummer_zero_431.py)
from the root with Python 3.12.3, standard library and assertions enabled.

    python3 research/arithmetic/hecke-slice-profiles/replay/check_kummer_zero_431.py

For the orbit check put \(W=L-2R\) by tangency. Taking the residual
of \(Y,R\) and joining the result to \(W\) gives \(Y+B_R\).
The checker enumerates until the first return, compares the count
with an independent count of affine and infinite solutions, and
checks smoothness by the critical values. For example in the first
row \(14^3=11^2\bmod61\). The line of slope 14 at infinity has
intercept \(-5/12\) by cancellation of the quadratic term.
The derivatives come from differencing the tangent formulas at
\(s,s+p\) modulo \(p^2\). Fixed coefficients and root lifts need
only be correct modulo \(p\) in this difference. The abscissa
tables use the elliptic addition law and are checked against
exhaustive enumeration. The test of (3) loops over all divisor
and bit types. The internal run passed all eight orbits and the
stated coverage tests. Removing the row of order 62 left four
required types uncovered. Changing the first order from 77 to 76
also caused rejection.

## Remaining scope

The table here leaves valuation-one targets with even first index
beyond the stated torsion reductions and some mixed ramified
products. For example a first reduction \(2G+T\) in the
[nonzero-diagonal notation](HECKE_KUMMER_DIAGONAL.md#coordinates-on-the-whole-nonzero-locus)
has zero invariant against a valuation-one second point, but is
outside the table. On the good \(t=ps\) model, odd first-factor
multipliers preserve the order of its two-primary part and the
cubic multipliers cannot increase that order. Obtaining arbitrary
such pairs requires another supply of inputs or a different move.
The [four-Kummer and disk argument](HECKE_KUMMER_FOUR.md) supplies
these inputs and finishes the two exceptional places. Full adelic
density, independent review and independent replay remain open.
