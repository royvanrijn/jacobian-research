# Density one for the 431 Kummer surface

Let \(X=\operatorname{Kum}(E\times A)\) for the geometrically nonisogenous
curves of conductors \(431,228442499\). Use the
[models, matching and invariant](HECKE_KUMMER_BRAUER_DEPTH.md#the-brauermanin-set).
Write \(Y\) for the pairs at \(61,8689\) with equal invariants, the
union of **both complete diagonals**.

**Theorem (Simultaneous approximation at density one).**
There is one set \(S\) of good primes of natural prime density one,
disjoint from the two exceptional primes, such that every basic open
meeting
\[
           Y\times X(\mathbb R)\times\prod_{p\in S} X(\mathbb Q_p)
\]
contains rational chart points on infinitely many distinct common
quadratic twists of positive rank on both sides. The set precedes
the choice of finite supports and depths. This is the projection of
Brauer–Manin density to these places. There is a genuine obstruction
to weak approximation. Density in the full Brauer–Manin set remains open.

The proof uses the [complete exceptional-place result](HECKE_KUMMER_FOUR.md),
including its imported two-adic converse, and the Liu and Bhargava
inputs of the [boundary argument](HECKE_KUMMER_BOUNDARY.md#one-possible-large-prime-per-group).
It does not use Dedekind ERH. The comparison is
[Goel, v2, theorem and §§7–9](https://hexagonmath.org/pdf/2612.04117v2).
There the CM square of \(y^2=x^3-x\) has shears, simultaneous
transitivity at all depths and a power saving for the omitted primes.
Here the two curves have different reduction types at 61. We use
variable rational maps and preimages of open sets. We obtain neither
a power saving nor minimality for a finitely generated group.

The main orbit comes from overlapping scalar translates of **one**
direction curve. The sign involution fixes eight geometric branch
curves. We first fill disks away from these, using a second cubic
pencil for the six exceptional lines joining a finite root to an
origin. Two laws on a branch through an origin have a common
modulo-two constraint. The degeneration of the second pencil to a conic
and a line supplies a power map that changes this class.

## The template and the crossing condition

**Corollary (One template for both diagonals).**
There is a shorter positive-density consequence independent of the
new prime deletions below. Take exactly \(P_0\) in the
[full-factor theorem](HECKE_KUMMER_BOUNDARY.md#restoring-a-tail-of-cores).
The [4861 template](HECKE_KUMMER_UNIFORM.md#two-frobenius-conditions)
avoids the full old moduli on the corresponding sides, including
the factors for every local twist. Indeed its orders in the order
\(E_+,E_-,A_+,A_-\) are \(4997,4727,4757,4967\). The first two
are prime to \(61\cdot8689\cdot8608\cdot60\cdot64\cdot8772\)
and the last two to
\(61\cdot8689\cdot173760\cdot4\cdot62\cdot60\cdot8690\cdot8688\).
Start with the exceptional-place
theorem on either diagonal. Shrink the old opens off torsion
abscissae, then multiply into the new formal groups while returning
at both old places, exactly as in the
[direction initialization](HECKE_KUMMER_UNIFORM.md#local-lifting).
All later old returns, including those between a conjugator and its
inverse, use the same all-twist moduli. Thus the whole boundary
induction applies to \(Y\) on this **same** \(P_0\). There is no
intersection of two Chebotarev classes to take.

**Lemma (Signed crossing).**
For the permutation step let \(\mathcal D\) be the actual non-axis
directions above the origins, with coordinate \(s\in\mathbb F_p^*\).
Their image on the sign quotient is \(D\), with coordinate \(s^2\).
A scalar supported on directions acts by any ratio on \(s\).
Let \(N\) be the normal closure of these scalars in the group of
unit scalars and the matched translation \(T\). The \(N\)-orbit
containing \(\mathcal D\) is preserved by all units. If
\(D\cap T(D)\ne\varnothing\), the two signed sets intersect since
both contain both signs. Normality makes their orbits equal, so
\(T\) also preserves the orbit. This proves transitivity on the
signed direction orbit for **any** nonempty crossing. It makes no
alternating-group assertion. We next remove even this condition.

## Prime deletions

Write \(x\le p<2x\) on dyadic blocks and
\(L=\exp(\log x/\sqrt{\log\log x})\). Use \(m\mid n\) for the
invariant factors of any of the four unit groups \(E_\pm,A_\pm\)
and \(N_{B,\pm}=p+1\mp a_p(B)\) for their orders. All deletions
below have natural prime density zero. Discard fixed bad primes,
including those for spreading out the fixed curves and maps, and
take a sufficiently large lower cutoff.

* We have \(m<x^{1/4}/L\) by the
  [trace count and Ford estimate](HECKE_KUMMER_UNIFORM.md#the-component-and-its-size).
  Use also the [one-large-prime conclusion](HECKE_KUMMER_BOUNDARY.md#one-possible-large-prime-per-group)
  with its separation by a ratio greater than \(L\). These proofs
  count exceptions among **all** primes. In particular
  [Liu v3, Theorem 1.1 and §25](https://hexagonmath.org/pdf/2610.00655v3#page=4)
  give the zero-free half-plane with boundary below \(0.874059\), so
  [Bhargava v1, Proposition 9 (17)](https://hexagonmath.org/pdf/2610.00699v1#page=7)
  applies with
  \(1/N=0.1258,\ z=x^{0.1254},\ Y=\log x\) for each fixed twist.
  The finite auxiliary twists there treat the minus classes.
  Thus \(m\) is a factor at most \(\exp(\sqrt{\log x})\) times
  at most one prime \(>x^{0.1254}\). Require also that the whole
  two-part of each order be at most \(L^{1/4}\), by the
  [fixed-level measure argument](HECKE_KUMMER_ESCAPE.md#allowing-nonunits)
  at 2, which works for any bound tending to infinity.
* For **each** curve separately the representations at distinct
  sufficiently large primes \(\ell\) have full joint image in the
  product of the \(\mathrm{GL}_2(\mathbb F_\ell)\). Indeed both
  curves have multiplicative reduction with \(j\)-valuation \(-1\)
  at 431. [Mazur, Corollary 4.4](https://www.math.columbia.edu/~goldfeld/Mazur-Goldfeld1978.pdf#page=17)
  gives irreducibility for \(\ell\ge17\), since a rational isogeny
  would imply potentially good reduction there. A transvection
  and a conjugate give the elementary subgroups, and the determinant
  is cyclotomic. For a finite list avoiding bad reduction, inertia
  at \(\ell\) fixes all other levels and has full determinant here.
  The normal subgroup argument in the
  [compatible class proof](HECKE_KUMMER_INFINITE.md#a-compatible-chebotarev-class)
  gives the whole single factor fixing the others. In particular
  we can delete zero traces by Chebotarev, since at a single
  arbitrarily large level the trace-zero fraction is \(O(1/\ell)\).
* Each of the four orders is composite outside density zero.
  For either sign, matrices with distinct eigenvalues, one the
  prescribed \(1\) or \(-1\), have fraction
  \((\ell-2)/(\ell-1)^2\) by diagonal centralizers. Apply
  [Chebotarev](sources/lenstra-chebotarev-density-notes.pdf#page=3)
  to any finite initial segment of the sufficiently large primes
  and then let it grow. The failure density is bounded by the
  product of the complementary fractions, tending to zero.
  Each fixed divisor is proper eventually by Hasse. Take a union
  of four failure sets, with no independence between the two curves
  required. Every order is \(<2p\), so all its prime divisors are
  **strictly below** \(p\).
* For a prime \(r\) on either side put
  \(w_r=r^{\min(v_r(N_{B,+}),v_r(N_{B,-}))}\). We may require
  \(w_r<\sqrt x/L\) for **every** \(r\). For odd \(r\) the power
  divides both \(p+1\) and the nonzero trace, so is at most
  \(3\sqrt x\). For primes \(r\) in this window the interval
  Brun–Titchmarsh bound used in the one-large-prime proof costs
  \(O(\sum 1/r)=O((1+\log L)/\log x)=o(1)\) in relative count.
  Higher powers in the window have reciprocal sum
  \(O(x^{-1/4}L\log x)\) by counting the possible bases and
  exponents. At 2 use the previous two-part bound.

The set \(S\) will also omit the height exceptions below and a
finite set for the initial rational points. None of these requirements
specifies a Frobenius type on the two-torsion.

## The regions on a split or nonsplit reduction

Work on the smooth Kummer model. Use
[shifted coordinates](HECKE_KUMMER_TRACE.md#conjugation-and-the-two-earlier-pencils)
\(X_1=x_E-c,\ q=(u+r_0)/634,\ r_0=-75313433/10144\),
\(c=-19321/2536,\ g=3c,\ h=3c^2-139,\ f=F(c)\). Write
\[
 J=X_1^2+gX_1+h,\quad F(x_E)=X_1J+f,\quad
 P(q)=q^3+hq^2+gfq+f^2=H(u)/634^3 .
\]
Finite branch values are \(b_i=\alpha_i-c,\ q_i=f/b_i\), and
index 0 denotes either origin. Only individually rational labels
contribute points on the disjoint exceptional lines \(E_{ij}\).
The sign involution negating one ordinate fixes precisely the eight
strict transforms with one branch coordinate, including their axes
(their intersections with exceptional lines). Off these curves
call a reduction **free**. It is either an ordinary affine pair with
neither ordinate zero, on a common unit twist modulo simultaneous
negation, or a non-axis direction on some \(E_{ij}\).
Call the non-axis parts of \(E_{i0},E_{0i}\) for \(i\ne0\) the
mixed lines. The **main set** is the free set minus these parts.

Use the unit multipliers on either side (units at \(p\) and on
both orders of that side, always taken odd), \(T^{\pm1}\), and
the [graph involution](HECKE_KUMMER_ESCAPE.md#the-second-presentation-of-the-surface)
\(G_*\). The latter uses
\[
 W=(q+J)/(X_1q-f),\qquad X_1'=qW-X_1-g,\qquad q'=fW.             \tag{1}
\]
Both birational isomorphisms extend on the smooth K3, by the
two-form argument there, and spread out after finite exclusions.
This permits singular members of the ratio pencil. We use a smooth
fibre formula only where it applies. Both maps commute with the sign.
Units fix all branch labels and act on each exceptional line by
the same ratio of scalars in odd parameters translated by its two
torsion points. They biject whole residue disks, including over the
axes, by the formal law. Away from the sixteen centres they cannot
create a centre on rational reductions, by invertibility and oddness.

The graph exchanges the two origin branches by \(q'=f/X_1\) and
its inverse. It exchanges the finite branch at \(b_i\) with the one
at \(q_i\) by \(X_1'=q/b_i-b_i-g\) on the former. It exchanges
\(E_{i0},E_{0i}\), since generically \(X_1\to b_i,\ q\to\infty\)
gives \(W\to1/b_i,\ X_1'\to\infty\), and the map is an isomorphism.

Here is the action of \(T\) on these curves. In depressed coordinates
write the ratio pencil \(G(v)=t^2F(x_E)\), with roots
\(\alpha_i,\beta_i\) respectively on the first and second sides.
As \(t\to\infty\) put \(e=t^{-2/3},\ V=ev\). The limit is
\(V^3=F(x_E)\), smooth, and the three matches become collinear.
The translation therefore reduces to the identity, in particular on
the branch with \(A\) at infinity and generic \(x_E\). At the finite
branch \(x_E=\alpha_j\) it fixes the label and translates \(v\) by
\[
                    F'(\alpha_j)\sum_i \beta_i/F'(\alpha_i).
\]
Indeed the scaled equation is constant modulo \(e^2\).
Use the invariant differential \(dV/F'(x_E)\) there. Relative to the
line \(V=0\) the three displacements of the matches have first
coefficients \(\beta_i/F'(\alpha_i)\), which add in the Jacobian.
The input has \(V=ev\) and \(x_E=\alpha_j+O(e^3)\). Dividing the
output by \(e\) gives the formula. Its sum is the quadratic
coefficient interpolating the matched values. It cannot vanish
since the matching \(q_i=f/b_i\) cannot be affine linear at three
distinct nonzero inputs. The other orientation follows by exchanging
the cubics and using \(t^{-1}\). Thus the finite branches have
transitive translations on their affine parts over the prime field.
On \(E_{i0}\) the ratio has a pole and on \(E_{0i}\) a zero, as one
sees from the orders \(1,-3\) of the two ordinates in equal-depth
parameters. The only exceptional components vertical there are these
mixed lines, since both finite ordinates vanish simply and both origin
ordinates have order \(-3\). The strict branch curves are already
preserved, and incidence with the fixed branch labels fixes each
mixed line. Consequently all generators preserve the main set and
permute the mixed lines.

## Connecting scalar translates on both signs

**Proposition (Signed main orbit).**
After the stated density-zero deletions the supported normal closure
is transitive on the main set for every splitting type of the cubics.
The proof occupies this and the following two sections.

Let \(\Gamma\) be the group just described on reductions, and
\(U\) the scalars equal to one on the two reduction groups on their
side, with arbitrary nonzero characteristic residues. Thus \(U\)
is supported on **all** the exceptional directions simultaneously.
Let \(N\) now denote its normal closure under \(\Gamma\). It is
transitive on the non-axis directions of each individual line in
the sense that these lie in one \(N\)-orbit. Each mixed line is
one such orbit because conjugating an element fixing all line labels
by a permutation of the lines still fixes their labels.

Put \(\mathcal B=T(\mathcal D)\). This entire signed set is in a
single \(N\)-orbit. Consider the family
\[
           \mathcal B_{u,v}=([u],[v])T(\mathcal D)
\]
for the two unit groups of scalars. We will join the family through
ordinary affine intersections. The indices can depend on \(p\).
We need no fixed finite collection of rational intersection schemes.
Factor the finite scalar action on each side into its primary components by CRT
and the characteristic action. For a component supported at \(r\)
choose the twist attaining the minimum in \(w_r\). There is a point
of \(\mathcal B\) on this twist whose specified coordinate has order
prime to \(r\). Indeed impose the subgroup of order prime to \(r\),
of index \(w_r\), on that side alone in the
[connected-kernel count (1)](HECKE_KUMMER_INFINITE.md#counting-in-cyclic-subgroups)
for the translation row. It gives
\[
                        (p+1)/w_r+O(\sqrt p)
\]
before bounded exclusions. The kernel calculation includes two.
Thus the component fixes a signed affine point of \(\mathcal B\).
The characteristic action fixes all its affine points. Along a word
in these components, successive translates of \(\mathcal B\) overlap.
Indeed for a component \(c_1\) and a previous product \(c_0\),
apply \(c_0\) to a common point of \(\mathcal B,c_1\mathcal B\).
Normality therefore puts **all** the translates in the same orbit.
For small examples with empty direction crossing see the
[overlap counts](#finite-certificate-and-scope).

For each group call an order large if it is at least \(n/\sqrt L\).
All pairs of large orders on either unit row lie in this orbit by
[the generator count](HECKE_KUMMER_UNIFORM.md#the-component-and-its-size).
The two actual cyclic subgroups have index product at most \(\sqrt x/L\),
and any choices of generators, including signs, are available by units.
The proportion excluded is \(o(1)\), by the divisor bound there.
The free set has \(p^2+O(p)\) points by summing the products of the
two group orders over the two rows, removing at most four branch
points per group and dividing by two, then adding \(O(p)\) directions.
A majority orbit of a normal subgroup is \(\Gamma\)-stable since
every translate has the same size. Denote it by \(\Omega\). In
particular it contains \(\mathcal D\), without a pole test.

In what follows a missed component means a **full** \(\Gamma\)-orbit
disjoint from \(\Omega\). It is enough to rule these out, by the
stability just proved. In particular we may use the two scalar
actions independently even when the orders are even. Reduction to
abscissae loses no generator choices, since negating one coordinate
is itself an allowed unit action.

Every ordinary pair outside \(\Omega\) has **both** orders
\(\le\sqrt x L^{1/4}\). Here are the adjustments to the
[fixed-line proof](HECKE_KUMMER_UNIFORM.md#varying-just-one-coordinate).
For any fixed nonbranch second abscissa, the two outputs under
\(T^{\pm1}\) are nonconstant rational functions of the first.
Indeed the generic output cannot be at infinity by the noncube
test there. A constant branch output would put the entire strict
input curve, geometrically of genus one, into an exceptional line,
impossible for an isomorphism. The simple-pole and affine-linear
arguments there handle other constants, including the limit on
the origin branch proved above. Interchange the sides as necessary.
Thus the two independent square roots and the upper bound (2)
there apply to each output on each possible twist, even for even
indices. For input order \(k>\sqrt x L^{1/4}\), use the actual
\(\varphi(k)/2\) abscissae of its generators. We need no lower
bound from a connected double cover on this line. Count bad
outputs on **both** twists, each input occurring upstairs for its
actual output twist. Per divisor \(j<n'/\sqrt L\) killed on that
row the loss is \(O(k/\sqrt L+\sqrt p)\), by (2). The sum for both
outputs and the bounded exclusions is \(o(\varphi(k))\). This
gives a pair of large orders as required.

In fact every non-axis part of \(E_{ij}\) with \(i,j\ne0\) is in
\(\Omega\). Geometrically it meets \(T(E_{00})\) by the
[translation row and its nine positive cell counts](HECKE_KUMMER_INFINITE.md#three-curves-over-the-exceptional-line).
At a simultaneous simple zero the limiting point is on the
corresponding exceptional line. These incidences persist in large
characteristic. The inverse image under \(T\) of \(E_{ij}\) meets
\(E_{00}\) and differs from it, so is no exceptional curve. It is
no branch curve either. Its generic point is ordinary affine and
at least one abscissa is nonconstant of bounded degree. For a rational
label there are \(p-O(1)\) available inputs. At most
\(O(m\sqrt x L^{1/4}\tau(n))=o(p)\) points on each row have small
order as above. Thus some input reaches \(\Omega\), and \(U\)
supplies the line. In particular any missed main component consists
entirely of ordinary pairs, also after changing presentation.

## Torsion tests without restrictions on the orders

We need two characteristic-zero facts. Abscissae are geometric, so
quadratic twists have no effect. We give details since the old
coprimalities at \(2,3,5,61\) no longer hold.

For either curve the odd residual representations are irreducible.
For 11 and primes at least 17 use Mazur as above. At 3 and 5 use the
trace \(-1\) at 2. At 7 and 13 use trace \(-3\) at 5 on \(E\)
and 3 at 19 on \(A\). The respective discriminants are nonsquares.
We use [Tate uniformization as in Kedlaya, Theorems 1–2 and Proposition 3](https://kskedlaya.org/18.727/tate-curve.pdf#page=5)
also at prime powers away from the residue characteristic. Explicitly
the torsion basis is a root of unity and a root of the Tate parameter
over the maximal unramified extension, where multiplicative reduction
splits. Roots of units of these orders are unramified. Taking a tame
generator on roots of a uniformizer gives an upper unipotent with
entry \( -v(j)\) times a unit. At 431 both valuations are \(-1\).
At \(61,8689\) they are \(-4\) for \(A\), with \(E\) good.

1. If \(Q\) on \(A\) has order divisible by an odd prime \(\ell\),
   its abscissa has at least \((\ell^2-1)/2\) conjugates over **any**
   \(E[a]\) field. For \(\ell\ne61,8689\) take the normal subgroups
   generated by inertia at the two exceptional primes. On \(E[a]\)
   they commute, acting only on the respective primary parts by good
   reduction. On \(A[\ell]\) each contains \(\mathrm{SL}_2\) by
   irreducibility and the transvection. Their commutator therefore
   acts transitively on nonzero vectors. For \(\ell\ge5\) use
   perfectness, or commute a diagonal with the elementary subgroups.
   For 3 the derived subgroup contains the quaternion group of order
   eight. The commutator of the two elementary matrices of entry 1
   has trace zero, and this and its conjugate by the upper elementary
   matrix square to \(-I\) and anticommute. This group acts freely
   on the eight nonzero vectors. For \(\ell=61,8689\) use inertia
   at the other prime \(l\) and raise to the order of
   \(\mathrm{GL}_2(\mathbb Z/l^{v_l(a)})\) (use 1 at level one).
   This is prime to \(\ell\), leaving a transvection fixing \(E[a]\).
   Take conjugates again. Multiply \(Q\) down to order \(\ell\)
   and divide by signs to get the bound.
2. For \(Q\) of exact order \(2^k,\ k\ge4\), there are at least
   four conjugate abscissae over the same field. Take \(\tau\)
   from inertia at 61 acting on the two-adic module of \(A\) as
   \(1+4U_0\) with \(U_0\bmod2\) a rank-one nilpotent. Take
   \(\sigma\) from a conjugate of inertia at 431 moving its kernel
   line modulo two. This is possible by the common \(S_3\) action.
   An odd power of \(\sigma\) kills its action on the 61-part of
   \(E[a]\), by the unipotent description at 431. Then
   \(\sigma\tau\sigma^{-1}\tau^{-1}\) fixes \(E[a]\) and is
   \(1+4V\) with \(V\) invertible modulo two. The two nilpotents
   with distinct kernel lines have invertible difference. Its first
   four powers give distinct vectors modulo 16 on a primitive vector
   (use \(1+4jV\bmod16\)), no two opposite even modulo four.
   This proves the assertion by multiplication down to order 16.

Conversely, an \(E\)-abscissa of degree at most two over
\(\mathbb Q(A[8])\) at a torsion point has order dividing 16.
An odd prime divisor would give at least four conjugates by inertia
at 431 raised to the eighth power, then taking conjugates on the
odd level. For \(\ell=431\) use Proposition 3 there, raising to the
eighth power still kills the action on \(A[8]\). For order at least
32 a power of two, choose the transvection line at 431 different
from the point's reduction modulo two in a torsion basis. Its eighth
power fixes \(A[8]\) and has an orbit of at least four even up to
signs, by the primitive transverse coordinate.

### Excluding small components

Suppose a missed main component has all orders at most \(Z=p^{1/8}\).
If some second order \(b\) has an odd factor or \(16\mid b\), use
the **first** output of (1). For fixed first input and output the
equation
\[
              q(q+J)=(X_1'+X_1+g)(X_1q-f)                      \tag{2}
\]
is monic quadratic in \(q\). Thus its difference is nonzero on
every lifted torsion triple of orders \(a,b,j\) of the stated kind,
by the conjugate bounds over \(E[aj]\). The same holds for all
independent generator changes. As in the
[weighted product formula](HECKE_KUMMER_ESCAPE.md#counting-bad-reductions-with-multiplicity),
there are at most \(a^2b^2j^2\) triples of bounded height for fixed
orders, and each reduction costs at least one valuation unit by
unramifiedness. At the prime one has at least
\(\varphi(a)\varphi(b)/4\) distinct inputs. Divide by this before
summing \(a,b,j\le(2x)^{1/8}\). The total exceptional log weight
is \(O(x^{7/8})\).

Otherwise every second order, including after (1), is 4 or 8,
since the component is ordinary. Use
\[
               q'(X_1q-f)=f(q+J).                               \tag{3}
\]
This is quadratic in \(X_1\) with nonzero leading coefficient.
For any characteristic-zero equality the first order therefore
divides 16. For first orders outside that list, the same height
argument applied to (3) costs \(O(x^{3/8})\) even without division
by multiplicity. For the remaining finite lists the
[finite certificate](#finite-certificate-and-scope) shows that
(3) forces both inputs to have order four and \(T\) takes the
second abscissa outside the list. This persists away from finitely
many primes, contradicting closure.

The origin correspondence \(q'=f/X_1\), excluding the three
matched roots, has no simultaneous orders \(\le p^{1/8}\)
outside density zero, using either unit twist on either side.
Indeed a characteristic-zero match is impossible for a second
order with an odd factor or divisible by 16, by the same conjugates.
At second order 4 or 8 the finite certificate applies again,
including \(X_1=\infty\). At order one use the
[nontorsion test at \(x_E=c\)](HECKE_KUMMER_BOUNDARY.md#short-orders-cannot-coincide).
Order two gives precisely the excluded roots. The homogeneous
determinant and bounded heights there give total log weight
\(O(x^{6/8})\). All height deletions here and below are on
dyadic blocks and have density zero by summation.

## Closing the main orbit

We give the changes needed in the
[rectangle argument](HECKE_KUMMER_BOUNDARY.md#collisions-on-generator-rectangles).
In particular its odd-order period argument needs a replacement.

Suppose a main component misses \(\Omega\). Its maximal coordinate
order \(H\) satisfies \(p^{1/8}<H\le\sqrt x L^{1/4}\).
Vary this coordinate through generators and apply \(T\). The
[intermediate-order bound](HECKE_KUMMER_BOUNDARY.md#a-subgroup-intersection-bound-on-the-correspondence)
applies on the fixed-line curves above, with either output and
each twist. For input order \(k=H L^{-o(1)}\) and output order
\(j\mid n\) it gives
\[
                        O((k j\gcd(j,m))^{1/3})                   \tag{4}
\]
inputs, using the whole subgroup killed by \(j\). The product of
subgroup sizes is at most \(H^2x^{1/4}/L<p^{7/5}\).
There are \(L^{o(1)}\) classes of orders and twists. Discarding
classes smaller than a tenth of the inputs divided by the number
of classes leaves both outputs simultaneously with
\(j,\gcd(j,m),m\ge H L^{-o(1)}\), as in
[the maximal order argument](HECKE_KUMMER_BOUNDARY.md#from-a-maximal-order-to-a-nearly-full-torsion-group).
Thus one prime \(\ell>x^{0.1254}\) occurs in both orders, and
in every retained class on repetition, by separation. Here
\(\ell\le x^{1/4}/L\) and
\[
 H/\ell\le B=\exp(\log x/(\log\log x)^{3/4})=L^{o(1)} .
\]
Indeed the first sweep costs only a fixed power of the divisor
and reciprocal totient bounds \(\exp(O(\log x/\log\log x))\)
and the cofactor \(\exp(\sqrt{\log x})\).

Take all \(M\ge1\) generator rectangles of this component with
both orders in \(\ell[1,B]\), using abscissae and remembering the
twist. They are disjoint and complete under the unit action. Keep
entries whose \(T\)-outputs belong to such rectangles. For each
input rectangle \(R\) let \(r_R(L_1,L_2)\) count kept entries by
the two output subgroups with twist. By (4) applied on each row,
each rectangle contributes at least \(\ell^2 L^{-o(1)}\) entries.
Bounded exclusions on each row are harmless. Cauchy–Schwarz and
the at most \(M\) possible labels give
\[
                \sum_{R,L_1,L_2}r_R(L_1,L_2)^2
                          \ge \ell^4 L^{-o(1)}.                  \tag{5}
\]

Use the regular first inputs and functions \(\psi_s(v)=P_1(s,v)/Q_1(s,v)\)
of degree \(d\le17\) in the [collision proof](HECKE_KUMMER_BOUNDARY.md#nonvanishing-for-two-inputs),
with unshifted first and depressed second abscissae. Thus
\(\psi_s(\infty)=s\). Here and just below \(s,t\) denote first
abscissae. For the upper bound count ordered pairs with equal first
output in the same input rectangle.

* For distinct regular \(s,t\), consider the determinant (7) of
  that proof on the lifted inputs of orders \(a,b\), with second
  points \(U,[k]U\). Count only **nonzero** characteristic-zero
  determinants by height. As in (9) there, the Galois-stable list
  has at most \(a^2\varphi(a)b^2\varphi(b)\) entries. This costs
  \(\ell^6 L^{o(1)}\) total log weight for fixed \(\ell\), over all
  rectangles and all allowed orders. The same bound holds for the
  number of kept inputs over all possible rectangles, by the
  first-output triple of the translation. Its polynomial is
  nonzero by the degree bound and the \(\ell\)-conjugates over
  all first torsion proved above. The specialization at a nonbranch
  first input is nonconstant by the fixed-line argument and cannot
  kill both coprime polynomials identically. Cross-multiplied
  identities hold on the entire ordinary input and output open by
  regularity, even on singular pencil members. Delete primes where
  either count exceeds \(\ell^3/L^2\) for any such \(\ell\).
  The weight is \(\ll L^{2+o(1)}\sum_{\ell\le x^{1/4}/L}\ell^3=o(x)\).
* For a **zero** determinant write \(U=W+V\) with \(W\) killed by
  \(b_0=b/\ell\) and \(V\) of order \(\ell\). Over \(E[a]\) the
  \(\ell\)-part runs through all nonzero vectors. Some common
  small part \(W_0\) occurs for at least \((\ell^2-1)/b_0^2\)
  vectors. Choose nonzero \(i,j\) of magnitude \(\le\lceil\sqrt\ell\rceil\)
  with \(j\equiv ki\bmod\ell\) by pigeonholing the multiples of
  \(k\). Put \(H_s=\psi_s\circ v\) on \(A\). The maps
  \(H_s(W_0+[i]Z), H_t([k]W_0+[j]Z)\) agree at that many points
  by writing the vectors as \([i]Z\). This exceeds the diagonal
  degree \(2d(i^2+j^2)\), so they coincide and \(j=\epsilon i\)
  with \(\epsilon=\pm1\). Hence
  \[
               H_s(Y)=H_t(Y+D),\qquad D=[\epsilon k-1]W_0 .
  \]
  Evenness makes \(2D\) a period of \(H_t\). Its period group
  has size at most \(2d\) by taking a fibre. Thus there are at
  most \(8d\) possibilities for \(D\) for fixed \(t\), and
  \(s=H_t(D)\) by evaluation at the origin. This bounds the
  number of possible **first partners**, even with two-torsion
  periods. At a fixed place each first abscissa of prime-to-\(p\)
  order has a unique torsion lift of that order. On reduction,
  for each such pair of rows and each second input there are at
  most \(d\) second partners by regularity. Thus these collisions
  cost \(O(|R|)\) per rectangle, as do the pairs with \(s=t\).

Grouping first outputs into sets of at most \(\ell B\) abscissae
and using Cauchy–Schwarz gives the upper bound
\[
           L^{o(1)}(M\ell^3+\ell^4/L^2)
\]
in (5), exactly as in the
[summed second moment](HECKE_KUMMER_BOUNDARY.md#the-second-moment-summed-over-input-rectangles).
The boundedly many excluded rows per rectangle cost \(O(M\ell^2 B^2)\)
after squaring separately. Thus \(M\ge\ell L^{-o(1)}\), forcing
at least \(\ell^3 L^{-o(1)}\) kept inputs, contrary to the deletion.
This proves transitivity of the supported normal closure on the
entire signed main set.

## The classes on an origin branch

**Proposition (Origin branch orbits).**
After removing the rational shared roots the two unit laws have
one orbit per common label, outside the stated density-zero exceptions.

Identify the two origin branches by \(q'=f/X_1\) as in
[the two boundary actions](HECKE_KUMMER_BOUNDARY.md#two-actions-on-one-boundary-line).
Remove just the shared finite branch values \(b_i\) rational over
\(\mathbb F_p\). They will be handled as mixed axes. Keep \(X_1=0,\infty\).
On this punctured line act by units in each abscissa, using
\(G_*^{-1}\) and \(G_*\) for the other description.

For each Frobenius-stable pair of distinct finite indices \(i,j\)
label a value by the quadratic character of
\[
                       (X_1-b_i)(X_1-b_j),                       \tag{6}
\]
using \(+1\) at infinity. Take two independent pairs if all three
are rational, one for a transposition and none for a three-cycle.
The analogous labels on the other side differ by the fixed
characters of \(f^2/(b_i b_j)\), by substitution. Write \(t_0=4,2,1\)
respectively for the number of labels (vectors of signs).

On each of the four groups these labels identify the quotient by
doubling. Indeed adjoining the square root in (6) on the elliptic
curve gives an étale double cover with a rational point over the
origin, since the two leading factors agree. Its half-divisor
class is the sum of the two indicated two-torsion points, hence
nonzero. With the chosen point as origin the cover is an isogeny,
so the test is a character with kernel its image on rational
points, of index two by the equal point counts. Products give
the corresponding remaining pair up to squares. This proves
independence and exhausts the quotient by the rational two-torsion
count. In particular both actions preserve the common label.

We show that each label is one orbit. Use the same genus-two
normalization \(C\) for any two unit twists as in the boundary proof.
For prescribed cyclic subgroups of large orders \(k_i\), indices
\(b'_i\), and generators with compatible labels, the number of
points on \(C\) giving generators of both subgroups is
\[
 \frac{t_0(p+1)}{b'_1 b'_2}
          \prod_i\frac{\varphi(k_i)}{k_i}
       +O(2^{\omega(k_1)+\omega(k_2)}\sqrt p).                   \tag{7}
\]
Here is the component check. In the full product of the two
Frobenius-minus-identity covers the geometric monodromy is a
subgroup of the two finite point groups' product. Its annihilator
under characters consists of the dual isogeny classes pulling
back trivially on \(C\), as in the
[component argument](HECKE_KUMMER_UNIFORM.md#varying-just-one-coordinate).
Both projections of these classes are killed by two, by diagonal
push-pull. Neither side alone has a kernel, since the degree-two
map from \(C\) to that elliptic curve is ramified and cannot
factor through an étale double cover. Thus the annihilator has
order at most \(t_0\). The paired characters from (6) are trivial
geometrically on pullback, since the functions differ by a constant
times a square. They give order \(t_0\). The arithmetic coset is
exactly the one with the stated constant offsets, by evaluating
at one ordinary rational point of \(C\), available by Hasse–Weil.
Indeed the Frobenius displacement on a rational fibre is the pair
of image points modulo geometric monodromy and is constant there
in the quotient, since the deck group is constant abelian.

Consequently any product coset of subgroups lying entirely in
this compatible coset has count \(t_0(p+1)\) times its ambient
fraction, up to \(O(\sqrt p)\). Quotient the full cover by the
product subgroup and translate the fibre condition by the specified
rational representatives. The \(t_0\) components are then rational
by the displacement calculation. Sum the étale Hasse–Weil bounds
and divide by the degree. To obtain (7), prescribe odd coefficients
in each even cyclic subgroup and use inclusion-exclusion at odd
primes only. Every coset used stays in the compatible label since
twice the cyclic group is in twice the ambient group. For odd order
the label in that description is trivial. This also proves the
single-input generator estimate with main term
\((p+1)\varphi(k)/\#B(\mathbb F_p)\) for either opposite twist,
since the single projection has full monodromy. For arbitrary
subgroup conditions the upper bound with at most \(t_0\)
components suffices.

On each twist each label has a large representative, by taking a
generator on the odd part of the exponent and any required two-part,
whose loss is at most \(L^{1/4}\). Formula (7) connects all large
values of a given label, since \(b'_1 b'_2\le\sqrt x/L\).
Every order \(>\sqrt x L^{1/4}\) connects to a large value by
the single-input estimate and the same small-output subtraction
as on the fixed lines. An orbit missing these references has
maximal order \(H\) in either description between \(p^{1/8}\)
and \(\sqrt x L^{1/4}\) by the origin torsion test. Apply (4)
in both directions on \(C\), with full generator sets. This gives
\(\ell L^{-o(1)}\) distinct values with both orders in
\(\ell[1,B]\) for the same \(\ell\), by first taking one retained
output and then sweeping back. As in the
[boundary height sum](HECKE_KUMMER_BOUNDARY.md#intermediate-orders-cannot-form-a-boundary-orbit),
the determinant is nonzero for all these lifts by the
\(\ell\)-conjugates. The weight after division by multiplicity is
\(\ll L^{o(1)}\sum_{\ell\le x^{1/4}/L}\ell^3=o(x)\). Discarding
these primes proves the assertion. This argument allows the two
twist signs in the two descriptions to vary independently.

## From exceptional-place approximation to whole main disks

In what follows take any finite list from \(S\). Work in the
closure of rational chart points at the indicated finite places.
A fixed rational map is applied on its domain to approximants before
taking limits. Chart density suffices on any available open product.
We give some details for starting from individual rational points.

At the two old places, for each twist and each factor the formal
subgroup is a copy of \(\mathbb Z_l\), \(l=61,8689\), with finite quotient
of exponent dividing
\[
           D_0=8608\cdot173760\cdot60\cdot64\cdot8772
                      \cdot4\cdot62\cdot8690\cdot8688
\]
by the [all-twist tables](HECKE_KUMMER_PERMUTATIONS.md#keeping-three-cores-during-the-zero-construction).
Use the anti-invariant formal subgroup over a ramified extension
when needed. We have \((D_0,61\cdot8689)=1\). On each formal coset
multiplication by \(D_0\) runs bijectively through the formal
subgroup. The invariant is constant on a product of such cosets
on a fixed twist because the formal subgroups are divisible by two and
the [symbol formula (11)](HECKE_KUMMER_BRAUER_DEPTH.md#the-brauermanin-set)
uses only the two Kummer classes.

For every compatible choice of twists and formal cosets choose
one rational chart point by the exceptional-place theorem with
all four \(D_0\)-multiples primitive in the formal subgroups.
These are nonempty open conditions on the lifts, unaffected by
a simultaneous change of sign when choosing the local lift.
Only finitely many starting points are needed. Independent scalars
\(1+D_0 j\) on the factors vary these lifts densely throughout
the corresponding cosets by CRT in \(j\) at the two old primes.
Thus this finite supply suffices for **all** old chart targets.
Remove the finitely many primes where any chosen point fails to
have ordinary affine reduction with both ordinates units.
We do not impose coprimality of the new orders to old moduli.

For clarity, the following are the local uses of supported words.

* Scalar conjugators realizing a local unit action can be taken
  odd and units on all other selected groups and characteristics
  and at the old pair on every twist. Use CRT with the prescribed
  active residues, imposing only invertibility at additional primes.
  Such scalars biject the local resolutions. On local lifts they
  are group automorphisms of each compact twist group, with inverse
  approached by integer scalars inverse on finite quotients.
  Only centres map to centres on local points, and at centres the
  odd formal series with nonzero linear terms lift to the blowup
  and quotient. In particular there is no indeterminacy at a
  starting point, even if an intermediate point lies on a branch.
  Near the exceptional line, in coordinates \(h_1^2,h_2/h_1\)
  of odd parameters, convergence of returning or inverse scalars
  follows also by using formal logarithms on a sufficiently small
  ball. On the line the ratio simply scales. These facts apply
  at the old places as well. On rational points the maps are
  defined at these inputs, since the noncentral quotient is étale
  and at a centre the linear map is invertible in characteristic
  zero. On the new reduction disks the corresponding unit maps
  are disk bijections. To retain chart approximants one may first
  perturb a starting rational point by independent return multiples,
  Zariski dense even in an arbitrarily small such neighborhood
  since both coordinates are nontorsion.
* At \(p\) a central scalar in \(U\) can be realized with arbitrary
  unit digits at \(p\), returning at all smaller selected places
  and the old pair to any precision. Prescribe 1 modulo the active
  orders and the smaller orders on its side, and use powers of
  the smaller and old characteristics for returns. Their moduli
  omit \(p\). Use units on all larger groups. Lift the conjugator
  first, then undo it by the actual inverse isomorphisms and inverse
  scalar approximations in reverse order. Thus an \(N\)-word has
  the required reduction and bijects its disk at \(p\), with
  arbitrarily accurate returns below. At larger places every
  such word preserves the main set and each mixed line as a union
  of disks, since the central letter still fixes line labels there.
  Its action at larger places can be nontrivial.
* Consequently from a product of single whole disks on any
  selection of main sets and mixed lines one can fill the product
  of the respective unions, preserving old targets. Process in
  decreasing order, taking preimages at the already filled larger
  places **after** choosing each word. Smaller places return in the
  limit. The same applies to a final segment with arbitrary smaller
  places held fixed. This is the
  [tail argument](HECKE_KUMMER_BOUNDARY.md#restoring-a-tail-of-cores)
  with the signed transitivity proved above. Fixed finite depths
  suffice at each approximation, so no simultaneous inverse limit
  of words is required.

Start at one of the finite rational points, temporarily fixing
its old pair. At the largest prime move its reduction by supported
words to \(T\) of a direction with both abscissa derivatives units
and ordinary image. There are only boundedly many exclusions.
As in the [digit calculation](HECKE_KUMMER_UNIFORM.md#local-lifting)
use \(T[1+pc]_A T^{-1}\), prescribing the central letter modulo
\(p^2\) and separately returning on reduction orders. This adds
\(pcs\) modulo \(p^2\) to \(s\) at the direction, with the transverse
coordinate fixed. Both translated slopes are units. Avoid at most
two choices of \(c\bmod p\) to make both reduction-order multiples
primitive. Independent central scalar digits then fill the entire
disk. The return requirements below do not constrain these digits.
The supported words fill its main set. Repeat downward, taking
preimages in larger main sets. Equivalently, on each active disk
these operations take any lift into any prescribed open by a
finite word, while lower places return within any prescribed
neighborhood. This proves the product assertion at the chosen
starting point.

Finally use the old scalars \(1+D_0j\) described above, requiring
only units at all new **characteristics** and waiting on the
non-axis disks at \(E_{00}\) everywhere. These disks as a collection
admit preimages regardless of the residue group orders. Restore
all main sets by the tail argument. We have obtained \(Y\) times
all the main disks.

## Opening the mixed lines

The [gluing cubic (2)](HECKE_KUMMER_TRACE.md#a-pencil-through-the-two-gluing)
has base \(s=z/(X_1q-f)\), \(k=s^2/634^3\), with
\(z^2=F(x_E)H(u)\). Write \(L_x\) for its line class and use
\[
           N_i(R)=R+4i[3R-L_x],\qquad i\in\mathbb Z .             \tag{8}
\]
On each smooth fibre this has linear part \(1+12i\).
We use a fixed open of the base on which the surface is the smooth
projective cubic family. To see the identification, the parameter
defines a morphism on the resolution. Resolve any pencil base points by
successive point blowups over the algebraic closure. A general
strict fibre has genus one by the birational cubic model, and
self-intersection zero. Adjunction gives intersection zero with
the new canonical divisor. That divisor is an effective sum of
all exceptional curves with positive coefficients, and a final
base-point blowup would give a horizontal exceptional curve.
Thus there were no base points. The generic smooth projective
curves are isomorphic by birationality, and the isomorphism spreads
out after shrinking the base and excluding finitely many primes.
Take the open inside \(s\ne0,\infty\), so no fixed branch is met.

Each \(E_{i0}\) with \(i\ne0\) is a section, going to
\(R_i=(b_i,1/b_i)\) in the cubic coordinates \(X_1,W\).
Indeed in equal-depth parameters at a finite root and an origin
the numerator \(z\) is a unit times \(h_1/h_2^3\) to leading
order and the denominator a unit times \(1/h_2^2\). Thus the
restriction to the exceptional line is linear in \(h_1/h_2\)
with nonzero coefficient. Formula (1) exchanges this section
with the other orientation, preserving \(s\) with the chosen lift.
In particular there are at most six mixed points on a good fibre.

There are more than six available images of each \(R_i\) even
requiring \(1+12j\) invertible on the finite Jacobian group.
Indeed the order of \(4[3R_i-L_x]\) on the generic fibre exceeds
30. Specialize at 61 with \(s=1,\ b=23\) in the
[nodal calculation](HECKE_KUMMER_TRACE.md#moving-the-originclose-demand).
The section reduces to the very same smooth point \((b,1/b)\).
In the group of order 62 the fourth multiple has order dividing
31 and is nonzero, since \(N_1\) gives first coordinate 29.
The smooth specialization of the chord law there therefore
excludes orders 1 through 30. Conjugacy gives this for all three
sections. Shrink the fixed open to exclude equality for those
thirty multiples, also in all large characteristics. For the other
orientation one may use \(G_*^{-1}N_jG_*\) throughout the step.

At an active prime choose a base value in this open. For order
\(d>30\) of the indicated fourth multiple there are at least
\(\varphi(d)>6\) residues \(j\bmod d\) for which \(1+12j\) is a
unit modulo \(d\), by prime factorization. The inequality follows
also by listing \(d\) with \(\varphi(d)\le6\), all at most 18.
Choose one sending the mixed section to the main set. It lifts
so that \(1+12j\) is a unit on that fibre group and at any further
finite list of primes. The map we apply **towards** the section
is \(N_i\) with
\[
                 j+(1+12j)i\equiv0 \pmod{d}.
\]
It sends that main reduction back to the section. Its linear
part is invertible modulo \(d\), and we can make it a unit at
every additional required prime by CRT. On any chosen smooth
residue fibre require it prime to the Jacobian order and the
characteristic. It then permutes the reductions of that fibre
and bijects whole surface disks, by using the base parameter
and the étale fibre map. No permutation of singular fibres is used.

Here are the simultaneous choices. Add primes allowing mixed
lines one at a time. Previously added primes already have every
free disk, the remaining ones all main disks. To obtain any
specified product of main or individual mixed sets after a step,
it suffices to obtain **one disk in each** simultaneously, by
supported restoration. For a required new mixed line use the
preceding construction. At each other new place choose any good
base value, before choosing the integer \(i\). At an already
enlarged place any requested mixed output has a point on that
fibre and its preimage is free. For a main output we can arrange
both input and output main by avoiding at most twelve points on
a fibre of size \(p+1+O(\sqrt p)\). These statements also hold
in the graph-conjugated orientation.

At the old pair use dense chart targets on smooth gluing fibres.
Require \(1+12i\) to be a unit at both characteristics and on
the two finite Jacobian quotients by open pro-\(l\) subgroups.
To find preimages in \(Y\), approximate the inverse at these
targets by \(N_j\) with \(i+(1+12i)j\) divisible by the respective
finite orders times increasing characteristic powers. Every such
image belongs to \(Y\) by the old density theorem, continuity and
application of the rational map to approximants. Take limits on
the compact fibres, or use their group laws. The same reasoning
applies after graph conjugation. Thus the product assertion before
the step supplies all preimages needed. This completes the induction
and gives \(Y\) times the product of **all free disks**.

## Changing the class by a conic and a line

**Proposition (Power map on the origin branch).**
On the punctured branch the gluing operations connect each label
to every label by disk bijections for all sufficiently large primes.

On the branch \(q=\infty\), put \(a=X_1\) and avoid \(0,\infty,b_i\).
The gluing pencil supplies a third action, which is essential when
the unit actions preserve several labels. For \(i>0\) the action of
(8) on this branch is
\[
                     a\longmapsto a^{1+12i}/f^{4i}.              \tag{9}
\]
If input and output avoid the indicated values and \(p\nmid 1+12i\),
this bijects the **whole input disk onto the output disk**.
We prove the assertion uniformly in \(i\), since merely spreading
out each fixed rational map would not suffice.

Use base parameter \(t=1/s\) at infinity. Multiply the
[gluing equation (2)](HECKE_KUMMER_TRACE.md#a-pencil-through-the-two-gluing)
by \(634^3t^2\) and homogenize in \([X_1:W:Z]\).
The special cubic is \(Z(Z^2-X_1W)=0\), a conic and its secant.
Write \(C(a)=[a:1/a:1]\), \(L(v)=[v:1:0]\) for smooth points.
The three points \(L(q_j)\) are on every fibre because the
homogeneous cubic term at infinity is
\(X_1^3+hX_1^2 W+gf X_1 W^2+f^2W^3\). Their sum represents
\(L_x\). The coordinates \(a,t\) identify the surface and cubic
family near the stated branch points. Indeed \(1/q\) is determined
near zero by
\[
             (1/q)(X_1-f/q)^2
              =634^3t^2 F(x_E)(1+h/q+gf/q^2+f^2/q^3)
\]
with unit derivative in \(1/q\). The numerator coordinate of the
double cover divided by \(q^2\) is \(t\) times a unit there by
\(z=s(X_1q-f)\). Conversely the conic equation has unit derivative
in \(W\). Thus the identification extends over the whole disks by
the implicit function theorem and the generic formulas.

Join the moving input \(R\) to \(L(q_j)\), with residual \(R_j\).
On reduction it is \(C(-q_j/a)\), since the line through
\(C(a),C(b)\) meets the line at infinity at \(L(-ab)\).
Summing the three chord relations gives
\[
              \sum_j(R-R_j)=6R-2L_x=2[3R-L_x].
\]
Translation of a conic point \(Y\) by \(R-R_j\) is implemented
by joining \(Y,R\), then joining their residual to \(R_j\).
The first residual is on the line and the second on the conic.
This multiplies the conic coordinate by \(a/(-q_j/a)\).
All these residuals are smooth and the joining lines are never
components, even for equal conic inputs when one takes the tangent.
In families the same chords are regular there. For coalescing
points use \(X_1\) as local parameter and divide the \(W\)-difference
by the parameter difference. For distinct points the line is
regular, and dividing its binary cubic by the two known linear
factors leaves a nonzero linear form on reduction. These operations
can be performed over the unramified splitting ring and the product
descends by the generic identity. The three translations together
multiply by \(a^6/f^2\), since \(\prod q_j=-f^2\). Iterate this
three-step operation \(2i\) times with **the original** \(R,R_j\)
fixed. Every intermediate conic coordinate stays nonzero and
finite. This proves (9) with regular integral formulas at every
step. The parameter \(t\) is unchanged and the derivative along
the conic is a unit under the stated condition, proving the disk
assertion by Hensel. For the other orientation conjugate by \(G_*\).

For each large \(p\) take a prime \(\lambda\ge5\) not dividing
\(p-1\) with \(\lambda=O(\log p)\). Such a prime exists by
\(\sum_{\ell\le y}\log\ell\sim y\). Put \(n=\lambda^2=1+12i_0\).
For **any** input and output labels there is a nonzero \(a\)
with these labels at \(a\) and \(a^n/f^{4i_0}\), avoiding the
finite branch values on both sides. Indeed the at most four
quadratic tests (6) on these two arguments have independent
geometric squareclasses. Any nonempty combination of the output
tests has odd multiplicity on the roots of at least one polynomial
\(a^n-f^{4i_0}b_j\), which has \(n>3\) simple roots disjoint
from the other such sets. The input tests cannot cancel all of
them. The input tests alone are independent by their root pairs.
Adjoin the square roots twisted by representatives of the desired
signs. The resulting geometrically connected cover has bounded
degree and genus \(O(n)\) by Riemann–Hurwitz. Hasse–Weil gives
\(p+1+O(n\sqrt p)\) points, more than the \(O(n)\) exclusions.
This proves the assertion including the transposition case.

The residue action just chosen is unchanged for \(i\equiv i_0
\bmod p-1\). Since \((n,p-1)=1\) we can take \(i>0\) in that
class with \(1+12i\) prime to **any** additional finite list of
primes, including \(p\). This freedom will allow arbitrary fibre
orders at previously completed primes.

## Full factors in increasing order

At an active prime assume every earlier prime already has its
**entire** local factor available, and every later prime has all
free disks. The old pair \(Y\) is retained throughout. We prove
the product with the full active factor, taking the union over
active requirements **before** proceeding. This order matters.
No simultaneous independence of the permutations on the branch
curves is assumed.

First one can obtain either axis disk of any rational exceptional
line. Use the [axis construction](HECKE_KUMMER_BOUNDARY.md#entering-one-axis-at-a-time)
translated to the two local torsion centres. For a dense chart
target the two odd parameters over the common extension have
positive valuations differing by an integer \(d\ge1\). Divide
the deeper formal logarithm by a multiplier of valuation \(d\)
at the active prime, leaving the other coordinate alone. Its
preimage has equal depths, so lies in a free direction disk.
The scalar is odd, preserving the torsion representatives, and
the formal isometry holds also at valuation \(1/2\).
Use \(p^d\) times an integer chosen by CRT to return at the old
pair and to be a unit at all other selected characteristics
and on earlier orders. The latter is possible because their
prime divisors are below \(p\). Take preimages at earlier places.
At each later place wait in non-axis directions, preserved as a
collection even if \(p\) divides an ordinary order. For a desired
main set use \(E_{00}\), and for a desired mixed line use that
line. Restore these unions by supported words with all smaller
places held fixed. This supplies whole axis disks by closure.

On a branch with a finite fixed root, start at an axis with the
surviving abscissa a finite root, available by matching. Powers
of \(T\) cover all finite values by the translation formula, and
the infinite value is another axis. These powers admit preimages
on the old pair and earlier full factors and permute the later
free set. Indeed any rational automorphism preserves \(Y\) as a
set, by density at the old pair and continuity in both directions.

On an origin branch the removed roots are themselves axes. On the
remaining line start from the axis over the pair of origins.
The two unit laws fill its entire label, by the boundary result.
Every word here can use simultaneous units, which admit preimages
at earlier places and preserve the later free set. At the old pair
they preserve \(Y\) in both directions by the formal-coset argument
and oddness, also under graph conjugation.

To obtain another label use (9) on a disk of the available label
with output in the desired one. Fix dense targets on smooth gluing
fibres at the earlier places and old pair, in the chosen orientation.
When lifting \(i_0\) require the linear part to be a unit at all
these characteristics and on the finite Jacobian quotients at
these targets, exactly as for (8). This gives preimages at all
of them, using **full factors** at the earlier good primes. It
requires no regularity of (9) at the nodes of their special fibres.
At each later place choose a good gluing fibre and include the
Jacobian order and characteristic in the same list. For each
desired main or mixed set there take a whole output disk on that
fibre. Its preimage is free. After (9) restore the later unions
by supported words, fixing smaller places in the limit. The two
unit laws at the active prime now fill the desired label. This
proves the induction for all orientations.

All uses of a smooth-fibre restriction at earlier places cost
only a proper closed subset on the local surface. At any fixed
finite precision choose the targets there first, then the integer
and preimages, and use continuity. The product obtained is the
closure of rational chart points at the finite places. Finally
the [real and infinitude argument](HECKE_KUMMER_LOCALIZATION.md#precision-real-points-and-infinitude)
inside these finite opens changes the real sign if needed and
supplies infinitely many twists with both coordinates nontorsion.
This proves the theorem.

## Finite certificate and scope

Run with PARI/GP 2.15.4 from the repository root.

    gp -qf -s 128M research/arithmetic/hecke-slice-profiles/replay/kummer_density_431.gp

The [checker](hecke-slice-profiles/replay/kummer_density_431.gp)
reads the [direction formulas](hecke-slice-profiles/replay/kummer_infinite_431.gp).
For the following primes the translated abscissae retain degree
18, have no nonzero direction poles and the nonzero ratio pencils
are smooth. Thus the original crossing is empty. The next columns
count ordinary translated directions modulo the sign, followed by
witnesses for the primary components, in increasing order of the
primes dividing the product of the two orders on the indicated side.

| prime | rational roots of \(F\) | plus, minus | first witnesses | second witnesses |
|---:|---:|---:|---:|---:|
| 173 | 0 | 54, 32 | 14, 32, 54 | 13, 32, 54 |
| 101 | 1 | 19, 30 | 28, 4, 19, 30 | 27, 30, 19 |
| 307 | 3 | 71, 78 | 5, 78, 78, 71 | 12, 78, 71 |

For each such prime divisor \(r\) a witness has coordinate of
order prime to \(r\) on a row attaining the minimum in \(w_r\).
Count both rows for ties. For example at 307 the first orders are
312 and 304, so the first counts are for \(2,3,13,19\).
The order condition fixes both signed lifts. These examples test
the overlaps alone, without asserting the large-prime conclusion
at these small primes.

The torsion test uses the good prime 1315697. In shifted coordinates the two cubics
for abscissa multiplication are \(X_1J+f,P(q)\), as a constant
twist does not affect duplication. Pull back the finite branch
roots successively by duplication. The abscissae of exact order
\(2^j\) for \(j\ge2\) number \(6\cdot4^{j-2}\), each double in
the pulled-back numerator. The full counts of distinct roots
verify splitting and exhaustion. Reduction identifies these lists
with the geometric lists by prime-to-characteristic torsion.
For the 126 first abscissae of orders 4 through 16 (powers of two)
and 30 second abscissae of orders 4 and 8, no origin match occurs,
and \(q'=0\) is also absent. In (3) a vanishing denominator would
force \(X_1J+f=0\), excluded. Exactly twelve pairs have \(q'\)
in the second list. All are order four on both sides. The checker
verifies smoothness and computes \(T\) by the three chords with
ratio \(P(q)/(X_1J+f)\), obtaining both outputs off the lists.
An equality in characteristic zero would specialize to one of
these tests. Conversely the finitely many nonzero algebraic
differences stay nonzero away from finitely many primes. Thus a
single splitting reduction suffices for these exclusions.

As a check on (9), at the split prime 307 take \(i=1\).
Ordering the characters of the pairs 12 and 13 as
\(++,-+,+-,--\) with the roots ordered as in the checker, the
counts from input rows to output columns are
\[
  \begin{pmatrix}24&17&17&16\\18&18&19&21\\
                  17&22&16&19\\15&17&24&20\end{pmatrix}.
\]
The check compares two rounds of conic chords with the power
formula on all 306 nonzero values before deleting branch hits.
This is a finite illustration of the label change.

The internal run passed these counts and the trace and modulus
tests. Require all output lines without GP errors and the final pass message. Requiring eleven pairs or reversing the second-output test
caused rejection. The [direction and template](HECKE_KUMMER_UNIFORM.md#replay),
[graph](HECKE_KUMMER_ESCAPE.md#evidence-and-scope) and
[gluing](HECKE_KUMMER_TRACE.md#exact-check) checks also passed
internally, as did the [exceptional-place checks](HECKE_KUMMER_FOUR.md#conclusion-and-checks)
with PARI/GP 2.15.4 and Python 3.12.3 with assertions. Changing
exponent 13 to 12 in the conic comparison also caused rejection.
The estimates, geometric and local arguments and
applications of imported results are written proofs. Independent
review and replay remain open. No bound on the omitted primes
beyond density zero, finite set of global generators, or control
at every omitted place is asserted.
