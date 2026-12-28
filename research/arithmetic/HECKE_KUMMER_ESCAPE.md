# Escaping small orders on the 431 Kummer surface

Write \(X=\operatorname{Kum}(E\times A)\) for the pair of conductors
\(431,228442499\). Use the two prime sets \(S_i\), the old regions
\(Y^i\), the core, its sign quotient and the direction orbit \(C_p\)
from [the uniform theorem](HECKE_KUMMER_UNIFORM.md). The old regions
can include the enlargement for mixed ramification there. At a new
prime write \(N_{B,\pm}(p)\) for the orders of the two unit reductions
of \(B=E,A\). Write \(N(p)\) for the product of the four orders.
For an integer \(a>0\) put
\[
             a[R]=\prod_{\ell\mid R}\ell^{v_\ell(a)}
\]
with \(\ell\) prime. A prime occurring just once in \(R\)
reserves its **whole** primary part in \(a\).

**Theorem (Full local factors with shared orders).**
There are an absolute \(\eta>0\) and subsets \(S_i^*\subset S_i\)
of the same positive natural densities as \(S_i\) with the following
property. Take any finite increasing list from one \(S_i^*\). At each
member \(p\) put
\[
 R= R_0\prod_{q<p\ {\rm in\ the\ list}}qN(q),\qquad
 R_0=61\cdot8689\cdot8608\cdot173760\cdot60\cdot64\cdot8772
                 \cdot4\cdot62\cdot8690\cdot8688.
\]
If at every step
\[
                    N_{B,\pm}(p)[R]\le p^\eta
                    \quad(B=E,A,\ \text{both signs}),             \tag{1}
\]
rational chart points approximate the whole product
\[
             Y^i\times X(\mathbb R)\times\prod_p X(\mathbb Q_p)
\]
on infinitely many distinct common twists of positive rank on both
sides. Every singleton works. After **any fixed** such list, a relative
density one of \(S_i^*\) works as the next full factor. One may also
retain the [uniform regions](HECKE_KUMMER_UNIFORM.md#separation-and-precision)
at any finite selection of larger primes in \(S_i^*\).

Thus the same fixed divisors may recur indefinitely. The size of the
list is unrestricted, but (1) costs density zero for an infinite list,
as proved below. The [one-sided boundary result](#an-unconditional-simultaneous-boundary-case)
applies on the entire positive-density sets without (1). The
[boundary and collision argument](HECKE_KUMMER_BOUNDARY.md) gives simultaneous
full factors on subsets of the same positive densities without Dedekind ERH.

Two different escape arguments are useful. The first uses just
translations and units. The second proves the full-factor theorem
by going **backwards** through nonunits. Enlarging cyclic subgroups
this way supplies the two long rows of inputs needed for an incidence
estimate. The upper bound on the missed orders alone would not give
these rows.

## A lower bound using only the original moves

**Proposition (Small torsion exclusion).**
After a density-zero deletion, included in \(S_i^*\), every affine
pair with both orders at most \(Z\) admits independent unit scalings
followed by one \(T\) that either reaches a direction or gives first
coordinate order above \(Z\). Here
\[
 Z=x^{1/7}\exp(-\log x/\sqrt{\log\log x})
\]
on \(x\le p<2x\), \(x\) dyadic. In particular any orbit disjoint
from the directions has maximum coordinate order between \(p^{1/7-o(1)}\) and \(p^{1/2+o(1)}\).

### The torsion obstruction

For a fixed finite first abscissa \(x_0\) with \(F(x_0)\ne0\), the
first abscissa of \(T(x_0,v)\) has degree at most 17 in \(v\) and is
nonconstant in characteristic zero. In the
[three-chord formula](HECKE_KUMMER_INFINITE.md#three-curves-over-the-exceptional-line)
use \(R=(x,v)\) in place of \(I\) and \(\rho=G(v)/F(x)\), now
writing \(x\) for the variable abscissa.
Over the generic \(x\), the residual point \(U\) of the fixed line
\(D_2D_3\) has homogeneous coordinates of degree at most 3 in \(v\).
For \(W\) on \(RD_1\) use the binary cubic on that line. Its mixed
coefficients of types \(R^2D_1,RD_1^2\) give the residual combination
of \(R,D_1\). Each has degree at most 3 since the first and last
homogeneous coordinates of \(R\) are independent of \(v\).
Thus \(W\) has degree at most 4. In the last chord, the two mixed
coefficients times their respective vectors have degree at most
\(3+2\cdot3+2\cdot4=17\). These computations take place generically
where \(U,W\) are distinct, since \(R\) varies on the
generic member while \(U\) is fixed. Descent and cancellation give
coprime polynomials \(P,Q\) over \(\mathbb Q\) for the first output
\(P(x,v)/Q(x,v)\). Specialization cannot increase the degree and
cannot kill both polynomials identically.

For nonconstancy, a generic output at infinity would require
\(G(v)/F(x_0)\) to be a cube. A constant first output at a root
would leave only constant root pairs, impossible since the three
inputs over generic \(\rho\) have distinct outputs and the output
would be constant on the irreducible parameter line. Any other
constant forces \(G(v')\) to be a nonzero constant times \(G(v)\).
The unique pole and the coefficients of the depressed cubic give
\(v'=v\). At \(v=\infty\), scale the second abscissa by
\(\rho^{-1/3}\). The smooth limit is \(V^3=F(x)\), the matches become
collinear and translation reduces to the identity. Thus the constant
first output is \(x_0\). A fixed point makes the class of translation
zero generically, contrary to its nonconstant affine direction row.
The same reasoning works in large characteristic with the indicated
nonbranch input, and with the sides exchanged.

Take two finite \(E\)-torsion abscissae \(x_0,x_1\) of orders prime
to \(2\cdot61\), and a finite \(A\)-torsion abscissa \(v_0\) of order
prime to 30. Then
\[
                  P(x_0,v_0)-x_1 Q(x_0,v_0)\ne0.                 \tag{2}
\]
Indeed let \(\ell\ge7\) divide the second order. The action on
\(A[\ell]\) is irreducible. For 7 and 13 use the trace 3 at 19
and discriminant \(-67\), nonsquare modulo both. For 11 and every
prime at least 17, [Mazur, Corollary 4.4, p. 145](https://www.math.columbia.edu/~goldfeld/Mazur-Goldfeld1978.pdf#page=17)
would give potentially good reduction at 61 from a rational
\(\ell\)-isogeny. But the [two reductions at 61](HECKE_KUMMER_BRAUER_DEPTH.md#the-conductors-431-and-228442499)
are good for \(E\) and multiplicative with \(j\)-valuation \(-4\)
for \(A\). By [Kedlaya, Proposition 3](https://kskedlaya.org/18.727/tate-curve.pdf#page=5)
inertia there gives a transvection on \(A[\ell]\), even for
\(\ell=61\). It fixes all the prime-to-61 torsion of \(E\).
So do its global conjugates, two of which have different fixed
lines by irreducibility. Their powers give both elementary subgroups
in a basis of these lines. Consequently the group fixing that
\(E\)-torsion is transitive on the nonzero \(\ell\)-torsion of \(A\).
Multiplying the point above \(v_0\) down to exact order \(\ell\)
shows that \(v_0\) has at least \((\ell^2-1)/2\ge24\) conjugates
over the two first abscissae. This exceeds the degree in (2).

### Counting bad reductions with multiplicity

The coprimality hypotheses of (2) hold on the unit rows by the old moduli in
the [two templates](HECKE_KUMMER_UNIFORM.md#two-frobenius-conditions).
At good \(p\) lift torsion of the given prime-to-\(p\) orders over
an algebraic closure, using the finite étale torsion groups. The
twist disappears on taking abscissae. A finite input and finite
output of the translation satisfy the cross-multiplied identity
modulo \(p\) by regularity on the smooth family, including where a
chosen chord or denominator fails. We take integral coefficients in
(2) and omit the finitely many bad characteristics for these models.

For input orders \(a,b\le Z\) and first output order \(j\le Z\),
sum over triples of exact orders \(a,b,j\) satisfying the coprimality
conditions. Their number is at most \(a^2 b^2 j^2\). The nonzero
numbers in (2) have absolutely bounded logarithmic height. Indeed
duplication on either abscissa line is a fixed degree-four morphism,
so the height changes from \(h\) to \(4h+O(1)\) by the homogeneous
forms and their resultant. Iteration on a preperiodic orbit bounds
\(h\), and evaluation of the fixed polynomial preserves boundedness.

For each rational prime fix one place of \(\overline{\mathbb Q}\)
above it. Count all triples vanishing there modulo \(p\), with weight
\(\log p\). In a finite Galois field containing the triples, the sum
of their positive valuations, normalized by \(v(p)=1\), is independent
of the place over \(p\) by Galois symmetry. Its sum weighted by \(\log p\)
over primes is \(O(a^2 b^2 j^2)\) by averaging over places with
local degrees and using the product formula. Each counted triple
costs at least one unit of valuation since the torsion of all three
orders is unramified at the primes counted.

If every scaled input stays affine with first output order at most
\(Z\), there are \(\varphi(a)\varphi(b)/4\) distinct input abscissa
pairs at the chosen place, by independent unit lifting, hence at
least that many triples across \(j\). Dividing **before** summing over
\(a,b\) bounds the total exceptional prime weight by
\[
 \ll\left(\sum_{a\le Z}a^2/\varphi(a)\right)^2\sum_{j\le Z}j^2
       \ll Z^7 .
\]
For the last estimate expand \(a/\varphi(a)\) as the sum of
\(1/\varphi(d)\) over squarefree \(d\mid a\) and use convergence of
\(\prod_\ell(1+1/(\ell(\ell-1)))\). This gives \(o(x/\log x)\)
exceptional primes on the indicated interval. It rules out a whole
small invariant component, without requiring that every translate
of every small input have large order.

## The second presentation of the surface

Use \(c=c_0,f,q,J,\lambda,d,X=x-\lambda\) from the
[graph pencil](HECKE_KUMMER_UNIFORM.md#the-graph-and-its-local-inverse-calculation),
writing \(X\) for the fibre coordinate just in this calculation.
The abscissae in another copy of the original Kummer model are
\[
 z=\lambda+\frac{F(\lambda)}{d X}=\frac qd-x-c,\qquad
 q'=\frac fd=M_x(q),\qquad
 M_x=\begin{pmatrix}f&fJ(x)\\x-c&-f\end{pmatrix}.                 \tag{3}
\]
Indeed \(d=(q(x-c)-f)/(q+J(x))\). In the monic model of the graph
pencil the abscissa is \(w=634^3 F(\lambda)^2/X\) and the three
roots are \(634^3 d F(\lambda)(\alpha_i-\lambda)\).
Consequently the right side is
\((634^3 d F(\lambda))^3F(z)\). In the second presentation the
other cubic is \(634^3 f^2 F(\lambda)/d^3\), by the
[quartic identity](HECKE_KUMMER_BRAUER_DEPTH.md#the-conductors-431-and-228442499).
The ratio of the two double-cover equations is a square, with
square root \(634^3 d^3 F(\lambda)/f\) for the monic right side
divided by the new Kummer right side. This gives a rational lift
\(G_*\) of (3), with the choice of sign immaterial. The inverse
has the same abscissa formulas. In fact
\(x=\lambda+F(\lambda)/(d(z-\lambda))\) and
\(q=d(z+x+c)=(f+dJ(z))/(z-\lambda)\).
Thus graph multiplication with origin at \(X=0\) is ordinary
multiplication on the new first factor.

The birational map and its inverse are regular on the smooth
projective K3 surface. On a common resolution in characteristic
zero the pullbacks of the two nowhere vanishing two-forms are
proportional and vanish precisely on the respective exceptional
curves. Hence each morphism contracts the other's exceptional
fibres, giving descent in both directions by normality. Spreading
out discards only finitely many primes. In particular these maps
biject residue disks. On the two origin curves they exchange the
curves by \(q'=f/(x-c)\) when \(q=\infty\), and \(z=c+f/q\)
when \(x=\infty\), by taking generic limits in (3). They commute
with the sign involution by the double-cover formula.

### Incidences

For \(x\) on a fixed unit twist, \(M_x\) has determinant
\(-fF(x)\) of constant nonzero square class. If needed, left
multiply the matrices by a fixed dilation \(J_0\) of nonsquare
determinant, otherwise take \(J_0=1\). Rescale to determinant one
and call the resulting set \(\mathcal S\) for any selected
abscissae. Its size is the number of inputs \(x\), by the first
column of (3). A coset of a proper subgroup of
\(\mathrm{SL}_2(\mathbb F_p)\) contains at most 60 of these matrices.
Here are details of the argument adapted from
[Goel, v2, §5](https://hexagonmath.org/pdf/2612.04117v2).

If the subgroup order is divisible by \(p\), it fixes a point,
since unipotents with two distinct fixed points generate the
whole group. Otherwise a nontrivial projective image of order
\(n\) has cyclic point stabilizers over the algebraic closure.
For the orbits with nontrivial stabilizer sizes \(a_j\), counting
fixed points of nonidentity elements gives
\(\sum_j(1-1/a_j)=2-2/n\). Two orbits give fixed points. With three
the sizes are \(2,2,a\) or \(2,3,a\) with \(a\le5\) in the latter
case. Thus there is an orbit of size at most two or \(n\le60\).
A coset in the first case sends one argument into a set of at
most two points. For every fixed finite argument \(q\), (3) is
nonconstant in \(x\) of degree at most two by its quadratic
numerator and at most linear denominator. At infinity it is
\(f/(x-c)\). This proves the claimed bound, including the trivial
projective image.

Use [Bourgain, Proposition 1, (2)–(6)](https://www.numdam.org/item/10.1016/j.crma.2012.09.011.pdf#page=2)
with \(\varepsilon=1/4,\ r=4\), and decrease its saving
\(\delta>0\) to at most \(1/2\). Whenever
\(1\ll |U|<p^{3/4},\ |U|<|\mathcal S|^4\) and \(|\mathcal S|\)
tends to infinity, the number of triples with
\(q,J_0 M_x(q)\in U\subset\mathbb F_p\) is
\[
                         <|\mathcal S|\, |U|^{1-\delta}.          \tag{4}
\]
Indeed the point equation is exactly (5) there and 60 is eventually
less than \(|\mathcal S|^{3/4}\).

### What units alone give

In each unit group write \(m\mid n\) for the invariant factors in
increasing order. Fix \(0<\eta<\delta/200\).
**Proposition (Unit escape in two presentations).**
If all four \(m\le p^\eta\), the units and translations **in the two
presentations together** connect the whole core at sufficiently
large primes of \(S_i^*\). To see this, identify the two copies of
the core by (3). The complement on the resolved special fibre
consists exactly of the two origin curves, axes included, by
irreducibility. The two large orbits meet since each occupies a
proportion tending to one. In a component disjoint from them take
the maximum \(h\) of all coordinate orders in both presentations.
There are no directions in either copy there, so
\(p^{1/8}< h\le p^{1/2+o(1)}\) by small torsion exclusion and
[the fixed-line bound](HECKE_KUMMER_UNIFORM.md#varying-just-one-coordinate).

Vary the entry of order \(h\) through its generators and apply \(T\).
The two output functions have bounded degree and are nonconstant by
the fixed-line argument (valid for either sign of the translation).
There are at most \(k m\) elements killed by \(k\mid n\).
Thus the number of possible abscissae of order below
\(h p^{-2\eta}\) in any one group is at most
\(h p^{-\eta}\tau(n)=o(\varphi(h))\). Both output orders can
therefore be made at least \(h p^{-2\eta}\) together. Take their
independent generator sets in this presentation. Each supplies
at least \(h p^{-2\eta-o(1)}\) abscissae. Apply (4) with the first
set indexing the matrices and with \(U\) all second abscissae of
order at most \(h\) on either twist together with their dilates
by \(J_0\). Its size is at most \(h p^{\eta+o(1)}\), so both size
conditions hold. For each matrix all but boundedly many second
inputs contribute, since the other presentation is in the same
component. But
\[
             (h p^{\eta+o(1)})^{1-\delta}
                       =o(h p^{-2\eta-o(1)}).
\]
This is impossible. The argument works in either starting copy
by the inverse formula. [Duke's theorem applied to fixed twists](HECKE_KUMMER_BOUNDARY.md#the-four-invariant-factors)
supplies all four bounds outside density zero using Dedekind ERH.
Transitivity for \(T\) and units in the original copy alone does not follow.

## Allowing nonunits

The following estimates avoid imposing a small-invariant-factor
condition on the primes. Write
\[
        e=\prod_{\ell\mid m}\ell^{v_\ell(n)}.
\]
Outside a density-zero set, for all four groups,
\[
                           me\le p^{1/2+\eta}.                   \tag{5}
\]
Indeed on \([x,2x)\), for fixed \(m\ll\sqrt x\) there are
\(x^{o(1)}\) possible \(b=me\le 4x\) supported on the primes of
\(m\), uniformly. For every fixed \(\epsilon>0\) the count is
bounded by \((4x)^\epsilon\prod_{\ell\mid m}(1-\ell^{-\epsilon})^{-1}\),
and the product is \(x^{o(1)}\) by \(\omega(m)=o(\log x)\).
For the signed trace \(a\), \(m\mid p-1,\ a\equiv2\bmod m\)
and \(p\equiv a-1\bmod b\), by the Weil pairing and group order.
There are \(O(\sqrt x/m)\) trace choices and \(O(x/b)\)
possibilities per trace. Summing for \(b>x^{1/2+\eta}\) gives
\(O(x^{1-\eta+o(1)})\) exceptions. This replaces the lower cutoff
on prime divisors of \(m\) in the [earlier size estimates](HECKE_KUMMER_INFINITE.md#two-size-estimates).

We also delete the primes failing (1) with \(R=R_0\). In fact
for **each fixed** \(R\) this failure set has density zero.
For a fixed \(\ell\mid R\), use the compact image on the
\(\ell\)-adic Tate module. Each locus \(\det(1\pm g)=0\) has Haar
measure zero. Here is a proof requiring no index estimate. If the
closed locus had positive measure, sufficiently small translates
would have a common point for any fixed finite number of translates.
Indeed approximate the locus from outside by its congruence
neighborhoods of decreasing measure and translate within a
sufficiently deep kernel. Take the four right translates testing
\(gD^j,\ 0\le j\le3\), where \(D\) is a positive power of a fixed
good Frobenius away from \(\ell\), in that kernel. The sequence
\[
           1\pm\operatorname{tr}(gD^j)+\det(g)\det(D)^j
\]
is annihilated by the shift polynomial
\((t-1)\det(tI-D)(t-\det D)\). Four initial zeros imply all
zeros. Applying just \(\det(tI-D)(t-\det D)\) to the sequence
instead leaves the nonzero constant \(\det(I-D)(1-\det D)\)
by the Frobenius absolute values. This contradiction proves the
assertion. [Chebotarev at each fixed level](sources/lenstra-chebotarev-density-notes.pdf#page=3)
bounds the upper density for unbounded required valuations by the
measures of these neighborhoods, tending to zero. A finite union
suffices since a product over a fixed set of primes exceeding
\(p^\eta\) requires at least one exponent tending to infinity.
This proves the assertion about the next prime. Define \(S_i^*\)
using only the fixed deletions above and a sufficiently large
lower cutoff, independently of any later list.

### Two stages of preimages

Fix \(p,R\) as in the theorem. Temporarily call a scalar allowed
if prime to \(Rp\). On one group \(B\) of size \(N=mn\), every
target reduction \(P\), including the origin, is an allowed multiple
of a point of order
\[
                     k\ \ge\ \frac{N}{e\,N[R]}
                      \ \gg\ m p^{1/2-2\eta}.                    \tag{6}
\]
At reserved primes take its actual component. At each other prime
enlarge its cyclic subgroup to one maximal under inclusion. A
generator lies outside \(\ell B_\ell\) and hence has order at
least \(\ell^{v_\ell(m)}\) on a noncyclic primary group. On a
cyclic primary group it generates the whole group. The lost index
is at most \(e\) away from \(R\). This proves (6) by (1),(5).
All generators of the chosen subgroup work by CRT. If requiring
the scalar to equal 1 on the reserved part, keep that part of the
preimage fixed. Even then there are at least
\(k p^{-\eta-o(1)}/2\) abscissae, by the totient bound on the other
parts. These bounds are uniform in \(R\).

Let \(H=p^{1/2+o(1)}\) be the explicit threshold
\(\sqrt{x}L^{1/4}\) of the uniform fixed-line bound.
A target on a unit row with at least one of the chosen orders
\(k>H\) is an allowed scalar image of an affine point in \(C_p\).
Both preimage coordinates are nonzero by (6). The assertion also
covers a target with precisely one origin. For a target with both
orders \(k\le H\), both groups of that row have \(m\le p^{3\eta}\)
by (6). Vary the two preimages independently. This gives a rectangle
with each side of size at least \(p^{1/2-3\eta-o(1)}\).

Apply (3) to this rectangle. For each first abscissa at most a
bounded number of second inputs need be omitted. Indeed the
denominator of \(d\) and its numerator have no simultaneous zero
since \(F(x)\ne0\), \(x-\lambda=F(x)/(q+J(x))\), and
\(F(\lambda)\ne0\) at finite rational \(\lambda\).
Away from the poles the new pair is affine on a unit row.
If no output had a preimage with an order above \(H\) in this
second presentation, all the output second abscissae would have
order at most \(H\) in groups with \(m\le p^{3\eta}\).
Take for \(U\) all such second abscissae and their \(J_0\)-dilates,
**including** the inputs, which satisfy the same bounds. Then
\[
      p^{1/2-3\eta-o(1)}\le |U|\le p^{1/2+3\eta+o(1)}
\]
by summing \(jm\) over \(j\mid n,\ j\le H\) on each eligible twist.
Both size conditions of (4) hold, but its bound per matrix on
average is \(o(p^{1/2-3\eta-o(1)})\), a contradiction. So one
output is accessible in the second presentation by a single scalar
pair from its large orbit. Undo (3) and apply the first scalar pair.

In summary, any unit target with at most one origin needs at most
one pair of allowed multipliers in the second presentation and
one in the first, starting on a large orbit in the appropriate
presentation. The proof uses no independence of orders across
twists. The enlargement (6) is the substitute here for the shears
in [Goel, §§4–5](https://hexagonmath.org/pdf/2612.04117v2).
It works for preimages, which explains the distinction between
reachability and equality of permutation orbits.

## Simultaneous precision and protection

We justify the simultaneous assertion on the closure of rational
chart points at finitely many finite places. Write \(\mathcal C_p\)
for **all** disks of the large orbit with both signs and
\(\mathcal C'_p=G_*^{-1}\mathcal C_p\).
These sets have an entire disk in common for large \(p\), since
each omits \(o(p^2)\) points of the resolved reduction of size
\(p^2+O(p)\). We use the following consequences of
[the supported lifting argument](HECKE_KUMMER_UNIFORM.md#local-lifting).

* Given the product of non-axis direction disks at a tail of
  larger primes, one can restore the product of the
  \(\mathcal C_q\) there, keeping arbitrary smaller inputs fixed
  in the limit. Process the tail in decreasing order. The central
  scalar at \(q\) returns on both reduction groups and to any
  precision at smaller places since all prime factors of the
  smaller orders are smaller than \(q\). Lift any conjugator to
  simultaneous units and undo it with inverse unit approximations.
  At already restored larger primes take preimages in
  \(\mathcal C_r\), which every such word bijects. This also
  works from a product of single whole disks in the large orbits,
  by the supported alternating and sign actions and disk bijections.
* This argument can include the active prime as the smallest
  member. To change to the second presentation, restrict each
  participating prime to a common disk of \(\mathcal C_q,\mathcal C'_q\),
  apply \(G_*\), restore the large orbits, then undo \(G_*\).
  At smaller places use the same maps in succession with the
  supported returns between them. The original targets there
  return in the limit. Thus a product of large orbits can be
  changed to the second presentation or back, simultaneously.
  The tail alone can change presentations with the active
  prime now held fixed.
* In these returns the old inputs may be on either of the
  stated old regions, or their images under \(G_*\). The
  [all-twist moduli](HECKE_KUMMER_PERMUTATIONS.md#keeping-three-cores-during-the-zero-construction)
  divide powers of \(R_0\). As in the supported lifting argument,
  work on dense chart opens for the finite conjugators, avoiding
  their intermediate exceptional sets, and approximate inverses
  on the finite elliptic quotients and formal groups. The
  old regions are used on their open parts, and smaller new
  constraints here are full factors or open disks. For any
  fixed word the excluded sets are proper by dominance. Shrink
  neighborhoods of inputs on its domain and pass to closure
  afterwards. These arguments apply also inside a temporary
  change of presentation. No invariance of an old region under
  \(G_*\) is needed.

Begin with the full product of \(\mathcal C_p\) given by the
[simultaneous local regions theorem](HECKE_KUMMER_UNIFORM.md).
Upgrade the desired primes to full factors in **increasing** order.
During a scalar step at \(p\), prescribe the required action modulo
the active target row orders, taking the multiplier 1 on their reserved parts
as allowed in (6). Impose 1 modulo increasing powers of \(R\).
These are compatible congruences, also in the second presentation.
Take units at \(p\) and at every larger selected characteristic,
possible since all active order factors are strictly less than
\(p\). This works too with a prescribed power of \(p\) at the
active place when needed for unequal formal valuations.

At larger primes, wait in non-axis direction disks **in the
presentation of that step**. Their union is mapped bijectively
onto itself, even if the scalar kills entire ordinary groups there.
Restore the large orbits at those primes by the first bullet
while holding the active output fixed. For the two-stage construction
restrict to common disks and apply \(G_*\) everywhere, then restore
the active and larger orbits in those coordinates. Keep the
transformed smaller targets fixed, carry out the scalar step and
restore that tail there, then undo \(G_*\) everywhere. Now change
the tail alone back to the original large orbits by the second
bullet. The active disk remains available. Do the final scalar
step and restore the tail again. For a one-stage construction
only this last step is needed.

At the active prime a scalar prime to \(p\) maps a whole specified
elliptic residue coset onto the coset of its image by the formal
group law. This includes a single origin as output, where the
other coordinate keeps the simultaneous sign quotient étale.
Choose signs in the preimages for the prescribed lift. Thus these
steps supply entire disks, even when the map on reductions is
many-to-one. At both-formal targets use the equal-valuation
direction disks, dividing the deeper formal coordinate by a power
of \(p\) first, as in the
[unequal-valuation argument](HECKE_KUMMER_UNIFORM.md#unequal-formal-valuations).
The forward scalar with that valuation can return at all smaller
places and preserve the waiting directions. This includes ramified
twists by inertia and irreducibility. Chart density gives the full
factor. The induction now repeats. For any larger primes left at
the end one can restore the entire uniform regions by their
unequal-valuation argument, with returns also at all the completed
smaller factors. The [real and infinitude arguments](HECKE_KUMMER_LOCALIZATION.md#precision-real-points-and-infinitude)
inside finite opens complete the proof.

### An unconditional simultaneous boundary case

**Proposition (One boundary orientation).**
Even without (1), at **any** finite subset of \(S_i^*\) one can
specify arbitrary one-origin disks with the **same killed side**
and either unit twist at each of those places, retaining
\(\mathcal C_q\) at every other specified prime of \(S_i^*\).
This assertion includes arbitrarily short surviving orders.
Process the boundary places in decreasing order. At \(p\) take
a preimage in the desired unit row with an element of order \(n\)
on the side to be killed, and the prescribed other reduction.
This is in \(\mathcal C_p\) since \(n\gg p^{3/4}\) by the uniform
invariant-factor bound. Multiply on that side by a multiple of \(n\)
returning at the old regions using the **original side-specific**
moduli of the templates. Take the other multiplier 1. This is a
unit at the active and larger characteristics. At already treated
larger primes it bijects the formal group on the killed side and
leaves the survivor alone.

Before making any moves fix the unit row of each boundary target
and the corresponding \(n_p=n\) on the killed side. Choose the
multiples of \(n_p\) above to have valuation exactly \(v_q(n_p)\)
at every selected characteristic \(q\), by CRT on the additional
factor. At every waiting place arrange **in advance** that the
surviving formal coordinate is deeper than the other by
\[
           \sum_{p>q\ {\rm to\ be\ killed}} v_q(n_p).
\]
Here the names of the two sides are retained even at a place
destined for a core target. The uniform regions supply these
inputs simultaneously. For example start with depth one on
the side to be multiplied and use the square twist. Each kill
at \(p>q\) adds exactly \(v_q(n_p)\) to the depth on the
multiplied side. This follows
by the formal logarithm on \(q\mathbb Z_q\). Keep the whole
annuli at the resulting depths. A unit part of the scalar just
permutes an annulus.

In detail, process **all** selected places in decreasing order,
including those with only a core requirement. At the active
place the depths now agree. Only one lift in a direction disk
is needed. The [digit and permutation argument](HECKE_KUMMER_UNIFORM.md#local-lifting)
supplies all core disks from that lift, with returns on smaller
places and at the old pair. This avoids any need to divide a
shallow formal point by a nonunit. For a core requirement leave
the entire core orbit available. Otherwise kill as above, keeping
every surviving disk on the fixed unit row available. At previously
completed larger places the supported words admit preimages.
They preserve the core orbit and the specified union of one-origin
disks. For the latter, \(T^{\pm1}\) preserve the surviving
abscissa by the [smooth scaled limit](HECKE_KUMMER_PERMUTATIONS.md#inserting-9491),
and unit scalars permute the nonzero reductions on that twist.

A later kill preserves those larger boundary disks, but may
collapse the larger **core** orbits. For these use only direction
disks during the kill, which is a unit at their characteristics,
then restore the core orbits by decreasing supported words, with
returns at smaller places and preimages at larger completed
boundary places as just proved. This proves the simultaneous
assertion. The real factor and infinitude follow as before.

### Limitation of the shared-order bound

**Proposition (Density cost of reserving orders).**
A positive-density result needs more than (1), even though (1)
allows any fixed common factors. Indeed each selected \(p\) has
a prime divisor \(\ell_p\) of \(N_{E,+}(p)\) absent from all
earlier orders, by Hasse and \(\eta<1\). These primes are distinct.
For \(p\le x\), at most \(\pi(\epsilon x)\) of the labels can be
at most \(\epsilon x\). A larger label forces \(N_{E,+}(p)\) to
have boundedly many distinct prime factors in terms of \(\epsilon\).
Such \(p\) have relative density zero. In fact the
[independent residual tests](HECKE_KUMMER_INFINITE.md#density-limitation)
give a divergent sum of probabilities of divisibility by their
test primes. On finite lists the variance of the count is at most
its mean by independence. Chebotarev and Chebyshev's inequality,
then letting the mean tend to infinity, give the assertion.
Let \(\epsilon\) decrease to zero.

The supported alternating group protects waiting core disks by
moving through directions. It does not by itself protect an
opposite boundary target. On the two origin curves all unit
conjugators preserve the orientation and the central direction
action with residues 1 on the elliptic groups fixes both curves.
If the surviving reduction is outside \(\ell B(\mathbb F_q)\),
a subsequent scalar divisible by \(\ell\) on that side has no
preimage there. The [two boundary actions](HECKE_KUMMER_BOUNDARY.md#whole-disks-and-opposite-orientations)
avoid this limitation without Dedekind ERH. They enter through an
axis using the active characteristic, which is invertible on
all earlier groups, then move the survivor by units.

## Evidence and scope

Run with PARI/GP 2.15.4 from the repository root.

    gp -q -f < research/arithmetic/hecke-slice-profiles/replay/kummer_escape_431.gp

The [exact check](hecke-slice-profiles/replay/kummer_escape_431.gp)
uses independent rational variables for the graph parameter and
first abscissa. It verifies (3), its inverse, the determinant,
the monic scaling, the square ratio of the original and new
surface equations and the two discriminant tests. The internal
run printed the terminal success message without errors. Reversing
the sign of the centre in the first output failed the monic
abscissa check. The [uniform replay](HECKE_KUMMER_UNIFORM.md#replay)
also passed here, including both templates and local orientations.
The height and incidence bounds, the subgroup enlargements, the
local lifting and the density arguments are written proofs. Independent
review and replay remain open.
