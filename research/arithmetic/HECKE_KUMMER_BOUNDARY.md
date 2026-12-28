# Simultaneous full local factors for the 431 Kummer surface

Let \(X=\operatorname{Kum}(E\times A)\) for the
[curves of conductors 431 and 228442499](HECKE_KUMMER_BRAUER_DEPTH.md#the-conductors-431-and-228442499).
Use the [two families and old regions](HECKE_KUMMER_UNIFORM.md)
\(S_i,Y^i\), including the [mixed ramified enlargement](HECKE_KUMMER_UNIFORM.md#a-second-pencil-and-the-mixed-ramified-regions)
for \(i=0\). Thus \(Y^1\) is the full nonzero Brauer diagonal at
61 and 8689. On the zero diagonal \(Y^0\) specifies only the regions
proved there.

**Theorem (Simultaneous full factors at positive density).**
Using Dedekind ERH, for each \(i=0,1\) there is a subset
\(P_i\subset S_i\) of the same positive natural density among primes
such that every basic open meeting
\[
        Y^i\times X(\mathbb R)\times\prod_{p\in P_i}X(\mathbb Q_p)
\]
contains rational chart points on infinitely many distinct common
quadratic twists of positive rank on both sides. The set \(P_i\)
is fixed before choosing the finitely many places and the precisions.

The proof enters the boundary through the exceptional line at the two
origins. At the active prime \(p\) a power of \(p\) puts a direction
into an axis disk. On the origin curve through that axis we can move
the reduction anywhere using two elliptic group laws. The second law
comes from exchanging the origin curves. Their common abscissae form
a genus-two correspondence, which lets us bound how many short orders
can stay short under the exchange. Processing primes in increasing
order makes the power of \(p\) invertible at all earlier places.
We keep whole unions of disks there and take preimages. This avoids
both a simultaneous permutation theorem on the boundary and the
[density cost of reserving orders](HECKE_KUMMER_ESCAPE.md#limitation-of-the-shared-order-bound).

## The four invariant factors

**Proposition (Simultaneous small factors).**
Under Dedekind ERH, for any fixed positive function \(g(p)\to\infty\),
outside a set of primes of natural density zero all four groups
\(E_\pm(\mathbb F_p),A_\pm(\mathbb F_p)\) have smaller invariant
factor at most \(g(p)\). The signs denote the two unit twist classes.

For a fixed rational elliptic curve \(B\) write \(m\mid n\) for the two
invariant factors at a good prime. Apply
[Duke, Theorem 1 and the non-CM argument on p. 4](https://www.math.ucla.edu/~wdduke/preprints/almost.pdf#page=2)
with \(f=g/2\). For almost all primes \(n>2p/g(p)\), so
\[
             m=\#B(\mathbb F_p)/n
                <(1+p^{-1/2})^2g(p)/2<g(p)
\]
for large \(p\). Duke uses GRH for the Dedekind zeta functions of the
division fields in the non-CM case. Both curves have nonintegral
\(j\) at 431, unchanged under twisting. We use the repository's
[imported ERH statement](../foundations/extended-geometry/CM_NEWTON_MOVING_SQUARECLASS_SIEVES.md#arithmetic-inputs-and-their-scope),
[Theorem 1.1 at the pinned revision](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/paper.pdf).
This covers every number field. The pinned PDF has Git blob
`6d405a2fb3399f6a47c2b7ce703a712a78b405cd`. We checked the statement
and application, without a local replay of the ERH proof.

Choose \(r\) distinct odd rational primes \(d_j\). Apply the fixed
curve result to \(E,A\) and to both twists by each \(d_j\).
This costs only a finite union of density-zero exceptions. Away
from the finitely many bad or ramified primes, if any \(d_j\) is a
nonsquare modulo \(p\), that one twist supplies the minus class for
both curves. The remaining primes split completely in the compositum
of the \(\mathbb Q(\sqrt{d_j})\), of degree \(2^r\) by independence
of the squareclasses. By [Chebotarev](sources/lenstra-chebotarev-density-notes.pdf#page=3)
the upper prime density of failure is at most \(2^{-r}\) for every
fixed \(r\). Now let \(r\) tend to infinity. This argument makes no
uniform estimate in a varying twist.

Take \(g(p)=\log p\) and start with the refined sets \(S_i^*\) of
[the escape theorem](HECKE_KUMMER_ESCAPE.md). Discard these exceptions,
the density-zero set in the short-order argument below, and sufficiently
small primes. These are the sets \(P_i\). In particular all four
\(m\le p^\eta\) for the fixed \(\eta>0\) in
[unit escape](HECKE_KUMMER_ESCAPE.md#what-units-alone-give).
Thus on the sign quotient the entire core is connected by units and
translations in the two presentations.

## Two actions on one boundary line

Use \(q=(u-75313433/10144)/634,\ c=-19321/2536,\ f=F(c)\),
where \(F(x)=x^3-139x-634\). The two origin curves are disjoint
on the resolution. Each is a projective line, with the origin of the
surviving factor marking its point on the exceptional line, called
its axis. By irreducibility of the cubics these two lines account for
the entire complement of the core on rational reductions. On the line
with \(E\) surviving, use \(x\). The [graph isomorphism \(G_*\)](HECKE_KUMMER_ESCAPE.md#the-second-presentation-of-the-surface)
carries this line to the one with \(A\) surviving, by
\[
                  q'=\frac{f}{x-c}.                              \tag{1}
\]
The reverse formula is \(x=c+f/q'\). We identify the two lines by
(1) just for describing their actions. Their axes correspond to
\(x=\infty,c\), respectively. We may act by \(E\)-multiplication
in \(x\) and by \(A\)-multiplication in \(q'\), the latter conjugated
back by \(G_*\). On the other orientation the roles reverse.

For either abscissa, every non-axis value has lifts \(\{\pm P\}\)
on exactly one unit twist of that factor. Its order is the order
of \(P\), and the axis has order one in its own description. For
each choice of the two signs, **independently**, take the smooth
projective normalization \(C\) of the fibre product of the two
elliptic double covers of this line. Denote the two elliptic curves
over the residue field by \(B_1,B_2\), and the projections by \(u_i\).
By the [quartic identity](HECKE_KUMMER_BRAUER_DEPTH.md#the-conductors-431-and-228442499)
the two branch sets consist of the three roots of \(F\) and
respectively \(\infty,c\). Hence the extensions are geometrically
independent, giving a degree-four cover with five branch values,
each of inertia order two. Riemann–Hurwitz gives genus two. The
projections have degree two. In \(B_1\times B_2\) the image cycle
is the pullback of a projective-line diagonal, of bidegree \((2,2)\).
Indeed it is generically reduced and normalization has degree one
onto the image. These facts apply for all sufficiently large primes.

## A subgroup intersection bound on the correspondence

**Lemma (Intermediate orders).**
Work over \(\overline{\mathbb F}_p\) on this correspondence.
For finite subgroups \(K_i\subset B_i\) of sizes \(h_i\le h\),
\(1\le h\le p^{3/5}\), we have
\[
       \#\{t\in C:u_1(t)\in K_1,\ u_2(t)\in K_2\}
                       \ll h^{2/3}.                              \tag{2}
\]
The constant is uniform in the groups, the twists and the prime.

We give an auxiliary-function proof. For comparison, the
[corollary of Mattarei, p. 774](https://arxiv.org/pdf/math/0511339#page=2)
gives the \(2/3\) exponent for subgroups of the multiplicative group
in a Fermat equation, after division by the number of lifts in the
nonzero coordinates. Here we must prove nonvanishing for maps to
two elliptic quotients.

It suffices to treat large \(h=\max h_i\), with \(h_1=h\) after
interchange. If \(h_2\le h^{2/3}\), the second projection suffices.
Otherwise put \(D_i=B_i/K_i\) and let \(g_i:C\to D_i\) be \(u_i\)
followed by the quotient isogeny. It has degree \(2h_i\).
Write \(g=(g_1,g_2)\) and \(\Gamma\) for its graph in
\(V=C\times D_1\times D_2\). We seek many zeros of a function on
\(\Gamma\) above \(g=0\). Set
\[
       b=\lfloor h^{1/3}/2\rfloor,\qquad a=b^2,\qquad
       L=\lfloor b^2/16\rfloor .
\]
Let \(H_0,H_1,H_2\) denote the pullbacks of individual points on
the three factors, taking the last two away from the origins.
Use the space of rational functions with poles bounded by
\(M=aH_0+bH_1+bH_2\).

Choose a nonzero regular differential on \(C\) and let \(\partial\)
be its dual rational vector field. Its poles have divisor \(J\)
of degree two and it has no zeros. Translate in the last two
factors by \(g(t)\), writing \(\Phi(t,y)=(t,y+g(t))\).
The pushforward \(v=\Phi_*(\partial,0,0)\) is tangent to \(\Gamma\).
Its vertical terms are invariant vector fields with coefficients
obtained by evaluating pullbacks of invariant differentials on
\(\partial\). Thus all poles are bounded by the pullback of \(J\),
also denoted \(J\).

### Nonvanishing on the graph

No nonzero section of \(\mathcal O_V(M)\) vanishes identically
on \(\Gamma\). Suppose otherwise and choose an integral component
\(Z\) of its zero divisor containing \(\Gamma\). First suppose
\(v\) is not generically tangent to \(Z\). Differentiating a local
equation of \(Z\) modulo that equation gives a nonzero section of
\(\mathcal O_Z(Z+J)\). The local derivatives glue since the term
from differentiating a change of trivialization vanishes on \(Z\).
Its zero divisor contains \(\Gamma\), by tangency to the graph
at its generic point. Intersecting with \(H_1\) gives
\[
      2h\le Z\cdot(Z+J)\cdot H_1
             \le M\cdot(M+J)\cdot H_1=2ab+2b<2h .
\]
For the middle inequality write the original zero divisor as \(eZ+W\)
with \(W\) effective and not containing \(Z\). Then
\(Z\cdot W\cdot H_1\ge0\), so
\(Z^2\cdot H_1\le Z\cdot M\cdot H_1/e\le M^2\cdot H_1\)
by nefness of the point pullbacks. The term with \(J\) is
bounded in the same way.

In the tangent case \(\Phi^{-1}Z\) is invariant under \(\partial\)
on the first factor. Its degree on \(C\times\{y\}\) for generic
\(y\in D_1\times D_2\) is at most
\[
                    a+2b(h_1+h_2)<p,
\]
by pulling back the full zero divisor and using \(h\le p^{3/5}\).
If it dominates \(D_1\times D_2\), the geometric generic fibre
is a nonempty divisor on \(C\) disjoint from the fixed poles of
\(\partial\). Indeed \(Z\) dominates \(C\) since it contains the
graph, so its transformed fibre at each pole has dimension at
most one and misses generic \(y\). The differential ideal condition
holds off those poles
by integrality and persists on the geometric generic fibre, with
the extended constants held fixed. Each multiplicity there is
divisible by \(p\), since differentiating a local equation of
order \(j\) drops its order by one if \(p\nmid j\). This contradicts
the degree bound.

It follows by dimension that \(\Phi^{-1}Z=C\times W_0\) for an
integral curve \(W_0\subset D_1\times D_2\). The degree of **\(Z\)**
on a generic constant section \(C\times\{y\}\) now equals the
intersection of \(W_0\) with the cycle of \(y-g(t)\).
By the diagonal description above, pushing forward by the product
isogeny gives, up to numerical equivalence,
\[
           2h_1[D_1\times\{0\}]+2h_2[\{0\}\times D_2].
\]
Translation and negation preserve this class. At least one of the
projections of \(W_0\) is nonconstant. Thus the degree is at least
\(2\min h_i>a\), whereas the original zero divisor has degree \(a\)
on that section. This proves nonvanishing.

### Imposing multiplicity

By Riemann–Roch and the product basis the space has dimension
\((a-1)b^2\). Impose the identities
\[
                (v^j R)(t,0,0)=0\qquad (0\le j<L)
\]
on a function \(R\) in it. On \(C\) each left side has poles
bounded by \(aH_0+j(J+H_0+\operatorname{supp}J)\), with \(H_0\)
here viewed as a point of \(C\). In fact a base differentiation
increases an existing pole by at most one plus the pole order
of \(\partial\), and the vertical coefficients have poles only
in \(J\). Differentiating in an elliptic factor introduces no
new pole locations there. The identities thus cost at most
\(\sum_{j<L}(a+5j+1)<(a-1)b^2\) linear conditions for large \(h\).
Take a nonzero solution. Its restriction to the graph is nonzero
by the preceding argument, with pole degree at most
\(a+2b(h_1+h_2)\). Wherever \(g(t)=0\), except at \(H_0\) or
the poles of \(\partial\), it has multiplicity at least \(L\)
since \(v\) restricts to \(\partial\) and \(L<p\).
Dividing the pole degree by \(L\) and adding the bounded exceptions
proves (2).

## Transitivity on an origin curve

**Proposition (Boundary permutations).**
At each \(p\in P_i\), the two actions in (1) generate a transitive
group on the \(p+1\) boundary values of either orientation.
This holds even requiring the integer multipliers to be \(1\bmod D\)
for \(D=R_0\) in the [shared-order theorem](HECKE_KUMMER_ESCAPE.md).
Use units at \(p\) and on the two reduction groups of the side
being multiplied. No assertion about all permutations is needed.

For a point of order \(k\) the available multiples are precisely
the generators with coefficient \(1\bmod d\), \(d=\gcd(k,D)\).
Indeed the two congruences are compatible and we may avoid all
additional prime divisors by CRT. The same holds if units are
required at any fixed finite list of other places and on their
groups. The set has \(\varphi(k)/\varphi(d)\) points, hence at
least \(\varphi(k)/(2D)\) abscissae. Throughout this proof the
orders of all groups are odd, prime to \(p\), and comparable to
\(p\), by the [templates](HECKE_KUMMER_UNIFORM.md#two-frobenius-conditions).
We use \(\tau(n)=p^{o(1)}\) and \(k/\varphi(k)=p^{o(1)}\)
uniformly for integers of size \(O(p)\).

### Long orders meet

On each twist of each side take one generator of a cyclic subgroup
of order \(n\), the exponent, as a reference. Since \(m\le\log p\)
we have \(n\gg p/\log p\). Every value of order \(k>p^{3/5}\)
on one side is connected to either reference on the other side.

Indeed consider its own cyclic subgroup and the chosen reference
subgroup on the other side. Write \(k_j,b_j\) for their orders and
indices and \(d_j=\gcd(k_j,D)\). Count points of the appropriate
\(C\) whose projections are generators with the prescribed
congruences relative to the two chosen generators. The count is
\[
  \frac{p+1}{b_1 b_2}
      \prod_{j=1}^2\frac{\varphi(k_j)}{k_j\varphi(d_j)}
          +O\!\left(2^{\omega(k_1)+\omega(k_2)}\sqrt p\right).    \tag{3}
\]
To justify this use the [subgroup count](HECKE_KUMMER_INFINITE.md#counting-in-cyclic-subgroups).
The two pullbacks to the Jacobian followed by the two pushforwards
give diagonal multiplication by two. The mixed terms vanish since
the involution negating one projection fixes the other and a
homomorphism of abelian varieties killed by two is zero. Hence the
sum of pullbacks is injective on the required odd torsion, so the
étale covers there are geometrically connected. The same estimate
holds for each coset by translating the maps by rational points,
which does not change the pullbacks on degree-zero classes.
In a cyclic group, the allowed coefficients belong to
\(1+d_j\mathbb Z\) and must avoid zero modulo each prime of
\(k_j\) not dividing \(d_j\). Inclusion-exclusion uses only cosets
of subgroups, with fraction
\(d_j^{-1}\prod_{\ell\mid k_j,\ \ell\nmid d_j}(1-1/\ell)\),
as in (3). The index product is \(O(p^{2/5}\log p)\), so the
main term dominates. We can omit the bounded branch locus. A
common value connects the two generator sets. This also connects
all references, so all long values belong to one orbit.

### Short orders cannot coincide

Outside a density-zero set there is no value with both orders
at most \(p^{1/8}\), including the two possible axes. We check the
characteristic-zero obstruction first. The \(E\)-order is prime to
\(2\cdot61\) and the \(A\)-order prime to 30 by the templates.
If the latter is greater than one, the
[inertia argument at 61](HECKE_KUMMER_ESCAPE.md#the-torsion-obstruction)
gives at least 24 conjugates of its abscissa over the \(E\)-torsion
field of the prescribed order. In detail, for any prime \(\ell\)
of that \(A\)-order the conjugates of an inertia transvection fix
the indicated \(E\)-torsion and act transitively on nonzero
\(A[\ell]\). Multiplying down to order \(\ell\) and passing to
signs gives the bound \((\ell^2-1)/2\). This contradicts (1),
also if \(x=\infty\).

If the \(A\)-order is one, \(x=c\) is required. The point
\((c,1)\) on \(f y^2=F(x)\) is nontorsion. At 5 and 11,
\(c\) reduces to 4 and 1 and \(f\) is a square unit at both.
The lists of signs of \(F(x)\) starting at zero are
\((+,-,+,+,+)\) and \((+,+,+,-,-,-,-,+,+,-,-)\).
The two group orders are 9 and 11. Prime-to-characteristic
torsion injects at good reduction, excluding every prime order
(including 5 and 11 by using the other place).

For \(X_0\le p<2X_0\) put \(Z=(2X_0)^{1/8}\). Lift both points
to geometric torsion of the same orders at a place above \(p\).
The twists disappear on abscissae. For orders \(a,b\le Z\)
satisfying the stated coprimalities there are at most \(a^2b^2\)
pairs. Their projective abscissae have bounded logarithmic height
by duplication, as in the
[small torsion count](HECKE_KUMMER_ESCAPE.md#counting-bad-reductions-with-multiplicity).
The determinant comparing (1) with the second abscissa is nonzero
in characteristic zero. In affine coordinates it is
\((x-c)q'-f\), using homogeneous coordinates with nonzero entry
one at infinity. Its height is bounded. At the primes counted
the normalized coordinates are integral with a unit entry since
non-origin prime-to-\(p\) torsion reduces away from the origin.
Thus the determinant vanishes modulo the chosen place, with
valuation at least one by unramifiedness. For each Galois orbit
of pairs the product formula bounds the sum of \(\log p\) over
such primes by a constant times the orbit size, using the field
of definition of the abscissae. Summing gives
\(O(Z^6)=O(X_0^{3/4})\) total weight. This suffices for the
claimed deletion.

### Intermediate orders cannot form an orbit

Suppose an orbit misses the long values. Let \(h\) be the largest
order seen in either description. Then
\(p^{1/8}<h\le p^{3/5}\). Vary a point realizing this maximum
through its allowed generators. There are at least
\(h p^{-o(1)}\) distinct values. On the other side each twist has
at most \(p^{o(1)}\) cyclic subgroups of order at most \(h\).
Indeed each order \(j\mid n\) accounts for at most
\(mj/\varphi(j)\) subgroups by counting \(j\)-torsion, and
\(m\le\log p\). For each such subgroup (2) bounds the number
of common values by \(O(h^{2/3})\). The branch values cost \(O(1)\).
This contradicts \(h p^{-o(1)}\le h^{2/3}p^{o(1)}\).
The proposition follows.

## Whole disks and opposite orientations

Fix a finite increasing list from \(P_i\). At each place distinguish
the following three disjoint unions of whole residue disks on the
smooth model.

* The core includes all non-axis direction disks and all affine
  disks off the origin curves, with both signs.
* The other two unions lie above the two respective origin curves.
  Each includes its own axis disk.

We work in the closure of rational chart points at the finite places,
retaining \(Y^i\). It suffices to obtain the product with any one
of the three unions at each new place. A scalar unit at a new
characteristic and on the relevant reduction groups permutes
each union by disk bijections. On an ordinary disk this follows
from the formal group law, including a single origin since the
other factor keeps the quotient étale. Over both origins the odd
series in the two parameters have unit linear terms. In the
resolved coordinates \(b=h^2,s=k/h\) or the opposite chart they
give disk bijections, including at the axes. Here \(h,k\) denote
formal parameters. The isomorphism \(G_*\) preserves the core and
exchanges the two boundary unions, so its conjugates of scalar
units preserve each union. All assertions concern the sufficiently
large primes of the families.

### Restoring a tail of cores

Starting from the product of non-axis direction disks on any
final segment of the list we can obtain the **full cores** there,
keeping smaller places and the old pair fixed in the limit.
The starting product at all new primes is supplied by the
[simultaneous regions theorem](HECKE_KUMMER_UNIFORM.md#local-lifting).

Here are the changes to the supported lifting argument. At a single
prime the normal closure of the direction scalars under
\(T^{\pm1}\) and units is transitive on the large orbit \(C_p\)
including both signs. Indeed the [single crossing argument](HECKE_KUMMER_UNIFORM.md#the-component-and-its-size)
gives the alternating group on its quotient and the independent
pair flips. Enlarge the conjugators to include the graph presentation,
using \(G_*^{\pm1}\). The group of conjugators is transitive on
the full core quotient by unit escape. The translates of \(C_p\)
therefore cover it and any two overlap since each contains more
than half the quotient. On both signs the translates also overlap,
since the maps commute with the sign involution. Hence the enlarged
normal closure acts transitively on the entire signed core.
All its letters biject whole core disks.

Process the tail in decreasing order. At \(q\) use the central
scalar equal to 1 modulo the active group orders on its side,
with arbitrary unit residue at \(q\), and returning to increasing
precision on smaller and old groups. This is possible since every
prime factor of a new order at \(p\) is strictly less than \(p\),
and all new primes exceed the old moduli. Take units also on all
larger groups and at their characteristics. Conjugators lift to
simultaneous units by CRT, imposing only invertibility on other
groups. Undo them by inverse unit approximations and the actual
inverse isomorphisms. At smaller places, including previously
chosen boundary disks, the central return and inverse conjugator
restore the original inputs in the limit. At larger places take
preimages in the available whole cores for the chosen word.
Only a single whole starting disk at \(q\) is needed, since the
words biject disks.

For clarity the old returns use the [all-twist moduli](HECKE_KUMMER_PERMUTATIONS.md#keeping-three-cores-during-the-zero-construction),
so even temporary changes of presentation are allowed. On a
fixed chart input a multiplier \(1\bmod D(61\cdot8689)^j\)
returns at the old pair as \(j\to\infty\). Conjugating scalars
can be taken prime to \(D\) and undone to arbitrarily high
precision on the finite quotients and formal subgroups.
As in [supported lifting](HECKE_KUMMER_UNIFORM.md#local-lifting),
use a dense chart open for each fixed forward conjugator,
avoiding its intermediate exceptional sets by dominance.
Choose inverse precision at the resulting inputs, shrink
neighborhoods and pass to closure. At smaller new primes all
twists have reduction orders dividing the unit orders or are
already formal over a ramified extension by irreducibility.
These returns therefore work there too. No old region has to
be invariant under the change of presentation.

### Entering one axis at a time

Start with full cores everywhere. Process the list in **increasing**
order, keeping the desired whole unions at earlier primes and full
cores at later ones. Leave an active core requirement as it stands.
For a boundary requirement at \(p\), first obtain the whole axis
disk of that orientation while keeping the other factors available.

In the chart \(b=h^2,s=k/h\) let the axis be \(s=0\) on reduction.
Take a dense chart target in its disk with \(b,s\ne0\).
The two formal parameters on the common quadratic extension have
positive valuations, with \(v_p(k)-v_p(h)=d=v_p(s)\ge1\).
Multiply the second factor by an integer of valuation exactly \(d\)
at \(p\), returning at the old pair and a unit at every other new
characteristic. Choose it prime to all selected group orders
away from the divisor \(p\), by CRT on the factor after removing
\(p^d\). There is no conflict at earlier primes. This is a
bijection of every earlier chosen union, even if this side is
the survivor there.

The target has a preimage over a non-axis direction. Divide the
second formal logarithm by the multiplier and keep the first
point. On the maximal ideal of the at most quadratic extension
the formal logarithm and its inverse preserve valuations for
these large \(p\) (the minimum positive valuation is at least
\(1/2>1/(p-1)\)). They respect the twist descent since the
parameters are odd. The preimage now has equal valuations, as
required. This works also for ramified targets. Exchange the
two sides for the other axis. The exponent \(d\) can depend on
the target. Taking limits supplies the entire axis disk.

During this step at every larger place restrict to non-axis
directions. The multiplier permutes these disks as a collection
even if \(p\) divides an ordinary group order there. Restore the
tail of full cores by the preceding argument with the active
output fixed. More explicitly, for each chart target and each
old return precision the input preimages may depend on the
multiplier. The product available before the step allows all
these choices together. Passing to closure gives the product
with the axis disk and the waiting directions before restoration.

Finally apply the boundary permutations at \(p\) to move that
axis disk to any prescribed disk on its origin curve. Each
multiplier residue used there is \(1\bmod\gcd(k,D)\) on the
active cyclic subgroup of order \(k\). It lifts with the same
action and arbitrarily accurate old returns, since neither 61
nor 8689 divides any new order. Impose simultaneous units at all
new places and on both twists of the relevant side. For the
second action perform the multiplication between \(G_*\) and
its inverse. These words biject each earlier chosen union and
each later core, so take preimages there. They return on the old
pair in the limit by the all-twist argument. Varying the word
gives the whole required union at \(p\). This completes the
induction, with no restriction on the sequence of orientations.

Chart density and the [real approximation and infinitude argument](HECKE_KUMMER_LOCALIZATION.md#precision-real-points-and-infinitude)
inside finite opens finish the theorem. In particular the latter
argument can shrink the finite opens off the finitely many torsion
abscissae and off singular pencil members before changing real sign
and obtaining infinitely many twists.

## Scope and evidence

[Goel, v2, main theorem and §§4–9](https://hexagonmath.org/pdf/2612.04117v2)
obtains a power-saving exceptional count, independent alternating
groups and density of every orbit for a finitely generated group
on the CM self-product \(y^2=x^3-x\). His torsion count and passage
from intermediate to long orders are relevant to the core argument.
The present boundary has just one varying abscissa. Estimate (2)
uses its two elliptic quotients. The conclusion here concerns
rational approximation on positive-density sets for a distinct,
geometrically nonisogenous pair. The operations vary with the local
requirements. Neither density one, an unrestricted zero diagonal
at the old pair, nor density in the full Brauer–Manin set follows.

The new arguments are written proofs. For the underlying formulas
and templates the [graph check](HECKE_KUMMER_ESCAPE.md#evidence-and-scope)
and the [uniform check](HECKE_KUMMER_UNIFORM.md#replay) were replayed
internally with PARI/GP 2.15.4, including the direction formulas.
Both passed. These checks do not certify (2), the orbit argument,
the imported ERH input or the simultaneous lifting proof. Independent
mathematical review remains open.
