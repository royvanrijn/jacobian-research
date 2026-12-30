# Four moving primes from a Selmer plane at two

Let $E=[1,-1,1,-9,-8]$, $E_D=E^{(D)}$ over $\mathbb Q$ and
$V=E[2]$. On $A=E_{-1}$ the local change at two supplies the
entire two-Selmer plane. This leaves all four odd prime factors
free to vary. Four three-cycles give four successive pairing laws.
With a transposition edge and two three-cycles we can still reach
the third pairing by comparing **one endpoint of the edge first**.

These twists have $D\equiv7\bmod8$. The
[quarter law](HECKE_FOUR_QUARTER.md) has $D\equiv1\bmod4$,
four transpositions and a plane generated at two isolated vertices.
For that population see the [conditional third pairing law](HECKE_FOUR_THIRD.md).

## The two families

Let $S=\operatorname{Sel}_2(A)$ inside $H^1(\mathbb Q,V)$.
Among primes $v\nmid 2\cdot431$ with $v\equiv1\bmod8$ define

* $\mathcal U$ by requiring Frobenius on $V$ to be a three-cycle,
  equivalently $T^3-T-8$ irreducible modulo $v$.
* $\mathcal T$ by requiring a transposition and
  $\operatorname{loc}_v S=0$.

For transpositions use the [Selmer graph](HECKE_RADO_VALUES.md#why-half-of-all-primes-work).
At $p,q\in\mathcal T$ its edge condition $A_{pq}=1$ is
$\operatorname{Sel}_2(E_{pq})=0$.

Take ordered tuples of distinct primes $p,q,r,s$ in $[X,2X)$,
write $M$ for the number of primes in that interval and put
$D=-pqrs$. Use uniform probability separately on each row.

| Family | Conditions | Main term for the tuple count divided by $M^4$ | Height $h$ |
|---|---|---:|---:|
| Four three-cycles | $p,q,r,s\in\mathcal U$ | $12^{-4}$ | 4 |
| One edge | $p,q\in\mathcal T$, $A_{pq}=1$, $r,s\in\mathcal U$ | $(2\cdot32^2\cdot12^2)^{-1}$ | 3 |

**Theorem (A plane at two).**
In both rows $\operatorname{Sel}_2(E_D)=S$ has dimension
two. For some $c>0$ the two normalized counts have error
$O(\exp(-c\sqrt{\log X}))$. For $1\le j\le h$,
\[
 \Pr\!\left(\operatorname{Sha}(E_D/\mathbb Q)[2^\infty]
                    \simeq(\mathbb Z/2^j\mathbb Z)^2\right)
          =2^{-j}+O(\exp(-c\sqrt{\log X})).                       \tag{1}
\]
Each displayed group forces rank zero. Thus the lower limits of the
rank-zero proportions are at least $15/16$ and $7/8$, respectively.
The ordering counts each twist with constant multiplicity in its row.

The four-three-cycle statement in product order would follow from
[Volume IV, Theorem H](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex)
once the plane is identified. Here all sizes are comparable, and
in the second row two primes have nonzero local cohomology.
[Smith, Theorem 1.5](https://arxiv.org/pdf/2207.05674#page=4)
gives the model for twists ordered by absolute value, without a
relative estimate on these boxes.

For the first row the [law on subsets of the interval](HECKE_DYADIC_SUBSETS.md)
gives the same estimate through each fixed height $j$ whenever
at least $j$ eligible primes are selected and $j$ are omitted.
When both counts tend to infinity the rank-zero proportion tends
to one.

## The plane and the edge

Use $g(z)=z^3-3z^2-136z-496$. Completing the square and scaling gives
$E:Y^2=g(z)$ and $A:Y^2=-g(-z)$. The roots $d_i$ of $g$ over
$\mathbb Q_2$ are $11,20,4\bmod32$ in that order. The odd root is
simple modulo two and
\[
 g(4+16t)=256(-4-7t+9t^2+16t^3)
\]
has simple roots of the parenthesis at $t=1,0\bmod2$.
The Kummer coordinates away from the division points are $z-d_i$
for $E$ and $z+d_i$ for $A$, by the
[cubic descent](HECKE_PRIME_PAIRING.md#the-plane-from-two-rational-points).
On $A$ take
\[
                     P=(-4,32),\qquad Q=(-10,34).
\]
Their local classes are independent. At $P$ the first entry is
$7\bmod8$, the second has valuation four, and the third has even
valuation by the square norm. At $Q$ the second entry has valuation
one. Write $x,y$ for their global Kummer classes.

Let $L_E,L_A$ be the local Kummer images at two. They have dimension
three by the local index formula $[B(\mathbb Q_2):2B(\mathbb Q_2)]
=2|B(\mathbb Q_2)[2]|$ for either elliptic curve $B$
(use a finite-index open subgroup isomorphic to $\mathbb Z_2$).
They share the nonzero class $(1,5,5)$. Indeed these are the odd
parts modulo eight at $z=25$ on $A$. On $E$ the points at $z=8,24$
give $(5,5,1),(5,1,5)$ whose product is that class. In each of the
three tests the valuations are even and the norm is square, so the
local points exist.

The [base descent](HECKE_PRIME_PAIRING.md#the-plane-from-two-rational-points)
gives $\operatorname{Sel}_2(E)=0$ and residual image $S_3$ with
sign field $\mathbb Q(\sqrt{-431})$. Away from two the local
conditions agree by [Mazur–Rubin, Lemma 2.10](https://arxiv.org/pdf/0904.3709#page=7).
Use good reduction and an unramified twist at good odd primes,
multiplicative reduction of discriminant valuation one at 431,
and negative discriminant at infinity. Thus localization induces
an injection $S\hookrightarrow L_A/(L_E\cap L_A)$. The upper bound
two and the two independent classes prove
\[
 S=\langle x,y\rangle,\qquad
 L_A=(L_E\cap L_A)\oplus\operatorname{loc}_2 S.                  \tag{2}
\]

For $p\in\mathcal T$ take the singleton class $a_p$ of the Selmer
graph. This class satisfies the local conditions of $A$ away
from $p$, including at two. Indeed $\operatorname{loc}_2 a_p$
belongs to $L_E$, so annihilates $L_E\cap L_A$ for the local
Tate pairing. It annihilates $\operatorname{loc}_2 S$ by global
reciprocity, since $S$ vanishes at $p$ and the remaining places
have common Kummer conditions. Use (2) and $L_A^\perp=L_A$.

Relaxing the conditions of $A$ at $p,q\in\mathcal T$ therefore
gives $S\oplus\langle a_p,a_q\rangle$. These independent ramified
coordinates exhaust the two local quotients by the unramified
lines. Switching to the ramified lines imposes the equations
$A_{pq}\lambda_q=A_{pq}\lambda_p=0$ on the two coefficients.
Indeed the lines are independent of the unit part of the twist by
[the transposition calculation](HECKE_RADO_VALUES.md#why-half-of-all-primes-work).
At two $pq$ is square and at 431 the same multiplicative criterion
applies. Thus an edge keeps exactly $S$.

Each $u\in\mathcal U$ is square at two and 431, the latter by
$(u/431)=(-431/u)=1$. At $u$ the full $H^1(\mathbb Q_u,V)$ is
zero by the three-cycle action and local duality. Twisting by $u$
preserves the ramified lines at the edge and the conditions at all
other places. This proves the plane assertion for both rows.

## Uniform prime estimates

We use the [exceptional-field argument of the quarter law](HECKE_FOUR_QUARTER.md#3-uniformity-for-up-to-three-vertices)
with any fixed degree bound $d$ and a fixed bound on the number of
frozen primes. There is a set $Z_X$ of $O(X^{1/4})$ box primes such
that for every Galois field of degree at most $d$ ramified at finite
places only at $2,431$ and the frozen box primes outside $Z_X$, the
average over box primes of any class function of modulus at most one
equals its group average up to $O(\exp(-c_0\sqrt{\log X}))$.
Use zero at ramified primes.

Indeed the local different bound $e-1+e v_\ell(e)$ for ramification
index $e$ bounds the absolute discriminant by $X^B$ for fixed $B$.
Choose $0<\epsilon<1$ with $2B\epsilon<1/4$.
[Lemke Oliver–Smith, Definition 1.8 and Theorem 1.9](https://arxiv.org/pdf/2405.08383#page=3)
give $O(X^{2B\epsilon})$ bad Galois fields of degree at most $d$
in this range. Delete all box prime divisors of their discriminants,
at most $B$ per field. Any bad Galois subfield of a field under
consideration now has bounded discriminant, being supported at
$2,431$. The hypotheses of their [Theorem 6.7](https://arxiv.org/pdf/2405.08383#page=39)
hold at $X,2X$ for large $X$. Both exceed the required fixed power
of $\log(X^B)$ and the finitely many possible exceptional quadratic
zeros stay a fixed distance below one. Subtract the endpoint
estimates and divide by $M\sim X/\log X$.

The residual field and $\mathbb Q(\zeta_8)$ are disjoint by the
sign field. Hence $\mathcal U$ has density $1/12$. A transposition
with residue one modulo eight costs $1/8$. The
[joint evaluation argument](HECKE_RADO_VALUES.md#why-half-of-all-primes-work)
applied to $x,y$ supplies two independent fair unramified bits on
this set, giving $\mathcal T$ density $1/32$. For fixed $p\in\mathcal T$
include $a_p$, independent by ramification. This gives another fair bit
$A_{pq}$ at $q\in\mathcal T$. The actions and cocycles cut out fields
of bounded degree unramified outside $2,431,p$, so the error above
applies uniformly off $Z_X$. Discarded primes and collisions cost
$O((1+|Z_X|)/M)$ in normalized averages. This proves both counts.

## Lowering the height in a box

For a curve or restriction of scalars $B$ below, write
$F_j(B)=2^{j-1}\operatorname{Sel}_{2^j}(B)$ and $C_j(B)$ for its
alternating lifting form with radical $F_{j+1}(B)$. A history
through $j$ records these forms on their successive domains.
Use the [lifting rule](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex)
from [Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5).
For $1\le t\le h$ we claim
\[
 \frac1{M^4}\sum_{p,q,r,s}
    \mathbf1_{\{F_t(E_D)=S\}}(-1)^{C_t(E_D)(x,y)}
          \ll \exp(-c\sqrt{\log X}),                              \tag{3}
\]
summing on the chosen row and extending the sign by zero when
unavailable.

Use $t$ active positions, freezing the others. In the first row
use any $t$. In the second use only three-cycles for $t\le2$ and
use $p,r,s$ in this order for $t=3$. We give the details of the
[successive comparisons](HECKE_SHA_PROGRAMMING.md#5-lowering-the-pairing-index)
because the first duplicated prime $p$ in the last case is a
transposition. Keep the denominator $M$ in each variable, excluding
$Z_X$ everywhere. All implied constants will be uniform in the
frozen choices.

After $d'$ comparisons the duplicated pairs $u_i,v_i$ give the
fields $K_J=\mathbb Q(\sqrt{u_i v_i}:i\in J)$ for
$J\subseteq[d']$. The pairs use disjoint primes. We keep a list
of restrictions of scalars of twists of $A$ from such fields,
including $J=\varnothing$, with the remaining primes as common
twist factors. Their two-torsion modules and sum maps are
\[
 W_J=V[\operatorname{Gal}(K_J/\mathbb Q)],
 \qquad \pi_J:W_J\longrightarrow V .
\]
The product polarization has a rational theta divisor given by
the sum of the origin divisors. Each $W_J$ has a filtration with
$2^{|J|}$ factors $V$ by the augmentation ideal. Thus there are no
rational invariants and at every remaining three-cycle prime the
full local $H^1$ vanishes by exactness.

At the start the marked two-Selmer space is constant by (2) and
the edge calculation. **After each duplication**, subdivide each
remaining prime separately by its Legendre symbols at every frozen
odd prime and both primes of each comparison. These remaining primes
are all three-cycles. On a nonempty cell the two-Selmer spaces on
the entire list are fixed. Indeed ratios of common twist factors
are locally square at the frozen places, two, 431 and infinity.
Use the local vanishing at all varying primes, and good unramified
conditions elsewhere. This step allows extra classes on a restriction,
even when the first pair is $p,p'$.

The number of entries and dimensions are bounded absolutely.
Each duplication at most triples the list. The cocycles are
unramified outside two, 431 and the frozen and comparison primes,
since even at remaining twist primes the modules are unramified
and the classes locally zero. For $V$ the global $H^1$ with this
ramification support injects into the local quotients by the
conditions of $E$ at the support and infinity by base vanishing.
Their dimensions are bounded by local duality and the local Euler
characteristic formula. Here the cohomology bound applies once all
remaining primes are three-cycles. Before the possible transposition
comparison we already have (2). Exactness for the filtration gives
the bound for $W_J$. Thus all cell and history partitions below have
bounded size.

### One comparison

Fix an alternating form $\beta$ on $H^1(\mathbb Q,V)$ with
$\beta(x,y)=1$, extending from the plane. At height $j=t-d'$
keep a function of modulus at most one of the list histories
through $j$ which changes sign under the simultaneous translations
\[
        C_j(B)\longmapsto C_j(B)+\pi_J^*\beta
                     \quad\text{for }J=[d'],                     \tag{4}
\]
leaving all other entries and all earlier forms unchanged.
Initially the function in (3) has this property. We use formal
histories of alternating forms with successive domains given by
radicals, so (4) makes sense independently of realization.

For $j\ge2$ split the average by the earlier histories through
$j-1$ **before** Cauchy–Schwarz. This fixes the domains of the
last forms. Expand in characters of the tuple of last forms.
Each occurring character is odd under (4), by translating its
Fourier coefficient. There are boundedly many characters with
coefficients of modulus at most one. For each character separately
apply Cauchy–Schwarz in the remaining $j-1$ primes, with the
next prime inside the square. The diagonal costs $O(1/M)$.
Off it we must bound the averages of products of the same character
at distinct choices $u,v$ on the prescribed earlier histories.
For the edge step both choices must separately meet the fixed $q$.
All other membership conditions are individual, with collisions excluded.

Replace every entry by the two twists $B_u,B_v$ and
\[
 R=\operatorname{Res}_{\mathbb Q(\sqrt{uv})/\mathbb Q}
                                  (B_u)_{\mathbb Q(\sqrt{uv})}.
\]
The new restriction has index $J\cup\{d'+1\}$ by disjointness and
transitivity. Let $\rho$ sum its two blocks, so its total sum is
$\pi_J\rho$. On the prescribed earlier histories, for any $a,b$
in the common $F_j$ the sum of the two last entries equals
\[
 C_j(B_u)(a,b)+C_j(B_v)(a,b)=C_{j-1}(R)(a',b'),                  \tag{5}
\]
where $a',b'$ lift through $\rho$ in $F_{j-1}(R)$ and are orthogonal
to the kernel there. This is the [sum and difference identity (9)](HECKE_SHA_PROGRAMMING.md#5-lowering-the-pairing-index).
It uses the isogeny $(P,Q)\mapsto(P+Q,P-Q)$ with adjoint composite
$[2]$, so applies also to the transposition pair. Adding
$\rho^*\pi_J^*\beta$ preserves all lift and orthogonality tests
and adds $\pi_J^*\beta(a,b)$ to (5).

The product of characters depends only on the sums (5).
It is therefore a function of histories through $j-1$ on the new
list. Retain the earlier-history tests on both twists and set the
function to zero on formal tuples where any required orthogonal
lift fails. This agrees on actual tuples by (5) and reverses under
(4) for the enlarged full index, since only new restrictions of
previously full indices receive the translation. Repeating leaves
only first forms and a single three-cycle prime.

### The final prime

Write $w$ for this prime. Refine its cell by all frozen local
square labels as above, also when $t=1$. The first forms are
Frobenius tests on the cell. Indeed, relative to one reference
prime in it, each entry on cocycles $a,b$ is a constant plus
\[
 \gamma(\sigma)+e(P,b(\sigma)),\qquad
 d\gamma=a\smile b,\quad(\sigma-1)P=a(\sigma),\quad
 \sigma=\operatorname{Fr}_w ,
\]
where $e$ is the orthogonal sum Weil pairing. This is the
[local comparison (5)–(6)](HECKE_SHA_PROGRAMMING.md#the-local-comparison)
using [Morgan–Smith, §8.2](https://arxiv.org/pdf/2206.13403#page=35).
The relative character splits at all old places and both classes
are locally zero at the two new primes. Kummer isotropy and
Brauer reciprocity give the primitive. Remove any extra odd
inertia by quadratic characters as in that comparison.
The reference prime enters only in the constant. As in the
[bounded-degree argument](HECKE_FOUR_QUARTER.md#3-uniformity-for-up-to-three-vertices),
the actions, cocycles, quadratic labels and primitives give a common
Galois quotient of bounded order ramified only at $2,431$ and
the frozen and comparison primes. Indeed the primitives restrict
to homomorphisms on the kernel of the actions and cocycles, with
joint kernel normal by their coboundary equations.

For clarity, the translation (4) is realized on this finite
quotient. Restrict $\beta$ to the span of the projected inputs
and decompose it as a sum of wedges of linear functionals.
For one wedge choose $h_0,h'$ fixing $V$ and all the pair fields
and evaluating on those inputs by the two functionals times
vectors pairing to one. The joint evaluation argument above
permits this since the pair fields are abelian. For each pair
take inertia $g_i$ at $u_i$ switching just its own square root.
Set $h_i=[g_i,h_{i-1}]$. Each $h_i$ fixes all the modules, and
for a cocycle $a$ on any entry
\[
                 a(h_i)=(g_i-1)a(h_{i-1}).
\]
Thus $a(h_{d'})$ vanishes if an index is missing and otherwise
is constant with entry $(\pi_J a)(h_0)$ by the group norm.
Multiplying Frobenius by $[h_{d'},h']$ fixes all actions, labels
and cocycle values. The primitive changes by
\[
          e(a(h_{d'}),b(h'))+e(a(h'),b(h_{d'})).
\]
Pairing a constant vector uses the sum of the other coordinates.
This supplies the wedge translation exactly on full indices.
Compose these operations for $\beta$. The group average is zero
by sign reversal, including the cell indicator, since multiplication
permutes group elements.

The uniform estimate now bounds the final normalized sum by
$O(\exp(-c_0\sqrt{\log X})+(1+|Z_X|)/M)$, with the second term
allowing exclusions. All degree and support bounds used to choose
$Z_X$ are absolute. Taking at most three square roots and summing
boundedly many parts proves (3), decreasing $c$ if necessary.

Finally (3) splits the surviving mass at each step into equal
halves up to the stated error. A nonzero alternating form on the
plane kills both dimensions. By the
[lifting and group criterion](HECKE_SHA_PROGRAMMING.md#1-from-a-graph-kernel-to-an-exact-group)
the first such form at $j$ is equivalent to the group in (1).
The images have dimension two through $j$ and zero at $j+1$,
forcing rank zero and exactly two cyclic factors of order $2^j$.
Conversely those factors exhaust the plane. Dividing by the
positive tuple densities proves (1). No assumption on finiteness
of the full Tate–Shafarevich group is needed.
