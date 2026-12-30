# Which elliptic curves give the prime graph?

Let \(E/\mathbb Q\) be semistable of odd conductor \(N\), with
\(S_3\) acting on \(E[2]\). The **zero two-Selmer graph on all
transposition primes** is Rado exactly when
\[
  \operatorname{Sel}_2(E/\mathbb Q)=0,\qquad
  \Delta_{\min}<0,\qquad
  v_\ell(\Delta_{\min})\text{ odd at every bad prime}.             \tag{1}
\]
For ordinary curves satisfying the conductor, image and discriminant
conditions, one finite algebraic test detects [Greenberg's vanishing
prediction](#an-algebraic-test-for-greenbergs-conjecture) for the
classical cyclotomic Selmer group on a whole family of twists.
The passage to central values uses an additional modular symbol.
Both tests work at 307, 431, 433, 503, 537 and 741, including cases
with nonsplit two-torsion at two. The curve at 433 fails (1).
The other five give the graph from central values.

There are two density statements below. A positive lower proportion of
**all curves by height** have the full Selmer construction, even requiring
good ordinary reduction at two. For **each of the five twist families** a
positive proportion of base twists give the central-value construction on
a progression that may depend on the base twist. The [four-prime construction](HECKE_FOUR_HEIGHT.md)
gives every countable binary matrix on the height outputs and every
countable graph after a bounded choice of base twist. Only the
central-value interpretation of these pairings uses a BSD input.

The [431 construction](HECKE_RADO_VALUES.md) starts from unchanged
local conditions. Mazur–Rubin supply local comparisons, and
Klagsbrun–Mazur–Rubin permit switches that need not come from a
global character. The converse below tests every possible type of
a new vertex. For the height count, the relevant average in Paterson
is for an intersection. Two auxiliary primes make that average
small enough to force a trivial group after choosing a twist.
Smith's fixed-local theorem answers a different counting question
inside one twist family. No priority claim is intended.

## The exact graph criterion

Now allow arbitrary conductor \(N\), still with image \(S_3\) on \(V=E[2]\). This means the two-division cubic
is irreducible **and** its discriminant is nonsquare. Irreducibility
alone also allows \(C_3\), with no transpositions. The quadratic
subfield of \(\mathbb Q(V)\) is \(\mathbb Q(\sqrt{\Delta_{\min}})\).
Let \(\mathcal P\) consist of all good odd primes with transposition
Frobenius, of prime density \(1/2\). Set \(p^*=(-1/p)p\),
\(D_S=\prod_{p\in S}p^*\) and \(E_S=E^{(D_S)}\), including the empty
product. Join distinct \(p,q\) when \(\operatorname{Sel}_2(E_{\{p,q\}})=0\).

Let \(\Sigma\) consist of two, infinity and all bad primes. Write
\(t(p)\) for the tuple of local squareclasses of \(p^*\) at \(\Sigma\),
in additive notation. Write \(T\) for its finite set of values on
\(\mathcal P\). Each is a union of reduced progressions modulo
\(8\prod_{\ell\mid N,\ \ell\ne2}\ell\). Indeed the residual sign is
quadratic and unramified outside these primes. For a tuple \(c\), let
\(W_c\subset H^1(\mathbb Q,V)\) impose the Kummer conditions of the
local twists by \(c\) on \(\Sigma\), and unramified conditions everywhere
else. These are ordinary finite Selmer calculations on a fixed module.
In particular \(W_0=\operatorname{Sel}_2(E)\).

**Theorem (A finite criterion, including additive reduction).**
The graph is Rado if and only if
\[
                     W_c=0\quad(c\in T+T).                       \tag{2}
\]
When this holds, every neighbourhood on \(m\) fixed vertices has
relative prime density \(2^{-m}\), even after restricting the new prime
to any compatible fixed reduced progression. On any one fixed type
the criterion is just \(W_0=0\), and on that type the kernel formula
below holds on every even set if \(W_0=0\).

If every type preserves the old local Kummer conditions at \(\Sigma\)
and \(W_0=0\), the adjacency matrix \(A\) satisfies
\[
          \operatorname{Sel}_2(E_S)\simeq\ker_{\mathbb F_2} A[S]
                       \quad\text{for every finite }S.           \tag{3}
\]
At each old place these local characters lie in a group of order
at most two, so their products still preserve the conditions.

**Proof.** At a good odd transposition prime the local space is a
binary hyperbolic plane. Use the unramified line \(L_p\) and the
unique other singular line \(M_p\), selected by every ramified quadratic
twist. Unramified twists at good places leave the conditions unchanged.
These assertions follow from [Mazur–Rubin, Lemmas 2.10–11](https://arxiv.org/pdf/0904.3709#page=7)
and the common quadratic form of [Klagsbrun–Mazur–Rubin, Lemmas 5.2
and 5.4](https://arxiv.org/pdf/1111.2321#page=12). In particular we
may change a single line while keeping the prescribed old conditions,
whether or not a global twist makes just those changes.

For any \(c\) with \(W_c=0\), switching just at \(p\) gives one
nonzero class \(a_p^c\). Localization injects into \(M_p\) by
vanishing, and the dimension is odd by [the parity theorem, 3.9](https://arxiv.org/pdf/1111.2321#page=7).
The classes for distinct \(p\) are independent even with different
choices of \(c\), by their separate ramification outside \(\Sigma\).
For fixed \(c\), they span the group relaxed at those primes, by
subtracting their ramified coordinates. Write \(A^c_{qp}\) for the
\(L_q\) coordinate of \(a_p^c\), using the unique nonzero generators.
The diagonal is zero and reciprocity makes the matrix symmetric, since
all terms except those at \(p,q\) vanish. Switching on \(S\) gives
the kernel of \(A^c[S]\). For the actual twist one uses
\(c=\sum_{p\in S}t(p)\). This proves the assertions on even sets of
one type and on (3). In general the pair entry uses \(c=t(p)+t(q)\).

We recall the [evaluation argument](HECKE_RADO_VALUES.md#why-half-of-all-primes-work).
For any independent classes in \(H^1(\mathbb Q,V)\) the joint image
on the kernel of the residual action is the full product of copies of
\(V\). Indeed \(H^1(S_3,V)=0\) by the normal subgroup of order three,
and a proper submodule would be killed by a nonzero linear combination
of the projections, since \(V\) is simple with scalar endomorphisms.
No nonzero quotient of this product has trivial residual action.
Consequently adjoining roots of unity imposes no condition on the
translation coordinates over the residual field. Above each compatible
transposition and cyclotomic element, the coinvariants of the cocycles
are independent fair bits. They are invariant under conjugacy using the
canonical identification of binary lines. [Chebotarev, Theorem 3.1](sources/lenstra-chebotarev-density-notes.pdf#page=3)
gives the claimed natural densities. In (2), fix the new type \(y\)
first and use the independent classes \(a_{p_i}^{t(p_i)+y}\). Summing
over types proves the progression statement and the extension property.

Conversely, suppose \(W_{x+y}\ne0\) for some pair of types.
For **each** potential new type \(z\) we need a type \(z'\) with
\(z+z'=x+y\). Such a type exists. On reduced classes of the modulus
above, the map to local squareclasses of the signed prime is a
homomorphism, and the transposition classes form the negative coset
of the residual sign. Thus \(T\) is a coset and \(T+T\) a subgroup.
For each \(z\), choose a distinct old prime of type \(z'\) at
which **every class** in \(W_{x+y}\) evaluates to zero. Apply the
evaluation argument to a basis, prescribing its entire zero vector
in a progression of that type. No fresh prime of type \(z\) can be
adjacent to its selected old prime.
If \(\dim W_{x+y}\) is odd, two switches leave odd dimension. If it
is positive even, its dimension is at least two. The old evaluation
is zero, and imposing zero at the new prime costs at most one more
dimension. A nonzero class survives both switches. Thus no new
prime can be adjacent to all the selected old primes. This also proves
necessity for a single type using \(c=0\).

**Corollary (Odd semistable conductor).**
If \(N\) is odd and squarefree then (1) is necessary and sufficient
for the Rado property on \(\mathcal P\). It implies (3). In this
setting the last condition of (1) is equivalent to all finite
Tamagawa numbers being odd.

**Proof.** Sufficiency follows from Mazur–Rubin, Lemma 2.10(iii)–(v),
including the unramified twist at two. For necessity, (2) forces
\(W_0=0\). We show that either defect allows a pair of types whose
sum changes just one old condition by distance one.

At a multiplicative prime \(\ell\) with even discriminant valuation
\(n\), choose a positive signed product class, square at two and all
other bad primes and a nonsquare unit at \(\ell\). Its residual sign
is positive because \(\ell\) is absent from the squareclass of
\(\Delta_{\min}\). Thus it is a difference of two transposition
classes by the Chinese remainder theorem. The unramified quadratic
norm has index two. For split Tate reduction the norms have even
valuation modulo \(n\) and contain the units. For nonsplit reduction
over the unramified quadratic extension with involution \(\sigma\),
the action on the Tate quotient is \(z\mapsto1/\sigma z\). A fixed
class satisfies \(z\sigma z=q_E^j\) for the Tate parameter \(q_E\).
Both parities of \(j\) occur since \(n\) is even. The norms
\(z/\sigma z\) give exactly even \(j\), by rescaling by \(q_E\)
and Hilbert 90. Now apply Mazur–Rubin, Lemma 2.9. The component group
of type \(I_n\) has order \(n\) with Frobenius acting by the splitting
sign, giving the Tamagawa assertion.

If \(\Delta_{\min}>0\), choose the multiplier on **unsigned** prime
residues to be \(-1\) modulo the whole modulus. Complex conjugation
has positive residual sign. This reverses the real sign of the signed
prime and preserves its finite local classes. The image of the complex
norm is the identity component of the real curve, now of index two. In either
case parity gives an odd-dimensional \(W_c\), contradicting (2).

For negative prime discriminant and irreducible two-division cubic
the missing global test is exactly base Selmer vanishing. The local
hypotheses alone fail even for \([1,-1,1,0,0]\) of discriminant
\(-53\). It has \(a_2=-1\) and seven points modulo three, so the
cubic is irreducible. Odd torsion injects into the four points modulo
two. Thus \((0,0)\) has infinite order, forcing nonzero two-Selmer.

## Positive lower density by height

**Theorem (A family of base curves).**
Order rational isomorphism classes by \(H=\max(4|A|^3,27B^2)\)
in the short integral model \(y^2=x^3+Ax+B\) with no common
fourth and sixth power scaling. A positive lower proportion have
image \(S_3\), good ordinary reduction at two, negative discriminant,
and (3) on all transpositions with the full progression law. They
can be required to have only \(I_1\) bad fibres away from 3 and 5,
and at each of 3 and 5 either good reduction or \(I_0^*\) with
Tamagawa number two.

**Proof.** Use two auxiliary transpositions. First form a family
\(\mathcal F\) with \(4A^3+27B^2>0\) and
\[
 (A,B)\equiv
 \begin{cases}
 (-27,54-46656)&\pmod {128},\\
 (-2,0)&\pmod 3,\\
 (-2,0)&\pmod 5,\\
 (0,2)&\pmod 7 .
 \end{cases}
\]
Require \(\ell^2\nmid 4A^3+27B^2\) at all other primes.
At two these coefficients come from
\(y^2+xy=x^3+a_4x+a_6\) by completing the square and translating
with \(X=36x+3,\ Y=108(2y+x)\). Indeed
\(A=-27+1296a_4,\ B=54-3888a_4+46656a_6\), giving
\(a_4\in8\mathbb Z_2,\ a_6\equiv-1\bmod2\). The model is good
ordinary (discriminant \(-431\) at \(a_4=0,a_6=-1\)).
At 3 and 5 the cubic has one root and an irreducible quadratic.
At 7 it is irreducible since the nonzero cubes are \(\pm1\).
Thus the image is \(S_3\). All odd bad fibres are \(I_1\).

Write \(C_{\mathcal F}\) for the limit of
\(\#\mathcal F(H<X)/X^{5/6}\). This is positive by
[Bhargava–Shankar, Proposition 3.16 and Theorem 3.17](https://arxiv.org/pdf/1006.1002v3#page=32).
In detail the finite congruences give positive volume and the real
condition contains the half box \(A>0\). At each remaining prime
the singular reduction \(A=B=0\bmod\ell\) costs \(1/\ell^2\)
and the smooth discriminant-zero reductions cost at most another
\(1/\ell^2\) after lifting (parametrize by the double root).
Thus the product is positive. The uniform tail in Proposition 3.16
permits passage from finitely many conditions to all, also inside
any further allowed ball at a fixed prime. This verifies largeness
in the closure formulation of [Paterson, Definition 4.6](https://arxiv.org/pdf/2401.08836v1#page=18).
The change of invariants \((I,J)=(-3A,-27B)\) rescales height by
a constant. All models counted here already have no common scaling.

Take \(K=\mathbb Q(\sqrt{-3},\sqrt5)\). Its corestriction Selmer
group is the intersection of the four two-Selmer groups of
\(E,E^{(-3)},E^{(5)},E^{(-15)}\), by [Paterson, Propositions 2.9 and 2.13
and Corollary 5.14](https://arxiv.org/pdf/2401.08836v1#page=27).
Away from 3 and 5 the conditions agree by Mazur–Rubin. At each
auxiliary prime they are the two transverse lines, so the intersection
is the strict group \(S_{\rm str}\) imposing zero at both. In the
corollary each mass is the local average of the size of the allowed
subgroup divided by \(\#E(\mathbb Q_v)[2]\). These ratios are
\(1/2\) at infinity, \(2\) at two, \(1/2\) at each auxiliary prime
and one elsewhere. For the usual Kummer conditions this follows by
taking the quotient by doubling on an open subgroup and its finite
quotient, and at infinity by connectedness. Hence
\[
   \operatorname{Avg}_{\mathcal F}(\#S_{\rm str}-1)
                   =2\cdot\tfrac12\cdot2\cdot(\tfrac12)^2=\tfrac12.
\]
At least half in lower density have \(S_{\rm str}=0\).

On any such curve let \(r=\dim\operatorname{Sel}_2(E)\le2\).
Select \(r\) of the auxiliary coordinates giving an injection on
this group. Switch exactly these, by the corresponding product of
\(-3,5\). The relaxed group at the selected primes has dimension
\(r\) by [Mazur–Rubin, Lemma 3.2](https://arxiv.org/pdf/0904.3709#page=8)
since the strict group there is zero. It therefore equals the original
Selmer group. The switched group is zero by transversality. At a
switched prime all subsequent unramified twists still select that
same ramified line of the original good curve. All other old
conditions remain fixed as well. This gives (3) and (2) for the
new base. The cubic step of [Tate's algorithm](sources/cremona-modular-elliptic-curves-chapter3.pdf#page=6)
gives the asserted \(I_0^*\) and local index, including at 3.

Choose one successful subset per input. The output determines the
subset by its bad reduction at 3 and 5 and hence determines the input.
Its height is at most \(15^6 H\), by the short twist equation.
This proves a lower bound of \(C_{\mathcal F}/(2\cdot15^5)\)
on the liminf of the output count divided by \(X^{5/6}\).
The total number of curves is \(O(X^{5/6})\) by counting the box.

Prime conductor would preclude this height conclusion. For any
finite list of primes \(\ell\ge5\), the unscaled box has independent
limiting events \(v_\ell(4A^3+27B^2)=1\) of probabilities
\((\ell-1)^2/\ell^3\) by the same smooth-root count. Each forces a
bad prime. The probability of at most one event tends to zero as
the list exhausts the primes, by divergence of the sum and the
variance bound by the mean. This upper bound also gives density
zero among minimal pairs since their count is \(\gg X^{5/6}\).

## From one finite layer to all odd twists

For \(D=1\) or an odd fundamental discriminant prime to \(N\) let
\[
 V_E(D)=v_2\left(\frac{L(E^{(D)},1)\#E^{(D)}(\mathbb Q)_{\rm tors}^2}
                      {\Omega_{E^{(D)}}\prod_\ell c_\ell(E^{(D)})}\right).
\]
Use all finite Euler factors and the absolute minimal differential
on the entire real locus. A zero value and an infinite Selmer group
have valuation and length \(+\infty\), respectively. The comparison
we need is
\[
 V_E(D)=\operatorname{length}_{\mathbb Z_2}
                \operatorname{Sel}_{2^\infty}(E^{(D)}/\mathbb Q).   \tag{4}
\]
It implies the unit criterion by Kummer since \(V^{G_{\mathbb Q}}=0\).
With (3), a unit is thus equivalent to odd perfect-matching count
and the valuation is at least the nullity. Indeed the determinant
expansion cancels permutations with their inverses except for
fixed-point-free involutions. No positive-rank leading term is involved.

### An algebraic test for Greenberg's conjecture

Suppose \(N\) is odd squarefree, \(a_2\) odd, \(\Delta_{\min}<0\),
every bad valuation odd and the residual image \(S_3\). Base Selmer
vanishing is **not** assumed. Put \(F_n=\mathbb Q(\zeta_{2^{n+2}})^+\).
Use the ordinary étale quotient \(V^-\) at two. Define
\[
 B_n=\{b\in H^1(F_n,V): b\text{ unramified at every odd place},
                   \ b_2\mapsto0\text{ in } H^1(F_{n,2},V^-)\}.
\]
Write \(d_n=1+\dim_{\mathbb F_2}B_n\), \(F_\infty=\bigcup_n F_n\)
and \(\Lambda=\mathbb Z_2[[\Gamma]]=\mathbb Z_2[[t]]\), with
\(\Gamma=\operatorname{Gal}(F_\infty/\mathbb Q)\) generated by \(1+t\).
For any odd fundamental \(D\), including \(1\), use the classical
local Kummer conditions and put
\[
  X_D=\operatorname{Sel}_{2^\infty}(E^{(D)}/F_\infty)^\vee .
\]
Here the subscript of \(X_D\) denotes the twist, even for \(D=1\).
For the first theorem take \((D,N)=1\). Write \(P=\{q:q\mid D\}\),
\(g_q\) for the index of the closed subgroup generated by \(q\)
in the real cyclotomic group \(\Gamma\), and
\[
             b(P)=2\sum_{q\in P,\ a_q(E)\ {\rm even}}g_q .
\]

**Theorem (One layer for the classical Iwasawa invariants).**
For each \(n\ge1\),
\[
 d_n<2^n
 \quad\Longleftrightarrow\quad
 X_1\text{ is }\Lambda\text{-torsion},\quad
 \mu(X_1)=0,\quad\lambda(X_1)<2^n .
\]
When this holds, put \(d=d_n\). For **every** odd fundamental
discriminant \(D\) prime to \(N\), including \(1\) and allowing
both signs,
\[
   \mu(X_D)=0,\qquad \lambda(X_D)=d+b(P),\qquad
   X_D\simeq\mathbb Z_2^{\,d+b(P)}\quad\text{as a }\mathbb Z_2
   \text{-module}.
\]
In fact \(\operatorname{char}_\Lambda X_D=\operatorname{char}_\Lambda M_D\)
for the mapping fibre below. A passing layer exists if and only if
**some** such \(X_D\) is finitely generated over \(\mathbb Z_2\).
No assumption on a central value, modular symbol or base Selmer rank
enters these assertions.

**The finite test and the tower.** Use
[the mapping fibre (9)](HECKE_431_ORDINARY.md#a-group-with-exact-specialization)
with the odd unramified quotient at **every** prime over \(N\).
Write \(M_D\) for its integral degree-two module for \(E^{(D)}\)
and \(N_P\) for its residual degree-two module. At two the twisting
character is unramified since \(D\equiv1\bmod4\). It preserves the
ordinary filtration modulo two. Twisting also preserves the residual
action at the real places, for either sign of \(D\).

* Residual invariants still vanish over the tower since the image
  contains the order-three subgroup. Complex conjugation has a
  permutation basis, so the real cohomology in positive degrees
  vanishes. At each old multiplicative prime the Tate parameter has
  odd valuation. In the [Tate parametrization](sources/tate-nonarchimedean-uniformization.pdf)
  the division points come from roots of unity and roots of the
  parameter. Its unit factor has all two-power roots over the maximal
  unramified extension, and on roots of a uniformizer tame inertia
  gives the full two-adic character. Thus inertia acts by a primitive
  unipotent matrix over \(\mathbb Z_2\), unchanged under unramified
  twisting and unramified base change. In particular invariants
  commute with reduction.
  The odd quotient has Euler characteristic zero and, on the
  lattice, zero \(H^1\) since Frobenius on the rank-one twisted
  coinvariants acts by a sign divided by the residue cardinality.
  There is no old local length correction.
* With \(B_m(P)\) obtained by dropping the odd tests at \(P\),
  (9)–(10) give, before any size assumption,
  \[
     M_D/2M_D=N_P,\qquad
     \dim N_P/t^{2^m}N_P=1+\dim B_m(P).
  \]
  In particular \(B_m(\varnothing)=B_m\). Assume \(d=d_n<2^n\).
  The elementary divisors over \(\mathbb F_2[[t]]\) contribute
  their lengths truncated at \(2^n\), a free summand contributing
  \(2^n\). Hence \(N_\varnothing\) has finite length exactly \(d\).
  Restriction identifies \(B_n\) with all later groups by injectivity
  and equal dimensions.
* The dyadic condition is self-annihilating even for a **nonsplit**
  ordinary sequence. It is the image of \(H^1(V^+)\) and the
  annihilator of that image is the kernel of projection to
  \(H^1(V^-)\), by adjointness for the Weil pairing. No injection
  of \(H^1(V^+)\) is needed. Thus the
  [relaxation argument](HECKE_431_ORDINARY.md#the-algebraic-degree)
  applies. At sufficiently high layers all old classes restrict
  to zero at \(P\), since they descend from \(F_n\) and the
  residue extensions eventually have degree divisible by four.
  For order-three Frobenius the unramified group is already zero.
  Each even-trace prime then contributes two dimensions at each
  of \(g_q\) places. This gives residual length \(d+b(P)\).
* The bounded dimensions force the residual degree-one module
  to vanish as in (11). The integral degree-two module \(M_D\)
  is therefore free over \(\mathbb Z_2\) of rank \(d+b(P)\).
  The [comparison (12)–(14)](HECKE_431_ORDINARY.md#comparison-with-the-ordinary-selmer-group)
  uses the rank-one unramified ordinary quotient with unit root
  \(\alpha_D\) and primitive old inertia. At each new prime the
  ramified sign gives \(E^{(D)}[2^\infty]^{I_q}=V\).
  The three errors have uniformly bounded order for fixed \(D\).
  By (14) the characteristic ideals agree at every height-one prime.
  In particular \(X_D\) is finitely generated over \(\mathbb Z_2\)
  with rank \(d+b(P)\). A finite torsion subgroup contributes neither
  invariant. On the free quotient of rank \(r\), the action matrix
  \(A_t\) of \(t\) is nilpotent modulo two by continuity of the
  pro-two action. Thus \(tI-A_t\) presents that quotient over
  \(\Lambda\) (substitute the topologically nilpotent \(A_t\) in
  each series), with distinguished determinant of degree \(r\).
  This proves both formulas for \(\mu,\lambda\).

**Why the classical dual is free.** At every finite layer,
\[
 \dim\operatorname{Sel}_{2^\infty}(E^{(D)}/F_m)[2]
 =\dim\operatorname{Sel}_2(E^{(D)}/F_m)
 \le 1+\dim B_m(P).
\]
The equality uses vanishing of global two-primary invariants and
the local Kummer sequences. Indeed \(H^1(F_m,V)\) maps isomorphically
onto \(H^1(F_m,E^{(D)}[2^\infty])[2]\), and both Selmer tests ask
for zero in each \(H^1(F_{m,v},E^{(D)})\). At odd places outside \(P\), points
become divisible by two over the maximal unramified extension.
Indeed the geometric component group has odd order, doubling is
surjective on the connected special fibre over the algebraic
closure, and doubling is invertible on the formal group. At two
the projection of a point's Kummer cocycle to \(V^-\) is unramified.
Reduce a half of the point and use that inertia fixes the reduction.
This leaves at most the one-dimensional unramified subgroup of
\(H^1(F_{m,2},V^-)\) beyond the zero projection. The argument works
even when the local sequence is nonsplit.

Restriction on the discrete groups is injective by inflation–restriction
and the same global vanishing. Taking their union gives
\(\dim X_D/2X_D\le d+b(P)\), since the right side of the finite
bound stabilizes to this number. Equality follows from the rank,
leaving no finite two-primary torsion.

**Converse.** For a finitely generated \(\Lambda\)-module, finite
generation over \(\mathbb Z_2\) is equivalent to torsion with
\(\mu=0\). Indeed the latter says its localization at \((2)\)
vanishes, so a common annihilator outside \((2)\) exists and
Weierstrass preparation applies. The reverse implication follows
from the action matrix and finite subgroup calculation above.
Now if any \(X_D\) is finitely generated over \(\mathbb Z_2\),
so is \(M_D\) by the comparison before (14). Thus \(N_P\) has finite
length. Since \(B_m\subseteq B_m(P)\), the \(d_m\) are bounded,
so some layer passes. The forward calculation then gives
\(\operatorname{length} N_\varnothing=\lambda(X_1)\). At any
\(n\) with \(2^n>\lambda(X_1)\) no elementary divisor is truncated,
which proves the fixed-layer equivalence. In particular failure at
one layer gives no obstruction to passing later.

**Relation to existing results.** These families satisfy the
irreducible prediction in [Greenberg, Conjecture 1.11](https://arxiv.org/pdf/math/9809206#page=8).
[Lin–Yin, §1.4 and Theorem 5.2](https://arxiv.org/pdf/2609.31527)
distinguish this case from their isogeny result for reducible
two-torsion. The semistable statement on p. 403 of
[Matsuno, Theorem 5.1](https://doi.org/10.1142/S1793042108001468)
assumes initial vanishing and propagates it to positive squarefree
twists. On the common coprime odd positive range the increments
agree, since \(g_q=2^{v_2((q^2-1)/8)}\) by squaring in
\(1+4\mathbb Z_2\). Here the finite test supplies the initial
vanishing. Negative odd fundamental discriminants follow directly
from the same local arguments. This comparison makes no priority
claim or assertion about the frequency of passing curves by height.

### Vanishing by residual descent

For \(\mu\) alone there is a shorter proof. The extra dimension in
the test bounds the obstruction to descending the dyadic condition.
This proof also explains which restrictions on twists can be removed.

**Theorem (Residual criterion for each sign).**
Here allow **any** \(E/\mathbb Q\) with good ordinary reduction at
two and irreducible \(V=E[2]\). Fix a sign \(\epsilon\). Define
\(B_m^\epsilon\) by the same odd unramified and dyadic zero-projection
tests as \(B_m\), imposing also the local two-Kummer image of
\(E^{(D_\epsilon)}\) at every real place, where
\(D_+=1,\ D_-=-3\). Use the canonical identification of the
two-torsion of quadratic twists. Then the following are equivalent.

* \(1+\dim B_n^\epsilon<2^n\) for some \(n\ge1\).
* \(X_D\) is \(\Lambda\)-torsion with \(\mu=0\) for some odd
  fundamental discriminant of sign \(\epsilon\).
* This holds for every such \(D\), including \(1\) for the positive
  sign and allowing common factors with the conductor.

For \(\Delta_{\min}<0\), complex conjugation acts as a transposition
and \(H^1(\mathbb R,V)=0\), so the **same test covers both signs**.
For positive discriminant the statement keeps the two real conditions
separate. No formula for \(\lambda\) in this wider setting is asserted.

**Proof.** The residual image is \(C_3\) or \(S_3\). Its order-three
subgroup survives over \(F_\infty\), so both \(V\) and the discrete
two-primary torsion of every twist have zero global invariants there.
Restriction is injective in degree one for these coefficients.
The ordinary line and quotient modulo two are unchanged by twisting
at two, since every \(D\) here gives an unramified character there.
At real places the Kummer conditions agree for a given sign by real
isomorphism. These conditions descend and ascend in the totally real
tower, since each map of real completions is an isomorphism.

Put \(W=\bigcup_m B_m^\epsilon\) under restriction. By
inflation–restriction, \(W^{\Gamma_n}\) descends uniquely to
global cohomology at \(F_n\), where
\(\Gamma_n=\operatorname{Gal}(F_\infty/F_n)\). Odd inertia is
unchanged. The dyadic projection of a descended class lies in
the kernel of local restriction, which is
\(\operatorname{Hom}_{\rm cont}(\Gamma_n,\mathbb F_2)\)
by total ramification and triviality of \(V^-\). This space has
dimension one. The kernel of the projection on descended classes
is \(B_n^\epsilon\). As \((1+t)^{2^n}-1=t^{2^n}\) in characteristic
two, we obtain
\[
  \dim W[t^{2^n}]\le 1+\dim B_n^\epsilon.
\]
Each \(w\in W\) is fixed at some finite layer, so \(t^j w=0\)
for some least \(j\ge0\). If \(j\ge2^n\), then
\(t^{j-2^n}w,\ldots,t^{j-1}w\) are independent in \(W[t^{2^n}]\),
contradicting the bound at a passing layer. Hence \(W=W[t^{2^n}]\)
is finite. Conversely bounded dimensions clearly give a passing
layer.

It remains to compare boundedness with the classical group. Fix
\(D\) of sign \(\epsilon\) and write \(S_m=\operatorname{Sel}_2(E^{(D)}/F_m)\).
The dimensions of \(S_m\) and \(B_m^\epsilon\) differ by a bounded
amount, uniformly in \(m\).

* At odd primes of good reduction for the twist, the Kummer
  subspace equals the unramified space. Inclusion follows by
  unramified division as above, and both dimensions equal
  \(\dim V^{\mathrm{Fr}_v}\) by reduction and the finite-field
  calculation at the place \(v\). At the remaining odd primes \(q\) there are at most
  \(g_q\) places and each local \(H^1(V)\) has dimension at most
  four by the local Euler characteristic and duality.
* At \(k=F_{m,2}\), put \(h=\dim V^{G_k}\). The Kummer image
  has dimension \([k:\mathbb Q_2]+h\) by taking the quotient by
  doubling on the local points, which have an open subgroup
  isomorphic to \(\mathbb Z_2^{[k:\mathbb Q_2]}\). The kernel
  of projection to \(H^1(k,V^-)\) has the same dimension. Indeed
  \(H^1(k,V^+)\) has dimension \([k:\mathbb Q_2]+2\) by local
  squareclasses, and the connecting map from \(H^0(k,V^-)\)
  has rank \(2-h\). The Kummer image projects into the unramified
  line as above. Thus their intersection has codimension at most
  one in each.

Imposing the intersections costs at most the sum of those local
codimensions on either global group. For the local dimension formulas
and the open subgroup see [Milne, I.2.3, I.2.8 and I.3.3](sources/milne-arithmetic-duality-2006.pdf).
By the same Kummer and restriction argument as above,
\((X_D/2X_D)^\vee=\bigcup_m S_m\). This group is finite exactly
when the dimensions are bounded. Compact Nakayama over \(\mathbb Z_2\)
and the module criterion in the converse above finish the proof.

### Adding the analytic condition

**Theorem (Finite ordinary criterion).**
Return to odd squarefree conductor \(N\), good ordinary reduction
at two, image \(S_3\) and negative minimal discriminant with odd
valuation at every bad prime. Use \(B_n\) as in the one-layer theorem
and only the coprime twists of (4).
Take the plus modular symbol \(Y\) for the normalized newform, scaled
to have integral values generating the unit ideal over \(\mathbb Z_2\)
on all rational paths. Write \(Y(r)=Y\{\infty,r\}\). For \(n\ge1\)
form the polynomial modulo \((2,t^{2^n})\)
\[
 R_n=\sum_{j=0}^{2^n-1}(1+t)^j
 \left(Y(5^j/2^{n+2})-Y(5^j/2^{n+1})\right).
\]
Either of the following tests at **one** \(n\) suffices for (4) on
**all** the indicated twists. Write \(d=d_n\).
* \(d<2^n\) and \(\operatorname{ord}_t R_n=d\).
* \(d<2^n\) and \(v_2(Y(0))=1\).

In the second case the base Selmer group vanishes. In the first it
vanishes exactly when \(v_2(Y(0))=1\). Whenever it vanishes the
central-value graph on all transpositions is Rado, with pair test
\(v_2(L/\Omega)=2\). The two new factors each have index two.

### Normalizing the two signs

Use [Wiles, Theorem 0.4](sources/wiles-modular-elliptic-curves-1995.pdf#page=6)
and the optimal quotient \(J_0(N)\to E'\) in the isogeny class.
Its differential pulls back to \(\pm2\pi i f(z)\,dz\) by
[Česnavičius, Theorem 1.2](sources/cesnavicius-manin-semistable.pdf#page=2).
There is an odd degree isogeny \(E\to E'\). In an even degree kernel
the nonzero two-torsion submodule must contain all of \(V\), so
one factors out doubling repeatedly. The isogeny and its dual pull
minimal differentials back by two-adic units since their composition
is odd multiplication. They induce isomorphisms on period lattices
after localization at two, respecting conjugation. Both real curves
are connected, since complex conjugation is a transposition.

Let \(I\) be the integral of the newform differential on a path.
Let \(\Omega^+=\Omega_E\) and \(i\Omega^-\) be the positive real
and positive imaginary primitive periods of \(E\). Then
\[
              Y_+=2\Re I/\Omega^+,\qquad Y_-=2\Im I/\Omega^-
\]
are integral at two and agree modulo two. Here are details for
paths with cusp endpoints. For a good odd prime \(r\) of odd trace
(exists by the three-cycles), \(T_r\) acts by \(r+1\) on each
cusp at squarefree level. Indeed cusps are classified by the gcd
of the reduced denominator with \(N\), preserved by the Hecke
representatives. For the classification, reduce a primitive column
modulo \(N\). Upper triangular matrices are transitive on each
pattern of zero lower entries by the fieldwise calculation and CRT.
After matching first columns one can adjust the second by an upper
unipotent on the right, and lift using elementary matrices.
Thus \((T_r-(r+1))\) takes the path to an absolute cycle and
multiplies its integral by the odd integer \(a_r-r-1\).
The absolute cycles map onto the period lattice of \(E'\) by
connectedness of the optimal kernel (use the homology sequence of
complex tori and the Abel–Jacobi identification).
On a connected real elliptic curve the lattice is generated by
\(\Omega^+\) and \((\Omega^++i\Omega^-)/2\). Indeed twice each
period is in the sum of the two eigenlines, primitivity permits
only the simultaneous half shift, and the rectangular lattice would
give two real components. This proves the claim and primitivity of
both signs. In particular \(Y=Y_+\) up to a two-adic unit, with
\(Y_+(0)=2L(E,1)/\Omega_E\).

For the twist by \(D\) the real period is
\(\Omega^{\operatorname{sgn}D}/\sqrt{|D|}\). The change on
differentials has this absolute scaling by the twist isomorphism,
which interchanges the real and imaginary lines for \(D<0\).
For minimality, in completed-square coordinates use
\(D^3 g(x/D)\) for the monic cubic \(g\). Returning to a long
model with the original \(a_1,a_3\) is integral since \(D=1\bmod4\).
At old multiplicative primes \(c_4\) stays a unit, at two the
discriminant stays odd, and at new primes its valuation is six.
The simple-root cubic step gives
\(c_q=\# V^{\mathrm{Fr}_q}\) at \(q\mid D\) as in the
[local calculation](HECKE_RADO_VALUES.md#passing-to-central-values).
All old indices are odd. No twist has rational torsion since
reduction at two excludes odd torsion and \(V\) has no fixed vector.

### The two degrees and the constant term

We use the cochain and measure argument of the
[ordinary comparison](HECKE_431_ORDINARY.md), specifying the changes
that make it independent of the level.
Gauss summation gives the translated plus symbol in period units
\(\tfrac12\sum_{b\bmod |D|}\chi_D(b)Y_{\operatorname{sgn}D}(r+b/|D|)\).
Pairing opposite odd classes in the ordinary measure cancels the
half. Consequently the bounded series \(\mathcal L_D\) is integral
and has constant term \((1-\alpha_D^{-1})^2 L(E^{(D)},1)/\Omega_{E^{(D)}}\),
where \(\alpha_D\) is the unit root at two. At \(D=1\) its reduction
modulo \((2,t^{2^n})\) is \(R_n\) since \(\alpha_1\) is odd.
By the [translate identity](HECKE_431_ORDINARY.md#the-analytic-degree)
the mod-two series is multiplied at each added prime by
\(a_q[q]^{-1}-[q]^{-2}-1\), of order zero for odd trace and
\(2g_q\) otherwise. Hence the analytic order increases by \(b(P)\)
whenever finite.

Under either test, the algebraic theorem above identifies the
characteristic ideal with that of \(M_D\). For specialization at
\(t=0\) use the separate length calculation (15).
In particular the torsion and the two local indices at two have
lengths \(u,\ u-(e-m),\ e-m\), where \(u=v_2(1-\alpha_D)\)
and \(e,m\) count local invariants on the full and formal
discrete modules in length. They add to \(2u\), regardless of
splitting. Thus the distinguished characteristic polynomial
\(f_D\) of \(t\) has
\[
   v_2(f_D(0))=2u+\sum_{q\in P}v_2(c_q)
                   +\operatorname{length}\operatorname{Sel}_{2^\infty}(E^{(D)}).
\]
The equality includes simultaneous infinities.

By [Kato, Theorem 17.4(1)–(2)](https://www.numdam.org/article/AST_2004__295__117_0.pdf#page=158)
with the [real component and lattice conventions](HECKE_431_ORDINARY.md#katos-divisibility-and-equality),
\(f_D\mid\mathcal L_D\) after inverting two. The twists are modular
and good ordinary at two. Part (3) is excluded. The divisibility is
integral since \(f_D\) is distinguished. In the first test both
orders modulo two equal \(d+b(P)\), so the quotient is a unit.
In the second test, first take \(D=1\). The analytic constant has
valuation \(2u\) and the algebraic constant has valuation at least
\(2u\). Divisibility forces equality and unit quotient already at
the base. Hence the base analytic order is \(d\), reducing to the
first test. Comparing constant terms proves (4).

The bound on \(B_n\) cannot be dropped from this proof merely from
base Selmer vanishing. A free residual summand would evade the
argument that recovers integral divisibility from rational divisibility.
Failure of a test at a particular layer is inconclusive.

## Six tests, including a failure of base vanishing

**Proposition (Quartic layer certificates).**
Each displayed curve has \(\Delta_{\min}=-N\) and satisfies the first
ordinary test at \(n=2\). The column \(Y_0\) is the absolute integer
value at zero for the primitive integral generator. The four bits are
the differences in \(R_2\) in order \(1,5,9,13\bmod16\).

| \(N\) | \([a_1,a_2,a_3,a_4,a_6]\) | \(Y_0\) | bits | class group | \(s\) | \(h\) | \(d\) |
|---:|:---|---:|:---:|:---:|---:|---:|---:|
|307|[1,1,0,0,−1]|2|1111|1|2|3|3|
|431|[1,−1,1,−9,−8]|2|0101|\(C_4\)|3|5|2|
|433|[1,0,0,0,1]|0|0101|\(C_2\)|2|4|2|
|503|[1,−1,0,2,−1]|2|1010|\(C_4\)|3|5|2|
|537|[1,0,1,1,−1]|2|1010|\(C_4\)|2|4|2|
|741|[1,1,0,−2,−3]|2|1111|\(C_4\)|2|3|3|

**Corollary (Six classical Selmer families).**
For all six curves, \(\mu(X_D)=0\) for every odd fundamental
discriminant, including \(1\), by residual descent. For \((D,N)=1\)
also \(\lambda(X_D)=d+b(P)\). The last column alone gives the base
\(\lambda\). For example at 431 the model has \(a_7=2\) and
\(a_{13}=-2\) by counting points modulo the two primes. Thus
\(D=-7\) gives \(\lambda=2+2\cdot2=6\) and \(D=13\) gives
\(\lambda=2+2\cdot1=4\). At 433 the base \(\lambda\) is two even
though the base Selmer group is nonzero. Indeed
\((0,1)\) lies on the 433 model and is nontorsion, since \(S_3\)
excludes rational two-torsion and reduction at two excludes odd
torsion. Thus the rational points have positive rank.

**Proof and replay.** Run the [exact checker](hecke-slice-profiles/replay/check_rado_family.py)
from the root with Python 3.12.3 and PARI/GP 2.15.4.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_rado_family.py --algebraic-only
python3 research/arithmetic/hecke-slice-profiles/replay/check_rado_family.py
~~~

Both modes check squarefreeness, the discriminant, conductor, odd trace at
two and cubic irreducibility. The first computes the class group,
\(s,h,d\) and the strict bound \(d<4\), skipping the modular symbol
routine. This suffices for the corollary by the algebraic theorem.
The second also checks the analytic condition for (4).

In the full rational weight-two symbol
space, use \(T_2\) alone for 307 and 433, also \(T_3\) for 431 and
503, and also \(T_5\) instead of \(T_3\) for 537 and 741. The joint
space at the computed eigenvalues has dimension two with one plus
line. Integration gives the desired nonzero plus symbol there by
Hecke equivariance and the period argument. The checker verifies
the relations on all path generators and divides by their content.
Modulo two, \(1111\) gives \(t^3\), \(0101\) gives \(t^2+t^3\),
and \(1010\) gives \(t^2\).

For the algebraic calculation put \(F=F_2=\mathbb Q(\pi)\),
\(\pi^4-4\pi^2+2=0\), and adjoin one division abscissa to get \(L\).
The permutation module on three roots is the constants plus the
even-sum module \(V\). Thus by Shapiro and Kummer the classes before
the dyadic test are the kernel of norm on squareclasses with even
valuations away from two. Restricting to inertia and decomposing
its orbits proves this also at ramified odd places, as in the
[quartic calculation](HECKE_431_ORDINARY.md#the-algebraic-degree).

The checker certifies the degree-twelve field of signature \((4,4)\),
its class group and generation by dyadic primes. Hence the class
group after inverting two is trivial, also on the two-part for \(F\)
by extension and odd norm. If \(s\) is the number of dyadic primes
of \(L\), the two-unit squareclass dimensions are \(8+s\) and \(5\)
by the unit theorem. Norm is split by inclusion. The unique prime
\(f\) where the abscissa has negative valuation has local degree
one over \(F\), and labels the formal point. The étale projection is
its coordinate in the even-sum model. Project a two-unit \(z\) to
the norm kernel by \(zN_{L/F}z\). Its coordinate at \(f\) is the
product of the local norms at the **other** dyadic primes, modulo
squares. This works also when there is just one other prime of
relative degree two.

Pair the projection against \(\pi,1+\pi^j\) for \(j=1,3,5,7,8\).
Their local binary Hilbert matrix has rank six, the full dimension.
By the projection formula the required symbol is the product of
symbols of \(z\) against the test element at the other primes.
The checker evaluates this on all two-unit generators, reducing
factored exponents modulo two, and obtains rank \(h\). Thus
\(1+\dim B_2=1+(8+s)-5-h=d\), as claimed. At 431 the bits and
ranks also agree with the [separate normalization and field model](HECKE_431_ORDINARY.md#replay-and-scope).
Changing the first bit or the asserted Hilbert rank at 307 is
rejected in internal negative controls. The algebraic mode also
rejects a forced boundary value \(d=4\) and passes with the symbol
routine replaced by an error. These computations certify
the inputs at one layer. The implication for all twists uses the proof.

In particular \(537=3\cdot179\) and \(741=3\cdot13\cdot19\)
are composite examples. The 433 curve has \(L(E,1)=0\), so (4)
gives nonzero base two-Selmer and (2) fails. This separates the
comparison theorem from the graph theorem even with prime conductor,
ordinary reduction, negative prime discriminant and all indices one.

**Open question (Frequency of the algebraic test).**
Among elliptic curves over \(\mathbb Q\) ordered by the naive height above, does
a positive lower proportion satisfy the ordinary theorem's curve
hypotheses and \(d_2<4\)? More generally, does this hold at some
fixed \(n\) with \(d_n<2^n\)? This asks for vanishing with
\(\lambda(X_1)<2^n\). The six curves were selected examples.
Neither their count nor density inside a fixed twist family
estimates this proportion.

## Positive density inside twist families

**Corollary (A central-value family).**
Fix any curve satisfying the hypotheses and one test of the finite
ordinary criterion, with \(v_2(Y(0))=1\). This includes five rows
above. Among positive squarefree \(d\le X\) with
\(d\equiv1\bmod8\) and \(d\) a nonzero square modulo every
\(\ell\mid N\), the proportion for which \(E^{(d)}\) gives a
Rado graph by \(V_E(dpq)=0\) on the progression below tends to
\[
                 \rho=\prod_{j\ge1}(1-2^{1-2j})=0.41942\ldots .
\]
This population of \(d\) itself has positive density among integers
by the squarefree sieve (expand \(\mu^2\) over square divisors).
For each \(d\), take all primes \(p\) in one reduced progression
modulo \(8Nd\), congruent to \(1\bmod 8d\) and with negative
residual sign. Such classes exist since at least one odd prime
divides \(N\), all its bad valuations are odd, and \(d\) is coprime
to \(N\). The progression is chosen before testing any edges. For each successful
base twist every pattern on \(m\) fixed vertices has relative density \(2^{-m}\)
within it, also in compatible refinements.

**Proof.** By [Smith II, Case 2.13, Theorem 2.14 and Example 3.3](https://arxiv.org/pdf/2207.05143v2#page=9)
the initial two-Selmer dimension with fixed local twists has the
limiting alternating-matrix law in its parity. Here \(V_0\) consists
of two, infinity and the bad primes. Use \(E[2^\infty]\) with its
usual local conditions. All quadratic characters are admissible and
favoured. Indeed the only residual submodules are zero and the whole,
and quotient by the latter is multiplication by two, giving both
Tamagawa ratios one. The centralizer is scalar and a universal class
would vanish on the residual kernel, hence globally. The parity
character is the sign.
The trivial local tuple is represented by 1. Its characters correspond
exactly to the stated \(d\), including **all** square residues at the
bad primes, with Smith's height \(d\). Their parity is even since the
base group vanishes. The first dimension is the actual two-Selmer
dimension because rational two-torsion is zero. For nullity zero
the probability in size \(2k\) is \(\prod_{j=1}^k(1-2^{1-2j})\)
by counting symplectic bases. See also the [finite count and moment
interpolation details](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/P11.tex)
for the conventions in Smith II v2.

On the specified prime progression every old prime dividing \(d\)
splits in the new twist, so its Kummer condition is fixed even if it
came from a completely split cubic. At the original bad primes
unramified twisting suffices. Thus (3) holds whenever the new base
group vanishes. Conversely nonzero base group precludes the extension
property already on a single type, by the necessity proof (choose
the obstructing prime in the progression). All products involved
remain odd fundamental discriminants prime to \(N\), so (4) applies
to the combined twist. In raw period units the pair threshold is
\(2+\sum_{\ell\mid d}v_2(c_\ell(E^{(d)}))\), since the indices
at the old twisting primes are unchanged. This proves the equivalence
and hence the limiting proportion. The vertex density here can
depend on \(d\). This argument does not give (2) on every transposition
of every such base twist.

## Higher weights and the remaining analytic input

**Corollary (Prescribed weights).**
On each of the five successful curves, and each successful base
twist on its indicated progression, one can realize every countable
array of nonnegative integer pair weights by
\(\tfrac12 V_E(db_i b_j)\) on a subsequence of increasing pairwise
coprime positive odd squarefree \(b_i\) prime to \(Nd\). Take \(d=1\)
for the original curves. All pair values are nonzero and the
two-primary Tate–Shafarevich group is \((\mathbb Z/2^k)^2\) for
weight \(k\). An independent Jacobi sign can specify adjacency.

**Proof.** Here are the specializations needed in the
[countable construction](HECKE_RADO_COLOURS.md#constructing-the-countable-graph).
Write \(B=E^{(d)}\). Choose the indicated progression, and reserve
a disjoint progression of such primes for the auxiliary readings
(split the first progression by a fresh prime). For a nonedge
\(p_i,p_j\) the marked plane has basis the two singleton classes.
Their exterior products over any finite set of distinct pairs are
independent by the separate ramification. Multipliers supported on
three-cycles, locally square at the bad primes of \(B\), at two and
at infinity, preserve these spaces. At their own primes local \(H^1\)
is zero by the Euler characteristic and duality. At vertex primes
the unique transverse line is unchanged.

Apply [Theorem G](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex)
and [Theorem H](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex)
to the finite list of pair twists with previously chosen factors,
including the base curve to enforce its local restrictions. They
require a common marked \(S_3\) module, which is \(V\) throughout.
On each surviving plane the successive alternating pairing bits
are jointly fair by wedge independence. The first nonzero bit at
step \(k\ge1\) thus has probability \(2^{-k}\) on a nonedge,
multiplicatively across requested pairs. The lifting rule gives
two cyclic factors of order \(2^k\) and rank zero. Edges have
trivial two-Selmer throughout. Equation (4) reads these lengths
as valuations.

Explicitly enumerate the main primes \(p_j\) in order, and distinct
reserve primes \(r_{i,h}\). For \(i<j\) use weight zero on an edge.
Otherwise use the first \(h<j\) with \(r_{i,h}\) adjacent to \(p_j\),
defaulting to \(j\). At stage \(j\) choose a common admissible
three-cycle multiplier \(m_j\) for the twists \(B^{(b_i p_j)}\)
with \(i<j\) and \(B\), meeting the finite positive-density requests
just proved. Set \(b_j=p_jm_j\), larger than its predecessor.
All previous factors are bad for the relevant twists, so \(m_j\)
is coprime to them and locally square there. The extension density
on \(m\) specified old indices with weights \(k_i\) is therefore
\(2^{-\sum_i(k_i+1)}\) along the sequence by the independent prime
readings. Also \((b_j/b_i)=(p_j/b_i)\). The moduli \(b_i\) are
pairwise coprime and coprime to the progression modulus (exclude
its extra prime throughout, for example by taking it a transposition).
CRT gives any \(m\) signs with an additional factor \(2^{-m}\).
Successive extension realizes each countable prescription. This
uses no fixed theta series or uniform estimate for growing prefixes.

**Corollary (Conditional transfer by height).**
If the rank-zero two-part formula
holds for the twists in the height theorem whenever their full
two-primary Selmer group is finite, including nonvanishing in that
case, then (4) holds there. For infinite Selmer group, nonvanishing
is impossible by [Kato's finiteness implication](HECKE_PRIME_DEPTH.md#rank-zero-after-bounded-extra-ramification)
and modularity (these are twists of semistable curves). For finite
group the Kummer sequence identifies it with the two-primary part of
Sha. In particular [the October exact formula, Theorem 1.1 at
corank zero](sources/openai-exact-bsd-low-selmer-corank-2026-10-07.pdf#page=3)
would suffice. The full graph, matching and weighted conclusions
then extend to a positive lower proportion by height, using the
same proof with a progression of positive transposition primes and
no old multiplier. The rank converse alone gives no such valuation.
Alternatively [the December strong BSD formula](HECKE_FOUR_HEIGHT.md#5-reading-the-graph-in-central-values)
supplies (4) directly in both rank cases and gives the second-pairing
readings at valuation four and at least six.

**Open question (Unconditional central values by height).**
Can one prove the same positive lower density for the central-value
graph without the general leading-term input?
The height argument controls a strict two-Selmer group over
\(\mathbb Q\). It provides neither a distribution of the cyclotomic
\(B_n\) nor a distribution of the primitive symbol. To remove the
conditional input along this route, it would suffice to prove positive
lower density of semistable seeds passing the first finite test
(without a base unit requirement) inside the auxiliary family,
with strict group zero. The comparison would propagate to all four candidate
bases and their fresh twists by combining coprime discriminants.
No height estimate for this joint event or for a fixed Fourier
expansion across varying levels is claimed.
