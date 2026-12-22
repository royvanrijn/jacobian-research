# Saving a twisting prime in higher descent

Take \(E=[1,-1,1,-9,-8]\) and \(A=E^{(-17447)}\). Write \(A_m=A^{(m)}\).
Use the [opposite plane at 73 and 239](HECKE_PRIME_PAIRING.md).
The primes in \(\mathcal P\) are one modulo eight, nonzero squares
at \(431,73,79,239,743\), with \(t^3-t-8\) irreducible modulo the
prime and first pairing zero on that plane. This is a fixed Frobenius
set of prime density \(1/384\). All products here are squarefree.

The first failure at height \(h\) means that the entire plane survives
through \(2^h\)-Selmer and none of it lifts to \(2^{h+1}\)-Selmer.
[Theorem H](HECKE_PRIME_DEPTH.md#marked-higher-pairings-in-conductor-order)
gives infinitely many such products with \(h\) primes in conductor
order. We can replace the last **two** primes in the differencing
argument by **one** prime under the [short real character sum
conjecture (C)](HECKE_PRIME_SPIN.md#a-conditional-distribution-theorem).
The resulting law uses successive prime limits. It needs no
leading-term formula for central values. For \(h\ge3\) one can even
require **each prime separately** to give rank zero and exact
two-primary group \((\mathbb Z/4)^2\). The table gives the same
frequencies after this restriction for \(s=h-1\ge2\).

| First failure | Number of primes under (C) | Frequency in these successive limits | Entire two-primary group |
|---:|---:|---:|---|
| 2 | 1 | \(1/2\) | \((\mathbb Z/4)^2\) |
| 3 | 2 | \(1/4\) | \((\mathbb Z/8)^2\) |
| 4 | 3 | \(1/8\) | \((\mathbb Z/16)^2\) |
| \(h\ge2\) | \(h-1\) | \(2^{1-h}\) | \((\mathbb Z/2^h)^2\) |

The issue is the second pairing on the auxiliary varieties.
Even a proof of half-density on \(A_r\) alone would leave this
step open. We need a spin for a linear combination of pairings
on radicals that can be proper subspaces. We first give the
algebraic reduction without (C). The [third-pairing example](#two-fixed-multipliers)
shows exactly what the resulting distribution leaves undetermined.

## The comparison varieties

Write \(V=E[2]\), with additive Weil pairing \(e\). Take a finite set
\(D\subset\mathcal P\) and pairwise disjoint nonempty subsets
\(D_1,\ldots,D_d\) of \(D\). Put \(a_i=\prod_{p\in D_i}p\). For
\(J\subseteq[d]\) let \(K_J=\mathbb Q(\sqrt{a_i}:i\in J)\).
Allow a finite list of varieties \(B_i\), each the Weil restriction
from some \(K_{J_i}\) of \(A\) twisted by a product supported in \(D\).
Use their product principal polarisations in geometric coordinates.
The fields are independent in their specified square classes.
On two-torsion the module and its coordinate sum are
\[
 W_J=V[\operatorname{Gal}(K_J/\mathbb Q)],\qquad \pi_J:W_J\to V .
\]
An empty \(J\) gives the original module. The same proof allows
the different graph curves of Theorem H with common residual pairing
and individually admissible primes, using the common old places.

For a twist by \(m\) supported outside \(D\) on the permitted primes,
write \(F_{i,t}(m)=2^{t-1}\operatorname{Sel}_{2^t}(B_i^{(m)})\)
and \(B_{i,t}(m)\) for its alternating lifting form. The notation
\(B_t(m)\) without a list index refers to \(A_m\).
The radical at step \(t\) is \(F_{i,t+1}\).
We use the [comparison and its local conditions](HECKE_PRIME_DEPTH.md#marked-higher-pairings-in-conductor-order).
In particular \(F_{i,1}\) is fixed. The augmentation filtration
has factors \(V\), so there are no global invariants and local
\(H^1\) vanishes at every auxiliary prime, even one in \(D\).
The original places \(\Sigma=\{\infty,2,431,73,79,239,743\}\)
split in each quadratic change. The sum of the origin divisors
descends. The compatibility of the Selmer conditions and pairings
with restriction of scalars is [Morgan–Smith, Theorem 4.5 and
Example 4.6](https://arxiv.org/pdf/2206.13403#page=13).

Fix all first forms for a moving prime \(r\in\mathcal P\setminus D\).
They are Frobenian by the first step of Theorem H. In using
[Morgan, Proposition 3.3](https://arxiv.org/pdf/2309.02374#page=10)
one must include the terms at \(D\) from its cochain calculation,
as in [the difference formula](HECKE_PAIRING_CUBES.md#a-difference-lowers-the-height).
There the local inputs are coboundaries and the extra terms
use only the local square class of \(r\). Refine by those labels
and any fixed finite Frobenius test. On such a stratum put
\(L_i=F_{i,2}\), and take \(t_i\in\bigwedge^2 L_i\). We study
\[
 b(r)=\sum_i B_{i,2}(r)(t_i),\qquad
 t_*=\sum_{J_i=[d]}(\wedge^2\pi_{J_i})t_i
                \quad\text{in }\bigwedge^2 H^1(\mathbb Q,V).
 \tag{1}
\]
The maps on cohomology are understood. Only the terms involving
**all** the comparison indices enter \(t_*\).

## The local term at a reference prime

**Lemma (A spin on the surviving subspaces).**
If \(t_*\ne0\), up to a set of arbitrarily small upper prime density
the stratum is a finite union of Frobenius pieces on each of which
\((-1)^{b(r)}\) is a fixed Frobenius factor times a residue symbol
of the form [of equation (6)](HECKE_PRIME_SPIN.md#the-relation-on-embeddings)
with a loopless asymmetric relation. All fields are fixed on each
piece. No character sum estimate is needed for this identity.

**Proof.** Express the wedges as sums of simple wedges, making a
separate copy of the corresponding variety for every summand.
On their product \(B\) take the two input vectors \(x,y\) of
Selmer classes and write \(W=B[2]\) with orthogonal sum pairing \(e_W\).
Now \(b(r)=B^B_2(r)(x,y)\). Choose a prime \(p\) on this stratum,
discarding empty strata and finitely many exceptional primes.
Use \(C=B^{(p)}\) as base and the character \(\chi\) of \(pr\)
to get \(B^{(r)}\). The classes \(x,y\) lift to four-Selmer on both
sides by the choice of the stratum. We do not require the other
classes to lift.

Choose four-Selmer cocycles \(x_4,y_4\) on \(C\) and a primitive
\(d\gamma_4=y_4\smile x_4\) in \(\mu_4\). Kummer isotropy, Brauer
injectivity and subtraction of Kummer characters give the primitive
unramified outside \(\Sigma,D,p\), as in
[the four-coordinate lift](HECKE_PRIME_SPIN.md#a-four-coordinate-lift).
Normalise both cocycles to zero at \(r\), changing the primitive
accordingly. Frobenius minus one is invertible on \(W\) by the
filtration and hence on four-torsion. This needs only finitely many
normalisations through a fixed finite group. Write \(\gamma=\gamma_4\bmod2\).

We arrange \(\gamma(g_r)=0\), where \(g_r\) denotes arithmetic
Frobenius at a marked place over \(r\). This need not follow from
the first forms alone when \(p\) is present. Choose any \(k\)
distinct fresh odd primes \(\ell\) with \((\ell/p)=-1\),
unramified in all fixed fields so far. The \(k\) quadratic
characters of these positive primes are independent over those
fields by inertia. Outside a relative fraction \(2^{-k}\) by
Chebotarev, at least one has \((\ell/r)=-1\). Partition by these
labels. If necessary add the fourth-root Kummer cocycle of such
an \(\ell\) to \(\gamma_4\). Its reduction flips \(\gamma(g_r)\).
Quadratic reciprocity gives \((pr/\ell)=1\), so \(\chi\) is
trivial there. Include the chosen place among the old places.
These primes are only used to choose a primitive. None divides
the twisting parameter. The integer \(k\) may be arbitrarily
large before taking prime limits.

Put \(S_0=\Sigma\cup D\cup\{\ell\}\), omitting an unused \(\ell\).
The character \(\chi\) is trivial on \(S_0\). At \(p\) fix the label
\((r/p)\), hence the entire local character. Use the module
\[
 g(a,v,c)=(a,gv+a x(g),c+e_W(y(g),gv)+a\gamma(g)).
 \tag{2}
\]
We need a cocycle \(T_r=(\chi,U,S)\), equivalently
\[
 dU=x\smile\chi,\qquad dS=y\smile U+\gamma\smile\chi .
 \tag{3}
\]
Require \(U\) locally Kummer on \(S_0\), \(S\) unramified at \(r\),
and the tuple unramified outside \(S_0,p,r\).

Pass to \(R=\operatorname{Res}_{\mathbb Q(\sqrt{pr})/\mathbb Q}C\).
The sum-and-difference isogeny on paired four-Selmer lifts gives
\(X,Y\in\operatorname{Sel}_2(R)\) above \(x,y\) under coordinate
sum \(\pi\). Any two choices over \(x\) differ by a diagonal
Selmer class. Indeed the kernel in cohomology is diagonal by
exactness, and its preimage is Selmer by splitting on \(S_0\),
local vanishing at \(p,r\) and unramifiedness elsewhere. By
[naturality, Morgan–Smith, Theorem 1.3(ii)](https://arxiv.org/pdf/2103.08530v3#page=5)
a diagonal class \(\Delta z\) pairs against \(Y\) by
\(B^C_1(z,y)=0\), since \(y\) lies in the radical. Likewise for
\(X\). The isogeny has adjoint composite \([2]\), so **any**
such lifts give
\[
 B^R_1(X,Y)=b(r)+b(p).                                          \tag{4}
\]
This is where using surviving inputs, rather than assuming a
vanishing first form on the whole space, matters.

Write \(X=(x,u)\) in sum and second coordinates. Then \(U=u+\chi x\)
gives the first equation of (3). Conversely every such \(U\)
with the stated conditions works. The right side in the second
equation is locally exact on \(S_0\) by Kummer isotropy and at
\(r\) by normalisation. At all remaining places other than \(p\)
it is unramified. Reciprocity forces the invariant at \(p\) to
vanish too. Brauer injectivity gives \(S\), and quadratic characters
remove extra odd inertia and then the inertia at \(r\).
There is no prescribed value of \(S\) at \(p\).

With these conventions the local computation gives
\[
 b(r)+b(p)=\gamma_4(g_r)/2+S(g_r)+c_p(T_r|_{G_p}) .             \tag{5}
\]
Here \(c_p\) is a function of actual local cochains with the
fixed inputs on this piece. To check (5), use the cochain
\(f=(x_4,\widetilde U+\chi x_4)\) and the primitive
[in equation (4) of the spin calculation](HECKE_PRIME_SPIN.md#a-four-coordinate-lift).
The identities there use only the bilinear pairing and the
sum and second coordinate action. They apply componentwise to
\(W\). At a split place use a local four-Kummer lift with prescribed
sum \(x_4\). The invariant vanishes by isotropy, including for the
half of the \(\mu_4\) numerator since \(H^2(\mu_2)\to H^2(\mu_4)\)
is injective locally. At good places use unramified lifts. At
\(r\) only the cup of the displayed unramified bit with \(\chi\)
remains, and \(v_r(pr)=1\). At \(p\) the same primitive with the
local lift subtracted defines \(c_p\). More explicitly one may
take a coboundary lift there. The class \(X\) is a coboundary and
so is \(x_4\) since the torsion modules have filtrations by \(V\).
The two primitives of degree zero have matching reductions under
coordinate sum by absence of invariants. Lift them jointly using
\(R[4]\twoheadrightarrow R[2]\times_W C[4]\).
Thus identical \(T_r|_{G_p}\) give identical local terms, using
the same sections for the cochain lifts. We have not set that
term to zero.

**Holding the local term fixed.** Take the orbit \(\Omega\) of
\(o=(1,0,0)\) under (2) and its point field \(L\). We need no
transitivity on the larger affine space. The normalised \(g_r\)
fixes \(o\) and preserves the last coordinate. The place
\(\mathfrak r\) at \(o\) has degree one. Refine by the narrow
ray class of this place, using the modulus above \(S_0,p\),
with modulus 8 at two and one at odd finite places.
These are finite marked Frobenius data, using normal closures of
ray fields. For each occurring class fix one marked prime
\(\mathfrak b\mid b\) in the piece, and a solution \(T_b\) of (3)
with character of \(pb\). Use identical normalisations at \(b,r\).
Take a totally positive generator
\[
 (\alpha)=\mathfrak r/\mathfrak b,\qquad
 \alpha\equiv1\pmod{\text{finite modulus}} .
\]
The norm is \(r/b\). Take its Kummer cocycle in the permutation
module on \(\Omega\) and map a basis element to its point in (2).
Add the image to \(T_b\). At \(p\) every component of \(\alpha\)
in \(L\otimes\mathbb Q_p\) is a square. Choose the conjugate
square roots locally at the marked place over \(p\), one per
decomposition orbit and then by transport. This is a choice of signs
of global algebraic square roots for all embeddings. It makes the
permutation cocycle **identically zero** on \(G_p\). Thus the
last term of (5) equals the reference term.

At the other old places the added cocycle is a coboundary,
whose middle entry is a coboundary plus a multiple of \(x\).
At \(b\) and \(r\) its tame inertia value is \(o\), cancelling
the reference inertia at \(b\) and prescribing exactly the new
inertia at \(r\). Here the middle entry of \(T_b\) at \(b\) has
trivial inertia by local vanishing and the normalisation.
This proves the required local properties of the constructed
\(T_r\). Its added last coordinate at \(g_r\) is unaffected by
any change of root signs, since \(g_r\) preserves the last coordinate.
Telescoping round each Frobenius orbit \(\mathcal O\) in \(\Omega\)
with last coordinate one gives the symbol
\[
        \prod_{\mathcal O}
              \left(\frac{\alpha}{\mathfrak r_{\mathcal O}}\right)_L .
 \tag{6}
\]
The other sign in (5) involves only \(b(p)\), \(\gamma_4(g_r)/2\),
\(S_b(g_r)\) and the frozen \(p\)-term. Include the finitely many
reference data in one fixed Galois field \(M\), discarding its
ramified primes. For a chosen Frobenius representative \(g\)
in this group, pass to \(M^{\langle g\rangle}\) as in
[the relation on embeddings](HECKE_PRIME_SPIN.md#the-relation-on-embeddings).
The embeddings above the points with last coordinate one form
the distinguished row, invariant under \(\langle g\rangle\).
Taking norms gives exactly the directed symbol there, with fixed
residue and sign weights. There is no loop since \(o\) has last
coordinate zero. This argument counts marked primes with the
constant fibre factor for the conjugacy class. One can first fix
the representative in the smaller field and extend it for each
class in the enlarged field. No new reference solution is needed.

**Finding an asymmetric edge.** Let \(N\) be the kernel of the
joint action on \(V\) and the quadratic fields of the \(D_j\).
On \(N\) the two evaluations are homomorphisms. Put
\(Q(h)=e_W(y(h),x(h))\). The cochain identity gives
\[
               \gamma(h^{-1})+\gamma(h)=Q(h).
 \tag{7}
\]
It suffices to find \(Q(h)=1\). The edges from the distinguished
embedding towards \(h\) and \(h^{-1}\) then have opposite indicators,
and by translation one direction has no reverse.

The evaluation of \(N\) on the span of all projected inputs
surjects onto the space of linear maps from that span to \(V\).
Indeed \(H^1(S_3,V)=0\) by the normal subgroup of order three,
\(V\) is simple with endomorphisms \(\mathbb F_2\), and a proper
evaluation submodule in a sum of copies would give a linear
dependence. Passing to the quadratic compositum loses no
evaluations since this module has no trivial quotient.
Choose \(v,w\in V\) with \(e(v,w)=1\), and linear functionals
\(\lambda,\mu\) with \((\lambda\wedge\mu)(t_*)=1\).
Choose \(h_1,h_2\in N\) evaluating on the projections by
\(v\lambda,w\mu\) respectively.

Start at \(h_1\) and commute successively with inertia at one
prime of each \(D_j\), obtaining \(c\in N\). For \(d=0\) set
\(c=h_1\). Conjugation of evaluations on \(N\) is equivariant.
Hence each commutator applies a permutation difference to the
values of both cocycles. The product kills every proper subset
module, and on a full module gives the diagonal of the coordinate
sum, since \(\prod_j(1+\sigma_j)\) is the group norm.
Thus \(Q(c)=0\) since all its entries are multiples of \(v\).
Expanding the two cross terms gives
\[
                 Q(h_2 c)+Q(h_2)=(\lambda\wedge\mu)(t_*)=1 .
\]
One of these two elements supplies (7). Only the action on the
orbits is needed, so their images work in every enlargement of
the fixed field. This proves the lemma.

## From a single spin to all heights

**Theorem (One fewer moving prime).**
Assume (C). Prescribe the earlier forms through height \(j-1\)
on the list, \(j\ge2\). Use a character of the \(j\)-th forms
given by wedges on \(F_{i,j}\) for which (1) has \(t_*\ne0\).
Extend the sign by zero off the prescribed history. Its average on
products of \(s\ge j-1\) distinct primes tends to zero in successive
prime limits. Each prime may range in its own fixed positive-density
Frobenius subset of \(\mathcal P\).

Specifically use independent uniform choices up to \(X_1,\ldots,X_s\)
in the respective sets, omitting \(D\) and repeated primes. For
the average \(M\) the assertion is
\[
 \limsup_{X_1\to\infty}\cdots\limsup_{X_s\to\infty}|M|=0 .
 \tag{8}
\]
Thus the last range grows first. No assertion that the inner
limits exist for each fixed choice of the earlier primes is needed.
In fact (8) holds uniformly after multiplying the sign by
\[
           \prod_{i=s-j+2}^{s} w_i(\mathbf p_{\widehat i}),
              \qquad |w_i|\le1.
\]
Each weight can use every prime except the indicated one and can
depend on the cutoffs. The last \(j-1\) positions are the active
ones. For \(s=j-1\) this permits any bounded number of factors
each depending on a proper subset, by grouping them according to
one omitted position.

**Proof.** For \(j=2,s=1\), the lemma and the
[directed-relation estimate](HECKE_PRIME_SPIN.md#linear-sums)
give cancellation on each fixed piece. The proof of that estimate
uses (C) for the short progressions, and the asymmetry in both
the square sieve and the bilinear sum. It allows arbitrary fixed
degree and finite Frobenius tests. The original spin theorem of
[Koymans–Milovic, Theorem 1 and §2.5](https://arxiv.org/pdf/1809.09597)
has additional Galois and inverse exclusions, so it is their
short-sum conjecture that we use here. Take the prime limit for
each fixed \(k\) in the lemma, then let \(k\) tend to infinity.
The only weight at this step omits the moving prime, so is
constant. A finite partition by histories costs nothing.
For any surplus positions \(s>j-1\),
freeze the first \(s-j+1\) primes and absorb them as twists,
enlarging \(D\) without changing the comparison subsets.
The two-Selmer spaces and coordinate sums are unchanged. The
weights on the remaining variables still omit their indicated
positions. It therefore suffices to do the induction with \(s=j-1\).

For \(j>2\) use the orthogonal comparison
[of Theorem H, equation (*)](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex).
Here are the details that allow the shorter average. Give repeats
value zero and use the independent product measure. This changes
the normalised average by \(o(1)\) in (8). Apply Cauchy–Schwarz
in the last \(s-1\) variables, discarding \(w_1\) before
expanding the square in the first prime. Each remaining product
\(w_i(a,\cdot)\overline{w_i(b,\cdot)}\) omits its \(i\)-th
variable. Thus the weights have exactly the required form with
one fewer active position. The diagonal costs at most the reciprocal of the number
of first choices. Fix two distinct first choices \(a,b\).
For each variety include its twists by \(a,b\) and
\[
 \operatorname{Res}_{\mathbb Q(\sqrt{ab})/\mathbb Q}
                    (B_i^{(a)})_{\mathbb Q(\sqrt{ab})}.
\]
Adjoin \(\{a,b\}\) as the last comparison subset. Partition the
remaining product by the enlarged list's forms through \(j-2\).

On each part, the two original history indicators use only
height \(j-1\) forms on the two twists. If they hold, the sum of
the two original \(j\)-th readings is evaluated on the new
height \(j-1\) form using lifts orthogonal to the kernel of
the new coordinate sum. For clarity, paired \(2^j\)-lifts \(u\)
of a common input give \(2^{j-2}\phi u\) for the sum-and-difference
isogeny \(\phi\). This projects to the input since
\(\phi^\dagger\phi=[2]\). Pairing it against a kernel element
gives zero by adjunction, and pairing two such lifts gives
the sum of the old readings. Two orthogonal choices differ
in the radical of the kernel restriction. This calculation
requires no full survival on the restriction.

Extend the product of signs to formal tuples of height \(j-1\)
forms by zero if either history or any required lift fails.
Translate just the full-index forms by the pullback of a common
alternating form \(\beta\) on the projected span. The history
tests do not change. The added forms factor through the new sum,
so the orthogonality tests do not change either. Coordinate
sums compose, hence the sign changes by \((-1)^{\beta(t_*)}\).
One may take \(\beta\) on the ambient cohomology space, extending
from the finite span of old and new projected classes. Therefore
in the finite Fourier expansion every occurring character is
nontrivial under the full-index translations, which is exactly
the nonzero wedge condition at height \(j-1\). If the projected
span is too small to see the translation the function is zero.

By induction the weighted cross average vanishes uniformly in the remaining
\(s-1\ge j-2\) ranges. There are finitely many pairs for fixed
\(X_1\), so no uniform bound in \(a,b\) is required. Now let
\(X_1\) grow to remove the diagonal. This proves (8).

**Corollary (Exact primary groups).**
Under (C), for \(s\ge1\) and the successive sampling in (8),
the first failure on \(A_m\) has the following law through
height \(s+1\).
\[
 \Pr(\text{first failure at }h)\longrightarrow 2^{1-h}
 \quad(2\le h\le s+1),\qquad
 \Pr(\text{survival to }s+2)\longrightarrow 2^{-s}.
\]
For \(s\ge2\) this still holds if each individual prime must give
first failure at height two. In particular infinitely many products
of \(h-1\) distinct
primes give rank zero and \(\Sha(A_m/\mathbb Q)[2^\infty]
\simeq(\mathbb Z/2^h)^2\).

**Proof.** The first form is zero by additivity and the
[point on the base](HECKE_PRIME_PAIRING.md#how-to-find-a-pencil).
On the surviving plane the unique nonzero wedge gives, by (8),
equal masses for stopping and surviving, without conditioning
on a density-zero event. Iterate. A first failure at \(h\)
excludes a rational point of infinite order since its primitive
class would survive. With rank zero, Kummer identifies the plane
with primary two-torsion. Its two generators lift from order
\(2^h\), while no element of order \(2^{h+1}\) can exist.
This gives the exact group. Every finite set of primes can be
excluded. These twists introduce squared conductor primes.

For the restriction on the individual primes, each single-prime
indicator has mean tending to \(1/2\) under (C). At heights
\(3\le j\le s+1\) each such weight omits at least one of the
last \(j-1\) positions. At height two we need a separate check
because the last prime itself carries a weight. Freeze every
prime except the last two \(a,r\), writing \(m=uar\). Apply
Cauchy–Schwarz in \(r\) to remove its weight and pair distinct
choices \(a,b\). By [the quadratic law](HECKE_PRIME_PAIRING.md#reciprocity-on-all-subproducts)
\[
      B_2(uar)+B_2(ubr)= B_2(ua)+B_2(ub)+B_2(a)+B_2(b)
                            +D_a(r)+D_b(r),
\]
where \(D_a(r)=B_2(ar)+B_2(r)\). The last two differences are
independent fair bits on \(\mathcal P\) by the
[prime difference calculation](HECKE_PRIME_PAIRING.md#what-the-difference-law-implies-for-one-moving-prime).
This cross term vanishes in the inner limit and the diagonal
disappears as the penultimate range grows. Here all positions
range over \(\mathcal P\) before the individual restrictions.
If a position also has a fixed Frobenius condition, multiply
its weight by that indicator before applying Cauchy–Schwarz.
Thus the same signed estimates hold with the indicators inserted.
Divide by the limiting mass of the Frobenius restrictions and
then by \(2^{-s}\) for the individual failures within those sets. In particular
among pairs with both individual groups exactly \((\mathbb Z/4)^2\)
and rank zero, the product has rank zero and exact group
\((\mathbb Z/8)^2\) with successive frequency \(1/4\).

For graph curves with a common admissible set the same argument
applies on the branch of any fixed first history obtained from
the prime labels. At each subsequent step it gives uniform
alternating pairings when the projected exterior squares are
independent, by Fourier inversion. For instance on the three
planes of the four-cycle the initial triple is \(011\).
Choose the first prime to change it by \(011\) and all remaining
primes to change it by \(000\), positive-density choices by
[Theorem G](HECKE_PRIME_DEPTH.md#simultaneous-casselstate-pairings).
Both choices lie in \(\mathcal P\). Since the three wedges are
independent, two such primes give all three exact primary groups
\((\mathbb Z/8)^2\) simultaneously with limiting probability
\(2^{-6}\) under (C), within those labels.

## What labels on all smaller products miss

**Corollary (A last bit invisible on every proper subproduct).**
Assume (C). Take \(h\ge3\) and \(s=h-1\) primes in \(\mathcal P\).
Give each proper subtuple an arbitrary label in a set of bounded
finite size. Even given all labels and survival of the full
product to \(2^h\)-Selmer, every binary predictor of the full
\(h\)-th bit has success probability tending to \(1/2\) in (8).
This includes labels recording the entire histories through any
fixed height on the proper products. One may also require first
failure two on every individual prime.

**Proof.** Sum over label patterns. For each pattern its indicator
is a product of proper-subtuple weights. The predictor sign is
constant there since survival specifies the entire earlier history
on the full plane. The highest-step estimate in (8) kills every
term uniformly. The number of patterns is bounded independently
of the ranges, so the total correlation tends to zero. Survival
has limiting probability \(2^{2-h}\), or joint probability
\(2^{-s}2^{2-h}\) with the individual restrictions, which are
themselves proper-subtuple tests. Division proves the claim.
The assertion concerns predictions from separately evaluated
labels. It imposes no bound on a procedure using the primes
jointly or sending an unbounded label.

## Two fixed multipliers

**Theorem (Third pairings modulo simultaneous reversal).**
Assume (C). Fix \(n\) distinct multipliers from \(\{1\}\cup\mathcal P\).
For a single moving \(r\in\mathcal P\) the \(n\) second bits
\(B_2(ar)\) are independent fair bits in relative natural density.
Conditional on any of their patterns, on the surviving coordinates
the third bits are uniform **modulo adding the constant one**.
The latter assertion holds even after a fixed finite Frobenius
refinement on which the prescribed pattern has positive density.

In particular the relative density of seeing both third outcomes
among the survivors is
\[
                        1-2(3/4)^n+2^{-n}.                        \tag{9}
\]
For \(a=15193,331217\) this gives \(1/8\). Both original multipliers
have [points forcing indefinite survival](HECKE_PRIME_PAIRING.md#the-full-first-pairing-field-misses-a-lift).
On this event one of the two curves \(A_{15193r},A_{331217r}\)
has rank zero and exact two-primary group \((\mathbb Z/8)^2\),
while the other retains the entire plane at 16-Selmer.

**Proof.** The differences \(D_a(r)=B_2(ar)+B_2(r)\) for \(a>1\)
are independent Frobenius bits by the
[fixed-multiplier calculation](HECKE_PRIME_PAIRING.md#what-the-difference-law-implies-for-one-moving-prime).
Under (C) the [individual spin law](HECKE_PRIME_SPIN.md#a-conditional-distribution-theorem)
makes \(B_2(r)\) fair on each of their joint strata. This proves
the first assertion, including when multiplier one is omitted.

On the surviving coordinates take any nonempty even subset.
Group it into disjoint pairs \(\{a,b\}\). For each use
\[
 R_{ab}=\operatorname{Res}_{\mathbb Q(\sqrt{ab})/\mathbb Q}
                              (A_a)_{\mathbb Q(\sqrt{ab})}.
\]
The two full planes at \(ar,br\) survive through height three.
The [full-survival calculation (2)](HECKE_PAIRING_CUBES.md#a-difference-lowers-the-height)
applies with common twist \(ar\) and quadratic change \(ab\).
The old places split and \(H^1\) vanishes at every auxiliary prime,
including \(a,b\) when prime. Overlap between the common twist and
the changing field is therefore harmless. The coordinate sum on
two-Selmer is onto, and the second form on \(R_{ab}^{(r)}\) is
the pullback of \(B_3(ar)+B_3(br)\). In particular we may use
any two fixed lifts of the marked plane basis on this factor.

Partition by all first forms for the restrictions and twists.
Discard parts on which a required lift is unavailable. The prescribed
**second** bits on the elliptic factors are still conditions.
Expand their indicators into signs. Every resulting character
contains the chosen second evaluation on each paired restriction
and possibly some second evaluations on elliptic factors. In
the asymmetric-edge argument for (7), commute with inertia at
one prime of the first pair only. That difference is the norm
on this pair and kills all other modules by disjointness.
Thus the cross term is the original plane wedge, regardless
of the other signs. This is the proof of the spin lemma with
only this pair tested, even though the other pairs have their
own fields. The directed estimate gives mean zero on every
part, including any fixed Frobenius refinement. The nontrivial
characters of the quotient by simultaneous reversal are exactly
these nonempty even subsets. Fourier inversion gives the claim.

The number \(k\) of survivors is binomial with parameters
\(n,1/2\) in the limit. For \(k>0\) the probability of agreement
is \(2^{1-k}\), and for \(k=0\) the mixed event is empty.
Averaging gives (9).

Two qualifications matter. First, at most one fixed multiplier
can have a third bit governed by a finite Frobenius field on its
survival set, even allowing relative density-zero errors. Otherwise
the compositum would predict their difference on a common survival
set of relative density \(1/4\). The same argument excludes two
multipliers each missing one outcome except on finitely many
primes. **Multiplier one could still be exceptional.** The quotient
law never selects the missing common sign. Second, the unconditional
spin identity only reduces the prime-sum problem. Cancellation
in the [linear sums (7)](HECKE_PRIME_SPIN.md#linear-sums) is
still needed even to infer unconditional half-density at height
two from this method.

## Checks and scope

Run the following from the repository root.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_prime_pairing.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py --pairings
python3 research/arithmetic/hecke-slice-profiles/replay/check_prime_shorter.py
~~~

The first replay verifies the fixed point and obstruction inputs.
The second replays the first forms at the base, eight primes and
28 products. The third first tests the cochain primitive in (5) on 16,384
tetrahedra with fixed seed 431. With coefficients transported to
one frame, random vertex potentials give two degree-one cocycles
on four-torsion and the twisting character, and the two binary
edge lifts receive independent high bits. It tests the two
divisibilities by two and the differential of the primitive in
dimensions 2, 4, 8 and 16. It then checks all 1098 alternating forms on spaces
of dimensions two through five projected onto a plane. In 264 cases
the two orthogonal lifts exist and their pairing reverses, and in
834 both lift tests fail to give a pair. It also checks the norm
on every subset module through six indices, 4096 cross terms,
the three wedge restrictions and (9) through nine multipliers.
These tests do not compute a third pairing or test (C). The arithmetic identity, the directed
estimate under (C), and the passage to successive limits are
written arguments. No unconditional individual-prime distribution,
conductor-ordered shorter count, or single-prime law at all heights
is claimed.
