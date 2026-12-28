# Simultaneous full local factors for the 431 Kummer surface

Let \(X=\operatorname{Kum}(E\times A)\) for the
[curves of conductors 431 and 228442499](HECKE_KUMMER_BRAUER_DEPTH.md#the-conductors-431-and-228442499).
Use the [two families and old regions](HECKE_KUMMER_UNIFORM.md)
\(S_i,Y^i\), including the [mixed ramified enlargement](HECKE_KUMMER_UNIFORM.md#a-second-pencil-and-the-mixed-ramified-regions)
for \(i=0\). Thus \(Y^1\) is the full nonzero Brauer diagonal at
61 and 8689. On the zero diagonal \(Y^0\) specifies only the regions
proved there. The [gluing pencil](HECKE_KUMMER_TRACE.md) extends
the conclusion below to all pairs of ramified twists at the old
places, with the same \(P_0\).

**Theorem (Simultaneous full factors at positive density).**
Without Dedekind ERH, for each \(i=0,1\) there is a subset
\(P_i\subset S_i\) of the same positive natural density among primes
such that every basic open meeting
\[
        Y^i\times X(\mathbb R)\times\prod_{p\in P_i}X(\mathbb Q_p)
\]
contains rational chart points on infinitely many distinct common
quadratic twists of positive rank on both sides. The set \(P_i\)
is fixed before choosing the finitely many places and the precisions.

The proof uses [Liu's zero-free half-plane and Bhargava's splitting
estimate](#one-possible-large-prime-per-group). The geometric step
counts pairs of inputs whose translates have the same first
abscissa. On the sign quotient let \(C_p^+\) be the orbit of the directions under unit multipliers,
\(T^{\pm1}\) and \(G_*^{\pm1}\) from the
[second presentation](HECKE_KUMMER_ESCAPE.md#the-second-presentation-of-the-surface).
Let \(Z_p\) consist of all disks of \(C_p^+\) on both signs and
**all disks of both origin curves**, axes included.

**Theorem (Both boundaries and a common prime obstruction).**
On an intermediate family \(P_i^0\subset S_i\) of the same
positive natural prime density, the preceding approximation
and infinitude conclusion holds with \(Z_p\) in place of
\(X(\mathbb Q_p)\). At every place of \(P_i^0\) where \(Z_p\) is
a proper subset, there are a sign \(\sigma\in\{+,-\}\) and a prime
\(\ell\mid\gcd(m_{E,\sigma},m_{A,\sigma})\) satisfying
\[
                        p^{3/14}<\ell<p^{1/4}.                    \tag{0}
\]
A further density-zero deletion gives \(P_i\) with \(Z_p=X(\mathbb Q_p)\).
Indeed a missed component is closed under filling out rectangles of
generators of the two cyclic subgroups. If there are few rectangles,
the outputs of each must collide often. Summing the second moments
over the input rectangles cancels the number of possible output
rectangles. A height bound on these collisions then forces enough
rectangles for the triple height bound to apply.

There is also a separate sufficient condition, independent
of the zero-free strip. Outside a density-zero deletion from \(S_i\),
one may use every prime at which all four smaller factors are
\(\le p^\theta\), for any fixed \(0<\theta<1/8\). The deletion and
the geometric proof of this criterion use neither zero-free input.

We enter the boundary through the exceptional line at the two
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

### What the predecessor sieve would suffice to prove

Write \(\mathcal F_i\) for the actual conjugacy class condition
in [the two templates](HECKE_KUMMER_UNIFORM.md#two-frobenius-conditions).
For each \(i\) it would suffice to have, for **every** large \(x\),
\(\gg_i x/\log x\) primes of \(\mathcal F_i\) in \((x,2x)\) with
\(p-1=crQ,\ r\le x^\epsilon,\ Q>x^{0.9}\) prime, for a fixed positive
integer \(c\) and fixed \(0<\epsilon<1/8\). Indeed \(m\mid p-1\)
by the Weil pairing and \(m\le\sqrt p+1<Q\) by Hasse, so \(m\mid cr\)
on all four rows. Choose \(\epsilon<\theta<1/8\). The single fixed
set defined by the four power bounds then works by the geometric
criterion below, and taking \(x=X/2\) gives positive lower density
after the deletions. This argument gives no asymptotic density.

[Bhargava, v1, Proposition 6, pp. 5–6](https://hexagonmath.org/pdf/2610.00699v1#page=5)
gives the dyadic lower bound \(A\epsilon x/(\log Y\log x)\) with
a fixed progression satisfying (8), sufficiently small fixed
\(\epsilon>0\) and fixed large \(Y\), also imposing \(P^-(r)>Y\).
Its (11) imposes a congruence on the sieved integer. In the proof,
(12) uses a reduced progression for \(Q\), and the marked replacement
uses the progression version of
[Bhargava, v1, Proposition 5, (13)–(14)](https://hexagonmath.org/pdf/2610.00294v1#page=8).
The latter separates a Dirichlet character of the product into
characters of its factors. In particular neither the progression
estimate nor invariance of the selector on the predecessor proves
the required bound with the extra class test on the prime.
Even the 3-cycle condition on an \(S_3\) cubic is not forced by a
compatible progression. The cyclotomic intersection sees at most
the sign, so the identity on the cubic is also compatible with that
progression and occurs by Chebotarev. We do not use Proposition 6
as a Frobenius estimate.

### One possible large prime per group

Here and below take \(x\le p<2x\) dyadic. Write
\(L=\exp(\log x/\sqrt{\log\log x})\) as in the
[uniform size bound](HECKE_KUMMER_UNIFORM.md#the-component-and-its-size).
Thus \(m<x^{1/4}/L\) on the families. The following input supplies the
factorization used both on the boundary and in the core.

[Liu, v3, Theorem 1.1, p. 4](https://hexagonmath.org/pdf/2610.00655v3#page=4)
gives the zero-free half-plane \(\Re s>B_{\rm tw}\) for the Dedekind
zeta function of **every** number field, where \(B_{\rm tw}<0.874059\).
Its §25, p. 123, uses the descent in Theorem 9.2, and even the
first step there gives enough room. Take \(1/N=0.1258\), so
\(1-1/N>B_{\rm tw}\). Apply
[Bhargava, v1, Proposition 9, (17)](https://hexagonmath.org/pdf/2610.00699v1#page=7)
to a fixed rational elliptic curve, with \(z=x^{0.1254}\) and
\(Y=\log x\). The number of primes in the interval splitting
completely at any prime division level \(Y<\ell\le z\) is
\[
 \ll_B \frac{x}{Y\log Y\log x}+
          \frac{x^{1-0.1258}z}{\log x}=o(x/\log x).
\]
Here (17) allows variable cutoffs. The proof divides the smoothed
prime-ideal bound by the field degree for completely split primes,
using the root discriminant bound in Lemma 7. Full rational
\(\ell\)-torsion is exactly this splitting at good \(p\ne\ell\).
Use the finite auxiliary twists and then let their number tend to
infinity as above. This excludes every such prime divisor of all
four \(m\) outside density zero. These are imports of the stated
theorems, with no replay of the zero-free proof.

We give precise conventions for the small losses. For integers
\(1<d\le x^{1/2}\), the proportion on the dyad with \(d\mid p-1\)
is \(O(1/\varphi(d))\) by
[Montgomery–Vaughan, Theorem 2, (1.10)](sources/montgomery-vaughan-large-sieve-1973.pdf#page=3).
Consequently the part of \(p-1\) supported on primes at most
\(\log x\) is at most \(\exp(\sqrt{\log x})\) outside density zero.
Indeed the expected truncated log is
\(\ll\sum_{\ell\le\log x}\sum_{a\ge1}\log\ell/\varphi(\ell^a)
\ll(\log\log x)^2\). A power exceeding \(x^{1/2}\) requires one
between \(x^{1/2}/\log x\) and \(x^{1/2}\), a negligible union.
In what follows any factor \(\exp(O(\log x/\log\log x))\) is
\(L^{o(1)}\), including any fixed product of divisor counts or
reciprocal totient ratios at size \(O(x)\).

Thus each \(m\) is a factor \(L^{o(1)}\) times at most **one**
prime \(>x^{0.1254}\), counted with multiplicity. Two such primes
would violate \(m<x^{1/4}/L\). Moreover we may require that any
two distinct prime divisors of \(p-1\) in
\([x^{0.1254},x^{1/4}]\) differ by a ratio greater than \(L\)
(larger over smaller). Indeed apply the same interval bound with
modulus their product \(\le x^{1/2}\). The sum of \(1/\ell\) for
the first prime is bounded, and for the second prime in
\((\ell,L\ell]\) it is \(O((1+\log L)/\log x)=o(1)\) by summing
over doubling intervals. This proves the separation.

Take \(P_i^0\) to be the [refined family](HECKE_KUMMER_ESCAPE.md)
\(S_i^*\) after these deletions, the boundary deletions and the
deletions through (0) below, with a sufficiently large lower cutoff.
The [rectangle estimates](#the-second-moment-summed-over-input-rectangles)
give the last deletion defining \(P_i\). For the geometric criterion alone
use \(S_i^*\) and just the short-order deletion below. Under
Dedekind ERH the four bounds \(m\le p^{1/10}\) on this latter family give a separate
proof of the approximation theorem, independently of Liu's theorem.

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
Let \(C\) be a smooth projective curve over \(\overline{\mathbb F}_p\)
of bounded genus with maps \(u_i:C\to B_i\) to elliptic curves of
bounded positive degrees \(e_i\). Suppose there is an involution
fixing one map and negating the other. For geometric finite
subgroups \(K_i\subset B_i\) of sizes \(h_i\) with \(h_1h_2\le p^{7/5}\)
and \(p\nmid h_1h_2\),
\[
 \#\{t\in C:u_1(t)\in K_1,\ u_2(t)\in K_2\}
                       \ll (h_1h_2)^{1/3}.                       \tag{2}
\]
In particular the boundary correspondence has the bound
\(O(h^{2/3})\) when both sizes are at most \(h\le p^{3/5}\).
The asymmetric form will let us put **all** points killed by one
integer in the second subgroup.

We give an auxiliary-function proof. For comparison, the
[corollary of Mattarei, p. 774](https://arxiv.org/pdf/math/0511339#page=2)
gives the \(2/3\) exponent for subgroups of the multiplicative group
in a Fermat equation, after division by the number of lifts in the
nonzero coordinates. Here we must prove nonvanishing for maps to
two elliptic quotients.

Put \(H=(h_1h_2)^{1/3}\). We can suppose \(H\) large and
\(\min h_i\ge H\), since otherwise projection alone suffices.
Put \(D_i=B_i/K_i\) and let \(g_i:C\to D_i\) be \(u_i\)
followed by the quotient isogeny, of composite degree \(e_i h_i\).
Write \(g=(g_1,g_2)\) and \(\Gamma\) for its graph in
\(V=C\times D_1\times D_2\). Set
\[
 b_1=\lfloor h_2/H\rfloor,\quad b_2=\lfloor h_1/H\rfloor,\quad
 a=\lfloor H/8\rfloor,\qquad J_*=\lfloor c_* H\rfloor ,
\]
where \(c_*>0\) is sufficiently small depending only on the genus
bound. Thus \(b_1b_2\ge H/4\) and \(h_i b_i\le H^2\).
Let \(H_0,H_1,H_2\) denote the pullbacks of individual points on
the three factors, taking the last two away from the origins.
Use the space of rational functions with poles bounded by
\(M=aH_0+b_1H_1+b_2H_2\).

Choose a nonzero regular differential on \(C\) and let \(\partial\)
be its dual rational vector field. Its poles have divisor \(J\)
of degree \(j_0=2g(C)-2\), and it has no zeros. Translate in the last two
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
      e_1 h_1\le Z\cdot(Z+J)\cdot H_1
             \le M\cdot(M+J)\cdot H_1=(2a+j_0)b_2<h_1 .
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
                   a+\sum_i e_i h_i b_i\ll H^2<p
\]
for large \(p\), since \(H^2\le p^{14/15}\). This follows by
pulling back the full zero divisor. If it dominates \(D_1\times D_2\),
the geometric generic fibre is a nonempty divisor on \(C\) disjoint
from the fixed poles of \(\partial\). Indeed \(Z\) dominates \(C\)
since it contains the graph, so its transformed fibre at each pole
has dimension at most one and misses generic \(y\). The differential
ideal condition holds off those poles by integrality and persists on
the geometric generic fibre, with the extended constants held fixed.
Each multiplicity there is divisible by \(p\), since differentiating
a local equation of order \(j\) drops its order by one if \(p\nmid j\).
This contradicts the degree bound.

It follows by dimension that \(\Phi^{-1}Z=C\times W_0\) for an
integral curve \(W_0\subset D_1\times D_2\). The degree of **\(Z\)**
on a generic constant section \(C\times\{y\}\) equals the
intersection of \(W_0\) with the cycle of \(y-g(t)\). Numerically
\(g_*[C]\) is
\[
          e_1 h_1[D_1\times\{0\}]+e_2 h_2[\{0\}\times D_2].
\]
Indeed the involution makes the cycle invariant under negation
of just one factor. For any divisor subtract the two fibre terms
matching its degrees on the axes. The resulting line bundle, after
adjustment by degree-zero pullbacks, is trivial on both axes.
Negation of one factor then gives its inverse by restriction to the
elliptic fibres parallel to that factor and the see-saw principle.
Thus this remaining class of an invariant divisor is numerically
zero. Translation and simultaneous negation preserve the displayed
class. At least one projection of \(W_0\) is nonconstant, so the
degree is at least \(\min h_i>a\), whereas the original zero divisor
has degree \(a\) on that section. This proves nonvanishing.

### Imposing multiplicity

By Riemann–Roch and the product basis the space has dimension
\((a+1-g(C))b_1b_2\gg H^2\). Impose the identities
\[
                (v^j R)(t,0,0)=0\qquad (0\le j<J_*)
\]
on a function \(R\) in it. On \(C\) each left side has poles
bounded by \(aH_0+j(J+H_0+\operatorname{supp}J)\), with \(H_0\)
here viewed as a point of \(C\). In fact a base differentiation
increases an existing pole by at most one plus the pole order
of \(\partial\), and the vertical coefficients have poles only
in \(J\). Differentiating in an elliptic factor introduces no
new pole locations there. The identities thus cost at most
\(\sum_{j<J_*}(a+(2j_0+1)j+1)\) linear conditions, less than
the dimension for sufficiently small \(c_*\). Take a nonzero
solution. Its restriction to the graph is nonzero with pole degree
\(O(H^2)\). Wherever \(g(t)=0\), except at \(H_0\) or
the poles of \(\partial\), it has multiplicity at least \(J_*\)
since \(v\) restricts to \(\partial\) and \(J_*<p\).
Dividing by \(J_*\) and adding the bounded exceptions proves (2).

## Transitivity on an origin curve

**Proposition (Boundary permutations).**
At each \(p\in P_i^0\), and also under the power
criterion, the two actions in (1) generate a transitive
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
of order \(n\), the exponent, as a reference. Since
\(m<x^{1/4}/L\), we have \(n\gg x^{3/4}L\). Call an order on
its row large if \(k\ge n/\sqrt L\). Every such value connects to
either reference on the other side.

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
as in (3). The index product is \(O(\sqrt x/L^{3/2})\), so the
main term dominates. We can omit the bounded branch locus. A
common value connects the two generator sets and in particular
all references belong to one orbit.

Every order \(k>\sqrt x L^{1/4}\) also joins this orbit. Impose
just the input generator condition in (3), leaving a chosen opposite
twist unrestricted. This gives \(\gg k L^{-o(1)}\) points. For
each \(j\mid n'\) below \(n'/\sqrt L\) on the opposite group, its
subgroup killed by \(j\) has index \(>\sqrt L\). Keeping just the
input subgroup and imposing this output subgroup costs at most
\(O(k/\sqrt L+\sqrt p)\) points by the same count. The sum over
\(L^{o(1)}\) divisors is negligible. Thus one reaches a large value.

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

### From a maximal order to a nearly full torsion group

Here is a consequence of (2) also used for the core. Suppose
\(p^{1/8}< h\le\sqrt x L^{1/4}\), and vary one input of order
\(k=h L^{-o(1)}\) through its generators, allowing the fixed
congruence above. Suppose the output orders are at most \(h\) on
a bounded number of rows. We assume a bounded family of curves
as in (2) realizes all input-output pairs up to bounded exceptions,
with the first projection the input. For order \(j\mid n\) on
an output row of smaller factor \(m\), use as the second subgroup
the **entire** kernel of \(j\) on that finite group, of size
\(j\gcd(j,m)\). The product of sizes is
\(\le h^2 x^{1/4}/L<p^{7/5}\). Thus the number of input values
giving that order on that row is
\[
                  \ll (k j\gcd(j,m))^{1/3}.                     \tag{4}
\]
There are only \(L^{o(1)}\) choices of row and order. The inputs
number at least \(h L^{-o(1)}\). Discard classes of size less than
the number of inputs divided by \(10\) times the number of classes.
For each remaining class (4) forces
\[
                j,\ \gcd(j,m),\ m\ \ge h L^{-o(1)} .             \tag{5}
\]
Indeed \(k,j,\gcd(j,m)\le h\). This works simultaneously for
two output coordinates by discarding at most a tenth for each.
All losses are uniform for any fixed number of repetitions.

For the four power bounds with \(\theta<1/8\), (5) is impossible.
On \(P_i^0\), (5) forces both \(j\) and \(m\) to be the same
prime \(\ell\) times factors \(L^{o(1)}\), with
\(\ell\ge h L^{-o(1)}\) and \(\ell\le h\). Here we use
\(\gcd(j,m)\mid m\) and the one possible large prime per group.
By separation this prime is **the same across every retained
class**, also in successive applications with this \(h\).

### Intermediate orders cannot form a boundary orbit

Suppose an orbit misses the references. Its maximal order \(h\)
in either description satisfies \(p^{1/8}<h\le\sqrt x L^{1/4}\).
Apply (4) to a point realizing this order and the opposite
description on the genus-two curve. This already proves the
power criterion on the boundary. On \(P_i^0\) take one retained
output and sweep through its permitted generators in the reverse
direction. We obtain at least \(\ell L^{-o(1)}\) distinct boundary
values where **both** orders are \(\ell\) times factors \(L^{o(1)}\).

Use the nonvanishing and height argument for (1) above, now
counting with multiplicity at a single chosen place over each
prime as in the
[triple count](HECKE_KUMMER_ESCAPE.md#counting-bad-reductions-with-multiplicity).
Explicitly, for two orders \(a,b\) the sum of the positive
valuations of the determinants over the Galois-stable list of
pairs is independent of the chosen place over \(p\). Averaging
over places with local degrees and applying the product formula
bounds its total prime weight by \(O(a^2 b^2)\). Each distinct
reduction above costs at least one unit of valuation. For fixed
\(\ell\) sum over \(a,b\) of the indicated form with the template
coprimalities, then divide by the multiplicity just obtained.
The total exceptional weight on the dyad is
\[
 \ll L^{o(1)}\sum_{\ell\le x^{1/4}/L}\ell^3
                    \ll x L^{-4+o(1)}=o(x).
\]
Thus we can discard these primes too. This proves transitivity
without Dedekind ERH.

## What can still fail in the core

Work on the sign quotient. Consider a component outside \(C_p^+\).
All its entries are affine in both presentations. Its largest
coordinate order \(h\) satisfies \(p^{1/8}<h\le\sqrt x L^{1/4}\)
by [small torsion exclusion](HECKE_KUMMER_ESCAPE.md#a-lower-bound-using-only-the-original-moves)
and the [fixed-line bound](HECKE_KUMMER_UNIFORM.md#varying-just-one-coordinate).
Vary a coordinate realizing \(h\) through its generators while
fixing the other. Apply \(T^{-1}\) and use (4) on each output.
The cited fixed-line construction gives the required curves
even if one output is on the same elliptic curve as the input.
Indeed the two independent square roots give the involution
negating the output while fixing the input. Degrees and genus
are bounded uniformly and the rational formulas omit at most
boundedly many inputs. One may use \(T\) in place of \(T^{-1}\)
by the same argument with the translation negated. This proves
the four power criterion for the core too. On \(P_i^0\) a retained
output forces (5) for both groups on the **same** twist, hence
a common \(\ell\) as claimed.

We now narrow the range of \(\ell\). Among these outputs at least
\(\ell^{1/3}L^{-o(1)}\) distinct first cyclic subgroups occur.
Indeed for any one such subgroup of order \(\le h\), (2) with the
input cyclic group bounds its contribution by \(O(h^{2/3})\).
From each chosen output take the rectangle of independent
generators of its two cyclic subgroups. The rectangles are
disjoint on abscissae, since passing to signs does not change
the subgroup and nonbranch abscissae determine the unit twist.
All are in the component. Each has at least \(\ell^2 L^{-o(1)}\)
pairs. On each row of each rectangle fix the second input and
apply (4) to the first coordinate of \(T\), retaining at least
a fixed fraction for large \(p\). Thus at the chosen place
there are at least \(\ell^{7/3} L^{-o(1)}\) distinct triples
of input abscissae and first output, all three orders equal to
\(\ell\) times factors \(L^{o(1)}\).

Use [the nonzero expression (2) and its triple height bound](HECKE_KUMMER_ESCAPE.md#the-torsion-obstruction)
for these exact orders. For \(\ell\le x^{3/14}/L\) the total
prime weight is
\[
      \ll L^{o(1)}\sum_{\ell\le x^{3/14}/L}
              \ell^{6-7/3}\ll x L^{-14/3+o(1)}.
\]
The remaining window up to \((2x)^{3/14}\) costs \(o(x/\log x)\)
primes by the interval bound with modulus \(\ell\mid p-1\)
and the reciprocal prime sum over this window. This proves (0).

## Collisions on generator rectangles

Let \(x\le p<2x\) as before. Write \(s,v\) for the two input
abscissae, with \(v=u+5/12\) in the depressed model, and
\[
           \psi_s(v)=P(s,v)/Q(s,v)
\]
for the first abscissa of \(T\), using the
[coprime integral formula](HECKE_KUMMER_ESCAPE.md#the-torsion-obstruction).
Off a fixed finite set of \(s\), the map has constant
degree \(d\) with \(1\le d\le17\) and
\[
                         \psi_s(\infty)=s.                         \tag{6}
\]
Indeed the degree and nonconstancy were proved there. For (6) take
\(\rho=G(v)/F(s)\) and scale the second coordinate of the pencil
by \(\rho^{-1/3}\) as \(v\to\infty\). The limit \(V^3=F(X)\) is
smooth. The three matched points now lie on \(V=0\), so their sum
minus the line class specializes to zero. Translation fixes the
limiting point, whose first abscissa is \(s\). This gives (6) over
the generic \(s\). Exclude the zeros of a fixed nonzero integral
polynomial in \(s\) obtained by multiplying \(F(s)\), the resultant
of the degree-\(d\) homogenizations of \(P,Q\) in \(v\) and the
leading coefficient of \(Q\) in \(v\). Call the remaining \(s\) regular. The same
facts hold modulo all sufficiently large primes, with \(O(1)\)
excluded values. On a regular row the formula agrees with the first
projection of the translation wherever the pencil is smooth by
equality of morphisms on the common domain.

Put \(B=\exp(\log x/(\log\log x)^{3/4})=L^{o(1)}\). For any prime
\(x^{0.1254}<\ell\le x^{1/4}/L\), consider **all** generator
rectangles \(R\) on the two unit twists with orders
\[
       a=\ell a_0,\qquad b=\ell b_0,\qquad 1\le a_0,b_0\le B .
\]
Each rectangle is the product of the abscissae of generators of
one cyclic subgroup on each side, on the same twist. Distinct
rectangles are disjoint since the abscissae determine the twist
and the subgroups. The templates give \((a,122)=(b,30)=1\).
We take \(x\) large enough that \(B<\ell\).
Each rectangle has \(\varphi(a)\varphi(b)/4=\ell^2 L^{o(1)}\)
entries, with a lower bound \(\ell^2 L^{-o(1)}\).

### Nonvanishing for two inputs

Over \(\overline{\mathbb Q}\) take distinct regular \(E\)-torsion
abscissae \(s,t\) of order \(a\). Write \(v(U)\) for the abscissa
of an \(A\)-point \(U\) of order \(b\), and take \(U'=[k]U\)
with \((k,b)=1\). We claim
\[
  P(s,v(U))Q(t,v(U'))-P(t,v(U'))Q(s,v(U))\ne0.                 \tag{7}
\]
The two first inputs need not lie in one subgroup for this claim.

Suppose the determinant vanished. By the
[inertia argument at 61](HECKE_KUMMER_ESCAPE.md#the-torsion-obstruction),
over the field of \(E[a]\) the conjugates of the \(\ell\)-part of
\(U\) run over the \(\ell^2-1\) nonzero points of \(A[\ell]\).
Indeed \(61\nmid a\), and for these large \(\ell\) the conjugates
of the inertia transvection have at least two fixed lines by
irreducibility. They fix \(E[a]\) and their powers generate the
two elementary subgroups. The part of \(U\) killed by \(b_0\) has
at most \(b_0^2\) images. Thus there is one \(W\in A[b_0]\) for
which at least \((\ell^2-1)/b_0^2\) distinct \(V\in A[\ell]\)
give conjugates \(W+V\). The corresponding second points are
\([k]W+[k]V\). No independence at the small levels is needed.

Choose nonzero integers \(i,j\) of absolute value at most
\(\lceil\sqrt\ell\rceil\) with \(j\equiv ki\bmod\ell\).
For instance two of the residues \(kn\), \(0\le n\le
\lceil\sqrt\ell\rceil\), lie in one of \(\lceil\sqrt\ell\rceil\)
equal subintervals of \([0,\ell)\). Put \(V=[i]Z\) on \(A[\ell]\).
The two maps on \(A\)
\[
      Z\longmapsto \psi_s(v(W+[i]Z)),\qquad
      Z\longmapsto \psi_t(v([k]W+[j]Z))
\]
agree at all the indicated points by conjugating the vanishing
and using regularity. Their degrees are \(2di^2,2dj^2\). If distinct, the
pullback of the diagonal has degree \(2d(i^2+j^2)=O(\ell)\),
smaller than \((\ell^2-1)/B^2\) for large \(x\). Hence they
agree identically, and \(j=\epsilon i\) for \(\epsilon=\pm1\).

Write \(H_s=\psi_s\circ v\) and similarly for \(t\). Evenness and
surjectivity of \([i]\) give
\[
             H_s(Y)=H_t(Y+D),\qquad D=[\epsilon k]W-W .
\]
Replacing \(Y\) by \(-Y\) shows that \(2D\) is a period of \(H_t\).
As \(D\) has odd order, \(D\) itself is a period. Thus
\(H_s=H_t\). Evaluating at the origin gives \(s=t\) by (6),
a contradiction. This proves (7).

### The second moment summed over input rectangles

For a rectangle \(R\) let \(r_R(L_1,L_2)\) count its entries
whose \(T\)-images are affine with cyclic subgroups \(L_1,L_2\)
and both orders in \(\ell[1,B]\), meaning multiples
\(\ell c\) with \(1\le c\le B\). Include the twist in the labels.
For this count one may retain any subset of the eligible inputs.

**Proposition (Rectangle collision bound).**
After a density-zero deletion, simultaneously for every indicated
\(\ell\) and every collection \(\mathcal R\) of \(M\) distinct
rectangles at \(p\),
\[
 \sum_{R\in\mathcal R}\ \sum_{L_1,L_2} r_R(L_1,L_2)^2
       \ \ll\ L^{o(1)}\left(M\ell^3+\frac{\ell^4}{L^2}\right).    \tag{8}
\]
On the same primes the number of eligible inputs over **all**
rectangles is at most \(\ell^3/L^2\).

To prove this, count ordered pairs \((s,v),(t,w)\) within one
rectangle with regular \(s\ne t\) and equal finite first output.
Let \(C_{p,\ell}\) be their total over all rectangles, without any
restriction on the second output. Each gives a zero of (7) modulo
the chosen place. Indeed prime-to-\(p\) torsion lifts uniquely
at that place on the untwisted curves over the algebraic closure,
and the two generators on each side still generate the same
subgroup. Changing signs does not affect the equations. Regular
reductions lift to regular first inputs.

For fixed orders \(a,b\), the list in characteristic zero has at
most
\[
                  a^2\varphi(a)\, b^2\varphi(b)
\]
ordered point quadruples. Choose one point on each curve and
then a unit multiple on each. This is the saving from imposing
the **input** rectangle in the collision correspondence. Restrict
to distinct regular first abscissae, a Galois-stable condition.
The nonzero determinants (7) have bounded logarithmic height by
duplication and the fixed polynomial formula. The
[weighted product formula](HECKE_KUMMER_ESCAPE.md#counting-bad-reductions-with-multiplicity)
therefore gives
\[
        \sum_{x\le p<2x} C_{p,\ell}\log p \ll \ell^6 L^{o(1)},    \tag{9}
\]
summing over the permitted orders and restricting to the template
primes. In detail the sum of positive valuations over the list
is independent of the place over \(p\). Averaging with local degrees
bounds its total prime weight by the sum of heights. Each counted
reduction uses at least one unit of valuation by integrality of
the finite abscissae and unramifiedness. No ordered pair is counted
in two input rectangles.

Let \(N_{p,\ell}\) be the number of eligible inputs. The same
bound (9) holds for \(N_{p,\ell}\) by the
[nonzero triple formula](HECKE_KUMMER_ESCAPE.md#the-torsion-obstruction)
with input orders \(a,b\) and first output order \(j\in\ell[1,B]\).
There are at most \(a^2b^2j^2\) triples per choice of orders,
and distinct input pairs give distinct triples. Even on an
exceptional row the cross-multiplied identity holds by regularity
of \(T\). The first output order is prime to \(122\), as required
in that argument.
Deleting primes where either count exceeds \(\ell^3/L^2\) for any
\(\ell\) costs total log weight at most
\[
              L^{2+o(1)}\sum_{\ell\le x^{1/4}/L}\ell^3
                    \ll x L^{-2+o(1)}=o(x).
\]
Thus the deletion has prime density zero.

On one rectangle first omit the \(O(\ell B)\) entries on excluded
rows. For the remaining eligible inputs write \(c_R(z)\) for the
multiplicity of a first output abscissa \(z\). In
\(\sum_z c_R(z)^2\) the terms with \(s=t\) cost \(O(d|R|)\),
since a regular row has degree \(d\). The others sum to at most
\(C_{p,\ell}\) across the collection. For a fixed first output
subgroup there are at most \(\ell B\) possible abscissae, and
different first subgroups give disjoint sets of them. Summing
over the second labels before squaring can only enlarge the
moment. Cauchy–Schwarz on the first abscissae therefore bounds
the moment on the regular rows. Writing \(Z(L_1)\) for the
generator abscissae, the bound is
\[
  \sum_{L_1}\left(\sum_{z\in Z(L_1)}c_R(z)\right)^2
                  \le \ell B\sum_z c_R(z)^2 .
\]
Reinstate the excluded inputs using \((a+b)^2\le2a^2+2b^2\).
Summing over \(R\) now gives the upper bound
\[
   2\ell B\left(d\sum_R |R|+C_{p,\ell}\right)+O(M\ell^2 B^2),
\]
which proves (8).

The estimate gives the \(\ell^{3+o(1)}\) scale on average when
\(M\ge\ell/L^2\). For smaller collections we keep the second term
of (8). This does not give a uniform \(\ell^{3+o(1)}\) bound for
a prescribed single rectangle.

### Closure forces expansion

Fix a missed component on \(P_i^0\) and use the \(\ell\) found
from its maximal order \(h\) in (5). In particular
\(x^{0.1254}<\ell\le x^{1/4}/L\). To check the cofactor loss,
let \(D\) bound the number of row and order classes for one output
and put \(U=h/\varphi(h)\). A retained class in the first sweep
has size \(\gg h/(UD)\). Comparing with (4) for \(k=h,\ j\le h\)
gives \(h\ll (UD)^3\gcd(j,m)\le (UD)^3m\).
As \(m/\ell\le\exp(\sqrt{\log x})\) and
\(UD=\exp(O(\log x/\log\log x))\), we have \(h/\ell\le B\)
for large \(x\).

Take **all** generator rectangles in the component with both
orders in \(\ell[1,B]\). Write \(M\) for their number. At least
one exists by the simultaneous retention in (5). Independent
unit scaling puts the whole rectangle in the component once
one entry belongs to it. Thus each eligible image belongs to
one of the same \(M\) rectangles.

On each of these rectangles fix the second input and vary the
first through its generators. Its order lies between \(\ell\)
and \(h\), so (4)–(5) for both outputs of \(T\) retain a fixed
positive fraction together. Separation forces the same \(\ell\),
and the upper bound \(h\) puts both orders in \(\ell[1,B]\).
Thus for every \(R\) the sum of the \(r_R\) is at least
\(\ell^2 L^{-o(1)}\), supported on at most \(M\) labels.
Cauchy–Schwarz on each rectangle and addition give
\[
 \sum_{R,L_1,L_2} r_R(L_1,L_2)^2
 \ \ge\ \frac{1}{M}\sum_R\left(\sum_{L_1,L_2}r_R(L_1,L_2)\right)^2
 \ \ge\ \ell^4 L^{-o(1)} .
\]
The term \(\ell^4 L^{-2+o(1)}\) in (8) is negligible here.
It follows that \(M\ge\ell L^{-o(1)}\). Consequently
\(N_{p,\ell}\ge M\ell^2 L^{-o(1)}\ge\ell^3 L^{-o(1)}\),
contradicting \(N_{p,\ell}\le\ell^3/L^2\). The core has no
missed component on the remaining fixed families \(P_i\).
This argument gives no upper density estimate for common
divisibility itself. It needs no sieve inside a Frobenius class.

## Whole disks and opposite orientations

Fix a finite increasing list from \(P_i^0\) or from the geometric
criterion. Throughout the lifting proof use **core** to mean the
disks over \(C_p^+\). This is the entire core on \(P_i\), under the geometric
criterion, and whenever (0) with the common divisibility is absent
on \(P_i^0\). At each place distinguish
the following three disjoint unions of whole residue disks on the
smooth model.

* The core includes all non-axis direction disks and the affine
  disks in the direction orbit just specified, with both signs.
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
final segment of the list we can obtain the **chosen cores** there,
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
the quotient \(C_p^+\) by definition. The translates of \(C_p\)
therefore cover it and any two overlap since each contains more
than half the quotient. On both signs the translates also overlap,
since the maps commute with the sign involution. Hence the enlarged
normal closure acts transitively on the entire signed inverse image of \(C_p^+\).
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

Start with all the \(C_p^+\) disks everywhere. Process the list in **increasing**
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
tail of chosen cores by the preceding argument with the active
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
inside finite opens finish the approximation assertions.
On \(P_i\) this proves the full theorem without Dedekind ERH.
For the separate ERH route take \(\theta=1/10\) and use
the four bounds with \(g(p)=\log p\). In particular the real
approximation argument can shrink the finite opens off the finitely many torsion
abscissae and off singular pencil members before changing real sign
and obtaining infinitely many twists.

## Scope and evidence

[Goel, v2, main theorem and §§4–9](https://hexagonmath.org/pdf/2612.04117v2)
obtains a power-saving exceptional count, independent alternating
groups and density of every orbit for a finitely generated group
on the CM self-product \(y^2=x^3-x\). His torsion count and passage
from intermediate to long orders are relevant to the core argument.
His §4 uses two torsion translates and reduction at three.
In (7) the inputs vary in one rectangle and inertia at 61 gives
a functional identity from a putative equality. The application of (8) uses
closure under independent generator changes on the two curves.
The present boundary has just one varying abscissa. Estimate (2)
uses its two elliptic quotients. The conclusion here concerns
rational approximation on positive-density sets for a distinct,
geometrically nonisogenous pair. The operations vary with the local
requirements. Neither density one, an unrestricted zero diagonal
at the old pair, nor density in the full Brauer–Manin set follows.

For the underlying formulas
and templates the [graph check](HECKE_KUMMER_ESCAPE.md#evidence-and-scope)
and the [uniform check](HECKE_KUMMER_UNIFORM.md#replay) were replayed
internally with PARI/GP 2.15.4, including the direction formulas.
Both passed. The asymmetric estimate, the two-input nonvanishing
argument, the second moment and the lift using \(C_p^+\) are written arguments.
The GP checks do not certify them or any imported analytic input.
Independent mathematical review remains open.
