# Second Cassels–Tate pairings on primes and their products

On the first opposite pair of the 431 cycle, the second bits on
two-prime twists give [a uniform random graph in product order](#the-graph-of-two-prime-twists).
The [quadratic law](#reciprocity-on-all-subproducts) then determines
the bits on all subproducts from this graph and the individual bits.
The individual prime distribution remains open here.

For a growing number of primes see [Selmer graphs and surviving
cubes](HECKE_GROWING_PAIRINGS.md). It gives a total variation
estimate, a small-prime obstruction at typical conductor size and
the asymptotic maximum number of vertices with no edges.

Put \(E=[1,-1,1,-9,-8]\), \(A=E^{(-17447)}\) and \(A_m=A^{(m)}\).
The opposite vertices \(73,239\) of the
[431 cycle](HECKE_PRIME_DEPTH.md#the-cycle-at-431) give the factor
\(-17447=-73\cdot239\). Use the common admissibility conditions for
the whole cycle. Thus \(r\) is a positive prime congruent to one
modulo eight, a nonzero square at \(431,73,79,239,743\), with
\(x^3-x-8\) irreducible modulo \(r\). The examples also work if one
omits the tests at 79 and 743.

[Theorem G](HECKE_PRIME_DEPTH.md#graph-kernels-at-rank-zero) identifies
\(\operatorname{Sel}_2(A_r)\) with the fixed vertex plane. Indeed the
induced graph has zero adjacency matrix, and the new local cohomology
at a three-cycle prime vanishes. The curves have no rational two-torsion.
Write \(B_j(m)\) for the [lifting forms](HECKE_PRIME_DEPTH.md#marked-higher-pairings-in-conductor-order)
on \(F_j(m)=2^{j-1}\operatorname{Sel}_{2^j}(A_m)\). Each form is
alternating with radical \(F_{j+1}\). On a binary plane there is
just one nonzero alternating form. A bit of one means that form.

**Theorem (Two individual prime twists).**
Both second bits occur after a zero first bit. At \(r=15193\)
the entire plane lifts at every stage. At \(r=19417\) its image
from 4-Selmer is the full plane and its image from 8-Selmer is zero.
In the latter case
\[
  \operatorname{rank} A_{19417}(\mathbb Q)=0,\qquad
  \Sha(A_{19417}/\mathbb Q)[2^\infty]=(\mathbb Z/4)^2 .
\]

Run [check_prime_pairing.py](hecke-slice-profiles/replay/check_prime_pairing.py)
with Python 3 and PARI/GP from the repository root.

    python3 research/arithmetic/hecke-slice-profiles/replay/check_prime_pairing.py

The checker imports the graph calculation from
[check_selmer_line.py](hecke-slice-profiles/replay/check_selmer_line.py).
The latter's separate --pairings run gives first triples 010 and 000
in the order above. None of the rank estimates from that run enter this proof.

## A point and a pencil

**Proof.** On the PARI model obtained by applying elltwist to \(E\)
with parameter \(-17447\cdot15193\), a point has coordinates
\[
 \left(\frac{84200653749315980885109535570}{214702930203232529601},
 \frac{3168207872350177463706469059087094226129609}{3145987244294881321505131354401}\right).
\]
The two good reductions at 3 and 7 have orders 1 and 10. Reduction
injects on torsion of order prime to the residue characteristic, so
the point has infinite order. The Mordell–Weil space modulo two is
therefore nonzero, even if this particular point is divisible. It
lies in every \(F_j\). An alternating form on a plane with nonzero
radical vanishes, proving the assertion inductively.

For \(T=A_{19417}\) use the curve \(X\subset\mathbb P^3\) given by
\(z^tCz=z^tDz=0\), where
\[
 C=\begin{pmatrix}36&2&8&8\\2&100&-47&48\\8&-47&15&-24\\8&48&-24&-88\end{pmatrix},
 \qquad
 D=\begin{pmatrix}652&-465&424&-191\\-465&-168&-71&-30\\
 424&-71&-487&-323\\-191&-30&-323&299\end{pmatrix}.
\]
The irreducible quartic \(G(t)=\det(2D-2tC)\) has discriminant
\(-2^{32}431(17447\cdot19417)^6\). Thus the intersection is smooth
of genus one. As in the [pencil argument](HECKE_SQUAREFREE_FOUR.md#the-class-and-its-double),
the curve of rulings \(s^2=G(t)\) is \(\operatorname{Pic}^2(X)\).
Its four branch points are the halves of the hyperplane class \(H\).
Here \(I(G)=256c_4(T)\) and \(J(G)=8192c_6(T)\), so the
[quartic Jacobian formula of Fisher, §2](https://arxiv.org/pdf/2208.14977#page=2)
gives the short model of \(T\) scaled by 24.

We check local solubility below. Consequently the torsor of fourth
roots of \(H\) in \(\operatorname{Pic}^1(X)=X\) defines a 4-Selmer
class. Indeed at a local origin \(O\) it gives the Kummer class
of \(H-4O\). Doubling takes it to the torsor of halves of \(H\),
which has no rational point by irreducibility of \(G\). Thus
\(F_2(19417)\ne0\) and \(B_1(19417)=0\).

## The local obstruction at 19417

We prove \([X]\notin2\Sha(T)\). Use \(L=\mathbb Q[w]\) with
\(w^4-w^3-38w^2+49w+489=0\) and
\[
 \theta=(-34w^3+193w^2+383w-3583)/24,\qquad
 \gamma=-(w^3-16w^2+191)/2.
\]
Then \(G(\theta)=0\). The linear form \(\ell\) in the checker is
primitive over \(\mathcal O_L\) and tangent to the cone \(D-\theta C\).
The checker solves \(2(D-\theta C)v=\ell^t\) and verifies \(\ell v=0\).
The test element \(\gamma\) has norm \((73\cdot107)^2\), positive
real images and odd valuations only above 73.

By the [tangent-plane criterion](HECKE_SQUAREFREE_FOUR.md#one-obstruction-to-halving-a-genus-one-intersection),
divisibility would imply that for some local points off the zeros,
\[
 \prod_p \epsilon_p=1,\qquad
 \epsilon_p=\prod_{\mathfrak p\mid p}(\gamma,\ell(z_p))_{L_{\mathfrak p}},
\]
including infinity. Indeed a locally soluble half-cover kills the
two-torsion differences between the four contact divisors under
pullback. The common class descends by Brauer reciprocity. Thus on
the cover the four evaluations come from a global element modulo
rational scalars and squares. The square norm removes scalars and
Hilbert reciprocity gives the formula. This uses only the necessary
direction of the descent test. See [Stamminger, §3.6](https://mathe2.uni-bayreuth.de/stoll/papers/Stamminger-8descent.pdf#page=38)
and [Milne, VIII, Theorem 4.2](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=250).

| Place | Solubility check | Why the sign is exhaustive | Sign |
|---|---|---|---:|
| Real | Four real roots after setting \(z=(x,y,0,1)\) and eliminating \(x\) | Positivity | +1 |
| 2 | Modulo \(2^{10}\) | All 512 primitive vectors modulo 16 | +1 |
| 73 | Modulo \(73^4\) | Two distinct projective square classes | −1 |
| 239 | Smooth residue | \(\gamma\) locally square | +1 |
| 431 | Smooth residues | Two distinct projective square classes | +1 |
| 19417 | Smooth residue | \(\gamma\) locally square | +1 |

For the real check a linear equation recovers \(x\) at each root.
For a primitive solution modulo \(p^n\) let \(s\) be the least
valuation of a two-row Jacobian minor. The checker uses the index
of the column lattice. Since \(n>2s\), Hensel lifting in those two
coordinates preserves the vector modulo \(p^{n-s}\). At every
\(\mathfrak p\mid p\) it checks
\(v_{\mathfrak p}(\ell(z))+2v_{\mathfrak p}(2)<(n-s)e_{\mathfrak p}\),
so the lift preserves the square class. At two both completions are
unramified of degree two. For every primitive solution modulo 16
both valuations of \(\ell\) are one, so the unit parts are fixed
modulo eight. The checker enumerates these vectors by successive
binary lifts, independently of the solubility witness.

There is a check without the Hilbert-symbol routine. At odd places
use the usual residue character of the two unit parts with the tame
sign. At two the factors from pairing \(\gamma\) with 2 cancel in
the product by the square norm. In each unramified quadratic field
cube the two units \(\gamma,\ell(z)/2\) to write them as \(1+2a,1+2b\).
The sign is \((-1)^{\operatorname{Tr}_{\mathbb F_4/\mathbb F_2}(\bar a\bar b)}\).
Indeed the norm of \(1+t(\sqrt{1+2a}-1)\) is
\(1-2t-2at^2\). The equation \(-t-at^2=b\) is soluble modulo two
exactly under the zero-trace condition and then lifts by Hensel.
For necessity when \(a\) is a unit the translated polynomial
is Eisenstein, so every unit of norm \(1+2b\) has this shape up
to a scalar congruent to one modulo two. Its square is one modulo
four, giving the same residue test. When \(a\) is even the trace
condition is automatic.

At 73 and 431 the projective class of the evaluation modulo squares
is constant on each translate of \(2T(\mathbb Q_p)\) by the same
pullback argument with a local origin. There are exactly two translates.
In fact the two-division cubic has one local root and doubling is
invertible on an open pro-\(p\) subgroup. The two displayed witnesses
in the checker have distinct classes even after trying all four
rational square classes as scalars. Both give the indicated sign.

At every remaining finite prime the discriminant gives good reduction,
so the Hasse bound and Hensel give a point. The primitive tangent
has even valuation on any primitive point away from its zeros.
One can see this on the smooth integral model over each local factor
of \(L\). The horizontal zero divisor is double and there is no
vertical component, since a smooth intersection of two quadrics
spans the projective space and the form is primitive. On the regular
model the half divisor is Cartier. Thus each symbol is trivial,
including at 107 where \(\gamma\) has even valuation. This proves
local solubility and gives product \(-1\), as required.

If \(B_2(19417)\) vanished, every element of \(\Sha(T)[2]\)
would lift under multiplication by four from \(\Sha(T)[8]\), by
the Selmer exact sequence. For \(a=[X]\in\Sha(T)[4]\) take \(b\)
with \(4b=2a\). Then \(a-2b\in\Sha(T)[2]\) is divisible by two,
contrary to the obstruction. So \(F_3=0\), which excludes positive
rank and every element of order eight. Now \(F_2=F_1\) gives two
independent doubles from \(\Sha(T)[4]\). This proves the claimed
primary group without assuming finiteness of the full group.

## How to find a pencil

The original twist \(A\) has a quartic model \(y^2=g(t)\) with
\[
 g(t)=25404t^4-182792t^3+265209t^2+96068t+12848 .
\]
The invariants are \(c_4(A),2c_6(A)\), and \(t=3196/4395\) gives a
rational point. The branch quartic is irreducible, so the degree-two
fibre class has no rational half. With this point as origin its
difference from twice the origin is a nonzero class modulo doubling.
In particular \(B_1(1)=0\).

Take \(\eta=(-11w^3+65w^2+91w-1049)/174\), a root of \(g\).
To search, choose \(b\in L^\times\) of norm \(25404r\) times a square
and impose \(bz^2\in\langle1,\eta\rangle_{\mathbb Q}\) for \(z\in L\).
These are the two trace equations with multipliers \(1/g'(\eta)\)
and \(\eta/g'(\eta)\), by Lagrange interpolation. Taking norms gives
a map to the twist \(y^2=r g(t)\) on writing \(bz^2=s(t-\eta)\).
For \(19417\) a search element was \(964w^3-3337w^2-14141w+91378\)
with norm \(25404\cdot19417\cdot717^2\). Reducing the pencil and
finding a tangent over the quartic field makes the local calculation
small. The certificate starts from the integral matrices, so neither
a search for generators nor a class-group computation is needed to
check the answer.

## The full first-pairing field misses a lift

**Corollary (Equal Frobenius in the first field).**
At \(19417\) and \(331217\) the triples of first bits on the
two opposite pairs and the whole cycle are both \(000\). The primes
have conjugate Frobenius in the joint field \(F'\) constructed in
[Theorem G](HECKE_PRIME_DEPTH.md#simultaneous-casselstate-pairings)
for those three planes. Their second bits on the first plane are
one and zero, respectively. Thus no class function on this field
recovers the second bit at **every** admissible prime of zero
first bit. This finite comparison allows larger fields and does
not exclude a rule with finitely many exceptions.

**Proof.** At \(331217\) the point on the same twist convention is
\[
  \left(\frac{9322188438680210}{1940449},
        \frac{1582643910334430151571383}{2703045457}\right).
\]
The good reduction orders at 3 and 13 are 7 and 16. Reduction
at 3 restricts possible torsion primes to 3 and 7. Reduction
at 13 restricts them to 2 and 13. Thus again
the point has infinite order and all lifting forms on this plane
vanish. For the other two planes the separate first-stage check
uses the third component of [PARI/GP ellrank](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank),
the dimension of \(\Sha[2]/2\Sha[4]\). It is zero at both primes
on both planes. No inference about the second pairing uses a
numerical rank estimate.

Here \(\Sigma\) comprises infinity, two, 431 and the four vertices.
In the notation of Theorem G, \(F\) records the action on \(V=E[2]\),
the quadratic labels supported at \(\Sigma\) and the cocycles of
the sum \(U\) of the three planes. The three exterior squares are
independent. In cyclic vertex order they are generated by
\(e_1\wedge e_3,\ e_2\wedge e_4\) and
\((e_1+e_3)\wedge(e_2+e_4)\). Over \(F\) the field \(F'\)
adds their three cup primitives. Both primes have trivial quadratic labels and we may
conjugate the residual actions to the same three-cycle \(\sigma\).
By the evaluation step of Theorem G, conjugation by an element
fixing \(V\) and the quadratic labels changes the cocycle vector
by \((1-\sigma)t\) for arbitrary \(t\in\operatorname{Hom}(U,V)\).
Since \(1-\sigma\) is invertible, conjugate both vectors to zero.
The resulting restrictions to \(F\) agree. Over this fixed element
of \(\operatorname{Gal}(F/\mathbb Q)\) the eight lifts correspond
bijectively to the eight first triples by the primitive formula.
The conjugated elements therefore coincide in the full group.

## What the difference law implies for one moving prime

Let \(\mathcal P\) be the admissible primes with \(B_1(r)=0\) on
the first plane. It has positive density by Theorem G. For
\(a\in\{1\}\cup\mathcal P\) put \(s_a(r)=(-1)^{B_2(ar)}\) for
\(r\in\mathcal P\) distinct from \(a\). The first form at \(ar\)
vanishes by additivity of changes and \(B_1(1)=0\). For \(a>1\)
this describes a single moving prime **on the new base** \(A_a\).
To enforce individual admissibility there, impose also
\((r/a)=1\). Let \(I_a\) be that indicator, \(I_1=1\), and set
\(d_1=1,\ d_a=1/2\) otherwise. Write \(\mu_a(X)\) for the mean of
\(s_a(r)\) on \(r\le X\) in \(\mathcal P\) with \(I_a=1\).

**Proposition (A bound for individual biases across base twists).**
For any finite list of distinct such bases,
\[
 \limsup_{X\to\infty}\ \sum_a d_a\,\mu_a(X)^2\ \le 1 .
\]
For all but at most one base **both** values occur infinitely often
on its individually admissible primes of first bit zero. In fact,
outside at most one base each value has relative upper density at
least \(1/8\). The exceptional base could be \(A\).

The existence of a finite Frobenius governing field (allowing
finitely many exceptions) for the single bit on \(\mathcal P\) is equivalent to its existence for \(s_a\) on
the same \(\mathcal P\), without imposing \(I_a=1\), for any fixed
\(a>1\). If a field \(M\) governs \(s_1\), then for every finite
list of distinct \(a>1\) unramified in \(M\) the \(s_a\) are
independent fair signs in relative prime density, even after fixing the Frobenius class in
\(M\) and all the \(I_a\) on a nonempty Chebotarev set.

**Proof.** The [independent differences argument](HECKE_PRIME_DEPTH.md#the-limits-of-prime-labels)
in P14.a works with reference multiplier 1. We detail this change
because the fixed-count argument for products would not
justify a marginal law. For \(a>1\) use the restriction of scalars
of \(A\) from \(\mathbb Q(\sqrt a)\). The sum-and-difference
isogeny now starts at \(A\times A_a\). The two twists agree locally
at the original places. At \(a\) the composition factors on
two-torsion are copies of \(E[2]\), with local \(H^1=0\) by the
three-cycle condition. Thus the same orthogonal comparison at
step two applies, including when \((r/a)=-1\). The first form on
the restriction, with that local label, determines
\[
 D_a(r)=B_2(ar)+B_2(r).
\]
In particular each \(D_a\) is Frobenian in \(r\).

For each \(a\) inertia at \(a\) swaps just its two coordinates.
The double commutator of P14.a with two residual evaluations
therefore translates just \(D_a\) by one, fixing the old first
form and all quadratic labels. Indeed the evaluations on the
two independent plane classes can be chosen to be \((v,0)\) and
\((0,w)\) with \(e(v,w)=1\). Adjoining the quadratic fields does
not shrink their span since the evaluation module has no trivial
quotient. No inertia at a reference prime is needed. If \(M\) is
unramified at \(a\), the same commutator fixes \(M\) in the joint
compositum because its first entry acts trivially there. This proves
conditional uniformity of the differences by Chebotarev. The
quadratic labels alone are independent fair bits on \(\mathcal P\).
The old first form uses a fixed field unramified at these primes
by the unramified primitive in Theorem G, and inertia at each
new prime changes just its own label. The field assertions follow
by multiplying \(s_1\) by \((-1)^{D_a}\).

Average over \(\mathcal P\) up to \(X\). The Gram matrix of
\(I_as_a/\sqrt{d_a}\) tends to the identity. Its diagonal follows
from the label densities. Off the diagonal the unknown sign
\(s_1\) cancels, leaving a nonconstant character of the uniform
differences with fixed labels. Projecting the constant function
one onto this finite span gives the bound, since the inner products
are \(\sqrt{d_a}\mu_a(X)+o(1)\).

For the upper density assertion suppose two bases each have a
value of upper density less than \(1/8\) in their respective sets.
On the intersection of those sets the two values together have
upper frequency less than \(1/4+1/4\), by independence of the
quadratic labels. But off their union the sign product is fixed,
and that product is balanced on the intersection. This contradiction
also proves the infinitude assertion. No individual limit was used.

## The graph of two-prime twists

Use \(\mathcal P\) as above, including the square tests at 79 and
743. Take \(p_1<\cdots<p_k\) in \(\mathcal P\) with
\(p_1\cdots p_k\le X\), each tuple counted once. Graph labels are
the positions in this increasing order. Write
\[
 e_{ij}=B_2(p_i p_j),\qquad (-1)^{l_{ij}}=(p_i/p_j),\qquad i<j.
\]
By quadratic reciprocity \(l_{ij}=l_{ji}\) when extended to both
orders. Every pair has first bit zero. An edge means that the entire plane
stops at 4-Selmer, so the pair twist has rank zero and full
two-primary Sha \((\mathbb Z/4)^2\). On a nonedge the entire
plane lifts to 8-Selmer, leaving open how far it lifts.

**Theorem (The graph of second pairings).**
For three primes each of
\(000,001,010,011,100,101,110,111\) in the order \(12,13,23\)
has relative density \(1/8\). For every fixed \(k\ge2\) put
\(m=\binom{k}{2}\) and write \(N_k(X)\) for the tuple count. Then
\[
 N_k(X)\sim \frac{1}{384^k}
       \frac{X(\log\log X)^{k-1}}{(k-1)!\log X},\qquad
 \Pr_X(e=G)=2^{-m}+O_k(1/\log\log X).
\]
Thus the limiting law is \(G(k,1/2)\). The graph \(l\) is a
second independent copy in the limit. In fact for **arbitrary**
vertex weights \(w_i(p)\) of absolute value at most one, possibly
depending on \(X\), and any two labelled graphs \(G,H\),
\[
 \left|\mathbb E_X\!\left[
    \left(\mathbf1_{e=G,\,l=H}-4^{-m}\right)\prod_i w_i(p_i)
 \right]\right|\ll_k 1/\log\log X.                             \tag{G}
\]
In particular (G) applies with \(w_i\) the indicator of either
value of \(B_2(p_i)\). The graph law survives conditioning on any
such pattern of positive lower relative density. The error in (G)
is absolute before conditioning. There is no assumption on the distribution of
the individual bits.

### Why sharing a vertex costs no independence

Here is the reduction, first for \(k=3\). Write \(s(p,r)=(-1)^{B_2(pr)}\).
In the triangle character \(s(p,q)s(p,r)s(q,r)\), fixing \(q\)
leaves the first and last signs as separate weights in \(p\) and
\(r\). The restrictions \(p<q<r\) also separate. The remaining
sum is a weighted **single edge** under \(pr\le X/q\).
This works for any nonempty edge set by keeping one of its edges.
In particular, knowledge of every fixed-row difference law alone
would miss the required uniformity in the weights and cutoff.

**Proof of the reduction.** For \(a,b\in\mathbb F_2\) with
\((a,b)\ne(0,0)\), the two-prime estimate proved below is
\[
 \sup_{|u|,|v|\le1}\left|
 \sum_{\substack{p<r,\ pr\le Y\\p,r\in\mathcal P}}
 u(p)v(r)s(p,r)^a (p/r)^b\right|
       \ll \frac{Y}{\log(2Y)}\qquad(Y\ge1).                   \tag{P}
\]
Expand the two graph indicators in binary characters. Keep one
edge with nonzero coefficient pair in a nonconstant character and
freeze the other \(k-2\) primes, of product \(d\). Every other
factor depends on at most one free endpoint. Each endpoint has
its own allowed range between fixed neighbours, and \(p<r\)
handles their mutual order. Apply (P) with \(Y=X/d\).

The sum of these bounds for \(d\le X/2\) is
\[
 \ll_k \frac{X}{\log X}(1+\log\log X)^{k-2}.
\]
Indeed \(Y/\log(2Y)\ll\pi(Y)\) for \(Y\ge2\). Append one
arbitrary prime, allowing repetitions. In a product of \(k-1\)
primes exceeding \(\sqrt X\) the largest is at least
\(X^{1/(2(k-1))}\). Count that prime last by the prime number
upper bound, then sum the reciprocals of the others. Smaller
products contribute \(O_k(\sqrt X)\) by unique factorisation.
This proves the error in (G) once we count the denominator.

The five odd square tests and the class \(1\bmod8\) cost
\(2^{-5}/4\). They force splitting in \(\mathbb Q(\sqrt{-431})\),
the maximal abelian subfield of the splitting field of \(x^3-x-8\).
Among the remaining three elements two are three-cycles. Thus
admissibility has prime density \(1/192\), halved by
[Theorem G](HECKE_PRIME_DEPTH.md#simultaneous-casselstate-pairings)
to \(1/384\). This is a fixed Chebotarev set.
For the tuple count put \(Z=X^{1/\log\log X}\).
Discard products up to \(\sqrt X\), then count the largest prime
last as above. Smaller primes exceeding \(Z\) cost negligible
relative mass since their reciprocal sum is \(O(\log\log\log X)\).
With those \(k-1\) primes at most \(Z\) and product \(d\), the
last prime has \((1/384+o(1))X/(d\log X)\) choices uniformly.
Its lower cutoff costs at most \(\sqrt X Z^{k-1}\) tuples in
total. Partial summation gives harmonic mass
\((1/384+o(1))\log\log X\) per small prime. Repeated primes have
negligible mass, and sorting divides by \((k-1)!\). This proves
the denominator. The same count for prescribed fixed Chebotarev
colours at each position uses the product of their prime densities.
Indeed the harmonic measures on the small primes, normalised within
each colour and scaled by \(\log\log p/\log\log X\), all converge
to uniform measure on \([0,1]\). The ordering simplex has boundary
of measure zero.

### The two-prime estimate

[Rhoades, Theorem 4.1](https://arxiv.org/pdf/0706.4344#page=11)
treats the Legendre graph in this ordering with prescribed residues
modulo eight. We need the mixed character on a thinner set and
weights on both primes. For the unweighted graph \(e\) alone,
the qualitative version of (P) with error
\(o(Y\log\log Y/\log Y)\) already follows from the
[omitted-coordinate argument in P14](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/P14.tex)
at \(s=j=2\), with the first bits as vertex labels. The following
proof keeps the product cutoff in the Cauchy–Schwarz step and
makes the saving explicit.

**Proof of (P).** Take \(Y\) sufficiently large and fix a small
constant \(0<\eta<1/4\). Pairs with \(r\le\sqrt Y\) cost
\(O(Y/\log^2 Y)\). Those with \(p>Y^\eta\) cost
\(O_\eta(Y/\log Y)\) by summing \(Y/(p\log Y)\) up to \(\sqrt Y\).
Group the remaining \(p\)'s in dyadic intervals \([P,2P)\),
truncating the last one. Write \(R=Y/P\) and
\[
 H(P,Y)=\exp(-c\log Y/\log(2P))+\exp(-c\sqrt{\log Y})
\]
with a sufficiently small fixed \(c>0\).

For distinct \(p,p'\) in the interval, put
\(x=Y/\max(p,p')\). If \(a=1\), we have uniformly
\[
 \left|\sum_{\substack{\sqrt Y<r\le x\\r\in\mathcal P}}
 s(p,r)s(p',r)(pp'/r)^b\right|
     \ll \frac{R}{\log Y} H(P,Y).                             \tag{C}
\]
Here and below the harmless lower endpoint \(\sqrt Y\) can be
subtracted trivially. We give the uniformity argument because
using just a density for each fixed \(p,p'\) would not prove (P).

* The [orthogonal comparison](HECKE_PRIME_DEPTH.md#marked-higher-pairings-in-conductor-order)
  on the restriction of scalars from \(\mathbb Q(\sqrt{pp'})\)
  expresses the sign product using a first pairing. As in
  [P14.a](HECKE_PRIME_DEPTH.md#the-limits-of-prime-labels), the
  double commutator \(z=[[g_p,h],h']\) with inertia \(g_p\)
  translates it by the nonzero bit on the plane. It fixes the
  old first form and both quadratic labels. In particular
  \((pp'/r)^b\) is unchanged. The sign reversal holds on every
  allowed Frobenius class, including when a quadratic label is
  negative.
* The joint Galois field \(L\) of P14 has bounded degree and
  \(\log|\operatorname{disc}L|\ll\log(2P)\). Indeed the sum
  filtration of the induced two-torsion has two factors \(E[2]\).
  Allowing ramification at \(p,p'\) adds no classes for either
  factor by local vanishing. Hence only boundedly many cocycles
  and primitives are used. The auxiliary ramification is confined
  to \(p,p'\) after the primitive adjustments, and the degree
  bounds local discriminant exponents. The element \(z\) fixes
  all actions and cocycles, so lies in the central kernel of
  the primitive extension.
* Apply [Thorner–Zaman, Theorems 1.4 and 3.1](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf#page=6)
  as in [the large-prime argument](HECKE_PRIME_DEPTH.md#a-fixed-number-of-twisting-primes).
  For \(g,zg\) use the same abelian subgroup \(\langle g,z\rangle\).
  The logarithm of its conductor parameter is \(O(\log(2P))\)
  by conductor–discriminant, so \(x\ge Y^{1-\eta}\) suffices
  on choosing \(\eta\) small. The classes have equal sizes.
  Zeros with \(1-\beta\ge c_0/\log(2P)\) contribute at most the
  stated error. For smaller distance choose \(c_0\) so that the
  zero is simple in \(\zeta_L\). Put \(u=[g_p,h]\). In the
  factorisation for \(\langle u,z\rangle\) the unique vanishing
  character is fixed by conjugation by \(h'\), taking \(u\)
  to \(z^{-1}u\). It kills \(z\), so the zeta function of the
  fixed field of \(z\) also vanishes. Factoring this last zeta
  function inside the factorisation for \(\langle g,z\rangle\)
  forces its exceptional character to kill \(z\) too. Thus
  both the principal and exceptional terms cancel. The two
  exponential errors of Theorem 1.4 give (C).

For \(a=0,b=1\), absorb the restriction \(r\in\mathcal P\) into
\(v(r)\) and use **all** primes \(r\) after Cauchy–Schwarz. The
cross sum is now the quadratic character \((pp'/r)\). The same
estimate holds apart from at most one unordered pair per interval.
Indeed apply the same prime count in \(\mathbb Q(\sqrt{pp'})\).
Two distinct exceptional pairs would give distinct quadratic
fields. Their biquadratic compositum has log discriminant
\(O(\log(2P))\), and both real zeros occur in its zeta function
by the Dirichlet factorisation, counted twice if equal. This
contradicts Theorem 3.1 for sufficiently small \(c_0\).

To finish, take Cauchy–Schwarz in \(r\), removing \(v\), and
expand the square of the sum over \(p\). The upper endpoint
in each cross term is exactly \(Y/\max(p,p')\). Write \(M\)
for the number of small primes in the interval. Use the trivial
prime bound on the diagonal and any exceptional pair. For the
interval sum \(S_P\) this gives
\[
 |S_P|\ll \frac{R}{\log Y}
        \left(\sqrt M+M\sqrt{H(P,Y)}\right).
\]
Since \(M\ll P/\log(2P)\), the diagonal costs \(O(Y/\log Y)\)
over all intervals. The other term has the same bound since
\[
 \sum_{1\le h\le C\log Y}\frac{\exp(-c'\log Y/h)}h\ll 1
\]
by grouping \(h\) by powers of two, and
\(\exp(-c'\sqrt{\log Y})\log\log Y=o(1)\). This proves (P)
and completes the proof of (G).

## Reciprocity on all subproducts

The independence of the edges coexists with an exact relation
as soon as we include the twist by the whole triangle. Write
\(t_i=B_2(p_i)\) and \(b(I)=B_2(\prod_{i\in I}p_i)\). All
subproducts have first bit zero by additivity of first changes.

**Theorem (Quadratic law for the second bit).**
For every tuple, with no density exception,
\[
 \boxed{\displaystyle
 b(I)=\sum_{\{i,j\}\subseteq I}e_{ij}
             + (|I|\bmod2)\sum_{i\in I}t_i.}                 \tag{Q}
\]
In particular
\(B_2(pqr)=e_{12}+e_{13}+e_{23}+t_1+t_2+t_3\).
For even subproducts all the vertex terms disappear. On the
Boolean cube of these primes all third differences vanish.

**Proof.** First \(b(\varnothing)=0\). On the PARI model of \(A\)
as in [the point calculation](#a-point-and-a-pencil), take
\[
  \left(\frac{4957841435300389}{195827490576},
        \frac{45213593463550772905181}{86658364439653824}\right).
\]
The good reduction orders at 3 and 11 are 1 and 13, forcing
rational torsion to vanish. Thus the rational point gives positive
rank. The nonzero Mordell–Weil contribution to the plane lifts
at all steps, forcing the second form to vanish by alternation.

Fix \(a\in\mathcal P\) and let \(m\) be any subproduct avoiding
\(a\). We show that
\[
 D_a(m)=B_2(am)+B_2(m)
\]
is an affine sum of prime readings. Put \(V=A[2]\),
\(S=\operatorname{Sel}_2(A)\) and
\(R=\operatorname{Res}_{\mathbb Q(\sqrt a)/\mathbb Q}A_{\mathbb Q(\sqrt a)}\).
On \(W=R[2]\) use the sequence
\[
 0\longrightarrow V \xrightarrow{\Delta} W
       \xrightarrow{\pi} V\longrightarrow0
\]
with diagonal and coordinate sum. All twists \(R^{(m)}\) have
the same two-Selmer space \(T\). Indeed at the original places
\(m\) is locally square. At \(a\) and the factors of \(m\),
\(H^1(\mathbb Q_v,V)=0\) by the three-cycle action and local
duality, so the sequence gives the same vanishing for \(W\).
Elsewhere the conditions are unramified.

The important point is that **one can use the same lifts for
every \(m\)**. In fact
\[
             0\longrightarrow S \xrightarrow{\Delta} T
                    \xrightarrow{\pi} S\longrightarrow0          \tag{R}
\]
is exact. Inclusion and trace carry Kummer classes to Kummer
classes. The diagonal is injective on cohomology since \(V\)
has no global invariants. A class in the kernel of \(\pi\)
therefore has a unique diagonal preimage. This preimage is Selmer.
At the original places use splitting of \(\sqrt a\), at the
three-cycle primes use vanishing, and elsewhere use injectivity
on unramified tests since inertia acts trivially on the sequence.
For surjectivity take \(x\in S\) and lift it to 4-Selmer on both
\(A_m\) and \(A_{am}\), possible since both first bits vanish.
The sum-and-difference isogeny from their product to \(R^{(m)}\)
sends this pair to a class killed by two, since it kills
\((x,x)\) on two-torsion. This is a class in \(T\), as \(W\)
has no global invariants. Applying the adjoint gives \((x,x)\)
so the class maps to \(x\).

Write \(C_m\) for the first form on \(T\). The diagonal and trace
are adjoint. By [naturality](https://arxiv.org/pdf/2103.08530v3),
\(C_m(\Delta x,Z)=B_{1}(m)(x,\pi Z)=0\).
Thus the entire kernel in (R) is radical. Choose **any** fixed
lifts \(X,Y\in T\) of a basis of \(S\). The
[orthogonal comparison at step two](HECKE_PRIME_DEPTH.md#marked-higher-pairings-in-conductor-order)
now reads
\[
                         D_a(m)=C_m(X,Y).
\]
Indeed the isogeny sends paired lifts to such lifts, and its
adjoint composite is multiplication by two. This explains why
the usual dependence of orthogonal reduction on the pairing
itself disappears here.

By the first-form calculation,
\[
 C_m(X,Y)+C_1(X,Y)=
       \sum_{r\mid m}\big(C_r(X,Y)+C_1(X,Y)\big).
\]
To check the extra place in [Morgan, Proposition 3.3 and
(3.5)–(3.6)](https://arxiv.org/pdf/2309.02374), use a cup
primitive \(\gamma\) unramified outside the original places and
\(a\), removing other odd inertia by quadratic characters.
At \(a\) the twisting character \(\chi_m\) can be unramified
nontrivial. Write the local cocycle \(X=dP\) using local vanishing
and lift by the coboundary of \(1\otimes P\). The extra invariant
is that of \(\chi_m\cup(P\cup Y+\gamma)\), linear in \(\chi_m\).
At each prime dividing \(m\), Frobenius minus one is invertible
on \(W\), so the remaining local term is the usual single-prime
reading. At the original places the change is zero.

Consequently
\[
 D_{p_i}(m)=t_i+\sum_{p_j\mid m}(e_{ij}+t_i+t_j)
\]
with symmetric edge indices. Starting at the empty set and
adding one prime at a time gives (Q). The proof works with any
fixed initial plane and zero first form under the same local
hypotheses. For a nonzero constant second bit, apply the formula
to \(B_2(m)+B_2(1)\).

### Which dependencies survive?

* The directed differences obey
  \(D_{p_i}(p_j)+D_{p_j}(p_i)=t_i+t_j\).
  The symmetrised differences therefore sum to zero around every
  cycle. In contrast the triangle sum of the **edges** is fair.
* For any list of subsets \(I\) form a binary matrix \(M\)
  with one row per subset and one column per pair, entry one for
  containment of the pair. Put \(v_I=(|I|\bmod2)\sum_{i\in I}t_i\).
  Conditional on the vertex bits on a stratum of positive lower
  density, the subproduct vector is asymptotically uniform on
  \(v+\operatorname{im} M\), also after prescribing \(l\).
  Each attainable vector has limiting probability
  \(2^{-\operatorname{rank} M}\). Thus the left kernel gives
  all the affine constraints there. Without any condition on
  the vertex bits, every character outside the left kernel
  still has mean tending to zero. A character in that kernel
  is exactly its vertex sign by (Q).
* For example, take all triples. In edge coordinates a triangle
  records the sum around it, plus its three vertex bits.
  The triangle sums have rank \(\binom{k-1}{2}\). The triangles
  through vertex 1 have private opposite edges and span, since
  the four boundaries of a tetrahedron add to zero. On four
  vertices the four **triple twist** bits therefore sum to
  \(\sum_i t_i\). This last term is invisible in the graph law.

For a replay of the base point, the first inputs and finite
checks of the identities run

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_pairing_graph.py
~~~

The [checker](hecke-slice-profiles/replay/check_pairing_graph.py)
uses Python 3.12.3 and PARI/GP 2.15.4. Its graph enumeration is
binary linear algebra on formal bits. It does not evaluate the
second bits of any two-prime twists or estimate their density.

## Three planes on the same vertices

**Corollary (The coloured four-cycle law).**
Retain the same prime set \(\mathcal P\). Write \(c_i\) for the
triple of first bits at \(p_i\) on the [two opposite pairs and
the cycle](HECKE_PRIME_DEPTH.md#three-simultaneous-descent-tests).
Its first entry is zero. The other two entries give independent
fair vertex colours in the limit, independently over the \(k\)
vertices. Given the colours, the second tests on the first
plane are available on every pair. On either other plane they
are available exactly across the cut of its colour. **All**
the available bits and the \(m\) unordered Legendre bits are
jointly independent and fair in the limit.

**Proof.** The three exterior squares are independent as in
[the joint field calculation](#the-full-first-pairing-field-misses-a-lift).
Theorem G and the ordered count give the vertex law.
Since the untwisted triple is \(011\), the pair triple at
\(ij\) is \(c_i+c_j+011\). A zero coordinate leaves the
whole plane, while a one leaves no second test.

For fixed vertex colours freeze all but the two endpoints of
a pair carrying a nontrivial character, as in (G). In (P)
replace the second bit by any nonempty sum of available bits
on the edge. Restrict \(p,p'\) to the same specified first triple
and \(r\) to its specified triple. Use the joint fields for their
restrictions of scalars as in (C). The double commutator still
fixes all three original first forms. It adds a common alternating
form on the span of the coordinate sums, pulled back to each
restriction. Each selected plane lies in those sums by the
orthogonal lifts for both pair twists. Their wedges are independent,
so some decomposable dual wedge evaluates to one on the selected
sum. Its commutator reverses the character. The degree and
discriminant bounds are unchanged up to constants for this fixed
list. In the pure Legendre case absorb both colour restrictions
into the weights. This proves the same bound and hence the
conditional law. The cut constraint belongs to the first
pairings. There is no further restriction on the available
second tests.

## The remaining moving evaluation

Fix \(p=19417\). Reciprocity here has a literal symmetric form
\[
 B_2(r)=1+D_p(r)+D_r(p),\qquad r\in\mathcal P,\quad r\ne p .
\]
Expand both differences and cancel \(B_2(pr)\). The first difference
has a fixed field. The second requires evaluating at \(p\) a
restriction of scalars built with \(r\). Thus a finite field for
this last evaluation in the variable \(r\) is equivalent to a
finite field for the original problem. Half density is equivalent
to cancellation of the average of
\((-1)^{D_p(r)}(-1)^{D_r(p)}\). Separate marginal information would
not suffice even if available.

In particular the independent-difference **distribution** alone
admits arbitrary individual signs. Add \(\sum_{\ell\mid m}c(\ell)\)
to a hypothetical bit at each squarefree \(m\) of zero first form,
for any binary function \(c\) on the eligible primes. This changes
each \(D_a\) by the constant \(c(a)\) and preserves its joint
uniform law. This is a statement about what the statistics determine,
without changing any actual arithmetic pairing. The examples
settle existence. Infinitude of both outcomes for \(A\), half
density, and a fixed governing field for \(A\) remain open here.
