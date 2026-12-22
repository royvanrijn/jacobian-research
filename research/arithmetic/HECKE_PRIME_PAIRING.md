# The second lifting pairing at one prime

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
