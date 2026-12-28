# Modular visibility at supersingular primes and ramified quadratic twists

**Theorem (One quotient at a good supersingular prime).**
Let \(E/\mathbb Q\) be semistable of conductor \(N\), let \(p\) be a
prime of good supersingular reduction, and let \(d\) be an odd
fundamental discriminant prime to \(Np\), allowing \(1\). Put
\[
  D=E^{(d)},\qquad r=\operatorname{rank}D(\mathbb Q),\qquad
  X=\Sha(D/\mathbb Q)[p^\infty],\qquad n=\dim_{\mathbb F_p}X[p].
\]
With the finiteness input below there is a single inclusion over
\(\mathbb Q\)
\[
 D\hookrightarrow C,\qquad
 J_0\left(Nd^2\prod_{q\in Q}q\right)\twoheadrightarrow C
\]
killing all of \(X\) in \(H^1(\mathbb Q,C)\). For \(X\ne0\) one may take
\(r+n\) distinct primes outside any prescribed finite set, with
\(v_p(q+1-a_q(E))\) above any prescribed bound. Each partner uses
the same \(r\) primes and just one of the other \(n\). For \(X=0\)
take \(Q=\varnothing\) and \(C=D\). No extra image or bad-prime
ramification hypothesis is needed. This includes \(p=2,3\).

Together with the [ordinary theorem](HECKE_ORDINARY_VISIBILITY.md)
this covers every good prime with full residual image in this family.
The [ramified twist theorem](#ramification-at-the-coefficient-prime)
also allows every \(p\ge5\) dividing \(d\) under full residual image,
including \(d=(-1)^{(p-1)/2}p\). The [conclusion for several primes](#one-quotient-for-several-primes)
combines both ranges using one copy of \(D\).

The key point is an integral equation for the finite local condition.
Over the signed Hecke order the two local cohomology coordinates can
be chosen so that the second vanishes exactly on the finite-flat
classes, even for arbitrary finite-length coefficient modules. This gives
zero precision loss at \(p\). The argument uses good reduction of
the partner and residual local vanishing. Its characteristic-zero
constituents need no prescribed slope. At two, inertia rules out
both étale and multiplicative factors in the coefficient modules.
This is what allows Raynaud's boundary result to replace unrestricted
uniqueness. Parity can be tested at an odd prime because the rank
of a newform variety over its coefficient field is independent of
the completion.

## Inputs and comparison

As in the [ordinary theorem](HECKE_ORDINARY_VISIBILITY.md#inputs-and-comparison),
we use [OpenAI, December 25, Theorem 1.1](sources/openai-sha-finiteness-2026-12-25.pdf).
More precisely, assume \(X\) finite. For \(X\ne0\) also assume
finiteness of the \(\ell\)-primary Sha of \(D\) and of the twisted
newform varieties used below at an odd prime \(\ell\). For odd \(p\)
take \(\ell=p\). For \(p=2\) one may take any auxiliary odd prime,
for instance one away from all the levels after choosing the partners.
At this prime only equality of the relevant rational finite Selmer
spaces with the images of points is needed. The dyadic case does
not require a further finiteness assumption at two for the partners.
The theorem can thus be read conditionally on these assumptions. The local argument is independent of them. This is an
internal proof without independent validation of the finiteness
preprint, external review or a priority claim.

[Jetchev–Stein, Conjecture 7.1.1](https://wstein.org/papers/vishigher/jetchev-stein-vishigher.pdf#page=19)
asks for an inclusion killing a given class. Here \(h=0\), with a
modular quotient as ambient variety. Their Proposition 7.2.1
already gives individual visibility for elliptic classes of order
two or three.
[Tamiozzo, Corollary 4.1.2 and
its proof](https://arxiv.org/pdf/2402.07317#page=13) already cover
supersingular \(p>3\) for the group killed by \(p\) on a non-CM curve
of squarefree conductor with surjective image, residual ramification
at every level prime congruent to \(\pm1\bmod p\) and, in this case,
a level prime where the residual extension of the nontrivial
unramified quadratic character by its cyclotomic twist is ramified.
His Theorem 4.1.1 gives a common embedding over the auxiliary quadratic
field, defined over \(\mathbb Q\), and restriction is injective on
\(p\)-torsion. The issues here include the higher exponents, the
level bound and the removal of those local ramification conditions.

## Residual image and the signed lattice

By [Serre, Proposition 12](sources/serre-1972-galois-torsion.pdf#page=18)
at absolute ramification index one, inertia on \(E[p]\) is a full
nonsplit Cartan \(C_0\), and the decomposition group is its normalizer
since the residue field is \(\mathbb F_p\). Thus the representation
is irreducible and \(U=D[p]\) has no local invariants at \(p\), since
the twist is unramified there.

At \(p=2\) this already gives full image. The Cartan is \(C_3\)
and its normalizer is \(\mathrm{GL}_2(\mathbb F_2)=S_3\). In
particular the sign character is unramified at two and nontrivial
on Frobenius.

Now suppose \(p\) is odd. By [Serre, Proposition 17](sources/serre-1972-galois-torsion.pdf#page=25)
the global image is full or lies in a Cartan normalizer, the Borel
case being excluded. The exception at five concerns a split Cartan.
Indeed a generator of \(C_0\) has projective order \(p+1\), whereas
elements outside a Cartan in its normalizer have projective order two.
Thus in the normalizer case the Cartan contains this generator and
equals \(C_0\) by its centralizer. At three one can also see the
dichotomy from the index three of the local normalizer. The resulting
normalizer quotient character would be nontrivial locally at \(p\)
and unramified there. At every other finite prime inertia is trivial
or unipotent of \(p\)-power order by semistability, so this quadratic
character is everywhere unramified at finite primes, impossible over
\(\mathbb Q\). This proves full image.

We can therefore use the [division-field lemma](HECKE_ORDINARY_VISIBILITY.md#restriction-to-division-fields)
and [signed weak specialization](HECKE_ORDINARY_VISIBILITY.md#simultaneous-raising-on-tate-lattices)
for every \(p\). At two the quadratic resolvent must ramify at some
odd \(\ell\mid N\), giving primitive multiplicative inertia there.
Its square and conjugates control restriction to every division
depth as in that lemma. The raising argument uses a cyclic residual
Frobenius at each added prime, the away trace algebra and the two
saturated lattice images. It needs no unit eigenvalue of \(T_p\).

In the good supersingular theorem take all added signs \(+1\).
For each raising set \(W\) write \(R\) for the resulting local signed
order, \(\mathfrak m\) for its maximal ideal, \(\kappa=\mathbb F_p\)
for its residue field and \(T=R^2\) for the twisted Galois lattice.
Here \(R\) is finite free over \(\mathbb Z_p\) with reduced generic
fibre, and \(T/\mathfrak mT=U\). Retain the [partner construction](HECKE_ORDINARY_VISIBILITY.md#the-partner)
through the map \(\phi_W\). Thus \(T\) is a Galois direct summand of
\(T_p B_W\), and a specialization \(\theta:R\to\mathbb Z/p^a\)
identifies its specialized representation with \(D[p^a]\).
The twisted newform levels \(Nd^2\prod_{q\in W}q\) are prime to \(p\).
The varieties have good reduction at \(p\) by
[Darmon–Diamond–Taylor, Theorem 1.50](sources/darmon-diamond-taylor-fermat.pdf),
preserved in forming the product and changing lattice by isogeny
([Serre–Tate, Corollary 2 to Theorem 1](sources/serre-tate-good-reduction-1968.pdf#page=3)).

## One equation over the order

Write \(K=\mathbb Q_p\), \(\mathcal O=\mathbb Z_p\) and
\(T_L=T\otimes_R L\) for a finite length \(R\)-module \(L\) with
trivial Galois action on the coefficient factor. For a finite flat
model \(\mathcal T_L\) over \(\mathcal O\) put
\[
 F(L)=\operatorname{im}\big(H^1_{\rm fppf}(\mathcal O,\mathcal T_L)
                    \longrightarrow H^1(K,T_L)\big).
\]
For \(L=R\) use the preimage \(F(R)\) of the Bloch–Kato finite
subspace of \(H^1(K,T[1/p])\).

**Lemma (Finite-flat base change).**
There are classes \(x,y\in H^1(K,T)\) inducing, functorially for all
finite length \(L\) and also for \(R\),
\[
  H^1(K,T_L)=Lx\oplus Ly,\qquad F(L)=Lx.                         \tag{1}
\]
For \(u\in L\), write \(ux\) for the image of \(x\) under the
coefficient map \(T\to T_L,\ t\mapsto t\otimes u\), and similarly
for \(y\). Thus (1) asserts that \((u,v)\mapsto ux+vy\) identifies
\(L^2\) with full cohomology and \(L\oplus0\) with the finite
condition. The second coordinate is given on cocycles by a single
\(R\)-linear combination of finitely many scalar evaluations, with
the same coefficients acting on each \(L\).

**Proof.**
Consider generic modules admitting finite flat commutative models
and filtered by copies of \(U\). This class is closed under finite
sums and subquotients. Indeed \(U\) is simple locally, and schematic
closure of a subgroup followed by the fppf quotient supplies models
of the subgroup and quotient by [Raynaud, §2.1](sources/raynaud-group-schemes-1974.pdf#page=20).
In particular take the closure of \(T/p^sT\) inside
\(\mathcal B_W[p^s]\), where \(\mathcal B_W\) is the good model.
The generic inclusion exists by the Tate direct summand, and the
filtration follows from \(R\)-freeness and a composition series of
\(R/p^s R\). Every \(T_L\) is a quotient of a finite sum of these
for large \(s\).

For odd \(p\), [Raynaud, Theorem 3.3.3 and Corollary 3.3.6](sources/raynaud-group-schemes-1974.pdf#page=29)
give uniqueness and extension of maps since \(1<p-1\).
For \(p=2\) every model in this class is **biconnected**. In fact
a nonzero étale quotient would have unramified generic fibre.
A nonzero multiplicative type subgroup would have a nonzero
unramified Cartier dual. Both are impossible since all composition
factors of the generic fibre and of its Cartier dual are \(U\)
by the Weil pairing, and \(C_3\) acts without fixed vectors on
\(U\). Over the henselian base the connected component is thus
the whole model, with zero multiplicative part.

At \(e=p-1=1\), [Raynaud, Remark 3.3.5](sources/raynaud-group-schemes-1974.pdf#page=29)
says that the canonical map from the maximal to the minimal model
induces an isomorphism on biconnected components. Here that is the
whole map. Every model lies between these two in the order of
[§2.2, especially Corollary 2.2.3](sources/raynaud-group-schemes-1974.pdf#page=22),
so the model with specified generic fibre is unique. For a generic
map take the closure of its graph in the product. Projection to
the source is an isomorphism by this uniqueness, giving the desired
extension. Flatness of the source gives uniqueness of the map.
Finally the closure of a generic kernel and the flat quotient by
it are the unique models of the kernel and image. The latter is
also the closure of the image in the target. This proves exactness
for short exact sequences in the class. In particular all \(R\)-actions
and coefficient maps extend and respect composition.

For a finite flat group, restriction on \(H^1_{\rm fppf}\) to the
generic fibre is injective. A generically trivial torsor has a section
by properness. Since \(T\) is \(R\)-free, an exact sequence
\(0\to L'\to L\to L''\to0\) gives exact models and
\[
                  0\to F(L')\to F(L)\to F(L'')                  \tag{2}
\]
exact at the first two terms. Indeed \(H^0(K,T_{L''})=0\) by
filtration by copies of \(U\), so the first map on generic \(H^1\)
is injective. If the image in the last group vanishes, it vanishes
over \(\mathcal O\) by the torsor argument, and flat cohomology
gives the lift. The same proof gives the inverse image property
under injections. At good reduction
[Česnavičius, Proposition 2.5(d)](sources/cesnavicius-selmer-flat-1301.4724v4.pdf#page=7)
identifies the flat image for multiplication by \(p^s\) with the
local Kummer image. The isogeny is flat and both component groups
are trivial. In particular
\[
      F(\kappa)=D(K)/pD(K),\qquad \dim_\kappa F(\kappa)=1,
\]
using the Kummer identification, local rank one and \(D(K)[p]=0\).
Thus (2) gives \(\ell_R F(L)\le\ell_R L\) by induction on length.

Local duality and the Euler characteristic
([Milne, I.2.3 and I.2.8](sources/milne-arithmetic-duality-2006.pdf))
give \(H^2(K,U)=0\) and \(\dim_\kappa H^1(K,U)=2\), since the
Weil dual of \(U\) is \(U\). Filtering again shows \(H^0,H^2\)
vanish on every \(T_L\). Thus \(L\mapsto H^1(K,T_L)\) is exact on
finite length modules. A basis of \(H^1(K,U)\) lifts to \(H^1(K,T)\)
by successive surjections at \(R/\mathfrak m^s\) and inverse limit
(the \(H^0\)'s vanish). For any two such lifts the map
\(L^2\to H^1(K,T_L)\) is a natural transformation of exact functors
which is an isomorphism at \(\kappa\). Induction on length gives the
isomorphism for all finite \(L\), and passage to the limit gives
\(R^2\simeq H^1(K,T)\). The \(\mathfrak m\)-adic and \(p\)-adic
topologies agree since \(R/pR\) is Artinian local.

Let \(d_R=\operatorname{rank}_{\mathbb Z_p}R\). The lattice \(F(R)\)
is saturated over \(\mathbb Z_p\) by definition and has rank \(d_R\).
Indeed \(V=T[1/p]\) is de Rham as a summand of the Tate representation
of an abelian variety. Each rank-two factor has cyclotomic determinant
by [Darmon–Diamond–Taylor, Theorem 3.1(b)](sources/darmon-diamond-taylor-fermat.pdf).
The determinant pairings followed by field traces identify \(V\)
with its dual twist over \(\mathbb Q_p\). By [Bloch–Kato, Proposition
3.8](sources/bloch-kato-tamagawa-1990.pdf), the finite subspace is
its own annihilator and therefore has half the dimension of
\(H^1(K,V)=H^1(K,T)[1/p]\).

Every element of \(F(R)\) reduces into \(F(R/p^s R)\). Indeed its
image in \(H^1(K,T_p B_W)\) is rationally Kummer by
[Bloch–Kato, §3 and Example 3.11](sources/bloch-kato-tamagawa-1990.pdf).
The completed local Kummer image is saturated by the inverse limit
of the Kummer sequences, since the quotient embeds in the torsion-free
\(T_p H^1(K,B_W)\). Its reduction is flat for
\(\mathcal B_W[p^s]\) by the good-reduction Kummer comparison.
It maps to zero generically in the quotient by the closure of
\(T/p^sT\), hence also integrally by the torsor argument. The flat
cohomology sequence lifts it to the closure. Generically that lift
is the original reduction, since the inclusion of the summand is
split on generic modules. Thus we never need a finite-flat extension
of the generic projector on all of \(B_W[p^s]\).

In particular
\[
           F(R)/pF(R)\ \hookrightarrow\ F(R/pR)
\]
by saturation and the calculation of full cohomology. The left side
has length \(d_R\), the upper bound for the right side, since
\(\kappa=\mathbb F_p\). Hence the injection is onto. Apply (2) to
\[
           0\longrightarrow\mathfrak m/pR\longrightarrow R/pR
                     \longrightarrow\kappa\longrightarrow0.
\]
The kernel of \(F(R/pR)\to F(\kappa)\) has length at most
\(\ell_R(\mathfrak m/pR)=d_R-1\). Its image therefore fills the
residual line. This produces a primitive lift even for a nonmaximal
order, without assuming that reduction of a saturated
\(\mathbb Z_p\)-lattice modulo \(\mathfrak m\) preserves its rank.

Choose \(x\in F(R)\) lifting a generator and \(y\) lifting a
complementary class. They give the full cohomology bases just proved.
For finite \(L\), each map \(R\to L\) factors through some \(R/p^s R\),
so \(Lx\subset F(L)\). Its length is the upper bound, proving (1).
For \(R\) the equality follows by reducing modulo every \(p^s\).

Choose cocycle representatives for \(x,y\) and precede them by the
two coboundaries of the standard basis vectors of \(T\). These four
cocycles identify \(L^4\) with \(Z^1(K,T_L)\) by (1) and vanishing
of invariants. Modulo \(\mathfrak m\) their scalar evaluations
on \(G_K\) span the dual four-space, since a cocycle zero everywhere
is zero. Select four such evaluations with invertible matrix modulo
\(\mathfrak m\). The matrix over \(R\) is invertible. The last row of its
inverse applied to the evaluations gives the \(y\)-coordinate, denoted
by \(\lambda_p\), over every coefficient module. ∎

### Interpretation as an extension and reduction at every depth

For a finite length quotient \(A\) of \(R\) and a cocycle \(z\) with values
in \(T_A\), the condition \(\lambda_p(z)=0\) says precisely that
\[
       0\longrightarrow T_A\longrightarrow T_A\oplus A
            \longrightarrow A\longrightarrow0,\qquad
       g(v,b)=(gv+bz(g),b)
\]
extends to finite flat commutative groups with \(A\)-action and
constant quotient over \(\mathcal O\). The fibre over \(1\) gives
the torsor in one direction. Conversely twist the split model by
a flat torsor for \(\mathcal T_A\) representing the class, using
the shears \((v,b)\mapsto(v+bu,b)\) for \(u\in\mathcal T_A\).
These are \(A\)-linear group automorphisms fixing the ends, so
faithfully flat descent of the finite locally free algebras gives
the required extension. On the generic fibre this gives the displayed
action in a torsor trivialization. For \(T\) the condition is equivalent
to these tests on all \(R/p^k R\) by (1) and separatedness.

The middle terms have a constant quotient, so at two the
biconnected argument does not apply to them. To see compatibility,
push the torsor at depth \(k+1\) forward along the reduction of
the kernel to depth \(k\). The reduction of the given cocycle identifies
the resulting generic torsor with the generic fibre of the torsor at
depth \(k\). This isomorphism extends uniquely, since the sheaf of
equivariant isomorphisms is a finite flat torsor, hence proper.
Locally for the fppf topology choose a section upstairs and its
corresponding section downstairs. In the resulting splittings
reduce both coordinates. These maps descend since reduction
intertwines the two shear actions. This uses that the extension
is linear over the coefficient ring. A section over \(1\) gives a
linear splitting by scalar multiplication. On the first coordinate
the kernel is the image of \(p^k\) by exactness for coefficient modules,
and on the constant coordinate this holds directly. Thus the
quotient by \(p^k\) of the middle term at depth \(k+1\) is the
middle term at depth \(k\), with the specified generic map.

In particular \(F(R)\otimes_R L\to F(L)\) is an isomorphism even for
nonflat coefficients. Along \(\theta\bmod p^k\), for **every** \(1\le k\le a\),
uniqueness identifies the model with \(\mathcal D[p^k]\) for the good
model \(\mathcal D\) of \(D\). The kernel of the row on cohomology is
exactly \(D(K)/p^kD(K)\). If specialized cocycle values are divisible by
\(p^t\) at depth \(a\), dividing gives a cocycle at depth \(a-t\).
The row there vanishes if it vanished before division, since multiplication
by \(p^t\) embeds \(\mathbb Z/p^{a-t}\) in \(\mathbb Z/p^a\).
For example \(p y\) at depth two has zero residual class but fails
the finite-flat test at depth two.

The assertion for \(R/p^kR\) has no cutoff. An elliptic specialization
of one fixed raised order is used only through its given depth \(a\).
The raising primes can be chosen afresh for arbitrarily large \(a\).
In fact for fixed nonempty \(W\) any such elliptic specialization
at depth \(k\) necessarily satisfies
\[
                  k\le\min_{q\in W} v_p(q+1-a_q(E)).
\]
At each \(q\) the trace on a Frobenius lift in the signed new space
is \(q+1\) by the split Steinberg description, hence also in \(R\)
by torsion-freeness. On elliptic torsion it is \(a_q(E)\) modulo
\(p^k\), since the twist splits. The difference is
\(\#E(\mathbb F_q)>0\). Thus a single fixed raised space cannot
specialize to the elliptic system at unbounded depths.

## Simultaneous visibility

**Proof of the theorem.**
The zero case follows from modularity and the twist conductor. Otherwise
write \(p^H=\exp X,\ s_X=\log_p|X|\), and choose generators \(y_i\)
of cyclic summands of orders \(p^{h_i}\). Use \(S_k=\operatorname{Sel}_{p^k}(D/\mathbb Q)\).
Take lifts \(t_i\in S_{h_i}\) and the Kummer columns of a free
Mordell–Weil basis. Their residual classes form a basis of \(S_1\)
by Kummer theory and the basis \(p^{h_i-1}y_i\) of \(X[p]\).
There is no rational \(p\)-torsion.

Put \(\lambda=v_p(2)\). With \(\omega(N)\) the number of prime
divisors of \(N\), take
\[
 \begin{aligned}
 f&=\lambda+\sum_{v\mid Nd}\log_p|D(\mathbb Q_v)[p^\infty]|,\\
 u&=\sum_{\ell\mid N} v_p\big(v_\ell(\Delta_{\min}(E))\big)
           +\lambda(\omega(N)+r+1),\\
 a&=s_X+2f+H,\qquad A\ge a+u .
 \end{aligned}                                                    \tag{3}
\]
Here \(f\) includes a possible loss at infinity and \(u\) pays
for all the original inertia entries and all sign projectors in
the signed specialization, with \(|W|=r+1\).
Increase \(A\) for the desired lower bound. Choose the [independent
readings](HECKE_ORDINARY_VISIBILITY.md#restriction-to-division-fields)
at division depth \(A\), one prime per column with unit reading there
and zero on every other column at its own precision (points at \(a\)).
We have \(\chi_d(q)=1\) and \(a_q(E)\equiv q+1\bmod p^A\).
For odd \(p\) take \(q\equiv-1\bmod p^A\). At two use a lift
of primitive unipotent inertia, so \(q\equiv1\bmod 2^A\) and
\(\bar F_q\) is a transvection.

Take the point primes \(\mathcal P\) and, for each \(i\), use
\(W=\mathcal P\cup\{q_i\}\), where \(q_i\) reads \(t_i\).
Put \(j=h_i\). For \(q\in W\) write \(F_q\) for the action of
an arithmetic Frobenius lift. On \(D[p^k]\), \(k\le a\), its
polynomial is \((X-1)(X-q)\). Both \(F_q-1\) and \(F_q-q\)
have a unit entry, by distinct residual roots for odd \(p\)
and the transvection at two. Each has determinant zero, so Smith
reduction gives free lines for the kernel, image and cokernel.
Cayley–Hamilton and equality of orders give
\(\ker(F_q-q)=\operatorname{im}(F_q-1)\) even at the repeated
root. The unramified coinvariants are free lines with reduction
and inclusion given by the usual maps of precisions.

At depth \(j\) localization of \(S_j\) onto their product is
surjective. At depth \(a\) the strict subgroup of \(S_a\), zero
at \(W\), has order at most \(p^{s_X-j}\). Indeed
\(|S_a|=p^{ar+s_X}\), the points
give all \(p^{ar}\) readings at \(\mathcal P\) and zero at \(q_i\),
and inclusion of \(t_i\) multiplies its unit reading by \(p^{a-j}\)
at \(q_i\), giving another factor \(p^j\).

### Parity and the matrix

Use the signed order and partner above for this \(W\), specializing
to depth \(a\) by (3). We first show that each selected factor
contains a nonzero rational Kummer class. Apply
[Nekovář, Theorem 1.4(a), p. 1107](https://msp.org/ant/2013/7-5/ant-v7-n5-p.pdf#page=91)
at the **odd** coefficient prime \(\ell\) of the finiteness input,
to the newform of \(D\) and to every twisted partner newform \(g\).
The base \(\mathbb Q\) has odd degree and the forms are cuspidal
of weight two with trivial character. At a place \(\nu\mid\ell\)
of the coefficient field \(K_g\), the representation \(V_\nu(g)(1)\)
in the geometric Frobenius convention is the covariant Tate
constituent (the dual of \(V_\nu(g)\) by its determinant).
The finite Selmer dimension over \(K_{g,\nu}\) has analytic parity.

For \(D\), Kummer theory and finiteness at \(\ell\) therefore give
sign \((-1)^r\). The original Steinberg signs agree, twisting
at \(d\) contributes the same factors, and each added split Steinberg
prime contributes \(-1\) by \(U_q=1,\ \chi_d(q)=1\). Thus by the
[twist sign formula](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/P11.tex)
the partner sign is \((-1)^{r+r+1}=-1\).

Write \(A_g\) for the twisted newform variety and
\(P_g=A_g(\mathbb Q)\otimes_{\mathbb Z}\mathbb Q\).
It is a \(K_g\)-vector space by the rational Hecke action.
By [Darmon–Diamond–Taylor, Definition 1.44, Lemma 1.48 and (3.1.1)](sources/darmon-diamond-taylor-fermat.pdf),
the rational Tate module splits according to
\(K_g\otimes\mathbb Q_\ell=\prod_{\nu\mid\ell}K_{g,\nu}\).
The Kummer map is equivariant for this action. Finiteness of
\(\Sha(A_g/\mathbb Q)[\ell^\infty]\) identifies its rational
finite Selmer space with \(P_g\otimes_{\mathbb Q}\mathbb Q_\ell\)
by the Kummer sequences and the local finite comparison. Explicitly,
scale a rational finite class to the Tate lattice. At each place
the integral local Kummer image is saturated by the same inverse
limit argument used for (1), so all reductions belong to the
corresponding Selmer groups. Their images in the inverse limit
of the Sha groups vanish by finiteness. Conversely points give
finite classes. Taking the \(\nu\)-factor gives
\[
 \dim_{K_g}P_g
 =\dim_{K_{g,\nu}} H^1_f(\mathbb Q,V_\nu(g)(1))
 \equiv 1\pmod 2 .
\]
Consequently each \(P_g\otimes_{K_g}K_{g,\mathfrak p}\) for
\(\mathfrak p\mid p\) is nonzero and injects by Kummer into
the corresponding finite Selmer space. The isogeny defining
\(B_W\) preserves these rational summands. In particular at two
we transport the dimension of a space of points, without comparing
Selmer groups at different primes or integral Hecke orders.

Use the [normalized global cocycle matrix](HECKE_ORDINARY_VISIBILITY.md#local-losses-and-the-extra-equation)
for ramification in \(\Sigma=\{p,\infty\}\cup\{v:v\mid Nd\}\cup W\),
normalizing at an element acting residually by \(-I\) for odd \(p\)
or of order three for \(p=2\). Its difference from the identity is
invertible, so each cohomology class has a unique normalized cocycle.
Replace the ordinary part of (5) there by our single row. The local equations are
\[
 (F_q-q)z(g)=0\quad(g\in G_q,\ q\in W),\qquad
                     \lambda_p(z|_{G_K})=0.                       \tag{4}
\]
The four local evaluations are evaluations of words in the same
global generators. Hence the relators, normalization and (4) give
a finite matrix \(M:R^m\to R^l\) by the same Noetherian argument.
The equations commute with specialization. This does not require the
global kernel to commute with tensor product.

On every generic factor the kernel is the finite Selmer space.
At \(p\) this follows by inverting \(p\) in (1). Elsewhere rational
local \(H^1\) vanishes by duality and the Euler characteristic as
in the ordinary proof. At the added primes coboundaries satisfy (4)
since the Steinberg quotient is trivial and the first line has
Frobenius \(q\). Thus every \(m\)-row minor vanishes in \(R\) by
the point subspaces just found, reducedness of \(R[1/p]\) and
torsion-freeness of \(R\).

### Precision and one common quotient

For the elliptic solutions at every \(k\le a\) the only possible
losses off \(W\) are at \(v\mid Nd\) and at infinity. At a finite
such \(v\) the local image modulo Kummer has size bounded by
\(|D(\mathbb Q_v)[p^\infty]|\) by local duality. At infinity it
embeds in \(H^1(\mathbb R,D)[p^k]\), of order at most \(p^\lambda\)
by real duality and the component group bound of two. At \(p\)
use (1), and elsewhere unramified classes are Kummer. Thus the
combined size is at most \(p^f\), and dropping \(f\) digits kills
these images since it multiplies Weil–Châtelet classes by \(p^f\).

At \(q\in W\) the elliptic localization is zero if unramified, since
\(\ker(F_q-q)=\operatorname{im}(F_q-1)\) on coefficients and (4)
holds. Adjoin a scalar row detecting tame inertia at \(q_i\)
by a unit coordinate on that line, lifted to \(R\). In the augmented
kernel at depth \(a\), classes Kummer off \(W\) vanish at \(q_i\).
Pairing with the point columns by global reciprocity then puts their
localizations at \(\mathcal P\) in the self-annihilating unramified
lines, hence forces zero throughout \(W\). The strict bound and
normalization give the augmented kernel length bound
\[
             b=s_X-j+f,\qquad a=b+f+j+H>b.                       \tag{5}
\]
Thus Smith reduction gives an \(m\)-row minor of valuation at most
\(b\), necessarily using the extra row. The signed cofactors of its
other rows give a vector in \(\ker M\) over \(R\) whose specialized
minimum valuation is \(t\le b\), since applying the extra row
recovers the minor up to sign.

On any field factor of \(R[1/p]\) where this vector is nonzero,
some \((m-1)\)-row minor of \(M\) is nonzero. Since all \(m\)-row
minors vanish, the kernel there is a line. It contains the nonzero
point subspace just proved, hence consists of Kummer classes.
On the other factors and the complement the vector is zero. Its
image in \(H^1(\mathbb Q,T_pB_W)\) is therefore rationally Kummer.
It lies in the completed point image by saturation, since
the quotient embeds in the torsion-free \(T_pH^1(\mathbb Q,B_W)\).
This is where positivity of point rank alone suffices.

For clarity, the [full-exponent argument](HECKE_ORDINARY_VISIBILITY.md#cofactors-and-the-full-exponent)
now applies without further loss. Divide the specialized vector by
\(p^t\) at depth \(a-t\), then reduce to \(j+H\). The cocycle \(w\)
is Kummer off \(W\) by (5) and the division property of (1). Its
reduction \(w_j\) is strict at \(W\) by reciprocity with \(S_j\).
It gives \(z_i\in X\) of order \(p^j\). Otherwise the residual class
would be a point class strict at the point primes, hence zero, contrary
to primitivity and normalization.

For the exact sequence with outside terms \(D[p^H]\) and middle
term \(D[p^{2H}]\), the Kummer pairing induces a perfect pairing on
\(X\) by [Morgan–Smith, Theorem 1.3, Example 1.4 and Definition 3.2](https://arxiv.org/pdf/2103.08530v3).
Both kernels on \(S_H\) are the point subgroup since \(p^HX=0\).
The inclusion of \(w_j\) at depth \(H\) lifts globally by including
\(w\) at depth \(2H\), already Kummer off \(W\). The correction
cochain can be zero. At \(W\) each included \(t_l\), \(l\ne i\),
has zero local class, so all discrepancies pair trivially with it.
Thus \(z_i\) pairs only with column \(i\), with full order \(p^j\).
These characters generate \(X^\vee\), so the \(z_i\) generate \(X\).

Write \(B_i,\phi_i\) for the partners and torsion projections.
Multiplying the projected depth-\(a\) Kummer cocycle by \(p^{a-t-j}\)
gives the inclusion of \(w_j\). Hence the [graph quotient](HECKE_ORDINARY_VISIBILITY.md#cofactors-and-the-full-exponent)
of \(D\times\prod_i B_i\) by the image of
\[
 \prod_i B_i[p^a]\longrightarrow D\times\prod_i B_i,\qquad
 (u_i)_i\longmapsto\left(\sum_i\phi_i(u_i),(-u_i)_i\right)
\]
embeds \(D\) and kills every \(z_i\) at once. The graph meets \(D\)
trivially and transfers each class to a partner coboundary. The
distinct partner levels and the elliptic level all divide
\(Nd^2\prod_{q\in Q}q\), where \(Q=\mathcal P\cup\{q_i\}_i\).
The newform decomposition gives a surjection to the product up to
isogeny at this common level. Clearing denominators and composing
with the graph quotient gives the asserted surjection. ∎

## Ramification at the coefficient prime

**Theorem (Visibility for a ramified quadratic twist).**
Let \(E/\mathbb Q\) be semistable of conductor \(N\), and let \(d\)
be an odd fundamental discriminant prime to \(N\). Suppose
\[
  p\ge5,\qquad p\mid d,\qquad
  \operatorname{im}\bar\rho_{E,p}=\mathrm{GL}_2(\mathbb F_p).
\]
Put \(D=E^{(d)},\ r=\operatorname{rank}D(\mathbb Q)\),
\(X=\Sha(D/\mathbb Q)[p^\infty]\) and \(n=\dim_{\mathbb F_p}X[p]\).
Assume \(X\) finite and, when \(X\ne0\), the same
[finiteness input](#inputs-and-comparison) at \(p\) for the selected
twisted newform varieties. There is a single inclusion over \(\mathbb Q\)
\[
 D\hookrightarrow C,\qquad J_0\left(Nd^2\prod_{q\in Q}q\right)
 \twoheadrightarrow C
\]
killing \(X\) in \(H^1(\mathbb Q,C)\).
If \(X\ne0\), use \(r\) common primes and \(n\) further primes, one
per partner, with finite avoidance and an arbitrarily large common
lower bound on both \(v_p(q+1-a_q(E))\) and \(v_p(q+1+a_q(E))\).
If \(X=0\) use \(C=D,\ Q=\varnothing\).
Both ordinary and supersingular reduction of \(E\) are allowed.
In the latter case
[full image is automatic](#residual-image-and-the-signed-lattice).

The twist field may already lie in the division field. At the
chosen Frobenius both signs satisfy the raising congruence, so we
take \(U_q=\chi_d(q)\) **before** twisting. This gives split
Steinberg primes after twisting even when the character is forced
to be negative. The Selmer readings must then use the opposite
untwisted eigenspace.

The level of \(D\) contains \(p^2\). Theorem 4.1.1 of Tamiozzo
[above](#inputs-and-comparison) requires the coefficient prime to
divide neither the original level nor the quadratic discriminant.
[Shiga, Theorem 4.12(a,b)](https://arxiv.org/pdf/2602.19861v3#page=13)
allows bad reduction. For elliptic curves \(A,B\) with isomorphic
Galois modules \(A[p],B[p]\), Tamagawa numbers prime to \(p\),
\(A(\mathbb Q_p)[p]=0\) and
\(\operatorname{rank} B(\mathbb Q)\ge\operatorname{rank} A(\mathbb Q)+2\),
the rank version gives nonzero visible \(p\)-torsion on \(A\),
including for twists satisfying the conditions. Here the aim is
to kill the entire primary group of the given curve.

For the local step there is a direct precedent.
[Mazur–Rubin, proof of Theorem 6.1, Case 5](https://arxiv.org/pdf/1203.0620#page=13)
compare the \(p^k\)-Kummer images of quadratic twists for odd \(p\)
when the untwisted curves have good reduction and the torsion
isomorphism extends over the integers. They take the minus part
after base change. Here we need a single equation over \(R\) before
choosing any elliptic specialization. The untwisted representation
over the quadratic field can have invariants, even for full global
image. We take the minus part **before** the length argument.

### The local condition over the quadratic field

Write \(K=\mathbb Q_p,\ F=K(\sqrt d),\ \operatorname{Gal}(F/K)=
\langle\sigma\rangle\) and \(e^-=(1-\sigma)/2\). Use the signed
order \(R\) at the **untwisted** raised level \(N\prod_{q\in W}q\),
with \(W\) as in the [raising lemma](HECKE_ORDINARY_VISIBILITY.md#simultaneous-raising-on-tate-lattices)
and signs \(\varepsilon_q=\chi_d(q)\) at \(q\in W\).
Write \(T^0\) for its rank-two lattice and \(T=T^0\otimes\chi_d\).
As [in the partner construction](HECKE_ORDINARY_VISIBILITY.md#the-partner),
\(T\) is a direct summand of \(T_pB_W\) and specializes to \(D[p^a]\).
Thus \(T^0\) is a summand for \(B^0=B_W^{(d)}\).

The variety \(B^0\) has good reduction over \(K\). Indeed, at an
auxiliary prime \(\ell\ne p\) its rational Tate representation is
the sum for the original untwisted forms, including all their
conjugates. The good traces agree after untwisting, so this follows
by Chebotarev and equality of characters of semisimple representations
([Darmon–Diamond–Taylor, Theorems 1.50 and 3.1(a,c)](sources/darmon-diamond-taylor-fermat.pdf)).
These representations are unramified at \(p\) since the untwisted
level misses \(p\). Apply [Serre–Tate, Theorem 1](sources/serre-tate-good-reduction-1968.pdf#page=3).
In particular \(B_W\) has good reduction over \(F\).

For every finite length \(R\)-module \(L\) put \(T_L^0=T^0\otimes_R L\).
Use the finite flat model \(\mathcal T_L^0\) over \(\mathbb Z_p\).
Indeed, take the closure of \(T^0/p^sT^0\) in the good model's
\(p^s\)-torsion and take subquotients of finite sums as in the
[proof of (1)](#one-equation-over-the-order). Raynaud's §2.1,
Theorem 3.3.3 and Corollary 3.3.6 apply over \(\mathbb Z_p\) to
all these groups, without any simplicity requirement. Thus the
models and coefficient maps are unique and exact. Base change to
\(\mathcal O_F\) preserves the exact sequences and supplies the
action of \(\operatorname{Gal}(F/K)\) on cohomology. One could
also use uniqueness there since \(e(F)=2<p-1\).

Restriction and untwisting give
\[
 H^1(K,T_L)\simeq H^1(F,T_L^0)^-,\qquad
 F_d(L):=\operatorname{im}\left(
 H^1_{\rm fppf}(\mathcal O_F,\mathcal T_L^0)
 \longrightarrow H^1(F,T_L^0)\right)^-.                         \tag{6}
\]
View \(F_d(L)\) inside the left-hand group. Indeed restriction for
the twisted module gives invariants by inflation–restriction, since
positive cohomology of the order-two group on \(p\)-primary modules
vanishes by averaging. Untwisting changes the action of \(\sigma\)
by a minus sign. For \(L=R\) use the preimage \(F_d(R)\) of the
rational Bloch–Kato finite subspace over \(K\).

**Lemma (Anti-invariant finite-flat base change).**
There are \(x,y\in H^1(K,T)\) with
\[
        H^1(K,T_L)=Lx\oplus Ly,\qquad F_d(L)=Lx                 \tag{7}
\]
functorially for all finite length \(L\) and for \(R\). The second
coordinate has the scalar evaluation description of (1). At every
elliptic specialization of depth \(k\le a\) its kernel is precisely
the Kummer image of \(D(K)/p^kD(K)\). The equation survives division
of specialized cocycles with no loss beyond the division itself.

**Proof.**
At an elliptic specialization the untwisted model is
\(\mathcal E[p^k]\) by uniqueness over \(\mathbb Z_p\). Thus the
good-reduction Kummer comparison of Česnavičius, Proposition 2.5(d),
over \(\mathcal O_F\) identifies \(F_d(\mathbb Z/p^k)\) with
\[
                (E(F)/p^kE(F))^-=D(K)/p^kD(K).
\]
For the points, identify \(D(K)\) with the actual anti-invariants
in \(E(F)\). An anti-invariant residue class of \(P\) is represented
by \(b(P-\sigma P)\) for \(2b\equiv1\bmod p^k\). If an actual
anti-invariant \(P=p^k Q\), then \(2P=p^k(Q-\sigma Q)\), proving
injectivity modulo \(p^k\) as well. Kummer maps commute with
restriction and the chosen twist isomorphism.

We claim that \(U=D[p]\) has \(H^0(K,U)=0\). Indeed a point of
\(E(F)[p]^-\) reduces to its own negative since \(F/K\) is totally
ramified. It therefore reduces to zero. In a formal parameter
defined over \(\mathbb Z_p\) the series \([p](z)\) has linear
term \(pz\), and the coefficients of
degrees \(2,\ldots,p-1\) are divisible by \(p\) since modulo \(p\)
multiplication by \(p\) factors through Frobenius. Normalize \(v_F(p)=2\). For
\(0\ne z\in\mathfrak m_F\) the linear term has valuation
\(2+v_F(z)<p v_F(z)\), strictly smaller than every other term.
This excludes a nonzero such point. Hence \(F_d(\kappa)\) has
dimension one by the local rank of \(D(K)\).

Local duality over **\(K\)** gives \(H^2(K,U)=0\) by the Weil
pairing, and the Euler characteristic gives \(\dim H^1(K,U)=2\).
Consequently the full cohomology argument of (1) applies verbatim
to \(T_L\) by filtration. For a short exact coefficient sequence
\(0\to L'\to L\to L''\to0\) we also have exactness of
\[
               0\to F_d(L')\to F_d(L)\to F_d(L'').               \tag{8}
\]
Injectivity on the left follows downstairs from \(H^0(K,T_{L''})=0\).
For exactness in the middle, a flat class mapping to zero generically
in the last term maps to zero integrally by properness of the torsor.
Lift by flat cohomology over \(\mathcal O_F\) and apply \(e^-\) to
the lift. This proves \(\ell_R F_d(L)\le\ell_R L\) without requiring
\(H^0(F,E[p])=0\).

As in (1), \(F_d(R)\) is saturated of \(\mathbb Z_p\)-rank
\(d_R=\operatorname{rank}_{\mathbb Z_p} R\) by Bloch–Kato duality
over \(K\). The summand is de Rham and the quadratic twist preserves
its cyclotomic determinant on each factor. Its finite classes map
to completed Kummer classes for \(B_W(K)\) by rational comparison
and saturation. Restrict to \(F\) and identify with \(B^0(F)\).
Reduction modulo \(p^s\) is now flat by good reduction. Projection
to \(T^0/p^sT^0\) extends on the untwisted models by Raynaud over
\(\mathbb Z_p\), hence over \(\mathcal O_F\). The projected class
is anti-invariant by (6). Thus \(F_d(R)\) reduces into
\(F_d(R/p^s R)\) for every \(s\).

In particular \(F_d(R)/pF_d(R)\) injects into \(F_d(R/pR)\)
and has length \(d_R\), forcing equality. By (8) the kernel of
reduction from the latter to \(F_d(\kappa)\) has length at most
\(d_R-1\). Choose \(x\) in \(F_d(R)\) lifting a generator and \(y\)
lifting a complement. The full cohomology bases follow by exactness
and inverse limit as in (1). Functoriality gives \(Lx\subseteq F_d(L)\),
so the length bound gives equality, and reduction at every depth
gives it for \(R\). Select four scalar evaluations on
\(G_K\) for the twisted cocycles as in (1). The last row of the
inverse evaluation matrix computes the second coordinate. If
\(z=p^t w\) at depth \(a\) and this row vanishes on \(z\), it
vanishes on \(w\) at depth \(a-t\), since multiplication by \(p^t\)
embeds \(\mathbb Z/p^{a-t}\) in \(\mathbb Z/p^a\). ∎

**An ordinary example with invariants upstairs.**
Take \(E:y^2+y=x^3-x^2+25,\ p=5,\ d=65\).
Here \(c_4=16,\ \Delta=-101\cdot2711\), so \(E\) is semistable
and \(65\) is prime to its conductor. At three only \(x=2\) gives
an affine point and it gives just one. Thus \(a_3=2\) and
\(a_3^2-12\) is nonsquare modulo five. The residual image is
irreducible and contains a transvection by multiplicative inertia
at 101, where the discriminant valuation is one. Two conjugates
with distinct fixed lines generate \(\mathrm{SL}_2(\mathbb F_5)\)
by elementary matrices, and the determinant is onto.

Modulo five there are two points each at \(x=0,1\) and no other
affine points, so \(a_5=1\). Modulo 25 the point \((0,0)\) has
order five, since on \(y^2+y=x^3-x^2\) it doubles to \((1,-1)\)
and triples to \((1,0)\). Lift it by smoothness to \(P\in E(\mathbb Q_5)\).
Then \(5P\in E_2=5E_1\), where \(E_j\) is the kernel of reduction
modulo \(5^j\). Indeed the same formal series gives isomorphisms
\(E_j/E_{j+1}\to E_{j+1}/E_{j+2}\) under multiplication by five
for \(j\ge1\), and successive lifting converges. Subtracting a
point of \(E_1\) gives nonzero rational local five-torsion.
Thus \(E(F)[5]\ne0\) while \(E(F)[5]^-=0\). This checks the
distinction in (8) without assuming a value of \(X\).

### Passing to the modular quotient

**Proof of the ramified theorem.**
The zero case follows by modularity and the conductor calculation
below. Suppose \(X\ne0\). Use the columns, \(H,s_X,j,\mathcal P\)
and \(W=\mathcal P\cup\{q_i\}\) of the [simultaneous visibility
proof](#simultaneous-visibility). In (3) take
\[
  f=\sum_{\substack{v\mid Nd\\v\ne p}}
       \log_p|D(\mathbb Q_v)[p^\infty]|,\qquad
  u=\sum_{\ell\mid N} v_p\big(v_\ell(\Delta_{\min}(E))\big),\qquad
  a=s_X+2f+H,\quad A\ge a+u .
\]

**Frobenius and the two lines.**
Apply the [division-field lemma](HECKE_ORDINARY_VISIBILITY.md#restriction-to-division-fields)
with complex conjugation on the whole \(L_A=\mathbb Q(E[p^A],\sqrt d)\).
The square used in the lemma fixes \(\sqrt d\), so the central
element \((-I,1)\) exists even when the fields intersect.
At the resulting primes
\[
 q\equiv-1\pmod{p^A},\qquad a_q(E)\equiv0\pmod{p^A},\qquad
 \varepsilon_q=\chi_d(q)=\operatorname{sgn}(d).
\]
In particular for \(d=p^*=(-1)^{(p-1)/2}p\), quadratic reciprocity
gives \(\chi_d(q)=\left(\frac{q}{p}\right)=\left(\frac{-1}{p}\right)\).
By the Weil pairing this character factors through the determinant
on \(E[p]\). Thus \(L_A=\mathbb Q(E[p^A])\) in this case.

For \(k\le A\) write \(V_k^\pm\) for the two Frobenius lines of
\(E[p^k]\), identifying the underlying modules of \(D[p^k]\) and
\(E[p^k]\) by the twist isomorphism. The untwisted action \(F_q^0\)
is conjugate to complex conjugation, so the projectors
\((1\pm F_q^0)/2\) split off free lines at every depth. With
\(F_q=\varepsilon_q F_q^0\) on \(D[p^k]\) we get
\[
 \begin{aligned}
 H^1_{\rm unr}(\mathbb Q_q,D[p^k])
   &\simeq D[p^k]/(F_q-1)D[p^k]\simeq V_k^{\varepsilon_q},\\
 \ker(F_q-q)&=\operatorname{im}(F_q-1)=V_k^{-\varepsilon_q}.
 \end{aligned}
\]
Indeed \(F_q-1\) is zero on the first line and acts by \(-2\)
on the second. For example, at \(p=7,\ d=-7\) the readings use
\(V_k^-\) and the tame inertia row tests \(V_k^+\). Projecting the
arbitrary joint translations to the first line gives the prescribed
unit and zero readings at the individual column depths. Only the
restriction to \(L_A\) of the chosen Frobenius is prescribed to be
complex conjugation. Its lift in the cocycle extension need not
be an involution. In fact for an involution the cocycle identity
would force the reading to vanish since \(1+F_q\) kills its value.
From depth \(a\) to \(j\) the reading reduces
modulo \(p^j\), and inclusion from \(j\) to \(a\) multiplies it by
\(p^{a-j}\). This gives the same surjectivity at \(j\) and strict
bound at \(a\).

**Signed raising and parity.**
Apply [signed weak specialization](HECKE_ORDINARY_VISIBILITY.md#simultaneous-raising-on-tate-lattices)
to \(E\) with \(U_\ell=a_\ell(E)\) for \(\ell\mid N\) and
\(U_q=\varepsilon_q\) at every added prime. Both roots work
modulo \(p^A\). On the simultaneously new lattice the projector
\(\prod_{q\in W}\frac{1+\varepsilon_q U_q}{2}\) specializes to
one, so there is no sign loss. Twist the resulting lattice and
newforms by \(\chi_d\). The [conductor calculation](HECKE_RECIPROCAL_VISIBILITY.md#the-primitive-twisted-level)
gives exponent two also at \(p\), since the untwisted local
characters there are unramified and the twist has conductor
exponent one. The levels are \(Nd^2\) and
\(Nd^2\prod_{q\in W}q\).

At \(q\in W\) the unramified Steinberg character now has value
\(\varepsilon_q\chi_d(q)=1\). Thus the quotient character is
trivial and the subrepresentation is cyclotomic. Every rational
local coboundary satisfies (4), and the specialized equation
forces an unramified localization to vanish by the second line
above. Keeping \(U_q=1\) when \(\chi_d(q)=-1\) would give a
nontrivial quotient character, so even coboundaries could violate
(4). The chosen signs give local root number
\(-\varepsilon_q\chi_d(q)=-1\). The original signs agree at
\(\ell\mid N\) after the common twist. Each \(v\mid d\) contributes
the same \(\chi_{d,v}(-1)\) on both sides, and the infinite factors
agree. Hence for each twisted partner newform \(g\)
\[
 w(g)=w(D)\prod_{q\in W}(-\varepsilon_q\chi_d(q))
     =(-1)^r(-1)^{r+1}=-1.
\]
[Nekovář's Theorem 1.4(a) as applied above](#parity-and-the-matrix)
allows the odd coefficient prime to divide the twisted level.
With the same finiteness input it gives the equality for \(w(D)\)
and a nonzero point subspace on every selected partner factor.

**Precision.**
At \(p\) use (7) in (4). It gives the rational finite condition and
the Kummer condition at every specialized depth, including after
cofactor division. Thus \(p\) is excluded from the local order sum
\(f\). The terms at \(v\mid d,\ v\ne p\) vanish since some inertia
element acts by \(-1\) on twisted torsion. There is no real loss.

With these choices the strict Selmer bound is still \(p^{s_X-j}\)
and the augmented kernel length is at most \(b=s_X-j+f\) by (5).
Thus the cofactor divides at cost \(t\le b\), leaving
\(a-t\ge j+H+f\). The [pairing and graph argument](#precision-and-one-common-quotient)
uses only these bounds, the independent readings, the point lines
on the generic factors and the local Kummer conditions. It gives
generators of all of \(X\) killed in one quotient at the stated
level. ∎

## One quotient for several primes

**Corollary (One quotient for good and twist-ramified primes).**
Keep the semistable curve \(E\) and the coprime odd fundamental twist
\(D=E^{(d)}\). Let \(S\) be a finite set of primes \(p\nmid N\)
with full image on \(E[p]\). Require \(p\ge5\) whenever
\(p\in S\) divides \(d\).
Equivalently the full-image condition can be imposed on \(D[p]\).
Assume the respective finiteness inputs.
Put \(X_p=\Sha(D/\mathbb Q)[p^\infty]\) and
\(n_p=\dim_{\mathbb F_p}X_p[p]\). A single inclusion of \(D\)
into a quotient of \(J_0(Nd^2\prod_{p\in S}\prod_{q\in Q_p}q)\)
kills \(\bigoplus_{p\in S}X_p\). The \(Q_p\) can be taken pairwise
disjoint, empty for \(X_p=0\) and of size \(r+n_p\) otherwise,
with the same finite avoidance and prescribed minimum depths.

**Proof.**
At two the residual twist is trivial. For odd \(p\), if either
residual image is full, lift a matrix squaring to \(-I\) in that
image. Its square acts by \(-I\) on both curves since the twist
is quadratic. Thus both images contain \(-I\) and coincide, as
corresponding matrices differ by at most this scalar.

Use the [ordinary theorem](HECKE_ORDINARY_VISIBILITY.md) or the
supersingular theorem for \(p\nmid d\), and the ramified theorem
for \(p\mid d\), avoiding \(S\) and all previously chosen primes.
Take the sum of all the torsion projections in one graph with a
single copy of \(D\). Each partner has a different level, so the
same newform decomposition and graph argument applies.
For \(S=\varnothing\) use \(D\) itself. ∎

For a fixed eligible \(D\) with finite Sha one may take the whole
support if it satisfies these hypotheses. This proves the indicated
cases of modular visibility in a quotient. The argument does not
cover arbitrary residual images or general modular abelian varieties.
It gives no inclusion into the primitive Jacobian.

A reducible \(E[p]\) loses both simplicity in the joint restriction
argument and the four matrices spanning the residual matrix algebra
in the raising step. At \(p\mid N\) the original inertia calculation
away from the coefficient prime no longer applies at \(p\), and
untwisting does not restore good reduction. At \(p=3\) with \(3\mid d\)
the formal valuation inequality used for (7) can be an equality.
