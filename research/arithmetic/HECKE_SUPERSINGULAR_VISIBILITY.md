# Simultaneous modular visibility at a good supersingular prime

**Theorem (One quotient at an odd supersingular prime).**
Let \(E/\mathbb Q\) be semistable of conductor \(N\), let \(p\) be an
odd prime of good supersingular reduction, and let \(d\) be an odd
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
ramification hypothesis is needed. This includes \(p=3\).

The key point is an integral equation for the finite local condition.
Over the signed Hecke order the two local cohomology coordinates can
be chosen so that the second vanishes exactly on the finite-flat
classes, even after any finite coefficient quotient. This gives
zero precision loss at \(p\). The argument uses good reduction of
the partner and residual local vanishing. Its characteristic-zero
constituents need no prescribed slope.

## Inputs and comparison

As in the [ordinary theorem](HECKE_ORDINARY_VISIBILITY.md#inputs-and-comparison),
we use [OpenAI, December 25, Theorem 1.1](sources/openai-sha-finiteness-2026-12-25.pdf).
It suffices that \(X\) be finite and that the rational finite Selmer
classes on the selected partner components come from points. Finiteness
of the partner varieties' \(p\)-primary Sha implies the latter by
Kummer theory. The proof may be read as an implication from these
assumptions. The local argument is independent of them. This is an
internal proof without independent validation of the finiteness
preprint, external review or a priority claim.

[Jetchev–Stein, Conjecture 7.1.1](https://wstein.org/papers/vishigher/jetchev-stein-vishigher.pdf#page=19)
asks for an inclusion killing a given class. Here \(h=0\), with a
modular quotient as ambient variety. [Tamiozzo, Corollary 4.1.2 and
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

By [Serre, Proposition 17](sources/serre-1972-galois-torsion.pdf#page=25)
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

Consequently the odd-prime [division-field lemma](HECKE_ORDINARY_VISIBILITY.md#restriction-to-division-fields)
and [signed weak specialization](HECKE_ORDINARY_VISIBILITY.md#simultaneous-raising-on-tate-lattices)
apply. The first uses the central scalar, disjoint twist and complex
conjugation. The second uses the away trace algebra, both old roots
and the two saturated lattice images. Neither step uses a unit
eigenvalue of \(T_p\).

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
We first establish the finite-flat functoriality needed for (1).
By [Raynaud, §2.1, Theorem 3.3.3 and Corollary 3.3.6](sources/raynaud-group-schemes-1974.pdf)
finite flat commutative \(p\)-power models here are unique, generic
maps extend uniquely and kernels and cokernels are flat, since
\(1<p-1\). Subgroups are obtained by schematic closure and quotients
by the flat quotient. This gives exact models for short exact
sequences of generic modules admitting models. In particular
\(T/p^sT\) has a model as a direct summand of \(B_W[p^s]\).
Every \(T_L\) is a quotient of a finite sum of these for \(s\)
large enough. The \(R\)-actions and the maps between models follow
by uniqueness. All schemes here are over \(\mathcal O\), with the
order acting on coefficients.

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
\(T_p H^1(K,B_W)\). Reduce this integral Kummer class and project
by the summand projector, which extends to the flat models.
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
The generic transition maps extend uniquely by Raynaud, so the
models at successive depths are compatible. In particular reduction
of the middle term by the image of \(p^k\) at depth \(k+1\)
gives the model at depth \(k\) by flatness of the quotient and
uniqueness.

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

Set
\[
 f=\sum_{v\mid Nd}\log_p|D(\mathbb Q_v)[p^\infty]|,\qquad
 u=\sum_{\ell\mid N} v_p\big(v_\ell(\Delta_{\min}(E))\big),\qquad
 a=s_X+2f+H,\qquad A\ge a+u .                                    \tag{3}
\]
Increase \(A\) for the desired lower bound. Choose the [independent
readings](HECKE_ORDINARY_VISIBILITY.md#restriction-to-division-fields)
at division depth \(A\), one prime per column with unit reading there
and zero on every other column at its own precision (points at \(a\)).
In particular \(q\equiv-1,\ a_q(E)\equiv q+1\bmod p^A\) and
\(\chi_d(q)=1\). Take the point primes \(\mathcal P\) and, for
each \(i\), use \(W=\mathcal P\cup\{q_i\}\), where \(q_i\) reads
\(t_i\). Put \(j=h_i\). At primes in \(W\), Frobenius has distinct residual
eigenvalues \(1,-1\) and its characteristic polynomial factors as
\((X-1)(X-q)\) through depth \(a\). Hence the unramified
coinvariants are free lines. At depth \(j\) localization of \(S_j\)
onto their product is surjective. At depth \(a\) the strict subgroup of \(S_a\), zero
at \(W\), has order at most \(p^{s_X-j}\). Indeed \(|S_a|=p^{ar+s_X}\), the points
give all \(p^{ar}\) readings at \(\mathcal P\) and zero at \(q_i\),
and inclusion of \(t_i\) multiplies its unit reading by \(p^{a-j}\)
at \(q_i\), giving another factor \(p^j\).

### Parity and the matrix

Use the signed order and partner above for this \(W\), specializing
to depth \(a\) by (3). Apply [Nekovář, Theorem 1.4(a), p. 1107](https://msp.org/ant/2013/7-5/ant-v7-n5-p.pdf#page=91)
to the newform of \(D\) and to **each twisted partner newform**
at each selected completion. The base \(\mathbb Q\) has odd degree,
the forms are cuspidal of weight two with trivial character, and
\(p\ne2\). The representation \(V_{\mathfrak p}(g)(1)\) in his
geometric Frobenius convention is the covariant Tate constituent
(the dual of \(V_{\mathfrak p}(g)\) by its determinant).
The finite Selmer dimension over that completion has analytic parity,
including for nonordinary forms. For \(D\) the sign is \((-1)^r\)
by finiteness of \(X\). The original Steinberg signs agree, twisting
at \(d\) contributes the same factors, and each added split Steinberg
prime contributes \(-1\) by \(U_q=1,\ \chi_d(q)=1\). Thus by the
[twist sign formula](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/P11.tex)
the partner sign is \((-1)^{r+r+1}=-1\). Each selected factor has
positive finite Selmer dimension.

Use the [normalized global cocycle matrix](HECKE_ORDINARY_VISIBILITY.md#local-losses-and-the-extra-equation)
for ramification in \(\Sigma=\{p,\infty\}\cup\{v:v\mid Nd\}\cup W\),
normalizing at an element acting residually by \(-1\). Replace the
ordinary part of (5) there by our single row. The local equations are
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
parity and reducedness of \(R[1/p]\).

### Precision and one common quotient

For the elliptic solutions at every \(k\le a\) the only possible
losses off \(W\) are at \(v\mid Nd\). The local image modulo Kummer
there has size bounded by \(|D(\mathbb Q_v)[p^\infty]|\) by local
duality, so the combined size is at most \(p^f\) and dropping \(f\)
digits kills these images. At \(p\) use (1), at infinity use oddness
of \(p\), and elsewhere unramified classes are Kummer.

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
recovers the minor up to sign. Its image in \(H^1(\mathbb Q,T_pB_W)\)
is a completed rational Kummer class by the partner input and
saturation of the global Kummer image.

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

For a fixed \(D\) this also permits mixing these primes with those
of the ordinary theorem in any finite list. Use disjoint raising
sets by finite avoidance and form one graph with a single copy of
\(D\). The argument gives a modular quotient and makes no claim of
an inclusion into the primitive Jacobian.
