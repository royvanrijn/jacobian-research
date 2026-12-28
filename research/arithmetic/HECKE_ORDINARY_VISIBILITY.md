# Simultaneous modular visibility at a good ordinary prime

**Theorem (One quotient for the primary group).**
Let \(E/\mathbb Q\) be semistable of conductor \(N\), let \(p\nmid N\)
be a prime of good ordinary reduction, and suppose
\(G_{\mathbb Q}\) acts on \(E[p]\) through the full \(\mathrm{GL}_2(\mathbb F_p)\). This includes \(p=2,3\).
Let \(d\) be an odd fundamental discriminant prime to \(Np\), allowing
\(1\). Write
\[
 D=E^{(d)},\quad r=\operatorname{rank}D(\mathbb Q),\quad
 X=\Sha(D/\mathbb Q)[p^\infty],\quad n=\dim_{\mathbb F_p}X[p].
\]
With the finiteness input below there is a single inclusion over
\(\mathbb Q\)
\[
 D\hookrightarrow C,\qquad J_0\left(Nd^2\prod_{q\in Q}q\right)
 \twoheadrightarrow C
\]
killing \(X\) in \(H^1(\mathbb Q,C)\). For \(X\ne0\) one can use
\(r+n\) distinct good primes, avoiding any prescribed finite set.
Each of the \(n\) partners uses the same \(r\) primes and one further
prime. We may prescribe an arbitrarily large common lower bound for
\(v_p(q+1-a_q(E))\). For \(X=0\) use the identity with \(Q\) empty.

In particular at two there is no restriction on the base Selmer group,
the sign of the discriminant, the residual action at two or the parity of
the individual multiplicative valuations, beyond the stated hypotheses.
At odd \(p\) no residual ramification at the primes of \(N\) is imposed.

The [supersingular theorem](HECKE_SUPERSINGULAR_VISIBILITY.md)
gives the same bound at every good supersingular prime, including
two, with automatic full image. Both the division-field and signed
specialization lemmas below assume only good reduction at \(p\) and
full residual image, with the same semistability hypothesis. At odd
\(p\) the division-field lemma also allows \(p\mid d\), and the
raising lemma gives either sign at each added prime before twisting.
The ordinary local condition and ordinary parity enter after raising.

## Inputs and comparison

As in the [431 argument](HECKE_ARBITRARY_RANK_VISIBILITY.md#inputs-and-scope)
we use [OpenAI, Theorem 1.1, December 25](sources/openai-sha-finiteness-2026-12-25.pdf)
for finiteness. Precisely we need \(X\) finite and the rational finite
Selmer spaces of the selected partner components to come from points.
Finiteness of the partners' \(p\)-primary Sha suffices for the latter.
The argument can equally be read as an implication from these hypotheses.
The finiteness preprint has not been independently validated here.
This is an internal proof with no claim of priority or external review.

[Jetchev–Stein, Conjecture 7.1.1](https://wstein.org/papers/vishigher/jetchev-stein-vishigher.pdf#page=19)
asks for visibility of an individual class. We take \(h=0\), with a
quotient of a modular Jacobian as target. Their Proposition 7.2.1 gives
orders two and three for elliptic curves.
[Tamiozzo, Theorem 1.3.1](https://arxiv.org/pdf/2402.07317#page=2)
gives classes killed by \(p>3\) for good ordinary, non-CM, squarefree
level, surjective residual image and residual ramification at each
level prime congruent to \(\pm1\bmod p\). In fact [Theorem 4.1.1
and the proof of Corollary 4.1.2](https://arxiv.org/pdf/2402.07317#page=13)
already give one inclusion for all of \(\Sha(E/\mathbb Q)[p]\).
The same rational target works after restriction to an auxiliary
imaginary quadratic field, so restriction–corestriction suffices. More generally
individual visibility implies simultaneous visibility for a finite list if one allows arbitrary
levels. Take a product, divide by the kernel of addition on the embedded
copies of the curve and use enough old copies at a common multiple.
The issues here are higher orders, the hypotheses and the specified level.

Two changes to the proof at 431 matter. We vary the ray-field action while
fixing division data. Then we impose newness on the **Tate lattice** at
all added primes before passing to the signed Hecke order. This second
step is needed already at 433. The quadratic subfield
\(\mathbb Q(\sqrt{-433})\) ramifies at two, outside
[Theorem C](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/old-and-new.tex).

## Restriction to division fields

Write \(U=D[p]\), \(S_k=\operatorname{Sel}_{p^k}(D/\mathbb Q)\),
\(S=S_1\) and \(L_A=\mathbb Q(E[p^A],\sqrt d)\).
These fields contain the corresponding torsion of \(D\).
Reduction from precision \(k\) to \(j\le k\) uses \([p^{k-j}]\)
on coefficients. Inclusion in the other direction preserves the
Weil–Châtelet class.

**Lemma (Division fields and independent readings).**
For this lemma take \(d\) odd fundamental and coprime to \(N\),
allowing \(p\mid d\). Restriction
\(S\to\operatorname{Hom}(G_{L_A},U)\) is injective for every \(A\ge1\).
For \(t_i\in S_{h_i}\), \(h_i\le A\), with independent
reductions in \(S\), their cocycles on \(G_{L_A}\) have joint image
\[
                         P=\bigoplus_i D[p^{h_i}].
\]
One can prescribe arbitrary unramified readings at their respective
precisions, up to simultaneous transport by conjugation, on a positive
density of primes satisfying
\[
 a_q(E)\equiv q+1\bmod p^A,\qquad
 \begin{cases}
   \bar F_q\text{ a transvection},&p=2,\\
   q\equiv-1\bmod p^A,\ \bar F_q\sim\operatorname{diag}(1,-1),&p>2 .
 \end{cases}                                                     \tag{1}
\]
Here \(F_q\) denotes arithmetic Frobenius and primes divide none of \(Npd\).
For \(p\nmid d\) we also require \(\chi_d(q)=1\). For \(p\mid d\)
take the action of complex conjugation on \(L_A\) up to conjugacy,
so \(\chi_d(q)=\operatorname{sgn}(d)\).

**Proof.**
[Mazur–Rubin, Lemma 3.5](https://arxiv.org/pdf/0904.3709#page=9)
allows residual prescriptions with abelian auxiliary conditions in
the \(S_3\) case. [Jones–Rouse, Theorem 5.2](https://www.math.colostate.edu/~achter/math/jonesrouse09.pdf#page=16)
tests a single point with full adic image, including a separate
four-division condition at two. We need Selmer classes and the whole
list of precisions. We prove independence directly.

For odd \(p\), lift \(\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)\)
on \(E[p]\) to \(h\in G_{\mathbb Q}\) by full image. Then \(h^2\)
acts by \(-I\) modulo \(p\) and fixes \(\sqrt d\). Since the
principal congruence kernel modulo \(p^A\) is a \(p\)-group,
\(h^{2p^s}\) acts by \(-I\) on \(E[p^A]\) for large \(s\).
Its image \(z\) in \(\operatorname{Gal}(L_A/\mathbb Q)\) is
central and acts by \(-1\) on \(U\), regardless of the intersection
of the fields. For a cocycle \(b\) on this group, comparing \(b(zg)\)
and \(b(gz)\) gives \(-2b(g)=(g-1)b(z)\). This proves injectivity
by inflation–restriction.

Suppose \(p=2\). We need an odd \(\ell\mid N\) with
\(m_\ell=v_\ell(\Delta_{\min}(E))\) odd. Let \(F=\mathbb Q(E[2])\)
and \(F_0=F^{A_3}\), the nontrivial quadratic resolvent. At an odd
prime inertia acts trivially at good reduction and at multiplicative
reduction acts by a transvection exactly when \(m_\ell\) is odd,
by [Tate uniformization](sources/tate-nonarchimedean-uniformization.pdf).
In particular these are exactly the odd primes ramified in \(F_0\).

* In the supersingular case [Serre, Proposition 12(c,d)](sources/serre-1972-galois-torsion.pdf#page=18)
  gives inertia \(C_3=A_3\) and decomposition group \(S_3\) at two.
  Thus \(F_0\) is unramified at two. Its discriminant must have a
  prime divisor, necessarily odd.
* In the ordinary case, if all \(m_\ell\) were even, the minimal
  discriminant would be a negative square since \(F_0\) is obtained
  by adjoining its square root. Thus \(F_0=\mathbb Q(i)\). Inertia
  at two is upper unipotent on \(E[2]\), hence of order at most two.
  It meets \(A_3\) trivially. The cyclic cubic extension \(F/F_0\)
  would be unramified at every finite prime, impossible by class
  number one.

At this \(\ell\) a tame generator has image \(T=1+m_\ell e_{12}\)
in a suitable basis of \(T_2 E\). Indeed the Tate parameter has valuation
\(m_\ell\), its unit part admits compatible two-power roots over the
maximal unramified extension, and the splitting character is unramified.
The same inertia acts on \(D\). The local Kummer group is unramified.
In fact local points modulo \(2^k\) are represented by two-primary
torsion, and the inertia invariants on divisible torsion are the
divisible first line. Taking division points there proves containment.
The unramified group has the same order, by Frobenius coinvariants
on inertia invariants and the local Kummer sequence.

First omit \(\sqrt d\). If a class restricts to zero over the division
field, it inflates from the image \(G_A\) on \(E[2^A]\), since
\(U=E[2]\). On \(K=\ker(G_A\to S_3)\) its cocycle is an equivariant
homomorphism. It vanishes on \(T^2\), since the restriction to inertia
is a coboundary and \(T^2\) acts trivially on \(U\). It therefore kills
all conjugates of all \(T^{2^s}\), \(1\le s<A\). These generate
\(K\cap\mathrm{SL}_2(\mathbb Z/2^A)\). Indeed in layer \(s\) the
map \(1+2^s B\mapsto B\bmod2\) on determinant-one elements lands in
the trace-zero space. The three conjugates
\[
                e_{12},\quad e_{21},\quad
                \begin{pmatrix}1&1\\1&1\end{pmatrix}
\]
span that space. Successively cancel each layer, starting at \(s=1\).
The remaining determinant quotient has trivial conjugation action,
so its map to \(U\) vanishes. Finally \(H^1(S_3,U)=0\) by the
normal subgroup of order three with zero invariants. Adjoining
\(\sqrt d\) cannot kill a nonzero restriction, whose image is all
of the simple module \(U\) of order four.

On \(G_{L_A}\) the tuple is a homomorphism, equivariant by the
cocycle identity with conjugation on the argument.
The joint image modulo \(pP\) is now the full direct sum. Otherwise
a nonzero \(\mathbb F_p\)-linear combination of the residual classes
would vanish on \(G_{L_A}\), by simplicity and
\(\operatorname{End}_{G_{\mathbb Q}}U=\mathbb F_p\). Twisting by a
character does not change these facts. The image equals \(P\) since
the finite quotient by it is equal to its own \(p\)-multiple. In
particular, writing \(B=\max h_i\), the field cut out by these
cocycles over \(L_B\) intersects \(L_A\) in exactly \(L_B\), even
for arbitrarily large \(A\).

Use \(T\) above at two and complex conjugation on the division field
at odd \(p\). In the latter case the involution has determinant
\(-1\) by the Weil pairing, hence trace zero at every depth.
If \(p\nmid d\), prescribe the identity on the twist
field. Indeed for \(d\ne1\) any prime of \(d\) ramifies there but
is unramified in the division field by good reduction. If \(p\mid d\),
use complex conjugation itself on the compositum. The action on
\(D[p^k]\) for \(k\le A\) then still has eigenvalues \(1,-1\),
since twisting just multiplies both by the same sign.
For any lift \(g\) of the chosen action, left multiplication by
\(G_{L_A}\) adds an arbitrary tuple to its cocycle values. Apply
[Chebotarev](sources/lenstra-chebotarev-density-notes.pdf#page=3)
to the finite quotient recording both action and cocycles. On
unramified classes conjugation transports the readings modulo
\(F_q-1\). For \(k\le A\) these coinvariants are free of rank one
over \(\mathbb Z/p^k\), since \(F_q-1\) has a unit entry and zero
determinant there. This gives (1) and the prescriptions. ∎

## What the ray field loses at 433

Let \(p=2\), \(F=\mathbb Q(E[2])\), \(K\) a cubic subfield, and
\(\mathcal R\) the compositum with \(F\) of the normal closure of the
maximal elementary abelian two-extension of \(K\) of ray modulus
\[
            8\prod_{\mathfrak l\mid N}\mathfrak l
                      \prod_{v\ {\rm real}}v .
\]
This specifies the analogue of the [full cubic ray field used at
431](HECKE_RANK_ZERO_VISIBILITY.md#choosing-a-prime-for-a-fixed-twist).
A character from a unit square root over \(K\) is included. We do
not impose the 431-specific eligibility tests on a different cubic.

**Proposition (Exact auxiliary intersection).**
For the two-primary family of the theorem the restriction kernel on
\(S\) over \(L_A\mathcal R\) is exactly
\[
        S^0=\{s\in S:s\text{ is unramified at every }v\mid d\}.
                                                               \tag{2}
\]
For a list in the lemma let \(Y\) be its joint extension over \(L_A\)
and \(V\subset S\) the span of its residual reductions. Then
\(Y\cap L_A\mathcal R\) is the extension cut out over \(L_A\) by
\(V\cap S^0\), of degree \(4^{\dim(V\cap S^0)}\).

**Proof.**
The set on the right of (2) consists of classes unramified outside
\(2N\infty\), since elsewhere away from \(d\) the local conditions
are good. To see they vanish on \(G_{F\mathcal R}\), fix a nonzero
functional on \(E[2]\) stabilized by \(G_K\). Evaluating a cocycle
against it on \(G_K\) gives a quadratic character unramified outside
the indicated places. By ray reciprocity it factors through the
displayed ray quotient. At odd places the conductor exponent is at
most one and at two \(1+8\mathcal O_{K_v}\) consists of squares by
Hensel's lemma. The conjugate functionals span the dual, proving the
assertion. Conversely, if the class vanishes over \(L_A\mathcal R\)
then it vanishes over \(\mathbb Q(E[2^A])\mathcal R\), by the same
simple-image argument as before. This last field is unramified at
every \(v\mid d\), proving (2).

The extension \(L_A\mathcal R/L_A\) has exponent at most two
since each conjugate ray extension becomes elementary over \(F\).
Hence the intersection is inside the field cut out by \(P/2P\).
The image of \(G_{L_A\mathcal R}\) in that module is a submodule
of a direct sum of simple copies of \(U\). It is the common kernel
of its annihilating binary rows, which are exactly \(V\cap S^0\)
in the chosen basis by (2). This proves the degree and equality
of fields. In particular with all residual columns in \(S^0\)
the remaining image on the full tuple is exactly \(2P\). ∎

Take \(E=[1,0,0,0,1]\) from the [ordinary examples](HECKE_RADO_FAMILY.md).
Here \(\Delta=-433,\ c_4=1,\ a_2=-1,\ a_{433}=1\), and the
two-division cubic \(4x^3+x^2+4\) is irreducible with nonsquare
discriminant. Put \(P_1=(0,1), P_2=(-1,1)\). The
[exact replay](hecke-slice-profiles/replay/visibility_433.gp)
gives the following first three entries of
[PARI ellrank](sources/pari-ellrank-rank-bounds.html).

| \(d\) | Lower rank | Upper rank | \(\dim X[2]/2X[4]\) |
|---:|---:|---:|---:|
| 1 | 2 | 2 | 0 |
| −7 | 0 | 0 | 2 |

The upper rank plus the last entry gives the two-Selmer dimension
here, since there is no rational two-torsion. In both cases it is two.
Thus the base has \(X=0\), and the twist has \(X=(\mathbb Z/2)^2\),
since even an element of order four would give \(2X[4]\ne0\).
These identifications use no finiteness preprint. The two residual
Selmer spaces actually coincide. At two the twist is locally trivial.
At 433 the conditions are both unramified by the primitive inertia
argument. At seven the common \(H^1\) vanishes by local duality and
the Euler characteristic since \(\#E(\mathbb F_7)=11\). At infinity
conjugation interchanges a basis on \(U\), hence \(H^1=0\). All
other conditions agree by good reduction.

For both curves \(S^0=S\). For any pair of independent columns
the residual joint field thus has degree 16 over \(L_A\) and lies
entirely in \(L_A\mathcal R\). For instance, for the two point
columns the extension obtained by adjoining halves over \(F\)
has degree 16, lies in \(\mathcal R\), and intersects the entire
division tower in \(F\). Fixing the ray action fixes both residual
readings. Keeping the same division action, lift it to the four
different pairs of readings \(00,01,10,11\) by the lemma. These
are different compatible auxiliary conjugacy classes, since the
coinvariant line over \(\mathbb F_2\) has no nontrivial automorphism.
Each occurs with positive density at any specified minimum depth.
No switch of residual conjugacy type is needed.

| \(q\) | \(a_q(E)\) | \(v_2(q+1-a_q)\) | Row on \(P_1,P_2\) |
|---:|---:|---:|---:|
| 26218571 | 4172 | 20 | \(10\) |
| 13112443 | 5244 | 19 | \(01\) |

Indeed both primes split in the twist and are transpositions in \(F\).
The two-primary group over the residue field is cyclic. For depth
\(k\) in the table the replay multiplies the two points by
\(25\cdot2^{k-1}\), obtaining zero and nonzero two-torsion in the
indicated positions (bit one means nonzero). Thus \(2^k\) divides
the group order. The Hasse interval contains just one multiple,
\(25\cdot2^k\). This verifies both traces and proves independence
of the point classes. The same rows read the two Sha directions of
the twist. We check the required depth [below](#the-level-for-the-twist-by-minus-seven).

Run from the root with PARI/GP 2.15.4, seed one, rank effort zero.

    gp -fq research/arithmetic/hecke-slice-profiles/replay/visibility_433.gp

The repeated-row control has rank one. The replay checks the two
descents and the local data, including the next test. It does not
construct the raised varieties or their points.

### Two rows at odd precision

The same curve is ordinary at five since \(a_5=-4\). Its residual
image is full. At three, \(a_3=-2\) gives characteristic polynomial
discriminant \(-8\), nonsquare modulo five, so the representation is
irreducible. At 433 inertia gives a transvection by \(m_{433}=1\).
Two conjugates with distinct fixed lines generate
\(\mathrm{SL}_2(\mathbb F_5)\), by taking powers in a basis on those
lines. The cyclotomic determinant is onto.

For \(p^A=25\) the following primes satisfy (1) with \(d=1\).
The last two columns give orders after multiplying the reductions of
the points by \(\#E(\mathbb F_q)/25\).

| \(q\) | \(a_q\) | \(\#E(\mathbb F_q)\) | \(P_1\) | \(P_2\) |
|---:|---:|---:|---:|---:|
| 191449 | 50 | 191400 | 25 | 1 |
| 33749 | 175 | 33575 | 1 | 25 |

The five-part is cyclic of order 25 since the residual eigenvalues
are distinct and the orders have five-valuation two. Thus each prime
gives a unit on one column and zero at *both* digits on the other.
This tests odd prime-power selection on point classes only.

## Simultaneous raising on Tate lattices

**Lemma (Signed weak specialization).**
Work with \(E\) before twisting. Let \(W\) be a finite set of primes
as in (1) for \(d=1\). Choose \(\varepsilon_q\in\{1,-1\}\)
independently for \(q\in W\) at odd \(p\), and take
\(\varepsilon_q=1\) at two. Set
\[
  \lambda=v_p(2),\qquad
  u=\sum_{\ell\mid N} v_p(m_\ell)+\lambda(\omega(N)+|W|),
  \qquad m_\ell=v_\ell(\Delta_{\min}(E)).
\]
If \(A>u\), the actual integral Hecke image on forms new at every
prime of \(N\prod_{q\in W}q\), with \(U_\ell=a_\ell(E)\) for
\(\ell\mid N\) and \(U_q=\varepsilon_q\) for \(q\in W\), admits the elliptic
specialization modulo \(p^{A-u}\) on good operators, including \(T_p\).
One uses the local factor selected by that map.

**Proof.**
[Tsaknias–Wiese, Theorem 5 and Corollary 6](https://arxiv.org/pdf/1612.05017#page=8)
give a one-prime weak raise with the stated multiplicity hypothesis
in characteristic two. Their [Lemmas 10 and 12](https://arxiv.org/pdf/1612.05017#page=11)
give the sign explicitly. When \(T_q x=\varepsilon_q(q+1)x\) the
degeneracy vector \((x,-\varepsilon_q x)\) has \(U_q\)-eigenvalue
\(\varepsilon_q\) after pullback. At odd \(p\) both congruences
hold here since \(q+1\equiv a_q(E)\equiv0\bmod p^A\).
Iteration alone would not ensure that earlier newness persists.
We adapt the [two maps on the lattice](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P12.tex),
proving the ranks directly for the coefficient prime \(p\).

### The integral matrix action

Work at all sublevels obtained by omitting subsets of \(W\).
Take the summand \(V\) of the covariant \(p\)-adic Tate module of
the corresponding \(J_0\) selected by the residual elliptic system
on \(T_s\) for primes \(s\nmid Np\prod_{q\in W}q\). Use Ribet's
Picard convention for the Hecke correspondences. Keep the **same**
away operators at every level. In particular retain both possible
roots at an added prime for odd \(p\). Denote the local order generated
by the away operators on this summand by \(B\), and the full Hecke
image there by \(\mathbb T\). Neither freeness of \(V\) over
\(\mathbb T\) nor a Gorenstein hypothesis is used.

Here and below we use the [newform decomposition and local
representations](sources/darmon-diamond-taylor-fermat.pdf),
Darmon–Diamond–Taylor, Theorem 1.22, §§1.7 and 3.1, Theorem 3.1(a)–(e).
Over a splitting field \(V[1/p]\) is a sum of two-dimensional
representations with all translate multiplicities. Away operators
act by their traces. Thus \(B\) embeds in a product of valuation
rings, and all Galois traces lie in \(B\) by density and closedness.
There is an integral matrix action of \(M_2(B)\) on \(V\) giving
the Galois action through a representation \(\rho\) over \(B\).
For clarity, take four Galois elements spanning the elliptic residual
matrix algebra. Their trace Gram determinant is a unit. The same
Gram matrix on stable lattices in every factor proves that these
matrices span residually there too. Their multiplication is determined
by triple traces, so reduction identifies each residual model with
the elliptic one by matrix units. Apply
[four-matrix trace descent](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/fricke.tex)
or take the free rank-four span of the tuples, lift the first diagonal
idempotent and act on its rank-two left ideal. The multiplication
identities hold on the whole rational Tate module and hence integrally.
The matrix units identify \(V\) with \(M\oplus M\) for a
\(\mathbb T\)-module \(M\), since all Hecke operators commute with
Galois. Trace coordinates give continuity. Under any elliptic weak
specialization the same Gram argument identifies the specialized
representation with the elliptic torsion by conjugacy.

### Two saturated images

Fix \(q\in W\) present in the level, writing \(V_0\) for the lattice
one level down. Let \(U=U_q,\ \delta=U^2-1\).
For the two degeneracy pullbacks \(\alpha\) and their dual \(\beta\),
[Ribet, §2, (3) and Propositions 1–2](sources/ribet-raising-levels.pdf)
give, with \(T=T_q^{(0)}\) downstairs,
\[
 U\alpha=\alpha L,\quad
 L=\begin{pmatrix}T&q\\-1&0\end{pmatrix},\qquad
 \beta\alpha=G=\begin{pmatrix}q+1&T\\T&q+1\end{pmatrix}.
\]
The antidiagonal Shimura kernel vanishes on the selected torsion.
Indeed an away operator \(T_s-(s+1)\) invertible here kills it.
Such an \(s\) exists by full residual image and Chebotarev, taking
a matrix without eigenvalue one. Hence \(\alpha\) embeds \(V_0^2\)
saturatedly, by injectivity modulo \(p\). Also \(\beta\) is onto
\(V_0^2\) by the perfect Weil pairings, since the away projector
is self-adjoint. Now
\[
 C=\begin{pmatrix}-1&T\\0&-1\end{pmatrix},\qquad
 L^2-I=CG,\qquad \delta=\alpha C\beta.
\]
The last equality holds rationally on the old translates by the
first two identities and on the new part since both sides vanish
there. It follows integrally. Thus
\(\delta V=\alpha(V_0^2)\) is precisely the saturated old lattice.
This computation replaces the ordinary multiplicity argument.

Let \(F\) be the matrix of a Frobenius lift at \(q\) and
\(P=\rho(\sigma)-1\) for a generator of the pro-\(p\) tame inertia
quotient. Inertia acts through this quotient, by residual
unramifiedness and the pro-\(p\) congruence kernel. In the matrix
action over \(\mathbb T\) we have
\[
 \operatorname{tr}F=U+q/U,\qquad
 (F-q/U)P=P(F-U)=0,\qquad \delta P=0 .
\]
Indeed \(U\) is a unit, with \(U^2-TU+q=0\) on the old part where
\(P=0\). On the new part the two diagonal characters are the
unramified character of value \(U=\pm1\) times respectively the
cyclotomic and trivial characters, with inertia difference mapping
the quotient to the first line. These identities on the rational
module descend to the integral action. A residual cyclic vector
exists by (1). In the basis \(y,Fy\) the matrix \(F\) has columns
\((0,1)^t,(-q,U+q/U)^t\), and the two ordered identities give
\[
              P=b\binom{-U}{1}\begin{pmatrix}1&U\end{pmatrix},
              \qquad b=P_{21},\qquad b\delta=0.                 \tag{3}
\]
In particular \(b\) generates the ideal of inertia entries and is
independent up to that ideal of the chosen basis. It vanishes on
old translates and is nonzero on each new constituent by conductor
exponent one.

The image of \(b\) on \(V\) is saturated as well. By
[Ribet, Theorem 3.12](https://math.berkeley.edu/~ribet/Articles/invent_100.pdf#page=20)
the same invertible away operator annihilates the geometric component
group at \(q\). On this summand every inertia-invariant point modulo
\(p\) lifts to an inertia-invariant Tate vector. Indeed over the
strict henselization, reduction identifies prime-to-\(q\) torsion
over the maximal unramified extension with geometric special-fibre
torsion by étaleness of multiplication and Hensel lifting. The
localized point is on the identity component. There multiplication
by \(p\) is onto on geometric points, since its image is an open
subgroup of a connected group. Take successive divisions and project
to the summand. Consequently \(P\) has the same rank rationally
and modulo \(p\). By (3) on \(M\oplus M\) this rank is that of
\(b\) on \(M\) in each characteristic. Smith reduction proves the
assertion for \(bV\). The complementary rational supports now give
\[
                       V[b]=\delta V,\qquad V[\delta]=bV .        \tag{4}
\]

### Keeping the earlier primes new

First take only old quotients. Multiplication by \(\delta\) identifies
\(V/bV\) with \(\alpha(V_0^2)\). In the latter the first degeneracy
copy and its \(U\)-translate are a basis of copies, by the first
column of \(L\). Equivalently this module is
\[
             V_0\otimes_{\mathbb T_0}
                \mathbb T_0[U]/(U^2-TU+q),
\]
where \(\mathbb T_0\) is the lower full image. The other marks act
diagonally. The other inertia-entry ideals restrict to their lower
ideals, since the Galois action is diagonal on the two copies and
the four-matrix identifications are compatible up to change of basis.
Equivalently the entries can be read from traces of inertia differences
times the four spanning matrices, by the invertible Gram matrix.
Thus (4) for every remaining prime holds after any old cuts, by
free quadratic extension. This also follows by choosing the same
residual cyclic vectors at all levels.

To replace any old cuts by new cuts, on each current module \(Z\)
use
\[
     0\longrightarrow Z/b_q Z\xrightarrow{\delta_q}Z
                  \longrightarrow Z/\delta_q Z\longrightarrow0.
\]
Induct on the number of new cuts, allowing arbitrary other old cuts.
For a remaining prime the periodic complex alternating its two
operators is exact on the left and middle by induction, hence on
the right. Either quotient by a pair member embeds by its partner
and is torsion-free. In particular
\(V/\sum_{q\in W}\delta_q V\) is the projected lattice on the
simultaneously new rational space.

On the all-old quotient project at base level onto the rational
elliptic constituent and take its image lattice. This gives a
nonzero free \(\mathbb Z_p\)-lattice with scalar elliptic Hecke
action. Reduce modulo \(p^A\) and evaluate each adjoined root at
\(U_q=\varepsilon_q\). Indeed
\[
  \varepsilon_q^2-a_q(E)\varepsilon_q+q
     =q+1-\varepsilon_q a_q(E)\equiv0\bmod p^A
\]
by (1) and the sign choices above. The successive free descriptions
give a surjection to that lattice modulo \(p^A\). All \(\delta_q\)
act by zero, so the surjection factors through the simultaneously
new projected lattice as well. Therefore every full operator
annihilating the latter space has elliptic value zero modulo \(p^A\).
This gives a ring map on its actual image. The values on the
other original marks and on \(T_p\) are the original elliptic values. No faithfulness assertion
for arbitrary eigenform ideals is needed.

### Original primes and signs

At each \(\ell\mid N\) choose an entry of a tame inertia difference
of \(\rho\) specializing to valuation \(v_p(m_\ell)\), by the Tate
parameter formula and the trace identification. Indeed the ideal of
the entries on the elliptic lattice is \((m_\ell)\), invariant under
integral conjugacy. The chosen entry kills all \(\ell\)-old parts.
Multiply all these entries and the operators
\[
           \prod_{\ell\mid N}(1+a_\ell(E)U_\ell)
                        \prod_{q\in W}(1+\varepsilon_q U_q).
\]
On the simultaneously new lattice \(U_q^2=1\), so for odd \(p\)
the factors \((1+\varepsilon_q U_q)/2\) are commuting integral
projectors. Each unnormalized sign factor specializes to \(2\).
The product has elliptic valuation exactly \(u<A\), and kills
everything outside the desired signed space. Thus every operator
zero on that space has weak value zero modulo \(p^{A-u}\).
This proves nonemptiness and the asserted specialization. ∎

## From signed spaces to simultaneous visibility

We give the coefficient-prime and local changes to the
[cofactor argument](HECKE_ARBITRARY_RANK_VISIBILITY.md#integral-equations-and-one-extra-row)
explicitly. Suppose \(X\ne0\) has exponent \(p^H\), and choose
generators \(y_i\) of cyclic summands of orders \(p^{h_i}\).
Write \(t_i\in S_{h_i}\) for lifts and \(P_{v,k}\) for the Kummer
classes of a free Mordell–Weil basis at precision \(k\). There is
no rational \(p\)-torsion by irreducibility. The residual point and
lift columns are a basis of \(S\) since the latter map to the
basis \(p^{h_i-1}y_i\) of \(X[p]\).

Use a common precision \(a\ge 2H\) specified below and \(A=a+u\)
with \(|W|=r+1\). Apply (1) to the point columns at \(a\) and the
lifts at their own precisions. Choose one prime per column reading
a unit there and zero on every other column at its own precision.
Call the point primes \(\mathcal P\), and for index \(i\) put
\(j=h_i,\ W=\mathcal P\cup\{q_i\}\), where \(q_i\) reads \(t_i\).
Denote the unramified local lines by \(L_{q,k}\). The point readings
give an isomorphism at \(\mathcal P\) at all \(k\le a\). At precision
\(j\) the localization of \(S_j\) onto the lines throughout \(W\)
is surjective. At precision \(a\) the subgroup of \(S_a\) strict
(locally zero) throughout \(W\) has order at most \(|X|/p^j\).
Indeed \(|S_a|=p^{ar}|X|\), and including \(t_i\) adds a reading
of order \(p^j\) independent of the points, since inclusion on the
lines multiplies by \(p^{a-j}\).

### The partner

Here take every \(\varepsilon_q=1\). Let \(R\) be the selected local
signed order, finite free over \(\mathbb Z_p\) with reduced generic
fibre, and \(\theta:R\to\mathbb Z/p^a\) the specialization. Take the
rank-two matrix model over \(R\) and twist it by \(\chi_d\), giving
\(T=R^2\) specializing to \(D[p^a]\). By the newform decomposition
this lattice occurs as a Galois direct summand of \(T_p B_W\) for an
abelian variety over \(\mathbb Q\) isogenous to the product of the
represented twisted newform varieties, once per global orbit.
Indeed the generic order on the signed new space is a product of the
chosen completions by multiplicity one. Keep every other completion
in the rational Tate module and take arbitrary stable lattices there.
After homothety the resulting lattice contains the initial one with
finite index. Divide by the corresponding Galois-stable finite subgroup
of the rational Tate module modulo the initial lattice. Identifying
the rescaled summand with \(T\) gives
\[
                    \phi_W:B_W[p^a]\longrightarrow D[p^a].
\]
The [twist conductor calculation](HECKE_RECIPROCAL_VISIBILITY.md#the-primitive-twisted-level)
gives exact level \(Nd^2\prod_{q\in W}q\). Untwisting the good traces
preserves the fields and separates the global orbits.

Use [Nekovář, (12.1.4.1–2), §12.2.2 and Theorem 12.2.3(1)](https://www.numdam.org/item/AST_2006__310__R1_0.pdf#page=430).
All base extensions there are trivial over \(\mathbb Q\), of odd
base degree one. The forms have weight two and trivial character,
and \(T_p\) is a unit at each selected place by the specialization.
The twist is quadratic. The equality is parity of the finite Selmer
dimension over the coefficient completion with analytic parity.
For the elliptic curve this gives sign \((-1)^r\) using finiteness.
The [root number formula](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/P11.tex)
preserves all the original local factors and adds \(r+1\) split
Steinberg signs \(-1\), since \(\chi_d(q)=1\) on \(W\). Each
selected component therefore has positive rational Selmer dimension.

### Local losses and the extra equation

Use \(\Sigma=\{p,\infty\}\cup\{v:v\mid Nd\}\cup W\).
Normalize cocycles on \(G_{\mathbb Q,\Sigma}\) by zero at a fixed
element \(g\) for which \(\bar\rho(g)-1\) is invertible
(an element of residual order three at two, a residual \(-I\) at odd \(p\)). Write \(\rho\)
now for the twisted action. Impose only
\[
  (F_q-q)z(g)=0\quad(g\in G_q,\ q\in W),\qquad
  (\rho(\tau)+1)z(g)=0\quad(g\in I_p),                            \tag{5}
\]
where \(\tau\in I_p\) has cyclotomic value \(-1\).
In particular no primitive inertia at every original prime is needed.

This gives a finite matrix \(M:R^m\to R^l\) with the same description
of its kernel over the specializations. Indeed over the residual
field both cocycles and representation factor through the maximal
pro-\(p\) quotient of its subgroup by the semidirect product.
The residual field contains \(\mu_p\) by determinant. Kummer theory
and finiteness of the class group and finite generation of the
\(\Sigma\)-units give finite-dimensional continuous characters modulo
\(p\), hence finite topological generation of that pro-\(p\) group.
Adjoin lifts of generators of the finite residual group. Values on
these generators determine cocycles. On a free profinite group arbitrary
values extend by the semidirect product, and evaluation on any word
is linear by continuity. Impose the relators, normalization and (5).
Their rows span a finite module by Noetherianity. Choosing generators
imposes exactly the same equations after any of our specializations,
since evaluation commutes with the maps on compact lattices.
Rational cocycles on any factor can first be scaled to be integral.

Rationally the kernel on each factor is the finite Selmer space.
At finite \(v\ne p\), rational local \(H^1\) vanishes by local
duality and the Euler characteristic, since invariants of both
the Tate representation and its dual twist vanish by finiteness
of local \(p\)-power torsion. At \(q\in W\) a coboundary takes
values in the cyclotomic line since the quotient is trivial.
At infinity rational \(H^1\) vanishes. At \(p\) the ordinary
sequence has unramified quotient \(V^-\) and cyclotomic inertia
on \(V^+\). The operator \(\rho(\tau)+1\) kills \(V^+\) and acts
by two on \(V^-\). Thus (5) asks that the projection be unramified,
equivalently zero in cohomology since the unit root has complex
absolute value \(\sqrt p\). The image from the plus line is the
finite condition by [Nekovář, §§12.5.3–5 and Proposition 12.5.8](https://www.numdam.org/item/AST_2006__310__R1_0.pdf#page=456)
for good ordinary reduction and unramified twist. Hence all \(m\)-row
minors vanish in \(R\), by positive dimension on every factor.

At precision \(k\le a\), the elliptic specialized solutions satisfy
the following bounds.

* At \(q\in W\), the kernel of \(F_q-q\) equals the image of
  \(F_q-1\), by Cayley–Hamilton and the unit entries and zero
  determinants of both matrices. Both submodules are free lines.
  Thus if unramified, the class vanishes there. Inertia values
  are homomorphisms through pro-\(p\) tame inertia. One coordinate
  of the value at a generator, chosen to be a unit coordinate
  on the line at \(q_i\), suffices to kill localization there.
  Lift this scalar row from precision \(a\) to \(s\) over \(R\).
* At \(v\mid Nd\) take \(f_v=\log_p|D(\mathbb Q_v)[p^\infty]|\).
  The local image modulo Kummer has order at most \(p^{f_v}\)
  by [local Tate duality](sources/milne-arithmetic-duality-2006.pdf)
  (I.2.3, I.2.8, I.3.4 and I.3.7), since the open formal group is
  pro-\(v\). At infinity take \(f_\infty=\lambda\) by real
  duality and the component group of a real elliptic curve.
  Put \(f=\sum_{v\mid Nd} f_v+f_\infty\).
* Let \(e=v_p(\#\widetilde D(\mathbb F_p))\) and \(c_p=\lambda+2e\).
  At \(p\) the image modulo Kummer is killed by \(p^{c_p}\)
  and has order at most \(p^{c_p+e+\lambda}\). In the ordinary
  Tate sequence the minus Frobenius unit \(\alpha\) satisfies
  \(v_p(1-\alpha)=e\) by the unit-root factorization. By (5)
  twice the projected class is unramified, hence killed after
  multiplication by \(p^e\). So \(p^{\lambda+e}\) times the
  original class comes from \(H^1(\mathbb Q_p,T_D^+/p^k)\).
  The obstruction to lifting to the compact plus line lies
  in \(H^2(\mathbb Q_p,T_D^+)\), dual to the invariants of
  \(T_D^-\otimes\mathbb Q_p/\mathbb Z_p\) by the Weil pairing.
  A further \(p^e\) kills it. The lift maps to a rationally
  finite class and hence is locally Kummer in the full Tate
  lattice by saturation (the quotient embeds in a torsion-free
  Tate module). Finally the local points have \(p\)-adic rank
  one and \(p\)-primary torsion of size at most \(p^{e+\lambda}\),
  by the same minus invariants and the action of \(\tau\) on the
  divisible plus line. Local duality gives the claimed order bound.

Thus the following choices work, with \(a\) independent of \(i\).
\[
 c=\max(c_p,f),\qquad b=\log_p|X|-j+c_p+e+\lambda+f,\qquad
                    a=b+c+j+H .                                \tag{6}
\]
The combined images modulo Kummer off \(W\) have size at most
\(p^{c_p+e+\lambda+f}\), and reducing by \(c\) digits kills them,
since reduction multiplies the Weil–Châtelet classes by \(p^c\).
Outside \(\Sigma\) unramified classes are already Kummer.

### Cofactors and the full exponent

After adjoining \(s\) and specializing to precision \(a\), the
kernel has order at most \(p^b\). Indeed, first take the kernel
of all the images modulo Kummer off \(W\). Localization at \(q_i\)
vanishes by \(s\). Pair with the point columns at \(a\) by global
reciprocity. Since those columns span the product of the unramified
lines at \(\mathcal P\), self-annihilation of the local Kummer
groups forces each remaining localization into its unramified line,
hence to zero by (5). These are strict classes of \(S_a\), of order
in aggregate at most \(|X|/p^j\). Normalization is unique. Multiplying
by the off-\(W\) bound proves the assertion.

As \(a>b\), Smith reduction now gives an \(m\)-row minor of valuation
at most \(b\). A missing pivot would cost \(a\) digits by itself,
and the sum of the pivot valuations is the kernel length. The minor
uses \(s\). Over \(R\) take the signed cofactor column of the other
\(m-1\) rows. Its product with every row of \(M\) is zero, while
its product with \(s\) specializes to the chosen determinant up to
sign. The resulting cocycle \(z\) specializes with minimum coordinate
valuation \(t\le b\). In \(T_p B_W\) it is a completed rational
Kummer class. Indeed its components are rationally finite, with zero
on the complement. Use partner finiteness and saturation of the
integral Kummer image, whose quotient embeds in
\(T_p H^1(\mathbb Q,B_W)\).

Divide the specialized values by \(p^t\) at precision \(a-t\).
By linearity and normalization this gives a solution nonzero modulo
\(p\). Reduce to precision \(j+H\), losing at least \(c\) digits.
The resulting class \(w\) is Kummer off \(W\). Its reduction \(w_j\)
is strict throughout \(W\), by pairing with \(S_j\) whose readings
there are onto, exactly as above. Write \(z_i\in X\) for its image.
It has order \(p^j\), since otherwise the nonzero residual reduction
would be a point class strict at \(\mathcal P\), contradicting
injectivity on the rational columns.

Use [Morgan–Smith, Theorem 1.3, Example 1.4 and Definition 3.2](https://arxiv.org/pdf/2103.08530v3)
for the Kummer conditions on
\[
           0\to D[p^H]\to D[p^{2H}]\to D[p^H]\to0 .
\]
This gives a perfect pairing on \(X\) via the Weil identification.
Both kernels on \(S_H\) are the images from \(S_{2H}\), precisely
the point subgroup. Include \(w_j\) into \(S_H\). It has a global
cocycle lift by inclusion of \(w\) into precision \(2H\), already
Kummer off \(W\). For \(l\ne i\) the inclusion of \(t_l\) into
\(S_H\) is zero locally throughout \(W\), even for longer columns.
Thus \(\langle z_i,y_l\rangle=0\). In the cited definition the
correction cochain can be zero, the global lift serves locally off
\(W\), and every remaining discrepancy pairs with a zero local
class. The character of \(z_i\) is therefore supported on column
\(i\) with full order \(p^j\). These characters generate \(X^\vee\),
so the \(z_i\) generate \(X\).

In \(H^1(\mathbb Q,D)\) the projection by \(\phi_W\) of the
partner Kummer cocycle modulo \(p^a\), multiplied by \(p^{a-t-j}\),
gives exactly \(z_i\), by inclusion from precision \(j\). This
uses no division of a partner point. The completed point modulo
\(p^a\) comes from an actual point. Writing \(B_i,\phi_i\) for the
respective partners and projections, divide \(D\times\prod B_i\)
by the finite graph
\[
     (u_i)_i\longmapsto
     \left(\sum_i\phi_i(u_i),(-u_i)_i\right),\qquad u_i\in B_i[p^a].
\]
The graph meets \(D\) trivially and identifies each projected
cocycle with its partner cocycle, a coboundary in the abelian
variety. Hence the inclusion kills every \(z_i\). All partner
levels and the elliptic level are distinct, so the newform
decomposition at their least common multiple supplies a surjection
onto the product up to isogeny. Clear denominators and compose with
the graph quotient. This proves the theorem. ∎

For a fixed \(D\) the construction also works for the direct sum over
any finite set of eligible coefficient primes. Choose the respective
raising sets disjointly by finite avoidance, then take all the graphs
at once with a single \(D\). The partner levels are still distinct.
Thus the same conclusion applies to all of Sha if its support consists
entirely of eligible primes and Sha is finite.

## The level for the twist by minus seven

For \(d=-7\) at 433, \(r=0,\ n=2,\ H=j=1\). The two displayed
primes, one per partner, suffice. To see the precise bound, retain
at 433 the extra linear equation
\((\rho(\sigma)-1)z(\sigma)=0\) for a tame generator. It holds
rationally on coboundaries since the inertia difference squares
to zero. After specialization its kernel on coefficients equals
the image of \(\rho(\sigma)-1\), by \(m_{433}=1\). Thus the
restriction to inertia is a coboundary (the action and cocycle
there factor through pro-two tame inertia). The class is already
Kummer by the local argument above. This removes \(f_{433}\).
At seven there is no rational two-torsion and at infinity
\(H^1(\mathbb R,D[2^k])=0\) since conjugation interchanges a
basis, by lifting a residual cyclic vector. Hence one can take
\(f=0,\ e=2,\ c=c_p=5,\ b=9,\ a=16,\ u=2\).
The required depth is 18. Both primes exceed it. In particular
one quotient of
\(J_0(433\cdot49\cdot26218571\cdot13112443)\) works for the
whole group under the partner finiteness input.
