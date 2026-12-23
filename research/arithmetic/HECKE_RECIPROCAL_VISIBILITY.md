# Reciprocal visibility at a degree-one dyadic place

At \(13361=431\cdot31\), take a common quadratic twist ramified
at 31 with both root numbers negative. On the
[rank-one stratum with two primary groups \((\mathbb Z/32)^2\)](HECKE_BSD.md)
and distinct rational Kummer lines, **a primitive rational point on
either factor gives a class of exact order 32 on the other**. Indeed,
its sixteenth multiple is the nonzero element of the source line,
which survives modulo the target line. These classes are visible
in the Jacobian at the primitive twisted level.

There are three separate issues. The order follows from finite
Kummer theory. The frequency uses only the first separation of the
two Selmer filtrations. Realising the visibility in a modular
Jacobian requires an integral intersection calculation. In particular
one cannot substitute the twisted Jacobian of the original level.

## The exact kernel in the graph quotient

Use two abelian varieties \(A_0,A_1\) over \(\mathbb Q\) with
specified coefficient actions and degree-one dyadic factors
\(T_i\simeq\mathbb Z_2^2\) of their Tate modules, cut out by
integral idempotents at two. Put \(M_{i,j}=T_i/2^j T_i\), realised
in \(A_i[2^j]\). Assume absolutely irreducible common residual
representation and an isomorphism
\(\phi:M_{0,r}\longrightarrow M_{1,r}\) of Galois modules matching
the projected local Kummer subgroups everywhere through \(r\ge1\).
We use its reductions in both directions. All such isomorphisms
differ by a scalar unit, by Schur's lemma followed by induction
after subtracting a scalar and dividing by two.

Write \(S_j\) for the common finite Selmer group and \(K_{i,j}\)
for the projected rational Kummer image. The marked primary
summand \(X_i\) of the Tate–Shafarevich group satisfies
\[
  0\longrightarrow K_{i,j}\longrightarrow S_j
   \longrightarrow X_i[2^j]\longrightarrow0 .
\]
This follows by projecting the Kummer sequences. Equivalently take
the map from \(H^1(\mathbb Q,M_{i,j})\) into \(H^1(\mathbb Q,A_i)\)
and impose local vanishing there. The kernel consists of the
projected rational points, since the finite-level idempotents
preserve the Kummer images. For the coefficient actions used below
they are reductions of endomorphisms over \(\mathbb Q\).

**Proposition (Reciprocal transport and the graph quotient).**
Suppose the two projected Mordell–Weil completions have rank one
over \(\mathbb Z_2\). Put \(m=2^r\) and
\[
 c=\max\{0\le j\le r:K_{0,j}=K_{1,j}\},\qquad K_{i,0}=0.
\]
Transporting a generator of \(K_{i,r}\) to the opposite primary
group gives order \(2^{r-c}\) in either direction. For
\[
 Z=(A_0\times A_1)/\{(a,-\phi a):a\in M_{0,r}\}
\]
these transported subgroups are exactly the respective kernels of
\(H^1(\mathbb Q,A_i)\to H^1(\mathbb Q,Z)\). In particular the
kernels are everywhere locally trivial.

**Proof.** There is no rational residual torsion. Hence \(K_{i,j}\)
is cyclic of order \(2^j\), and coefficient inclusion embeds the
smaller cohomology groups into the larger ones, by the vanishing
of invariants in the quotient. In \(S_r\) the image of \(K_{i,j}\)
is \(2^{r-j}K_{i,r}\), by the division-point cocycle. The two
cyclic groups intersect in order \(2^c\) by uniqueness of their
subgroups of each order. This proves the order assertion. In
particular, writing \(R_i=K_{i,1}\), one gets the full order \(m\)
exactly when \(R_0\ne R_1\).

Both factors embed in \(Z\), meeting along the indicated finite
subgroup. In cohomology a class \((x,0)\) dies precisely when it
comes from a class on the graph whose second component dies in
\(H^1(\mathbb Q,A_1)\). Such classes on the graph correspond
exactly to \(K_{1,r}\). This proves the assertion for \(A_0\) and
interchanging the factors proves the other. The matching of local
conditions puts both images in \(\Sha\).

For an actual point choose \(P\in A_1(\mathbb Q)\) representing
the desired generator with the complementary components zero
modulo \(m\). This is possible by reducing the completed rational
point group modulo \(m\) and applying the idempotent. Choose
\(mQ=P\) and adjust \(Q\) by geometric torsion to make the cocycle
land in \(M_{1,r}\). Its coset in \(Z/A_0\) is rational, with
boundary the transported class. No computation of a generator of
the full Mordell–Weil lattice is needed.

This is the graph construction of visibility, compare
[Agashe–Stein, §3.3 and Theorem 3.1](https://wstein.org/papers/visibility_of_sha/jnt_version.pdf#page=6).
Their ramification inequality \(e_p<p-1\) excludes two. Here we use
projected torsion and check local solubility by companionship.

## The frequency at every depth

Take \(E=[1,-1,1,-9,-8]\) of conductor 431. Use the
[prime set \(\mathcal Q\)](HECKE_JOINT_PRIMARY.md#the-mutual-depth-of-the-two-lines)
in the unequal-pair row with exceptional position two. Thus \(q\)
is inert in the quadratic resolvent and has normalised residues
\((1,*,5)\) or \((5,*,1)\), with \(*=3,7\). At \(M=431q\)
take the two newforms above \(E[2]\) with \(U_{431}=1\) and
\(U_q=\sigma=\pm1\), one line for each sign. At their specified
places \(\lambda_i\) the coefficient completions are \(\mathbb Q_2\).
Use the full integer models twisted by the same quadratic character
\(\chi_d\), where \(d\) is a signed fundamental discriminant
divisible by \(q\). These are the \(A_i\) of the proposition.

Write \(D\) for their mutual Galois depth. With
\(d_\sigma=v_2(\sigma(q+1)-a_q(E))\) and \(t_\sigma=5\) for
\(d_\sigma=2\), \(t_\sigma=d_\sigma+2\) for \(d_\sigma>2\), it is
\[
 D=\min(1+v_2(q+1),1+t_+,1+t_-),\qquad r=D-1.
\]
A common twist preserves the depth. The
[one-digit theorem](HECKE_JOINT_PRIMARY.md#one-digit-for-the-kummer-conditions)
matches the projected Selmer groups through \(r\). The primitive
inertia at 431 has the same sign, the residual inertia at \(q\)
is trivial and the twist ramifies there. The untwisted residual
system is trivial at two.

**Theorem (Exact visible orders in positive density).**
For each fixed such \(q\), count signed fundamental discriminants
by absolute value. Require \(q\mid d\), common negative sign,
coefficient rank one on both sides,
\(X_0\simeq X_1\simeq(\mathbb Z/2^r)^2\) and distinct rational
lines. The density among all discriminants is
\[
 \boxed{\frac{C}{(q+1)8^{D-1}}},\qquad
 C=\prod_{a\ge1}(1-2^{1-2a}).
\]
On every such twist each factor has a visible cyclic direct
summand of order \(2^{D-1}\) supplied by the other. Every integer
\(D\ge2\) occurs for a positive density of raising primes.

**Proof.** Conditional on ramification at \(q\) and the negative
sign, the [initial law and sign count](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/P11.tex)
give mass \(8C/21\) to initial dimension three. The conditioning
itself has mass \(1/(2(q+1))\). In the notation of the
[first separation theorem](HECKE_JOINT_PRIMARY.md#the-first-difference-at-exact-depth)
let \(F_{i,j}\) be the image of \(2^j\)-Selmer in residual Selmer.
Starting in dimension three require all \(r-1\) common alternating
forms to vanish. Then require two rank-two forms at step \(r\)
with different radicals. There are eight alternating forms on
the three-space, one zero and one for each possible radical line.
The conditional mass given initial dimension three is therefore
\[
       8^{-(r-1)}\frac{7\cdot6}{8^2}=\frac{42}{8^D}.
\]
This uses independence only at the first splitting step. The same
count holds in each fixed admissible local family, including at two.

The two \(F_{i,r+1}\) have dimension one. Negative parity forces
Selmer corank at least one, and that dimension bounds it above.
We use finiteness for the two modular factors from the pinned
[OpenAI preprint, Theorem 1.1](sources/openai-sha-finiteness-2026-12-19.pdf),
as in the [rational-line argument](HECKE_BSD.md). Thus the corank
is the coefficient rank and
\[
 \dim F_{i,j}=1+\#\{\text{cyclic factors of }X_i
                              \text{ of order at least }2^j\}.
\]
Indeed the projected infinite Selmer group is an extension by
a divisible group, split abstractly, and the finite Selmer groups
are its torsion subgroups. The drop from three to one occurs
exactly after \(r\), so the groups and rational lines are as
claimed. Conversely the specified ranks, groups and lines force
just this history. Multiplying the three masses gives the formula.
The proposition now supplies primitive elements on both sides.
They generate direct summands since each group is free of rank
two over \(\mathbb Z/2^r\).

Finally the [mutual-depth tail](HECKE_JOINT_PRIMARY.md#the-mutual-depth-of-the-two-lines)
conditional on \(\mathcal Q\) is \(2^{-(s-2)-a(s)}\) for \(D\ge s\),
with \(a(s)=0\) through six and \(s-5\) thereafter. It decreases
strictly. This takes the twist limit for each fixed prime, with
no assertion of uniformity in \(q\).

At \(q=31\), \(d_+=d_-=2\) and \(D=6\). The mass conditional
on negative sign, ramification and starting dimension three is
\(21/131072\), or \(6/7\) after also imposing the two prescribed
groups and ranks. The unconditional mass is \(C/2^{20}\).
The [finite depth check](hecke-slice-profiles/replay/check_selmer_companionship.py)
with the option `--symbols` gives \(a_{19}=163,227\bmod256\),
witnessing the upper bound. The lower bound uses the depth theorem.
This is an existence and density result, without a particular
twisting discriminant or point coordinates.

## How much common torsion lies in a Jacobian?

Use the **embedded dual** of each optimal quotient, via the canonical
principal polarisation. A congruence in good traces alone does not
identify two torsion subgroups inside the Jacobian.

**Lemma (One digit from the connected lattice).**
Take two distinct new lines on the same ordinary full block of odd
level, trivial character, with both completions \(\mathbb Q_2\) and
absolutely irreducible residual representations. Suppose the two
characters of the full order \(T\) agree modulo \(2^k\), \(k\ge1\).
Then their embedded dyadic branches have identical \(2^{k-1}\)-torsion
in the Jacobian.

**Proof.** Write \(V\) for the covariant Tate lattice, \(e_i\)
for the two rational dyadic projectors and \(X=e_0+e_1\).
Such projectors on the new part can already be separated over
\(\mathbb Q_2\) by good operators. Put
\[
 L_i=e_i V,\quad L=XV\subset L_0\oplus L_1,\qquad
 W_i=V\cap e_iV[1/2].
\]
The two projections of \(L\) are onto. Each \(L\cap L_i\) is
\(2^h L_i\) for the same \(h\ge0\). Indeed any stable full lattice
inside \(L_i\), rescaled to have nonzero reduction, fills \(L_i\)
by irreducibility. The two quotients by the intersections are
isomorphic by projecting the graph \(L\) modulo the intersections.

Here \(h\) is the exact common torsion depth of the embedded
branches. To see the orientation, use the perfect Fricke-modified
Weil pairing with self-adjoint Hecke action as in
[Česnavičius, proof of (5.7.1)](https://arxiv.org/pdf/1703.02951v3#page=20).
The dual lattice of \(L_i\) in its space is \(W_i\), and that of
\(L\) is \(V\cap XV[1/2]\). Thus
\[
 \frac{V\cap XV[1/2]}{W_0\oplus W_1}
 \quad\text{is dual, up to twist, to}\quad
 \frac{L_0\oplus L_1}{L}\simeq(\mathbb Z/2^h)^2 .
\]
The saturated \(W_i\) are the Tate lattices on the two embedded
branches. The left group is the kernel of addition on their
divisible torsion groups \(e_iV[1/2]/W_i\), by taking representatives
whose sum lies in \(V\). It projects injectively to each, hence
onto the full \(2^h\)-torsion in each. This also gives an exact
lattice test for a proposed matching of depth \(r\), namely \(h\ge r\)
for agreement up to a scalar unit.

By the [connected lattice formula](HECKE_PRIME_DEPTH.md#the-manin-index-and-the-connected-lattice),
the multiplicative lattice is \(C_T=Tv\), free of rank one, with
\(2(XV\cap XC_T[1/2])\subset XC_T\). Indeed inertia of cyclotomic
character \(-1\) minus the identity maps \(V\) into \(C_T\) and
acts there by \(-2\). Apply this to \((2^h e_0v,0)\in L\).
It gives \((2^{h+1},0)\in XT\) in the two scalar coordinates.
The full congruence forces \(k\le h+1\), as desired. No freeness
of \(V\) over \(T\) was assumed.

## A quadratic character ramified at two

**Lemma (Twisting at two preserves the intersection).**
Let \(L\) be odd and let \(\psi\) be a primitive quadratic character
of conductor \(t=4\) or \(8\). On geometric torsion the twisting map
from \(J_0(L)\) to \(J_0(Lt^2)\) is injective on the dyadic branch
of a newform with degree-one dyadic place, \(a_2\) odd and residual
image \({\rm GL}_2(\mathbb F_2)\). It carries that branch into
the corresponding branch of the primitive twist.

**Proof.** We need the map only over \(\mathbb C\). Write
\(t=2^a\). On Picard varieties let \(P_{j,b}\) be pullback by
\[
 z\longmapsto (tz+b)/2^j,\quad 0\le j\le a,\qquad P_{0,b}=P_0 .
\]
The maps are defined from \(X_0(Lt^2)\) to \(X_0(L)\).
For a matrix with entries \(A,B,C,D\) in \(\Gamma_0(Lt^2)\)
the conjugated lower left entry is \(2^j C/t\) and the upper
right is \((tB+b(D-A)-b^2C/t)/2^j\). Use \(A\equiv D\bmod t\)
since every unit modulo \(t\) squares to one. The maps depend
only on \(b\bmod 2^j\).

The homomorphism
\[
        R_\psi=\sum_{b\bmod t,\ b\ {\rm odd}}\psi(b)P_{a,b}
\]
acts on tangent spaces by the conjugate of the corresponding
sum on holomorphic differentials. On Fourier series the sum is
the nonzero Gauss sum times coefficient twisting, which at this
level is primitive. Thus it maps the embedded new factor into
the embedded twisted factor and intertwines good operators
with their \(\psi\)-multiples. These identities on tangent spaces
are identities of homomorphisms in characteristic zero and
select the indicated dyadic place.

It suffices to check injectivity on two-torsion. For \(1\le j<a\)
the three branches of \(T_2\) give
\[
 P_{j+1,b}+P_{j+1,b+2^j}=P_{j,b}T_2-P_{j-1,b}.
\]
Indeed at \(w=(tz+b)/2^j\) they are \(w/2,(w+1)/2,2w\),
with the derivatives included on differentials. On the specified
two-torsion \(T_2=1\) and the signs of \(\psi\) disappear. At depth
two the odd sum is \(P_{1,1}+P_0\). At depth three it is the
same sum, since the two copies of \(P_{1,1}\) cancel in the
recursion. This map factors as the sum of the two degeneracy
pullbacks to \(J_0(2L)\), followed by pullback via
\(\gamma:z\mapsto(tz+1)/2\). By
[Ribet, Propositions 1 and 2](https://math.berkeley.edu/~ribet/Articles/dpp.pdf#page=6)
the first kernel on the product is the antidiagonal Shimura
subgroup. Its Eisenstein annihilators exclude a nonzero marked
point there, since some good odd trace is odd.

For the last pullback the conjugated subgroup
\(\gamma\Gamma_0(Lt^2)\gamma^{-1}\) lies in \(\Gamma_0(2L)\)
and contains \(\Gamma_0(2L)\cap\Gamma(2^s)\) for \(s\) sufficiently
large. Indeed inverse conjugation replaces the lower left entry
by \(tC/2\) and the upper right by \((2B+A-D-C/2)/t\), so
\(s\ge a+1\) suffices. A class killed in compact
\(H^1(-,\mathbb F_2)\) would therefore give a character of the
image of \(\Gamma_0(2L)\) modulo \(2^s\), trivial on parabolics.
Here one pulls back to the upper half-plane quotient before
filling the cusps, so compact classes give such characters even
in the presence of elliptic stabilisers. That finite image is
generated by the upper elementary matrix of entry 1 and the
lower one of entry \(2L\). Their powers give every upper entry
and every even lower entry. Eliminate with the odd top left
pivot, observing that the diagonal with entries \(u,u^{-1}\)
is itself obtained by eliminating in the product of the upper
matrix of entry 1 and the lower matrix of entry \(u-1\).
Both generators are parabolic. Thus the character vanishes,
proving injectivity on geometric two-torsion by Kummer theory.

## The primitive twisted level

**Theorem (Visibility in the primitive modular Jacobian).**
For the pairs above and every \(d\) with \(q\mid d\), put
\[
       N_d=\frac{431q\,|d|^2}{\gcd(431q,|d|)},\qquad
       g_i=f_i\otimes\chi_d .
\]
In \(J_0(N_d)\) the embedded duals \(B_i\) of the optimal quotients
for \(g_i\) share their marked \(2^{D-1}\)-torsion. Their common
marked torsion depth lies in \(\{D-1,D\}\). On the positive-density
event the reciprocal order-\(2^{D-1}\) classes on these models die
already in \(H^1(\mathbb Q,B_0+B_1)\), hence in the Jacobian.

**Proof.** At a ramified twist prime the new conductor exponent
is twice the character exponent and the local Euler factor is
one. The original component is unramified or an unramified twist
of Steinberg, so both characters become ramified. See
[Česnavičius–Neururer–Saha, §3.6](https://webspace.maths.qmul.ac.uk/abhishek.saha/research/manin-paper.pdf#page=16).
This gives \(N_d\), and all \(U_\ell=0\) for \(\ell\mid d\).
In particular the conflicting signs at \(q\) have disappeared.
Untwisting at the good primes and multiplicity one show that
the coefficient fields are unchanged and the two orbits remain
distinct.

First suppose \(d\) odd. The good odd operators agree through
\(D\) digits, as do the remaining bad operators since the original
431 signs agree. So does \(T_2\). Indeed by the
[dyadic line calculation](HECKE_JOINT_PRIMARY.md#one-digit-for-the-kummer-conditions)
the two connected lines agree through \(D-1\) digits, and moving
one line to the other changes the quotient diagonal by its slope
times an even upper right entry. Thus the ordinary quotient units
agree through \(D\), and so do the traces \(\alpha+2/\alpha\).
This gives a full-order congruence on the ordinary block. The
first lattice lemma gives the required intersection.

For even \(d\), first apply this argument with the dyadic
character removed, leaving \(q\) ramified. Apply the same
\(R_\psi\) of the second lemma to both factors. It preserves the
order of every element of the common marked torsion, so the two
target subgroups coincide at the required precision. We used
a complex map to compare geometric subgroups. The resulting
equality is between Galois-stable subgroups defined over
\(\mathbb Q\). In either case agreement through \(D+1\) would
give an isomorphism of the two Galois representations modulo
\(2^{D+1}\), impossible by the mutual depth theorem.

We give the model check explicitly. On each \(B_i\) the marked
place is isolated integrally by the good Hecke algebra. Indeed any
other embedding of the **same orbit** with the same residual good
traces would untwist to one at level \(431q\). By Chebotarev it
would match all good odd traces there, even at any discarded good
primes, and the original bad signs are rational. Thus the two
normalised reductions \(f,g\) would have identical odd coefficients.
They must also have the same eigenvalue at two. To see this on
\(\Gamma_1(431q)\), write \(U f=f,\ U g=b g\) for the weight-two
operator modulo two. By [Wiese, (2.4), Lemma 2.3 and Proposition 2.4](https://arxiv.org/pdf/1102.2302#page=5)
we have \(h=f+g=F k\) for a weight-one form \(k\), of trivial
diamonds by injectivity of \(F\). With \(H\) the Hasse invariant,
\[
 U h=H k,\qquad U^2h+h=H T_2^{(1)}k=(1+b^2)g .
\]
If \(b\ne1\), first \(g\) and then \(f\) are Hasse multiples.
Hence \(h\) is one too, contrary to the vanishing of every
odd coefficient of \(h\) and the weight-one injectivity on those
coefficients. Now the [one-dimensional sign space](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/newforms.tex)
at the original level leaves only the marked embedding. Hence the
corresponding local summand of the good order on \(B_i\) is
\(\mathbb Z_2\). Its projector and all its reductions preserve
rational and local Kummer images.

The full integer model \(A_i\) and \(B_i\) are rationally isogenous.
Indeed [Darmon–Diamond–Taylor, Theorem 1.22, 1.44–1.49 and Theorem 3.1](sources/darmon-diamond-taylor-fermat.pdf)
give the new decomposition and the rank-two representations.
Their good traces match after twisting, embedding by embedding,
so the rational Tate modules match with coefficient action.
Apply [Faltings, Sätze 3–4](sources/faltings-1983-endlichkeitssaetze.pdf)
to the product. The coefficient-linear Hom space contains an
invertible element after extension to \(\mathbb Q_2\), hence also
over \(\mathbb Q\) by nonvanishing of the determinant.
The marked Tate lattices are homothetic by
residual irreducibility. Normalise a rational quasi-isogeny to
identify those lattices. It can be made integral without losing
this property. Multiply on the full integer side by an integer
of the coefficient field that is a unit at the selected place
and sufficiently divisible at the other dyadic places, then
clear odd denominators. Integrality on Tate modules suffices
since a morphism killing the full \(2^a\)-torsion factors through
multiplication by \(2^a\). Do the same for the inverse, multiplying
on the target this time. The compositions act by units on the
marked parts. Consequently these maps identify the marked Kummer,
Selmer and primary groups, including the orders of the classes.

Finally take \(\phi\) from the actual common subgroup of \(B_0,B_1\).
It differs by at most a unit from the transported matching.
Addition factors through the graph quotient for these models,
which therefore maps onto \(B_0+B_1\). This proves visibility.
The graph quotient need not embed, and this calculation need
not exhaust all classes visible in the larger Jacobian.

In contrast, inside \(J_0(431q)^{(d)}\) the original two embedded
factors still have intersection killed by two, since \(U_q\)
acts by opposite signs. Their sum there cannot give this pairwise
visibility at orders greater than two. This does not exclude
visibility using further factors.
