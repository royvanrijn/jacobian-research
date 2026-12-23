# Atkin–Lehner freeness in a residual Hecke system

A good Hecke operator can test a whole group of involutions at once.
Choose a prime \(l\) where \(T_l\) is invertible on the block and the
involutions have no fixed points at level \(Nl\). The correspondence
for \(T_l\) then makes the block a summand of a free module. This
gives a lower bound even for a level operator whose square-zero shift
has **zero** derivative under every available quadratic twist.

The consequence for [one cyclic factor](HECKE_ONE_CYCLIC_FACTOR.md#which-presentation-occurs)
is that only the largest presentation occurs. For positive discriminants
the argument applies to the full group, including the Fricke involution.
It gives the lower bound in the [two original examples](#two-real-cubics).

## A residual criterion without ordinarity

**Theorem (Residual sign criterion).**
Let \(N\ge5\) be odd squarefree and work in weight two at
\(\Gamma_0(N)\) over a splitting residue field of characteristic
two. Fix the residual system of the good algebra including \(T_2\).
Suppose \(H\) is a subgroup of the level involutions and \(l>3\)
is prime to \(N\), with

\[
 g(X_1(Nl))\ge2,\quad l\equiv3\bmod4,\quad
 (-d/l)=-1\ (1\ne d\in H),\quad \bar a_l\ne0 .
\]

Then the reduced good cusp summand is free over \(k[H]\) and its
characteristic-zero signs on \(H\) have equal dimension. If all
lifts are new at every prime of \(N\), the good and full projectors
coincide and the reduced local algebra is free by multiplication.
Taking coinvariants divides the length by \(|H|\) and preserves type.

*Proof.* The [fine curve argument](#the-action-on-a-fine-curve)
requires only the three geometric conditions. The [trace
construction](#an-equivariant-factorisation-of-a-good-operator)
has a simplification at trivial character. At squarefree level
any good prime \(s\) works in the boundary calculation. The
determinant-\(s\) representatives preserve the gcd of the cusp
denominator with \(N\), hence its cusp. For lower rows
\((c,d),(c',d')\) with the same gcd condition, choose a translation
\(u\) with \(c'd-d'c-uc'c=0\bmod N\) prime by prime. The sum of
the constant multipliers is \(s+1\) as below. Use \(s=l\) after
tracing to level \(N\). The projected composite modulo 2 is
\(T_l^2\), invertible since \(\bar a_l\ne0\). Composing the projected return map with this inverse gives
the left inverse \((T_l^2|_{eS})^{-1}e(T_l-(l+1))\operatorname{Tr}\).
The good projector commutes with the signs. The free summand lifts
integrally by Nakayama and equal ranks, giving sign balance.

Every full ideal above the good ideal has a characteristic-zero lift
by torsion freeness. By newness all \(U_p=-W_p\) reduce to eigenvalue
1 and there is only one full ideal. Coefficient duality and the norm
argument below give algebra freeness and the two identities. An
absolutely irreducible residual representation ramified at all level
primes ensures newness by the conductor argument. The
[Volume I, paper 1, Theorem 2.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/fricke.tex) also
gives a sufficient test for the full group if restriction to the
cyclotomic kernel modulo \(4N\) remains absolutely irreducible.
The cubic application uses the separate diamond calculation with
\(s\equiv1\bmod N\). ∎

**Corollary (A nonbinary residual system at level 67).**
For either root \(\alpha\) of \(X^2+X+1\) in the splitting field
there is one residual system with \(T_7=\alpha\), its reduced
algebra is \(k[u]/(u^2)\) with \(u=U_{67}-1\), and each Fricke
sign occurs once in this class.

*Proof.* The space has dimension five by the index 68, two
cusps and elliptic counts \(0,2\). Level one has no cusp forms of
weight two. The [coefficient checker](hecke-slice-profiles/replay/check_sign_freeness.py)
certifies
\[
 \det(X-T_7)=X^5+2X^4-13X^3-16X^2+31X+22
 \equiv X(X^2+X+1)^2\pmod2 .
\]
For the exact input take \(Q=(x^2+xy+17y^2)^{\oplus2}\) on
\(\Lambda=\mathbb Z^4\). Use \(\Lambda\) and its four neighbours
\(\{x:B_Q(x,v)\equiv0\bmod p\}+\mathbb Z v/p\) for the following pairs.
\[
 (2,(0,1,2,1)),\quad(2,(0,1,1,2)),\quad
 (3,(0,1,1,0)),\quad(5,(0,1,2,11)).
\]
Each restriction and enlargement has index \(p\) by primitivity
and unimodularity at \(p\), and \(p^2\mid Q(v)\). The lattices
retain determinant \(67^2\) and level 67 by local equality at 67
and unimodularity elsewhere. Apply the even-lattice transformation
law in [Rouse, §2](https://arxiv.org/pdf/1802.03437v1). Applying
\(T_2-3\) to their weight-two theta series gives cusp forms by
the boundary calculation. Their first five coefficient rows form
\(R\), and the corresponding rows after \(T_7\) form \(S\).
Counting to 70 gives \(\det R=155648\) and the displayed
polynomial as \(\det(XR-S)/\det R\), computed before reduction.
Since \((-67/7)=-1\) and \(X_1(469)\) covers \(X_1(67)\) of genus
greater than one, each residual summand uses at least two dimensions
by the criterion. Each root has multiplicity two, proving uniqueness
and regular rank one. The faithful group ring map is an isomorphism
by dimension. Neither trace occurs in a natural cubic system. ∎

## Freeness and sign multiplicities

Let \(K_3\) be a cubic field of odd squarefree discriminant
\(D=\pm N\) with complete splitting at 2. Thus \(D\equiv1\bmod8\).
The normal closure has group \(S_3\), with quadratic subfield
\(\mathbb Q(\sqrt D)\). Let \(A\) be the full ordinary weight-two
\(\Gamma_0(N)\) block over \(\mathbb F_2\) for the natural residual
representation. Write \(\mathcal W\) for the elementary abelian group
of divisors of \(N\) under multiplication modulo squares. On this
block \(d\in\mathcal W\) acts by \(W_d\), or equivalently by the
product of the \(U_p\) for \(p\mid d\) in characteristic two.

**Theorem (Freeness for groups of level involutions).**
The block exists and has type \(2M-1\ge3\), with \(M\) the multiplicity
at the corresponding full ideal on \(J_1(N)\). For every subgroup
\(H\le\mathcal W\) subject to
\[
       D>0\quad\text{or}\quad N\notin H ,
\]
\(A\) is free over \(\mathbb F_2[H]\). In particular
\[
 A_H=A/(W_d-1:d\in H),\qquad
 \dim A=|H|\dim A_H,\qquad
 t(A_H)=t(A),\qquad
 \dim A\ge 2M |H|.
\]
Here \(t\) denotes socle dimension. On the characteristic-zero space
of forms in this congruence class, each sign character of \(H\)
occurs \(\dim A/|H|\) times. For negative discriminant this leaves
only a possible dependence on the Fricke sign in the multiplicities
of the full sign patterns.

The sign statement can be written on the full group. If
\(S_{\bar\rho}\) denotes the characteristic-zero space in this
ordinary residual class, count dimensions after scalar extension,
including the field embeddings. Fourier inversion gives
\[
 \dim S_{\bar\rho}[\varepsilon]=\frac{1}{2^{\omega(N)}}
 \begin{cases}
  \dim A & D>0,\\
  \dim A+\varepsilon(N)\operatorname{tr}(W_N\mid S_{\bar\rho}) & D<0 .
 \end{cases}
\]
In particular the multiplicities in the negative case are constant
within each Fricke sign. The totals for the two signs may differ.

[Martin, Proposition 1.4 and Theorem 3.3](https://arxiv.org/pdf/1609.05386)
give exact traces and dimensions for sign subspaces of the full
squarefree newspace, with supplementary hypotheses at 2 and 3
in Theorem 3.3. Here the dimensions are inside **one residual
congruence class**. The modular freeness is additional information.
For instance an integral direct sum of the two sign characters of
an involution has equal sign counts but reduces to a trivial action.

*Proof.* We detail the auxiliary curve, integral maps and the passage
to the local factor. We may enlarge the 2-adic coefficient field
finitely, writing \(\mathcal O\) for its integers and \(k\) for its
residue field. Freeness over a finite group algebra of a 2-group in
characteristic two can be tested after this extension. Indeed the
augmentation ideal is the radical, and the dimensions of the module
and of its coinvariants test whether the minimal free cover is an
isomorphism. The same proof works with right actions.

### The auxiliary prime

Choose a linear functional \(\lambda:\mathcal W\to\mathbb F_2\).
For \(D>0\) take zero. For \(D<0\) take it zero on \(H\) and
1 on \(N\). Choose a prime \(l>3\), \(l\nmid N\), with
\[
 l\equiv3\bmod4,\qquad (p/l)=(-1)^{\lambda(p)}
       \quad(p\mid N),\qquad
 \operatorname{Frob}_l\text{ of order three in }S_3 .
\]
Indeed reciprocity and the Chinese remainder theorem first specify
a unit class modulo \(4N\). It has \((D/l)=1\) for either sign of
\(D\). The intersection of the normal closure with the cyclotomic
field is exactly the quadratic subfield, by abelianisation and the
fundamental discriminant. Thus the automorphisms agree on the
intersection and Chebotarev gives such primes. Consequently
\[
              (-d/l)=-1\quad(1\ne d\in H),\qquad
              \operatorname{tr}\bar\rho(\operatorname{Frob}_l)=1 .
\]
For \(D<0\) the same test at \(d=N\) would contradict splitting
in the quadratic field. This explains the restriction on \(H\).

### The action on a fine curve

Put \(L=Nl\), \(\Delta_R=(\mathbb Z/R)^\times/\{\pm1\}\) for
\(R=N,L\). We use \(X_1(L)\), so no smoothness assertion about
formation of a coarse quotient in characteristic two is needed.
For \(d\mid L\) use matrices
\[
       w_d=\begin{pmatrix}d a& b\\ L c& d e\end{pmatrix},
       \qquad d a e-(L/d)b c=1 .
\]
They act on weight-two forms by the determinant-normalised right
slash action, equivalently by pullback of differentials. We record
some matrix details. Conjugation of a matrix of \(\Gamma_0(L)\)
preserves integrality and the lower-left divisibility by \(L\),
and takes its lower-right entry modulo \(L\) to the same entry
modulo \(L/d\) and its inverse modulo \(d\), by the adjugate formula.
Thus both \(\Gamma_0(L)\) and \(\Gamma_1(L)\) are normalised.
Two choices for \(d\) differ on the left by \(\Gamma_0(L)\).
For \(d,d'\mid L\) the product divided by \(\gcd(d,d')\) is
another such matrix for \(dd'/\gcd(d,d')^2\), as is seen entrywise
at each prime of \(L\). The cosets modulo \(\Gamma_0(L)\) and scalar
matrices are distinct by determinant square classes. The resulting
group acting on \(X_1(L)\) above \(H\) therefore fits in
\[
             1\longrightarrow\Delta_L\longrightarrow
             \widetilde H\longrightarrow H\longrightarrow1 .
\]
Here a matrix acting trivially on the quotient of the upper half
plane is projectively in the defining group, by comparing at a
point outside the fixed sets of the other countably many matrices.

No \(w_d\) for \(1\ne d\in H\) fixes a complex point on \(X_0(L)\).
A fixed point in the upper half plane would give a matrix of the
displayed shape after left multiplication by \(\Gamma_0(L)\)
with trace \(s\) divisible by \(d\) and \(s^2<4d\). Thus \(s=0\),
except that \(d=3\) permits \(s=\pm3\). In the first case the
discriminant is \(-4d\), in the second \(-3\). Each is a nonsquare
modulo \(l\), impossible for a triangular matrix modulo \(l\).
At a cusp a primitive column has its lower entry divisible by a
prime \(p\mid d\) exactly when the transformed primitive column
does not. Indeed \(b,c\) are units at \(p\). If the lower entry
is divisible by \(p\), the new lower entry has valuation exactly one
before removing the common factor \(p\). In the other case the new
upper entry is a unit. The cusp cannot be fixed.

No involution of \(\Delta_L\) fixes a complex point on \(X_1(L)\)
either. A nontrivial elliptic stabiliser in \(\Gamma_0(L)\) of even
projective order would require a trace-zero matrix of determinant
one, impossible modulo \(l\equiv3\bmod4\). A cusp stabiliser has
trace \(\pm2\) after choosing an integral representative of
determinant one fixing a primitive line. Its diagonal entries are
both the same sign modulo every prime of \(L\), hence give the
identity diamond by squarefreeness. A Sylow 2-subgroup \(P\) of
\(\widetilde H\) therefore acts freely on \(X_1(L)\) in characteristic
zero, since a nontrivial stabiliser would contain an involution.

Here are details on reduction of this action. We use the smooth proper
model and Tate cusps of [Conrad, Theorems 3.2.7, 4.2.1, 4.3.6 and 4.3.7](https://math.stanford.edu/~conrad/papers/kmpaper.pdf),
as in the [curve and lattice argument](HECKE_SLICE_PROFILES.md#completeness-for-a-two-prime-family).
Our levels are odd and at least 5 (a nonsquare odd fundamental
discriminant \(1\bmod8\) here has absolute value at least 7).
We can choose \(l\) arbitrarily large, so \(X_1(L)\) has genus
at least two. For instance the map to \(X_1(l)\) is nonconstant
and the latter has genus \((l-5)(l-7)/24\) for prime \(l\ge5\).
This follows from the projective index \((l^2-1)/2\), no elliptic
points and \(l-1\) cusps. The cusps are primitive columns modulo
\(l\) up to upper unipotents and sign, with \((l-1)/2\) orbits
each for zero and nonzero lower entry.

The complex automorphisms are algebraic and defined over a finite
extension of the field of definition of the curve. Indeed the
tricanonical embedding realises its automorphisms as the stabiliser
in a projective linear group. This group is of finite type with
zero tangent space by negative degree of the tangent bundle.
Enlarge \(\mathcal O\) accordingly. By [uniqueness of the stable
model, Stacks Tag 0E97](https://stacks.math.columbia.edu/tag/0E97)
the actions extend, preserving the reduced cusp divisor.
No nonidentity automorphism becomes the identity on the special
fibre. Otherwise successive differences from the identity on the
infinitesimal thickenings would be global vector fields on that fibre,
all zero. Agreement on every thickening implies agreement on the
model, for instance by the intersection theorem in the local rings
at the special fibre and separatedness. Finally the fixed locus
is locally given by one equation from the relative diagonal. If
nonempty only in the special fibre it would contain that entire
irreducible fibre by the principal ideal theorem. Thus \(P\)
acts freely also after reduction, including at the cusps.

### Freeness of the intervening logarithmic spaces

Let \(\mathcal L_R\) be the lattice of differentials on \(X_1(R)\)
with at most simple poles along the cusps, for \(R=L,N\).
These are the weight-two forms integral at infinity. Base change
and the single-cusp expansion test are as in the curve and lattice
argument above. For any intermediate group use the invariants of
this lattice in characteristic zero with integral expansion.
In particular \(\mathcal L_R^0=\mathcal L_R^{\Delta_R}\) corresponds
to \(\Gamma_0(R)\). Reductions of sublattices defined by characteristic-zero
invariants inject in the reduced space by saturation.

On the special fibre the quotient by \(P\) is an étale torsor
by [Stacks Tag 07S7](https://stacks.math.columbia.edu/tag/07S7).
Apply [Köck, Corollary 2.3](sources/koeck-weak-ramification.pdf)
to the nonempty stable cusp set. There are no ramified points.
The logarithmic space \(\mathcal L_L\otimes k\) is projective
and hence free over the local ring \(k[P]\). Lifting a free basis
gives freeness of \(\mathcal L_L\) over \(\mathcal O[P]\).
For regular differentials and a general free action the kernel
of a free cover of the augmentation ideal can be more complicated
than a single trivial summand. Volume I, paper 1, §2 explains this for \(C_2^2\).

Write \(C_R\) for the 2-part of \(\Delta_R\). Then \(C_L\subset P\)
and \(P/C_L=H\). Taking \(C_L\)-invariants of the regular lattice
gives a regular lattice of the quotient by the orbit sums.
Averaging over the odd part of \(\Delta_L\) is an equivariant
projection since that subgroup is characteristic. Hence
\(\mathcal L_L^0\otimes k\) is free over \(k[H]\).
We also need the intermediate lattice
\(\mathcal L_L^1=\mathcal L_L^{\ker(\Delta_L\to\Delta_N)}\),
for \(\Gamma_1(N)\cap\Gamma_0(l)\).
The same argument starting with the restriction to \(C_L\) gives
freeness of \(\mathcal L_L^1\otimes k\) over \(k[C_N]\).
In particular these arguments work when every prime of \(N\)
is \(1\bmod4\). The auxiliary prime has removed the possible
elliptic stabilisers at 2.

### An equivariant factorisation of a good operator

Use either base group \(\Gamma=\Gamma_0(N),\Gamma_1(N)\), with
\(\Gamma'=\Gamma\cap\Gamma_0(l)\). The corresponding upper
lattices are respectively \(\mathcal L_L^0,\mathcal L_L^1\).
Choose \(w_l\) at level \(L\) with diagonal entries congruent to
\(l,1\) modulo \(N\), by taking \(a=c=1,\ le-Nb=1\).
Then \(w_l=\gamma\,\mathrm{diag}(l,1)\) with
\(\gamma\in\Gamma_1(N)\). On the lower forms the first map
\(f\mapsto f|w_l\) has expansion \(l f(q_{\rm exp}^l)\).
For the trace back down, coset representatives for
\(\Gamma'\backslash\Gamma\) are the identity and
\[
           l^{-1} w_l\begin{pmatrix}1&j\\0&l\end{pmatrix},
                      \qquad 0\le j<l .
\]
They lie in \(\Gamma_1(N)\) for the nonidentity list, and their
lower rows give the other \(l\) projective classes modulo \(l\).
Consequently
\[
  \operatorname{Tr}(g)=g+U_l(g|w_l),\qquad
  \operatorname{Tr}(f|w_l)=\langle l\rangle^{-1}T_l f .
\]
Indeed \(U_l\) here selects coefficients at multiples of \(l\),
\(w_l^2/l\) has lower-right entry \(l^{-1}\bmod N\), and the
weight-two formula adds \(l(\langle l\rangle f)(q_{\rm exp}^l)\)
to \(U_l f\) for the good operator at the lower level. This proves
integrality since \(w_l\) extends on \(X_1(L)\) and normalises both
upper groups. The diamond is trivial at \(\Gamma_0\).

For \(\Gamma_0\) these maps commute with \(H\). Representatives
\(w_d\) at level \(L\) also represent the operators at level \(N\)
and normalise both groups, so conjugate the trace representatives
into another set. Upstairs \(w_l,w_d\) commute modulo the level
group and scalars. At \(\Gamma_1\) the same reasoning works for
diamonds of level \(N\) lifted to \(\Gamma_0(L)\), since conjugating
by \(w_l\) leaves their lower-right entry unchanged modulo \(N\).
In particular at \(\Gamma_0\) the lower involutions preserve the
integral expansion lattice by pulling the lower form up unchanged
to level \(L\). The same double-coset argument with any good prime
in place of \(l\) shows that the lower involutions commute with
the good Hecke operators, including \(T_2\), in characteristic zero.

To pass to cusps choose another prime \(s\equiv1\bmod N\) of
residual trace 1 by the same cyclotomic intersection argument.
Postcompose the trace with \(T_s-(s+1)\). This sends the lower
logarithmic lattice to the cusp lattice at either level structure,
by the [cusp residue calculation](HECKE_SLICE_PROFILES.md#completeness-for-a-two-prime-family)
for representatives identity modulo \(N\).

Here is the retraction explicitly. Let \(S\) be the reduced lower
cusp lattice, \(U\) the upper logarithmic space, and \(G\) the group
whose freeness is required. The two applications use these choices.

| Lower group | \(U\) | \(G\) | Projector \(e\) on \(S\) |
|---|---|---|---|
| \(\Gamma_1(N)\) | \(\mathcal L_L^1\otimes k\) | \(C_N\) | Full ordinary residual projector |
| \(\Gamma_0(N)\) | \(\mathcal L_L^0\otimes k\) | \(H\) | Projector for the good ordinary system |

Write \(i(f)=f|w_l\) and \(b=(T_s-(s+1))\operatorname{Tr}\).
The preceding calculations define equivariant maps
\(S\xrightarrow{i}U\xrightarrow{b}S\) after reduction.
For either projector, once equivariance is established below,
\[
   D_e=e b i|_{eS}
    =\big((T_s-(s+1))\langle l\rangle^{-1}T_l\big)|_{eS}
\]
is an automorphism. Both good eigenvalues are 1, the diamond is
invertible, and \(s+1=0\) in \(k\). Nilpotent parts do not affect
invertibility. Consequently \(D_e^{-1} e b\) is a left inverse
to \(i|_{eS}\). This gives \(U=i(eS)\oplus\ker(e b)\).
The earlier free action proved \(U\) free. Its summand is projective
and therefore free over the local ring \(k[G]\). A quotient argument
alone would not suffice, since for instance the augmentation
quotient of \(k[C_2]\) is not free. The argument does not divide
by the even covering degree \(l+1\), and needs no local projector
at the upper level.

### Existence, localisation and the two actions

The representation is absolutely irreducible, induced from the
nontrivial cubic character of the quadratic field, with determinant
1 over \(\mathbb F_2\). At each prime of \(N\) the discriminant
exponent one gives tame transposition inertia, of conductor exponent
one. The conductor is \(N\), and 2 splits completely in the normal
closure. The representation is odd in the determinant convention
in characteristic two, including when complex conjugation is trivial.
By [Wiese, Dihedral Galois representations, Theorem 1](https://arxiv.org/pdf/math/0402163)
it comes from a weight-one Katz cusp eigenform of level \(N\)
with trivial character. At weight two its two images under the
Hasse and Fourier Frobenius maps span an ordinary space with the
same odd eigenvalues and diamonds. In fact the matrix at 2 has
determinant 1 by [Wiese, On Galois representations of weight one,
(2.3)–(2.4)](https://arxiv.org/pdf/1102.2302). We use only this
doubling formula, which allows scalar Frobenius. Weight-two Katz
cusp forms at this fine level are the reduction of the differential
lattice by Proposition 2.2 of the same paper, since \(N>1\). We can work over a finite residue extension throughout.

At \(\Gamma_1(N)\) project onto any resulting full ordinary local
summand. This projection commutes with the diamonds. By the splitting
above the summand is free over \(k[C_N]\). On it the odd diamond
part acts trivially by averaging. Its invariants are therefore the
image of the \(C_N\)-sum and lift to integral trivial-character forms
by lifting a preimage, averaging the odd part and taking this sum.
Conversely all reductions of trivial-character forms are invariant.
The invariant space is nonzero, so there is a corresponding ordinary
summand at \(\Gamma_0(N)\). The maps are Hecke compatible since
the same Hecke operators restrict to the trivial-character lattice.

Here and below localising a reduced cusp lattice means applying the
idempotent for a full system of the finite algebra. The perfect
coefficient pairing identifies this lattice with the dual of the
reduced integral Hecke algebra: the \(T_j\) test all coefficients
under \(a_1\) and integrality is exactly the expansion condition.
If \(R\) is the local algebra upstairs, duality and the invariant
description give \(R_{C_N}\) as the corresponding local algebra
downstairs. The same norm gives \(R_{C_N}\simeq R^{C_N}\) as
\(R\)-modules since the dual of a free regular module is free.
The augmentation ideal is in the maximal ideal, so their socles
are the socle of \(R\). By [Wiese, Multiplicities, Situation 1.1(II),
Corollaries 4.2 and 4.4](https://arxiv.org/pdf/math/0612318)
at weight two and odd level, with the Katz form and scalar Frobenius
just verified, the common type is \(2M-1\ge3\).

For the remaining localisation details apply the [Galois and
ordinary arguments](HECKE_SLICE_PROFILES.md#completeness-for-a-two-prime-family)
to the trivial-character summand. Those arguments use the conductor,
absolute irreducibility, good reduction and ordinarity, independently
of the sign of \(D\). Every characteristic-zero eigensystem with
these residual good traces is new at all primes of \(N\), since a
missing prime would make its residual representation unramified
there. On this new space \(U_p=-W_p\) for \(p\mid N\). Indeed
the same trace formula at \(p\) from \(N\) to \(N/p\) gives
\(\operatorname{Tr}(f|w_p)=f|w_p+U_p f\), and the left side vanishes
by newness (trace is adjoint to inclusion up to normalisation and
\(w_p\) exchanges the two old maps). Thus every level eigenvalue
reduces to 1. At 2 the ordinary unramified quotient has Frobenius
the unit root of \(X^2-a_2 X+2\), reducing to 1 by residual
splitting, so \(a_2\) reduces to 1. Consequently the full residual
system is unique over these good traces and the ordinary condition,
and has residue field \(\mathbb F_2\). Its projector can be taken
in the integral algebra generated by the good operators including
\(T_2\), by lifting the local idempotent over the complete coefficient
ring. In detail the full finite algebra is integral over this good
algebra. Every maximal ideal above the indicated good ideal lifts to
characteristic zero by torsion-freeness, so the preceding argument
makes the fibre a singleton. This gives the same projector and
ensures equivariance under \(H\) even though a bad operator need
not commute with the involution on an old space.

The splitting at \(\Gamma_0(N)\) now makes this cusp summand free
over \(k[H]\). Duality gives the assertion for \(A\). The norm
identifies \(A_H\) with the invariants as \(A\)-modules. Taking
socles proves the type assertion, and a local algebra of type at
least three has length at least its type plus one. Finally lift
a free basis of the cusp summand over the integral local projector.
Nakayama and equal lattice ranks give integral freeness, hence
equal multiplicities of all characters on restriction to \(H\).
In the negative case every nonidentity element other than \(N\)
belongs to such a subgroup, so Fourier inversion on \(\mathcal W\)
leaves just the constant and the Fricke term. ∎

## Two real cubics

**Theorem (Real cubic reconstructions at 4481 and 11321).**
The fields defined by \(x^3-17x-8\) and \(x^3-29x-44\) give the
following complete presentations in the named operators. Both blocks
have length eight, Hilbert function \((1,4,3)\), type three and
multiplicity two. Put \(t=T_2-1\).

* At 4481 put \(a=T_7-1,\ b=T_3,\ c=T_{17}\).
  The relations are
  \[
       ta=tc=b^2=0,\qquad a^2=c^2=bc=t^2,\qquad ac=ab .
  \]
  The three products \(t^2,tb,ab\) form a basis in degree two.
* At 11321 put \(p=T_7-1,\ q=T_{11},\ r=T_{23}\).
  The relations are
  \[
       tp=qr=t^2,\qquad p^2=q^2=r^2=0,\qquad pq=pr=tq+tr .
  \]
  The three products \(t^2,tq,tr\) form a basis in degree two.

*Proof.* The [field checker](hecke-slice-profiles/replay/check_sign_freeness.py)
certifies the prime discriminants, complete splitting at 2 and class
number one. In the formal square-class space modulo the discriminant
the basis is \(-1\) and two fundamental units. Indeed the only extra
valuation bit is at the unramified prime over the level and is removed
by the discriminant. In the order of the three named odd primes and
then the level, the residue-symbol rows computed in the checker are
\[
  (110,011,001,011),\qquad (100,001,011,001).
\]
Each first triple is independent. All rows here and in the local
equations are calculated in the same unit basis within each run.

The [trace-ring cotangent bound and local equations](HECKE_SLICE_PROFILES.md#ordinary-descent-at-2)
apply with the modular inputs just verified. In particular use the
trace-lattice descent and finite flat subquotient proof in
[the two-prime argument](HECKE_SLICE_PROFILES.md#completeness-for-a-two-prime-family).
They only require conductor \(N\), the ordinary weight-two system
and the indicated splitting at 2. At infinity use the real-sign
equation \(e_2(s)=0\), since the normal closure is totally real.
Thus the three formal rows surject onto the odd cotangent space
and, together with \(t\), give a spanning set for the full one.

The checker evaluates the two local bits of each unit at all three
2-adic places, isolates the real roots and tests unit signs there
using rational Sturm intervals, and uses the level row for
\((U_N-1)^2=0\). The span of the resulting quadratic relations
has rank seven and is exactly the span displayed in each case.
Its products by the four variables have rank 20, the dimension of
all cubics. This proves an upper bound of eight on the associated
graded algebra and gives \(\mathfrak m^3=\mathfrak m^4=0\) by Nakayama.
The quadratics are consequently exact on the named lifts.

In both cases \(D>0\). Apply freeness for \(H=\{1,N\}\).
The quotient by \(U_N-1\) has type at least three, hence length
at least four. Thus the original length is at least eight.
Equality proves both the first-order identification and completeness.
In particular the [earlier table comparisons](HECKE_SLICE_PROFILES.md#ordinary-descent-at-2)
are unnecessary for the lower bound. ∎

## Small arithmetic checks

The same checker gives explicit auxiliary choices for the subgroups
used here and in the cyclic-factor proof. It tests irreducibility
of the cubic modulo \(l\) and nonsquareness of every \(-d\) required
for the subgroup. These tests illustrate the prime choice, while
the proof for arbitrary levels uses Chebotarev.

| \(N\) | Prime generators of \(H\) | \(l\) |
|---:|---|---:|
| 4481 | 4481 | 7 |
| 11321 | 11321 | 7 |
| 12599 | 43 | 7 |
| 23991 | 3, 11 | 131 |
| 38519 | 2963 | 7 |

At 23991 the positive discriminantal divisor \(11\cdot727\)
is a nonsquare modulo 3, so the column of 3 is nonzero. Thus 3 can be used as the first
elementary direction and 11 as the next shift. For the negative
fields see the [field data and separate witness check](HECKE_ONE_CYCLIC_FACTOR.md#the-field-tests-and-a-reconstruction-at-38519).

Run from the root with PARI/GP 2.15.4 and Python 3.12.

```sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_sign_freeness.py
```

This is an internal proof and finite computation. The checker verifies
the indicated field data and linear algebra. It does not check the
geometric proof. No independent review or formal verification is claimed.
