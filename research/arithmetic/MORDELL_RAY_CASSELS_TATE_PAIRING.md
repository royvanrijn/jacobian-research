# Cubic ray coordinates and Cassels–Tate pairings in inert-prime twists

This note uses the family, isogeny conventions and exact Selmer calculation
of [MS1](MORDELL_INERT_PRIME_SELMER_MOMENTS.md). Put
\(E_R:y^2=x^3-2R^2\), \(E'_R:y^2=x^3+54R^2\), and
\(S_R=\operatorname{Sel}_\psi(E_R/\mathbf Q)\).
The pairing considered here is the Cassels–Tate pairing on
\(\Sha(E_R)[\psi]\), pulled back to \(S_R\).
It is also the restriction of the full three-Selmer pairing under MS1.

**Result and scope.** There is a complete Kummer basis for every ray space,
a general pairwise variation formula, and an implemented exact full-matrix
evaluator from norm certificates, including the coordinate at 3.
Seven full local-symbol certificates are retained. They give new
nondegenerate matrices at \(R=71\) and \(355\), proving rank zero
and \(\Sha(E_R)[3]\cong(\mathbf Z/3\mathbf Z)^2\).
The explicit 5–23 entry includes its correction at 3 and
holds whenever \(115\mid R\), without a restriction on \(R/115\bmod9\).
There is also an explicit entry between the wild character and the 5-ray
character. The 5–23 entry is nonzero for two thirds
of the allowed moving primes \(q\equiv-1\pmod9\) in \(R=115q\).
More generally, for every \(r\ge1\), one can fix \(2r\) allowed
primes and vary just one further prime to realize every alternating
matrix on the fixed tame coordinates. A nonsingular target gives
infinitely many curves with rational rank at most one and
\(\dim_{\mathbf F_3}\Sha(E_R)[3]\ge2r\) (MCT15–MCT16).
MCT18 gives a quadratic one-prime point construction and four exact
rank-one controls. At every nonsingular target, MCT19 determines the
reduced 3-primary group, the full 3-primary Selmer group and every
finite 3-power Selmer group. MCT20 applies the accepted OpenAI
all-prime converse to identify its unique divisible direction with
rational rank one. Every nonsingular target has analytic and rational
rank one, finite entire \(\Sha\), and
\(\Sha[3^\infty]\cong(\mathbf Z/3)^{2r}\).
MCT21 sums the matrix densities: the nonsingular fixed blocks have
prime density \(\delta_r=\frac1{12}\prod_{j=1}^r(1-3^{-(2j-1)})\).
MCT22 gives the leading term assuming the October low-corank formula.
[MCT23](#two-december-routes-and-the-exact-square) gives a separate
December route and isolates a square after scaling the derivative.
These are densities in the moving prime for fixed
\(r,R_0\). The converse is an accepted external theorem input;
its remaining proof review is separate from that acceptance. The
exact leading-term theorem remains a conditional input.
Complete normalized matrices are obtained below for selected products of
two, three and four allowed primes, including spaces with the wild
coordinate. The cubic local descent has the explicit scalar formula
(24), including in split cubic algebras; direct local certificates
also verify complete tame and wild controls. The full evaluator computes
every off-diagonal entry without a rational-rank or rational-point
oracle. MCT13 proves termination for every admissible parameter,
including the wild coordinate. A useful uniform runtime bound and a
Frobenius-only rule with all pairwise reference constants already
evaluated are not claimed.
These are internal written proofs with an exact algebra checker; no
independent mathematical review or formal verification is claimed.

## Pairing, kernel and literature match

For an isogeny \(\phi:A\to B\), the pairing on
\(\operatorname{Sel}_{\hat\phi}(B)\) has radical equal to the image of
\(\operatorname{Sel}_3(A)\).
[van Beek–Fisher, introduction, diagram preceding (2), and Definition 1.2](https://arxiv.org/pdf/1711.02432v1).
Apply this with \(A=E'_R\), \(B=E_R\), \(\phi=\hat\psi\).
In particular, \(\operatorname{Sel}_{\hat\psi}(E'_R)=0\) does not imply
that the pairing on \(S_R\) vanishes. Its radical is controlled by the
**full** three-Selmer group of \(E'_R\). The kernel theorem concerns this
isogeny-Selmer pairing; it must not be replaced by a same-curve
three-Selmer surjectivity assertion.

The closest directly applicable comparison is
[Koymans–Smith, Proposition 4.1, equations (4.1)–(4.8) and its proof](https://arxiv.org/pdf/2405.09311v1).
Take their \(d=54\). Then \(E_{d,n}=E'_n\), while
\(E_{-27d,n}\cong E_n\) through \((x,y)\mapsto(x/9,y/27)\).
Their coefficient line \(M_{-3d}\) is \(M_{-2}\), the sign line of
\(k=\mathbf Q(\sqrt{-2})\). Their pairing \(\mathrm{CTP}_{54,n}\)
is precisely the pairing needed here, up to fixed isogeny/Weil-pairing
sign conventions. The proof below specializes their cochain comparison
and gives its governing extension explicitly.

[Wu–Zhu, Lemma 6.1, Lemma 6.2 and Corollary 6.3](https://arxiv.org/pdf/2611.29541v1)
give the relevant governing-field construction and explain why inert
moving primes can also contribute central Frobenius coordinates. Their
Theorems A and B concern the Fermat cubic, whose coefficient line is
\(\mu_3\), rather than \(M_{-2}\). Their six-prime construction uses two
moving primes split in \(\mathbf Q(\zeta_3)\), excluded here. Those
theorems are not applied to this family. The argument here is a
specialization of the Koymans–Smith comparison method, not a claim that
this method or governing-field variation is new.

## Coordinates and an exact norm solution

Let \(L=\mathbf Q(s)\), \(s^2=6\). Fix the usual quadratic-descent
identification
\[
 H^1(\mathbf Q,M_{-2})
   \cong \ker\bigl(N:L^\times/L^{\times3}
                         \longrightarrow\mathbf Q^\times/\mathbf Q^{\times3}\bigr).
 \tag{1}
\]
It is obtained by restricting to \(L\), where \(M_{-2}\cong\mu_3\),
and taking the anti-invariant Kummer subspace. Evaluation of a rational
point \((x,y)\in E'_R(\mathbf Q)\) is \([y-3Rs]\).
This is the same forward Kummer map used in
[MH1](MORDELL_SELMER_LARGE_SUPPORT_HEIGHT.md).

Use the following oriented ray characters, specified by their Kummer
representatives in (1):

| Character | Representative \(a_p\) | \(a_p/p\) |
|---|---|---|
| \(\chi_5\) | \(-35+15s\) | \(-7+3s\) |
| \(\chi_{23}\) | \(667+276s\) | \(29+12s\) |
| \(\chi_{53}\) | \(53+159s\) | \(1+3s\) |
| \(\chi_{359}\) | \(-25489+10770s\) | \(-71+30s\) |
| \(\chi_{503}\) | \(9557+6036s\) | \(19+12s\) |

Each last-column norm is \(-p\); hence \(N(a_p)=(-p)^3\), and the
valuations at the two primes over \(p\) are 1 and 2. There is no other
valuation support modulo three. If \(a_p=A+Bs\), then
\(A\equiv\pm1\pmod9\), \(B\equiv0\pmod3\). At 3 the field
\(k\) splits and \(L_3=\mathbf Q_3(\zeta_3)\). Consequently
\(a_p\in\pm(1+\pi^3\mathcal O_{L_3})\), where
\(\pi=\sqrt{-3}\). These are unramified cubic Kummer classes:
substituting \(1+\pi T\) into \(X^3=1+\pi^3 c\) gives
\(T^3-\pi T^2-T=c\), whose reduction has derivative \(-1\) and is
either split or irreducible of degree three over \(\mathbf F_3\).
Thus the corresponding characters of \(k\) are unramified at 3.
The class-number-one ray calculation in MS1 identifies these with the
individual tame ray coordinates. In particular they are independent
whenever their primes divide \(R\), and they are the entire basis if
\(\epsilon_R=0\) and the displayed primes exhaust its support.

Set
\[
 a=-35+15s,\qquad b=667+276s,\qquad r^3=a,
\]
and write
\[
 X(s,r)=\left(-\frac75s-\frac{64}{15}\right)r^2
         +\left(\frac13s+\frac{13}{3}\right)r
         +\frac{14}{3}s-\frac83.
\]
There is an exact norm identity
\[
             N_{L(r)/L}\bigl(X(s,r)\bigr)=b.                \tag{2}
\]
For \(A+Br+Cr^2\) this norm is
\(A^3+aB^3+a^2C^3-3aABC\); substitution verifies (2) directly.
The identity, rather than trust in the norm solver that found it, is
the retained computational input.

## Explicit central symbol

For an allowed prime \(q\notin\{5,23\}\), choose
\(s_q\in\mathbf F_q\) with \(s_q^2=6\), and work in
\(\mathbf F_{q^2}=\mathbf F_q[\zeta]\), \(\zeta^2+\zeta+1=0\).
Both choices exist: \((6/q)=1\) and \(q\equiv2\pmod3\).
Let \(r_q\) be the unique cube root of \(-35+15s_q\) in
\(\mathbf F_q\). Define
\[
 \begin{split}
 T(s,r)&=X(s,\zeta r)X(s,\zeta^2r)^2,\\
 D_q&=T(s_q,r_q)T(-s_q,-5/r_q),\\
 D_q^{(q^2-1)/3}&=\zeta^{\kappa(q)},\qquad
                   \kappa(q)\in\mathbf F_3.              \tag{3}
 \end{split}
\]
All denominators and factors in (3) are nonzero: the only rational
primes in denominators of \(X\) are 3 and 5, and its norm is supported
at 23. The symbol is unchanged on replacing \(s_q\) by \(-s_q\) or
\(\zeta\) by \(\zeta^2\), as also follows from the governing-field
description below. Exact values needed here are
\[
 \kappa(53)=2,\quad \kappa(71)=1,\quad
 \kappa(359)=2,\quad \kappa(503)=0.                       \tag{4}
\]

**Proposition MCT1 (fixed-block formula).** Let \(t\) be a squarefree
product of allowed primes different from 5 and 23, with
\(t\equiv\pm1\pmod9\), including \(t=1\). Put \(R=115t\).
There is one fixed nonzero scalar \(u\in\mathbf F_3^\times\),
independent of \(t\), such that
\[
 3\langle\chi_5,\chi_{23}\rangle_{R}
       =u\left(\sum_{q\mid t}\kappa(q)-\kappa(503)\right).
                                                               \tag{5}
\]
Here \(3\langle\ ,\ \rangle\) means the identification
\(j/3\mapsto j\), not multiplication inside \(\mathbf Q/\mathbf Z\).
Define the normalized pairing \(B_R=u^{-1}3\langle\ ,\ \rangle_R\).
All matrices in this note use this **single common normalization**.
The usual convention differs by at most an overall sign; the remaining
Weil-sign calibration is not asserted to have been computed.

### The governing extension and its descent

Take \(F=L(\zeta)\), \(v^3=b\),
\(\xi=X(s,r)\), and let \(\sigma r=\zeta r\) fix \(F,v\).
Put
\[
 \theta=\sigma\xi(\sigma^2\xi)^2,\qquad
 \tau(s)=-s,\quad\tau(r)=-5/r,\quad\tau(v)=-23/v,
 \quad\tau(\zeta)=\zeta,
 \quad \eta=\theta\tau\theta.
\]
The norm identities \(a\bar a=(-5)^3\), \(b\bar b=(-23)^3\)
make \(\tau\) an involution of \(F(r,v)\).
Let \(\mathcal H=F(r,v,w)\), \(w^3=\eta\).

The radicands \(a,b\) are independent over \(F\) modulo cubes by
their separate valuations at 5 and 23. Thus \([F(r,v):F]=9\).
Equation (2) gives
\[
 \frac{\sigma\theta}{\theta}=\frac{\xi^3}{b},\qquad
 \frac{\sigma\eta}{\eta}
   =\left(\frac{-23\xi}{v^2\tau\sigma^2\xi}\right)^3.
 \tag{6}
\]
Consequently \(\sigma\) extends by
\(\sigma(w)=Aw\), \(A=-23\xi/(v^2\tau\sigma^2\xi)\).
The norm of \(A\) under \(\sigma\) is one. The automorphism
\(\delta(v)=\zeta v\) fixing \(F,r\) extends by \(\delta(w)=w\).
Since \(\delta(A)=\zeta A\), the two extensions have a nontrivial
central commutator. In particular \(\eta\) cannot be a cube in
\(F(r,v)\): otherwise the two commuting automorphisms of that field,
applied to a hypothetical cube root, would give this contradictory
commutator even after multiplying either lift by a cube root of unity.
Thus \(\operatorname{Gal}(\mathcal H/F)\) is the Heisenberg group
\(P\) of order 27 and exponent three, with center generated by
\(z(w)=\zeta w\).

Extend \(\tau\) by \(\tau(w)=w\). Let \(c\) fix \(s,r,v\) and
invert \(\zeta\), and put
\[
 C=(\sigma\xi\,\sigma^2\xi)
       (\tau\sigma\xi\,\tau\sigma^2\xi),\qquad c(w)=C/w.
\]
Indeed \(\eta c(\eta)=C^3\). Both \(\tau\) and \(c\) are
involutions and commute, since \(\tau(C)=c(C)=C\).
Each acts by negation on \(P/Z(P)\) and fixes \(Z(P)\).
Their product acts trivially on this quotient and its center. The
automorphisms of \(P\) acting trivially on both form a group of order
nine (a lift of either quotient generator can only be multiplied by a
central element). This group has odd order, so the involution
\(\tau c\) centralizes \(P\). Therefore
\[
 H=\mathcal H^{\langle\tau c\rangle},\qquad
 \operatorname{Gal}(H/\mathbf Q)=P\rtimes\langle c\rangle,
 \qquad H^{P}=k.                                            \tag{7}
\]
The extension is unramified outside \(2,3,5,23\): this follows from
the norms and denominators of \(a,b,\xi\), and the elementary tame
Kummer ramification criterion outside 3.

The two quotient coordinates in \(P/Z(P)\) are precisely
\(\chi_5,\chi_{23}\). In Heisenberg coordinates there is a cochain
\(h:G_{\mathbf Q}\to\mathbf F_3\), unramified outside those four
primes, with \(dh\) a fixed nonzero multiple of
\(\chi_5\smile\chi_{23}\). One obtains this directly by taking the
central coordinate in the multiplication law
\((x,y,z)(x',y',z')=(x+x',y+y',z+z'+xy')\).
The involution acts by \((x,y,z)\mapsto(-x,-y,z)\).

At an allowed prime \(q\), Frobenius can be conjugated to \(z^j c\):
conjugating by a quotient vector removes its two noncentral
coordinates, since 2 is invertible modulo three. Its square is the
central element \(z^{2j}\). Choosing the roots \(r,v\) in
\(\mathbf F_q\), its action on \(w\) after squaring is exactly the
power in (3). Thus \(\kappa(q)=2j\). This also proves the choice
independence asserted after (3).

### Comparison of twists

Use the reference parameter \(R_0=115\cdot503\). Its entire Selmer
space is generated by rational Kummer classes, as the exact witnesses
below prove, so its pairing is zero.

Put \(a_t=\chi_{3,t/503}\in H^1(\mathbf Q,\mu_3)\). At each of
\(2,3,5,23,\infty\) it is zero: units are cubes at 2, 5 and 23,
and \(t/503\equiv\pm1\pmod9\) at 3. Hence local isomorphisms of
the two cubic twists identify their full local Kummer conditions there.
At every prime dividing \(503t\) outside that fixed set, both
\(\chi_5\) and \(\chi_{23}\) vanish locally. Indeed they are
unramified, and the unramified cohomology of the inert sign line is
\(M_{-2}/(\mathrm{Frob}-1)M_{-2}=0\). Choose embeddings making
their cocycles zero there and use zero local full lifts.

These facts check all local conditions in Koymans–Smith Definition 2.2.
At fixed places the first cocycle is zero; at varying places the two
ray cocycles are zero. Every permuted pairwise cup product is locally
trivial. Outside these places all classes are unramified, and at 3 the
two ray classes are unramified, so their cup product is also zero.

Now apply the proof of their Proposition 4.1, with \(d=54\) and
twists \(115t\), \(115\cdot503\). For a single moving prime this
is exactly its stated specialization with \(m=115\), \(k=1\).
For several moving primes the same proof applies: its only uses of
\(p,q\) are to identify local conditions on the fixed set and use
zero local lifts on the varying set, which were just checked at every
prime of \(503t\). For completeness, the comparison of the two
three-torsion extensions, their equations (4.3)–(4.4), changes the
differential of the global two-cochain by a fixed nonzero scalar times
\(a_t\smile\chi_5\smile\chi_{23}\), since
\((503/t)^2\equiv t/503\) modulo cubes. A primitive for this change
is the corresponding scalar times \(-a_t\smile h\), using
\(d(a_t\smile h)=-a_t\smile dh\).
The ambiguity is a global two-cocycle and has reciprocity sum zero.

The local-lift terms cancel at fixed places. At varying places the
cochain \(h\) is an unramified character, so the local invariant is
its Frobenius value times \(v_q(t/503)\), up to the one common
coefficient/Weil sign. By (7) this value is a fixed nonzero multiple
of \(\kappa(q)\). Summing proves (5). No equality of local symbols
at different primes or unproved finiteness of \(\Sha\) is used.

## Infinite admissible family

**Theorem MCT2.** Among primes satisfying
\[
 q\equiv-1\pmod9,\qquad (-2/q)=-1,
\]
each value of \(\kappa(q)\) occurs with relative natural density
\(1/3\). For the two thirds with \(\kappa(q)\ne0\), the family
\(R=115q\) satisfies
\[
 \operatorname{rank}E_R(\mathbf Q)\le1,\qquad
 \dim_{\mathbf F_3}\Sha(E_R/\mathbf Q)[3]\ge2.              \tag{8}
\]
The four nonzero lines in \(\langle\chi_5,\chi_{23}\rangle\)
have no rational representative at any height.

To prove the density assertion, the commutator subgroup of
\(P\rtimes\langle c\rangle\) contains \(P/Z(P)\), since \(c\)
acts by negation, and contains \(Z(P)\) by commutators within \(P\).
Its maximal abelian subextension is therefore exactly \(k\).
It follows that \(H\cap\mathbf Q(\zeta_9)=\mathbf Q\), since
the only quadratic subfield of \(\mathbf Q(\zeta_9)\) is
\(\mathbf Q(\sqrt{-3})\), different from \(k\).
In the compositum, of degree \(54\cdot6=324\), prescribe
Frobenius in the conjugacy class of \((z^jc,-1\bmod9)\).
For each \(j\) the class has size nine.
[Chebotarev, in Lenstra's Theorem 3.1, pp. 3–4](sources/lenstra-chebotarev-density-notes.pdf), gives rational
prime density \(9/324=1/36\) for each central value, hence total
density \(1/18\) for the nonzero values. These primes are all
allowed. The assertion is infinitude with an exact prime density,
not an inference from the finite symbol controls.

For these curves \(R\equiv2\pmod9\), so MS1 gives
\(\dim S_R=3\). Equation (5), with (4), gives a nondegenerate
two-by-two block, so the alternating pairing has rank two. Rational
Kummer classes lie in its radical. Since \(E_R(\mathbf Q)[3]=0\),
the Kummer exact sequence then gives (8). Every nonzero vector in
that two-dimensional block pairs nontrivially with another vector,
so none is a rational Kummer class. These are genuine global
obstructions, beyond the height cutoff of MH1.

One of these obstructions has the particularly simple plane-cubic model
\[
 C_q:\quad U^3-7U^2V+18UV^2-14V^3+23qW^3=0.             \tag{8a}
\]
For every prime in the nonzero-symbol family, \(C_q\) has points over
every completion of \(\mathbf Q\) and has no rational point. Indeed
the coefficient of \(s\) in
\(a_5(U+Vs)^3\) is
\(15(U^3-7U^2V+18UV^2-14V^3)\). Equation (8a) is therefore the
\(\chi_5\)-covering defined by
\(a_5(U+Vs)^3=(y-3Rs)W^3\), with \(R=115q\).
Its map to \(E'_R\), on \(W\ne0\), has
\(x=-5(U^2-6V^2)/W^2\) and \(y\) the rational coefficient of
\(a_5(U+Vs)^3/W^3\). The norm identity proves the point equation.
There is no rational point at \(W=0\): that would make the nonzero
Kummer class \(a_5\) rational modulo cubes, and its norm condition
would then make it a cube. The binary cubic has discriminant \(-200\),
so the plane cubic is smooth. Local solubility follows from its Selmer
membership; global insolubility follows from the nonzero pairing.
For \(q=53\), this gives the explicit Hasse failure
\[
       U^3-7U^2V+18UV^2-14V^3+1219W^3=0.
\]

More generally a pairing of rank \(2r\) on the MS1 ray space gives
\(\dim\Sha(E_R)[3]\ge2r\) and
\(\operatorname{rank}E_R(\mathbf Q)\le\omega(R)+\epsilon_R-2r\),
without assuming \(\Sha\) finite.

## Complete exact matrices and rational controls

In the ordered bases indicated by the prime factors, the normalized
matrices are
\[
 \begin{array}{c|c|c|c}
 R & \text{basis primes} & B_R & \operatorname{rank}E_R(\mathbf Q)\\ \hline
 115 &(5,23)&0_{2\times2}&2\\
 57845 &(5,23,503)&0_{3\times3}&3\\
 6095 &(5,23,53)&
 \begin{pmatrix}0&2&0\\1&0&1\\0&2&0\end{pmatrix}&1\\
 2188105 &(5,23,53,359)&
 \begin{pmatrix}0&1&1&0\\2&0&1&2\\2&2&0&2\\0&1&1&0\end{pmatrix}&2
 \end{array}                                                \tag{9}
\]
The last two curves have
\(\Sha(E_R)[3]\cong(\mathbf Z/3\mathbf Z)^2\).
These rank and Sha conclusions use (5) plus the exact rational
certificates, not the exploratory PARI rank outputs.

The certificates are points on \(E'_R\). The vector \(v\) in each
row means the exact identity
\[
       y-3Rs=d^3\prod_{p\mid R}a_p^{v_p},                 \tag{10}
\]
with \(d\in L\). All coordinates and cube roots \(d\) are retained
in [the exact input](mordell_ray_pairing_exact.json).

| \(R\) | Point \((x,y)\) on \(E'_R\) | Ray vector |
|---|---|---|
| 115 | \((-5,845)\) | \((2,0)\) |
| 115 | \((-69,621)\) | \((0,1)\) |
| 57845 | \((-1509,421011)\) | \((0,0,1)\) |
| 57845 | \((7545/4,3463155/8)\) | \((2,0,2)\) |
| 57845 | \((11569/4,3621097/8)\) | \((0,2,1)\) |
| 6095 | \((795,50085)\) | \((2,0,1)\) |
| 2188105 | \((-26925,15460335)\) | \((1,0,0,2)\) |
| 2188105 | \((530265/16,1099129635/64)\) | \((2,1,2,0)\) |

For the two zero controls these vectors span the entire ray space.
For 6095, the block entry is \(\kappa(53)=2\); its single radical
vector determines the other entries of an alternating three-by-three
matrix. For 2188105, the block entry is
\(\kappa(53)+\kappa(359)=1\); the two independent radical vectors
uniquely determine the alternating four-by-four matrix. Their rational
dimensions equal the resulting radical dimensions. All these curves
have \(\epsilon_R=0\). There is no assertion that a zero pairing in
general implies rational solubility.

## General coordinates and pairwise variation

Write \(\varepsilon=5+2s\), and denote the wild character by
\(\chi_0=[\varepsilon]\) in (1). The index 0 denotes its conductor
at 3, not a rational prime factor of \(R\).

**Proposition MCT3 (basis for every admissible parameter).** For each
allowed prime \(p\), choose \(\pi_p=A_p+B_ps\) of norm \(-p\),
and choose \(e_p\in\{0,1,2\}\) so that the coefficient of \(s\) in
\[
             a_p=p\pi_p\varepsilon^{e_p}
\]
is divisible by three. The classes \(\chi_p=[a_p]\), for \(p\mid R\),
together with \(\chi_0\) when \(\epsilon_R=1\), are a basis of
\(S_R\). Changing the generator of the same prime ideal changes the
normalized representative only by a cube. Interchanging the two primes
over \(p\) reverses that basis vector.

Here is an existence and uniqueness check. The quadratic field of
discriminant 24 has class number one: Minkowski's bound is
\(\sqrt{24}/2<3\), and its prime ideal of norm 2 is principal,
generated by \(2+s\). Thus a prime over \(p\) has a generator of
norm \(\pm p\). Norm \(+p\) is impossible modulo 3, so the norm is
\(-p\). The units are \(\pm\varepsilon^{\mathbf Z}\): a unit of
norm \(-1\) is impossible modulo 3, and the least positive Pell unit
greater than one is \(5+2s\). If \(p\pi_p=A+Bs\), then
\(A\ne0\pmod3\) and multiplication by \(\varepsilon^e\) changes
\(B\) modulo 3 to \(2^e(B+eA)\). There is exactly one suitable
\(e\pmod3\). Its norm condition then forces \(A\equiv\pm1\pmod9\).
The local argument following (1) proves that this class is unramified
at 3. It has just the one tame ray coordinate at \(p\).
The unit \(\varepsilon\) has no tame support and is ramified at 3:
its linear coefficient is nonzero modulo 3, whereas a unit cube has
linear coefficient divisible by three. MS1 now supplies the stated
dimensions and proves that these independent directions exhaust the
Selmer space. This also specifies the extra wild basis direction.

### Normalizing the pairwise governing field

For any two distinct basis classes \(f,g\), their cup product with
values in the trivial module \(\mathbf F_3\) vanishes globally.
At each allowed tame prime, at least one class is unramified and hence
locally zero in the inert sign line. Away from the support the two
classes are unramified. At 2 they are locally zero. At 3,
\(H^2(\mathbf Q_3,\mathbf F_3)=0\), by local duality and
\(\mu_3(\mathbf Q_3)=0\), even when one class is wild.
Restriction to \(\mathbf Q(\zeta_3)\), the Brauer local–global
injection and corestriction by two therefore prove global vanishing.

In particular there is an exact norm solution
\(N_{L(\sqrt[3]{a_f})/L}\xi=a_g\).
Over \(F=L(\zeta_3)\) this follows from the split cubic symbol algebra.
It descends to \(L\) without a Hasse-norm assumption: if a solution
over \(F\) is \(x\), its norm to \(L(\sqrt[3]{a_f})\) has norm
\(a_g^2\); dividing \(a_g\) by that norm gives a solution of norm
\(a_g\).

If \(N_{L/\mathbf Q}(a_f)=c_f^3\) and
\(N_{L/\mathbf Q}(a_g)=c_g^3\), repeat (6) with
\(\tau r=c_f/r\), \(\tau v=c_g/v\), and
\(A=c_g\xi/(v^2\tau\sigma^2\xi)\). The commutator is the same
for every ordered pair: \(\delta(A)=\zeta A\).
This fixes the relative normalization of all pairwise central symbols;
there is only the one overall Weil sign already present in (5).

A particular norm solution may introduce auxiliary central ramification.
It must be removed before using an unrestricted prime-sum formula.
Outside \(2,3\) and the supports of \(f,g\), inertia is central and
tame. Frobenius raises tame inertia to the rational-prime power, so
nonzero central inertia can occur only at \(\ell\equiv1\pmod3\).
Adding a suitable cubic Dirichlet character of conductor \(\ell\)
to the primitive cochain removes it. Only finitely many such primes
occur. In a residue formula this operation adds the corresponding
cubic character of \(q\); it is not legitimate simply to discard
the auxiliary primes of a norm solution.

For two tame classes one can also make the governing extension
unramified at 3. Their quotient coordinates there factor through the
same unramified cyclic line. An unramified lift to the exponent-three
Heisenberg group exists, and the difference from any given lift on
inertia is an order-three character of \(\mathbf Q_3^\times\).
Its ramified part is one-dimensional. The global cubic character
\(\chi_9\) of conductor 9 spans it, so adding exactly one multiple
of \(\chi_9\) removes this ramification. Explicitly,
\[
 \chi_9(2)=1,\qquad
 \chi_9(n)=\begin{cases}0&n\equiv\pm1\pmod9,\\
                         1&n\equiv\pm2\pmod9,\\
                         2&n\equiv\pm4\pmod9.
           \end{cases}                                      \tag{11}
\]
There is no remaining global-character ambiguity after this normalization:
an order-three rational character unramified outside 2 and the two
allowed primes, and unramified at 3, is unramified everywhere and zero.

Let \(\widetilde\kappa_{p,r}(q)\) be the squared-Frobenius central
coordinate of this normalized field at an allowed \(q\ne p,r\).
At a regular prime of the norm solution it is given by (3), with the
appropriate radicands, norm solution and the Dirichlet corrections just
described. At an exceptional allowed prime, use its local Kummer
representative: its valuation is divisible by three, so divide by a
cube of a uniformizer before applying the residue power. This is a
local computation, not substitution into a denominator that vanishes.

**Proposition MCT4 (general pairwise variation).** In the common
normalization of (5), for two distinct tame coordinates \(p,r\mid R\),
\[
 B_R(\chi_p,\chi_r)
   =B_{pr}(\chi_p,\chi_r)
       +\sum_{q\mid R/(pr)}\widetilde\kappa_{p,r}(q).       \tag{12}
\]
There is no condition on \(R/(pr)\bmod9\), and the formula also
holds when \(\epsilon_R=1\).
For a wild–tame pair \((\chi_0,\chi_p)\), choose any admissible
reference \(R_0\) containing \(p\) with \(\epsilon_{R_0}=1\).
Normalize away auxiliary ramification outside \(2,3,p\), retaining
the necessary ramification at 3. Then, whenever \(p\mid R\) and
\(\epsilon_R=1\),
\[
 B_R(\chi_0,\chi_p)=B_{R_0}(\chi_0,\chi_p)
    +\sum_{q\mid R/p}\kappa_{0,p}(q)
    -\sum_{q\mid R_0/p}\kappa_{0,p}(q).                  \tag{13}
\]
The remaining freedom to add \(\chi_9\) does not change (13), since
\(\chi_9(R/R_0)=0\). The base values in (12) and (13) are genuine
inputs; this proposition does not assume they vanish.

To prove (12), adapt the cochain comparison of MCT1 after normalizing
at 3. The only new point is the lack of a local cube ratio there.
The restrictions of two tame characters to \(G_3\) are proportional.
By alternation one may replace one argument by a linear combination
that is zero on \(G_3\), or interchange arguments if necessary.
The corresponding local full-lift term vanishes for both twists, even
if their local curves are not isomorphic. The primitive changes by a
multiple of the diagonal primitive \(-f^2/2\), whose coboundary is
\(f\smile f\). That primitive is unramified at 3 and zero at the
moving primes where \(f\) is zero. The normalized cochain at 3 is
therefore an unramified character, and it pairs to zero with the
unit twist ratio. All other fixed-place comparisons are by local
cubes, as in MCT1; the remaining terms are exactly (12).
For (13), the twist ratio is already a cube at 3 because both parameters
are \(\pm1\pmod9\), so the original comparison proof applies.
The universal commutator calculation above gives the same scalar in
both formulas. No per-pair sign is fitted from the examples.

### The explicit correction for 5 and 23

**Theorem MCT5 (5–23 entry for every admissible multiple of 115).**
The original norm solution (2) needs exactly the correction
\[
 \widetilde\kappa_{5,23}(q)=\kappa(q)+\chi_9(q),\qquad
 B_R(\chi_5,\chi_{23})=
       \sum_{q\mid R/115}\bigl(\kappa(q)+\chi_9(q)\bigr)
                                                        \tag{14}
\]
for every admissible \(R\) divisible by 115.

There are no auxiliary primes outside \(2,3,5,23\) in (2). Thus
the normalization argument leaves just one unknown coefficient
\(m\in\mathbf F_3\) of \(\chi_9\). A central twist of the
Kummer radicand from \(\eta\) to \(\eta\zeta^m\) changes the
regular-prime residue symbol by
\[
             m(q^2-1)/3=m\chi_9(q)\pmod3.                \tag{15}
\]
The rational-control curve \(R=115\cdot173=19895\) has
\(\epsilon_R=0\). Its three retained rational Kummer vectors,
in the basis \((5,23,173)\), are
\((0,1,2),(1,2,1),(1,2,2)\), which span the whole space.
Its pairing is zero. Since \(\kappa(173)=2\) and
\(\chi_9(173)=1\), formula (12) and the zero base pairing at 115
force \(m=1\). This determines the correction from an exact rational
certificate, independently of all nonzero matrices. It is not a fit
to an assumed rank or a bounded point search. Equations (12) and
(15) prove (14), including parameters with a wild coordinate.

### An explicit wild–tame entry

There is a second small norm identity. Put \(r^3=\varepsilon\) and
\[
 X_0(s,r)=(25s-53)r^2+(10s-28)r-s-28.
\]
Then
\[
           N_{L(r)/L}X_0(s,r)=-35+15s=a_5.               \tag{16}
\]
For allowed \(q\ne5\), define
\[
 T_0(s,r)=X_0(s,\zeta r)X_0(s,\zeta^2r)^2,\qquad
 D_{0,q}=T_0(s_q,r_q)T_0(-s_q,1/r_q),
 \quad r_q^3=5+2s_q,
\]
and let \(D_{0,q}^{(q^2-1)/3}=\zeta^{\kappa_{0,5}(q)}\).
The coefficients are integral and the norm is supported at 5, so
there are no auxiliary or exceptional allowed primes in this formula.
Its governing field is unramified outside \(2,3,5\).

**Theorem MCT6 (wild–5 entry).** For every admissible \(R\) divisible
by 5 with \(\epsilon_R=1\),
\[
 B_R(\chi_0,\chi_5)
       =\sum_{q\mid R/5}\kappa_{0,5}(q)-2.              \tag{17}
\]
Indeed \(\kappa_{0,5}(47)=2\), and the reference curve
\(R_0=235=5\cdot47\) has full rational Kummer span, with vectors
\((2,0,1),(1,2,1),(0,1,2)\) in the basis \((0,5,47)\).
Its pairing is zero. Apply (13). In particular this formula includes
the extra coordinate at 3 without treating it as a tame prime.

## A local-symbol reduction for every matrix entry

Equations (12)–(13) reduce variation to fixed pairwise fields, but
their absolute reference constants still have to be supplied. The
following specialization of van Beek–Fisher gives an alternative
finite local reduction, including every wild entry. It specifies the
remaining lifting data rather than claiming those data have been
computed uniformly.

**Proposition MCT7 (full local reduction).** Let \(R>1\), let
\(a_i\) be the basis of MCT3, put \(\rho^3=R\), and work over
\(L=\mathbf Q(\sqrt6)\). Set \(d=\sqrt{-3}\), and on \(E'_R\)
take
\[
 S=(0,3Rs),\qquad T=(-6\rho^2,3Rsd),\qquad
 \sigma(\rho)=\zeta^2\rho.
\]
Then \(\sigma T=S+T\). For each \(i\), solve
\[
 N_{L(\rho)/L}\xi_i=a_i,\qquad
 b_i=\sigma(\xi_i)^2\sigma^2(\xi_i).                    \tag{18}
\]
Such solutions exist because the classes are Selmer classes, by
van Beek–Fisher Lemma 1.1 and Theorem 2.11.
For each place \(w\) of \(L\), choose
\(P_{i,w}=(X_{i,w},Y_{i,w})\in E'_R(L_w)\) with
\([Y_{i,w}-3Rs]=[a_i]\), avoiding the zeros of the tangent functions.
Put
\[
 t_T(P)=Y+sd\rho X+3Rsd.
\]
The local difference class has a representative
\(c_{i,w}\in L_w(\zeta)^\times/L_w(\zeta)^{\times3}\) whose
restriction to \(L_w(\zeta,\rho)\) is
\[
                    [b_i/t_T(P_{i,w})].                  \tag{19}
\]
If \(\zeta_W\) is the Weil-compatible root in van Beek–Fisher
Lemma 1.3, then the usual \(j/3\mapsto j\) pairing is
\[
 3\langle\chi_i,\chi_j\rangle_{\mathbf Q}
   =2\sum_w [L_w(\zeta):L_w]^{-1}
       \operatorname{Ind}_{\zeta_W}(c_{i,w},a_j)_w
                  \quad\text{in }\mathbf F_3.            \tag{20}
\]
The root \(\zeta_W\) and its relation to the chosen residue-symbol
normalization must be retained; the standard Weil-sign calibration
is still separate. In (20), \(\operatorname{Ind}_{\zeta_W}\) denotes
the exponent in \(\mathbf F_3\), rather than its value divided by
three. The case \(R=1\) has a one-dimensional Selmer
space and zero alternating matrix.

Here (18) is Theorem 2.11 for the reverse isogeny over \(L\), whose
kernel point \(S\) is rational. Its quotient kernel is \(\mu_3\),
and its three-torsion field is \(L(\zeta,\sqrt[3]R)\).
Direct addition verifies the displayed \(\sigma T\); the tangent
slope at \(T\) is \(-sd\rho\), giving \(t_T\).
Definition 1.2 and Lemmas 1.3/2.10 then give the local formula over
\(L\). Restriction to \(L\) multiplies Cassels–Tate values by two,
whose inverse in \(\mathbf F_3\) is also two, giving (20).
There is no division by a degree divisible by three.

The descent in (19) is essential: taking a Hilbert symbol directly
in the cubic extension would multiply its invariant by three and
erase it. Its existence follows from exactness of the local
cohomology sequence. Any ambiguity from restriction to the cubic
extension is a multiple of \([R]\); it pairs trivially with
\(a_j\) because the same local obstruction vanishes for the Selmer
class \(a_j\). Thus (20) is independent of this choice.

Only finitely many finite places are needed: those over \(6R\)
and the rational denominators of the coefficients of the \(\xi_i\)
in the basis \(1,\rho,\rho^2\). Outside them the norm identities
make all conjugates of \(\xi_i\) units, the local full Kummer
conditions are unramified, and the local invariant is zero.
At 3, \(L_3=\mathbf Q_3(\zeta)\), and the local symbol is the
explicit four-dimensional calculation from van Beek–Fisher (9).
With basis \((\lambda,1-\lambda,1-\lambda^2,1-\lambda^3)\),
\(\lambda=1-\zeta_W\), its exponent matrix is
\[
 \begin{pmatrix}
 0&0&0&2\\0&0&1&0\\0&2&0&0\\1&0&0&0
 \end{pmatrix}.                                          \tag{21}
\]
This includes the wild coordinate. Producing the local points and
their coordinates in (21) is still a required computational step.
MCT8 below gives an explicit scalar representative for (19). The
pairwise residue checker does not perform these local computations;
the direct checker below verifies its own retained certificates.

## An explicit scalar for the cubic local descent

The local class in (19) can be computed by arithmetic in its base field.
This is a Hilbert–90 realization of the difference of the two full
Kummer lifts in van Beek–Fisher Definition 1.2 and Theorem 2.11. It
also applies when the local cubic algebra splits. It does not require
restriction of the local invariant to an extension of degree three.

**Proposition MCT8 (explicit local scalar descent).** In MCT7, fix a
place, put \(K=L_w(\zeta)\), and use the cyclic étale algebra
\(D=K[\rho]/(\rho^3-R)\), with \(\sigma\rho=\zeta^2\rho\).
Let \(P=(X,Y)\) be the chosen local point, and choose \(c\in K^\times\)
such that
\[
 \alpha=Y-3Rs=a_i c^3,\qquad u=3Rsd.
\]
Avoid the zeros of \(\alpha\) and \(Y^2+162R^2\). Define
\[
 \begin{split}
 g&=\frac{\alpha+s\zeta\rho X}{X+6\zeta\rho^2},&
 \xi_P&=\sigma^2g=
          \frac{\alpha+s\zeta^2\rho X}{X+6\rho^2},\\
 \theta&=c\xi_i/\xi_P,&
 \gamma_h&=h+\theta\sigma h+
                    \theta\sigma\theta\,\sigma^2h .
 \end{split}                                                   \tag{23}
\]
For at least one \(h\in\{1,\rho,\rho^2\}\), the element
\(\gamma_h\) is a unit of \(D\). For any such choice,
\[
 C_{i,w}=\frac{a_i}{(Y-u)N_{D/K}(\gamma_h)}\in K^\times,
 \qquad
 \frac{b_i}{t_T(P)}=C_{i,w}(\sigma\gamma_h)^3.             \tag{24}
\]
Consequently \([C_{i,w}]\) supplies the class in (19), for tame
and wild coordinates alike.

Here is an algebraic proof, including the normalizing factor in (24).
The secant from \(S\) to \(T\), divided by the vertical line at
\(S+T\), gives \(g\). The curve equation and \(s^2=6,d^2=-3\)
give the exact identities
\[
 N(g)=\alpha,\qquad
 \frac{\sigma t_T(P)}{t_T(P)}=\frac{\alpha}{g^3},\qquad
 g^2\sigma g=\frac{\alpha}{Y-u}\,t_T(P).                 \tag{25}
\]
For example the denominator norm in \(g\) is
\(X^3+216R^2=Y^2+162R^2\). These identities hold in the
coordinate ring after clearing the displayed denominators, so they
hold on every admitted local point. In particular \(N(\xi_P)=\alpha\)
and \(N(\theta)=1\).

The explicit Hilbert–90 sum in (23) satisfies
\(\gamma_h=\theta\sigma\gamma_h\). After extending scalars to a
splitting field, \(\sigma\) cyclically permutes the three components
of \(D\). Since \(\theta\) is a unit, this identity implies that a
nonzero \(\gamma_h\) is a unit. The linear operator
\(h\mapsto\gamma_h\) is nonzero: in the split algebra its matrix has
diagonal entries one. Thus one of the three basis choices is nonzero.
Writing \(\gamma=\gamma_h\), one obtains
\[
 \xi_i=\frac{\xi_P}{c}\frac{\gamma}{\sigma\gamma},
 \qquad
 b_i=\frac{\sigma(\xi_P)^2\sigma^2(\xi_P)}{c^3}
               \frac{(\sigma\gamma)^3}{N\gamma}.
\]
Since \(\sigma\xi_P=g\), the last identity in (25) and
\(\alpha=a_i c^3\) prove (24). In particular the cube factor in
(24) is \((\sigma\gamma)^3\); the matching root \(c\) has already
cancelled. Changing the point, root or Hilbert–90 seed changes no
pairing value, by the same local exactness used in MCT7.

### Computing the wild local coordinates

**Lemma MCT9 (finite cube test at three).** In
\(K=\mathbf Q_3(\zeta)\), let \(\lambda=1-\zeta\) and normalize
\(v(\lambda)=1\). A unit is a cube if and only if it is congruent
to \(1\) or \(-1\) modulo \(\lambda^4\). A nonzero element is a
cube if and only if its valuation is divisible by three and its unit
part has this property, using any fixed uniformizer.

For the necessity, use \(\pi=\sqrt{-3}\), which generates the same
prime ideal as \(\lambda\). Every integral unit is \(a+b\pi\),
with \(a\in\mathbf Z_3^\times,b\in\mathbf Z_3\). Its cube is
\(a^3+(b^3-a^2b)\pi^3\) modulo \(\pi^4\). The second coefficient
is divisible by three, while \(a^3\equiv\pm1\pmod9\).
Conversely, the logarithm and exponential identify
\(1+\lambda^2\mathcal O_K\) with \(\lambda^2\mathcal O_K\),
and cubing with multiplication by 3. Thus every element of
\(1+\lambda^4\mathcal O_K\) is a cube; both signs are cubes.

This gives the coordinates in (21) without a numerical root decision:
remove the valuation modulo three, enumerate the 27 products of the
three unit basis elements, and apply the unit test. Exactly one
product works, by the basis statement preceding (21). Relative
precision strictly greater than four suffices to distinguish the
classes. The checker below requires a larger precision margin and
rejects unresolved valuations. Local matching cube roots are obtained
by the same logarithm argument at 3 and by unit Hensel lifting away
from 3.

### Direct local certificate replay

The separate direct checker uses (23)–(24), without reconstructing
an alternating matrix from rational radical vectors:

```sh
sage -python research/arithmetic/verify_mordell_ray_pairing_local.py
```

Its input is [the direct local certificate](mordell_ray_pairing_local_exact.json).
The original retained cases are \(R=145\), in basis \((0,5,29)\), and
\(R=115\), in basis \((5,23)\). They give, respectively,
\[
 \begin{pmatrix}0&2&1\\1&0&1\\2&2&0\end{pmatrix},
 \qquad 0_{2\times2}.                                      \tag{26}
\]
They test both a split local cubic algebra and a cubic field at 3.
The input also retains \(R=71\), in basis \((0,71)\), with matrix
\(\left(\begin{smallmatrix}0&1\\2&0\end{smallmatrix}\right)\).
It cross-checks the new full evaluator below by the explicit scalar
Hilbert–90 descent, using the same exact norm witnesses but different
local arithmetic. Its eight records cover \(3,11,71\).
The input contains exact global norm coefficients and local point
seeds; the checker derives the matching cube roots and scalar classes.
It verifies the norm identities over \(\mathbf Q(\sqrt6)\) before
performing local arithmetic. The three identities in (25) are also
checked by exact polynomial reduction for symbolic \(X,Y,\rho\),
subject to the curve and quadratic relations. This is not interpolation
from a finite set of curves.

The global norm solutions for 145 were found using PARI `rnfisnorm`
with an auxiliary prime search and then checked exactly; the solver's
completeness is not used. The norm solutions for 115 can be recovered
from its retained rational point identities using \(\xi_P\) and the
quadratic norm down to \(L(\rho)\). Those points supply inputs to the
global lift, rather than any entries or ranks of the resulting matrix.

For each row the checker covers both places at every split prime of
\(L\), and the unique place at a nonsplit prime, over all primes
dividing \(3R\) or a norm-coefficient denominator. At 2 all columns
are locally zero by MS1, so this place contributes zero. The real
places have no odd-order Brauer invariant. For 145 the retained
rational primes are \(3,5,17,19,29,43\), with twenty local records.
For 115 they are \(3,5,23,59,114259\), with thirteen local records.
The auxiliary primes are part of the proof support. For example, the
row for \(\chi_0\) at 145 has local symbol vector \((1,2,2)\) at 3
and \((2,2,0)\) at 17, each with weight 2 in (20); together they give
the first row \((0,2,1)\). Omitting 17 would even give a nonzero
diagonal entry.

Internal replay uses SageMath 10.9 with 240 digits of rational-prime
precision, exact global coefficients and capped-relative local
arithmetic. Scalar and matching-root checks require more than twelve
uniformizer digits of relative accuracy, and the unit-class decision
requires strictly more than four. Unresolved valuations or a precision
failure abort the replay. Corrupting an exact norm or removing an
auxiliary place is rejected. The local comparison, reciprocity and
the interpretation as a Cassels–Tate pairing remain the written inputs
in MCT7–MCT9; this is internal computational replay, not formal
verification or independent mathematical review.

The direct checker accepts other admissible parameters with exact norm
coefficients and local point seeds in the same format. Its `--generate`
mode fills local records from supplied global norms by a bounded
point search. Exhausting that search proves no insolubility. A
uniformly validated certificate generator from \(R\) alone, including
the global norm search, is not supplied by the two retained examples.

## Exact controls beyond the original congruence class

The retained input now also gives the following complete normalized
matrices. A basis index 0 denotes \(\chi_0\).
\[
 \begin{array}{c|c|c}
 R&\text{basis}&B_R\\\hline
 19895&(5,23,173)&0_{3\times3}\\
 235&(0,5,47)&0_{3\times3}\\
 3335&(5,23,29)&\begin{pmatrix}0&1&1\\2&0&2\\2&1&0\end{pmatrix}\\
 145&(0,5,29)&\begin{pmatrix}0&2&1\\1&0&1\\2&2&0\end{pmatrix}\\
 27485&(5,23,239,0)&
 \begin{pmatrix}0&1&2&0\\2&0&1&2\\1&2&0&1\\0&1&2&0\end{pmatrix}\\
 33695&(5,23,293,0)&
 \begin{pmatrix}0&2&1&1\\1&0&2&1\\2&1&0&1\\2&2&2&0\end{pmatrix}
 \end{array}                                             \tag{22}
\]
The first two are rational controls of full Selmer dimension three.
The other four have pairing rank two; their rational Kummer dimensions
are respectively 1,1,2,2, giving those exact rational ranks and
\(\dim\Sha(E_R)[3]=2\). In the last two matrices both (14) and
(17) are checked. For \(R=33695\) both corresponding entries are
nonzero, so this checks their relative normalization rather than
only agreement on a zero entry.

For example \(a_{29}=145+87s\), \(a_{47}=-611+282s\),
\(a_{173}=24047+9861s\), \(a_{239}=-5975+2868s\), and
\(a_{293}=-23147+9669s\). All twenty rational Kummer identities,
including those that determine the two reference zero matrices,
are given as exact point/vector/cube-root certificates in the input.
The calibration uses the full rational span at 19895. The other new
matrices follow from the formulas and their own rational radical
vectors; no analytic rank assumption is used.

## Exact full-matrix evaluation from norm certificates

The scalar formula (24) supplies a general local descent. For this
particular family one can also evaluate the full matrix using exact
number-field local cube tests, with only nine candidate classes at 3.
This second route supplies an automatic, bounded norm-search front end
and avoids fitting any entry from a rational radical vector.

**Theorem MCT10 (full-matrix certificate rule).** Let \(R>1\) be
admissible and let \(a_i\) be the complete basis of MCT3. Given exact
norm witnesses \(\xi_i\) in (18), the finite rules (27)–(30) below
compute all off-diagonal entries, including every wild entry, up to
one common global Weil normalization. Diagonals are zero by
alternation. All candidate-class searches are exhaustive, and all
required prime contributions are included. The implementation checks
skew symmetry after computing both directions separately.

### A global lift that descends to the rational curve

Let \(F=L(\zeta)\), \(M=F(\rho)\), and let \(\tau\) fix
\(\rho,\zeta\) and send \(s\) to \(-s\). Starting with (18), put
\[
                 \beta_i=\left(\frac{b_i}{\tau b_i}\right)^2.
                                                               \tag{27}
\]
This averaging step permits using just one place of \(F\) over each
rational prime. It cannot be omitted for an arbitrary \(L\)-lift.
Indeed \(\tau S=-S\), \(\tau T=-T\), so the conjugate cohomology
class has coordinates \(((\tau a_i)^{-1},(\tau b_i)^{-1})\).
Twice the sum of the original class and its conjugate has second
coordinate (27) and first coordinate \((a_i/\tau a_i)^2\).
Since \(a_i\tau a_i=c_i^3\) for rational \(c_i\), this first
coordinate is \(a_i\) modulo cubes. The average is invariant under
\(\operatorname{Gal}(L/\mathbf Q)\). Inflation–restriction, whose
order-two cohomology vanishes on these three-torsion modules, therefore
descends it to a global full-three-torsion lift over \(\mathbf Q\).
Local invariants can now be computed at any chosen place of \(F\)
and divided by its local degree over \(\mathbf Q_p\), as in
van Beek–Fisher Lemma 1.3. This explains why the two conjugate places
of \(L\) no longer have to be summed separately.

### The coordinate at 3 reduces to a three- or nine-class test

Choose the place of \(F\) above 3 where
\(sd/3=\sqrt{-2}\equiv4\pmod9\). Its completion is
\(K_3=\mathbf Q_3(\zeta)\), of degree two over \(\mathbf Q_3\).
With \(\lambda=1-\zeta\) and \(\eta_3=1-\lambda^3\), there are
unique \((\alpha_j,\upsilon_j)\in\mathbf F_3^2\) with
\[
                     [a_j]=[\zeta]^{\alpha_j}[\eta_3]^{\upsilon_j}.
\]
The norm-one subspace is the anti-invariant Kummer subspace. Its two
basis classes are \(\zeta,\eta_3\); the implementation also checks
existence and uniqueness by all nine local cube tests. For a tame
class \(\alpha_j=0\).

Choose a local rational point \(P_i\) with forward class \(a_i\)
and form \(D_i=\beta_i/t_T(P_i)\). If the class is locally zero,
take \(P_i=O\) and the tangent class is 1. Since the rational kernel
of the reverse isogeny over \(\mathbf Q_3\) is of cyclotomic type,
the descended difference class comes from
\(\mathbf Q_3^\times/\mathbf Q_3^{\times3}\), with basis 3 and 4.

If \(\epsilon_R=1\), there is a cube root of \(R\) in
\(\mathbf Q_3\). Hence \(M\) splits locally over \(K_3\), and
there are unique \(e_i,f_i\in\mathbf F_3\) such that
\(D_i/(3^{e_i}4^{f_i})\) is a cube in \(K_3\). All nine tests
are made. Thus the cubic descent that appears in (19) requires no
extension-field root search in precisely the case with a wild
coordinate.

If \(\epsilon_R=0\), the extension \(K_3(\rho)/K_3\) is cubic.
The restriction kernel on \(K_3^\times/K_3^{\times3}\) is generated
by \([R]\), which spans the rational unit direction \([4]\).
There is therefore a unique \(e_i\) such that \(D_i/3^{e_i}\) is
a cube in that cubic completion. Only three tests are needed. Put
\(f_i=0\); all columns are tame, so the omitted unit direction
annihilates them. In both cases the contribution over \(\mathbf Q_3\) is
\[
       \ell_{ij}(3)=2\bigl(e_i\upsilon_j+2f_i\alpha_j\bigr)
                      \quad(i\ne j).                      \tag{28}
\]
To see this directly from (21), use
\([3]=[\lambda]^2[\zeta]^2\) and
\([4]=[1-\lambda^2][\eta_3]\). The Hilbert exponent is
\(e_i\upsilon_j+2f_i\alpha_j\), and the local restriction degree
is two. The checker verifies these two basis identities by local
cube tests as well.

Local point seeds do not require a global rational point search.
One unramified generator is
\(P_u=(1,\sqrt{1+54R^2})\), choosing the root congruent to 1
modulo 3. If \(\epsilon_R=1\), a complementary generator is
\(P_w=(3,9\sqrt{(1+2R^2)/3})\). The radicand in the second root
is \(1\pmod3\). After removing a cube, its Kummer value has a
nonzero linear coefficient modulo 3, so it is ramified; the first
point gives a nonzero unramified class. Thus
\(mP_u+nP_w\), \(m,n\in\{0,1,-1\}\), supplies all nine local
classes. Without the wild coordinate use \(O,\pm P_u\).

The implementation retains rational approximations \((X,Y_0)\).
For \(h=v_3(Y_0^2-X^3-54R^2)-v_3(Y_0)\), it requires the strict
Hensel hypothesis \(v_3(Y_0^2-X^3-54R^2)>2v_3(Y_0)\).
It also verifies that the matching Kummer value and every tangent or
norm-factor evaluation is stable modulo a cube. A relative error of
valuation strictly greater than \(2v(3)\) is sufficient, by Hensel
applied to \(Z^3-u\) at 1. This is an exact integer-valuation bound,
not agreement between two numerical precision settings. A failed
bound in verification is rejected. Generation doubles precision and
uses the finite point enlargement proved in MCT13 below.

### Tame and auxiliary contributions

At an allowed prime \(q\mid R\), an off-diagonal second argument
is locally zero unless it is \(\chi_q\). If \(j\) indexes
\(\chi_q\) and \(i\ne j\), the first argument is locally zero,
so use \(P_i=O\). Let \(\mathfrak P\) be a prime of \(M\) above
a chosen prime \(\mathfrak q\) of \(F\) over \(q\), and normalize
\(v_{\mathfrak P}(\rho)=1\). The value
\(v=v_{\mathfrak P}(\beta_i)\) is divisible by three. The removed
factor \(\rho^v\) is therefore a cube. Its residue-field exponent gives
\[
 \ell_{ij}(q)=2v_{\mathfrak q}(a_j)
   \operatorname{Ind}_{\zeta}
       \overline{(\beta_i/\rho^v)}^{(q^2-1)/3}.           \tag{29}
\]
The residue field is \(\mathbf F_{q^2}\). The descended local
kernel class is unramified, since an order-three character of
\(\mathbf Q_q^\times\) cannot ramify for \(q\equiv2\pmod3\).
This proves that its unit residue gives the needed symbol. A wild
second argument is locally zero at every such \(q\).

For an auxiliary rational prime \(q\nmid6R\), the curve has good
reduction and all local point lifts are unramified. Their contribution
to the ramified coordinate of the discrepancy is zero. The extension
\(M/F\) is also unramified there. Let
\(\nu_i=v_{\mathfrak P}(\beta_i)\bmod3\),
\(f_q=[F_{\mathfrak q}:\mathbf Q_q]\in\{1,2\}\), and put
\[
 \gamma_j=\operatorname{Ind}_{\zeta}
            \overline{a_j}^{(q^{f_q}-1)/3},\qquad
       \ell_{ij}(q)=-f_q^{-1}\nu_i\gamma_j.               \tag{30}
\]
The residue power in (30) must be taken in \(F\), not in a degree-three
unramified extension, which would erase the unramified cubic class.
Formula (30) is the tame Hilbert-symbol formula with the two factors
interchanged. Its sign is essential.

The auxiliary set consists of all prime divisors of all denominators
of the \(\xi_i\) coefficients, with \(2,3\) and the primes of
\(R\) handled separately. The certificate retains and verifies a
complete prime factorization of each denominator. Outside this set,
\(N\xi_i=a_i\) makes the norm factors units and the invariant is
zero. The place 2 contributes zero by MS1, and the real place has
no odd-primary invariant. Summing (28)–(30) proves MCT10.

### Implementation and retained complete matrices

[The full evaluator](mordell_ray_full_pairing.py) uses exact algebraic
numbers and PARI's exact local power test, documented in
[the retained official function catalogue](sources/pari-general-number-fields-local-powers.html)
under `nfislocalpower` and `nfmodpr`.
[The certificates](mordell_ray_full_pairing_certificates.json) retain
the norm coefficients, denominator factorizations, rational Hensel
seeds, the cube-root approximation when needed, all local classes at
3 and every local contribution. Verification never invokes a norm
solver. The software pins are SageMath 10.9 and PARI 2.17.3.

```sh
sage -python research/arithmetic/mordell_ray_full_pairing.py \
  --verify research/arithmetic/mordell_ray_full_pairing_certificates.json \
  --compare-controls --self-test
```

The seven retained cases are
\[
 \begin{array}{c|c|c}
 R&\text{basis}&\text{pairing rank}\\\hline
 53&(0,53)&0\\71&(0,71)&2\\115&(5,23)&0\\
 145&(0,5,29)&2\\235&(0,5,47)&0\\
 6095&(5,23,53)&2\\355&(5,71)&2
 \end{array}
\]
The four overlapping complete matrices agree with the earlier controls.
At 71, the two off-diagonal entries receive contributions \((2,2)\)
from 3, \((0,0)\) from 71, and \((2,0)\) from the auxiliary prime
11. Their sum is \((1,2)\). Thus even this smallest new wild example
requires the auxiliary contribution; the local matrix at 3 alone is
not the answer.
The scalar-descent checker also gives the same new matrix at 71,
without the averaging or number-field local-cube route. This is a
cross-check of implementations, not independent mathematical review.
The full evaluator rejects a corrupted norm, an invalid Hensel point,
an omitted auxiliary-prime record, a corrupted output matrix and a
corrupted prime-block witness.

Automatic input generation is available, for example:

```sh
sage -python research/arithmetic/mordell_ray_full_pairing.py \
  --generate 71 --output .scratch/mordell-pairing/full-71.json
```

Each norm-search attempt runs in an isolated process with a timeout.
The generator accepts only exact identities, so no class-group
completeness or GRH assumption used by a search routine enters the
retained theorem. A failed search, precision bound, factorization or
resource limit produces no matrix claim. In exploration, a norm search
at 27485 exhausted its PARI stack and a 45-second attempt at 7685
did not complete; neither is part of the retained full-certificate
coverage. MCT12–MCT13 below supply a prime-block reduction and a terminating
unbounded fallback. They supply no useful uniform runtime bound.

**Corollary MCT11 (two rank-zero curves and explicit Hasse failures).**
The full certificates give
\[
 B_{71}=\begin{pmatrix}0&1\\2&0\end{pmatrix}_{(0,71)},\qquad
 B_{355}=\begin{pmatrix}0&2\\1&0\end{pmatrix}_{(5,71)}.
\]
Consequently, for both parameters,
\[
       \operatorname{rank}E_R(\mathbf Q)=0,\qquad
       \Sha(E_R)[3]\cong(\mathbf Z/3\mathbf Z)^2.
\]
Both ray spaces have dimension two by MS1. Their nondegenerate pairing
leaves no rational Kummer direction, proving the rank assertion; the
Kummer exact sequence gives the stated group. No global point search
or finiteness conjecture for \(\Sha\) is used.
In particular the following smooth plane cubics have points over every
completion of \(\mathbf Q\) and have no rational point:
\[
 \begin{split}
 2U^3+15U^2V+36UV^2+30V^3+213W^3&=0,\\
 U^3-7U^2V+18UV^2-14V^3+71W^3&=0.
 \end{split}                                             \tag{31}
\]
The first is the class \(a_0=5+2s\) at 71; the second is the class
\(a_5=-35+15s\) at 355. They come from the coefficient of \(s\)
in \(a_i(U+Vs)^3=(Y-3Rs)W^3\). Their binary discriminants are
\(-648\) and \(-200\), respectively. Local solubility is Selmer
membership; the nonzero pairing proves global insolubility. As in
(8a), a rational point at infinity would make the nonzero Kummer
class a cube and is also excluded.

## Prime-block norm assembly and a terminating general algorithm

The closest norm reduction in the primary literature is van Beek–Fisher
Theorem 3.1, which applies over every number field. Their Algorithm 3.6
and its iteration bound, Theorem 3.7, are stated over the rationals.
The paragraph following Example 3.10 explicitly leaves termination of
analogues over other number fields unproved. We use the norm-swapping
identity over \(L=\mathbf Q(\sqrt6)\), and supply a different, elementary
termination argument. We claim no extension of their iteration bound.

**Theorem MCT12 (prime-block assembly of every norm row).** Fix an
allowed prime \(p\), the tame representative \(a_p\) of MCT3, and
\(F_p=L[r_p]/(r_p^3-a_p)\). Every allowed prime \(q\), including
\(q=p\), belongs to \(N_{F_p/L}(F_p^\times)\). Consequently the
reverse witness for any admissible \(R\) can be assembled as
\[
 \eta_{p,R}=\prod_{q\mid R}\eta_{p,q},\qquad
 N_{F_p/L}(\eta_{p,q})=q.                                  \tag{32}
\]
The field and the individual prime witnesses depend on \(p,q\),
independently of the other factors of \(R\).

For the wild row put \(F_0=L[r_0]/(r_0^3-a_0)\). For a squarefree
product \(b>1\) of allowed primes,
\[
 b\in N_{F_0/L}(F_0^\times)
       \quad\Longleftrightarrow\quad b\equiv\pm1\pmod9.    \tag{33}
\]
Whenever the wild coordinate occurs, the factors of \(R\) can be
partitioned into blocks \(b\) of at most three primes satisfying
(33). Multiplying their witnesses constructs \(\eta_{0,R}\).

For any row, write \(\eta_{i,R}=A+B r_i+C r_i^2\). The exact
forward witness is
\[
 \xi_{i,R}=
 \frac{AB-C^2a_i-B\rho}{-(B^2-AC)-C\rho},\qquad \rho^3=R,
 \qquad N_{L(\rho)/L}(\xi_{i,R})=a_i.                     \tag{34}
\]
Thus the expensive reverse number field depends on the row rather
than the full parameter. This is an algebraic reduction; it does not
guarantee smaller coefficients or easily factored denominators.

Proof. MS1 and MCT7 give a forward norm witness for the tame class
\(a_p\) at parameter \(p\). The equivalence (i)–(ii) in van
Beek–Fisher Theorem 3.1 therefore makes \(p\) a norm from \(F_p\).
For \(q\ne p\), apply the same argument at the squarefree admissible
parameter \(pq\); the same representative \(a_p\) is a Selmer
class there. Hence \(pq\) is a norm. Dividing the two witnesses makes
\(q\) a norm. Multiplicativity proves (32). No assertion about the
rational rank of either curve is used.

If \(b\equiv\pm1\pmod9\), MS1 includes \(a_0\) at parameter
\(b\); MCT7 and norm swapping give sufficiency in (33). Conversely,
at 3 the completion of \(L\) is \(\mathbf Q_3(\zeta)\).
The class \(a_0\) has a nonzero \([\zeta]\) coordinate, while
\([\eta_3]\) is unramified. A rational 3-adic unit is a power of
\([4]\) modulo cubes. The table (21) gives a nonzero symbol between
\([\zeta]\) and \([4]\), and zero between \([\eta_3]\) and
\([4]\). The cyclic local norm criterion therefore forces \(b\)
to be a rational cube at 3, equivalently \(b\equiv\pm1\pmod9\).
This proves necessity without a global integral-norm assumption.

Let \(\chi_9\) be the cubic character used in (14). Keep each prime
with \(\chi_9(q)=0\) as a singleton, pair as many primes with
characters 1 and 2 as possible, and group the remaining primes into
triples of the same character. Their count is divisible by three
because \(\chi_9(R)=0\). This proves the block bound. Finally,
(34) is the explicit norm swap (22) in van Beek–Fisher, with its
variables interchanged. Substitution, or the cubic norm identity
below, verifies the signs. Its denominator cannot vanish: \(R\) is
not a cube in \(L\), and \(B=C=0\) would imply that \(R=A^3\).
This completes the proof.

**Theorem MCT13 (unrestricted effective full-matrix rule).** For every
admissible \(R>1\), there is a terminating exact-arithmetic algorithm
for its entire ray-basis pairing matrix, including the coordinate at
3 when present, up to the one common Weil normalization in MCT10.
No rank oracle, rational-point oracle, GRH assumption or conjecture
about finiteness of \(\Sha\) is required. No useful uniform runtime
or coefficient-height bound is asserted. The case \(R=1\) is the zero
one-dimensional alternating matrix.

The algorithm first tries bounded norm searches, using MCT12 if
convenient. If these fail, it enumerates positive denominators \(d\)
and six integer coefficients of \(A,B,C\in\mathbf Z[s]\), by
increasing maximum absolute height, until
\[
 A^3+R B^3+R^2C^3-3RABC=a_i d^3.                          \tag{35}
\]
It then takes \(\xi_i=(A+B\rho+C\rho^2)/d\). The norm identity
(35) is checked exactly. Every witness assured by MCT7 has such a
representation after clearing rational denominators; dividing their
common integer gcd gives a primitive tuple in the enumeration.
Each height has finitely many tuples, so the search terminates.
Factoring the finitely many resulting denominators is an effective
finite step; no bound on its cost is needed for this assertion.

For local computation, double the rational 3-adic precision until the
strict Hensel and cube-stability inequalities in MCT10 hold. There is
a small point-selection issue: a fixed representative can lie at a
zero of a tangent function. The following uniform finite enlargement
of the point list removes that issue. Put
\[
 Q=\left(\frac19,\frac1{27}\sqrt{1+54R^2 3^6}\right),
 \qquad \sqrt{1+54R^2 3^6}\equiv1\pmod3.                 \tag{36}
\]
For each of the three or nine seed points in MCT10, try
\(P+3hQ\), \(0\le h\le5\), as precision increases.

Indeed \(Q\) lies in the formal group, with parameter
\(-x/y\) of valuation one. The formal logarithm has that same
valuation (its terms of degree \(n\ge2\) have valuation at least
\(n-v_3(n)>1\)), so \(Q\) is not torsion. All six translates
are distinct, and \(3Q\) has zero isogeny Kummer class because
\([3]\) factors through the isogeny. They therefore preserve the
required local class. Among affine points, Hensel lifting of \(Y\)
only excludes the at most three points with \(Y=0\); the tangent
function excludes only \(T\), since its divisor is \(3T-3O\).
Including \(O\) leaves at most five forbidden points. Also
\(Y-3Rs\ne0\) for a rational affine point, since
\(s\notin\mathbf Q_3\). At least one of the six translates for
each class is consequently usable.

The rational approximations obtained by Hensel roots and addition
converge to those exact points; removable intermediate failures are
skipped. At a usable point the Kummer and tangent values are nonzero,
so their relative errors tend to infinite valuation. Each of the four
norm factors at a local cube root of \(R\) is nonzero, by its
nonzero exact norm. Their error margins also tend to infinity.
Eventually all the strict inequalities exceed \(2v(3)\).
The finite local cube tests then certify the selected classes, rather
than infer them from convergence. For a supplied certificate, a bad
bound is rejected instead of silently increasing its recorded precision.
Finally MCT10 supplies all remaining finite local contributions and
proves that their sum is the required pairing. This proves termination
and correctness for arbitrary finite prime support.

The implementation offers the exhaustive fallback with `--complete`;
its ordinary mode keeps the global searches bounded and reports
incompletion when none succeeds. Local precision is adaptive in both
generation modes. The exhaustive fallback is deliberately simple and
can be prohibitively slow. It closes the existence/termination issue,
while practical scalability and a formula using only Frobenius symbols
remain different obligations. MCT12 also does not identify any of the
individual pairing entries with an additive function of \(R\): it
assembles norm witnesses, and all subsequent local terms still apply.

## A manifestly alternating formula for the entire matrix

**Theorem MCT14 (alternating full-matrix formula and compression).**
Use the complete ordered ray basis of MCT3 and the local data of
MCT10. All vectors below are column vectors over \(\mathbf F_3\).
Put \(\mathbf e=(e_i)\), \(\mathbf f=(f_i)\),
\(\boldsymbol\alpha=(\alpha_j)\),
\(\mathbf v=(\upsilon_j)\). For a tame prime \(q\mid R\), let
\(\mathbf u_q\) be its standard coordinate vector, put
\(t_q=v_{\mathfrak q}(a_q)\bmod3\), and let
\(\boldsymbol\kappa_q\) contain the residue exponents in (29),
with its unused \(q\)-coordinate set to zero. At an auxiliary prime
\(\ell\), let \(\boldsymbol\nu_\ell\),
\(\boldsymbol\gamma_\ell\) and \(d_\ell\in\{1,2\}\) be the
valuation vector, residue vector and local degree in (30). Define
\(u\wedge v=uv^{\mathsf T}-vu^{\mathsf T}\). Then the full matrix is
\[
 \boxed{\displaystyle
 B_R=\mathbf e\wedge\mathbf v
       +2\mathbf f\wedge\boldsymbol\alpha
       +\sum_{q\mid R}t_q\boldsymbol\kappa_q\wedge\mathbf u_q
       +\sum_{\ell\in\mathcal A}d_\ell^{-1}
                   \boldsymbol\nu_\ell\wedge\boldsymbol\gamma_\ell .}
                                                               \tag{37}
\]
Here \(\mathcal A\) is the complete auxiliary denominator-prime set,
excluding \(2,3\) and primes dividing \(R\). The same common Weil
normalization applies to every term. Formula (37) includes the wild
row and column. When the wild coordinate is absent, set
\(\mathbf f=\boldsymbol\alpha=0\).

To prove the formula, form the matrix
\[
 C=2\mathbf e\mathbf v^{\mathsf T}
     +\mathbf f\boldsymbol\alpha^{\mathsf T}
     +2\sum_{q\mid R}t_q\boldsymbol\kappa_q\mathbf u_q^{\mathsf T}
     -\sum_{\ell\in\mathcal A}d_\ell^{-1}
                         \boldsymbol\nu_\ell\boldsymbol\gamma_\ell^{\mathsf T}.
\]
Equations (28)–(30) say precisely that its off-diagonal entries are
those of \(B_R\). Its diagonal need not be computed. Since the
Cassels–Tate form is alternating, \(C-C^{\mathsf T}=2B_R\).
Multiplying by \(2=2^{-1}\) in \(\mathbf F_3\) gives (37),
including the positive sign of the auxiliary wedge. This step uses
alternation of the global sum; an individual local contribution need
not be alternating. In particular, antisymmetrizing the local terms
is justified only as a formula for their full sum.

The formula also permits exact compression before computing the rank.
Choose a matrix \(W\) whose columns form a basis of the span of all
vectors occurring in (37). Express those vectors in this basis and
form the same weighted wedge sum \(J\) in their coordinate space.
Then
\[
             B_R=WJW^{\mathsf T},\qquad
             \operatorname{rank}B_R=\operatorname{rank}J.    \tag{38}
\]
Indeed \(W\) is injective and \(W^{\mathsf T}\) is surjective,
so neither changes the rank of the intervening map \(J\).
This proves (38) without any assumption that the displayed vectors
are independent. It can reduce linear algebra when their span is
small; it does not reduce the number of required local symbols by
itself. If the rank is \(2r\), MS1 and the Kummer exact sequence give
\[
 \dim_{\mathbf F_3}\Sha(E_R)[3]\ge2r,\qquad
 \operatorname{rank}E_R(\mathbf Q)
             \le\omega(R)+\epsilon_R-2r.                  \tag{39}
\]
Every nonzero ray vector outside the radical certifies a genuine
local-to-global failure for its covering.

The full checker independently constructs (37) from the retained local
vectors and compares it with the separately evaluated off-diagonal
entries. It also verifies (38) and both ranks. Thus the formula and
compression are tested on every retained matrix. This does not make
the proof independent of MCT10, and does not replace its auxiliary
terms by a Frobenius-only formula.

### Optimization evidence and practical limits

The retained 145 certificate now uses (32)–(34) for all three rows:
the wild row has the block \(5\cdot29\), and each tame row has the
two singleton prime targets. Its five block witnesses are verified
individually and multiplied before checking (34). Starting generation
at precision 6 triggers an increase to 12, where all strict bounds
pass. The resulting matrix is unchanged from (26) and the separate
scalar-descent calculation. A deliberately corrupted block witness
is rejected by full replay.

For 355, using an auxiliary-prime cutoff 11 in the direct PARI search
instead of the previous cutoff 30 reduces the complete retained case
from about 139 KB to 31 KB in compact JSON. In this internal run,
generation and full local evaluation took about two seconds. The
matrix remains the nondegenerate matrix of MCT11. This is a measured
improvement on that parameter, not a monotonicity theorem about the
cutoff: different cutoffs can give much larger witnesses.

The bounded searches also put denominator factorization inside each
isolated worker, so a difficult denominator is covered by its timeout.
Prime-block generation at 27485 still exceeded a 25-second worker
budget in row 239; the reverse-only alternative exceeded 30 seconds
there. At 7685 the prime-block, direct and reverse alternatives each
exceeded a 15-second worker budget in row 29. Neither run produced a
complete matrix, and neither is claimed as a completed certificate.
They do not contradict MCT13: the exhaustive fallback was not invoked.
The retained seven cases cover prime-block assembly, adaptive precision,
split and nonsplit cubic local algebras at 3, nonzero auxiliary terms,
and both zero and nonzero full matrices. They do not constitute a
performance bound for arbitrary parameters.

## One moving prime and an arbitrarily large fixed block

The pairwise fields in MCT4 can be used simultaneously. Their central
coordinates have no joint relation, even though different pair fields
share character subfields. This is the governing-group argument of
[Wu–Zhu, Lemma 6.1 and its proof, pp. 8–9](sources/wu-zhu-fermat-pairing-2611.29541v1.pdf),
adapted from the coefficient line \(\mu_3\) to \(M_{-2}\).
Here the cup-product vanishing and normalized pair fields are supplied
by the argument preceding MCT4. Wu–Zhu's Fermat-family realization
theorem is not an input.

**Lemma MCT15 (joint tame governing group).** Fix \(n\ge2\) distinct
allowed primes \(p_1,\ldots,p_n\), oriented as in MCT3. Let
\(H_{ij}\) be the normalized tame pair field of MCT4, and let
\(H\) be their compositum. Put
\[
 V=\mathbf F_3^n,\qquad
 Z=\mathbf F_3^{m},\qquad m=\binom n2.
\]
Then \(\operatorname{Gal}(H/\mathbf Q)=P\rtimes\langle c\rangle\),
where \(P=V\times Z\) has multiplication
\[
 (v,z)(v',z')=(v+v',z+z'+(v_i v'_j)_{i<j}),\qquad
 c(v,z)c^{-1}=(-v,z).                                    \tag{40}
\]
The quotient coordinates are the fixed characters. The central
coordinates agree with those of the \(H_{ij}\) up to one common
nonzero rescaling. The maximal abelian subfield of \(H/\mathbf Q\)
is exactly \(k=\mathbf Q(\sqrt{-2})\).

Proof. Choose sign-line cocycles \(f_i\) for the fixed characters,
all zero on one complex conjugation \(c\); a coboundary change
achieves this since 2 is invertible in \(\mathbf F_3\).
The normalized pair constructions give continuous cochains \(h_{ij}\)
with \(dh_{ij}=f_i\smile f_j\), after the common central
normalization. Write \(\epsilon\) for the quadratic character of
\(k\). The cocycle and coboundary identities make
\[
 g\longmapsto
       ((f_i(g))_i,(-h_{ij}(g))_{i<j},\epsilon(g))
\]
a homomorphism to the group in (40) with its indicated involution.
In particular \(h_{ij}(c)=0\), by evaluation at \((c,c)\).
The projections onto the pair groups cut out exactly the normalized
fields \(H_{ij}\); thus its kernel cuts out their compositum.
Auxiliary-ramification corrections change individual cochains by
characters and preserve this homomorphism and every commutator.

The restrictions of the \(f_i\) to \(G_k\) are independent:
the \(p_i\)-ray character has nonzero inertia at \(p_i\),
and every other fixed character is unramified there. Hence the image
over \(k\) surjects onto \(V\). Choose any lifts of \(e_i,e_j\)
in that image. Their commutator, computed from (40), is the vector
with sole nonzero central coordinate \(ij\). Central parts of the
lifts do not affect it. These commutators generate all of \(Z\),
so the image over \(k\) is all of \(P\). This proves the asserted
group, rather than assuming the pair fields are linearly disjoint.

Finally \([P,P]=Z\). Commutators with \(c\) project onto
\(V\), since \(c\) acts by negation. Thus
\([\operatorname{Gal}(H/\mathbf Q),\operatorname{Gal}(H/\mathbf Q)]=P\),
and its fixed field is \(k\). This proves the lemma.

**Corollary MCT16 (one moving prime realizes every fixed block).**
For every \(r\ge1\), fix distinct primes
\[
 p_1=5,\qquad p_i\equiv71\pmod{72}\quad(2\le i\le2r),
 \qquad R_0=\prod_{i=1}^{2r}p_i.
\]
For every alternating \(2r\)-by-\(2r\) matrix \(A\) over
\(\mathbf F_3\), there are infinitely many primes
\[
 q\nmid6R_0,\qquad q\equiv-1\pmod9,\qquad (-2/q)=-1
\]
for which the restriction of \(B_{R_0q}\) to the ordered fixed
coordinates \((\chi_{p_1},\ldots,\chi_{p_{2r}})\) is \(A\).
Each target has relative natural density
\(3^{-\binom{2r}{2}}\) among these eligible primes, and density
\(1/(12\cdot3^{\binom{2r}{2}})\) among all rational primes.
For every nonsingular target the resulting curves satisfy
\[
 \operatorname{rank}E_{R_0q}(\mathbf Q)\le1,\qquad
 \dim_{\mathbf F_3}\Sha(E_{R_0q})[3]\ge2r.                \tag{41}
\]

Proof. All fixed primes are allowed; the progression \(71\bmod72\)
contains infinitely many primes by Chebotarev in the cyclotomic
extension. Since \(2r-1\) is odd,
\[
 R_0\equiv5(-1)^{2r-1}=4\pmod9,\qquad
 R_0q\equiv5\pmod9.
\]
Neither parameter has an extra wild coordinate. Put \(n=2r\),
\(m=\binom n2\), and let \(A_0\) be the fixed block at
\(R_0\). Subtracting the two instances of (12) gives
\[
 (B_{R_0q})_{ij}=(A_0)_{ij}
                 +\widetilde\kappa_{p_i,p_j}(q)
                 \qquad(i<j).                            \tag{42}
\]
The entries of \(A_0\) are genuine constants; no vanishing or
prior numerical evaluation is required.

Use \(H\) from MCT15. Every element in the nontrivial coset
\(Pc\) is conjugate to exactly one \(zc\), with \(z\in Z\).
Indeed conjugation by a quotient vector \(w\) translates the
\(V\)-coordinate by \(2w\), so that coordinate can be removed.
The square is then \(2z\in Z\); it is invariant under conjugation
because \(Z\) is central even over \(\mathbf Q\), and determines
\(z\) uniquely. Thus the squared-Frobenius coordinates in (42)
are simultaneously \(\lambda z_{ij}\), for one fixed
\(\lambda\in\mathbf F_3^\times\). This includes multiplication
by 2 from squaring and the common central normalization in MCT4;
it does not require a standard Weil-sign calibration. Choosing
\(\lambda z_{ij}=A_{ij}-(A_0)_{ij}\) prescribes all entries at once.

Since \(H\) has maximal abelian subfield \(k\),
\[
 H\cap\mathbf Q(\zeta_9)=\mathbf Q:
\]
the intersection is abelian over \(\mathbf Q\) and the unique
quadratic subfield of \(\mathbf Q(\zeta_9)\) is
\(\mathbf Q(\sqrt{-3})\), different from \(k\).
In the direct-product Galois group of \(H\mathbf Q(\zeta_9)\),
prescribe the class of \((zc,-1\bmod9)\). Chebotarev supplies
infinitely many primes with this class. Its size is \(3^n\):
the centralizer of \(zc\) in \(P\) is \(Z\), and the full
centralizer has order \(2\cdot3^m\). The compositum has degree
\(12\cdot3^{n+m}\), so the prime density is
\(1/(12\cdot3^m)\). The union over the \(3^m\) central vectors
is precisely the eligible prime set, up to finitely many primes.
This proves both densities and (42) with the prescribed matrix.

Choose, for example, the block diagonal matrix with \(r\) copies
of \(\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\).
The full Selmer space has dimension \(2r+1\) by MS1. Its
alternating pairing has rank at least \(2r\), and hence exactly
\(2r\), with one-dimensional radical. Rational Kummer classes lie
in this radical. MS1 identifies the space with
\(\operatorname{Sel}_3(E_{R_0q})\), and
\(E_{R_0q}(\mathbf Q)[3]=0\): neither isogeny kernel has a
rational nonzero point. The Kummer exact sequence therefore gives
(41), without assuming finiteness of \(\Sha\).

This is a written consequence of MS1, MCT3, MCT4, the joint group
argument and Chebotarev. It requires no large norm certificate or
use of MCT13 to establish existence. It realizes the fixed block;
the row involving \(q\) is not prescribed. MCT19 below sharpens
these bounds to the full primary and every finite 3-power Selmer
group. Rational rank one remains conditional on identifying the
single divisible direction with a rational point.
The governing-group method is adapted from Wu–Zhu; unbounded
\(\Sha[3]\) in other families is already known. The scope here
is this inert-prime family with one moving prime and simultaneous
rank control. This audit is internal written mathematics, without
independent replay, formal verification or external review.

## Rational points in the one-moving-prime family

An explicit rational point would strengthen the nonsingular-target
conclusion to exact rank one. The following construction gives such
points on a quadratic sequence of candidate moving primes. Its prime
values with a nonsingular block remain an infinitude obligation.

### A necessary denominator and the moving coordinate

**Lemma MCT17 (rational-point constraints).** In the family of MCT16,
every finite rational point of \(E_R\) has denominator divisible by
3. Both \(E_R(\mathbf Q)\) and \(E'_R(\mathbf Q)\) have trivial
torsion. If \(W\) is the nonsingular fixed tame block, the rational
Kummer image in \(S_R\) intersects \(W\) only in zero. In
particular, every nonzero rational Kummer class has a nonzero moving
\(q\)-coordinate.

Proof. MS1 makes the dual Kummer class
\([y-R\sqrt{-2}]\) zero for every rational point of \(E_R\).
If such a point were integral at 3, a cube root in
\(\mathbf Q(\sqrt{-2})\) would be integral at both primes over
3: its cube is integral there. Since 3 splits and 2 is a unit,
write this cube root as \(a+b\sqrt{-2}\), with
\(a,b\in\mathbf Z_3\). Comparing the linear coefficient gives,
up to sign,
\[
 R=b(3a^2-2b^2).
\]
Because \(3\nmid R\), \(b\) is a unit. Reduction modulo 9
gives only \(R\in\{1,2,7,8\}\bmod9\), whereas MCT16 has
\(R\equiv5\bmod9\). This contradiction proves the denominator
assertion.

For completeness there is a torsion argument valid for every
admissible \(R\). The primes 11 and 17 never divide \(6R\),
since they are split in \(\mathbf Q(\sqrt{-2})\). The cube map
on either residue field is bijective, so both curves have respectively
12 and 18 points. Injectivity of prime-to-residue-characteristic
torsion under good reduction bounds rational torsion by their gcd, 6.
There is no rational 2-torsion, since the constant coefficient has
2-adic valuation one. There is no rational 3-torsion: the two
isogeny kernels have nonsplit quadratic coefficient lines, and the
image of any rational 3-torsion point under either isogeny would
belong to the other rational kernel. Hence rational torsion is zero.
Finally rational Kummer classes are in the pairing radical. The
intersection of that radical with the nonsingular block \(W\)
is zero, proving the last assertion.

### A quadratic sequence with explicit points

**Proposition MCT18 (quadratic point construction and exact controls).**
Let \(R_0=5C\) be as in MCT16, so \(C\equiv-1\pmod{72}\).
Choose an integer \(a\) with
\[
 a^2\equiv1350\pmod C,\qquad a\equiv\pm1\pmod{18},
 \qquad q=\frac{a^2-1350}{C}>0.                           \tag{43}
\]
Whenever \(q\) is a prime not dividing \(R_0\), it is
\(53\bmod72\), and \(R=R_0q\) is admissible with no wild
coordinate. There are explicit non-torsion points
\[
 Q=(Cq,aCq)\in E'_R(\mathbf Q),\qquad
 P=\left(\frac{a^2+4050}{9},
          \frac{a(a^2-12150)}{27}\right)\in E_R(\mathbf Q).
                                                               \tag{44}
\]
If the fixed block at this \(q\) is nonsingular, then
\[
 \operatorname{rank}E_R(\mathbf Q)=1,\qquad
 \Sha(E_R)[3^\infty]\cong(\mathbf Z/3\mathbf Z)^{2r}.      \tag{45}
\]
No finiteness assumption on \(\Sha\) is needed for this implication.
At every nonsingular member, the full primary and all finite
3-power Selmer groups are given by (50) below.

Proof. Every prime dividing \(C\) satisfies \((6/p)=1\),
so the quadratic congruence in (43) has roots modulo every such
prime. The Chinese remainder theorem combines these with either
class modulo 18. Since \(a\) is odd and \(C\equiv-1\pmod8\),
\(q\equiv5\pmod8\). The congruence at 9 gives
\(q\equiv-1\pmod9\); together these give \(53\bmod72\).
The identity \(a^2=Cq+1350\) verifies the first point in (44).
The normalized dual isogeny is
\[
 \hat\psi(X,Y)=
 \left(\frac{X^3+216R^2}{9X^2},
       \frac{Y(X^3-432R^2)}{27X^3}\right),
\]
and substitution gives the second point. Both are non-torsion by
MCT17. Nonsingularity bounds the rank by one, so it is exactly one.
The Kummer sequence now makes \(\dim\Sha(E_R)[3]=2r\).
The fixed block injects into this space and exhausts it, with
nondegenerate restricted pairing. If an element had order nine,
its nonzero triple would pair trivially with every three-torsion
element, since \(\langle3z,x\rangle=\langle z,3x\rangle=0\).
This is impossible. Every 3-primary element is therefore killed
by three, proving (45). This is the same elementary group argument
as [Wu–Zhu, Lemma 4.1](sources/wu-zhu-fermat-pairing-2611.29541v1.pdf),
with the rank-one lower bound supplied here by (44).

For \(C=71\), take \(a=71t+1\). Then
\[
 q=71t^2+2t-19.                                           \tag{46}
\]
Even \(t\equiv0,2\pmod9\) meet (43). The fixed block can be
tested without generating a full matrix for \(355q\). For
\(s^2=6\), put \(a_5=-35+15s\), \(a_{71}=5183+2130s\),
and \(u^3=a_5\). There is the exact norm certificate
\[
 \begin{split}
 \xi={}&-21058+\tfrac{25765}{3}s
          +(5048-2075s)u
          +(-1197+\tfrac{1520}{3}s)u^2,\\
 &N_{\mathbf Q(s,u)/\mathbf Q(s)}\xi=a_{71}.              \tag{47}
 \end{split}
\]
Its only denominator prime is 3. Its norm and radicand have support
at 71 and 5, so its governing field has no auxiliary ramification
outside \(2,3,5,71\). The possible normalization at 3 changes
the raw symbol only by a multiple of \(\chi_9\), zero for these
moving primes. Let \(\kappa_{5,71}(q)\) be its raw symbol,
computed by (3) with the data in (47). The retained MCT11 reference
has \(B_{355}(\chi_5,\chi_{71})=2\) in these exact orientations.
Thus MCT4 gives
\[
 B_{355q}(\chi_5,\chi_{71})=2+\kappa_{5,71}(q).           \tag{48}
\]

The complete scan over even \(2\le t\le200\) with
\(t\equiv0,2\pmod9\) gives the following prime values:

| \(t\) | \(q\) | \(\kappa_{5,71}(q)\) | Fixed entry |
|---|---|---|---|
| 2 | 269 | 1 | 0 |
| 18 | 23021 | 2 | 1 |
| 72 | 368189 | 2 | 1 |
| 90 | 575261 | 2 | 1 |
| 182 | 2352149 | 2 | 1 |

In particular, \(t=18\) gives \(R=8172455\) and
\[
 P=\left(\frac{1639891}{9},\frac{2076700789}{27}\right),
 \qquad \operatorname{rank}E_R(\mathbf Q)=1,
 \qquad \Sha(E_R)[3^\infty]\cong(\mathbf Z/3\mathbf Z)^2.
\]
The other three nonzero controls have the same rank and group.
For these four curves, (50) also gives every higher Selmer group
with \(r=1\).
The zero control supplies a rational point but this block does
not determine its rank or 3-primary group.
All exact points, the norm, symbols in all four embeddings and
the bounded scan are retained in
[the point certificate](mordell_one_prime_point_certificates.json)
and checked by
[the standard-library verifier](verify_mordell_one_prime_points.py).
Three deliberately corrupted certificates are rejected. This is
an internal replay, not an infinitude argument or independent review.

### The full Selmer group and the remaining infinite step

**Proposition MCT19 (3-primary dichotomy at a nonsingular target).**
For every nonsingular-target curve of MCT16, put
\(\rho=\operatorname{rank}E_R(\mathbf Q)\). Then
\[
 \Sha(E_R)[3^\infty]\cong
    (\mathbf Z/3\mathbf Z)^{2r}
       \oplus(\mathbf Q_3/\mathbf Z_3)^{1-\rho},\qquad
 \operatorname{corank}_{\mathbf Z_3}
             \operatorname{Sel}_{3^\infty}(E_R)=1.        \tag{49}
\]
In particular a non-torsion point, or finiteness of the 3-primary
group, forces (45). Moreover, as abstract groups,
\[
 \begin{split}
 \operatorname{Sel}_{3^\infty}(E_R)
     &\cong\mathbf Q_3/\mathbf Z_3
                  \oplus(\mathbf Z/3\mathbf Z)^{2r},\\
 \operatorname{Sel}_{3^n}(E_R)
     &\cong\mathbf Z/3^n\mathbf Z
                  \oplus(\mathbf Z/3\mathbf Z)^{2r}
                  \qquad(n\ge1).
 \end{split}                                             \tag{50}
\]
These decompositions do not identify the divisible Selmer direction
with a rational point: it can instead map isomorphically onto the
divisible summand of \(\Sha\) in the rank-zero alternative.

Proof. The standard inputs are the finite-plus-divisible structure
of each primary part and the perfect alternating pairing on its
finite reduced quotient. They hold without assuming finiteness of
\(\Sha\): see [Milne, *Arithmetic Duality Theorems*, I,
Remark 6.7, Remark 6.10(b), Theorem 6.13(a), pp. 77, 79, 82](sources/milne-arithmetic-duality-2006.pdf).
The elliptic polarization comes from the rational identity divisor.

Let \(G=\Sha(E_R)[3^\infty]\). The image \(H\) of the
fixed block in \(G[3]\) has dimension \(2r\) and a perfect
restricted pairing. Pairing against \(H\) gives a retraction
\(G\to H\), since every functional on \(H\) is represented
by exactly one element of \(H\). Hence
\(G=H\oplus H^\perp\). The Kummer sequence gives
\(\dim G[3]=2r+1-\rho\), so
\(\dim H^\perp[3]=1-\rho\le1\).
The finite reduced quotient of \(H^\perp\) has a perfect
alternating pairing. A nonzero such finite 3-group needs at least
two generators: its restriction to a cyclic group is zero.
Its three-torsion dimension is at most one, so it is zero.
Thus \(H^\perp\) is divisible of corank \(1-\rho\), proving
the first formula. The full primary Kummer sequence adds \(\rho\)
to this corank, giving the second formula.

For the group assertions (50), write the primary Kummer sequence as
\[
 0\longrightarrow E_R(\mathbf Q)\otimes\mathbf Q_3/\mathbf Z_3
  \longrightarrow\operatorname{Sel}_{3^\infty}(E_R)
  \longrightarrow G\longrightarrow0.
\]
Its left term is \((\mathbf Q_3/\mathbf Z_3)^\rho\), hence
is divisible and therefore injective as an abelian group. The
sequence splits abstractly; substituting (49) gives the first
isomorphism in (50). The absence of rational 3-torsion in MCT16
implies \(E_R(\mathbf Q)[3^\infty]=0\). The coefficient sequence
\[
 0\longrightarrow E_R[3^n]\longrightarrow E_R[3^\infty]
  \xrightarrow{3^n}E_R[3^\infty]\longrightarrow0
\]
therefore identifies \(H^1(\mathbf Q,E_R[3^n])\) with
\(H^1(\mathbf Q,E_R[3^\infty])[3^n]\). Under this identification,
the two Selmer conditions agree: both require that the induced
class in \(H^1(\mathbf Q_v,E_R)\) vanish at every place \(v\).
Consequently the natural map gives
\[
 \operatorname{Sel}_{3^n}(E_R)
    \xrightarrow{\sim}\operatorname{Sel}_{3^\infty}(E_R)[3^n].
\]
Taking \(3^n\)-torsion of the first group in (50) proves the second.
Thus the abstract groups at all higher descent levels are the same
in the rank-one and rank-zero/divisible alternatives.

MCT19 alone leaves open whether the unique divisible direction in
(50) comes from a rational point or divisible \(\Sha\). MCT20
resolves this using the accepted OpenAI all-prime converse: it is
the rational point direction. The source application and remaining
proof-review tasks are recorded below. The point construction
supplies a separate constructive route, which is no longer needed
for the existence of these rank-one families.

* **Point route.** Prove that, for every \(r\), some progression
  of \(a\)'s in (43) gives infinitely many primes for which the
  fixed block is nonsingular, or supply another point construction
  with that property. After restricting \(a\) to a progression,
  (43) is an irreducible quadratic polynomial, with discriminant
  a nonzero square times 6. Infinitely many prime values with the
  required joint Frobenius condition remain an additional obligation
  for this particular point construction.
  Neither ordinary Chebotarev nor a theorem about prime values of
  irreducible binary cubics supplies that assertion. The finite
  controls above show compatibility for \(r=1\); they do not
  establish this infinite step for any \(r\).
* **Converse route.** Apply [OpenAI, *The Selmer converse for
  elliptic curves at every prime*, 7 October 2026, Theorem 1.1,
  p. 3](sources/openai-selmer-converse-every-prime-2026-10-07.pdf)
  at \(p=3\) and full Selmer corank one from (49). There is no
  additional CM, residual-image or reduction hypothesis on the
  original curve. By that accepted theorem, every nonsingular MCT16
  target has analytic and rational rank one, finite \(\Sha\),
  and group (45). Together with MCT16, this gives infinitely many
  such curves for every \(r\ge1\). The audit below distinguishes
  this exact application from acceptance of the new proof.

The Kriz proof audit and partial repair are retained below as a
separate source diagnostic. They are no longer the selected route
to MCT20: repairing them is unnecessary for the accepted all-prime
route. The failures of that printed argument do not refute
the converse, and are not objections to the different OpenAI proof.
MCT20 uses the selected external theorem as an accepted cited input.

## Rank-one families from the accepted external converse

**Corollary MCT20 (exact rank-one families).** For every \(r\ge1\) there
are infinitely many pairwise \(\mathbb Q\)-nonisomorphic curves
\(E_R:y^2=x^3-2R^2\) such that
\[
 \operatorname{rank}E_R(\mathbb Q)
    =\operatorname{ord}_{s=1}L(E_R,s)=1,\qquad
 \#\Sha(E_R)<\infty,\qquad
 \Sha(E_R)[3^\infty]\cong(\mathbb Z/3)^{2r}.
\]
In fact the assertion holds at every nonsingular target of MCT16.
For every such curve and every prime \(\ell\),
\[
 \operatorname{corank}_{\mathbf Z_\ell}
       \operatorname{Sel}_{\ell^\infty}(E_R/\mathbf Q)=1.
\]

Proof. Fix the \(2r\) primes of MCT16 and a nonsingular alternating
target matrix. MCT16 supplies infinitely many eligible primes \(q\).
MCT19 gives full \(3\)-primary Selmer corank one for every resulting
curve. Theorem 1.1 of OpenAI, *The Selmer converse for elliptic
curves at every prime*, 7 October 2026, is used here as an accepted
external theorem. It applies at \(p=3\) directly to this
full Selmer group and gives analytic and rational rank one and
finiteness of the entire Sha. No CM calculation or reduction
condition is needed for this application.
Substitute rank one in (49) to obtain the stated primary group.
For distinct moving primes the coefficient ratio \((q_1/q_2)^2\)
is not a rational sixth power, so these short Weierstrass equations
are pairwise nonisomorphic over \(\mathbb Q\).
Finally, for every prime \(\ell\), the primary Kummer sequence
has Mordell--Weil term of corank one and finite Sha quotient, giving
the displayed all-prime Selmer corank.

The family proof has three necessary inputs: MCT16 (infinitely many
nonsingular targets, using MCT14–MCT15 and MS1), MCT19 (the full
primary structure, using reduced Cassels–Tate duality and Kummer
sequences), and the all-prime converse. MCT17–MCT18 provide a
separate point route and finite controls; MCT20 does not require
prime values of their quadratic polynomial. The standard Weil-sign
calibration does not affect the nonsingularity or corank conclusions.

The retained [Kriz v5 source](sources/kriz-ramified-cm-converse-2002.04767v5.pdf)
states the needed hypothesis in Theorem 1.1 (p. 4) and the rank-one
conclusion in Theorem 10.13 (p. 198). The CM field in this application
is distinct from the governing ray field \(\mathbb Q(\sqrt{-2})\).
Its stated theorem allows the additive ramified prime in this family.
The following source audit is retained for the separate Kriz route;
its unresolved repairs are not prerequisites of the selected route.

| Audit part | Exact location in the retained v5 | Required validation |
|---|---|---|
| Corank-one theorem and application | Theorems 1.1 and 10.13, pp. 4 and 198; MCT19 | Check full-ring CM over the CM field and full Selmer corank, with \(p=3\). The statement/hypothesis match has been inspected internally. |
| Selmer/control comparison | Proposition 10.4, p. 191, (538)–(541); Lemma 10.9, pp. 194–196, (548)–(552) | Restriction over the division field repairs the general cohomology step, retaining the action and twisted coinvariants. The shifted-character comparison remains unproved; see (RC1)–(RC8). |
| Interpolating Kummer condition | Proposition 9.17, (525), p. 185; Proposition 10.5, (542), p. 192; Theorem 10.8, (545), p. 193; Proposition 10.11, pp. 196–197 | The scalar kernel has rank two; its image after augmentation is the desired line. A rank-one lift and shifted-character Tor/cokernel control need separate proofs. The literal (545) contradicts the stated module ranks. |
| Nonzero specialization | Corollary 10.12, pp. 197–198, using Proposition 10.11 and Proposition 10.10, pp. 196–197 | The local algebra implication from (557) follows by Nakayama as below. Its Selmer/control inputs and the other specialization hypotheses remain to be validated. |
| Passage to analytic rank | Theorem 10.13 proof, p. 198: parity, (546), (489)–(490) and (387) | Trace the reciprocity and Heegner-point comparison and all nonzero factors. Check the proof's \(f_0\) branches and any finite-case input where applicable. |
| Upstream main conjecture and reciprocity | Sections 5–10 and Appendix 11, particularly the input Theorem 8.4 | Audit the complete invoked chain at ramified \(3\), including the treatment of primes dividing the CM roots-of-unity order. A review of the terminal implication alone does not complete this task. |

### A cohomology comparison requiring repair in Kriz v5

The statement/hypothesis match is exact, but the inspected proof
contains a specific unjustified cohomology comparison. In
Proposition 10.4(1), p. 191, equation (540) identifies
\[
 H^1(G_K,W(\lambda_E))
     =H^1(G_K^{\rm ab},W(\lambda_E))
\]
before using inversion on \(G_K^{\rm ab}\) to replace \(\lambda_E\)
by \(\lambda_E^{-1}\). Factoring the coefficient character through
the abelianization does not justify this equality: a crossed
homomorphism can be nonzero on the commutator subgroup. The local
argument before (549) in Lemma 10.9, p. 195, repeats this step.
Both displayed passages were checked in the rendered retained PDF.

Here is an explicit diagnostic, including the divisible part.
Let \(A=\mathbb Q_3/\mathbb Z_3\) and
\[
 G=\mathbb Z_3\rtimes\{1,-1\},\qquad
 (x,\epsilon)(y,\eta)=(x+\epsilon y,\epsilon\eta).
\]
Let \((x,\epsilon)\) act on \(A\) as multiplication by \(\epsilon\).
The action factors through \(G^{\rm ab}\cong C_2\), since the
commutators generate \(2\mathbb Z_3=\mathbb Z_3\). Nevertheless
\[
 H^1_{\rm cts}(G,A)\cong A,\qquad
 H^1(G^{\rm ab},A)=0.
\]
Indeed, for every \(a\in A\), the continuous map
\(z_a(x,\epsilon)=xa\) satisfies
\(z_a(gg')=z_a(g)+g z_a(g')\). A coboundary is zero on
\(\mathbb Z_3\), so these classes inject a copy of \(A\).
Every continuous homomorphism \(\mathbb Z_3\to A\) has this form;
after subtracting it, a cocycle factors through \(C_2\), whose
first cohomology vanishes because 2 is invertible on \(A\).
This also proves surjectivity. Thus the omitted contribution can
have positive divisible corank; passing to divisible parts or
rationalized Pontryagin duals does not repair the general inference.

The affected dependency is
Proposition 10.4(3), (539), and Lemma 10.9, (548), used in
Proposition 10.10; Proposition 10.11 and Corollary 10.12 then feed
Theorem 10.13. An acceptable repair must establish the required
global and local comparisons for the actual CM representation
with their Galois actions and Kummer conditions, retaining the
commutator contribution. The diagnostic disproves the general
inference used in the displayed proof, not the stated converse
or the claimed Selmer comparison by another argument. No such
replacement has been validated here.

One terminal algebra step can be supplied separately. Write
\(R=\Lambda_{\mathcal O_{K_p}}[1/p]\),
\(M=X_{\chi_E}(\lambda_E^{-1})/\operatorname{rec}(U_2)\), and let
\(\mathfrak m\) be the specialization ideal at \(\lambda_E^{-2}\),
with residue field \(K_p\). Assuming (557), \(M/\mathfrak m M=0\),
Nakayama gives \(M_{\mathfrak m}=0\). Any height-one prime in the
support of this finitely generated torsion module is consequently
not contained in \(\mathfrak m\), so its characteristic ideal
specializes to a nonzero ideal of \(K_p\). Corollary 8.12 then
gives the required \(\lambda_0(\lambda_E^{-2})\ne0\).
This avoids the assertion on p. 197 that a torsion module must
have zero specialization over a field; for example
\(R/\mathfrak m\) is torsion over \(R\) and specializes to \(K_p\).
This local algebra repair does not supply the cohomology comparisons
needed to establish (557).

### Repair attempt: restriction, Kummer kernels and specialization

The cohomology error has a valid replacement at the original
character. It does not give (539)/(548) at the shifted character.
There is also a separate incompatibility between the scalar Kummer
map and the rank-one kernel used later in the printed proof.

**Restriction with the action retained.** Put
\(K=K_{\rm CM}\), \(F=K_{\mathfrak p}=\mathbb Q_3(\sqrt{-3})\),
\(\mathcal O=\mathcal O_F\), and \(\lambda=\lambda_E\).
Let \(L_\infty=K(E[3^\infty])\), \(G=\operatorname{Gal}(\overline K/K)\),
\(N=\operatorname{Gal}(\overline K/L_\infty)\), and
\(H=G/N=\Delta\times\Gamma\). Here \(\Gamma\cong\mathbb Z_3^2\).
Inflation–restriction gives
\[
 0\longrightarrow H^1(H,W(\lambda))
 \longrightarrow H^1(G,W(\lambda))
 \longrightarrow
 \operatorname{Hom}_{\rm cts}(N^{\rm ab},W(\lambda))^H
 \longrightarrow H^2(H,W(\lambda)).                       \tag{RC1}
\]
This abelianizes \(N\), which acts trivially on the coefficients,
and retains the conjugation action of \(H\). It does not abelianize
\(G\). Choose \(h\in\Gamma\) with \(\lambda(h)\ne1\), and let
\(C_h\cong\mathbb Z_3\) be its closed procyclic subgroup.
Multiplication by \(\lambda(h)-1\) is surjective on \(W(\lambda)\).
Thus \(H^1(C_h,W(\lambda))=0\), while \(H^0(C_h,W(\lambda))\)
is killed by that scalar and all higher cohomology is zero.
Hochschild–Serre for \(C_h\subset H\) then shows that the end
terms in (RC1) are killed by \(\lambda(h)-1\), so their
rationalized Pontryagin duals vanish. The same argument applies
to local restriction with its decomposition group at \(\mathfrak p\).

For a compact module with its action retained, dualizing an
equivariant Hom gives twisted **coinvariants**. In particular,
\(\operatorname{Hom}(M,F/\mathcal O)^H\) is dual to \(M_H\),
not to \(M^H\). Inserting the character means first twisting
\(M\) by \(\lambda^{-1}\). This is the corrected descent
procedure; the local-unit and ramification identifications must
still be made for each specified character and local condition.

**The Kummer quotient that is justified at the base character.**
Write \(B=S'(\lambda)\),
\(A=H^1(K_{\mathfrak p},W(\lambda))\), and let
\(P\subset A\) be the local Kummer image. Put
\(D(M)=\operatorname{Hom}_{\mathcal O}(M,F/\mathcal O)
       \otimes_{\mathcal O}F\).
These Selmer and local groups are cofinitely generated. The
definition of the usual Selmer group is the exact sequence
\[
 0\longrightarrow S(\lambda)\longrightarrow B
       \longrightarrow A/P .
\]
Since \(F/\mathcal O\) is injective as an \(\mathcal O\)-module,
dualizing and then tensoring with \(F\) proves
\[
 D(S(\lambda))\cong
 D(B)\big/\operatorname{im}\bigl(D(A/P)\longrightarrow D(B)\bigr).
                                                               \tag{RC2}
\]
Here \(D(A/P)\) is exactly the annihilator of \(P\) in \(D(A)\).
Consequently this quotient has \(F\)-dimension one when
\(r_3(E/\mathbb Q)=1\), by Shapiro's lemma as in (537).
This uses no finiteness of \(\Sha\) or rational point assumption.
With valid class-field descent identifications, (RC2) is the
corresponding quotient at the augmentation ideal for the
\(\lambda\)-twisted modules. It supplies no identification with
a different character fiber.

**The scalar kernel has rank two, not one.** In the notation
of the retained paper, put
\[
 R=\mathcal O[[\Gamma]][1/3]
   \cong\mathcal O[[T_1,T_2]][1/3],\qquad
 I=(T_1,T_2),\qquad \mathcal U=U^1_{\chi}(\lambda^{-1}).
\]
Proposition 8.3 gives \(\mathcal U\cong R^2\).
Definition 9.12 and the explicit action on p. 188 give a scalar
\(R\)-linear map
\(\delta_E:\mathcal U\to R/I=F\).
Thus \(I\mathcal U\subset D_E:=\ker\delta_E\) and
\(\operatorname{rank}_R D_E=2\), even if \(\delta_E\) were zero.
When it is surjective, choose a basis \(u_1,u_2\) with
\(\delta_E(u_1)=1,\delta_E(u_2)=0\). Then exactly
\[
 D_E=Iu_1\oplus Ru_2,\qquad
 D_E/I\mathcal U=F\overline u_2.                          \tag{RC3}
\]
The line on the right is the local Kummer annihilator. A
rank-one summand \(Ru_2\) can lift this line, but is not \(D_E\).
The equality in Proposition 9.17, (525), p. 185, and the equality
\(U_0=\ker\delta_E\) in Proposition 10.5, (542), p. 192, cannot
hold with these definitions and ranks.

More strongly, let \(\mathcal E\) be the rank-one global-unit
module of Proposition 8.3. If \(\mathcal E\subset D_E\), as
asserted in (544), then \(D_E/\mathcal E\) is a finitely
generated module of rank one. Its support is all of
\(\operatorname{Spec}R\), so Nakayama gives
\[
 (D_E/\mathcal E)\otimes_R R/J\ne0
 \quad\hbox{for every maximal ideal }J.                  \tag{RC4}
\]
Indeed a positive-rank module over a domain has zero annihilator,
and hence cannot vanish after localization at any maximal ideal.
In particular, the vanishing (545) is incompatible with the
literal scalar-kernel definition, independently of the
abelianization error. A repair must change the module used as
the interpolating local condition, with a proved specialization
property; changing the proof of (540) alone cannot suffice.

**The shifted character and the missing Tor term.** Write
\(\lambda=\chi\psi\), with \(\chi\) on \(\Delta\) and \(\psi\)
on \(\Gamma\). For a raw module \(M\), the fiber of
\(M_\chi(\lambda^{-1})\) at
\(J=(\gamma-\psi(\gamma)^{-2})\) has raw \(\Gamma\)-character
\(\psi^{-1}\), retaining \(\Delta\)-character \(\chi\).
It therefore corresponds to
\[
 \rho^\sharp=\chi\psi^{-1},
 \qquad \lambda^{-1}=\chi^{-1}\psi^{-1}.                 \tag{RC5}
\]
Even when these finite characters coincide, the original
\(\lambda\)-fiber is at \(I\), not \(J\). Tate duality pairs
\(F(\lambda)\) with \(F(\epsilon_{\rm cyc}\lambda^{-1})\);
it does not remove the cyclotomic twist. This is explicit in
[Rubin, *Euler systems*, I, Definition 1.3, Example 1.4 and
Theorem 4.1, printed pp. 2 and 8](sources/rubin-euler-systems-aws-1999.pdf).
These statements allow the local field above 3; they do not
identify the two different character fibers.

There is also a necessary base-change correction. Set
\(Z=\operatorname{im}(\mathcal U\to\mathcal X)\) and
\(Y=\operatorname{coker}(\mathcal U\to\mathcal X)\).
For \(k_J=R/J\), the exact sequence is
\[
 \operatorname{Tor}_1^R(Y,k_J)\longrightarrow Z\otimes_R k_J
 \longrightarrow\mathcal X\otimes_R k_J
 \longrightarrow Y\otimes_R k_J\longrightarrow0.         \tag{RC6}
\]
Thus the kernel of the specialized reciprocity map need not
be the image of the specialized global-unit module. The
possible extra kernel is the image of the Tor term. The
identification used in Proposition 10.11 requires controlling
this term and the cokernel, not merely knowing dimensions.

An exact module example demonstrates the remaining gap.
Let \(J=(T_1-a,T_2-b)\ne I\), choosing coordinates with \(a\ne0\),
and put \(h=T_1-a\). Evaluation is at continuous characters,
so \(a,b\) lie in the maximal ideal of \(\mathcal O\).
Take
\[
 \begin{gathered}
 \mathcal U=Ru_1\oplus Ru_2,\quad \mathcal X=R,\quad
 \operatorname{rec}(u_1)=h,\quad\operatorname{rec}(u_2)=0,\\
 \mathcal E=Ru_2,\quad \mathcal C=hRu_2,\quad Y=R/(h),\quad
 \delta(u_1)=1,\quad\delta(u_2)=0\quad\text{in }R/I.
 \end{gathered}                                         \tag{RC7}
\]
There is an exact sequence
\(0\to\mathcal E\to\mathcal U\to\mathcal X\to Y\to0\),
and the characteristic-ideal equality is
\(\operatorname{char}(\mathcal E/\mathcal C)
 =\operatorname{char}(Y)=(h)\).
At \(I\), the quotient in (RC2) is \(F\): its local annihilator
is \(F\overline u_2\), whose reciprocity image is zero.
Also \(U_0=\operatorname{sat}(\mathcal C)=Ru_2\) and one may
take \(U_2=Ru_1\). Nevertheless
\[
 \lambda_0=h,\quad \lambda_0(J)=0,\qquad
 (\mathcal X/\operatorname{rec}(U_2))\otimes_R k_J=k_J,
 \qquad \operatorname{Tor}_1^R(Y,k_J)=k_J.                \tag{RC8}
\]
The Tor assertion follows by tensoring the resolution
\(0\to R\xrightarrow{h}R\to R/(h)\to0\).
The module \(\mathcal X\) is free, so torsion-freeness and the
absence of pseudonull submodules do not exclude this example.
Hence even the corrected base-character corank-one datum,
these module ranks and this main-conjecture-shaped equality
do not formally imply (557) or nonzero \(\lambda_0(J)\).
This is an algebraic countermodel to that deduction; no
realization by an elliptic curve is asserted.

The partial repair establishes (RC1)–(RC3) and the requisite
base-change sequence. It leaves an arithmetic interpolation
problem: construct a rank-one local condition with the actual
Kummer fibers, prove which character it controls, and rule out
the Tor/cokernel obstruction at the shifted character.
No such result has been proved here. The literal-kernel
contradiction (RC4) prevents accepting the printed terminal
chain unchanged. MCT20 instead uses the separate accepted all-prime
converse; the extra leading-term comparison is addressed in MCT22–MCT23.

### Selected all-prime route: application and proof audit

The retained [OpenAI preprint, *The Selmer converse for elliptic
curves at every prime*, 7 October 2026](sources/openai-selmer-converse-every-prime-2026-10-07.pdf),
Theorem 1.1, p. 3, states the same required implication for every
elliptic curve over \(\mathbb Q\) and every prime. At \(p=3\),
(49) is its full Selmer-corank hypothesis. Its accepted conclusion
supplies the external input in MCT20, including
analytic rank one and finiteness of the entire \(\Sha\).

The PDF is pinned to openai/math commit
301488868beec11bfd897168433b0a64f5258559; its SHA-256 is
bdb2f21b345a4f0fc9943a4e39bee27fedae5cf1e6842c40b3a77bd528ddea01.
The downloaded bytes also match upstream Git blob
384525874a5e9989e574a5f9ce7c9883258cc732.
The PDF has the same bytes at commit
3344da59991ed94f9ba711217b29c1d760badfa6. The source-level audit
used the sections in `build/sections/` at that commit, in addition
to the retained PDF. This is a targeted internal audit, not a
completed validation of the whole argument.

**Exact application.** The Selmer group in Theorem 1.1 uses the
Kummer conditions at every place, as does (49); its corank includes
the possible divisible Sha direction. Thus the hypothesis is
already proved by MCT19, rather than being an assumption about
Mordell--Weil rank or finiteness of Sha. At \(p=3\), its conclusion
forces \(\rho=1\) in (50), removes the sole divisible summand, and
gives the finite group in MCT20. It applies separately to every
nonsingular target. Infinitude then uses MCT16; the selected-block
prime density uses MCT21. This theorem supplies no exact leading-term
formula: MCT22 retains its separate exact-BSD input.

**Companion dependency and the necessary branch.** The odd-prime
proof uses the analytic twist-density assertion of [OpenAI,
*Goldfeld's analytic density conjecture and the 2-converse for
elliptic curves*, Theorem 1.2, p. 2](sources/openai-goldfeld-two-converse-2026-10-07.pdf).
That assertion combines its pointwise 2-converse with Smith's
Selmer-corank densities. For our odd \(R\), the cubic
\(X^3-2R^2\) is irreducible over \(\mathbf Q\): a rational
root would be integral, but its cube would have 2-adic valuation
one. Hence \(E_R[2]\) is irreducible. Quadratic twisting leaves
this representation unchanged. The companion's irreducible branch
(Section 10, beginning p. 65) therefore suffices for the original
curve and all auxiliary quadratic twists; its rational-2-torsion
branch need not be an input to this application. The companion's
introductory citation of the later all-prime theorem is contextual:
the displayed 2-converse/density route does not use that theorem
as a proof premise.

The companion PDF is retained at commit
3344da59991ed94f9ba711217b29c1d760badfa6, Git blob
58b8904f39b2a12534732010191fd35435559a61, SHA-256
c417858c9fe566daacb7738741dc66e211eea148b3da587eb5ee68eaad208d64.
Its first theorem page was also inspected visually.

| Proof component | Inspection and finding | Limit of this audit |
|---|---|---|
| Auxiliary fields, Sections 1--2 | The full-corank interface and the density-based selection of the quadratic and biquadratic fields match this application. The density input is a separate theorem, not ordinary Chebotarev alone. | The companion's new pointwise 2-converse must still be validated. |
| Upper bound, Section 3, especially Proposition 3.7, pp. 17--18 | Read the admissible-cochain construction, coefficient exact sequences, first-order cup-product obstruction and strict-case two-dimensional obstruction. The argument is for odd primes and includes 3; it does not require residual irreducibility of the original 3-torsion. No defect was identified in these inspected arguments. | This finding is a scoped proof inspection, not independent verification of the complete arithmetic construction. |
| Theta periods and jets, Sections 4--6 | Read the divided-power/Fock normalization, raw local factors, squared period identity and coefficient argument recovering small jets without taking a square root in a nonreduced ring. | Uniform integrality of the moment measure in Lemma 4.5, and its compatibility with the global period identity, remain proof-review tasks (OA1). |
| Cusp lifting and parameters, Sections 7--8 | Read the ordinary target geometry, normalized trace operators, full infinitesimal characters, transfer, parity correction and Hodge--Newton flags. Ordinary reduction is imposed on the target construction, not on \(E_R\). The external theorem checks below remove several possible hypothesis objections. | Integral cusp lifting through the full Artin coefficient ring in Proposition 7.6 remains to be reconstructed from the stated geometric inputs (OA2). |
| Extension lower bound, Section 9, especially Proposition 9.7, pp. 67--68 | Read the finite matrix-algebra construction, henselian corners, characteristic-zero nonvanishing argument, Fitting-ideal base change and the length contradiction. Its use of the full Artin ring is explicit. | The polynomial local identities must be checked to impose the required local conditions on every extracted Artin extension, including nilpotents (OA3). |
| Companion irreducible route | Read its binary congruence/clearing algebra, integral Kummer and Galois-evaluation constructions, fixed-multiplier descent at 2, height-one switching, cyclotomic interpolation and punctured-cube saturation. No counterexample was obtained from these inspected arguments. | The coefficient trace/prime-transfer rules feeding the matrix and saturation construction still need a complete application check; together with the uniform clearing estimates this is OA4. This is review of the accepted converse's proof dependency, not a separate premise of MCT20. |

Several external inputs were checked at their actual statements:

| Primary source | Exact scope checked | Consequence for this audit |
|---|---|---|
| [Smith, arXiv:2503.17619v1](https://arxiv.org/html/2503.17619v1), Theorem 1.1 | The full 2-primary Selmer-corank densities are stated for every elliptic curve. The analytic consequence is separate. | The companion uses the Selmer theorem, not an analytic-density conclusion conditional on BSD. |
| [Labesse, *Changement de base CM et séries discrètes*](https://webusers.imj-prg.fr/~michael.harris/CBCM.pdf), Corollary 5.3, author PDF pp. 42--44 | Discrete series and sign property (*), with totally real base degree at least two; full infinitesimal character and local base change at split or unramified places. | The auxiliary real quadratic field has the required degree. The OpenAI sign argument is an additional proof, not a hypothesis that may be omitted. |
| [Salamanca Riba (1988)](https://www.numdam.org/article/CM_1988__68_3_251_0.pdf), Theorem 1.2, printed p. 253 | Regular integral infinitesimal character for \(\operatorname{SU}(p,q)\). | This theorem is not restricted to strongly regular parameters; that proposed objection to the \(\operatorname{U}(3,1)\) application does not apply. |
| [Barnet-Lamb--Gee--Geraghty--Taylor, *Local-global compatibility for l=p, II*](https://www.numdam.org/item/10.24033/asens.2212.pdf), Theorem 1.1 | Monodromy domination for regular algebraic essentially conjugate-self-dual cuspidal representations; equality has an additional Shin-regularity condition. | The source uses domination, so a missing Shin-regularity hypothesis does not invalidate that particular step. |
| [Burungale--Tian, arXiv:2506.03465v2](https://arxiv.org/html/2506.03465v2), Theorem 2.6 and Remark 2.7 | Kato's main conjecture for CM forms after tensoring with \(\mathbf Q_p\), for every prime. The integral version is distinguished explicitly. | It supplies the rational CM input at 2 in the companion; it does not supply the new uniform integral estimates. |
| [Burungale--He--Tian--Ye, arXiv:2508.19706v2](https://arxiv.org/html/2508.19706v2), Theorem 1.1 and Corollary 4.20 | Nonvanishing for self-dual CM Hecke characters along the stated auxiliary-prime twists; no restriction to one special CM type in the statement used. | The auxiliary nonvanishing input has the required scope. Its full proof was not independently rederived. |

Kriz is cited for context in this preprint's introduction; the
displayed odd-prime proof route uses the companion density theorem,
the upper bound and extension extraction instead. The chosen route
therefore requires neither a repair nor an acceptance of Kriz's
cohomology comparison.

**Acceptance and audit disposition (27 November 2026).** At the
user's direction, Theorem 1.1 is accepted as an external theorem for
this project. Its exact application is checked, and its mathematical
consequences are propagated without a further converse assumption.
MCT20 and the rank-one consequence of MCT21 therefore have proved
status using that cited input. The former converse hypothesis and
rank-one infinitude gap are resolved by this route. OA1--OA4 remain
open proof-review tasks; acceptance does not assert their completion,
independent replay, formal verification or external review. Kriz
repair is not required. MCT22 still needs a leading-term input. MCT23 gives another route. Formula (50) still shows why finite descent
group types alone could not have distinguished the two alternatives;
the accepted converse supplies the additional arithmetic conclusion.

## Positive density and the conditional full BSD formula

**Corollary MCT21 (density of nonsingular fixed blocks).** Fix
\(r\ge1\) and any \(R_0\) satisfying MCT16, before varying the
prime \(q\). Let \(\mathcal P_{r,R_0}\) be the eligible primes
of MCT16 whose fixed \(2r\)-by-\(2r\) block is nonsingular.
This set has natural density among all rational primes
\[
 \delta_r=\frac1{12}\prod_{j=1}^r
                    \left(1-3^{-(2j-1)}\right).             \tag{51}
\]
Its relative density among eligible primes is \(12\delta_r\).
Every member satisfies MCT19. By MCT20, all these curves
have analytic and rational rank one, finite \(\Sha\), and
\(\Sha[3^\infty]\cong(\mathbf Z/3)^{2r}\).

Proof. Put \(N_{2r}=\#\{A\in\operatorname{Alt}_{2r}(\mathbf F_3):
\det A\ne0\}\), with \(N_0=1\). For a nondegenerate form,
its first row on the remaining \(2r-1\) coordinates is a nonzero
functional, giving \(3^{2r-1}-1\) choices. For each fixed
functional choose a vector pairing to 1 with the first basis
vector and a basis of its kernel. The pairings of that vector
with the kernel give \(3^{2r-2}\) free choices. The restriction
to the kernel is an alternating form on \(2r-2\) coordinates.
Eliminating the first symplectic pair shows that the full form
is nondegenerate exactly when this restriction is nondegenerate.
Consequently
\[
 N_{2r}=(3^{2r-1}-1)3^{2r-2}N_{2r-2},\qquad
 \frac{N_{2r}}{3^{\binom{2r}{2}}}
       =\prod_{j=1}^r(1-3^{-(2j-1)}).
\]
The matrix targets in MCT16 are disjoint prime sets, each of
density \(1/(12\cdot3^{\binom{2r}{2}})\). Summing this finite
collection proves (51). The unknown reference block and common
nonzero normalization factor only permute all matrix targets;
they do not change their equal densities or the number of
nonsingular targets. MCT19 and MCT20 give the
remaining assertions.

Thus, with \(\pi(X)\) denoting the number of rational primes
at most \(X\),
\[
 \#\{q\le X:q\in\mathcal P_{r,R_0}\}
       =\delta_r\pi(X)+o_{r,R_0}(\pi(X)).                  \tag{52}
\]
Distinct \(q\)'s give nonisomorphic curves by the coefficient
argument in MCT20. The exact density is for this selected
nonsingular-block subfamily. Other eligible primes can also have
the same ranks and primary group, so (51) supplies a lower natural
density for the full arithmetic outcome, without asserting its
density exists or equals \(\delta_r\). Nothing here measures a
density among all elliptic curves or holds \(R_0\) fixed as
\(r\) varies.

The first values are
\[
 \delta_1=\frac1{18}\approx5.555556\%,\quad
 \delta_2=\frac{13}{243}\approx5.349794\%,\quad
 \delta_3=\frac{3146}{59049}\approx5.327779\%.
\]
They decrease to \(\delta_\infty=5.3250381386\ldots\%>0\).
For \(N\ge1\), the elementary product inequality
\(\prod(1-a_j)\ge1-\sum a_j\), applied to finite tails and
then their limit, gives the rigorous error bound
\[
 0<\delta_N-\delta_\infty
   \le\delta_N\frac{3^{-(2N+1)}}{1-3^{-2}}.               \tag{53}
\]
For positivity one can already use
\(\delta_\infty\ge(1/18)(1-1/24)=23/432>0\).
The limit compares a sequence of densities of different fixed
prime families; it is not the density of an intersection over \(r\).

**Corollary MCT22 (conditional positive-density exact BSD families).**
The ranks, finiteness of Sha and primary groups below already follow
from MCT20--MCT21. For the additional leading-term assertion, assume
Theorem 1.1 of OpenAI, *Exact Birch–Swinnerton-Dyer Formula
from Low Selmer Corank*, 7 October 2026, including its companion
inputs. For every fixed \(r\ge1\) and \(R_0\) as in MCT16,
each \(q\in\mathcal P_{r,R_0}\) gives a curve \(E=E_{R_0q}\)
with analytic and rational rank one, finite \(\Sha(E)\),
\(\Sha(E)[3^\infty]\cong(\mathbf Z/3)^{2r}\), and
\[
 L'(E,1)=
 \frac{\Omega_E\operatorname{Reg}_E\,\#\Sha(E)
                       \prod_\ell c_\ell(E)}
      {\#E(\mathbf Q)_{\rm tors}^{\,2}}.                 \tag{54}
\]
This selected subfamily has the exact density (51) and count (52).

Here the normalizations are precisely those of the imported theorem:
\(L\) is the uncompleted Hasse–Weil function including every finite
Euler factor; \(\Omega_E=\int_{E(\mathbf R)}|\omega_E|\) uses
the Néron differential of a global minimal model and the whole real
locus; \(c_\ell=[E(\mathbf Q_\ell):E_0(\mathbf Q_\ell)]\).
For a generator \(P\) of the full free Mordell–Weil lattice,
\(\operatorname{Reg}_E=H(P)\), where
\(H(P)=\lim_{n\to\infty}4^{-n}h_x([2^n]P)\), as in its
(1.1). A point of unknown index does not supply this regulator.

Proof. MCT19 gives the full \(3^\infty\)-Selmer corank one,
which is the hypothesis of the imported Theorem 1.1 with its
hypothesis prime set to 3. That theorem states both ranks, finiteness
of the entire \(\Sha\), and (54), allowing CM and additive
reduction. Set \(\rho=1\) in (49); this removes precisely the
divisible summand and gives the displayed primary group. MCT21
gives the prime density and count. No prime-value conjecture for
the point sequence of MCT18 is used.

There is a useful additional consequence for the normalized leading
term. Under the same assumption,
\[
 Q_E:=\frac{L'(E,1)\#E(\mathbf Q)_{\rm tors}^{\,2}}
             {\Omega_E\operatorname{Reg}_E\prod_\ell c_\ell(E)}
       =\#\Sha(E),\qquad v_3(Q_E)=2r.                    \tag{55}
\]
Indeed the finite group splits into its primary parts, so
\(\#\Sha(E)=3^{2r}\#\Sha(E)[3']\), with the second factor
prime to 3. MCT16 also gives \(E(\mathbf Q)[3]=0\), hence
\(v_3(L'(E,1)/(\Omega_E\operatorname{Reg}_E\prod c_\ell))=2r\).
These valuations are of the positive rational normalized quotients
asserted by (54), not of the unnormalized real derivative. Full Selmer
corank one at every prime already follows from MCT20, independently
of this additional leading-term assumption.

### Two December routes and the exact square

**Corollary MCT23 (normalised derivative on the selected primes).**
Using the [December elliptic formula, Theorem 1.1](sources/openai-strong-elliptic-bsd-2026-12-25.pdf),
MCT22 holds and for every selected \(R=R_0q\),
\[
   \frac{\sqrt[3]{R} L'(E_R,1)}
        {\Omega_{E_1}\operatorname{Reg}_{E_R}}
      = (3^r b_R)^2,\qquad b_R\in\mathbf Z_{>0},\quad 3\nmid b_R.       \tag{56}
\]
The weaker equal-rank quotient comparison of Theorem 1.8 in the same
paper also suffices given the December 19 finiteness and rank inputs.
Neither argument requires accepting the proof in the October paper.

**Proof.** For any rational elliptic curve, finiteness in Theorem 1.1
kills the divisible part of every primary Sha group. In the full
Kummer sequence the Selmer corank at any prime is therefore the
rational rank. The order and formula in that theorem give exactly
the mathematical low-corank assertion in MCT22 at corank zero or
one, including the additive CM case. The height for \(2[0]\)
is the limit in (54) since \(x\) has pole divisor \(2[0]\).
In particular MCT19 gives rank one, the finite residual group in
(50) is all of three-primary Sha and MCT21 counts the primes. No
point of known index is required.

Here is a second route that only needs the quotient in
[Theorem 1.8, p. 7](sources/openai-strong-elliptic-bsd-2026-12-25.pdf#page=7).
Use [finiteness](sources/openai-sha-finiteness-2026-12-25.pdf)
and [rank equality](sources/openai-elliptic-bsd-rank-2026-12-19.pdf),
both Theorem 1.1, with MCT19. Compare with \(E_1:y^2=x^3-2\).
By [MS1 and (4)](MORDELL_INERT_PRIME_SELMER_MOMENTS.md) this
curve has three-Selmer dimension one and conductor 1728.
For both \(E_1\) and \(E_R\) there is no rational torsion. Indeed
11 and 17 are good by MCT16 (17 splits in the quadratic field).
Cubing permutes both residue fields, so the two group orders are
12 and 18. Prime-to-residue-characteristic injection leaves only
2 and 3. Neither \(2\) nor \(2R^2\) is a cube, and both kernel
lines of the three-isogeny sequence have nontrivial quadratic
characters by MS1. Thus \((3,5)\) on \(E_1\) gives rank one,
and the analytic rank is also one. Now
[Creutz–Miller, Theorem 1.1](sources/creutz-miller-second-descent-1105.4018v2.pdf#page=2)
gives the exact formula for \(E_1\). Their regulator uses the
standard canonical height pairing on the free lattice, with
diagonal the canonical \(x\)-height. The curves are geometrically
isomorphic by scaling \(x,y\) by \(R^{2/3},R\). For the quotient
the rational ranks agree and the analytic zeros are simple.
Its value is the ratio of derivatives, so cancellation of the
known formula for \(E_1\) gives (54).

Finally \(R\equiv5\bmod9\) by MCT16. The minimal models and
local calculations in MS1 and (4) give type II at 2 and 3,
and type IV with Tamagawa number one at each prime dividing \(R\).
The positive real scaling just used pulls the minimal differential
back to \(R^{-1/3}\) times that of \(E_1\). The left hand side of
(56) thus equals \(\#\Sha(E_R)\). This order is a square by
the perfect alternating pairing on finite elliptic Sha, and its
three-part is exactly \(3^{2r}\) by (50). This proves (56).

The two routes use distinct statements of the same preprint. The
quotient proof on pp. 6–7 uses Theorem 1.7 and the harmonic comparison
(1.2). The absolute proof on p. 7 also calibrates ranks zero and one.
The statement and application checks here do not verify the synthetic
cohomology construction, the higher sample comparisons or any Lean
proof. The proof audit for the October route remains separate.

### Exact leading-term source interface and audit boundary

The retained [exact BSD preprint](sources/openai-exact-bsd-low-selmer-corank-2026-10-07.pdf)
has SHA-256
64b46603e174462e5bb32d242852eb7f0afe6e519f26534e42fd3f178a16b885.
It and the converse PDF above were checked against openai/math commit
3344da59991ed94f9ba711217b29c1d760badfa6 on 27 November 2026;
the converse bytes are unchanged from the earlier pinned commit.
The actual theorem pages were inspected in both rendered PDFs.

| Input | Exact statement and proof entry | Match or remaining obligation |
|---|---|---|
| Unrestricted converse | Converse Theorem 1.1, p. 3 | Accepted external input. Full Selmer conditions at every place agree with (49); choose \(p=3\), corank 1. Its rank and whole-\(\Sha\) conclusions establish MCT20. The proof-review tasks above remain open separately. |
| Exact leading term | Exact BSD Theorem 1.1, (1.1)–(1.2), p. 3 | The hypothesis prime is any prime, including 3. It explicitly allows CM and arbitrary reduction. The height, period, local and torsion normalizations are retained in (54). Statement matching is not proof acceptance. |
| Companion inputs | Exact BSD Theorems 2.1–2.2, p. 7; Theorem 2.5, p. 8 | These import the unrestricted converse, the two-primary leading term, and the separate analytic twist-density theorem. Their proofs, including the two-primary formula and the density companion, have not been validated here. |
| Integral comparison and CM assembly | Exact BSD Sections 3–9, particularly Proposition 9.5 and Theorem 9.6, pp. 86–89; Proposition 10.1, pp. 89–90, and Corollary 10.2, p. 90; Lemma 10.3 and Proposition 10.4, p. 91; proof of Theorem 1.1, p. 92 | Check the integral unit and central-specialization arguments and the pair identity at odd primes; the rank-one CM branch uses a rank-zero CM companion. The terminal assembly was inspected, not the complete upstream chain. |

In particular the converse alone, including the Kriz route if
repaired, does not establish (54). The companion exact-formula
theorem is a further mathematical input. Conversely its full
Theorem 1.1 already includes the rank and finiteness conclusions,
so accepting that complete theorem would suffice for MCT22 by itself.

At the inspected commit, neither title nor its manuscript slug appears
in `lean/formalization.yaml`; a search for Selmer, Birch, Swinnerton
or Goldfeld also has no matches. The inspected catalogue has SHA-256
b56e17872e392e8985abaf669102ba2805719e682ee732a490d81b65ea01bc69.
This records the catalogue inspection,
not a proof that no formalization exists anywhere. The upstream
[README](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/README.md)
describes mixed verification stages and possible issues in unformalized
results. No formal verification or external review of these inputs is
claimed. The outstanding source reviews are retained explicitly.
MCT20 and MCT21's arithmetic consequence use the accepted external
converse; MCT21's matrix count does not need it. MCT22’s October route still requires its own separate input.

The [density verifier](verify_mordell_prime_density.py) exhaustively
enumerates the alternating matrices in dimensions 2 and 4, compares
the rank counts with both the recurrence and the symplectic-orbit
count, and computes (51)–(53) with exact rational arithmetic. Its
finite replay checks the counts and decimal reporting; the written
recurrence and MCT16 supply the unrestricted density proof.

## Evidence, replay and remaining scope

Run from the repository root:

```sh
python3 research/arithmetic/verify_mordell_ray_pairing.py
python3 research/arithmetic/verify_mordell_one_prime_points.py
python3 research/arithmetic/verify_mordell_prime_density.py
```

The checker uses Python's standard library and exact fractions. It
checks (2) and (16), all four embedding choices in each retained symbol,
the central twist (15), all twenty rational Kummer identities,
independence of the rational vectors, the correction calibrated by
the zero reference matrix, and uniqueness and ranks of all ten complete
matrices. It also rejects a
corrupted norm value. It does not certify the global comparison,
the descent of the governing field, Chebotarev or MS1. Those are
written proof inputs, with their exact dependencies above.

Internal execution: Python 3.12.3, all checks passed. Exploration used
the repository's SageMath 10.9 / PARI 2.17.3 environment to find a norm
solution and rational points; neither solver is needed to replay the
retained certificate. The source/input digests are pinned in the
mathematical catalogue. Retained primary versions are
[Koymans–Smith v1](sources/koymans-smith-cubic-twist-pairing-2405.09311v1.pdf),
[van Beek–Fisher v1](sources/van-beek-fisher-cubic-norm-pairing-1711.02432v1.pdf),
and [Wu–Zhu v1](sources/wu-zhu-fermat-pairing-2611.29541v1.pdf).

The full-matrix evaluator now supplies exact local matching and descent
from verified norm inputs, with a bounded automatic search front end.
MCT13 gives an unrestricted terminating algorithm with an exhaustive
fallback. Remaining work concerns practical norm generation and scaling
to larger supports, plus a Frobenius-only formula with all pairwise
reference constants evaluated. The usual
\(j/3\mapsto j\) Weil-sign calibration, independent replay and
external mathematical review remain separate tasks.
