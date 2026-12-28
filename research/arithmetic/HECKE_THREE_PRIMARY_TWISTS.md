# Detecting the entire three-primary group by one special value

Take \(t=-n<0\) squarefree with \(t\equiv5\bmod12\), and write
\[
 E_u:y^2=x^3+16u^3,\quad K=\mathbf Q(\sqrt t),\quad
 L=\mathbf Q(\sqrt{-3t}),\quad d=-3t=3n,\quad
 r(u)=\dim_{\mathbf F_3}\mathrm{Cl}(\mathbf Q(\sqrt u))[3].
\]
The discriminants of \(K,L\) are \(t,d\). Write \(\chi_d\) for the primitive
quadratic character and put
\[
 B(t)=L(-1,\chi_d)
     =\sum_{1\le b<n/3}(n-6b)\left(\frac b n\right).
 \tag{1}
\]
The symbol is Jacobi. We prove the finite sum below.

**Theorem (Exact primary test).** On this whole progression,
\[
 \operatorname{rank}E_t(\mathbf Q)=0,\qquad
 \Sha(E_t)[3^\infty]\simeq C_3^2
 \quad\Longleftrightarrow\quad v_3(B(t))=1.
 \tag{2}
\]
For the additional conclusions of rank one and trivial three-primary
Sha on \(E_{2t}\), impose exactly \(r(-6t)=0\), using the accepted
low-corank converse for this direction on the double. In particular
the extra restriction \(r(-3t)=0\) is optional.

This is a pointwise test. **Positive lower density remains open here.**
The obstruction to lifting can be counted either by a signed sum over
cubic fields or by order-nine elements of \(K_2(\mathcal O_L)\).
The unsigned moments give lower density \(1/3\) for the simultaneous
small Selmer groups and \(2/9\) if we also require \(r(-3t)=0\).
A [one-sided estimate](#density-and-a-signed-cubic-count) on either
count would control the remaining lifts.

## The mixed block on the whole progression

Write \(w^2=t,\ \delta^2=-3,\ s=\delta w,\ \zeta=(\delta-1)/2\).
Use the lines \(I,J\) with generators \(T=(0,-4tw),Q=(-4t,4ts)\).
Their characters are \(\chi=\chi_t\) and \(\chi\omega=\chi_d\),
where \(\omega\) is the sign of \(-3\).
For a quadratic field \(F\) put
\[
 V_F=\{b\in F^\times:(b)=\mathfrak b^3\}/F^{\times3}.
\]
The [inert unit calculation](HECKE_THREE_SELMER_DOUBLING.md#the-local-condition-at-three)
identifies the full three-Selmer group with \(X\oplus Y\), where
\[
 X=\operatorname{Hom}(\mathrm{Cl}(K),\mathbf F_3)
    =\ker(V_L\to L_3^\times/L_3^{\times3}),\qquad
 Y=V_K,\qquad \dim X=\dim Y=r(t).
\]
Here \(L_3\) is the completion at its unique prime over three. The two
descriptions of \(X\) use the \(I\) coordinate, trivial locally at 3.
Over \(L\) it is a twisted Kummer coordinate. A class trivial at 3 has
valuation divisible by three there, and unramifiedness gives the same
away from 3. Over \(K\) the inert prime is principal, so imposing local
triviality on unramified characters costs nothing. The \(J\) coordinate
has full local condition at 3. Its classes give characters of \(L\)
unramified off 3. All these identifications take the minus part for
quadratic conjugation, automatic on virtual units by their cube norm.
Normalize characters by the exponents on cube roots over \(KL\) in
the basis \(\zeta\), as in the
[Gu–Li conventions](HECKE_GU_LI_TWISTS.md#pairing-conventions-and-the-basis).

**Proposition (Uniform mixed pairing).** With entries in units of
\(-1/3\), the three-Selmer pairing has matrix
\[
 \begin{pmatrix}0&M\\-M^{\mathsf T}&N\end{pmatrix},\qquad
 M(x,y)=\underbrace{x(\mathfrak b)}_{C}+
         \underbrace{y(\mathfrak a/(c))}_{D}.                  \tag{3}
\]
Take \(a,b\) representing \(x,y\) in \(V_L,V_K\), respectively, with
\((a)=\mathfrak a^3,\ (b)=\mathfrak b^3\). Choose \(c\in L^\times\)
so that \(a/c^3\) is a local ninth power at 3. In particular
\(\mathfrak a/(c)\) may be taken prime to 3 by choosing \(c\) close
to an actual local cube root with the same valuation. Use this choice
in (3). No basis of principal cubings from rational points is needed.

*Proof.* The [stable line argument](HECKE_GU_LI_TWISTS.md#the-stable-line-and-the-mixed-block)
is on the untwisted representation before tensoring with \(\chi\).
In brief, take a third \(Q_9\) of the untwisted \(Q\) anti-invariant
under complex conjugation and \(T_9=(1+2[\zeta])Q_9\).
Over \(\mathbf Q(\delta)\) the action commutes with \(1+2[\zeta]\),
whose square is \(-3\), and is trivial modulo three. If
\(gQ_9=uQ_9+3vT_9\), then \(gT_9=uT_9\). The determinant and
conjugation give the twisted stable line
\[
 P=\mathbf Z/9(\chi\alpha),\qquad
 \alpha=(1+\nu/\omega)/2=\nu^2\pmod9
\]
for the mod-nine cyclotomic character \(\nu\). Indeed \(\omega=\nu^3\)
and \(\alpha\) is the square root of \(\nu/\omega\) reducing to one.

Use the extension \(I\to P\to I\) with zero condition at 3 and
unramified conditions elsewhere at finite primes. The local conditions
are exact. At unramified primes use Frobenius coinvariants and the
inertia restriction, and at primes dividing \(t\) the inertia sign kills
invariants on both residual lines and their duals. Local duality and
Euler characteristic give zero \(H^1\) there, also for the extension.
The inclusion into the nine-Kummer sequence respects the conditions
by good reduction away from \(3t\), including at 2.
By [Morgan–Smith, Theorem 1.3, Example 1.4 and Definition 3.2](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=5)
the first diagonal block vanishes by \(e_3(I,I)=1\), and the mixed
block is the pairing for this extension with the dual test space \(Y\).

To compute it, average the two lifts with characters \(\chi\) and
\(\chi\nu/\omega\). Half-sum on the fibre product over \(I\) is
equivariant modulo nine since the lifts agree modulo three. It is the
identity on the common quotient and half-sum on kernels. The duality
identity transposes the first term with a plus sign. Thus the two
calculations use Kummer lifts over \(K,L\), respectively, the former
with full and the latter with zero condition at 3. Use \(b\) and
\(a/c^3\) and project to minus parts. The testing characters are
anti-invariant, so the projection preserves the sums. The contribution
at 3 vanishes by \(x_3=0\) or the corrected lift. Away from 3, units
give unramified lifts and the discrepancy in the kernel has valuation
one third that of the lifted element. With arithmetic Frobenius this
gives the ideal evaluations in (3), by the
[local invariant calculation](HECKE_GU_LI_TWISTS.md#the-stable-line-and-the-mixed-block).
The two divisions by two from averaging and quadratic restriction
cancel modulo three. In particular no invertibility of \(C\) was used.
\(\square\)

## Why the second Tate twist detects lifts

Put \(A=K_2(\mathcal O_L)[3^\infty]\). The following identification
also measures the mixed block when the rank is larger.

**Lemma (Right kernel).** There is an identification \(Y\simeq A[3]\)
under which
\[
 \ker_{\rm right} M=3A[9]\subset A[3],\qquad
 |A|=3^{v_3(B(t))}.                                            \tag{4}
\]

*Proof.* The Cartier dual of \(P\) has character
\(\nu\chi\alpha^{-1}=\chi_d\nu^2\bmod9\).
Its condition is full at 3 and unramified off 3. Thus for \(m=3,9\)
the dual Selmer groups at the two levels are
\[
 H^1_{\rm et}(\mathcal O_L[1/3],\mathbf Z/m(2))^- .
\]
Indeed restriction across degree two identifies twisted classes with
the minus part, and vanishing on inertia is detected after restriction
even at ramified primes, by the index dividing two. Over \(L\) the
coefficients are unramified away from 3, so these are precisely torsors
on the displayed ring. The reduction from 9 to 3 has image the right
kernel by Morgan–Smith, Theorem 1.3.

Write \(H^i=H^i_{\rm et}(\mathcal O_L[1/3],\mathbf Z_3(2))\).
Use [Wiles, Theorem 1.6](https://doi.org/10.2307/1971468) in the
form of [Weibel, VI, Theorems 8.2 and 8.7](sources/weibel-kbook-vi.pdf#page=47).
The field is totally real, the prime is odd and the twist is 2. Thus
\(H^2\simeq A\), both \(H^1,H^2\) are finite and
\[
 v_3(\zeta_L(-1))=v_3(|H^2|)-v_3(|H^1|).
\]
Here \(H^1=H^0(L,\mathbf Q_3/\mathbf Z_3(2))\) by the rational
coefficient sequence, since the rational invariants vanish and
\(H^1\) is finite. The image of the cyclotomic character over \(L\)
is full since \(L\) is real quadratic and the only quadratic subfield
in the three-power cyclotomic tower is imaginary. Hence \(H^1\)
has order three, all plus. Since \(\zeta_L(-1)=(-1/12)B(t)\), this
proves the order in (4).

For clarity, \(H^2\) has no plus part. In the coefficient sequence
\[
 0\longrightarrow H^1/m\longrightarrow
 H^1_{\rm et}(\mathcal O_L[1/3],\mathbf Z/m(2))
 \xrightarrow{\partial_m}H^2[m]\longrightarrow0
\]
at \(m=3\) the middle plus space descends to cubic characters of
\(\mathbf Q\) unramified off 3 by the same restriction argument.
It has dimension one by ray reciprocity modulo nine. This exhausts
the contribution of \(H^1/3\), so \(H^2[3]^+=0\). Taking minus parts
at both levels identifies the reduction map with multiplication by
three, since \(\partial_3(\bar z)=3\partial_9(z)\). This proves (4).
\(\square\)

*Proof of the exact primary test.* If \(v_3(B(t))=1\), then \(A=C_3\)
and (4) makes \(M\) a nonzero scalar. The alternating block \(N\) on
a line is zero. The full pairing is perfect, so the image from
nine-Selmer is zero. The rational Kummer classes lift, and neither
twist has rational three-torsion since both characters are nontrivial.
Thus the rank is zero and \(\Sha[3]\simeq C_3^2\). An element of order
nine would give a nonzero triple in the image by the Kummer sequences.
This excludes all greater orders and any divisible three-primary part.

Conversely the first two arithmetic conclusions give \(r(t)=1\) by
Kummer and force zero image from nine-Selmer. Hence the mixed scalar
is nonzero, \(A[3]\) is a line and \(3A[9]=0\), proving (2).
More generally for \(r(t)=1\) the image from nine-Selmer is the full
plane whenever \(9\mid B(t)\). Lifting in Selmer alone does not
distinguish rational points from divisible classes in Sha.

For the double the [unit formula](HECKE_THREE_SELMER_DOUBLING.md#the-local-condition-at-three)
gives \(1+2r(-6t)\) for its three-Selmer dimension. The desired pair
of conclusions forces dimension one. Conversely dimension one gives
full three-primary Selmer corank one by the perfect alternating pairing
on reduced Sha, as in the [rank argument](HECKE_THREE_SELMER_AVERAGES.md#from-selmer-dimensions-to-sha).
Use [the October converse, Theorem 1.1](sources/openai-selmer-converse-every-prime-2026-10-07.pdf#page=3)
at \(p=3\), or just finiteness of the doubled three-primary Sha. Rank
one exhausts the line and hence all three-primary Sha vanishes.
\(\square\)

To verify (1), put \(\psi(b)=(b/n)\). Quadratic reciprocity gives
\(\chi_d(a)=(a/3)\psi(a)\). Summing the Hurwitz zeta values
\(\zeta(-1,x)=-(x^2-x+1/6)/2\) gives
\[
 B(t)=-\frac1{6n}\sum_{a=1}^{3n}a^2\chi_d(a)
\]
by evenness and nontriviality. Group \(a=b,b+n,b+2n\) for \(1\le b\le n\).
The three multipliers of \(\psi(b)\) after summing and dividing are
\((2b+3n)/6,(2b+n)/6,(-4b-4n)/6\) for \(b=0,1,2\bmod3\).
Pair the first two by \(b\mapsto n-b\), and write \(b=3c-n\) in
the third. Since \(\psi(3)=-1\), the result is
\(-2U+2\sum_{n/3<c<2n/3}c\psi(c)\), with \(U=\sum_{c<n/3}c\psi(c)\)
over positive integers. Put \(S=\sum_{c<n/3}\psi(c)\) and
\(T=\sum_{c=1}^n c\psi(c)\). Permuting residues by tripling gives
\(T=-3T+n\sum_c\lfloor3c/n\rfloor\psi(c)=-3T-2nS\)
with \(1\le c\le n\). The middle sum is \(T-2U+nS\), proving (1).

## What the local data at three determine

Suppose \(r(t)=1,\ r(-3t)=0\), and take generators of the two lines.
Then \(a\) may be taken to be a fundamental unit \(\varepsilon\) of
\(L\). Indeed \(V_L\) is the unit line and the description of \(X\)
makes it locally cubical. The character \(y\) on \(L\) must ramify at
3, since otherwise it factors through a class group of order prime
to three. In particular
\[
 \begin{split}
 C=0 &\iff 9\mid |\mathrm{Cl}(K)|,\\
 D=0 &\iff \varepsilon\in L_3^{\times9}.
 \end{split}                                                     \tag{5}
\]
For \(C\), the map \(Y\to\mathrm{Cl}(K)[3]\) is an isomorphism as
the imaginary units are cubes. The nonzero character kills the
order-three subgroup of a cyclic three-group exactly when it has order
at least nine. For \(D\), by reciprocity \(y((c)^{-1})\) away from 3
equals the local character on \(c\) at 3. This character is nonzero
on the one-dimensional minus unit quotient modulo cubes.
The local cube root of \(\varepsilon\) has norm \(\pm1\), so is in
this minus part modulo cubes. This proves the equivalence.

More explicitly \(s^2=3n\) and \(n\equiv1\bmod3\). On
\(U_i=1+s^i\mathcal O_{L_3}\), cubing sends \(U_1\) onto \(U_3\).
Indeed \(U_2^3=U_4\) by the logarithm and the coefficient of \(s^3\)
for \((1+us)^3\) is \(u/n+u^3\bmod s\), nonzero for \(u\) a unit.
Thus \(U_1^9=U_5\), and the minus line assertion follows from
\(U_1/U_3\), with successive signs minus and plus. If
\(\varepsilon=(a_0+b_0s)/2\) it has norm one (reduce modulo \(s\)
to exclude norm minus one). The ninth-power condition is just
\(9\mid b_0\), since then \(a_0^2-4=3nb_0^2\) gives the necessary
rational coefficient modulo \(s^5\).

Here are five exact controls, with \(\varepsilon>1\) at \(s>0\). The
class group column is the three-primary part. All have
\(r(-3t)=r(-6t)=0\).

| \(n\) | \(\mathrm{Cl}(K)_3\) | \((a_0,b_0)\bmod27\) | \(B(-n)\) | \(C\) | \(D\) | \(M\) |
|---:|---|---|---:|---|---|---|
| 31 | \(C_3\) | (2,3) | −36 | nonzero | nonzero | zero |
| 139 | \(C_3\) | (2,9) | −564 | nonzero | zero | nonzero |
| 199 | \(C_9\) | (2,21) | −588 | zero | nonzero | nonzero |
| 1399 | \(C_{27}\) | (2,9) | −10692 | zero | zero | zero |
| 5827 | \(C_{3}\) | (2,9) | −165972 | nonzero | zero | nonzero |

One can see the cancellation for \(n=31\) directly. Take
\(b=(1+w)/2\) of norm eight and \(\varepsilon=(29+3s)/2\).
The prime \(\mathfrak b\) above 2 with \(b=0\bmod\mathfrak b\)
has cube \((b)\) and is nonprincipal by the norm form
\(u^2+uv+8v^2\). At this prime \(w\equiv-1\bmod 16\), so
\(\varepsilon\) reduces to \(13-3\zeta=\zeta^2\bmod2\).
This reads the square of Frobenius, giving \(C=1\).
Take \(c=7(1+s)\), whose cube agrees with \(\varepsilon\bmod27\),
so that the ratio lies in \(U_5\). The rational factor 7 contributes
zero by anti-invariance, and \(N(1+s)=-92\).
The prime 2 is inert in \(L\), hence gives zero on the anti-invariant
character. At 23 take \(s=-1\). In \(\mathbf F_{23^2}\),
\(((1-1/\delta)/2)^{176}=\zeta^2\), again for Frobenius squared.
The reciprocal ideal in (3) therefore gives \(D=-1\).

The last two rows have \(n\equiv22\bmod27\), identical fundamental
unit coordinates modulo 27 and opposite lifting outcomes. Even the
following marked data modulo 27 can be matched.

* For the first cubic \(F\) of discriminant \(t\), the unramified
  type at 3 is \(12\). All such forms with this same discriminant
  modulo 27 are in one \(\mathrm{SL}_2(\mathbf Z/27)\) orbit.
  Modulo 3 projective transformations are transitive on a rational
  point and a conjugate pair, by uniqueness on ordered triples.
  Exchanging the conjugate pair permits either determinant sign
  (in coordinates with rational point at infinity use a reflection).
  The remaining scalar sign is adjusted by \(-1\) on both variables.
  At each lifting step the tangent map from \(\mathfrak{sl}_2\)
  is injective, since an infinitesimal projective stabilizer vanishes
  at three distinct roots. Its dimension three fills the tangent
  kernel of the discriminant, smooth by homogeneity of degree four.
  This lifts the equivalence successively modulo 9 and 27.
* For the virtual unit of \(K\), the localization of \(Y\) is a
  nonzero minus line by the [reflection formula (2)](HECKE_THREE_SELMER_DOUBLING.md#the-local-condition-at-three).
  Take representative ideals prime to 3. The two local rings agree
  modulo 27 on identifying their \(w\)'s. After inversion if needed
  the two representing units agree up to a cube there, since in the
  unramified quadratic field \(1+9\mathcal O\) consists of cubes.
  Consequently the primitive marks \(b z^3\) have identical local
  possibilities with identical multiplicities, by a unit substitution
  in \(z\). This includes the coefficient of \(w\) used as the mark
  in [Bhargava, Proposition 8](sources/bhargava-ternary-cubic-2612.02815v1.pdf#page=12).

Thus these local specifications through 27 cannot decide the scalar.
This example does not exclude higher precision, other global marks
or statistical bounds within one local type.

## Density and a signed cubic count

All means and proportions are relative to the progression up to
\(|t|\le X\). Write \(H=3^{r(t)},\ G=3^{r(-3t)},\ J'=3^{r(-6t)}\).
Use the [progression bijections](HECKE_THREE_SELMER_AVERAGES.md#the-progression-and-the-two-discriminants)
and [Bhargava, Corollaries 29 and 30 with proofs](sources/bhargava-ternary-cubic-2612.02815v1.pdf#page=55).
The real discriminants \(d\) are exactly the positive fundamental
discriminants \(21\bmod36\) up to \(3X\), with reflection \(t\).
The means of \(H,H^2,G,G^2,J',(J')^2\) tend respectively to
\(2,6,4/3,22/9,4/3,22/9\).
With \(D=-24t,\ \Delta=-3t\) the
[unitary count (29), (31)](QUADRATIC_UNITARY_AVERAGE.md#reflecting-the-marked-field-at-three)
gives \(\mathbf E GJ'\to16/9,\ \mathbf E HJ'\to8/3\).
Consequently
\[
 \mathbf E_X\frac{(H-1)(J'-1)}4\to\frac1{12},\qquad
 \mathbf E_X\frac{(H-G)(J'-1)}4\to\frac1{18}.
\]
The first integrand majorizes the indicator of \(H=3,J'>1\).
The second majorizes that of \(H=3,G=1,J'>1\), since \(H\ge G\).

**Proposition (Starting pool).** The lower proportion with
\((r(t),r(-3t),r(-6t))=(1,0,0)\) is at least \(2/9\).

*Proof.* Write \(H=(1+2j)G\) by the inert reflection formula,
with \(j\in\{0,1\}\). Subtracting the moments gives
\(\mathbf E Gj\to1/3,\ \mathbf E G^2j\to4/9\).
The indicator of \(H=3,G=1\) dominates \((3G-G^2)j/2\),
giving \(5/18\) as in Corollary 30. Subtract \(1/18\).
\(\square\)

**Proposition (Counting criteria).** Let \(m(t)=(H-1)/2\), the number
of cubic fields of discriminant \(t\), and \(q(t)=\cos(2\pi B(t)/9)\).
Write \(P\) for the lower proportion of the simultaneous outcome of
the theorem, with its input on the double. Then
\[
 P\ \ge\ \frac14-\frac23\limsup_X\mathbf E_X[m(t)q(t)] .
 \tag{6}
\]
Thus an upper limit **strictly below \(3/4\)** for the mean of \(q\)
over the cubic fields themselves suffices. For the lower proportion
with \(G=1\) imposed as well, replace \(m\) by \(m_0=(H-G)/2\)
and \(1/4\) in (6) by \(1/6\). The sufficient threshold after
normalizing by the total weight is again \(3/4\).

*Proof.* If \(H>1\), (4) makes \(B(t)\) divisible by three. If
\(9\nmid B(t)\) then \(H=3\) and \(q=-1/2\), otherwise \(q=1\).
Hence exactly
\[
 {\bf1}_{v_3(B(t))=1}=\tfrac23m(t)(1-q(t)).
\]
For the restricted count multiply the indicator by \({\bf1}_{G=1}\).
The weight becomes \(m_0\) since at \(H=3\) one has \(G=1,3\).
It counts lines in \(Y\) nontrivial at three. The two weights have
means tending to \(1/2,1/3\), respectively. A success forces \(H=3\),
so the doubled exceptions cost at most \(1/12,1/18\) in upper density.
This gives both bounds.
\(\square\)

A second sufficient estimate works directly on the marked pairs.
Let \(\xi=e^{2\pi i/3}\). Write
\[
 W(t)=\sum_{0\ne x\in X}\sum_{0\ne y\in Y}\xi^{M(x,y)},\qquad
 T_9(t)=\#\{a\in A:\operatorname{ord}(a)=9\}.
\]
Summing first over all \(x\) gives \(H|\ker_{\rm right}M|\) before
removing the axes. Thus by (4)
\[
 W=|A[9]|-2H+1=T_9-H+1,\qquad
 P\ge\frac13-\frac16\limsup_X\mathbf E_X T_9
   =\frac16\big(1-\limsup_X\mathbf E_X W\big).                    \tag{7}
\]
Indeed \(H=3,J'=1\) has [lower proportion at least one third](HECKE_THREE_SELMER_AVERAGES.md#the-progression-and-the-two-discriminants),
and each failure there contributes six elements of order nine.
The limsups are finite since \(|A[9]|\le H^2\). Thus it suffices
that the limsup mean of \(T_9\) be below two, equivalently that of
\(W\) be below one.

The two orientations of a cubic character give weight \(2\) for
zero pairing and \(-1\) otherwise. This is well-defined on an
unoriented field and unchanged by the primitive mark. Absolute bounds
in removing the mark therefore still apply by domination, as in
[the two-tests proof](HECKE_THREE_SELMER_AVERAGES.md#a-character-and-a-virtual-unit-at-the-same-split-prime).
But [Bhargava, Theorem 6](sources/bhargava-ternary-cubic-2612.02815v1.pdf#page=11)
specifies invariant congruences on the first cubic and the marked
coefficient at fixed primes. It supplies no estimate here for the
varying-ideal evaluation in (3) or the discriminant-dependent phase
in (6). Likewise [Jordan–Klagsbrun–Poonen–Skinner–Zaytman,
Theorem 1.2 and §9](sources/jordan-klagsbrun-poonen-skinner-zaytman-kheuristic.pdf#page=13)
compute the mean modulo three, including the real nonsplit mirror
case. The crucial count in (7) concerns **exact order nine**.

**What the unsigned moments leave open.** The constants for both
starting pools and the strictness in (6)–(7) can be tested on a single
abstract distribution. The entries are masses in units of \(1/432\).

| \((H,G)\) | \(J'=1\) | \(J'=3\) | \(J'=9\) |
|---|---:|---:|---:|
| \((1,1)\) | 210 | 32 | 1 |
| \((3,1)\) | 96 | 24 | 0 |
| \((3,3)\) | 48 | 12 | 0 |
| \((9,3)\) | 8 | 0 | 0 |
| \((9,9)\) | 1 | 0 | 0 |

The row and column sums give the stated first and second moments of
all three sizes, and the table gives \(\mathbf E HG=10/3\),
\(\mathbf E GJ'=16/9,\ \mathbf E HJ'=8/3\) with \(H/G\in\{1,3\}\).
The two pools have sizes \(144/432\) and \(96/432\). Give \(A\)
type \(C_9\) on \(H=3,J'=1\), and take it elementary of size \(H\)
elsewhere. Then \(|A[3]|=H\) and \(\mathbf E T_9=2,\ \mathbf E W=1\).
The cosine is \(-1/2\) on \(H=3,J'=3\) and 1 on the other cells
of positive cubic weight, giving mean \(3/4\) under either normalization.
There are no simultaneous successes. This tests the moment inference
alone and makes no assertion of arithmetic realization.

**Open question (Positive density).** Prove positive lower density
for \(v_3(B(t))=1,\ J'=1\). For instance, prove
\(\limsup\mathbf E_X W<1\), or the cubic-field bound in (6).
Either suffices. Neither has been established here.

## Exact controls and scope

From the repository root with PARI/GP 2.15.4 run the
[checker](hecke-slice-profiles/replay/three_primary_twists.gp).

~~~sh
gp -q -f -s 64M research/arithmetic/hecke-slice-profiles/replay/three_primary_twists.gp </dev/null
~~~

It checks the five rows by certified class groups, fundamental units
and the two finite formulas for \(B\), together with the cancellation
at 31. These are internal checks of the displayed examples. They do
not estimate a limiting proportion or independently verify the
external theorems.
