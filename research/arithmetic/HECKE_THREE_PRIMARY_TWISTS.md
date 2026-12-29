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
The number of order-nine elements of \(K_2(\mathcal O_L)\) equals
six times a [count of nonic fields](#a-degree-nine-field-count)
with prescribed cubic action and discriminant \(3^8|t|^4\).
The unsigned moments give lower density \(1/3\) for the simultaneous
small Selmer groups and \(2/9\) if we also require \(r(-3t)=0\).
A [limsup mean below one third](#the-constant-in-discriminant-order)
for the nonic count would suffice. There is also a
[signed cubic criterion](#density-and-a-signed-cubic-count).
The [first cyclotomic layer](#the-linear-iwasawa-coefficient-and-the-two-cubic-actions)
identifies the two cubic actions with opposite linear coefficient
tests. A [conditional obstruction frequency below four fifths](#a-one-sided-coefficient-estimate)
would suffice even within either mirror rank separately.
The [mixed pencil](HECKE_THREE_PRIMARY_PENCILS.md) gives cancellation
for \(R=C-D\). The complete entry is \(2C-R\), retaining one
Frobenius sum. A cyclic first-layer three-class group together
with base three-rank one and \(r(-6t)=0\) has lower density at least \(1/6\).
The action on that group remains to be controlled.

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

## A degree-nine field count

Put \(U=\mathbf Q(\zeta_9)^+\), \(B_t=KU\) and
\(\lambda_t=\chi_t\nu^2\bmod 9\). The characters of orders two and
three are independent, so \(\lambda_t\) identifies
\(\Delta=\operatorname{Gal}(B_t/\mathbf Q)\) with
\(R^\times\), where \(R=\mathbf Z/9\). Write
\(\mathcal G=R\rtimes R^\times=\operatorname{Hol}(C_9)\)
in its affine action, with translation subgroup \(T\). Then
\(T=\mathcal G'\), since multiplication by 2 has commutators with
translations filling \(T\). For any normal closure \(\Omega/\mathbf Q\)
with this group, conjugation on \(T\) defines an **intrinsic**
character \(\lambda_\Omega:G_{\mathbf Q}\to R^\times\).
Changing the generator of the cyclic derived group leaves every
exponent unchanged.

Count once per \(\mathbf Q\)-isomorphism class. Let \(N_t\) count
nonic fields \(F\) with normal closure \(\Omega\) satisfying
\[
 \operatorname{Gal}(\Omega/\mathbf Q)\simeq\mathcal G,\qquad
 \operatorname{disc} F=3^8|t|^4,\qquad
 \lambda_\Omega^4=\nu^2 .                                       \tag{8}
\]
The last test fixes the cyclic cubic subfield of the closure to be
\(U\) **and specifies the action**. Once this subfield is fixed, it
suffices to check \(\lambda_\Omega(\mathrm{Frob}_2)^4=4\bmod9\)
with arithmetic Frobenius. Indeed 2 is unramified and its image
generates \(\operatorname{Gal}(U/\mathbf Q)\). The two possible
values on the left are 4 and 7.

**Theorem (Nonic correspondence).** The primitive classes of the
stable line \(P\), modulo multiplication by \(R^\times\), correspond
bijectively both to the fields in (8) and to cyclic extensions
\(\Omega/B_t\) of degree nine, unramified everywhere, Galois over
\(\mathbf Q\) with conjugation character \(\lambda_t\). The prime
over 3 splits completely in every such extension. In particular
\[
 \boxed{T_9(t)=6N_t},\qquad
 N_t=\frac{H}{6}\bigl(|\ker_{\rm left} M|-1\bigr).                 \tag{9}
\]
Each counted field has signature \((1,4)\) and a unique cubic
subfield of discriminant \(t\). Each cubic isomorphism class occurring
for this \(t\) occurs in exactly \(H/3\) counted nonic classes.

### From the two kernels to characters

Let \(S\) be the Selmer group of \(P\) with zero condition at 3 and
unramified conditions elsewhere. Primitivity means nonzero reduction
in \(X\). Exactness of the local conditions verified for (3), together
with \(H^0(\mathbf Q,I)=0\), gives kernel \(X\) for \(S\to X\).
Indeed an element of the kernel lifts uniquely from global \(H^1(I)\),
and the inverse images of the local conditions are the conditions
on \(I\). By [Morgan–Smith, Theorem 1.3](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=5)
the image is \(\ker_{\rm left} M\). Multiplication by three is
reduction followed by the injection of \(X\), so primitive classes
have exact order nine. Since \(M\) is square, its kernels have the
same cardinality. By (4), the number of primitive classes is
\[
 H(|\ker_{\rm left} M|-1)
 =H(|3A[9]|-1)=|A[9]|-|A[3]|=T_9(t).
\]
This compares sizes across the pairing without choosing an
identification of the two kernels.

Restriction and unramified reciprocity give
\[
 S\simeq\operatorname{Hom}_{\Delta}
     (\mathrm{Cl}(B_t),R(\lambda_t)).                            \tag{10}
\]
Here is the descent, including the factor of three in \(|\Delta|\).
Choose \(s\in G_{\mathbf Q}\) with \(\lambda_t(s)=2\). On
\(G_{B_t}\) a cocycle is a homomorphism \(h\) satisfying
\(h(sgs^{-1})=2h(g)\). The cocycle value at \(s\) can be
normalized to zero by a unique coboundary since \(2-1=1\).
Conversely, \(s\) centralizes \(s^6\), so equivariance gives
\(h(s^6)=2h(s^6)\) and hence \(h(s^6)=0\). Thus
\(z(gs^i)=h(g)\) for \(g\in G_{B_t},\ 0\le i<6\), satisfies the
cocycle rule, including products that cross \(s^6\). The same
argument works modulo three and for a local subgroup mapping onto
\(\Delta\). In particular primitivity is surjectivity of \(h\).

The Selmer conditions give unramified restriction. Conversely if
\(h\) is unramified, at \(p\ne3\) the inertia restriction factors
through a group of order one or two, whose first cohomology on \(P\)
vanishes by averaging. At 3, \(K\) is inert and \(U\) totally ramified,
so the decomposition group maps onto \(\Delta\). On the local subgroup
over \(B_t\) an unramified \(h\) is fixed under conjugation, since the
residue Galois group is abelian. Equivariance under the element acting
by \(-1\) forces it to vanish. Local injectivity just proved gives the
zero condition and splitting. There is no archimedean obstruction.
Now use [Milne, V.3.5–7 and Example 3.9](sources/milne-cft403.pdf#page=167)
at modulus one. Conjugation on prime ideals carries their Frobenius
elements to the conjugate Frobenius elements, giving exactly (10).
In particular no choice of a prime above three enters the count.

### From characters to the affine group

For a surjective \(h\), the map \(g\mapsto(z(g),\lambda_t(g))\)
surjects onto \(\mathcal G\) since its image contains all translations
and maps onto all multipliers. Its kernel is \(\ker h\). Conversely
any extension as in the theorem gives such an equivariant \(h\)
by choosing a generator of its relative group. There are exactly six
choices, related by units, with no further choice of descent.

An index-nine subgroup giving the full normal closure has order six
and intersects \(T\) trivially. Otherwise it contains the characteristic
order-three subgroup \(3T\), contradicting trivial core. It thus maps
isomorphically to \(R^\times\). A lift of 2 fixes a unique point, so
these complements are precisely the nine point stabilizers, all
conjugate. Their common core is trivial and each is self-normalizing
by uniqueness of the fixed point. Hence each closure gives one nonic
class with trivial automorphism group. Isomorphic nonics have the
same normal closure in a fixed algebraic closure. Complex conjugation
acts by a reflection since \(t<0\), giving the asserted signature.

### Recovering ramification from the discriminant

Work first in any such affine closure. Write \(B=\Omega^T\),
\(V=\Omega^{3T}\), and \(f\subset F\) for the cubic from reducing the
affine action modulo three. It is the only cubic subfield of \(F\).
Indeed any subgroup containing the stabilizer of zero is the product
of its translations and that stabilizer. Index three forces translation
subgroup \(3T\). The action on the three blocks has image \(S_3\)
and sign \(\lambda_\Omega^3\), giving a quadratic subfield \(K'\)
of \(B\). If the cyclic cubic resolvent is \(U\), then \(B=K'U\).

Write \(D_E=|\operatorname{disc}E|\) and
\(d_{E/E'}=N_{E'/\mathbf Q}\mathfrak d_{E/E'}\) for the norm of the
relative discriminant. We have the identity, including at 3,
\[
 D_F^6=D_f^6 D_B^6\, d_{V/B}^{\,2}\,d_{\Omega/V}.                \tag{11}
\]
In fact the permutation characters satisfy
\(\pi_\Omega-\pi_V=6(\pi_F-\pi_f)\).
On the identity both sides are 36, on nonidentity elements of
\(3T\) they are \(-18\), and on other translations zero. For
multiplier \(a\ne1\) the fixed point counts modulo nine and three
agree. Both are one for \(a\equiv-1\bmod3\), and for \(a=4,7\)
both are three or zero according as the translation part vanishes
modulo three or not. By [Jones–Roberts, §3C, (3-5)](sources/jones-roberts-tame-wild-discriminant-2014.pdf#page=8)
this gives \(D_F^6/D_f^6=D_\Omega/D_V\). The discriminant tower
formula gives (11).

For an extension from (10), \(B=B_t\) has \(D_B=3^8|t|^3\) by
coprime discriminants. Indeed \(U\) is generated by
\(\zeta_9+\zeta_9^{-1}\) with polynomial \(x^3-3x+1\) of discriminant
\(3^4\), Eisenstein after translation at 3, hence maximal there.
At \(p\mid t\) inertia acts on the three blocks by a transposition.
At 3 the decomposition group is a complement by splitting, so its
order-three inertia acts trivially on the blocks. Elsewhere there
is no ramification. The tame exponents and the quadratic sign give
\(\operatorname{disc}f=t\). Both relative factors in (11) are one,
so \(D_F=3^8|t|^4\), with positive sign by the signature. Also
\(\lambda_t^4=\nu^2\). More precisely, the complement acts on \(R\)
with orbits \(\{0\},\{3,6\},R^\times\), giving
\[
 F\otimes\mathbf Q_3\simeq\mathbf Q_3\times K_3\times (B_t)_3 .
\]

Conversely assume (8). We have \(D_fD_B\mid D_F\) by (11), and
\(3^8\mid D_B\) by the tower over \(U\). Thus \(3\nmid D_f\)
and \(K'\) is unramified there, by the sign of the cubic action.
All primes outside \(3t\) are unramified in the closure, since the
local unramified extensions are closed under compositum. For
\(p\mid t\) inertia is tame cyclic and its multiplier is \(1\) or
\(-1\) because \(U\) is unramified there. A nonidentity translation
has tame index six or eight, whereas the required index is four.
Thus inertia is generated by a reflection and \(K'\) ramifies.
Consequently \(K'\) has odd fundamental discriminant supported
exactly on the primes of \(t\), hence discriminant \(t\) by reduction
modulo four. Now \(\lambda_\Omega^3=\chi_t\) and
\(\lambda_\Omega^4=\nu^2\) give \(\lambda_\Omega=\lambda_t\).
We have \(D_B=3^8|t|^3\) and \(|t|\mid D_f\). Equality in (11)
forces \(D_f=|t|\) and both relative discriminants to be trivial.
This proves the converse, including splitting by (10).

Finally the cubic subfield records the line spanned by the nonzero
reduction in \(X\). Indeed over \(K\) the reduced affine map cuts
out the unramified cyclic cubic extension attached to that character.
Its kernel determines the line, and the conjugate cubic fields in
the \(S_3\) closure give one isomorphism class. Each line in the left
kernel therefore has \(2H\) primitive lifts before division by six.
This proves the multiplicity \(H/3\) and completes the theorem.
\(\square\)

### The constant in discriminant order

Write \(\mathcal N(Z)\) for the total count in (8) with
\(D_F\le Z\) as \(t\) varies in the progression. The discriminant
determines \(t\), and the number of parameters through \(X\) is
\(\sim 3X/(4\pi^2)\) by the
[progression sieve](HECKE_THREE_SELMER_AVERAGES.md#the-progression-and-the-two-discriminants).

**Corollary (Nonic counting criterion).** With \(P_{\rm sim}\) the
lower proportion in (7),
\[
 \begin{aligned}
 P_{\rm sim}&\ge \tfrac13-\limsup_X\mathbf E_X N_t,\\
 \limsup_X\mathbf E_X N_t
 &=12\pi^2\limsup_Z\frac{\mathcal N(Z)}{Z^{1/4}}\ \le\ \tfrac23 .
 \end{aligned}                                                    \tag{12}
\]
The bound \(\limsup_X\mathbf E_X T_9<2\) is equivalent to either
of the strict bounds
\[
 \boxed{\limsup_X\mathbf E_X N_t<\tfrac13}
 \qquad\Longleftrightarrow\qquad
 \boxed{\limsup_Z\frac{\mathcal N(Z)}{Z^{1/4}}<\frac1{36\pi^2}} .
 \tag{13}
\]
For positive density alone it suffices to prove the right-hand
bound counting **only discriminants occurring once** in (8).

*Proof.* Substitute (9) in (7) and use
\(\mathcal N(3^8X^4)=\sum_{|t|\le X}N_t\) on the progression.
The fourth root is \(9X\). Also \(6N_t\le H^2-H\), with mean
on the right tending to four. This gives (12) and (13).

To remove multiplicities, \(H=1\) gives no fields, \(H=3\) gives
zero or one, and for \(H\ge9\) every nonempty fibre has size divisible
by three by the cubic multiplicity formula. On \(H=3\) failure of
\(v_3(B(t))=1\) is equivalent to \(N_t=1\) by (4) and (9). Thus
\[
 \mathbf1_{v_3(B(t))=1,\ J'=1}
 =\mathbf1_{H=3,\ J'=1}-\mathbf1_{N_t=1,\ J'=1}.
\]
The first term has lower mean at least \(1/3\). Dropping the
condition on \(J'\) in the subtracted term gives the last assertion.
No tail bound on the number of fields sharing a discriminant is
needed for this variant. \(\square\)

### Comparison with counting extensions by induction

For the translation kernel \(T\), the nonzero translations have index
six or eight, so \(a(T)=6\). The minimum for \(\mathcal G\) is four,
attained by reflections and by multiplication by 4, as follows by
counting cycles (an element of order six has index at least that
of its involution, and \(x\mapsto ax+b\) for \(a=4,7\) and
\(3\nmid b\) is a nine-cycle since its cube translates by \(3b\)).
The two counting problems have different ranges.

* [Alberts, Corollary 1.5](https://arxiv.org/pdf/1907.06289v3)
  and [Alberts–O'Dorney, corrected Corollary 1.2](https://arxiv.org/pdf/2102.11223v2)
  treat a fixed quotient and growing discriminant. Here the quotient
  map \(\lambda_t\) lifts through the multiplier subgroup. For
  unrestricted relative ramification the twisted exponent is \(1/6\)
  and the two minimal translations form one twisted orbit, since
  \(\chi_t\omega\ne1\). For (8) the quotient varies and we count
  only the minimum allowed by (11) in each fibre. The unramified
  fibre at fixed \(t\) is finite.
* [Alberts–Lemke Oliver–Wang–Wood, Theorem 1.11, (1.4)](https://arxiv.org/pdf/2501.18574)
  takes a sum of unramified cohomology sizes over realizable quotient
  maps as **input**. For our quotient map
  \(H^1_{\rm ur}(\mathbf Q,T(\lambda_t))=S\). Indeed an unramified
  class at 3 restricts to an unramified character over \(B_t\), so
  is locally zero by the proof of (10). Thus its size is \(H+6N_t\).
  The theorem's asymptotic branch asks for an input exponent
  \(<1/6\), and its upper-bound branch allows an exponent loss.
  Neither supplies the strict constant for this varying family.
  Already (12) gives \(\mathcal N(Z)\) an upper coefficient
  \(1/(18\pi^2)\) at exponent \(1/4\), twice the threshold in (13).

### How much the extra ramification costs

Keep the same progression, affine group and character
\(\lambda_\Omega=\lambda_t\), but allow arbitrary relative
ramification in \(\Omega/B_t\). Write \(\mathcal R(Z)\) for this
larger count through \(D_F\le Z\), with the same isomorphism
convention. Let \(b\) be the squarefree product of the rational
primes outside \(3t\) ramifying in \(\Omega\).

**Proposition (Counting with extra ramification).** One has
\[
 \mathcal R(Z)\asymp Z^{1/4},\qquad
 \mathcal R(Z;\ b>Y)\ll_\epsilon Z^{1/4}Y^{-1/2+\epsilon}
 \quad(Y\ge1,\ 0<\epsilon<1/2).                                 \tag{14}
\]
Already the fields with relative ramification supported just at 19
and nontrivial there give \(\gg Z^{1/4}\) distinct quadratic
resolvents. These fields are all excluded by (8).

*Proof.* At \(p\mid t\) tame inertia maps onto the order-two group
of multipliers, so a generator is a reflection of order two. Thus
there is no relative ramification there. At \(p\mid b\) inertia
acts by translations of order three or nine, tame even at 2.
Using (11) at 3 and the tame indices elsewhere gives
\[
 D_F\ge 3^8 |t|^4 b^6 .
\]
For fixed \(t,b\) count equivariant homomorphisms into \(R(\lambda_t)\)
from the ray group of \(B_t\) supported above \(3b\). By
[Milne, V.1.7](sources/milne-cft403.pdf#page=159)
and V.3.5–8, the kernel of restriction to local units is (10).
One can first work with any sufficiently deep common modulus,
or take the inverse limit. Above each \(p\mid b\) principal units
are pro-\(p\), and the residue unit group is cyclic. Equivariance
determines all components from one prime, giving at most nine
choices. At 3 the completion is fixed up to isomorphism and has
only boundedly many unit characters. Indeed units congruent to
one modulo the thirteenth power of the maximal ideal are ninth
powers by Hensel at 1, since \(v(9)=6\). Thus there are
\(\ll 9^{\omega(b)} H^2\) choices by (9)–(10), where \(\omega(b)\)
counts prime factors. By the second moment above,
\(\sum_{|t|\le x} H^2\ll x\) for all \(x\) on this progression.
Summing gives the upper bounds, since
\(\sum_{b>Y}9^{\omega(b)} b^{-3/2}\ll_\epsilon Y^{-1/2+\epsilon}\)
by convergence of the Euler product at \(1+\epsilon\).

For the lower bound impose \(t\equiv1\bmod19\). This fixed
progression still has positive density by the squarefree sieve,
and the mean of \(H\) is still two by
[Bhargava, proof of Corollary 29(i)](sources/bhargava-ternary-cubic-2612.02815v1.pdf#page=56).
Thus at least half in lower proportion have \(H=1\). For such \(t\)
the minus part for complex conjugation of the three-primary class
group of \(B_t\) vanishes. Otherwise its dual modulo three would
have a nonzero vector fixed by the cubic subgroup of \(\Delta\),
since the generator minus one cubes to zero in characteristic three.
That gives an equivariant class group character to
\(\mathbf F_3(\chi_t)\), contradicting the mod-three version of
(10), which has size \(H\).

The prime 19 splits completely in \(B_t\), since it also splits in
\(U\). In the ray sequence modulo \(19\mathcal O_{B_t}\), the
three-primary part of the residue unit group is the regular module
\(R[\Delta]\), from six copies of the order-nine subgroup of
\(\mathbf F_{19}^\times\). Global units have zero minus image.
Indeed for a unit \(u\), \(u/\bar u\) has all conjugates of absolute
value one, so its powers lie in a bounded part of the integer
lattice and it is a root of unity. Its order is prime to three
since the only quadratic subfield of \(B_t\) is \(K\ne\mathbf Q(\zeta_3)\).
Taking three-primary minus parts is exact, so this part of the
ray class group is precisely \(R[\Delta]^-\). The equivariant map
sending a basis element \([g]\) to \(\lambda_t(g)\) factors through
this part and surjects onto \(R(\lambda_t)\). Its six unit multiples
are all the surjections, by evaluation at \([1]\).

The cocycle descent gives one affine closure. Its inertia at 19
is all of \(T\), since otherwise the mod-three quotient over \(B_t\)
would be everywhere unramified, again contradicting \(H=1\).
At 3 the same splitting argument applies. The tame index at 19
is eight, giving exactly \(D_F=3^8|t|^4\,19^8\). Varying
\(|t|\le Z^{1/4}/(9\cdot19^2)\) proves the lower bound.
\(\square\)

This rules out the asymptotic branch of Theorem 1.11 above for
**every nontrivial abelian normal subgroup** \(D\) of \(\mathcal G\).
If \(D\) contained an element with multiplier \(-1\bmod3\), its
commutators with translations would fill \(T\), impossible for
abelian \(D\). Hence the quadratic sign factors through
\(\mathcal G/D\). The lower-bound family gives \(\gg Z^{1/4}\)
distinct quotient maps arising from actual fields through \(Z\).
Each contributes at least one to (1.4), forcing
\(\theta\ge1/4\ge1/a(D)\). The strict hypothesis fails even before
estimating the unramified cohomology. This obstruction concerns the
general induction theorem. The lower bound in (14) gives no lower
bound for \(\mathcal N(Z)\).

## The linear Iwasawa coefficient and the two cubic actions

Use \(h=|\mathrm{Cl}(K)|\) for the **full** class number, distinct
from \(H\). Put \(\Gamma=\operatorname{Gal}(K_\infty/K)\) in the
cyclotomic \(\mathbf Z_3\)-extension, with arithmetic generator
\(\langle\nu\rangle(\gamma)=4\), where \(\langle\nu\rangle=\nu/\omega\)
uses the full cyclotomic character here. Write
\[
 L_3(s,\chi_d)=F_t(4^s-1),\qquad F_t(T)=2h+a_1T+\cdots\in\mathbf Z_3[[T]],
 \qquad a=a_1\bmod3,\quad b=2h/3\bmod3\quad(H>1).
\]
Only \(b\) requires \(H>1\). With \(K_0=K,\ K_1=B_t=KU\), put
\(A_i=\mathrm{Cl}(K_i)[3^\infty]\) for \(i=0,1\), distinct from the
Tate group \(A\) in (4). Write \(j\) for conjugation over the real
tower. On \(K_1\) we have \(\gamma=\sigma^2,\ \sigma=j\gamma^2\)
for \(\sigma:(w,z)\mapsto(-w,z^2-2)\), \(z=\zeta_9+\zeta_9^{-1}\).
Let \(N'_t\) count the inverse cubic action, replacing \(\chi_t\nu^2\)
by \(\chi_t\nu^4\) in (10) and dividing the number of surjections
by six. The descent and discriminant proof applies to this action
as well. We retain \(N_t\) for the action in (8).

**Theorem (First cyclotomic layer).** On \(H=3\) let \(e=v_3(h)\).
Then
\[
 \frac{B(t)}3=b-a\pmod3,\qquad
 N_t={\bf1}_{a=b},\qquad N'_t={\bf1}_{a=-b}.                    \tag{15}
\]
The following conditions are equivalent.

* \(a=0\).
* The three-rank grows from \(K\) to \(K_1\).
* A fixed nonzero \(x\in X\), pulled back by norm, lifts to an
  equivariant surjection from \(A_1\) to
  \(\mathbf F_3[\epsilon]/(\epsilon^2)\), with \(j=-1\) and
  \(\gamma=1+\epsilon\), reducing to \(x\circ\mathrm{Norm}\)
  modulo \(\epsilon\).

In the other case \(A_1\simeq C_{3^{e+1}}\). Write
\(\gamma g=(1+3^e u)g\) for a generator. Then
\[
             u\in\mathbf F_3^\times,\qquad
             a=-\frac{2(h/3^e)}u\pmod3.                         \tag{16}
\]
In particular even when \(9\mid h\) and the two mod-nine counts agree,
the first-layer action together with \(h\) recovers the sign.

*Proof.* We use [Mazur–Wiles, Chapter 1, §2 Proposition 1, §§6,9](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0076/LOG_0020.pdf#page=37)
with the [specialization and control argument (5)–(6)](HECKE_THETA_HIGHER_RANK.md#the-signed-scalar-by-cyclotomic-specialization).
Here \(3\) is odd, \(\chi_d\) is nontrivial even primitive of
conductor \(3n\) with \(9\nmid3n\),
and \(\omega\chi_d^{-1}=\chi_t\) cuts out the imaginary quadratic
field disjoint from the real tower. At weight one remove the Euler
factor at the inert prime, giving \(2L(0,\chi_t)=2h\).
At weight two the character is ramified there, giving
\(F_t(-3/4)=B(t)\). Since \(-3/4\equiv-3\bmod9\), this proves
the congruence. Equivalently, by (1) and the
[short sum \(S=2h\)](HECKE_TATE_FOURTEEN_TWISTS.md#a-short-sum-for-the-exponent),
on \(H>1\)
\[
                     a=2\sum_{1\le k<n/3}k\left(\frac{k}{n}\right)
                     \pmod3
\]
since \(3\mid n-1\). For \(H\ge9\), both \(b\) and \(a\) vanish
by (4). In that range (15) makes no assertion about multiplicities.

For a direct computation let \(R_1=\mathbf Z_3[\Gamma/\Gamma^3]\),
\(T=\gamma-1\), and write \(k\equiv\pm4^{i(k)}\bmod9\).
In this ring \(T^3\in3R_1\), and
\[
 \Theta=F_t(T)=
 -\frac1{9n}\sum_{\substack{1\le k\le9n\\(k,9n)=1}}
               k\chi_t(k)\gamma^{-i(k)} .                         \tag{17}
\]
Indeed specialize at \(\gamma=\xi\), \(\xi^3=1\), and take the
even character \(\rho\) modulo nine with \(\rho(4)=\xi^{-1}\).
The weight-one twist in Mazur–Wiles §6, equation (1)
(see also [Sharifi, Propositions 5.3.15, 5.4.3 and Remark 5.4.4](https://math.ucla.edu/~sharifi/notes/iwasawa-ch05.html))
gives \(L(0,\chi_t\rho)\) for \(\xi\ne1\), of conductor \(9n\).
The finite Bernoulli formula gives the displayed sum, including
the imprimitive factor two at \(\xi=1\). These evaluations separate
the rational group algebra. Thus \(\Theta\) is integral at three.
In fact grouping by \(k\bmod9\) kills each numerator modulo nine
by summing \(\chi_t\) modulo \(n\). Each such class also gives
a numerator divisible by \(n\), since
\(\sum_{k=1}^n k\chi_t(k)=-nh\). Reduction by \(\gamma\mapsto1+\epsilon\) gives
\(2h+a\epsilon\). The first layer alone does not determine the
full derivative by interpolation, since adding
\((1+T)^3-1\) changes that derivative by three.

For clarity, the minus norm limit \(\mathcal U\) has characteristic
ideal \((F_t)\) for the conjugation action on the unramified Galois
group. The unique prime over three is totally ramified throughout
and its class is plus. Hence norm identifies
\(\mathcal U/(\gamma^{3^i}-1)\) with the minus class group at
layer \(i\), as in the control argument linked above. At our two
layers this gives all of \(A_i\). Indeed the real cubic \(U\) has
class number one by the Minkowski bound \(3!\sqrt{81}/3^3=2\)
and inertness of two by \(z^3-3z+1\bmod2\). The plus part comes
from the real subfield by norm and extension, since two is a unit.
In particular \(A_1/TA_1=A_0\) via norm.

As \(A_0\) is cyclic nontrivial, Nakayama gives one generator of
\(\mathcal U\) over \(\Lambda=\mathbf Z_3[[T]]\). There is exactly
one relation up to generating the ideal. Indeed \(T\) is injective
on the finite free \(\mathbf Z_3\)-module \(\mathcal U\), since the
cokernel is finite. Thus the relation ideal modulo its product
with \(T\) identifies with \(3^e\mathbf Z_3\) at zero. Lift a
generator and apply Nakayama. The resulting principal ideal is
the characteristic ideal, so
\[
 A_1\simeq R_1/(\Theta),\qquad
 A_1/3A_1\simeq\mathbf F_3[T]/(T^3,\overline F_t).                \tag{18}
\]
The second quotient has dimension one if \(a\ne0\) and at least
two otherwise. It maps onto the stated dual numbers exactly in the
second case. Scale by a unit to obtain the prescribed reduction
using the norm quotient. Conversely a surjection forces dimension
at least two. This is an unramified elementary abelian extension
of \(K_1\) with Galois-stable kernel by class field theory, split
above three since the prime class is plus.

There is no minus capitulation from \(K\) to \(K_1\).
If an extended ideal becomes principal, dividing the conjugates
of a generator by itself gives an injective map of the capitulation
kernel into \(H^1(\langle\gamma\rangle,\mathcal O_{K_1}^\times)\)
(a coboundary allows an invariant generator). Conjugation acts
trivially on this cohomology since \(v/\bar v\) for a unit is
a root of unity of order prime to three, as in the proof of (14).
If \(a\ne0\), write \(A_1=C_{3^k}\). Trivial action would make
norm an isomorphism and extension after norm multiplication by
three, contradicting injectivity. Thus \(\gamma\) acts by
\(1+3^{k-1}u\) with \(k\ge2,\ u\ne0\bmod3\), the nontrivial
solutions of the cube equation. Coinvariants give \(k-1=e\).
Evaluating \(\Theta\) at this scalar modulo \(3^{e+1}\) gives
\(2h+3^e u a=0\), proving (16).

Finally \(\gamma\) acts on the two cyclic targets modulo nine by
\(4^2=7=1-3\) and \(4^4=4=1+3\), respectively. By (18) a
surjection exists just when \(F_t(-3)\) or \(F_t(3)\), respectively,
vanishes modulo nine. In each case every one of six unit images
of the generator works. This proves (15). \(\square\)

Write \(E\) for existence of the elementary abelian quotient.
The alternatives on \(H=3\) are exhaustive.

| Base order | Coefficient | \(N_t\) | \(N'_t\) | \(E\) | Example \(n\) |
|---|---|---:|---:|---:|---:|
| \(e=1\) | \(a=b\) | 1 | 0 | 0 | 31 |
| \(e=1\) | \(a=-b\) | 0 | 1 | 0 | 139 |
| \(e=1\) | \(a=0\) | 0 | 0 | 1 | 211 |
| \(e\ge2\) | \(a\ne0\) | 0 | 0 | 0 | 199 |
| \(e\ge2\) | \(a=0\) | 1 | 1 | 1 | 1399 |

In (3), \(C=0\) exactly for \(e\ge2\) by cyclicity, and \(D=0\)
exactly for \(N'_t=1\). Indeed the second lift in the averaging
proof of (3) has character \(\chi\nu/\omega=\chi\nu^4\bmod9\),
pairing a nonzero scalar times \(D\), and the same exact local
conditions. Its left kernel gives the reductions in (10) with
that character. As \(N_t=1\) tests \(C+D=0\), the table also
shows \(E=1\) exactly for \(C=D\) over \(\mathbf F_3\).
Thus on \(H=3\) the valuation-one event is the disjoint union of

* exactly one of \(9\mid h\) and first-layer rank growth, and
* \(A_1=C_9\) with \(\gamma\) acting by four.

The second case forces \(A_0=C_3\) by coinvariants. On \(G=1\)
it is equivalent, within \(e=1,\ H=3\), to the local ninth-power
test on the real fundamental unit in (5).

## A one-sided coefficient estimate

Use the following three choices of population \(P_i\) and weights.
The two narrower populations distinguish the mirror ranks. Put
\(m=(H-1)/2\) as in (6), and \(v_i=m w_i\).

| \(i\) | \(P_i\) | \(w_i\) | \(\mu_i=\lim\mathbf E_X w_i\) |
|---|---|---|---:|
| \(*\) | \(H=3\) | \(m\) | \(1/2\) |
| \(0\) | \(H=3,\ G=1\) | \((H-G)/2\) | \(1/3\) |
| \(1\) | \(H=3,\ G=3\) | \((G-1)/2\) | \(1/6\) |

Here \(w_i\) counts lines in \(Y\), respectively all, nontrivial
at three, or trivial at three by reflection. Thus \(v_i\) counts
pairs of a cubic field and such a line on the same discriminant.
Define the two upper frequencies
\[
 \delta_i=\limsup_X\Pr_X(a=b\mid P_i),\qquad
 \eta_i=\limsup_X\frac{\mathbf E_X[v_i{\bf1}_{a=b}]}{\mathbf E_Xv_i},
\]
setting the numerator summand to zero at \(H=1\).

**Proposition (Coefficient thresholds).** Let \(p_i\) be the lower
proportion in the whole progression satisfying \(P_i\), (2) and
\(J'=1\). Then
\[
 p_i\ \ge\ \mu_i\left(\frac32(1-\eta_i)-\frac16\right)
       \ \ge\ \frac{\mu_i}6(4-5\delta_i).                        \tag{19}
\]
It suffices to prove \(\delta_i<4/5\) or \(\eta_i<8/9\) for **any
one** row. The stronger \(\delta_*<2/3\) would give \(p_*>1/18\).

*Proof.* The moments used above give
\(\mathbf E_X HG\to10/3\), since \(HG=G^2+2G^2j\) in the starting
pool proof. Hence
\[
 \mathbf E_X[H w_i]\to4\mu_i,\qquad
 \mathbf E_X v_i\to3\mu_i/2,\qquad
 \mathbf E_X[w_i(J'-1)/2]\to\mu_i/6 .
\]
For the middle row subtract the last row from the first.
Pointwise \(w_i(9-H)/6\le{\bf1}_{P_i}\le w_i\), so
\(\liminf\Pr_X(P_i)\ge5\mu_i/6\) and the upper limit is at most
\(\mu_i\). Also
\[
 v_i{\bf1}_{a\ne b}
   ={\bf1}_{P_i,\ a\ne b}
   =w_i{\bf1}_{a\ne b} .
\]
Indeed higher ranks force equality and on \(H=3\) each relevant
weight is one. Thus the lower mean of the middle term is exactly
\(3\mu_i(1-\eta_i)/2\), at least \(5\mu_i(1-\delta_i)/6\).
The doubled exceptions cost at most \(\mu_i/6\) by the last mixed
moment. This proves (19). \(\square\)

For the full row the single-occurrence bound in (13) gives
\(\delta_*<4/5\) by dividing its strict upper bound \(1/3\) by
the lower mass \(5/12\). Conversely \(\delta_*<2/3\) gives the
single-occurrence bound by the upper mass \(1/2\). The marked
criterion \(\eta_*<8/9\) is equivalent to the full cosine criterion
in (6), since both ask for lower mass greater than \(1/12\) with
\(v_3(B(t))=1\). In first-layer terms it would already suffice to
count \(A_1=C_9,\ \gamma=4\) alone with lower mass above \(1/12\),
or to prove that exactly one of \(9\mid h\) and rank growth occurs
on a lower fraction above \(1/5\) of \(P_*\). The latter test uses
no choice of generator.

### What the marked count supplies

One can use the primitive marks before removing them. In
[Bhargava, Theorems 4–6 and Proposition 8](sources/bhargava-ternary-cubic-2612.02815v1.pdf#page=8)
give a pair the extra weight \({\bf1}_{a=b}\), constant on its marks.
Keep both signs of a virtual unit, giving the same factor two in
the numerator and denominator. For the two restricted rows use
the local cube class of the virtual unit. The following comparison
does not require a counting theorem for the extra weight.

Indeed use the normalized imaginary quadratic lattices and primitive
sums in the [mark removal argument](HECKE_THREE_SELMER_AVERAGES.md#a-character-and-a-virtual-unit-at-the-same-split-prime),
now without a residue restriction on the marking vector. For a
nonnegative smooth discriminant weight away from zero and a fixed
smooth mark weight of positive integral, divide by the mark scale
\(R^2\) and the common archimedean constant. On lattices with
shortest length at least \(\epsilon\) the resulting weight per lift
tends uniformly to one by summing the eight primitive residue classes.
The total multiplicity is \(O(X)\). On thinner nonidentity lattices
the primitive weight stays bounded by the triangle argument and
the total multiplicity is \(O(X\epsilon^2)+o(X)\) by Theorem 4.
The identity has no qualifying mark for fixed \(R\) and large \(X\).
Thus the absolute error divided by \(X\) tends to zero in the order
\(X\to\infty\) (upper limit), \(R\to\infty\), \(\epsilon\downarrow0\).
The same domination works for interval cutoffs by smooth approximation
and the unrestricted second moment. In particular a strict saving
from \(8/9\) uniform as \(R\) grows in the marked ratio suffices.
Theorem 6 allows fixed congruences on the first cubic and the marked
coefficient. The extra test (17) varies with the discriminant.

The [abstract distribution above](#density-and-a-signed-cubic-count)
shows exactly where this argument stops. On \(H=3\) assign \(e=1\),
\(a=b\) when \(J'=1\) and \(a=-b\) when \(J'=3\).
On \(H=9\) take \(a=b=0\). This gives
\(\delta_i=4/5,\ \eta_i=8/9\) in **all three rows**, and no simultaneous
success. These are formal assignments consistent with the displayed
size moments and the rank-one alternatives. They say nothing about
realization by fields. A strict improvement needs arithmetic information
beyond those moments.

### Comparison with first-layer heuristics

[Ellenberg–Jain–Venkatesh, Conjecture 1.3 and §2.3](https://www.math.ias.edu/~akshay/research/ejv.pdf)
model the Iwasawa \(\lambda\)-invariant. On \(H=3\), (18) gives
\(\dim A_1/3A_1=\min(3,\lambda)\) where \(\lambda\) is the order
of \(\overline F_t\) at zero. Thus \(\lambda=1\) detects a nonzero
coefficient, leaving its sign undetermined. Compare
[Kundu–Washington, §§5–7, especially Proposition 7.1](https://arxiv.org/pdf/2410.06193)
and [Jha–Kundu–Laxmi–Washington, Corollary 5.2, Heuristics 6.1–2 and (9)–(10)](https://arxiv.org/pdf/2610.10452v1)
for nonsplit primes and cyclic nontrivial base group.

For orientation, apply their inverse module automorphism weights
**heuristically** at fixed \(e\), fixing the arithmetic generator.
In the first-layer list write \(S=1+\gamma+\gamma^2\). The modules
with relations \(T^r+c3^{e-1}S\), \(r\ge1,\ c=1,2\), have weights
\(1/(2\cdot3^{e+r-1})\) each. Indeed the determinant of multiplication
by the relation on \(R_1\) has valuation \(e+r\), by the three
character values. Automorphisms of the cyclic quotient are its units,
a fraction \(2/3\) since the residue field is \(\mathbf F_3\).
For \(r=1\) the cyclic groups have \(\gamma=1-c3^e\), by evaluating
the relation modulo \(3^{e+1}\). For \(r>1\) the rank grows by
reduction modulo three. Normalizing at fixed \(e\) gives mass
\(1/3\) to each cyclic action and \(1/3\) to growth. Thus (15)
selects mass \(1/3\) for every fixed \(e\), the \(c=1\) action
if \(e=1\) and growth otherwise. These weights are conjectural
on the progression. Even estimates at each fixed \(e\) would need
control of the tail to justify averaging over \(e\).

**Open question (Positive density).** Prove positive lower density
for \(v_3(B(t))=1,\ J'=1\). The bound (13) is equivalent to the
signed estimate \(\limsup\mathbf E_X W<1\). The single-occurrence
variant of (13) or the cubic-field bound in (6) also suffices.
Equivalently for the full cosine test, seek a marked coefficient
frequency below \(8/9\). The rank-one frequency below \(4/5\)
in either mirror population also suffices by (19). These strict
estimates remain open here.

## Exact controls and scope

From the repository root with PARI/GP 2.15.4 run the
[checker](hecke-slice-profiles/replay/three_primary_twists.gp).

~~~sh
gp -q -f -s 64M research/arithmetic/hecke-slice-profiles/replay/three_primary_twists.gp </dev/null
~~~

It checks the five rows by certified class groups, fundamental units
and the two finite formulas for \(B\), together with the cancellation
at 31. It also checks both versions of (10) directly on eleven
certified sextic fields. Here \(a\) comes from (17), computed
independently of (1) and the class group action.

| \(n=-t\) | \(a\) | \(6N_t\) | \(6N'_t\) | \(\dim A_1/3A_1\) | Elementary surjections |
|---:|---:|---:|---:|---:|---:|
| 7 | 2 | 0 | 0 | 0 | — |
| 31 | 2 | 6 | 0 | 1 | 0 |
| 139 | 1 | 0 | 6 | 1 | 0 |
| 199 | 1 | 0 | 0 | 1 | 0 |
| 211 | 0 | 0 | 0 | 2 | 6 |
| 1399 | 0 | 6 | 6 | 2 | 6 |
| 5827 | 2 | 0 | 6 | 1 | 0 |
| 4027 | 0 | 18 | 18 | 2 | — |
| 247 | 2 | 0 | 6 | 1 | 0 |
| 1219 | 1 | 6 | 0 | 1 | 0 |
| 2515 | 0 | 0 | 0 | 2 | 6 |

The last three rows have \(n\equiv4\bmod27\) and full class numbers
\(6,2,4\) for discriminants \(-n,3n,24n\), respectively. Thus
\(b=1,\ G=J'=1\), and the same marked data at three through 27
can be matched by the argument after (5). All three coefficient
residues occur even with these data fixed.

In detail, for \(z=\zeta_9+\zeta_9^{-1}\) use the generator
\(\sigma:(w,z)\mapsto(-w,z^2-2)\) of \(\Delta\). On the certified
class group write \(D\) for the diagonal relation matrix and \(C\)
for the matrix with columns the classes of the images of the
generating ideals under \(\sigma\). Enumerate all row vectors \(v\)
modulo nine with \(vD=0\) and \(v\bmod3\ne0\). The conditions are
\(vC=-4v\) and \(vC=-7v\), respectively. This tests the quotient
action directly, without decomposing a module at a prime dividing
\(|\Delta|\). At \(n=139\) the cyclic class group has order 63 and
\(\sigma\) acts by 38, congruent to \(-7\) modulo nine. Thus omitting
the action test really changes the answer. At \(4027\) one has
\(\mathrm{Cl}(K)=C_3^2\) and \(B(t)=-92772\) of valuation three.
By (4) this forces \(A=C_9\oplus C_3\) and hence 18 elements of
order nine, agreeing with the three fields over one cubic class.

The checker tests the augmentation and action of (17), norm
coinvariant order, the congruence with (1), and (16) when applicable.
In the last column it counts both nonzero reductions on \(H=3\)
and skips other ranks. Put \(T=C^2-1\). Enumerate rows \(v\)
modulo three killing \(D,T^2,C^3+1\) with \(vT\ne0\).
The map is \(vT+\epsilon v\), so this counts exactly the indicated
surjections. When one exists there are six by (18), one for each
unit of the target.

These are internal finite checks. They do not estimate the
limiting proportion or independently verify the external theorems.
