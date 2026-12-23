# Prime-level depth from the cubic field

Here \(K\) is cubic of discriminant \(-N\), \(N\) prime, with odd class
number and complete splitting at 2. Use the norm \(-1\) fundamental
unit \(\eta\) and the notation \(u=1+U_N,\ r=\dim C/uC\) of
[Volume I, paper 1, Theorem B.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex).

For the general field formula see [the Frobenius word](#prime-depth-from-a-frobenius-word). The [two small fields](#two-small-fields-for-pattern-117) determine whether pattern 117 has depth four, five or at least six. The [tail model](#a-model-for-the-tail) separates the compact group law from the arithmetic heuristic.

## Test fixed before the stored-table comparison

The two controls 2351 and 5791 are known. The following proposed
rules concern the full repeated-pattern samples. The test is
retrospective. The separate field selection at 59471 came later.

* For \(557\), predict \(r=3\). At the exceptional dyadic embedding,
  the first coefficient on the adjusted Frobenius is the identity.
  In a putative fourth-order quotient, the corrected second lower
  entry is a character of \(K\). Even valuations and the inertia
  equation force its value on that Frobenius to be zero, whereas
  the ordered product requires it to be one.
* For \(117\), predict \(r\ge4\). Frobenius is trivial to first
  order. The same character on the three embeddings should make
  its second coefficient scalar, including the mixed \(ux\) term.
  This would contradict integral nonscalarity if \(r=3\).
  The sharper guess \(r=4\) for 5791 is calibrated on that known
  control. No uniform upper bound for \(117\) is assumed.

In particular the candidate unit in the trace quotient is \(\eta\).
The norm-one class \(-\eta\) appears in a projected lower entry.
Its full tangent has invertible first inertia matrix, precluding a
lift with a nonzero parameter square. The first failed extension
from length \(r\) to length \(r+1\) has obstruction in degree \(r\).
The comparison below proves maximality among refined lifts.

## Arithmetic conclusions

The [structure proof in Volume I, paper 1, §5.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex)
starts with the Fricke count. The socle lift gives \(uA=uC\),
so \(r+\dim uC+1=2+2\dim uC\) and \(\dim A=2r\).
This also embeds \(C/uC\) into \(A/uA\). The Hecke input to the
universal power relations consists of two readings on this quotient.
The integral minus-sign image detects the leading lower entry
and word parity bounds the trace. The proof of both relations below
works before mapping to the Hecke algebra. Modulo the sign the
ordinary trace difference vanishes. The two readings give its
next coefficient in the repeated patterns. Only §5.4 constructs a
flat continuation realising this coefficient.

The depth corollary in §5.2.1 then works modulo the sign.
If the adjusted Frobenius is scalar through degree \(i-1\)
and has nonzero lower entry in degree \(i<r\), then \(r=i+1\).

On the cubic subgroup write \(Z=R_{21}/R_{11}\) for the slope in
the level-inertia basis and \(Z_i=[x^i]Z\). Put \(D=-N\).
The second and third cochain equations are
\[
 \partial Z_2=\chi_D\smile\chi_{-\eta},\qquad
 \partial Z_3=\chi_{D\eta}\smile\chi_{-\eta}.
\]
Correcting \(Z_2\) by the first diagonal coefficient gives a global
unit character. This forces \(r=3\) for 557 and \(r\ge4\)
for 117. For 117 the [Hilbert symbol](#two-small-fields-for-pattern-117)
decides equality.

**Integral comparison at all depths.** For the fixed determinant
finite flat ordinary problem of [Volume I, paper 1, §3.4](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/local-equations.tex)
with a chosen dyadic unit and trace two on tame inertia, the natural
map \(\mathcal R\to\mathcal T\) is an isomorphism under the hypotheses
at the top of this note. Pattern 135 is the elementary case. For
117 and 557 use Lemmas 3.6 and 3.7.

In every sufficiently deep radical quotient \(S\) of
\(B=\mathcal R/2\), the trace ring \(C_S\) has embedding dimension
two by the row bound and its quotient \(C\). Inertia entries generate
its radical, so the ordered identity and ordinary polynomial give
\(\dim S\le\dim C_S+1\). Twist by \(1+u\xi\), with \(\xi\) the
character of \(\mathbb Q(i)\). The twisted traces generate a
monogenic ring \(C'_S\). Indeed the level row vanishes and the
inertia characters are unit classes by finite flatness of the
**original** module and vanishing of inertia products. Thus
\(C_S=C'_S[u]\). Normalise and shear over \(C'_S\), reducing the
chosen basis downstairs. With \(x\) the upper inertia entry,
\[
 C'_S=\mathbb F_2[x]/x^L,\quad L\ge r,\quad
 H_0=\begin{pmatrix}0&x\\\kappa&0\end{pmatrix},\qquad
 M_0=\begin{pmatrix}d&b\\\ell&d+s\end{pmatrix}.
\]
In \(A/uA\) the upper left entry of the ordered
equation gives \(x\ell=0\). Thus \(\ell\) lies in the top
line of \(C/uC\). If it vanished one could
subtract a multiple of the inertia difference to kill the upper
entry. The diagonal trace error pairs with a diagonal entry of
\(\rho(\tau)+I\) divisible by two on the integral minus-sign image.
After division by two the ordinary unit would lie in the trace
image there, contradicting the two class forms. Hence
\(\ell=x^{r-1}\) modulo the sign.

For both repeated patterns the residual kernel modulo \(u\)
is generated in the image by three conjugate inertia involutions.
Its binary characters have even valuations everywhere finite
by the local conditions. The normal closure has odd class
number by descent over \(K\), so the units bound the number
of generators by three. The linear matrix coefficients attain
this bound on the three conjugates.

For a suitable parameter \(y\), even words have trace in
\(\mathbb F_2[y^2]\) and odd words in
\((y^2+y^3)\mathbb F_2[y^2]\). This follows from the trace
identity for determinant-one matrices and the products of
at most three distinct letters. The ordinary equation says
that multiplying Frobenius by the inertia generator leaves
the trace unchanged. Thus the trace belongs to both spaces,
whose intersection lies in \((y^{r-1})\) modulo \(y^r\).

We have \(x\kappa=0,\ b\in(x^2)\). Reduction modulo \(x^r\)
gives \(\ell=x^{r-1}e\) for a unit \(e\) and \(s\in(x^{r-1})\).
Set \(\beta=(1+u\xi(\sigma_*))\alpha\). In \(S\) itself
\[
 (uI+(1+u)H_0)(M_0-\beta I)=0.
\]
Here \((1+u)u=u\), so multiplication by \(1+u\) puts
this in the form of Lemma 3.5(1). Write \(\kappa=xk\). Multiply the upper right equation by \(k\).
Since \(x^2 k=0\) we get \(\kappa(d+\beta)=0\).
The lower left gives \(u\ell=0\), hence \(ux^{r-1}=0\).
Now \(us=\kappa b=0\), hence \(u\operatorname{tr}F=0\), so the lower right gives \(u(d+\beta)=0\).
The upper left gives \(x\ell=0\), hence \(x^r=0\). These relations
pass to the inverse limit. They bound every such \(S\) by \(2r\),
already attained by \(A\). Torsion freeness of the integral target
and Nakayama give the isomorphism. The zero relations are asserted
modulo two.

**A lifting invariant.** With \(U_N=1\) the special fibre is
\(\mathbb F_2[x,z]/(x^r,xz,z^2)\). The largest length \(n\)
admitting \(x\mapsto t\) over \(\mathbb F_2[t]/t^n\) is \(r\).
For \(2\le n\le r\) the extra mark permits \(z=0\) or \(t^{n-1}\).
In the repeated patterns the upper left entry of the ordered product
has coefficient one in degree \(r\) on every attempted extension
from length \(r\) to \(r+1\). This test uses \(x\ell\) and neither
unknown coefficient of degree \(r\). See the [common lifting
calculation](HECKE_DEFORMATION_COMPARISON.md#adjoint-classes-and-the-next-relation)
for the difference between this local equation and a global Massey
power. In particular at 10487 a cup which is a coboundary supplies
a fourth reading via a corrected primitive. It obstructs the
marked lift in degree five.

[Wake and Wang-Erickson, Theorem 14.0.1](https://arxiv.org/pdf/1707.01894)
treat Eisenstein deformations at \(p>3\) with specified defining
systems. The comparison above supplies the separate input required
for the present irreducible system at 2.

## Dyadic contact

[Theorem I.1.3.6](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/local-equations.tex) is local.
Let \(B\) be complete Noetherian local over its finite residue
field of characteristic two. Let \(\rho\) over \(B\) have determinant
one, trivial residual action and finite flat Artinian reductions
at a place unramified over 2. Use \(M\) for any Frobenius lift,
\(H_i=\rho(i)-I\) for inertia and put
\[
  \Delta=(\operatorname{Tr}(H_i M):i\in I),\qquad
  \mathfrak i=(\text{entries of all }H_i).
\]
The finite flat test in §3.1 gives \(H_iH_j=0\). The identity
\(\operatorname{Tr}(H_iM)H_j=H_iMH_j+\operatorname{adj}(M)H_iH_j=0\)
gives \(\mathfrak i\Delta=0\). The trace differences are independent
of the Frobenius lift. If \(B\) has embedding dimension one and
some inertia difference has nonzero square-zero first coefficient,
then \(\Delta\) is generated by that trace difference. Imposing
both ordinary equations and adding a unit gives
\[
  \bar B[z]/(\mathfrak m_{\bar B} z,z^2),\qquad \bar B=B/\Delta.
\]
The ordinary trace equation equates the traces at \(i\sigma\)
and \(\sigma\), since the marked character is unramified.
Here \(\mathfrak i=\mathfrak m_B\), so a nonzero \(\Delta\)
excludes the power series ring, where the parameter is regular.
The remaining one-parameter quotients are Artinian and a nonzero
\(\Delta\) is the entire socle. The image and ideal are intrinsic. The splitting uses a choice
of unit lift. Sufficiency follows by checking both ordered
products with Frobenius, then expanding arbitrary words.
For several such restrictions of the same one-parameter ring,
with independent marks and no further equations, take the sum
of the trace ideals and tensor the marked rings. For \(s\) places
and finite image of length \(h\) the resulting length is
\(h+2^s-1\) and type two. This does not account for the Hilbert
block at norm 40289, which has four unit directions at one dyadic
place. The weight-one criterion in Theorem I.2.5.1 detects the mark
when there are two representation directions after fixing the sign.

The converse from trace vanishing fails already over
\(B=\mathbb F_2[x,y]/(x^2,y^2)\). Use the commuting actions
\(I+xI+y e_{12}\) for the unit character of \(-1\) and
\(I+y e_{21}\) for the unramified quadratic character. The module
passes the finite flat test. All trace differences vanish but
\(xy\) occurs in the lower left of the ordered product independently
of the mark. Nor is the unramified character algebra \(k[P]\)
a smooth base in general. A cyclic factor already imposes its
truncation relation on the shift.

## Scalar local obstructions

The scalar obstruction lemma used in [Theorem I.1.5.4](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex)
works for an odd-degree extension \(K/F\), permutation coefficients
on its embeddings over \(\mathbb F_2\), and a finite set \(\Sigma\)
including the ramified, infinite and dyadic places. Classes in
degree two locally zero away from 2 and scalar at all dyadic places
form an extension of the sum-zero space of dyadic invariants by
\(\mathrm{Cl}_\Sigma(K)/2\). The latter uses the ordinary class
group modulo the primes over \(\Sigma\). Indeed Shapiro and
[Milne, I, Theorem 4.10(a,b)](sources/milne-arithmetic-duality-2006.pdf)
identify the localisation kernel and the exact image. The unique
nonzero invariant linear functional sums coordinates and is the
identity on the scalar line. The class group identification uses
[Milne, Theorem 0.5 and II, Proposition 1.11](sources/milne-cft403.pdf).
Thus one dyadic place of the base and odd class number suffice
for this vanishing. Complete splitting in the cubic enters the
matrix calculation and the simultaneous local corrections. The
boundary examples in Volume I, paper 3, §5.6 do not exhibit a nonzero obstruction class.

## One further finite flat lift

[Theorem I.1.5.4](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex) applies after
setting the tame marks to one in Theorems B.1 and 5.3. Write
\(h=r,j\) respectively, \(X=x,c\) and \(D_n=\mathbb F_2[t]/t^n\).
Keep the determinant, ramification, tame equations and finite
flatness. Remove the dyadic mark and both ordinary identities.
The resulting ring is \(D_{h+1}\) via \(X=t\), and
\[
 \operatorname{Tr}\rho(\tau\sigma_*)-\operatorname{Tr}\rho(\sigma_*)=t^h.
\]
Thus the global matrix defining system extends when ordinarity
first fails. The following step is excluded by the nonzero
\(H(M-I)H=t^{h+1}e_{12}\) since finite flatness forces products
of inertia differences to vanish.

The determinant-one obstruction lies in the preceding scalar
subspace, hence vanishes. The local cup computation forces
the last inertia coefficient to be strictly upper triangular.
Global Kummer corrections restore the unit entries at 2, the
level mark and the extra tame conditions when present.
By Theorem 3.6 the marked length \(h+1\) gives ordinary
image length \(h\) after removing one mark direction. A flat
continuation of length \(h+1\) therefore forces the nonzero
trace ideal, so the flat length is exactly \(h+1\).
The complete argument and conditions are in §5.4. The global
vanishing is for this defining system only. Forgetting every
dyadic condition allows a second tangent, the scalar twist by
the character of \(2\). It preserves the tame marks but has odd
dyadic valuation. The formal parameter disc presents the two
finite quotients. A global representation on it has not been
constructed.

At 431 use the field of \(y^3-y-8\), unit \(6y-13\), and \(T_3+1\).
The last rings at 431 and 10487 are \(D_2,D_5\), with lower
Frobenius entries \(t,t^4\). For each, the ordinary unit may be
\(M_{22}+a t^{h-1}\) for either binary coefficient before it is
prescribed. Both give next ordered defect one in degree \(h\).
The unit ambiguity of the corrected primitive at 10487 has zero
Frobenius reading. Neither example is a fresh blind prediction.

## One field calculation for both depths

[Volume I, paper 1, §5.4.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex) computes
\(L=\dim R_{\rm fl}\) with the tame marks fixed. The first failed
flat length is \(L+1\). The last ordinary length is \(h=L-1\),
so the prime and raised blocks have lengths \(2(L-1)\) and
\(4(L+1)\) respectively. No prior knowledge of \(h\) enters the tests.

Use the small-extension criterion of Proposition 3.3 in the single
trace coordinate. At prime level pair the inertia difference with
a lift of a three-cycle. At the repeated root use the prescribed
inertia coefficient. At precision \(n\), the congruence kernels are
elementary abelian, so \(n-1\) successive maximal elementary quadratic
extensions of the residual field with the allowed ramification suffice.
Test finite flatness by vanishing products of inertia differences
and unit characters after unramified extension as in §3.1.
Representability fixes the strict class of any solution normalised
by \(X=t\). At precision \(n\), multiply any matrix lifts of
\(H_\tau,M-I\) modulo \(t^{n+1}\) and read the degree \(n\)
trace. Both factors are in \((t)\), so unknown coefficients do
not enter. The first nonzero result occurs at \(n=h\), one
degree before building the full flat solution, and coincides
with the first nonzero lower entry test. This is a termination
proof. Shorter norm tests beyond the fourth reading and a
distribution law inside the last density bin remain open.

## Prime depth from a Frobenius word

**Corollary (A finite formula for prime depth).**
In the prime family above take the normal closure \(\Omega\) of
\(K\). For \(b\ge2\) take \(\lceil\log_2 b\rceil\) successive
maximal elementary abelian \(2\)-extensions unramified outside
the dyadic places. Retain the largest intermediate field \(E_b\)
over \(\Omega\) whose dyadic completions lie in the field of
square roots of units over \(\mathbb Q_2^{\rm nr}\). At a dyadic
place take local lifts \(\tau,\sigma\) of the reciprocity images of
\(-1,2\). Choose \(v\) of order three lifting a residual three-cycle
and write \(\sigma\) as any word \(W\) in
\(\tau_i=v^i\tau v^{-i}\) for \(i=0,1,2\) over \(\Omega\).
Let \(a_d\) be the parity of subsequences of length \(d\) with
nonzero first and last indices and distinct neighbours. Then
\[
  \min(r,b+1)=\min\left(b+1,1+\min\{d\ge1:a_d=1\}\right),
  \qquad \min\varnothing=\infty .
\]

The [proof](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex)
uses the prime row of the flat contact theorem and the three-involution
calculation. Odd class number of \(\Omega\) follows as in trace parity,
also in pattern 135 because each of \(-1,\eta,-\eta\) is nontrivial
modulo four at some embedding. Quadratic characters come from units.
The three conjugate units have pairing matrix a permutation on the
three inertia elements. This proves generation by the Frattini test.

To impose the local condition inside the finite tower, base change the
dyadic completion by an unramified extension whose degree is a multiple
of the order of its Frobenius lift. The remaining image is inertia.
Keep its elementary abelian quotient detected by Kummer characters of
units and divide the global group by the normal closure of the discarded
local kernels at all dyadic primes. Further unramified base change
preserves valuation parity. The binary finite flat test ensures that
the relaxed representation reduced modulo \(t^{\min(b,r)}\) factors
through this quotient over \(\Omega\). Indeed the congruence filtration
at exponents \(1,2,4,\ldots\) has elementary abelian steps by multiplication
of matrices. The extra initial inertia factor supplies the one degree
of precision lost by truncation. For \(H=\rho(\tau)-I,\ V=\rho(v)\)
in the full flat lift and \(y=\operatorname{Tr}(HV)\) we have
\(HV^{\pm1}H=yH\), so the coefficient sum evaluated in \(y\)
is the ordinary trace defect through degree \(\min(b,r)\).

Equivalently the formula is the order of
\(X(\prod_{i\in W}(I+Xn_i))_{21}\), in word order, truncated at
\(b+1\), where \(n_0=e_{12}, n_1=e_{21}, n_2=I+n_0+n_1\).
This gives a short polynomial calculation once the word is known.
Taking \(b=\lfloor(N+1)/24\rfloor\) suffices by the dimension of
the whole prime cusp space. The ambient number fields can be large.
No claim about efficiency or canonical coefficients after the first
nonzero one is needed. The use of Magnus coefficients of Frobenius
has a precedent in [Kuramoto, §2](https://arxiv.org/pdf/2509.00667v2#page=7).
His real quadratic triple-symbol hypotheses do not supply this
dyadic trace identity.

## Two small fields for pattern 117

**Corollary (The first two decisions for 117).**
At the exceptional prime \(\mathfrak p\), where \(\eta\equiv7\bmod8\),
choose \(\mathfrak p^a=(\pi)\) with \(a\) odd. For example take
\(a=h(K)\). Set \(\alpha=(\pi/2^a)\sqrt{-\eta}\) at this prime. Then
\[
 r=4 \quad\Longleftrightarrow\quad
 (\alpha,2)_2=-1 \quad\Longleftrightarrow\quad \alpha\equiv\pm3\pmod8 .
\]
If the symbol is \(+1\), take a dihedral quotient of order eight of
\(\operatorname{Gal}(E_4/\Omega)\) with reflection coordinates
\(\chi_{\eta_1},\chi_{\eta_2}\) for the other two conjugates. Then
\(r=5\) for nontrivial central Frobenius and \(r\ge6\) for trivial
Frobenius.

The [proof](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex)
uses the [dyadic symbol formula, Theorem 10.9](https://math.mit.edu/classes/18.782/2023sp/LectureNotes10.pdf).
For odd units \(v\), \((v,2)_2=(-1)^{(v^2-1)/8}\).
All global units are \(\pm\eta^j\) and pair trivially with 2. Hence
changing the sign of the root, replacing \(\eta\) by its inverse
or multiplying \(\pi\) by a unit preserves the test. For a second
odd principal power \(\mathfrak p^{a'}=(\pi')\), the ratio
\(\pi^{a'}/(\pi')^a\) is a global unit and both exponents are odd.
One needs only \(-\eta\bmod16\) to find its square root modulo eight up to sign.

For words with even counts write \(p_{ij}=p_{ji}\) for the parity of
the subsequences \(ij\) for \(i\ne j\). In the fixed dihedral field
\(\Omega(i,\sqrt\eta,\sqrt{\pi\sqrt\eta})\), \(i^2=-1\), the central
value is \(p_{10}+p_{20}=a_3\). Locally at the exceptional place,
put \(t_0=\sqrt{-\eta}\). The identity
\[
   \pi i t_0=\big((1+i)2^{(a-1)/2}\big)^2(\pi/2^a)t_0
\]
identifies the character after adjoining \(i\), which \(\sigma\)
fixes. This proves the first test by the symbol against \(2\).

For every relation in the group at \(b=4\), the same central identity
and its rotations give \(p_{01}=p_{02}=p_{12}\). To see why all vanish,
expand the flat matrices modulo \(t^3\). The three individual
second coefficients cancel by even counts. Equal-letter pairs give
zero and the opposite orders of each unequal pair contribute
\(p_{ij}(n_i n_j+n_j n_i)=p_{ij}I\). Thus the sum of three equal bits
is zero. Sending \(\tau_1,\tau_2\) to generating reflections and
\(\tau_0\) to the identity now respects every relation, proving existence.
Any two lifts of these reflection coordinates differ by a central
character, trivial on \(\sigma\) by its even counts. The even and odd
trace spaces give \(a_4=p_{12}\) when \(a_3=0\). One may take a word
at \(b=5\) to evaluate the trace. Its projection to \(E_4\) already
determines the answer.

## A model for the tail

**Lemma (Depth of a random word).**
With the matrices above, take Haar probability on the closure of
even words over \(\mathbb F_2[[X]]\). Then \(R=1+\operatorname{ord}_X g_{21}\)
satisfies \(\Pr(R\ge k)=2^{2-k}\) for \(k\ge2\).

The [index calculation in Volume I, paper 3, §6.5](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/distributions.tex)
gives an element of each lower-entry order. The subgroups defined
by divisibility by \(X^j\) need only be normal in their immediate
predecessors. Hence one gets the tail by successive index two,
without independence of arbitrary word coefficients. In particular
the zero lower entry has measure zero. Arithmetic words represent
finite Frobenius images and need not lift canonically to this compact
group. Only the stopping events have been shown to be well defined.

Count one eligible cubic field per isomorphism class with \(N\le X\).
This differs from counting each prime once when there are several
eligible systems. Write \(M_s(X)\) for counts of the three patterns,
and \(M_{\ge k}(X)\) for depth counts. The first two equalities
\(M_{\ge3}=M_{557}+M_{117}\) and \(M_{\ge4}=M_{117}\) are exact.
The heuristic, assuming \(M_{117}(X)\) grows unboundedly, is
\[
  M_{\ge4+a}(X)/M_{117}(X)\longrightarrow 2^{-a}
  \quad\text{for each fixed integer } a\ge0 .
\]
This only models Frobenius on the nested stopping events after
conditioning on the unit data. It requires no prediction for the
three initial pattern frequencies. A direct first test is to count
the two residue classes up to sign in the first decision above.

The 77 retained matches described under [replay and limits](#replay-and-limits)
give 35, 30 and 12 in patterns 135, 557 and 117. The unrestricted Haar
model would split the latter 42 equally. Within 117 the observed
survival counts through depths 4, 5, 6, 7 are 12, 4, 2, 1, against
12, 6, 3, 1.5. These are descriptive counts from the existing table.
In particular the rows for 10487 and 13487 have the same quadratic
class group \(C_{81}\), trivial cubic class group and pattern 117,
but tabulated lengths 10 and 8. This compares the two stored files
by level. It does not evaluate the new field tests on those rows.
The distribution in conductor order and unboundedness of prime
depth remain open.

## The fourth reading at 10487

The level was selected retrospectively from the 117 sample because
its stored half-length was five. The following proof uses only field
inputs in addition to the general prime-level argument. It does not
use the table as a lower bound.

For \(K\) defined by \(y^3-y^2+2y-40\) the class number is one and
its normal closure \(\Omega\) has class number 27. The conjugate
units \(\eta_1,\eta_2,\eta_3\) have residues \(7,1,1\) at the
chosen dyadic place. Normalise the slope by \(Z_2=d\) using the
parameter change \(x\mapsto x+x^2\) if needed. On \(G_\Omega\)
the third and fourth cochain equations are
\[
 \partial Z_3=\chi_{\eta_1}\smile\chi_{-\eta_1},\qquad
 \partial Z_4=\chi_{\eta_3}\smile\chi_{\eta_2}.
\]
The fourth is used only after proving \(r>4\). Conjugating by a
lift of the residual coordinate swap identifies the second upper
slope coefficient with \(d\) as well, since the commutator error
is scalar. This removes the unknown coefficient in the fourth
equation. The full calculation is in [Volume I, paper 1, §5.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex).

The [certificate](hecke-slice-profiles/replay/check_10487_field.py)
checks the three conjugate units and the explicit integral
unit of norm \(\eta_2\) over \(\Omega(\sqrt{\eta_3})\). The first
norm is immediate from the polynomial of \(\sqrt{\eta_1}\). The two corrections
use a generator of a prime over 2 in \(K\) and a generator of the
27th power of a prime over 2 in \(\Omega\). All six valuations are
then even. At both places with exceptional first embedding, the
two cubic odd parts are 7 and 1 while the two quartic odd parts are
5 and 5. The cochain differences are global unit characters modulo
squares since the class number is odd. All unit characters vanish
on the chosen Frobenius, proving independence of the corrected
readings. The shear affects the lower entry only from degree five
onward. Thus \(Z_3(\sigma)=0\), \(Z_4(\sigma)=1\) give \(r=5\)
and length ten. This is a retrospective arithmetic determination,
with no fresh modular-symbol replay at this level.

## Prediction at 59471 before constructing any modular symbols

The field-only search started above the retained prime file's upper
limit of 40000. The first 117 candidates 40559, 55127 and 59063
did not give a positive certificate in the unit search. We make no
claim about their lengths. At 59471 no prior block calculation was
found in the project inventory or commit subjects. The claim of a
fresh prediction concerns the multiplication test within this project. This test is selected
by a positive field certificate, not a random draw.

For \(K=\mathbb Q[y]/(y^3-y^2+26y-88)\) the class number is one.
The original prediction at revision `1287312c9` used a relative norm.
The current [field-only checker](hecke-slice-profiles/replay/check_59471_field.py)
recovers it by the Hilbert symbol. At the exceptional root \(146\bmod512\)
the two unit factors have residues \(1,3\) modulo eight up to sign.
Thus \(r=4\) and the top relation has \(f=0\). The good traces at 3, 5 and 7 all have residue one.
The unit is nonsquare at 3, square at 5 and nonsquare at 7.

With \(u=U_N+1=1+W_N,\ x=T_3+1\), predict
\[
 C=\mathbb F_2[u,x]/(u^2,ux^3,x^4),\qquad
 A=C\oplus\mathbb F_2 z,\qquad z\mathfrak m_A=0,\quad
 z\equiv T_2-1\pmod C .
\]
Thus the full length is eight, the Hilbert function is \((1,3,2,2)\),
the type is three and the Fricke rank in the regular algebra is three.
Test the two independent top products \(x^3,ux^2\), their annihilation
by \(u,x\) and the span of \(1,x,x^2,x^3,u,ux,ux^2,T_2+1\).
The full cuspidal homology component should have dimension sixteen
by characteristic-zero multiplicity one. No choice of primary component
may be made by matching this dimension.

## Outcome at 59471

The prediction was fixed in `1287312c9a6e30be872df05912f0b4a95e8240c6` before
the [symbol calculation](hecke-slice-profiles/replay/check_59471_symbols.py).
The script uses no field data beyond the level and the residual trace at 3.
It constructs relative homology by Manin symbols, eliminates a spanning
tree and takes successive preimages of zero under \(x\) to stabilisation.
The space has dimension 16 inside 9913. The ranks of \(x^i\) are
16, 12, 8, 4, 0. Those of \(ux^i\) are 6, 4, 2, 0. These are ranks on
full homology, double the regular ranks for these particular operators.
The two cubic operators are independent. The matrices in the prediction
span eight dimensions. Volume I, paper 1, Appendix B explains why no second system can
occur, using the leading terms of the two shifts and complex conjugation
on the four free chains. Among the 65536 candidate endomorphisms on the
top only zero and the identity are commuting idempotents.

Reading further products gave \(z=T_2+1+x^2\), \(T_5=1\) and
\(T_7=1+x+x^2+x^3\). These identities were not predicted.

The [deeper prime-level symbol tests](hecke-slice-profiles/replay/check_deep_symbols.py)
give the following cases with class number one and unit pattern 711.
These are measured depths. The vanishing of the two lower
readings follows from Theorem B.1.

| Level | Cubic | Length | r | Rank of (T₂+1)² on homology | u Tr F |
| --- | --- | --- | --- | --- | --- |
| 10567 | x³−x²−14x−40 | 12 | 6 | 0 | 0 |
| 10799 | x³−x−40 | 14 | 7 | 4 | 0 |

Multiplying by the unit \(T_2\) reduces the last test to
\(u(T_2+1)^2\). The second case has nonzero square but zero
correction. These are checks of the general trace argument.

## Fourier support from the prime depth

**Corollary (The largest Fourier exponent).**
Under Theorem B.1, let \(\mathcal U\) be the good primes inert in
\(K\), and \(\mathcal V\) those of type \((1,2)\) where \(\eta\)
is nonsquare at the degree-two prime. Choose any product \(d\) of
\(r-1\) distinct primes of \(\mathcal V\). For any binary cusp
form \(f\) in the block let \(W_{\rm all}\) count positive indices
\(n\le X\) with \(a_n(f)=1\), and \(W_{\rm sf}\) count only squarefree
ones coprime to \(2N\). Then for both counts
\[
  \lim_{X\to\infty}
  \frac{W_\star(f,X)(\log X)^{2/3}}{X(\log\log X)^{r-1}}
  =\frac{B_\star a_d(f)}{4^{r-1}(r-1)!}.
\]
The constants are positive. See the [proof and absolutely convergent products in Volume I, paper 3, §6.3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/distributions.tex).
In particular \(B_{\rm sf}\) contains the cube root of
\(h(k_0)/(2h(K)R_K)\), where \(R_K\) is the absolute logarithm of
the absolute real value of the fundamental unit. Exactly half the
forms attain the indicated exponent.

| \(N\) | \(r-1\) | Factors of \(d\) | \(d\) |
|---:|---:|---|---:|
| 431 | 1 | 13 | 13 |
| 2351 | 2 | 13, 29 | 377 |
| 5791 | 3 | 3, 13, 17 | 663 |
| 10487 | 4 | 5, 11, 47, 83 | 214555 |

At prime level the [inert trace ideal](HECKE_DEFORMATION_COMPARISON.md#the-inert-trace-ideal)
is exactly the ideal \(I=yC\) of good nonunit traces, with
\(y=T_p\) for any \(p\in\mathcal V\). The signed permutation field
from the conjugates of \(-\eta\) gives a second description by
the six four-cycles of \(S_4\). Since each such trace generates
the same ideal and \(y^{r-1}\) lies in the socle, \(T_d=y^{r-1}\)
independently of the chosen primes.
An arbitrary presentation parameter can give a different socle line
when \(r\) is even.

For nonzero \(f\) the exponent on all indices is exactly the largest
\(j\) with \(a_1((I^j A)f)\ne0\). The [formula for each form](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/distributions.tex)
accounts for the sign and for the one form supported on even
indices. On the squarefree restriction this form has empty support.
The analytic input is [Bellaïche and Soundararajan, Definition 2 and Theorems 6–7](https://msp.org/ant/2015/9-8/ant-v9-n8-p03-s.pdf#page=8).
Their counting theorem uses a positive-density Frobenian set, a
map generating a finite abelian group, a disjoint multifrobenian
part of fixed height and a square-full part. Here the first set
is \(\mathcal U\) of density \(1/3\), the map is trivial or the
sign modulo four, and the leading squarefree exceptional primes
are in \(\mathcal V\) of density \(1/4\). Their modular Theorem 1
assumes an odd coefficient prime. Compare [Bellaïche and Nicolas, Theorem 3](https://doi.org/10.1007/s11139-014-9645-9)
for a level-one binary asymptotic.

The [index checker](hecke-slice-profiles/replay/check_fourier_support.py)
uses the four depths as inputs. With Python 3.12 and PARI/GP 2.15.4
it certifies the class groups, obtains a fundamental unit, and
compares its degree-two residue test at odd primes through 131 with
inertness in the quartic field of the signed sums of square roots.
It checks the table, without sampling Fourier coefficients or
estimating an asymptotic from finite counts.

## Replay and limits

Run from the root of the repository.

~~~sh
sage -python research/arithmetic/hecke-slice-profiles/replay/check_deep_symbols.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_10487_field.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_59471_field.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_59471_symbols.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_prime_depth.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_fourier_support.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_prime_sample.py
python3 research/arithmetic/hecke-slice-profiles/replay/check_dyadic_position.py
~~~

* The [field certificate](hecke-slice-profiles/replay/check_prime_depth.py)
  uses PARI/GP. At all 20 primes below 431 congruent to 7 modulo 8
  the dyadic class generates the quadratic class group, precluding
  a nontrivial unramified cubic character killing it. At 431 the
  class has order 7 in a group of order 21. The script certifies
  the cubic, unit, tame and trace rows there. For 2351 and 5791
  it certifies the fields, alternative polynomials, fundamental
  units, residues and the row of \(T_3\). At 5791 it also computes the
  Hilbert symbol with \(a=5\). It reads no modular forms. The proof gives lengths
  6 and 8 at 2351 and 5791 and \(f=0\) in each case.
* The [table comparison](hecke-slice-profiles/replay/check_prime_sample.py)
  uses only the [decoded tables](hecke-slice-profiles/data/decoded_gf2_lexdesc.json)
  and [field inventory](hecke-slice-profiles/data/class_field_fingerprint.json).
  All 140 prime records have even length and type three. Among 77 single
  matches by level with negative discriminant and odd cubic class number,
  the 35 cases of 135 have length four and the 30 of 557 have length six.
  The 12 of 117 have half-lengths 4, 5, 6, 7 with counts 8, 2, 1, 1.
  Before reading the tables, PARI/GP certifies the class numbers and
  fundamental units from these twelve polynomials, principalises the
  exceptional prime to the power \(h(K)\) and checks the symbol for
  both signs of the root and a unit multiple of the generator.
  The [twelve individual comparisons](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex)
  give \(-1\) at all eight depth-four levels and \(+1\) at 10487, 10567,
  10799 and 38959. This retrospective check tests only the first
  decision. It does not compute the order-eight quotient.
  All 77 have full Hilbert function \((1,3,2,\ldots,2)\) with
  \(r-2\) twos. This checks the predicted dimensions from the second
  power onward since \(\mathfrak m_A^j=\mathfrak m_C^j A\) for
  \(j\ge2\) in the normal form. It does not identify the shallow
  ideal in the raw tables.
  Matching by level does not certify individual eigensystems. Four records
  at 28279 are excluded from this comparison. These counts concern the
  retained data only.
* The [symbol calculation](hecke-slice-profiles/replay/check_dyadic_position.py)
  determines the action by a separate method. The controls were known.
  The prediction commit precedes the comparison with the other tables,
  not the construction of the tables themselves.

The fourth reading at 10487 does not settle all 117 cases with
vanishing cubic bit. The integral comparison uses the general
argument above, independently of these individual checks.

## Full type and multiplicity

The proof of [Theorem I.1.5.5](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex)
keeps the tame operators. For prime level the two socle generators
of the trace algebra are \(ux^{r-2},x^{r-1}\), and \(z\) adds a third.
The full special fibre has embedding dimension three. The integral
dual requires three generators by reduction and Nakayama. Hence the
finite flat order is non-Gorenstein and cannot be a complete intersection.

With the full ideal including \(T_2\), the type formula gives
multiplicity two on \(J_1\) and
[Kilford and Wiese, Proposition 2.6](https://arxiv.org/pdf/math/0612317)
identifies that multiplicity on \(J_0\) for the irreducible trivial-character
system. This answers their Question 1.9 in the stated subfamily.
[Wiese, Corollary 4.4](https://arxiv.org/pdf/math/0612318v1)
already excludes multiplicity one using the Katz form and scalar
Frobenius. Theorem 2.4.2 of
[Taylor's thesis](https://knowledge.uchicago.edu/records/hk2aq-fnz66)
concerns the dimension at the shallow ideal. That lower bound does
not measure the multiplicity at the full ideal.

The infinitude comes from the raised levels. See
[the full socle at a repeated root](HECKE_DEFORMATION_COMPARISON.md#the-full-socle-at-a-repeated-root).
There is no assertion of infinitely many prime conductors here.

## Integral cohomology and the full ideal

**Theorem (Integral cohomology under transvection raises).**
Use the hypotheses of [Volume I, paper 2, Theorem C](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/old-and-new.tex)
with all \(t\) added Frobenius elements transvections. Put \(H_Q\)
for full localised integral cohomology, \(h\) for twice the base
multiplicity. For any assignment of old, new or unrestricted at each
added prime, projection is ordinary tensor product on this lattice
with vanishing higher Tor. All the projected lattices have the
base module Betti numbers. Both the top and the socle modulo two
have dimension \(h\).

The crucial module input in [P12.a](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P12.tex)
is that both complementary multiplications on the Tate lattice have
the same rank rationally and modulo two. Hence both images are
saturated. The exact-pair argument applies to the lattice, and at
the all-old cut the degeneracy basis gives free extension of scalars
from the base. Minimal resolutions compute the same ranks on either
side. At each step the dual of the quotient by one equation is its
annihilator, isomorphic to that quotient by the other equation.

* At 431 and 212651 the series for **cohomology** is \(4+8z/(1-3z)\).
  The full Hecke special fibre has type three. The two types of
  Betti calculation in Volume I, paper 2, §§2 and 4 concern different modules.
* The common quotient \(k[C_2^t]\) sees a free module of rank \(h\).
  Thus the cokernel of any pair of generators proposed for the
  integral lattice has dimension at least \((h-2)2^t\) modulo two,
  with equality achievable on this quotient. This gives a lower
  bound on the integral colength of any full-rank free pair.
* Omitting \(s\) of the added operators gives the exact generator count
  \(h2^s\) over the resulting suborder of the full block. The Frobenius
  traces in the smaller order impose monic quadratics. The common
  quotient proves that all the resulting monomials survive.
  This count does not measure multiplicity at the full ideal.

Run [check_squarefree_431.py](hecke-slice-profiles/replay/check_squarefree_431.py)
with Python 3 and PARI/GP. On the 128 selected symbols at 39221 it tests
the nine pairs of cuts in both orders on the module as well as on
the ring. Imposing the three good shifts and both complementary
equations at each prime, the dimensions of powers of the remaining
radical are 16, 12, 4, 0. Imposing one added root gives 8, 4, 0 for
either choice. Imposing both gives 4, 0. This checks finite module
calculations. The identification with the omitted-operator test
and the integral assertion use the proof.

**Theorem (The binary Eisenstein block).**
At odd squarefree \(N\) with \(t\ge2\) prime factors take the system
\(T_\ell=\ell+1,\ U_p=1\) modulo two at good and bad primes respectively.
Sort \(a_i=v_2(p_i-1)\) increasingly and put
\(d_i=a_i-\mathbf1_{a_1>1}-\mathbf1_{i=1}\). The compact cohomology
at this full ideal surjects onto the direct sum of cyclic groups
of orders \(2^{d_i}\) with scalar action \(T_\ell=\ell+1,\ U_p=p\).
Consequently it needs at least \(s=\#\{i:d_i>0\}\) generators, the
socle of the cuspidal order modulo two has dimension at least \(s-1\),
and a pair of full rank has colength at least \(\sum_{i\le t-2}d_i\).
Here \(s=t\) for primes all \(1\bmod8\) and \(t-1\) otherwise.
The open curve requires at least \(2^t-1\) generators over its own
Hecke image, by the residue quotient.

[Ling and Oesterlé, Theorems 1 and 6](https://doi.org/10.24033/ast.75)
give the Shimura characters and the full Hecke action. Killing all
square roots of minus one kills each local sign when these roots
exist. Then killing the remaining diagonal involution shortens one
smallest factor. Dualise and use [Česnavičius, Corollary 3.16](https://arxiv.org/abs/1703.02951v3).
See [P12.b](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P12.tex)
for the index bound and the order of growth along odd primorials.
This furnishes unbounded full socles with reducible residual system.
The question for absolutely irreducible residual representations
is separate.

As a finite check on the character computation, the following Python 3
enumeration counts the elements killed by each power of two in 177
sorted exponent lists. It uses the character relations directly,
without assuming the diagonal change of basis.

~~~python
from itertools import combinations_with_replacement, product
from math import lcm

for t in range(2, 6):
    for a in combinations_with_replacement(range(1, 6), t):
        if sum(a) > 15:
            continue
        orders = [2**v for v in a]
        signs = list(product((1, -1), repeat=t)) if min(a) >= 2 else []
        counts = [0] * (max(a) + 1)
        for x in product(*(range(d) for d in orders)):
            if sum(x) % 2:
                continue
            if any(sum(u*v for u,v in zip(x,y)) % 4 for y in signs):
                continue
            j = lcm(*(d // (u & -u) if u else 1 for u,d in zip(x, orders))).bit_length() - 1
            counts[j] += 1
        for j in range(len(counts)):
            predicted = sum(min(j, v-(a[0]>1)-(i==0)) for i,v in enumerate(a))
            assert sum(counts[:j+1]) == 2**predicted
~~~

## Wiles defect at every prime depth

[Volume I, paper 1, Theorem B.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex)
uses the hypotheses at the top of this note. With \(v_2(2)=1\),
the full refined order has
\[
  \delta_\lambda = 2\min(1,v_2(\lambda(x)))=2t_\lambda/e .
\]
Here \(x\) lifts any trace parameter complementary to the sign modulo
two, and \(t_\lambda\) is the largest integer \(j\) for which the
representation is trivial on the decomposition group at 2 modulo
\(\pi^j\), with \(e=v_\pi(2)\). The value is constant on a local
Galois orbit. At depth two it equals two. This uses the finite flat
normalisation of Böckle–Khare–Manning, §2. Their Theorem 1.1 at odd
coefficient primes concerns different local conditions.

For review, the argument in the [proof in Volume I, paper 1, §5.6](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex)
has three steps.

* Put \(w=1-U_N,\ d=r-1\). With the integral trace order \(C_0\),
  \(2(\alpha-1)=\operatorname{Tr}((\rho(\tau)+I)(F-I))\)
  lies in its maximal ideal squared. The ordinary polynomial implies
  \(2T\subset C_0\). The prime normal form now gives \([T:C_0]=2\),
  \(C_0=\mathbb Z_2[w,x]\). Inertia differences generate the maximal
  ideal, including 2 by the trace. Their valuation is \(t_\lambda\).
* The common quotient of the sign images has dimension \(d\) since
  sending a representative \((0,t)\) to \((0,2t)\bmod 2T\) gives
  \(uA\). The two class forms on \(W_N=-1\) force the entire trace
  index there. The ranks are \(d+2,d\) at \(w=0,2\) respectively.
  For the corresponding monic polynomials \(f,q\) of \(x\), the
  missing generator is \(y=xq(x)/2\). The full relations in (∗)
  follow from \(f=(X-a)Xq-4L\), \(a,L(0)\) even. The basis has
  the \(x^i\) for \(0\le i\le d\), the \(wx^i\) for \(0\le i<d\)
  and \(y\).
* With \(b=\lambda(x)\) and \(\nu=v_\pi\), the following lengths
  are over the coefficient DVR. At \(w=0\) the supported lattice
  has basis \(2,2x,\ldots,2x^{d-1},q,y\). The minimum valuation of
  the coordinates of \(f/(X-b)\) in it is \(2t_\lambda-e\),
  which may be negative. At \(w=2\) the supported lattice is twice
  the whole sign order. The cotangent computation uses the full
  integral relations, including the redundant last differential.

| \(w\) | \(\ell\Phi\) | \(\ell\Psi\) |
|---|---|---|
| 0 | \(\nu(f'(b))+e\) | \(\nu(f'(b))+e-2t_\lambda\) |
| 2 | \(\nu(q'(b))+e+2t_\lambda\) | \(\nu(q'(b))+e\) |

## Two defects at 2351

At depth three, even at Fricke sign \(-1\), the normalised Wiles
defect takes both values 1 and 2. Thus no function of the depth
and a fixed field regulator alone gives the individual defect.
The formula does not identify a congruence ideal with an adjoint
\(L\)-value.

In [the replay directory](hecke-slice-profiles/replay/) run
`python3 check_prime_depth.py` and `python3 check_wiles_2351.py`
(Python 3, PARI/GP 2.15.4). The first certifies the class number,
unit, level and trace readings for the cubic
\(X^3-X^2+6X+16\). The second uses the rational cuspidal part of
`msinit(2351,2,1)`, splits by the exact involution `msatkinlehner`,
and computes the characteristic polynomials of \(x=T_3-1\).
Through the first odd coefficient their low coefficients modulo
64 are \(0,20,26,42,51\) on the negative sign (constant exactly
zero) and \(22,40,7\) on the positive sign. Six roots have
positive valuation, so the length-six block accounts for all of
them. The Newton polygons and Theorem B.2 suffice for the defects.

As a separate internal check of the lengths, the script takes the
two primary factors by coprime Hensel lifting modulo \(2^{48}\),
constructs the indicated basis in their product, and computes
multiplication by polynomial reduction and a change of basis.
Subtract the value at the selected point from the five nonconstant
basis vectors. The products span \(J^2\) in the resulting basis of
\(J\). The six roots are distinct by the discriminant check. For
multiplication \(m\) by \(x-b\) the kernel is the single-point
annihilator, so \(\Psi=m(E)/m(J)\). The script subtracts the two
colengths in \(J\), using maximal minors throughout.

For precision, every inverse basis entry has valuation at least
\(-2\). The divided vector loses one bit. The product table therefore
remains correct modulo \(2^{40}\) by the inverse matrix identity.
The linear and Eisenstein quadratic factors multiply back modulo
\(2^{36}\). At their roots the derivative valuations are below 10,
so Hensel's lemma gives actual roots at distance of valuation above
26. Distinctness of this matching follows also from the discriminant
valuation 24 of the degree-six product. Evaluating the divided
element loses at most one more bit. All the minimum minor valuations
used are below 10. The normalised lengths \((\ell\Phi/e,\ell\Psi/e)\)
are \((3,1)\) on the two linear factors and \((7/2,5/2)\) on both
quadratic factors. This calculation shares the sign basis with the
proof. It does not independently establish the identification of the
integral order.

## The Wiles defect on group cohomology

**Theorem (A derived Hecke index for the Wiles defect).**
Assume [Volume I, paper 1, Theorem B.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex)
with cubic discriminant \(-N\) for \(N\) prime, complete splitting at
two and odd cubic class number. At an eigenpoint of [Theorem B.2](#wiles-defect-at-every-prime-depth)
take the saturated rank-two lattice \(L_\lambda\) in the characteristic-zero
parabolic eigenspace in \(H^1(\Gamma,\mathcal O)\) for \(\Gamma=\Gamma_0(N)\).
For a good prime \(q\) put \(s=v_2(q-1)\). On the \(T_q\) correspondence
take the lower right entry modulo \(q\) followed by any surjection
\(\mathbb F_q^\times\to\mathbb Z/2^s\subset\mathcal O/2^s\).
Write \(\theta_q\) for pullback, cup with this character and transfer,
and \(\beta_j\) for the connecting map for multiplication by \(2^j\).
Define
\[
 D_q(v)=\beta_s\theta_q(v\bmod 2^s),\quad
 Z_\lambda=\sum_{q\nmid2N}D_qL_\lambda\subset H^3(\Gamma,\mathcal O),\quad
 Z_\lambda^0=\sum_{\bar a_q=0}D_qL_\lambda
\]
with the second sum also restricted to good primes. For the closed
normal subgroup \(H_2\) of the absolute Galois group generated by
a decomposition group at two, the identifications as \(\mathcal O\)-modules are
\[
 Z_\lambda\simeq L_\lambda/2L_\lambda,\qquad
 Z_\lambda/Z_\lambda^0\simeq (L_\lambda)_{H_2}
       =L_\lambda/\pi^{t_\lambda}L_\lambda,\qquad
 \ell(Z_\lambda/Z_\lambda^0)=e\delta_\lambda.
\]
Use the Galois action on the lattice by comparison with compact curve
cohomology. For every eigenpoint one summand generates \(Z_\lambda^0\)
when \(q\) has type \((1,2)\) and the norm-minus-one fundamental unit is
nonsquare at the degree-two prime. Such primes have relative natural
density \(1/4\) for each fixed \(s\). If \(t_\lambda<e\), this criterion
is necessary among good primes of residual trace zero. For these
generating primes the nonzero image first occurs with \(j=s\) among
Bocksteins of degree-one labels local at \(q\) over \(\mathcal O/2^j\).

[Volume I, paper 2, Theorem P3.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P3.tex)
uses [the group cochain correspondence](HECKE_DYADIC_CLASS.md#the-full-derived-hecke-image-on-group-cohomology)
and [Venkatesh, Lemma 2.11](https://arxiv.org/pdf/1608.07234v3).
Here are the steps that involve integral coefficients.

* At \(N,Nq\) the quadratic character at \(N\equiv7\bmod8\)
  splits off \(\Delta=\{\pm I\}\). The effective quotient has
  cohomological dimension at most one at two by its action on the
  modular tree with odd stabilisers. Thus restriction identifies
  \(H^2\) with \(H^2(\Delta,\mathcal O)=\mathcal O/2\), and cup
  with the class \(c\) restricting to 1 identifies \(H^1/2\)
  with \(H^3\). The latter has just the term
  \(H^1(\Gamma/\Delta,\mathcal O/2)\) in the extension sequence.
  The parabolic conditions are restrictions at the cusps. The
  saturated lattice has rank two by the prime-level newform
  decomposition and [Darmon–Diamond–Taylor, Theorem 1.22 and Lemmas 1.37, 1.39](sources/darmon-diamond-taylor-fermat.pdf).
* The character sends \(-I\) to \(2^{s-1}\), hence its Bockstein
  restricts to 1 on \(\Delta\). The connecting map applied to the
  product with an integral input cups that input with the Bockstein
  of the character up to sign. By naturality of transfer and the
  projection formula \(D_q(v)=\lambda(T_q)v\smile c\), since the
  result is killed by two. At \(j<s\) the scalar \(-I\) is a
  \(2^j\)-th power in the local stabiliser. Hence every such
  degree-one label restricts to zero there. This is a threshold
  specific to the Bockstein construction. Degree-two labels reduce directly.
* A good unit trace exists by Chebotarev. Trace-zero residues have
  value in \(\lambda(\mathfrak n_0)=(\pi^{t_\lambda})\). By the
  cubic row formula, on a transposition the row vanishes on \(-1\)
  and reads the nonsquare bit on the degree-two prime. The sign
  reads one on \(-1\). These two square classes exhaust the tangent
  tests by B.1 and odd class number. A split prime has zero row.
  For a complement to the sign use \(x=T_q\) in B.2. Otherwise
  \(T_q\in(2,1-U_N,x^2)\) since \(2\mathcal T\subset2C_0+\mathfrak n_0^2\).
  This gives strictly higher valuation when \(t_\lambda<e\).
* Over the normal closure of the cubic the three conjugate units
  are independent modulo squares. Their product is \(-1\), nonsquare
  by unramifiedness at two. A pair relation would make all classes
  equal to \(-1\), impossible since the negative unit is nonsquare
  in the cubic and its square root cannot ramify at the odd prime
  ramifying in the normal closure over the cubic. Hence the signed
  permutation group is full. Its abelianisation gives the compositum
  of the discriminant field and \(\mathbb Q(i)\). Only \(\mathbb Q(i)\)
  meets the two-power cyclotomic tower. Fixing \(s\) fixes just the
  sign sum. Half the permutations are transpositions and half the
  signs above each give moving-pair sum one.
* The lattice realises the dual representation by comparison with
  the Tate module. Taking duals preserves the ideal of entries of
  dyadic differences. The global span is the full matrix algebra
  by residual absolute irreducibility and Nakayama. The translates
  of the images of these differences therefore span precisely
  \(\pi^{t_\lambda}L_\lambda\). This gives the kernel of the cup
  map to the quotient. The length formula follows from B.2.

The effective quotient loses the shift.

### Three correspondences at 2351

The [ordinary coefficient checker](hecke-slice-profiles/replay/check_derived_2351.py)
uses Python 3 and PARI/GP 2.15.4. Run from the repository root with
the two [2351 checks](#two-defects-at-2351) above.

```sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_derived_2351.py
```

The linear roots modulo \(13,47,163\) are \(3,33,119\). The unit
norms on the quadratic factors are \(7,23,131\), nonsquares only for
the first two. Below are the characteristic coefficients, constant
first, on each sign of the selected block modulo 64.

| \(q\) | \(s\) | Negative | Positive |
|---:|---:|---|---|
| 13 | 2 | 16, 36, 22, 26, 1 | 46, 44, 1 |
| 47 | 1 | 16, 60, 26, 62, 1 | 42, 24, 1 |
| 163 | 1 | 16, 0, 40, 32, 1 | 4, 20, 1 |

On rational plus cuspidal symbols choose a 2-integral basis on
each Fricke sign and check stability under all the operators.
With \(X=T_3-1\) and primary multiplicity \(k=4,2\), \(X^{6k}\)
kills the zero-primary part modulo 64 and is invertible on the
complement by coprime factorisation. The checker completes image
columns independent modulo two to a basis and verifies the quotient
and each induced matrix. The Newton polygons for 13 and 47 give
valuations \(2,1,1/2,1/2\) and \(1/2,1/2\). The two rational
points have integer valuations, so the four halves belong to the
two ramified quadratic factors. At 163 all valuations are one.
Thus 13 and 47 recover both defects whereas 163 misses the smaller
one. The calculation checks the ordinary coefficients. Transfer
and the Bockstein are identified in the proof.

### The determinant in the derived comparison

**Theorem (The determinant and the central involution).**
In the prime-level setting of the derived index, put \(k=\mathbb F_4\),
\(W=W(k)\), \(T=\mathcal T\otimes W\). Work with the simplicial
deformation functors of [Galatius and Venkatesh, §§4–5, 7–8](https://arxiv.org/pdf/1608.07236v3).
Keep a transverse slice for the three framing directions. Impose
the discrete framed refined rings at \(2,N\) by homotopy pullback
and trivialise the determinant ratio to the cyclotomic character
at infinity. Call this ring \(R_{\rm loc}\). For \(R_{\rm glob}\)
also trivialise the global ratio compatibly as an even character
unramified at every finite place. Then
\[
 \pi_0 R_{\rm loc}=\pi_0 R_{\rm glob}=T,\qquad
 R_{\rm loc}\simeq R_{\rm glob}\widehat\otimes_W^{\mathbf L}
               (W\otimes_{W[\Delta]}^{\mathbf L}W),\qquad \Delta=\{\pm I\}.
\]
The determinant and degree zero give a split injection
\(T\otimes H_*(\Delta,W)\to\pi_*R_{\rm loc}\), also after
derived reduction. In characteristic two write \(P_i\) for
the resulting divided powers on localised modular group homology
and \(D\) for the transpose of the normalised degree-one Hecke
shift. They satisfy
\[
             P_0=1,\qquad DP_i+P_iD=P_{i-1}\quad(i\ge1).
\]
The action cannot factor through \(R_{\rm glob}\).

**Proof.** [Volume I, paper 2, Theorem P3.3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P3.tex)
and its [full argument](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P3.tex)
give the framed functors, excision, the base change and both actions.

* For \(q\nmid2N\) let \(I_q\) be the two-primary quotient of
  \(\mathbb F_q^\times\). The derived character ring allowing
  ramification only at \(q\) and fixing evenness is discrete,
  \(W[I_q/\Delta]\). The first-cohomology restriction on the
  Kummer classes \(-1,2,q\) has rank three or two according as
  \(q\equiv3\) or \(1\bmod4\). Restriction in degree two to two
  and infinity is bijective, and above it only the real place
  remains. See [Milne, I.4.10 and II.2.9](https://www.jmilne.org/math/Books/ADTnot.pdf).
  This gives the expected tangent dimensions for the complete
  intersection test in Galatius–Venkatesh, Lemma 7.5. For the
  continuity step in their Lemma 7.3 use [Morrow, Theorems 2.3
  and 4.4(i)](https://arxiv.org/pdf/1404.4179v2).
* Imposing unramifiedness gives the bar construction of the
  stabiliser \(\Delta\) of the identity coset. To see it survives
  in rank two, choose \(r\equiv3\bmod4\) with order-three
  Frobenius. Allow only the first eigencharacter to ramify.
  Its inertia map factors through \(W[I_r/\Delta]=W\) by
  determinant. Pullback to the unramified problem gives the
  displayed splitting over the character ring.
* In the bar basis dual to \(z^i\), multiplication has binomial
  coefficients and \(D\) lowers the index by one. Pascal's
  identity gives the relations. Globally fixing the determinant
  kills the class acting by \(P_1\), whereas \(DP_1+P_1D=1\).
  The integral dual is the cochain complex of \(\Delta\).
  Its degree-two class comes from \(\operatorname{Ext}^1_W(W/2,W)\).
  The local character Bockstein restricts to that generator,
  recovering the central shift of P3.2 with the ordinary trace
  coefficient, including at a repeated root.

**First homotopy after fixing the determinant.** Write \(b(R)\)
for tangent cohomology dimension in degree one, and \(d(R)\)
for tangent dimension minus \(b(R)\). In the pullback for
\(R_{\rm loc}\) the sum of the three input values of \(d\) is at
most \(3+1+3=7\). The framed local targets contribute \(8+4+0=12\).
These counts use [Milne, I.2.8 and I.5.1](https://www.jmilne.org/math/Books/ADTnot.pdf)
and the three-dimensional slice. At two the two trace-zero
matrices and the mark give seven tangent coordinates. The two
determinants and the four entries of the ordered mixed product
give six independent quadratic relations.

There are at least two cokernel dimensions on tangent degree one.
Complex conjugation acts on the full adjoint as two regular
copies, killing the real restriction in group degree two. Global
reciprocity then kills the sum of the two finite invariants after
trace. The finite condition maps have fixed determinant. Thus
\[
 b(R_{\rm loc})\ge3-7+12+2=10,\qquad
 b(R_{\rm glob})\ge9,\qquad b(T)=6 .
\]
The bar accounts for one. The last equality counts the minimal
relations of the flat order using its special fibre. Relative
Hurewicz (Galatius–Venkatesh, Proposition 4.3(ii)) injects the
excess \(t^1R/t^1T\) into the continuous \(T\)-linear dual of
\(\pi_1R\) with values in \(k\). Hence there are at least three
independent functionals for \(R_{\rm glob}\), and four for
\(R_{\rm loc}\). Freeness with generators in degree one is
impossible since \(P_1\) already surjects from degree one to two.

For the stricter \(R_*\) take the fibre over the cyclotomic
determinant **before** gluing the two finite conditions, with
no further real condition. Trace-zero cochains replace the full
adjoint and the count gives \(b(R_*)\ge3-(1+1+3)+(6+3)=7\).
Thus \(\pi_1R_*\ne0\) even after requiring compatibility at the
two finite Frobenius values. These bounds depend on the specified
discrete framed local rings.

**Scope.** This compares the determinant contribution in all
degrees. The projection used for the action truncates the other
factor. The degree-one identity has the form of Galatius–Venkatesh
(15.1). Their Theorem 15.2 uses a large prime and excludes
congruences. [Cai, Theorem 3.32](https://arxiv.org/pdf/2108.13135v1)
allows congruences at an odd prime. [Feng, §6](https://arxiv.org/pdf/1912.04413v3)
provides the comparison with the local coaction under other
hypotheses. At a repeated root only the character label and the
ordinary trace enter P3.3.

### The real contribution after fixing the determinant

**Theorem (Real restriction and the signed lattice).**
Take the minimal problem of P10.1 over \(W=W(k)\). Thus \(N>4\)
is odd squarefree and the absolutely irreducible modular residual
system of conductor \(N\) away from two is trivial at two, with
transvection inertia at the level. Use weight two and trivial
character, the full discrete framed refined ring at two with its
variable ordinary unit and the discrete tame rings with variable
signs. Assume that complex conjugation is a transvection and
that the classical deformation ring modulo two is finite. Use
the transverse slice and the pointed determinant fibre \(R_*\)
before gluing. Put \(T=\pi_0 R_*\), \(C_\infty=\langle c\rangle\)
the real Galois group and \(Y\) its pointed derived character ring
at the trivial character. Then \(T\) is finite free over \(W\) and
\[
 R_*\simeq T\widehat\otimes_W^{\mathbf L}
       (W\otimes_Y^{\mathbf L}W),\qquad
 \pi_1 R_*\simeq T/2T,\qquad \pi_2 R_*=0 .
\]
Truncating the real fixed-determinant input gives \(T\) alone.
In particular the first homotopy identification applies at every
prime depth in B.1 and to P10.2 when complex conjugation is a
transvection. It does not assert finiteness for general dihedral
systems or identify \(R_{\rm glob}\) with \(R_*\).

**Proof.** See [Volume I, paper 2, Theorem P3.4](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P3.tex)
and [Volume I, paper 2, §P3.d](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P3.tex).
The framed real lift before fixing determinant is smooth since
\((cv,v)\) is a basis and the full adjoint is regular in two copies.
Its determinant ratio is constant. This gives the factor
\(Z=W\otimes_Y^{\mathbf L}W\) in the real fibre. Relative to \(Z\)
and the framed ring at two, the global tangent has Euler difference
\(-4\). To get a presentation one needs surjectivity in tangent
degree one.

By [Poitou–Tate, Milne I.4.10](https://www.jmilne.org/math/Books/ADTnot.pdf#page=65),
the only possible cokernel is dual to invariant matrices \(A\)
modulo scalars. The character \(gAg^{-1}-A=d_g I\) detects the class
and is detected on the tame inertia generators. With inertia
\(1+E_{12}\), the sign \(U_p=1+t\) over \(k[t]/t^2\) has tame relation
error \(1+t^2E_{12}\) on lifting to \(k[t]/t^3\) with determinant
fixed. Pairing with \(A\) reads \(A_{21}=d_{\tau_p}\). Thus the
variable tame signs remove this cokernel. All higher restriction
maps are isomorphisms by the real term of the same duality theorem.

After adjoining \(g\) relative variables the only relative tangent
is in degree one, of dimension \(g+4\). The cell construction of
[Galatius–Venkatesh, Proposition 4.3 and §4.2](https://arxiv.org/pdf/1608.07236v3#page=39)
attaches that many relations. They can be taken over the discrete
dyadic base with variables since \(\pi_0 Z=W\). Finiteness and
the dimension-four relative Cohen–Macaulay calculation of P10.1
make these equations regular. The splitting uses choices.
Multiplication from real restriction identifies first homotopy
canonically. Indeed \(Y\to W[C_\infty]\) agrees on tangents
through degree one. On the loop rings the relative tangent vanishes
through degree three, so the first two homotopy groups agree with
those of the ordinary bar. The higher tangents differ.

**The two finite Frobenius paths.** In the setting of P3.3 this
also determines the earlier first homotopy groups:
\[
 \pi_1 R_{\rm glob}\simeq T^2\oplus T/2T,\qquad
 \pi_1 R_{\rm loc}\simeq T^2\oplus(T/2T)^2 .
\]
Indeed let \(U=W[[s_2,s_N]]\) represent the two local unramified
characters and set \(L=W\otimes_U^{\mathbf L}W\). The fixed local
determinants give a factorisation through
\(\mathcal X_*=\mathcal X\otimes_U^{\mathbf L}W\). By associativity
\(R_{\rm glob}=R_{\rm loc}\otimes_{\mathcal X_*}^{\mathbf L}L\)
and \(R_*=R_{\rm glob}\otimes_L^{\mathbf L}W\).
This base change preserves the dyadic coordinates and real determinant
path. Applying the same relative cell argument over the dyadic
ring times \(Z\otimes L\) gives \(R_{\rm glob}\simeq T\otimes Z\otimes L\),
with all products derived and completed. The two free generators
come from the Koszul complex of the Frobenius coordinates.
The extra torsion summand in \(R_{\rm loc}\) comes from the centre.


**Where the action lives.** When the classical Hecke comparison
holds, take the localised compact modular curve homology \(H\).
Use the algebra \(E=T[c]\) of Hecke operators and complex conjugation
on \(H\). Here \(c\) exchanges two copies of a faithful module,
also faithful modulo two, and \(E=T[C_\infty]\). Put \(H^+=H^{c=1}\).
The derived intersection \(T\otimes_E^{\mathbf L}H^+\), with the
plus character on \(T\), detects all of \(\pi_1 R_*\):
\[
 H_0=H^+,\qquad H_1=H^+/2H^+,\qquad
 a\bmod2T:v\longmapsto av\bmod2H^+ .
\]
In the group bar this is shuffle with \([c]\) followed by \(a\).
It is the alternating sum of insertions, the identity in even
degrees and zero in odd ones before applying \(a\). At 431 this
gives four independent binary operations after reduction. At
depth \(r\) there are \(2r\) over the residue field. At an
eigenpoint over a DVR of ramification index \(e\), the ordinary
specialisation of \(\pi_1\) has length \(e\), so its normalised
length is constant even when the Wiles defect varies.

**Proposition (Four real sign operations at 431).**
Use \(\mathbb F_2\)
and follow \(1,a=T_2-1,b=T_3-1,d=T_{13}\) by the bar shift.
These form a basis for the degree-one image. On the four-dimensional
reduced plus space the seven nonzero radical coefficients have ranks

| Operator | \(a\) | \(b\) | \(a+b\) | \(d\) | \(a+d\) | \(b+d\) | \(a+b+d\) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Rank | 2 | 2 | 2 | 2 | 1 | 1 | 1 |

The [checker](hecke-slice-profiles/replay/check_real_sign_431.py)
runs with Python 3 and PARI/GP 2.15.4. On integral relative symbols
the path evaluations have rank 73 modulo two. The primary kernel
of \((T_5-1)^8\) has dimension eight. This isolates the block by
inertness at five, boundary eigenvalue six and Theorem B.1.
The image of \(1+c\) has dimension four and computes the reduced
plus lattice by the exchanged basis. Duality preserves the ranks
via the norm from coinvariants to invariants. On this space the
four operators are linearly independent and the nine radical
products vanish. This checks the coefficient calculation in
[Volume I, paper 2, §P3.d](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P3.tex).
The derived comparison is a written argument.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_real_sign_431.py
~~~

**Beyond the second sign cut.** The [comparison in all
degrees](HECKE_REAL_BAR.md) computes the real loop algebra by
the reduced free simplicial abelian group on the real bar.
Its projection to the ordinary bar first loses a copy of
\(T/2T\) in degree three. Formal sums of lifts over the
effective modular group detect it without a second sign cut.
This enlarges the complex. On the original modular group homology
the degree-one cap law forces the action through the ordinary
bar. The comparison gives dual actions and rules out the
literal graded isomorphism with the usual derived Hecke image.

## Why the special fibre cannot determine the Wiles defect

Use the augmented finite flat definition in
[Böckle, Khare and Manning, §2](https://arxiv.org/pdf/2108.09729#page=8).
After passing to the integers of a splitting field and choosing a
characteristic-zero point on a generically étale order, the cotangent
module is finite. A type-three special fibre precludes complete
intersection, so the defect is strictly positive by the numerical
criterion. Its value requires integral information.

In fact fix any \(r\ge2\) with the normal form \(f=0\).
Choose distinct nonzero even integers \(a_1,\ldots,a_{r-1}\), set
\(p=x\prod_{i=1}^{r-1}(x-a_i),\ q=p/(x-a_{r-1})\), and take \(b\ge1\).
Over \(\mathbb Z_2\) impose
\[
 p=0,\quad u(u+2)=uq=0,\quad zx=zu=0,\quad z(z-2^b)=0.
\]
Augment at the origin. These are comparison orders, with no assertion of
modularity. The words \(1,\ldots,x^{r-1}\), \(u,\ldots,ux^{r-2}\)
and \(z\) span. They are independent by evaluation on \(r\) roots of
\(p\) at \(u=z=0\), \(r-1\) roots of \(q\) at \(u=-2,z=0\), and
the isolated point \(x=u=0,z=2^b\). Thus each order is finite flat,
generically split and has the prescribed special fibre and sign relation.

Write \(s=\sum_i v_2(a_i)\). Linearising gives cotangent length \(s+1+b\).
The annihilator of the augmentation ideal consists of functions supported
at the origin. On the first branch such a function is \(t p/x\) for
\(t\in\mathbb Z_2\). Its value at zero is divisible by \(2^s\).
It can always be cancelled on the second branch by adding \(u\) times
a polynomial, since \(p/x\equiv-a_{r-1}q/x\bmod q\) is even there.
Cancellation on the isolated point is possible exactly when the value
is divisible by \(2^b\), by adding a multiple of \(z\).
The congruence length is therefore \(\max(s,b)\) and the defect is
\(1+\min(s,b)\). It varies even with \(r\) fixed, by varying \(s,b\).
This rules out a numerical deduction from the displayed mod 2 relations alone.

## The Manin index at 431 and its quadratic twists

**Theorem (A missing differential in every twist).**
Let \(f\) belong to the orbit of degree 24 at 431. Twist by the
product of the Legendre characters at any finite set \(Q\) of primes
\(q\ne431\) congruent to 3 modulo 4 and inert in the cubic field of
\(y^3-y-8\). The optimal newform quotient at
\(431\prod_{q\in Q}q^2\) has dimension 24 and \(v_2 I(f_Q)=1\).
On the binary cubic block, a form \(h\) in its saturated orbit
lattice over \(\mathbb Z_2\) is the pullback of a Néron differential
exactly when \(a_2(h)\equiv a_1(h)\pmod2\). This test applies to the
form **after projection to that local block**.

The [proof of Theorem II.2.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-ii/quotients.tex)
uses [Česnavičius, Proposition 3.15, (3.16.2), (5.7.1) and Proposition 5.8](https://arxiv.org/pdf/1703.02951v3).
For the order \(T\) and its étale cohomology lattice \(H\), let
\(c_e\) measure the length lost by splitting the lattice at the
rational orbit projector \(e\). The index contribution is
\(c_e(H)/2-c_e(T)\). For a projector \(P\) containing \(e\) it suffices to
check \(T\cap PT^0=aT\) in the rational order. The quotient
comparison at \((2,a)\) forces \(a\) to attain its rational rank
on \(H/2H\), so \(H\cap PH^0=aH\). On projection, the determinant
corrections cancel by rational multiplicity two. The pairing on
\(PH\) modified by \(a\) is perfect, and the projected action is
faithful modulo two. For twists \(a=2^{|Q|}P\) gives freeness
over the integral group ring by testing its socle modulo two.
Sign projection adds \(2|Q|\) to both terms.

| Local valuation | 431 | 3879 | General |
|---|---:|---:|---:|
| Congruence number | 3 | 5 | \(3+2\lvert Q\rvert\) |
| Modular degree | 4 | 6 | \(4+2\lvert Q\rvert\) |
| Manin index | 1 | 1 | 1 |

The reusable criterion compares the two rational projectors
complementary to the orbit on that sign. Their minimally integral
multiples have independent reductions. On cohomology their images
are disjoint simple modules by self-adjointness, faithfulness and
absolute irreducibility. The index contribution equals the colength
of simultaneous projection of the order onto the two lines.
At 431, the first doubled projector is already integral, so this
colength is one. The local coefficient order has index four in its
normalisation. The Lie lattice on the quotient enlarges this order
by the single generator \((T_2-1)/2\).

Run `python3 research/arithmetic/hecke-slice-profiles/replay/check_manin_431.py`
with PARI/GP. The [calculation in Volume I, paper 1, Appendix A](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/integral-data.tex)
uses the first 72 operators on the lower space. It checks the
projector denominators and both the quadratic and full coefficient
orders at 2. It takes neither
the global valuations 10 and 11 of Česnavičius, Theorem 5.10, nor
any raised-level Manin index as an input. Joyce's quotient at 431
is the product of two elliptic curves, as explained by
[Agashe, Ribet and Stein, §3.4](https://wstein.org/papers/ars-manin/agashe-ribet-stein-the_manin_constant.pdf#page=9).

With `--symbols` the same script separately computes the local
cohomology quotient at 431 and 3879 on full modular symbols.
The exponents of its elementary divisors are \((1,1,3,3)\)
and \((2,2,4,4)\), in agreement with the general prediction
\((t+1,t+1,t+3,t+3)\) for \(t=|Q|\). This is an internal check on
the étale side of the comparison. It does not measure a Néron
lattice directly.

To exclude every other contribution, compare the **coefficient
orders of the orbits**. The first 72 operators projected to the
degree-24 factor have determinant valuation \(-9\) in the power
basis of \(T_3\). A 2-maximal basis gives \(-11\). The quadratic
factor alone accounts for this index four. Twisting preserves the
whole coefficient order at 2. Simultaneous Chebotarev approximation
for all conjugates of the lower form recovers the omitted \(a_q\)
as limits of good traces. The other local factors stay discrete
valuation rings, so Česnavičius, Theorem 5.15, applies at all of them.

The admissible primes include 3 and have density \(1/6\).
The global index at 431 is two, and the global
2-part at 3879 is two. We make no prediction here for the odd
part at the added primes. The family has unbounded level in one
geometric isogeny class. A nonempty twist introduces nonsemistable
reduction. For a geometrically varying semistable family see the
[separate level-raising construction](#semistable-quotients-with-even-manin-index).

## Selmer ranks with scalar restriction at two

**Theorem (Selmer ranks with scalar restriction at two).**
Here the base can have any odd squarefree conductor \(N\).
Let \(E/\mathbb Q\) have negative discriminant and surjective
\(V=E[2]\) of Serre conductor \(N\), trivial at 2. Add any finite set
\(Q\) of good odd primes with transvection Frobenius. Consider all
weight-two newforms of trivial character at \(N\prod_{q\in Q}q\)
in the ordinary block with \(U_q=+1\) at the added primes.
Theorem C supplies such forms. Use the abelian variety \(A\)
with maximal real multiplication and the prime \(\lambda\) of residue
field \(k\) as in Le Hung and Li. For every \(n\ge0\), infinitely many
such levels confine **all** these \(\lambda\)-Selmer ranks to
\(\{n,n+1\}\). Along a sequence with positive-density choices at each
step, every subset of size \(t\) gives the pair starting at
\(t+\dim_{\mathbb F_2}\operatorname{Cl}(K)[2]\), with \(K\) a cubic
subfield of \(\mathbb Q(V)\).

The [proof of Theorem F in Volume III](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/connected-lines.tex)
reverses [Le Hung–Li, Assumption 2.1(4)](https://arxiv.org/pdf/1501.01344#page=4).
Their Remark 2.5 isolates the uses of that hypothesis. Here Theorem C
raises the level. At odd primes of the original conductor the toric
line exhausts inertia invariants, so the component group contributes
no \(\lambda\)-torsion by
[Gross–Parson, Lemmas 3, 4 and 6](https://people.math.harvard.edu/~gross/preprints/divis5.pdf).
At the added primes split uniformisation and Hilbert 90 give the fixed
line condition as in the proof of Le Hung–Li, Lemma 6.6(3).
At 2 use the two conditions \(U=[5]V\) and \(U^+=[5]V+[-1]V\).
Away from 2 impose the unramified conditions and the split toric
lines at the added primes. Write \(b_Q\) for the dimension with \(U\).
The larger group maps onto a single line \(D_Q\subset V\) by the
coefficient of \([-1]\), by the dual Selmer size formula. The connected
line \(W_A\subset V\otimes k\) in the ordinary finite flat model gives
\[
  \mathcal L_2(A)=[5](V\otimes k)+[-1]W_A,\qquad
  \dim_k\operatorname{Sel}_\lambda(A)=b_Q+\mathbf1_{W_A=D_Q\otimes k}.
\]
For \(\tau\) corresponding to \(-1\) on dyadic inertia, the first
nonzero reduction of \(\rho(\tau)-1\) has image \(W_A\). Its trace is
\(-2\), so three further trace pairings modulo 4 suffice even with
ramified coefficients. This test is at an integral eigenpoint.

The [graph theorem](#graphs-from-selmer-ranks) gives simultaneous
growth on every subset by taking an edgeless graph. Isolated
vertices and disjoint edges give each minimum at least the base
value at infinitely many levels. For lower values, detect a
nonzero strict class and apply [Le Hung–Li, Lemma 7.1(2)](https://arxiv.org/pdf/1501.01344#page=24)
to each of the three self-dual binary conditions at two.
All three dimensions decrease by one and the maximising line
is unchanged. Prescribing a single rank still requires control
of the connected line.

The [examples](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/connected-lines.tex)
use [the field and torsion checker](hecke-slice-profiles/replay/check_selmer_line.py).
From the repository root run
`python3 research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py`
with Python 3 and PARI/GP 2.15.4. The equations suggested by Cremona's
ecdata are included. No database or Selmer rank is an input.
The checker certifies class numbers and fundamental units, tests the
two local components at 41 using the norm and the degree-two residue,
and computes the connected line both by reduction and by halving.
The rank column applies the written descent to these inputs.
All four curves have \(a_2=-1\).

| Conductor | \(b_Q\) | Global line index | Connected index | Rank |
|---|---:|---:|---:|---:|
| 431 | 0 | 1 | 1 | 1 |
| 431 | 0 | 1 | 2 | 0 |
| 503 | 0 | 2 | 3 | 0 |
| 20623 | 1 | 2 | 2 | 2 |

The checker also factors the division polynomial in
[Remark 7.3](https://arxiv.org/pdf/1501.01344#page=25).
The three roots at 11 are distinct and rational, so that example
has identity Frobenius. The pair at 503 and \(503\cdot41\)
exhibits the jump of two with order-two Frobenius.

## Graphs from Selmer ranks

**Theorem (Graphs from Selmer ranks).**
Use the hypotheses and signs of the [Selmer line theorem](#selmer-ranks-with-scalar-restriction-at-two).
Put \(b=b_\varnothing\). The transvection primes with
\(b_{\{q\}}=b+1\) have natural density \(2^{-b-3}\) among all
primes. On this set put an edge between \(p,q\) if the rank of any
qualifying form at the level raised by both is at most \(b+1\).
There is always a qualifying form by Theorem C. All such forms give
the same edge decision. For every finite vertex set \(S\),
with \(M[S]\) its induced adjacency matrix,
\[
 S^-(S)/S^-(\varnothing)\simeq\ker M[S],\qquad
 b_S=b+\operatorname{nullity}_{\mathbb F_2} M[S],\qquad
 D_S=D_\varnothing .
\]
Each prescribed neighbourhood on \(m\) previous vertices has
relative natural density \(2^{-m}\). Thus every finite or countable
simple graph occurs as an induced subgraph. At 431 one has \(b=0\).
These are successive prime densities with the previous primes fixed.

### How to choose the next prime

**Lemma (A symmetric matrix with one extra row).**
Under the [line theorem](#selmer-ranks-with-scalar-restriction-at-two)
choose \(d\) generating \(D_\varnothing\) and \(c\) independent of \(d\).
There is an auxiliary set \(R\) of \(b\) transvection primes avoiding any
fixed prefix. There is a symmetric binary matrix and a vector indexed by
all transvection primes, zero on the initial corner and entries at \(R\).
On \(R\cup S\) for any finite \(S\) disjoint from \(R\), write \(M,v\)
for their restrictions. Then
\[
 S^-(S)\simeq\ker M\cap v^\perp,\qquad
 S^+(S)\simeq\{(x,t):Mx=tv\},\qquad
 [-1]\text{ coefficient}=(v^tx)c+td .
\]
Each new column, including its diagonal and the new vector entry, is
uniform over all binary possibilities in relative natural density among
fresh transvection primes.

The [matrix proof in Volume III, §3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/graphs.tex)
works even after an earlier prime contributes a nonzero diagonal.

1. Choose the evaluations at \(R\) dual to a basis \(a_p\) of the base
   strict group. Choose \(a_*\) with dyadic coefficient \(d\) vanishing
   locally at \(R\). With split conditions at \(R\) and the self-dual
   condition \(U+[-1]\langle c\rangle\) at two, the group is zero.
   Pairing with each \(a_p\) kills ramification at \(p\), leaving a base
   strict class zero at every auxiliary prime.
2. Relaxing at \(q\) therefore gives a unique ramified class \(a_q\)
   by the Selmer size formula. Reciprocity with \(a_*\) and the earlier
   classes gives \(v_q=\ell_q(a_*)\) and \(M_{iq}=\ell_q(a_i)\) for
   \(i\ne q\), where \(\ell_q\) reads the unramified coordinate. Writing
   classes in this basis, the first \(b\) rows restore unramifiedness
   at \(R\). The others impose the split conditions at \(S\).
3. For \(Y^2=F(X)\) from a minimal equation put \(B=-\operatorname{disc} F\).
   On the split local line the quadratic obstruction \(\delta_q\)
   is the nonsquare bit of \(F'(a)\) at the unique fixed root \(a\).
   Translation acts by \(z\mapsto F'(a)/z\) in the shifted coordinate.
   The matrix square computes the Brauer boundary as \((q,F'(a))\).
   See [Le Hung–Li, Definition 8.1 and Lemma 8.6](https://arxiv.org/pdf/1501.01344#page=27).
   Global reciprocity gives
   \(M_{qq}=\delta_q+\mathcal Q_2([-1]c)v_q+\sum_{p\in R}\delta_p M_{pq}\).
4. The independent earlier classes give fair evaluation bits by the
   argument of [Mazur–Rubin, Lemma 3.5](https://arxiv.org/pdf/0904.3709#page=9)
   and Chebotarev. The bit \(\delta_q\) is evaluation of the norm-square
   cubic class \(BF'(\theta)\) plus the rational character of \(B\).
   Adjoin the cubic class to the evaluation space first. Over the residual
   field the resulting group is a sum of copies of \(V\), with no trivial
   quotient. Since \(B>0\) has dyadic square class \(-1\), the real
   quadratic field of \(\sqrt B\) supplies a separate fair bit.

For the graph impose zero auxiliary entries, zero vector bit and zero
diagonal. These cost \(b+2\) bits in addition to the transvection
condition. Each previous vertex contributes one free edge bit.

### The cycle at 431

Use the [same PARI checker](hecke-slice-profiles/replay/check_selmer_line.py)
and command as for the local lines. For \(y^3-y-8=0,\ u=13-6y\)
and \(q=73,79,239,743\) in that order, the
[worked example](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/graphs.tex)
uses \(z_q=q w_q u^{e_q}\) with
\[
  w=(9-4y,\ 2y+3,\ 2y^2+2y-13,\ 4y+7),\qquad e=(0,1,0,0).
\]
The script checks global norms, valuations and dyadic bits. At
each selected prime it tests the two residue components after
stripping uniformisers on every unit and vertex combination.
These exhaust the candidates since the cubic has class number
one, the norm fixes the real sign and the degree-one valuation
is even. Ordered by subset bit mask with 73 first (least significant),
the strict dimensions are
\[
   0,1,1,0,1,2,0,1,1,0,2,1,0,1,1,2 .
\]
The computed matrix has edges \(73\)--\(79\)--\(239\)--\(743\)--\(73\).
The separate prime 7 passes the old-class test but has diagonal one.
The script computes field inputs and strict ranks. It does not choose
connected lines on raised eigenforms or establish the density.

### Constructing a prescribed graph

Run from the root with one comma-separated binary row per vertex.

```sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py --graph 0101,1010,0101,1010
```

The input must be symmetric with zero diagonal. At each step the search
takes the first larger prime passing the two vertex tests and the edges
to the existing vertices. For the degree-one prime choose an integral
generator \(w\) of positive norm and use \(qw\) or \(qwu\) according
to the dyadic bits. Existence of the relaxed class guarantees one of
these choices since the field has class number one. The script checks
the matrix again by evaluating the new columns at all earlier primes.
It returns the primes in vertex order, the computed matrix and the
class representatives in the basis \(1,y,y^2\). The default prime
cutoff is one million. Reaching `--limit` gives no nonexistence test.

The search reproduces the four primes above. It also realises the cycles
of lengths five through ten in cyclic vertex order. For example, at
length ten the primes are
\(73,79,239,421,641,1429,2999,19031,20143,41057\).
The two tests per edge here are residue computations. Only the four-cycle
has the additional exhaustive strict-group check.

## Selmer ranks under successive prime selection

**Theorem (The strict dimension and the global line).**
In the [split-sign family](#selmer-ranks-with-scalar-restriction-at-two)
fix any finite prefix. Use relative natural density over fresh transvection
primes, sending the last cutoff to infinity first with all earlier primes
fixed. Under these iterated averages \((b_Q,D_Q)\) is a Markov chain.
From strict dimension \(j\) the probabilities of a drop, hold and rise are
\[
 1-2^{-j},\qquad 3\cdot2^{-j-2},\qquad 2^{-j-2}.
\]
A jump preserves the global line. A hold makes it uniform among all three
binary lines. From initial dimension \(b_0\) the joint law after \(t\)
steps is within \(O((1+2^{b_0})2^{-t})\) in total variation of the product
of the uniform line law with
\[
 \pi_j=\prod_{i\ge2}(1+2^{-i})^{-1}\frac{2^{-j}}{\prod_{i=1}^{j}(2^i-1)} .
\]
The mean strict group size is \(3/2+(2^{b_0}-3/2)2^{-t}\).

[Theorem III.3.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/graphs.tex)
uses the [matrix lemma](#how-to-choose-the-next-prime). For the three fixed
dyadic lines the ranks are nullities of \(M,\ M+vv^t\) and \(M\) bordered
by \(v\) with diagonal zero. Each gets a uniform symmetric border.
A column detecting the common strict kernel drops all three ranks.
Otherwise the two smaller ranks cannot drop. For nullity \(h\) the chance
of a rise is \(2^{-h-1}\), since the column must kill the kernel and
the last diagonal bit must vanish after elimination. The maximum has
nullity \(j+1\), so its rise forces a common rise of probability
\(2^{-j-2}\). Subtracting this from the rise probability of each smaller
rank gives the probability of each switch. The remaining hold keeps the line.

Detailed balance gives \(\pi_{j+1}/\pi_j=1/(2(2^{j+1}-1))\).
The generating function is \(\prod_{i\ge2}(1+s2^{-i})/(1+2^{-i})\).
The common quantile coupling preserves order and halves the expected
distance in the coordinate \(2^j\). Removing holds also halves the expected
mass weighted by \(2^j\), bounding the chance of no line refresh.

The strict law describes the lower endpoint shared by all qualifying
forms. For a fixed binary line the limiting mass at \(j\) is
\((2\pi_j+\pi_{j-1})/3\), with \(\pi_{-1}=0\). For the actual
line and the passage to conductor order see the [next result](#selmer-ranks-in-conductor-order).

### Comparison and replay

[Klagsbrun–Mazur–Rubin, Theorem A and Definition 2.1](https://arxiv.org/pdf/1303.6507#page=6)
use a parity-reversing transition for quadratic twists.
[Shu, (5.2) and Theorem 5.7](https://arxiv.org/pdf/2504.21274v2#page=19)
gives the fixed-line transition numerically at \(q=2,\epsilon=1\)
in a CM twist setting. The strict law corresponds formally to
\(\epsilon=2\), outside those cases. The fixed-line limit also occurs for
[uniform symmetric matrices, Fulman–Goldstein, (20) and Theorem 4.1](https://arxiv.org/pdf/1211.0504#page=13).

Run from the root with Python 3 and PARI/GP.

```sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py --transitions
```

The [checker](hecke-slice-profiles/replay/check_selmer_line.py) enumerates
16,932 borders through size four by directly counting dyadic fibres. It
also computes the strict dimension and line from cubic classes at 431 for
seven starting sets, trying all transvection primes below 100,000 outside
each set. The fields give the following counts without a transition input.

| Starting primes | Strict dimension | Drop | Hold | Rise |
|---|---:|---:|---:|---:|
| None | 0 | 0 | 3577 | 1215 |
| 7 | 0 | 0 | 3578 | 1213 |
| 73 | 1 | 2388 | 1807 | 596 |
| 73, 239 | 2 | 3578 | 914 | 298 |

The replay checks strict ranks and global lines only. The density and
convergence assertions use the proof above.

## Selmer ranks in conductor order

**Theorem (Selmer matrices in conductor order).**
Use the [split-sign family](#selmer-ranks-with-scalar-restriction-at-two).
Count each newform level \(Nm\) once for \(m\le X\) a squarefree product
of transvection primes away from \(2N\). Then \((b_Q,D_Q)\) tends in
total variation to the preceding product law. In particular
\(\Pr(b_Q=j,D_Q=L)\to\pi_j/3\) for each binary line \(L\).
Every fixed positive integral moment of \(2^{b_Q}\) tends to its stationary
moment, including the mean \(3/2\). With exactly \(t\ge1\) added primes
fixed, the limit is the \(t\)-step law from the initial level.

[Volume III, P6.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/P6.tex)
gives the proof. A fixed small prime need not disappear as the bound
grows. To control this, choose the auxiliary set \(R\) in the
[matrix lemma](#how-to-choose-the-next-prime) far out. First exclude
these primes. Put \(L_X=\log\log X,\ Y=\exp L_X^3,\ Z=\exp L_X^{12}\).
Keep the matrix and vector through \(Z\). Replace all bits involving a
larger prime by independent fair bits, keeping symmetry.

For at most \(A L_X\) factors the joint replacement error in total
variation, including the counts in the three ranges, is smaller than
every fixed negative power of \(\log X\). Expand in binary characters.
For a character involving a replaced bit there are two cases.

1. An edge joins two primes above \(Y\). By cubic Kummer theory its
   sign is the quadratic character attached to the class at \(p\),
   evaluated on the degree-one prime over \(q\). Inertia forces
   ramification at the degree-two prime over \(p\). For dyadic ranges
   \(P\le H\), the estimate with arbitrary bounded separate weights
   is \(O(P^{1-1/18}H)\). Adapt the high power method of
   [Friedlander–Iwaniec–Mazur–Rubin, §7](https://arxiv.org/abs/1110.6331).
   In each narrow class ninth powers of the sums use ideal products of
   bounded multiplicity, represented after a fixed multiplication by
   balanced positive generators in a cube of side \(O(H^3)\).
   Cauchy and completion give second moment \(O(PH^9+P^4H^6)\).
   For distinct primes the complete period cancels by ramification.
   Ordering and product cutoffs cost a logarithm via Fourier expansion.
2. Otherwise a selected prime above \(Z\) sees only the fixed classes,
   the diagonal bit and primes at most \(Y\). This is one nontrivial
   test, of bounded degree with log discriminant \(O_A(1+L_X^4)\).
   Over the fixed residual field with the quadratic bit adjoined, the
   variable nontrivial extension is biquadratic with three conjugate
   quadratic subfields. The zeta factorisation excludes a simple zero
   tending to one. [Thorner–Zaman, Theorems 1.1 and 3.1](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf)
   now give a saving \(\exp(-c L_X^6)\) on the endpoint scale.

Both savings absorb the harmonic sum over the other factors and
\(\exp(O_A(L_X^2))\) character tests. Normalise by the squarefree count
of order \(X/\sqrt{\log X}\) from
[Bellaïche–Soundararajan, Theorem 6](https://arxiv.org/pdf/1508.02095#page=6).
For counts \(s,h\) through and above \(Z\), summing by a prime divisor
with weight \(\log p\) and bounding the remaining Euler product gives
\[
  \mathbb E\,u^s v^h\ll_{u,v,R}
   (\log X)^{(v-1)/2}(\log Z)^{(u-v)/2}\qquad(u,v>0).
\]
This handles the tail in the number of factors. From the retained
corner the strict dimension is at most \(b_\varnothing+s\).
After \(h\) borders the error in the \(k\)-th moment is
\(O_k(2^{-h}(1+2^{k(b_\varnothing+s)}))\) by the triangular moment
recursion. Its mean tends to zero, as does the total variation bound.
Restoring a product \(r\) on \(R\) costs at most \(\omega(r)\) in strict
dimension with limiting weight proportional to \(1/r\). The error
vanishes on moving \(R\) out. At fixed \(t\), a factor at most \(Z\)
already costs \(O_t(\log\log Z/L_X)\) in relative proportion.

**Corollary (Actual ranks and the two lines).**
Above 431 choose either root number and any one qualifying
\((f,\lambda)\) per nonempty level, with \(U_q=1\) on the added primes.
Both signs exist. Choices can depend on the level. Compare the lines
over an algebraic closure. With \(H=\dim_k\operatorname{Sel}_\lambda\)
and \(\xi_j(X)=\Pr(b_Q=j,W_A=D_Q)\), the line theorem gives
\[
 \Pr(H=j)=\pi_j-\xi_j(X)+\xi_{j-1}(X)+o(1),\qquad \xi_{-1}=0 .
\]
On the negative sign the event \(b_Q=0\) forces \(H=r_\lambda=1\)
by [corank parity](#finite-selmer-parity-and-the-depth-of-inertia).
Hence each binary diagonal pair on this event has limiting mass
\(\pi_0/3\), and agreement has lower limiting probability at least
\(\pi_0=0.62913\ldots\). The product of the marginals gives at most
\(1/3+o(1)\). Even fair sign sampling contradicts independence
conditional on \(b_Q=0\). By [finiteness](HECKE_BSD.md#negative-signs-in-conductor-order)
the two strata \(b_Q=0,1\) both force coefficient and analytic rank one on the
negative sign, using a split nonvanishing companion for the analytic
statement. This gives lower limiting mass at least \(3\pi_0/2\).
On the positive sign, a set of limiting mass \(\pi_0\) satisfies the
[rank-zero and primary group formula](#rank-zero-at-squarefree-levels).
Indeed avoiding eligible primes costs \(O((\log X)^{-1/4})\) in relative
proportion by the same counting theorem.

[Volume III, P6.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/P6.tex)
also treats arbitrary \(b_Q\). In the presence of an eligible prime
and with simultaneous inertia depth \(d_Q=e\), the old quotient gives
a binary representation modulo two. For every unit rescaling the
binary quadratic form supplies an invariant refinement. The diagonal
identity of Morgan–Smith in the parity proof then makes each cyclic
submodule isotropic in the finite Selmer quotient by its divisible
part, since every nonunit is a difference of units. Perfect balance
pairs off elementary divisors by splitting a maximal cyclic submodule
together with a partner detecting its socle. Thus \(H\) has the parity
of the root number \(w\), and \(W_A=D_Q\) exactly when \((-1)^{b_Q}\ne w\).

Already with one added prime the sign matters. On the negative sign
the hold at zero has relative frequency \(3/4\). The largest global
line frequency is \(1/2\). With any fixed \(t\ge2\), the chance of
no hold is at most \(2^{-t}\), so the largest line frequency is at
most \(1/3+(2/3)2^{-t}\). The monotone coupling from zero gives at
least \(\pi_0\) at zero. Thus independence fails at each fixed \(t\).

On the positive sign there are two different choices even within
a level. Conditional on a transvection prime, impose eligibility,
equal retained residues, and either \(i=3\) or \(i=2,\nu=1\)
in [P5.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/P5.tex).
The relative density is \((1/2)(1/2)(1/2+1/4)=3/16\). Of the
\(j+1\) geometric points in that theorem, respectively two or one
have inertia depth \(e\), by the valuations of the roots of the
inertia polynomial. Exactly these have \(H=0\). The others have
\(H=1\) and \(j\ge3\). Two rules choosing these different ranks
on this set and agreeing elsewhere have rank-one frequencies
differing by \(3/16+o(1)\).

Rounding the strict rank up to parity \(w\) predicts the distribution
\(\nu_w(j)=\mathbf1_{(-1)^j=w}(\pi_j+\pi_{j-1})\). Its total variation
error is the probability of a finite parity error up to \(o(1)\), bounded
by \(\Pr(d_Q<e)+o(1)\). The coupling gives one inequality and testing
the other parity gives the reverse. The conclusions also hold for
iterated selection as the number of primes grows. The unscreened distribution
for actual points remains open. On the negative sign the first unknown
mass is \(\xi_1\) and \(\Pr(H=1)=\pi_0+\pi_1-\xi_1(X)+o(1)\).
These are level averages. Counting all eigenpoints with equal weight
requires a different measure.

## A parity frequency from dyadic readings

**Theorem (Finite parity on a family selected by dyadic readings).**
Above 431 use the nonempty levels of the [conductor count](#selmer-ranks-in-conductor-order)
with all added \(U_q=1\). Take one positive root number eigenpoint per
level minimising \(d_Q/e\), with arbitrary ties. Here \(d_Q\) is the
minimum of the added inertia depths truncated at \(e\), the absolute
ramification index. The test on the level uses no eigenpoints.

Let \(L=D_Q\) be the line of \([-1]\) coefficients of the relaxed
classes \(S^+\) at two, and read the \([5]\) coefficient by \(\Phi\).
Translate the relaxed conditions at the added primes by requiring
unramified coordinate \((q+1-a_q(E))/2\bmod 2\) in the unramified
and split basis, with \(E=[1,0,0,0,-1]\). Write \(\mathcal A_Q\) for
the resulting affine space. Keep the level if \(\Phi\) embeds the
strict space \(S^-\) into \(L\) and \(0\notin\Phi(\mathcal A_Q)\).
The test retains a fraction \(19\pi_0/32\) in the limit. Within it
the joint law of strict dimension, joint depth and
\(H=\dim_k\operatorname{Sel}_\lambda\) is

| \(b_Q\) | Depth | \(H\) | Finite parity fails | Mass |
|---:|:---:|---:|:---:|---:|
| 0 | \(e\) | 0 | No | 8/19 |
| 0 | below \(e\) | 1 | Yes | 10/19 |
| 1 | below \(e\) | 2 | No | 1/19 |

Hence the conditional failure rate below \(e\) is \(10/11\).
The same law holds under successive selection as the number of primes
grows. The measure weights levels equally. These are finite Selmer
dimensions. No distribution of Mordell–Weil ranks is asserted.

**Proof.** See [P6.3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/P6.tex)
and its [proof](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/P6.tex).
The first trace derivatives in the common order of \(E\) and the
positive points give a homogeneous system below \(e\). At full
depth division by two gives its translate by the diagonal of the
symmetric matrix. The divided inertia projector acts on \(L\)
by \(b_Q\bmod 2\). At \(b_Q=1\) the field test makes its image
incompatible with Frobenius. At \(b_Q=0\) the relaxed generator
has reading \(g\) and an affine lift has reading \(g_0\).

**All levels at strict dimension zero.** Let \(n\) be the dimension
of the positive root number space with the added signs fixed.
Elimination of the trace equations leaves one parameter \(Z\).
With \(J,B\) the dyadic inertia and Frobenius differences and \(p\)
a lift of a vector outside \(L\), put
\[
 D(Z)=\det(Jp,BJp),\qquad m=\operatorname{ord}_{(2,Z)}D.
\]
Ordinarity gives all \(n\) points as roots. In the integral good
trace order on this sign the trace of \(JB\) survives modulo two
because the inverse ordinary unit is outside the order. The upper
inertia entry kills this trace modulo two and generates the radical.
It follows that \(D\bmod2\) starts in degree \(n\), so there are no
other roots in the open unit disc. Taking the minimum coefficient
valuation of \(D(2Y)\) gives \(m=\sum_\lambda f_\lambda d_Q\), with
\(f_\lambda\) the residue degree. Thus \(H=1\) for the minimiser
exactly when \(m<n\).

The Frobenius matrix in the relaxed direction, when \(g\in L\),
is \(\kappa I+\nu n_L\) with \(n_L\) the binary nilpotent of kernel
\(L\). The quadratic slope character on the cubic field has
valuation support at the quadratic places over the added primes.
Its Frobenius-square constraints put its reading in \(L\).
This makes the cubic trace coefficient equal to \(\kappa\).
The resulting comparison is

| Readings | \(\kappa\) | \(n\) | \(m\) | \(H\) | Limiting mass given \(b_Q=0\) |
|---|---:|---:|---:|---:|---:|
| \(g\notin L\) | — | 3 | 3 | 0 | 16/32 |
| \(g\in L,\ (g,g_0)\ne(0,0)\) | 1 | 4 | 3 | 1 | 7/32 |
| \(g\in L,\ (g,g_0)\ne(0,0)\) | 0 | ≥5 | 3 | 1 | 7/32 |
| \(g=g_0=0\) | 1 | 4 | 4 | 0 | 1/32 |
| \(g=g_0=0\) | 0 | ≥5 | ≥4 | \(\mathbf1_{m<n}\) | 1/32 |

Conditional on \(n=4\), the joint limiting law of the selected
normalised depth and finite Selmer dimension is

| \((d_Q/e,H)\) | \((1/2,1)\) | \((2/3,1)\) | \((3/4,1)\) | \((1,0)\) |
|---|---:|---:|---:|---:|
| Probability | 4/8 | 2/8 | 1/8 | 1/8 |

In the seven failures the reduced polynomial \(D(2Y)/8\bmod2\)
has degree \(k=2,1,0\) in four, two and one cases respectively.
It counts \(k\) full-depth points. The deficit \(n-m=1\) leaves
a single smaller-depth orbit with residue degree one and
ramification index \(4-k\). Its connected line equals \(L\).
In the eighth case every point has full depth and a different
line from \(L\).

At 373 the residues 535 put the level in the fourth row. At 17 the
residues 171 put it in the last row, where P5.3 gives \(n=6,m=4\).
The numbers 17 and 373 are the primes added to 431.

**Combining single raises.** In the graph construction of P5.4
take the normalised triples \(113,117,553,557\) with invertible
\(M=I+\Gamma[Q]\). Put \(x_0=M^{-1}\mathbf1\),
\(h=|Q|\bmod2\). Let \(R,S\) be the sums weighted by \(x_0\)
of the first Frobenius bit and of its difference from the third.
Then \(L=\langle P_1+hP_2\rangle\),
\(g_0=hP_2+SP_3\), \(g=g_0+P_2\).
For \(h=S=0\) the determinant gives \(n=m=3\), with no contributing
orbit. This occurs at \(431\cdot37\cdot47\), where the two triples
are \(113,557\), the matrix is the identity and the two single raises
contribute two and one binary dimensions.

Otherwise the reduction of \(D(2Y)/8\) has degree two and \(m=3\).
Two full-depth geometric points use two units of this sum, so
the remaining points form a single orbit with residue degree and
depth one. The group is \((\mathbb Z/2)^{n-3}\) with \(n=4\) if
\(R=1\) and \(n\ge5\) otherwise. Choose an infinite edgeless set
with the first two residues \(11\), then take an infinite subset with
constant third residue. Every nonempty finite subset gives rank zero
on the positive sign with all added \(U_q=1\). Even subsets have
no contribution and odd subsets have at least two binary dimensions
in one orbit. The [calculation in P6.3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/P6.tex)
uses the determinant before imposing the selection test.

Adjoining the fixed ray field in P6.1 preserves the independent
inertia of earlier edges. The same uniform Chebotarev estimate
of Thorner and Zaman applies. Except on a set of vanishing mass,
projection to the fresh columns is injective on the span of the
relaxed and translated systems. Thus the readings of a relaxed
basis and one translate become independent uniform traceless matrices.
Projection leaves a uniform scalar bit. With strict dimension zero four of sixteen pairs give
the first row and five give the second. With strict dimension one
four of sixty-four triples give the last row. Use \(\pi_1=\pi_0/2\).

**Remaining uncertainty.** Without the field test, given strict dimension
zero the limiting failure probability in dimension four is \(7/8\).
Over all sign dimensions the failure probability is
\(7/16+\theta_X/32+o(1)\), where \(\theta_X\) is the fraction
in the last row with \(m<n\). The next test is
\(D(2Y)/16\bmod2\). A nonzero polynomial forces \(m=4\). When
it vanishes and \(n=5\) all points have full depth. The distribution
of this polynomial and the higher orders is open.
At all strict dimensions together the lower and upper limits of
the failure rate conditional on \(d_Q<e\) lie between
\(7\pi_0/(16-9\pi_0)\) and \(1-\pi_0/(32-20\pi_0)\).
The full law requires failure masses by strict dimension.

Run the [field and matrix checker](hecke-slice-profiles/replay/check_parity_frequency.py)
with Python 3 and PARI/GP.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_parity_frequency.py
~~~

It checks the field rows for \(Q=\{7,43\}\) and \(\{7,43,47\}\),
the scalar inputs at 17 and 373, the joint system at 37 and 47,
7,444 graph and local bit choices through four vertices, projector identities through four
primes and all 64 pairs of full readings for the two-prime matrix.
The trace comparison, slope argument and distributional estimates
are written proofs. There is no independent eigenpoint replay here.

## Quadratic twists at a degree-one place

**Theorem (Ranks at a degree-one place).**
Let \(f\) be a weight-two newform of odd squarefree level \(M\)
and trivial character with coefficient field \(L\). Suppose
\(L_\lambda=\mathbb Q_2\), \(f\) ordinary at \(\lambda\), and
residual image \(\mathrm{GL}_2(\mathbb F_2)\). Use the model with
full integer action. For fundamental discriminants \(d\) of both
signs in absolute-value order put
\[
 r_d=\frac{\operatorname{rank}_{\mathbb Z}A_f^{(d)}(\mathbb Q)}{[L:\mathbb Q]},
 \qquad s_d=\operatorname{corank}_{\mathbb Z_2}
 \operatorname{Sel}_{\lambda^\infty}(A_f^{(d)}/\mathbb Q).
\]
On a set of density one,
\(r_d\le s_d=(1-w(f\otimes\chi_d))/2\).
The coranks zero and one have density one half each, and the mean
corank tends to one half. For any finite abelian 2-group \(B\),
the conditions \(r_d=s_d=0\) and
\(\Sha(A_f^{(d)}/\mathbb Q)[\lambda^\infty]\simeq B\oplus B\)
hold together on a set of positive density.

[Volume III, Theorem P11.1 and proof](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/P11.tex)
give the Selmer law. For the separate analytic argument, all fixed
rank moments and the change to ordering by newform conductor, see
[the large-order estimate](HECKE_BSD.md#controlling-rare-large-orders).
The input is [Smith II, Case 2.13 and Theorems 2.6 and 2.14](https://arxiv.org/pdf/2207.05143v2#page=9)
on Galois modules. Here is why the large dimension of the variety
does not introduce extra terms.

* Take the idempotent summand \(D=A_f[\lambda^\infty]\) and the
  projected local Kummer conditions. The determinant on the rank-two
  Tate lattice identifies the dual conditions and is perfect and
  alternating at every power. See
  [Smith I, Definitions 4.10 and 4.12](https://arxiv.org/pdf/2207.05674#page=29).
  The quadratic refinement negative on the three nonzero vectors
  is invariant. Thus [Morgan–Smith, Theorem 1.7 and Remark 1.8](https://arxiv.org/pdf/2103.08530v3#page=8)
  gives alternation on the finite quotient.
* The simple module \(U=D[2]\) has trivial equivariant automorphism
  group. Both Tamagawa ratios are one, since \(D/U\simeq D\).
  A universal class vanishes on the kernel of the residual action by
  procyclic restriction. Then \(H^1(S_3,U)=0\) by the normal subgroup
  of order three. The parity character is the sign on \(S_3\).
* After fixing local characters at \(2M\infty\), Smith's height is
  proportional to \(|d|\). The alternating nullity chain almost surely
  reaches zero or one in the chosen parity, and total variation controls
  this event. The first size moment bounds the tails. In
  [Nekovář, Theorem 12.2.3(1)](https://www.numdam.org/item/AST_2006__310__R1_0.pdf#page=430)
  take the original ordinary \(f\), twist by \(\chi_d\), and use base
  degree one. This includes twists ramified at two. Each finite path
  to zero specifying \(B\oplus B\) has positive mass. Kummer identifies
  the resulting primary group and forces rank zero.
* By the local sign calculation in [Pacetti, Theorems 3.2 and 4.2](https://arxiv.org/abs/1010.3781),
  the sign is \(-\operatorname{sgn}(d)\prod_{\ell\mid M,\ell\nmid d}
  W_\ell(f)\chi_d(\ell)\). Squarefree residue counts make the
  archimedean sign fair and independent of the odd local symbols.
  For any fixed finite list the corank formula holds simultaneously.

On the two [raised lines in Volume I, paper 2, §6](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/newforms.tex)
at \(431q\) with \(j=2\), the joint coranks \((0,0),(0,1),(1,0),(1,1)\)
have densities \((1,q,q,1)/(2(q+1))\).
The signs agree exactly for \(q\mid d\). On the joint positive sign
one may prescribe \(B\oplus B\) on either one line while retaining
rank zero on both on a set of positive density. For \(q=13\) this gives
[the pair of dimensions 108 and 87](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/newforms.tex).
Both dimensions can grow in the family, with no uniformity in the
twist estimate as \(q\) varies.

At 5603 the [joint primary law](HECKE_JOINT_PRIMARY.md#the-distribution)
gives the distribution modulo the maximal divisible subgroups on
all four sign families. With equal signs the binary Selmer spaces
coincide. With mixed signs one is a hyperplane in the other.
Given positive-side dimension \(n\) in a mixed family, the
negative-side dimension is \(n+1\) with probability \(2^{-n}\)
and \(n-1\) otherwise. Given the starting dimensions, the two
alternating chains evolve independently in the limit.

With both ranks zero and both indicated primary groups finite,
one can prescribe \(B_i\oplus B_i\) simultaneously with positive
density exactly when the two \(B_i\) have the same number of
generators. The congruence modulo four forces that restriction.
The first difference modulo eight separates the chains.

**Rank-one boundary.** The [rank transfer](HECKE_BSD.md)
uses finiteness over number fields to give \(r_d=s_d\) on every
twist. Conditional on the negative sign, coefficient rank one has
density one. An auxiliary split ordinary place also gives the
individual analytic order when either order or rank is at most one.
The joint primary law now concerns actual groups on all four sign
families. The degree-one twist argument does not bound the number
of twisting primes or give the analogous distribution for an
icosahedral residual image.

## Rank zero after bounded extra ramification

**Theorem (Rank zero after bounded extra ramification).**
Use the [line theorem](#selmer-ranks-with-scalar-restriction-at-two)
at \(M=N\prod_{q\in Q}q\). For each qualifying split-sign newform
there are infinitely many negative fundamental \(d\) coprime to \(2M\)
with at most five prime factors for which \(A^{(d)}\) has nonzero
central value, finite rational points and finite Tate–Shafarevich group.
The level becomes \(Md^2\), the signs at \(Q\) and residual module
stay fixed, and
\[
  \dim_k \mathrm{Sha}(A^{(d)}/\mathbb Q)[\lambda]
        \ge b_Q-2\omega(|d|).
\]
Above 431 choose any \(n+10\) edgeless vertices, so \(b_Q=n+10\).
This gives the lower bound \(n\) with all chosen primes still at
exponent one. The twist can depend on the form. Nonvanishing
at the original squarefree level remains a separate problem.

[Theorem III.3.3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/rank-zero.tex)
keeps the following explicit subspace. Impose zero localisation on
\(S^-(Q)\) at each prime of \(d\), at a cost of at most the dimension
of the Frobenius coinvariants, at most two per prime. Take \(d\) to be
one modulo 8 and at \(Q\), choosing a symbol at one prime of \(N\) to
ensure positive functional equation sign. The Kummer condition at
\(N\) is still unramified by minimality. At all other places the surviving
classes satisfy the twisted local conditions. After extension of scalars
they inject into the twisted Selmer group.

Nonvanishing for the twisted newform gives it for its coefficient
conjugates by rationality of the winding path and multiplicity one on
plus homology. Apply [Kato, Corollary 14.3](https://smf.emath.fr/system/files/filepdf/AST_2004__295__117_2.pdf#page=120)
over the trivial extension to the twist, a quotient of \(J_1(Md^2)\)
via \(J_0(Md^2)\) and an isogeny. By Kato, §14.1, the finite Selmer group
includes every prime. Its quotient Sha is therefore finite including
at 2. Kato credits Kolyvagin–Logachev for this case on p. 236.
Irreducibility excludes rational \(\lambda\)-torsion. Thus Kummer theory
identifies the Selmer group with the \(\lambda\)-torsion of Sha.
No BSD leading-coefficient formula is used.

### The nonvanishing input

**Lemma (Five auxiliary primes).**
For any primitive weight-two form of trivial character and level \(M\),
fix a reduced class modulo \(\operatorname{lcm}(8,M)\) equal to one
modulo 8 and giving positive root number for negative discriminants.
For all sufficiently large \(X\) some negative fundamental discriminant
in this class with \(X\le |d|\le2X\) has at most five prime factors and
gives nonzero central value.

The [sieve proof](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/rank-zero.tex)
uses [Hamdar–Leung, Lemma 2.1](https://arxiv.org/pdf/2609.26786v1#page=4)
with \(r=0\) and \(u=h^2\), and adapts
[Hua, §4](https://arxiv.org/pdf/2611.17848v1#page=4). Both are preprints.
Hua's theorem is stated for elliptic curves. For general newforms we
supply the weighted sieve calculation with no resonator.
[Lapid–Rallis, Theorem 1](https://arxiv.org/pdf/math/0402371#page=1)
gives positivity in the weak sense since the central character is trivial.
For squarefree \(m\) coprime to \(2M\), sum the first moments with
coefficients \(\mu(h)\) over \(h\mid m\). This imposes \(m\mid d\).
The main factor at \(p\mid m\) is \(B_p/(p+1+B_p)\), with
\(B_p=(1+1/p)^2-\lambda_f(p)^2/p\) in unitary normalisation.
Errors \(O(X^{1/2+\epsilon}m^{1+3\epsilon})\) sum to \(o(X/\log X)\)
through \(D=X^{0.249}\). Use [Hua–Huang, Lemma 2.4](https://arxiv.org/pdf/2212.13360v2#page=5)
at \(z=D^{1/5}\), with logarithmic penalty up to \(y=z^{3.99}\).
For the upper sieve with parameter below two, reduce its sifting
threshold to \((D/p)^{1/2}\). The integral of the penalty is less than
\(6/7\) of the lower main term. Six primes would cost at least
\(6-\log(2X)/\log y>6/7\), giving the claim.

### Elliptic route and comparison

**Corollary (An elliptic family at 431).**
For \(E=[1,-1,1,-9,-8]\) and \(n\ge1\) take any edgeless set \(Q\)
of \(n+40\) vertices with signed product \(D\equiv1\bmod4\).
Infinitely many fundamental discriminants \(d'\equiv1\pmod{8\cdot431D^2}\)
with at most twenty prime factors give twists \(E^{(Dd')}\) of
analytic and algebraic rank zero. The classes in \(S^-(Q)\) vanishing
locally at all primes of \(d'\) inject into the binary Sha of the twist,
giving \(\dim_{\mathbb F_2}\mathrm{Sha}[2]\ge n\).

[Corollary III.3.4](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/rank-zero.tex)
uses [Mazur–Rubin, Lemmas 2.10 and 2.11](https://arxiv.org/pdf/0904.3709#page=7)
and [Klagsbrun–Mazur–Rubin, Lemmas 5.2 and 5.4](https://arxiv.org/pdf/1111.2321#page=12).
The ramified twist line is transverse to the old unramified line
and isotropic for the same quadratic form. Each vertex has zero split
obstruction, so its split toric line is this unique other isotropic line.
At 431 use the odd discriminant valuation and at two the unramified
twist still contains the strict condition. Apply the published
[Hua–Huang, Theorem 1.1](https://arxiv.org/pdf/2212.13360v2#page=2)
at \(431D^2\) with residue one modulo \(8\cdot431D^2\) and the sign
giving root number one. The loss is at most forty dimensions. This
argument avoids both analytic preprints used for the five-prime bound.

[Smith, Theorem 1.5](https://arxiv.org/pdf/2207.05674#page=4) already
applies to this curve since \(E(\mathbb Q)[2]=0\). For each \(m\)
the ranks \(r_2=2m,\ r_4=0\) have positive joint mass, so the
Mordell–Weil rank is zero and the binary Sha dimension is \(2m\).
For analytic rank zero see also the
[dyadic converse, Theorem 1.1](sources/openai-goldfeld-two-converse-2026-10-07.pdf#page=1).
The contribution here is control of the selected primes and the
surviving subspace. The raised family varies even up to quadratic twist
because its places of nonzero Steinberg monodromy vary.

### Two explicit pairs of primes

**Proposition (Two central values).**
The following two curves have rank zero and
\(\mathrm{Sha}[2]\simeq(\mathbb Z/2)^2\).

| Curve | Conductor | Certified open interval for \(L(1)\) |
|---|---:|---:|
| \([1,-142,1,-263892,-41639165]\) | \(431\cdot1327\cdot2963\) | \((6.69719,6.69720)\) |
| \(E^{(-79\cdot113)}\) | \(431\cdot79^2\cdot113^2\) | \((0.90187,0.90188)\) |

[Proposition III.3.5](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/rank-zero.tex)
uses \(y^3-y-8=0\). For the first curve a division root is
\((567y^2+1165y)/8\), giving connected index 3. For the second,
\(-8927\equiv1\bmod8\) leaves index 2 unchanged. Each pair has
strict dimension two and global index 1. Explicit bases in
the norm kernel are \(q w_q\) at the two respective primes, with
\[
 (w_{1327},w_{2963})=(8y^2+16y+31,-2y^2+6y+7),\quad
 (w_{79},w_{113})=(-12y^2+8y+39,2y^2-14y+21).
\]
The valuations at the degree-two places give independence.
At \(3847537=431\cdot79\cdot113\) only the strict classes are
certified, with no central value asserted for that squarefree level.

Run the [checker](hecke-slice-profiles/replay/check_selmer_line.py)
from the root with Python 3 and PARI/GP 2.15.4.

```sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py --sha
```

It checks the two singleton states in each pair, the pair states,
the indicated classes and local signs. For conductor \(C\) and
\(x=\exp(-2\pi/\sqrt C)\) the positive root number gives the sum
\(2\sum a_m x^m/m\). The error through \(B=4\lfloor\sqrt C\rfloor\)
is at most \(4x^{B+1}/(1-x)\). The script encloses the exponential
using Machin's formula and alternating Taylor bounds, with outward
rounding on a binary grid for all 164664 and 741316 terms respectively.
The proof of finiteness and the passage to Sha are separate from
the finite calculations.

## Simultaneous Cassels–Tate pairings

**Theorem (Simultaneous Cassels–Tate pairings).**
Take finitely many elliptic curves over \(\mathbb Q\) with the same
marked two-torsion \(V\) of image \(S_3\). In \(H^1(\mathbb Q,V)\)
let \(S_i\) be their 2-Selmer spaces. Set
\[
 U=\sum_i S_i,\qquad
 L=\sum_i\bigwedge^2 S_i\subseteq\bigwedge^2 U,\qquad h=\dim L.
\]
Let \(\Sigma\) contain infinity, two and all bad primes. Use positive
squarefree twists supported outside \(\Sigma\) on three-cycle primes,
with the product locally square at \(\Sigma\). They preserve all
\(S_i\). The changes of the first Cassels–Tate pairings are exactly
the restrictions of one functional on \(L\). The \(2^h\) tuples
are uniform among admissible primes and among admissible products
ordered by maximum conductor. The latter family has counting function
asymptotic to a positive constant times \(X^{1/2}/(\log X)^{2/3}\).
These are restricted twist populations. They do not give the distribution
for unrestricted squarefree level raising.

[Volume IV, Theorem G](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex)
uses [Morgan, Lemma 2.8 and Proposition 3.3](https://doi.org/10.1112/plms.70066).
His Theorem 5.8 prescribes one pairing. Here the spaces can overlap.
[Tong, Theorems 1.1 and 1.2](https://hexagonmath.org/pdf/2612.04853v1)
treat a family with rational two-torsion and varying marked spaces.

1. Choose cocycles linearly. Only pairs from one \(S_i\) need a cup
   primitive. At each extraneous odd prime remove its inertia character
   by the quadratic character of that prime. For a relation among the
   wedges the tensor sum is a sum of squares. The invariant refinement
   equal to one away from zero supplies their primitives. These cancel
   the local terms of Morgan's formula. The remaining character is
   supported at \(\Sigma\) and vanishes on the admissible product.
2. Fix the field \(F\) of \(V\), the cocycles of \(U\) and all quadratic
   characters unramified outside \(\Sigma\). For a basis of \(L\) drawn
   from the indicated pairs, the primitives cut out an extension of
   relative degree \(2^h\). Commutators realise evaluations by all
   decomposable dual wedges. They fix \(F\) and generate every shift.
   Multiplying a three-cycle lift by such shifts proves minimality among
   Galois governing fields containing \(F\).
3. Count the joint Frobenius values of the basis readings and the
   quadratic characters with the residual sign fixed. Chebotarev gives
   uniformity at primes. Apply [Bellaïche–Soundararajan, Theorem 6](https://doi.org/10.2140/ant.2015.9.1825)
   to this finite abelian label on the density \(1/3\) set. The conductor
   multiplier is the square of the twisting integer.
4. By [Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5)
   the radical of the resulting pairing is exactly the image of
   4-Selmer. For \(s=\dim S_i\) and radical dimension \(a\),
   the 4-Selmer group is \(C_4^a\oplus C_2^{s-a}\). If \(a=0\),
   rank is zero and \(S_i\) maps isomorphically to the full 2-primary
   Tate–Shafarevich group. This argument needs no analytic nonvanishing.

## Graph kernels at rank zero

**Corollary (Graph kernels at rank zero).**
At \(E=[1,-1,1,-9,-8]\), for any finite vertex set \(S\) of
[the graph](#graphs-from-selmer-ranks), let \(\Delta_S\) be its
signed prime product congruent to one modulo four. The 2-Selmer
space of \(E^{(\Delta_S)}\) is the original vertex kernel
\(K_S=\ker\Gamma[S]\). For \(\dim K_S=2t\), the proportion of
admissible twists with rank zero and \(K_S\) as the entire 2-primary
Sha is \(\prod_{j=1}^t(1-2^{1-2j})\), in both orderings above.
For odd nullity add one isolated vertex. All pair kernels of a finite
graph occur simultaneously for one common prime twist. To embed the
kernels of all induced subgraphs at once one may add a disjoint set
of \(\dim K_S\) isolated vertices for each subset.

The [proof](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/kernels.tex)
uses the local part of the elliptic twist calculation above.
The connected line remains fixed because the twist at two is
unramified and inversion acts trivially on the finite flat two-torsion.
Its index 2 differs from global index 1. The probability is that a
uniform alternating matrix is nonsingular. In an \(s\)-dimensional
space the probability that a fixed subspace of codimension \(2j\)
is precisely the lifting space is
\(2^{\binom{2j}{2}-\binom{s}{2}}\prod_{i=1}^{j}(1-2^{1-2i})\).
Count the perfect forms on the quotient. Odd codimension is impossible.
The wedges for nonedges
are independent. For a subset and its added vertices prescribe the
matrix with cross block the identity and added block zero. Those
entries have independent wedges for the different subsets. The
original kernel consists of the classes unramified at the added
vertices. Separately, starting with isolated vertices one can
prescribe any graph's adjacency matrix as the first pairing, so its
kernel is precisely the subspace lifting to 4-Selmer.

### Three simultaneous descent tests

On [the four-cycle](#the-cycle-at-431) the two opposite pairs and
the full cycle have independent exterior squares. The
[example](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex)
gives relative proportion \(1/8\) for each triple. For a direct check run
`python3 research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py --pairings`
from the repository root with PARI/GP 2.15.4.

The three signed products are \(-17447,58697,-1024086559\).
One bit is half the third entry of
[ellrank](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank),
which is the binary dimension of \(\mathrm{Sha}[2]/2\mathrm{Sha}[4]\).
The checker first recovers the cycle, then verifies the prime conditions,
conductors and Selmer dimensions. In order 000 through 111 the primes are
19417, 2393, 15193, 7673, 3593, 8849, 36833 and 63097.
All three planes give rank zero and elementary Sha at two at 63097.
The untwisted triple is 011. For all 28 pairwise products the changes
from 011 add. These 111 descents are internal checks on the tables.
A zero first bit alone leaves the Mordell–Weil contribution open.
On the first plane [both second bits occur at individual primes](HECKE_PRIME_PAIRING.md).
At 15193 a point forces all lifts. At 19417 a tangent-plane obstruction
gives rank zero and full two-primary Sha of type \((4,4)\).
At 331217 the [joint first field](HECKE_PRIME_PAIRING.md#the-full-first-pairing-field-misses-a-lift)
gives the same Frobenius class as at 19417, yet all lifts survive on the first plane.
Every auxiliary prime enters the conductor squared, so the construction
does not give a semistable family.

## Marked higher pairings in conductor order

**Theorem (Marked higher pairings in conductor order).**
Use the family of [simultaneous pairings](#simultaneous-casselstate-pairings).
For the twist of curve \(i\) by the admissible product \(m\), put
\(D_{i,j}=\operatorname{Sel}_{2^j}\) and \(F_{i,j}=2^{j-1}D_{i,j}\subseteq S_i\).
The \(j\)-th alternating pairing on \(F_{i,j}\) is
\[
 B_{i,j}(x,y)=2^{j-1}\langle x_j,y_j\rangle_{\rm CT}
\]
on the images of lifts to \(D_{i,j}\). Its radical is \(F_{i,j+1}\).
Fix \(j\ge2\) and prescribe all earlier pairings. Their radicals
determine the current spaces. For \(t_i\in\bigwedge^2 F_{i,j}\)
whose sum is nonzero in \(\bigwedge^2 U\), the sign
\((-1)^{\sum_i B_{i,j}(t_i)}\), extended by zero off the prescribed
event, sums to \(o(N(Y))\) uniformly against multiplicative weights
bounded by one. Here \(N(Y)\) counts **all** admissible products up
to \(Y\), equivalent to a maximum conductor cutoff. The estimate
also holds if both the count and the sum use exactly \(s\) primes
for any fixed \(s\ge j\), including the subfamily with every
prime individually admissible. For these counts the unweighted
first forms have the law of Theorem G for every fixed \(s\ge1\).
Thus on any history of positive relative density, entries on
independent wedges are jointly uniform. In particular on one curve
the next form is uniform alternating at every fixed step.

[Volume IV, Theorem H](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex)
uses the [lifting rule](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex)
of Theorem G. See [Smith, Definition 4.11](https://arxiv.org/pdf/2207.05674#page=29)
and [Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5).
[Smith I, Theorems 1.5, 4.18 and 8.12](https://arxiv.org/pdf/2207.05674#page=4)
and [Smith II, Theorem 2.14 and Example 3.3](https://arxiv.org/pdf/2207.05143v2#page=12)
give the unrestricted rank-sequence comparison and grid methods.
Here the marked subspaces are retained under one common twist.
All moving primes are three-cycles, so none supplies the active
identity action of Smith I, Definition 4.19.

1. For distinct individually admissible primes \(p,q\), take
   \(A=\operatorname{Res}_{\mathbb Q(\sqrt{pq})/\mathbb Q}(B^{(p)})_{\mathbb Q(\sqrt{pq})}\)
   and the sum-and-difference isogeny \(\phi\) from
   \(B^{(p)}\times B^{(q)}\). Its adjoint satisfies
   \(\phi^\dagger\phi=[2]\) and acts on two-torsion as \((\pi,\pi)\)
   with \(\pi\) the coordinate sum. Suppress a common further twist.
   On the intersection of the two \(F_j\)'s the sum of the \(j\)-th
   forms is the \((j-1)\)-st form \(C\) of \(A\) evaluated on lifts
   orthogonal to \(\ker\pi\) in \(F_{A,j-1}\). Indeed for matched
   \(2^j\)-lifts \(u\) of \(x\), \(\phi u\) is killed by \(2^{j-1}\).
   Then \(X=2^{j-2}\phi u\) projects to \(x\) and
   \(C(X,k)=\langle u,\phi^\dagger k\rangle_{\rm CT}=0\) on the kernel.
   Naturality gives the sum, independent of the orthogonal lifts.
   Adding \(\pi^*\beta\) leaves the lift condition unchanged and
   adds \(\beta(x,y)\) to the answer.
2. Allow any fixed list of disjoint prime pairs and restrictions
   from the composita attached to arbitrary subsets of the list.
   The two-torsion is \(V\) tensored with a regular permutation
   module. Its factors are copies of \(V\), so there is no rational
   two-torsion and local \(H^1\) vanishes at all three-cycle primes,
   including the finitely many comparison primes. The sum of the
   origin divisors descends. At the comparison places the moving
   twist may be unramified nontrivial. In
   [Morgan, equations (3.5)–(3.6)](https://doi.org/10.1112/plms.70066)
   lift \(a=dP_v\) by the coboundary of \(1\otimes P_v\).
   The extra term pairs the unramified twist with the fixed
   character \(P_v\cup b+\gamma_{ab}\).
3. At each step prove translation invariance by one alternating
   form pulled back under the coordinate sums on precisely those
   factors using every pair. At step one take a residual evaluation
   \(h\) fixing the quadratic fields. Commute successively with
   inertia at one prime of each pair. The product of the inertia
   differences kills every proper subset and gives the group norm
   on the full set. A last commutator with an independent evaluation
   gives the wedge flip of Theorem G, fixing all quadratic labels.
   Chebotarev and [Bellaïche–Soundararajan, Theorem 6](https://arxiv.org/pdf/1508.02095#page=6)
   give the unweighted translation law.
4. For a character nontrivial under these translations, correlate
   its values at \(pn,qn\) using a **new** pair. Include both twists
   and their restriction of scalars. Partition by their earlier
   forms through \(j-2\). The two original history indicators at
   step \(j-1\) omit the new pair. Orthogonal reduction expresses
   the sign product using the remaining forms at step \(j-1\).
   A full translation preserves both indicators and all lift
   conditions, and reverses the sign for a suitable choice of
   \(\beta\). Induction gives cancellation on every part, without
   dividing by its density.
5. On a finite set of individually admissible primes the number
   of divisors of the moving product has limiting mean
   \(L=\sum 1/(p+1)\) and variance at most \(L\). Open the weight
   and apply Cauchy–Schwarz in \(n=m/p\). Each off-diagonal uses
   the fixed cutoff \(Y/\max(p,q)\). The diagonal and the variance
   cost at most \(2/\sqrt L\) in the normalised limsup. Then let
   \(L\) grow. This is a relative [Kátai argument](https://arxiv.org/abs/1705.07322).

### A fixed number of twisting primes

The [proof in P14](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/P14.tex)
uses one small prime to reduce each pairing order and one large
prime to vary the final first form. Write \(\Lambda=\operatorname{Gal}(A_\Sigma/K_2)\)
for the local square labels of Theorem G and put
\(\alpha=1/(3|\Lambda|)\), the prime density of each label.
For \(\omega(m)=s\ge1\) fixed, the number of admissible \(m\le Y\) is

\[
 N_s(Y)\sim |\Lambda|^{s-1}\alpha^s
 \frac{Y(\log\log Y)^{s-1}}{(s-1)!\log Y}.
\]

Omit \(|\Lambda|^{s-1}\) if each prime must have trivial label.
In either case \(Y=\sqrt{X/\max_i N(E_i)}\) for maximum conductor \(X\).

- **Existence.** Take disjoint prime intervals of individual
  admissibility. Squaring the average after Cauchy–Schwarz in
  the remaining variables costs \(1/R\) on the diagonal for
  \(R\) first choices. Every cross term is a sum of lower-step
  tests by the comparison above. Taking upper limits from the
  last interval to the first needs just ordinary Chebotarev.
- **Uniformity.** Fix the label in each interval. Two choices
  for the same variable give a pair with square product at the
  old places. Local cohomology vanishes at all excluded three-cycle
  primes even on the enlarged list. This bounds the number of
  histories via the filtration by copies of \(V\). For the final
  prime compare with a reference prime of the same label, using
  the local coboundary calculation also at that reference prime.
  The resulting fields have bounded degree and log discriminant
  \(O(1+\log Z)\) for small primes at most \(Z=Y^{1/\log\log Y}\).
- **Exceptional term.** The sign-reversing commutator
  \(z=[b_d,h']\) is central in the field of the cocycles and
  primitives. Use [Thorner–Zaman, Theorems 1.4 and 3.1](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf#page=6)
  with the same abelian subgroup for \(g,zg\). A zero close enough
  to matter is simple. In the factorisation for \(\langle b_d,z\rangle\)
  the unique vanishing character is invariant under \(h'\), hence
  trivial on \(z\). The zeta function of the fixed field of \(z\)
  vanishes there too. Refactoring over the fixed field of
  \(\langle g,z\rangle\) shows the exceptional terms agree.
- **Summation.** Up to negligible harmonic mass the smaller primes
  occupy distinct geometric intervals between \(\log Y\) and \(Z\).
  The large-prime cutoff is \(Y\) divided by their product.
  Freezing it on each box costs a relative error tending to zero
  with the interval width. The final label is forced, and the
  smaller primes are unordered.

### Cancelling wedges

Fix the first tuple. For **two curves**, any cancelling combination
of second entries is a sum on the common radical. Quotient the
product by diagonal two-torsion and apply orthogonal reduction at
\(j=2\). This gives a first pairing on the glued surface.

For **any list of graph curves at 431** repeat copies to write
the test as a sum on pairs \(x_i,y_i\) in the corresponding first
radicals. The matrix \(M=\sum_i x_i y_i^{\rm tr}\) in vertex
coordinates is symmetric. At every vertex \(v\) the entries on
incident edges sum to zero since \(x_i,y_i\) are in the same induced
kernel. Thus \(M\) is spanned by \(zz^{\rm tr}\) for indicators of
induced even subgraphs. Split cycles along chords to match the edge
entries, then use nonedge pairs and singletons.

For each such \(z\) use the graph extension property to attach
\(s-1\) independent vertices to its support of size \(s\) with
columns a basis of \(z^\perp\). The new rows force the first
coordinates into the line of \(z\), then the original rows force
the added coordinates to zero. This curve has the one-dimensional
Selmer group spanned by \(z\) even after the common twist. The extra
vertices are transvection primes, where the further twist is
unramified and the ramified Kummer line stays the unique transverse
isotropic line. Its first form vanishes by alternation.

Append the pairs \((z,z)\) to kill \(M\), then append pairs
\((x_i,0),(0,y_i)\) to cancel the two self-products. All appended
tests vanish. After padding to even length, the rows lie in a
self-dual binary code \(L\) for the dot product. Indeed first
adjoin the all-ones vector, then complete in its perpendicular
modulo that vector. Quotient the product by \(L\otimes V\).
This is a maximal isotropic subgroup. Twice the polarisation
descends to a principal one and both tuples die on cohomology.
Orthogonal reduction therefore computes the test from the first
pairing on this abelian variety. Symmetry suffices.

Partition by the finitely many local square classes at extra
vertices. Choose a reference product in each nonempty part. The
ratio character is trivial at those places. At primes dividing
the reference product the glued two-torsion has vanishing local
\(H^1\) since all its factors are \(V\). The coboundary calculation
works there for ramified characters too. Thus fixed prime labels
and finitely many local square classes suffice. On primes apply
Chebotarev. On products separate the finitely many reference
primes, then apply the same squarefree count. Label indicators
expand in multiplicative weights, so all other second entries
are uniform subject to these sums on products.

The [vertex test](HECKE_SHARED_PLANES.md#the-vertex-test) now gives
the joint law at every fixed depth for any two or three distinct
graph twists. At the [shared plane](HECKE_SHARED_PLANES.md#two-curves-with-the-same-plane)
the third sum is fair after both earlier forms vanish on both curves.
For [four distinct twists on one plane](HECKE_SHARED_PLANES.md#four-curves-on-a-common-plane)
dependencies at step two can disappear at step three. The general
higher law and the individual prime-twist law remain open here.

## The limits of prime labels

**Corollary (The limits of prime labels).**
Take one curve \(E\) of [Theorem G](#simultaneous-casselstate-pairings)
and distinct admissible primes \(p_0,\ldots,p_t\), \(t\ge1\),
with equal first form. Among further admissible primes \(r\)
fix \(B_1(r)\). The common first form at \(p_i r\) is
\(B_1(p_0)+B_1(r)+B_1(1)\). Write \(F\) for its radical.
The \(t\) differences

\[
 D_i(r)=B_2(p_i r)+B_2(p_0 r),\qquad 1\le i\le t,
\]

are jointly uniform on \(\operatorname{Alt}(F)^t\) in relative
prime density. One may take \(p_0=1\) if the first forms equal
\(B_1(1)\). For \(m=\dim F\ge2\) every finite Galois field governing
these differences by Frobenius at \(r\) ramifies at every prime in
the list and has degree divisible by the attainable minimum
\[
                         6\,2^{2m(t+1)+t+t\binom m2}.
\]
The [minimum degree calculation](HECKE_PAIRING_FIELDS.md) also
treats individual tests, nonlinear observations and the success
probability of a predictor using a smaller field.

On the first four-cycle plane the untwisted bit and the bits at
19417 and 2393 are zero. Among admissible \(r\) with first bit
zero on this plane the two products give different images from
8-Selmer with relative density \(1/2\). The radical is the plane
for a zero second bit and zero for a one. This statement concerns
their difference. It assigns no frequency to either row alone.

**Why no finite labelling works.** Take any finite set of labels
and any function from primes to that set. Infinitely many primes
give first bit zero, so two distinct such primes share a label.
For infinitely many larger \(r\) of first bit zero their two
products have identical ordered labels but opposite lift decisions.
The argument allows any finite exclusions. A governing field for
the second pairing on twists by a single prime remains open here.

**Proof.** The [argument in Volume IV, Chapter 3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex)
and [P14.a](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/P14.tex)
use the [orthogonal comparison](#marked-higher-pairings-in-conductor-order)
at step two. For each \(i>0\) restrict scalars from
\(\mathbb Q(\sqrt{p_0p_i})\) on the twist by \(p_0\).
The resulting first form on further twisting by \(r\) determines
\(D_i\) by orthogonal lifts. Translating that form by an alternating
form pulled back by coordinate sum adds its restriction to \(F\).
The lift condition is unchanged.

The diagonal in each restriction is isotropic and is exactly
the trace kernel, so fixed lifts suffice. Inertia at \(p_i\)
for \(i>0\) swaps just its own coordinates. Commuting with
two evaluations produces all translations on that component
while preserving the old labels. Change reference index for
ramification at \(p_0\) when prime. The absolute bound follows from
[Proposition P14.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/P14.tex)
by taking all \(t\binom m2\) independent tests. This part uses
only fixed fields.

**Higher steps.** Fix \(s\ge j\ge2\) and a positive-density history
as in Theorem H on products of \(s\) primes in conductor order.
Even given arbitrary fixed finite labels on every subtuple of at
most \(j-1\) primes in increasing order, every binary prediction of
a step-\(j\) test of nonzero total wedge succeeds with frequency
\(1/2+o(1)\). In the [fixed-count proof](#a-fixed-number-of-twisting-primes)
freeze \(s-j\) small primes. Each label indicator omits an active
coordinate. Group them into weights \(w_i\) omitting coordinate
\(i\). Cauchy–Schwarz removes the first weight. For each distinct
first pair \(p,q\), the remaining products
\(w_i(p,\cdot)\overline{w_i(q,\cdot)}\) still omit coordinate \(i\).
At step one the weight is constant. Expand the predictor by the
bounded number of label patterns and divide by the positive
history frequency. This also allows the assignments and decision
rule to vary with the cutoff for fixed alphabet sizes.

In particular for \(s=j\) on a plane the first \(j-1\) forms
vanish with frequency \(2^{1-j}\). On that event even labels on
all proper subproducts give no limiting advantage for the next bit.

## Prescribed flags in the primary group

**Corollary (Prescribed flags in the primary group).**
For the curve \([1,-1,1,-9,-8]\) at 431 start with the twist for
any vertex kernel \(S\). Fix
\(S=R_1\supseteq\cdots\supseteq R_{h+1}=0\), \(s_j=\dim R_j\),
\(s_j-s_{j+1}=2a_j\). Write \(P_{2a}=\prod_{k=1}^a(1-2^{1-2k})\).
The relative frequency in the restricted product family of rank
zero with
\[
 \mathrm{Sha}[2^\infty]\simeq\bigoplus_j(\mathbb Z/2^j)^{2a_j},
 \qquad 2^{j-1}\mathrm{Sha}[2^j]=R_j\subseteq S
\]
is \(\prod_j 2^{\binom{2a_j}2-\binom{s_j}2} P_{2a_j}\).
For each fixed \(s\ge h\ge1\) this same proportion holds among
products of exactly \(s\) additional primes in conductor order,
also when each is individually admissible. Thus \(h\) primes suffice
after fixing the original graph, even avoiding any fixed finite set.
On a plane the proportions for \((\mathbb Z/4)^2,(\mathbb Z/8)^2,(\mathbb Z/16)^2\)
with exactly two, three and four primes are \(1/4,1/8,1/16\).

The [proof](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex)
applies the [first count](#graph-kernels-at-rank-zero) to
\(R_j/R_{j+1}\) at every step. Equal subspaces require a zero form.
No nonzero rational class survives the final step. Every remaining
order-two class pairs nontrivially at its last step, so the full
pairing is perfect alternating. Isolated vertices give any desired
list at fixed residual representation. The third pairing in
particular gives the image from 16-Selmer.

When the exterior squares inject jointly into the common exterior
square, the frequencies multiply for one common twist. The opposite
pairs and full four-cycle give \((\mathbb Z/2^{b_i})^2\) for any
positive \(b_i\) with proportion \(2^{-\sum_i b_i}\), even with
exactly \(\max_i b_i\) common primes. This gives \(1/64\) with two
at exponent four and \(1/512\) with three at exponent eight.
Prime 19417 checks only the first three zeros. The auxiliary
primes enter squared, leaving the semistable problem open.

Run `python3 research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py --lifting`
for the finite algebra. It counts actual radicals through even dimension
six, restricts forms to the cycle planes, and checks the isogeny on
all matched pairs of geometric four-torsion under all invertible
actions with relative sign. In dimension four it tests orthogonal
reduction on all 64 alternating forms, including the 30 where the
projection of the orthogonal complement is proper. It tests inertia
differences through five pairs. For all 1,099 labelled graphs on one
through five vertices the same command compares the rank of the
indicator squares with the dimension cut out by the edge constraints,
then checks the 14,068 auxiliary line constructions.
These internal checks compute no
higher pairing on a curve and establish no arithmetic density.

## Finite Selmer parity and the depth of inertia

**Theorem (Finite parity at a split raise).**
Take the residual representation of \([1,0,0,0,-1]\) at 431.
At \(431q\) take a newform in the block with \(U_q=1\), full
coefficient-ring model and local integers \(\mathcal O\) at \(\lambda\).
Here \(q\) is a transvection prime with \(6y-13\) nonsquare at
the degree-two prime in \(y^3-y-8=0\). Put \(e=v_\pi(2)\)
and let \(d\le e\) be maximal with inertia at \(q\) trivial
modulo \(\pi^d\). The strict dimension is zero. With \(X\) the
quotient of the \(\lambda\)-primary Tate–Shafarevich group by its
divisible subgroup, [Theorem III.3.6](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/parity.tex)
gives the following table.

| Newform root number | Finite Selmer dimension | Corank | \(X\) |
|---|---:|---:|---|
| \(-1\) | 1 | 1 | 0 |
| \(+1,\ d=e\) | 0 | 0 | 0 |
| \(+1,\ d<e\) | 1 | 0 | \(\mathcal O/\pi^{e-d}\) |

In the last two rows \(X\) is the entire primary group. The unequal
residues 1 and 5 force \(d=e\) since the first Frobenius matrix would
otherwise move the connected line. This gives both finite ranks at a set
of added primes of density \(1/8\). On the negative sign
[finiteness](HECKE_BSD.md) gives coefficient rank one and trivial
primary group, so \(X\) is the entire primary group in every row.

The normalized generator \(x\) has exceptional index \(i\). The
class \(x\operatorname{Nm}(x)\) gives the global line \(P_i\).
The old dyadic projector, corrected by the trace at \(q\), has image
\(P_1\) and kernel \(P_i\). Compare the integral trace order with its
old augmentation before dividing the dyadic inertia matrix. For
\(d<e\) the leading matrix is proportional to \(n_i\). For \(d=e\)
the divided matrix in basis \(P_1,P_i\) has rows \((1+h,0),(\beta,h)\),
where \(h=(1+U_{431})/2\) and \(\beta\) is the divided inertia entry
at \(q\). These calculations decide the connected line independently
of any parity theorem.

[Nekovář, Theorem 12.2.3(1)](https://www.numdam.org/item/AST_2006__310__R1_0.pdf#page=430)
already proves ordinary corank parity at two over the rationals. Use
[12.1.4(ii)](https://www.numdam.org/item/AST_2006__310__R1_0.pdf#page=423)
for the abelian interpretation and 12.5.6.2 for rational local duality.
[Garai–Jha–Shekhar, Theorem 1.4](https://arxiv.org/pdf/2611.08316#page=4)
uses odd primes and matching residual ordinary quotients.
[Li, Remark 3.4](https://www.math.columbia.edu/~chaoli/raising.pdf#page=6)
gives an earlier odd-dimensional example over the rationals at level 65.
The comparison here computes the correction from inertia for split raises.
The two completed division cubics at 431 have derivatives at the
chosen roots whose ratio is \(((y^2+5y+8)/8)^2\). Their common
square class gives \(4\mid\#E(\mathbf F_q)\) exactly for exceptional
position two. Reciprocity with the normalised generator reduces
this to its third dyadic residue modulo four. This also supplies
the first bit for [both congruence depths](HECKE_DEFORMATION_COMPARISON.md#large-coefficient-fields-on-two-prescribed-lines).

For the positive sign the Selmer group is finite cyclic over the local
integers. Use the determinant pairing with a generator of the trace dual.
[Morgan–Smith, Definition 1.6 and Theorem 1.7](https://arxiv.org/pdf/2103.08530v3#page=7)
and [Proposition 4.11](https://arxiv.org/pdf/2103.08530v3#page=24)
identify the obstruction to an invariant quadratic refinement.
To detect an annihilator \(a\), test all multiples \(at\) of the
pairing. The obstruction is additive after identifying all duals by
the original pairing. This extends the test from units to nonunits.
A binary quadratic refinement works once \(ac=0\bmod2\), for the
inertia entry \(c\) at \(q\). One step earlier the Frobenius and
inertia transvections require incompatible values on the fixed line.
This is the step that measures length over ramified coefficient rings.

### Four split sign spaces

**Proposition (Four split sign spaces).**
For the split raises in [Proposition III.3.7](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/parity.tex),
every negative line equals the global line and has finite rank one.
All positive lines have nonzero central value. Entries count embeddings
over \(\mathbb Q_2\). A polynomial lists the lines \(P_1+bP_i\) over
its roots.

| \(q\) | Global | Positive connected lines | Positive finite ranks | Winding determinant valuation |
|---:|---|---|---|---:|
| 13 | \(P_2\) | \(P_1,P_3,P_3\) | 0,0,0 | 11 |
| 31 | \(P_2\) | \(P_1,P_1,P_1\) | 0,0,0 | 9 |
| 43 | \(P_3\) | \(b^3+b^2+1\) | 0,0,0 | 8 |
| 37 | \(P_3\) | \(b^2+b+1\) and three \(P_3\) | 0,0,1,1,1 | 12 |

Run `python3 research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py --parity`
with PARI/GP 2.15.4 and room for a 5 GB stack. The exact sign cuts
precede the joint primary quotient on dual modular symbols modulo
\(2^{24}\). The probes are 3, 19, 11 and 3. On the positive space
at 15947 the polynomial of \(T_3-1\) has coefficients
\(1,62,128,110,172,104\) modulo 256. Three roots have valuation
\(1/3\), forcing one totally ramified cubic orbit. It has \(e=3,d=1\)
and primary group \(\mathcal O/\pi^2\), of order four but with a
one-dimensional kernel of \(\pi\). Winding independence and
[Kato, Corollary 14.3](https://smf.emath.fr/system/files/filepdf/AST_2004__295__117_2.pdf#page=120)
give finiteness of the full Tate–Shafarevich group as in Volume III, §3.2.1.
This concerns finite Selmer parity only. For a generator \(g\), balance
and perfection force \(B(g,\pi g)\ne0\) since \(B(\pi g,\pi g)=0\).
Exactly one of \(B\) and its rescaling by \(1+\pi\) is nonalternating.
This illustrates the Tate-module refinement of Morgan–Smith. The
classical obstruction of
[Poonen–Stoll, Theorem 5 and Corollary 7](https://arxiv.org/abs/math/9911267)
can occur even with a principal polarisation.

## Rank zero at squarefree levels

The auxiliary primes of the [two pairing constructions](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/rank-zero.tex)
are three-cycles. Their residual trace one rules out a squarefree new
raise at those primes. Even at another good odd prime, quadratic twist
inertia contains \(-I\) on four-torsion, whereas Steinberg inertia
fixes a primitive vector. Use split transvection raises instead.

**Theorem (Simultaneous rank zero at squarefree levels).**
Take the residual system of \(E=[1,0,0,0,-1]\) at 431. Add a nonempty
finite set \(Q\) of transvection primes, including one eligible prime,
and impose newness and \(U_q=1\) at each. Use the full coefficient-ring
model \(A_f\). Assume \(b_Q=0\). On the positive root number sign
\(W_{431}=(-1)^{|Q|+1}\) every such variety has rank zero and

\[
 \Sha(A_f/\mathbb Q)[\lambda^\infty]=X_\lambda
   \simeq\mathcal O_\lambda/\pi_\lambda^{e_\lambda-d_Q},\qquad
 d_Q=\max\{0\le a\le e_\lambda:I_q\text{ trivial on }
 T_\lambda A_f/\pi_\lambda^a\text{ for all }q\in Q\}.
\]

Here \(e_\lambda=v_{\pi_\lambda}(2)\). The connected and global
lines agree exactly when \(d_Q<e_\lambda\).
[The proof in Volume III, P5.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/P5.tex)
combines the preceding finite parity argument with simultaneous oldness.
Corank parity and the bound of one give a finite cyclic primary group.
Modulo \(\pi^{d_Q}\) the base sign and the eligible old trace kill the
good trace radical. Binary matrices then give invariant refinements for
all multiples of \(\pi^{e-d_Q}\). A prime attaining the minimum rules out
the preceding power by the socle test when \(d_Q<e\).

All these primary groups are killed by two. With the other hypotheses
retained, exponent four requires positive strict dimension. At
\(Q=\{31,211,1741\}\) the [squarefree example](HECKE_SQUAREFREE_FOUR.md)
has \(b_Q=1\), matching lines and a rational newform of rank zero with
\(\Sha[2^\infty]\simeq(\mathbb Z/4)^2\). The intersection of two quadrics
there gives one class. Tangent planes obstruct any further halving.
At \(Q=\{3643,98299\}\) the same two lines again coincide with
\(b_Q=1\). An [oriented halving and a second tangent test](HECKE_SQUAREFREE_EIGHT.md)
give rank zero and \(\Sha[2^\infty]\simeq(\mathbb Z/8)^2\).

**Theorem (Primary groups at squarefree raises).**
At \(431q\) take one eligible prime and the positive split sign.
Let \(s(q)=\sum_\lambda\dim_{\mathbb F_2} X_\lambda\), once per
local orbit in this residual sign block. The varieties are semistable,
absolutely simple and geometrically nonisogenous for distinct \(q\).
Let \(4(j+2)\) be the full length. If the two retained residues agree,
write \(i\) for the exceptional position and \(\nu\) for its bit of
five plus the common bit of five. Put \(a=v_2(q+1-a_q(E))\).

| Input | \(s(q)\) | Contributing local orbits |
|---|---:|---:|
| \(i=3\) | \(j-2\) | one totally ramified of degree \(j-1\) |
| \(i=2,\nu=1\) | \(j-2\) | one or two |
| \(i=2,\nu=0\) | at most \(j-3\), equality for \(a=2\) | at most \(j-3\) |

[The proof in Volume III, P5.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/P5.tex)
uses the characteristic polynomial \(P\) of the inertia generator \(c\)
on the positive sign order. The integral sign quotient is saturated here.
Killing inertia imposes the old quadratic on the original sign quotient,
whose two torsion dimensions contribute to \(v_2(P(0))=a+2\).
Use the old point and all split new points in one trace order. On the
positive signs substitute \(U_{431}+1=0\), \(\operatorname{Tr}F_q-a_q(E)
=q+1-a_q(E)\), \(c=X\). If \(v\) is the first column of the dyadic
inertia difference and \(M\) the dyadic Frobenius difference,
\(\det(v,Mv)\) is divisible by \(P\) by ordinary stability and
separation of the newforms by \(c\). Its constant term also has
valuation \(a+2\), so the ratio is a unit. The degree-three terms give

\[
  P(2Y)/8\bmod 2=[i=3](1+Y^2)+\nu Y.
\]

The minimum coefficient valuation of \(P(2Y)\) is \(j+1-s(q)\).
For \(i=3\), two roots have valuation one and the \(j-1\) others
have total valuation one. They form a single orbit with primary group
\((\mathbb Z/2)^{j-2}\). The class lifts through \(\lambda^{j-2}\)
and no further in the uniformiser filtration. The ray conditions
\(55\) with \(i=3\) or \((i,\nu)=(2,1)\) give a set of density \(3/64\)
with a single nonzero group of order two. The conditions \(11,i=3\)
give a disjoint set of density \(1/32\) with at least two binary classes
on one orbit. These densities concern primes \(q\). Other places over
two, joint prescription as in Theorems G and H and unbounded depth are
outside these conclusions.

**Proposition (Two squarefree sign checks).**
At 7327 and 20257 the positive split sign has a single contributing
local orbit with primary group \((\mathbb Z/2)^2\) and \(\mathbb Z/2\),
respectively. Every line in each selected space has nonzero central value.
[The exact cuts in P5.3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/P5.tex)
use PARI/GP 2.15.4 with a 6 GB stack. Run
`python3 research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py --semistable`.
At 7327 the first two shifts leave ten dimensions. Adding \(T_{19}-5\)
leaves the required six using the full length 28 in P2. At 20257 the
first two shifts already leave four. The small slopes are three copies
of \(1/3\) and two of \(1/2\), respectively. Winding determinants have
valuations 15 and 10 at precision 24. These internal calculations test
two levels and are separate from the density proof.

**Corollary (Prescribing the single-prime groups on a graph).**
For any finite or countable simple graph choose at each vertex
zero, one or at least two binary dimensions in the positive split
block at that single raise. [Volume III, P5.4](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/P5.tex)
realises all choices with distinct eligible primes and
\(b_S=\operatorname{nullity}_{\mathbb F_2}(I+\Gamma[S])\)
on every finite subset. Take index three and pairs 15, 55, 11,
respectively. Use \(d=P_1,c=P_2\). The vector and diagonal bits are one. Over the normal
closure of the ray field the earlier ramified classes still cut out
the full product of copies of \(V\). Inertia at each earlier prime
hits just its own copy nontrivially. Thus every new column has
density \(2^{-n}\) times the ray density after \(n\) choices.
The extra row vanishes on the kernel by \(x^t Mx=\sum x_i\).
In particular on an edgeless graph the positive sign gives
rank zero at all nonempty finite products in the sense of P5.1. The primary groups on the
single raises can be prescribed in the three stated ranges even
with this requirement. Higher pairings on the product levels
remain undetermined.

For instance 37 and 47 give two and one binary dimensions with
no edge. Evaluate \(-37(-7y^2+11y+9)(13-6y)\) at the simple root
\(17\bmod47\) to get \(18=21^2\bmod47\). Thus the positive split
choice at \(431\cdot37\cdot47=749509\) also gives rank zero.
In fact every group on this sign vanishes by P6.3.

### Depth and primary groups on one orbit

**Theorem (Depth and primary groups on one orbit).**
In the \(i=3\) branch above 431 with normalised residues \(11e'\),
\(e'=3,7\), the three tests below give \(j\ge7\). If \(D_0(A)=0\)
or \(e'=7\), then \(j\ge8\). On the positive split sign there is
one contributing local orbit. Its coefficient completion is totally
ramified of degree \(j-1\). Its variety is semistable, absolutely
simple and of Mordell–Weil rank zero, with
\[
  \Sha(A_f/\mathbb Q)[\lambda^\infty]\simeq(\mathbb Z/2)^{j-2}.
\]

| \(q\) | Newform level | \(x\) for \(y^3-y-8=0\) | \(e'\) | \(D_0(A)\) | \(j\) | Binary dimension |
|---:|---:|---|---:|---:|---:|---:|
| 2131 | 918461 | \(21y^2-57y+25\) | 3 | 1 | 7 | 5 |
| 8447 | 3640657 | \(-9y^2+13y+17\) | 7 | 0 | 9 | 7 |
| 38921 | 16774951 | \(3y^2-7y-31\) | 7 | 1 | 9 | 7 |

The level is the radical of the conductor. The abelian variety has
conductor \((431q)^{\dim A_f}\) by
[Darmon–Diamond–Taylor, Theorem 1.52](https://www.math.mcgill.ca/darmon/pub/Articles/Expository/05.DDT/paper.pdf#page=47).

**Tests and proof.** See [Volume III, P5.5](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/P5.tex)
and the [proof](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iii/P5.tex).
Use \(\eta=6y-13\), with residues of \(x\) in unit order \(315\).
In the normal closure \(\Omega\), take the conjugates in unit order
\(531\) at one dyadic place and put \(L=\Omega(\sqrt{x_2},\sqrt{x_3})\).
Use classes of \(L\) with even valuation off \(2q\) and square unit
parts at the four places above \(q\) where \(x_1\) has odd valuation.

At each split dyadic place record \(I=[u\equiv3\bmod4]+[e'=3]v\)
and \(V=v\bmod2\) for \(2^v u\). At the eight ramified places let
\(D\) count odd valuations modulo two and let \(D_0\) restrict the
count to \(\eta_1\equiv1\bmod8\).

* \(A\) has constant \(I\) across all eight places, \(D=0\) and
  \(\sum V+D_0=1\).
* \(B\) has constant \(I\) within each four-place fibre and \(D=1\).
* \(C\) has \(I=0\) everywhere and \(V=1\) at exactly two places
  exchanged by changing one radical sign. At every ramified place
  require even valuation and unit part \(1\bmod2\).

Write \(l_n,b_n\) for the lower and upper Frobenius coefficients
in P2 and \(a\) for the quadratic scalar. Put \(\epsilon=D_0(A)\).
The first two rows give \(l_3=b_3=0\) and \(l_4=\epsilon a\).
If \(a=1\), use the ordinary lift through degree five when \(l_4=0\)
and the extra flat lift of Theorem 5.4 when \(l_4=1\).
The fifth slope character kills \(1+2\mathcal O\) at the ramified
places by norm compatibility through the unramified quadratic extension.
The two selected split readings sum to \(b_3+a=1\), contradicting
reciprocity for \(C\). Hence \(a=l_4=b_4=0\).

**The sixth coefficient.** In degrees five and six the split inertia
bits sum to one on each fibre and cancel across fibres for \(A\).
The fifth pairing gives \(l_5=0\). The determinant gives
\([c^6]\operatorname{Tr}M=a_3=[c^3]M_{11}\). In degree six the split
Frobenius reading is \(l_6\), and the ramified reading is
\(b_6+[\eta_1\equiv1\bmod8](l_6+a_3)\). Thus
\[
                 l_6=\epsilon a_3.
\]
At 8447 this suffices. At 38921 the following extra argument is used.

On \(G_\Omega\) put \(X,Y,Z=\chi_{x_1},\chi_{x_2},\chi_{x_3}\)
respectively and \(A_i=[c^i]R_{11}\) before the shear. The first
matrix has diagonal \(Z\), off-diagonals \(X+Z,Y+Z\). The quadratic
off-diagonals are \(XZ,YZ\). Hence
\(\partial(A_3+ZA_2+XZ)=Z\smile(X+Y)\). Adding the cubic slope
conjugated by the interchange of axes one and three gives a character.
For \(e'=7\) this class has even valuations away from \(q\) and
reads \(a_3\) on the uniformiser at all six dyadic places.
Indeed the cubic truncation kills inertia over \(\mathbb Q_2(\sqrt7)\),
and the Frobenius matrix is scalar through degree three.
Norm to \(\mathbb Q(\sqrt{-431})\). The reading is \(3a_3=a_3\).
The class number is 21 and \(q\) is inert, so the norm class is
generated by \(-1,q\). Both pair trivially with 2. Thus \(a_3=0\).

**Exact depths from a single sign space.** The field tests alone
give \(7,8,8\) as lower bounds. For the upper bounds and the last
step in the second and third examples, keep the full block including
both old translates at \(q\). In the proof of Theorem D this block
is free over the two signs since \(q\) is inert in the quadratic
field. Each characteristic-zero joint sign thus has rank \(j+2\).

Use the definite algebra of discriminant \(431\), with Eichler level
\(q\). By [Dembélé–Voight, Theorem 3.9 and §4](https://arxiv.org/pdf/1010.5727#page=11)
the cuspidal part in characteristic zero is the \(431\)-new space,
as required by residual conductor. At \(431\) a uniformiser acts as
\(-W_{431}\) by the local transfer described by
[Martin, p. 8](https://arxiv.org/pdf/1701.07864#page=8).
At \(q\) the split normaliser reverses the marked edge, giving
\(W_q\). The choice of signs has no effect on the rank. Take
integral functions constant on both involution orbits. This free
lattice has an orbit basis. The good Hecke projector including
\(T_2\) preserves it and selects the required system since
the old roots and new signs all reduce to one. The projector
exists integrally by the local decomposition of the finite
Hecke image over \(\mathbb Z_2\). Its reduction splits off
\(j+2\) dimensions inside the generalised kernel of \(T_3+1\)
since \(3\) is inert in the cubic. Constants have \(T_3=4\).
This uses transfer only in characteristic zero.

| \(q\) | Orbits | Successive nullities of powers of \(T_3+1\) | Block sizes at zero | \(j\) |
|---:|---:|---|---|---:|
| 991 | 8992 | 3, 6, 6 | 2, 2, 2 | 4 |
| 1801 | 16311 | 2, 4, 5, 6, 6 | 4, 2 | 4 |
| 2131 | 19255 | 3, 6, 8, 9, 9 | 4, 3, 2 | 7 |
| 8447 | 75772 | 2, 4, 5, 6, 7, 8, 9, 10, 11, 11 | 9, 2 | 9 |
| 38921 | 349164 | 3, 6, 8, 10, 11, 11 | 5, 4, 2 | 9 |

The two controls have \(j\ge4\) by their ray pattern alone.
In the first three rows the lower bound accounts for every dimension.
In the last two it accounts for at least ten of eleven. A one-dimensional
complement would contribute a size-one Jordan block, impossible since
the second nullity is twice the first. Thus both blocks have length
\(44\). By P5.2 each indicated orbit has local degree eight and
primary group \((\mathbb Z/2)^7\). The distinct partitions concern
the same operator on the chosen lattices. They are not partitions
of the full Hecke algebras.

**Replay.** The [Sage driver](hecke-slice-profiles/replay/check_raised_brandt.py)
checks the cubic generators and constructs right ideal representatives
in the order on \(1,i,(1+J)/2,i(1+J)/2\) with
\(i^2=-1,J^2=-431,iJ=-Ji\). Its reduced discriminant is \(431\),
so it is maximal. The ideals are inverse images of matrices with
columns on one line at an auxiliary prime or the order itself.
The normalised norm form of \(I'I^{-1}\) takes value one exactly
for an isomorphism. The 37 inequivalent classes exhaust mass \(430/12\)
by [Voight, Theorem 25.1.1](https://jvoight.github.io/quat-book.pdf#page=423).

The [C++ backend](hecke-slice-profiles/replay/raised_brandt.cpp)
enumerates norm shells by bounding three coordinates using the
inverse Gram diagonal and solving the fourth coordinate quadratically
with integer checks. For an ideal \(I\) mark a line in the local
column space at \(q\), modulo left units. A multiplier from \(I\)
to \(I'\) of relative norm \(3\) transports the line, counted modulo
target units before reduction. Relative norm \(431\) gives the unique
ramified neighbour up to units. A multiplier of relative norm \(q\)
has rank one modulo \(q\). The kernel specifies its source line
and the image is the kernel of the dual map. The code checks
both involutions and commutation on line classes, four neighbours
with multiplicity, and equality of the integral rows throughout each
orbit. It factors the residual binary matrix after triangular elimination,
takes successive preimages starting at zero, checks every basis
against the original equations and stops when the dimension stabilises.
The inputs to the two computations are the field generators and the
rational primes, respectively.

**Which fixed field is insufficient?** Let \(E/\Omega\) be the
maximal elementary abelian \(2\)-extension unramified outside
\(2,431\). This extension is finite by the square-class sequence
and is normal over \(\mathbb Q\). Among eligible primes of pattern
\(117\), every possible Frobenius class in
\(\operatorname{Gal}(E/\mathbb Q)\) occurs at **both** \(j=4\)
and \(j=9\).

Indeed the controls \(991,1801\) have generators \(-y^2+5y+1\)
and \(-5y^2+25y-31\). They match \(8447,38921\), respectively.
The normalised binary ray coordinates in Volume I, paper 3, §6.5 record the
dyadic residues, the bit at the simple prime of \(431\) and the
real sign. For \(117\) only the sign is free, since inertness
determines the simple-prime bit from it. The two pairs have
positive and negative norm respectively.

To see that no additional quadratic test over \(\Omega\) separates
a pair, align Frobenii above the transposition \(\tau\) fixing the
cubic \(K\). They then act as Frobenii at the degree-one primes
of \(K\). Put \(V=\operatorname{Gal}(E/\Omega)\). Complex conjugation
at the real embedding of \(K\) splits the extension of
\(\langle\tau\rangle\) by \(V\). Each invariant character of \(V\)
therefore extends to \(\operatorname{Gal}(E/K)\) by setting it zero
on that involution. Its conductor divides \(8\cdot431\infty\)
since \(2\) splits completely in \(K\), \(1+8\mathbb Z_2\)
consists of squares and odd principal units are squares. Thus
the two Frobenii agree on each extended character by the ray
calculation. Their difference in \(V\) lies in the annihilator
of \((V^\vee)^\tau\), namely \((1+\tau)V\), exactly the changes
obtained by conjugation by \(V\).

This rules out a nonempty class condition in this field guaranteeing
\(j\ge8\) for **every** prime of pattern \(117\) satisfying it.
It gives no frequency within a class and does not exclude a rule
with finitely many exceptions, a larger field or other ramification.

**A separate check at 918461.** The [symbol checker](hecke-slice-profiles/replay/check_918461_symbols.py)
takes coinvariants for complex conjugation on the relative binary
Manin symbols. It finds 230258 edge orbits and 153504 independent
triangle relations, leaving dimension 76754. The generalised kernel
of \(T_3+1\) there has dimension 36. Since 3 is inert in the cubic,
the selected block contributes at least \(4(j+2)\) to this kernel.
Indeed its two cuspidal copies, including old translates, have twice
this dimension before coinvariants. Conjugation commutes with the
projector and differs from the identity by a square-zero operator. Consequently \(j=7\) and \(a_3=1\).
This upper bound is the only modular-symbol input for these three rows.

Run the [field checker](hecke-slice-profiles/replay/check_raised_reciprocity.py)
with PARI/GP and the two Hecke checks with Sage 10.9, GCC and M4RI. The former tests each
candidate class directly and requires no completeness of the list.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_raised_reciprocity.py --single-orbit
sage -python research/arithmetic/hecke-slice-profiles/replay/check_918461_symbols.py
sage -python research/arithmetic/hecke-slice-profiles/replay/check_raised_brandt.py
~~~

### Eight binary classes on one orbit

**Theorem (Depth ten at 13039043).**
Take \(q=30253\) and \(x=61y^2-33y-215\) in the cubic above.
The depth is \(j=10\) and the full block has length \(48\).
On the positive split sign there is one contributing local orbit,
of totally ramified degree nine, with
\[
             \Sha(A_f/\mathbb Q)[\lambda^\infty]
                    \simeq(\mathbb Z/2)^8 .
\]
This is the entire primary component at the indicated place.
The variety is semistable, absolutely simple and of rank zero by
[P5.2](#depth-and-primary-groups-on-one-orbit). Its newform level
is \(431q=13039043\).

The [checker](hecke-slice-profiles/replay/check_raised_brandt.py)
verifies primality, inertness in the quadratic field, norm \(-q\),
the two required square tests for \(x\), nonsquareness of \(\eta\)
at the degree-two prime and residues \(113\) in unit order \(315\).
In particular \(i=3\).

**Field bound, retrospective.** The short three-class search above
did not find \(C\) among the tested products. Instead, use the
[full elimination through degree six](HECKE_DEFORMATION_COMPARISON.md#a-reciprocity-test-through-degree-six).
As in P5.5 use unit order \(531\) in the normal closure, so \(x_1\)
is exceptional. The local formula of P2 distinguishing the two
nonexceptional indices by \([\eta_1\equiv3\bmod8]\) still applies.
On the reference split fibre \(\eta_2\equiv3\bmod8\), and the
two remaining unit values \(1,5\) are both \(1\bmod4\). Thus
the reference labels for the conjugation identity are unchanged.

The [field calculation](hecke-slice-profiles/replay/check_raised_reciprocity.py)
takes the first 28 local columns of the 36 verified test classes
over \(L\), allowing all origins of the three split fibres.
The cubic pairs \((l_3,b_3)\) allowed by these equations are
\((0,0),(0,1)\). The fourth triples \((l_4,b_4,a)\) are
\((0,0,0),(0,1,0)\), so in particular the quadratic scalar
vanishes. Both \(l_5\) values pass the fifth equations until imposing
\(r_{2,1}+r_{3,0}=l_5+b_3 h\) from P2. This forces \(l_5=0\).
Keeping the surviving origins and allowing both fourth upper bits,
the sixth equations give only \(l_6=0\). At each step the preceding
vanishing ensures existence of the lift being tested. Thus
**\(j\ge8\) by field arithmetic alone**. This uses only necessary
equations and requires no completeness assertion on the degree-24
square classes.

**Exact depth.** Use the same
[orbit lattice](#depth-and-primary-groups-on-one-orbit) as above.
The following test identifies the summand even without the field bound.

There are 271875 orbits. Successive kernel dimensions of
\(N=T_3+1\) are \(5,7,8,9,10,11,12,13,14,15,15\).
Intersect the stable kernel with \(\ker (T_2+1)^{15}\), obtaining
a space \(V\) of dimension 12. On \(V\), \(N\) has blocks \(10,2\)
and \(U=T_2+1\) has rank five and square zero. As before, the
integral Hecke projector cuts out a nonzero direct summand of
dimension \(j+2\) in \(V\). It commutes with both operators.
The [backend](hecke-slice-profiles/replay/raised_brandt.cpp)
computes both matrices on the first kernel by checking
\(T_\ell X=XD_\ell\) on every row of a basis matrix \(X\).

The simultaneous commutant on \(V\) has binary dimension 14.
The checker solves the two linear commutation equations and
checks on a basis that
\[
            \operatorname{tr}(D\mid\ker N)=0
            \qquad(DN=ND,\ DU=UD).
\]
Here the kernel is taken in \(V\). Any proper nonzero commuting
projector would split this two-dimensional kernel into two
nonzero parts, since the nilpotent \(N\) has a kernel on each
nonzero summand. Its trace there would be one. Thus \(j+2=12\).
In particular, discarding the three singleton blocks by \(T_2\)
alone would still have left a possible \(10+2\) splitting.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_raised_reciprocity.py --through-six
sage -python research/arithmetic/hecke-slice-profiles/replay/check_raised_brandt.py 30253
~~~

### A common reciprocity relation for all depths

**Proposition (A product of squares for the next lower entry).**
For either pattern \(113,117\) above 431, suppose \(3\le n<j\).
Given the pure fixed-mark representation modulo \(c^n\), the
following finite test returns \([c^n]\ell\). A one means \(j=n+1\)
and a zero means \(j\ge n+2\). Thus one can start at \(n=3\),
since \(j\ge4\). The element used for reciprocity is the same at
every step and every such \(q\). The finite group in which the
relation is evaluated still depends on the lower representation.

**The fixed relation.** Use the cubic \(K\) with the exceptional
embedding fixed by the residual upper transvection. Number its
dyadic places in unit order \(315\), so the third is exceptional.
Put
\[
      a=(y-2)(y^2-3y+2)/2=(-5y^2+9y+4)/2 .
\]
It has norm four and is positive at the real place. Its dyadic
square classes are \((-2,-10,5)\). Indeed the roots in this order
are \(24,13,27\bmod32\), and the valuations are \(1,1,0\)
with odd parts \(7,3,5\bmod8\). At the roots \(-12,24\bmod431\)
the values are \(19=197^2,394=136^2\bmod431\). Thus \(a\)
is square at both primes of 431.

It is also square at **both** primes over every such \(q\).
Apply Hilbert reciprocity to \((a,x)\). The dyadic contribution
vanishes since \(x\) reads \(11e'\) and \(5\) pairs trivially
with units. Only the degree-one prime of \(q\) can contribute,
where \(x\) has valuation one. Thus the unit \(a\) is square
there. Its norm four makes its residue norm at the other prime
square, which over finite fields gives the assertion.

Take \(\tau,\sigma\) in the dyadic decomposition group over
\(\mathbb Q\) lifting reciprocity at \(-1,2\), with \(\tau\)
in inertia. We also need an inertia lift \(\gamma\) of \(5\)
modulo squares killed by the pure representation through degree
\(n\). This choice requires no knowledge of the top coefficient.
Over the unramified extension of degree a power of two at least
\(n+1\), Frobenius to that power acts trivially since its matrix
is \(1+O(c)\). Use an inertia lift of the reciprocity image there
of \(1+4t\) for integral \(t\) with residue trace one. Its norm is
\(5\bmod8\). Its square root generates the unramified quadratic
extension by the equation \(z^2+z=t\), so it pairs trivially with
all units. The [finite flat test](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/local-equations.tex)
therefore kills its action. The pure representation here is the
one with both tame marks one, so the scalar untwisting at \(q\)
has disappeared. The same choice works up to any prescribed
finite precision. By compactness one can even choose one such
\(\gamma\) for all these representations at once.

Choose \(t_i\in G_{\mathbb Q}\) transporting the fixed dyadic
place to the three indicated places of \(K\), and write
\({}^t h=tht^{-1}\). Put
\[
       g= {}^{t_1}(\sigma\tau)\,
          {}^{t_2}(\sigma\tau\gamma)\,
          {}^{t_3}\gamma \in G_K .
\]
The three factors lie in \(G_K\) by complete splitting.
Every binary character of \(K\) unramified outside \(2,431,q,\infty\)
kills \(g\). Indeed its value is the sum of its local pairings
with \(a\) at two, and all other terms vanish. This remains true
if any finite set of eligible \(113,117\) primes is allowed at
once. We use [Milne, Class Field Theory](sources/milne-cft403.pdf),
III §4, V §5 and VIII §5, for local reciprocity, norm
compatibility and the Hilbert product formula.

**The finite computation.** Write \(R_{<n}\) for the known
representation and \(H\) for its image on \(G_K\). This is a
2-group since the residual image there has order two. Let \(D\)
be the Galois group over \(K\) obtained by adjoining to the field
of \(H\) its maximal elementary abelian 2-extension unramified
outside the indicated places. It is finite by the square-class
sequence and normal by construction. In \(D\) write
\[
                         g=\prod_i h_i^2 .
\]
Such a word exists since the quotient by squares is elementary
abelian and its characters kill \(g\). Only a finite group
search is needed once the field and the local maps are given.

Lift \(H\) by inverse image in
\(\mathrm{SL}_2(\mathbb F_2[c]/c^{n+1})\), then divide its kernel
\(1+c^n\mathfrak{sl}_2\) by the kernel of the functional
\[
             \pi\begin{pmatrix}d&b\\s&d\end{pmatrix}=d+b .
\]
This gives a central extension \(\widetilde H\) by one bit.
Indeed conjugation permutes the basis
\(e_{12}, e_{21}, \mathbf1+e_{12}+e_{21}\), and \(\pi\)
selects the coefficient of the fixed first vector. In
\(\widetilde H\) multiply the squares of **arbitrary** lifts of
the images of \(h_i\), obtaining \(P\).

Choose a determinant-one lift \(F\) of \(R_{<n}(\sigma\tau)\)
whose sheared lower entry vanishes through degree \(n\).
The shear is that of the [repeated-root theorem](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex),
with lower parameter \((R(\tau)-1)_{11}/(R(\tau)-1)_{12}\).
It is known modulo \(c^{n-1}\), which suffices. Changing its last
bit changes the lower entry by zero in this precision, since the
shear adds the parameter times the trace and its square times
the upper entry, and the trace starts in degree at least two.
In this frame \(R(\tau)\) is upper unipotent through degree \(n\)
by the pure inertia calculation \( \kappa=0\bmod c^j\) in
[P2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/P2.tex).
Thus replacing \(\sigma_*=\sigma\tau^\nu\) by \(\sigma\tau\)
preserves the lower entry. It vanishes below \(n\) by the stopping
theorem. The remaining bit can be set to zero by adding \(c^ne_{21}\)
if necessary, preserving determinant. Lift \(R_{<n}(t_i)\) arbitrarily
to determinant-one matrices \(T_i\). Put
\[
       P_0=(T_1 F T_1^{-1})(T_2 F T_2^{-1})
             \quad\text{in }\widetilde H .
\]
The output is the central bit of \(P P_0^{-1}\).

**Why this returns the coefficient.** The actual representation
through degree \(n\) exists by \(n<j\). Compatible bases may be
used throughout, or lifted by conjugation from the lower precision.
Over the field of \(H\) its last kernel is elementary abelian, so
on \(G_K\) it factors through \(D\). It therefore gives \(P\) on
\(g\), independently of the square word, since the central kernel
has exponent two. Its value at \(\sigma\tau\) differs from \(F\)
by \(1+c^n B\) with \(B\) traceless. The two conjugators affect
this error only by their residual permutations. Their own last
bits cancel because \(F\) reduces to the identity. The two
nonexceptional places select the other two basis coefficients of
\(B\), whose sum is \(B_{21}\). The third factor contributes
nothing by the choice of \(\gamma\). Hence the central difference
is exactly \(B_{21}=[c^n]\ell\). This also proves independence of
the allowed local choices. Reparametrising \(c\) with linear term
one preserves the first nonzero coefficient.

The construction decides one coefficient without finding the next
global lift. It needs the lower lift and may require a large Kummer
extension. In particular it gives no uniform computational bound
and no density assertion.

### How much extension makes the slopes additive?

**Proposition (Degrees for simultaneous additivity).**
Use the P2 parameter before the dyadic shear, \(L\) of degree
24 as above, and \(Z=R_{21}/R_{11}=\sum Z_i c^i\) on \(G_\Omega\).
Take \(n<j\). To make every coefficient through degree \(n\)
a character by restricting to a finite extension of \(L\), the
least relative degree is two at \(n=7\) and **four** at \(n=8\).
Thus the second minimum is absolute degree 96. In general any
such extension has relative degree at least
\[
                   2^{\,\#\{d\ge3:\ d\text{ odd},\ 3d\le n\}} .
\]
This bound concerns the raw slope on a subgroup. It does not
bound the degree needed to predict a single Frobenius value or
to use a corrected cochain.

**The first two failures.** Write \(X,Y,Z'\) for the Kummer
characters of \(x_1,x_2,x_3\) in order \(531\) of the conjugate
units, and \(A_i=[c^i]R_{11}, P_1=[c]R_{12}\). On \(G_L\)
we have \(Y=Z'=0\). Put \(B=R_{12}/R_{11}\). By P2,
\(Z=O(c^3)\), \(R_{11}=1+O(c^2)\) and
\(B=cP_1+O(c^3)\) there. In fact the quadratic coefficient
of \(B\) on \(G_\Omega\) is \(Z'\). Expanding
\[
 Z(gh)-Z(g)=R_{11}(g)^{-2}Z(h)/(1+B(g)Z(h))
\]
gives the cochain identities on \(G_L\)
\[
 \partial Z_7=(A_2+P_1)\smile Z_3,\qquad
 \partial Z_8=A_2\smile Z_4 .
\]
In degree eight the denominator contributes nothing because
\(Z(h)^2\) has only even powers and \(B\) has no quadratic term.
The same expansion on \(G_\Omega\), with linear slope \(Y+Z'\)
and quadratic slope \(Z'\), gives
\(\partial Z_3=X\smile(Y+Z')\) and
\(\partial Z_4=Z'\smile Y\).

Take inertia elements \(s_i\) at the three conjugate primes
above \(q\) in \(\Omega\), with tangent matrices
\(N_1=e_{12},N_2=e_{21},N_3=\mathbf1+N_1+N_2\) respectively.
The commutators below are in \(G_L\). Their quadratic matrix
is the identity. Antisymmetrising the last two cup formulas gives
\[
\begin{array}{c|rrrr}
 &A_2&P_1&Z_3&Z_4\\ \hline
 [s_1,s_2]&1&0&1&0\\
 [s_2,s_3]&1&0&0&1
\end{array}
\]
and \(s_1\in G_L\) has \(P_1=1\). A pure cup of two characters
vanishes as a **cochain** on a subgroup precisely when one
factor vanishes there. Each choice of a factor in the first
identity and a factor in the second gives two independent
characters, by these evaluations. Conversely killing \(A_2,P_1\)
works for both. This proves the minima, including for nonnormal
extensions. More generally the same slope identity gives a
sufficient subgroup in every degree \(n\ge7\), defined inside
\(G_L\) by
\[
     R_{11}\equiv1\bmod c^{\lceil(n-2)/2\rceil},\qquad
     R_{12}\equiv0\bmod c^{n-5}.
\]
It is closed under multiplication by \(R_{21}=O(c^3)\), hence
is a subgroup by finiteness of the truncated image. Both error
terms in the slope identity then have order at least \(n+1\).

**A correction over \(L\).** At either of these two orders write
the displayed coboundary as \(\chi_u\smile\chi_v\) over \(L\).
Since it is zero in cohomology, \(v\) is a norm from
\(L(\sqrt u)\) by the quadratic norm criterion. The norm cochain
\(\beta\) of P2 has the same coboundary, so \(Z_n+\beta\) is a
character on \(G_L\). Two such corrections differ by a character
of \(L\), whose local pairings with any one global test class sum
to zero. This removes the choice from the **total** reciprocity
relation. It gives no invariance for a single local term, and
computing the correction can still require the varying norm field.

**Growth with precision.** All matrices below come from the normal
subgroup generated by inertia at \(q\). In the pure ring the inertia
matrices \(T_i=R(s_i)\) are involutions by the marked relation at
\(q\). For each odd \(d\ge3\) with \(3d\le n\) this subgroup
contains an element \(g_d\) with
\[
            R(g_d)=1+c^d(N_1+N_2)+O(c^{d+1}).
\]
For \(d=3\) use \([T_1,T_3]=(T_1T_3)^2\).
The trace of \(T_1T_3\) starts with \(c^2\), by determinant one
and \(\det(N_1+N_3)=1\). Cayley–Hamilton gives the commutator
as \(1+c^2\mathbf1+c^3(N_1+N_3+b\mathbf1)+O(c^4)\).
Multiply by its conjugate interchanging axes one and two. The
scalar terms cancel and the required coefficient remains.

For the induction let \(U=R(g_d)\), \(T=T_1\). The commutator is
\[
          1+(UT-TU)U^{-1}T^{-1}.
\]
The term of degree \(d+1\) in \(UT-TU\) is \(\mathbf1\).
The next is scalar too, since all coefficients involved are
traceless (use \(\det U=1\), \(d\ge3\) and the form of \(T\))
and commutators of traceless binary matrices are scalar.
Multiplication by \(U^{-1}T^{-1}\) adds \(N_1\) in degree \(d+2\).
Again multiply by the conjugate swapping one and two. This gives
\(g_{d+2}\). All \(g_d\) lie in \(G_L\) by their zero linear part.

Take ordered products using each \(g_d\) zero or one times.
The quotient of two different products has the same leading
matrix as \(g_d\) for the first differing \(d\). Call this
quotient \(v\). Then \(\operatorname{Tr} R(v)=\det(R(v)-1)\)
has order \(2d\), so Cayley–Hamilton gives
\(\operatorname{ord}_c Z(v^2)=3d\). On a subgroup where every
slope coefficient through \(n\) is additive, every square of a
subgroup element has zero slope through \(n\). The products
therefore represent distinct cosets, proving the bound.

**Why the direct comparison between primes fails.** The above
inertias persist over any fixed auxiliary field unramified at
\(q\), even after passing to its normal closure. In particular
on the common subgroup for two distinct raising primes \(q,r\)
with both depths at least eight, take the pair
\(([s_2,s_3],[s_1,s_2])\) at \(q\). The coboundary of the
difference of seventh slopes evaluates to one. The \(r\)-lift
is unramified at \(q\), so its contribution is zero. This also
excludes cancellation in any nonempty finite sum by testing
one prime at a time. At each prime one may adjoin its own
quadratic correction field, which varies.

There is a second difference from the [Theorem H comparison](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/P14.tex).
There Frobenius minus one is invertible on the residual plane
at the moving primes. Here the transvection \(F\) gives
\(\dim V/(F-1)V=1\) on the residual plane \(V\), already a
nonzero unramified local cohomology group. Thus neither the local
vanishing nor direct additivity of differences supplies the
first averaging step. This argument leaves open a method using
other cochains or a distribution theorem for their evaluations.
In particular even infinitude at \(j\ge8\) remains open here.

## Semistable quotients with even Manin index

**Theorem (Semistable quotients with even Manin index).**
For \(p=8623\) take any prime

\[
 q=71l^3+8084l^2z+306432lz^2+3866624z^3,\qquad
 (l,z)\equiv(1,0)\pmod{2^{24}p}.
\]

At level \(pq\) there is an optimal newform quotient with even
Manin index. Its coefficient order in the indicated cubic block
has image \(\mathbf Z_2+2W(\mathbf F_4)\) and this block contributes
exactly one to \(v_2 I(g)\). There are infinitely many such primes,
beginning with the seed 71. The quotients are semistable, absolutely
simple and pairwise geometrically nonisogenous.

[Theorem II.2.3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-ii/quotients.tex)
uses the two-projector comparison above in a new setting. On the full
block take \(P\) projecting to the new part with a specified \(U_q\).
On both the Hecke lattice and the étale lattice the intersection with
this part equals the image of \(b_q(1+\sigma U_q)\). For the order
this is the [signed new row](HECKE_DEFORMATION_COMPARISON.md#the-ideal-supported-on-prescribed-signs).
The [shared projection argument](#the-manin-index-at-431-and-its-quadratic-twists)
gives the cohomology assertion and cancels the determinant corrections. The rank-one \(U_p=1\) sign has denominator two, so
removing that line and one rational elliptic line leaves a discrepancy
of one if the remaining pair belongs to one rational orbit.

In the cubic field of \(y^3-5y-36\) put \(a=(y^2+5y-4)/8\).
For \(v=7l+256z\), the displayed cubic is the norm of
\((l+va)/4\). It has no fixed prime divisor on this progression
by the value 71 and the allowed class \((0,1)\bmod71\).
[Heath-Brown and Moroz, Theorem 1](https://ora.ox.ac.uk/objects/uuid%3Af9bbed32-c170-427e-b683-8fd72a426827/files/m98f5c889f0f41496bdbd5f3cfca2b711)
applies. The conjugates of \(-((l-v/4)a-va^2)/4\) are the roots
of a semistable elliptic model of conductor \(pq\). With the
normalised generator residues \(1,5,3\) one has \(j=2\). Use
the elliptic augmentation on the rank-three sign order \(\Gamma\)
to see that \(C=\mathfrak m_\Gamma/2\) (division inside the
generic fibre) is an order. In \(C/2C\) the elliptic four-torsion
and the raised tangent rows give a column \((1,\beta)\) and
the ordered identity forces \(\beta^3=1\). This generator accounts
for all three dimensions, giving a linear and an unramified
quadratic factor. The latter isolates the required orbit. The
squarefree conductor and the inertia action on endomorphisms give
geometric distinctness. This argument leaves the total contribution
of the other blocks at two undetermined.

**Proposition (A quotient of dimension 106).**
At \(5603=431\cdot13\) the degree-106 newform orbit with
\(W_{431}=W_{13}=1\) has even Manin index.
[Proposition II.2.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-ii/quotients.tex)
uses the same projector, with the orbit condition verified by
\(T_3\) on the positive sign pair. The two simple factors have
degrees 1 and 106 and binary primary ranks 1 and 2.
Run [check_manin_431.py](hecke-slice-profiles/replay/check_manin_431.py)
with `--semistable` for the two sets of finite inputs. The checker
does not compute a global Manin index or certify the infinite step.

## Manin index four at prime level

**Theorem (Manin index four at 1319).**
The unique degree-69 orbit in weight two with trivial character at
prime level 1319 has a semistable, absolutely simple optimal quotient
with Manin index four. The differential quotient is a single
\(\mathbb F_4\)-line, hence \((\mathbb Z/2)^2\). After projecting
to the \(T_3^2+T_3+1\) primary part at two, the pullback in the
saturated orbit lattice is defined by
\[
        a_2(h)=a_1(h),\qquad a_6(h)=a_3(h)\pmod2 .
\]
There are no conditions on the other components.

See [Theorem II.2.5](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-ii/quotients.tex)
and [P4.g](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-ii/P4.tex).
[Česnavičius, Proposition 5.8 and Theorems 5.10 and 5.19](https://arxiv.org/pdf/1703.02951v3)
gives the comparison, the examples at 431 and 2089 with valuation one,
and saturation at odd primes for squarefree level.

**Proof and reusable test.** On an ordinary block in the
[connected lattice formula](#the-manin-index-and-the-connected-lattice),
let \(e\) project to a newform orbit, \(O=eT\) have binary rank
\(r=\operatorname{rank}_{\mathbb Z_2}O\) and put
\(\mathfrak f=T\cap eT^0\). Suppose \(2e\in T\) and \(2e\) has
rank \(2r\) on \(V/2V\). Then \(2eV=V\cap eV^0\) by saturation.
Intersect with the rational connected subspace. In the coordinate
given by the projected connected generator,
\[
 S_e=\tfrac12\mathfrak f,\qquad
 i(e)=r-\operatorname{rank}_{\mathbb F_2}(2e\mid T/2T),
\]
since the image of \(2e\) on the order modulo two is
\(2O/2\mathfrak f\). In particular if \(T\) is local with
residue degree \(f\), \(r=2f\) and \(e\ne0,1\), this gives \(i(e)=f\).
The image length is a multiple of \(f\), positive since \(e\notin T\),
and smaller than \(r\) since \(\mathfrak f\ne O\).

At 1319 the cuspidal polynomial of \(T_3\) has simple factors of
degrees \(2,2,4,33,69\). Take the last factor. The action of \(2e\)
is integral with the following ranks modulo two.

| Lattice | Total rank | Rank on the \(X^2+X+1\) primary part |
|---|---:|---:|
| Hecke order | 33 | 2 |
| Integral cohomology | 70 | 8 |

The primary summand is ordinary. There \(r=4\) and
\(O/2O=\mathbb F_2[X]/(X^2+X+1)^2\) via \(T_3\).
Thus the rank test gives \(i=2\). The colength-two ideal
\(\mathfrak f\) is the maximal ideal. In fact for
\(W=W(\mathbb F_4)\) the two unramified factors give
\(O=W\times_{\mathbb F_4}W\) and \(S_e=W^2\).
The radical modulo two has basis \(T_2-1,T_3(T_2-1)\) over
\(\mathbb F_2\). Dualising the added Lie lattice gives the stated
coefficient conditions. Since \(2e\) is integral the two global
ranks are the splitting lengths. The difference \(70/2-33=2\)
excludes any other contribution by nonnegativity. The inertia argument
of [Theorem II.2.3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-ii/quotients.tex)
gives semistability and absolute simplicity.

**Reproduction.** The [checker](hecke-slice-profiles/replay/check_manin_1319.py)
uses PARI/GP 2.15.4 via Python 3. It reconstructs the regular lattice
from all Hecke operators through 220 using
[Stein, Theorem 9.23](https://wstein.org/books/modform/modform/newforms.html),
and computes cohomology on full relative symbols. The extra boundary
line has \(T_3=4\) and is disjoint at two from the target.
P4.g explains the finite precision, the two quadratic lifts and the
passage to connected lattices. The ranks are internal computations.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_manin_1319.py
~~~

**Where larger residue degree fails to suffice.** The optional
\(\texttt{--screen}\) flag checks three further prime levels. The
entries count multiplicities of the indicated binary factor in the
rational cuspidal factors of \(T_3\), in the order shown.

| Level | Binary factor | Orbit degrees | Multiplicities |
|---:|---|---|---|
| 5591 | \(X^3+X+1\) | 184, 282 | 1, 3 |
| 7103 | \(X^3+X^2+1\) | 2, 256, 334 | 0, 1, 3 |
| 8111 | \(X^5+X^4+X^2+X+1\) | 278, 398 | 1, 3 |

Each indicated primary part contributes zero. Indeed the orbit of
multiplicity one projects onto the full unramified integer ring
generated by \(T_3\), by the simple residual factor in that orbit.
The ideal supported there is principal, so the
[principal projection argument](#the-manin-index-at-431-and-its-quadratic-twists)
gives discrepancy zero. The complementary orbit has the same
discrepancy by symmetry. This calculation concerns only these primary
parts. The growing-rank model in P4.6 has different local fields from
the split pair at 1319. Global realisation for unbounded \(f\) or
unbounded total valuation remains open.

## A four-torsion test for the Manin index

**Theorem (Four-torsion criterion for the Manin index).**
Take a weight-two newform \(g\) with trivial character and \(4\nmid M\)
at level \(M\), the optimal quotient \(\pi:J=J_0(M)\to A=A_g\) and its
connected kernel \(B\). For any of these varieties let
\[
 D(Y)=2\{P\in Y[4](\overline{\mathbb Q}_2):
             \sigma P=\chi_4(\sigma)P\text{ for every }\sigma\in I_2\}.
\]
Here \(I_2\) is inertia and \(\chi_4\) is cyclotomic modulo four.
For the index of the pulled-back Néron differentials in the integral
Fourier lattice of the rational orbit,
\[
 v_2 I(g)=\dim_{\mathbb F_2}D(A)/\pi D(J)
         =\dim_{\mathbb F_2}(D(J)\cap B[2])/D(B).
\]
Thus a two-torsion point of the kernel having a cyclotomic half in
the Jacobian but none in the kernel detects even index. At squarefree
level every odd part vanishes. No ordinary or multiplicity condition
enters. The test needs the marked torsion map. There is no assertion
that a list of Atkin–Lehner eigenvalues determines the index.

[Theorem II.2.4](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-ii/quotients.tex)
and [its proof](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-ii/P4.tex)
use the following reduction. In any short exact sequence of abelian
varieties over \(\mathbb Q_2\) with semistable middle term, Raynaud
already tests smoothness by the multiplicative parts in
[Abbes–Ullmo, Appendix A, Corollary A.1](https://www.numdam.org/item/CM_1996__103_3_269_0.pdf#page=17).
To recover the multiplicative two-torsion from geometric points, use
Lemma A.1 in the same appendix. In the unramified quotient by the
connected group, an inertia element inverting \(\mu_4\) forces
\(2P\) to vanish. In the connected group \(2P\) is unramified, so
extends as a map from \(\mu_2\) after finite unramified base change
by full faithfulness on connected groups (p. 280). Conversely each
multiplicative point lifts with the cyclotomic action. Equations
(10) and (11) on p. 284 make the Lie cokernel the cokernel on
multiplicative Lie algebras and kill it by two. After unramified
splitting the same matrix acts on the multiplicative Tate lattices.
Its mod-two cokernel therefore gives the length. The multiplicative
heights add by isogeny, giving the kernel expression.
[Česnavičius, Corollary 3.12, Lemma 5.4 and Theorem 5.19](https://arxiv.org/pdf/1703.02951v3)
give the dual equality of lengths, the saturated Fourier comparison
including \(2\parallel M\), and the odd-prime conclusion.

**Smaller input.** Write \(Y=A^\vee\) and mark \(U=Y[2]\subset V=J^\vee[2]\).
The same length is the dimension of the image of the connecting
map for \(Y[4](-1)\) on \(U^{I_2}\) intersected with the kernel of
\(H^1(I_2,U)\to H^1(I_2,V)\). Indeed the connecting map has kernel
\(D(Y)\) and is functorial. Evaluate the cocycles on generators
of the joint finite inertia image as on [the proof in Volume II, §P4.a](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-ii/P4.tex).
This uses four-torsion only on \(Y\). The rank-one image at the
binary block of 431 follows from the earlier local-degree and
projector calculation. It has not been recomputed from its division field.

**Local check of the need for four-torsion.** The two shears in the
companion give isomorphic Galois sequences on two-torsion, with
Lie losses zero and one. This concerns local semistable sequences
over \(\mathbb Q_2\), without modular realisation. One can check
the result directly on the middle four-torsion using
[Tate's uniformisation, Theorem 1](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf).
For period 16 the basis of \(E[8]\) is \(\zeta_8,\sqrt2\).
Inertia acts through the four units modulo eight, with
\(\sqrt2=\zeta_8+\zeta_8^{-1}\) changing sign for 3 and 5.
Represent a point of the middle four-torsion by two such pairs
whose quadruple lies in the graph. The quotient to \(E\) doubles
the second pair. This Python 3 calculation enumerates all 256
classes for each shear. It tests the direct formula against the
dual calculation in the proof, using equality of the two Lie losses.

~~~python
from itertools import product

def twice(x):
    return tuple(2*t % 8 for t in x)

def act(x, u):
    a, b, c, d = x
    h = 4 if u in (3, 5) else 0
    return ((u*a+h*b) % 8, b, (u*c+h*d) % 8, d)

for upper in (True, False):
    def shear(a, b):
        return ((a+b) % 2, b) if upper else (a, (a+b) % 2)

    graph = [tuple(4*t for t in (*shear(a, b), a, b))
             for a, b in product(range(2), repeat=2)]

    def rep(x):
        return min(tuple((v+w) % 8 for v, w in zip(x, y)) for y in graph)

    points = {rep(x) for x in product(range(8), repeat=4)
              if twice(twice(x)) in graph}
    signed = {rep(twice(x)) for x in points
              if all(rep(act(x, u)) == rep(tuple(u*v for v in x))
                     for u in (1, 3, 5, 7))}
    image = {twice(x[2:]) for x in signed}
    assert (len(points), len(signed)) == (256, 4)
    assert image == ({(0, 0), (4, 0)} if upper else {(0, 0)})
~~~

## The Manin index and the connected lattice

Work at two on an ordinary full block \(T\) of odd level and trivial
character. Let \(V\) be the covariant Tate lattice, \(C\) its
multiplicative part and \(L^0=L[1/2]\). Use the modified Weil pairing
of the [projection argument](#the-manin-index-at-431-and-its-quadratic-twists).
For an idempotent \(X\) in \(T^0\) put \(O_X=XT\),
\(S_X=XV\cap XC^0\), \(i(X)=c_X(V)/2-c_X(T)\). The full orbit
projector \(e\) gives the Manin contribution by
[Česnavičius, Proposition 5.8](https://arxiv.org/pdf/1703.02951v3).
After principal projection to \(P\) we may also use \(X=P-e\).

**Theorem (The connected lattice formula).**
\(C=Tv\) is free of rank one, \(2S_X\subset XC\) and
\[
 i(X)=\ell_{\mathbb Z_2}(S_X/XC)
 =\dim_{\mathbb F_2}\ker(O_X/2O_X\longrightarrow XV/2XV,\ t\mapsto tv).
\]
The local differential quotient itself is killed by two.
For new support \(i(X)\le\dim_{\mathbb F_2}O_X/(2,T_2^2-1)\).

[P4.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-ii/P4.tex)
uses the ordinary filtration as in [Wiese, Theorem 2.1(a)](https://arxiv.org/pdf/math/0612318).
Over the completed maximal unramified extension the multiplicative
Tate lattice and Lie lattice have the same Hecke matrices. Descend
freeness from Proposition 2.2(i) of Česnavičius. Duality against \(C\)
gives \(c_X(V)=2\ell(S_X/(C\cap XC^0))\). Inertia with cyclotomic
character \(-1\) minus the identity sends \(V\) into \(C\) and acts
on it by \(-2\). Frobenius of cyclotomic character one minus the
ordinary unit likewise sends \(V\) into \(C\) and acts there by the
difference between the reciprocal unit and the unit. This gives
both annihilators. Optimality and unramified base change identify
the elementary divisors with those of the differential index group.

**Theorem (The dyadic multiplier ring).**
Assume absolute residual irreducibility and new support. In the
integral matrix representation over \(O_X\) choose a generator
\(w\) of the generic connected line, the image of the inertia
difference above. Set \(J=O_Xw_1+O_Xw_2\). Then \(2(J:J)\subset O_X\)
and \(i(X)\ge\ell((J:J)/O_X)\), with equality at residual multiplicity
\(M\le2\). Here and below lengths are over \(\mathbb Z_2\).

In [P4.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-ii/P4.tex)
the four matrix units identify \(V=L^2\). The rank of \(L/\mathfrak m L\)
and the socle dimension of \(L/2L\) are both \(M\), by duality.
The inclusion \(C\to V\) with dual quotient forces the socle
dimension of \(T/2T\) to be at least \(2M-1\). If the two coordinates
of \(v\) span only \(r\) dimensions on \(L/\mathfrak m L\), this
socle injects into \(r\) copies of the socle of \(L/2L\).
Thus \(r=M\) when \(M\le2\). With \(w=Xv\) we have
\(J\subseteq XL,\ S_X=(XL:J)\), and \(J=XL\) in the equality case.

**Corollary (Endomorphisms of the optimal quotient).**
For \(X=e\), the completed rational endomorphism order
\(\mathcal E\) of the optimal quotient satisfies \(2\mathcal E\subset O_e\)
and \(\ell(\mathcal E/O_e)\le i_T(g)\). At multiplicity at most two
\(\mathcal E=(J:J)\) and equality holds. The proof in
[P4.3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-ii/P4.tex)
identifies \(\mathcal E=(eL:eL)\). Good Frobenius polynomials force
commutation with the coefficient field. A scalar preserving the
Tate lattice gives an integral endomorphism after clearing denominators
and factoring through multiplication by the same power of two.
Compare [Česnavičius, Corollary 5.18](https://arxiv.org/pdf/1703.02951v3)
under the regularity or Gorenstein hypotheses. At 431 the completed
order on the affected block is intermediate of index two on each
side. In the semistable family at \(8623q\) it is \(W(\mathbb F_4)\).

**Proposition (The cost of joint projection).**
For binary residue field, let \(X=P-e\) be \(n\ge1\) rational
\(2\)-adic lines with the same absolutely irreducible reduction,
and \(d=\ell(\mathbb Z_2^n/O_X)\). Then \(i_T(g)\le n-1\).
It equals \(d\) precisely for joint surjectivity of the projected
Tate lattice onto the \(n\) separate projections, requiring \(n\le M\).
Independence modulo \(2PT\) of the minimally integral multiples of
the projectors gives
\[
 i_T(g)=d-\ell\left((\bigoplus_i e_iV)/XV\right).
\]
Indeed each projected connected vector is primitive by saturation.
Thus \(S_X/XC\) embeds in \((\mathbb Z_2^n/O_X)[2]\). Independent
multiples span the order intersection. On cohomology the loss
from combining the projections appears twice by self-duality.
At \(M=2\) independence forces pairwise surjectivity and at most
three lines by the binary plane of generators. Three lines give
\(d=2\) or \(3\) and cost two. See
[P4.4](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-ii/P4.tex).

**Corollary (Quadratic coefficient orders).**
Let \(R\) be a local order finite flat over \(\mathbb Z_2\).
Inside a quadratic order \(R\oplus R\theta\), take
\(O_X=R+I\theta\) for an ideal \(I\) of finite colength and
\(w=(1,a+b\theta)^t\) with \(a,b\in R\).
Then \(2b\in I\) and \(i(X)\ge\ell((I+bR)/I)\), with equality
when \(M\le2\). The two entries generate a ring as an \(O_X\)-module,
namely \(R+(I+bR)\theta\). For two rational lines and \(M=2\),
[P4.5](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-ii/P4.tex)
gives \(i_T(g)=d-\min(d,v_2(t_1-t_2))\) for the two connected slopes
in a common integral chart. This is at most one even for deep congruences.

**Lemma (Local data with growing multiplier quotient).**
For \(h=2^{s-2},\ s\ge3\), put \(u=\zeta_{2^s}+\zeta_{2^s}^{-1}\),
\(R=\mathbb Z_2[u]\) and \(\theta=(1+\sqrt5)/2\).
Then \(R\) is totally ramified of rank \(h\) and \(S=R[\theta]\)
is unramified quadratic over it. In [P4.6](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-ii/P4.tex)
the dyadic ordinary representation uses the projector onto
\((1,\theta)^t\) along the second coordinate. The two characters
differ by a multiple of two. This gives an integral model over
\(O=R+2S\) with finite flat reductions by closure and quotient.
Separate local coefficients \(-1,u,2\theta\) at \(2,3,5\) generate
\(O\) and satisfy the archimedean bounds. Here \(J=S\) and
\(\ell(S/O)=h\). These are local data only. No global representation,
newform or orbit with this prescribed growing contribution has been
constructed. Unboundedness of \(v_2 I(g)\) remains open here.

## A bound from the other forms with the same signs

**Theorem (The full sign quotient and the Manin index).**
Let \(N\) be odd and squarefree. Work in weight two with trivial
character. Let \(g\) be new at \(N\), with rational orbit \(E\) and
Atkin–Lehner sign character \(\sigma\). Write
\[
 S_2(\Gamma_0(N),\mathbb Q)^\sigma=E\oplus L.
\]
Use the **full** sign space. Thus \(L\) contains the matching old
directions as well as the other newform orbits. Take the complement
stable under all good Hecke operators. Put
\[
 m(U)=\operatorname{ord}_{X+1}
 \big(\det(X-T_2\mid U)\bmod 2\big).
\]
The optimal quotient for the full sign space is smooth on Néron
models at two. For the optimal simple quotient attached to \(g\),
\[
             v_2 I(g)\ \le\ \min\{m(E),m(L)\}.
\]
One may first decompose both spaces at two for any common finite
list of good Hecke operators including \(T_2\), and sum the minima
over matching residual systems. An unmatched system contributes zero.
There is no residual irreducibility or multiplicity assumption.

**Proof.** Write \(J=J_0(N)\). First consider a subgroup \(H\) of
the Atkin–Lehner group on \(X=X_0(N)\). The smooth proper model
at two has distinct cusps indexed by divisors of \(N\), permuted
simply transitively by the sign group. In particular its action
remains faithful. The quotient \(Y=X/H\) is smooth and reduction
commutes with this quotient, even at wild fixed points. Indeed, over
a complete strictly unramified base with ring \(R\), take a parameter
\(t\) at a geometric special point with stabiliser \(H_x\). The norm
\(s=\prod_{\gamma\in H_x}\gamma t\) reduces to a series of order
\(|H_x|\). Weierstrass division makes \(R[[t]]\) free of that
rank over \(R[[s]]\). The stabiliser acts faithfully also on the
completed special fibre. The fixed-field degree and integral
closedness give precisely \(R[[s]]\) as invariants and the same
argument after reduction gives the asserted base change. These are
the local rings of the quotient after completion, since completion
is flat and the factors over a point are permuted transitively.

The norm \(J\to J_Y\) is onto on Lie algebras. Its cotangent map
is pullback of differentials, injective on the special fibre by
separability. Consequently the optimal quotient for the invariant
space is also onto on Lie algebras, since the norm factors through it.
For trivial \(\sigma\) this suffices. Otherwise take \(H=\ker\sigma\)
and let \(w\) be the remaining involution on \(Y\). Put
\(B=(1+w)J_Y\) in characteristic zero. In the dual of
\[
                0\longrightarrow B\longrightarrow J_Y
                    \longrightarrow J_Y/B\longrightarrow 0
\]
the map to \(B^\vee\) is the optimal plus quotient under the
principal polarisation. Indeed \(w\) is self-adjoint and the dual
surjection has connected kernel. It is onto on Lie algebras by
the norm argument for \(Y\to Y/w\).
[Česnavičius, Corollary 3.12](https://arxiv.org/pdf/1703.02951v3#page=14)
therefore gives the same conclusion for \(J_Y\to J_Y/B\).
The composite from \(J\) has exactly the desired rational sign
space and factors through its optimal quotient \(P\). This proves
smoothness for \(J\to P\). The use of the dual sequence avoids
dividing a sign projector by two on an integral lattice.

Write \(0\to K\to P\to A_g\to0\) for the resulting optimal
sequence. The kernel is connected because the original map from
\(J\) has connected kernel. Good Hecke operators act on this sequence
since they commute with the involutions and preserve the rational
orbit decomposition. The Lie loss for \(P\to A_g\) is the entire
loss for \(J\to A_g\). By the
[four-torsion criterion](#a-four-torsion-test-for-the-manin-index)
applied to this sequence, its length equals the dimension of
\[
             U=(D(P)\cap K[2])/D(K).
\]
Here \(D\) is multiplicative two-torsion. The inclusion into the
étale quotient of \(K[2]\) is injective on \(U\). Indeed a point
of the intersection lying in the connected part of \(K[2]\) is
inertia-fixed. Over a finite unramified extension it defines a
generic map from \(\mu_2\) into that connected group. By full
faithfulness on connected groups
[Raynaud in Abbes–Ullmo, Appendix A](https://www.numdam.org/item/CM_1996__103_3_269_0.pdf#page=12)
it belongs to \(D(K)\).

On étale two-torsion \(T_2\) acts by arithmetic Frobenius \(F\).
On \(D(P)\) it acts by \(F^{-1}\), by Cartier duality applied to
the étale quotient of the dual, since \(\mu_2\) has trivial Galois
action on geometric points. These are the two reductions of the
[Eichler–Shimura relation, Darmon–Diamond–Taylor, Theorem 1.29](https://wstein.org/edu/Fall2003/252/references/darmon-diamond-taylor/Darmon-Diamond-Taylor-Fermats_Last_Theorem.pdf#page=37).
The relation descends to these factors on the special fibre by
isogeny and torsion-freeness of homomorphisms. On the étale part
Verschiebung is twice inverse Frobenius. Thus \((T_2-1)^2 U=0\).

Finally the étale and multiplicative Tate lattices of \(K\)
each have characteristic polynomial for \(T_2\) dividing that
on \(L\), and the corresponding assertion holds for \(A_g,E\).
Indeed the full rational Tate polynomial is the square of the
form polynomial by comparison and Hodge decomposition. The two
parts have the same polynomial by the polarisation up to isogeny
with \(T_2\) self-adjoint, and the remaining part has a polynomial
of its own. This argument works on each simultaneous primary part
using the good self-adjoint operators. Hence the injection bounds
the length by \(m(L)\). The multiplicative Tate ranks in the
sequence add on every primary part by rational splitting. The
kernel and cokernel after reduction on these parts therefore have
equal dimensions, giving the other bound \(m(E)\) and the stated
sum of minima. The two mod-two spaces need not be identified as
modules.

**Consequences for a construction.** A residual field of degree
\(f\) can supply \(f\) binary dimensions at once only if there is
room on both sides in that same system. Losses in different systems
add for one fixed orbit. They cannot be combined across optimal
quotients. For a principal new projection \(P'\) containing the local
part \(e\) of the orbit, the
[projection formula](#the-manin-index-at-431-and-its-quadratic-twists)
also gives \(i(e)=i(P'-e)\) by symmetry on \(P'T,P'V\). On an
ordinary block the connected lattice formula bounds this by the
rank of \((P'-e)T\). Thus a signed raise giving only the chosen
orbit in such a projection contributes zero, however large the
old component is. The principal-ideal hypothesis must be checked
for this refinement.

At prime level unbounded valuation would require unbounded total
degree in the *other* orbits of the same sign as well as in the
chosen orbit. In particular, if eventually at most one orbit per
sign has degree at least seven, as asked in
[Cowan–Martin, Question 4.4](https://kimballmartin.github.io/papers/mfbyrat.pdf#page=15),
unbounded valuation at prime level would force unbounded numbers of
small orbits in one sign. This is a conditional implication. At
composite level old contributions must be retained unless separately
removed. The growing multiplier models above supply no such global
companions.

**Proposition (Prime levels through 4751 and odd squarefree levels through 1000).**
Among optimal simple
weight-two newform quotients of trivial character and prime level at
most 4751 the maximum Manin index is four. At odd squarefree
levels at most 1000 the index is also at most four. The optimal
simple quotients of degrees 17, 19 and 39 at levels 799, 943 and
1727 respectively have index exactly two.

**Proof.** Levels below 11 have genus zero. For the other 636 primes
compute the two rational sign polynomials of \(T_2\) by modular
symbols of positive complex-conjugation sign. Remove the relative
boundary line, with \(W_p=-1,T_2=3\). A necessary condition for
valuation at least three is a splitting of a sign polynomial over
\(\mathbb Q\) into two factors each with \(X+1\) multiplicity at
least three after reduction. Allow every copy of a repeated
irreducible factor to go to either side. No assumption that \(T_2\)
separates the orbits enters this step.

The table gives all surviving **prime-level** signs. The last column
lists the orbit degrees at least three at that level, including the
other sign as a check. On these orbits the exact splitting lengths
give index one except for the degree-91 orbit at 2089, with index
two.

| Prime | Sign | Degrees tested |
|---:|:---:|:---|
| 433 | − | 3, 15, 16 |
| 563 | + | 3, 3, 9, 31 |
| 1321 | − | 3, 49, 56 |
| 1433 | − | 51, 65 |
| 2089 | − | 6, 67, 91 |
| 2341 | + and − | 3, 86, 100 |
| 2393 | − | 3, 85, 110 |
| 2593 | − | 4, 102, 109 |
| 2843 | − | 3, 104, 129 |

For the 236 odd composite squarefree levels through 1000, take
simultaneous sign kernels and remove the boundary in each by
intersection with the Eisenstein subspace. All cusps are rational,
so the removed factor is a power of \(X-3\). Keep every oldform
in the polynomial test. Of these levels 68 survive. In the exact
calculation on their 303 new orbits of degree at least three, the
only positive valuation is one on the degree-19 orbit at 943.
The two additional checks at 799 and 1727 target individual
orbits. In particular 799 did not pass the sieve for *three*
dimensions and can still supply one.

Here is how the [checker](hecke-slice-profiles/replay/check_manin_sign_bound.py)
certifies those assertions. Use a combination \(U\) of prime
operators with simple cuspidal polynomial, disjoint from the
boundary spectrum. At composite levels include the bad operators
to separate old translates. Restrict \(U\) also to the new subspace
and retain precisely the rational factors there. Its simple
spectrum and multiplicity one identify those factors with rational
newform orbits. Check the new dimension independently against the
dimension formula. For each tested factor compute its rational
polynomial projector \(e\) on the full cuspidal space.

* On the positive relative space take \(w=(T_2-3)(1,2,\ldots)^t\).
  The full set of \(T_nw\) through \(\lfloor\prod_{p\mid N}(p+1)/6\rfloor\) has
  rank the genus. At a bad prime use powers of the bad operator
  in the recurrence. The map from the order is therefore injective over
  \(\mathbb Q\). By [Stein, Theorem 9.23](https://wstein.org/books/modform/modform/newforms.html)
  the column lattice is the regular order after a common scaling.
  Take its Hermite basis without enlarging this lattice.
* For cohomology use **both** complex-conjugation signs together
  from the start. The full relative symbol basis has integral path
  evaluations of full column rank modulo two. Hence it is saturated
  at two, since integral symbols evaluate integrally and those
  generating paths test integrality. On the dual take the saturated
  annihilator of the boundary, checked again for full rank modulo
  two. This gives absolute homology by the exact sequence of the
  curve relative to its cusps. Duality preserves splitting lengths.
* For either lattice \(L_0\), take \(t\ge0\) clearing the dyadic
  denominators of the projector polynomial. The image of \(2^te\)
  on \(L_0/2^t L_0\) has binary logarithmic size \(c_e(L_0)\),
  since division by \(2^t\) identifies it with
  \(eL_0/(L_0\cap eL_0^0)\). This calculation uses Hermite form
  after adjoining the columns of \(2^t I\). By the
  [optimal quotient comparison](#the-manin-index-at-431-and-its-quadratic-twists)
  the exact global valuation is \(c_e(H)/2-c_e(T)\).
  The orbit idempotent is used only rationally. The saturated
  intersections implement the connected-kernel quotient.

For degrees 24 at 431, 69 at 1319 and 91 at 2089 the pairs
\((c_e(T),c_e(H))\) are respectively \((10,22),(33,70),(79,160)\).
At 799, 943 and 1727 the pairs for the three stated degrees are
\((30,62),(34,70),(65,132)\). These are separate optimal
quotients. No sum of the three losses is obtained on one orbit.
Thus [1319](#manin-index-four-at-prime-level) attains the upper
bound. The other primes eliminated by the sieve need no individual
index calculation. The composite-level bound stops at 1000 and excludes even levels
from its scope.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_manin_sign_bound.py --jobs 4
~~~

Python 3 and PARI/GP 2.15.4 suffice. The second stage alone is
available with the flag --exact-only. The checker prints the two
lengths for each orbit it tests. Its checksum on the 303 triples of
degree and lengths also includes their levels.

**Open question.**
Is there a squarefree level with a single
optimal simple newform quotient of index divisible by eight?
Can its valuation at two be arbitrarily large? For an odd level
the first test is to find three matching binary dimensions on
both sides of one rational orbit within its full sign space.
At even level the good-reduction argument at two needs replacing.

## Two failures of the prime length equality

Run `python3 hecke-slice-profiles/replay/check_prime_boundaries.py` from
this directory. The script certifies the two cubic fields with PARI/GP.
The proof of [Proposition I.3.5.6](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/limits.tex)
uses two different arguments.

* At 3407 the cubic \(x^3-x^2+10x+16\) has class group \(C_4\)
  and 2 splits completely. The homology cut on \(3,5,7,11,13,2\)
  has dimension 32. The shifts and Fricke generate 16 dimensions
  with radical powers of dimensions \(15,11,7,4,2,0\), exhausting
  the characteristic-zero bound. Three independent cotangents
  survive from the odd trace algebra because \(T_2\) adds at most one.
  The Selmer row bound is three, hence the computed odd algebra
  including the tame sign is the full trace algebra. Its dimension
  is 11 and \(uC\) has dimension 5. Thus \(2\dim C/uC=12\),
  whereas \(\dim A=16\).
* At 23 the cubic \(x^3-x-1\) has class number one and 2 is inert
  in this cubic. The two class forms span the full space. The
  dyadic polynomial is \(X^2+X+1\), so over \(\mathbb F_4\) each
  refined block has length one and \(\dim C/uC=1\). The shallow
  dimension is two. The characteristic-zero Hecke polynomial at 2
  is \(X^2+X-1\) by a separate PARI check. Thus this ordinary
  imaginary dihedral ideal attains the bound two in Theorem 1.1(3)(a)
  of Taylor's arXiv:2001.01814v1. Theorem 4.2 in that version and
  Theorem 2.4.2 of the thesis state four for the imaginary case.
  Both define the space by nilpotent action of a maximal ideal
  of the anemic algebra on weight two at \(\Gamma_0(N)\).
  Neither excludes 23. The dimension is two even before localisation.

The dimension test alone does not decide the integral comparison.
At 3407 the [two-direction argument](HECKE_DEFORMATION_COMPARISON.md#two-nonscalar-directions-at-3407)
now proves it using the same homology cut, a cubic obstruction and
the full class group modulo two. No such deduction at 23 is made here.

## Other boundaries

* The obstruction to the trace-ideal condition for even class number is
  already explicit in §5.1. A nonzero unramified class direction \(v\)
  has image \(v+tv\) after multiplication by \(T_2\), outside the trace
  image. The certified example 36191 has class group \(C_2^2\).
  This argument does not assert that every other conclusion fails.
* If the prime-discriminant, dyadically split family has infinitely
  many fields of 2-rank at least \(h\) for each \(h\), then the
  inequality \(e(A)\ge1+h\) gives unbounded embedding dimension there.
  Positive lower density for each such rank tail inside that infinite
  family would suffice. [Bhargava and Varma, Theorem 2](https://arxiv.org/pdf/1402.5738#page=2)
  require an acceptable family, admitting all maximal local rings with
  discriminant prime to the square of the local prime at sufficiently
  large primes. Requiring a single prime discriminant is a global sieve
  condition. The cited average does not give the needed tail statement.

## A check outside the splitting hypothesis

For \(N=59\), \(D=-59\equiv5\bmod8\), the quadratic field has class
number three and 2 is inert. Take either nontrivial class character,
which gives the same residual system up to inversion. Its trace at 3
is one modulo 2. Indeed 3 splits and the principal form
\(a^2+ab+15b^2\) does not represent 3. The two forms \(g\Theta_0,g^2\)
of §2.5 still reduce to independent forms with odd coefficients
given respectively by the class form and zero. Odd Hecke actions
are scalar on their span. The inert Euler factor gives
\(a_{2m}=a_{m/2}\) modulo 2, using zero at nonintegral indices.
Thus \(T_2\) interchanges them and the length is at least two.

The following PARI/GP check is entirely in characteristic zero until
the characteristic polynomial is reduced. It needs no choice of an
integral symbol basis.

~~~gp
K=bnfinit(x^2+x+15,1);
if(K.disc!=-59||K.no!=3||!bnfcertify(K)||#idealprimedec(K,2)!=1,error("field"));
M=msinit(59,2,1);
if(msdim(M)!=6||msatkinlehner(M,59)!=-matid(6),error("Fricke"));
if(charpoly(mshecke(M,3))!=x^6-2*x^5-16*x^4+21*x^3+57*x^2-53*x+4,error("trace"));
print("PASS 59 field, Fricke and T3")
~~~

The polynomial modulo 2 is \(x(x+1)^2(x^3+x+1)\).
The boundary contributes no eigenvalue one. Multiplicity one on
prime-level cuspidal plus symbols therefore bounds the length by two.
Fricke is minus the identity, so \(u=0\) and \(A\) is the dual numbers
by the two-form action. Thus \(\dim A=2|P|+2\dim uA=2\) here.
This rules out a converse based solely on the equality. The proof
via ordinary fixed points still requires splitting. One example
does not determine the general inert formula.
