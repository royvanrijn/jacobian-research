# The last mixed direction in the conductor-27 family

Let \(n>0\) be squarefree, \(n\equiv7\bmod12\), \(t=-n\), and set
\[
 A:y^2=x^3+16t^3,\quad A':y^2=x^3-432t^3,\quad
 K=\mathbf Q(\sqrt t),\quad L=\mathbf Q(\sqrt{3n}),\quad
 r=\dim_{\mathbf F_3}\mathrm{Cl}(K)[3].
\]
Write \(H=h(K)\), \(h=v_3(H)\),
\(A_k=K_{2k-2}(\mathcal O_L)[3^\infty]\) and
\(b_k=v_3(L(1-k,\chi_{3n}))\) for positive even \(k\).
Use the [signed theta coefficient and Cohen series](HECKE_THETA_TATE.md)
\[
 \mathfrak c_n=c(-n),\qquad S_n=n^7L(-13,\chi_{3n}),\qquad
 R_n=(\mathfrak c_n-S_n)/27\bmod3 .
\]

The relevant rank is the **nullity of the mixed pairing**. If it is one,
only a plane survives to nine, even when three-Selmer has dimension \(2r\).
There are two ways to determine what happens to the plane.

* Descent gives a signed entry at 27. Its two summands come from the
  cyclotomic class group and a pairing on \(A'\). This route uses no BSD
  formula or Selmer converse.
* The CM rank-zero theorem gives the entire group when \(\mathfrak c_n\ne0\).
  The zero case uses the separately accepted corank-zero converse.

At \(r=2\) the modular digit \(R_n\) and a normalized isogeny contribution
give the same **cancellation test**, and agree as signed elements in the
three examples below. For \(r\ge3\) the fixed digit \(R_n\) always vanishes
under the nullity hypothesis. The example \(3321607\) has nonzero
isogeny contribution. The meaningful comparison moves to the digit
at \(3^{r+1}\).

## A plane inside a larger Selmer group

Use [the full mixed formula (3)](HECKE_THREE_PRIMARY_TWISTS.md#the-mixed-block-on-the-whole-progression)
and [the Gu–Li sign convention](HECKE_GU_LI_TWISTS.md#pairing-conventions-and-the-basis).
Write \(w^2=t,\ d^2=-3,\ s=dw,\ \zeta=(d-1)/2\).
In the order \(T=(0,-4tw),Q=(-4t,4ts)\) of the two lines \(I,J\),
\[
 \mathrm{Sel}_3(A)=X\oplus Y,\quad
 X=\operatorname{Hom}(\mathrm{Cl}(K),\mathbf F_3),\quad
 Y=V_K\simeq\mathrm{Cl}(K)[3].
\]
Here \(V_K\) consists of elements
\(\beta\) with \((\beta)=\mathfrak b^3\), modulo cubes. The last map
sends \(\beta\) to \([\mathfrak b]\), since the units are cubes.
Write \(D_m\) for the image of \(m\)-Selmer in three-Selmer for a power
\(m\ge3\) of three. Pairing matrices are over \(\mathbf F_3\) in units
of \(-1/3\), with arithmetic Frobenius. In the corresponding bases on
\(A,A'\) they are
\[
 \begin{pmatrix}0&M\\-M^t&N\end{pmatrix},\qquad
 \begin{pmatrix}H'&M\\-M^t&0\end{pmatrix}.                       \tag{1}
\]
All vectors below are rows. Assume
\[
 \dim\ker M=1 .
\]
Equivalently, **either** \(A_2\) **or** \(A_{14}\) has just one
cyclic factor of order at least nine. Indeed both have three-rank \(r\)
and the same residual right kernel \(3A_k[9]\) by
[scalar reduction (2)–(3)](HECKE_TATE_FOURTEEN_TWISTS.md#scalar-characters-and-their-selmer-groups)
and the equality of the characters modulo nine. Thus each is
\(C_3^{r-1}\oplus C_{3^{b_k-r+1}}\), where \(C_j=\mathbf Z/j\mathbf Z\).
In particular \(b_{14}\ge r+1\).

Pick nonzero \(a,c\) with \(aM=0,\ Mc^t=0\). Solve
\[
 bM=-cN,\qquad \operatorname{adj}M=\lambda c^t a.
\]
The right side of the first equation kills \(c^t\) by alternation,
so a solution exists and is unique modulo \(a\). The adjugate has
rank one, giving a unique nonzero \(\lambda\), also for a one-by-one
zero matrix.

**Theorem (Descent at mixed nullity one).**
On \(A\), \(D_9\) has basis \(v=(a,0),\,z=(b,c)\). For any nine-lift
\(\widetilde v\) the next pairing entry is
\[
 q(v,z)=\langle\widetilde v,z\rangle_A
       =\sigma(a,c)+\underbrace{aH'b^t}_{\kappa},                \tag{2}
\]
where \(\sigma\) is the strict scalar pairing at 27 and
\[
 \sigma=0\quad\Longleftrightarrow\quad b_{14}\ge r+2.
\]
If \(q=0\) then \(D_{27}=D_9\). Otherwise \(D_{27}=0\), equivalently
\[
 \operatorname{rank} A(\mathbf Q)=0,\qquad
 \Sha(A)[3^\infty]=C_3^{2r-2}\oplus C_9^2.                       \tag{3}
\]
In particular a zero correction gives the exact test \(b_{14}=r+1\)
for (3). A nonzero correction forces (3) if \(b_{14}\ge r+2\).
The remaining case needs the sign, calculated below.

*Proof.* The map \(\phi:A\to A'\) has kernel \(I\) and the two
generators on \(A'\) are \(\phi T_9,\phi Q\), using the compatible
thirds in [the scalar comparison (4)–(5)](HECKE_TATE_FOURTEEN_TWISTS.md#why-the-scalar-tests-the-whole-plane).
The dual sends the first to \(T\). The first line is strict (zero at
three), the second full at three, and both are unramified away from
three. Indeed at three the image from the \(J\) line fills the second
local group and exhausts the one-dimensional Kummer condition on
\(A'\), as neither sign has invariants. Away from three use good
reduction or the ramified sign calculation. Adjointness gives (1).
These steps of [the isogeny argument](HECKE_GU_LI_TWISTS.md#the-two-quotients-and-their-local-conditions)
apply to Selmer classes by passing to their images in \(\Sha\).
They require no rank-zero assumption.

The radical of the first matrix is exactly the displayed span, by
solving its two block equations. The radical of the second likewise
has dimension two by exchanging the two summands. By
[Morgan–Smith, Theorem 1.3 and Example 1.4](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=5)
the radicals are precisely the images at nine. On the first radical
the next pairing is well defined since changing a lift adds a
three-Selmer class. It is alternating by
\(q(v,z)=3\langle\widetilde v,\widetilde z\rangle_A\) on the images
in \(\Sha[9]\). Its right kernel is \(D_{27}\) by the same theorem
for \(A[3]\to A[27]\to A[9]\), since the lifts range over all
nine-Selmer classes. Compare [Fisher, Theorems 2.1, 3.1](https://arxiv.org/pdf/1509.03234#page=6)
for the isogeny filtration and adjointness.

Take \(\widetilde v\) from a strict lift on
\(P_9=\mathbf Z/9(\chi_{3n}\nu^{-13})\), where \(\nu\) is cyclotomic.
Such a lift exists by the left kernel at nine. Its image under \(\phi\)
is \(a\) on the first residual line of \(A'\). Adjointness against
\((b,0)\) therefore gives \(\kappa\), independent of adding a multiple
of \(a\) to \(b\). Against \((0,c)\) use the strict pullback and
pushout of (4) in the scalar comparison. This gives the pairing for
\(I\to P_{27}\to P_9\) with \(P_{27}\) of the same character.
The inverse image of the strict line at 27 has generators \(T_{27},Q\).
Killing \(Q\) respects the test \(c\), which annihilates that line,
and gives the strict quotient. At three the image of the kernel's
\(J\) condition maps to zero. This proves (2).

The strict nine-Selmer group on the line is generated by the chosen
lift and the embedded \(X\), since reduction has image \(\langle a\rangle\)
and kernel \(X\). On that embedded \(X\) the pairing against \(c\)
is \(Mc^t=0\) by pulling back to the nine sequence. Thus \(\sigma=0\)
exactly when \(c\) lies in the full right kernel \(9A_{14}[27]\).
The elementary divisors above give the asserted threshold.

Finally there is no rational three-torsion. Kummer identifies
\(D_m\) with \((m/3)\mathrm{Sel}_{3^\infty}[m]\).
The primary Selmer group splits abstractly as its divisible part
and the finite reduced part of \(\Sha\), whose factors occur in equal
pairs by the perfect alternating pairing
([Milne, I §6](sources/milne-arithmetic-duality-2006.pdf),
[details](HECKE_GU_LI_TWISTS.md#the-two-ranks-and-the-role-of-finiteness)).
Thus the two surviving directions are either a pair of finite equal
factors of order at least nine or two divisible directions. All other
factors have order three. This proves the alternatives and both
directions of (3). \(\square\)

## The signed scalar by cyclotomic specialization

Choose generators \(g_i\) giving a direct sum decomposition of
\(\mathrm{Cl}(K)[3^\infty]\) with orders \(3^{e_i}\).
For the ordered bases \(x_i,y_j\) of \(X,Y\), define
\[
 P_{ij}=x_i(g_j),\qquad
 [\mathfrak b_j]=\sum_i B_{ij}3^{e_i-1}g_i,\qquad
 u=\frac{\det P\det B}{2^{r+1}(H/3^h)}\in\mathbf F_3^\times.
\]
Both matrices are invertible, including when some \(e_i>1\).
The ordinary ideal block \(C=P\,\mathrm{diag}(3^{e_i-1})B\)
can be singular.

**Theorem (Signed scalar).**
With these conventions,
\[
 \boxed{\quad \lambda\sigma=u\,S_n/3^{r+1}\pmod3,\qquad
   \lambda q/u=S_n/3^{r+1}+\rho_n,\quad
   \rho_n=(\lambda/u)\,aH'b^t .\quad}                           \tag{4}
\]
The two normalized entries are independent of all the indicated basis
choices. For \(r=2\), \(\lambda\kappa=-N_{12}H'_{12}\).

*Proof.* We give the orientation argument, since the order of the
scalar group alone loses a unit. Put \(\Gamma=\operatorname{Gal}(K_\infty/K)\)
for the cyclotomic \(\mathbf Z_3\)-extension, with generator \(\gamma\)
having \(\langle\nu\rangle=\nu/\omega=4\), \(\omega=\chi_{-3}\).
Write \(\Lambda=\mathbf Z_3[[T]]\), \(T=\gamma-1\).
Let \(\mathcal U\) be the inverse limit under norm of the minus
three-class groups in this tower. The minus sign refers to the
nontrivial automorphism of \(K\) fixing the real cyclotomic tower.

We use [Mazur–Wiles, *Class fields of abelian extensions of Q*,
Chapter 1, §2 Proposition 1, §6 and §9 Theorem](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0076/LOG_0020.pdf#page=37)
(pp. 191–194, 205–207, 214). Their \(H_{\infty,\widehat\chi}\)
uses the conjugation action on the unramified Galois group. Take
the nontrivial even primitive character \(\chi=\chi_{3n}\), conductor
\(3n\) with \(9\nmid3n\), at the odd prime 3.
Then \(\widehat\chi=\omega\chi^{-1}=\chi_t\) is odd and cuts out
\(K\), disjoint from the real tower. The module \(\mathcal U\) is
finite free over \(\mathbf Z_3\) (finite type and no finite submodule).
Its characteristic ideal is generated by \(f(T)\) with
\[
 f(4^s-1)=L_3(s,\chi),\qquad
 f(0)=2H,\qquad f(\tau)=L(-13,\chi),\quad\tau=4^{-13}-1.         \tag{5}
\]
Indeed at weight one the primitive character is \(\chi_t\), the
Euler factor is \(1-\chi_t(3)=2\), and \(L(0,\chi_t)=H\).
At weight fourteen the character is \(\chi\), ramified at three.
We use the variable for \(\gamma\) on class groups, without inverting
it. This is the direction required by the cocycle identity for
the strict line \(\chi_t\langle\nu\rangle^{-13}\).

Here are details on control and on computing the pairing from this
presentation. Allow ramification at a finite set \(\mathcal P\) of
rational primes split in \(K(\mu_{27})\), away from \(3n\), and require
complete splitting at three in the tower. Denote the corresponding
minus module by \(\mathcal U_{\mathcal P}\). More explicitly take the
abelianization of the kernel of the map to \(\Gamma\) from the maximal
pro-three Galois group over \(K\) unramified outside \(3,\mathcal P\),
kill all decomposition groups over three in this kernel, and take minus
parts. The quotient killing also the auxiliary inertia is \(\mathcal U\).

To see this last assertion take coinvariants by
\(\Gamma^{3^j}\). After killing the indicated decomposition groups
in the kernel, a decomposition group at three maps isomorphically to
\(\Gamma^{3^j}\) over layer \(j\), since the single prime above three
is totally ramified from \(K\) on. This splits the extension by that
procyclic group. Abelianizing and killing the section gives exactly
the coinvariants, equivalently the abelian three-class group of that
layer with three split and with the chosen ramification allowed.
Indeed any such finite abelian extension is captured by the pro-three
group, by taking the compositum of its conjugates over \(K\).
The class of the unique prime over three is plus, so disappears
on taking minus parts. Passing to the limit recovers the compact
module, since the action on any finite invariant quotient factors
through a finite layer. The transitions are restriction, hence norm.
In particular at \(T=0\) the two modules give the minus three-parts
of the ray class group and the ordinary class group of \(K\),
respectively. The ray modulus is the product of the auxiliary primes
by tameness. See [Milne, Class Field Theory, V §3](sources/milne-cft403.pdf).

Lift the \(g_i\) to generators of \(\mathcal U\) over \(\Lambda\) by
Nakayama. There is a square relation matrix \(A(T)\) in these generators,
with columns the relations and
\[
 A(0)=\operatorname{diag}(3^{e_i}),\qquad \det A(T)=f(T)\epsilon(T),
 \qquad \epsilon(0)=3^h/(2H) .                                  \tag{6}
\]
Indeed \(T\) acts injectively since its cokernel is finite and
\(\mathcal U\) is finite free over \(\mathbf Z_3\). Thus the relation
module modulo \(T\) identifies with the relation lattice at zero.
Lift its diagonal basis and apply Nakayama again. The determinant at
zero ensures independence. Localizing the square presentation at
each height-one prime gives its characteristic ideal by elementary
divisors, so \(\epsilon\) is a unit.

Choose ideals \(\mathfrak g_i\) in the given classes and elements
\((\beta_i^0)=\mathfrak g_i^{3^{e_i}}\). They represent a basis
\(y_i^0\) of \(Y\), with \(y_j=\sum_i B_{ij}y_i^0\).
Choose \(r\) auxiliary primes, avoiding these ideals, and a place above
each, such that the matrix \(F_{pi}=y_i^0(\mathrm{Fr}_p)\) is invertible.
Indeed the \(\beta_i^0\) stay independent modulo cubes over
\(K(\mu_{27})\). They remain independent over \(K(\mu_3)\) by degree,
and the only possible further cubic Kummer kernel is the line of
\(\zeta\). The involution fixing \(\mu_3\) and reversing \(w\) acts
oppositely on this line and on the virtual units. Kummer theory and
[Chebotarev, Theorem 3.1](sources/lenstra-chebotarev-density-notes.pdf#page=3)
therefore give the desired Frobenius values in the extension obtained
by adjoining their cube roots. It is normal over \(\mathbf Q\) by the
cube norms. Choosing a place selects a representative in each conjugacy class.

Lift the generators of \(\mathcal U\) to \(\mathcal U_{\mathcal P}\)
so that at zero they are the minus ray projections of the same ideals.
One can adjust the lifts by inertia since the kernel is generated by
the auxiliary inertia over \(\Lambda\), also after passing to
coinvariants by right exactness. One generator \(t_p\) per rational
prime suffices, using conjugation and minus projection. Normalize it by
sending a cube root of the uniformizer to \(\zeta\) times itself.
In the relaxed module write the lifted relations as columns in the
\(t_p\), with coefficient matrix \(D(T)\). Then
\[
                         D(0)\equiv 2F\pmod3.                  \tag{7}
\]
In fact the \(i\)-th relation at zero is the Artin class of the
principal ideal \((\beta_i^0)\). At a chosen prime its coefficient
is the cubic residue exponent of \(\beta_i^0\). For the sign, the
arithmetic Artin symbol of a unit on a uniformizer root is the
inverse residue symbol, by interchanging slots in the local
Kummer pairing. Principal reciprocity inverts it once more.
At the conjugate prime transport the tame generator with \(\zeta\)
fixed. The residue exponent changes sign by the cube norm and
the inertia generator changes sign under minus projection. Hence
the factor two. These coefficients modulo three are unambiguous
since the ray kernel is the product of residue groups modulo the
global units \(\{\pm1\}\), followed by three-primary minus projection.

Allow full conditions at the auxiliary primes on the strict lines
\(P_m\) for \(m=3,9,27\). Every \(x_i\) lifts to a relaxed class at
27. In the two strict sequences with these relaxations the dual
kernel test space is the subspace of \(Y\) vanishing there, hence zero
by invertibility of \(F\). Apply Morgan–Smith twice. Local exactness
at these primes follows since the lines are constant there and
\(p\equiv1\bmod27\), so both unramified and tame coordinates lift.
The relaxed group at three-torsion still equals \(X\) by global
reciprocity against \(Y\), which forces all auxiliary inertia values
to vanish.

Restrict each relaxed lift to the kernel over \(K_\infty\). It is
additive there, factors through \(\mathcal U_{\mathcal P}\) by
strictness, and evaluates \(T\) at \(\tau\) by equivariance.
Indeed over \(K\) the cocycle and its character factor jointly
through a three-group, and conjugation by the involution fixing the
tower of real cyclotomic fields acts by the sign on restriction.
Let \(Z,V\) be the matrices of lift values on the lifted generators
and auxiliary inertia, respectively. Thus modulo 27
\[
 Z\equiv P\bmod3,\qquad V\equiv0\bmod3,\qquad
 ZA(\tau)=VD(\tau).
\]
Choose any integral lifts of \(F,B\). Put \(W=VFB\bmod27\).
In the convention of (1),
\[
 W/3\bmod3=M,\qquad aWc^t/9\bmod3=\sigma(a,c).                  \tag{8}
\]
For the first equality reduce the classes to nine. The only
discrepancies from the local conditions are the inertia values divided
by three, tested against \(FB\), exactly as in
[the local evaluation of (9)](HECKE_GU_LI_TWISTS.md#interpolation-with-prescribed-lifts).
At a split rational prime the residue degree is one. For the second,
\(aV=0\bmod9\) by the first equality, so that this combination is
strict modulo nine. Its next discrepancy is \(aV/9\). Changing the
lift of \(a\) adds a row of \(M\) after division and testing, killed
by \(c^t\). This verifies both signs with the same test convention.

Now take determinants. By (5)–(7) the determinant of \(W\), divided
by \(3^{r+1}\) and reduced modulo three, is \(u S_n/3^{r+1}\)
since \(n^7\equiv1\bmod3\). This division is legitimate even with
matrices known only modulo 27. All entries of \(A(\tau),V,W\)
are divisible by three, so changing one by 27 changes a determinant
by a multiple of \(3^{r+2}\). On the other hand, lift \(M\) to an
integral matrix \(M_0\) of rank \(r-1\) factoring through \(r-1\)
columns, and write \(W/3=M_0+3J_0\bmod9\). Then
\[
 \det(W/3)/3\equiv\operatorname{tr}(\operatorname{adj}(M)J_0)
 =\lambda aJ_0c^t=\lambda\sigma.
\]
Indeed \(aM_0c^t=0\bmod9\) since both factors in the rank
factorization are killed on the appropriate side modulo three.
This proves (4).

Rescaling \(a,c\) multiplies the entries by the product of the
scales and divides \(\lambda\) by that product. Changing the \(X,Y\)
bases multiplies the adjugate coefficient for fixed geometric
vectors and \(u\) by the same two determinants. Changing cyclic
generators of the class group also preserves \(u\). In order of
increasing \(e_i\), the matrices on the quotient modulo three and
the subgroup killed by three are block triangular in opposite
directions with the same diagonal blocks, so their determinants
cancel. Finally in dimension two put \(J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\).
From \(\operatorname{adj}M=-JM^tJ=\lambda c^t a\) and
\(bM=-cN\) one gets \(\lambda aJb^t=-N_{12}\), proving the last
assertion. \(\square\)

## The full theta test and the limit of the comparison

**Theorem (Elementary divisors from the coefficient).**
Keep the mixed nullity one hypothesis. If \(\mathfrak c_n\ne0\) put \(j=v_3(\mathfrak c_n)\).
Then \(j\ge r+1\), both curves have rank zero and for \(E=A,A'\)
\[
 \boxed{\Sha(E)[3^\infty]\simeq C_3^{2r-2}\oplus
                  C_{3^{j-r+1}}^2.}                              \tag{9}
\]
If \(\mathfrak c_n=0\), using the accepted corank-zero converse, the full
three-primary Selmer group on either curve is
\((\mathbf Q_3/\mathbf Z_3)^2\oplus C_3^{2r-2}\).
Here the rational rank plus the divisible corank of \(\Sha[3^\infty]\)
is two. The assertion alone does not distinguish these sources.
With \(j=\infty\) in the zero case, \(D_{3^k}=D_9\) for
\(2\le k\le j-r+1\), and \(D_{3^k}=0\) for \(k>j-r+1\).

*Proof.* It matters which curve carries the central-value formula.
[Nekovář, §4, Theorem 6.6 and Proposition 7.1](sources/nekovar-class-numbers-shimura.pdf#page=16)
uses \(tY^2=4X^3-27\), which becomes \(A'\) by
\((x,y)=(4tX,4t^2Y)\). For negative squarefree \(t\) with
\(|t|\equiv1\bmod3\), the value at one divided by the real Néron
volume and all Tamagawa numbers is \((c^0(t)/2^{\beta(t)})^2\)
with integral \(\beta(t)\). The [two projections (5)](HECKE_THETA_TATE.md#relation-to-the-classical-congruence)
give \(c^0(t)=\mathfrak c_n\) in both odd residue classes modulo eight.
In particular nonvanishing is equivalent to \(\mathfrak c_n\ne0\).

Use [Burungale–Flach, Theorem 1.1 and Corollary 2, pp. 2, 4–5](https://arxiv.org/pdf/2206.09874v3#page=4).
As noted immediately after the proof this applies to CM elliptic
curves over \(\mathbf Q\) with nonzero central value. Here \(j(E)=0\),
the full Eisenstein ring acts over \(\mathbf Q(\sqrt{-3})\) and its
torsion representation there is abelian (rank one over the local CM
rings). The quadratic twist by this CM field is isogenous to the
curve, so base change has the square of its \(L\)-function and the
CM Hecke value is nonzero. We obtain rank zero, finite \(\Sha\) and
the BSD formula. Neither residual sign has invariants, hence no
rational three-torsion. Consequently \(|\Sha(A')[3^\infty]|=3^{2j}\).

The two primary groups have equal order. Indeed \(\phi,\widehat\phi\)
have Selmer groups of dimension \(r\) on \(I,J'\), respectively,
by the local conditions in (1). In rank zero, without rational
three-torsion these equal the respective kernels on \(\Sha\).
Finiteness passes across the isogeny by the finite kernel. By
adjointness and perfection the cokernel of \(\phi\) has order
\(|\ker\widehat\phi|\). The two radicals in (1) now force (9),
since \(2j=2r-2+2(j-r+1)\).

In the zero case both central values vanish. For this case only use
[Theorem 1.1 of the accepted all-prime converse](sources/openai-selmer-converse-every-prime-2026-10-07.pdf#page=3)
at three, with the [existing audit boundary](MORDELL_RAY_CASSELS_TATE_PAIRING.md#selected-all-prime-route-application-and-proof-audit).
It excludes Selmer corank zero. The paired finite factors and the
two-dimensional radical force corank two, proving the assertion.
The image formula follows by taking the indicated multiples of
torsion in the full Selmer group. \(\square\)

Put \(s_n=S_n/3^{r+1}\bmod3\) and
\(\Delta_n=(\mathfrak c_n-S_n)/3^{r+1}\bmod3\). Both are defined by the
bounds above. Combining (2), (4) and (9) gives
\[
 s_n+\rho_n=0\quad\Longleftrightarrow\quad
 s_n+\Delta_n=0\quad\Longleftrightarrow\quad
 3^{r+2}\mid \mathfrak c_n .                                               \tag{10}
\]
The two sides detect exactly the same cancellation. In particular
if \(3^{r+2}\mid \mathfrak c_n\), then \(\Delta_n=\rho_n=-s_n\).
For \(r=2\), \(\Delta_n=R_n\) by the full modular congruence, so
(3) is equivalent to \(S_n/27+R_n\ne0\bmod3\). For \(r\ge3\),
\(R_n=0\) under the hypothesis, regardless of \(\rho_n\).

**Open signed comparison.** Does \(\Delta_n=\rho_n\) always hold
at mixed nullity one? When (10) is nonzero the two nonzero elements
of \(\mathbf F_3\) need not agree by the order argument. In particular
a proof of the signed identity for \(r=2\) would give a direct
comparison without the CM BSD formula or the converse. This is a
different question from the [next pairing at 81 on an initial plane](HECKE_THETA_TATE.md#the-trace-defect-at-81).

## Exact examples

Use triples \([A_0,U,V]\) for \((U+V\sqrt D)/2\) of norm \(A_0^3\)
in the ordered \(X\) basis (\(D=3n\)) or \(Y\) basis (\(D=-n\)).
The [checker](hecke-slice-profiles/replay/theta_higher_rank.gp) gives
all triples and signed norm identities in its function `run`.
For \(4027\) the \(X\) triples are \([-47,2558,24],[73,2918,24]\)
and \(Y\) uses \([13,69,1],[19,153,1]\). The two independent
[coherent triangle edges](ABC_COHERENT_NORM_RING_CLASS_RESIDUES.md#exact-fixtures)
give columns \((2,2)^t,(0,2)^t\) under the \(X\) characters.
The right null line \(c=(1,1)\) in \(Y\) detects the nine-factor of
\(A_2\). The [three nonic fields](HECKE_THREE_PRIMARY_TWISTS.md#a-degree-nine-field-count)
lie over the cubic class of the **left** line \(a=(2,1)\) in \(X\).
On the two edge ideals the latter character has values \(0,2\).
In general the same correspondence gives exactly \(3^{r-1}\) nonic
fields under the nullity hypothesis, all over one cubic class.

In the following table slashes separate matrix rows, and \(C,D\)
are the imaginary and corrected real ideal blocks, \(M=C+D\).
For the first three rows \(N,H'\) are specified by their upper entries.

| \(n\) | \(\mathrm{Cl}(K)\) | \(b_2,b_{14}\) | \(C\) | \(D\) | \(M\) | \(N\) | \(H'\) |
|---:|---|---|---|---|---|---|---|
| 4027 | \(C_3^2\) | 3,3 | 21/02 | 00/22 | 21/21 | 1 | 2 |
| 124231 | \(C_{63}\oplus C_3\) | 4,3 | 01/02 | 02/21 | 00/20 | 2 | 1 |
| 124771 | \(C_{33}\oplus C_3\) | 3,3 | 10/02 | 20/12 | 00/11 | 2 | 0 |
| 3321607 | \(C_{63}\oplus C_3^2\) | 4,4 | 010/101/020 | 201/102/102 | 211/200/122 | 010/201/020 | 002/000/100 |

| \(n\) | \(a,b,c\) | \(u,\lambda\) | \(\sigma\) | \(\kappa\) | \(q\) | \(\mathfrak c_n\) | \(S_n\bmod243\) | \(R_n\) | \(\rho_n=\Delta_n\) |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|
| 4027 | 21,20,11 | 2,2 | 1 | 2 | 0 | 0 | 189 | 2 | 2 |
| 124231 | 10,01,01 | 2,1 | 1 | 1 | 2 | 27 | 135 | 2 | 2 |
| 124771 | 10,02,21 | 2,2 | 1 | 0 | 1 | 27 | 189 | 0 | 0 |
| 3321607 | 101,100,021 | 1,1 | 2 | 1 | 0 | 0 | 162 | 0 | 1 |

For a local check at \(4027\), the witness for \(N_{12}\) is
\(f(0)/f(-4)=-69/23=-3\), with \(f(T)=T^3-39T-69\).
At 23 the roots \(0,4,19\) give \(s=11\), the valuation triple
\((1,0,-1)\) and multiplier one. In the quadratic residue field
\(((153+11/d)/2)^{176}=\zeta^2\), giving Frobenius value one
after dividing the exponent by two. This yields \(N_{12}=1\).
Then \(bM=(1,2)=-cN\) and
\(aH'b^t=2\). The adjugate coefficient is 2. Thus the scalar
\(189/27\equiv1\) cancels the isogeny term. At \(124231\) the
ordinary ideal block has rank one and the two terms add. At
\(124771\) the whole intermediate block vanishes. At \(3321607\)
the fixed correction digit misses the nonzero term even up to
multiplication by a unit.

The following conclusions for \(A\) already follow **by descent**.
The two nonzero entries give rank zero and \(C_3^2\oplus C_9^2\)
for the three-primary group at \(124231,124771\).
At \(4027,3321607\) two rational points in each case reduce respectively
to \((9,2),(0,4)\) and \((4,10),(0,7)\) at 13. The full coordinates
are in the checker. The good reductions have order nine and the pairs
have order three and distinct abscissae, so they span and the reductions
are killed by three. Thus the points are independent modulo three.
Rational classes lift indefinitely, so the two-dimensional \(D_9\)
forces rank two in each case. The three-primary groups are \(C_3^2\)
and \(C_3^4\), respectively. This also checks the two cancellations
independently of (5) and the analytic route.

## Replay and local checks

From the repository root with PARI/GP 2.15.4 run

~~~sh
gp -q -f -s 128M research/arithmetic/hecke-slice-profiles/replay/theta_higher_rank.gp </dev/null
~~~

* The norm, parity and coprimality tests give primitive ideal cubes
  supported away from \(6n\). The certified quadratic group and
  independent split-prime evaluations give \(P\) in cyclic coordinates.
  Divide row \(i\) of the cube-root ideal coordinates by \(3^{e_i-1}\)
  to obtain \(B\). For a PARI generator of order \(3^{e_i}m_i\)
  with \(3\nmid m_i\), use its three-primary projection for \(g_i\).
  The projected coordinates are just reduction modulo \(3^{e_i}\).
* For a real triple use \(e=(V/U\bmod9)/3\) and divide by
  \((1+2s)^{3e}\). The cube of \(1+2s\) has slope
  \(6(1+4n)/(1+36n)\equiv3\bmod9\), where slope means coefficient
  of \(s\) divided by constant term. The corrected slope is zero
  modulo nine, checked directly. This suffices on the minus part
  by the [local slope law](HECKE_GU_LI_TWISTS.md#the-two-specializations).
  Thus the corrected ideal evaluation subtracts \(e\) times the
  principal evaluation at \(1+2s\), whose norm is odd.
* For entries above the diagonal use the [cubic norm calculation](HECKE_GU_LI_TWISTS.md#the-second-diagonal-block-by-cubic-norms)
  and its [intermediate-curve version](HECKE_GU_LI_TWISTS.md#the-block-on-the-intermediate-curve).
  Every second test is trivial at three, checked in \(K\) by eighth
  powers modulo nine and in \(L\) by the slope. For the first triple
  \(f(T)=T^3-3A_0T-U\), the supplied pairs \((l,e_l)\) certify
  \(\prod f(l)^{e_l}=3b_0^3\) with rational \(b_0\).
  This gives the same norm witness \(\prod(l-t_0)^{e_l}/b_0\).
  Since the difference of the radicand and its conjugate is
  \(V\sqrt D\), the ordered roots give
  \((t_1-t_2)(t_0^2-A_0)=Vs\) for \(N\), or \(-3Vw\) for \(H'\).
  For each contributing split prime the checker requires \(p\nmid 2V\)
  and three distinct roots. Thus valuation differences \(v_1-v_2\)
  and the Frobenius rule apply without multiple-root corrections.
  At inert primes the test vanishes, and at primes dividing \(n\)
  the local groups vanish. The two sign changes for \(H'\) cancel.
* The lattice counts complete the squares as
  \(Q_1=(2x-z)^2+27(y^2+z^2)\) and
  \(7Q_2=(7x+2y+z)^2+108(y^2+yz+2z^2)\).
  The latter binary form inside parentheses is at least \(7y^2/8\)
  and at least \(7z^2/4\). Check both square roots with the required
  congruence and count zero once. For the Bernoulli sum with \(D=3n\)
  the polynomial \(-9D^{13}B_{14}(x/D)/14\) is checked integral
  on coefficients. Tabulate its residues modulo \(2187=9\cdot243\)
  before dividing the sum by nine. The short sum gives \(b_2\).
  The digit \(R_n\) uses the divided difference, with its modular
  interpretation supplied by the theta theorem.

Changing the first norm witness, a radical vector, a rational point or
removing the local correction caused the corresponding check to fail.
The examples are internal exact checks. They do not prove the open
signed comparison. Independent replay and proof review are pending.
