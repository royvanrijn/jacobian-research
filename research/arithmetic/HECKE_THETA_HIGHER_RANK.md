# Signed corrections in the conductor-27 family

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

The [signed Pfaffian conjecture](#a-pfaffian-at-arbitrary-mixed-nullity)
predicts the difference \(\mathfrak c_n-S_n\) modulo \(3^{r+2}\)
for \(r\ge2\) from the two residual pairing matrices. The formula
holds when the mixed nullity is at least three. At nullity two
we determine exactly when its two sides vanish. The [finite tests](#testing-the-moving-digit)
agree at 472 twists, including all rank-three indices through
\(120000000\) and ten rank-four examples. The full sign remains open.

The [derived Pfaffian](#a-derived-pfaffian-at-odd-mixed-nullity)
uses the strict pairing at 27. For every odd mixed nullity \(2m+1\)
its coefficient of degree \(m+1\) detects whether the theta valuation
attains \(r+m+1\). Together with (20) this gives a valuation test at
every nullity. The comparison of nonzero signs is separate.

The relevant rank is the **nullity of the mixed pairing**. If it is one,
only a plane survives to nine, even when three-Selmer has dimension \(2r\).
There are two ways to determine what happens to the plane.

* Descent gives a signed entry at 27. Its two summands come from the
  cyclotomic class group and a pairing on \(A'\). This route uses no BSD
  formula or Selmer converse.
* The CM rank-zero theorem gives the entire group when \(\mathfrak c_n\ne0\).
  The zero case uses the separately accepted corank-zero converse.

The [two cubic characters](#two-cubic-characters-at-the-prime-three)
give the arithmetic term in the conjecture. At \(r=2\) it is a product
of their values at primes over three, divided by \(-u\).
The [interpolation theorem](#recovering-the-modular-digit-from-sixteen-products)
recovers the modular digit from sixteen fixed products and reduces
the same-index identity to membership in a specified modular space.
The product agrees at every rank-two index through \(310051\).
The general sign off cancellation remains open. At \(r\ge3\) the
fixed digit \(R_n\) vanishes under mixed nullity one, even with a
nonzero correction at the moving digit, as at \(3321607\).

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

## Two cubic characters at the prime three

Here we compute **both** unmixed blocks by the same reciprocity law.
The construction of the blocks does not require mixed nullity one.
Use \(I,J\) as in (1), and write
\(\ell=\partial(3)\in H^1(\mathbf Q,\mu_3)\), using \(\zeta\) for the
exponent. For this section let \(b,a\) be independent classes in the
**same** space \(X\) or \(Y\), in that order. Write \(D=I\) or \(J\)
respectively, with sign \(\epsilon\). Require \(a_3=0\) in cohomology.
For \(X\) this is automatic. For \(Y\) put a basis of the kernel of
localization last, since \(H^1(\mathbf Q_3,J)\) has dimension one.

Use the cubic field \(C_b\) of the affine action
\(j\mapsto\epsilon_\sigma j+b_\sigma\) on \(\mathbf F_3\). Take
representatives with \(a|_{G_3}=0\). There is a normalized cochain
\[
 dt=b\cup a,\qquad Z_\sigma(j)=t_\sigma+j a_\sigma .                 \tag{11}
\]
Here \(t\) has trivial coefficients. Require \(t\) unramified at
three and away from \(3n\). At \(p\mid n\) write \(b=du_p\) locally
and require \(t-u_p\cup a\) unramified. Define
\[
 T_D(b,a)=t_3(\mathrm{Fr}_3)=\psi_{b,a}(\mathfrak p_3),
 \qquad f(\mathfrak p_3/3)=1,\quad \mathfrak p_3\subset C_b,          \tag{12}
\]
where \(\psi_{b,a}\) is the class character given by \(Z\).

**Theorem (Reciprocity and the two Artin subquotients).**
In the basis and units of (1),
\[
 H'(b,a)=-T_I(b,a),\qquad N(b,a)=-T_J(b,a).                         \tag{13}
\]
The two symbols extend by alternation and bilinearity. On the
indicated pairs they are the exponents of the generalized Rédei
symbols in the order
\((\ell,b,a)\) with the two copies of \(D\) multiplied in the chosen
basis. In particular at \(r=2\) define
\[
 \boxed{\displaystyle
 \mathcal P_n=-\frac{T_I(x_1,x_2)T_J(y_1,y_2)}{u}.}                 \tag{14}
\]
This is independent of basis and equals \(\rho_n\) at mixed nullity
one. The two factors come from the quotient and submodule of length
two of the **same** twisted permutation module on the roots of
\(x^3-3\).

*Proof.* The affine construction is
[Bhargava, §§7.3–7.4, (22)–(23) and §8.4, (29)](https://hexagonmath.org/pdf/2612.03646v1).
We give the normalization, since (29) is over \(\mathbf Q(\zeta)\)
and the choice of constant term matters. The class \(b\cup a\)
vanishes locally everywhere. At three this follows from \(a_3=0\),
at \(p\mid n\) from vanishing of the sign cohomology, elsewhere from
unramifiedness or odd order at infinity. Restriction to
\(\mathbf Q(\zeta)\) identifies the obstruction there with a Brauer
class. [Brauer injectivity, Milne VII.7.1](sources/milne-cft403.pdf#page=219)
and corestriction of degree two give a
solution over \(\mathbf Q\). At each unramified prime off three a
solution factoring through the residue Galois group exists by
cohomological dimension one. At \(p\mid n\) one solution is
\(u_p\cup a\), and at three one is zero. Differences from these local
choices are scalar characters. Cancel their inertia restrictions,
nonzero at only finitely many places, by rational Dirichlet characters
of prime power conductor using local reciprocity on units. This fixes
\(t\) uniquely for the chosen representatives, since \(\mathbf Q\)
has no everywhere unramified cubic character.

Substitution of \(\epsilon_\sigma(j-b_\sigma)\) for \(j\) in the
permutation action proves that \(Z\) is a cocycle. Shapiro identifies
it with a cubic character. At \(p\mid n\), relabel by \(j'=j+u_p\)
to get constant term \(t-u_p\cup a\). The term \(j'a\) is a
coboundary there since \(a\) is locally exact. Thus the character
is unramified, also at three where all components are the same
unramified character. The local sign at three is nontrivial on both
sides. If \(b_3=0\) there is a fixed letter. Otherwise the local
action is transitive with image \(S_3\), and the cubic field is
totally ramified since its normal closure is nonabelian. This proves
existence of a degree-one prime in (12), and restriction to its
stabilizer proves the equality there, also for ramification index
three.

For the pairing, use the [CM sign computation](HECKE_GU_LI_TWISTS.md#the-stable-line-and-the-mixed-block)
and [its isogenous version](HECKE_GU_LI_TWISTS.md#the-block-on-the-intermediate-curve).
In the subquotient lifting \(J\) on \(A\), the extension cocycle
into \(I\) is \(-\ell\). In the subquotient lifting \(I\) on \(A'\)
it is \(+\ell\) into \(J\). The latter discrepancy pairs by
\(e_3(Q',T')=\zeta^{-1}\), so after identifying the kernel with
\(D^\vee\) by evaluation against the second argument, **both**
extension cocycles are \(-\ell\). This uses the residual generators
in (1). The cocycle can be taken exactly in this form by a change
of section.

Indeed in the [permutation coordinates (3)](HECKE_THETA_ARTIN.md#splitting-the-fourth-pairing)
write the module as \(\mathcal N\). With the fixed choice of \(\zeta\),
the CM matrix coefficient called \(\kappa\) there is \(-\ell\)
by the Frobenius calculation at seven and vanishing on complex
conjugation. Index the roots by \(\sqrt[3]3\,\zeta^{-i}\). Thus \(L=\ker(\mathcal N\to I)\) has
upper entry \(-\ell\) from \(J\) to \(I_z\), and
\(U=\mathcal N/I_z\) has lower entry \(+\ell\) from \(I\) to \(J\)
(in each case the source character is factored out). These are the
two subquotients. The conditions away from three are unramified.
At three the line on \(L\) is exactly the projected nine-Kummer
condition by its definition. On \(U\) the quotient is strict and
the kernel full, giving the image of \(H^1(J)\) by the local
calculation for \(A'\). Hence \(H'\) and \(N\) test lifting to
\(U\) and \(L\), respectively. The [fourth pairing (4)](HECKE_THETA_ARTIN.md#splitting-the-fourth-pairing)
uses a further lift from \(U\) through \(\mathcal N\) on its stated
initial plane.

Here is a direct check of the signed evaluation. Use the linear
section \(s\) and the lift \(s(b)\) in
[Morgan–Smith, Definition 3.2](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=11).
One may compute in the indicated subquotient because the discarded
kernel line annihilates the test. The differential paired with \(a\)
is \(-\ell\cup b\cup a\), with primitive \(\ell\cup t\).
At good primes away from three use unramified local lifts. At
\(p\mid n\) use \(d(s(u_p))\) as local lift. The discrepancy cups
with \(a\) to give \(+\ell\cup u_p\cup a\), so after subtracting
the primitive the local class is unramified. At three the test
cocycle is zero. Only \(-\ell\cup t_3\) remains, of invariant
\(T_D(b,a)/3\) by Kummer-first evaluation with arithmetic Frobenius.
Reporting in units of \(-1/3\) proves (13), including independence
from the chosen representatives. Equivalently in
[Koymans–Smith, Definition 2.2 and Example 2.8](sources/koymans-smith-cubic-twist-pairing-2405.09311v1.pdf#page=7)
use \(-\ell\cup t\) as primitive of the positive triple product.
At every bad place at least one class is zero and all pairwise cups
vanish by local duality (at three \(D\) has no invariants).
The local corrections at \(p\mid n\) use \(u_p\) in the middle slot.
The resulting complex phase is \(\exp(2\pi i T_D/3)\).
Finally (4) and the transformation of \(u\) give (14). \(\square\)

For larger \(r\) there is a cofactor version. Put \(T_X=-H'\),
\(T_Y=-N\) as alternating matrices. At mixed nullity one,
\[
 u\rho_n=-\sum_{i<j,\ k<l}(-1)^{i+j+k+l}
 (T_X)_{ij}(T_Y)_{kl}\det M_{\widehat{i,j},\widehat{k,l}} .       \tag{15}
\]
Delete the indicated rows and columns, with empty determinant one.
The sum with its minus sign is the linear coefficient in \(z\) of
\[
 (-1)^{r(r-1)/2}\operatorname{Pf}
 \begin{pmatrix} zH'&M\\-M^t&N\end{pmatrix},
\]
by expanding the unique pair in each diagonal block. Both this
coefficient and \(u\rho_n\) transform by the product of the two
basis determinants. Reduce \(M\) to \(\mathrm{diag}(1,\ldots,1,0)\).
Then \(a=c=e_r,\ \lambda=1,\ b_i=N_{ir}\) for \(i<r\), and both
expressions are \(-\sum_{i<r}H'_{ir}N_{ir}\).

### Which determinant character

The relevant local evaluation of
[Bhargava, §8.6, (32)–(33)](https://hexagonmath.org/pdf/2612.03646v1)
has first slot **3**. Over \(E=\mathbf Q_3(\zeta)\) take
\([\delta]=t_3|_{G_E}\) in Kummer notation. It can be represented
by a norm-one element. Indeed conjugation inverts the cube class,
since \(t_3\) has trivial coefficients and conjugation inverts
\(\zeta\). For any representative \(v\), \(\bar v/v\) has the same
class. Then \(h=\mathrm{diag}(\delta,1,1)\) is unitary for
\(\mathrm{diag}(1,1,-1)\). With the paper's notation for evaluating a
Kummer character by reciprocity, in our arithmetic convention,
\[
 \tfrac12\langle w,\det h\rangle_E
       =v_3(w) T_D(b,a)\quad(w\in\mathbf Q_3^\times).
\]
Indeed \(E/\mathbf Q_3\) is totally ramified quadratic and the
character is unramified. Thus (13) is minus the determinant
character at \(w=3\).

More explicitly, one can take
\(\delta=((1-3d)/(1+3d))^{T_D(b,a)}\), where \(d=\sqrt{-3}\).
Writing a cube root of \(1+3d\) as \(1+d z\) gives
\(z+d z^2-z^3=1\). Modulo \(d\) this is irreducible separable
and arithmetic Frobenius takes \(z\) to \(z-1\). Its quotient on
the cube root is \(1-d\equiv\zeta\bmod d^2\), distinguishing the
three roots of unity.

This is the relative determinant of two descent bases in the split
matrix algebra over \(E\). In (28), \(Q_\sigma Q_\tau=
\zeta^{(b\cup a)_{\sigma,\tau}}Q_{\sigma\tau}\), with
\(\det Q_\sigma=\epsilon_\sigma\). Hence both
\(\zeta^{-t_\sigma}Q_\sigma\) and \(Q_\sigma\) are matrix cocycles
locally, since \(a|_{G_3}=0\). Write them as \(g^{-1}\sigma g\)
and \(g_0^{-1}\sigma g_0\) with equal determinant normalizations.
Indeed for a cocycle \(B_\sigma\) over a finite Galois extension
the rows \(\sum_\sigma \sigma(v)B_\sigma^{-1}\) transform on the
right by \(B_\tau\) under \(\tau\). They span by linear independence
of the field automorphisms, and the ratio of the two determinants is
fixed, so left multiplication over \(E\) adjusts it. Then
\(\sqrt[3]\delta\,g g_0^{-1}\) is \(E\)-rational with determinant
\(\delta\). Only this determinant class enters (32). The relative determinant
is local. The original weight uses \(w=q^*/c\) and can differ.

For example on the \(X\) side take the maximal cubic order and
the first triple \([A_0,U,V]\) below. Its discriminant is \(-n\),
so \(f=m=1\) in Bhargava's notation. In (25) his \(s\) is our
\(s/4\) up to sign, \(c=\pm4V\) and \(q^*=3/16\). Hence the local
multiplier is \(1-v_3(V)\), zero for all four first triples.
There is also a global distinction. Evaluating \(\psi_{b,a}\) on
the codifferent as in (19) gives zero for every displayed \(X\)
pair, whereas (12) can be nonzero. The same holds for the displayed
\(Y\) pairs except the pair of indices 2 and 3 at \(3321607\), where
the codifferent gives 1 and (12) gives 2.

| \(n\) | \(T_X\) | \(T_Y\) | \(\rho_n\) by (15) | \(\Delta_n\) | \(R_n\) |
|---:|---:|---:|---:|---:|---:|
| 4027 | 1 | 2 | 2 | 2 | 2 |
| 124231 | 2 | 1 | 2 | 2 | 2 |
| 124771 | 0 | 1 | 0 | 0 | 0 |
| 3321607 | 010 | 202 | 1 | 1 | 0 |

Triples of digits list \(12,13,23\). The last row uses the digit
at 81. Its nonzero \(T_X\) selects the middle row of \(M\), so
only \(T_{Y,23}\) and \(M_{21}=2\) contribute to (15).

## Recovering the modular digit from sixteen products

Write \(\mathcal D\) for the squarefree \(n>0\),
\(n\equiv7\bmod12\), with \(r=2\) and mixed nullity one. Put
\(Z=1-\theta(3z)^4\) and define
\[
 \mathcal H=\frac1{12}\sum_{\substack{x,y,z'\in\mathbf Z\\
                    m=3x^2+4(y^2+yz'+z'^2)\equiv1\bmod3}}q^m,
 \qquad W_n=\big(-[q^n]\mathcal H Z^j\big)_{3\le j\le18}\pmod3.
\]
Use the ordered indices
\[
 \begin{split}
 \mathcal B=(&4027,6583,10015,12067,19651,23683,27355,27991,\\
             &31999,34507,34867,41671,42859,53839,57079,60895).
 \end{split}
\]
Let \(W\) stack their rows, and \(v\) stack their products (14).

**Theorem (Restriction to mixed nullity one).**
All sixteen indices lie in \(\mathcal D\) and have \(\mathfrak c_n=0\).
On \(\mathcal D\) the restriction of the
[weight-one inverse space](HECKE_THETA_ARTIN.md#the-lift-and-its-inverse)
\(\mathcal V=\{(g f(Z))_o:\deg f\le18\}\) has dimension 16.
The kernel is exactly the first three columns \(1,Z,Z^2\) times \(g\)
with the \(3\bmod4\) projection. One has
\[
 \det W=1,\quad
 v=(2,0,1,0,2,1,2,1,1,2,0,0,2,2,0,2)^t,\qquad
 \boxed{R_n=W_nW^{-1}v\quad (n\in\mathcal D).}                   \tag{16}
\]
Consequently the same-index signed identity on \(\mathcal D\) is
equivalent to **existence** of any element of \(\mathcal V\) with
coefficients \(\mathcal P_n\) on \(\mathcal D\). No Hecke equations,
choice of polynomial, or normalization away from \(\mathcal D\)
need be imposed. Equivalently every finite relation
\(\sum d_n W_n=0\) on this set must give \(\sum d_n\mathcal P_n=0\).
Formula (16) gives the modular digit from a fixed set of arithmetic
products. Replacing it by the single product at \(n\) remains open.

*Proof.* First \(\mathcal H_n=H\) on the squarefree progression.
In the definite quaternion algebra \((-3,-1)\) take
\(\mathcal O=\mathbf Z[\zeta]+\mathbf Z[\zeta]j\), with \(j^2=-1\)
and \(j\zeta=\bar\zeta j\). This is maximal of discriminant three
by [Voight, Example 15.5.7](sources/voight-quaternion-algebras-author.pdf#page=261).
It is norm Euclidean since each Eisenstein coordinate can be rounded
with squared error at most \(1/3\), by the circumradius of a unit
equilateral triangle. The sum is less than one, giving division
on either side, hence one right ideal class. The units are the
twelve norm-one vectors. The field \(K\) embeds since it is nonsplit
at three and infinity by [Proposition 14.6.7](sources/voight-quaternion-algebras-author.pdf#page=244).
The [trace formula, Theorem 30.4.7](sources/voight-quaternion-algebras-author.pdf#page=556)
and [Proposition 30.5.3](sources/voight-quaternion-algebras-author.pdf#page=560)
give \(2H\) unit orbits of optimal embeddings of \(\mathcal O_K\).
Indeed the local count is two at the inert division prime and one
at every split-algebra prime. Each stabilizer is
\(\mathcal O_K^\times=\{\pm1\}\) by the quadratic centralizer.
Sending \(\sqrt{-n}\) to \(x\sqrt{-3}+2(y-z'\zeta)j\) gives exactly
the displayed vectors of norm \(n\). The factor two and odd \(x\)
express integrality of \((1+\sqrt{-n})/2\), and oddness follows from
the norm. This gives \(12H\) vectors.

We use the following low-degree congruences, including imprimitive
indices. Write \(F_j=gZ^j\). On indices \(m\equiv1\bmod3\),
\(g_m\equiv-\mathcal H_m\bmod3\). On \(m\equiv7\bmod12\),
\[
 \begin{split}
 2\mathcal H_m-g_m&\equiv3(F_1+F_2)_m\pmod9,\\
 (F_1)_m&\equiv0\pmod3\quad(m\equiv3\bmod8),\\
 (F_2)_m&\equiv0\pmod3\quad(m\equiv7\bmod8).
 \end{split}                                                     \tag{17}
\]
Here is the finite reduction for all four coefficient checks.
Use the [even theta and Sturm inputs](HECKE_THETA_TATE.md#a-modular-comparison-at-level-324).
The unprojected ternary theta times \(\theta\) has Gram matrix
\(\mathrm{diag}(6,\left(\begin{smallmatrix}8&4\\4&8\end{smallmatrix}\right),2)\),
level 12 and square determinant 576. First project the ternary
series onto \(1\bmod3\) by translations by thirds, which preserve
the theta factor at level 108 by the calculation below with 3 in
place of 24. This must precede multiplication by a weight adjustment.
On the retained indices the binary component is nonzero and has orbits of size six, so division
by 12 leaves at most a factor two in the denominator. Set
\(A=\sum q^{x^2+xy+y^2}\), \(Y=A^2-\theta(3z)^4\). Use \(A^6\)
on \(\mathcal H\) and on \(g\), and \(gY^j A^{6-2j}\) for \(F_j\),
\(j=1,2\). These have weight \(15/2\) and trivial theta character
at level 108 before projection. Since \(A\equiv1\bmod3\),
\(A^6\equiv1\bmod9\), exactly the precision needed.

Project each comparison onto the relevant classes modulo 24.
Translation by \(s/24\) preserves the factor on \(\Gamma_0(1728)\).
Indeed conjugation changes the bottom row to \((c,d-cs/24)\)
with integral matrix since \(24^2\mid c\) and \(a\equiv d\bmod24\).
The symbol of numerator \(c>0\) is unchanged because \(c/24\)
is divisible by eight and every odd prime dividing \(c\).
The translation and negative cases follow as in the
[normalization proof](HECKE_THETA_TATE.md#relation-to-the-classical-congruence).
After projection multiply by \(\theta\) to reach weight eight,
index 3456 and Sturm bound 2304. The checker verifies the comparisons
through 2304 before multiplication. Clear the factor two, apply Sturm
once or twice at three and cancel the unit \(\theta\). This proves (17).

For all \(r\ge2\) we have \(9\mid H\) and \(9\mid\mathfrak c_n\)
by (1) of the theta theorem and \(b_{14}\ge r\) from scalar reduction.
Hence the first three columns vanish at all these indices by (17).
All remaining
columns are \(W_n\) since \(Z\) uses only multiples of three.
The checker evaluates (14) on \(\mathcal B\) by cubic fields and
computes the displayed \(v,\det W\). Solving **without** theta
correction coefficients gives
\[
 W^{-1}v=(0,0,1,1,-1,1,0,-1,0,0,0,0,0,0,0,-1)^t.
\]
These are exactly degrees 3 through 18 of
[the polynomial recovered from the weight-one defects](HECKE_THETA_ARTIN.md#the-lift-and-its-inverse).
This proves (16). Any interpolating element has these same sixteen
coordinates. Conversely \(R_o\) belongs to \(\mathcal V\). The
relation criterion follows by expanding each \(W_n\) in the basis
of rows of \(W\). This argument uses neither the order formula nor
a Selmer converse. In fact (16) and the restriction rank hold on
the larger domain \(r\ge2\), since the same columns vanish and the
sixteen rows still occur. \(\square\)

There is a limit to what the lift alone detects. On \(\mathcal D\)
the divided Shimura formula reads \(\mathrm{Sh}_n R=R_n E^*\)
because \(G_n=0\). The term \(G_nD^*\) drops out. Rescaling the
coefficients in any one such square class preserves its homogeneous
good-prime recurrences. Thus the remaining question is about relations
**between** square classes. The rank-three example below concerns
a different digit and is outside (16).

## A Pfaffian at arbitrary mixed nullity

Drop the nullity-one hypothesis. Write \(k=r-\operatorname{rank}M\),
\(U=\{a:aM=0\}\), \(V=\{c:Mc^t=0\}\) and put
\[
 P(z)=(-1)^{r(r-1)/2}\operatorname{Pf}
 \begin{pmatrix}zH'&M\\-M^t&N\end{pmatrix},\qquad
 p_n=u^{-1}[z]P(z)\in\mathbf F_3 .
\]
This polynomial uses the two diagonal blocks in (1) on different curves.
It is a device for combining their entries. We make no assumption
that the polynomial matrix is itself a Cassels–Tate pairing.

**Conjecture (Signed Pfaffian correction).**
For every squarefree
\(n>0\), \(n\equiv7\bmod12\), with \(r\ge2\),
\[
 \boxed{\mathfrak c_n-S_n\equiv3^{r+1}p_n\pmod{3^{r+2}}.}          \tag{18}
\]
The right side uses any integral representative of \(p_n\).
In particular (18) asserts divisibility *before* division. This matters
when \(M\) is invertible, since both terms on the left then have
valuation \(r\).

Here are the parts accessible by descent and orders. As in (9), the
implication from Selmer corank zero to nonvanishing uses the accepted
[corank-zero converse](#the-full-theta-test-and-the-limit-of-the-comparison).
Use \(v_3(0)=\infty\).

**Theorem (Pfaffian and the two kernels).**
The polynomial \(P/u\)
is basis independent and
\[
 P(0)=\det M\equiv u S_n/3^r\pmod3,\qquad
 v_3(S_n)\ge r+k,\qquad
 v_3(\mathfrak c_n)\ge r+\lceil k/2\rceil .                       \tag{19}
\]
For \(k=2m\), all coefficients of \(P\) below degree \(m\) vanish and
\[
 v_3(\mathfrak c_n)=r+m
 \ \Longleftrightarrow\
 H'|_U,\ N|_V\text{ are both nondegenerate}
 \ \Longleftrightarrow\ [z^m]P(z)\ne0.                            \tag{20}
\]
In dimension zero the restrictions are nondegenerate by convention.
The consequences for (18) are as follows.

* At \(k=0\) the conjecture is equivalent to the unit congruence
  \[
    \mathfrak c_n/S_n\equiv
      1+\tfrac32\operatorname{tr}(M^{-t}NM^{-1}H')\pmod9 .        \tag{21}
  \]
  The trace is taken modulo three. Even agreement of the leading
  units modulo three needs justification beyond the order argument.
  At \(r=2\) that first digit follows from the congruence modulo 27.
* At \(k=1\), \(p_n=\rho_n\) by (15). Thus (18) holds on cancellation
  by (10), leaving the signed comparison precisely when
  \(v_3(\mathfrak c_n)=r+1\).
* At \(k=2\), \(S_n\equiv0\bmod3^{r+2}\). The two sides of (18)
  vanish together. In bases with \(M=\operatorname{diag}(I_{r-2},0_2)\),
  \[
      p_n=-H'_{r-1,r}N_{r-1,r}/u.
  \]
  Only the sign when both restrictions are nonzero remains open.
* At \(k\ge3\), (18) holds with both sides zero.

*Proof.* The congruence action of the two basis changes multiplies
\(P\) by the product of their determinants, just as for \(u\) in (4).
In a matching with \(j\) pairs in the first block there must be \(j\)
in the second. Summing the cross matches gives complementary minors
of size \(r-2j\), with constant term \(\det M\) and linear term (15)
for every \(M\). Thus the coefficient vanishes for \(2j<k\).
In bases reducing \(M\) to \(\operatorname{diag}(I_{r-k},0_k)\),
at \(k=2m\) and \(j=m\) the cross pairs are forced. What remains is
\[
 [z^m]P=(-1)^m\operatorname{Pf}(H'|_U)\operatorname{Pf}(N|_V).
\]
Indeed moving the last \(k\) left indices past the first \(r-k\)
right indices is even, and the two cross-block sign exponents
\(\binom r2,\binom{r-k}2\) differ by \(m\bmod2\). This proves the
second equivalence in (20) and includes (14) for \(r=k=2\).

The right kernel \(3A_{14}[9]\) has dimension \(k\) by
[scalar reduction](HECKE_TATE_FOURTEEN_TWISTS.md#scalar-characters-and-their-selmer-groups).
Thus \(k\) of the \(r\) factors have order at least nine. This
proves the bound on \(S_n\). The construction up to the **first**
identity of (8) uses no kernel vector. Taking determinants in
\(ZA(\tau)=VD(\tau)\) there (where \(V\) denotes the inertia matrix),
dividing by \(3^r\) and using (5)–(7) gives
\[
 \det M\equiv \det P_{\rm cl}\,
 \frac{L(-13,\chi_{3n})}{3^r}\,
 \frac{3^h}{2H}\frac{\det B}{2^r}\equiv u\,S_n/3^r\pmod3 ,
\]
where \(P_{\rm cl}=(x_i(g_j))\) and \(n^7\equiv1\bmod3\).
For \(k=0\) differentiate \(P(z)^2\) as a determinant at zero.
The upper left block of the inverse at zero is \(M^{-t}NM^{-1}\).
Hence \(2P'(0)/P(0)\) is the trace in (21). Division of (18) by
\(S_n\), of valuation \(r\), gives (21) in both directions.

For the other bound, project the radical of the first matrix in (1)
to its second component. This gives
\[
 0\longrightarrow U\longrightarrow D_9(A)
   \longrightarrow\operatorname{rad}(N|_V)\longrightarrow0 .
\]
Indeed \(c\in V\) admits a solution of \(bM=-cN\) precisely when
\(cN\) annihilates \(V\). In particular \(\dim D_9(A)\ge k\) and
this dimension is even. When \(\mathfrak c_n\ne0\) the order argument
in (9) through equality of the two primary orders works for every
\(M\). There are \(2r\) factors on \(A\), of which exactly
\(\dim D_9(A)\) have order at least nine. Consequently
\[
 2v_3(\mathfrak c_n)\ \ge\ 2r+\dim D_9(A),
\]
with equality exactly when \(D_{27}(A)=0\). This proves (19),
including the immediate bound for a zero coefficient.

For \(k=2m\), equality at \(r+m\) therefore requires
\(D_9(A)=U\), or equivalently that \(N|_V\) be nondegenerate.
In that case the next pairing on \(U\) is exactly \(H'|_U\).
Indeed every \(a\in U\) admits the strict nine-lift used in (2),
since the scalar obstruction is \(aM\). Its image under \(\phi\)
is \(a\) on the first residual line of \(A'\). For \(a'\in U\),
the dual isogeny sends \((a',0)\) there to \((a',0)\) on \(A\).
Adjointness gives \(q((a,0),(a',0))=aH'(a')^t\).
As in (2), its radical is \(D_{27}(A)\). Thus equality forces
nondegeneracy of both restrictions. Conversely, if both are
nondegenerate then \(D_{27}(A)=0\), so there are no divisible
directions. The converse gives \(\mathfrak c_n\ne0\), and the
order calculation gives equality. This proves (20).

Finally for \(k=2\) use \(m=1\) in (20), while for \(k\ge3\)
the size \(r-2\) minors vanish and both valuation bounds are at
least \(r+2\). Together with (10) this proves the listed cases.
Neither the square in [Nekovář, Proposition 7.1](sources/nekovar-class-numbers-shimura.pdf#page=17)
nor the resulting order formula distinguishes the two signs at
a nonzero leading digit. \(\square\)

## A derived Pfaffian at odd mixed nullity

Keep the family and conventions of (1). Suppose \(k=2m+1\), and
write \(d=m+1\). Alternation gives \(\dim D_9(A)\ge2d=k+1\).
At that minimum, \(U\) is a hyperplane in \(D_9(A)\). Thus knowing the
next alternating pairing with one argument in \(U\) determines the
entire pairing. This is why a single strict pairing at 27 suffices.

For \(a\in U,\ c\in V\), let \(\sigma(a,c)\) be the strict pairing
for \(I\to P_{27}\to P_9\) on a strict nine-lift of \(a\) against
\(c\), with the identification and sign of (2). Take **any** extension
\(\widetilde\sigma\) to a bilinear form on \(X\times Y\). Set
\[
 B_0=\begin{pmatrix}0&M\\-M^t&N\end{pmatrix},\qquad
 B_1=\begin{pmatrix}H'&\widetilde\sigma\\
                     -\widetilde\sigma^t&0\end{pmatrix},\qquad
 P_\sigma(z)=(-1)^{\binom r2}\operatorname{Pf}(B_0+zB_1).
\]

**Theorem (Derived Pfaffian).**
The coefficients below degree \(d\) vanish. The coefficient
\(C_\sigma=[z^d]P_\sigma\) is independent of the extension, and
\(C_\sigma/u\) is independent of the bases. With the order and
converse inputs of (19)–(20),
\[
 \boxed{\quad v_3(\mathfrak c_n)=r+d
 \ \Longleftrightarrow\ C_\sigma\ne0
 \ \Longleftrightarrow\ \bigl(\dim D_9(A)=2d\ \text{and}\ D_{27}(A)=0\bigr) .\quad}   \tag{22}
\]
The equivalence between the Pfaffian and the two Selmer conditions
uses only descent.

At **nullity three**, the valuation is \(r+2\) exactly when
\(H'|_U,N|_V\) both have rank two and, for generators \(a,c\) of
their respective radical lines,
\[
       \sigma(a,c)+aH'b^t\ne0,\qquad bM=-cN .                     \tag{23}
\]
Otherwise \(3^{r+3}\mid\mathfrak c_n\). In general replace rank two
by rank \(k-1\) and use the same test. At **nullity one** one recovers
the signed scalar including the correction,
\[
 C_\sigma=\lambda q((a,0),(b,c)),\qquad
 C_\sigma/u=S_n/3^{r+1}+\rho_n\pmod3 .                            \tag{24}
\]

*Proof.* First check the domain of the strict pairing. At nine the
strict left kernel is \(U\) by the mixed block comparison, so every
\(a\in U\) has a strict lift. Two lifts differ by an embedded
\(x\in X\) by exactness with local conditions. Pulling the strict
27-sequence back along \(I\hookrightarrow P_9\) gives the strict
nine-sequence (the middle subgroup is \(3P_{27}\)). Thus changing
the lift changes the entry by \(xMc^t=0\). Bilinearity upstairs now
gives a bilinear form on \(U\times V\), without a linear choice of
lifts.

Put \(D=D_9(A)=\operatorname{rad}B_0\). As in (2), on \(D\) the
pairing \(q(v,w)=\langle\widetilde v,w\rangle_A\) is independent of
the nine-lift, alternating and has radical \(D_{27}(A)\). Indeed the
first pairing kills \(w\) on any change of lift, and one can write
\(q(v,w)=3\langle\widetilde v,\widetilde w\rangle_A\) on the images
in \(\Sha\). Testing all lifts uses all of nine-Selmer in
[Morgan–Smith, Theorem 1.3 and Example 1.4](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=5)
for \(A[3]\to A[27]\to A[9]\).

For \(a\in U\) use the strict lift and let \((b,c)\in D\). Then
\[
 q((a,0),(b,c))=aH'b^t+\sigma(a,c)
               =B_1((a,0),(b,c)).                                \tag{25}
\]
In fact the image of the lift under \(\phi\) is \((a,0)\) on \(A'\)
and \(\widehat\phi\) takes \((b,0)\) back to \((b,0)\) on \(A\).
This gives the first term by adjointness. For the other term apply
Theorem 1.3(ii) to the two maps of
[exact sequences (4)](HECKE_TATE_FOURTEEN_TWISTS.md#why-the-scalar-tests-the-whole-plane).
The inverse image of \(P_9\) in \(A[27]\) has quotient \(P_{27}\)
by \(J\), and the Weil pairing identifies the \(J\)-test on \(A[3]\)
with the pullback of a test on \(I=A[3]/J\). At three the middle
local condition is the image from \(J\), killed in the strict quotient.
Away from three the unramified and ramified-sign checks there apply
unchanged. Neither \((b,0)\) nor \((0,c)\) need belong to \(D\)
separately. We split the test against a **fixed** lift in nine-Selmer.

Write \(\dim D=2e=k+\dim\operatorname{rad}(N|_V)\) by the exact
sequence in the proof of (20). Thus \(e\ge d\). Choose a basis of a
complement \(W\) followed by a basis of \(D\), with row change matrix
\(T\). Every matching must cover all \(2e\) radical indices by
positive-degree entries. At degree \(e\) those entries pair the
radical indices among themselves. Hence
\[
 [z^j]P_\sigma=0\ (j<e),\qquad
 (\det T)[z^e]P_\sigma=(-1)^{\binom r2}
       \operatorname{Pf}(B_0|_W)\operatorname{Pf}(B_1|_D).
\]
The first factor after the sign is nonzero. If \(e>d\) then
\(C_\sigma=0\), and we need no comparison on the remaining pairs.
If \(e=d\), (25) gives \(B_1|_D=q\),
since their difference descends to an alternating form on the line
\(D/U\). This proves extension independence and the descent
equivalence in (22). Under changes of the original \(X,Y\) bases we
can transport the extension, so \(C_\sigma\) transforms by the same
two determinants as \(u\).

For \(\mathfrak c_n\ne0\) the order calculation in (19) gives
\(v_3(\mathfrak c_n)\ge r+e\), with equality exactly for \(D_{27}(A)=0\).
Conversely \(D_{27}(A)=0\) excludes any divisible Selmer direction,
so the accepted corank-zero converse gives nonvanishing as in (20).
This proves (22), including the zero case. At equality the group on
\(A\) is \(\Sha(A)[3^\infty]\simeq C_3^{2r-2d}\oplus C_9^{2d}\).

Now \(e=d\) means exactly that \(N|_V\) has a radical line. Lift
its generator \(c\) to \((b,c)\in D\) by solving \(bM=-cN\).
On \(U\) the pairing is \(H'|_U\). Adjoining one vector can remove
at most one radical direction, and removes it precisely if the
radical is a line pairing nontrivially with the new vector. Indeed
the kernel on that radical of evaluation at the new vector survives,
and in the line case a nonzero evaluation forces every radical vector
of the enlarged form to lie in \(U\) and then to vanish. This proves
(23) by (25). Adding an element of \(U\) to \(b\) has no effect, and
rescaling either generator preserves nonvanishing.

Finally for \(k=1\), the linear term comes from either the original
linear term of \(P\) or one perturbed mixed entry in the determinant.
Thus
\[
 C_\sigma=[z]P+\operatorname{tr}(\operatorname{adj}(M)\widetilde\sigma)
 =\lambda aH'b^t+\lambda\sigma(a,c)
\]
by (15) and \(\operatorname{adj}M=\lambda c^ta\). This includes
\(r=1\) with the empty minor equal to one. Apply (4) to get (24).
\(\square\)

### The coefficient in kernel bases

In bases with \(M=\operatorname{diag}(I_s,0_k)\), \(s=r-k\), let
\(X_0,Y_0\) denote the first \(s\) coordinates on each side. Put
\(E=H'|_U,\ F=N|_V,\ G=H'_{U,X_0},\ L=N_{Y_0,V}\) and write
\(\Sigma\) for the matrix of \(\sigma\). For odd alternating \(E\)
write \(\eta(E)_i=(-1)^{i+1}\operatorname{Pf}(E_{\widehat i})\)
as a row, deleting row and column \(i\). Then
\[
 \boxed{\quad C_\sigma=(-1)^m\eta(E)(\Sigma+GL)\eta(F)^t .\quad}    \tag{26}
\]
In particular at \(k=3\) take the **negative** of the contraction
with \(\eta(E)=(E_{23},-E_{13},E_{12})\) and similarly for \(F\).
If \(r=k=3\) the \(GL\) term is absent.

To see the sign, order the blocks \(X_0,Y_0,U,V\), a permutation of
sign \((-1)^{sk}\). Replace each row vector \(c\) of the \(V\) basis
by its sum with \(cL^t\) in \(X_0\), making the same change on
columns. This shear kills the constant \(V,Y_0\) block and gives
\(\Sigma+GL\) in the linear \(U,V\) block. The \(k\) indices of
\(U\) all require positive degree. At degree \(m+1\) exactly \(m\)
pairs lie inside \(U\), leaving one positive pair from \(U\) to
\(V\) since \(V\) is odd and has no constant edges to the complement.
The complement contributes \((-1)^{\binom s2}\) and the edge from
\(i\) to \(k+j\) within \(U,V\) has Pfaffian sign
\((-1)^{i+k+j+1}=(-1)^{i+j}\). Together with the normalization,
\(\binom r2+sk+\binom s2\equiv m\bmod2\). This gives (26).

Higher coefficients can depend on the extension. For the
[example \(n=124231\)](#exact-examples), \(a=(1,0),\,c=(0,1)\)
and \(\sigma(a,c)=1\). The extensions
\(\widetilde\sigma_\xi=\left(\begin{smallmatrix}\xi&1\\0&1\end{smallmatrix}\right)\)
give
\[
 P_{\sigma,\xi}(z)=\det(M+z\widetilde\sigma_\xi)-zH'_{12}N_{12}
                =2z+\xi z^2\quad\text{over }\mathbf F_3 .
\]
Thus even on an actual twist one cannot attach the entire polynomial
to the strict pairing without further choices.

**Open question (Sign at higher odd nullity).**
For \(k=2m+1\ge3\), is
\(\mathfrak c_n/3^{r+m+1}\equiv C_\sigma/u\bmod3\) when the digit
is nonzero? Equation (22) gives equality of the squares and settles
the zero digit. Here \(v_3(S_n)\ge r+k>r+m+1\), and (18) compares
only an earlier digit. At \(k=1\) the proposed equality is exactly
the open comparison after (10) by (24). The 472 tests of (18)
include no \(k=3\) cases.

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

### Exhaustive sign test through 310051

For every squarefree \(0<n\le310051\), \(n\equiv7\bmod12\),
of imaginary three-rank two, the product (14) equals \(R_n\).
The columns 0, 1, 2 count indices by product. For the two
outer rows (14) is a basis-independent expression even though (4)
does not define \(\rho_n\) there.

| \(\operatorname{rank} M\) | 0 | 1 | 2 | total |
|---:|---:|---:|---:|---:|
| 0 | 4 | 0 | 0 | 4 |
| 1 | 41 | 30 | 36 | 107 |
| 2 | 45 | 25 | 29 | 99 |

Exactly five of the 107 middle-row twists are off cancellation.
They include both signs with \(s_n=0\), so even the case where
the scalar gives no orientation has direct tests.

| \(n\) | \(\mathfrak c_n\) | \(S_n\bmod243\) | \(u\) | \(T_I\) | \(T_J\) | \(\mathcal P_n=R_n\) |
|---:|---:|---:|---:|---:|---:|---:|
| 124231 | 27 | 135 | 2 | 2 | 1 | 2 |
| 124771 | 27 | 189 | 2 | 0 | 1 | 0 |
| 130783 | −27 | 135 | 2 | 0 | 0 | 0 |
| 309091 | −27 | 162 | 1 | 2 | 2 | 2 |
| 310051 | 27 | 81 | 1 | 2 | 1 | 1 |

### Testing the moving digit

At three-rank three (18) holds for **all 247** squarefree
\(0<n\le120000000\) with \(n\equiv7\bmod12\) of that rank. Here the
columns count \(p_n\), and the row parameter is **nullity**.

| \(k\) | 0 | 1 | 2 | total |
|---:|---:|---:|---:|---:|
| 0 | 43 | 37 | 30 | 110 |
| 1 | 43 | 39 | 45 | 127 |
| 2 | 10 | 0 | 0 | 10 |
| 3 | 0 | 0 | 0 | 0 |

Among the 127 with \(k=1\), exactly 19 have \(v_3(\mathfrak c_n)=4\),
with digit counts \(8,2,9\) respectively. The ten with \(k=2\) test
only vanishing. To test the sign we include five further **selected**
three-rank-three indices where both kernel restrictions are nonzero.
They are the last five rows below, outside the exhaustive range.
All ten displayed rows satisfy
\(\mathfrak c_n-S_n\equiv81p_n\bmod243\).

| \(n\) | \(k\) | \(u\) | \(P(z)\bmod3\) | \(\mathfrak c_n\) | \(S_n\bmod243\) | \(p_n\) |
|---:|---:|---:|---:|---:|---:|---:|
| 3321607 | 1 | 1 | \(z\) | 0 | 162 | 1 |
| 3640387 | 0 | 1 | \(2+z\) | −27 | 135 | 1 |
| 4897363 | 0 | 2 | \(1+z\) | −27 | 54 | 2 |
| 45183043 | 1 | 2 | \(z\) | 162 | 0 | 2 |
| 81592963 | 1 | 1 | \(z\) | 81 | 0 | 1 |
| 324916951 | 2 | 1 | \(z\) | −162 | 0 | 1 |
| 375767083 | 2 | 2 | \(z\) | −81 | 0 | 2 |
| 395577283 | 2 | 2 | \(z\) | 162 | 0 | 2 |
| 412052659 | 2 | 2 | \(2z\) | −162 | 0 | 1 |
| 601172287 | 2 | 2 | \(2z\) | 81 | 0 | 1 |

For instance write \(h(B)=(B_{23},-B_{13},B_{12})\) for an alternating
three-by-three matrix. Then \([z]P=-h(H')M h(N)^t\).
At \(324916951\) the triples in the checker's order are
\[
\begin{split}
 X&=([-1223,38153,3],[2671,291539,3],[-131,280973,9]),\\
 Y&=([6187,853044,26],[14663,3550928,2],[6235,148628,54]).
\end{split}
\]
They give \(M=012/000/012\), \(h(H')=(0,0,1)\),
\(h(N)=(2,1,2)\). The last row of \(M\) pairs to \(2\) with
\(h(N)\), hence the signed digit is \(1\). Here \(\operatorname{adj}M=0\).
At \(3321607\) the difference is \(-162\equiv81\bmod243\).
The fixed \(R_n=0\) loses this digit. The two other \(k=1\)
rows test both signs with \(S_n\equiv0\bmod243\).

**Distinguishing the linear term.** Through rank three the polynomial
is at most linear. For rank four take the ten entries in
[Belabas, §5.1, p. 13](https://www.math.u-bordeaux.fr/~kbelabas/research/r3.pdf#page=13)
on this progression. We use the list for inputs only and certify
the groups again. All ten satisfy (18), now modulo \(729\).

| \(n\) | \(k\) | \(u\) | \(P(z)\bmod3\) | \(\mathfrak c_n\) | \(S_n\bmod729\) | \(p_n\) |
|---:|---:|---:|---:|---:|---:|---:|
| 1876623871 | 0 | 2 | \(1+2z\) | −81 | 405 | 1 |
| 2676277123 | 0 | 2 | \(2+z+2z^2\) | 324 | 567 | 2 |
| 4724490703 | 1 | 1 | \(0\) | −243 | 486 | 0 |
| 5252241199 | 0 | 2 | \(2+z+2z^2\) | −162 | 81 | 2 |
| 6127792087 | 0 | 1 | \(2+z+z^2\) | −81 | 405 | 1 |
| 6903777631 | 1 | 1 | \(z+z^2\) | 243 | 0 | 1 |
| 7993105123 | 0 | 1 | \(1+2z^2\) | −162 | 567 | 0 |
| 8417780779 | 0 | 1 | \(1+2z+z^2\) | 81 | 324 | 2 |
| 9552870967 | 0 | 2 | \(2+z\) | 81 | 324 | 2 |
| 9906365947 | 1 | 2 | \(z\) | 0 | 243 | 2 |

Replacing \([z]P\) by \(P(1)-P(0)\) fails on all six rows with
a quadratic term. In particular at \(2676277123\) the replacement
gives zero, whereas \(324-567=-243\equiv2\cdot243\bmod729\).
The \(6903777631\) row distinguishes them even at nullity one.
The two censuses and the selected examples give
\(210+247+5+10=472\) distinct tests. They do not prove (18).

## Replay and local checks

For the original four examples, interpolation and rank-two census
run from the repository root with PARI/GP 2.15.4. The [full replay](#rank-three-coverage-and-the-two-higher-digits)
also includes these checks.

~~~sh
gp -q -f -s 512M research/arithmetic/hecke-slice-profiles/replay/theta_higher_rank.gp </dev/null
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
  the polynomial \(-9D^{13}B_{14}(x/D)/14\) is checked
  coefficient by coefficient for \(3\)-integrality, using the
  denominator of the coefficient vector. For example its leading
  coefficient is \(-3/(14n)\). Tabulate its residues modulo \(2187=9\cdot243\)
  before dividing the sum by nine. The short sum gives \(b_2\).
  The digit \(R_n\) uses the divided difference, with its modular
  interpretation supplied by the theta theorem.
* For (12) the cubic field is generated by a root of
  \(f(T)=T^3-3A_0T-U\). Indeed for a cube root \(r_0\) of the
  radicand its roots \(\zeta^j r_0+\zeta^{-j}A_0/r_0\) have exactly
  the affine action in (11), by conjugating the radicand to its
  inverse times a cube. The checker uses certified cubic groups.
  At a completely split prime order the roots as in the norm test
  above. The difference of the character on primes 1 and 0 is
  \(a(\mathrm{Fr}_p)\) by (11), with the corresponding quadratic
  root \(h\) fixed by the ordered roots. Express the prime above
  three and, for the four examples, the codifferent as combinations
  of such differences modulo \(3\mathrm{Cl}(C_b)\). Each relation is
  checked in cyclic coordinates. No generation assertion is needed.
  For instance at \(4027\) the \(X\) difference at 17 suffices with
  coefficient 1, and the \(Y\) difference at 23 with coefficient 2.
  Both slope values are 1. Thus (14) gives \(-1\cdot2/2=2\).
* For the census, enumerate the genus series by multiplying the
  binary count by the unary series. Each binary variable has square
  at most \(310051/3\) by completing the square. The embedding
  count proves the sieve \(9\mid\mathcal H_n\) necessary, and
  certified imaginary quadratic groups decide the exact three-rank
  on every survivor. Only the first \(r\) cyclic coordinates carry
  three-parts in PARI's decreasing invariant factors. The bounded
  searches in `basis_rows` and `affine` need only give witnesses.
  A missing basis, failed local condition or missing ideal relation
  aborts the check. Independence is tested on split primes, the
  second \(Y\) class is always locally zero at three, and `corrected`
  checks the \(X\) slopes. For all 210 twists the checker compares
  the product with the direct Bernoulli and ternary counts, then
  separately with the interpolated genus series. All series products
  use integer polynomial arithmetic and reduction modulo three.
  The Sturm prefixes for (17) use the same exact counts.

Changing the first norm witness, a radical vector, a rational point or
removing the local correction caused the corresponding check to fail.
The extended checker also rejected reversing the split-prime difference,
using the different instead of its inverse, and reversing the product sign.

### Symbolic check of the derived coefficient

The following check uses the matching expansion from the existing
checker with independent indeterminates for every upper entry of
\(H',N\) and every entry of \(\widetilde\sigma\). In adapted bases
the bottom right \(k\)-square block of
\(\widetilde\sigma+H'MN\) is \(\Sigma+GL\). Run from the repository
root with PARI/GP 2.15.4.

~~~sh
{
  sed -n '/^pfaff(B)=/,/^};/p' research/arithmetic/hecke-slice-profiles/replay/theta_higher_rank.gp
  cat <<'GP'
alt(t,r)=my(A=matrix(r,r,i,j,if(i<j,eval(Str(t,i,j))))); A-A~;
cof(A)={
  my(k=matsize(A)[1]);
  vector(k,i,my(J=select(j->j!=i,[1..k])); (-1)^(i+1)*pfaff(vecextract(A,J,J)))
};
test(r,k)={
  my(s=r-k,d=(k+1)/2,J=[s+1..r],H=alt("hh",r),N=alt("nn",r));
  my(S=matrix(r,r,i,j,eval(Str("ss",i,j))),M=matdiagonal(vector(r,i,i<=s)),W=M+z*S);
  my(P=(-1)^(r*(r-1)/2)*pfaff(matconcat([z*H,W;-W~,N])));
  my(a=cof(vecextract(H,J,J)),c=cof(vecextract(N,J,J)));
  my(L=(-1)^(d-1)*a*vecextract(S+H*M*N,J,J)*c~);
  for(j=0,d,if(polcoef(P,j,z)!=if(j==d,L,0),error([r,k,j])))
};
iferr(for(r=1,6,forstep(k=1,r,2,test(r,k))),E,print(E);quit(1));
print("12 symbolic cases passed")
GP
} | gp -qf -s 512M
~~~

All twelve cases with \(1\le r\le6\) and odd \(1\le k\le r\)
passed over the integer polynomial ring. Reversing the sign of \(GL\)
failed at \((r,k)=(4,3)\), and dropping \((-1)^m\) failed at \((3,3)\).
This checks the algebra of (26) and the lower zeros in these sizes.
It supplies no arithmetic twist of mixed nullity three and does not
test the sign of the theta digit.

### Rank-three coverage and the two higher digits

For the full replay from the repository root use PARI/GP 2.15.4 and
GCC 13.3.0 with the [integer counter](hecke-slice-profiles/replay/theta_pfaffian.cpp).

~~~sh
mkdir -p .scratch
g++ -std=c++17 -O3 -Wall -Wextra research/arithmetic/hecke-slice-profiles/replay/theta_pfaffian.cpp -o .scratch/theta_pfaffian
THETA_PFAFFIAN=1 gp -qf -s 512M research/arithmetic/hecke-slice-profiles/replay/theta_higher_rank.gp </dev/null
~~~

1. For \(n=12i+7\), \(0\le i<10^7\), sum the binary counts for
   \(y^2+yz+z^2=3(i-j(j+1))+1\) divided by six, for \(j\ge0\)
   with \(j(j+1)\le i\). This is \(\mathcal H_n\) by pairing the
   two signs of \(x=2j+1\). Each binary variable has square at most
   \(4(3\cdot10^7-1)/3\), giving the bound 6324. For fixed \(y\)
   there are at most two \(z\), so even the sum of 3163 such
   counts fits signed 32-bit arithmetic.
2. There are 552447 indices with mass divisible by 27 before
   squarefree filtering. For squarefree indices this mass is \(H\).
   Three nontrivial three-primary factors imply that \(H/9\)
   annihilates the class group. Test prime forms above split primes
   through 73 to that power by composition and reduction. The
   reduced leading coefficient must be one for a principal class. Its
   norm form divided by ideal norm represents one, and
   \(|b|\le a\le c\) gives minimum \(a\) by comparison with
   \(a(x^2-|xy|+y^2)\). No generation assumption enters. On all
   1890 survivors check the discriminant, order and certified group,
   retaining exactly three invariant factors divisible by three.
3. For each of the 247 indices, seek triples with
   \((|A_0|,V)\le(14000,360)\), retrying with \((55000,1500)\).
   Use \((36000,630)\) for the five additional inputs and
   \((125000,1100)\) for rank four. Test odd \(A_0\), positive
   for \(Y\), and \(V>0\), a multiple of three for \(X\).
   Check squares by integer comparisons, including correction of
   any initial square root estimate. The bounds give
   \(|4A_0^3+DV^2|<8\cdot10^{16}\). GP checks the triples, bases,
   localization, ideal coordinates and affine characters as above.
   Any missing witness aborts. The extra inputs are literal lists
   in `higher_census`.
4. The faster theta count uses \(a=2x-z\) for \(Q_1\) and
   \(a=7x+b,\ b=2y+z\) for \(Q_2\). Thus
   \(7Q_2=a^2+27(b^2+7z^2)\), with \(b\equiv z\bmod2\),
   \(a\equiv b\bmod7\). Count absolute values with each admissible
   sign, counting zero once. For \(Q_2\) simultaneous negation of
   \(a,b\) allows fixing \(a\ge0\) with multiplicity two if positive.
5. For \(0\le i<n\), group \((i/n)\) by \(i\bmod2187\).
   At a prime index, the squares of \(1,\ldots,(n-1)/2\)
   exhaust the nonzero squares once, and their negatives are
   the nonsquares. For composite indices multiply prime Legendre
   tables and use \(((n-i)/n)=-(i/n)\). Since
   \(\chi_{3n}(i+jn)=\chi_{-3}(i+jn)(i/n)\), sum over \(j=0,1,2\)
   with \(-3D^{13}B_{14}(x/D)/14\), \(D=3n\). Its coefficient
   denominators are prime to three, so the histogram suffices.
   Divide by three to obtain the value modulo 729 and multiply
   by \(n^7\). The counter uses signed 64-bit arithmetic for the
   two sums and GP handles the polynomial exactly. Compare both
   computations with direct counts and the longer Bernoulli sum
   at \(3321607,3640387\).
6. `pf_test` computes the polynomial by recursive matchings,
   checks the constant and complementary-minor coefficients and
   tests the undivided congruence. It also checks (21), solves the
   two radical equations and compares with (4), or tests the two
   kernel restrictions, according to nullity. Separate negative
   controls reversing the upper block, omitting \(u^{-1}\), fixing
   the scale at 27 and reversing the nullity-two sign failed at
   \(3640387,4897363,3321607,324916951\), respectively.

These are internal exact checks. Independent replay and proof review
are pending.
