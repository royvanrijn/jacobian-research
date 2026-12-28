# The fourteenth Tate twist detects exponent nine

Let \(t<0\) be squarefree, \(t\equiv5\bmod12\), and set
\[
 E=E_t:\ y^2=x^3+16t^3,\quad K=\mathbf Q(\sqrt t),\quad
 d=-3t,\quad L=\mathbf Q(\sqrt d),\quad
 r(t)=\dim_{\mathbf F_3}\mathrm{Cl}(K)[3].
\]
Write \(S_m=\mathrm{Sel}_m(E/\mathbf Q)\),
\(D_m=\operatorname{im}(S_m\to S_3)\) for \(m\) a positive power of three
(the map on torsion coefficients is multiplication by \(m/3\)), and put
\[
 b_h=v_3(L(1-h,\chi_d)), \qquad A_h=K_{2h-2}(\mathcal O_L)[3^\infty]
 \quad (h\ge2\text{ even}).
\]

**Theorem (Exact exponent nine).** If \(r(t)=1\), then
\[
 \operatorname{rank}E(\mathbf Q)=0,\quad
 \Sha(E/\mathbf Q)[3^\infty]\simeq C_9\oplus C_9
 \quad\Longleftrightarrow\quad b_{14}=2.
 \tag{1}
\]
In fact \(S_3\) is a plane and the images are as follows.

| \(b_{14}\) | \(D_9\) | \(D_{27}\) | Consequence |
|---|---|---|---|
| 1 | 0 | 0 | Rank zero and three-primary group \(C_3^2\) |
| 2 | \(S_3\) | 0 | Rank zero and three-primary group \(C_9^2\) |
| at least 3 | \(S_3\) | \(S_3\) | Both directions lift through 27 |

No finiteness conjecture, rank converse or class-rank assumption on the
mirror is needed. The last row allows rational points. For example
\(t=-3559\) is in the second row, while \(-31,-1399\) are in the last.

The argument uses the [two residual lines](HECKE_THREE_PRIMARY_TWISTS.md#the-mixed-block-on-the-whole-progression)
and the [scalar quotient at 27](HECKE_GU_LI_TWISTS.md#what-replaces-a-line-at-27).
On a plane it suffices to lift one axis to nine and test it against
the other axis. The crucial point is that the **right kernel** of this
test uses reduction from 27 directly to three. Its size follows from
\(K_{26}\). At 81 the scalar test fails for every compatible Tate twist.

For a finite test, [equation (8)](#a-short-sum-for-the-exponent)
uses a single sum of Jacobi symbols with a linear weight.

## Scalar characters and their Selmer groups

Let \(\chi=\chi_t,\ \omega=\chi_{-3}\) and write \(\nu\) for the
three-adic cyclotomic character, so \(\chi_d=\chi\omega\).
Use the basis of \(E[3]=I\oplus J\) with
\[
 T=(0,-4t\sqrt t),\quad Q=(-4t,4t\sqrt d),\qquad
 I=\mathbf F_3(\chi),\quad J=\mathbf F_3(\chi_d).
\]
Choose the signs as in the
[stable line construction](HECKE_GU_LI_TWISTS.md#the-stable-line-and-the-mixed-block).
The [inert unit formula and its proof](HECKE_THREE_SELMER_DOUBLING.md#the-local-condition-at-three)
give \(S_3=X\oplus Y\) with \(X,Y\) the Selmer groups on \(I,J\),
respectively, both of dimension \(r(t)\). The conditions are unramified
off 3 at finite primes, and zero on \(I\), full on \(J\) at 3. Call the
first prescription strict. Neither sign has global or three-adic
invariants. In particular \(E(\mathbf Q)[3]=0\).

For \(m=3^j,\ j\ge1\), use the mutually Cartier dual modules
\[
 P_{m,h}=\mathbf Z/m(\chi_d\nu^{1-h}),\qquad
 R_{m,h}=\mathbf Z/m(\chi_d\nu^h).
\]
Give \(P\) the strict conditions and \(R\) their annihilators, full at
3 and unramified away from 3. At \(p\mid t\) the residual inertia sign
kills invariants on both lines and their duals, so local duality and
Euler characteristic give zero \(H^1\), also for successive extensions.
At other finite primes away from 3 use unramified local duality.
The strict sequences
\[
 0\longrightarrow I\longrightarrow P_{m,h}\longrightarrow
 P_{m/3,h}\longrightarrow0\qquad(j\ge2)                         \tag{2}
\]
are exact with local conditions. At 3 the kernel condition follows
from absence of quotient invariants. At unramified primes take Frobenius
coinvariants for surjectivity and restrict to inertia for the inverse
image. Real places contribute nothing at this odd prime.

**Lemma (Scalar reduction).** For every such \(h,m\) there are compatible identifications
\[
 \mathrm{Sel}(R_{m,h})\simeq A_h[m],\qquad |A_h|=3^{b_h}.
 \tag{3}
\]
For \(j\ge2\) the right kernel on \(Y\) for (2) is \((m/3)A_h[m]\subset A_h[3]\).
In particular \(A_h\) is cyclic for \(r(t)=1\), and this kernel is
then all of \(Y\) exactly when \(b_h\ge j\).

*Proof.* Restrict to \(L\) and take minus parts. The quadratic index is
invertible, and vanishing on inertia away from 3 can be tested after
restriction since the inertia index also divides two. Over \(L\)
the untwisted coefficients extend across all those primes. Thus
\[
 \mathrm{Sel}(R_{m,h})=
 H^1_{\rm et}(\mathcal O_L[1/3],\mathbf Z/m(h))^- .
\]
Write \(H^i_F=H^i_{\rm et}(\mathcal O_F[1/3],\mathbf Z_3(h))\)
for \(F=L,\mathbf Q\). By [Weibel VI, Theorems 8.2 and 8.7](sources/weibel-kbook-vi.pdf#page=47)
(the latter giving the special-value formula of [Wiles, Theorem 1.6](https://doi.org/10.2307/1971468)),
\(H^2_L\simeq A_h\), both groups in degrees 1 and 2 are finite, and
\[
 v_3(\zeta_F(1-h))=v_3(|H^2_F|)-v_3(|H^1_F|).
\]
Here both fields are totally real, 3 is odd and \(h\) is positive even.
The rational coefficient sequence gives
\(H^1_F=H^0(F,\mathbf Q_3/\mathbf Z_3(h))\) since rational invariants
vanish and \(H^1_F\) is finite. The cyclotomic image is full for both
fields since the unique quadratic subfield of the tower is imaginary.
Thus \(H^1_L=H^1_{\mathbf Q}\) is cyclic and all plus, with nonzero
three-torsion since \(h\) is even.

In the sequence
\[
 0\to H^1_F/m\to H^1_{\rm et}(\mathcal O_F[1/3],\mathbf Z/m(h))
    \xrightarrow{\partial_m}H^2_F[m]\to0
\]
take \(m=3\). The middle group over \(\mathbf Q\), equally the plus
part over \(L\) by the same inertia argument, consists of cubic
characters unramified off three. This is a line by
[ray reciprocity](sources/milne-cft403.pdf) (V, §§1, 3), since the
three-part of \((\mathbf Z/3^a)^\times\) is cyclic of order \(3^{a-1}\).
The left term exhausts that line. Hence \(H^2_{\mathbf Q}=0\) and
\((H^2_L)^+=0\). Dividing the two zeta formulas gives the order in (3).
Taking minus parts for every \(m\) gives the isomorphism, with
\(\partial_3(\bar z)=(m/3)\partial_m(z)\) by the coefficient sequences.
The dual of the kernel inclusion in (2) is exactly this reduction.
Apply [Morgan–Smith, Theorem 1.3](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=5)
to obtain the kernel assertion. Finally \(A_h[3]\simeq Y\).
\(\square\)

## Why the scalar tests the whole plane

Put \(P_m=P_{m,14}\). Modulo 27 we have \(\omega=\nu^9\), and
\[
 \alpha=\sqrt{\nu/\omega}\equiv1\bmod3,\qquad
 \alpha=\nu^{14},\qquad \chi_d\nu^{1-14}=\chi\alpha .
\]
Indeed \(28\equiv1-9\bmod18\). Modulo nine the exponent 14 reduces
to 2 modulo six. Thus \(P_9\) is the stable line in \(E[9]\) and
\(R_{27,14}\) has character \(\chi_d\nu^{14}\).

Here are the two naturality comparisons. For \(m=9,27\) use the
Kummer sequence \(E[3]\to E[m]\xrightarrow{3} E[m/3]\), with the
usual Kummer conditions. Write \(\langle\ ,\ \rangle\) for its
pairing on \(S_{m/3}\times S_3\), induced from Cassels–Tate by
[Morgan–Smith, Example 1.4 and (1.5)](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=5).
On equal levels this is alternating, since the elliptic polarization
comes from the rational origin. See [Milne, Arithmetic Duality Theorems,
I, §6, p. 81](sources/milne-arithmetic-duality-2006.pdf) or apply
Theorem 1.3(i) and the alternating Weil pairing at this odd prime.

* At nine, (2) maps to the Kummer sequence by the inclusions on
  \(I,P_9,I\). The Weil pairing identifies the restriction of a test
  in \(J\) with \(I^\vee\). Thus the mixed block on \(X\times Y\)
  is the pairing of (2), up to a choice of generator.
* At 27 take the inverse image \(B\) of \(P_9\) under multiplication
  by three. We have morphisms of exact sequences
  \[
  \begin{array}{ccccc}
   E[3]&\to&E[27]&\to&E[9]\\
   \Vert&&\uparrow&&\uparrow\\
   E[3]&\to&B&\to&P_9\\
   \downarrow&&\downarrow&&\Vert\\
   I&\to&P_{27}&\to&P_9 .
  \end{array}                                                    \tag{4}
  \]
  The left downward arrow kills \(J\). Under \(e_3\) its dual sends
  \(I^\vee\) onto \(J\). Thus for strict \(Z\in\mathrm{Sel}(P_9)\)
  and \(y\in Y\), the entry \(\langle Z,y\rangle\) using the image
  of \(Z\) in \(S_9\) is the bottom pairing against \(y\) under
  this identification.

For the module calculation work before twisting as in the
[Gu–Li calculation](HECKE_GU_LI_TWISTS.md#what-replaces-a-line-at-27).
Lift the untwisted \(Q\) compatibly to \(Q_m\) in the minus eigenspace
of complex conjugation, using the projector \((1-c)/2\) for conjugation
\(c\). Put \(T_m=j_0Q_m\), where \(j_0=1+2[\zeta_3]\),
\(j_0^2=-3\) and \(j_0Q=T\) on untwisted three-torsion. Thus \(T_m\)
is fixed by conjugation. Over \(\mathbf Q(\sqrt{-3})\), the action
commutes with \(j_0\) and is trivial modulo three. If
\(gQ_m=u_gQ_m+3v_gT_m\), applying \(j_0\) gives
\(gT_m=u_gT_m-9v_gQ_m\). Accounting for conjugation and twisting
gives the following matrix for all \(g\) in the basis \(T_m,Q_m\)
\[
 \chi(g)\begin{pmatrix}u_g&3v_g\\-9v_g&u_g\end{pmatrix}
 \begin{pmatrix}1&0\\0&\omega(g)\end{pmatrix},\qquad
 u_g^2+27v_g^2=\nu(g)/\omega(g),\qquad u_g\equiv1\bmod3 .          \tag{5}
\]
The determinant identity uses the Weil pairing. Hence \(u_g=\alpha(g)\)
through 27. In (4), \(B=\langle T_{27},9Q_{27}\rangle\), and killing
\(9Q_{27}=Q\) gives \(P_{27}\).

At 3 give \(B\) the image of \(H^1(\mathbf Q_3,J)\) from \(E[3]\).
The inverse image on \(E[3]\) is exactly its Kummer condition because
\(P_9\) has no local invariants. The image on \(P_9\) is zero. This
condition maps into the Kummer condition on \(E[27]\) and to zero on
\(P_{27}\). All other strict inclusions at 3 preserve conditions.
Away from 3 use unramified conditions throughout, by good reduction
off \(3t\) and the ramified sign argument at \(p\mid t\).
At 2 the untwisted model \(Y^2+Y=X^3\) is good and \(\chi\)
is unramified.
The coinvariant and inertia checks for (2) apply also to the middle
row. This verifies exactness and compatibility as required in
[Morgan–Smith, (1.9) and Theorem 1.3(ii)](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=4).

*Proof of (1).* Assume \(r(t)=1\) and choose generators \(x,y\) of
\(X,Y\). By (3), \(b_{14}\ge1\). If it is one, the first mixed
entry is nonzero, so the alternating form on the plane is
nondegenerate and \(D_9=0\). Otherwise the first mixed entry is
zero. Both diagonal blocks on lines vanish by alternation, so
\(D_9=S_3\) by the kernel theorem. Moreover the **left** kernel of
(2) at nine gives a strict lift \(Z\) of \(x\).
In fact \(\mathrm{Sel}(P_9)\) is cyclic of order nine generated by
\(Z\). Reduction onto \(X\) has kernel \(X\) by exactness of local
conditions and absence of global invariants, and \(3Z\) is the
inclusion of \(x\).

For \(v,w\in S_3\) choose nine-lifts and define
\[
 q(v,w)=\langle \widetilde v,w\rangle
       =3\langle\widetilde v,\widetilde w\rangle_{\rm CT},       \tag{6}
\]
where the last pairing is on their images in \(\Sha[9]\).
The kernel of \(S_9\to S_3\) is the image of \(S_3\) by Kummer
exactness. Changing the first lift therefore contributes the zero
first pairing. Thus \(q\) is bilinear and alternating, including
when some classes come from points. Its right kernel is \(D_{27}\)
by the top row of (4), since the first argument ranges over all
nine-lifts. Taking \(\widetilde x\) from \(Z\) in (4), the only
entry needed is
\[
 q(x,y)=0
 \quad\Longleftrightarrow\quad
 y\in9A_{14}[27]
 \quad\Longleftrightarrow\quad b_{14}\ge3 .
\]
Indeed \(Z\) generates the entire first argument of the bottom
pairing. There is no need to correct the test \(y\) by an \(X\)
component. This proves the two image columns.

If \(D_{3m}=0\), rational Kummer classes force rank zero because
they lift to every level. Then \(S_i=\Sha[i]\) at all three-power
levels, and an element of order \(3m\) would give a nonzero image
in \(S_3\), excluding all such and higher orders. If also \(D_m=S_3\),
the two cyclic factors must both have order \(m\), since their
\(m/3\) multiples fill \(\Sha[3]\). Apply this with \(m=3,9\).
Conversely rank zero and \(\Sha[3^\infty]=C_9^2\) give exactly
\(D_9=S_3,\ D_{27}=0\) by Kummer, proving (1). \(\square\)

Equivalently, on the whole progression the left side of (1) holds
exactly when \(K_{26}(\mathcal O_L)[3^\infty]\simeq C_9\). Either
side forces \(r(t)=1\), by Kummer or (3), respectively.

## A short sum for the exponent

The weight fourteen calculation needs only one change to the
[weight two sum](HECKE_THREE_PRIMARY_TWISTS.md).
Put \(n=-t\), \(\psi(b)=(b/n)\) (Jacobi symbol),
\(H=|\mathrm{Cl}(K)|\) and \(B=L(-1,\chi_d)\).

**Corollary (A shift by three).** On the whole progression
\[
 L(-13,\chi_d)\equiv4B-6H\pmod{27}.                              \tag{7}
\]
When \(r(t)=1\), the rank and group in (1) are therefore equivalent to
\[
 \boxed{\quad\sum_{1\le b<n/3}(n-3-6b)\psi(b)
              \equiv 9\ \text{or}\ -9\pmod{27}.\quad}            \tag{8}
\]

*Proof.* Write \(a=1+3k,\ 0\le k<n\). The two terms indexed by
\(a,d-a\) in the Bernoulli formula below are equal, and
\(\chi_d(a)=\psi(a)\) by reciprocity. Also \(\sum_k\psi(a)=0\).
Thus the coefficient of \(\psi(a)\) in \(nL(-13,\chi_d)\), after
subtracting a constant, is
\[
 -\frac{d^{14}}{21}\bigl(B_{14}(a/d)-B_{14}(1/d)\bigr)
 \equiv-\frac{(a^{14}-1)-7d(a^{13}-1)+
                  (91/6)d^2(a^{12}-1)}{21}\pmod{27}.
\]
Indeed the \(d^4\) term before division is
\(-1001d^4(a^{10}-1)/30\), divisible by 81. In degrees
\(6,8,10,12,14\) the Bernoulli numbers have denominators
\(42,30,66,2730,6\), so those terms also vanish. The remaining
odd Bernoulli numbers beyond the first are zero. Expanding the
right side at \(a=1+3k\) gives
\[
 (-2+39n-234n^2)k-39k^2-468k^3
 \equiv (3n+7)k-12k^2\pmod{27}
\]
using \(k^3\equiv k\bmod3\) and \(n\equiv1\bmod3\).
For \(nB\) the corresponding coefficient is exactly
\((3n-2)k-3k^2\). Subtracting four times this leaves \(6k\bmod27\).

Set \(T=\sum_{i=1}^{n}i\psi(i)\), \(S=\sum_{1\le i<n/3}\psi(i)\).
Here \(\psi(3)=-1\), \(\psi(-1)=-1\). Permuting the residues in
\(T\) by tripling gives \(T=-3T-2nS\), since the middle third
sums to zero and the last third to \(-S\). With \(m=(n-1)/3\),
\(\psi(1+3k)=-\psi(k-m)\), so replacing \(k\) by \(i+m\bmod n\)
gives
\[
 \sum_k k\psi(1+3k)=-T+n\sum_{i=n-m}^{n-1}\psi(i)=-T-nS=T .
\]
Finally \(-T/n=L(0,\chi_t)=H\). To check the normalization,
\(\chi_t=\psi\) and the first equality follows from \(B_1(x)=x-1/2\).
Each ideal class contributes \(-1/2\) to \(\zeta_K(0)\). Indeed for
an integral ideal \(\mathfrak a\) in the inverse class its partial zeta
is \(N(\mathfrak a)^s\sum_{0\ne z\in\mathfrak a}|z|^{-2s}/2\) since
there are just two units. The lattice sum has value \(-1\) at zero.
After multiplication by \(\pi^{-s}\Gamma(s)\) its Mellin integrand
with measure \(u^{s-1}du\) is
\(\sum_{z\in\mathfrak a}e^{-\pi u|z|^2}-1\), exponentially small at
infinity and \(c/u-1+O(e^{-\eta/u})\) at zero by Poisson summation
for some \(c,\eta>0\). The residue at zero is \(-1\). Dividing
\(\zeta_K(0)\) by \(\zeta(0)=-1/2\) gives the assertion.

This proves (7) and \(S=2H\). To recover the short formula for
\(B\), put \(U=\sum_{1\le i<n/3}i\psi(i)\). In the same replacement
of \(k\) by \(i+m\bmod n\), the quadratic moment becomes
\[
 \sum_k k^2\psi(1+3k)
 =-(n+2m)T+2nU-n(n+2m)S=(n+2m)T+2nU .
\]
Indeed \(\sum_i i^2\psi(i)=nT\) by reflection, and the wrap at
\(i=n-m\) contributes the terms in \(U,S\) by writing \(i=n-b\).
Substitution in the coefficient formula for \(nB\) gives
\(B=-2T-6U=nS-6U\). Thus the sum in (8) equals \(B-6H\).
When \(r(t)=1\), \(3\mid H\), so divisibility by nine
of either \(B-6H\) or \(4B-6H\) forces \(9\mid B\). Then the
two agree modulo 27, proving (8). \(\square\)

For \(n=31,1399,3559\) the shifted sums are respectively
\(-54,-10854,-44082\). Only the last has valuation two.

## The break at 81

**Proposition (Failure of scalar continuation).** At \(t=-1399\)
every residual class lifts to 81, yet for every positive even
\(h\equiv14\bmod18\) one has \(b_h=3\). Thus even among all Tate
characters extending the dual at 27, none gives the analogous exact
exponent-27 test on this progression. More generally there is no
fixed positive even \(h\) for which \(D_{81}=S_3\) is equivalent to
\(b_h\ge4\) for all these \(t\) with \(r(t)=1\).

*Proof.* First consider the module in (5) at 81. In the inverse
image of \(P_9\) under multiplication by nine the generators are
\(T_{81},9Q_{81}\). The second now contributes
\(27\chi(g)\omega(g)v_g T_{81}\) to the first coordinate. This is
nonzero for a Frobenius lift at 7. Indeed before twisting the curve
has nine points modulo 7 (the cubes are \(0,\pm1\)), so the trace
is \(-1\), \(2u_g=-1\) and \(27v_g^2=7-1/4\bmod81\). This
calculation precedes twisting even if \(7\mid t\).
Complex conjugation has opposite eigenvalues on the two generators,
so any equivariant cyclic quotient of order 81 would kill the second
and send the first to a generator. The displayed term precludes this.
Also \(u_g^2\) now differs from \(\nu(g)/\omega(g)\) at that element.
Thus the term lost by projecting to the first coordinate contributes
at the precision of the next obstruction.

To show a discrepancy in the actual lifting problem, use (3).
For \(r(t)=1\), \(\min(j,b_h)\) depends only on \(h\bmod 2\cdot3^{j-1}\),
since it is the base-three logarithm of the order of the same
finite-coefficient Selmer group. At 81 the square root itself is
still \(\nu^{14}\), since \(\omega=\nu^{27}\) and
\(28\equiv1-27\bmod54\). All even weights extending the dual
character at 27 are \(14,32,50\bmod54\). In fact these exhaust
the lifts with the same inertia away from 3, even among rank-one
characters over \(\mathbf Z/81\). The ratio to \(\chi_d\nu^{14}\)
takes values in \(1+27\mathbf Z/81\) and is unramified off three.
By the same ray calculation it is a power of \(\nu^{18}\).

Here are the exact inputs. The column headed \(\mathrm{Cl}(K)\)
gives the entire class group. All three are cyclic of three-rank one.

| \(t\) | \(\mathrm{Cl}(K)\) | \(L(-1,\chi_d)\) | \(L(-13,\chi_d)\bmod81\) | \(b_{14}\) | \(b_{32}\) | \(b_{50}\) |
|---:|---|---:|---:|---:|---:|---:|
| \(-31\) | \(C_3\) | \(-36\) | 27 | 3 | 6 | 3 |
| \(-1399\) | \(C_{27}\) | \(-10692\) | 54 | 3 | 3 | 3 |
| \(-3559\) | \(C_{45}\) | \(-43812\) | 9 | 2 | 2 | 2 |

On the first two curves the following pairs \(U,V\) give bases
modulo three, with the indicated reductions after multiplication by
\(c=\#E(\mathbf F_p)/9\).

| \(t\) | \(U\) | \(V\) | \(p\) | \(c\) | \(cU,cV\bmod p\) |
|---:|---|---|---:|---:|---|
| \(-31\) | \((248,3844)\) | \((3472/9,203732/27)\) | 7 | 1 | \((3,1),(0,3)\) |
| \(-1399\) | \((2070520/441,2262524356/9261)\) | \((150687689/2500,1849580388613/125000)\) | 79 | 7 | \((0,4),(75,30)\) |

Indeed these are good primes and the displayed multiples have order
three and distinct abscissae. They generate the subgroup of order nine,
which is the entire three-part, so multiplication by \(3c\) kills
the finite group. Any rational relation modulo three would therefore give
a relation on these two independent multiples after reduction. The rank bound from \(S_3\) is two and there is no
rational three-torsion. Both curves therefore have rank two, trivial
three-primary \(\Sha\) and \(D_m=S_3\) for every \(m\).
In particular at \(-1399\) the image from 81 on the scalar side
is zero for all three compatible weights, while the elliptic
image is the full plane.

Even allowing incompatible weights cannot give one uniform
full-image test. At \(-31\) the values of \(b_h\) at \(h=2,4,6,8\)
are \(2,1,1,2\). Applying the truncated dependence first modulo
six and then modulo 18 shows that \(b_h\ge3\) requires
\(h\equiv14\bmod18\). Now use \(-1399\). \(\square\)

This obstruction concerns the single Tate twist with the stated
local conditions. It leaves open formulas incorporating other data.

## Exact replay

From the repository root with PARI/GP 2.15.4 run the
[checker](hecke-slice-profiles/replay/tate_fourteen_twists.gp).

~~~sh
gp -q -f -s 64M research/arithmetic/hecke-slice-profiles/replay/tate_fourteen_twists.gp </dev/null
~~~

It certifies the class groups, checks the rational point equations
and finite group calculations, and evaluates in rational arithmetic
\[
 L(1-h,\chi_d)=-\frac{d^{h-1}}{h}
     \sum_{a=1}^d\left(\frac d a\right) B_h(a/d).
\]
Here \(B_h(x)\) is the Bernoulli polynomial. Grouping by residue
classes gives the Hurwitz zeta formula, equivalently obtained by
expanding \(e^{-az}/(1-e^{-dz})\) at zero in the Mellin integral.
It checks (7) and both finite sums for the three displayed inputs.
For \(h=2\) it uses the
[short sum](HECKE_THREE_PRIMARY_TWISTS.md). It requires no analytic
rank or conjectural order of \(\Sha\). This is an internal check of
the examples. The uniform conclusions use the written proof above.
