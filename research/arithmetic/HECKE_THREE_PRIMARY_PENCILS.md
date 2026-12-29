# The determinant character of the mixed pencil

For squarefree \(t<0,\ t\equiv5\bmod12\), the determinant construction
separates the [mixed Cassels–Tate entry](HECKE_THREE_PRIMARY_TWISTS.md#the-mixed-block-on-the-whole-progression)
into a character at three and a Frobenius sum at the divisors of one
integer. In the notation of (3) there, the character at three measures
\[
             R=C-D,\qquad M=C+D=2C-R.                         \tag{20}
\]
We prove cancellation for \(R\), also with any fixed finite part of
\(C\) added. This gives lower density **at least \(1/6\)** for a cyclic
three-class group at the first cyclotomic layer together with base
three-rank one and trivial three-class group on the doubled real mirror.
The action on the cyclic group still matters.
[Positive density for the simultaneous Sha conclusion](#the-cyclic-population)
remains open.

The model is Bhargava's [December 17 preprint, 2612.03646v1](https://hexagonmath.org/pdf/2612.03646v1),
especially Lemma 7, (22), (28)–(33) and §§11–13. In Theorem 10 the
character is evaluated on the codifferent of a cubic order. Both input
classes in (22) have the same quadratic sign. Here their product has
cyclotomic sign. The constant term takes values in \(\mu_3\) and the
pencil group is split. We use the integral orbits and averaging estimates
of [Bhargava, 2612.02815v1](sources/bhargava-ternary-cubic-2612.02815v1.pdf),
called **B** below. The modification of the test in B is proved below.
Neither the codifferent asymptotic nor the [real multiplier average](QUADRATIC_UNITARY_AVERAGE.md)
estimates the full phase in (20).

## The cochain and the local character

Use \(w^2=t,\ K=\mathbf Q(w),\ L=\mathbf Q(\sqrt{-3t})\),
\(\chi=\chi_t,\ \omega=\chi_{-3}\) and the [pairing conventions](HECKE_GU_LI_TWISTS.md#pairing-conventions-and-the-basis)
of arithmetic Frobenius and units of \(-1/3\).
Let \(
u\) be the cyclotomic character modulo nine and fix a primitive
cube root \(\zeta\). Put \(I=\mathbf F_3(\chi),\ J=\mathbf F_3(\chi\omega)\), with
\(I\otimes J=\mu_3\) using \(\zeta\). Let \(x\in X\setminus0\)
be an unramified cubic character of \(K\), viewed in \(H^1(\mathbf Q,I)\),
and \(y\in Y\setminus0\) a virtual unit of \(K\) in \(H^1(\mathbf Q,J)\).
Here \(X,Y\) denote the two Selmer spaces of (3). Write
\[
        \nu/\omega=1+3\kappa\bmod9,\qquad
        \kappa_p(a)=\kappa(\operatorname{rec}_p(a)).
\]
Thus \(\kappa\) is additive, unramified off three, and
\(\kappa_3(4)=-1\) by reciprocity. Brackets denote a Kummer class.

**Proposition (Mixed pencil).**
On B's integral marked pencils, oriented as below, there is a cochain
\(\tau\in C^1(\mathbf Q,\mu_3)\) such that
\[
 d\tau=x\cup y,\qquad
 [\tau_3]=[q_3],\qquad R=-\kappa_3(q_3).                        \tag{21}
\]
Number the unique rational letter at three by zero, so \(x_3=0\)
as a cocycle. On local pencils with the same invariants the function
\(\mathcal R=-\kappa_3(q_3)\) satisfies
\[
       \mathcal R(h\mathbf Z h^{-1})-\mathcal R(\mathbf Z)
                     =\kappa_3(\det h),\qquad
                     h\in\mathrm{PGL}_3(\mathbf Q_3).           \tag{22}
\]
Consequently the full phase on integral pencils is the product of
\(\xi^{-\mathcal R}\) and \(\xi^{2x(\mathfrak b)}\), where
\(\xi=\exp(2\pi i/3)\) and \(\mathfrak b^3=(\beta)\) for the mark.
The second factor is invariant under conjugation. Equation (22) concerns
the local test, before requiring one global integral representative.

### Descent in the embedding basis

Use B, Proposition 8, Lemma 9 and Proposition 10. Denote the level by
\(l>0\) to avoid the correcting element \(c\) in (3). The pair
\(\mathbf Z=(Z_1,Z_2)\) has
\[
 F=l\det(zZ_1+z'Z_2),\quad \operatorname{disc}F=t,\quad
 U=-l^2\operatorname{Tr}(Z_1^2 Z_2^2),\quad V=-l^3\det[Z_1,Z_2],
 \quad \beta=(V+lw)/2,\quad N\beta=U^3.
\]
We take \(F\) irreducible, \(\beta=b z_0^3\) for the representative
\(b\) of \(y\) and a primitive mark \(z_0\) in the inverse ideal of
(3). Thus \(U=N\mathfrak b>0\) and \(x(\mathfrak b)=C\) by principality
of the change. The cubic field of \(F\) gives the line of \(x\).

In the cubic algebra use B §4.3's basis \(1,\theta,\eta\) and
embedding matrix \(B_0\) with rows ordered to give \(\det B_0=-w\).
Write \(d_1,d_2\) for the columns of embeddings of the two trace-zero
multipliers there. Then \(d_1\times d_2=(1,1,1)^t/w\) and
\(t N(zd_1+z'd_2)=F\), interpreting the norm as the product of
coordinates. These descriptions also follow from Lemma 7 of the
December 17 paper. In particular with leading coefficient \(a\ne0\)
and \(F=a\prod_j(z+\rho_j z')\) they are
\(-1/f'(\rho_j),-\rho_j/f'(\rho_j)\), for \(f(T)=a\prod_j(T-\rho_j)\).
Write the action on the three letters as
\(\pi_\sigma j=\chi_\sigma j+x_\sigma\). This fixes the orientation
of \(x\) by restriction to \(G_K\).

The columns are intrinsic with this orientation. Indeed the three
distinct projective linear factors have a unique relation up to scale.
Requiring their sum to be zero, their cross product as above and their
product \(F/t\) fixes their scales uniquely for this order. A cyclic
relabelling translates the letters. Determinant-one substitution
transforms the two columns by that substitution. A substitution of
determinant minus one requires reversing the ordering to restore the
cross product, hence negates the character on \(G_K\). In the count
with \(\beta\) held fixed the two binary orientations therefore supply
the two choices of \(x\). Changing the sign of \(w\) reverses both
classes simultaneously.

Choose \(u^3=\beta,\ v=U/u\), so \(v^3=\bar\beta\), and define \(y_\sigma\)
by
\[
 \sigma u=\zeta^{\chi_\sigma y_\sigma}
       \begin{cases}u&\chi_\sigma=1,\\v&\chi_\sigma=-1.\end{cases}
\]
This gives the cocycle of sign \(\chi\omega\) with the required Kummer
restriction. Define \(P^0\) by zero diagonal and
\[
          P^0_{j,j+1}=u/w,\qquad P^0_{j+1,j}=-v/w
               \quad(j\bmod3),\qquad
          Z_i^0=\operatorname{diag}(d_i)(P^0)^{-1}.
\]
Indeed \(\det P^0=l/t\). The forward and reverse products after scaling
by \(w,-w\) are \(\beta,\bar\beta\) and the opposite products after
scaling are \(U\). Thus this is a geometric representative by B §4.3.
Choose \(g\) with \(\mathbf Z=g\mathbf Z^0g^{-1},\ \det g=-w\).
It is unique up to \(\mu_3\) by B, Lemma 9.

Let \(\Pi_\sigma e_j=e_{\pi_\sigma j}\),
\(D_0 e_j=\zeta^j e_j\), \(Q_\sigma=D_0^{y_\sigma}\Pi_\sigma\).
On the edge \(j,j+1\), conjugating \(P^0\) by \(Q_\sigma^{-1}\)
selects the forward or reverse entry according to \(\chi_\sigma\)
and multiplies it by \(\zeta^{\chi_\sigma y_\sigma}\).
The diagonal matrices just permute. Hence
\[
 \sigma\mathbf Z^0=Q_\sigma^{-1}\mathbf Z^0 Q_\sigma,\qquad
 Q_\sigma\,\sigma Q_\rho
       =\zeta^{-x_\sigma\chi_\sigma\omega_\sigma y_\rho}Q_{\sigma\rho}.
\]
For the second identity conjugate \(D_0^{\omega_\sigma y_\rho}\)
by \(\Pi_\sigma\). Since \(\det Q_\sigma=\chi_\sigma\),
\[
             g^{-1}\sigma g=\zeta^{\tau_\sigma}Q_\sigma .
\]
Multiplication gives \(d\tau=x\cup y\), with the \(\omega\)-action
on the values of \(\tau\). Equivalently \(\tau_\sigma+j y_\sigma\)
is a cocycle in \(\mu_3^{\{\text{letters}\}}\) in exponent notation,
by substitution of \(\pi_\sigma^{-1}j\). This is the twisted version
of (22) of the December 17 paper. Replacing \(g\) by
\((\det h)^{-1/3}hg\) subtracts the Kummer cocycle of \(\det h\)
from \(\tau\), up to a coboundary. This works over every completion
and is independent of the scalar used to represent \(h\).

### Integrality and the sign of the pairing

At each finite prime, the integral normal form in the proof of B,
Proposition 10, writes our pair as
\[
  Z_i=h B_0^t \operatorname{diag}(d_i)P_{\rm emb}^{-1}
                   (h B_0^t)^{-1},\qquad h\in\mathrm{GL}_3(\mathbf Z_p).
\]
Here \(P_{\rm emb}\) is the map from the source to the trace-dual target
in embedding coordinates. One can first change the binary variables
integrally with determinant one to use that proof. The transformed
columns agree by the uniqueness above. The integral basis changes on
source and target are allowed separately since the source change cancels
in the ratio of the two maps. Set
\[
 a_j=w(P_{\rm emb})_{j,j+1}.
\]
Their product is \(\beta\). They all have the valuation of \(u\)
at the chosen place of the splitting field. This uses the equal-ideal
assertion on pp. 15–16 of B, including the case of ramification with
three scaled valuations equal to one. Solve \(r_j/r_{j+1}=a_j/u\)
and normalize \(\prod r_j=(\det h)^{-1}\). Then all \(r_j\) are units,
\(P_{\rm emb}=\operatorname{diag}(r_j)P^0\operatorname{diag}(r_j)^{-1}\)
by the opposite products, and we may use
\[
      g=h B_0^t\operatorname{diag}(r_j),\qquad
      r_j^3=\frac{a_j}{a_{j-1}\det h}.                           \tag{23}
\]

For \(p\ne3\) restrict to a completion of \(K\) above \(p\). The cubic
splitting field is unramified there, by fundamental discriminant.
Both \(x,y\) are unramified on this subgroup, including as cocycles
since the module actions are unramified. The right sides of (23) are
units in an unramified extension, hence so are their cube roots in a
possibly larger unramified extension. The matrix \(g\) is therefore
inertia-fixed and \(\tau\) is unramified on this subgroup. We needed
no squarefree condition on \(l\).

At three the local algebra is \(\mathbf Q_3\times K_3\) since three
is inert in \(K\). With the rational letter numbered zero, \(Q_\sigma\)
fixes \(e_0\) locally. Thus \(g e_0\) is a scalar times a rational
vector, and the cube of any nonzero coordinate represents \(q_3\)
modulo rational local cubes. Equivalently
\[
                          q_3=r_0^3=a_0/(a_2\det h).
\]
Here \(h B_0^t e_0\) is rational over \(\mathbf Q_3\). This description
is unchanged by the choice of \(u\), since a change by \(\zeta^k\) amounts to a diagonal
basis change fixing \(e_0\) with determinant one. It is also unchanged by
determinant-one substitution, as the same \(g\) works. Reversing \(w\)
and interchanging \(u,v\) reverses the numbering with zero fixed,
so it leaves the class unchanged. These observations give (22) and
make the test intrinsic. In particular for \(3\nmid l\) and fixed
inert discriminant type this is a fixed congruence test on integral
pairs. Indeed on a neighborhood one can choose a nonzero leading
coefficient, the three distinct roots continuously in a fixed unramified
extension, and \(u\) continuously in a finite extension. The conjugator
is obtained by solving linear intertwining equations of kernel dimension
one and normalizing the determinant. Taking a nonzero coordinate above
gives a locally constant cube class. The primitive integral locus with
\(l\) a unit and discriminant a nonsquare unit is compact and \(U\)
never vanishes there, by the norm equation. Finitely many neighborhoods
suffice.

To identify the pairing, take the difference of the extensions with
characters \(\chi\nu/\omega\) and \(\chi\) in the
[proof of (3)](HECKE_GU_LI_TWISTS.md#the-stable-line-and-the-mixed-block).
Their individual pairings in the stated units are \(D/2,C/2\), the
division coming from quadratic restriction. Their difference is
\((D-C)/2=C-D\) in \(\mathbf F_3\). On pairs of lifts with common
reduction the map \((a,b)\mapsto((a-b)/3,\bar b)\) realizes the
difference extension as
\[
       (u',v')\longmapsto
          \chi_\sigma(u'+\kappa_\sigma v',v').
\]
The local conditions are unramified off three and zero at three.
They agree under this Baer difference by exactness of the conditions
on the two lifts, or directly by taking Frobenius coinvariants at
unramified places and using the sign at the remaining primes off three.

In [Morgan–Smith, Definition 3.2 and Proposition 4.4](sources/morgan-smith-cassels-tate-2103.08530v3.pdf#page=11)
take the cochain lift \((0,x)\). Its differential in the kernel is
\(\kappa\cup x\), so use \(-\kappa\cup\tau\) for the correction
cochain, with differential \(\kappa\cup x\cup y\).
At \(p\ne3\) after the above restriction an unramified local lift can
be chosen and the local two-cocycle is unramified, hence zero in
cohomology by cohomological dimension one. To see this also at a
ramified sign prime, choose a local lift representing the zero class
there and matching \(x\) by a coboundary. Its restriction is unramified.
Restriction multiplies local invariants by a degree dividing two. At
infinity there is no contribution. At three choose the zero lift. The
local term is now **plus** \(\kappa\cup\tau_3\), with invariant
\(\kappa_3(q_3)/3\) by character-first reciprocity
([Milne, III.3.6–7](sources/milne-cft403.pdf)).
In units of \(-1/3\) this proves (21). \(\square\)

### A sign check at discriminant minus 31

Take \(l=1,\ f(T)=T^3+T-1\), in the power basis, and put
\[
 M_1=\begin{pmatrix}0&0&-1\\0&-1&0\\-1&0&1\end{pmatrix},\quad
 M_2=\begin{pmatrix}0&-1&0\\-1&0&1\\0&1&-1\end{pmatrix},\quad
 P=\begin{pmatrix}-1&-1&1\\1&0&0\\0&1&0\end{pmatrix}.
\]
The first two matrices are the trace forms of the two multipliers
above (trace against \(1/f'\) extracts the quadratic coefficient).
Direct multiplication gives \(\det P=1\), a traceless isotropic pair
\(Z_i=M_iP^{-1}\), \(F=z^3+z(z')^2+(z')^3,\ U=2,\ V=1\).
Here \(h=1\). Modulo nine the ordered roots are
\(2,-1-w,-1+w\), giving \(\det B_0=-w\bmod9\).
In \(B_0^{-t}P B_0^{-1}\) the \(01,20\) entries are
\(3+4w,6+2w\) modulo nine. Thus \(q_3=2\bmod9\),
\(\kappa_3(2)=1\) and \(R=-1\).

At the prime of \((1+w)/2\) above two, \(w=-1\bmod4\). For any
first root \(\rho\), the next is \((-\rho+w/f'(\rho))/2\) by the
Vandermonde sign. It reduces to \(\rho^2\) since
\(-\rho-1/f'(\rho)=2\rho^2\bmod4\) using \(f(\rho)=0\).
Thus arithmetic Frobenius translates by one and \(C=1\).
Equation (20) gives \(M=0\), agreeing with the
[separate ideal calculation](HECKE_THREE_PRIMARY_TWISTS.md#what-the-local-data-at-three-determine).
In particular replacing \(M\) by the determinant alone would change
even its zero set.

## Cancellation for the difference

In uniform means \(\mathbf E_X\) over the progression through \(|t|\le X\)
write \(H=|X(t)|=|Y(t)|\) for the common summand size, displaying the
dependence on the twist to distinguish the first space from the cutoff.
Use the [three rows of (19)](HECKE_THREE_PRIMARY_TWISTS.md#a-one-sided-coefficient-estimate).
Write \(Y_i^\circ\) for nonzero \(y\), taking all for \(i=*\),
those nontrivial at three for \(i=0\), those trivial there for \(i=1\).
Thus \(|Y_i^\circ|=2w_i,\ \lim\mathbf E_X w_i=\mu_i=1/2,1/3,1/6\),
respectively. Let \(k_i\) count lines of \(Y_i^\circ\) killed by
\(R(x,-)\) for every \(x\).

**Theorem (Determinant average).**
For all three rows,
\[
 \lim_{X\to\infty}\mathbf E_X
       \sum_{x\ne0,\ y\in Y_i^\circ}\xi^{R(x,y)}=0,\qquad
 \lim_{X\to\infty}\mathbf E_X H k_i=\mu_i.                        \tag{24}
\]
In particular, on pairs of lines of total mean \(3\mu_i/2\), the
zero entries of \(R\) have mean \(\mu_i/2\). These counts include
all three-ranks.

*Proof.* First take B §16.1's nonnegative smooth weights at fixed
mark scale \(A\) (called \(R\) there), and write \(B_*^4\) for the
discriminant scale. Restrict to \(3\nmid l\). At three impose the
inert discriminant test and, where needed, the cube test on \(\beta\).
This is a fixed test since \(U\) is a unit and a unit in the unramified
quadratic ring is a cube precisely when its eighth power is one
modulo nine. The test is independent of the sign choice for \(w\).
Include the progression at two. Use \(\xi^{\mathcal R}\) as the
extra weight. We explain why the weighted marked sum is \(o(B_*^4)\).
B, Theorem 6 as stated only allows finite tests on \(l,F\).

**Fixed-level averaging.** First impose fundamentality at a fixed
finite set containing two and three, and B §3's two auxiliary
splitting tests away from it. Use the same real plane function (38)
of B §11.1. The finite weight is unchanged by integral projective
conjugation since \(\det h=\pm1\) for integral global representatives.
It is invariant under integral determinant-one changes of the two
variables. Thus the unfolding of (38) still applies. In the finite
sum over B's graph lattices, pull the tests back by their shears to
the standard lattice. At three the shear is integral invertible,
so the pullbacks have uniformly bounded level by (23). At the other
primes this is the polynomial identity of B §6.3 for \(l\det\)
after shearing.

Here one must allow for a possible difference between the stabilizers
of the lattice and of the test. On one orbit of the finite family
under \(\mathrm{PGL}_3(\mathbf Z)\), the integral is over the real
group modulo the **integral** stabilizer, with multiplicity the size
of the finite orbit, using probability measure. The finite function
is transported by integral conjugation. For a fixed shear \(n\),
the resulting integrand is also the pullback of a congruence theta
function at \(hn\Gamma(N)\) as in B §6.3, where \(N\) is fixed.
Indeed the test on the original pair before \(h\) is evaluated after
\(n\), and \(\Gamma(N)\) acts trivially on the original residues.
The integral stabilizer and the stabilizer of \(n\Gamma(N)\) have
a common finite-index subgroup. The subgroup of the former acting
trivially on the lattice modulo \(N\) lies in the latter (use the
spin lift of B §6.1), and both have finite covolume by B, Lemma 12.
Averaging on this common cover gives exactly the closed-orbit
probability average. No invariance under arbitrary rational changes
of the finite basis is needed.

Now apply B (20) and §§6.2–3. The finitely many residue tests give
bounded smooth families after truncation. For example take height
cutoff \(C_*^\epsilon\) on \(C_*<l\le2C_*\), with \(\epsilon>0\)
small enough for the Sobolev loss in §6.3. On the compact part the
probability error is uniformly \(o(1)\). The Haar tail tends to zero
by domination by the unweighted plane sum of §6.2. The absolute
closed-orbit tail summed over the graph family is \(o(B_*^4)\) by
B §7 and §11.2, since the auxiliary tests force irreducibility and
nonsquare discriminant. There are \(O_A(B_*^4)\) lattices in all,
with \(l\asymp_A B_*\), just as for (38).

For **each** lattice the Haar term vanishes. By B §6.2 it contains
the residue integral of the weighted primitive pair test at three.
Undo the integral shear at three. Conjugation by
\(\operatorname{diag}(4,1,1)\) preserves the standard lattice,
primitivity, residue measure and every invariant test there, and
multiplies the weight by \(\xi^{-1}\) by (22).
This proves vanishing without a main term summation over \(l\).
In particular no growing congruence cover at three is involved.

**Removing restrictions.** The auxiliary tests may require a prime
of type \(3\) in one finite set and a prime of type \(12\) in another,
by inclusion-exclusion. The omitted irreducible nonsquare count tends
to zero after normalization as those sets grow, by the unsigned
comparison in B §11.3. This bounds the absolute loss here as well.
Next let the fundamentality cutoff \(P\) tend to infinity. For fixed
\(A\), B, Corollary 7 discards \(p^2\mid l\) for some \(p>P\)
at cost \(O_A(B_*^4/P)+o_A(B_*^4)\). B, Theorem 26 then bounds
the remaining nonfundamental terms by \(O_A(B_*^4/P)\), since the
real support satisfies its (56) and all conductor primes exceed \(P\).
All cutoffs are fixed before taking the large-discriminant limit.

It remains to remove the primitive mark. On each lift choose its
representing ideal prime to three. The eight nonzero residues of a
primitive \(z_0\) modulo three map bijectively to \(\mathbf F_9^\times\)
by \(z_0\mapsto b z_0^3\). Exactly six have \(3\nmid l\). Thus every
lift has the same positive factor \(3/4\) in addition to the common
archimedean constant. More precisely, apply the
[primitive residue argument](HECKE_THREE_SELMER_AVERAGES.md#a-character-and-a-virtual-unit-at-the-same-split-prime)
to these six classes. With shortest normalized length at least
\(\epsilon\), the Riemann sums after Möbius inversion converge
uniformly as \(A\) grows. For shorter nonidentity lattices the
normalized primitive weight is bounded by the disjoint triangle
bound and their total multiplicity divided by \(B_*^4\) is
\(O(\epsilon^2)+o(1)\) by B, Theorem 4. The identity has no mark in
the support for large \(B_*\) at fixed \(A\). These absolute estimates
apply since (21) is constant on marks of the given oriented pair.
B §4.4 gives both orientations, with the same factor \(1/2\) in all
sums. Take \(B_*\to\infty\) in upper absolute limit, then
\(A\to\infty,\ \epsilon\downarrow0\). Smooth approximation gives
the interval assertion using the unsigned second moment for endpoint
errors and B (5) and the linear second moment bound near zero.

Summation over \(x\ne0\) gives \(H-1\) or \(-1\) according as the
line of \(y\) is killed or not. Hence the sum in (24) is
\(2(H k_i-w_i)\). On pairs of lines the four orientations contribute
\(4\) or \(-2\) according as the entry is zero or nonzero. This gives
both remaining assertions using \(\mathbf E_X[(H-1)w_i/2]\to3\mu_i/2\)
from (19). \(\square\)

## An exact first-layer mean

Let \(K_1=K\mathbf Q(\zeta_9)^+\),
\(A_1=\mathrm{Cl}(K_1)[3^\infty]\), and \(T=\gamma-1\) for the
arithmetic generator with \(\nu/\omega=4\bmod9\).
The full row of (24) also measures an elementary quotient in every rank.
\[
  \lim_X\mathbf E_X |A_1/(3,T^2)A_1|=3,\qquad
  \lim_X\mathbf E_X\#\operatorname{Surj}_{\Delta}(A_1,V_2)=1,      \tag{24a}
\]
where \(\Delta=\operatorname{Gal}(K_1/\mathbf Q)\) and
\(V_2=\mathbf F_3[\epsilon]/(\epsilon^2)\) with action
\(\chi(1+\kappa\epsilon)\). Here the target has exponent three.

Indeed \(V_2\) is the difference extension above, sending
\((u',v')\) to \(v'+\epsilon u'\). Its Selmer group has order
\(H|\ker_{\rm left}R|\) by Morgan–Smith, Theorem 1.3, since
\(H^0(\mathbf Q,I)=0\), the kernel contributes \(X\) and local
conditions are exact. As in the
[descent for (10)](HECKE_THREE_PRIMARY_TWISTS.md#from-the-two-kernels-to-characters),
restriction identifies this group with
\(\operatorname{Hom}_{\Delta}(A_1,V_2)\). In fact the central
involution acts by minus one, so the cohomology of \(\Delta\)
with these coefficients vanishes by first taking invariants under
that involution. This gives the global inflation-restriction
isomorphism. Away from three the inertia quotient has order dividing
two. At three the decomposition group maps onto \(\Delta\), so
restriction is injective there, and an equivariant unramified
character upstairs is zero since the involution fixes the residue
Frobenius and negates its value. This proves both local implications.

The plus part of \(A_1\) vanishes by the real cubic class number
calculation in the [proof of (18)](HECKE_THREE_PRIMARY_TWISTS.md#the-linear-iwasawa-coefficient-and-the-two-cubic-actions).
Each homomorphism therefore factors through the quotient in (24a)
and is just a module map over \(\mathbf F_3[T]/T^2\), with
\(T\) acting by \(\epsilon\) on the target. Each Jordan block of
size one or two in this quotient contributes respectively three or
nine choices, giving its order. Maps failing to surject are exactly
those landing in \(\epsilon V_2\), numbering \(H\) by the same
restriction argument for \(I\). Finally
\(|\ker_{\rm left}R|=1+2k_*\) since \(R\) is square. Apply (24)
and \(\lim_X\mathbf E_X H=2\). This distinguishes the elementary
lift count from the cyclic order-nine count in (7).

## Why truncating the Frobenius sum fails

For a fixed finite set \(S\) of primes \(p>3\), put
\[
  C_S=x\left(\prod_{\mathfrak p\mid p,\ p\in S}
                 \mathfrak p^{v_{\mathfrak p}(\beta)/3}\right),
          \qquad M_S=2C_S-R .
\]
Use the smooth marked probability measure of the proof of (24), with
\(3\nmid l\), in any row, including both orientations. Normalize by
the total marked mass in that row. Below, take limits first in
discriminant scale, then mark scale, using upper absolute limits for
errors. All three rows have positive limiting mass.

**Proposition (Truncation obstruction).**
For every fixed \(S\), the mean of \(\xi^{M_S}\) tends to zero.
Nevertheless, for every weight \(f(t,x,y)\) of modulus at most one
independent of the mark,
\[
 \limsup_{A\to\infty}\limsup_{B_*\to\infty}
 \left|\mathbf E_{\rm marks} f(t,x,y)\xi^{M-M_S}\right|
 \ \le\ \prod_{p\in S}
          \left(1-\frac{p^2}{(p+1)(p^2+p+1)}\right).              \tag{25}
\]
In particular as \(S\) exhausts the primes \(p>3\), the truncated and full
entries agree with limiting probability only \(1/3\).

*Proof.* First ignore any contribution with \(v_p(U)>m\) at the
chosen primes, with \(m\) fixed. A nonzero local summand requires
\(p\) split in \(K\) and \(p\mid U\). Indeed the primes over inert
or ramified primes have class of order dividing two. In the split case
primitivity forces exactly one component of \(\beta\) to be a unit
if \(p\mid U\), so \(p\nmid l\). Its other component identifies the
prime, with exponent \(v_p(U)\) in \(\mathfrak b\). The action of
Frobenius is read from the separable roots of \(F\) ordered by the
cross product with this choice of square root. Changing that choice
reverses both signs. This is a fixed congruence test, invariant under
integral conjugation and determinant-one binary substitutions. At
\(p\mid l\) the local summand is zero, so no unbounded level enters
there either. Apply the fixed-level proof of (24), now with the inverse
determinant phase and these additional tests.

For the tail and (25), use weak approximation to choose the representing
ideal prime to three and all primes in \(S\).
As in the mark removal above, in the indicated limits the residue
vectors of the mark have independent primitive Haar laws at any fixed
list of primes. Indeed for any fixed product modulus of prime powers,
Möbius inversion away from its primes permutes the allowed primitive
residue vectors and gives the same main term per vector. The uniform
argument works in any integral lattice basis. At a split prime
write the local vector as \((z_1,z_2)\). The valuations in the marked
ideal are \(v_p(z_1),v_p(z_2)\) with minimum zero, giving tail
\(O(p^{-m})\) for the discarded events. Letting \(m\) grow proves
the first assertion.

If Frobenius is a three-cycle, the two prime values are \(1,-1\)
in some order. The mean of the corresponding factor of
\(\xi^{-2C_S}\) on primitive vectors is
\[
  \frac{p-1}{p+1}
       \left(1+\sum_{j\ge1}p^{-j}(\xi^j+\xi^{-j})\right)
           =\frac{(p-1)^2}{p^2+p+1}.
\]
It is one in all other cases. After removing the mark take absolute
values, absorbing \(\xi^{2C}\) into \(f\). The resulting nonnegative
product depends only on the splitting types of \(F\). Under unrestricted
pair weights the three-cycle events at fixed primes are independent
with probabilities \(p/(3(p+1))\), by B, Lemma 11, §11.3 and the
proof of Corollary 29. In detail the locally fundamental measure has
separable fraction \(p/(p+1)\), one third of which has type \(3\).
The mark measure there is independent of \(F\). The same ratios hold
in each row. At three one can use the fixed integral cube test above
without a character, giving the product of local integrals by the
same covering argument. Indeed the integral at three then depends
only on the unit level modulo a fixed power of three and is common
to all graph lattices at that level. In the summation over levels
of B §11.2 this changes just the periodic factor at three, so the
relative masses at the other primes are unchanged.
Multiplication gives (25), whose
product tends to zero by divergence of the reciprocal prime sum.
Apply character orthogonality with \(f=1\). \(\square\)

Thus the phase is a determinant character times an invariant arithmetic
factor. The latter sees primes dividing a norm of order \(A^2 B_*^2\).
Averaging a fixed finite portion gives no approximation in mean square,
even in the successive limits for removing the mark.

## The cyclic population

Use \(G=3^{r(-3t)},\ J'=3^{r(-6t)}\), where \(r\) is quadratic
class three-rank, and \(P_*,P_0,P_1\) for \(H=3\) and its two
subpopulations \(G=1,3\) respectively. Use \(a,b\) now for the
[Iwasawa residues of (15)](HECKE_THREE_PRIMARY_TWISTS.md#the-linear-iwasawa-coefficient-and-the-two-cubic-actions).
In particular \(a=F'_t(0)\bmod3\) and \(b=2h(t)/3\bmod3\)
when \(H>1\).

**Corollary (Cyclic first layer).**
Put \(Q_i=P_i\cap\{a\ne0\}\). Then
\[
 \liminf_X\Pr_X(Q_i)\ge\mu_i/2,\qquad
 \liminf_X\Pr_X(Q_i,\ J'=1)\ge\mu_i/3 .                          \tag{26}
\]
In particular the bounds for the full population are \(1/4,1/6\).
On \(Q_i\) the class group at the first cyclotomic layer has cyclic
three-part and the Iwasawa \(\lambda\)-invariant is one. Write
\(\rho_i=\limsup_X\Pr_X(a=b\mid Q_i)\). The simultaneous lower
proportion \(p_i\) of (19) satisfies
\[
             p_i\ge\mu_i(1/3-\rho_i/2).                           \tag{27}
\]

*Proof.* On \(P_i\) the unique relevant line belongs to the right
kernel of \(R\) exactly when \(a=0\) by the five alternatives after
(18). Each such \(t\) costs three in \(H k_i\). Hence the upper
proportion of \(P_i\cap\{a=0\}\) is at most \(\mu_i/3\) by (24).
Subtract from the lower mass \(5\mu_i/6\) in (19). The doubling
exceptions have upper mass at most \(\mu_i/6\). This proves (26),
and subtracting those exceptions after keeping the fraction
\(1-\rho_i\) gives (27) by (15) and (2). The layer assertion follows
from (18), since the constant coefficient vanishes modulo three and
the linear coefficient does not. \(\square\)

**Open question (Action on the cyclic layer).**
Is \(\rho_i<2/3\) for at least one row? The bad case on \(Q_i\) is
precisely base three-part \(C_3\) and first-layer three-part \(C_9\) with
arithmetic \(\gamma\) acting by seven. A base order divisible by nine
or action by four on \(C_9\) gives (2) there. The double still needs
\(J'=1\). In pencil terms the bad equality is \(C=-R\) on a line
with \(R\ne0\). This leaves a correlation with one ideal character.
Alternatively the full estimate
(7) asks directly for
\(\limsup_X\mathbf E_X\sum_{x\ne0,y\ne0}\xi^{2C-R}<1\).

There is an exact check on the logical limit of (24). Keep the
[abstract size table](HECKE_THREE_PRIMARY_TWISTS.md#density-and-a-signed-cubic-count)
and the same elementary or cyclic choices for the tame kernel there.
In each row \(P_i\), split the \(J'=1\) mass \(2\mu_i/3\) equally
between \(a=b=0\) with base order divisible by nine and \(a=b\ne0\).
On \(J'=3\) take \(a=-b\ne0\). These give respectively \(C=D=0\),
\(C=-D\ne0\) and \(D=0,\ C\ne0\) by the first-layer table.
At \(H=9\) take \(C\) invertible and \(D=0\) as abstract matrices.
Then \(H k_i\) has mean \(\mu_i\) for all rows, with all its mass
from the first part. Equations (26) are equalities, \(\rho_i=2/3\),
\(\delta_i=4/5,\ \eta_i=8/9\), and no twist succeeds simultaneously.
This tests just the size moments, the rank-one alternatives and (24).
It asserts no arithmetic realization or joint law for other marks.

## Finite controls

From the repository root with PARI/GP 2.15.4 run the
[sign and mass checks](hecke-slice-profiles/replay/three_primary_pencils.gp).

~~~sh
gp -q -f research/arithmetic/hecke-slice-profiles/replay/three_primary_pencils.gp </dev/null
~~~

The internal run passed all \(36^2\) products of the two translations
and two signs, the integral pencil and Frobenius calculation at \(-31\)
(including rejection of the reversed sign), and the three abstract
mass comparisons. These checks do not certify equidistribution,
the imported estimates or any limiting proportion.
