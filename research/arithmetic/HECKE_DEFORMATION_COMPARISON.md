# Residual signs and an integral deformation comparison

For the full arguments see [Volume I, paper 1, §§2–5](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/reconstruction.pdf), [Volume I, paper 2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/level-raising.pdf)
and [Volume I, paper 3, §§2–4](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/products.pdf). [Volume I, paper 1, §3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/local-equations.tex)
specifies the lattices, the row computation and every local equation.
The claims below have internal written proofs. Independent review of
the new deformation argument remains outstanding.

## From a residual representation to a sign group

**Corollary (Residual representations).**

Suppose a good system occurs in
weight two at odd squarefree level \(N\ge5\) with trivial character,
including a choice of residual \(T_2\). Suppose the odd traces are those
of an absolutely irreducible representation over a finite field of
characteristic two with determinant one, unramified at 2 and of
conductor \(N\). On the full block the conclusions of the
[residual sign criterion](HECKE_ATKIN_LEHNER_FREENESS.md) hold for
all level involutions if the cyclotomic kernel modulo \(4N\) acts
absolutely irreducibly. Otherwise the image permutes two lines.
If the resulting quadratic discriminant \(D_0\) is positive use all
involutions. For negative \(D_0\) use any subgroup avoiding
\(|D_0|\). Scalar Frobenius at 2 is allowed.

In the first case each cyclotomic coset spans the matrix algebra,
so the sign conditions can be imposed with nonzero trace. In the
second case the sign conditions can be made compatible with a
diagonal coset precisely for the stated subgroups. The kernel
contains a nonscalar diagonal element, giving a nonzero trace in
that coset. Chebotarev gives auxiliary primes and ramification at
the level primes forces newness. See Corollary 2.4.

## Even weights and exact divisors

**Theorem (Even weights and exact divisors).**

Let \(N\ge5\) be odd.
Take a good residual system on the weight \(2h\ge2\) cusp lattice
of \(\Gamma_0(N)\) in characteristic two. Let \(H\) be a subgroup
of exact divisors of \(N\) containing no square other than 1.
Require a good prime \(l>3\) congruent to 3 modulo 4 with
\(X_1(Nl)\) of genus at least two, \((-d/l)=-1\) for each
\(1\ne d\in H\), and nonzero residual \(T_l\). In weight two at
nonsquarefree level also require a good odd prime \(s\equiv1\bmod N\)
with nonzero residual \(T_s\). Then the good summand is free over
the residue group ring of \(H\), with equal sign multiplicities.
If every lift is new at every level prime and \(H\) uses only
primes occurring once, this gives freeness by multiplication on
the unique full reduced algebra.

At a cusp the truncated denominator valuation changes from \(v\)
to \(a-v\) at \(p^a\parallel d\). Some \(a\) is odd. For \(h>1\)
the cusp bundle of \(h\)-fold differentials with poles of order at
most \(h-1\) has degree greater than \(2g-2\). For the free
action the local conditions of [Köck, Theorem 2.1(a)(ii)](sources/koeck-weak-ramification.pdf)
are vacuous. This gives free sections and the trace composite is
\(l^{1-h}T_l\). In weight two
use the residue-removal step before projection. At repeated primes
the newspace equation \(U_p=0\) does not identify a sign.
See Theorem 2.12, including the failure of the trace test alone in
characteristic three at level 67.

## The refined deformation problem

**Theorem (Integral comparison).**

Let the cubic field have odd
squarefree discriminant \(\pm N\) and split completely at 2.
Use its natural two-dimensional residual representation and the
integral ordinary weight-two full Hecke factor \(\mathcal T\).
Take strict equivalence classes of lifts unramified outside \(2N\)
and infinity with cyclotomic determinant \(\chi\) and inertia
trace 2 at every level prime. At 2 require the underlying finite
module to be finite flat over \(\mathbf Z_2\) in the sense of
generic fibres. Include a unit \(\alpha\) lifting 1, giving an
unramified character \(\psi\) with this arithmetic Frobenius value.
For every \(g,h\) at 2 impose

\[
 \operatorname{tr}\rho(g)=\chi(g)\psi(g)^{-1}+\psi(g),\qquad
 (\rho(g)-\chi(g)\psi(g)^{-1}I)(\rho(h)-\psi(h)I)=0 .
\]

The representing ring \(R\) surjects onto \(\mathcal T\), with
\(\alpha\) mapping to the unit root at 2. For every allowed \(H\)
of Theorem 2.1 and multiplicity \(M\) on \(J_1(N)\), the vector
space \(R/2R\) has dimension at least \(2M|H|\). For the
unrestricted fixed-determinant problem without the parameter the
bound is \(M|H|\), also for framed lifts. The comparison map for
the specified refined problem is an **integral isomorphism** at
[4481 and 11321](HECKE_ATKIN_LEHNER_FREENESS.md), under the
[elementary hypotheses](HECKE_GENUS_AND_SLICES.md) of Theorem 3.1
and under the [one higher cyclic factor hypotheses](HECKE_ONE_CYCLIC_FACTOR.md)
of Corollary I.3.2.3.

Theorem I.1.4.1 uses absolute irreducibility for global representability
and subquotient closure for the local finite-flat condition.
The trace ring together with the unit generates every Artinian
quotient modulo 2. The trace pairing and the embedded flat trace
module give the same row bound as on the modular side. The local
quadrics then bound the two real examples and the elementary case.
In the remaining case remove \(d-1\) square-zero shifts. The
cyclic trace quotient has length \(m\). Its kernel \(J=(a,b)\)
satisfies \(w^2J\subset\mathfrak n J^2\) for the trace radical
\(\mathfrak n\), and \(J^3=w^m J\subset\mathfrak n^2 J^3\)
since \(m\ge4\). Thus \(J^3=0\). Each of \(J/J^2,J^2\) has
length at most four, and the ordinary unit preserves \(J\).
This gives the upper bound \(2^{d-1}(2m+8)\) without a grading
on the deformation ring. The modular lower bounds force equality.
Torsion-freeness of the target and Nakayama lift the isomorphism
from the special fibre. The resulting obstruction to formal
smoothness concerns the refined problem only.

The local ordered equation has a quadratic term depending only
on the first-order cochains and the extra parameter. Section 3.1
explains why this contains information beyond the unrestricted
global cup class. The opening matrices are the annihilator of
the local quadrics once completeness is proved.

The [two-factor case at 26855](HECKE_MIXED_PRODUCT.md#integral-comparison-at-26855)
also satisfies the refined comparison. Its length is 160. The lower
bound uses two signs acting on the dihedral kernel.

## Comparing relations and computing the defect

**Theorem (Reconstruction and Wiles defect).**

[Volume I, paper 1, Theorem A](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/comparison.tex)
starts with a surjection \(R\to T\) of complete Noetherian local
\(W(k)\)-algebras, with common finite residue field \(k\) of
characteristic two and \(T\) finite free. One must construct this
map for the specified marked deformation problem. Remove any
square-zero signs in \(R/2\) over whose truncated polynomial algebra
\(T/2\) is free, possibly none. Call the resulting quotients \(S,B\)
and write \(K=\ker(S\to B)\).

* Comparison is equivalent to equality of dimensions in the single
  surjection \(S_*=S/\mathfrak m_S K\to B\). Indeed its kernel is
  \(K/\mathfrak m_S K\). Nakayama gives \(S=B\), sign freeness
  restores equality modulo two and torsion freeness lifts it.
* With common minimal coordinates \(S=\Lambda/P,\ B=\Lambda/Q\)
  over \(\Lambda=k[[\mathbf X]]\), \(\mathfrak t=(\mathbf X)\),
  the kernel of the exact linear test for obstructions to lifting
  along the one-dimensional pushouts of
  \(\Lambda/\mathfrak t Q\to B\) is
  \((K/\mathfrak m_S K)^\vee\subseteq(Q/\mathfrak t Q)^\vee\).
  Correcting lifted coordinates by socle elements leaves
  \(P\subseteq\mathfrak t^2\) unchanged. Hence liftability means
  annihilating the image of \(P\). The rank needed for comparison
  is the dimension of the space of minimal relations.
* For \(I=(\mathbf Y)\subseteq\mathfrak m_S\) with \(S/I\) finite
  and \(I^lB=0\), it suffices to check injectivity into \(B\) on
  the annihilator of \(I\) in \(S/I^{l+1}\). Every nonzero kernel
  meets that annihilator. Alternatively, lift a basis of \(B/IB\)
  spanning \(S/I\), then test each generating relation of
  \(\operatorname{gr}_I B\) over \(k[\mathbf Y]\) in its own degree
  on \(S_*\). Equality of the graded pieces gives equality of lengths.

For a generically étale order of rank \(n>1\), extend scalars to a
finite DVR extension \(\mathcal O/W(k)\) with uniformiser \(\pi\)
and \(e=v_\pi(2)\). For the kernel \(J\) of an eigenpoint of
\(E=T\otimes\mathcal O\), take \(b\ge0\) with \(J^2\subseteq\pi^bJ\).
Then \(L=\pi^{-b}J\) is closed under products. If \(c\) is the
least nonnegative exponent clearing the denominator in \(L\) of
the identity of \(J[1/\pi]\), the two lengths are
\((n-1)b+\ell(L/L^2)\) and \(b+c\). Consequently
\[
 e\,\delta_\lambda(E)=(n-2)b+\ell(L/L^2)-c.
\]
If multiplication by some \(x/\pi^b\), \(x\in J\), on \(J/\pi J\)
has square-free characteristic polynomial with nonzero constant term,
it is invertible and generates the reduced complementary algebra
modulo \(\pi\). Thus \(\mathcal O+L\) is étale and all geometric
points have defect \((n-2)b/e\). Each independent factor
\(v^2+2v=0\) adds \(e\) to both lengths. The formula requires
integral multiplication. The orders \(\mathbb Z_2+2^b\mathbb Z_2^n\)
for \(b>0\) have identical special fibres and defect \((n-2)b\).

**Lemma (A cyclic trace order with two signs).**

Suppose \(T\) as above has \(w^2=2w\) and special fibre
\(k[u,\bar x]/(u^2,u\bar x^{r-1},\bar x^r)\oplus kz\),
where \(u=\bar w,\ r\ge2\) and \(z\) annihilates the radical.
Require \(2T\subset C_0=W(k)[w,x]\) and a strict inclusion of
the projections of \(C_0\) and \(T\) on \(w=0\). The ranks on
\(w=0,2\) are \(r+1,r-1\). With \(q\) the characteristic polynomial
of \(x\) on the latter sign, \(T=C_0[xq(x)/2]\), and
\(\delta_\lambda=2\min(1,v_\pi(\lambda(x))/e)\).
The [proof in Volume I, paper 1, §5.6](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex)
locates the length-one index on the larger sign and uses the resulting
basis for both the differentials and the supported eigenlines.
The [prime-level proof](HECKE_PRIME_DEPTH.md#wiles-defect-at-every-prime-depth)
supplies the integral hypotheses and the interpretation at 2.

## Adjoint classes and the next relation

[Proposition I.1.3.3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/local-equations.tex) applies
to pro-represented characteristic-two problems with matrix and mark
equations and the finite flat condition. Its input includes the
local restrictions of defining cochains. The adjoint Selmer space
records tangent classes of the underlying representations. The
full tangent can also include changes of marks, even with constant
representation. In the dihedral case the diagonal part of the full
adjoint is the two-dimensional permutation module of the quadratic
quotient. The two diagonal entries of an infinitesimal unramified
change of inducing character coincide. The group algebra of the
quadratic 2-class group represents these character changes, whereas
the off-diagonal lines form the induced ratio representation.

Here is the proof of the relation test. Let \(B=\Lambda/I\) be
minimal with \(\Lambda=k[[X_1,\ldots,X_e]]\), maximal ideal
\(\mathfrak t\), and \(I_n=I+\mathfrak t^n\), \(n\ge2\).
Lift the universal system over \(\Lambda/I_n\) to arbitrary
functions and marks over \(\Lambda/\mathfrak t I_n\). The defects
modulo simultaneous linear corrections give a class in
\(W\otimes J\) for \(J=I_n/\mathfrak t I_n\), where \(W\) is the
cokernel of the linearised equations. Include the action of the
common annihilator of finite flat local modules. These linear tests
suffice because each finite quotient killing the common annihilator
factors through a quotient by a finite intersection of annihilators,
by compactness. Its regular module is then a subquotient of sums of
flat modules by evaluation on bases.

For \(J_0\subset J\), vanishing modulo \(J_0\) means a lift exists
there. By representability this is equivalent to killing \(I\) there.
Indeed changing lifts of generator images by \(J/J_0\) cannot change
any element of \(\mathfrak t^2\). The smallest such \(J_0\) is
both the image of the dual tests \(W^\vee\to J\) and
\(I_{n+1}/\mathfrak t I_n\). This recovers the next truncation
from the equations. The group-law component along a polynomial
parameter has the matrix Massey defining system
\(da_i=\sum_{0<b<i}a_b\smile a_{i-b}\). At a trivial dyadic
restriction, the ordered product in the next degree is independent
of both unknown top coefficients. This gives another obstruction
even when the group-law equations admit a correction.

Compare [Wang-Erickson, Theorems 3.1.1 and 3.4.1 and §§13.1–13.2](https://arxiv.org/pdf/1809.02484v2)
on coherent higher operations and stable conditions,
[Calegari–Emerton, Corollary 1.6](https://arxiv.org/pdf/math/0311368)
on truncated Eisenstein lifts, and
[Wake–Wang-Erickson, §1.4 and Theorem 1.5.1](https://arxiv.org/pdf/1804.06400v3)
on squarefree Eisenstein signs. Passing to Hecke multiplication
requires a comparison for the same local problem. In the
[prime case](HECKE_PRIME_DEPTH.md#arithmetic-conclusions) this
follows by forcing both top relations in every sufficiently deep
radical quotient of the universal special fibre. In Wang-Erickson
§13.2 the stable ordinary condition for fixed determinant uses a
ratio of local residual characters of order at least three. Here
it has order one. At fixed tame marks in Theorems B.1 and 5.3
the [last underlying representation](HECKE_PRIME_DEPTH.md#one-further-finite-flat-lift)
actually continues one step with finite flatness at 2. The group-law
defect is soluble in the degree where the ordered defect is forced.

## Tame markings at squarefree level

For this problem the trace condition on each odd level inertia is
equivalent on Artinian rings to marking the unramified quotient
eigenvalue and imposing the two ordered identities above at that
prime. The mark is unique. The proof in
[Volume I, paper 1, §3.4](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/local-equations.tex) uses nontrivial
residual inertia. For a pro-2 tame generator the difference
\(P=\rho(\tau)-1\) squares to zero and \((Py,y)\) is a basis for a
suitable \(y\). Thus the image and kernel are the same free line.
Frobenius acts by \(pU_p,U_p\) on the successive lines, giving
\(U_p^2=1\). Conversely putting inertia in the left factor forces
the marked quotient character on the coinvariants. This argument
commutes with base change. It applies for example to the integral
comparison at 4481 and to both primes at 7223.

Compare Hsu, Pozzi and Wang-Erickson,
[Definition 4.3.4](https://arxiv.org/html/2612.04287v1#S4.SS3)
and [Definition 5.2.4](https://arxiv.org/html/2612.04287v1#S5.SS2).
They allow residue characteristic at least three in §§4–5 and
assume at least five in the main conjectures. We use the matrix
identities directly with the fixed cyclotomic determinant. The
ordinary unit at 2 is genuine extra data, even on the constant
representation over the binary dual numbers. Finite flatness of
the underlying module is retained separately. No equivalence of
unrestricted pseudodeformation theories is used.

## The ordinary unit at odd primes

At odd \(p\) in weight two and level prime to \(p\), the cyclotomic
determinant already excludes trivial residual restriction at \(p\).
For inertia \(\sigma\) with determinant \(d\) distinct from one modulo
\(p\), subtracting ordinary traces recovers the unramified value as
\[
  \psi(\phi)=(d\operatorname{Tr}\rho(\phi)
       -\operatorname{Tr}\rho(\sigma\phi))/(d-1).
\]
Involutions also split by the integral projectors \((1\pm W)/2\).
Weight \(p\) is the first weight at least two with determinant trivial
on inertia modulo \(p\).

**Theorem (A socle line from the ordinary unit).**
Let \(N>3\) be prime, \(N\equiv3\bmod4,\ p\nmid N(N-1)\).
Take a weight-\(p\) ordinary block of primitive character
\(\chi_{-N}\) with absolutely irreducible residual representation over
a finite field \(k\) of odd characteristic \(p\), conductor \(N\),
inertia \(1\oplus\chi_{-N}\) there and unramified scalar restriction
at \(p\) with arithmetic Frobenius \(\lambda I\).
In the full special fibre \(A\) write \(C=k[T_\ell:\ell\nmid Np]\).
Let \(V\) be the subspace of
\(H^1(G_{\mathbb Q,\{N,p,\infty\}},\operatorname{ad}^0\bar\rho)\)
restricting to zero on inertia at \(N\). Use inertia and Frobenius
lifts \(\tau,\phi\) of \(1+p,p\) in local reciprocity, with uniformisers
mapping to arithmetic Frobenius. Set \(H(v)=v(\tau),\ M(v)=\lambda v(\phi)\).
These are independent of cocycle representatives. If \(\dim V\le2\)
and \(H\) is injective, then
\[
 \operatorname{edim} C=\dim V=2,\qquad
 A=C\oplus kz,\quad z\in T_p+C,\quad z\mathfrak m_A=0 .
\]
The socle dimensions are two and three respectively, with multiplicity
two on \(J_1(Np)\). If \(\det H\) has two distinct linear factors then,
over their splitting field, \(C=k'[X,Y]/(XY,X^a,Y^b)\) for \(a,b\ge2\).
A quadratic self-twist interchanging the null lines forces \(a=b\).

[Volume I, paper 1, Theorem P7.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/P7.tex)
uses [Wiese, Corollary 4.4](https://arxiv.org/pdf/math/0612318)
and [Kilford–Wiese, Theorem 1.3 and Corollary 2.5](https://arxiv.org/pdf/math/0612317)
for the lower bound of three on the socle. At \(p=3\) induction from
\(\mathbb Q(\sqrt{-3})\) would give nonscalar inertia.
[Calegari–Geraghty, Lemma 3.22 and Theorem 4.8](https://arxiv.org/abs/1207.4224)
treat the local doubling ideal and multiplicity. The point here is
to split off a socle line in the full algebra.

Trace descent over the integral good order, [Carayol, Theorem A](sources/carayol-hilbert-galois-1986.pdf)
and [Calegari–Specter, Fact 2.7(2)](https://arxiv.org/pdf/1906.10473)
give \(U_N\) by the tame invariant projector and \(A=C[T_p]\).
Put \(H_0=\rho(\tau)-I,\ M_0=\rho(\phi)-\operatorname{Tr}\rho(\phi)I/2\),
\(Z=T_p-\operatorname{Tr}\rho(\phi)/2\) in the special fibre. The ordered
and trace identities give
\[
 \det H_0=0,\qquad Z^2+\det M_0=0,\qquad (M_0+ZI)H_0=0 .
\]
The tangent of \(C\) injects into \(V\). Thus the entries of \(H_0\)
generate \(\mathfrak m_C\). Consequently \(Z\mathfrak m_C\) and
\(Z^2\) lie in \(\mathfrak m_C^2\), so \(\dim A/C\le1\).
With two generators the determinant gives a nonzero initial relation
because the traceless determinant is nondegenerate in three variables.
Killing a suitable linear parameter \(t\) leaves length at most two,
so \(\dim\operatorname{soc} C\le\dim C[t]\le2\). With fewer generators
the socle dimension is one. The lower bound forces equality everywhere
and a socle element lifting the class of \(T_p\). With distinct null
lines, successively change variables to remove the higher terms of
\(XY\). Any additional dependence between nonzero pure powers would
identify the two terminal powers and leave type one. A self-twist
forces \(\chi(p)=1\) by scalar Frobenius. The permutation by coefficient
conjugation acts on good traces by the quadratic twist and fixes
\(T_p\). It preserves the full integral order generated by these
operators, hence also the image \(C\) in \(A\). If it exchanges
the axes to first order, the two termination orders agree.

**Corollary (Six quadrics at an odd prime).**
In this setting impose fixed determinant
\(\delta=\chi_{-N}\epsilon_p^{p-1}\), inertia at \(N\) factoring through
the quadratic character, no other finite ramification outside \(Np\),
and a variable ordinary unit lifting \(\lambda\) at \(p\). For the
unramified character \(\psi\) of this value require the trace
\(\psi+\delta/\psi\) and
\[
  (\rho(g)-(\delta/\psi)(g)I)(\rho(h)-\psi(h)I)=0
  \qquad(g,h\in G_{\mathbb Q_p}).
\]
Use strict equivalence over local \(W(k)\)-algebras, without a marked
line or any further crystalline condition. If
\(\det H,\ s^2+\det M\) and the four entries of \((M+sI)H\)
span the six quadrics on \(V\oplus k\), the full refined ring is
isomorphic to the integral Hecke order, free of rank four over \(W(k)\).
The special fibre has radical square zero and \(z=T_p-\lambda\) works.

Indeed the universal special fibre has tangent exactly \(V\oplus k\)
since both factors vanish residually and the fixed determinant kills
the first trace variation. The quadrics are the initial equations
already upstairs. The radical square vanishes by Nakayama. The socle
bound gives equality downstairs and torsion freeness gives integral
equality by the special fibre lemma. See [P7.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/P7.tex).

**Proposition (Two weight-three blocks).**
For \(p=3,\ k=\mathbb F_9,\ N=1031,8699\), induce an order-five class
character of \(K=\mathbb Q(\sqrt{-N})\). Both systems are trivial at
three and both full rings have the form
\[
       k[X,Y,z]/(XY,X^r,Y^r,Xz,Yz,z^2).
\]
At 1031 the six quadrics span, giving \(r=2,\ z=T_3-1\) and the
integral comparison. At 8699 they have rank four. A separate plus-symbol
calculation gives \(r=3\) and \((T_3-1)^2\ne0\), so a correction is required.

[P7.3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/P7.tex)
gives the input polynomials and the two linear maps. The split-at-three
dihedral fields \(E\) of degree ten have discriminant \((-N)^5\).
Their quadratic and quintic subfields have certified class numbers
35 and 1. Norm and extension therefore exclude rotation and reflection
invariants on the 3-class group of \(E\). Each reflection must act by
minus one, so all rotations act trivially and the group vanishes.
The weight-three block exists by [Wiese, Theorem 1](https://arxiv.org/pdf/math/0402163)
and [the weight-one doubling and classical comparison](https://arxiv.org/pdf/1102.2302).

Inflation–restriction and class field theory identify \(V\) with the
equivariant maps from the ten local unit lines modulo global units to
the traceless matrices. At a fixed prime \(\mathfrak p\) above three
use \(l_g(t)=(t^2-1)/6\bmod g\mathfrak p\), normalised at 4.
Four independent unit rows impose
\(\sum_g l_g(t)\operatorname{Ad}(g)H=0\). For
\((\beta)=\mathfrak p^7\), the principal idele determines
\(7M=-\sum_g l_g(\beta/3^{7[g=1]})\operatorname{Ad}(g)H\).
The unit equations remove dependence on the generator. The involution
given by the rotation matrix minus its inverse swaps the null lines.
At 8699 use \(X,Y\) dual to \((1,1),(1,u+2)\) in the displayed
inertia coordinates in P7.3. Write \(z=T_3-1-g\), \(g\in\mathfrak m_C\).
At depth three comparison of the independent \(X^2,Y^2\) terms in
the ordered identity forces \((M_i+t_i I)H_i=0\) at each tangent,
since the trace of Frobenius is two modulo the radical square and
\(z\) kills inertia differences. The unique solutions give
\(g\equiv uX+(2u+1)Y\bmod\mathfrak m_C^2\). Thus
\((T_3-1)^2=g^2\ne0\). The radical square is in the
socle, so subtracting just the displayed linear combination works.

Run the [field checker](hecke-slice-profiles/replay/check_odd_mark.py)
with Python 3 and PARI/GP from the root.

```sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_odd_mark.py
```

It verifies the class numbers of the two smaller fields using
\(\mathrm{bnfcertify}\), checks the units and generator by their ideals
and tests the two matrix ranks over the residue field. It needs no
class number computation as proof for the degree-ten field.
[Kilford–Wiese, Appendix B](https://arxiv.org/pdf/math/0612317)
list dimensions four and six. To recover the second depth separately run

~~~sh
sage -python research/arithmetic/hecke-slice-profiles/replay/check_odd_mark.py --symbols
~~~

The [plus-symbol calculation in Volume I, paper 1, P7](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/P7.tex)
uses Lemma 3.1, Proposition 3.2(iii), (b), Theorem 3.3(c) and
Corollary 3.4 of Kilford–Wiese. The integral weight-three
symbols for the quadratic character have no 3-torsion since
\(8699\equiv2\bmod3\). Relative plus symbols over \(\mathbb F_3\)
give successive generalised kernel dimensions \(1450,44,14,12\)
at \(T_2,T_3-1,T_5^2+T_5-1\). On the last space the ranks of
the first three powers of \(T_3-1\) are \(8,4,0\).
The cuspidal local summand for the two coefficient conjugates
has dimension \(4r\) by characteristic-zero multiplicity one.
At \(r=2\) the square would vanish on it, leaving at most
four complementary dimensions, too few for a nilpotent square
of rank four. This proves \(r=3\), independently of the published
dimension. The integral comparison at 8699 remains open.

## Integral comparison at 7223

**Theorem (The block at 7223).** For the cubic \(X^3-X^2-2X-32\)
the refined map is an integral isomorphism. Put \(Y=T_3+1,\ q=Y^2\),
\(u=U_{31}+1,\ v=U_{233}+1,\ t=T_2+1\). The trace ring and then
the full block are presented in characteristic two by

\[
 \begin{aligned}
 u^2=v^2=q^3&=0,&quv&=q^2(u+v),\\
 t^2&=0,&t(u+v)&=uv+quv,\\
 &&t(q+v)&=qu+uv+q^2v .
 \end{aligned}
\]

The trace kernel \(J=(u+v,q+v)\) is already its extension to the
full block. We get \(J^4=0\) but \((q+v)^3=q^2v\ne0\).
The initial ordinary and sign quadrics predict Hilbert values
\(1,4,5,5,5,\ldots\). The actual values are \(1,4,5,5,4,3,2\).
The first discrepancy is \(Y^2uv=Y^4(u+v)\) moving from radical
degree four to five. The full refined conditions give equality
with the Hecke ring, including this product.

**Proof and inputs.** [Theorem I.3.4.3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/higher-products.tex)
uses the [field rows](hecke-slice-profiles/replay/check_index_two_14351.py)
and a [fresh symbol calculation](hecke-slice-profiles/replay/check_7223_symbols.py).
The latter uses the binary elimination, restriction and path routines
in [the prime checker](hecke-slice-profiles/replay/check_59471_symbols.py),
with new bottom rows modulo 31 and 233. It constructs 1249 full relative
generators and successive primary spaces of dimensions 176 and 48.
The commuting shifts generate a local algebra of dimension 24,
meeting the characteristic-zero rank on that projector, so the
action detects the full block. Its trace subalgebra has dimension 20.
The [stored table](HECKE_DYADIC_CLASS.md#comparison-of-the-three-tables)
informed the choice of relations but is not an input of this checker.

The lower bound and survival of the named cube use those symbols.
The [cubic product check](#a-zero-square-and-a-surviving-cubic-at-7223)
exhibits the obstruction to an earlier arithmetic argument.
For the genus character of 233 the two shifts \(u,v\) cannot
both lie in the invariant algebra. In particular one cannot use
both sign quotients there as if they were quotients of the full
block by invariant elements. The field-only lower bound is open.

For the other direction the trace presentation is homogeneous for
weights \(1,2,2\) on \(Y,u,v\). It has no relations below weight
six beyond the sign squares. Thus the low coefficients in any deep
deformation quotient agree with the verified Hecke ones. Twisting away
the 31 sign removes the scalar variable from the leading lower entry
of adjusted dyadic Frobenius. The two candidates are zero and
\(q(q+v)\). Division of the integral trace by two on the free
233-sign quotient forces the latter, because the ordinary unit
survives in the doubled class quotient at \(Y=0\). The ordered
identities then impose both weight-six relations on the associated
graded deformation ring. This bounds the trace length by 20 and the
full length by 24. Torsion freeness and Nakayama finish the integral
comparison. This argument depends on modular input. A field-only
reconstruction at 7223 remains open.

Run from the root with Python 3.12 and PARI/GP 2.15.4.

~~~sh
(cd research/arithmetic/hecke-slice-profiles/replay && python3 -c 'import check_index_two_14351 as c; c.fields()')
python3 research/arithmetic/hecke-slice-profiles/replay/check_7223_symbols.py
~~~

## Minimal lifting at two

Assume odd squarefree \(N>4\), absolute irreducibility over the
finite trace field \(k\) of characteristic two, determinant one
residually, trivial restriction at two, transvection inertia at
every prime of \(N\), prime-to-two conductor \(N\) and occurrence
in ordinary weight two at \(\Gamma_0(N)\). For the strict problem
over \(W=W(k)\) use cyclotomic determinant, ramification confined
to \(2N\infty\), trace two on level inertia, finite flatness and
the two ordinary equations with variable unramified quotient
unit \(\alpha\). Write \(A=\mathcal T/2\) for the full block.

**Theorem (Three socle classes without patching).**
Adjoin power series variables to the framed dyadic ring modulo two
to get \(C\twoheadrightarrow\mathcal R/2\twoheadrightarrow A\).
Take \(d=\dim C\) equations \(f_i\) in the first kernel.
The Koszul augmentation gives
\[
 \operatorname{Ext}^d_C(k,C)\longrightarrow C/(f)\longrightarrow A.
\]
If its rank is three then \(\mathcal R=\mathcal T\), the type is
three and the minimal number of relations of \(A\) is \(e(A)+3\).
For \(\mathfrak m_A^n=0\) the test only needs the equations modulo
\(\mathfrak m_C^{n+1}\). The input includes genuine Galois relations.
It requires no prior finiteness of the global ring, patching theorem
or bound on the tangent dimension.

[Volume I, paper 2, Theorem P10.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P10.tex) and
[proof](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P10.tex).
For \(\tau,F\) over the reciprocity arguments \(-1,2\), put
\(H=\rho(\tau)-I,\ J=\rho(F)-\alpha I\).
The traces are \(-2,\alpha^{-1}-\alpha\). The six minors of
\([H\ J]\) present the dyadic ring with the mark. The test on
order-four subquotients proves generation. Conjugating two upper
triangular matrices with common image line of slope \(s\) gives
leading parameters \(t,u,vs^2,us^2+v\) where \(t=\alpha-1\).
Over their rational function field the four elements \(1,us,us^2,vs\)
are independent by the degree-four equation for \(s\).
The integral basis makes the matrix ring a domain
of absolute dimension five. The crystalline closure has this same
dimension by [Khare–Wintenberger II, Proposition 3.6](https://www.math.ucla.edu/~shekhar/papers/proofs.pdf#page=24).
Thus the presentation works even on Artinian rings. The mark is
finite over the closure, recovered after inverting two by
\(2\alpha=\operatorname{Tr}((\rho(\tau)+I)\rho(F))\).

The type comes from the radical-square-zero reduction of length
four. Perturbing \(f\) by \(\mathfrak m_C\ker(C\to A)\)
preserves the displayed map by functoriality of the Koszul complex.
One can therefore test on a parameter tuple. Its three classes
span the socle, which meets every nonzero ideal. Nakayama gives
the assertion for the original equations. The example at 431 uses
the [elementary case](HECKE_GENUS_AND_SLICES.md) and its dyadic rows.

**Theorem (Minimal comparison for nonsolvable image).**
For nonsolvable residual image, including \(A_5\), the same
integral comparison, type and relation count hold without testing
the equations. At prime \(N\equiv3\bmod4\) the residual multiplicity
is two. In the [icosahedral class-rank setting](#prime-level-growth-for-a-fixed-icosahedral-image)
of P1.5–P1.8 this gives \(b=a\), \(e(A)=a+4\) and
\(e(A/(U_N-1))=a+3\). All seventeen systems have multiplicity two,
four generators and seven relations. The [sextic calculation](HECKE_ICOSAHEDRAL_FIVE.md)
gives five generators and eight relations at 1628697788147,
again with multiplicity two. At \(1884598182272715599\),
[four unramified characters](HECKE_ICOSAHEDRAL_SIX.md) force at least
six generators and nine relations, still with multiplicity two.
Unboundedness at prime level remains open.

[Volume I, paper 2, Theorem P10.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P10.tex) and
[proof](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P10.tex).
This route uses theorems proved by patching.

* With one global frame, full local base at the \(s=\omega(N)+2\)
  places and fixed determinant, relative variables minus relations
  are at least \(3(1-s)-\eta\), by restriction on cocycles and
  second cohomology. Here
  \(\eta=\dim H^0(\mathbb Q,\operatorname{ad}\bar\rho/kI)\).
  The framed local conditions have total relative dimension \(3s\)
  and type three. Removing the frame costs three equations.
  For nonsolvable image \(\eta=0\). For dihedral image the diagonal
  matrix unit gives \(\eta=1\), allowing one extra equation in this unrestricted
  estimate. The [variable-sign calculation](#the-relation-count-with-variable-signs)
  below removes it in the special fibre.
* [Khare–Wintenberger II, Theorem 10.1](https://www.math.ucla.edu/~shekhar/papers/proofs.pdf#page=90)
  gives finiteness with the tame signs fixed on the unmarked
  closures for nonsolvable image. Adjoin the integral unit and
  restore the square-zero shifts modulo two. The global relations
  and two are parameters, hence regular. This proves flatness.
  Compare [Snowden, Proposition 5.1.1](https://arxiv.org/pdf/1111.3654#page=19).
  His matrix calculations in §3 assume characteristic different from two.
* [Tung, Theorem A](https://arxiv.org/pdf/1908.06174v3#page=2)
  supplies pointwise modularity. On dual numbers the two ordered
  equations produce a line over the coefficient algebra. The
  specialised unit has square different from one by the Weil bound.
  The Hom from the quotient to the line then has \(H^1=H^1_f\)
  by [Bloch–Kato, Corollary 3.8.4](https://virtualmath1.stanford.edu/~conrad/BSDseminar/refs/BKTamagawa.pdf#page=23).
  Level inertia is constant up to conjugacy.
  [Newton–Thorne, Theorem B(1)](https://arxiv.org/pdf/1912.11265#page=2)
  kills the resulting adjoint Selmer class. This excludes generic
  nilpotents. Flatness now kills the integral kernel.
  [Wiese, Corollary 4.2](https://arxiv.org/pdf/math/0612318#page=9)
  converts type to multiplicity at the indicated primes.

### The relation count with variable signs

Here and below the problem is the one at the start of [Minimal lifting
at two](#minimal-lifting-at-two). All dimensions in the count are over
the residue field. This gives a classical proof of the cancellation
in [Volume I, paper 2, §P3.d](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P3.tex)
and also treats scalar complex conjugation.

**Theorem (The missing tame equation).**
There is a presentation of \(\mathcal R/2\) by at most \(d\) equations
over the framed dyadic ring modulo two with additional formal variables,
of dimension \(d\). For dihedral image the apparent excess of one
in the unrestricted count disappears. With all tame signs variable,
one of their squares is redundant in the conormal space of the
global presentation, with the real condition already imposed.
If the special fibre is finite the equations
are parameters and its type is three. Neither finiteness nor detection
of the three classes in \(A\) is part of this count.

**The dyadic input in characteristic two.** For clarity one can dispense
even with the crystalline dimension argument of P10.1 here. Let \(D_0\)
be its six-minor ring modulo two. The entries of \(H,J\) and
\(t=\alpha-1\) detect every framed tangent by the binary finite flat
test in Volume I, paper 1, §3. Thus \(D_0\) surjects onto the local ring. The four
parameters \(t,H_{12},J_{21},H_{21}-J_{12}\) reduce it to
\(k[a,b,c]/(a,b,c)^2\), as is seen by taking the minors. Map to the
conjugates by a lower unitriangular shear of slope \(s\) of
\[
 H=\begin{pmatrix}0&U\\0&0\end{pmatrix},\qquad
 J=\begin{pmatrix}\alpha^{-1}-\alpha&v\\0&0\end{pmatrix}.
\]
This is injective. In initial degree in \(t,U,v\) the parameters
become \(t,U,y=vs^2,w=Us^2+v\). The spanning elements
\(1,H_{11},H_{21},J_{11}\) become \(1,Us,Us^2,vs\), independent
over the parameter field since \(y=Us^4+ws^2\) has degree four in
the transcendental \(s\) over \(k(t,U,w)\). This proves freeness
and type three.

These conjugates actually occur on every Artinian truncation of the
target. Prescribe Frobenius \(F=\alpha I+J\) before the shear and take
an unramified extension of degree \(n\), a power of two killing \(F\).
The unit Kummer characters there, restricted to inertia, form the
regular binary module of the cyclic group of order \(n\). Indeed
residue units have odd order, and \(1+2x\mapsto\bar x\) gives the
residue field with its normal basis. The kernel \(1+4\mathcal O\)
gives just the unramified line modulo squares by the equation
\(y^2+y=x\) for a square root of \(1+4x\). Evaluation at the chosen
\(\tau\) over \(-1\) generates the dual regular module. It is
nonzero on the invariant line since \((-1,-1)_2=-1\), and the
cyclic binary group algebra is local with one-dimensional socle.
Map the dual module equivariantly to the additive coefficient ring,
sending this generator to \(U\), with Frobenius acting by
\(\alpha^{-2}\). This defines the upper inertia entry and extends
using the fixed Frobenius lift, since the unramified quotient is
procyclic free on that lift and the conjugation rule is exactly
\(\alpha^{-2}\). The binary finite flat test applies after the
unramified extension. The two triangular characters give the ordered
equations. Shearing back proves that the local surjection has zero
kernel. Only this special-fibre assertion is needed below.

**Presenting the global problem.** Write \(S=\{2,\infty\}\cup\{p\mid N\}\),
\(s=\omega(N)\), \(M=\operatorname{ad}^0\bar\rho\),
\(\eta=\dim H^0(\mathbb Q,M^\vee(1))\), and let \(g\) be the kernel
dimension of restriction on \(Z^1(M)\) from \(G_{\mathbb Q,S}\)
to the local groups, using one global frame. Start with \(D_0\)
and the following formal variables.

* At each tame prime take four. With the second basis vector fixed,
  two specify the first vector \(P_p y\) where \(P_p=\rho(\tau_p)-I\).
  In that basis \(P_p=E_{12}\). Two more give the upper entry and
  lower diagonal entry \(U_p\) of Frobenius, whose first diagonal
  entry is \(U_p^{-1}\). Defer \(r_p=U_p^2-1=0\).
* At infinity use two coordinates when conjugation is a transvection
  by taking \(y,cy\) as basis. When scalar, use three coordinates
  for a determinant-one matrix near \(I\) and impose trace zero,
  one equation by Cayley–Hamilton. Write \(z=0,1\) respectively.
* Add \(g\) variables dual to the relative tangent. This suffices
  by tangent surjectivity on coordinate rings. A tangent invisible
  at every place has zero mark variation, and conversely every
  global cocycle restricting to zero is allowed with fixed mark.

The power series extension has dimension \(d=4+4s+2+z+g\).
First impose the real equation if present. Let \(L\) be the remaining
kernel for the globally framed problem and \(\mathfrak n\) the
ambient maximal ideal. Push the small kernel \(L/\mathfrak nL\)
out by any linear functional, truncating by a sufficiently high
power of \(\mathfrak n\) first. Artin–Rees preserves that kernel.

**Why the signs save \(\eta\) equations.** In each such extension
lift the global matrices set-theoretically with determinant one.
The multiplication defect represents a class in \(H^2(G_{\mathbb Q,S},M)\).
At infinity and two the prescribed matrices are representations,
so both restrictions vanish. At a tame prime the prescribed lifts
have a single defect on the tame relation
\(F_p\tau_p F_p^{-1}\tau_p^{-p}\), namely \(r_p E_{12}\)
in the small kernel since \(U_p^{-2}-1=r_p\) there. Pair with a
global invariant \([B]\) in \(M^\vee(1)=\operatorname{End}(k^2)/kI\)
and write \(gBg^{-1}-B=d_g I\) in the residual action.
The local invariant is \(r_p B_{21}=r_p d_{\tau_p}\) in this basis.
Indeed the scalar pushout splits precisely when the relator vanishes
on lifts. Central changes in the lifts have zero effect since
\(1-p\) is even. This computes the binary local invariant by the
tame presentation, then by extension of scalars over \(k\)
(the omitted inertia has odd order on finite quotients).

Global reciprocity gives
\[
                   \sum_{p\mid N}d_{\tau_p}\,r_p=0
                       \quad\text{in } L/\mathfrak n L .
\]
The map from invariant classes to these coefficient rows is injective.
The additive character \(d\) is trivial at two. If its tame readings
vanish, it is unramified at every finite prime, hence zero over
\(\mathbb Q\). Absolute irreducibility then makes \(B\) scalar.
Thus the tame squares cost at most \(s-\eta\). In the dihedral
basis the odd rotations force a diagonal representative and every
reflection gives the same bit, so the sum of all squares vanishes
in this conormal space. This does not discard a local sign condition
on a separately prescribed local lift.

**Remaining relations.** On functionals killing the tame squares
the global defect lies in the kernel of restriction on \(H^2\).
When this vanishes, correct globally. The remaining discrepancies
with the prescribed local matrices lie in the cokernel on \(Z^1\).
Both tests are linear on the successive kernels, by taking the
defects with values in the small kernel before pushout. No nonzero
functional passes both. A compatible global lift would factor through
the framed quotient, with only changes of the \(g\) relative coordinates
by small entries. These cannot change the evaluated relations since
relative minimality excludes linear terms in those coordinates.

The sum of the two test dimensions is at most
\(g+3(|S|-1)+\eta\). Indeed restriction in \(H^2\) has cokernel
of dimension at most \(\eta\), \(\dim Z^1=3-h^0+h^1\), and the
global truncated Euler characteristic \(h^0_\infty-3\) equals the
sum of the local ones \(-3,0,\ldots,0,h^0_\infty\).
Use [Milne, Arithmetic Duality Theorems, I.2.8, I.4.10 and I.5.1](sources/milne-arithmetic-duality-2006.pdf)
and periodicity at the real place. Passing from one global frame
to a strict slice costs three equations by absolute irreducibility.
The total is at most
\[
 z+(s-\eta)+g+3(|S|-1)+\eta+3=d .
\]
In the finite case the parameter sequence is regular by the
Cohen–Macaulay calculation above. In particular a finite special
fibre has exactly three socle classes to test, regardless of the
dimension of the unramified tangent space.

### A joint weight-one quotient

Let \(p\equiv7\bmod8\) be prime and \(K\) cubic of discriminant
\(-p\), split completely at two. Use its \(S_3\) system with
\(k=\mathbb F_2\). Put \(h=\dim_k\operatorname{Cl}(K)/2>0\),
\(L=h(h+1)/2\), \(u=U_p-1\), \(t=T_2-1\). Let \(C\subset A\)
be the image of the good odd trace algebra and \(\mathfrak n\)
its radical. In particular we take the image inside the full
reduction, without assuming the odd order saturated.

**Theorem (Products from paired weight-one forms).**
There are \(h\) good odd traces \(V_i\) of residual transpositions
such that the \(1+h+L\) elements
\[
             1,\qquad V_i,\qquad V_iV_j\quad(i\le j)
\]
and their multiples by \(t\) are independent in \(A\). The \(tV_iV_j\)
are independent even modulo \(\mathfrak m_A^4\).
For a dyadic Frobenius matrix \(F\) as in Volume I, paper 1, §3, multiplication
by \(F-I\) injects the span of the \(V_iV_j\) into
\(M_2(\mathfrak n^3)\). In particular
\[
     \dim\mathfrak n^3\ge\lceil L/4\rceil,\qquad
     \dim A\ge\max\{2(1+h+L)+\lceil L/4\rceil,\ 4(h+L)-2\}.
\]

**Keeping one more coefficient.** For each nonzero binary class
character \(\lambda\) take the octahedral weight-one form \(f_\lambda\)
of Theorem 5.1 and the dihedral weight-one form \(g\) for the same
residual system. For the former the three conjugate square roots of
the class character give an \(S_4\)-extension with quartic
discriminant \(-p\). The inertia and real permutations are
transpositions. The complex lift of conductor \(p\) and its form
use [Bhargava–Ghate, Theorems 8.2(c1) and 2.1](sources/bhargava-ghate-exotic.pdf)
(Serre and Langlands–Tunnell). Both determinants are \(\chi_{-p}\).
Take their Fourier expansions **together** in
\[
 B=\{(a,b+c\pi)\in\mathbb Z_2\times\mathbb Z_2[\pi]:
                    a\equiv b\bmod2\},\qquad \pi^2=-2 .
\]
For projective orders \(1,2,3,4\) the octahedral traces are
\(\pm2,0,\pm1,\pm\pi\), respectively. The dihedral traces on
the corresponding \(S_3\) elements are \(2,0,-1,0\), except
that a double transposition projects to the identity.
At \(p\) Frobenius commutes with the linear inertia involution
and is diagonal in its eigenbasis. The projective decomposition
group is cyclic, lying in a torus, and the centralizer of the
transposition in \(S_4\) has exponent two. After adjustment by
inertia Frobenius is scalar of determinant one. Thus both invariant
line values are signs. This also follows for the dihedral form by
the same argument. The Euler recursions give all coefficients in \(B\).

A four-cycle gives \((0,\pm\pi)\). Hence good odd traces generate
\(B\) by Chebotarev, with basis \(1,v=(0,\pi),v^2=(0,-2)\).
In particular \(D=B/2B=k[v]/v^3\). Reducing the two orders
separately would kill \(v^2\).

Multiply the pair by the principal norm theta series, congruent
to one modulo two. This gives a weight-two form over \(B\).
Indeed the three coordinate expansions are integral by the preceding
calculation and lie in the weight-two space over \(\mathbb Q_2\)
by coefficient descent. Use the Fourier lattice in each coordinate.
Write \(G\) for the reduction. Odd good operators act by the paired
traces. The weight-one recursion gives
\[
       T_2G=a_2G+G(q^2),\qquad T_2G(q^2)=G,\qquad
       a_2=(2,a_2(f_\lambda))\bmod 2B\in(v^2).
\]
Here the octahedral Frobenius projects to the identity in \(S_3\).
The pair is free over \(D\) by its first two coefficients and
belongs to the indicated block by its residual operators. Thus
there is a quotient
\[
             A\twoheadrightarrow
       D[t]/(t^2+(1+t)a_2)
\]
of length six, free over \(D\) on \(1,t\). Its fourth radical
power is zero. In this quotient \(u\in(v^2)\) by the sign calculation.
Also \(H=\rho(\tau)-I\) goes to zero. Indeed for every global \(g'\)
the paired traces at \(\tau g'\) and \(g'\) agree by unramifiedness
at two. Chebotarev transfers the identities to the traces over
\(C\), after projection to \(D\), and four residual basis matrices
give a perfect trace pairing. In particular no representation
over a product of reduced residue fields is being substituted for
the paired order.

For a good transposition the coefficient of \(v\) is \(\lambda\)
on the degree-two prime of \(K\), by squaring Frobenius on the
two exchanged roots. In fact the trace equals this bit times \(v\).
Choose primes giving a basis of class readings. They span since
every nonzero character detects a four-cycle. The functions
\(\lambda_i\lambda_j\) with \(i\le j\) are independent on the nonzero
binary vectors by testing singletons and pairs. The product of
the length-six quotients now proves the asserted independence.
In this product the image of \(uA\) has dimension at most two,
spanned by the single tuple \(u\) and \(tu\). Thus
\(\dim A/uA\ge 2(h+L)\). The Fricke quotient formula of Volume I, paper 1, §2
gives \(\dim A=2\dim A/uA-2\), since the imaginary quadratic class
number is odd by genus theory.

**A product invisible on the pairs.** Let \(b\in C\) project
nontrivially to some \(D\). If \(b(F-I)=0\), lift to the full
integral order, writing \(\widetilde b(\widetilde F-I)=2Q\).
Put \(P=\rho(\tau)+I\) integrally. We have
\(\operatorname{Tr}P=2\) and \(P\widetilde F=\alpha P\) by the
ordered equation, since \(\chi_{\rm cyc}(\tau)=-1\).
Multiply by \(P\), take traces and cancel two in the torsion-free
order. Reduction gives
\[
                       bt=\operatorname{Tr}(HQ).
\]
The right side vanishes on the pair, while \(bt\ne0\) there.
The argument also works for \(F_*=F\rho(\tau)\), since
\(P\rho(\tau)=P\). The matrix entries of \(F-I\) belong to
\(\mathfrak n\) by trace descent, so taking \(b\) in the indicated
product span proves the injection. Finally \(\mathfrak n^3\)
vanishes on all pairs and adds its entire dimension to the first
lower bound.

### A minimal comparison with one unramified plane direction

To compare lengths, we need both Galois equations and classes on forms. The sign count
bounds the number of equations. The paired forms detect a cubic
class which the sign count alone cannot see. We now get all three
classes without a modular-symbol lower bound.

**Theorem (A length-twelve comparison with even class number).**
Keep the prime cubic hypotheses above. Assume the ordinary \(2\)-class
group of \(K\) is \(C_2\). Use a basis \(-1,a,\eta\) of classes of
even finite valuation, with \((a)=\mathfrak b^2\) for the nonzero
class in \(\operatorname{Cl}(K)[2]\) and \(\eta\) a unit. Require
the following rows in a common ordering of dyadic places. The first
two columns are the three binary Hilbert symbols against \(-1,2\),
and the last reads the nonsquare unit bit at the ramified prime
over \(p\).
\[
 \begin{array}{c|cc|c}
       &\varepsilon&\gamma&u\\ \hline
 -1    &111&000&1\\
 a     &000&101&0\\
 \eta  &001&\sigma\sigma0&0
 \end{array}
 \qquad \sigma\in\{0,1\}.
\]
Thus the unit residues are \(117\) or \(557\).
Then \(\mathcal R\xrightarrow{\sim}\mathcal T\) integrally.
The full special fibre has length twelve, embedding dimension four,
type three and presentation
\[
 A\simeq k[U,V,X,T]/(U^2,UV,UT,XV,XT,T^2+V^2+TV^2,X^3+V^3).
\]
The associated graded presentation drops just \(TV^2\) from the
quadratic equation. In degree one \(U=u\), \(V,X\) are the trace
coordinates dual to \(a,\eta\) and \(T=t+\sigma(X+u)\). The socle
has basis \(UX^2,V^3,TV^2\) with \(V^3=X^3\ne0\).
The filtered correction cannot be removed by any coordinate change.

**First, the upper bound in the universal ring.** Write
\(R_2=\mathcal R/2\), with maximal ideal \(\mathfrak m\).
Use the row injection of Volume I, paper 1, §3 on the universal tangent.
Conjugation permutes the three nonzero square-zero binary matrices,
so Shapiro gives a Kummer class on \(K\). The extra basis change
by a diagonal matrix unit removes the discriminant class, hence
the possible odd valuation at the simple prime over \(p\).
The trace condition removes ramification at the other prime,
and finite flatness gives even dyadic valuations. The only other
coordinate is the unit mark. Good traces detect the representation
by the four-matrix pairing. Accordingly \(u,V,X,t\) span the
cotangent even if some directions are missing. We take \(V,X\)
in good trace shifts. In the paired quotient \(V=v\bmod v^2\)
and \(X=u=0\bmod v^2\), since the paired first variation is
the class of \(a\). Indeed \(a\) is unramified at finite places,
its signed square norm is positive by the dyadic bits, and its
half ideal prevents it from being square.

Match places \(1,2,3\) to \(n_3,n_2,n_1\) of Volume I, paper 1, §3. Put
\(E=E_{12},\ G=I+E_{21}\). To first order
\[
 H=uI+XE,\qquad F-I=VG+\sigma X(I+E).
\]
Replace \(F\) by \(F_*=F\rho(\tau)^\sigma\).
Its first variation is \(VG+\sigma(X+u)I\). It has unchanged
ordinary trace by the local trace identity modulo two. The ordered equation
\(H(F_*-\alpha I)=0\) gives the four mixed quadrics since
\(I,E,G,EG\) are independent. The determinant of \(H\) and
\(\det(F_*-I)=t^2/(1+t)\) give the two remaining quadrics.

**Two obstructions in the same cubic equation.** Work modulo
\(\mathfrak m^4\). We give the cochain calculation to specify
exactly where the argument differs from [the cyclic quartic
case](#two-nonscalar-directions-at-3407). On the copy of \(G_K\)
fixing \(E\) normalise inertia at the simple prime to \(I+E\).
Write \(s=\chi_{-p}\), \(A_g=\rho(g)_{11}, B_g=\rho(g)_{12}\),
\(Z_g=\rho(g)_{21}/A_g\) and, to first order,
\[
 \rho(g)=\left(I+\begin{pmatrix}d_g&p_g\\c_g&d_g\end{pmatrix}\right)
                 (I+s_gE).
\]
The fixed permutation coordinate and the sum of the other two give
\[
 d_g+p_g=\chi_{-1}(g)u+\chi_a(g)V+\chi_\eta(g)X,\qquad
 c_g=\chi_a(g)V+\chi_{-\eta}(g)X.
\]
Use the norm characters for the total sum and the normalised
inertia to remove the ambiguity by \(s\). Also
\(d_g+\chi_{-1}(g)u\in\langle X,V\rangle\) to first order.
Indeed if both vanish only a scalar twist and a pure mark remain,
and a conjugation preserving \(I+E\) centralises \(\bar\rho(G_K)\).

The determinant gives \(Z_{gh}=Z_g+Z_h/(A_g^2+A_gB_gZ_h)\).
Expanding gives
\[
 \partial Z(g,h)=s_g Z_h^2+d_g^2 c_h+p_g c_h^2+s_g c_h^3.
\]
As \(\partial d(g,h)=s_gc_h\) to first order, adding \((A-1)^2\)
removes the first term. Adding \((X^2+V^2)d\) removes the last.
Using \(XV=uV=u^2=0\) in degree two yields
\[
 \partial\big(Z+(A-1)^2+(X^2+V^2)d\big)
 =(\chi_a\smile\chi_a)V^3+
   (\chi_\eta\smile\chi_{-\eta})X^3.                         \tag{*}
\]
Indeed \(d_g^2c_h=(d_g+\chi_{-1}(g)u)c_h^2\). The computation
uses no lower bound for any graded piece.

If the cubes differed, a binary functional on \(\mathfrak m/\mathfrak m^4\)
would read one on just one of them. Applying it to (*) gives a
primitive \(z\) for that single cup product. It vanishes on all odd
inertia. At the simple prime this follows from the chosen basis,
at the ramified prime from the square of the tame generator and
elsewhere from unramifiedness. At two, after unramified extension
killing the unit class \(5\), the cup cochains vanish and \(z\)
is a character factoring through the finite matrix image. It is
therefore a unit character by the finite flat test. Both possibilities
are impossible.

* For the \(V^3\) reading, \(\chi_a+2z\) is a cyclic quartic
  character lifting \(\chi_a\), unramified away from two and
  infinity. Locally at two subtract an unramified quartic lift
  of the low bit. The remaining even character divided by two
  is a unit character, as can be checked after further unramified
  extension killing the lift. Valuation parity is unchanged there.
  Hence the quartic character kills \(1+4\mathbb Z_2\) at each
  dyadic place by the quadratic Hilbert formula. Change \(a\)
  by a square to make \(\mathfrak b\) prime to two. Then \(a\)
  is positive at the real place and \(1\bmod4\) at two.
  Reciprocity makes the value on \((a)\) zero. It also equals twice the value on
  \(\mathfrak b\), hence two modulo four,
  since the unique nonzero ordinary quadratic character detects
  the order-two class. This is the step that would fail for a
  cyclic class group of order divisible by four.
* For the \(X^3\) reading construct the primitive directly
  for both rows. We need only the valuations after unramified
  extension. Let \(w^4=\eta,\ l^2=-\eta\). Read the sign of
  \(g(w)\) relative to \(w\) or \(l/w\) according as \(g\)
  fixes \(w^2\) or not. Add the pointwise product
  \(\chi_\eta\chi_{-\eta}\) to put the cup in the stated order.
  This primitive is unramified on odd inertia. At the first two
  dyadic places \(\eta\) becomes square after unramified extension,
  so one reads a square root of the unit \(w^2\). At the third,
  \(-\eta\) is square and \((w+l/w)^2=2l\) gives odd parity.
  This calculation after unramified extension covers \(557\)
  even though the original cup need not vanish as a local cochain.
  Any other primitive differs by a global quadratic character.
  Its parity divisor would have to be the third dyadic prime
  modulo two. That prime is nonzero in \(\operatorname{Cl}(K)/2\)
  by the reading of \(a\), a contradiction.

Thus \(X^3=V^3\) in degree three. Multiplication by any generator
kills this common value, using either expression. The quadrics
now give \(\mathfrak m^4=0\) by Nakayama, with successive spanning
sets of sizes \(1,4,4,3\). In degrees two and three these are
\[
          uX,\ X^2,\ V^2,\ TV
       \qquad\text{and}\qquad uX^2,\ V^3,\ TV^2 .
\]

**The lower bound on forms.** In the paired quotient \(V^2=v^2\)
and \(TV^2=tv^2\ne0\). The integral trace argument with \(b=V^2\)
gives \(V^2(F_*-I)\ne0\) in the full block. Its first-order matrix
factor and the mixed quadrics give \(V^2(F_*-I)=V^3G\) exactly
since the fourth power vanishes. Hence \(V^3=X^3\ne0\).
It dies on the pair, proving independence from \(TV^2\).

In the graded block, \(X^2,V^2,TV\) are independent by multiplying
first by \(V\), then by \(X\). Likewise \(X,V,T\) are independent.
If \(u\) lay in their span in degree one, multiplication by \(V\)
would leave just a multiple of \(X\), hence zero by \(u^2=0\).
Then \(u\in\mathfrak m_A^2\), so the third layer has dimension two,
and \(uA\) has dimension at most three. Fricke would give length
at most eight, against at least nine. Thus the embedding dimension
is four. If \(uX\) were dependent in degree two, multiplying by
\(V\) would give \(uX=cX^2\). Multiplying by \(u\) and by \(X\)
gives \(uX^2=0\) and \(c=0\). Then \(u\mathfrak m_A\) lies in
the two-dimensional third layer, again impossible. Thus the length
is at least eleven, even by Fricke and at most twelve. Equality
forces the asserted graded presentation. Direct multiplication
shows the socle is precisely the third layer.

The surjection is an isomorphism modulo two. For its integral
kernel \(I\) we have \(I\subset2\mathcal R\) and
\(I\cap2\mathcal R=2I\) by torsion-freeness of \(\mathcal T\),
so \(I=0\). One can also identify the parameter test explicitly.
The two matrices and mark see all four linear coordinates, so
\(D_0\to R_2\) is onto. Take three kernel equations eliminating
the three independent linear redundancies in the seven coordinates.
After this elimination the six minors give precisely the six
quadrics above to initial order (changing Frobenius by inertia
adds a multiple of \(H\) to \(J\) to first order).
Take a fourth kernel equation lifting the cubic initial relation
proved in (*). Such a lift exists by the graded relation. In fact
the fourth power vanishes upstairs, so one can take the sum of
the cubes of any two lifts of \(X,V\). The resulting quotient has length at most twelve
and maps onto \(A\). Thus these are parameters and the three
Koszul classes of P10.1 map onto the displayed top layer.

**Recovering the filtered relation.** Inside the full special fibre
take the following specific lifts of the degree-one coordinates.
Write \(s=\operatorname{Tr}F_*\) and
\[
 H=\begin{pmatrix}U&X\\ c&U\end{pmatrix},\qquad
 J_*=F_*-\alpha I=\begin{pmatrix}d&b\\ V&d+s\end{pmatrix}.
\]
Thus \(U=u\bmod\mathfrak m_A^2\), \(d=V+T\bmod\mathfrak m_A^2\),
\(c,b\in\mathfrak m_A^2\), and the quadratic part of \(s\) is
\(V^2+\sigma X^2\). The pair sees \(V^2,TV\) independently in
degree two and kills \(UX,X^2\) there. Indeed its associated graded
has relations \(v^3=0,\ t^2=v^2\), since the paired first
variation \(Gv\) has determinant \(v^2\). As \(H\) vanishes on the
pair, \(c\) is a combination of \(UX,X^2\) modulo the third power.
But \(Xc=U^2=0\) by the determinant and the exact sign square,
and \(UX^2,X^3\) are independent. Hence \(c\in\mathfrak m_A^3\).

The decisive entry is \(b\). On the pair it equals \(v^2\).
To see this before reduction use the joint Artin representation
over \(B\) by the four-matrix lemma. Stable lattices have the
same absolutely irreducible reduction by their traces. Reduction
to \(D\) agrees up to strict conjugation with the projection
of the odd trace representation by the same lemma. Lift the
change of basis to \(B\). The dihedral Frobenius is \(I\) and
the octahedral one is projectively nontrivial since \(Gv\)
is nonscalar. It projects to the identity in \(S_3\), so is
projectively an involution, with trace zero and determinant one.
Write its first diagonal, upper and lower entries as
\[
            A_0+A_1\pi,\qquad B_0+B_1\pi,\qquad C_0+C_1\pi.
\]
The joint order and the linear coefficient \(G\) make \(A_0,A_1,C_1\)
odd and \(B_0,B_1,C_0\) even. The coefficient of \(\pi\) in
the determinant identity gives
\[
               B_0C_1+B_1C_0=-2A_0 A_1.
\]
Consequently \(B_0\equiv2\bmod4\). The upper entry of the pair
reduces to \(v^2\) as claimed. This uses the integral order only
for the two weight-one forms.

It follows that \(b=V^2+\beta X^2+\gamma UX\bmod\mathfrak m_A^3\).
In particular \(bV=V^3\). The equations \(HJ_*=0,\det J_*=0\)
now give
\[
 UV=U(d+s)=0,\quad XV=Us=\sigma UX^2,\quad
 X(d+s)=Ub=\beta UX^2,\quad d^2=ds+bV=TV^2 .
\]
In the last equality \(ds=(V+T)(V^2+\sigma X^2)=V^3+TV^2\).
Put \(V'=V+\sigma UX,\ T'=d+s+V'+\beta UX\).
Then \(UV'=UT'=XV'=XT'=0\),
\((T')^2+(V')^2=T'(V')^2\) and \(X^3=(V')^3\).
These relations span a quotient of length at most twelve by
reduction of monomials, giving the full presentation on dropping
primes. The change from \(u\) to \(U\) preserves the linear class
of the tame sign. It need not preserve its higher coefficients.

Even an unmarked isomorphism cannot remove the correction. Since
\(\mathfrak m_A^4=0\), squaring is well-defined from
\(\mathfrak m_A/\mathfrak m_A^2\) to \(A\). Its kernel has dimension
one, whereas in the graded algebra it has dimension two. Indeed
the extra kernel vector \(T+V\) of the graded square has actual
square \(TV^2\ne0\).

**Dependency check.** The proof uses the construction of the
surjection in [the refined comparison](#the-refined-deformation-problem)
only. Representability uses strict equivalence and closure under
subquotients. On forms, the good and tame formulas are
[Darmon–Diamond–Taylor, Theorem 3.1(a,b,e)](sources/darmon-diamond-taylor-fermat.pdf).
Part (f) excludes the prime two. Instead use the ordinary
multiplicative and étale pieces of the good reduction Jacobian
([Wiese, Theorem 2.1(a)](https://arxiv.org/pdf/math/0612318))
and Eichler–Shimura on the étale quotient, as in the
[ordinary lattice argument](HECKE_SLICE_PROFILES.md#completeness-for-a-two-prime-family).
The integral identities follow by injection into the product
of the classical factors. Commensurability with the Tate lattice
and closure and quotient in finite flat torsion give finite
flatness on every Artin quotient. The weight-one forms use the
class theta series and the complex octahedral theorem above.
For localisation and the even length identity use the dihedral
[Fricke quotient](HECKE_COTANGENT_DIRECTIONS.md) with
\(|P|=1\) and \(\psi\) of order three. This uses the fixed-point
torsor, the Hecke action on residues, the weight-one doubling
criterion [Wiese, Lemma 2.5(b)](https://arxiv.org/pdf/1102.2302)
and coefficient duality. No characteristic-zero modularity
lifting, patched finiteness, adjoint Selmer vanishing, or prior
integral comparison enters.

**Field certificates.** The [checker](hecke-slice-profiles/replay/check_minimal_cubic_twelve.py)
uses Python 3 and PARI/GP with unconditional class-group and
unit certification. It squares a class generator and adjusts a
generator of the principal ideal by units. It checks the three
joint rows, the class of each dyadic prime and the graded and filtered
monomial counts and square ranks independently of Hecke data.

| \(\sigma\) | \(p\) | Defining polynomial |
|---|---:|---|
| 0 | 4799 | \(y^3-y^2+4y+52\) |
| 1 | 5591 | \(y^3-7y-58\) |
| 1 | 6967 | \(y^3+19y-4\) |
| 1 | 7351 | \(y^3+y-66\) |
| 1 | 10079 | \(y^3+11y-36\) |
| 1 | 36791 | \(y^3-13y-76\) |

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_minimal_cubic_twelve.py
~~~

These are six instances of the criterion. Infinitude of the primes
satisfying the rows is open here. At higher class rank the paired
quotients see all the binary quadratic products in the unramified
directions. The count alone gives no uniform control of the next
obstructions or of the image of the entire socle.

## Minimal dihedral comparison at arbitrary odd order

**Theorem (Minimal dihedral comparison).**

Let \(N>4\) be squarefree,
\(N\equiv7\bmod8\). Induce an unramified odd-order character of
\(k_0=\mathbb Q(\sqrt{-N})\), nontrivial but trivial above two.
Write \(k\) for the residual trace field, \(\Omega\) for the dihedral
field and \(V=\operatorname{ad}^0\bar\rho/kI\). Assume

* \(P=\operatorname{Cl}(k_0)[2^\infty]\) has exponent dividing two,
* \(\operatorname{Hom}_{\mathbb F_2[\operatorname{Gal}(\Omega/\mathbb Q)]}
  (\operatorname{Cl}(\Omega)/2,V)=0\).

The second condition is equivalent to vanishing of the everywhere
unramified plane classes, with trivial restriction at infinity.
Odd class number of a reflection field suffices by Shapiro.

The minimal refined ring over \(W(k)\) is isomorphic to the integral
weight-two block of trivial character. Use cyclotomic determinant,
trace two on level inertia, finite flatness and both ordinary
identities at two, with the unit included as a variable. For the
good odd trace ring \(C\) in the special fibre \(A\), put
\(r=\dim_k C/(1+U_p:p\mid N)\). Then
\(\dim_k A=2r|P|\), \(\dim_k(1+W_N)A=(r-1)|P|\), \(r\ge2\),
type is three and residual multiplicity is two. Over the group
algebra of \(P\) the trace factor has relations
\(u_0^2=u_0x^{r-1}=0,\ x^r=u_0 f(x)\), with \(f\) of order
at least two modulo \(x^{r-1}\). The full factor adjoins one
socle generator. For nonsplit rotations over \(k\), including
inducing orders three and five, \(f=0\).

[Proof in Volume I, paper 3, P9](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/P9.tex).
Reciprocity bounds the plane readings by an isotropic line.
For descent, write the total shift as \(u'+yv\) over one genus
variable \(y\) with \(y^2=0\). On the Fricke cohomology downstairs
the map from the kernel of \(v\) to its cokernel is invertible
by freeness upstairs. Nilpotence forces \(v\) to act as zero.
This gives the length after removing all genus shifts. In the
integral negative Fricke image the genus norm times the ordinary
unit still distinguishes the two class copies. Thus the last
lower coefficient survives. In a rotation eigenbasis, normalise
the upper left entry of the matrix relative to the residual
representation to one. The first even error in the off-diagonal
entries is a plane cocycle, killed by the inertia normalisation
and the isotropic bound. For nonsplit rotations the two leading
off-diagonal inertia entries are conjugate up to scale and nonzero.
The trace identity then removes the correction by parity.
[The proof](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/P9.tex)
leaves the case of split rotations open.

The [four Galois equations](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/P9.tex)
prescribe the other inertia entry, both off-diagonal Frobenius
entries and its first diagonal entry in the sheared frame.
Together with the squares of the genus shifts they give parameters
passing the P10.1 rank test. To avoid importing extra relations
from the target, reduce the minors only modulo the radical times
the presentation kernel before applying Nakayama. This argument
uses neither patched inputs nor a numerical Hecke length.

### Four minimal levels

For a unit with nonzero projected inertia, the trace of the product
of its inertia and Frobenius matrices is nonzero precisely at depth
two. The [PARI/GP check](hecke-slice-profiles/replay/check_minimal_dihedral.py)
first certifies the fields, polygon order and unit readings. It then
bounds the depth by the rational plus symbol characteristic polynomial
at one prime. The symbol column counts binary dimensions, including
the degree of the residue field.

| Level | Inducing order | Order of P | Unit test | Symbol cut | Depth | Length over k |
| ---: | ---: | ---: | --- | --- | ---: | ---: |
| 1319 | 5 | 1 | 2 | 8 at 3 | 2 | 4 |
| 2039 | 5 | 1 | at least 3 | 12 at 3 | 3 | 6 |
| 7279 | 5 | 2 | 2 | 16 at 5 | 2 | 8 |
| 4119 | 3 | 2 | at least 3 | 12 at 5 | 3 | 12 |

Splitting rational plus symbols by the two original signs before
reduction gives ranks \(2,4,4,2\) at 4119 and \(1,3,3,1\) over
the coefficient field at 7279, in order \(++,+-,-+,--\).
At 7279 the binary ranks are twice these. The check compares
[Theorem D](#the-integral-sign-lattice) with each primary cut
at 5. It does not measure integral lattice indices.

These are internal calculations. The cases at 2039 and 4119 use
the symbol bound to give the exact depth. The comparison itself
is a written argument. It does not cover an arbitrary dihedral
induction trivial at two.

## Adding each prime once

**Theorem (The old quotient and the smooth case).**
For weight two, trivial character, odd squarefree \(N\), absolutely
irreducible residual system of prime-to-2 conductor \(N\), and a finite
set \(Q\) of primes away from \(2N\), the old image at \(N\prod_{q\in Q}q\)
from a full integral base block \(B\) is
\[
 B[U_q:q\in Q]/(U_q^2-T_q^{(0)}U_q+q:q\in Q).
\]
Keep all new marks together. For nonzero residual traces at every
added prime this gives the full upper order. This condition is
equivalent to formal smoothness at the chosen roots for the local
framed marked matrix problems with cyclotomic determinant. It says
nothing about unobstructedness of the global deformation problem.

See [Theorem I.1.4.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/comparison.tex). The proof
uses the two old translates at each prime, recovery of the old trace
as \(U_q+q/U_q\), and exclusion of new lines by the trace
\(\pm(q+1)\). At a repeated root a residual transvection gives
the relation \(b(U_q+1)^2=0\) in characteristic two with \(b\)
the free inertia entry. For scalar residual Frobenius incompatible
off-diagonal directions already obstruct lifting modulo a cube.

The [relative symbol calculation](hecke-slice-profiles/replay/check_squarefree_431.py)
starts with the cubic \(x^3-x-8\) at \(431\).
The added primes \(13,37\) are both 5 modulo eight with
\((431/q)=-1\) and transposition Frobenius. The old operators
\(T_{13}^{(0)},T_{37}^{(0)}\) agree and are nonzero in the mod-2
algebra of length four. Both old quotients have length eight.

| Level | Relative dimensions through the two cuts | Full Hilbert function | \((T_3+1)^2\) |
| --- | --- | --- | --- |
| 431 | 73, 8, 8 | 1, 3 | zero |
| 5603 | 1009, 36, 32 | 1, 4, 4, 3, 3, 1 | zero |
| 15947 | 2737, 124, 48 | 1, 4, 6, 6, 5, 2 | nonzero |

The cuts are the generalised kernels of \(T_3+1,T_5+1\).
The commuting nilpotent shifts generate with the identity an algebra
of half the final homology dimension in each case. The integral
primary projector and coefficient pairing give the matching upper
bound. The pair disproves determination by these mod-2 data at a
repeated root. It does not test a global smoothness assumption.
The square-level twist comparison below has different local conditions.

## Predictions from the simple prime above q

For the residual system of \(y^3-y-8\) at 431 use the marked
weight-two problem at \(431q\) with \(U_q=1\) residually. Order the
dyadic places by the residues \(3,1,5\) of \(\eta=6y-13\).
Use the generator \(x_q\) of the simple prime above \(q\) that
is square at the ramified prime over 431 and at the degree-two
prime over \(q\), modulo squares. The unit \(\eta\) is nonsquare
at the latter. Both primes are \(5\bmod8\), \(1\bmod3\)
and inert in the quadratic field.

| \(q\) | \(431q\) | \(x_q\) | residues mod 8 | predicted length | predicted \((T_3+1)^2\) |
| --- | --- | --- | --- | --- | --- |
| 181 | 78011 | \(-19y^2+37y+9\) | 1,7,5 | 16 | zero |
| 373 | 160763 | \(-9y^2-5y+53\) | 5,3,5 | 20 | nonzero modulo the radical cube |

The predictions use the ordinary equations with the free 431 sign.
For 175 the quadratic system closes after taking sign coinvariants.
For 535 it leaves one square, and the second slope at the middle
dyadic embedding is predicted to kill the next power.
The two rows are fixed before attempting their modular symbols.
The cases \(q=13,37\) were known controls.

## Predictions over three further cubic fields

In each row order the dyadic places by a norm minus one fundamental
unit with residues \(3,1,5\). Use the same normalisation at the
ramified prime over \(p\) and the quadratic prime over \(q\) as
above. The three fields have class number one. In each, 3 is inert
and \((3/q)=1\). These predictions precede the upper symbol checks.

| \(p,q\) | Defining polynomial | \(x\) | Residues | Length | \((T_3+1)^2\) |
| --- | --- | --- | --- | --- | --- |
| 503,37 | \(y^3-13y-20\) | \(-3y^2+y+49\) | 571 | 16 | zero |
| 1559,37 | \(y^3+y^2-30y+56\) | \(63y^2+193y-1543\) | 553 | 20 | outside the radical cube |
| 1607,11 | \(y^3+y^2-18y-40\) | \(71y^2+403y+607\) | 131 | at least 28 | outside the radical cube |

Delete the unique entry in \(3,7\). Unequal remaining entries
predict 16 and two fives predict 20. Two ones predict at least 24.
In the last row the relative norm from \(K(\sqrt{-1607x})\) to \(11x\)
gives an extra test. On the first and third dyadic places its
components read opposite bits against \(-2\). The trace at the
quadratic prime over 11 is a nonsquare unit. Correcting by the
fundamental unit cancels the difference. This predicts that even
length 24 is too small, without prescribing the final length.

## Prediction with a nonprincipal prime

Take \(p=1999,\ q=17,\ a=59\). For \(y^3-17y-32=0\) the
class number is five. The simple prime above 17 is nonprincipal.
Its fifth power has normalized generator \(-27y^2+63y+277\),
with residues \(1,5,3\) in the order \(3,1,5\) of
\(\eta=-y^2+3y+9\). The prime 59 is inert in the cubic field,
is \(3\bmod4\) and satisfies \((59/17)=1\).
Deleting the third residue predicts length 16 at 33983 and
\((T_{59}+1)^2=0\). This prediction precedes the symbol calculation.

## Predictions at 7327 and 175547

The field calculation below calls **length 28 at 7327** and
**length 32 at 175547** in the full block with added root one.
The first nonzero lower coefficients after the inertia shear
are predicted in degrees four and five respectively.

| Base and added prime | Cubic | Generator of the simple prime | Unit | Residues ordered by unit 3,1,5 |
|---|---|---|---|---|
| 431, 17 | \(y^3-y-8\) | \(19y^2-y-87\) | \(6y-13\) | 171 |
| 503, 349 | \(y^3-13y-20\) | \(-y^2-y+21\) | \(-8y^2+14y+83\) | 131 |

The input is arithmetic. I found no prior block calculation for
either pair in the project. In particular the earlier norm search
at 7327 supplied field data only. The known length at 17677 is
a control and is excluded from the blind tests.

In the normal closure \(\Omega\), take
\(L=\Omega(\sqrt{x_2},\sqrt{x_3})\). Restriction to \(G_L\)
makes slope coefficients through degree six characters. Use
Hilbert reciprocity against \(S\)-units for \(S\) above \(2q\).
The three fibres with four places each are the two completely
split dyadic fibres and the fibre dividing \(x_1\) at \(q\).
In deck coordinates \(b,d\) put \(C=b+d\) and \(R=bd\).
Allow an independent translation on each fibre. Inertia readings
in degrees three to six there are \(C,0,R+tC,C(d+u)\) for
unknown constants \(t,u\) per fibre. At 7327 the cubic lower
entry vanishes. Assuming the fourth vanishes forces zero scalar
quadratic coefficient, then the degree-five reciprocity equations
are inconsistent. At 175547 the third and fourth lower entries
vanish. Including the first-order conjugation constraint at the
ramified dyadic places forces the fifth to be one. The field-only
solver and proof below specify the local rows.

## Prediction at 97079

Take \(p=503,\ q=193,\ a=3\). In \(K\) given by
\(y^3-13y-20=0\) the generator \(x=5y^2-11y-43\) has residues
\(1,7,1\) in the order \(3,1,5\) of the norm minus one unit
\(-8y^2+14y+83\). The cubic norm test gives zero. At both
nonexceptional places the two components have residues \(3,5\)
and the correction at the quadratic prime is trivial.

In the normal closure put the exceptional conjugate \(x_1\) first.
For a solution of \(C^2-x_3 H^2=x_2\) the valuation corrections
are even. Both components have residue 3 at each place with
\(x_1\) exceptional. The norm cochain reads zero on the
Frobenius square at the prime dividing \(x_1\). This predicts a
nonzero fourth lower coefficient. The field-only prediction,
before computing the upper modular symbols, is **exact length 28**
and \((T_3+1)^2\) outside the radical cube. The predicted first
vanishing power in the pure coefficient ring is the fifth.

## Distribution at a repeated root

**Theorem (Distribution at a repeated root).**
Let \(K\) be cubic of prime discriminant \(-p\), \(p=7\bmod8\),
with 2 split, odd class number \(h\) and a fundamental unit of
norm minus one with ordered residues \(3,1,5\). Take an odd prime
\(q\) inert in the quadratic field with the unit nonsquare at the
degree-two prime over \(q\). These primes have density one quarter
and the same nonzero old mod-2 trace. Use the weight-two block at
\(pq\) with residual \(U_q=1\).

Generate the \(h\)-th power of the degree-one prime over \(q\).
Normalize the generator to be square at the ramified prime over
\(p\) and 1 modulo four at the first dyadic place. Delete the
unique entry of 3 or 7 from its residues modulo eight. For a fixed
prime \(a=3\bmod4\) inert in \(K\), impose \((a/q)=1\) to test
\(Z=T_a+1\).

| Remaining pair | Length | Relative density | Product |
| --- | --- | --- | --- |
| 1,5 | 16 | 1/2 | \(Z^2=0\) |
| 5,5 | 20 | 1/4 | \(Z^2\notin\mathfrak m^3\) |
| 1,1 | at least 24 | 1/4 | \(Z^2\notin\mathfrak m^3\) |

The length proportions apply with or without the symbol condition
on \(a\), even after fixing any odd \(q\bmod8\).
[Theorem I.1.5.3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex) gives a
relative norm test distinguishing length 24 from at least 28 in the
last row. The integral comparison at every depth uses
the refined universal problem with the mark at \(q\), finite flatness
and chosen ordinary unit at two. No smoothness at \(q\) is assumed.

The proof compares trace forms to replace the moving residue at
the degree-two prime by fixed ray conditions. The ray group modulo
squares has seven free coordinates before the two eligibility tests.
The ordered matrix equation uses sign freeness at \(p\) and the old
quotient to force the next pair of powers whenever a column is missing.
The norm test corrects valuation parity and then uses the square of
Frobenius at \(q\) to remove a remaining unit ambiguity. At \(431,37\)
the odd dyadic correction forces length 24. At \(1607,11\) the
unit correction cancels the reading, so the proof gives at least 28.
The all-order test uses the lower entry \(\ell\) of the
adjusted dyadic Frobenius after the inertia shear. In either
equal pair put \(j=1+\operatorname{ord}_c\ell\). The length
is \(4(j+2)\). The proof compares the same matrix identity
modulo \(uI^2\) and modulo \(u\). In the first quotient the
old sign forces \(vc^j\ne0\). In the second, killing \(v\)
forces \(c^j=0\). The pure trace ring has length \(j\).
Lemma 3.5(2) keeps the trace term \(\epsilon vc\,m_0\) and
shows that the second row of the pure product is a multiple of
the first one. This is the step shared with the prime-level
matrix calculation. The \(v\)-layers and the old quotient supply
the extra dimension bounds here. The common
[field stopping rule](HECKE_PRIME_DEPTH.md#one-field-calculation-for-both-depths)
then computes the precision from finite Galois data. In
[Theorem 3.6](HECKE_PRIME_DEPTH.md#dyadic-contact) the trace
difference on the flat ring is independent of the Frobenius
lift. Theorem 5.4 identifies its order with \(j\). This
description applies after fixing both tame marks. The term
involving \(vc\) remains necessary before doing that.

For all eligible primes, put \(j=2\) for the unequal pair.
Fix \(U_p=U_q=1\). The comparison gives the same quotient as in
the prime-level calculation, namely
\(\mathbb F_2[c,z]/(c^j,cz,z^2)\). For equal bits the proof gives
a basis \(1,c,\ldots,c^{j-1},t\) with \(t=\alpha-1\).
In the sheared matrices the upper inertia entry generates \((c)\),
so the first row of the ordered identity gives \(c\ell=cz=0\)
for \(z=\alpha+M_{22}\). The determinant gives
\(M_{11}M_{22}=1\), and the ordinary polynomial then gives
\(z^2=z\operatorname{tr}M=0\). For unequal bits the quotient
has radical square zero with basis \(1,c,t\), by the eight
independent classes modulo \(u\) and the image of multiplication
by \(v\) in the proof of Theorem 5.3. Thus \(j\) is precisely
the largest length allowing \(c\) to map to the parameter.

The [fourth coefficient](hecke-slice-profiles/replay/check_raised_depth.py)
uses a norm of one conjugate of the generator from the square
root of another over the normal closure. The corrected unit
parts are 7 at 17677 and 3 at 97079. Thus the explicit field
bound at 17677 improves retrospectively to 32. The degree-24 test below now determines both
remaining coefficients. At 97079 the fourth coefficient is one. The
[prediction](#prediction-at-97079) at 809c50f47 preceded
any symbol computation there.

The [431 inputs](hecke-slice-profiles/replay/check_431_raises_field.py)
and [other fields](hecke-slice-profiles/replay/check_raised_primes.py)
use Python 3 and PARI/GP. The latter checks both the norm with its
unit correction at 1607 and the nonprincipal prime at 1999. Its
finite ray count checks the combinatorics. Equidistribution uses
Chebotarev and ray class theory in the proof.

### The full socle at a repeated root

For [Theorem I.1.5.5](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex) use the
same hypotheses as Theorem 5.3, with \(j=2\) for unequal bits.
The full integral comparison is non-Gorenstein of type three.
At 431, varying the eligible prime gives infinitely many such
levels with the same residual system. Among all primes the densities
of eligible primes giving ranks \(16,20,\ge24\) are
\(1/8,1/16,1/16\). The last bin uses the stopping test for its
individual ranks.

Theorem C applies because every inert Frobenius acts by a
transposition. The prime-level type and multiplicity persist for
any finite set of such primes, even without the unit test needed
to compute lengths. The full multiplicity is two. The type statement
also holds on each mixed old and new image.

The internal symbol replay in `check_squarefree_431.py` checks the
dimension directly for levels 431, 5603 and 15947. Stack multiplication
by all the shifted generators on one basis of the full algebra. The
nullity is three at each level, with lengths 4, 16 and 24 respectively.

### The inert trace ideal

**Corollary (The inert trace ideal).**
In the elementary cubic,
dihedral reconstruction and prime normal form families of Theorems
3.2, 4.1 and 5.2, let \(\mathfrak b\) be generated by the good
\(T_q\) at primes inert in the inducing field. This is a principal
ideal. Over the splitting field the quotient is
\[
  \left(\mathcal D[Y]/((Y-c)(Y-c^{-1}))\right)\ltimes L,
  \qquad L=\mathcal D/(c+c^{-1}),\quad Y=T_2 .
\]
Here \(Y\) acts by \(c\) on the square-zero summand.
The [proof in Volume I, paper 3, §4.1.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/higher-products.tex)
uses both the class representation and scalar descent. In the trace
kernel choose an off-diagonal inertia entry \(j\) independent of the
diagonal entry \(h\) modulo the trace radical times the kernel. Then
\(h^2\in jJ\), so \(J^2=jJ\). The trace of dyadic Frobenius kills
\(J/Cj\). The scalar test maps its generator to a free generator over
\(L\). The ordered identity on inertia entries gives multiplication
by \(c\) on this quotient and hence \(Aj=Cj\).

An inert trace generates exactly when its first derivative is nonzero.
For a reflection centred at zero the derivative up to a nonzero factor
is the sum of the moving nonsquare bits of the unit weighted by
\(\zeta^{2i}+\zeta^{-2i}\). The conjugates of dyadic inertia translate
these readings by vectors whose rotation characters have disjoint
supports across distinct orbits under inversion and coefficient
Frobenius. The unit determinant makes every required coefficient
nonzero. Thus for the same extension and unit the readings are
jointly uniform over the trace fields, conditional on inertness.

At 354871 the maximum rank of the unsquared operator is six on
each block. In the order of the opening pair, the proportions for
both, first only, second only and neither attaining six are
\(225,15,15,1\) divided by 256. The respective field examples are
23, 97, 151 and 3881. The [polygon checker](hecke-slice-profiles/replay/check_order17_orbits.py)
centres the residue polygon at its unique fixed vertex, tests the
eight moving pairs and enumerates the joint map on all 256 bit
vectors. This checks field inputs. The operator ranks and densities
use the proof. No raised Hecke spaces enter this test.

### The integral sign lattice

**Theorem D (The integral sign lattice).**
Take the dihedral system of §2.5. Thus \(-N\) is odd squarefree,
\(N>4\), \(N\equiv7\bmod8\), and the inducing class character of
\(\mathbf Q(\sqrt{-N})\) has odd order greater than one and is trivial
above two. Let \(k\) be its residual trace field,
\(\mathcal O=W(k)\), and \(P\) the quadratic 2-class group. Add a set
\(Q\) of \(t\ge0\) distinct odd inert primes. Write \(w=W_N\),
choose a complement \(H_0\) to \(w\) in the original sign group
and set \(H=H_0\times\langle W_q:q\in Q\rangle\),
\(G=\langle w\rangle\times H\). Put
\[
 b=\omega(N)-1,\quad h=b+t,\quad d=2|P|/2^b,\quad
 \epsilon=(-1)^{t+1}.
\]
For the integral image new at all the added primes or the corresponding
integral cusp-form lattice \(L\) of rank \(D_Q\), we have
\[
 L\simeq\mathcal O[G]^a\oplus\mathcal O[H]_\epsilon^d,\qquad
 a=(D_Q-2^hd)/2^{h+1}>0 ,
\]
where \(w\) acts by \(\epsilon\) on the final summands. In
\(L/\sum_\chi L^\chi\) the multiplicity of
\(\mathcal O/2^i\mathcal O\) for \(1\le i\le h+1\) is
\(a\binom{h+1}i+d\binom hi\). Every joint projector has denominator
exactly \(2^{h+1}\). Imposing a sign character by quotient gives
\(\mathcal O^{a+d}\) at \(\chi(w)=\epsilon\) and
\(\mathcal O^a\oplus k^d\) otherwise.

The [proof in Volume I, paper 2, §4](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/lattices.tex)
uses the individual original involutions even at composite level.

1. Before imposing added newness the good summand \(V\) of reduced
   cusp forms splits off the logarithmic space at the cusps. Every
   subgroup missing \(w\) acts freely on \(V\) by the residual
   criterion, using an auxiliary rotation and the prescribed Legendre
   bits. Inertness at any added prime rules out fixed points of \(w\).
   The [stabiliser test in Volume I, paper 1, §2.3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/fricke.tex)
   then gives freeness on \(G\).
2. At the base the stabiliser of a Fricke fixed point is exactly
   \(\langle w\rangle\). The other signs act there by the ramified
   ideal classes, identifying \(H_0\) with \(P[2]\). Thus
   \(T=\ker(1+w)/(1+w)V\) is free of rank \(d\) over \(k[H_0]\)
   by the two class copies of Theorem 2.9. Split the surjection
   from the kernel to \(T\) and retract \(V/(1+w)V\) onto \(T\)
   by self-injectivity. The complement is free on every stabiliser,
   hence on \(G\). Hurwitz gives positive rank \((g+1-f)/2\)
   for genus \(g\) and \(f\) reduced fixed points, equal to the
   reduced norm rank. Equality passes to the good summand by rank
   inequalities. The negative lattice therefore lifts the kernel.
3. In the [old-pair sequence](#integral-congruences-for-the-added-signs)
   all original involutions act diagonally. While an added prime
   remains unrestricted the kernel is free. On the last cut a free
   cover of an exceptional summand has kernel the same summand with
   the Fricke sign reversed.
4. The doubled class quotient with \(t\) square-zero sign variables
   has dimension \(2^h d\) and type one. All inert traces vanish
   there, so it is a quotient of the simultaneous new algebra by
   the common quotient construction. The source has type at least
   three, giving strict inequality of dimensions. Each regular
   summand detects the full sign numerator modulo two. Tensoring
   the Smith entries \(1,2\) of the sign matrix gives the indices.

Both blocks at 354871 have \(a=2,\ d=4\). The congruence group
is \((\mathcal O/2)^8\oplus(\mathcal O/4)^2\) over
\(\mathcal O=W(\mathbf F_{16})\). These sign data agree even
though the multiplications differ.

### Newforms with opposite root numbers

**Corollary (Newforms with opposite root numbers).**
In the prime family of Theorem B.1 adjoin \(t>0\) distinct odd
primes inert in \(\mathbf Q(\sqrt{-p})\). For any fixed added
signs and \(W_p=\epsilon\), the dimension inside the residual
newspace of total dimension \(D_Q\) is
\[
             D_Q/2^{t+1}+(-1)^{t+1}\epsilon .
\]
For a single eligible prime in Theorem 5.3 the four dimensions
in order \(++,+-,-+,--\) are \(j+1,j+1,j-1,j-1\).
Thus the \(j=2\) set, of natural density \(1/8\) among all primes,
gives pairs of congruent weight-two newforms of opposite root
numbers with coefficient field completions \(\mathbf Q_2\).

The [calculation in Volume I, paper 2, §6](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/newforms.tex)
uses Theorem D with \(d=2\) by genus theory. For one eligible
prime the new rank is \(4(j+2)-8=4j\). There are \(j-1\)
regular summands and two copies of the regular added sign with
\(W_p=+1\). At either added sign, imposing \(W_p=-1\) thus
gives exactly two torsion summands of order two. The quotient
by the sum of the four sign lattices is \(C_2^{2j}\oplus C_4^{j-1}\).

For every nonempty set of \(t\) inert primes in any of the three
families of the [inert trace ideal](#the-inert-trace-ideal), the
common old and new quotient has dimension at least
\(2^t(2|P|+\dim L)\). Equality holds precisely when at least
one reading is nonzero. Restricting Theorem D to \(W_N\)
and the \(t\) added signs gives at least \(\lceil\dim L/2\rceil\)
regular summands for this subgroup, with \(L\) here the class
algebra quotient in the inert trace bound. For this subgroup
the simultaneous exponent is \(2^{t+1}\).
This calculation leaves the depth for individual pairs open.

The density measures the specified sufficient condition.
[Le Hung–Li, Assumption 2.1(4) and Theorem 2.9](https://arxiv.org/pdf/1501.01344#page=4)
require nontrivial restriction at two at odd conductor and
prescribe added signs without specifying these local degrees.
[Martin, Theorem 3.3](https://arxiv.org/pdf/1609.05386#page=9)
counts the full squarefree newspace under additional assumptions
at two and three. Here the count is within one residual block.

**Corollary (Two global degrees).**
At 5603 the two lines in this block with \(W_{431}=-1\) have global
coefficient degrees 108 and 87 for \(W_{13}=+1,-1\), respectively.
The [calculation](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/newforms.tex)
uses the irreducible characteristic polynomials of \(T_2\) on
the rational sign pieces. Every conjugate has the same signs.

Run [the sign checker](hecke-slice-profiles/replay/check_431_signs.py)
with Python 3 and PARI/GP 2.15.4. The default computes rational plus
symbols with \(U_q=-W_q\). The slower `--new` route starts on the
cuspidal newspace. The calculations select signs in characteristic
zero, verify odd denominators for both good operators and only then
count joint primary dimensions modulo two. The [relative symbols](hecke-slice-profiles/replay/check_squarefree_431.py)
identify the projector by saturation. Neither route uses subtraction
of old dimensions or the prediction. The following intermediate
counts are for `--new` in the same sign order.

| Level | Before localisation | After \((T_3-1)\) | After both \(3,5\) |
|---|---|---|---|
| 431 | 8, 28 | 1, 3 | 1, 3 |
| 5603 | 107, 129, 108, 87 | 3, 4, 2, 1 | 3, 3, 1, 1 |
| 15947 | 316, 350, 329, 296 | 13, 14, 12, 11 | 5, 5, 3, 3 |

### Large coefficient fields on two prescribed lines

**Theorem (Two independent congruence depths).**
Let \(E=[1,-1,1,-9,-8]\) at 431. Order the dyadic roots of
\(y^3-y-8\) by \(24,13,27\bmod32\). Take the odd primes \(q\)
inert in the quadratic resolvent for which the normalised generator
of the [repeated-root theorem](#distribution-at-a-repeated-root)
has residues \((1,*,5)\) or \((5,*,1)\), with \(*=3,7\).
For \(U_{431}=1,U_q=\sigma\) the unique new line \(f_\sigma\)
above \(E[2]\) has root number \(-\sigma\) and completion
\(\mathbf Q_2\). Put \(d_\sigma=v_2(\sigma(q+1)-a_q(E))\).
The congruence with \(E\) away from \(q\) has exact depth
\[
 v_2(a_2(f_\sigma)+1)=v_2(a_3(f_\sigma)-3)=d_\sigma\ge2.
\]
The selected primes have density \(1/16\). Conditional on this
selection the two depths minus two are independent with mass
\(2^{-k-1}\) at \(k\ge0\). For \(s,t\ge2\) the density among all
primes of the selection with \(d_+\ge s,d_-\ge t\) is \(2^{-s-t}\).
At either \(\ell=2,3\) the individual coefficient degree is at least
\(d_\sigma/\log_2(|a_\ell(E)|+2\sqrt\ell)\). In particular for
each integer \(B\ge1\) a set of density \(2^{-4B}\) gives both
\(a_2\)-degrees greater than \(B\).

[Theorem I.2.6.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/newforms.tex)
also determines how long the new line descends to level 431.
This part applies to **every** unequal pair, including exceptional
position \(i=3\). Put \(d=d_\sigma\). The Tamagawa exponent \(t\)
is the largest \(n\) for which the line is unramified at \(q\)
modulo \(2^n\). This is [Kim–Ota, Definition 2.12](https://arxiv.org/pdf/1905.02926v4#page=6).
Their Theorem 1.1 assumes \(2\le k\le p-1\).

| Exceptional position | Elliptic depth \(d\) | Unramified depth \(t\) | Last common weak lift |
|---|---:|---:|---:|
| 3 | 1 | 1 | 2 |
| 2 | 2 | 5 | 6 |
| 2 | \(d>2\) | \(d+2\) | \(d+3\) |

Write \(S\) for the base order at \(U_{431}=1\) and \(R\)
for the signed new quotient before removing torsion. For the
inertia generator \(b\) and evaluation \(\lambda\), Theorem C gives
\(t=v_2(\lambda(b))\) and \(R/(b)=S/(T_q^{(0)}-\sigma(q+1))\).
The left length is \(t+2\). On the right the elliptic embedding
contributes \(d\). On each other embedding \(X=T_q^{(0)}-a_q(E)\)
is a unit multiple of \(x=T_3-3\) in the trace order. The polynomial
of \(x\) is \(x^2+40x+240\bmod256\). After dividing the root by
four and translating by one the polynomial is Eisenstein at two.
Thus \(v_2(X/4-1)=1/2\), giving exactly \(5/2\) per embedding
when \(d=2\). For \(d=1\) or \(d>2\) each contributes \(\min(d,2)\).
In the selected half the two exponents are independent, with mass
\(3/4\) at five and tail \(2^{4-k}\) for \(k\ge6\).

The two binary torsion summands of \(R\) have zero product. The
inertia generator has nonzero torsion component since the old side
modulo two has dimension two. Eliminating that component gives
\[
 R/(b)=(\mathbf Z/2^{t+1})[\epsilon]/(2\epsilon,\epsilon^2).
\]
The two maps to \(\mathbf Z/2^{t+1}\) both lift the line through
one further digit as a weak system. Their difference from the line
at that digit reads the inertia tangent. Exactly one keeps \(T_2\).
At a cubic-inert prime \(\ell\equiv3\bmod4\) the trace changes
by \(2^t\) precisely for \((\ell/q)=1\), by the norm row in
Theorem 5.3. For \(i=2\) no individual classical level-431 form
agrees away from \(q\) to valuation at least \(d+1\), normalising
\(v_2(2)=1\). In the sign basis \(1,x,x(x+2)/2\) the two nonconstant
terms have the same image modulo \(2^{d+1}\) on the line. The
[integral input at 431](HECKE_PRIME_DEPTH.md#the-manin-index-at-431-and-its-quadratic-twists)
then detects the exact elliptic depth at \(T_2\) as well as \(T_3\).

The division derivative of \(E\) has dyadic valuations \(0,-4,0\)
and odd parts \(1,1,7\). Reciprocity gives \(4\mid\#E(\mathbf F_q)\).
Transvections at 431 and the determinant give the full image on the 2-adic Tate module.
Over the cubic field squares fix the elementary ray quotient.
Multiplying by \(I+4e_{21}\) varies the trace modulo eight with
determinant fixed. From precision eight on the two matrix digits
vary independently. The conditional joint law follows by applying
Chebotarev to \((q+1)/2\) and \((a_q(E)-q-1)/4\) at each finite
precision and adding the first coordinate to the second.

Run [check_431_signs.py](hecke-slice-profiles/replay/check_431_signs.py)
with `--depths` for the elliptic, field and modular-symbol inputs.
For \(q=13,31\) it gives depths \((4,2),(2,2)\) in \(U_q=+1,-1\)
order. The lower calculation in
[check_manin_431.py](hecke-slice-profiles/replay/check_manin_431.py)
lifts the base quadratic factor to precision \(2^{20}\) and checks
all three products for the weak map \((x,x(x+2)/2)=(52,28)\bmod64\).
At 13361 both signs give \((a_2,a_3,a_{19})=(11,55,35)\bmod64\).
The weak map gives \((11,55,3)\), detecting the extra digit at 19.
These tests do not establish the density law.

The norm bound adapts [Dieulefait–Jiménez Urroz–Ribet, §§2 and 4](https://doi.org/10.1007/s40993-015-0003-9)
using a fixed irreducible system at two. [Martin, Conjecture A](https://doi.org/10.1090/proc/15328)
averages over squarefree levels with fixed prime count. The family
with one factor 431 has relative density zero there. Whether the two
entire rational sign spaces are simultaneously single orbits for
a positive proportion of these raising primes remains open here.

### Wiles defect on the two new lines

**Corollary (Wiles defect on the two new lines).**
Use the negative prime discriminant, odd cubic class number,
complete splitting at two and unit pattern \(3,1,5\) of Theorem 5.3.
Take its eligible primes \(q\) giving the unequal pair \(1,5\).
For each base \(p\), including 431, these have density \(1/8\)
among primes. In the full integral \(q\)-new image \(E\) at \(pq\)
the two lines \(\lambda_\sigma\) with \(U_p=1,\ U_q=\sigma=\pm1\)
have root numbers \(-\sigma\). Both have
\[
  \Phi_{\lambda_\sigma}\simeq\mathbf F_2^4,\qquad
  \Psi_{\lambda_\sigma}\simeq\mathbf Z_2/4,\qquad
  \delta_{\lambda_\sigma}=2 .
\]
In the integral image at fixed \(U_q=\sigma\) the lengths are
three and one, so the defect stays two.

The [proof in Volume I, paper 2, §6](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/newforms.tex)
uses a common quotient of the old and new orders. Write
\(u=1+U_p,\ v=1+U_q,\ t=1+T_2\). On the old side imposing
\(U_q^2=1\) modulo two kills exactly the base variable \(T_q^{(0)}\).
By the integral new quotient lemma, \(E/2E\) therefore surjects
onto \(\mathbf F_2[u,t,v]/((u,t)^2,v^2)\).
This detects \(uv\) and the two independent linear terms \(u,v\).
The fixed-mark quotient has two more tangent directions.

On the two \(U_p=1\) lines the image is
\(R=\mathbf Z_2[U_q]\), the pairs congruent modulo two.
Theorem D gives one regular summand. Hence the projector
\(u(1+\sigma U_q)/4\) has exact denominator four, giving the
congruence length. For \(J=\ker\lambda_\sigma\), write
\(J=\mathbf Z_2(U_q-\sigma)+\ker(E\to R)\). Squaring the first
generator and multiplying the kernel by \(1-U_p\) give
\(2J\subseteq J^2\). Thus the four-dimensional cotangent space
gives integral length four. The [signed quotient](#the-ideal-supported-on-prescribed-signs)
is the integral image at \(U_q=\sigma\). It loses one tangent
direction and retains a regular pair at \(p\), so the remaining
projector \(u/2\) has denominator two.

[Böckle–Khare–Manning, Theorem 1.1](https://arxiv.org/pdf/2108.09729v2#page=3)
assumes an odd coefficient prime. Its local term at an added
prime measures congruence of Frobenius to a scalar. Here \(q\)
is inert in the quadratic resolvent, so its residual Frobenius
is a transposition in \(\mathrm{GL}_2(\mathbf F_2)\).
It already fails that scalar test modulo two. The positive
defect computed here uses the integral sign images at two.
The symbol checks above verify the sign ranks at particular levels.

### Checking the sign products on relative symbols

For \(Q=\{13\},\{37\},\{7,13\}\) over 431 put
\(u=1+U_{431}\), \(v=\prod_{q\in Q}(1+U_q)\) modulo two.
Theorem D predicts ranks \(2^t a,\,2a+2,\,a\) for \(u,v,uv\).
The last operator detects every regular summand. The row at 39221 uses
only inertness and the new rank from the two-prime calculation.

| Level | New rank | Rank of \(u\) | Rank of \(v\) | Rank of \(uv\) | Congruence group from the lattice |
|---|---:|---:|---:|---:|---|
| 5603 | 8 | 2 | 4 | 1 | \(C_2^4\oplus C_4\) |
| 15947 | 16 | 6 | 8 | 3 | \(C_2^8\oplus C_4^3\) |
| 39221 | 16 | 4 | 4 | 1 | \(C_2^7\oplus C_4^5\oplus C_8\) |

Use Python 3 with assertions enabled in the directory of the
[relative-symbol routines](hecke-slice-profiles/replay/check_squarefree_431.py).
Cut at 3 and 5, build the full algebra to half the selected
homology dimension as in Volume I, paper 1, Appendix B, and use Theorem C to quotient by
the added \(U_q^2-1\). These checks work modulo two. The integral
Smith groups and the Wiles lengths use the proofs above.

```python
from check_squarefree_431 import Composite, shift, restrict, primary, mul, profile, flat, rank

for Q, size in [((13,), 32), ((37,), 48), ((7, 13), 128)]:
    M = Composite(431, *Q)
    B = [1 << i for i in range(len(M.free))]
    for l in (3, 5):
        B = mul(B, primary(restrict(shift(M.hecke(l)), B)))
    assert len(B) == size
    ops = {}
    for l in dict.fromkeys((3, 5, 2, 7, *Q, 431)):
        a = restrict(M.hecke(l), B)
        ops[l] = a if l == 7 and 7 not in Q else shift(a)
    if len(Q) == 1:
        ops[11] = shift(restrict(M.hecke(11), B))
    powers = []
    profile(list(ops.values()), size, powers=powers)
    def image(a):
        return [flat(mul(a, x)) for x in powers[0]]
    I = [y for q in Q for y in image(mul(ops[q], ops[q]))]
    def rk(a):
        return rank(I + image(a)) - rank(I)
    v = [1 << i for i in range(size)]
    for q in Q:
        v = mul(v, ops[q])
    u = ops[431]
    dims = [rank(I + list(map(flat, layer))) - rank(I) for layer in powers]
    checks = {5603: (8, 2, 4, 1), 15947: (16, 6, 8, 3), 39221: (16, 4, 4, 1)}
    assert (dims[0], rk(u), rk(v), rk(mul(u, v))) == checks[M.N]
    if M.N == 5603:
        assert dims[:4] == [8, 7, 3, 0]
    print(M.N, "passed")
```

### A reciprocity test through degree six

**Proposition (Higher readings at a repeated root).**
For the four eligible inputs of Volume I, paper 1, P2, the first nonzero lower
coefficient in the normalised parameter occurs as follows.

| \(p,q\) | \(l_3\) | \(l_4\) | \(l_5\) | \(l_6\) | Length | Status of the field calculation |
|---|---|---|---|---|---|---|
| 431, 17 | 0 | 1 | — | — | 28 | predicted |
| 503, 193 | 0 | 1 | — | — | 28 | control for the norm calculation |
| 503, 349 | 0 | 0 | 1 | — | 32 | predicted |
| 1607, 11 | 0 | 0 | 0 | 1 | 36 | retrospective |

[The proof in Volume I, paper 1, P2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/P2.tex) uses
only the pure lift guaranteed by Theorem 5.3 up to the first
nonzero reading. It never uses the observed size of a symbol space.
In \(L=\Omega(\sqrt{x_2},\sqrt{x_3})\) the slope starts in
degree three and its composition law is additive through degree six.
Global reciprocity therefore gives necessary linear equations
at each of these orders. The inertia rows are translates on
three four-point fibres. Use the same translation at every order.

The key extra equation at degree five is
\(r_{2,1}+r_{3,0}=l_5+b_3 h\) in the notation of the proof.
It compares the first-order changes of frame at two ramified dyadic
places with one split inertia reading. At both 175547 and 17677 the
other constraints used here permit both fifth bits. With the equation,
one field stops in degree five and the other reaches degree six.
At 7327 and 97079 assuming a zero fourth bit already makes the
fifth-degree equations inconsistent. The resulting length in each
row is four times the stopping degree plus twelve.

The [field checker](hecke-slice-profiles/replay/check_raised_reciprocity.py)
runs with Python 3 and PARI/GP. It checks the cubic field, unit,
normalised generator, degree-24 embeddings and supporting ideals.
Every proposed square class is checked for even valuations off
the primes above \(2q\). The proof needs neither a full Selmer
basis nor a class-number computation in degree 24. It does use
a certified class number in degree three. Existence of an actual
lift is essential when excluding an earlier stop by contradiction.
The degree-seven slope law has extra terms, so the small field
does not replace the full finite search at arbitrary depth.

The [two new predictions](#predictions-at-7327-and-175547)
were recorded in 6b1ccca8a before the symbol runs. The test at
17677 is an arithmetic explanation of a known answer.

### Separate symbol checks

The [two predictions over 431](#predictions-from-the-simple-prime-above-q)
were fixed in c3e819e7f, the [three further fields](#predictions-over-three-further-cubic-fields)
in 2189e808b after correcting the sign of the constant at 1559,
and the [nonprincipal case](#prediction-with-a-nonprincipal-prime)
in 923ebba58. Each revision preceded its corresponding upper symbol
calculation. The cases 13 and 37 over 431 were known controls.
The [431 replay](hecke-slice-profiles/replay/check_431_raises_symbols.py)
and [six further replays](hecke-slice-profiles/replay/check_raised_symbols.py)
use Sage 10.9, relative Manin symbols, primary cuts and saturation
at half the selected homology dimension. Here \(a=3\) except at
33983 where \(a=59\) and 7327 where \(a=19\).
Repeated dimensions are suppressed.

| Level | Dimensions | Hilbert function | \(Z^2\) |
| --- | --- | --- | --- |
| 78011 | 13105, 88, 32 | 1, 4, 4, 3, 3, 1 | zero |
| 160763 | 26929, 72, 40 | 1, 4, 6, 5, 3, 1 | outside the cube |
| 18611 | 3193, 60, 56, 32 | 1, 4, 4, 3, 3, 1 | zero |
| 57683 | 9881, 64, 40 | 1, 4, 6, 5, 3, 1 | outside the cube |
| 17677 | 3217, 76, 72 | 1, 4, 6, 6, 5, 4, 4, 4, 2 | outside the cube |
| 33983 | 6001, 32 | 1, 4, 4, 3, 3, 1 | zero |
| 97079 | 16297, 112, 96, 56 | 1, 4, 6, 6, 5, 4, 2 | outside the cube |
| 7327 | 1297, 88, 56 | 1, 4, 6, 6, 5, 4, 2 | outside the cube |
| 175547 | 29401, 80, 64 | 1, 4, 6, 6, 5, 4, 4, 2 | outside the cube |

The [two deep symbol calculations](hecke-slice-profiles/replay/check_deep_symbols.py)
also impose \(U_p=U_q=1\). The quotient dimensions and first
vanishing exponents of \(T_3+1\) are \((8,7)\) and \((6,5)\)
at 17677 and 97079 respectively. All nine tests agree with the
predictions, including the original lower bound at 17677. These are
internal calculations by a second method. The Hilbert functions
are measured. At 7327, \(3\) fails the symbol condition and the
nonzero square of \(T_3+1\) belongs to the radical cube. The square
of \(T_{19}+1\) survives modulo that cube as predicted.

## Fixed dyadic refinements over a totally real field

Assume a normalised parallel weight-one cuspidal eigenform over a
finite local algebra \(B\) in characteristic two at odd level with
trivial character, generating good eigenvalues away from the level
and 2, nilpotent dyadic eigenvalues \(a_v\), and a matching
determinant-one representation unramified at every \(v\mid2\).
The ring of marks of the fixed representation and the operator
image on the doubled weight-two forms both equal
\(B[U_v:v\mid2]/(U_v^2+a_vU_v+1:v\mid2)\).
The proof at the [doubling argument in Volume I, paper 1, §4.3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/comparison.tex)
uses Cayley–Hamilton and the partial Frobenius formulas of
Dimitrov–Wiese, Proposition 3.6 and Lemma 3.7. For \(s\) dyadic
places the quotient multiplies length by \(2^s\) and preserves
socle dimension. The next result supplies separate upper and lower bounds for a
full block over a real quadratic field.

## Integral Hilbert comparison at norm 40289

**Theorem (Hilbert comparison at norm 40289 and quadratic twists).**

Put \(F=\mathbb Q(w)\), \(w^2=w+1\), \(\mathfrak p=(491w-830)\).
Use the action on the 2-torsion of
\(y^2+xy=x^3-(1+w)x^2+x+w-1\).
Over local Artinian \(\mathbb Z_2\)-algebras with residue \(\mathbb F_2\)
require strict lifts, cyclotomic determinant, inertia trace two at
\(\mathfrak p\), a finite flat underlying module at the inert dyadic
place, and the variable ordinary unit with both identities of §4.3.
Allow no other finite ramification. The universal ring maps
isomorphically to the full integral parallel weight-two ordinary
Hecke order of trivial character and level \(\Gamma_0(\mathfrak p)\).
Its rank is six, its special fibre has a five-dimensional square-zero
radical, and multiplication by the Fricke shift has rank one on the
special fibre. On the six-dimensional quaternionic module modulo two
the same operator has rank two. The nonsquare rows at \(2+w,7\) are
0001 and 0100 in the unit basis of the proof. Their sum gives the
tame shift, so it acts as \(T_{(2+w)}+T_{(7)}+1\). There is no free
Fricke action on either module.

One may allow ramification at any finite set of further primes with
norm 3 modulo 4 and nonzero residual Frobenius trace. Take level
exponent two and residual U zero at these primes. The comparison
persists, with one variable satisfying \(v^2+2v=0\) per prime.
For example \(4-w\) gives rank twelve.

The proof is [Theorem I.1.4.3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/comparison.tex) and [Corollary I.2.3.5](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/ramification.tex).
The prediction
was recorded in this note at commit `93e20f4f648741f1ac8e495b6e7cb59aae855628`
before computing the Hecke action. The field was selected because its
local matrices kill every quadratic. The field test alone does not
prove the lower bound. On the automorphic side the definite quaternion
calculation uses characteristic-zero Jacquet–Langlands and proves
faithfulness after reduction by the rank bound on the generated order.

Run the two parts of [the checker](hecke-slice-profiles/replay/check_hilbert_40289.py)
from the repository root with SageMath 10.9 and PARI/GP 2.15.4 on PATH.

```sh
sage -python research/arithmetic/hecke-slice-profiles/replay/check_hilbert_40289.py --field
sage -python research/arithmetic/hecke-slice-profiles/replay/check_hilbert_40289.py --hecke
```

The field calculation certifies class number one and a rank-15 space
of quadrics. The second reproduces the norm-61 Brandt matrices in
Dembélé–Voight, Example 4.4. At norm 40289 it starts with 672 orbits
and cuts to 7,7,7,6,6 dimensions, with five independent shifts and
zero pair products. These are separate internal computations.
No doubled-space lifting or Goren–Oort lower bound is assumed.

**Corollary (The integral order at norm 40289).**

The full order at this level is
\[
 \mathbb Z_2\cdot1+2\left(\mathbb Z_2\times\mathbb Z_2\times
 W(\mathbb F_{16})\right).
\]
The six geometric points have normalised Wiles defect four. The
value persists on all branches of the quadratic twists above.

Subtract the elliptic curve eigenvalues from the five operators
in Theorem 4.3 to obtain a basis of the augmentation ideal \(J\).
The square-zero radical gives \(J^2\subseteq 2J\). The
[divided multiplication check](hecke-slice-profiles/replay/check_hilbert_defect.py)
computes multiplication by \((T_{(2+w)}-2)/2\) on \(J/2J\).
The five rows as binary masks, first column least significant, are
\(18,4,5,9,10\). The polynomial \((Z+1)(Z^4+Z^3+1)\) has
irreducible quartic factor. Thus Theorem A gives the complementary
unramified factors of degrees one and four and lengths five and one.

Run from the root after the field and quaternion checks.

```sh
sage -python research/arithmetic/hecke-slice-profiles/replay/check_hilbert_defect.py
```

The [proof](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/comparison.tex)
identifies a rank-six summand by a unit minor of size 666. The
checker restricts the integral matrices modulo four and repeats
with a different cut modulo sixteen. It verifies all 25 products
at each precision.

As a cross-check, the same script uses the seven-dimensional cut
by the first operator alone, this time on column vectors modulo
\(128\). The constant eigenfunction contributes the factor \(Z-4\)
for \(T_{(2+w)}-2\). Remove this factor from the characteristic
polynomial, leaving \(g\) of degree six. Then
\[
  2^{-6}g(2Z)\bmod 2=Z(Z+1)(Z^4+Z^3+1).
\]
The curve contributes \(Z\). This checks the spectrum using the
same Brandt implementation. The products modulo four are needed
to identify the lattice.

## Two chains at Hilbert prime level

**Theorem (Depth and quaternionic multiplicity).**

Use the marked parallel weight-two problem at a prime of
\(F=\mathbb Q(\sqrt5)\) as at 40289. Take a curve with integral
equation of totally negative prime discriminant of odd prime norm,
ordinary at the inert dyadic place. Its cubic field of nonzero
2-torsion must have odd class number and split there. Suppose the
full special fibre \(A\) has embedding dimension five and acts
faithfully on the localised definite quaternionic module \(M\).

For each unit, take the three columns of dyadic bits of the proof
at 40289. Subtract the third from the other two. The two units
complementing the base units now give two three-by-two matrices.
Require the combined matrix to have rank three. The ranks of the
three nonzero linear combinations are either 222 or 122.

* In case 222 the refined integral comparison holds and \(r=2\).
* In case 122 at most two classes survive in each degree from two
  on. For \(r>2\) require two in the last degree and socle dimension
  at least five.

Here \(r\) is the nilpotence index of the radical. Under these
hypotheses \(A\) has length \(2r+2\), type five and presentation
\[
 k[s,a,z_1,z_2,z_3]/(s^r,as^{r-1},a^2-P(s)-aQ(s),z_i\mathfrak m),
 \qquad P\in(s^3),\quad Q\in(s^2).
\]
The common eigenspace on \(M\) has dimension three. The proof in
[Volume I, paper 2, Theorem P8.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P8.tex)
uses a good prime inert in \(F(i)\) with residual trace one to kill
the radical of the weighted orbit pairing. This uses the
[definite correspondence](https://arxiv.org/abs/1010.5727v2)
in characteristic zero. It gives no multiplicity assertion on the
torsion of a Jacobian.

**Theorem (The Hilbert comparison by minors).**

In the preceding setting concatenate the three two-by-two local
differences from the marked character. If their minors span the
minimal relations of \(A\), they present the full integral
\(\mathcal R=\mathcal T\). The normalised defect at every eigenpoint
is \(4t_\lambda/e_\lambda\), where \(t_\lambda\) measures triviality
at the dyadic place on the stable lattice. For 222 the test is
automatic and all defects are four. The proof in
[Volume I, paper 2, Theorem P8.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P8.tex)
uses [Iyengar–Khare–Manning](https://arxiv.org/abs/2510.05418v2),
Proposition 4.2 on the generic matrix, and Theorem 2.28 and
Lemma 2.29 on cutting by a regular sequence. Regularity at each
generic section follows from the rank-one point and the final
étale generic fibre.

For 122 and \(r>2\), set the three extra socle generators to zero
and put \(a=sY\) with \(Y^2=P/s^2+YQ/s\). After normalising as in
P8.2 and dividing the columns by \(s\), use the constant coordinate
of the coefficient of \(s^{r-2}\) in the minor on columns two and
three. The three-column identity makes this one bit decide both
missing relations. A zero only rules out this particular set of
generators for the ideal.

**Theorem (The defect at one unramified dyadic place).**

Let \(F_v/\mathbb Q_2\) be unramified of degree \(d\), and let
\(T\) be a generically étale finite flat local \(W(k)\)-order.
Assume a residually trivial ordinary representation with cyclotomic
determinant, finite flat reductions of the eigenlattices and an
unramified mark \(\psi\) over \(T\) giving the quotient on eigenlines.
Choose \(d\) inertia elements and a Frobenius lift detecting all unit
Kummer characters. Write \(D\) for the concatenation of the matrices
\(\rho(g_i)-\psi(g_i)I\). Suppose, using lifted entries, that
\[
  T=W(k)[[\mathbf x]]/(I_2(D), f_1,\ldots,f_b),
  \qquad \#\mathbf x=2d+1+b .
\]
Then at every eigenpoint
\[
   \delta_\lambda = 2d\,t^*/e_\lambda,\qquad
   t_\lambda=\min\{t^*,\nu_\pi(\lambda(\psi(\mathrm{Frob}_v)-1))\}.
\]
Here \(t^*\) measures agreement with the marked scalar on the full
dyadic group and \(t_\lambda\) measures triviality. They agree if
the mark difference belongs to the entry ideal. This holds for B.1
by the inertia calculation in B.2 and for P8.2 by cotangent generation.

[Volume I, paper 2, Theorem P8.3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P8.tex)
and [its proof](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P8.tex)
apply [Iyengar–Khare–Manning](https://arxiv.org/abs/2510.05418v2),
Proposition 4.2 with \(2d+2\) columns, and Theorem 2.28 and Lemma 2.29
to the regular cuts. Finite flatness detects the first difference from
the mark. For B.1 the regular presentation follows from the parameter
count of P3.4 and the framed ring of P10.1. B.2 still gives a direct
proof and the integral order. The parameter count in P10.2 gives the
marked formula there too. No general Hilbert modular comparison or
unconditional identification of the two depths is assumed.

### Five Hilbert prime ideals

[Volume I, paper 2, §P8.c](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P8.tex)
gives the equations and proof. Run the
[checker](hecke-slice-profiles/replay/check_hilbert_primes.py) with
SageMath 10.9 and PARI/GP.

~~~sh
sage -python research/arithmetic/hecke-slice-profiles/replay/check_hilbert_primes.py
~~~

| Prime norm | Ranks | Depth | Integral rank | Bit | Defects by embedding |
|---|---|---:|---:|---|---|
| 40289, 99761, 127649 | 222 | 2 | 6 | Automatic | 6 of defect 4 each |
| 21529 | 122 | 4 | 10 | 1 | 4 of defect 2, 6 of defect 4 |
| 27809 | 122 | 6 | 14 | 1 | 9 of defect 4/3, 5 of defect 4 |

The refined integral comparison holds at all five levels. They have
\(P=Q=0\) in suitable coordinates and quaternionic multiplicity three.
At the two larger depths the check modulo 512 gives cotangent and
congruence lengths \((10,6),(7,3)\) at the curve points. The following
separate test is what proves the comparison.

* At the curve augmentation ideal \(J\), evaluate a lifted relation
  without constant or linear terms, divide by two and reduce in
  \(J/(2J+J^2)\). This gives a map on \(I/\mathfrak t I\) for
  fixed coordinate lifts. On degree \(r\) products it depends only
  on the tangents since \(J^r\subseteq 2J\).
* At both levels the rank-one unit triple singles out a letter.
  The difference on the two other letters for a complementary
  unit is the unramified reading. Thus the first two normalised
  rows span inertia. The half-traces at the curve cannot both
  vanish, by the cyclotomic character modulo four. Consequently
  the divided class of \([23]+[14]\) is nonzero.
* In the Hecke coordinates of P8.c the divided \(s_0^r\) survives
  and \(a_0s_0^{r-1}\) vanishes in the cotangent space. A socle
  factor or two \(a_0\)'s force the same vanishing in degree \(r\).
  Thus the whole line of \(as^{r-1}\) in adapted coordinates
  maps to zero. A zero determinant bit would put \([23]+[14]\)
  on that line. This proves both bits equal one using only
  multiplication modulo four after the tangent and shape tests.
* For the defect counts, the other generators square into \(2J\).
  The valuations of the shifted dyadic operator below one in units
  of \(e_\lambda\) are \(1/2\) four times and \(1/3\) nine times,
  respectively. The checker verifies the supporting lines of the
  Newton polygons at precision nine.

These are internal calculations on definite forms and the unit
pencils. Predicting the depths from field data alone remains open.

## Changing ramification at several primes

**Theorem (Simultaneous changes of ramification).**

Fix an absolutely irreducible two-dimensional representation of
\(G_{\mathbb Q}\) over a finite field \(k\) of characteristic two,
cyclotomic determinant for the lifts and a finite set \(Q\) of
unramified primes \(q\equiv3\bmod4\) with nonzero residual trace.
Take a representable strict deformation problem unramified at \(Q\).
Keep all remaining conditions, including any refinement and the
condition at infinity, stable under twists through
\(\mathbb Q(\sqrt{-q})\) by scalars \(z\equiv1,\ z^2=1\)
over every Artinian coefficient algebra. For \(P\subseteq Q\)
relax ramification at precisely \(P\). Then
\[
 R_P=C_P(R_0),\qquad C_P(B)=B[v_q:q\in P]/(v_q^2+2v_q:q\in P).
\]
The same result holds on the images over integral characteristic-zero
points for nonempty twist-stable point conditions. The map from the
top ring restoring unramifiedness outside \(P\) sets the corresponding
variables to zero. The sections include the remaining variables.

In weight two with trivial character at odd prime level \(N\notin Q\)
fix a full residual block with this representation. At
\(M_P=N\prod_{q\in P}q^2\) take the same residual system away
from \(P\), including at 2 and \(N\), with residual \(U_q=0\) for
all \(q\in P\). The full integral Hecke order is \(C_P(\mathcal T_0)\),
compatibly with all these maps and any lower comparison respecting
representations and local data. Write \(\delta_q=1+v_q\) and
\((-1)^{\epsilon_q(l)}=(l/q)\). Then
\[
 H_l^P=H_l^0\prod_{q\in P}\delta_q^{\epsilon_q(l)}\quad(l\notin P),
 \qquad U_q=0\quad(q\in P),
\]
with \(H_N=U_N\) and \(H_l=T_l\) at good primes.

The [proof in Volume I, paper 2, §3.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/ramification.tex) treats
all primes together, retaining the hypothesis that the original level
is prime. It uses three facts.

1. In a Frobenius eigenbasis the tame relation kills the off-diagonals
   of inertia over Artinian rings. The diagonal entries have order
   dividing the 2-part of \(q-1\) and coincide by the determinant.
   On the chosen generators \(\tau_l\), the additive characters
   \(\epsilon_q\) have matrix the identity. Untwisting therefore
   commutes on strict classes. At 2 it is unramified.
2. The prime-to-2 conductor exponent at each \(q\) is zero or two.
   In the first case only the simple zero of \(X(X^2-a_qX+q)\)
   contributes. In the second case the eigenvalue at \(q\) is zero.
   On the divisor translates of each primitive form the operators
   act in separate indices, so the localisation is in the actual
   simultaneous kernel. The coefficient twists there are commuting
   involutions. Untwisting the ramified subset gives primitive level
   \(N\). Conversely depleting each lower form and twisting by all
   subsets gives exactly the lines of the upper block.
3. For each Frobenius lift \(g_q\) chosen with \(\epsilon_q(g_q)=0\),
   Chebotarev and closedness give both traces
   \[
    L_q=T_q^0\prod_{l\in Q\setminus\{q\}}\delta_l^{\epsilon_l(q)},
    \qquad \operatorname{tr}(\tau_qg_q)=\delta_q L_q
   \]
   in the top order. The unit \(L_q\) can vary across branches.
   Divide first to recover every \(\delta_q\), then remove the signs
   to recover the diagonal \(\mathcal T_0\), including the missing
   \(T_q^0\). Restricting \(L_q\) to \(S\subseteq P\) gives the good
   operator for a removed prime \(q\), while \(U_q\) remains zero.

For \(B\) without 2-torsion, evaluation at \(v_q=-2\) for \(q\in S\)
and zero otherwise embeds \(C_Q(B)\) into \(\prod_{S\subseteq Q} B\).
If \(b_D\) is the coefficient of \(v_D=\prod_{q\in D}v_q\), then
\[
 \sum_{S\subseteq D}(-1)^{|D|-|S|}x_S=(-2)^{|D|}b_D .
\]
Thus divisibility by \(2^{|D|}\) in \(B\) for each \(D\) is necessary
and sufficient by inclusion–exclusion. For one prime the order is
\(B\times_{B/2B}B\). For any subset the projection kernel has basis
\(v_D\) for \(D\not\subseteq P\). Modulo 2 each such summand shifts
the lower radical filtration by \(|D|\). The full Hilbert series is
multiplied by \((1+X)^{|Q|}\).

For a single prime the kernel satisfies \(I^2=2I\). Requiring only
inertia trace two gives \(R_0[v]/(v^2,2v)\). Its characteristic-zero
points lose the additional direction while its special fibre retains it.

This mechanism uses quadratic reciprocity and the known lower
blocks. It does not use higher norm or Hilbert-symbol certificates.
The order restriction matters. At \(q\equiv1\bmod4\) the local
inertia matrix with diagonal \(1+x,(1+x)^{-1}\) modulo \(x^3\)
is allowed for diagonal Frobenius after splitting. The first
nonscalar term occurs in degree two. Global realisation of this
term is a separate problem.

### Transport of the refinement at 2

The local scalar argument needs exactly \(v_2(q-1)=1\) in the
nonzero-trace case. By quadratic reciprocity \(\epsilon_q(2)\)
is 1 for \(q\equiv3\bmod8\) and 0 for \(q\equiv7\bmod8\).
Thus the ordinary character must move with the representation.
Put \(\eta_P=\prod_{q\in P,\ q\equiv3\bmod8}(1+v_q)\).
Then \(T_2^P=\eta_P T_2^0\) and \(\alpha_P=\eta_P\alpha_0\).
The trace identity and each ordered factor scale by the same
character as the corresponding matrix because the twist squares
to one. An independently prescribed value of the refinement
requires a separate stability check.

For a coefficient involution \(z\), descend two copies of a finite
flat model from the unramified quadratic extension with descent
interchanging the copies. On the generic fibre the twisted module
embeds by \(x\mapsto(x,zx)\). Its schematic closure is finite
flat over the DVR. This argument works over Artinian coefficients
even without an action of those coefficients on the chosen model.

At 4481 the sets of roots of \(x^3-17x-8\) in the two prime fields
of sizes 11 and 19 are both empty. One can verify the two trace
inputs with the following finite test.

~~~python
for q in (11, 19):
    assert all((x**3 - 17*x - 8) % q for x in range(q))
~~~

In the common upper order at 195734561 take the level difference
(top minus the two sides plus the base). For \(T_2\) it gives
\(v_{11}v_{19}T_2^0\), and for the unit root it gives
\(v_{11}v_{19}\alpha_0\). The first reduces to the sum of terms
of orders two and three, \(v_{11}v_{19}+tv_{11}v_{19}\).
The alternating sum of branch values in the old order is \(4T_2^0\).

### Cubic at 4481

**Corollary (Changing the condition at 7 for the cubic at 4481).**

The refined comparison at 4481 and its relaxation at 7 give
the full integral blocks at 4481 and 219569 with the specified
upper localisation. The cubic is irreducible modulo 7. The
new special fibre has length 16 and Hilbert function \((1,5,7,3)\).
For the lower coordinates of Theorem I.1.3.7 the four new quadratic
classes are \(vt,va,vb,vc\). In the canonical splitting
\(T_3^++T_3^0=vb\) modulo 2 since \((3/7)=-1\).
Here \(a=T_7^0-1\) uses the recovered old trace. The upper
\(U_7\) is zero.

### Nondihedral system at 67

**Corollary (An A5 system at 67).**

Fix either residual system of Corollary I.2.3.1 over \(\mathbb F_4\).
The image is \(A_5\). With cyclotomic determinant, trace two
on inertia at 67, crystallinity of weights 0 and 1 at 2 and
ramification allowed only at \(2,67,\infty\), take the image
of the deformation ring in the product over all integral
characteristic-zero points. Compare with the same point quotient
allowing ramification also at 7. These characteristic-zero point quotients are the integral full
blocks at 67 and 3283 with the specified upper localisation. The reduction
of the quotient is
\[
 \mathbb F_4[u,v]/(u^2,v^2)\longrightarrow
 \mathbb F_4[u]/u^2,\qquad u=U_{67}-1,\quad v\longmapsto0 .
\]
Thus the upper radical square is generated by \(uv\ne0\).

The five theta series in Volume I, paper 2, §3.1 give \(T_5\equiv T_7^3\bmod 2\).
Thus the Frobenius elements at 5 and 7 have orders three and
five. They cannot preserve a common line, since the product on
that line would have order fifteen and its trace would be outside
\(\mathbb F_4\). The image in \(\mathrm{SL}_2(\mathbb F_4)\)
has order divisible by fifteen, forcing \(A_5\). Modularity
identifies the lift points.
The two lower \(T_7\) roots over either chosen residual root differ
by exactly twice a unit. Thus the good traces already generate the
full integral order of congruent pairs. This comparison leaves open
the kernel of passage to the point quotient at 67.

### Four branches over level 67

**Corollary (A square over level 67).**

Keep the preceding \(A_5\) system with \(T_7\) reducing to
\(\alpha\in\mathbb F_4\), and take \(Q=\{7,23\}\). The levels in
subset order are 67, 3283, 35443 and 1736707. With \(B\) the
integral block at 67, the full top block at residual
\(U_7=U_{23}=0\) and the characteristic-zero point quotient both
consist of the tuples in \(B^4\) satisfying the edge congruences
modulo \(2B\) and
\[
 x_{7,23}-x_7-x_{23}+x_\emptyset\in4B .
\]
For \(v=v_7,\ w=v_{23}\), the element \(vw=(0,0,0,4)\) has
no half in this order, although its half passes every edge test.
Modulo 2 the ring is \(k[u,v,w]/(u^2,v^2,w^2)\), with \(u\)
the **diagonal** \(U_{67}^0-1\), and Hilbert function \((1,3,3,1)\).

In [Volume I, paper 2, §3.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/ramification.tex) the five theta
series of Corollary I.2.3.1 through 70 give polynomial identities for
\(171T_{23}\) and \(171T_5\) in \(T_7\). The first gives
\(T_{23}\equiv1\bmod2B\). The second gives
\(a=T_5^\emptyset=(1+2r,-3)\) on the two lines, with
\(r^2-r-1=0,\ r\bmod2=\alpha\), hence \(a\bmod2B=1+\alpha u\).
The cross signs give \(L_7=T_7^0(1+w)\), \(L_{23}=T_{23}^0\)
and \(U_{67}^{\{7,23\}}=U_{67}^0(1+w)\).
For each level \(P\subseteq Q\) let \(\iota_P\) denote the
coordinate section into \(\mathcal T_Q\), with \(\iota_Q\) the identity.
Both characters negate \(T_5\). Inclusion–exclusion of the four
transported level operators gives
\[
 \Delta T_5:=T_5^Q-\iota_{\{7\}}(T_5^{\{7\}})
 -\iota_{\{23\}}(T_5^{\{23\}})+\iota_\emptyset(T_5^\emptyset)
 =avw\equiv vw+\alpha uvw\pmod{2\mathcal T_Q}.
\]
The alternating sum \(\Delta_Q x\) of branch values belongs to \(4B\).
It equals \(4a\) both for \(x(T_5^Q)=(a,-a,-a,a)\) and for
\(x(\Delta T_5)=(0,0,0,4a)\). The latter tuple vanishes entrywise
modulo \(2B\), but \((0,0,0,2a)\) fails the condition modulo \(4B\)
because \(a\) is a unit. Thus \(\Delta T_5\) survives in the upper
special fibre. The higher levels enter only through the simultaneous
comparison.

### Proof inputs and replay

- [Khare and Wintenberger II](sources/khare-wintenberger-serre-ii.pdf),
  Corollary I.2.3.6, gives auxiliary-level module freeness and coinvariants
  in their Taylor–Wiles setting. Here both the scalar inertia and the
  fixed-character Hecke order at square level are computed directly.
- [Carayol](sources/carayol-hilbert-galois-1986.pdf), §0.7,
  Theorem A, gives compatibility away from the coefficient prime.
  We use it at the auxiliary prime \(q\ne2\) in the conductor
  formulation of Darmon, Diamond and Taylor, Theorem 3.1(d).
- [Darmon, Diamond and Taylor](sources/darmon-diamond-taylor-fermat.pdf),
  Theorems 1.22, 1.27 and 3.1(a)–(e), give old translates,
  bad-prime coefficients, determinants and conductors away from 2.
- [Tung](sources/tung-1908.06174v3.pdf), Theorem A, applies to the
  odd irreducible lifts with distinct weights and modular nonsolvable
  reduction. [Saito](sources/saito-hilbert-0612077.pdf), Theorem 1
  over the degree-one base, gives the local compatibility
  needed to read the level at 2. These results are used for points.
- [Milne, ANT](sources/milne-ant308.pdf), Theorem 4.3, and
  [Milne, CFT](sources/milne-cft403.pdf), Theorems 0.4 and 0.8,
  give the class group bound and unramified quotient for the optional
  check using the three possible real quadratic inducing fields.
  The two-trace proof of the residual image needs neither input.
- The [small checker](hecke-slice-profiles/replay/check_ramification_7.py)
  uses Python 3.12 from the repository root. Run
  `python3 research/arithmetic/hecke-slice-profiles/replay/check_ramification_7.py`.
  It verifies the local signs, the elementary norm certificates, the
  factorisation of the polynomial in Corollary I.2.3.1 and the predicted
  layer counts. The lower inputs are from the
  [existing sign and cubic proofs](HECKE_ATKIN_LEHNER_FREENESS.md).
  This script uses no modular forms or multiplication tables.
- The [theta checker](hecke-slice-profiles/replay/check_sign_freeness.py)
  reuses the level-67 enumeration to verify the two polynomial
  identities over the rationals, the two values of the lower operator
  at 5, the quadratic signs and the alternating differences.
  Run `python3 research/arithmetic/hecke-slice-profiles/replay/check_sign_freeness.py`.
  The identification of the raised orders uses the written proof.

### Integral comparisons at 67 and 212651

**Corollary (Refined A5 comparisons).**

Use the two quintics in [Volume I, paper 2, §5.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/icosahedral.tex)
and either embedding of the trace field. Over the Witt vectors of
F4 take strict lifts with cyclotomic determinant, inertia trace two at
the level prime, finite flatness at 2 on the underlying module, the
variable ordinary unit and both ordered and trace equations of §3.4.
Allow no other finite ramification. The universal ring maps
isomorphically to the full weight-two block at both levels.
This extends to simultaneous changes at every finite set of primes
congruent to 3 modulo 4 with nonzero residual Frobenius trace, added
to exponent two with residual U zero.

The proof is Theorem I.2.5.1 and Corollary I.2.5.2. At 67
Frobenius has distinct residual eigenvalues and the order is the
group ring of the sign. The separate crystalline point argument above
has different hypotheses. At 212651 the representation at 2 is trivial.
The degree-15 test bounds the sign quotient by four and the Hecke
action attains that bound. The pure change of ordinary unit therefore
descends to Hecke operators. Taking a square root gives weight one.
Sign freeness and multiplicity force integral equality, of rank eight
over the Witt vectors, with multiplicity two. The field sieve bounds
possible tangents. It does not construct the automorphic direction.

From this directory run

```sh
cd hecke-slice-profiles/replay
python3 check_sign_freeness.py
sage -python check_a5_integral.py
sage -python check_a5_integral.py --symbols
```

The internal run used Sage 10.9, PARI 2.17.3 and Pillow 12.3.
The two sieves leave 1 and 4 classes including zero. The two
dyadic supports in the latter case have sizes 12,12 and intersection 9.
The symbol cuts give 35443,58,32 and binary rank eight for the
sign products. The theta calculation also checks the T2 polynomial
on the quartic factor at 67. There is no upper-level calculation
or assertion about the unrefined unrestricted ring.

## Multiplicity from the splitting field

**Lemma (A dyadic bound on multiplicity).**
Consider a full ordinary weight-two block at prime level \(p>3\)
with trivial character, absolutely irreducible residual system
trivial at 2, and the marked local identities. Suppose that
after at most one linear cut the possible marked tangents have
coordinates spanned by \(x,y,z\). At dyadic reciprocity of
\(-1,2\), respectively, require the inertia and marked Frobenius
differences to have linear terms \(xI+yD,zI+yL\) with \(D,L\)
traceless and \({\rm Tr}(DL)\ne0\), or just scalar terms when
\(y=0\). Then \(M\le2\) on \(J_0(p)\), with equality if the
system occurs in Katz weight one at the same level with trivial
diamonds.

The [proof in Volume I, paper 1, §5.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex)
uses the ordered dyadic equations to kill the radical square in
the cut. If \(Y\) represents the cut then
\(2M-1=\dim\operatorname{soc}A\le\dim\ker Y=\dim A/YA\le4\).
The lower bound uses Wiese, Corollary 4.4, with the weight-one
hypothesis at 2. Neither Fricke freeness nor a presentation is
required. This also gives the rank-one cubic test below, including
3407 and 83591.

**Theorem (An icosahedral multiplicity test).**
Let an \(A_5\)-extension of \(\mathbf Q\) be unramified at
finite primes outside \(p>5,\ p\equiv3\bmod4\), with nontrivial
complex conjugation, complete splitting at 2 and decomposition
equal to inertia of order two at \(p\). For either coefficient
embedding the natural residual representation occurs with
multiplicity at least two. Equality holds if the degree-fifteen
square-class test leaves at most four classes with nonempty
distinct unions of supports at dyadic reciprocity of \(-1,2\).
One may impose the vanishing orbit sum under the cubic group
over the quintic before testing.

[Theorem I.2.5.4](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/icosahedral.tex)
uses Tate's projective lift with prescribed inertia as in Bhargava
and Ghate, Theorem 3.1 and Proposition 3.3, and Khare and
Wintenberger, Theorem 10.1(ii) and §10.2. The odd Artin
representation has conductor \(p\) and quadratic determinant.
Reduction yields the weight-one system. The field sieve bounds
the nonscalar tangent even with the tame mark moving. Retain the
scalar character of \(-1\), the pure ordinary mark and at most
one nonscalar direction. Removing the remaining scalar character
costs at most one cut.

**Corollary (Seventeen prime levels).**
For the seventeen quintics of Corollary I.2.5.5 the lower bound holds
throughout. Fourteen have multiplicity two. At
\(209939,322403,961643\) the two supports coincide and this
test gives no upper bound. At \(212651,263083,489659,624731,691931,
821971,903527,947707,948659,966379\) the completion is
\(\mathbf Q_p(\sqrt p)\), giving also the full rank-eight
refined integral comparison by Theorem I.2.5.1.

Run [the field checker](hecke-slice-profiles/replay/check_a5_readings.py)
under SageMath 10.9 with no arguments. It uses the resolvents,
class number and unit-index argument of Volume I, paper 2, P1. Each support has
size twelve, with intersection nine or twelve. The two double-root
residues determine the ramified completion. The default field test
is separate from the optional homology calculation at 169019.
[Corollary I.2.5.5](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/icosahedral.tex)
uses the seventeen specified inputs without an exhaustiveness claim.

## Prime-level growth for a fixed icosahedral image

[Kilford–Wiese, Question 1.9](https://arxiv.org/pdf/math/0612317#page=6)
asks whether the residual multiplicity is always two. The boundedness
of embedding dimension is the separate question in [§5](https://arxiv.org/pdf/math/0612317#page=23).
The tower of [Theorem E](#unbounded-cotangent-dimension-at-fixed-icosahedral-image)
keeps the residual representation but changes its allowed ramification.
Here the Hecke level itself is prime. The residual field varies and the
image stays \(A_5\).

Use the hypotheses of Theorem I.2.5.4 above. Put \(k=\mathbb F_4\),
\(G=\mathrm{SL}_2(k)\), \(H\) the upper unitriangular subgroup,
\(E=\Omega^H\), \(K=\Omega^{N_G(H)}\). These fields have degree
15 and 5. Let \(V\) be the column representation with matrix entries
squared. Let \(S_0(V)\) consist of classes in \(H^1(\mathbb Q,V)\)
unramified at every finite prime and trivial at infinity. For
\(S_f(V)\) allow unit classes at two. Put \(B=A/(U_p-1)\) for
the reduction with original sign fixed.

**Theorem (The prime-level tangent and the relative class group).**
For the ordinary 2-class ranks \(\rho_L\) put \(d=(\rho_E-\rho_K)/2\)
and \(a=\dim_k S_0(V)-1\). These are nonnegative integers. Then
\[
 a\le d\le 2a+1,\qquad
 \dim_k V_{\rm pr}=a+1,\quad
 e(\mathcal R/2)=a+4,\quad e(\mathcal R/(2,U_p-1))=a+3,
 \qquad 3\le e(B)\le e(A)\le a+4.
\]
There is one dimension of nonscalar inertia at two. Thus the
relative class rank is unbounded exactly when the refined
deformation embedding dimension is unbounded in this family.

The [proof of P1.5](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P1.tex)
has four steps.

1. Project a trace-zero cocycle to its off-diagonal entries.
   Strict conjugation also removes the projected coboundary
   \(\kappa\) of the matrix with diagonal \(1,0\). The image modulo
   scalar twists and marks is exactly \(S_f(V)/k\kappa\).
   The obstruction to lifting the column cocycle is scalar. Lift
   locally by unramified classes, a linear section at two and a
   coboundary at infinity. At the level prime subtract a coboundary
   on inertia and lift the remaining Frobenius value on the upper
   matrix line. Brauer injectivity gives a global lift. Remove excess
   odd ramification and the dyadic valuation by rational characters.
   Fixing the original sign costs one scalar dimension.
2. The trace of the determinant pairing gives Cartier self-duality.
   With \(S=\{2,p,\infty\}\), Poitou–Tate gives a self-annihilating
   localisation image. The unramified conditions are dual to the
   relaxed conditions. At two the quotient has dimension two over
   \(k\), so the image of \(S_f(V)/S_0(V)\) has dimension one.
3. On the nonzero columns of \(k^2\) take the functions homogeneous
   of degree two under scalar multiplication. This five-dimensional
   module \(W\) has filtration with factors \(V,k,V^{(2)}\).
   Shapiro identifies \(S_0(W)\) with one nontrivial eigenspace
   of the ordinary class characters of \(E\) under \(E/K\).
   Its dimension is \(d\). In the quotient by \(V\) the invariant
   line generated by the mixed monomial gives \(\kappa\) under the
   connecting map. Local splitting on every inertia group ensures
   that unramifiedness passes to preimages in both filtrations.
   Thus the first image has dimension \(a\) and the remaining
   quotient has dimension at most \(a+1\).
4. The Fricke sign is free, so \(B\) retains type \(2M-1\ge3\).
   If it had embedding dimension at most two, one linear cut would
   leave just the pure ordinary mark. Its square vanishes, contradicting
   the type bound by rank-nullity.

The exact inputs for the first three steps are
[Milne, Arithmetic Duality Theorems, I.4.10(b)](https://www.jmilne.org/math/Books/ADTnot.pdf)
and [Class Field Theory, Theorems 0.4, 0.8, II.1.11 and VIII.4.2](https://www.jmilne.org/math/CourseNotes/CFT.pdf).
[Calegari–Geraghty, Remark 4.13](https://arxiv.org/abs/1207.4224)
discuss the expected multiplicity at two and the needed compatibility
of their method with modularity lifting at two. No such general
compatibility is assumed here.

**Corollary (Multiplicity from the relative class group).**
If \(d=0\) then \(e(B)=3\) and \(3\le e(A)\le4\). If also the
completion is \(\mathbb Q_p(\sqrt p)\) or the unique projective
direction has independent dyadic columns, then \(M=2,\ e(A)=4\).
The [proof of P1.6](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P1.tex)
uses the three-dimensional fixed-sign tangent. In the first case remove
the nonscalar direction. The remaining scalar character of \(p\)
is ramified at two, so together with the mark it kills the radical
square by the ordered equations. In the second case remove the
scalar character and use independence. Either cut has length three.
If \(u=U_p-1\) were in the radical square of \(A\), the same cut
by \(Y\) would give \(u=Yc\) in \(A\). Sign freeness would imply
\((0:Y)=ucA\), a cyclic module. It cannot equal the three-dimensional
socle as its length would require. The seventeen systems of Corollary
14.5 all have \(e(B)=3\). Fourteen have \(e(A)=4\) by this test.
At 209939, 322403 and 961643 the column test alone is inconclusive. The [minimal comparison](#minimal-lifting-at-two) gives equality at all seventeen levels.

**Proposition (A linear test for all the unramified directions).**
For \(\lambda\) in the indicated eigenspace of class characters of
\(E\), test for each \(C\) in a basis of \(\mathrm{Cl}(\Omega)/2\)
whether the function
\[
            g e_1\longmapsto
            \lambda\bigl(N_{\Omega/E}(g^{-1} C)\bigr)
\]
lies in the span of \(x^2,y^2\). The solution space has dimension
\(a\). [P1.7](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P1.tex)
proves that the quotient class left after the tests cannot be a
nonzero inflated class. On the upper unitriangular subgroup,
being a coboundary on each involution forces one common coboundary
by additivity. Restriction then detects vanishing by odd index.
This test uses the ordinary class groups and their maps. The earlier
weight-zero-or-eight sieve at a selected list of split primes gives
an upper bound.

**Proposition (Good primes detect the entire projective tangent).**
Let \(b\) be the dimension of the intersection of the projective
Hecke tangent image with \(S_0(V)/k\kappa\). Every functional
on \(S_f(V)/k\kappa\) is a trace reading at a positive-density
set of good primes with transvection Frobenius. Then
\(b+1\le e(A)\le b+4\). By [P1.8](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P1.tex),
restriction to \(G_\Omega\) is injective modulo \(k\kappa\).
Independent restrictions jointly surject onto the product of the
column modules. Chebotarev prescribes their lower entries at one
transvection. For a dual basis starting with the inertia functional,
choose primes \(q_0,\ldots,q_a\) giving those readings. In the
cotangent space of \(A\),
\[
 b=\dim\langle[T_{q_0}],\ldots,[T_{q_a}]\rangle-
                   \dim\langle[T_{q_0}]\rangle .
\]

The [minimal integral comparison](#minimal-lifting-at-two)
now gives \(b=a\) for this family. Thus unbounded relative class rank
would suffice for unbounded Hecke embedding dimension. It remains
to produce the fields. The [cubic quotient](HECKE_COTANGENT_DIRECTIONS.md#the-cubic-class-group-inside-the-prime-level-tangent-space)
realises class directions by a different argument.

## Class groups and embedding dimension

**Theorem (Class group multiplicity and embedding dimension).**
Take the [minimal problem](#minimal-lifting-at-two) of P10 before imposing
a comparison test. In particular the conductor \(N>4\) is odd squarefree,
the weight-two system is ordinary of trivial character and absolutely
irreducible over its trace field \(k\), and the residual representation
is trivial at two with transvection inertia at each level prime.
Write \(G\) for the residual image, \(\Omega\) for the field cut out by
\(\bar\rho\), \(s=\omega(N)\), and \(t=1\) if \(\Omega\) is totally real
and zero otherwise. Use the ordinary class group and put
\[
 V=\operatorname{ad}^0\bar\rho/kI,\qquad
 C=\mathrm{Cl}(\Omega)/2,\qquad
 D=\operatorname{Hom}_{\mathbb F_2[G]}(C,V),\qquad m_V=\dim_k D .
\]
This is the multiplicity in the maximal semisimple quotient of
\(C\otimes_{\mathbb F_2} k\). Other composition factors need not lift
to maps from \(C\). With all marks variable,
\[
\begin{aligned}
 e(A)&=m_V+s+3+t-\epsilon &&(G\text{ nonsolvable}),\\
 e(\mathcal R/2)&=m_V+s+2+t &&(G\text{ dihedral with odd rotation order}).
\end{aligned}
\]
Here \(\epsilon=\operatorname{rank}_k(D\to H^2(G,V))\) under
transgression is at most one, zero for \(A_5\). The first equality
uses P10.2. The second gives the Hecke dimension wherever the
minimal comparison holds. At prime level this yields the following
equivalences without having to assume that comparison in the cubic case.

- In the [negative cubic family](HECKE_COTANGENT_DIRECTIONS.md#the-cubic-class-group-inside-the-prime-level-tangent-space)
  the three-letter module is \(k\oplus V\). Local Shapiro gives
  \(m_V=\rho_K\), and Theorem 5.1 gives \(m_V+1\le e(A)\le m_V+3\).
- In [P1.5](#prime-level-growth-for-a-fixed-icosahedral-image),
  \(a=m_V\), \(e(A)=m_V+4\), and \(m_V\le d\le 2m_V+1\).
  The [six-letter permutation module](HECKE_ICOSAHEDRAL_FIVE.md#an-exact-test-in-degree-six)
  gives the exact value \(m_V=\lfloor\rho_M/2\rfloor\) from the ordinary
  2-class rank of the sextic field fixed by a Sylow 5-normalizer.
- For every nonsolvable image in P10.2 at prime conductor,
  \(3\le e(A)-m_V\le5\). In each of these families unboundedness
  on either side is equivalent to unboundedness on the other.
  Producing fields with unbounded \(m_V\) remains open here.

[Theorem I.2.5.7](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/icosahedral.tex)
and [P13](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P13.tex)
give the argument. For \(S_0\) impose unramifiedness everywhere and
splitting at infinity. Relaxing to unit coordinates at two and allowing
all real classes adds \(1+t\) by local duality and Poitou–Tate. Counting
cocycles before quotienting by all strict matrix conjugations adds
\(s+1\) more, including the ordinary unit. Restriction gives
\[
 0\longrightarrow H^1(G,V)\longrightarrow S_0
 \longrightarrow D\xrightarrow{\partial}H^2(G,V).
\]
For \(G=\mathrm{SL}_2(k)\), \(k=\mathbb F_{2^f}\), the upper unipotent
subgroup has degree-one coordinates \(X_i(x)=x^{2^i}\). The upper line
sequence kills \(X_1\) in cohomology. The diagonal torus leaves \(X_0\)
in degree one and at most \(X_{f-1}^2\) in degree two, the latter lost
for \(f=2\). For dihedral image the odd rotations give zero in both degrees.

**How to decide the one possible correction.** For \(f\ge3\) take
\(b\in k^\times\) with \(b^3\ne1\). In the Galois group over
\(\mathbb Q\) of the elementary two-part of the ordinary Hilbert class
field of \(\Omega\), take lifts \(r,s'\) of the upper unipotents
with entries \(1,b\). Then \(\epsilon\) is the rank on \(D\) of
\[
 \phi\longmapsto\phi([r,s'])+b^2\phi(r^2)+b^{-2}\phi((s')^2).
\]
All three arguments lie in \(C\). This computes the commutator after
making the two lifts involutions in the pushout by \(\phi\). It is
independent of the lifts. The possible degree-two generator gives
\(b^2+b^{-1}\) on the upper line. This supplies a test even though
each cyclic restriction vanishes.

As an internal algebra check, in the model with factor set
\(m(xy)^{2^{f-1}}e_1\) take \(m=0,1\) and vary both lower coordinates
of the lifts. The upper coordinates cancel. This GP calculation tests
96, 896 and 7680 choices respectively, including the excluded values of
\(b\) as controls. It makes no claim that a nonsplit model is realised
by a residual number field.

~~~gp
{
for(f=2,4,
  q=2^f; a=ffgen((x^f+x+1)*Mod(1,2),'a); M=0;
  for(i=0,q-2,
    b=a^i;
    for(m=0,1,for(j=0,q-1,for(k=0,q-1,
      c=if(j,a^j,0*a); d=if(k,a^k,0*a);
      r2=c+m; s2=b^2*d+m*b;
      comm=d+b^2*c;
      z=comm+b^2*r2+s2/b^2;
      if(z!=m*(b^2+1/b) || (z==0)!=(m==0 || b^3==1),error("lift"));
      M++
    )))
  ); print(q," ",M)
)
}
~~~

There is an earlier [arithmetic obstruction](HECKE_DESCENT_CORRECTION.md#the-frobenius-sum).
For \(\mathrm{SL}_2(\mathbb F_8)\) at prime level a nonzero correction
requires \(D_p=I_p\), and \(p\equiv3\bmod4\) exactly when complex
conjugation is nontrivial. For the surviving cases the
[relative norm test](HECKE_DESCENT_CORRECTION.md#an-exact-test-when-the-local-obstructions-pass)
uses the degree-63 Sylow fixed field and the dual Selmer space.
The [upper triangular subgroup](HECKE_DESCENT_CORRECTION.md#realization-on-the-upper-triangular-subgroup)
realizes the restricted class arithmetically. Realization for the
full group with the required splitting at two is open here.

## Testing more than one direction at prime level

**Theorem (A finite comparison by multiplication chains).**

Keep the ordinary prime-level problem of Volume I, paper 2, §5.1 with trivial restriction
at 2 and the residual Fricke criterion. Write \(S=\mathcal R/(2,u)\)
and \(B=A/uA\). If the completion at \(p\) is \(\mathbb Q_p(\sqrt p)\),
\(\dim V_{\rm pr}=2\) and some line has independent dyadic columns,
a linear combination \(Y\) of shifted good traces cutting out that line
has \(d=\dim_k S/YS=4\). In particular multiplicity is at most two.

For any finite such \(d\), even without the completion and tangent
conditions, choose \(e\ge1\) with \(Y^eB=0\). The comparison holds
exactly when the kernel of multiplication by \(Y\) in \(S/Y^{e+1}S\)
maps with rank \(d\) into \(B\). Equivalently, test the images of
these elements multiplied by \(u\) against \(d\) linear forms on \(A\).
This needs a deformation-side calculation as well as a Hecke reading.

The [proof of Theorem P1.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P1.tex)
uses the dyadic identities after one linear cut. Theorem A with
\(I=(Y)\) gives the finite test. When \(B\) has \(d\) chains of
lengths \(h_i\), lift their initial vectors to \(b_i\) in \(S\).
Test \(Y^{h_i} b_i\in Y^{h_i+1}S_*\) for each chain. These are
exactly the graded module relations in this case. No bound on \(e\)
independent of the system is claimed.

**Proposition (A scalar direction and three chains at 169019).**

For the 17 explicit quintics in the [field and symbol checker](hecke-slice-profiles/replay/check_a5_readings.py),
\(\dim_{\mathbb F_4} V_{\rm pr}\le1\). This is a finite list found
with the PARI nflistdata tables. It contains the levels
169019, 200483, 209939, 212651, 263083, 322403, 489659, 624731,
691931, 821971, 854083, 903527, 923179, 947707, 948659, 961643 and
966379. The degree-15 character has zero orbit sum over the quintic.
Extension and norm identify the 2-primary class groups by the
certified equality of their orders. This forces the character's
ideal class to vanish even when the class groups have even order.
The ten split-prime tests on units leave four classes per field.
Two nonscalar directions require at least sixteen classes in the
image. This excludes the displayed list, with no completeness claim.

At 169019 use \(x^5-x^4+7x^3+x^2+376x-128\).
The completion at the level is \(\mathbb Q_p(\sqrt{-p})\). The
surviving scalar twist is unramified at 2. Cutting by \(Y=T_7+1\)
removes it, and \(\dim V_{\rm pr}=1\). Use
\(Z=T_2+1+Y+\bar a_3Y^2\), \(W=T_{11}+1+Y+Y^2\). The coefficient
\(\bar a_3\) lies outside the prime field. The primary cuts have
binary dimensions \(28171,78,72\). The Hecke image has binary
dimension 36, saturating the integral bound, and
\[
  B=\mathbb F_4[Y,Z,W]/(Y^5,Y^2 Z,Y^2 W,Z^2,ZW,W^2).
\]
The three ends \(Y^4,YZ,YW\) multiplied by the sign shift have
binary rank six including their coefficient multiples. See
[Proposition P1.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P1.tex).
In \(S\) use the ordinary unit for \(T_2\) and good traces at 7
and 11. The three tests are
\(Y^5\in Y^6 S\) and \(Y^2 Z,Y^2 W\in Y^3 S\).

**Theorem (Refined integral comparison at 169019).**

For this system the full refined comparison holds over the Witt
vectors of \(\mathbb F_4\), of rank eighteen and multiplicity two.
The local problem is the one in Volume I, paper 2, §5.1 with variable ordinary unit,
finite flat underlying module, both dyadic identities and no chosen
line. The Hecke input is the nine-dimensional quotient above.

[Theorem P1.3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P1.tex) proves the
three vanishings in the extension obtained by dividing the kernel
of \(S\to B\) by its product with the radical. Nakayama then kills
the kernel. Removing the first scalar twist along the length-five
chain leaves a second coefficient whose trace is the character of
\(-p\). For its lower entry one must allow two odd valuations at
the three unramified places over \(p\) and weights six or ten at
split probes where the character is nontrivial. Of 1536 classes,
108 survive and give 36 dyadic pairs. They force the relative
positions \((h,b,l)=(1,1,0)\), and every survivor is nonsquare
at four of the six ramified places. Thus the tame coefficient
\(\beta_2\) is nonzero. Its appearance one degree later in the
scalar inertia term forces \(Y^5=0\) in the extension. The checker
verifies the rank-five linear system for all 16 remaining choices
of \(d,g\). The passage from the third cocycle to scalar inertia
is a written argument. This is an internal calculation, with no
claim of a blind prediction.

Run from the replay directory with Sage 10.9 and assertions enabled.

~~~sh
sage -python check_a5_readings.py
sage -python check_a5_readings.py --symbols
~~~

The first command also accepts a list of the displayed primes.
The second constructs relative symbols at 169019 from scratch.

## Two nonscalar directions at 3407

[Volume I, paper 1, §5.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex) gives a multiplicity test.
[Volume I, paper 2, §P1.a](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P1.tex) gives the integral comparisons.
Throughout, \(K\) has negative prime discriminant \(-p\), with 2
split completely. The refined problem retains finite flatness,
both ordered dyadic equations, the ordinary unit and the tame sign.

**Corollary (Multiplicity from one dyadic test).**
Suppose the class group has 2-rank one. For a Selmer class with
even valuations, take the three Hilbert bits against \(-1\)
and those against 2. If the two columns are independent modulo
\(111\), the full block has socle dimension three and residual
multiplicity two on \(J_0(p)\). Kill the third Selmer coordinate
after choosing the scalar and this class. The four independent
matrix coefficients in the ordered equation force a square-zero
radical in this quotient of dimension at most four. The socle is
in the kernel of multiplication by the killed generator, so has
dimension at most four. The dyadic bound above and the cubic
weight-one class series give multiplicity two, hence type three.
This argument needs no symbol computation.

**Lemma (Parity of a primitive).**
For any number field with 2 split completely let
\((\eta)=\mathfrak b^2\) and assume \(\eta\sim\pm1\) at each
dyadic place. The obstruction to solving
\(\partial z=\chi_\eta\smile\chi_{-\eta}\) with zero restriction
to odd inertia and unit characters at 2 is exactly
\[
  \omega(\eta)=[\mathfrak b]+
  \sum_{\mathfrak p\mid2,\ \eta\sim-1}[\mathfrak p]\in\mathrm{Cl}(K)/2.
\]
Use the fourth root of \(\eta\). At the exceptional dyadic places
the relevant square root is of \(2\sqrt{-\eta}\), giving the extra
valuation. Changing a primitive adds a quadratic character, hence a
principal divisor modulo two. The vanishing criterion concerns this
one cochain problem. It does not assert the existence of a deformation.

**Lemma (The graded cubic relation).**
Assume the 2-primary class group is cyclic of order divisible by four.
On a Selmer basis \((-1,a,\eta)\) require
the triples of dyadic columns and tame bits
\((111,000,1),(000,101,0),(001,000,0)\), respectively. In the
universal special fibre use the dual generators \(u,V,X\) along
with the ordinary mark \(t\), and put \(Y=X+V\). Then
\(XY^2=X^3=0\) in the third graded piece. From degree four on only
\(V^n,tV^{n-1}\) are needed to span each layer.

The rows force \(\omega(\eta)\ne0\). The half-ideal class is killed
by two, hence divisible by two. The exceptional dyadic prime has
nontrivial Frobenius under the unramified character of \(a\).
This also explains why the test does not require finding a norm solution.

In the proof the lower slope is corrected by a square and a
multiple of the linear diagonal entry. Its differential through
degree three is
\((\chi_a\smile\chi_a)V^3+(\chi_\eta\smile\chi_{-\eta})X^3\).
A cyclic quartic lift removes the first term. Any functional
reading one on \(X^3\) now gives the forbidden primitive. In
particular no prior independence in degree two is needed.

There is a literal bound on chains as well. In degree two,
\(Y(X,u,V,t)=(X^2,uX,V^2,tV)\), hence \(\mathfrak m^2=Y\mathfrak m\).
Thus \(Y^2X\in Y^2\mathfrak m^2\) and \(Y^3u\in Y^3\mathfrak m^2\).
Change \(X,u\) by radical squares to get module generators killed
by \(Y^2,Y^3\) respectively, keeping \(Y\) fixed. Along with
\(1,t\) they span over the polynomial ring in \(Y\).
At most two chains exceed length three, and at most three exceed
length two. The named operators need no such correction to state
the graded result.

The sufficient comparison test in Volume I, paper 2, §P1.a uses three Hecke products
and the dimension lower bound. Passing to the extension by the
kernel modulo its radical multiple prevents an extra infinitesimal
layer. Neither application assumes Fricke freeness.

**Theorem (Refined integral comparison at 3407).**
For \(K\) defined by \(Z^3-Z^2+10Z+16\) the full refined comparison
is an isomorphism of rank sixteen over \(\mathbb Z_2\). The marked
tangent after fixing the tame sign has dimension three, including two
nonscalar directions. Multiplicity is two. With \(X=T_5+T_{17}\)
and \(V=T_{17}\), the sign has rank seven. The \(Y=T_5\) chains
have lengths \(6,5,3,2\), and \(XY^2=X^3=V^5=Y^5\ne0\).
[Kilford–Wiese, Appendix B](https://arxiv.org/pdf/math/0612317#page=40)
already list dimension 16, embedding dimension 4 and defect 2.

### Prediction at 83591

Before computing the modular symbols, use the system of
\(\theta^3-\theta^2-4\theta+224=0\) at \(p=83591\). Put
\(u=1+U_p,\ t=1+T_2,\ X=T_{37},\ V=T_7,\ Y=X+V\).
The [field check](hecke-slice-profiles/replay/check_cubic_parity.py)
gives the same ordered dyadic bits and ideal class obstruction as
at 3407. The trace coordinates \(u,V,X\) are dual to
\(-1,a,\eta\). The exceptional dyadic prime has odd class while
the half-ideal of \(\eta\) has even class.

* Arithmetic prediction in the full block, with the sign retained:
  \(XY^2=X^3=0\) in \(\mathfrak m^3/\mathfrak m^4\).
  The correction to the slope is the square of the upper left
  entry minus one. Its differential leaves the two diagonal cup
  products. The unramified one has a cyclic quartic lift, while the
  other has the nonzero class obstruction. This predicts a graded
  chain end and does not predict literal zero in the full block.
* Separate lower-bound prediction by analogy with 3407:
  \(XY\ne0\) in \(\mathfrak m^2/\mathfrak m^3\), with the first
  four Hilbert coefficients \(1,4,4,3\). This part needs a check.
  No length, type or integral comparison is assumed here.

### Outcome of the prediction

**Theorem (Refined integral comparison at 83591).**
The full refined integral comparison for the system above is an
isomorphism of rank 24 over \(\mathbb Z_2\). The sign has rank
eleven. After fixing it, there are two nonscalar directions and
the pure mark. Multiplicity is two. The \(Y\)-chains have lengths
\(10,9,3,2\), and in the full block
\[
 XY^2=V^7+tV^7\ne0,\qquad X^3=V^9\ne0 .
\]

The [prediction](https://github.com/royvanrijn/jacobian-research/blob/3bc0e35ce352f682fa103a882226d6cb70b9af8a/research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#prediction-at-83591)
preceded the first symbol run here. The radical orders of \(XY,XY^2,X^3\)
are \(2,7,9\), and the Hilbert function starts \(1,4,4,3\).
Both predictions hold. Modular symbols supplied the higher terms,
the length and the lower bound. For the comparison test take
\((h,k)=(5,4),(9,6)\) in increasing order of level. The proof
and the remaining products are in Theorem P1.4. Recovering these
higher terms from arithmetic alone remains open.

From [replay](hecke-slice-profiles/replay/) run the following with
assertions enabled. The internal checks used Python 3.12.3 and
PARI/GP 2.15.4.

```sh
python3 check_cubic_parity.py
python3 check_cubic_chains.py
python3 check_prime_boundaries.py
```

The first checks the fields, ideal classes, local bits and trace
coordinates without modular forms. The second constructs the relative
homology actions from scratch using `check_59471_symbols.py` and
checks the full multiplication, chain bases, radical layers, sign
and socle. The third retains the alternative norm calculation at
3407 and the trace image for Proposition I.3.5.6. The cochain correction
and the integral comparison are written arguments.

## Simultaneous level raising and multiplicity

**Lemma (The integral new quotient).**

At any odd base level \(N\),
let \(B\) be a full weight-two block at 2 with trivial character and
absolutely irreducible residual representation. Add \(q\nmid 2N\) with
residual trace zero. With \(T\) the upper block, \(U=U_q\) and
\(\delta=U^2-1\), the old image is \(D=B[U]/(U^2-T_q^{(0)}U+q)\).
Multiplication by \(\delta\) identifies \(D\) with the kernel on
the new subspace. Thus the new image is \(T/(\delta)\). No comparison
or ordinarity hypothesis is needed. The common quotient tests weak
eigenforms even at scalar Frobenius at 2 or at \(q\).

The [proof in Volume I, paper 2, §2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/old-and-new.tex)
combines [Ribet, §2, equation (3), Propositions 1–2 and Theorem 2](sources/ribet-raising-levels.pdf)
with [Agashe–Ribet–Stein, Proposition 5.10](sources/agashe-ribet-stein-modular-degree-congruences.pdf#page=12).
The old companion matrix \(L\) gives \(L^2-I\) equal to the degeneracy
composite up to a left unit. After the Shimura terms disappear the
intersection is exactly the kernel of \(\delta\) on the old divisible
group. Killing it forces divisibility by \(\delta\) in the old order by
saturation at 2. This bypasses the arbitrary ideal-kernel faithfulness
question after Proposition 11 of [Tsaknias–Wiese, Theorem 5 and Corollary 6](https://arxiv.org/pdf/1612.05017).
In particular with \(a=\pm1\), the equation
\(\theta(T_q^{(0)})=(q+1)a\) suffices for a weak raise at odd level
also in their excluded residual case. This does not lift the weak
map to an individual characteristic-zero eigenform.

**Theorem (Simultaneous old and new conditions).**

In addition take
\(N\) squarefree, \(B\) ordinary and the residual representation
unramified at 2. Add any finite set \(Q\) of odd good primes with
trace zero residually, at most one with scalar residual Frobenius.
The simultaneous new image is the quotient by all \(\delta_q\).
The old and new images admit the same marked map with values in a
local Artinian coefficient algebra exactly when
\(a_q^2=1,\ \theta(T_q^{(0)})=(q+1)a_q\) for every \(q\).
All added sign patterns occur in characteristic zero.

At a transvection prime the inertia ideal \((b_q)\) cuts out
precisely the old image. Multiplication alternately by \(b_q\)
and \(\delta_q\) is exact integrally and modulo two after any old
or new conditions at other transvections, including after a scalar
new condition taken first. If all primes are transvections the
mixed images all have the base type, and the full ideal on the
upper Jacobian has the original multiplicity. These are assertions
about Hecke algebras before comparison with deformation rings.

The steps to audit in [Volume I, paper 2, Theorem C](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/old-and-new.tex) are the following.

1. [Ribet, Theorem 3.12](https://math.berkeley.edu/~ribet/Articles/invent_100.pdf#page=20)
   annihilates the component group for \(J_0(Nq)\) by every good
   \(T_s-(s+1)\). We use this only at \(\Gamma_0\). Lifting torsion
   on the identity component preserves the rank of the inertia
   difference on reduction. Matrix units transfer this to \(b_q\)
   without assuming freeness over the Hecke algebra.
2. Use [Wiese, Situation 1.1(II) and Corollary 2.3](https://arxiv.org/pdf/math/0612318)
   at the full ordinary upstairs system. The effective diamond
   retraction in Proposition 2.7 makes the outer terms free over
   the 2-group so invariants are exact here. The identification of
   the middle term and the full multiplicity formula use
   [Kilford–Wiese, proof of Proposition 2.6 and Corollary 2.5](https://arxiv.org/pdf/math/0612317).
   With \(d\) the old rank, \(\delta_q\) has rank \(d\) on both
   outer terms and the middle \(b_q\)-kernel has dimension \(2d\).
   This forces equality, including on the algebra itself.
3. Apply the [exact-pair lemma in Volume I, paper 2, §2.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/old-and-new.tex)
   with \(x_i=b_i,\ y_i=\delta_i\). Exactness after the other
   old conditions follows by free quadratic base change. To impose
   a scalar new condition use the old injection at that prime first.
   No periodicity at a scalar prime is claimed.

### The algebra of successive conditions

Suppose \(R\) is finite free and local over \(W(k)\) with radical
pairs \(x_i,y_i\). Assume each pair generates mutual annihilators
even after killing any subset of the other \(x_j\).
This is a strong sequence in the sense of
[Dibaei–Gheibi, Definition 4.1](https://arxiv.org/pdf/1112.2353v3#page=12).
For any choice of one equation \(a_i\) from each of \(s\) distinct
pairs, let \(c_i\) be its partner and \(I=(a_i)\). Then
\[
 R/I\xrightarrow[\sim]{\ \prod c_i\ }(0:I)=\bigcap_i c_iR .
\]
Indeed, use the exact sequence from \(R/(x_i)\) into \(R\) by
\(y_i\) with quotient \(R/(y_i)\). The homology sequence for
another pair propagates exactness from the first two terms to
the third. Both quotients embed into the middle term, so induction
preserves freeness over the coefficient ring and reduction remains
exact. Each multiplication identifies the quotient by its equation
with the annihilator of that equation. Iterating proves the formula.
The joint annihilator contains the entire socle in the special fibre.
Tensoring the one-sided periodic resolutions gives the minimal
resolution of \(R/I\) over \(R\), with rank series \((1-z)^{-s}\)
integrally and after reduction. This is a relative series, distinct
from the residue-field series below.

**Corollary (The entire base order on each sign).**

If \(C\ne0\) is an
Artinian quotient of \(B\) on which all \(q+1,T_q^{(0)}\) vanish,
the simultaneous new image surjects onto \(C[(C_2)^Q]\) and its
integral image on each added sign subspace surjects onto \(C\).
Multiplying by the product of the unnormalised sign sums and reading
the coefficient at the identity proves descent. With nontrivial
residual complex conjugation, the Frobenius class of complex
conjugation modulo \(2^aB\) works for \(C=B/2^aB\), for each fixed
\(a\ge1\). See the [proof and examples](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/old-and-new.tex).
The prime set may depend on \(a\). This uses the Chebotarev
argument of [Tsaknias–Wiese, Corollary 7](https://arxiv.org/pdf/1612.05017#page=8)
on the entire base order.

In particular the full rank is at least \(4^{|Q|}\dim_k(C/2C)\).
For a subset \(J\subseteq Q\) take each of the \(2^{|J|}\) new
signs at \(J\) and retain the \(2^{|Q|-|J|}\) translates at the
other primes. The rational spaces for distinct \(J\) are disjoint
by the conductor. For \(C=B/2^aB\) this gives at least \(4^{|Q|}\)
times the original rank.

### Integral congruences for the added signs

**Corollary (Freeness for the added signs).**

Under Theorem C, set \(\mathcal O=W(k)\), \(t=|Q|\) and let
\(H=C_2^t\) act by the added involutions. The simultaneous new
order and its integral cusp lattice are each free over
\(\mathcal O[H]\). For either lattice \(L\) of \(\mathcal O\)-rank
\(2^tm\), the congruence group for all the \(H\)-characters is
\[
 L/\sum_\chi L^\chi\simeq
 \bigoplus_{i=1}^t(\mathcal O/2^i)^{m\binom ti}.
\]
It has exponent \(2^t\). At prime base level equal to the residual
conductor with image \(A_5\), one may include the original sign
and use \(t+1\) and \(m/2\) instead. These groups measure the
failure of a simultaneous integral splitting. No pair of eigenforms
is asserted to agree to this precision.

The common quotient already gives one regular summand. Lift a
generator and a retraction modulo two, extending the coefficient
at the identity equivariantly by translation. Their composite is
invertible. The [full proof in Volume I, paper 2, §4.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/lattices.tex)
gives the multiplicity of this summand.

1. Choose an auxiliary prime congruent to three modulo four at which
   each added prime is a square and the residual trace is nonzero.
   Disjointness follows from residual unramifiedness at two and the
   added primes. For \(A_5\) there is no nontrivial abelian quotient.
   The residual sign criterion gives freeness on the full cusp lattice
   after lifting a modular basis.
2. Dualise the saturated sequence of Theorem C, taking the scalar
   prime first if present. At each cut, on the two old translates
   correct \(U_q^2-1\) by the inverse of
   \(\left(\begin{smallmatrix}-1&T_q^{(0)}\\0&-1\end{smallmatrix}\right)\).
   The resulting matrix has diagonal \(q+1\) and off-diagonal
   \(T_q^{(0)}\). It commutes with the swap. Thus the quotient is
   the lower cusp lattice tensored with a regular pair, free by
   induction. Splitting gives freeness of the kernel.
3. On the final lattice use \(W_q=-U_q\) and coefficient duality.
   Tensor the Smith form \((1,2)\) of the sign matrix. Restriction
   to any subgroup stays free, so every indicated sign quotient
   gives the actual integral sign image.

In particular the exponent is unbounded at fixed multiplicity two
on the full Jacobian, either over 431 with inert raises or in
Theorem E. Theorem D also treats the original Fricke involution
for inert raises, where the base need not be free for that sign.

### The ideal supported on prescribed signs

At transvection primes the [signed table](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/lattices.tex)
uses the freeness just proved. Choose one row per selected prime.

| Condition | Equation \(a_q\) | Partner \(c_q\) |
| --- | --- | --- |
| Old | \(b_q\) | \(\delta_q\) |
| New | \(\delta_q\) | \(b_q\) |
| New with \(U_q=\sigma\) | \(U_q-\sigma\) | \(b_q(U_q+\sigma)\) |

First make the unsigned cuts. Both one-prime sequences split over
the group ring of signs to be fixed elsewhere because the old and
new terms are free over that ring. Thus specialisation preserves
exactness. Write \(x=U_q-\sigma,\ y=U_q+\sigma\). Then \(xy=\delta_q\)
and \((0:x)\) lies in \(b_qR\simeq R/(\delta_q)\). On this last
module \(x,y\) are exact partners by sign freeness. Pulling back
gives \((0:x)=b_qyR,\ (0:b_qy)=xR\). In the prime-level
icosahedral case of the sign corollary we can specialise the
original sign first for the same reason.

The product formula identifies the integral image on the chosen
rational subspace with the supported ideal \((\prod c_q)\) as
a module. In particular the Manin projection has a single
generator. Its application to the cohomology lattice requires
the separate projection argument in Volume II, §2.

### Betti numbers under change of level

**Corollary (Betti numbers under change of level).**

For transvection primes in Theorem C let \(R\) be any mixed special
fibre. Its residue-field Poincaré series satisfies
\[
 (1-z)^{e(R)}P_k^R(z)=(1-z)^{e(B/2B)}P_k^{B/2B}(z).
\]
The full and simultaneous new rings have identical series since
the new equations are squares modulo two. The normalised expression
also persists on imposing added signs at primes required to be new.

In the [proof](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/lattices.tex)
use [Avramov–Henriques–Şega, §3.1 and Theorem 6.1](https://arxiv.org/pdf/1010.2143v4#page=14).
For a quasi-complete-intersection quotient, the residue-field series
times \((1-z)^e/(1-z^2)^{\mathrm{depth}}\) is unchanged. At each
stage the principal ideals of \(b_q\) and \(\delta_q\) are mutual
annihilators. Both are proper, hence nonzero, so either generator
is an exact zero-divisor. Compare an old root \(1+X\) with the
base by killing either the monic old polynomial or \(X\) in the
same local polynomial ring. Both are regular. All the compared
finite fibres have depth zero. Each signed row is itself an
exact pair by the preceding argument. The scalar cut in Theorem C
has no such general annihilator assertion.

### The series at every prime depth

**Corollary (The series at every prime depth).**
For the prime blocks
of Theorem B.1, \(\beta_i^A(k)=3^i\) at every depth \(r\ge2\).
The [resolution in Volume I, paper 2, §4.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/lattices.tex)
uses \(A=S\ltimes M\) with \(S=k[x]/x^r\) and
\(M=S/(x^{r-1})\oplus k\). Resolving the two cyclic summands over
\(S\) gives \(P_M^S=2P_k^S=2/(1-z)\). Each suspended factor in
the tensor resolution contributes \(zP_M^S\), so summing over the
number of factors gives
\[
 P_k^A=\frac{P_k^S}{1-zP_M^S},\qquad
 \frac{1}{P_k^A}=\frac{1-zP_M^S}{P_k^S}=(1-z)-2z=1-3z.
\]
The proof gives the local resolution directly. Compare the graded
trivial extension formula in [Avramov, (A.5.1)](https://arxiv.org/pdf/1105.3991v2#page=21).

As a check on the reciprocal formula, the
[resolution checker](hecke-slice-profiles/replay/check_hecke_betti.py)
builds the monomial tables of Theorem B.1 for depths 2 through 5.
At each depth the first six free ranks are \(1,3,9,27,81,243\).
They satisfy \(\beta_i=1+2\sum_{j<i}\beta_j\), obtained by clearing
the denominator above. This tests the presentations directly.
The separate symbol checks are described [below](#residue-field-resolutions-at-212651).

For this base, the elementary family and the base 212651 the
normalised series is the same. In the mixed images of the
[change of level formula](#betti-numbers-under-change-of-level)
at transvection primes, including the sign choices allowed there
and the original sign at 212651, it follows that
\[
   P_k^R(z)=\frac{1}{(1-3z)(1-z)^{e-3}},\qquad e=e(R).
\]
Subtracting the independent Koszul classes from the second Betti
number gives \(e+3\) minimal defining relations.

### Three resolutions at minimal level

**Theorem (Three resolutions at minimal level).**
Take the [minimal marked problem](#minimal-lifting-at-two) of P10.
Assume the rank-three test of P10.1 succeeds, or use P10.2 for
nonsolvable image. Let \(R\) be the special fibre at that level
or a mixed special fibre in the [transvection formula](#betti-numbers-under-change-of-level),
including the allowed added signs. Put \(e=\dim_k\mathfrak m_R/\mathfrak m_R^2\)
and \(R^\vee=\operatorname{Hom}_k(R,k)\). The full multiplicity
is two. The series for the indicated modules are
\[
 P_k^R(z)=\frac{1}{(1-3z)(1-z)^{e-3}},\qquad
 P_{R^\vee}^R(z)=\frac{3-z}{1-3z},\qquad
 P_{H'}^{T'}(z)=4+\frac{8z}{1-3z}.
\]
The third formula concerns the integral projected lattices of
[Theorem I.2.2.2](HECKE_PRIME_DEPTH.md#integral-cohomology-and-the-full-ideal)
before fixing signs. A minimal presentation of \(R\) has \(e+3\)
relations. This includes all seventeen icosahedral prime systems,
with \(e=4\) at the base. Type three by itself is not the hypothesis.

[Theorem I.2.4.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/lattices.tex)
and [P10.c](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/P10.tex)
use two parameter ideals of the same ring \(C\). In P10.1 the rank
test forces \(A=C/(f)\) with \(f\) regular. In P10.2 the tame and real
hypersurfaces are included in the equations and two comes first in
the regular sequence. Thus in both cases \(C\) is the dyadic ring
modulo two with extra formal variables. Removing these variables and
the four free parameters gives \(E=k[a,b,c]/(a,b,c)^2\).
By [Avramov–Henriques–Şega, Theorem 6.1](https://arxiv.org/pdf/1010.2143v4#page=14),
the normalised residue-field series agrees along both cuts. At \(E\)
it is \((1-z)^3/(1-3z)\). Linear parts need no special treatment.

For the dual series use the Bass numbers. For \(S=A,E\), they
are the dimensions of \(\operatorname{Ext}^{i+\dim C}_C(k,C)\)
by Koszul adjunction. A cut by an exact zero-divisor has the same
adjunction with shift zero by its alternating resolution. The old
quadratic and the variable give the same shift of one. The dual
of \(E\) has minimal cover with kernel \(k^8\), giving the second
formula throughout. At the base the exact sequence of Theorem C
places cohomology modulo two between \(A\) and its dual. Its number
of generators lies between three and four and is even by the matrix
units. The map on tops from \(A\) is therefore injective. Positive
Betti numbers of cohomology equal those of the dual. Regular reduction
by two and Theorem I.2.2.2 give the integral statement.

The [Sage checker](hecke-slice-profiles/replay/check_hecke_betti.py)
takes the minors of the two rows \((a,x,b,c)\), \((c,a,y,b)\)
with \(x^i=y^j=0\) over the binary field. It computes a quotient
basis and iterates free covers, starting the dual calculation with
the transposed multiplication operators. The first five ranks are

| \((i,j)\) | Length | Residue field | Dual |
|---|---:|---|---|
| (1,1) | 4 | 1, 3, 9, 27, 81 | 3, 8, 24, 72, 216 |
| (2,1) | 8 | 1, 4, 13, 40, 121 | 3, 8, 24, 72, 216 |
| (2,2) | 16 | 1, 5, 18, 58, 179 | 3, 8, 24, 72, 216 |

These are local models. The [separate symbol tests](#residue-field-resolutions-at-212651)
check both series at 212651 and in the full and new rings at 5603.
The cohomology series follows by proof, without identifying a
cohomology resolution from the symbol tables.

### The scalar boundary at 41

Run [the symbol checker](hecke-slice-profiles/replay/check_squarefree_431.py)
with Python 3.12 and PARI/GP 2.15.4 from the replay directory.
The input cubic is \(y^3-y-8\). The symbol charts use each denominator
\(d\mid N\) and one numerator per residue modulo \(N/d\), coprime
to \(d\). This lists the product of local projective lines once by
the Chinese remainder theorem. The factor 431 excludes elliptic
stabilisers. The \(T_3+1,T_5+1\) primary dimensions are
\(8065,376,128\) at \(39221\) and \(3025,136,104\) at \(17671\).
The commuting shifts generate a local algebra of half the final
dimension in each case, saturating the cusp-rank bound of §4.2.

At \(431\cdot7\cdot13\) the full, separately new and simultaneously
new dimensions are \(64,32,32,16\), all of type three. At
\(431\cdot41\) the full algebra has dimension 52 and type three.
The new quotient has dimension 44 and type **nine**. The kernel
of \(\delta_{41}\) has dimension 44 and its product with the radical
has dimension 41. This requires three generators, against one for
7 and 13 in the joint block. At 39221 the checker chooses each
\(b_q\) by lifting a basis of the top of \((0:\delta_q)\). It tests
the nine combinations of the three rows in both orders by ranks and
compares the product ideal with the joint kernel. The two signs
specialise to the same equation modulo two. Identifying the computed
ideals with inertia uses Theorem C. These checks use the integral new
quotient result to identify the quotients. The type nine is not a
claim of higher multiplicity at the full ideal.

With the additional base comparison and parameter presentation of
P10, [the scalar raising theorem](HECKE_SCALAR_RAISES.md) removes
the one-scalar restriction, also with transvections present. The full
type stays three. Requiring newness at \(j\) scalar primes gives type
\(3^{1+j}\), in particular 27 at \(431\cdot41\cdot61\) for both
new conditions. The all-old injection detects the full socle
before imposing those conditions.

## Adding a prime with transvection Frobenius

**Theorem (Integral comparison at a transvection).**

For the odd squarefree, weight-two, trivial-character refined ordinary
problem of [Theorem I.2.2.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/old-and-new.tex)
with absolutely irreducible residual representation, suppose the full
integral comparison holds at the base. Add a good odd prime \(q\)
with nonidentity transvection Frobenius once, keeping the repeated
mark and the old and new forms. The comparison still holds, and
the step iterates. For \(\delta=U_q^2-1\) and a generator \(b\) of
the inertia ideal, \(\operatorname{Ann}(b)=(\delta)\) and
\(\operatorname{Ann}(\delta)=(b)\) integrally.

Use the [integral new quotient and simultaneous conditions](#simultaneous-level-raising-and-multiplicity).
The universal equation is \(b\delta=0\). The comparison kernel
\(I\) lies in \((b)\) by the old comparison, hence \(I=bI=0\).
Under Theorem C the converse also holds by killing \(b\) on both
sides and comparing free quadratic bases. A base comparison then
passes to every mixed transvection quotient.

**Theorem (Two nonscalar directions over the icosahedral system at 212651).**

Keep \(k=\mathbb F_4\), the same residual system, both unit marks
and the same finite flat problem at 2. At both raised levels the
full integral comparison follows from the preceding theorem and
Corollary I.2.5.2. The tangent calculation is in \(B=A_q/(U_p+1)\)
for \(p=212651\). Remove all scalar twists and pure marks to obtain
the nonscalar count.

| Added prime | Marked dimension | Nonscalar dimension | Full length over \(k\) |
|---:|---:|---:|---:|
| 107 | 4 | 1 | 32 |
| 631 | 5 | 2 | at least 48 |

At \(631\), \(b(T_5+T_5^4)\notin\mathfrak m_B^3+(b^2)\).
The proof in [Theorem I.2.5.3](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/icosahedral.tex)
uses the split exact sequence over the old sign to retain
\(\operatorname{Ann}_B(b)=((U_q+1)^2)\). A missing tangent would
give a representation whose first variation is in degree two
of the mark, with Frobenius trace derivative one after forgetting
the mark. All ramified candidates at 631 give zero. At 107 the
opposite reading excludes a ramified tangent. The test only uses
necessary character conditions. This is a squarefree raise. The
prime-level question of Theorem P1.1 remains distinct.

From the replay directory run
[the field checker](hecke-slice-profiles/replay/check_a5_transvection.py)
with `sage -python check_a5_transvection.py` (Sage 10.9, PARI 2.17.3).
It uses the certified unit index and regulator bound at 212651,
checks the six principal ideals directly and filters 7680 candidates
per prime to 12 with the ten split tests. The three fixed places
give terminal weights 2 and 0 respectively. The four old classes
give zero in both tests. The base symbol check is the one above.
No raised symbols enter. For review check the old lattice saturation
and the passage from a missing tangent to the quadratic mark quotient.
The remaining length at 631 is twice \(16+\dim_k B/(c)\) for
\((U_q+1)^2=bc\). Its quotient term has dimension at least eight.
If the linear part of \(c\) omits \(v=U_q+1\), the four products
of \(v\) with the other generators lose at most one class in degree
two. Otherwise \(\bar c\) replaces \(v\) in the old quotient.
Write \(c^2=ba\). The quotient by \(b^2,c\) has length eight
or seven according as \(\bar a\) vanishes or survives modulo
\(\bar c\). In the latter case \(b^2\) survives modulo \(c\).
See the [length proof](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/icosahedral.tex).
The exact length remains open.

## Unbounded cotangent dimension at fixed icosahedral image

**Theorem (Cotangent growth with multiplicity two).**

Fix either embedding of the \(A_5\) system at \(p=212651\) over
\(k=\mathbb F_4\). There is an infinite sequence of distinct
transvection primes starting with \(631,3319\). For any finite
subset \(Q\), write \(t=|Q|\), let \(A_Q\) be the full special
fibre at \(p\prod_{q\in Q}q\), and set \(B_Q=A_Q/(U_p-1)\).
The [proof of Theorem E in Volume I, paper 2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/icosahedral.tex)
gives
\[
 e(A_Q)=4+2t,\qquad e(B_Q)=3+2t,\qquad
 \dim_k V_{\rm pr}(Q)=1+t .
\]
Here \(e\) is the embedding dimension and \(V_{\rm pr}\) divides
the tangent space of \(B_Q\) by the scalar twists with all
admissible marks. The full refined integral comparison holds and
the full residual multiplicity remains two. Each step after the
initial pair admits a positive-density set of choices depending on
the prefix. There is no density claim for the infinite sequence.

The same three dimensions hold on the reduction of the integral
new image. By [Theorem C](#simultaneous-level-raising-and-multiplicity)
the new relations \(U_q^2-1\) are in the square of the radical
modulo two. Setting the added marks equal to one in this special
fibre then removes \(t\) pure directions. The good traces still
detect all \(1+t\) nonscalar directions by the inertia differences
and \(Y\) at the base. By [integral freeness](#integral-congruences-for-the-added-signs)
the sign quotients give the actual integral sign images. The levels are squarefree with
fixed prime residual conductor. This leaves prime level open.

**Lemma (Two prescribed inertia values).**

Write \(\Omega\) for any splitting field of a surjection to
\(\mathrm{SL}_2(k)\), and let \(E\) be fixed by its upper
unipotent subgroup. Fix a transvection prime \(l\) and a finite
set \(S\) away from \(l\) containing \(2,\infty\) and all residual
ramification. There is a positive-density set of new primes \(q\)
for which a trace-zero adjoint cocycle \(Z\) is locally a coboundary
on \(S\), unramified elsewhere outside \(l,q\), and has inertia
\(\bar F_v-I\) and trace derivative zero at both \(v=l,q\).
One can simultaneously match the trace derivatives at \(l\)
of any fixed finite list of such adjoint cocycles unramified
outside \(S\cup\{l\}\) with inertia proportional to \(\bar F_l-I\).

The [two-prime proof](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/icosahedral.tex)
uses a Frobenius lift at \(l\) in the compositum with a ray
field of \(E\). Omit one degree-one prime \(L\) over \(l\) from
the modulus. A matching degree-one prime \(P\) over \(q\)
makes \(P/L\) ray principal. Corestrict its generator's quadratic
character times the fixed nilpotent. This gives both inertia
columns and derivative zero at \(l\). Over \(E\), lift the upper
unipotent action to the central extension with factor
\(aa'+bc'\) on trace-zero matrices with entries \(a,b,c\).
At each fixed place the tame defect is \(1+d_v\), where \(d_v\)
is the trace derivative. The moving places contribute zero.
The three fixed places over each prime and global Brauer
reciprocity give \(d_q=d_l\). The field inputs are
[Milne, V.3.5–3.6 and VIII.4.2](sources/milne-cft403.pdf).
Compare [Le Hung–Li, Lemmas 8.5–8.7 and Proposition 8.8](https://arxiv.org/abs/1501.01344)
for their different Selmer conditions.

At \(l=631\), adding the original normalised tangent cancels
the inertia there. The result ramifies only at the new prime
among the added primes. The earlier cocycles still obey the
trace equations at \(q\). Thus every subset retains one inertia
coordinate per prime. The kernel consists of the three base
tangents with \(U_p=1\) and the pure added marks. Releasing
\(U_p\) adds the scalar twist of \(-p\).

### Initial pair and controls

Run [the field checker](hecke-slice-profiles/replay/check_a5_transvection.py)
as above. The additional counts at \(3319\) are
\(1860,669,264,120,69,27,15,15,12,12\). All twelve candidates
have zero fixed-place readings there. The twelve candidates for
each of \(631,3319\) have zero readings at the other prime as well.
These are necessary tests. Existence uses the missing-tangent
argument at [one transvection](#adding-a-prime-with-transvection-frobenius).
No upper modular symbols are used. At \(3853\) the degree-fifteen
field has five residue degrees three, so this prime is excluded.
The base replay uses the [integral checker](hecke-slice-profiles/replay/check_a5_integral.py)
with Volume I, paper 2, §5.1's field and symbol inputs.

### Residue-field resolutions at 212651

**Corollary (The minimal resolutions at 212651).**

For any subset of \(t\) primes in Theorem E, impose oldness at
\(o\) of them and newness at a disjoint set. Fix \(s\) signs from
the original sign and those required to be new. For the special
fibre \(R\) of this image over \(k=\mathbb F_4\),
\[
 e=4+2t-o-s,\qquad P_k^R(z)=\frac{1}{(1-3z)(1-z)^{e-3}}.
\]
There are \(e+3\) minimal relations over a power series ring in
\(e\) variables. Both the full and simultaneous new fibres have
\(\beta_i=\sum_{h=0}^i3^{i-h}\binom{2t+h}{h}\).

The [calculation](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/icosahedral.tex)
starts with the square-zero radical of dimension three after
fixing the original sign at the base. This gives \(1/(1-3z)\).
Apply the preceding normalisation, using the original sign as
well. Independent inertia readings account for \(o\) linear
terms, the pure added marks and the original scalar twist for
\(s\) more. The new equations are quadratic. Minimal defining
relations number \(\beta_2-\binom e2\) by removing the independent
linear Koszul syzygies. The \(\beta_i\) resolve \(k\) over \(R\).

[The Sage checker](hecke-slice-profiles/replay/check_hecke_betti.py)
builds the Hecke multiplication from relative symbols, using the
integral new quotient lemma for the new fibre at 5603. At each
step lift a basis of the kernel modulo its radical multiple,
form the free cover and compute its kernel in binary coordinates.
The dual ranks through degree four are 3, 8, 24, 72, 216 on all three
tables. For the residue field the internal Sage 10.9 run gave \((1,4,13,40,121)\) at 212651
and on the full and new rings at 5603, of respective lengths
8, 16 and 8. This tests the first four steps. The raised icosahedral
assertions use the proof, with no raised symbol computation.

## Towers of marked Hecke products

A fixed formula can take a growing amount of input. Here even the
zero test for a product needs one more bit per prime added to the
level. A second construction holds the names of the operators fixed
and varies the level. It encodes an arbitrary triangular array in
linear relations between products of degree two.

Take either level-67 system above over \(k=\mathbb F_4\). Write
\(\Omega\) for the splitting field of \(X^5+2X^3-4X^2+6X-4\), with
group \(A_5\). Start at \(q_0=67,\ q_1=7\). Append distinct primes
\(q_i\equiv7\bmod8\) in the Frobenius conjugacy class of 7 in
\(\Omega\) (order five). At height \(r\ge0\) put \(d=r+2\) and
\[
 N_r=67(7q_2\cdots q_{r+1})^2,\qquad
 K_d=\mathbb Q(\sqrt{-q_0},\ldots,\sqrt{-q_{d-1}}).
\]
Let \(A_r\) be the reduction modulo two of the full weight-two block at
\(N_r\) of Theorem I.2.3.2, with residual \(U_q=0\) at each added prime.
Write \(\mathfrak m\) for its radical. Use as probes all odd primes
\(\ell\ne67\) of Frobenius order three in \(\Omega\). They stay good
at every height. Put
\[
 D_\ell=T_\ell-1,\qquad P_{st}=D_sD_t,\qquad
 [P_{st}]=P_{st}\bmod\mathfrak m^3.
\]

**Theorem (Marked products in a twist tower).**

1. At every height, the \(P_{st}\) span \(\mathfrak m^2\) of dimension
   \(2^d-1-d\). Their quadratic classes span a space of dimension
   \(\binom d2\). Whether two products agree, or one vanishes, can
   already be decided in this quadratic space.
2. Suppose a decoder, allowed to depend on the level, receives only
   one label per probe and must decide \(P_{st}=0\) from the two
   labels. The minimum alphabet has \(2^d\) elements. Among finite
   Galois extensions of \(\mathbb Q\) whose Frobenius classes suffice as
   labels, \(K_d\) is the least by inclusion. These bounds persist
   after discarding finitely many probes. In a separate model,
   the sharp worst-case numbers of deterministic queries for this
   same decision are \(2d\) individual symbol bits or \(2d-1\)
   arbitrary binary linear queries.
3. There is a single sequence of distinct probes
   \(a,b,h_1,\ell_1,h_2,\ell_2,\ldots\) such that **every** infinite
   binary array \((b_{ji})_{1\le i\le j}\) occurs on a nested tower.
   At every height \(r\), the \(r+1\) products
   \([P_{ab}],[P_{a h_1}],\ldots,[P_{a h_r}]\) are independent and
   \[
     [P_{a\ell_i}]=[P_{ab}]+\sum_{j=i}^r b_{ji}[P_{a h_j}]
                      \qquad(1\le i\le r).
   \]
   The block up to unmarked isomorphism and all pairwise Legendre
   symbols among the level primes are fixed at each height. All the
   displayed products are nonzero.

### Why the good operators are group elements

By Corollaries I.2.3.1 and I.2.5.2 the old reduction is \(k[u]/u^2\),
\(u=U_{67}-1\). The tangent calculation at the end of the proof of
Corollary I.2.5.2 says that after strict conjugation the only possible
variation of the representation is a scalar twist by
\(1+c u\,\epsilon_{67}\), where
\((-1)^{\epsilon_q(\ell)}=(\ell/q)\). Here \(c\in k\) is nonzero.
Indeed the two \(T_7\) roots differ by twice a unit and generate the
order of congruent pairs (the proof of the level-67 point comparison).
In particular \(T_7\) generates the old reduction over \(k\), which
would be impossible for the constant representation. Set \(x_0=cu\).
This choice avoids having to identify the tangent coordinate with
the tame sign itself. An element of order three in
\(\mathrm{SL}_2(k)\) has trace 1. Thus \(T_\ell^0=1+x_0\epsilon_{67}(\ell)\)
at every probe.

Theorem I.2.3.2 now gives, with \(x_i=v_{q_i}\) for \(i>0\),
\[
 A_r=k[x_0,\ldots,x_{d-1}]/(x_0^2,\ldots,x_{d-1}^2),\qquad
 T_\ell=g_{v(\ell)},\quad g_v=\prod_i(1+x_i)^{v_i},\quad
 v_i(\ell)=\epsilon_{q_i}(\ell).
\]
Forgetting the last prime sets the last variable to zero. The \(g_v\)
are the group basis of \(k[\mathbb F_2^d]\), by expansion in squarefree
monomials. Each new generator costs one square-zero relation.
The prime valuations give \([K_d:\mathbb Q]=2^d\). Since \(A_5\)
is perfect, \(\Omega\) is disjoint from every abelian extension of
\(\mathbb Q\). Chebotarev gives every vector \(v\) with relative
density \(2^{-d}\) among probes.

### What the products determine

Writing \(v=v(s)\), \(w=v(t)\), one has
\[
 P_{st}=1+g_v+g_w+g_{v+w},\qquad [P_{st}]=v\wedge w
\]
where \(e_i\wedge e_j\) denotes \(x_ix_j\) for \(i<j\) in the quadratic
space over \(k\). The shifts \(g_v-1\) span the augmentation ideal
\(\mathfrak m\), giving the two span assertions by counting monomials.
For dependent vectors the product vanishes. Otherwise the full
product is the sum over their binary plane. The wedge determines
that plane, since its exterior annihilator in degree one intersected
with \(\mathbb F_2^d\) is precisely the plane. Conversely all binary
bases of the plane have determinant one. Thus there are
\((2^d-1)(2^d-2)/6\) distinct nonzero products even after truncation.

The zero vector has an all-zero row of products. For \(v\ne0\)
the zeros occur exactly at \(0,v\). As \(d\ge2\) all \(2^d\) rows
are different. This proves the alphabet bound, attained by \(v\).
In fact zero and equality together recover addition without any
coordinates. For distinct nonzero \(v,w\), the only third nonzero
label \(z\ne v,w\) giving the same product with \(v\) as \(w\)
does is \(v+w\). Even the binary nonvanishing matrix on one probe
per label has rank \(2^d-2\). Deleting the zero row and column leaves
the identity plus the all-ones matrix of odd size, with kernel the
constant vectors. This also excludes a uniformly bounded sum of
separated binary functions of the two probes.

If instead the decoder may adaptively ask for one symbol bit of
either probe at a time, the sharp worst case is \(2d\) bits. At
\(v=w=(1,\ldots,1)\), changing any single bit reverses the answer.
All these inputs are realised, even with distinct primes. Reading
all coordinates suffices.

Even allowing any binary linear form on the two vectors as a
single yes/no query, the sharp deterministic cost is \(2d-1\).
Indeed the \((2^d-1)(2^d-2)\) ordered independent pairs have
cardinality \(2\bmod 4\). A consistent leaf reached in at most
\(2d-2\) queries is an affine space of size divisible by four,
even if the forms are chosen adaptively. Such leaves cannot
partition the independent pairs. Conversely read both vectors
through coordinate \(d-2\), omitting only the last coordinate.
If these prefixes have rank two or zero the answer is settled.
At rank one, ask whether the unique nonzero binary dependence
of the prefixes also kills the two last bits. This model permits,
for example, combining residue symbols by multiplication before
returning a bit. The only input about the two primes is through
the allowed queries.

Suppose a finite Galois field \(E\) suffices. If \(K_d\) were not
contained in \(\Omega E\), choose an automorphism \(\sigma\) of
\(\Omega E K_d\) fixing \(\Omega E\) and moving \(K_d\). For any
\(g\) above a three-cycle, \(g\) and \(g\sigma\) give the same
class in \(E\) and different vectors in \(K_d\). Chebotarev
realises both by probes, contradicting the different rows.
Finally \(\operatorname{Gal}(\Omega E/E)\) is trivial or \(A_5\)
by simplicity and normality. Its restriction to the abelian \(K_d\)
is trivial. Thus \(K_d\subseteq E\), and the reverse sufficiency is
the formula for \(v\).

### Prescribing bits while keeping the probes fixed

Construct the whole finitely branching tree of levels at once.
At the root choose \(a,b\) with vectors \(e_0,e_1\).
Inductively, there are only finitely many level primes anywhere
through height \(j-1\). Choose fresh probes \(h_j,\ell_j\) with
vectors \(0,e_1\), respectively, at **every** one of those nodes.
The signs prescribed at a shared prime agree. The same disjointness
and Chebotarev argument works for the union of the finite lists.

For each node and each possible next row, choose a fresh
\(q_{j+1}\) as above. Make the new coordinate zero on \(a,b\)
and all previous \(h_i\), one on \(h_j\), and \(b_{ji}\) on
\(\ell_i\) for \(1\le i\le j\). Also require
\((q_t/q_{j+1})=1\) for every \(0\le t\le j\) on this path.
These prescriptions use distinct odd primes. With \(q_{j+1}\)
fixed modulo 8, quadratic reciprocity turns each into a choice
of square or nonsquare modulo that odd prime. The Chinese remainder
theorem and disjointness of \(\Omega\) from the resulting cyclotomic
field allow all choices together with the specified Frobenius
class. There are infinitely many candidates by Chebotarev.

At height \(r\) the resulting vectors are
\[
 e_0,\quad e_1,\quad v(h_i)=e_{i+1},\quad
 v(\ell_i)=e_1+\sum_{j=i}^r b_{ji}e_{j+1}.
\]
Taking the wedge with \(e_0\) proves the asserted equations.
No identification between the algebras at different nodes is
needed to read the coefficients. In particular there are at least
\(2^{r(r+1)/2}\) pairwise nonisomorphic blocks **with the same
\(2r+2\) operator names marked** at height \(r\). An isomorphism
preserving those names would preserve the displayed relations in
the intrinsic radical filtration. A summary supplying all the
level-dependent information to a fixed decoder for these probes
therefore needs at least \(r(r+1)/2\) bits at fixed width.

At the first fork take \(a=53,\ b=89,\ h_1=29,\ \ell_1=257\).
At level \(67(7q_2)^2\) the difference
\([P_{53,257}]-[P_{53,89}]\) is zero for \(q_2=3391\) and equals
the nonzero \([P_{53,29}]\) for \(q_2=6359\). The two rings both
have dimension eight. Every individual product displayed in the
theorem lies in the same automorphism orbit at a given height. A change
of binary basis takes any ordered independent pair to any other.
It is the relations among the named products that vary.

### What a uniform rule can do

The growing input is elementary abelian. No higher nonabelian
extension is needed. The products are determined by the marked
linear terms and the square-zero presentation. Allowing the decoder
to read the level primes and evaluate Legendre symbols on demand
gives one uniform rule, with at most four group basis terms per
product. The lower bounds concern the information supplied to the
rule. They say nothing about the length of its program.

### Raw products at a system scalar at 2

At 212651 take the quintic of Corollary I.2.5.2 and \(d\ge2\) added
primes congruent to 7 modulo 8, all in a single order-five class
of its \(A_5\) field. Here \(K_d\) uses the **added primes only**.
For probes of residual order three the relative shifts
\(T_\ell(T_\ell^0)^{-1}-1\), using the diagonal section of the old
block, are exactly \(g_{v(\ell)}-1\) by Theorem I.2.3.2. The old
operator is a unit. The twist algebra is a tensor factor whose
inclusion still injects modulo radical cubes, by the retraction
reducing the old factor to its residue field. Thus the same proof
applies to relative products, including leastness of \(K_d\).

One can also keep the raw \(T_\ell-1\) on a smaller, fixed set of
probes. Let \(F\) be the field cut out by the representation over
the **entire old block modulo two** of Corollary I.2.5.2. It is finite
and unramified outside \(2,212651\). Select probes of order three
in \(\operatorname{Gal}(F/\mathbb Q)\). They exist because the
kernel of reduction to \(A_5\) is a 2-group by the radical
filtration. Raising a lift of a three-cycle to a suitable power
of two gives order three. For such a Frobenius matrix \(G\),
\(G-I\) is invertible by residual order three, so
\(G^2+G+I=0\). Cayley–Hamilton with determinant one gives
\(T_\ell^0=\operatorname{tr}G=1\). The raw and relative shifts
now coincide.

Every nontrivial quadratic subfield of \(K_d\) is ramified at an
added prime. Hence \(F\cap K_d=\mathbb Q\), also for any finite
union of lists of added primes. Chebotarev still supplies every
vector, including the common probes in the tree construction.
Start the tree with two fixed added primes, using their two
coordinates for \(a,b\), and fix the symbols against 212651 as
well by the same congruence choice. The span dimensions refer to
the twist factor. The alphabet and query bounds are unchanged.
If a Galois field \(E\) suffices for the restricted probes, the
two-lifts argument now gives \(K_d\subseteq FE\), whence
\([E:\mathbb Q]\ge[FE:F]\ge2^d\), attained by \(K_d\).
This gives minimum degree. We do not assert leastness by inclusion
on this restricted set, or a formula for all raw shifts at 212651.

### Comparison and finite checks

For context, [Dummit, Dummit and Kisilevsky, Theorem 1](https://arxiv.org/abs/1512.06480)
characterise finite quadratic residue matrices. The induction above
keeps one list of probes common to all branches and imposes an
additional \(A_5\) class. [Nicolas and Serre, p. 5, remark 1](https://arxiv.org/abs/1204.1039)
describe the Frobenian dependence of fixed Hecke coefficients
at level one. Here the least field is determined for a specific
two-prime question as the level grows.

From this directory run

```sh
python3 hecke-slice-profiles/replay/check_marked_tower.py
```

The [checker](hecke-slice-profiles/replay/check_marked_tower.py)
uses only the Python standard library (tested with 3.12.3).
It tests Frobenius in the quintic by iterating the \(p\)-power
map, distinguishing the two five-cycle classes by the sign of the
Vandermonde in orbit order. The discriminant is \((16\cdot67)^2\).
A cyclic rotation is even and the centraliser of a five-cycle
contains only even permutations, so this sign distinguishes the
classes. The checker recovers all 2, 8 and 64 arrays through heights
1, 2 and 3, finds all 32 labels at one height-three node through
prime 2657, and checks the product counts, parity test and binary ranks for
\(2\le d\le6\). These are field and algebra checks using transport.
They do not compute the upper-level Hecke action independently.

## The first difference with the tangent data fixed

In the twist tower, multiplication identifies
\(\bigwedge^2(\mathfrak m/\mathfrak m^2)\) with
\(\mathfrak m^2/\mathfrak m^3\). The named linear terms therefore
fix all quadratic products in that quotient. In the fixed twist
coordinates they even recover the full group elements. To see new
information we change the arithmetic setting and look one degree
deeper. All the marks below are **good-prime** operators
\(D_\ell=T_\ell-1\) at primes with residual trace one.

Here is the same test at two prime levels. Write
\(X=D_{79}\) and \(Y=D_{163}\) in each block. Then
\[
\begin{array}{c|c|c|c}
 N & \dim A & Y\bmod\mathfrak m^2 & XY\\ \hline
 5791  &8& X & X^2+X^3\\
 59471 &8& X & X^2
\end{array}
\qquad X^3\ne0,\quad\mathfrak m^4=0 .
\]
In both rings \(X\) can be used as the parameter in Theorem B.1.
Thus the unmarked isomorphism can match \(X\) and the Fricke
shift exactly. It can match \(Y\) to first order. No isomorphism
can match both marks exactly. The distinction comes from a
commutator over the residual splitting field. We first give a
smaller calculation where a square actually vanishes.

### A zero square and a surviving cubic at 7223

**Proposition (A class-group test for cubic products at 7223).**

Use the [block at 7223](#integral-comparison-at-7223), writing
\(u=U_{31}+1,\ v=U_{233}+1,\ Z=T_3+1,\ q=Z^2\).
Use primes \(\ell\nmid 2N\) inert in the cubic,
\(\ell\equiv3\bmod4\), with \((233/\ell)=1\).
In the cyclic 2-class group of \(\mathbb Q(\sqrt{-7223})\)
write the class of either prime above \(\ell\) as the
\(2b_\ell\)-th power of a generator, \(b_\ell\in\mathbb F_2\).
Then
\[
 D_\ell\equiv u\bmod\mathfrak m^2,\qquad
 D_sD_t\equiv (b_s+b_t)uZ^2\bmod\mathfrak m^4,\qquad
 uZ^2\notin\mathfrak m^4 .
\]
In particular \(D_{19}^2=0\) but \(D_{19}D_7\) has order three.

**Proof.** An inert cubic prime has residual three-cycle, so
splits in the quadratic field. Its class is even by the genus
character of 233. In the row coordinates \((-1,\eta,233)\) of
Theorem I.3.4.3 its row is \((1,1,0)\), that of \(u\). Indeed the
unit has norm \(-1\), and taking the residue norm computes its
square bit. The symbol calculation also gives the exact identity
\[
 D_{19}=u+(1+u)Z^4+(1+Z)vZ^4 .
\]
This rules out placing **both** \(u,v\) in genus degree zero.
Indeed \(D_{19}\) has degree zero and \(1+Z\) has degree one,
so the last summand would be a nonzero component of degree one.

Instead take the difference \(D_\ell-D_{19}\) in the square
of the trace radical \(\mathfrak n\). It is a combination of
\(q,uv,Zu,Zv\) modulo \(\mathfrak n^3\). The genus derivation
of §3.2 kills the difference, sends \(Z\) to \(1+Z\) and has
zero residue on \(u,v\) by their class images. Applying it
modulo \(\mathfrak n^2\) eliminates \(Zu,Zv\), since \(u,v\)
are independent to first order. The identity above now gives
\[
 D_\ell\equiv u+a_\ell q+c_\ell uv\bmod\mathfrak m^3.
\]
In the dihedral class quotient \(u,v\) both map to \(q\).
The trace of a split prime in the quadratic field is the sum
of the two inverse character values with their class factors.
For these probes the odd character values add to one and the
two class factors coincide. The class of 3 generates the cyclic
group of order four, and squaring its trace gives the involution
\(1+q\). Thus \(D_\ell\) maps to \(b_\ell q\), forcing
\(a_\ell=1+b_\ell\) since \(q\) survives modulo the cube there.
Multiplying proves the formula using \(u^2=0\).

For clarity, the degree-three monomials are spanned by
\(Z^3,uZ^2,vZ^2,uvZ,(T_2+1)Z^2\) by the displayed relations
at 7223. All five are independent by the radical dimensions
14 and 9 there. The class exponents at \(7,19,107\) are
\(0,2,0\bmod4\). The exact identity for \(D_{19}\) gives square zero
since \(u^2=v^2=0\) and \(Z^6=0\). The separate symbol check
gives \(D_{19}D_7=u(Z^2+Z^4)\).

### A nonabelian test at prime level

**Theorem (Cubic products from an unramified cyclic extension of an octic field).**

Take the hypotheses of [Volume I, paper 1, Theorem B.1](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex)
with unit pattern \(117\). Thus \(K\) has negative prime
discriminant \(-N\), odd class number and complete splitting at 2.
Let \(\Omega\) be its normal closure, \(k_0=\mathbb Q(\sqrt{-N})\),
and \(\eta_i\) the conjugates of the fundamental unit of norm
\(-1\). Take as probes the good odd primes inert in \(K\)
and congruent to 3 modulo 4. Set
\[
 A_1=\sum_i(-\eta_i),\quad A_2=\sum_i(-\eta_i)^{-1},\qquad
 f(z)=z^4-2A_1z^2-8z+A_1^2-4A_2,\qquad M=k_0[z]/(f).
\]
There is a largest finite Galois field \(F/\mathbb Q\) containing
\(\Omega(i)\), unramified over \(\Omega(i)\), for which
\(P=\operatorname{Gal}(F/\Omega)\) is a 2-group and
\([P,P]\) is central in \(\operatorname{Gal}(F/\mathbb Q)\).
It has degree 96 over \(\mathbb Q\), with
\[
 \operatorname{Gal}(F/\Omega(i))\simeq Q_8,\qquad
 \operatorname{Gal}(F/M)\simeq C_{12}.
\]
The latter extension is unramified as well.

For a probe \(\ell\) take the Artin class in \(F/M\) of
either degree-one prime of \(M\) above it, up to inversion.
There are two possibilities, denoted by \(c_\ell\) without
choosing an order. For probes \(s,t\),
\[
 D_s\equiv D_t\not\equiv0\bmod\mathfrak m^2,\qquad
 D_sD_t\equiv D_s^2+[c_s\ne c_t]\,D_s^3\bmod\mathfrak m^4,
 \qquad D_s^3\notin\mathfrak m^4 .
\]
Each possibility occurs with relative density one half.
In the model where a finite Galois field over \(\mathbb Q\)
supplies a Frobenius conjugacy class for each probe, \(F\) is
the least such field deciding equality of the two readings.
Even adjoining arbitrary finite abelian data over \(\Omega\)
to the first-order representation cannot decide this equality.

### Proof of the prime-level test

**The coefficient that matters.** We specify the inputs from
the proof of Theorem B.1. In its notation \(r\ge4\), and
\[
 C=\mathbb F_2[u,x]/(u^2,ux^{r-1},x^r),\qquad
 A=C\oplus\mathbb F_2 z_0,\qquad z_0\mathfrak m=0,
 \qquad u=1+U_N .
\]
Write \(\xi\) for the additive character of \(\mathbb Q(i)\).
The proof under “Removing the level sign” gives a trace subring
\(C'\) of embedding dimension one for
\(R(g)=(1+u\xi(g))\rho(g)\), mapping onto \(C/uC\).
Its tangent is the class of \(\eta\). At each probe the moving
orbit has length three, and the residue norm \(-1\) is a nonsquare.
Consequently \(y=\operatorname{tr}R(\operatorname{Frob}_s)-1\)
generates the radical of \(C'\) for any fixed probe \(s\).
Write the analogous shift at \(t\) as \(y+\beta_t y^2\bmod y^3\).
For \(X=D_s\) one has \(X=u+(1+u)y\), \(X^2=y^2\), and
\[
 D_t-X\equiv\beta_t X^2\bmod\mathfrak m^3 .
\]
Here \(X\) complements \(u\), so \(X^3\) survives in degree
three by the normal form. It remains to identify \(\beta_t\).
The computation can now be made modulo \(u,y^3\). Removing the
sign first is what controls a possible \(uy\) term upstairs.

**The three involutions.** Initially define \(F\) by the image
of \(R\) modulo \((u,y^3)\), and let \(G=\operatorname{Gal}(F/\mathbb Q)\).
We will characterise this field without using Hecke operators.
The proof of Theorem B.1 under “Three inertia involutions”
shows that \(\Omega\) has odd class number and that the image
of \(G_\Omega\) modulo \(u\) is generated by three conjugate
dyadic inertia involutions. In the present quotient these have the form
\[
 S_j=I+y n_j+O(y^2),\qquad
 n_1=e_{12},\quad n_2=e_{21},\quad
 n_3=\begin{pmatrix}1&1\\1&1\end{pmatrix}.
\]
Indeed the dyadic inertia term for pattern 117 is a single
nonzero nilpotent. Conjugation by a lift of order three cycles
the three such matrices. Their linear independence gives all
three unit characters of the totally imaginary sextic, the
maximum by odd class number and the unit theorem. The local
unit restriction on binary characters is proved in the same
argument in §5.2.

For distinct indices direct multiplication gives
\[
 [S_j,S_k]=I+y^2(n_jn_k+n_kn_j)=I+y^2I=:z .
\]
This is central in \(G\). Collection of words gives at most
16 elements of \(P\), and the eight linear coefficients together
with \(z\ne1\) give exactly 16. Thus \(|G|=96\).
An element commutes with every \(S_j\) precisely when its three
linear coordinates agree. Hence \(Z=Z(P)\) is cyclic of order
four, generated by \(S_1S_2S_3\) whose square is \(z\).
The three linear coordinates on \(G_\Omega\) are the Kummer
characters of the \(\eta_i\) by the row construction of §3.1.
Their sum is \(\xi\), so \(F\) contains \(\Omega(i)\).
The even words form the quaternion group, since the two products
\(S_1S_2,S_2S_3\) both square to \(z\) and have commutator \(z\).

**Ramification and maximality.** Over \(\Omega\) inertia at \(N\)
is trivial because the lift and the residual transvection both
have order two. Away from \(2N\) the representation is unramified.
At 2 the image of inertia meets \(Z\) trivially. Indeed an
intersection would contain \(z\). Lift a putative inertia element
mapping to \(z\) back to \(C/uC\). Its difference from the identity
times that of \(S_j\) at the same place would have leading term
\(y^3 n_j\ne0\), contradicting the ordered identity for two inertia
elements. We may choose a conjugate of the original inertia
generator at any dyadic place. The first coefficient on inertia
at that place is a single \(n_j\) times \(\xi\), since the units
have residues \(1,1,7\) and 2 splits completely. The kernel of
the first coefficient on \(P\) is \(\langle z\rangle\).
Thus inertia has order two and \(F/\Omega(i)\) is unramified.

To see maximality take the compositum with any field in the
asserted class. It still has central commutator over \(\Omega\)
and is unramified over \(\Omega(i)\). Every quadratic subfield
over \(\Omega\) is a unit class. Away from two this follows from
unramifiedness. At two the inertia character is zero or that of
\(-1\), so the local valuation is even. Now use odd class number
of \(\Omega\). There are at most three independent characters.
Lifts of the three conjugate inertia elements therefore generate
the relative 2-group, since they are independent on the known
quotient and any proper subgroup lies in an index-two subgroup.
They remain involutions, cycled by a lift of order three obtained
by powering a lift of a three-cycle. Their three commutators agree
by centrality in the full group and have order at most two.
The same bound of 16 leaves no enlargement.

**Passing to degree eight.** Set \(L=F^Z\). In the three Kummer
coordinates the preimage of \(Z\) is the common kernel of the
pairwise sums. Since \(\prod\eta_i=-1\), this means
\[
 L=\Omega(\sqrt{-\eta_1},\sqrt{-\eta_2},\sqrt{-\eta_3}).
\]
Choose the square roots with product one. The four signed sums
with an even number of minus signs have polynomial \(f\) by
expansion. The three nontrivial sign changes act freely on these
sums, since the conjugates of the nonrational unit are distinct.
The sums recover the roots by pairwise addition and division by
two. Squaring the recovered roots gives the negatives of the
conjugates of the unit.
Thus \(L\) is the splitting field and its group of order 24 acts
as \(S_4\). The quadratic field \(k_0\) cuts out \(A_4\).
The stabiliser of a root inside \(A_4\) has order three, so \(M\)
is a field of degree eight. Its subgroup \(H\) in \(G\) is the
preimage of this order-three subgroup. It is the product of \(Z\)
with a group of order three, since an order-three element acts
trivially on \(C_4\). Hence \(H\simeq C_{12}\). At two inertia
meets \(H\) trivially by \(H\cap P=Z\). At \(N\) it already
maps faithfully to the quadratic field. This proves that \(F/M\)
is unramified, including at infinity.

**Reading the product.** A probe projects to a three-cycle in
\(S_4\), fixing one quartic root, and splits in \(k_0\).
It has two degree-one primes in \(M\). Choosing one amounts to
conjugating its Frobenius into \(H\). There the order-three
component is nonidentity and the \(Z\)-component is an odd power
of a generator since \(\xi=1\). These are the four generators of
\(H\). Inversion preserves trace by determinant one. Multiplying
by \(z=I+y^2 I\) exchanges the two inverse pairs and adds \(y^2\)
to the trace because the residual trace is one. Thus the two
pairs give different traces, which also proves independence of
the choice of degree-one prime. Equality of inverse pairs is
exactly equality of the coefficient of \(y^2\). This proves the
formula. Multiplication by \(z\) exchanges the two sets of
conjugacy classes, giving equal relative density by Chebotarev.

The same calculation proves the information bound. Lift \(z\)
to an actual commutator of two elements of \(G_\Omega\).
Multiplying a probe Frobenius by this commutator preserves any
finite abelian readings over \(\Omega\) (take the compositum
of their conjugates) and the full representation modulo
\(\mathfrak m^2\), yet switches the answer against a fixed probe.
Chebotarev realises both choices. For leastness let \(E/\mathbb Q\)
be finite Galois and suppose its conjugacy classes suffice.
If \(F\not\subseteq E\), the nontrivial normal subgroup
\(\operatorname{Gal}(F/(F\cap E))\) contains \(z\). Indeed, if
its intersection with \(P\) is nontrivial, that intersection
meets the cyclic centre of the 2-group \(P\) nontrivially by
the class equation. Otherwise it centralises \(P\), impossible
since \(S_3\) acts faithfully on the three linear coordinates.
We can therefore lift \(z\) fixing \(E\) and repeat the same
contradiction. Conversely the trace calculation uses only \(F\).

### Computing the reading and checking the predictions

By [Artin reciprocity](sources/milne-cft403.pdf) (Milne,
Theorems 0.4 and 0.8), the reading factors through
\(\mathrm{Cl}(M)/12\mathrm{Cl}(M)\). In particular a twelfth-power
relation between two prime classes, up to inversion, suffices to
prove equality. Its failure alone need not prove inequality.
When the quotient has order twelve it gives the exact test.

At 5791 use \(y^3-y^2-6y+32\) and \(\eta=3y^2-y-39\).
The quartic is \(z^4-158z^2-8z-2651\). The certified octic
class group is cyclic of order 132. With one choice of generator
the two classes modulo 12 are as follows. Changing the generator
can interchange the rows.

| Class up to inversion | Probes |
| --- | --- |
| \(\{1,11\}\) | 43, 163, 307 |
| \(\{5,7\}\) | 19, 79, 179 |

At 59471 use \(y^3-y^2+26y-88\) and the unit of
[the field certificate](hecke-slice-profiles/replay/check_59471_field.py).
A reduced quartic is \(z^4-19z^2-32z+4\). For suitable primes
\(P_{79},P_{163}\) of degree one the checker constructs a
fractional ideal \(J\) and a principal generator \(a\) and checks
\(P_{79}/P_{163}=(a)J^{12}\) by exact ideal arithmetic.
The tentative class group only guides this search. No assertion
about its full order is needed. This proves equality here and,
with the other row calculation, proves the opening table.

The roles of the two computations are distinct. The known
normal forms supply the algebra, the fields predict the products,
and separate modular symbols check the actions. At 5791, after
the controls 19 and 43, the prediction for 179 and 307 was
fixed in Git revision `96daf38ff265a09f3866f231c9c6e908a95d27b4`
before their symbol test. With \(x=T_3\), the row basis
\((-1,\eta)\) gives \(u=(1,0)\), \(x=(0,1)\) and
\(D_{43}\equiv u+x\bmod\mathfrak m^2\), using the unit
checks of §5.2. Hence \(D_{43}^2=x^2\) and
\(D_{43}^3=x^3+ux^2\), giving
\[
 D_{43}D_{179}=x^2+x^3+ux^2,\qquad D_{43}D_{307}=x^2 .
\]
The 5791 products at 79 and 163 were already known when
`10d79d8e64e6b1cc6d878a67b979f6027ed67ca1` fixed the
prediction at 59471. These were fresh operator tests in known
blocks. The 7223 example was found retrospectively.

From this directory run the two modes of the
[checker](hecke-slice-profiles/replay/check_cubic_marks.py)
with Python 3.12 and PARI/GP 2.15.4.

```sh
python3 hecke-slice-profiles/replay/check_cubic_marks.py
python3 hecke-slice-profiles/replay/check_cubic_marks.py --symbols
```

The second mode uses the integral plus-symbol cuts of Volume I, paper 1, Appendix B
at 5791, checking the path lattice, dimensions \(17,9,8\) and
eight independent operators. It uses the relative Manin symbols
of Volume I, paper 1, Appendix B at 59471 and Theorem I.3.4.3 at 7223, with the same
faithfulness arguments. At 59471 both shifts equal \(D_3\) and
its cube has binary rank four. At 7223 it computes radical powers
as spans of operators. The computations are internal checks.

For comparison, [Nicolas and Serre, p. 5, remark 1](https://arxiv.org/abs/1204.1039)
give Frobenian formulas for fixed coefficients of level-one
Hecke operators, including dihedral fields for two quadratic
coefficients. The calculation here concerns a cubic difference
in a pair of marked operators and identifies the least field for
the specified test. [Lemmermeyer, Theorem 1](https://arxiv.org/abs/1310.6606)
treats normal unramified quaternion extensions of quadratic fields.
Here the base of the unramified quaternion extension is
\(\Omega(i)\), of degree twelve.

## Independent commutators with the abelian readings fixed

Consider one variable good prime. Fix its residual representation,
linear traces and any prescribed finite set of abelian readings over
the residual field. In the scalar-twist tower these data determine
all displayed quadratic products. Here a product still varies in
degree three.

**Theorem (Independent cubic readings).**

In a binary local block with
a determinant-one representation of full residual image \(S_3\), let
\(F\) be the field of the representation modulo the radical cube,
\(\Omega\) the residual field and \(B\) the maximal subfield of \(F\)
abelian over \(\Omega\). Let \(W\) be the span of tangent classes of
transposition traces and \(W^2\) the span of their pairwise products
in degree two. Then
\[
  [\mathrm{Gal}(F/\Omega),\mathrm{Gal}(F/\Omega)]=(1+W^2)I.
\]
At residual order three the trace differences with fixed Frobenius
class in \(B\) run over exactly \(W^2\) modulo the radical cube. For
linear readings of products of this difference with fixed radical
elements, the rank of the induced map on \(W^2\) gives the base-two
logarithm of the least relative governing degree. Every output occurs
equally often in relative natural density. The formula persists on
fixing a class in any finite Galois enlargement of \(B\) abelian over
\(\Omega\).

[Theorem I.3.4.2](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/higher-products.tex) uses squares of
transposition lifts. Recognising a common class requires conjugation
inside the finite image. At \(3431\), put \(a=T_7,b=T_{23}\).
The last columns record \(a(T_\ell-T_5), b(T_\ell-T_5)\) modulo
the fourth radical power in units of \(a^3\). All zero entries
in those columns are also zero in the full algebra.

| Probe | Trace difference in degree two | First | Second |
|---:|:---|---:|---:|
| 421 | 0 | 0 | 0 |
| 13 | \(ab\) | 0 | 1 |
| 29 | \(a^2\) | 1 | 0 |
| 701 | \(a^2+ab\) | 1 | 1 |

All four agree with 5 in \(B\), modulo eight and in their symbols
at 47 and 73. The two commutators use conjugates of the squares
of Frobenius at \(7,7\) and \(7,23\). The field degree over \(B\)
for these cubic readings is exactly four. The proof of the common
class uses the cubic row bound and the symbol calculation. It does
not construct \(F\) independently by class field theory.

**Theorem (One product in a squarefree tower).**

For the fixed
residual cubic \(y^3-y-8\) there is a sequence of distinct eligible
primes \(q_0=37,q_1,\ldots\) such that at every level
\(431\prod_{i=0}^r q_i\) the full block with added roots one has
\(r\) independent binary readings of
\[
          (U_{37}+1)(T_\ell-T_3)\pmod{\mathfrak m^4}.
\]
The input class in \(B\) is that of 3. After any further finite
abelian choices as above, all words occur with relative density
\(2^{-r}\). Each reading factors through a six-dimensional quotient.
The governing field for the joint readings needs exactly \(2^r\)
relative degree over the fixed input. This gives a lower bound for
the entire product.

[Theorem I.3.4.5](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/higher-products.tex) uses three
steps. Choose the generators of the simple primes with dyadic readings
\(1,1,3\) and zero quadratic bits at the earlier degree-two primes.
Hilbert reciprocity gives the reverse zeroes. Next take the
one-prime quotient \(\mathbb F_2[c_i]/c_i^3\) by setting
\(z=c_i^3=0\) in the fixed-mark algebra of Theorem 5.3.
The residue pair \(1,1\) gives exponent at least four. Every other added trace there is
\(d_{ik}c_i^2\). The old presentation lets us send every added
shift except the one at 37 to \(d_{ik}c_i\). Retain \(w=U_{37}+1\)
with \(w^2=(1+w)d_{i0}c_i^2\). Finally the commutator of inertia
at \(q_i\) with a suitable conjugate changes the coefficient of
\(wc_i^2\) and is trivial in the other quotients. The proof uses
old quotients of a single simultaneous block. No equality
between that block and its old part is needed.

For comparison, Nicolas and Serre, p. 5, remark 1, use finite
Frobenius data for individual coefficients in level one. Stevenhagen,
§9, uses a common base for governing fields of varying quadratic
class groups. Here separate inertia images give independent
translations on Hecke products. The old translates used in the proof
are those of Darmon, Diamond and Taylor, Theorem 1.22. The ray prime
and reciprocity inputs are the same as for Theorem 5.3.

Run [the checker](hecke-slice-profiles/replay/check_independent_flips.py)
with Python 3.12 and PARI/GP. It constructs the 3431 action from
relative Manin symbols, checks the four pairs and verifies the
arithmetic of \(37,9421,14821,15053,123853,186709\) including
all 36 degree-two residues. No simultaneous high-level symbol
calculation, independent review or formal verification is claimed.
The simultaneous lift below gives the exact degree in the full block.

**Corollary (The simultaneous quotient).**
For \(t\ge2\) added
primes in this tower put \(Q=\prod_{i=0}^{t-1}q_i\). A quotient
of the full block has Hilbert series \((1+tX)(1+X)^t\).
There are \(t(t-1)\) independent cubic classes represented by
named products. For one varying prime in the prescribed class
the single product
\[
           (U_Q+1)(T_\ell-T_3)\pmod{\mathfrak m^4}
\]
admits \(t\) independent readings, each word of relative density
\(2^{-t}\), even after fixing further abelian data as in Theorem I.3.4.2.

[Corollary I.3.4.6](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/higher-products.tex) keeps
all the old translates over each \(H_i\) and takes the joint
image together with the old residual quotient. The difference
of two traces with and without inertia at \(q_i\) isolates
\(X_i=c_i\) on the \(i\)-th component after a quadratic correction.
Writing \(w_j=U_{q_j}+1\), the relations are
\[
 X_iX_k=0\ (i\ne k),\qquad X_i^3=X_iw_i=0,\qquad
 w_j^2=(1+w_j)\sum_{i\ne j}d_{ij}X_i^2.
\]
Squarefree products in the marks are independent on the base component.
In the remaining terms one \(X_i\) or \(X_i^2\) multiplies a squarefree
monomial avoiding \(w_i\). The free bases over \(H_i\) separate those
terms. Reduction never lowers degree. The commutator at \(q_i\)
changes the quadratic trace by \(X_i^2\), so the ordered pairs
give the distinct classes \(X_i^2w_j\). With a single probe one
gets one independently variable coordinate per \(i\). These
coordinates determine the entire product in the quotient. Indeed the
trace difference in each old projection comes from \(H_i\) and lies in
the square of the radical, so is a multiple of \(c_i^2\). The least
relative governing degree for the projected product is \(2^t\) by
Theorem I.3.4.2. This gives a lower bound for the product in the full block.

For just \(37,9421\) the level is \(150236687\). Read \(X_0^2w_1\)
and \(X_1^2w_0\) in the two products with multipliers \(w_1,w_0\).
The identity and the two commutators and their product give all
four pairs. This uses the proved old projections and Chebotarev.
The dimension 12 is that of the joint quotient. Neither the length
of the full block nor numerical probe primes at this level are
claimed.

## The least field for the whole product

**Theorem (The whole product in the tower).**
Count all \(t\) added primes over 431, including \(37\).
Let \(F\) be cut out by the representation modulo \(\mathfrak m^3\)
and \(B\) its maximal subextension abelian over the residual
splitting field \(\Omega\). On the Frobenius class of \(3\) in
\(B\), the least Galois field over this fixed input determining
\((U_{37}+1)(T_\ell-T_3)\bmod\mathfrak m^4\) is \(F\), with
\[
             [F:B]=2^{\binom{t+1}{2}}.
\]
Every answer has equal relative natural density. After fixing
further finite Galois data abelian over \(\Omega\), take the
compositum, with the same relative degree. The same holds for any
nonzero linear combination of added shifts. With a product of
\(s\) distinct shifts, the first change in the product is in
degree \(s+2\), with the same least field.

[Theorem I.3.4.7](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/higher-products.tex)
bounds the space \(W\) of linear transposition traces by the \(t\)
inertia parameters. Lift the Kummer cocycles simultaneously over
the polynomial ring in the \(c_i\) truncated after degree two.
Local obstructions vanish, and class number one permits valuation
corrections for each monomial. Keep the actual Frobenius traces
\(s_i\) of order at least two. Adjoin \(v_i^2=(1+v_i)s_i\) and
twist by the product of the scalar characters \(1+c_iv_i\chi_{-q_i}\).
The marked equations and the iterated integral comparison give a
quotient of the simultaneous block. Its basis contains every
\(v_S c_i c_j\) with \(i\le j\) in the expected degree. Thus
multiplication is injective on the entire symmetric square.
The commutator theorem gives the least field. It is the compositum
of \(B\) with the field of any such quadratic lift before restoring
the marks.

For unrestricted good primes the least field is again \(F\),
now over \(\mathbf Q\). With \(\sigma\) running through the three
embeddings of the cubic into \(\Omega\), the construction gives
\[
 B=\Omega(\sqrt{\sigma\eta},\sqrt{\sigma x_i}:\sigma,i),\qquad
 [F:\mathbf Q]=6\cdot 2^{3(t+1)+\binom{t+1}{2}}.
\]
To see the unit \(\eta\), lift it over the dual numbers, letting
the marks solve the old quadratic equations. Its parameter
survives in degree two. The conjugate prime classes have disjoint
valuation supports and the three unit characters are independent
at 2. Conversely the abelian quotient has exponent two by squaring
the tangent matrices. The sextic field has odd class number by
descent to the cubic with a single finite ramified prime.
The finite flat test at 2 therefore bounds the Kummer dimension
by three units and \(3t\) valuation bits. For minimality use
Chebotarev to compare all translates of an element fixing a
proposed governing field. The trace pairing passes this equality
to matrices. The bases in the two lifts detect the quadratic
representation and the unit character even after multiplication.

At the first level \(15947\), the probes \(3,11\) are inert
in the cubic with the same two norm symbols for \(-1,-37\).
Their cubes therefore agree on the Kummer field. The difference
of the lifts is a cyclic difference on each triple, so their
classes agree in \(B\). The [symbol replay](hecke-slice-profiles/replay/check_squarefree_431.py)
gives \(T_{11}-T_3=T_7^2\bmod\mathfrak m^3\) and
\((U_{37}+1)(T_{11}-T_3)\) of order exactly three. Together
with the zero difference at 3 this realises both answers.
The checker also certifies the sextic class number seven as
a check on the parity argument.

For \(37,9421\) the whole product gives eight answers for either
multiplier \(U_{37}+1\) or \(U_Q+1\). The joint old quotient for
the latter sees four. The absolute degree is 24576. Both old
projections kill the mixed inertia
term. The distinction does not require the full block length.

**Corollary (Later changes of the probe).**
At \(431\cdot37\cdot9421\cdot12653\), for each \(d=4,5\) one
can match Frobenius at \(3\) on the full representation modulo
\(\mathfrak m^{d-1}\) and on any fixed finite Galois field abelian
over \(\Omega\), while
\((U_{37}+1)(T_\ell-T_3)\) has exact radical order \(d\).
The multiplier stays linear.

[Corollary I.3.4.8](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/higher-products.tex)
uses the moving rows \(000,001,010\). They force the inertia
parameter at 9421 into the radical square. In the old quotient
assign it weight two using the new mark relation at 12653.
The commutator with a conjugate of inertia at 37, or at 9421
itself, gives the two products. Run
[the field check](hecke-slice-profiles/replay/check_independent_flips.py)
as above for the nine bits. The existence of probes is by
Chebotarev. No high-level symbol calculation enters. For general
degree the squarefree multiplier construction allows the probe
itself to vary already in degree two. Delaying that change to
degree \(d-1\) with one fixed linear multiplier remains open for
\(d\ge6\).

## Separate regular-action calculation

The [operator checker](hecke-slice-profiles/replay/check_opening_operators.py)
reads the stored [4481](hecke-slice-profiles/data/replay/hecke_mod2_4481.json.gz)
and [11321](hecke-slice-profiles/data/replay/hecke_mod2_11321.json.gz)
PARI actions. In the bases of Volume I, paper 1, §3.11 it verifies every radical product
and the following six elements.

| Level | \(T_2\) | \(T_3\) | \(T_7\) | \(T_{11}\) | \(T_{17}\) | \(T_{23}\) |
|---|---|---|---|---|---|---|
| 4481 | \(1+t\) | \(b\) | \(1+a\) | \(1+a\) | \(c\) | \(0\) |
| 11321 | \(1+t\) | \(0\) | \(1+p\) | \(q\) | \(1+t^2\) | \(r\) |

[Reproduction instructions](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/README.md#rebuilding-the-two-real-cubic-examples)
include regeneration from modular symbols. The two-line locus is at
4481 and the one-line locus at 11321. This check uses the same PARI
implementation as the stored data. None of the three results above
uses this numerical check.

## Integral specialisation and dual restriction

**Proposition (Integral control and the scalar restriction).**

For the prime-level cubic problem and one eligible auxiliary prime
of Theorem I.2.3.2, the integral upper cusp lattice is the lower
lattice tensored with \(\mathbb Z_2[C_2]\) for the inertia sign
\(\delta_q\). The quotient by \(\delta_q-1\) is the original
lattice. If \((N/q)=-1\), the actual level involution \(W_N\)
acts by \(W_N^0\delta_q\) and its integral sign action is free.
The auxiliary diamond action here is trivial.

The [proof of Proposition I.2.3.7](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/ramification.tex)
uses coefficient duality over the integral order. The quotient
by the inertia sign specialises by augmentation. Pullback of a
lower functional gives the norm copy. These maps differ integrally.

For the determinant-fixed trace-zero tangent conditions with
transported ordinary refinement the local ramified line is
\(\epsilon_q I\). Its pairing with an old dual Selmer class
\(b\) is \(b(I)(\operatorname{Frob}_q)\). This entry vanishes
by global reciprocity because the same scalar twist exists
globally and satisfies all other local conditions. No set of
these scalar primes cuts the old dual group.

At 37087 take \(q=11\). The polynomial \(x^3-x^2+28x+128\)
has no root modulo 11 and \(37087\bmod 11=6\) is nonsquare.
The [unit checker](hecke-slice-profiles/replay/check_residue_patterns.py)
certifies pattern 777. The Kummer class of the negative of
the norm \(-1\) fundamental unit gives a nonzero surviving
dual class. The proof checks the singleton and exchanged orbit
at the ramified prime separately. Further auxiliary conditions
would be necessary for a patching theorem.

## Class characters and auxiliary primes

**Theorem (Class characters and auxiliary primes).**
Let the cubic field \(K\) have discriminant
\(-N<0\), with \(N\) prime and 2 split completely. Use the fixed determinant
trace-zero tangent spaces of [Volume I, paper 2, §3.5](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/ramification.tex),
projecting off the ordinary refinement and dividing only by trace-zero
coboundaries. The dual Selmer group is
\(\operatorname{Hom}(\operatorname{Cl}(K),\mathbb F_2)\).
Write \(h\) for its dimension. Relaxing to unrestricted ramification
at split good primes \(t\equiv1\bmod 2^a\) kills this group with
exactly \(\lceil h/2\rceil\) primes for any \(a\ge1\), optimally
among completely split primes.

**Proof.** By Shapiro, local orthogonality at 2 pairs the three
unit spaces with the three unramified lines. At \(N\) inertia trace
allows the full singleton and only unramified classes on the
exchanged pair. The extra dual condition on the singleton follows by
taking norms of everywhere unramified classes split at infinity.
Evaluation at \(t\) reads three columns summing to zero. Over the
normal closure the simultaneous Kummer group of the conjugate classes
is a direct sum of \(h\) copies of the simple sum-zero plane.
Any missing copy would force a nonzero class character to die in the
normal closure, impossible by ramification. This group has no trivial
quotient, so one can prescribe pairs of independent columns and the
cyclotomic condition simultaneously by Chebotarev. See
[Theorem I.2.3.8](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/ramification.tex) for the local
models and the full argument.

Keep **all** old operators at these primes at
\(M=N\prod t^2\). At a separate regular scalar prime \(q\) of
Theorem I.2.3.2 with \((N/q)=-1\), the order with residual \(U_q=0\)
at \(Mq^2\) is \(\mathcal T_M[C_2]\). Integral cusp lattices are
free over the level sign, with scalar augmentation giving the
lattice at \(M\). On each full space of divisor translates the
twist multiplies a translate by its divisor character as well.
This intertwines the full \(U_t\), even on generalised eigenspaces.
Extraction of the scalar by the two good trace tuples and coefficient
duality work before splitting any such eigenspace. The auxiliary
diamonds remain trivial. This proves neither smoothness of the
split local rings nor an integral deformation comparison there.

The [field checker](hecke-slice-profiles/replay/check_separate_primes.py)
certifies the columns, up to basis and ordering. The entries are
class coordinates modulo 2. Both scalar primes leave the old group
intact when used alone.

| \(N\) | \(h\) | \(t\) | columns | \(q\) |
|---|---|---|---|---|
| 37087 | 1 | 193 | 1, 0, 1 | 11 |
| 36191 | 2 | 257 | 11, 10, 01 | 3 |

## The unrestricted prime at 37087

**Proposition (Integral order on the modular points at 193).**
Take the preceding system at \(N=37087\), \(t=193\), with
\(M=Nt^2\). Use the refined problem above with unrestricted
ramification at \(t\), and no scalar prime yet. Let \(B\) be
the simultaneous image of this deformation ring in the product of
the rings of integers on its **modular characteristic-zero points**.
Use the weight-two primitive systems with trivial character,
residual representation as above and the ordinary unit refinement.
For a subset of conductor exponents at \(t\), use subscripts for
the restricted image, with \(B_0\) the unramified image. Write
\(F\in B\) for the trace of a fixed arithmetic Frobenius lift at
\(t\). Put \(K=\ker(B_{\le1}\to B_0)\), and let \(u\) denote
the tuple of primitive \(U_t\) signs at exponent one, extended by
zero at exponent zero in the ambient product.

The full order at \(M\), keeping both residual values of
\(U_t\), is the following product, with \(U_t=(0,X)\).
Here \(F\) in the second factor denotes its restriction.
\[
 B\ \times\
 B_{\le1}[X]\big/
 \big(X^2-FX+t,\ bX-ub\ \text{for } b\in K,\ ub\in K\big).
\]
The condition on \(b\) means \(b\in K\cap uK\) on the
exponent-one support. This lattice contains \(2K\). Restricting
to divisor translates of systems unramified at \(t\) gives exactly
\[
 B_0\times B_0[X]/(X^2-FX+t).
\]
In particular even after fixing the old residual trace system
the unit factor contains a double root, with fibre
\(\mathbb F_2[X]/((X+1)^2)\).

**Proof.**
The residual image at \(t\) is trivial. Wild inertia is pro-\(t\)
and a lift of the trivial image lands on inertia in a pro-2 group.
Hence the conductor exponent is at most two. At \(N\) inertia
has trace two with a residual transvection, hence conductor
exponent one. At 2 take the ordinary weight-two crystalline
refinement. Use [Darmon, Diamond and Taylor](sources/darmon-diamond-taylor-fermat.pdf),
Theorems 1.22, 1.27 and 3.1(d,e), for the decomposition, Hecke
values and prime-to-2 compatibility, and
[Saito](sources/saito-hilbert-0612077.pdf), Theorem 1, at 2.
Old and new primitive systems contributing at this residual
system have precisely these local conditions. The ordinary
finite-flat and ordered identities are those of §3.4, unchanged
by the new prime. Conversely each modular point as specified
contributes its entire space of divisor translates at \(M\).

The trace argument of §3.4 works in the simultaneous order.
Four residual matrices span the matrix algebra. Lifting them
and using the inverse trace Gram matrix expresses the
multiplication constants and every group element in terms of
traces. The resulting free algebra over the trace order splits
by lifting matrix units from the residual matrix algebra. Thus,
up to the fixed residual basis, traces and the refinement
generate the image. All traces are limits of good traces by
Chebotarev and closedness. The refinement and \(T_2\) determine
one another by \(T_2=\alpha+2/\alpha\) and Hensel lifting.
The level sign at \(N\) also belongs to this order by the
residual transvection calculation of §5.1. Thus \(B\) is exactly
the simultaneous integral order generated away from \(t\).
On each translate space it acts by the same scalars.

For clarity the cyclic polynomials for \(U_t\) on the spaces of
translates of one primitive form are as follows.

| Exponent | Polynomial | Trace on this support |
|---|---|---|
| 0 | \(X(X^2-FX+t)\) | \(F=a_t\) |
| 1 | \(X(X-u)\) | \(F=(1+t)u\), \(u=\pm1\) |
| 2 | \(X\) | No trace condition needed |

Indeed \(U_t\) moves \(f(t^i z)\) to \(f(t^{i-1}z)\) for
\(i>0\). At exponent zero the first column comes from the
good Hecke recursion. At exponent one the special representation
has Frobenius eigenvalues \(u,tu\), independent of the lift
for the trace. At exponent two the primitive value is zero.
Thus the last translate is cyclic even for a repeated root.

All unit roots satisfy \(X^2-FX+t=0\), including the sign at
exponent one. Since \(t\) is a unit the projector
\((U_t^2-FU_t+t)/t\) onto zero is integral. Every primitive
system has this zero summand, proving the first factor.
For the remaining factor divide by the monic quadratic.
A linear remainder \(a+bX\) vanishes on the exponent-zero
support exactly when \(a,b\in K\), by cyclicity. It then
vanishes on the exponent-one support exactly when \(a=-ub\).
This gives every integral relation. In particular
\((1+t)ub=Fb\in K\) for \(b\in K\), and \(194/2\) is a unit.
The last assertion follows by restriction and \(F\bmod\mathfrak m=0\).

This computes how to adjoin the missing old operator to the
point image. The quotient with \(U_t=0\) retains all conductors.
It does not impose unramifiedness. At the separate scalar prime
11 the preceding sign theorem applies to both factors together.
No diamond action or smoothness at 193 is assumed. The calculation
does not identify the kernel of the universal refined ring on
these points, or compute the exponent-one congruence lattice
\(K\) from the field. Both limitations matter for patching.
