# Watkins divisibility at inert coefficient primes

For a real quadratic newform with 2 inert and a maximal dyadic
eigenvalue order, there is **one** congruence length, counted twice.
The Galois calculation should therefore be over \(k=\mathbf F_4\).
The trace-zero adjoint need not contain the residual plane, even
after a Frobenius twist. The replacement is a lifting statement on
cohomology. Global duality kills the obstruction for the whole
Selmer group. After the period restrictions at 2 and the odd transvection primes, scalar
characters solve the remaining local equations simultaneously.
A second proof counts the same directions on the dual side.

## Statement

Let \(f\) be a normalized weight-two newform of trivial character and
even squarefree level \(N\), with field \(K\) of degree \(d\). Use
the optimal quotient \(\pi:J_0(N)\to A=A_f\) and put
\(m_f=\sqrt{\deg(\pi\pi^\vee)}\) using the principal polarization.
Suppose
\[
  D=\mathbf Z_2[a_n(f):n\ge1]=\prod_i O_i
       \quad\text{is finite étale over }\mathbf Z_2 .
\]
Thus \(O_i=W(k_i)\), with \(f_i=[k_i:\mathbf F_2]\) and
\(\sum f_i=d\). Write \(e_i\) for the idempotents. Assume each
\(V_i=e_i A[2]\) is absolutely irreducible. At any factor of
degree \(>1\) this follows automatically. Indeed a constituent of a
reducible plane over \(\bar k_i\) is unramified everywhere at finite
places by the toric description below. Both characters would be
trivial by Minkowski, making all good traces zero. The bad eigenvalues
are signs, so the residual eigenvalues could generate only
\(\mathbf F_2\).

**Theorem (Étale coefficient bound with modularity inputs).**

Use the [modularity inputs](#two-modularity-routes) below. Then
\[
 v_2(m_f)\ \ge\ \dim_{\mathbf F_2}\operatorname{Sel}_2(A/\mathbf Q)
          + d(\omega(N)-1)-\sum_i f_i\nu_i
 \ \ge\ \operatorname{rank}_{\mathbf Z} A(\mathbf Q).                \tag{1}
\]
Here \(\nu_i=1\) if \(a_2(f)=-1\) and the projected monodromy
coefficient \(n_{i2}\) belongs to \(2O_i\), and is zero otherwise.
For a real quadratic field in which 2 is inert it suffices that
one good trace reduce outside \(\mathbf F_2\). In this case the bound
is \(2(s+\omega(N)-1-\nu)\) with
\(s=\dim_{\mathbf F_4}\operatorname{Sel}_2(A/\mathbf Q)\).
In particular \(2^{\operatorname{rank} A(\mathbf Q)}\mid m_f\).

This is a conditional internal result. The general route uses the
October 2026 Fontaine–Mazur preprint (FM). Ramified dyadic residue
admits a separate route via Allen, including dyadic image of order
four. No connectedness, odd component order, fixed-sign \(R=T\), or
global complete intersection hypothesis is imposed. Inertness in
the field alone does not assert maximality of the order. The
nonmaximal case is outside (1). For example, an order of the form
\(\mathbf Z_2+2^a W(\mathbf F_4)\) with \(a>0\) has only binary
residual eigenvalues, even though its fraction field is unramified
quadratic. Conversely one nonbinary trace generates the residue
field, and Nakayama gives the full ring of integers.

[Dummigan–Krishnamoorthy (DK), §§6–7, 9 and 12](https://www.sciencedirect.com/science/article/pii/S0022314X12002703)
already treat higher residue degrees. Their Lemma 7.1 measures the
kernel of dual squaring, Proposition 7.2 checks its local conditions
under the odd component and connected-real-locus assumptions, and
Corollary 7.3 includes the Selmer group. Their modular comparisons
use additional hypotheses, in particular Hypotheses 9.2 or 12.1.
Here the local conditions must allow variable signs, old roots
and singular scalar points. The [split argument](HECKE_WATKINS_SPLIT_SURFACES.md)
handles those features over the binary field. Its equivariant
section and its one-dimensional dual invariant count both require
changes. The signed multiplicative condition at 2 suffices in this
setting. No spherical quotient for a potentially good dyadic type
is used.

## Lengths and periods

Localize the full level-\(N\) Hecke order over \(\mathbf Z_2\),
including the bad operators, at the maximal ideal defined by
\(f\bmod\mathfrak m_i\). Denote the resulting complete local
ring by \(T_i\), its evaluation by \(\phi_i:T_i\to O_i\), and put
\[
 L(H)=\ell_{O_i}\left(O_i/\phi_i(\operatorname{Ann}_H\ker\phi_i)\right),
 \qquad l_i=L(T_i)
\]
for the corresponding augmented orders and quotients. The coefficient
map \(O_i\to T_i\) is the unique lift of the residue identification
by formal étaleness and completeness. Evaluation is onto, and
different factors have different residual ideals since the image
of the full order on the orbit is \(D\). Within one factor the
Frobenius-conjugate embeddings give the **same** ideal.

**Proposition (Residue degree weighting).**
One has \(v_2(m_f)=\sum_i f_i l_i\).

*Proof.* The rational orbit summand in \(T_i[1/2]\) is precisely
\(\operatorname{Frac}O_i\), by exact-level newness and the preceding
separation. The rational kernel of evaluation is the entire
complementary algebra. Its annihilator in \(T_i\) is the intersection
with that field summand, even for a nonreduced complement. The
quotient by the sum of the two intersections thus has order
\(|k_i|^{l_i}\). By [Česnavičius, §5.1, Definition 5.6 and Theorem 5.15](sources/cesnavicius-manin-semistable.pdf#page=19),
the corresponding local modular degree equals that order, since
\(4\nmid N\) and \(O_i\) is a DVR. Optimality identifies the
intersection on the Jacobian with the polarization kernel. Multiplying
the local degrees proves the formula. Augmented surjections can
only decrease \(L\), by the image of the annihilator. \(\square\)

Fix one factor and write \(O,k,V\) for its ring, field and plane.
All dimensions below are over \(k\). The lattice \(e_i T_2A\) is
free of rank two over \(O\), with determinant the cyclotomic character
\(\chi\). At \(p\mid N\) use [DK, Lemmas 3.1–3.4 and 4.1](https://www.sciencedirect.com/science/article/pii/S0022314X12002703).
The period lattice \(Y=X_{A^\vee}\) and cocharacter lattice
\(X_A^*\) have the same unramified sign \(a_p=a_p(f)\). Projected
after 2-adic completion, both are free of rank one over \(O\)
because their rationalizations have rank one over \(K\) before
completion.
Write \(n_p\ne0\) for the projected valuation of the period map
\(q:Y\to\operatorname{Hom}(X_A,\overline{\mathbf Q}_p^\times)\)
in bases. Its valuation is well defined. Taking roots coordinatewise
modulo \(2^b\) gives the untwisted Tate extension of \(O\) by
\(O(1)\) with valuation coordinate \(n_p\). The period matrix has
rational entries in multiplicative coordinates because the two
signs cancel. Project and change bases at each finite stage. In
particular odd-prime tame inertia has upper entry \(n_p\) times
a unit. In a toric basis the residue is
\[
       \bar\rho(g)=1+c_p(g)E,\qquad E=E_{12},\qquad
       c_p\in H^1(\mathbf Q_p,k).
\]
Its image can have more than two elements.

For the local Kummer class of a point, its projection to the period
quotient \(V/k e_1\) is unramified and vanishes if \(a_p=1\) or
\(n_p\in O^\times\). Indeed if \(x\) lifts the point to the torus,
write \(g x/x=q(y_g)\). Taking a square root identifies the period
projection with the projection of \(y_g\bmod 2Y\). On the kernel of
the sign, the continuous cocycle into the discrete free lattice is a
homomorphism and vanishes. For negative sign the coordinates of \(x\)
are therefore defined over an unramified quadratic extension. On the
other coset the valuation of \(q(y_g)\) is \(-2\operatorname{ord}_p x\).
Reducing and projecting proves the assertion, including at 2.
This argument uses the integral cocycle before projection, as in the
[split period calculation](HECKE_WATKINS_SPLIT_SURFACES.md#toric-periods-and-local-points).

Write \(S=\{p:p\mid N\}\cup\{\infty\}\), \(G_S=G_{\mathbf Q,S}\).
At good odd primes the Kummer conditions are unramified by finite
étaleness. Put \(\mathcal S=e_i\operatorname{Sel}_2(A/\mathbf Q)
\subset H^1(G_S,V)\), \(s=\dim\mathcal S\). Partition the odd bad
primes into \(P\) with \(n_p\) a unit, \(Q\) with \(n_p\) even
and \(c_p\ne0\), and \(R\) with \(n_p\) even and \(c_p=0\). Put
\(h=|P|,\ t=|Q|,\ r=|R|\), and \(j=\#\{p\in Q:a_p=-1\}\).
At \(Q\) the nonzero character is unramified. Write \(\mathcal S_0\)
for the kernel of the joint period projections at \(Q\) and 2, and
\[
       \delta=\dim(\mathcal S/\mathcal S_0)\le j+\nu,\qquad
       b=s-\delta+h+t+2r,\qquad z_2=[c_2=0].
\]
The bound costs at most one \(k\)-dimension per indicated place.
The projections of local coboundaries vanish. We write \(\nu=\nu_i\).

### An odd ramified prime

Here \(h\ge1\). Suppose instead that \(h=0\). The field \(L\) cut
out by the residual representation is then
unramified at all odd primes. Its completion at 2 is elementary
abelian of exponent dividing two, hence contained in
\(\mathbf Q_2(\zeta_8,\sqrt5)\) by the square classes of \(-1,2,5\).
The latter has local root discriminant 4. The cyclotomic part has
discriminant exponent 8 in degree four by the Eisenstein translate
of \(X^4+1\), and adjoining \(\sqrt5\) is unramified. By the
different tower formula the root discriminant of \(L\) is at most 4.
Minkowski gives at least
\((\pi/4)(n^n/n!)^{2/n}>4\) for \(n=[L:\mathbf Q]\ge12\).
For \(n=12\) use \(12!=479001600\) and \(\pi>3.14\). The logarithm
of \(n^n/n!\) has increasing successive differences \(n\log(1+1/n)\), so its average increases.

The conjugates of inertia at 2 generate the image since their
quotient is everywhere finite-unramified. Two involutions must have
different fixed lines by irreducibility. Their product has nonzero
trace (use the two lines as axes), hence odd order \(m\ge3\).
They generate a dihedral subgroup of order \(2m\), necessarily the
whole group since \(n<12\). The cyclic extension above its quadratic
subfield is then everywhere unramified, since inertia is a 2-group.
The possible subfields \(\mathbf Q(i),\mathbf Q(\sqrt{\pm2})\)
have class number one by Minkowski, a contradiction by class field
theory. This also treats larger finite residue fields.

## Lifting through the adjoint

Write \(M=\operatorname{ad}^0 V\), \(U=V^{(2)}\). Fix a determinant form
and use bases of volume one, including locally. There is an exact sequence
\[
 0\longrightarrow kI\longrightarrow M\xrightarrow{q_0}U\longrightarrow0,
 \qquad
 q_0\begin{pmatrix}a&B\\D&a\end{pmatrix}=(B,D)^t.                 \tag{2}
\]
Indeed conjugation acts on the two off-diagonal entries by the
entrywise square of the matrix. Squaring coordinates gives a
Frobenius-semilinear isomorphism \(V\to U\), also on cohomology.
Rescaling one toric basis vector to achieve volume one preserves the
upper line and only rescales the extension character. Write \(\mathcal S^{(2)}\) for the
resulting \(k\)-space.

**Lemma (Global lifting).**
The connecting map to \(H^2(G_S,k)\) vanishes on
\(\mathcal S^{(2)}\). The inverse image of this space in
\(H^1(G_S,M)\) has dimension \(s+h+t+r+2\).

*Proof.* At a toric place, conjugation by \(1+c(g)E\) adds
\(c(g)D\) to \(a\), and \(c(g)^2D\) to \(B\). Thus the local
obstruction for the squared class is the cup product of \(c\)
with the **square** of the original period projection. At \(P\)
the projection vanishes, at \(Q\) both characters are unramified
and the procyclic unramified quotient has 2-cohomological dimension
one, and at \(R\) the action is trivial. At infinity a transvection
has zero plane \(H^1\) since kernel and image of \(1+\bar\rho(c_\infty)\)
coincide. A scalar involution acts trivially and the sequence splits
locally.

Only 2 remains. By [Milne, Arithmetic Duality Theorems, I.2.3 and I.4.10](sources/milne-arithmetic-duality-2006.pdf),
the localization in degree two pairs to zero with every global
dual invariant. The dual of \(k\) is trivial via the field trace
and \(\mu_2\), so its global invariants give all local dual invariants
at 2. Hence the last component vanishes. The localization kernel
is dual to the degree-one localization kernel for the trivial
dual. This kernel vanishes since each coordinate is represented
by an \(S\)-square class with even valuation everywhere and positive
sign.
Thus the global obstruction is zero. Since \(U^{G_S}=0\), scalar
characters inject into \(H^1(G_S,M)\). Their basis consists of the
Kummer characters of \(-1,2\) and the odd primes in \(S\). Exactness
now gives the dimension. \(\square\)

## Simultaneous local conditions

Use strict deformations over \(O\), unramified outside \(S\), of
determinant \(\chi\) and real trace zero. In the notation of the
[marked presentation](HECKE_WATKINS_SPLIT_SURFACES.md#presentation)
let \(C\) keep the full odd factors, and let \(B\) impose newness
also at \(Q\cup R\). Use the following local data for \(B\).

* At \(P\) take the inertia basis \(((\rho(\tau)-1)y,y)\), for a
  fixed \(y\) making this a basis. Inertia is \(1+E\) and Frobenius
  upper triangular of diagonal \((p/U_p,U_p)\), \(U_p^2=1\).
* At \(Q,R\), write \(P_p=\rho(\tau)-1\), \(M_p=U_p^{-1}\rho(F)-1\).
  Impose all minors of \([P_p\ M_p]\), traces \(0,p/U_p^2-1\)
  and \(U_p^2=1\). In \(C\) replace the last equation by
  \((U_p^2-1)P_p=0\).
* At 2 take an unramified sign \(\alpha\) and the
  [three-matrix chart](HECKE_WATKINS_SEMISTABLE.md#the-signed-dyadic-condition)
  after untwisting. The six columns of \(X_i=\rho'(g_i)-1\)
  have zero pairwise minors and the traces are \(\chi(g_i)-1\).
  The \(g_i\) are dual to \(-1,5,2\) in Kummer theory.

These charts contain the projected Tate lattice, with the original
signs. In \(t_B\), the strict tangent over \(k[\epsilon]/(\epsilon^2)\),
write a variation as \((1+\epsilon Z)\bar\rho\). Let \(t_B^+\)
require in addition that \(Z\) be upper triangular in the toric
basis at 2 if \(c_2=0\). This last property is conjugacy invariant
under strict changes because the residue there is scalar.

**Proposition (Restricted tangent estimate).**
Every class of \(\mathcal S_0^{(2)}\) has an adjoint lift satisfying
all the marked conditions before strict conjugacy, and
\[
                            \dim t_B^+\ge b+2z_2 .                   \tag{3}
\]

*Proof.* Use the global lifting lemma on \(\mathcal S_0^{(2)}\).
At \(P,Q,2\) the lower entry of every representing cocycle vanishes
because it is the squared period projection, insensitive to coboundaries.
Consequently \(Z=A_v I+B_v E\) there with both coefficients additive
characters. In particular this still holds if \(c_v\) has image
of order four. A scalar global character \(\lambda\) adds its
restriction to \(A_v\).

At \(P\) these directions already work. The inertia increment
\(P_p\) has square zero by determinant one and trace two of the
inertia matrix. Its image has a unit pivot, recovering the inertia
basis. The tame relation \(F P_p F^{-1}=pP_p\) and determinant give
the required diagonal and unique mark. This argument allows the
scalar character to ramify at \(P\). At \(Q\) require
\[
                       (A_q+\lambda)|_{I_q}=0 .
\]
Then the inertia derivative is a multiple of \(E\). The Frobenius
trace has zero derivative, and the second-column pivot of \(M_q\)
shows that all linearized minors vanish. Any sign derivative works.
At \(R\) all minors have zero linear part, and the determinant
gives the trace conditions. Thus there are \(t+r\) independent
marks. Real trace holds because the cocycle value commutes with
the involution at a transvection and has trace zero at scalar residue.

Write \(u\) for the unramified quadratic character at 2 and
\(c=c_2\). For \(c\ne0\) the necessary and sufficient equation for
a line of slope \(\epsilon l\) and sign \(1+\epsilon a\) is
\[
                       A_2+\lambda|_2=a u+l c .                    \tag{4}
\]
Indeed the lower shear puts the image on the first axis precisely
when the lower row after untwisting vanishes. In the straightened
cocycle it adds \(l(c I+c^2 E)\), where \(c^2\) is pointwise
squaring. The remaining upper character is arbitrary in the chart.
The sign is recorded and the pivot makes \(l\) unique for fixed
sign and variation. For \(c=0\) the lift is already upper
triangular and the sign is free.

For each \(q\in Q\), the character of \(q\) controls its own inertia
coordinate independently. After these prescriptions the characters
of \(-1,2\) remain free. Their restrictions together with \(u\)
(the class of 5) form a basis at 2. Thus (4) can always be solved,
even with \(l\) prescribed. This proves existence for every class,
including when \(c\) is unramified. It also shows exactly how much
freedom remains. Starting in \(H^1(G_S,M)\) with
\(s-\delta+h+t+r+2\) dimensions, subtract \(t\), add \(t+r\),
and at 2 add \(2-3=-1\) if \(c\ne0\) or \(1\) otherwise. Trace-zero
coboundaries are already removed, and the conditions with marks
descend to this quotient (the line slope can change). Passing to
all strict coboundaries costs at most one more, by
\(\operatorname{End}(V)/M\simeq k\). This proves (3). The projection
to the plane need not descend through that last quotient. \(\square\)

### Dual squaring check

There is a second derivation of the dimension inequality in (3).
Under trace duality \(M^*=\operatorname{End}(V)/kI\) (the Tate twist
is trivial). Dualizing (2) gives \(U^*\subset M^*\) with quotient
\(k\). The determinant form identifies \(U\simeq U^*\), carrying the
first axis in the toric basis to the class of \(E\). This realizes the squaring map of
[DK, Lemma 7.1 and Proposition 7.2](https://www.sciencedirect.com/science/article/pii/S0022314X12002703)
in matrix coordinates. For \(\eta=\dim H^0(G_S,M^*)\) the global
kernel from \(H^1(G_S,U^*)\) has dimension \(1-\eta\) by exactness.
So the squared image of \(\mathcal S_0\) has dimension at least
\(s-\delta-1+\eta\).

For local subspaces \(L_v\subset H^1(\mathbf Q_v,M)\), write
\(H^1_L\) for the corresponding restricted global classes. The
dimension formula is
\[
 \dim H^1_L-\dim H^1_{L^\perp}
   =1-\eta+\sum_{v\in S}(\dim L_v-h^0_v(M)),                       \tag{5}
\]
with \(M^*\) on the dual side. Indeed the dual restricted space
is the inverse image of the annihilator of \(L=\bigoplus L_v\).
By Poitou–Tate its local image is
\((L+\operatorname{im}\operatorname{loc}_1(M))^\perp\),
and its localization kernel is dual to the degree-two kernel for \(M\).
The latter localization has cokernel of dimension \(\eta\).
Substitution gives (5) by the matching global and summed local
Euler characteristics [Milne I.2.8, I.4.10 and I.5.1](sources/milne-arithmetic-duality-2006.pdf),
using ordinary \(h^0\) and periodicity at infinity. Here
\(h^0(G_S,M)=1\) by absolute irreducibility. Field trace converts
the perfect pairings to binary ones with the same orthogonals
for \(k\)-spaces.

Choose \(L_v\) so the squared image lies in the dual condition.
The following are lower bounds for the summands in (5), with the
dimension of the space of additional marks listed separately.
Put \(e=\dim\langle u,c\rangle\) for \(c\ne0\).

| Place | Allowed classes, in toric coordinates when applicable | Excess | Marks |
|---|---|---:|---:|
| \(P\) | \(A I+B E\), both characters arbitrary | 1 | 0 |
| \(Q\) | Same with \(A\) unramified | 0 | 1 |
| \(R\) | Annihilator of the squared local Kummer image | 1 | 1 |
| \(2,\ c\ne0\) | \(A I+B E,\ A\in\langle u,c\rangle\) | \(e\) | \(2-e\) |
| \(2,\ c=0\) | \(A I+B E\), both characters arbitrary | 3 | 1 |
| \(\infty\) | Annihilator of the squared local Kummer image | \(-1\) | 0 |

Indeed \(E\bmod kI\) annihilates both \(I,E\) pointwise. At each
nonscalar toric place \(h^0_v=2\), and the character pairs include
the one-dimensional coboundaries spanned by \((c_v,c_v^2)\).
For \(c\ne0\) the dyadic character pairs have dimension \(3+e\)
before quotienting by coboundaries. For fixed \(A\), the solutions
\((a,l)\) of (4) differ by a space of dimension \(2-e\) which
injects into the mark coordinate since \(c\ne0\). At odd places
there are two character coordinates per entry before restrictions. At scalar 2 there are six upper coordinates
and three invariants. At \(R\) the action is trivial with six
cohomology coordinates. The local Kummer image has dimension two.
An open pro-\(p\) subgroup can be removed from \(A(\mathbf Q_p)\)
before taking its 2-primary part. On this finite part, kernel and
cokernel of 2 have equal size on each idempotent, and \(V\) is
locally trivial. At real transvection the plane cohomology vanishes,
and \(h^1_\infty(M)=1,\ h^0_\infty(M)=2\). At scalar real residue
both dimensions are three, and the Kummer image has dimension at
most one. In fact compatible halves lift it to the first cohomology of
the Tate lattice, the kernel of \(1+c_\infty\) modulo the image
of \(1-c_\infty\). The kernel has rank one by determinant \(-1\),
and twice the kernel is in the image.

Each listed condition gives actual marked tangents by the preceding
local calculation. Combining the table with (5) cancels \(1-\eta\)
against the possible squaring kernel. Adding marks and subtracting
at most one for strict conjugacy gives (3) again. This explains why
the loss in dual squaring for full image does not reduce the bound.

## From the tangent to the length

For \(p\in Q\cup R\) put \(m_p=v_2(n_p)\), normalized by \(v_2(2)=1\).
At \(p\in R\) put \(a(p)\) equal to the largest exponent for which
inertia is trivial and Frobenius equals \(a_p I\) on the lattice
modulo \(2^{a(p)}\). Thus \(1\le a(p)\le m_p\).

**Proposition (Augmented estimate with joint period loss).**
Under either applicable modularity route below,
\[
 \begin{split}
 l_i&\ge s-\delta+h+t+\sum_{q\in Q}m_q
                      +\sum_{p\in R}(m_p+a(p)-1)\\
    &\ge s+\omega(N)-1-\nu.                                        \tag{6}
 \end{split}
\]

### The global equations

We detail the changes to the [integral presentation](HECKE_WATKINS_SEMISTABLE.md#the-comparison-with-the-full-hecke-order).
The local calculations are over \(O\). At \(P\) the tame inertia
pivot works with any nonzero inertia entry. There is no requirement
that the residual Frobenius upper entry lie in \(\mathbf F_2\).
At \(Q\) use the cyclic basis \(y,Fy\), possible for any transvection.
At \(R\) the residual matrices are the identity. Thus the
[marked factors](HECKE_SCALAR_RAISES.md#the-local-factor-with-the-frobenius-root)
at \(Q,R\) are the same completed equations over \(O\). The full
ones are flat Gorenstein of relative dimension three, their old and
new quotients flat Cohen–Macaulay of that dimension. At 2 the
integral Kummer evaluations on \(g_1,g_2,g_3\) interpolate cocycles
over finite 2-primary modules with scalar action \(\chi\) by the
binary filtration argument in the signed chart. A pivot gives
one slope and three free upper entries. At scalar residue the
six-column cone with its three trace cuts has relative dimension
four, flat Cohen–Macaulay. The sign equation is monic in both cases.
These arguments allow any \(k\)-valued \(c_2\).

Let \(g\) be the kernel dimension on restricting \(Z^1(G_S,M)\) to
all local groups, and \(z\) the scalar real indicator. Use one
global frame, \(g\) relative variables and the prescribed local
charts, deferring the \(h\) sign squares at \(P\) and the \(z\)
real equations. The ambient relative dimension is
\[
                        D_0=4+3(t+r)+4h+2+z+g .
\]
Indeed the real trace chart has \(2+z\) variables before its
equation, and at \(P\) the inertia basis supplies two coordinates,
the upper entry and the root one each. The relative tangent is
exactly the stated kernel because all marks are specified locally.

The dual invariant term is \(\eta\le1\) by (2) dualized. If
\(\eta=1\), represent a nonzero invariant by a matrix \(H\) of
trace one, possible because \(U^*\) has no invariants. At every
\(P\), conjugating \(H\) by \(1+E\) changes it by a scalar.
The upper entry of the difference is
\(\operatorname{tr}H+H_{21}\), so \(H_{21}=1\).
In particular \(\operatorname{tr}(HE)=1\) in **every** tame basis.
For \(\eta=0\) no saving is needed.

Indeed after the real equation, test the framed relation module
modulo the ambient maximal ideal on small one-dimensional pushouts,
as in the [relative obstruction proof](HECKE_WATKINS_LOCAL_DEFECT.md#finiteness-and-the-integral-comparison).
The multiplication defect of determinant-preserving global lifts
is a class in \(H^2(G_S,M)\). The prescribed charts lift locally
except for the deferred square errors \(r_p=U_p^2-1\) at \(P\),
whose tame relator is \(r_pE\) in the small kernel. Pairing with
\(H\) gives the scalar relator \(r_p\). In the central pushout a change of generator lifts
leaves this relator unchanged since \(1-p\) is even, and a zero
relator gives a splitting by the tame presentation. The relator
therefore reads the local invariant up to a nonzero normalization.
The omitted prime-to-two inertia contributes no cohomology. Thus
reciprocity saves one square if \(\eta=1\), since \(h\ge1\).

On functionals killing the squares the remaining tests are the
kernel of localization in \(H^2\), then the cokernel on \(Z^1\)
to match prescribed matrices. Passing both gives a lift, impossible
for a nonzero functional since relative minimality prevents changes
of the \(g\) variables in the small kernel from changing relations.
The sum of test dimensions is \(g+3(|S|-1)+\eta\). Indeed
\(\dim Z^1=3+h^2-(h^0-h^1+h^2)\), the Euler characteristics match
as in (5), and the degree-two cokernel has dimension \(\eta\).
Removing the frame costs three equations by absolute irreducibility.
Hence the total is at most
\[
              z+(h-\eta)+g+3(|S|-1)+\eta+3=D_0 .
\]
When \(C/2\) is finite these equations and 2 form a system of
parameters in the Cohen–Macaulay ambient ring, hence are regular.
This proves finite flatness and works unchanged on replacing any
subset of full factors by new ones, since the special fibres remain
finite and the ambient dimensions agree.

### Two modularity routes

The required inputs are finiteness of \(C/2\) and modularity of
all characteristic-zero coefficient points. Strict traces and
marks generate over \(O\). Four residual group matrices span the
matrix algebra, and the perfect trace pairing recovers their
multiplication constants and coordinates of every group element
from traces. In a first-order deformation with unchanged traces
this yields an inner algebra isomorphism by lifting matrix units.
Apply complete Nakayama. The marks are integral over the traces by
their quadratic equations. Thus a positive-dimensional special
fibre would give a varying trace in a characteristic-two power
series DVR with finite residue extension, by normalizing a curve
quotient. This variation persists on any finite-index subgroup. Indeed
a common positive power of each element lies in the subgroup, and
its trace is monic in the original trace at fixed determinant.

1. **General residue.** Use the [unmarked FM argument](HECKE_WATKINS_SPLIT_SURFACES.md#finiteness-and-modularity)
   with [FM, 6 October 2026, revision 4eaee875](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf).
   The projected representation is odd, de Rham, regular, absolutely
   irreducible and has nontrivial unipotent inertia at \(P\).
   Its connected monodromy cannot be solvable since then the unique
   line of that unipotent subgroup would be globally stable. Use
   \(f\) as seed. In FM §§6.1 and 7 take a cyclic totally real field
   of 2-power degree \(D_F>\omega(N)-1+4\), split at 2 and inert at
   all \(u_0=\omega(N)-1\) allowed odd places, disjoint from the
   residual field. For degree \(2^n\) take the cyclotomic subfield of
   auxiliary prime conductor splitting in
   \(\mathbf Q(\zeta_{2^{n+1}},2^{1/2^n})\) and making those odd
   primes nonsquares. Chebotarev applies by odd ramification,
   and total ramification at the auxiliary prime gives disjointness.
   The residue stays absolutely irreducible, with one frame orbit
   and no marks in FM's scheme.

   In FM §7.4 use base change and transfer of the seed, with central
   character adjusted to \(\chi^2\) by \(\chi\) of reduced norm,
   trivial on reduction. Propositions 4.1 and 4.4 give dimension
   at least \(1+2D_F\) on a supported trace component. Cutting by
   two and the odd residual Frobenius traces leaves \(2D_F-u_0>D_F\)
   or more. Lemmas 3.8–9 give a curve with finite odd local images
   and generic image not virtually solvable. A stable lattice puts
   it at the same residual point. By (39), Lemmas 7.3–4 and Theorem
   5.1 the components there have potentially pro-modular trace
   image, since the successive intersections after frame removal and
   odd trace cuts have dimension at least \(2D_F-4-u_0>D_F\).
   This applies to the component containing the varying family,
   without any generic-image assumption on that family. On it
   all dyadic pseudorepresentations are constant after reduction
   by the sign condition, also after further restriction. FM
   Proposition 4.2 gives finiteness over the local pseudo-bases,
   contradicting trace variation. These bounds use no binary image
   condition. For coefficient points use FM Theorem 1.1. The signed
   chart gives semistability and weights \(0,1\) in the covariant
   convention by [Brinon–Conrad, Lemma 8.3.9 and Examples 9.2.8–9](https://math.stanford.edu/~conrad/papers/notes#page=125),
   and the determinant forces trivial character and no Tate twist.

2. **Ramified \(c_2\).** Use [Allen, Lemma 2.2 and Theorem 3.2](https://patrick-allen.github.io/research/watkins.pdf#page=10).
   The theorem requires ramified **order-two** local image. To
   arrange it, let \(D_2\) be the elementary abelian local image
   and choose an order-two subgroup \(H\) inside its inertia.
   In the local residual extension take the subfield fixed by \(H\).
   Realize it as the completion of a totally real multiquadratic
   field \(F\) disjoint from the global residual field. Indeed lift
   independent local square classes defining that subfield to
   positive rationals, each with odd valuation at its own distinct
   auxiliary odd prime outside \(S\) and zero at the other auxiliary
   primes, by weak approximation. Every quadratic subfield then
   ramifies at an auxiliary prime. For \(H=D_2\) take \(F=\mathbf Q\).
   At each dyadic place the restricted image is conjugate to \(H\)
   and is ramified by the choice inside inertia.

   Apply Allen over \(F\) with all places above \(S\) allowed,
   imposing his conditions just at the dyadic and real places,
   with trivial finite determinant character. The signed chart has
   a unit pivot and gives the stable summand and unramified quotient
   on restriction. Absolute irreducibility persists by disjointness.
   By [Thorne, §2 and Lemma 7.1(1)–(2)](https://www.dpmms.cam.ac.uk/~jat58/version_over_F.pdf#page=39),
   the seed base changes cuspidally and modularity of a restricted
   coefficient point descends, since each restriction is irreducible.
   Use the dual representation in Thorne's geometric convention.
   The base-changed dyadic Steinberg twists remain unramified twists
   of Steinberg with a unit quotient eigenvalue, so the seed is
   ordinary of weight zero in Allen's convention. Enlarge coefficients
   if needed. Theorem 3.2(1) makes the restricted traces constant
   on any reduced special-fibre curve, giving the same contradiction.
   Part (2) supplies the required modularity over \(F\) before
   descent. This route uses neither Allen's complete intersection
   assertion nor his more restrictive §4.

### Integral comparison and defects

Apply the [generic comparison](HECKE_WATKINS_SPLIT_SURFACES.md#from-the-full-hecke-order-to-the-augmented-ring)
over the coefficient field. By [the monodromy comparison](HECKE_WATKINS_ADDITIVE.md#monodromy-in-the-retained-charts)
over \(\mathbf Q\), local compatibility retains monodromy. An
unramified point with root a sign would have absolute trace
\(p+1>2\sqrt p\), including the crystalline possibility at 2.
Consequently 2 is new, odd nonzero monodromy gives the indicated
new sign, and at an old place \(U_p^2-1\) is invertible. At every
point \(P\) supplies nontrivial inertia, excluding CM.

To pass to an entire geometric Artin factor, work successively
in square-zero layers. The underlying representation difference
is unramified in cohomology at odd places because inertia is
either trivial by the invertible old equation or fixed in an
inertia basis. At 2 a trace pivot recovers the line. After straightening,
the difference is an upper Kummer class, modulo the original
extension by infinitesimal diagonal conjugation. The latter has
nonzero valuation by noncrystallinity, so the difference can be
represented by a unit class. It maps into the finite adjoint
condition by the same Brinon–Conrad calculation. Thus
[Newton–Thorne, Theorem 5.4(1)](https://arxiv.org/pdf/1912.11265v3#page=41)
for non-CM regular algebraic cusp forms kills the global difference.
Induction leaves only old roots. Their quadratic algebras act
faithfully on the translates, since the second translate is cyclic
for the matrix with columns \((a_p,-p)^t,(1,0)^t\), and the products
give the tensor basis at several omitted primes. This includes
repeated roots. Hence the full Hecke relations hold, descending by
flatness. Good traces generate all traces by Chebotarev and
closedness, and the marks are included. Localizing gives
\(T_i\twoheadrightarrow C\twoheadrightarrow B\), respecting \(O\)
by uniqueness of the coefficient lift. The augmented cotangent
\(\Phi_B=\ker\phi_i/(\ker\phi_i)^2\) has finite length since the
augmentation has no old roots.

Restore the trace equations among the parameters. The singular
rank-one cones in \(B\) have four columns of depth \(a(p)\) at
each \(p\in R\) and six columns of depth one at scalar 2. These
are entry-ideal valuations in the actual lattice. At 2 use the
first diagonal entry \(\chi(g_1)-1\), of valuation one since \(g_1\)
negates a square root of \(-1\). The [determinantal comparison](HECKE_WATKINS_LOCAL_DEFECT.md#defect-of-a-determinantal-presentation)
and [six-column proof](HECKE_WATKINS_SEMISTABLE.md#the-five-dyadic-rows)
give
\[
             \ell_O\Phi_B-L(B)=2\sum_R a(p)+4z_2 .
\]
Indeed for \(d'\) columns at depth \(a\), the \(d'-1\) pivot
differentials have common factor \(2^a\). Top Tor wedges the unscaled
rows with the same parameter differentials, so the difference is
independent of the regular cut. The distinct-slope cut has lengths
\((d'-1)a,a\). An unramified extension of \(O\) supplies enough
slopes while preserving annihilator kernels by flatness and leaving
normalized lengths unchanged.

Divide the three odd pivot rows at \(p\in R\) by \(2^{a(p)-1}\),
so they still reduce to zero. At scalar 2 divide all five pivot
rows by 2. Write the top row of the six columns as \(2w\) in the
toric basis with \(w_1\) a unit. The bottom row is zero and the
divided equations on its variation \(dY\) are
\(w_1dY_i-w_i dY_1=0\) for \(2\le i\le6\). On \(t_B^+\) the odd
coordinates of \(dY\) vanish, so at most three dimensions are lost.
The divided determinant has valuation at least its residual nullity.
By (3),
\[
 \ell_O\Phi_B\ge b+3\sum_R(a(p)-1)+4z_2,\qquad
 L(B)\ge s-\delta+h+t+\sum_R(a(p)-1).
\]
Already \(L(B)\ge s\) by \(h\ge1,\ t\ge j,\ \nu\le1\).

For (6) restore the full factors one at a time. The
[nonprincipal cut argument](HECKE_WATKINS_SPLIT_PRIMES.md#the-exact-formula)
works over \(O\). In the full local factor multiplication by
\(U_p^2-1\) embeds the old quotient with new cokernel. Modulo
parameters the full factor is Artin Gorenstein, so the annihilator
of the inertia entries has the old length and equals this image.
Thus multiplication by the list of inertia entries embeds the new
quotient into copies of the full factor with a unit maximal minor
over the parameter base. Its cokernel is free there. Tensoring with
the other factors gives a maximal Cohen–Macaulay cokernel. The
common global parameters followed by \(2^{m_p}\) therefore preserve
injectivity. This is precisely the annihilator test of the cut
lemma, whose proof uses only flatness and division by \(2^{m_p}\).
The inertia entries evaluate to \((n_p)\), so
\(L(C)=L(B)+\sum_{Q\cup R}m_p\).
Together with \(l_i\ge L(C)\), \(m_p\ge1\) and \(\delta\le j+\nu\),
this proves (6). \(\square\)

Summing with the residue degrees gives (1) since the Selmer group
is the direct sum of its \(e_i\)-parts. Kummer injects
\(A(\mathbf Q)/2A(\mathbf Q)\) and each \(h\ge1\). In particular
there is no further factor of two on the ordinary Mordell–Weil
rank for an inert surface. \(\square\)

## The two level-334 controls

**Computation (Full image and polarization at level 334).**

Use the names of [DK, §10, pp. 515–516](https://www.sciencedirect.com/science/article/pii/S0022314X12002703),
specified by the signs to avoid label ambiguities. Both orbits have
field \(\mathbf Q(\sqrt5)\) and full eigenvalue order since the
polynomials at 3 have discriminant 5. The following Smith lists
omit units.

| Orbit | \(a_2=a_{167}\) | Polynomial of \(a_3\) | \(a_7\) | Full order | New image | Polarization type | \(m_f\) |
|---|---:|---|---|---|---|---|---:|
| 334B | \(-1\) | \(X^2+X-1\) | \(-1-2a_3\) | \(20,4\) | \(4,4\) | \(4,20\) | 80 |
| 334D | \(1\) | \(X^2+3X+1\) | \(-3\) | \(132,12\) | \(4,4\) | \(12,132\) | 1584 |

Match the roots at 3 modulo two. The systems agree through the
Sturm bound 84, hence on the full order by
[Agashe–Stein, Sturm generation](sources/agashe-stein-hecke-generation-sturm.pdf).
Both images are \(\mathrm{SL}_2(\mathbf F_4)\). Indeed the trace
at 7 gives order three, and that at 3 gives order five by the
characteristic polynomial (a primitive fifth root plus its inverse
satisfies \(X^2+X+1=0\)). The group of order 60 acts faithfully
on five lines and is \(A_5\). A proper subgroup of order divisible
by 15 would have index two or four, impossible by simplicity and
the action on cosets. To compute \(\eta\), observe that a matrix invariant
modulo scalars defines an additive character by its conjugation
differences. This character vanishes by perfectness and the centralizer
is scalar. Thus \(\eta=0\), whereas a section of (2) would give a
nonzero invariant functional on \(M\).
These examples genuinely require a replacement for the section.

The [exact checker](hecke-slice-profiles/replay/watkins_surfaces_334.gp)
uses \(T_3+T_{11}\), since \(T_3\) alone has an old collision for B.
The polynomials cutting out B and D for this operator are \(X+3\)
and \(X^2+12X+31\). For each order take the column Hermite basis
of the transposed coefficient matrix through
\(334(1+1/2)(1+1/167)/6=84\) on the full or new space. This realizes
the coefficient functionals, hence the Hecke lattice of rank 41 or
13. On the new space the checker expresses every \(T_n\) through
the bound in the basis \(1,T_3\) on both orbits and checks the
reductions. For each cut concatenate saturated bases of its kernel
and image. Their Smith quotient gives the table. The kernel has
rank two in both orders.

Independently of the order calculation, on integral cuspidal
cohomology of both signs use [PARI's mslattice and mspetersson](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Modular_symbols.html#mslattice)
as in the [level-318 lattice argument](HECKE_WATKINS_SPLIT_SURFACES.md#a-surface-at-level-318).
The pairing is alternating unimodular in rank 82 and the cutting
operator self-adjoint. Each saturated kernel has rank four, lies in
the new space and has the displayed signs. By optimality it is the
pullback of integral cohomology of the quotient. Its restricted
pairing has Smith list \(20,20,4,4\) or \(132,132,12,12\), also the
list for the lattice quotient. Taking one of each pair gives the
polarization types.

Hence **both** have \(v_2(m_f)=4\) and \(l=2\). The sole odd prime
belongs to \(P\) by the odd ramification argument. For D the positive
sign forces \(\nu=0\). For B, DK report geometric component orders
5 and 1 at 2 and 167, respectively. Using their dyadic value gives
\(\nu=0\) for B as well. Thus (6) with its inputs gives \(s\le1\)
in both cases. This last inference for B uses the reported component
calculation. The checker establishes neither component orders nor
Selmer dimensions or ranks.

Replay with PARI/GP 2.15.4 from the repository root.

~~~sh
cd research/arithmetic/hecke-slice-profiles
gp -fq -s 256M replay/watkins_surfaces_334.gp </dev/null | cmp data/watkins_surfaces_334.txt -
~~~

The [retained output](hecke-slice-profiles/data/watkins_surfaces_334.txt)
matched internally. Changing the expected full Smith factor 132 to 66
and corrupting the reduction at 3 were separately rejected.

## Scope of verification

The lifting and tangent statements precede the modularity inputs.
The length estimate depends on those inputs and the indicated
integral comparisons. Independent review should check the simultaneous
marks, the relative relation count for \(\eta=0\), the use of
unmarked FM propagation and the ramified base change and descent.
There is no external review or formal verification here. If the
dyadic eigenvalue order is nonmaximal, neither the residue-degree
weighting nor the integral decomposition used here is automatic.
