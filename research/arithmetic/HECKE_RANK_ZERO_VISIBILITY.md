# Modular visibility on rank-zero twists of 431a

**Theorem (Rank-zero visibility for every doubled two-group).**
Let \(E=[1,-1,1,-9,-8]\) over \(\mathbb Q\). For each fixed finite
abelian two-group \(B\) there is a set of positive natural density
among signed fundamental discriminants, ordered by absolute value,
on which \(d\) is odd, \(431\nmid d\) and
\[
 \operatorname{rank}E^{(d)}(\mathbb Q)=0,\qquad
 X=\Sha(E^{(d)}/\mathbb Q)[2^\infty]\simeq B\oplus B .
\]
There is a single inclusion \(E^{(d)}\hookrightarrow C_d\) over
\(\mathbb Q\) killing **all** of \(X\) in \(H^1(\mathbb Q,C_d)\).
One can fix \(n=2\dim_{\mathbb F_2}B[2]\) distinct raising primes
\(Q\) before counting. They are all prime to \(d\), and \(C_d\)
is a quotient of
\[
                        J_0\left(431d^2\prod_{q\in Q}q\right).
\]
For \(B=(\mathbb Z/2^j)^m\), allowing the primes to depend on \(d\),
visibility holds for [relative density one](#equal-exponents) among
the indicated odd twists prime to 431 of rank zero and type \(B\oplus B\).

We use [the December finiteness input](HECKE_SIMULTANEOUS_VISIBILITY.md#from-radicals-to-rational-lines)
only to obtain rational points on the raised factors. The rank and
group on the elliptic curve, and the lines in the divisible Selmer
parts of the partners, are obtained before this input. This is an
internal proof. No independent review of the argument or replay of
the finiteness preprint is claimed.

The [rank-one construction](HECKE_SIMULTANEOUS_VISIBILITY.md#arbitrary-doubled-groups-on-the-elliptic-curve)
makes the local conditions equal everywhere. Here each partner has
**one** prime where the conditions differ. Choose its sign so the
partner has odd parity. If the elliptic classes of order \(2^j\)
fill the local condition there, reciprocity forces the partner
classes to vanish there, even at precision \(j\). On reduction
this cuts out a hyperplane. The radical on that hyperplane selects
the generator the partner supplies.

This is the quotient formulation of
[Jetchev–Stein, Conjecture 7.1.1](https://wstein.org/papers/vishigher/jetchev-stein-vishigher.pdf#page=19)
with \(h=0\). The construction gives no inclusion into the primitive
Jacobian killing these classes. The conjecture asks about one
class at a time and has no rank hypothesis.
[Tamiozzo, Theorem 1.3.1](https://arxiv.org/pdf/2402.07317#page=2)
treats \(p\)-torsion for \(p>3\) of good ordinary reduction on
non-CM curves of squarefree conductor with surjective residual
image and ramification at each level prime congruent to
\(\pm1\bmod p\).

## The first test

For \(B=\mathbb Z/2\) no raised forms or finiteness preprint are
needed for the existence assertion. By
[P11.1](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/P11.tex)
on a positive density of twists the initial dimension is two and its first
alternating form nonsingular. This gives rank zero and
\(X=(\mathbb Z/2)^2\).
[Fisher, Theorem 1.2](https://arxiv.org/pdf/2605.31488#page=2)
puts a basis in the kernel for a single abelian surface. Over
\(\mathbb Q\) this surface is modular by the argument of
[Jetchev–Stein, Proposition 7.2.1](https://wstein.org/papers/vishigher/jetchev-stein-vishigher.pdf#page=20).
It is isogenous to the product of the elliptic curve and the
elliptic quotient. Both are modular, and in case of repetition a
higher level supplies two old copies. The same argument applies
to a whole elementary group by taking one surface per pair and
identifying their copies of the elliptic curve in a quotient of
the product. Explicitly, divide by the kernel of addition on
those copies. Each surface then induces the same inclusion of
the curve, and enough old copies of every factor occur at a common
multiple of the levels.

For an example using **fixed** partners take the plus forms at
13 and 31 and require \(\chi_d(13)=\chi_d(31)=1\) and positive
elliptic root number. With the oddness and 431 restrictions above,
the relative density of the following event is \(C/4\), where
\(C=\prod_{a\ge1}(1-2^{1-2a})\).

* The elliptic space \(S\) has dimension two and drops to zero.
* The two localizations on \(S\) are independent.

Indeed the three factors are \(4C/3,\ 1/2,\ 6/16\) by the
[localization law](#prescribing-the-localizations). The two partner
spaces are the two distinct kernel lines. Each stays a line by
alternation, so there is no need to compare their first forms.
The argument below transports both generators into a quotient at
level \(431\cdot13\cdot31\,d^2\).

### The twist by 205

**Proposition (Two independent classes at 205).**
The twist by 205 has rank zero and its full two-primary group
is elementary of order four, killed by the inclusion into the
Weil restriction from \(\mathbb Q(\sqrt{-255})\).

**Proof.** The discriminant \(205=5\cdot41\) satisfies these local
requirements. For \(E^{(205)}\) the [descent replay](hecke-slice-profiles/replay/check_rank_zero_visibility.py)
gives \(\texttt{ellrank}=[0,0,2,[]]\) and the following
[\(\texttt{ell2cover}\) basis](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ell2cover)
written as \(y^2=f_i(x)\), allowing \(x\mapsto -x\).
\[
\begin{aligned}
 f_1&=-595x^4+290x^3+2115x^2-270x-1795,\\
 f_2&=5x^4+710x^3-3705x^2-1790x-255 .
\end{aligned}
\]
The [rank bounds](sources/pari-ellrank-rank-bounds.html) coincide
at zero and the third entry is \(\dim_{\mathbb F_2}(X[2]/2X[4])=2\).
Kummer and the basis give \(\dim X[2]=2\), so \(2X[4]=0\).
There can be no higher order element.

There is a direct surface certificate here. The equality
\[
                        f_1(1)=f_2(0)=-255
\]
gives a point on each cover over \(K'=\mathbb Q(\sqrt{-255})\).
Thus the two images in \(H^1(\mathbb Q,E^{(205)})\) die under
restriction. Equivalently they die under the natural inclusion
into \(\operatorname{Res}_{K'/\mathbb Q}E^{(205)}_{K'}\) by
Shapiro's lemma. Over \(K'\) the inclusion is diagonal. The sum
and difference of the two coordinates exhibit an isogeny over
\(\mathbb Q\) to \(E^{(205)}\times E^{(-2091)}\), since
\(205\cdot(-255)=-2091\cdot5^2\). Both discriminants are odd
and prime to 431, so the two newform levels divide
\(431\cdot10455^2\). The surface is therefore a quotient of
\(J_0(431\cdot10455^2)\) by the newform decomposition used
[below](#one-inclusion-for-the-whole-group). This explicit
inclusion uses no partner finiteness input. ∎

By [Fisher, end of §2](https://arxiv.org/pdf/2605.31488#page=4)
the four branch points form the torsor of lifts of the identity.
Thus local triviality in \(H^1(\mathbb Q_q,U)\) is equivalent to
a local root. Both leading coefficients and discriminants are
units at 13 and 31, so by reduction and Hensel it suffices to
list the roots modulo each prime.

| Cover | Roots at 13 | Roots at 31 |
|---|---|---|
| \(f_1\) | none | 25, 28 |
| \(f_2\) | 10, 11 | none |

The localization matrix is the identity. The partner at 13
supplies the class of \(f_2\) and the partner at 31 supplies
that of \(f_1\). Their common graph quotient below is modular
at level \(7\,299\,448\,325\). Existence of the two partner
points at this level uses the finiteness input. The replay
computes the elliptic data and checks a common quadratic splitting field.

## Primes, signs and Selmer groups

Write
\[
 B=\bigoplus_{j\in I}(\mathbb Z/2^j)^{m_j},\qquad c_j=2m_j,\quad
 n_k=\sum_{j\ge k}c_j,\qquad n=n_1,\qquad h(b)=\binom b2 ,
\]
where \(I\) consists of the positive indices with \(m_j>0\).
For \(B=0\) take no partners. Initial dimension zero suffices and
has probability \(C\) in the positive-sign family. Otherwise put
\(H=\max I\).

For each \(j\) use \(c_j\) distinct primes \(q=q_{j,l}\), all
different across the lists, from \(\mathcal Q\) in
[Theorem I.2.6.1](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/newforms.tex).
Exclude 3. Use \(f_{q,+}\), of level \(431q\), with both
\(U_{431}=U_q=1\). Choose
\[
                 a_q^*=v_2(q+1-a_q(E))=j+1
\]
unless greater depth is specified. Each depth has positive prime
density. The marked coefficient completion is \(\mathbb Q_2\),
the [Galois depth](HECKE_VISIBILITY_ORDER_FOUR.md#raising-primes-with-an-order-four-triangle)
from \(E\) is \(a_q^*\), and inertia at \(q\) is trivial through
at least \(a_q^*+2\) digits. The common \(U=E[2]\) has full
\(S_3\) image, is trivial at two and has transvection Frobenius
at every \(q\in Q\).

Count in the family
\[
 \mathcal D_Q^+=\{d\text{ odd fundamental},\quad 431\nmid d,\quad
 \operatorname{sgn}(d)\chi_d(431)=1,\quad \chi_d(q)=1\ (q\in Q)\}.
\]
The sign formula and squarefree sieve of P11.1 give root number
\(+1\) on \(E^{(d)}\), \(-1\) on every partner and absolute density
\[
                 \frac{431}{1296}\prod_{q\in Q}\frac{q}{2(q+1)} .
\]
All arguments may be made on each nonempty further refinement
by local characters at a fixed finite set.

Use full integer models as in P11.1. Write \(A_q\) for the twist
of the raised model, using its marked summand for torsion,
points modulo powers of two and Selmer groups. Denote the
\(2^k\)-Selmer groups by \(D_k,D_{q,k}\), their images at two
by \(F_k,F_{q,k}\), and their alternating lifting forms at step
\(k\) by \(b_k,b_{q,k}\). Thus \(S=F_1=D_1\) and
\(\operatorname{rad} b_k=F_{k+1}\), likewise on each partner.
See the [finite pairing conventions](HECKE_JOINT_PRIMARY.md#inputs-and-conventions).
The global torsion modules have no invariants and the finite
groups are the \(2^k\)-torsion of the respective infinite Selmer
groups. At \(q\) the elliptic residual condition is the unramified
line. Write \(\lambda_q:S\to\mathbb F_2\) for localization into
that line.

## A strict condition through the required precision

**Lemma (One unramified raising prime).**
Suppose \(a_q^*\ge j+1\) and \(\lambda_q|_{F_j}\ne0\).
Under the torsion matching, for \(1\le k\le j\),
\[
 D_{q,k}=\ker\big(D_k\xrightarrow{\operatorname{loc}_q}
                  H^1(\mathbb Q_q,E^{(d)}[2^k])\big),\qquad
 F_{q,k}=F_k\cap\ker\lambda_q.                                  \tag{1}
\]
On these spaces \(b_{q,k}=b_k|_{F_{q,k}}\) if \(k+1<a_q^*\).

**Proof.** Away from \(q\) the local conditions agree through
\(a_q^*-1\). This is the place-by-place part of
[common integral realization](HECKE_SIMULTANEOUS_VISIBILITY.md#matching-inside-the-primitive-jacobian).
The twist is unramified at two and 431, both forms have the same
primitive sign at 431, and at primes dividing \(d\) both original
systems are good. The global root sign is irrelevant to this
local calculation. No common embedding is needed.

At \(q\) the two residual local conditions are different. Equality
would give equal residual Selmer groups contrary to their opposite
parities by P11.1. Both are lines by self-duality in a plane
(the local invariants have dimension one and \(q\) is odd).
Their intersection remains zero at precision \(k\le j\).
Indeed an element of the intersection reduces to zero at precision
one and hence comes from \(H^1\) at precision \(k-1\) by the
coefficient exact sequence. Every preimage belongs to both
conditions at that precision, by the preimage definition from
divisible coefficients. Induct. This argument does not require
injectivity of the local \(H^1\) maps.

Write \(L_{q,k}\) for the elliptic local condition. It is
unramified and cyclic of order \(2^k\). In fact Frobenius minus
one has a unit entry modulo two and determinant of valuation
\(a_q^*\), since the local twist is trivial. Its cokernel on
the finite module gives the assertion. A lift in \(D_j\) of a
vector with nonzero localization supplies a generator here at
each \(k\le j\), by reduction. Pair any element of \(D_{q,k}\)
with all of \(D_k\) using the elliptic Weil pairing. Every term
away from \(q\) is zero by the matching. Global reciprocity
therefore puts its localization in \(L_{q,k}^{\perp}=L_{q,k}\).
The intersection calculation forces zero. Conversely any strict
elliptic class satisfies every partner condition. This proves
the first equality.

For the second, a lift of \(x\in F_k\cap\ker\lambda_q\) localizes
in \(2L_{q,k}\). Subtract an even multiple of the generator lift
to make it strict without changing \(x\). For the forms use the
same strict lift and the common sequence with middle term at
precision \(k+1\) in
[Morgan–Smith, Definition 3.2](https://arxiv.org/pdf/2103.08530v3).
Where the local conditions coincide the local lifts can be taken
equal. At \(q\) a coboundary lifts to a common coboundary and
the second input vanishes locally. The global cochains coincide.
This proves the last assertion. ∎

## The first difference on a hyperplane

For the mixed construction fix a reference prime
\(p\in\mathcal Q\setminus(Q\cup\{3\})\) of plus depth two and
temporarily require \(p\mid d\). For example take \(p=31\) if
available. This form is used to calculate one alternating form,
and supplies no points. Its residual Selmer space agrees with
\(S\) since the twist ramifies at \(p\). Define on \(S\)
\[
                           L=b_{p,1}+b_1 .
\]
For \(a_q^*=j+1\) and \(\lambda_q|_{F_j}\ne0\) we claim
\[
             b_{q,j}=(b_j+L|_{F_j})|_{F_j\cap\ker\lambda_q}.      \tag{2}
\]

Here is the verification that the reference works across different
depths and at the exceptional prime. Before twisting, for a comparison
of exact depth \(a\), set
\[
 Z(g)=2^{-a}(\rho_{\rm raised}(g)\rho_E(g)^{-1}-1)\bmod 2 .
\]
All these comparisons have the same nonzero class in
\(H^1(\mathbb Q,\operatorname{End}U)\). Indeed the
[signed-order argument](HECKE_SIMULTANEOUS_VISIBILITY.md#the-initial-differences-at-all-depths)
uses \(x=T_3-3,\ 2y'=x(x+2)\). The raised evaluation on old
good operators is defined through \(a+2\) digits,
\(v_2(x)=a\) and \(y'\equiv x\bmod 2^{a+1}\). Thus the divided
trace difference for \(T_\ell=a_\ell(E)+u_\ell x+v_\ell y'\)
is \(u_\ell+v_\ell\bmod2\), independent of \(a\), and nonzero
at 3. Chebotarev and the
[trace test](HECKE_SELMER_INVERSE.md#why-these-are-exactly-trace-relations)
give the assertion. Changes of basis by \(1+2^a X\) make the
cocycles equal without changing the matching at precision \(a\).
Twisting cancels in \(Z\).

Apply the local subtraction of the preceding proof at \(k=j\)
using the strict lift given by (1). At \(q\) the term is zero
for this pair and for the reference (good unramified conditions).
At 431 use the common primitive inertia line, and at infinity
the local \(H^1\) is zero. At two the shear matching connected
lines at precision \(a\) is
\(1+2^{a-1}Z(\tau)_{21}E_{21}\) in elliptic coordinates for
inertia of cyclotomic value \(-1\). On subtraction its residual
effect is independent of \(a\). At each odd prime dividing \(d\),
lift the invariant half \(v/2\) with \(v/2^{a+1}\). Subtracting
the connecting cocycles gives \(Z(g)\bar\rho(g)\bar v\) at
precision one, also at \(p\) for the reference since its original
inertia agrees with the identity through depth at least four.
These are exactly the
[local calculations for the first differences](HECKE_SELMER_INVERSE.md#what-happens-at-the-fixed-places).
The remaining good unramified places contribute zero.
Thus the local sum paired with the second input is the restriction
of \(L\). This proves (2). In particular we need no joint law for
higher pairings of the raised forms.

## Prescribing the localizations

**Lemma (Fixed localizations and the elliptic history).**
In \(\mathcal D_Q^+\), conditional on \(\dim S=b\) of positive
limiting mass, take a uniform ordered basis of \(S\). In the
limit the \(\lambda_q,\ q\in Q\), are independent uniform rows
in \(S^*\). They are independent of any fixed finite history of
elliptic lifting forms. At each step the form is uniform alternating
on the current space conditional on the past. With the reference
condition \(p\mid d\), the same assertions hold with an additional
independent uniform alternating form \(L\) on \(S\). All statements
hold on fixed nonempty local refinements.

**Proof.** We give the localization argument since individual
Selmer size laws would not justify prescribing several rows.
Use [Smith I](https://arxiv.org/pdf/2207.05674v2), Definitions
3.6, 3.10, 4.7 and Proposition 4.8, and
[Smith II](https://arxiv.org/pdf/2207.05143v2), §§5.2, 7–10.
Take \(K=\mathbb Q(U)\) and unpack with a fixed set \(\Sigma\)
containing \(2,431,\infty,Q\) and the reference prime when used.
Work with fixed local twists there. The hypotheses on the single
elliptic module and the height conversion are checked in P11.1.
On a good refined grid let \(T\) denote the moving ramified primes
of a point. Before imposing their local conditions the parameters
of I (4.2)–(4.3) range over **all** classes unramified off
\(\Sigma\cup T\). They consist of an old class and vectors
\(n_s\in U^{\sigma_s}\) at the moving positions. Restrictions at
\(\Sigma\) are fixed functions of the parameters across the grid.

First, the unrestricted parameters map onto
\(\bigoplus_{v\in\Sigma}H^1(\mathbb Q_v,U)\).
Use [Morgan–Smith (3.7)](https://arxiv.org/pdf/2103.08530v3)
with conditions zero on \(\Sigma\), full on \(T\) and unramified
elsewhere. The dual obstruction is an old class for
\(U^\vee\simeq U\), unramified off \(\Sigma\) and zero at \(T\).
Its restriction to \(G_K\) factors through the maximal elementary
abelian two-extension of \(K\) unramified off \(\Sigma\). Every
conjugacy class in the resulting finite Galois group over
\(\mathbb Q\) occurs among the moving Frobenii by II, Notation
8.4(3–5). For elements over the identity in \(S_3\) the
coinvariants are \(U\) itself, so the restriction vanishes
(conjugation acts invertibly on its values). Inflation gives zero
since \(H^1(S_3,U)=0\), by the normal subgroup of order three.
This proves surjectivity. Consequently on the parameter subspace
\(M_0\) satisfying just the fixed local conditions, the
localization rows at \(Q\) are free, even simultaneously. All
these restrictions have bounded codimension for fixed tuple length.

For a fixed number \(t\) of independent arguments use copies
of **only the elliptic module**. The
[full parameter count](HECKE_JOINT_PRIMARY.md#counting-with-the-sign-in-2)
applies. Indeed a proper ramification submodule in \(U^t\) gives
a binary row with zero ramification readings by simplicity and
\(\operatorname{End}_{S_3}U=\mathbb F_2\). For a Selmer tuple
the combination is old and zero at \(T\), since a ramified twist
of good reduction has residual Kummer classes detected by inertia.
The preceding vanishing argument applies. Conversely full
ramification implies independence. Among free parameters failure
of fullness has proportion \(o(1)\), even with prescribed local
rows, by the growing number of identity positions. For full
ramification every equivariant alternating map is a symmetric
matrix of determinant pairings, hence commutes with the connecting
maps by the lifted determinant duality. There is no cancellable
map in II, Definition 7.2. Assumption 7.6 therefore allows arbitrary
subsets. Proposition 7.7 gives expected tuple count
\(2^{t(t+1)/2}\) times their proportion among full parameters
in \(M_0^t\), up to \(o(1)\). The errors and passage to the
conductor count are as in II, Theorem 2.6, Propositions 9.2–9.3
and §10.4. In particular bad grids cost negligible mass even with
each fixed tuple weight.

A nonconstant linear character of the row entries has zero
mean on the free parameters by surjectivity. If also testing
\(L\), each nontrivial character involving its upper entries
has mean \(o(1)\), including on any prescribed row slice.
In fact the reference comparison gives
\[
 L(x,y)=L_\Sigma(x,y)+
              \sum_s e(Z(\sigma_s)n_{x,s},n_{y,s}),
\]
where \(e\) is the binary determinant and the fixed term factors
through restriction at \(\Sigma\). The restriction of \(Z\) to
\(G_K\) is nonzero since \(H^1(S_3,\operatorname{End}U)=0\)
(the order-three invariants are \(\mathbb F_4\) with Frobenius
involution). It factors through the same elementary extension.
A growing number of split positions have nonzero \(Z(\sigma_s)\).
Each gives a nonzero polar block between the two arguments of a
selected upper entry. The blocks have disjoint position variables.
The fixed term and the bounded codimension of the slice cost only
bounded rank. Thus the binary quadratic sign has mean bounded in
absolute value by \(2^{-\mathrm{rank}/2}=o(1)\). This is the
[first-difference count](HECKE_SIMULTANEOUS_VISIBILITY.md#first-differences-at-unequal-depths)
with the localization conditions retained.

For clarity, these vanishing **tuple sums** give uniformity at
each dimension. Add \(a\) more independent arguments for every
fixed \(a\ge0\), leaving the test on the first \(t\). On any
common subsequence of limits write \(u_b\) for the limiting
mass at dimension \(b\) times the conditional mean of that test
on a uniform independent \(t\)-tuple, zero if \(b<t\).
With \(J(t,b)=\prod_{i=0}^{t-1}(2^b-2^i)\) we get
\[
 \sum_{b\ge t} u_b J(t,b)\prod_{i=t}^{t+a-1}(2^b-2^i)=0 .
\]
The moment bounds of II, Theorem 2.6 justify passage to limits.
Thus \(\sum_b u_b J(t,b)z^b\) vanishes at \(2^a\) and by even
parity at \(-2^a\). Since
\[
 |u_b|\le p_0(b)=\frac{2^{-h(b)}C}{\prod_{i=1}^b(1-2^{-i})}
                  \quad(b\text{ even}),
\]
its maximum at radius \(2^m\) is at most \(2^{m^2/2+O_t(m+1)}\).
Unless it vanishes identically, Jensen's formula after removing
a power of \(z\) gives at least \(2^{m(m+1)+O_t(m+1)}\) from
the paired zeros. Taking \(t=b\) and inverting all characters
gives the claimed initial law.

Finally the rows and \(L\) are fixed on each initial grid class
in the common labels, by I, Remark 3.7 and Proposition 4.8.
On ready classes the [single-module argument](HECKE_JOINT_PRIMARY.md#independence-from-the-common-history)
uses I, Definition 6.1 and Theorem 6.2. The prefix kernels are
full since there are no invariants and (6.2) holds eventually
at fixed dimensions and steps. Each nonzero wedge character
with the prior forms imposed has mean \(o(1)\) relative to
the initial class. Fourier inversion and induction give the
uniform transitions there, with additive \(o(1)\) for every
bounded prescription. The discarded mass tends to zero by
II, §10.4. This proves independence from the initial data. ∎

## One alternating form for every drop

*Proof of the theorem.* Condition on \(\dim S=n\). In the
ordered basis put
\[
 S=\bigoplus_{j\in I}P_j,\qquad
 P_j=\langle e_{j,1},\ldots,e_{j,c_j}\rangle,\qquad
 V_k=\bigoplus_{j\ge k}P_j .
\]
Order the blocks by increasing exponent. Let \(\omega_j\) pair
consecutive basis vectors on \(P_j\) by exchanges, extended by
zero, with \(\omega_j=0\) at missing indices. Prescribe
\(b_k=\omega_k|_{V_k}\) for \(1\le k\le H\). Then \(F_k=V_k\)
through \(F_{H+1}=0\). A cyclic factor of order \(2^j\)
contributes one dimension through exactly step \(j\), a divisible
direction at every step. Thus the elliptic infinite Selmer group
is finite of type \(B\oplus B\). Kummer gives rank zero and
identifies this group with \(X\).

We want \(M_j=(\omega_j+L)|_{V_j}\) nonsingular for every
\(j\in I\). In particular setting \(L=0\) would fail whenever
a later block remains. Here is a single choice. List the
\(n/2\) consecutive planes in order. If their number is odd,
leave the **first** plane alone, with \(L=0\) on it. Group the
rest into successive pairs of planes, orthogonal for \(L\) to
each other and the singleton. On a pair with coordinates
\((x_1,y_1),(x_2,y_2)\) use zero \(x,x\) and \(y,y\) entries
and take as the \(x,y\) block the matrix
\[
                  A=\begin{pmatrix}1&1\\1&0\end{pmatrix}.
\]
Use the transpose for the opposite block.
A whole pair in the tail \(V_j\) receives one of
\(0,\operatorname{diag}(1,0),I_2\) as addition to \(A\), since
\(P_j\) is the initial segment of the tail. Each sum has
determinant one in \(\mathbb F_2\). A cut pair retains its second
plane, necessarily active, and so acquires the exchange form.
The singleton, when present in the tail, is also active.
This proves simultaneous nonsingularity.

Require only
\[
       \lambda_{q_{j,l}}|_{V_j}=M_j(e_{j,l},-).                 \tag{3}
\]
Each functional is nonzero. By (1) the partner reaches step \(j\)
on the hyperplane \(e_{j,l}^{\perp_{M_j}}\). By (2) its form
there is the restriction of \(M_j\). Its radical is exactly
\(\langle e_{j,l}\rangle\), since the orthogonal complement of
the hyperplane is that line and alternation puts the line in the
hyperplane. This works even if the localization reads entries
from a later block. All subsequent forms on a line are zero.

The localization lemma now gives an explicit density. Put
\[
       T=\sum_{k=1}^H h(n_k),\qquad R=\sum_{j\in I}c_j n_j .
\]
In the reference family the prescribed basis event has probability
\(p_0(n)2^{-T-h(n)-R}\). Here \(T\) counts the elliptic forms,
\(h(n)\) specifies \(L\), and (3) costs \(R\) bits. Forgetting the
basis multiplies by \(|\mathrm{GL}_n(\mathbb F_2)|\), since the
ordered partner radicals recover every vector of any witnessing
basis uniquely. Thus the relative density of the sufficient event is
\[
                 \boxed{C\,2^{n-T-R}}.                          \tag{4}
\]
This also holds in \(\mathcal D_Q^+\) if the reference is chosen
as the first available depth-two plus prime dividing \(d\) in
increasing order. For each fixed first prime this just imposes
finitely many local conditions. After the first \(s\) candidates
the uncovered proportion tends, at fixed \(s\), to
\(\prod_{i\le s}p_i/(p_i+1)\), which goes to zero by the positive
prime density of the candidates and partial summation. Take the
height limit first. Only the comparison uses the reference.
All \(n\) partners and the level multiplier are fixed in advance.

## One inclusion for the whole group

The surviving line of each \(A_q\) is the two-torsion of the
maximal divisible subgroup of its marked infinite Selmer group.
Use [OpenAI, Theorem 1.1](sources/openai-sha-finiteness-2026-12-25.pdf)
([scope and correction](HECKE_BSD.md#external-inputs-and-their-scope))
for finiteness of the partner's marked primary group over
\(\mathbb Q\). The projected Kummer sequence identifies that line
with the residual rational Kummer image and gives coefficient
rank one. In fact only absence of a divisible summand in each
of these marked primary groups is required.

For \(q=q_{j,l}\) write \(\phi_q:E^{(d)}[2^j]\to A_q[2^j]\)
for the matching into the marked subgroup. Take the Kummer class
of a projected rational point modulo \(2^j\) reducing to
\(e_{j,l}\). Projection is by an idempotent on points modulo
\(2^j\), so the projected class is still an actual Kummer class.
By (1) its inverse transport is in \(D_j\). Write \(z_{j,l}\)
for its image in \(X[2^j]\). Reduction of division cocycles gives
\[
                   2^{j-1}z_{j,l}= e_{j,l}\in X[2]=S .
\]
The homomorphism from \(\bigoplus_j(\mathbb Z/2^j)^{c_j}\)
sending the generators to \(z_{j,l}\) is injective on two-torsion,
so its kernel is zero. The orders agree. This handles mixed
exponents without assuming that \(D_H\) is free.

In the product \(E^{(d)}\times\prod_q A_q\) divide by the image
of the finite subgroup map
\[
 (t_q)_q\longmapsto
           \left(\sum_q t_q,(-\phi_q(t_q))_q\right),\qquad
 t_q\in E^{(d)}[2^j]\quad(q=q_{j,l}).
\]
Call the quotient \(C_d\). Its kernel meets the elliptic factor
trivially by projection to the partners. In the quotient each
transported cocycle agrees with the partner cocycle, a coboundary
on \(A_q\). Hence every \(z_{j,l}\) dies under the same inclusion.

Finally the primitive twisted levels are \(431d^2\) and
\(431q d^2\). The primes dividing \(d\) have conductor exponent
two by [Česnavičius–Neururer–Saha, §3.6](sources/cesnavicius-neururer-saha-manin-degree.pdf),
and the original Steinberg primes are unramified in the twist.
The full integer models are isogenous to the corresponding
newform quotients after twisting, by equality of the rational
Tate representations and Faltings as in the
[model comparison](HECKE_SIMULTANEOUS_VISIBILITY.md#matching-inside-the-primitive-jacobian).
The levels are distinct, so the newform decomposition
([Darmon–Diamond–Taylor, Theorem 1.22 and Remark 1.45](sources/darmon-diamond-taylor-fermat.pdf))
at their least common multiple supplies a surjection over
\(\mathbb Q\) onto the product, hence onto \(C_d\). ∎

## Equal exponents

Suppose \(B=(\mathbb Z/2^j)^m\), \(m\ge1,\ n=2m\).
Choose \(n\) primes of plus depth at least \(j+2\), so no
reference is needed. The elliptic event is initial dimension
\(n\), zero forms before step \(j\) and nonsingular \(b_j\).
Given this event the \(n\) rows form a basis with limiting
probability \(\prod_{i=1}^n(1-2^{-i})\) in \(\mathcal D_Q^+\).
By (1) the partner radicals are the inverse images of those rows
under \(x\mapsto b_j(x,-)\). Hence they form a basis. For a plane
the argument also works at depth \(j+1\), since the partner
space at step \(j\) is already a line. In particular 83 and 577
give relative density \(C/8\) for the sufficient event with
\(B=\mathbb Z/4\). For \(B=\mathbb Z/2^j\) the general value
is \(p_0(2)2^{-j}(6/16)=C/2^{j+1}\).

For the relative density-one assertion, start with the whole
odd positive-sign family prime to 431, conditional on the elliptic
event above, which is equivalent there to the required rank and
group. Split an infinite list of depth at least \(j+2\) into
disjoint batches of \(n\) primes. Use any fixed number \(s\) of
batches, refining by all their local characters. The elliptic
event has the same positive probability on every refinement by
P11.1. Thus the local signs and ramification keep their original
independent weights. For batches with all \(\chi_d(q)=1\) the
row tests are jointly independent in the limit by the localization
lemma on their union. Consequently the limiting probability that
none of the first \(s\) batches works is at most
\[
                  \left(1-3^{-n}\prod_{i=1}^n(1-2^{-i})\right)^s ,
\]
using \(q/(2(q+1))\ge1/3\). Let \(s\) increase after the height
limit. This proves relative density one. There is no uniform
estimate here for growing lists of partners.

## Mixed example and checks

For \(B=\mathbb Z/4\oplus\mathbb Z/8\) take the plus forms at
83 and 577 for order four, and 13 and 1663 for order eight.
The dimensions are \(4,4,2,0\). On the ordered planes
\((x_1,y_1),(x_2,y_2)\) the two \(x,y\) matrices at steps two
and three are respectively the exchange matrix and \((1)\).
The first two partners read \(y_2^*,x_2^*\) on the four-space.
The last two read \(y_2^*,x_2^*\) on the last plane only.
Despite the repeated readings the four radicals are respectively
\(x_1,y_1,x_2,y_2\). Here \(T=13,\ R=12\), so (4) gives
\(C/2^{21}\) in \(\mathcal D_{\{83,577,13,1663\}}^+\).

The [integer and binary checks](hecke-slice-profiles/replay/check_rank_zero_visibility.py)
run from the repository root with Python 3.12.3 and PARI/GP
2.15.4 or 2.17.3 on the path. Both versions were run with seed
one and default descent effort.

    python3 research/arithmetic/hecke-slice-profiles/replay/check_rank_zero_visibility.py

They check the five primes in the examples against the cubic
criteria of [Theorem I.2.6.1](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/newforms.tex),
the plane count, and the hyperplane radicals for every ordered
partition into consecutive blocks of up to six planes. The tests
include a singular choice of \(L\) that fails the mixed construction.
They also replay the descent, common value and root tests at 205. They do
not check a modular parametrization or establish a density.
