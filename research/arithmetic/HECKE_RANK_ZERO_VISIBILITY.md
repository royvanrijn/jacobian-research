# Modular visibility on rank-zero twists of 431a

**Theorem (Rank-zero visibility for every doubled two-group).**
Let \(E=[1,-1,1,-9,-8]\) over \(\mathbb Q\) and let \(B\) be any
finite abelian two-group. For **every** odd fundamental discriminant
\(d\) prime to 431 with
\[
 \operatorname{rank}E^{(d)}(\mathbb Q)=0,\qquad
 X=\Sha(E^{(d)}/\mathbb Q)[2^\infty]\simeq B\oplus B ,
\]
there is a single inclusion \(E^{(d)}\hookrightarrow C_d\) over
\(\mathbb Q\) killing **all** of \(X\) in \(H^1(\mathbb Q,C_d)\).
One can choose \(n=2\dim_{\mathbb F_2}B[2]\) distinct raising primes
\(Q\) away from \(d\) such that \(C_d\) is a quotient of
\[
                        J_0\left(431d^2\prod_{q\in Q}q\right).
\]
For \(B=0\) take the identity. Otherwise, if \(\exp B=2^H\), the
primes may all have plus depth at least \(H+2\) and avoid any
prescribed finite set.

In particular, among the indicated twists of rank zero and each
prescribed type, visibility has relative density one. The
[fixed-prime construction](#one-alternating-form-for-every-drop)
also gives a positive natural density of such twists among signed
fundamental discriminants ordered by absolute value, using one list
of \(n\) primes fixed before counting. That list uses depth \(j+1\)
for a generator of order \(2^j\).

We use [the December finiteness input](HECKE_SIMULTANEOUS_VISIBILITY.md#from-radicals-to-rational-lines)
only to obtain rational points on the raised factors. The rank and
group on the elliptic curve, and the lines in the divisible Selmer
parts of the partners, are obtained before this input. This is an
internal proof. No independent review of the argument or replay of
the finiteness preprint is claimed.

The [rank-one construction](HECKE_SIMULTANEOUS_VISIBILITY.md#arbitrary-doubled-groups-on-the-elliptic-curve)
makes the local conditions equal everywhere. Here each partner has
one prime where the conditions differ. Reciprocity cuts out a
hyperplane at the desired exponent. A short generator can then
survive together with all longer blocks. We [choose the prime after
the twist](#choosing-a-prime-for-a-fixed-twist) to make lifts of
those blocks locally zero at their own precisions. This lets the
later pairings remove them while keeping a line with the desired
projection. The common first difference can be singular or zero.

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
groups. Thus \(F_k=2^{k-1}D_k\), and similarly for the partner.
At \(q\) the elliptic residual condition is the unramified line.
Write \(\lambda_q:S\to\mathbb F_2\) for localization into that
line. A lift in \(D_k\) is **strict** at \(q\) if its localization
vanishes at precision \(k\).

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

## The short line when the first difference vanishes

Take \(B=\mathbb Z/2\oplus\mathbb Z/4\). Then \(S\) has a basis
\(x,y,u,v\) with \(b_1(x,y)=1,\ F_2=\langle u,v\rangle\) and
\(b_2(u,v)=1\). Take a plus prime with \(\chi_d(q)=1\), depth
at least four and \(\lambda_q=b_1(x,-)\). Set \(L=0\) in the
[reference comparison](#the-first-difference-on-a-hyperplane).
The extra depth makes the argument work for every \(L\). By (1),
\[
 F_{q,1}=\ker b_1(x,-)=\langle x,u,v\rangle,\qquad
 b_{q,1}=0,\qquad F_{q,2}=F_{q,1}.
\]
In this example even a **residual** prescription suffices. Lifts
of \(u,v\) in \(D_2\) localize in \(2L_{q,2}\). The image of
\(y\in D_1\) under coefficient inclusion into \(D_2\) generates
that local subgroup. Indeed on unramified coinvariants the
inclusion is multiplication by two in compatible cyclic coordinates.
Adding this class as needed makes each lift strict without changing
its reduction.

A strict lift belongs to both Selmer groups. The cochain comparison
in (1) therefore gives \(b_{q,2}(u,v)=1\), even though (1) does
not identify the two groups at this step. With \(a=b_{q,2}(x,u)\)
and \(b=b_{q,2}(x,v)\) we get
\[
 [b_{q,2}]_{x,u,v}=
 \begin{pmatrix}0&a&b\\a&0&1\\b&1&0\end{pmatrix},
 \qquad F_{q,3}=\langle x+b u+a v\rangle .
\]
This line persists. Interchange \(x,y\) for the other short
direction and use (1) at \(j=2\) for the two long directions.
For a larger gap (at sufficient depth) the image of \(L_{q,j}\) in \(L_{q,k}\) is
\(2^{k-j}L_{q,k}\), so residual vanishing alone need not allow
this correction by a class of order \(2^j\).

There is a fixed-prime test on this slice. Take four distinct
primes of plus depth at least four, in \(\mathcal D_Q^+\) with
a separate depth-two reference prime dividing \(d\). Conditional
on the elliptic type and rank above, \(L=0\) has limiting
probability \(2^{-6}\) by the [localization law](#prescribing-the-localizations).
Given also \(L=0\), require the first two rows to be a basis
of the annihilator of \(F_2\) and the last two to restrict to
a basis of \(F_2^*\). The limiting probability is
\[
                       \frac6{16^2}\frac6{4^2}=\frac9{1024}.
\]
Indeed the first two lines then project to a basis modulo \(F_2\)
by \(b_1\), and the last two span \(F_2\) by \(b_2\). This is
a sufficient event. Repeating the test would keep the same \(L\).

## Choosing a prime for a fixed twist

**Lemma (Localization at the individual precisions).**
Fix \(d\) odd fundamental and prime to 431, and an integer \(H\ge1\).
Take
\(t_i\in D_{h_i}\), \(1\le h_i\le H\), with independent reductions
\(s_i=2^{h_i-1}t_i\in S\). For any selected index \(i_0\) there
is a positive-density set of primes \(q\in\mathcal Q\) with
\(\chi_d(q)=1,\ a_q^*\ge H+2\) such that
\[
 \lambda_q(s_{i_0})=1,\qquad
 \operatorname{loc}_q(t_i)=0\quad(i\ne i_0).                     \tag{P}
\]
The zeros are in cohomology at precision \(h_i\).

**Proof.** [Mazur–Rubin, Lemma 3.5](https://arxiv.org/pdf/0904.3709#page=9)
prescribes residual evaluations for full \(S_3\) image while retaining
the action on the residual and abelian fields. Here we must retain
a particular nonabelian extension and lift all evaluations together.

Take a finite Galois extension \(N/\mathbb Q\) containing
\(\mathbb Q(E[2^{H+2}])\) on which membership in \(\mathcal Q\)
is decided by Frobenius. It can be taken unramified outside
\(2,431,\infty\). Indeed, adjoin the normal closure of the cubic
ray field modulo squares of modulus \(8\mathfrak r\mathfrak s\infty\)
in [the ray count](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/01-method/prime-level.tex)
at \(431\), where \(431\mathcal O_K=\mathfrak r^2\mathfrak s\)
in \(K=\mathbb Q[y]/(y^3-y-8)\). The unique degree-one prime in
the transposition case reads the normalized residues. One may
also adjoin the conjugates of \(\sqrt{6y-13}\) to read eligibility
at the degree-two prime. The unit \(6y-13\) adds no odd ramification
over the cubic, whose discriminant is \(-431\). The division field
is unramified at odd primes of good reduction. The depth
inequality is \(\det(1-\operatorname{Frob}_q)=0\bmod 2^{H+2}\)
on the untwisted lattice. Theorem I.2.6.1 gives a nonempty
Frobenius set in \(N\).

The key point specific to this curve is
\[
              S\longrightarrow\operatorname{Hom}(G_N,U)
              \quad\text{is injective}.                         \tag{R}
\]
A class restricting to zero is unramified outside \(2,431,\infty\),
so it satisfies the **untwisted** conditions at all other primes,
including those dividing \(d\). At two the twist is unramified
and the good models have canonically identified finite flat
two-torsion. The twisting automorphism \([-1]\) is the identity
on that group scheme, so this follows by unramified descent.
The Kummer images agree by
[Česnavičius, Proposition 2.5(d)](sources/cesnavicius-selmer-flat-1301.4724v4.pdf).
At 431 both conditions are unramified. Indeed primitive transvection
inertia fixes exactly a divisible line on the divisible module,
unchanged by an unramified twist. Halve invariants on that line
to see the connecting classes are unramified. Both the Kummer and
unramified spaces are lines, since the residual inertia invariants
are a line fixed by Frobenius. At infinity \(H^1=0\). Thus the
kernel lies in \(\operatorname{Sel}_2(E/\mathbb Q)=0\). For this
last equality see [Theorem F and the fixed level check](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/connected-lines.tex).
The cubic has class number one, its unit \(13-6y\) gives the
global line \(P_1\), and the connected line of \(E\) is \(P_2\)
in the dyadic ordering \(24,13,27\bmod32\).

Put \(M=N(\sqrt d)\). If \(d\ne1\), some odd prime dividing
\(d\) ramifies in the quadratic field and is unramified in \(N\).
Hence we can keep an allowed Frobenius on \(N\) and impose trivial
action on \(\sqrt d\). For \(d=1\) this condition is automatic.
Also (R) stays injective on restriction to \(G_M\). A nonzero
restriction on \(G_N\) has image all of \(U\) by equivariance and
simplicity, so cannot factor through a quotient of order at most two.

Represent the \(t_i\) by cocycles \(c_i\). On \(G_M\) their tuple
is a homomorphism to
\[
                       P=\bigoplus_i E^{(d)}[2^{h_i}] .
\]
Here \(G_M\) acts trivially on every summand. Conjugation of the
argument acts on the tuple by the given Galois action on \(P\),
by the cocycle identity. For a list of length \(m\) its image
modulo \(2P\) is all of \(U^m\).
Indeed this is the simultaneous restriction of the \(s_i\).
A proper submodule of the direct sum of simple copies would be
annihilated by a nonzero binary row, since
\(\operatorname{End}_{S_3}U=\mathbb F_2\). This contradicts
independence and (R). The image is therefore all of \(P\), since
the quotient by the image is a finite two-group equal to twice itself.

Lift the chosen element of \(\operatorname{Gal}(M/\mathbb Q)\)
to \(g\). Left multiplication by \(\tau\in G_M\) adds the arbitrary
tuple \((c_i(\tau))_i\) to \((c_i(g))_i\). Make all entries zero
except the selected one, whose reduction we take outside
\((g-1)U\). Apply [Chebotarev](sources/lenstra-chebotarev-density-notes.pdf#page=3)
to the finite Galois quotient recording
the action on \(M\) and all cocycles (the homomorphism into the
semidirect product). Away from the finite bad set, localization
is evaluation modulo Frobenius minus one. Conjugation transports
the coinvariants isomorphically and adds only coboundaries.
Thus the whole conjugacy class gives (P), with positive natural density. ∎

## Following the line through all later pairings

**Lemma (Survival through the higher blocks).**
Fix a twist of the rank and type in the theorem, with \(B\ne0\).
Let \(x\in F_j\setminus F_{j+1}\). Suppose \(\chi_d(q)=1\),
\(q\in\mathcal Q\), \(a_q^*\ge H+2\) and
\(\lambda_q|_{F_j}=b_j(x,-)\). Assume that for \(j<k\le H\)
every element of \(F_k\) has a lift in \(D_k\) strict at \(q\).
Then for \(j<k\le H+1\)
\[
                 F_{q,k}=F_k\oplus\langle r_k\rangle,\qquad
                 r_k\equiv x\pmod{F_{j+1}}.                    \tag{S}
\]
The line at \(H+1\) persists indefinitely.

**Proof.** Rank zero and the given finite group identify the
elliptic infinite Selmer group with \(X\). Hence
\(\dim F_k=n_k\) and \(F_{H+1}=0\). By parity and the sign
formula the twist has positive sign, as required in (1).
The row is nonzero. At \(j\), (1) gives the restriction of
\(b_j\) to \(x^\perp\) inside \(F_j\). Modulo \(F_{j+1}\) this
is a hyperplane in a symplectic space with radical generated by
the image of \(x\). Thus (S) starts with \(r_{j+1}=x\).

Suppose (S) holds at \(k\le H\). Strict lifts give
\(F_k\subset F_{q,k}\) and
\[
                        b_{q,k}|_{F_k}=b_k .
\]
Indeed for two vectors in \(F_k\) take a strict lift of the first
at precision \(k\) and the residual second vector. Both are common
Selmer classes. Use the same cochains in the sequence with kernel
\(U\) and middle term at precision \(k+1<a_q^*\), as in (1).
Away from \(q\) the local conditions at \(k+1\) match, and at
\(q\) lift the local coboundary to a coboundary. This compares
only the indicated restriction. We never need the full partner
group at \(k>j\) to be strict.

Crucially \(F_{k+1}\subset F_{q,k+1}=\operatorname{rad} b_{q,k}\)
by the **next** strict lifts (or \(F_{H+1}=0\)). Consequently
\(b_{q,k}(r_k,-)|_{F_k}\) vanishes on \(F_{k+1}\). There is a
unique \(w\) modulo \(F_{k+1}\) in \(F_k\) with
\[
                  b_k(w,-)=b_{q,k}(r_k,-)|_{F_k},
\]
by nondegeneracy on \(F_k/F_{k+1}\). This includes a zero-dimensional
quotient. Now \(r_{k+1}=r_k+w\) annihilates \(F_k\) and itself
by alternation. Together these span \(F_{q,k}\). The radical
inside \(F_k\) is exactly \(F_{k+1}\), proving (S) at the next
step. The correction belongs to \(F_{j+1}\), and every alternating
form on the final line is zero. ∎

*Proof for a fixed twist.* Choose lifts \(e_{j,l}\in F_j\) of
symplectic bases of \(F_j/F_{j+1}\) for all \(j\in I\), pairing
consecutive vectors. Their union is a basis of \(S\). Choose
\(t_{j,l}\in D_j\) reducing to \(e_{j,l}\). For each desired
\(x=e_{j,l}\) apply (P) to this entire list with the **mate of
\(x\)** as selected index. Take distinct primes, skipping any
finite forbidden list. On \(F_j\) the resulting row is \(b_j(x,-)\).
For \(k>j\) the vectors \(e_{h,i}\) with \(h\ge k\) span \(F_k\)
and their chosen lifts are strict. Reducing those lifts from
\(h\) to \(k\) preserves strictness and the residual vector. Hence
(S) gives one permanent line per partner, generated by
\(r_{j,l}\equiv e_{j,l}\pmod{F_{j+1}}\). Apply the
[common quotient construction](#one-inclusion-for-the-whole-group)
at the individual precisions \(j\). This proves the pointwise
claim without a distribution law for \(L\) or any transition
on a joint grid of raised forms.

## The first difference on a hyperplane

For the fixed-prime construction take a reference prime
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

*Proof for fixed primes.* Condition on \(\dim S=n\). In the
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
\(j\in I\). For this one-step test \(L=0\) fails whenever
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
\(r_{j,l}\), where \(r_{j,l}=e_{j,l}\) for the fixed-prime
construction and \(r_{j,l}\equiv e_{j,l}\pmod{F_{j+1}}\) for the
pointwise construction. Projection is by an idempotent on points modulo
\(2^j\), so the projected class is still an actual Kummer class.
By (1) its inverse transport is in \(D_j\). Write \(z_{j,l}\)
for its image in \(X[2^j]\). Reduction of division cocycles gives
\[
                   2^{j-1}z_{j,l}= r_{j,l}\in X[2]=S .
\]
The \(r_{j,l}\) form a basis by the filtration, since they give
the chosen bases on all successive quotients.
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

The equal-exponent estimate also gives a bound for a prescribed
finite list of trials. Split \(ns\) distinct primes of depth at
least \(j+2\) into \(s\) batches of size \(n\). Conditional on this
rank and type among odd \(d\) prime to 431, the limiting probability
that no batch has all \(\chi_d(q)=1\) and a basis of rows is at most
\[
                 \left(1-3^{-n}\prod_{i=1}^n(1-2^{-i})\right)^s .
\]
Indeed P11.1 gives the same elliptic probability on each fixed
local refinement. The signs therefore retain their independent
weights \(q/(2(q+1))\ge1/3\) for \(+1\), and the localization law
applies jointly to the union of batches with all positive signs.
This bound makes no uniformity assertion for growing lists.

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
2.15.4 or 2.17.3 on the path. The descent at 205 has been run
with both versions, seed one and default effort.

    python3 research/arithmetic/hecke-slice-profiles/replay/check_rank_zero_visibility.py

They check the five primes in the examples against the cubic
criteria of [Theorem I.2.6.1](../../results/hecke-algebras-and-arithmetic-at-2/volume-i/02-level-raising/newforms.tex),
the plane count, and the hyperplane radicals for every ordered
partition into consecutive blocks of up to six planes. The tests
include \(L=0\) failing the one-step test. They replay the descent,
common value and root tests at 205.

The higher-step checks use Python 3.12.3. They enumerate the four
choices of cross terms and the 576 successful row tuples out of
65,536 in the short example, then all
2,340 histories of cross terms on ordered partitions of one to four
later planes with an initial missing exponent. The negative control
on \(r,u,v,s,t\) pairs \(u,v\) and \(r,s\) only. Its restriction
to the last four coordinates has radical \(\langle s,t\rangle\),
but the full radical is just \(\langle t\rangle\). This illustrates
why the next strict lifts in (S) matter. These are binary checks,
without a specific mixed twist or a computation of partner points.
The [base descent](hecke-slice-profiles/replay/check_selmer_line.py)
uses the following separate command with PARI/GP 2.15.4.

    python3 research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py

For \(E\) it gives connected index two, global vector \(011\)
and strict dimension zero. No finite replay proves the prime
selection, lifting comparison or density laws.
