# Four-Selmer groups of quadratic twists detect eight-torsion

Theorem III.6.1 shows that two-Selmer ranks of common quadratic twists detect
the four-torsion module. This note proves the next step over \(\mathbb Q\).

- Let \(E,A\) be elliptic curves over \(\mathbb Q\) with
  \(\operatorname{Gal}(\mathbb Q(E[2])/\mathbb Q)=S_3\) and \(E[4]\simeq A[4]\).
  If \(E[8]\not\simeq A[8]\), there are common twists on which the two-Selmer
  dimensions stay within a bounded distance, \(\operatorname{Sel}_4(E^d)\) is
  free over \(\mathbb Z/4\) of arbitrarily large rank, and
  \(\operatorname{Sel}_4(A^d)\) has a bounded number of cyclic factors of
  order four.
- So, under the image hypothesis, \(E\) and \(A\) are 4-Selmer near-companions
  over \(\mathbb Q\) exactly when \(E[8]\simeq A[8]\), and the Mazur–Rubin
  near-companion conjecture holds at \(n=8\) over \(\mathbb Q\).
- The proof has two inputs. The difference of the two first Cassels–Tate
  pairings on a common twist is an explicit form read from the eight-division
  fields. Theorem G of Volume IV moves both pairings by the same functional,
  so one of them can be made zero while the difference stays fixed.
- The example is the curve of conductor 431 and the member \(t=0\) of
  Bruin–Fisher's family of 4-congruent curves. On the twist by
  \(17921\cdot114217\) the two 4-Selmer groups are \((\mathbb Z/4)^4\) and
  \((\mathbb Z/2)^4\).

The written proof is internal and has not been independently reviewed. One
literature search found no earlier result of this kind. That does not
establish novelty.

## Setting and notation

All curves are over \(\mathbb Q\). Let \(E\) have
\(\operatorname{Gal}(M/\mathbb Q)=S_3\) for \(M=\mathbb Q(E[2])\), and let
\(\varphi:E[4]\to A[4]\) be an isomorphism of Galois modules. Write
\(V=E[2]=A[2]\) and \(e\) for the Weil pairing on \(V\), written additively.
It is the only nonzero alternating form on \(V\), so \(\varphi\) preserves it.
For a squarefree integer \(d\) the twists \(E^d,A^d\) have the same marked
\(V\), and \(\varphi\) identifies \(E^d[4]\) with \(A^d[4]\). Call this module
\(M_4\). Neither curve has a rational point of order two on any twist.

Inside \(H^1(\mathbb Q,V)\) write \(S_E(d),S_A(d)\) for the 2-Selmer spaces and
\(s_E(d),s_A(d)\) for their dimensions. Write \(b_E,b_A\) for the first
Cassels–Tate pairings on them, with values in \(\mathbb F_2\). They are
alternating, and the radical of \(b_E\) is the image of
\(\operatorname{Sel}_4(E^d)\) under multiplication by two. So for radical
dimension \(a\),
\[
 \operatorname{Sel}_4(E^d)\simeq(\mathbb Z/4)^{a}\oplus(\mathbb Z/2)^{s_E(d)-a}.
\]
These facts are recalled in the
[lifting rule of Volume IV](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex),
from [Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5).

Let \(\Sigma_0\) consist of \(2,\infty\) and the bad primes of both curves.
Below \(\Sigma\) is any finite set of places containing \(\Sigma_0\).

**The eight-division cocycle.** Choose bases of \(E[8]\) and \(A[8]\) over
\(\mathbb Z/8\) whose doubles correspond under \(\varphi\). The two matrix
representations then agree modulo four. Put
\[
 Z(g)=\frac{\rho_A(g)\rho_E(g)^{-1}-1}{4}\bmod 2\ \in\operatorname{End}V .
\]
A common quadratic twist does not change \(Z\).

**Lemma (The cocycle of an eight-torsion difference).**
\(Z\) is a cocycle for the conjugation action, with trace zero. If
\(E[8]\not\simeq A[8]\), its restriction to \(G_M\) is a nonzero homomorphism,
and its image contains an invertible matrix \(D\).

*Proof.* The cocycle identity follows from
\(\rho_A=(1+4Z)\rho_E\). Both determinants are the cyclotomic character, so
\(1+4\operatorname{tr}Z\equiv1\bmod 8\). If \(Z\) were the coboundary of
\(B\), conjugating by \(1+4B\) would give \(E[8]\simeq A[8]\). The proof of
[Theorem III.6.1](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/retention.tex)
shows \(H^1(S_3,\operatorname{End}V)=0\). By inflation and restriction,
\(Z\) is nonzero on \(G_M\), where it is a homomorphism. Its image \(W\) is a
nonzero additive group of trace-zero matrices, stable under conjugation. The
trace-zero matrices are \(0\), \(1\), three involutions and three nilpotent
matrices \(N_1,N_2,N_3\), and the involutions are \(1+N_i\). Since
\(N_1+N_2=1+N_3\), a group \(W\) containing a nilpotent matrix contains an
involution. Hence \(W\) contains \(1\) or an involution. \(\square\)

## The difference of the two pairings

**Proposition (Difference of the first pairings).**
Let \(d\) be squarefree and prime to \(\Sigma\). Suppose every prime dividing
\(d\) either splits completely in \(M\) or has three-cycle Frobenius there.
Let \(\mathcal P\) be the set of those that split completely. Let
\(x,y\in S_E(d)\cap S_A(d)\) have zero restriction at every place of
\(\Sigma\). For
\(p\in\mathcal P\) let \(n_{x,p}\in V\) be the value of \(x\) on a generator of
tame inertia at \(p\), and \(\sigma_p\) a Frobenius element. Then
\[
 b_E(x,y)+b_A(x,y)=\sum_{p\in\mathcal P}e\big(Z(\sigma_p)\,n_{x,p},\,n_{y,p}\big).
\]

*Proof.* Use the sequence \(0\to V\to M_4\to V\to0\), which is the same for
the two curves, with the two systems of local Kummer conditions. In
[Morgan–Smith, Definition 3.2](https://arxiv.org/pdf/2103.08530v3)
the pairing of \(x\) with \(y\) is computed from a global cochain lifting
\(x\) to \(M_4\), a global correction cochain, and at each place \(v\) a local
cocycle \(\xi_v\) lifting \(x_v\) inside the Kummer condition of level four.
Take the same global cochains for both curves. Then
\[
 b_E(x,y)+b_A(x,y)=\sum_v\big\langle \xi^A_v-\xi^E_v,\ y_v\big\rangle_v ,
\]
where the difference of the two local lifts is a class in \(H^1(\mathbb Q_v,V)\)
modulo the image of points of order two, and the pairing is local Tate duality.
This is the argument of
[Section III.5, "A form visible before the higher lifts"](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/companionship.tex).
The local terms are as follows.

- At \(v\in\Sigma\) the term is zero because \(y_v=0\).
- At a good prime not dividing \(d\), both lifts are unramified and so is
  \(y_v\). The term is zero.
- At a prime \(p\mid d\) with three-cycle Frobenius,
  \(H^1(\mathbb Q_p,V)=0\). The term is zero.
- At \(p\in\mathcal P\), inertia acts on the twisted torsion by \(-1\), so
  the local 2-primary torsion is \(V\). The class \(x_p\) is the Kummer class
  of the point \(P=n_{x,p}\), as in formula (N1) of Theorem III.6.1. Its
  lift of level four is the class of \(g\mapsto\chi(g)\rho_8(g)R-R\) for any
  \(R\) with \(4R=P\). Take \(R\) with the same coordinates on the two
  curves. The difference of the two cocycles is
  \(\chi(g)\,4Z(g)\rho_E(g)R=Z(g)\bar\rho(g)P\). It vanishes on inertia,
  because both eight-division representations are unramified at \(p\). At
  \(\sigma_p\) it is \(Z(\sigma_p)P\). The Tate pairing of this unramified
  class with \(y_p\) is \(e(Z(\sigma_p)n_{x,p},n_{y,p})\). \(\square\)

The sum on the right is symmetric because \(Z\) has trace zero:
\(e(Zu,w)+e(u,Zw)=\operatorname{tr}(Z)\,e(u,w)\).

## Unbounded discrepancy

**Theorem (Four-Selmer groups detect eight-torsion).**
Let \(E,A\) be elliptic curves over \(\mathbb Q\) with
\(\operatorname{Gal}(\mathbb Q(E[2])/\mathbb Q)=S_3\), \(E[4]\simeq A[4]\) and
\(E[8]\not\simeq A[8]\) as Galois modules. There is a constant \(c\),
depending only on \(E\) and \(A\), such that for every \(m\ge1\) infinitely
many squarefree \(d\) satisfy

1. \(2m-c\le s_E(d),\,s_A(d)\le 2m+c\);
2. \(\operatorname{Sel}_4(E^d/\mathbb Q)\simeq(\mathbb Z/4)^{s_E(d)}\);
3. \(\operatorname{Sel}_4(A^d/\mathbb Q)\) has at most \(c\) cyclic factors of
   order four.

The same holds with \(E\) and \(A\) interchanged.

*Proof.* Fix the invertible matrix \(D\) of the lemma.

*Step 1: the base twist.* Run the construction in the proof of
[Theorem III.6.1](../../results/hecke-algebras-and-arithmetic-at-2/volume-iii/retention.tex),
paragraphs "Two choices of primes" and "Proof of the separation", with
\(K=\mathbb Q\) and one change. That construction first enlarges
\(\Sigma_0\) by finitely many good primes until no nonzero class unramified
outside the set vanishes at all its places. Call the enlarged set
\(\Sigma\). It depends only on the two curves. There the \(m\) fresh primes
\(p_1,\dots,p_m\), split in \(M\), are chosen with a prescribed value of the
four-division cocycle \(c\). Here \(c=0\), and we prescribe
\(Z(\sigma_{p_i})=D\) instead. The Chebotarev step goes through. Start with an
element of \(G_M\) with \(Z=D\). The corrections are products of conjugates of
inertia elements at the earlier primes. Both eight-division representations
are unramified there, so \(Z\) vanishes on these elements, and \(Z\) is a
homomorphism on \(G_M\). The corrections therefore do not change \(Z\).

The construction gives a squarefree \(d_0\), a square at \(\Sigma\), divisible
by the \(p_i\) and one further prime \(r\) with three-cycle Frobenius, and a
space \(X\subset H^1(\mathbb Q,V)\) with these properties.

- The inertia values at the \(p_i\) give an isomorphism \(X\to V^m\).
- Each class of \(X\) satisfies the Kummer condition of \(E^{d_0}\) at every
  \(p_i\), is unramified outside \(\Sigma\cup\{p_i\}\), and lies in a fixed
  space at \(\Sigma\).

Formula (N1) of Theorem III.6.1 describes the Kummer condition at \(p_i\)
through the four-division representation and the local twist. These agree for
the two curves, so each class of \(X\) also satisfies the Kummer condition of
\(A^{d_0}\) at every \(p_i\). At \(r\) the local cohomology vanishes.

Let \(X_0\subseteq X\) be the classes with zero restriction at every place of
\(\Sigma\). Its codimension in \(X\) is at most
\(c_1=\sum_{v\in\Sigma}\dim H^1(\mathbb Q_v,V)\), and
\(X_0\subseteq S_E(d_0)\cap S_A(d_0)\). A class of either Selmer space is
unramified outside \(\Sigma\cup\{p_i\}\), so both spaces have dimension at
most \(2m+c_1+c_2\), where \(c_2\) is the dimension of the classes unramified
outside \(\Sigma\).

*Step 2: the difference has large rank.* By the proposition, on \(X_0\),
\[
 b_E+b_A=\Lambda,\qquad
 \Lambda(x,y)=\sum_{i=1}^m e\big(D\,n_{x,p_i},n_{y,p_i}\big).
\]
On \(X\simeq V^m\) the form \(\Lambda\) is an orthogonal sum of \(m\)
nondegenerate planes, since \(D\) is invertible. Restriction to a subspace of
codimension at most \(c_1\) lowers the rank by at most \(2c_1\). So
\(\Lambda\) has rank at least \(2m-2c_1\) on \(X_0\).

*Step 3: making one pairing zero.* Apply
[Theorem G of Volume IV](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex)
to the two curves \(E^{d_0},A^{d_0}\), with their common marked \(V\). Their
set of bad places is \(\Sigma'=\Sigma_0\cup\{p_1,\dots,p_m,r\}\). For every
admissible \(q\)
(a positive squarefree product of three-cycle primes outside \(\Sigma'\),
locally a square at \(\Sigma'\)) the two Selmer spaces are unchanged, and the
pairings on the twists by \(d_0q\) are
\[
 b_E+\xi|_{\wedge^2S_E},\qquad b_A+\xi|_{\wedge^2S_A}
\]
for one functional \(\xi\) on \(\wedge^2S_E+\wedge^2S_A\). Every \(\xi\)
occurs, each with the same positive density among admissible primes. Choose
\(\xi\) restricting to \(b_E\) on \(\wedge^2S_E\). Infinitely many admissible
primes \(q\) realise it. For \(d=d_0q\):

- the pairing of \(E^d\) is zero, so
  \(\operatorname{Sel}_4(E^d)\simeq(\mathbb Z/4)^{s_E(d)}\);
- on \(X_0\subseteq S_E\cap S_A\) the pairing of \(A^d\) is
  \(b_A+b_E=\Lambda\), of rank at least \(2m-2c_1\). Its radical on
  \(S_A(d)\) has dimension at most
  \(s_A(d)-(2m-2c_1)\le 3c_1+c_2\).

Take \(c=3c_1+c_2\). Interchanging the roles of \(b_E\) and \(b_A\) in the
choice of \(\xi\) gives the last assertion. \(\square\)

The proof does not use the proposition after the twist by \(q\): Theorem G
alone shows that \(b_E+b_A\) is unchanged on \(S_E\cap S_A\).

**Corollary (Four-Selmer near-companions over the rationals).**
Let \(E,A\) be elliptic curves over \(\mathbb Q\), one of them with
\(S_3\) image on its two-torsion.

1. \(E\) and \(A\) are 4-Selmer near-companions over \(\mathbb Q\) if and
   only if \(E[8]\simeq A[8]\).
2. If \(8\mid n\) and \(E,A\) are \(n\)-Selmer near-companions over
   \(\mathbb Q\), then \(E[8]\simeq A[8]\). In particular
   [Mazur–Rubin, Conjecture 7.15](https://arxiv.org/pdf/1203.0620#page=17)
   holds at \(n=8\) over \(\mathbb Q\) under the image hypothesis.

Near-companions are in the sense of
[Mazur–Rubin, Definition 7.12](https://arxiv.org/pdf/1203.0620#page=16).

*Proof.* For a finite abelian group \(G\) let \(u(G)\) be the number of
cyclic factors of order at least four, which is the 2-rank of \(2G\). A
homomorphism \(f:G\to H\) with kernel and cokernel of order at most \(C\)
induces \(2G\to2H\) with kernel of order at most \(C\). Its cokernel is a
quotient of \(H/f(G)\) through \(h\mapsto2h\), so it has order at most \(C\).
By the rank estimate in the proof of Corollary III.6.2, \(u(G)\) and \(u(H)\)
differ by at most \(4\log_2C\).

Suppose \(4\mid n\) and the curves are \(n\)-Selmer near-companions.
Corollary III.6.2 gives \(E[4]\simeq A[4]\), so both have \(S_3\) image. As in
that proof the 2-primary part of \(\operatorname{Sel}_n\) is
\(\operatorname{Sel}_{2^k}\) with \(2^k\,\|\,n\). No twist has a rational
point of order two, so \(\operatorname{Sel}_4\) is the subgroup of
\(\operatorname{Sel}_{2^k}\) killed by four, by the lifting rule of Volume IV.
Hence \(u(\operatorname{Sel}_n(B))\) is the number of cyclic factors of order
four of \(\operatorname{Sel}_4(B)\) for every twist \(B\), when \(k\ge2\). If
\(E[8]\not\simeq A[8]\), the theorem makes the difference of these numbers
at least \(2m-2c\) for every \(m\), a contradiction. This proves (2) and the
forward direction of (1). The converse in (1) is
[Mazur–Rubin, Theorem 7.13](https://arxiv.org/pdf/1203.0620#page=16), as
noted after Corollary III.6.2. \(\square\)

Part (1) closes, over \(\mathbb Q\), the gap between the necessary and the
sufficient condition at \(n=4\) recorded after Corollary III.6.2.

## The pair at 431

**Computation (A 4-congruent pair at 431 and its common twists).**

By [Bruin–Fisher, Lemma 6.1](https://arxiv.org/pdf/1701.07528), the elliptic
curves directly 4-congruent to \(E:y^2=f(x)=x^3+ax+b\) are
\[
 E_t:\ y^2=-f(t)\,(x-\gamma(t))\,f(x),\qquad
 \gamma(x)=\frac{x^4-2ax^2-8bx+a^2}{4(x^3+ax+b)},
\]
with base point \((\gamma(t),0)\), for \(t\) not a root of the 4-division
polynomial \(d(t)\). Take \(E:y^2=x^3-139x-634\), which is the curve
\([1,-1,1,-9,-8]\) of conductor 431. At \(t=0\),
\(\gamma(0)=-19321/2536\), \(-f(0)=634\) and \(d(0)=-530029\ne0\), so
\[
 E_0:\ y^2=\tfrac14\,(2536x+19321)(x^3-139x-634).
\]
The script computes its Jacobian from the invariants of the quartic:
\[
 A=[1,1,1,-7139512,-280704426840],\qquad
 \text{conductor }228442499=61\cdot431\cdot8689 .
\]
The reduction of \(A\) is of type \(I_4\) at 61 and 8689 and \(I_1\) at 431.
Then \(\#E(\mathbb F_7)=6\) and \(\#A(\mathbb F_7)=10\), so the traces at 7
differ modulo 8 and \(E[8]\not\simeq A[8]\). As a check on the lemma, the
traces agree modulo 4 at all 2258 good primes below 20000. They differ modulo
8 at 957 of them. At 19 the traces are 7 and 3. They are odd and differ by
exactly 4, so the Cayley–Hamilton computation of Section III.5 gives
\(Z(g^3)=1\) for a Frobenius element \(g\) at 19. For this pair the matrix
\(D\) of the lemma can be taken to be the identity.

Rows below are \([s_E,\operatorname{rank}b_E,s_A,\operatorname{rank}b_A]\),
from PARI's `ellrank`. All twisting primes are \(1\bmod8\) and squares modulo
61, 431 and 8689. A *split* prime splits completely in
\(\mathbb Q(E[2])\), the field of \(x^3-x-8\). A *three-cycle* prime is inert
there. Two predictions were fixed before the corresponding runs.

- **P1.** Let \(p\) be a split prime with \(s_E=s_A=2\), and \(q\) a
  three-cycle prime that is a square modulo \(p\). Whether the two ranks
  agree on the twist by \(pq\) depends only on \(p\), and both values of
  \(\operatorname{rank}b_E\) occur. This is Theorem G on a common plane.
- **P2.** Let \(d_0\) be a product of two split primes of the kind "differ"
  with \(s_E=s_A=4\). On twists by \(d_0q\), whenever one rank is 0 the other
  is 4. This is the proposition: the difference form has rank 4.

Results:

- Of the 25 split primes below 22000, ten have \(s_E=s_A=2\). On their twists
  by ten three-cycle primes each, P1 holds in all 100 cases. Four primes
  (3457, 6353, 17921, 18913) are of the kind "differ" and six of the kind
  "agree".
- For P2 the script uses four bases \(d_0\) with \(s_E=s_A=4\), each a
  product of two primes of the kind "differ", and 190 twists \(d_0q\). Five
  of these twists have a zero pairing, and in all five the other rank is 4.
  The first base, \(d_0=17921\cdot114217=2046882857\), already has row
  \([4,0,4,4]\):
  \[
   \operatorname{Sel}_4(E^{d_0})\simeq(\mathbb Z/4)^4,\qquad
   \operatorname{Sel}_4(A^{d_0})\simeq(\mathbb Z/2)^4 ,
  \]
  and \(A^{d_0}\) has rank zero with
  \(\mathrm{Sha}(A^{d_0})[2^\infty]\simeq(\mathbb Z/2)^4\). The opposite
  pattern \([4,4,4,0]\) occurs at \(35521\cdot115793\cdot115561\).

Exact counts are in the output file. The ranks of the pairings are computed
by PARI. The computation does not evaluate \(Z\) at any Frobenius element, so
it tests the theorem's two consequences P1 and P2 and not the local formula
term by term. It is a finite computation and has not been independently
replayed.

Script: [eight_torsion_four_selmer.gp](hecke-slice-profiles/replay/eight_torsion_four_selmer.gp).
Output: [eight_torsion_four_selmer.txt](hecke-slice-profiles/data/eight_torsion_four_selmer.txt).

## Number fields and higher powers

The [two-power near-companion theorem](HECKE_TWO_POWER_SELMER_NEAR_COMPANIONS.md)
gives the number-field extension for full \(S_3\) image. At \(k=2\)
Morgan's construction kills the first form on one curve while all
new ramification has three-cycle Frobenius. At higher steps the
comparison uses common Selmer lifts one level below the target.
The general proof is internal and awaits independent review.

## What remains open

- **Without the image hypothesis.** The proof here uses \(S_3\) image
  through \(H^1(S_3,\operatorname{End}V)=0\) and through Theorem G.
- **Odd primes.** Nothing here concerns the conjecture at odd \(n\).
