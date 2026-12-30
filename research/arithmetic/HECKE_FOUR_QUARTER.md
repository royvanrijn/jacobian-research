# A quarter law for two moving primes at 431

For the twist by $-13\cdot137\cdot p q$, the second Cassels–Tate
pairing stops the lifting process on one quarter of the admissible
pairs in a dyadic box. The proof uses the [comparison graph](HECKE_FIXED_FOUR.md)
only on **two edges with a common vertex**. Their signed product
detects cancellation between the two leaves. Their unsigned product
controls how often each vertex is compared. Both estimates therefore
use fields involving at most three choices of $p$, irrespective of
the size of the box.

## 1. Statement

Write $E_D=[1,-1,1,-9,-8]^{(D)}$ over $\mathbb Q$ and
$\mathcal P_i=\{v\text{ prime}:v\equiv i\pmod4,\ (v/431)=-1\}$.
Use the [Selmer graph](HECKE_RADO_VALUES.md#why-half-of-all-primes-work)
on $\mathcal P_1\cup\mathcal P_3$. Its edge $A_{uv}=1$ means
$\operatorname{Sel}_2(E_{u^*v^*})=0$, where $v^*=\big(\frac{-1}{v}\big)v$.
Fix distinct nonadjacent $a,b\in\mathcal P_1$. Put
\[
 \begin{aligned}
 P&=\{p\in\mathcal P_1\setminus\{a,b\}: A_{ap}=A_{bp}=0\},\\
 Q&=\{q\in\mathcal P_3:A_{aq}=A_{bq}=0\},\\
 \mathcal A_X&=\{(p,q)\in P\times Q:p,q\in[X,2X],\ A_{pq}=1\}.
 \end{aligned}
\]
Thus the induced graph has exactly the edge $pq$. The residue
classes distinguish the two primes. Let $M$ count all primes in
$[X,2X]$ and let $\mathcal B_X$ be the pairs in $\mathcal A_X$ with
\[
     \operatorname{Sha}(E_{-abpq}/\mathbb Q)[2^\infty]
                     \simeq (\mathbb Z/4\mathbb Z)^2 .
\]

**Theorem 1 (two moving primes).**
For fixed $a,b$ as above, including $13,137$, there is $c>0$ such that
\[
 \frac{|\mathcal A_X|}{M^2}=\frac1{512}+O(e^{-c\sqrt{\log X}}),
 \qquad
 \frac{|\mathcal B_X|}{|\mathcal A_X|}
                     =\frac14+O(e^{-c\sqrt{\log X}}).             \tag{1}
\]
In fact for each fixed $0<\delta<1$, outside $O_\delta(X^\delta)$
primes $p\in P\cap[X,2X]$, the row at $p$ has size
$M(1/32+O_\delta(e^{-c_\delta\sqrt{\log X}}))$ and the proportion
in that row belonging to $\mathcal B_X$ is
$1/4+O_\delta(e^{-c_\delta\sqrt{\log X}})$ for some $c_\delta>0$.
Constants may depend on $a,b$.

Every pair in $\mathcal B_X$ gives rank zero. The proportions that stop
at the first form, stop at the second form or survive both tend to
$1/2,1/4,1/4$, respectively.
This agrees with two steps started in dimension two in
[Smith, Theorem 1.5](https://arxiv.org/pdf/2207.05674#page=4).
That theorem averages over nonzero integer twists ordered by absolute
value. Its limit gives no relative error for these boxes. Here the
third prime moves with the box. The [individual quarter law](HECKE_FOUR_SPIN.md)
at $p=181$ still depends on the [short character sum conjecture
of Koymans and Milovic](https://arxiv.org/pdf/1809.09597#page=7).

**The fixed nonedge.** Both $13$ and $137$ are $1\bmod4$ and
nonsquares modulo $431$. For a direct check use the
[cubic descent](HECKE_PRIME_PAIRING.md#the-plane-from-two-rational-points)
in $\mathbb Q(t)$, $t^3-t-8=0$. The marked class at $13$ is
represented by $z=13(7-t-t^2)$. Indeed $7-t-t^2$ has norm $13$,
so $z$ has odd valuation only at the quadratic prime above $13$.
At the dyadic root $t\equiv13\bmod32$ it is $1\bmod4$.
These properties identify the class. The actual marked class has
those parities by ramification and square norm, and their quotient
has even valuations everywhere and passes the dyadic test, hence
is trivial by the class number and unit calculation in the descent.
At the linear prime above $137$, $t\equiv-13$ and
$z\equiv118\equiv23^2$. The other component has square residue
norm since $N(z)=13^4$, so is square as well by the finite field
norm criterion. Thus the localization vanishes, as required.

## 2. What the comparisons measure

Let $x=a_a,y=a_b$ be the two marked classes. In general $a_v$ is
the nonzero class of the singleton twist, viewed in
$H^1(\mathbb Q,E_1[2])$. Its unramified localization at another
vertex $w$ has bit $A_{vw}$. On an admissible pair the graph
kernel gives precisely $S=\langle x,y\rangle$ as the two-Selmer
space. Write $B_D,B_D^{(2)}$ for the first form and the second
form on its radical. By the
[lifting rule](HECKE_SHA_PROGRAMMING.md#1-from-a-graph-kernel-to-an-exact-group),
membership in $\mathcal B_X$ is equivalent to
\[
       B_{-abpq}(x,y)=0,\qquad B_{-abpq}^{(2)}(x,y)=1.             \tag{2}
\]
Indeed these alternating forms give successive dimensions $2,2,0$
for the images of two-, four- and eight-Selmer in two-Selmer.
Rational points survive every step, and there is no rational
two-torsion. Hence the rank is zero and there are exactly two
cyclic factors of order four and no others. Conversely the specified
group exhausts both dimensions in the Kummer sequence and gives
these images. This uses no finiteness assumption on $\operatorname{Sha}$.

Use the labels
\[
  \tau_p=B_{abp}(x,y),\qquad
  \theta(q)=B_{-abq}(x,y)+B_{ab}(x,y).
\]
Let $P_\tau,Q_\tau$ denote the corresponding level sets in $P,Q$.
By [the first-form identity (3)](HECKE_FIXED_FOUR.md#2-first-forms-on-overlapping-rows)
the first form vanishes exactly when the labels agree.
Each of the four sets has prime density $1/32$. Indeed the residue
conditions cost a factor $1/4$, the two missing edges another
$1/4$ by the row law, and the label $1/2$ by
[the first pairing in a row, Lemma 8.2](../../unpublished/universal-binary-codes/main.tex).
For either label on $Q$, incidence $I_p(q)=A_{pq}$ with any fixed
list of distinct third primes consists of independent fair bits.
The row law gives the incidences and the single-plane assertion
of Lemma 8.2 keeps the label fair on each such row.

Fix $\tau$. For $q\in Q_\tau$ and $p\in P_\tau$ put
\[
  f_p(q)=
  \begin{cases}
  (-1)^{B_{-abpq}^{(2)}(x,y)},&I_p=1,\\
  0,&I_p=0 .
  \end{cases}
\]
For each unordered pair $p,t$ fix an ordering and the old lifts in
[Lemma 2 of the comparison argument](HECKE_FIXED_FOUR.md#3-comparing-two-third-primes)
once, independently of any further vertices. Recall the test when
$I_p=I_t=1$. Over $K=\mathbb Q(\sqrt{pt})$ the two twists become
isomorphic. On the Weil restriction of $(E_{-abpq})_K$ write $C$
for the first form and $\Delta,\pi$ for diagonal and sum on the two
geometric coordinates of its two-torsion. The lemma gives lifts
$Z_x,Z_y$ of $x,y$ through $\pi$, locally zero at $q$. Put
\[
  r=\Delta(a_p+a_t),\quad D_{pt}=(C(Z_x,r),C(Z_y,r)),\quad H_{pt}=C(Z_x,Z_y).
\]
The sum and difference isogeny gives orthogonal lifts for which
the pairing is the sum of the two second bits. When $D_{pt}=0$,
the differences from those lifts lie in the totally isotropic
space $\ker\pi\cap r^\perp$ on this Selmer group, by the lemma.
Thus $H_{pt}$ gives the same sum. Define symmetric arrays
\[
  e_{pt}=I_p I_t\,\mathbf1_{D_{pt}=0},\qquad
  h_{pt}=e_{pt}(-1)^{H_{pt}}=e_{pt}f_p f_t .                    \tag{3}
\]
Set both entries to zero on the diagonal or when either endpoint
is absent. We use $e,h,I$ as Frobenius tests. We never need a
Frobenius description of $f_p$ itself.

Let $\mathbb E_*$ denote the uniform finite Galois group average
conditioned on $Q_\tau$ for a fixed list. For distinct $p,t,u$,
\[
  \mathbb E_* I_p=\tfrac12,\quad
  \mathbb E_* e_{pt}=\tfrac1{16},\quad
  \mathbb E_* e_{pt}e_{pu}=\tfrac1{128},\quad
  \mathbb E_* h_{pt}h_{pu}=0 .                                  \tag{4}
\]
In fact, given $I_p=1$, each leaf is present with probability $1/2$
and passes the test with probability $1/4$ given presence. The two
tests are independent on this star by
[Lemma 3](HECKE_FIXED_FOUR.md#4-a-random-set-of-comparisons).
On the event of both edges the signed product equals $f_tf_u$.
The translation at the leaf $t$ preserves both tests and reverses
this product. These are counts of group elements, equivalently
natural prime densities with the list held fixed. No law for cycles
or for a single $f_p$ is needed.

## 3. Uniformity for up to three vertices

**Lemma 2 (uniform prime averages).**
Fix $0<\delta<1$. There are
a set $Z_X$ of $O_\delta(X^\delta)$ primes in $[X,2X]$ and
$\eta=\exp(-c_0\sqrt{\log X})$, $c_0>0$ depending on $a,b,\delta$,
with the following properties. Each $P_\tau,Q_\tau$ contains
$M(1/32+O(\eta))$ primes in the interval. For **every** list of at
most three distinct vertices from $P_\tau\cap[X,2X]$ outside $Z_X$,
(4) holds with error $O(\eta)$ when averaging over
$q\in Q_\tau\cap[X,2X]$. The estimate for $I_p$ holds on either
$Q$ label.

**Proof.** We first bound the fields needed for the tests. Let $J$
be the list, $S_0=\{2,431,a,b\}$ and $S_J=S_0\cup J$.
A common Galois extension $K_J/\mathbb Q$ can be taken of degree
at most a constant $d$ and unramified at finite primes outside $S_J$.
Here are the details that ensure neither bound depends on the
particular primes.

* The row tests use the module $V=E_1[2]$ and the old marked
  cocycles. For $p,t$ the comparison uses
  $W=V[\operatorname{Gal}(\mathbb Q(\sqrt{pt})/\mathbb Q)]$
  of binary dimension four. Before twisting by $-q$ the old
  lifts $X_0,Y_0$ belong to the two-Selmer group of the Weil
  restriction of $(E_{abp})_K$. To obtain $Z_x,Z_y$ one adds
  $\Delta a_p$ to each old lift with nonzero localization at $q$.
  All candidates and $r$ lie in this old Selmer group.
  Their cocycles are unramified outside $S_J$ by good
  reduction there. Action and cocycle values have bounded
  joint image by the cocycle law in the corresponding semidirect
  products. Vanishing of an unramified class at Frobenius $\sigma$
  is the test that its value belongs to $(\sigma-1)W$.
* For every candidate pair $U,V'$ used in the three entries of
  $(D,H)$ choose a primitive
  $d\gamma(g,h)=\langle U(g),gV'(h)\rangle$ for the additive
  Weil pairing. It exists by old Kummer isotropy and Brauer
  reciprocity. As in the
  [local comparison (5)–(6)](HECKE_SHA_PROGRAMMING.md#the-local-comparison),
  remove any extra odd inertia by subtracting quadratic characters
  of the corresponding primes. Indeed on such inertia the primitive
  is a character and the nontrivial binary character is unique.
  On the kernel of all actions and cocycles these primitives are
  homomorphisms to $\mathbb F_2$. Their joint kernel there is
  normal in the full group since inserting a kernel element on
  either side adds just its primitive value by the displayed
  coboundary equation. Thus adjoining these boundedly many bits
  still gives bounded degree, with the same ramification support.
* Refine the lift and row tests by $q\bmod8$ and just the
  Legendre symbols $(q/\ell)$ for odd $\ell\in S_J$.
  These use bounded degree even for $\ell\in J$. Two primes $q,q_0$
  in one cell have $qq_0$ locally square at all old places and
  at infinity. The selected inputs are locally zero at both new
  primes. For a pairing entry $c(q)$ on inputs $U,V'$ put
  \[
    \psi(\sigma)=\gamma(\sigma)+\langle P_0,V'(\sigma)\rangle,
                   \qquad (\sigma-1)P_0=U(\sigma).
  \]
  The local comparison shows that $\psi$ is well defined and
  conjugacy invariant here, and gives
  \[
    c(q)=\psi(\operatorname{Fr}_q)
           +\big(c(q_0)+\psi(\operatorname{Fr}_{q_0})\big).
  \]
  The parenthesis is constant on the cell. No field ramified at
  the reference prime or bound on its size is needed.
  Only nonempty cells need a reference prime.
  The labels themselves use the same construction with
  $x,y$ on $E_{ab}$ and only $S_0$, comparing two primes of
  the same residue type. This also supplies fixed fields for the
  four one-prime sets.

It follows that $|\operatorname{disc} K_J|\le X^B$ for a fixed
$B$. In fact a local different exponent at $\ell$ is at most
$e-1+e v_\ell(e)$ for ramification index $e$. Over the maximal
unramified subextension use the derivative of an Eisenstein
polynomial of a uniformizer. Its nonzero terms have distinct
valuations modulo $e$ and the leading term gives the bound.
Thus the contribution of the fixed primes is bounded, and the
at most three moving primes are tame for large $X$. The same
bounds apply to every subfield.

We now adapt [the estimate for growing pairings](HECKE_GROWING_PAIRINGS.md#the-saving-in-a-box).
Use [Lemke Oliver–Smith, Definition 1.8 and Theorem 1.9](https://arxiv.org/pdf/2405.08383#page=3)
over $\mathbb Q$. Choose $0<\epsilon<1$ with $2B\epsilon<\delta$.
Among **all** nontrivial Galois extensions of degree at most $d$
and absolute discriminant at most $X^B$, only $O(X^{2B\epsilon})$
are $\epsilon$-bad for faithful irreducible characters. Put in
$Z_X$ every prime in our interval dividing any of their discriminants.
Each discriminant contributes at most $B$ such primes. This is
one deletion for all lists, including all their subfields.

If $J$ avoids $Z_X$, every $\epsilon$-bad Galois subfield $L$ of
$K_J$ is unramified outside $S_0$ at finite places. Its discriminant
is bounded by the preceding local estimate. This matters because
a common bad subfield could occur in every comparison field.
Apply [Lemke Oliver–Smith, Theorem 6.7](https://arxiv.org/pdf/2405.08383#page=39)
with discriminant bound $X^B$ at $H=X,2X$. For large $X$,
\[
 H>(\log(X^B))^{2+d/(2\epsilon)},\qquad
 \log H\ge C(1,[K_J:\mathbb Q])(\log(3|\operatorname{disc}L|))^2
\]
uniformly for the bad subfields. In their exceptional quadratic
case (Definition 6.3) one also needs
$1-\beta(L)\ge 1/(40\sqrt{\log H})$. Only finitely many quadratic
fields are supported on $S_0$ and each such zero is strictly below
one, so this holds uniformly eventually. Thus shared bad fields
are allowed. In the character expansion behind this estimate
the trivial character supplies the main term. For each nontrivial
irreducible character the relevant subfield is the fixed field
of its kernel, on which the resulting representation is faithful.
Changing the ramified-prime convention in passing to a quotient
costs at most $|S_J|$ terms.

Subtracting endpoint counts gives the group average for any
class function bounded by one with error $O(\eta)$ after dividing
by $M\sim X/\log X$. There are at most $d$ conjugacy classes,
and endpoint and ramified-prime corrections cost $O(1/M)$.
This applies also to the fixed fields. Conditioning on either
$Q$ label costs a bounded factor since each has density $1/32$.
This proves Lemma 2. $\square$

## 4. Recovering the mean from two-edge paths

Fix $\tau$ and take **any** subset $J$ of the remaining third primes
of this type in the box. Write $n=|J|$ and take expectations over
$Q_\tau\cap[X,2X]$. We claim
\[
      \mathbb E\left(\sum_{p\in J} f_p\right)^2
                  \ll n+\eta n^2 .                               \tag{5}
\]
Assume $n\ge2$, the smaller cases being immediate. For $p\in J$ put
\[
 d_p=\sum_{t\in J}e_{pt},\qquad U_p=\sum_{t\in J}h_{pt},\qquad
 \mu=(n-1)/8 .
\]
For distinct $p,t,u$ the group average of
$(e_{pt}-I_p/8)(e_{pu}-I_p/8)$ is zero by (4), since
$e_{pt}I_p=e_{pt}$. The signed cross term $h_{pt}h_{pu}$ also
has average zero. By Lemma 2 both prime averages are $O(\eta)$
with the same constant for every triple. The repeated leaves
contribute $O(n)$ per center. Thus
\[
    \mathbb E\big[(d_p-\mu I_p)^2+U_p^2\big]\ll n+\eta n^2.
\]
The signed degrees recover the degree-weighted sum of the
unknown signs. Indeed $f_p h_{pt}=e_{pt} f_t$ by (3), so by symmetry
\[
  \mu\sum_p f_p
      =\sum_p f_p U_p-\sum_p f_p(d_p-\mu I_p).
\]
Here $I_p f_p=f_p$ even at an absent vertex.
Cauchy–Schwarz bounds the square of the right side by
$2n\sum_p(U_p^2+(d_p-\mu I_p)^2)$. Taking expectations and
dividing by $\mu^2$ gives (5). In particular we have summed
uniform errors for triples, without applying Chebotarev to the
graph on $n$ vertices.

**Proof of Theorem 1.** Put $m_p=\mathbb E f_p$ on the matching
label. Apply (5) to the set of remaining $p$ with
$m_p>\eta^{1/4}$. If its size is $n>0$, Jensen gives
\[
           n^2\eta^{1/2}\ll n+\eta n^2,
\]
so $n\ll\eta^{-1/2}$ for large $X$. The same holds for
$m_p<-\eta^{1/4}$. Since $\eta^{-1/2}=X^{o(1)}$, discarding both
sets for each type together with $Z_X$ costs $O_\delta(X^\delta)$
primes.

For every remaining $p$, the two $Q$ labels each supply
$M(1/64+O(\eta))$ admissible $q$ by Lemma 2. Thus half the row
up to $O(\eta)$ survives the first form. On the matching label
the indicator of the second stop, extended by zero to missing
vertices, is $(I_p-f_p)/2$. The number of stops in the entire
row is therefore
\[
 |Q_{\tau_p}\cap[X,2X]|\,\frac{1/2+O(\eta)-m_p}{2}
          = M\big(1/128+O(\eta^{1/4})\big).
\]
Division by the row size proves the asserted row estimate.

Finally $|P\cap[X,2X]|=M(1/16+O(\eta))$. Take $\delta=1/2$
and bound the discarded rows by $O(X^{1/2}M)$ pairs, negligible
even compared with $M^2\eta$. Summation gives
\[
 (|\mathcal A_X|,|\mathcal B_X|)
       =M^2\big((1/512,1/2048)+O(\eta^{1/4})\big),
\]
which proves (1). The two equal halves at the first form and
the count of second stops give the remaining proportions.
$\square$
