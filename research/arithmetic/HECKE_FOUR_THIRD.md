# The third pairing on the four-transposition row at 431

For the [quarter law](HECKE_FOUR_QUARTER.md) the product of two
second signs can be read by Frobenius on a positive fraction of
comparisons. One step later we can still use two edges. Each edge
now contributes a quadratic residue symbol at the moving prime,
with a numerator built from conjugates of a generator above that
**same** prime. The two edges together always have an asymmetric
relation on embeddings, even after imposing the lift conditions.

This gives an eighth law under the short character sum conjecture
in **successive** prime limits. The unconditional common-box problem
remains open. A different choice of residual Frobenius types gives
[an unconditional eighth in a common box](HECKE_SPLIT_FOUR.md).
A [plane supported at two](HECKE_DYADIC_FOUR.md) also permits a
fourth step after changing the local conditions.

## 1. Statement

Use $E_D=[1,-1,1,-9,-8]^{(D)}$ over $\mathbb Q$,
$V=E_1[2]$ and $\mathcal P_i=\{v\text{ prime}:v\equiv i\bmod4,\
(v/431)=-1\}$. In the [Selmer graph](HECKE_RADO_VALUES.md#why-half-of-all-primes-work)
write $a_v$ for the singleton class and $A_{vw}$ for its
localization bit at another vertex. Fix a nonedge $a,b$ in
$\mathcal P_1$, for example $13,137$. Take $p\in\mathcal P_1$
and $q\in\mathcal P_3$, all vertices distinct, with **only** the
edge $pq$. Then the two-Selmer group at $D=-abpq$ is
$S=\langle x,y\rangle$, $x=a_a,\ y=a_b$. Write $r$ for the index of the first
nonzero alternating Cassels–Tate form in the
[lifting sequence](HECKE_SHA_PROGRAMMING.md#1-from-a-graph-kernel-to-an-exact-group),
with value infinity if all vanish. In particular $r=3$ is equivalent to
\[
 \operatorname{Sha}(E_D/\mathbb Q)[2^\infty]\simeq(\mathbb Z/8)^2 .
\]
Indeed the successive images of Selmer in two-Selmer have
dimensions $2,2,2,0$ in this case. Termination forces rank zero,
and conversely this group already exhausts the two dimensions.

Use (C) in the [directed spin estimate](HECKE_PRIME_SPIN.md#linear-sums),
the conjecture of [Koymans–Milović, §2.5](https://arxiv.org/pdf/1809.09597#page=7).
For each fixed integer $k\ge3$, every nonprincipal real Dirichlet
character of modulus at most $B^k$ has sum $O_k(B^{1-\delta_k})$
on every interval of length at most $B$, for some $\delta_k>0$.
This is the formulation obtained by taking $Q=B^k$ and absorbing
a sufficiently small epsilon.

**Theorem 1 (successive eighth law under (C)).**
Take uniform admissible pairs with $p\in[X,2X]$ and $q\in[Y,2Y]$.
For their distribution $\nu_{X,Y}$ on $r=1,2,3,>3$,
\[
 \lim_{X\to\infty}\limsup_{Y\to\infty}
 \left\|\nu_{X,Y}-(1/2,1/4,1/8,1/8)\right\|_1=0.               \tag{1}
\]
The same conclusion holds when either or both marks also vary in
$[X,2X]$ subject to the same graph conditions. Use ordered marks
if both vary. All these assertions hold for the **average of the
absolute row errors** as well. In particular the lower rank-zero
proportion in these limits is at least $7/8$.

More precisely, take any finite nonempty set $\mathcal R$ of
ordered triples $(a,b,p)$ of distinct pairwise nonadjacent
$\mathcal P_1$ primes. Let $N$ be its size and $K$ the number
of different ordered pairs $(a,b)$ in it. For each triple use
the law $\nu_{a,b,p;Y}$ on admissible $q$ in $[Y,2Y]$. Then
\[
  \limsup_{Y\to\infty}\frac1N\sum_{(a,b,p)\in\mathcal R}
    \left\|\nu_{a,b,p;Y}-(1/2,1/4,1/8,1/8)\right\|_1
                 \ll \sqrt{K/N}.                                \tag{1a}
\]
The implied constant is absolute. The inner estimate uses fixed
fields depending on the triples. It gives no rate in $X$ for the
required size of $Y$.

We also give an unconditional reduction for $X=Y$, even with
$a,b$ moving, in Section 5. The difficulty with using a marked
prime as a further comparison index is described in Section 6.
[Smith, Theorem 1.5](https://arxiv.org/pdf/2207.05674#page=4)
averages over integer twists. In his Definition 4.19 potential
active positions require identity Frobenius, and prefix positions
have zero Selmer projection modulo torsion. Here each Frobenius
is a transposition and only two positions have zero projection.

## 2. A hyperbolic plane in the comparison kernel

Use the [fixed-four comparison](HECKE_FIXED_FOUR.md#3-comparing-two-third-primes).
For isolated third vertices let $\tau_p=B_{abp}(x,y)$.
Fix its value $\tau$. Work on $Q_\tau$, the $q$ missing $a,b$
with $B_{-abq}(x,y)+B_{ab}(x,y)=\tau$. Write $I_p=A_{pq}$.
For $I_p=1$ the first form vanishes. Denote the second bit by
$b_p$ and, for $b_p=0$, the third by $c_p$.

Take distinct $p,t$ of type $\tau$ with $I_p=I_t=1$. Put
\[
 R=\operatorname{Res}_{K/\mathbb Q}(E_{abp})_K,\qquad
 K=\mathbb Q(\sqrt{pt}),\qquad R_q=R^{(-q)},\quad W=R[2].
\]
Write $\Delta,\pi$ for diagonal and sum on $W$, $T,T_q$ for
the two-Selmer groups before and after the twist and $C$ for the
first form on $T_q$. Lemma 2 of the comparison supplies $X,Y$
in $T\cap T_q$, locally zero at $q$, projecting to $x,y$.
For $r_0=\Delta(a_p+a_t),\ s=\Delta a_q$ it gives
\[
 \ker(\pi|_{T_q})=\Delta S+\langle r_0,s\rangle,\qquad
 \Delta S\subseteq\operatorname{rad} C,\qquad \pi T_q=S .
\]
The lifts are chosen by finite Frobenius tests. Keep the edge $pt$
precisely when both incidences hold and
\[
 D_{pt}=(C(X,r_0),C(Y,r_0))=0,\qquad H_{pt}=C(X,Y)=0.          \tag{2}
\]
These too are Frobenius tests. On this edge $b_p=b_t$.
Fix an ordering once for choosing the comparison data of each
unordered pair.

**Lemma 2 (the kernel and the third difference).**
Always $C(r_0,s)=1$ on the two incidences. On (2) exactly one
pair of choices $Z=X+\alpha r_0,\ Z'=Y+\beta r_0$ lies in
$F_2(R_q)=\operatorname{rad} C$. If also $b_p=0$, then
\[
                    c_p+c_t=C^{R_q}_2(Z,Z').                     \tag{3}
\]

**Proof.** Write $u=a_p+a_t,\ v=a_q$. For each place decompose
$u=u_1+u_2$ locally into Kummer classes on $E_{-abpq}$ and
$E_{-abtq}$, respectively. Such decompositions exist by the
sum condition. We claim
\[
                 C(\Delta u,\Delta v)=\sum_l
                       \operatorname{inv}_l(u_2\smile v).         \tag{4}
\]
Here and below cups of torsion-valued cochains use the Weil pairing.
Use [Morgan–Smith, Definition 3.2](https://arxiv.org/pdf/2103.08530v3#page=11)
for multiplication by two on $R_q[4]$. The two embeddings of the
elliptic curves are diagonal and anti-diagonal, coinciding on $V$.
As global lift take the diagonal of an arbitrary four-torsion
cochain lifting $u$ on the first curve. Its differential is in
$\Delta V$, orthogonal to $\Delta v$, so the correction primitive
can be zero. Locally take the sum of the two embedded four-Kummer
lifts of $u_1,u_2$, choosing representatives so their reductions
sum to the prescribed cocycle. This is possible by adjusting by
coboundaries. On subtracting the global lift, the difference
is two-torsion. Its coordinate sum is $u_2$, since the sum on
the anti-diagonal vanishes and on the diagonal it doubles.
Adjunction gives (4).

Outside $p,t$ the two local conditions agree and we can take
$u_2=0$. At $p$ the second curve is unramified and its component
pairs trivially with $v$. At $t$ the second curve has the ramified
line and $u_2$ is its generator. The class $v$ generates the
unramified line since $I_t=1$. The local pairing between them
is perfect, proving the claim.

Thus orthogonality to $s$ forces $\alpha=C(X,s)$ and
$\beta=C(Y,s)$. On (2) the corrected classes also pair trivially
with $r_0$ and each other. Consequently
$F_2(R_q)=\Delta S+\langle Z,Z'\rangle$.
If both second bits vanish, the
[sum and difference identity (9)](HECKE_SHA_PROGRAMMING.md#5-lowering-the-pairing-index)
at step three supplies orthogonal lifts for (3). Their differences
from $Z,Z'$ are in $\Delta S$. This subspace is in the radical of
the second pairing on $F_2(R_q)$ by adjunction to the first elliptic
factor, whose second form vanishes. This proves (3). $\square$

Both candidates for each input are old classes locally zero at $q$.
There is no need to evaluate $C(X,s)$ as a Frobenius test.

## 3. Transport with one unramified correction

Fix a centre $p$ and one or two distinct leaves $t$ (or $t,u$)
in its type. Restrict to (2) on every edge. Use the list of
corresponding restrictions $R$, together with $E_{abp}$ to
read $b_p$. We may take the centre as first elliptic factor
also for an edge ordered the other way. Over $K$ the two curves
are isomorphic and the change of identification by a sign is
trivial on $W$. Keep the original choices in (2). All primes
except $q$ stay fixed.

Write $B$ for a member before the twist, $B_q=B^{(-q)}$,
$W=B[2]$, and $Z,Z'$ for any candidate pair, using $V,x,y$
on the elliptic member. For that member $\pi$ is the identity.
Use $T,T_q$ for the respective two-Selmer groups. Put
$U_0=\Delta a_p$ on a restriction and $U_0=a_p$ on the curve.
Write $\sigma$ for the Frobenius action on $V$ and $\lambda$
for the nonzero functional killing $(\sigma-1)V$.

### The two local tests

* On the curve $T=S+\langle a_p\rangle$ and $T_q=S$.
  On a restriction $\pi T=S$ by the sum and intersection
  calculation in the fixed-four lemma. At $q$ the image of
  $T$ in unramified cohomology is exactly the line of $U_0$.
  On a restriction this is the kernel of $\lambda\pi$ on
  $W/(\operatorname{Fr}_q-1)W$. Indeed projection is surjective
  on coinvariants and the image of $\Delta$ is its kernel.
  That image has dimension one. In the split case use two
  copies of $V$ and in the inert case Frobenius sends
  $(v,w)$ to $(\sigma w,\sigma v)$, so coinvariants have
  dimension two again. The incidence $I_p=1$ gives the generator.
  On the curve the line is the whole unramified space.
* At $q$ the inertia image of $T_q$ on a tame generator has
  order $m_B=2$ on the restriction and $m_B=1$ on the curve,
  by the basis in Section 2. At every other place the binary
  Kummer conditions of $B_q$ and $B$ agree by the local checks
  in the fixed-four lemma (and on the curve by the graph proof).

Fix cocycles for the old inputs. At a marked place over $q$ count
**all** $P\in W$ for which $Z+dP$ has a four-Selmer cocycle
doubling to it and identically zero at that place. The number is
$m_B$ if $Z$ lifts and zero otherwise. To prove this, every
four-Kummer lift is locally a coboundary because the point class
modulo two is zero and doubling the local group modulo four is
zero. Indeed at this odd prime the group modulo two is generated
by local two-torsion. Its size equals that of the local two-torsion
by the open pro-$q$ subgroup, and no nonzero two-torsion point
has a rational half since tame inertia acts by $-1$ on $B_q[4]$.
For a local coboundary $dD$ the inertia value is $2D$. Changing the
doubled cocycle by $dP$ shifts that value by $P$, by lifting $P$
through doubling. With the doubled cocycle fixed, the possible
changes are exactly the inertia image of $T_q$, by Kummer
compatibility with inclusion of two-torsion. A zero inertia value
allows subtraction of the coboundary of an element of $W$ to
make the lift zero locally. This proves the count. Use independent
shifts for $Z,Z'$ and divide by $m_B^2$ per member.

### Fixed fields and the reference prime

Enumerate the two choices of each correction in Section 2 and
all the shifts just described. Reuse $Z,Z'$ for the resulting
representatives. Take a finite Galois field $M$ carrying the
actions, old cocycles, tests (2), type, incidences and the
following binary primitives for every choice
\[
          d\gamma=Z'\smile Z,\qquad d\eta=Z'\smile U_0 .
\]
They exist by old Kummer isotropy and Brauer injectivity.
As in the [local comparison](HECKE_SHA_PROGRAMMING.md#the-local-comparison)
remove extra odd inertia by quadratic characters. Include $i=\sqrt{-1}$
in $M$. Use the old set $\Sigma$ consisting of $2,431,\infty$ and
the fixed primes, enlarged if needed for ramification.

Fix a Frobenius representative $g$ on this field. Work with
degree-one primes of $J=M^{\langle g\rangle}$ of Artin symbol
$g$ in $M/J$. They count each rational prime in the conjugacy
class $|C_{\operatorname{Gal}(M/\mathbb Q)}(g)|/|\langle g\rangle|$
times. For each such marking the preceding multiplicity argument
applies. Discard choices unless $Z(g)=Z'(g)=0$ for every member.
For these choices the normalized lift test is independent of the
place above the marking. In fact conjugation by $h$ changes an
inertia value $v$ of a lift into $hv+Z(h)$, and $Z$ vanishes on
the preimage of $\langle g\rangle$. The calculation uses that the
inertia generator acts as $-1$ and that its odd powers give the
same value. Make $\gamma(g)=0$ by adding the character of $-1$
if necessary, using $q\equiv3\bmod4$. Thus $Z,Z',\gamma$ vanish
on the entire preimage of $\langle g\rangle$.

Partition by the narrow ray class in $J$ with modulus $8$ at
two and exponent one above each odd finite member of $\Sigma$.
For every part and choice admitting simultaneous normalized lifts,
choose one such marked $\mathfrak w$ over $w$, with lifts
$Z_4,Z'_4$ on $B_w$ zero there. On a part with no such prime
the contribution is zero. Only finitely many references are needed.
Omit their rational primes in the limit. For $\mathfrak q$ on this
part write
\[
  (z)=\mathfrak q/\mathfrak w,\qquad z\gg0,\qquad
  z\equiv1\bmod\text{finite modulus},\qquad N_{J/\mathbb Q}z=q/w.
\]
Write $\chi$ for the binary character of $q/w$, trivial on $\Sigma$.
In particular $\eta(\operatorname{Fr}_q)=\eta(\operatorname{Fr}_w)$
at the markings, since $\eta$ restricts to a quadratic character
over $J$ unramified off $\Sigma$ and the ray units are local squares.

### Which lifts reach the moving prime?

Use the permutation-module construction of the
[individual spin formula](HECKE_FOUR_SPIN.md#2-transporting-the-lifts-within-a-ray-class)
with the same generator $z$ for the whole list. Map the basis
vector at $h\langle g\rangle$ to $(1,Z(h),\gamma(h))$ under
the action
\[
 h(d,v,c)=(d,hv+dZ(h),c+e_W(Z'(h),hv)+d\gamma(h)).
\]
This is equivariant by the primitive identity. The Kummer cocycle
of the conjugates of $z$ maps to $(\chi,U,L)$ satisfying
\[
           dU=Z\smile\chi,\qquad dL=Z'\smile U+\gamma\smile\chi .
\]
At $\Sigma$ the permutation cocycle is a coboundary, hence $U$
is locally Kummer there modulo a multiple of $Z$. At the marked
$q,w$ the only odd valuation is at the identity embedding.
Inertia maps to $(1,0,0)$ and $U,L$ are unramified cocycles
there. Elsewhere outside $\Sigma$ the data are unramified.
Use the affine map to $(1,Z'(h))$ as well to obtain $U'$.

The cocycle
\[
        Z_4+U+\chi Z+\delta U_0,\qquad \delta\in\mathbb F_2,     \tag{5}
\]
with $\chi Z$ pointwise, doubles to $Z$ on $B_q$. Indeed the
differential of $Z_4$ changes by $\chi\smile Z$ and the next
two terms cancel this change. It is Kummer away from $q$ by
local squareness and the old conditions at $\Sigma$, good
unramified conditions elsewhere and $Z_4=0$ at the marked $w$.
At $q$ it is unramified with values in $W$. Its being a
$W$-coboundary there is sufficient for normalization.

It is also necessary that **some** $\delta$ work. Subtract (5)
with $\delta=0$ from a normalized lift. This gives a $W$-cocycle
which is old Kummer away from $q$, and unramified at $q$, hence
in $T$. Its localization belongs to the line of $U_0$. Thus the
sole test on a restriction is
\[
      \lambda\pi\big((Z_4+U)(\operatorname{Fr}_q)\big)=0,          \tag{6}
\]
and there is no test on the elliptic member. Apply the same rule
to $Z'_4+U'$. This proves both directions, including on primes
where a candidate class does not lift.

### The sign after the lift tests

When the tests pass put $d_B(q)=C_2^{B_q}(Z,Z')$. Choose
$d\Gamma=Z'_4\smile Z_4$ in $\mu_4$ reducing to $\gamma$, with
inertia killed outside $\Sigma,w$ and at the marked place over $w$.
As in [the four-torsion primitive construction](HECKE_FOUR_SPIN.md#3-evaluating-the-pairing),
Kummer isotropy and the Brauer injection give the primitive.
At odd primes where inertia acts trivially and the inputs vanish
on inertia, subtract fourth-root Kummer cocycles of the primes
to remove its inertia. At the marked $w$ the inputs are zero so
the same correction works there. The discrepancy modulo two is
now a quadratic character unramified outside $\Sigma$ and can be
removed by a fourth-root Kummer cocycle supported there.

We get
\[
 d_B(q)+d_B(w)=\sum_{v=q,w}
             \big(\Gamma(\operatorname{Fr}_v)/2+
                         L(\operatorname{Fr}_v)\big).             \tag{7}
\]
Here the evaluations are at the chosen places. We detail why
[formula (7) for the elliptic member](HECKE_FOUR_SPIN.md#3-evaluating-the-pairing)
works also for $W$ of dimension four. In the comparison of
$B_w,B_q$ use the actual lifts (5) for both inputs. In sum and
second coordinates their isogeny images give residual classes
with first coordinates $Z,Z'$ and second coordinates
$U_*+\chi Z,U'_*+\chi Z'$, where $U_*=U+\delta U_0$ and likewise
for the other input. Replace $L$ by $L_*=L+\delta\eta$ so the
two differential identities still hold. The
[cochain identity (4)](HECKE_PRIME_SPIN.md#a-four-coordinate-lift)
uses only the sum-coordinate action and bilinearity, so it
applies to the product Weil pairing. For the lift
$(Z_4,\widetilde U_*+\chi Z_4)$ its primitive is
\[
 \frac{-Z'_4\smile\widetilde U_*-\Gamma\smile\chi+
                  d\widetilde L_*}{2}
        +L_*\smile\chi+Z'\smile(\chi U_*+U_*).
\]
Here tildes lift the cochains through reduction. Use local
four-Kummer lifts of the first comparison class with sum $Z_4$.
At $\Sigma$ the comparison splits. Lifting the two components
and correcting their sum by a two-Kummer class gives the
prescribed sum, with representatives matched by coboundaries.
Replacing the second coordinate by the local one in the invariant
then gives zero by Kummer isotropy and injectivity from
$H^2(\mu_2)$ to $H^2(\mu_4)$. Elsewhere away from $q,w$ lift
Frobenius unramifiedly with this sum.

At $w$ use the anti-diagonal of an unramified lift on the good
$B_q$, since $Z_4=0$. At $q$ take the diagonal of an unramified
four-torsion lift of the $W$-valued local $Z_4$ on the good $B_w$.
Its sum is $Z_4$ and its reduced second coordinate differs from
$U_*$ by a coboundary by (5). Correct by an anti-diagonal
coboundary. Thus at both places the lift discrepancy is diagonal
and pairs through $Z'=0$. In the primitive $Z'_4$ is zero at
$w$ and unramified at $q$, and the tildes may be taken unramified
there. Only $(\Gamma/2+L_*)\smile\chi$ contributes. Its unramified
factor is evaluated on Frobenius, and the two $\delta\eta$ terms
cancel by the ray condition. This proves (7).

## 4. A signed prime average

Denote the edge indicator in (2), including both incidences, by
$e_{pt}$. Define on $Q_\tau$
\[
 h_{pt}=e_{pt}\,\mathbf1_{b_p=0}(-1)^{c_p+c_t},
\]
extended by zero whenever unavailable. This is symmetric because
$b_t=b_p$ on the edge.

**Lemma 3 (one or two edges).**
For distinct fixed vertices of type $\tau$, the signs $h_{pt}$ and
$h_{pt}h_{pu}$ are finite sums of directed residue tests with
asymmetric relations and fixed local weights, up to finitely many
primes. Under (C) their averages over $Q_\tau\cap[Y,2Y]$ tend to
zero. This also holds with any fixed additional Frobenius indicator.

**Proof.** On the required edges use (3) and write
$\mathbf1_{b_p=0}=(1+(-1)^{b_p})/2$ just once. The second
forms on the restriction members already exist on (2), even
if $b_p=1$. Sum over the candidates and shifts of Section 3 with
the specified multiplicities, inserting both lift tests per
restriction. Each term therefore uses (7) on **every** restriction,
optionally on the elliptic member. Expand the indicators (6) by
binary characters.

For clarity fix $M,g,J,z$ as above. Write $H=\langle g\rangle$.
Apart from fixed Frobenius and residue data the resulting row of
the relation on $\operatorname{Gal}(M/\mathbb Q)/H$ has indicator
\[
 R_*(h)=\sum_{\text{restrictions }B}\gamma_B(h)
      +i\,\gamma_{\rm ell}(h)
      +\sum_{\text{restrictions }B}
        \big(j_B\lambda\pi Z_B(h)+k_B\lambda\pi Z'_B(h)\big),       \tag{8}
\]
where $i,j_B,k_B\in\mathbb F_2$. The row is invariant on both
sides by $H$ and zero at the identity, so translation gives an
invariant loopless relation. Indeed the normalized cocycles and
primitives vanish there and $\lambda$ is $\sigma$-invariant.
In the permutation cocycle, multiplying the square-root signs
over the selected embeddings computes Frobenius on the square
root of their product. This yields exactly
\[
              \left(\frac{\prod_{R_*(h)=1}h(z)}
                                {\mathfrak q}\right)_J,           \tag{9}
\]
one factor per coset, multiplying all the selected conjugates before taking the symbol. The numerator belongs to $J$ and is a
unit at $\mathfrak q$. The $L$ terms at $\mathfrak w$ are fixed
residue tests on $z$, with the identity embedding again excluded.
The $\Gamma/2$ terms and the projected $Z_4$ terms are Frobenius
data over $J$. Indeed on the absolute group of $J$ the residual
inputs vanish, so the four-torsion lifts take values in $W$,
isotropic for the four-Weil pairing. Thus $\Gamma/2$ restricts
to a character, as does $\lambda\pi Z_4$ by invariance.
They are unramified at the primes being tested. Using one generator ensures
that the rows add on the same set of embeddings.

To check asymmetry, work on the subgroup fixing $V$ and all
pair fields. On it
\[
       \gamma_B(h)+\gamma_B(h^{-1})=e_W(Z'_B(h),Z_B(h)).
\]
The linear terms in (8) have zero inverse difference. Take
$h_1,h_2$ in this subgroup evaluating on $x,y$ as $(v,0),(0,w)$
with $e_V(v,w)=1$, by [simultaneous evaluation](HECKE_SHA_PROGRAMMING.md#relations-and-uniformity).
For inertia $g_t$ swapping the coordinates on $pt$ put
$k=[g_t,h_1]$. On each input its value at $k$ equals
$(g_t-1)$ times its value at $h_1$. This vanishes on all members
except $pt$, where it gives $\Delta v,0$ on $Z,Z'$.
Here the projection to $x,y$ on the subgroup is unchanged by
the $r_0$ corrections and the shifts. Thus the inverse difference
of (8) at $kh_2$ differs from that at $h_2$ by $e_V(w,v)=1$.
At least one gives an asymmetric edge. This is the inertia
argument of the [higher spin calculation](HECKE_PRIME_SHORTER.md#the-local-term-at-a-reference-prime)
with the extra linear terms from the lifting tests.

Finally apply the [directed relation estimate (6)–(8)](HECKE_PRIME_SPIN.md#the-relation-on-embeddings).
Here are the weight and generator details. On each ordinary ideal
class write $(\pi_0)=\mathfrak c\mathfrak q$ with fixed inverse
representative, $(d)=\mathfrak c\mathfrak w$ and $z=u_0\pi_0/d$
with a unit from a finite list chosen by residue and sign data.
The fixed numerator factor gives a quadratic ray character of
$\mathfrak q$. The Artin condition over $J$ is cyclic and all
other fixed tests above are ray conditions or generator residue
and sign tests. Extra Frobenius tests can be included in $M$ at
the start. Average the **whole masked identity** over generators
modulo unit squares and over their finite residue and sign images
under unit squares, before distributing the expansions. This
preserves the answer because (6) detects existence and (7) gives
the intrinsic sign on success. On failure each masked term is
zero. For each summand use the extension to ideals in the proof
of that estimate, averaging over generators modulo unit squares
with the weight averaged over the residue image of the squares.
The linear estimate counts one generator per such orbit. In the
bilinear estimate the product representatives range over a
fixed finite list of unit multiples modulo squares. Neither step
uses invariance under the remaining units. Thus the estimate
applies to the averaged summands even if their values before
averaging depend on the representative. Each has the required asymmetric relation by (8).
Under (C) their prime sums have a power saving for these fixed
data. Undoing the constant marking multiplicities proves the
lemma. $\square$

## 5. Recovering the absolute law

For fixed $a,b,\tau$, let $J_0$ consist of the isolated $p$ of
type $\tau$ in $[X,2X]$, $n=|J_0|$. Average over $Q_\tau\cap[Y,2Y]$.
Put
\[
 f_p=I_p\mathbf1_{b_p=0}(-1)^{c_p},\quad
 d_p=\sum_{t\ne p} e_{pt},\quad U_p=\sum_{t\ne p} h_{pt},
 \quad \mu=(n-1)/16 ,
\]
again using zero off the domain. The **unsigned degree uses no
second survival test**. For a fixed finite list, conditional on
$I_p=1$ the edges of this star are independent of each other and
each has probability $1/16$ in prime density. Indeed a leaf is
present with probability $1/2$, its $D$ vanishes with probability
$1/4$, and on those edges the $H$ bits are independent fair bits
by the [star translations](HECKE_FIXED_FOUR.md#4-a-random-set-of-comparisons).
Consequently for fixed $J_0$,
\[
 \mathbb E(d_p-\mu I_p)^2\ll n+o_Y(1),\qquad
 \mathbb E U_p^2\ll n+o_Y(1)                                    \tag{10}
\]
where the second estimate uses Lemma 3 under (C).

On a kept edge either both signs are absent or both are present,
so $f_p h_{pt}=e_{pt} f_t$. Hence for $n\ge2$,
\[
 \begin{aligned}
 \mu\sum_p f_p&=\sum_p f_p U_p-\sum_p f_p(d_p-\mu I_p),\\
 \mathbb E\left(\sum_p f_p\right)^2
 &\le \frac{2n}{\mu^2}\sum_p
        \mathbb E\big(U_p^2+(d_p-\mu I_p)^2\big).                 \tag{11}
 \end{aligned}
\]
This is the [two-edge argument](HECKE_FOUR_QUARTER.md#4-recovering-the-mean-from-two-edge-paths)
with the extra test $H=0$. It applies to every subset in place
of $J_0$, including singletons by the trivial estimate for their
second moment. For fixed $X$ there are only finitely many subsets.
Apply (10)–(11) separately where $\mathbb E f_p$ is positive or
negative, using Jensen. Then
\[
         \limsup_{Y\to\infty}\sum_{p\in J_0}|\mathbb E f_p|
                            \ll\sqrt n .
\]

For each fixed $p$ the two $q$ labels supply equal proportions
of its admissible row and the incidence has density $1/2$ on
each. On the matching label the second bit is fair given incidence
under (C) by the [individual spin law](HECKE_FOUR_SPIN.md#5-the-prime-estimate),
whose proof applies to every independent triple. Thus the third
stop indicator there is $(I_p\mathbf1_{b_p=0}-f_p)/2$.
Writing $M_Y$ for the number of primes in the second interval,
the row size is $(1/32+o_Y(1))M_Y$ and the third stop count is
$(1/4-\mathbb E f_p+o_Y(1))M_Y/64$. The row proportion is
$1/8-\mathbb E f_p/2+o_Y(1)$. The first two proportions
are $1/2,1/4$ up to $o_Y(1)$, so the row error in (1a) is
$|\mathbb E f_p|+o_Y(1)$.

For (1a) partition the triples by $(a,b,\tau_p)$. The proof of
(10)–(11) used only a finite set of vertices in each part. After
taking the inner limit the diagonal bound in (10) is absolute
because all summands have modulus at most one and the unsigned
probabilities are fixed. Thus each nonempty part of size $n$
costs $O(\sqrt n)$ in total row error, including $n=1$. Sum by
Cauchy–Schwarz over at most $2K$ parts to obtain (1a). All rows
have asymptotically equal sizes for the fixed list, so this also
bounds the error for uniform admissible quadruples.

In (1) with fixed marks $N\sim M_X/16$, where $M_X$ counts the
primes in the first interval. With one or both marks moving we
again have $N\sim K M_X/16$. Indeed the uniform deletion argument
below gives $M_X/32+o(M_X)$ third vertices of each type per
retained nonedge. The deleted fraction of nonedges is $o(1)$
and each contributes at most $M_X$ vertices. Thus (1a) is
$O(M_X^{-1/2})$ in all three cases. This proves (1). $\square$

A consequence for fixed rows under (C) is that in each type at
most one $p$ fails to have infinitely many examples of **both**
$r=3$ and $r>3$. Indeed for any two vertices (2) has positive
density, and on it $b_p=0$ has conditional density $1/2$ by the
Frobenius-refined individual law. By the one-edge part of Lemma 3
both relative signs occur with equal positive density there. Two
vertices each eventually missing a prescribed outcome are
incompatible with one of those signs. This does not identify any
particular exception.

### A sufficient average for a common box

Now take $Y=X$. One may keep $a,b$ fixed, move one, or move
both in $[X,2X]$, in each case retaining the nonedge. With $M_X$
primes in the interval, average over the allowed marked choices
and sum over the two types. The following **one** estimate suffices
for the unconditional eighth law in this order.
\[
 \mathbb E_{a,b}\sum_\tau
 \sum_{\substack{p,t,u\in J_0\\\text{distinct}}}
                 \mathbb E_{q\in Q_\tau\cap[X,2X]} h_{pt}h_{pu}
                    =o(M_X^3).                                  \tag{12}
\]
One can remove exceptional vertices as below before forming any
of the sets in (12).

Indeed the unsigned estimate in (10) is then $O(n+\eta n^2)$
with $\eta=\exp(-c\sqrt{\log X})$, uniformly after deletion.
Apply the [bounded-field deletion](HECKE_FOUR_QUARTER.md#3-uniformity-for-up-to-three-vertices)
with the moving marks also among the at most five varying old
primes, using only the fixed primes outside the box as fixed
support. All the indicated fields have bounded degree and
discriminant $X^{O(1)}$ by the same cocycle and primitive argument.
The first labels on the two sides cost only a fixed number of
additional tests on $x,y$. The reference-prime constants there
may depend on $a,b$. Delete $O(X^{1/2})$ primes simultaneously.
Each type then has $n\sim M_X/32$ and each $Q_\tau$ has the same
size asymptotically. The number of ordered marked nonedges for
two moving marks is $\sim M_X^2/32$ by the graph row law with
the same deletion (and $\sim M_X/8$ choices for one moving mark).
Deleted tuples are negligible. The second-stop quarter and
second survival quarter hold uniformly by the same proof as
the quarter law, using its original tests without $H=0$.
In (11) for the full sets the signed sum of second moments
now costs $O(M_X^2)$ for repeated leaves plus (12). Dividing
by $M_X^2$ after (11) and averaging gives $o(1)$ for the mean
square of the normalized third sign sum. This proves sufficiency.

Equation (12) can use (3) and the lift tests instead of third
bits. Lemma 3 estimates each summand for **fixed** old primes.
Its ray moduli, reference primes, fields and implied constants
are uncontrolled as those primes move. In particular one cannot
drop the finitely many reference primes per fixed list uniformly
in (12).

## 6. What changing the marks can do

In the [growing pairing argument](HECKE_GROWING_PAIRINGS.md#uniform-estimate-on-a-face)
each comparison uses the same two residual inputs on the two
twists. Replacing $a$ by $a'$ here leaves only $\langle y\rangle$
in the intersection by separate ramification. The exterior square
of that line is zero. There is also an obstruction to combining
many replacements in a single isogeny.

**Proposition 4 (an obstruction with the last prime fixed).**
Fix $q$. Take a list of the twists $E_{D_i}$, $D_i=-a_i b_i p_i q$
of the stated type, with both first and second forms zero. Let
$A$ be their product. In each factor choose any ordered basis
$x_i,y_i$ of its plane, and let $\xi,\zeta$ be tuples of
four-Selmer lifts. Suppose isogenies
$\phi:A\to B,\ \psi:A^\vee\to B^\vee$ satisfy
$\psi^\vee\phi=[4]$ and kill the respective classes $\xi,\zeta$
on four-torsion cohomology, identifying $A$ with its dual.
Then every distinct twist occurs an even number of times.

**Proof.** Adjust representatives to have values in
$\ker\phi,\ker\psi$. In fact if $\phi\xi=dP$ with $P\in B[4]$,
then $\psi^\vee P$ is invariant in $A[4]$, hence zero. Thus
$P\in\ker\psi^\vee=\phi(A[4])$ by surjectivity of the isogeny,
and a coboundary adjustment suffices. The dual argument applies
to $\zeta$. These two kernels annihilate each other for the
four-Weil pairing since $\ker\psi=\phi^\vee(B^\vee[4])$.
The adjustments do not change residual evaluations on elements
fixing $V$.

For an old vertex $\ell$ take inertia $g$ nontrivial on
$\sqrt{\ell}$. On the $i$-th four-torsion it acts by $-1$ if
$\ell\mid D_i$, and trivially otherwise, by good reduction of
$E_1$. Pair $(g-1)\xi(h)$ with $\zeta(h')$ for $h,h'$ fixing
$V$. The first value is in $\ker\phi$. Compatibility of the
Weil pairings gives
\[
            \sum_{i:\ell\mid D_i} e_V(x_i(h),y_i(h'))=0 .
\]
The simultaneous evaluation theorem on the independent singleton
classes permits arbitrary functionals times two fixed vectors
pairing to one. Thus $\sum_{\ell\mid D_i} x_i\otimes y_i=0$,
hence also $\sum_{\ell\mid D_i} a_{a_i}\wedge a_{b_i}=0$.
In the latter sum take $\ell=p$ and read the coefficient of
$a_a\wedge a_b$ for $p\notin\{a,b\}$. This counts precisely
the copies of $-abpq$ modulo two. $\square$

Thus varying both marks still cannot supply a second lowering by
this simultaneous annihilation of four-lifts. If the last variable
is itself a mark the hypothesis of fixed inputs at that variable
is lost. Even the [bare first pairing](HECKE_RADO_PRIME_ROWS.md#one-quartic-field-for-each-sum-of-bits)
then has a residue formula involving the same prime twice. The
proposition rules out only the specified construction. It neither
proves a bias nor excludes cancellation in (12).

The complete law would require, at each fixed $j$, cancellation
of the $j$-th sign extended by zero off survival of the previous
forms. If all the resulting finite stopping probabilities are
$2^{-j}$ in **one and the same population and order**, the upper
density of positive rank is bounded by $2^{-J}$ for every fixed
$J$ by summing disjoint stops. Taking $J\to\infty$ would give
density-one rank zero. The finite-height laws here leave a
positive tail.
