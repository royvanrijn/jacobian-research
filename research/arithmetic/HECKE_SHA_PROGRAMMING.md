# Prescribing the two-primary Tate–Shafarevich group with one moving vertex

One edge can keep the Selmer classes away from the varying prime. Take
an independent triple $a,b,p$ in the prime graph at 431. Ask that $q$
meet just $p$ in this triple. The two basis classes left by the graph are the
classes of $a,b$, both locally zero at $q$. Half the primes in that row give
\[
 v_2(c(abpq))=3,\qquad
 \operatorname{rank} E_{-abpq}(\mathbb Q)=0,\qquad
 \operatorname{Sha}(E_{-abpq}/\mathbb Q)[2^\infty]\simeq(\mathbb Z/2)^2.
\]
Use one such edge $p,q$ isolated from a finite graph. The next bits
on its nonedges are independent. There is also a version for any finite height
$H$. Prepare $2H-1$ extra fixed primes. Moving just $q$ then realizes
**every assignment** of exponents $1\le r_{ab}\le H$ to those nonedges,
with group $(\mathbb Z/2^{r_{ab}})^2$ and rank zero throughout.
All primes, including the auxiliary ones, are vertices of the same graph.

The first assertion has natural density. The higher assertion gives
positive upper density and an approximation along common cutoffs. The
fixed primes may depend on $H$. The controlled digit is the position
of the first nonzero bit. No distribution of the odd part of the coefficient is asserted.

## 1. From a graph kernel to an exact group

Use $E_0=[1,-1,1,-9,-8]$, write $E_D$ for its twist by $D$ and put
$V=E_0[2]$. Here $\operatorname{Sha}$ denotes the Tate–Shafarevich group. Use
$\mathbb F_2$ for forms, vector spaces and additive Weil pairings.
The coefficients $c(n)$ belong to the level 1724 form of
[*Universal Binary Codes in One Modular Form*, §§2, 5–6 and Appendix A](../../unpublished/universal-binary-codes/main.tex).
We recall precisely the inputs used here.

* The residual field has group $S_3$ and sign field
  $\mathbb Q(\sqrt{-431})$. Write $\mathcal P_i$ for the odd primes
  $p\equiv i\bmod 4$ with $(p/431)=-1$. They act as transpositions.
  The base two-Selmer group is zero. At such a prime the unramified
  Kummer line $L_p$ and the ramified twist line $M_p$ are transverse.
  The latter is independent of the unit part of the ramified twist.
* Switching just $L_p$ to $M_p$ gives one nonzero class $a_p$ in
  $H^1(\mathbb Q,V)$. It is ramified at $p$ and lies in the base
  Kummer conditions everywhere else. In the coordinates $L_v,M_v$
  its localization is $(A_{vp},\mathbf1_{v=p})$. This defines the
  symmetric zero-diagonal adjacency matrix $A$. The classes $a_p$
  are independent by ramification. We identify a vector on old
  vertices with its linear combination of these classes.
* For a finite set $U$ of such vertices the signed product
  $D=\prod_{p\in U}\big(({-1}/p)p\big)$ gives $\operatorname{Sel}_2(E_D)=\ker A[U]$.
  Indeed the old conditions outside $U$ agree, including at 2 and
  431, and killing the ramification at $U$ with the $a_p$ reduces
  to base vanishing. See also the [prime graph](HECKE_RADO_VALUES.md)
  for signed products and the uniform row law, including reduced
  progressions.
* If $|U|=2s$ and just one prime is in $\mathcal P_3$, write
  $n=\prod U$. Then $D=-n$ is odd fundamental and $(D/431)=-1$.
  The theta normalization and ordinary comparison give
  \[
     2v_2(c(n))=2s+\ell_{\mathbb Z_2}
                \operatorname{Sel}_{2^\infty}(E_{-n}/\mathbb Q).       \tag{1}
  \]
  Both sides may be infinite. No factor 3 is needed in these readings.

For a principally polarized abelian variety $B$ used below write
$D_j=\operatorname{Sel}_{2^j}(B/\mathbb Q)$, $D_0=0$ and
$F_j=2^{j-1}D_j\subset D_1$. Each $B$ has a rational theta divisor
and no rational two-torsion, as verified in Section 4. For $x,y\in F_j$
lift to $x_j,y_j\in D_j$.
A rational divisor representing the polarization makes the
Cassels–Tate pairing alternating by
[Poonen–Stoll, §6, Corollary 7](https://arxiv.org/pdf/math/9911267),
since its obstruction class is zero. Use the alternating form
\[
 C_j(x,y)=\langle x_j,y\rangle_{\rm CT}
     =2^{j-1}\langle x_j,y_j\rangle_{\rm CT}
       \ \in \tfrac12\mathbb Z/\mathbb Z\simeq\mathbb F_2
\]
on the images in $\operatorname{Sha}$. We use the [lifting rule of Volume IV](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex).
Here is the argument. In the exact sequence with middle term $B[2^j]$,
kernel $B[2^i]$ and quotient $B[2^{j-i}]$, the quotient has no
rational invariants. Thus torsion inclusions induce injections on
$H^1$. Multiplication by $2^i$ on the middle term factors as the
quotient map followed by such an inclusion. Local Kummer membership
is vanishing in $H^1(\mathbb Q_v,B)$, unchanged under inclusion,
so $D_i=D_j[2^i]$ for $i\le j$.
By [Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5)
the pairing of $D_{j-1}$ against $D_1$ has right kernel $F_j$.
This proves independence of lifts. Its image in $D_1^\vee$ is the
whole annihilator of $F_j$. Thus a lift pairing trivially with $F_j$
can be corrected to pair trivially with $D_1$, precisely the condition
for a lift to $D_{j+1}$ by the same theorem. Consequently
\[
                         F_{j+1}=\operatorname{rad} C_j .          \tag{2}
\]
Rational points modulo two lift at every step. If $F_{H+1}=0$, rank
is zero, and Kummer identifies $D_H$ with the full two-primary
$\operatorname{Sha}$ since a class of order $2^{H+1}$ would survive in $F_{H+1}$.
The number of cyclic factors of order $2^j$ is then
$\dim F_j-\dim F_{j+1}$.

In dimension two each $C_j$ on the surviving plane is zero or
nondegenerate. A first nonzero form at step $r$ gives exactly
\[
 \operatorname{rank}=0,\qquad
 \operatorname{Sha}[2^\infty]\simeq(\mathbb Z/2^r)^2,\qquad v_2(c(n))=s+r.       \tag{3}
\]
Conversely, survival through $r$ zero forms forces at least
$2(r+1)$ units of length by the two independent lifts to $D_{r+1}$.
This proves the equivalence in (3) for finite valuation, without
assuming finiteness of $\operatorname{Sha}$ in advance.

## 2. A fixed row and the next bit

**Theorem 1 (the next bit).**
Fix a finite pool $F\subset\mathcal P_1$ and a row $z$ on $F$.
Take odd subsets $T_i\subseteq F$ such that $z$ is nonzero as a
functional on each $\ker A[T_i]$. Put
\[
 S_i=\ker A[T_i]\cap z^\perp,\qquad
 U_0=\sum_i S_i,\qquad L=\sum_i\bigwedge^2 S_i\subseteq\bigwedge^2 U_0 .
\]
For $q\in\mathcal P_3$ with row $z$, the two-Selmer spaces on
$n_i=q\prod T_i$ are exactly $S_i$, with zero coordinate at $q$.
Within any compatible reduced progression refined to fix residues
modulo $8\cdot431\prod F$, their first forms are uniform on the
translate, from any reference prime in the row, of the restrictions
of $L^\vee$. The assertion discards primes dividing the modulus.
If
\[
             \bigoplus_i\bigwedge^2 S_i\longrightarrow
                        \bigwedge^2 U_0\quad\text{is injective},   \tag{4}
\]
the forms are independent uniform alternating forms in the row,
also without refinement. In particular for $m$ planes satisfying (4)
the $m$ bits $2^{-(s_i+1)}c(n_i)\bmod 2$, $2s_i=1+|T_i|$, have
relative natural density $2^{-m}$ for each word.

Indeed the bordered kernel equations are $A[T_i]x+tz=0$ and
$z^\top x=0$, restricting $z$ to $T_i$. Pairing the first with
a kernel vector detecting $z$ forces $t=0$. Thus every remaining
class is locally zero at $q$. The row itself has relative density
$2^{-|F|}$ in $\mathcal P_3$ even in the indicated progressions.

In particular take any finite $F_0\subset\mathcal P_1$, adjoin a
vertex $p\in\mathcal P_1$ with no edges to $F_0$, and require $q$ to
meet just $p$. For even $I_i\subseteq F_0$ take $T_i=I_i\cup\{p\}$.
Then $S_i=\ker A[I_i]$. For every nonedge $\{a,b\}$ the wedge is
$a_a\wedge a_b$, a different basis wedge for each pair, even when
vertices are shared. This proves the claimed independence once the
variation assertion is shown. One can reach every $s\ge2$ in (3)
at $r=1$ by adjoining $s-2$ disjoint isolated edges to a nonedge
before adjoining $p,q$. The [two-prime problem](HECKE_RADO_PRIME_ROWS.md)
has a different kernel. When $s=1$ and the pair is a nonedge,
the moving vertex itself contributes a class.

### The local comparison

We give the argument in a form that also applies to the auxiliary
varieties in Section 4. Compare the twists for two different primes
$q,q_0$ in a refined row. The relative character $\chi$ is that of
$q q_0$. It is locally trivial at $2,\infty,431$ and the old vertices.
In general let $W=B[2]$ be the common marked module and $e$ its
pairing. Assume the varieties have good reduction outside the old
places and $q,q_0$, that $W$ is unramified at $q,q_0$, and that
the two common classes $x,y$ are zero locally at **both** primes.
Take representatives unramified outside the old places. Such
representatives exist here since at unramified places the inertia
values of a cocycle are independent of its representative.

Choose a continuous primitive
\[
 d\gamma_{xy}(g,h)=e(x(g),g y(h)).
\]
Local Kummer isotropy on one twist and Brauer reciprocity give
existence. We may make it unramified outside the old places.
At any further odd prime the restriction to inertia is a character,
and if nontrivial we subtract the character of the square root of
that prime. Only finitely many adjustments are needed. Vanishing
on inertia gives descent there by the coboundary equation.
For $\sigma$ at either new prime define
\[
 \psi_{xy}(\sigma)=\gamma_{xy}(\sigma)+e(P,y(\sigma)),\qquad
                    (\sigma-1)P=x(\sigma).                        \tag{5}
\]
This is independent of $P$ since $y(\sigma)$ too is in
$(\sigma-1)W$. We claim
\[
 (C_1(q)+C_1(q_0))(x,y)
       =\psi_{xy}(\operatorname{Fr}_q)+\psi_{xy}(\operatorname{Fr}_{q_0}).
                                                                    \tag{6}
\]

[Morgan, Proposition 3.3](https://arxiv.org/pdf/2309.02374#page=10)
assumes no fixed vectors at new ramified primes, which fails here.
We adapt its proof, equations (3.5)–(3.6). By
[Morgan–Smith, §8.2, (8.4)](https://arxiv.org/pdf/2206.13403#page=35)
the sum on the common Selmer classes is the pairing for the
diagonal and sum sequence
\[
  0\longrightarrow W\longrightarrow
     \operatorname{Ind}_{\mathbb Q(\sqrt{q q_0})}^{\mathbb Q}W
     \longrightarrow W\longrightarrow0
\]
with respectively the sum, induced Kummer and intersection local
conditions. This comparison allows bad reduction at $q_0$.
In the two geometric coordinates use the global cochain lift
$f=(x,0)$. Its differential is the diagonal of $\chi\cup x$.
Thus $\chi\cup\gamma_{xy}$ supplies the correction cochain for
the Cassels–Tate formula. Use $f$ locally where $\chi$ splits.
At all remaining good odd unramified places lift the Frobenius
value of $x$ through the sum map to define an unramified cocycle
$f_v$. This satisfies the induced Kummer condition. The entire
local two-cocycle factors through the residue group and has zero
invariant. The global cochain $f$ itself need not be a cocycle there. At $v=q,q_0$ choose
$P$ with $x=dP$ locally and use $d(P,0)$. This lift has zero
class, hence always satisfies the local condition. Its difference
from $f$ is the diagonal of $\chi\cup P$. The local term is
\[
     \operatorname{inv}_v\big(\chi\cup(\gamma_{xy}+e(P,y))\big).
\]
The inner character is unramified, since its differential vanishes
and all three inputs are unramified. Pairing it with the ramified
quadratic character gives its Frobenius bit. This proves (6).
In particular no choice of inverse of $\sigma-1$ is needed.

The evaluations factor through a finite Galois quotient by continuity.
On the stated locus (5) is a class function. For a conjugate
$g\sigma g^{-1}$ take $gP+x(g)$ in place of $P$. The cocycle
identity gives the required equation for this vector. Writing
$\tau=g\sigma g^{-1}$, the change in $\gamma$ is
\[
 e(x(g),g y(\sigma))+e(x(g),(1+\tau)y(g))
                   +e(g x(\sigma),\tau y(g)).
\]
Expanding the change in the second term of (5) gives the same
expression since $g x(\sigma)=(1+\tau)gP$.

### Relations and uniformity

For Theorem 1 choose a common linear section to cocycles on $U_0$.
For any relation $\sum x_i\wedge y_i=0$ on pairs from the individual
spaces, $\sum x_i\otimes y_i$ is a sum of squares $w\otimes w$.
On $V$ the invariant quadratic form $Q$ equal to one away from
zero polarizes to $e$. A primitive for a square is $Q(w(g))$.
Every class in $U_0$ is locally zero at both new primes. Take
linear choices of $P$ there. Then $e(P,w(\sigma))=Q(w(\sigma))$
by invariance. The sums of the two sets of primitives differ
by a quadratic character unramified outside the old places.
Its two Frobenius values agree by the refinement. This proves all
the asserted relations in (6). No cup product between unrelated
spaces has been assumed to vanish.

We will also use the following evaluation argument in higher steps.
For any finite-dimensional $U'\subset H^1(\mathbb Q,V)$, evaluation
of cocycles on the subgroup fixing $V$ fills
$\operatorname{Hom}(U',V)$. Indeed $H^1(S_3,V)=0$ by the normal
subgroup of order three with zero invariants. A proper joint image
would be a proper submodule of a sum of simple copies of $V$,
annihilated by a nonzero combination of coordinates since
$\operatorname{End}_{S_3}V=\mathbb F_2$. Inflation-restriction
excludes this. The same image occurs on further fixing any finite abelian
extension of $\mathbb Q$, since the module has no trivial quotient.

Choose $h,h'$ fixing $V$ with evaluations $x\mapsto\alpha(x)v$,
$x\mapsto\alpha'(x)v'$ on $U_0$, where $e(v,v')=1$.
Their commutator kills every $V$-cocycle and every abelian label.
On the subgroup fixing the module the cocycles are additive, so
the coboundary equation gives
\[
 \gamma_{xy}([h,h'])=e(x(h),y(h'))+e(x(h'),y(h)).
\]
Multiplying Frobenius by this commutator fixes the row and
congruences and adds $(\alpha\wedge\alpha')(x\wedge y)$ to (5).
These translations span $L^\vee$ by restriction from $\bigwedge^2 U_0$. On a common finite quotient
the multiplication is a bijection of elements. Both the conditions
and the outputs are conjugacy invariant, so Chebotarev gives equal
densities for all translates. This proves Theorem 1, using (3) for
the bit assertion. The argument follows [Volume IV, Theorem G](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex)
after the change of local hypotheses in (6).

## 3. Prescribing every finite height

A history of length $H$ on $S$ starts at $F_1=S$, chooses an
alternating form on $F_1$, then one on its radical, and so on by
(2). On zero the only choice is zero. Let $\mu$ be the law obtained
by choosing the forms uniformly at each step, independently on
the different spaces given the past. This is a finite probability
space with positive mass on every such tuple of histories.

**Theorem 2 (one varying prime at any fixed height).**
Let $F_0\subset\mathcal P_1$ be finite and $I_i\subseteq F_0$ a
finite list of even subsets whose $S_i=\ker A[I_i]$ satisfy (4).
Fix $H\ge1$. There are $2H-1$ further fixed vertices in
$\mathcal P_1$, with product $P$, and a positive natural density
set $\mathcal Q\subseteq\mathcal P_3$ specified by a finite
Frobenius condition, with the following properties.

* The extra vertices together with $q\in\mathcal Q$ form $H$
  disjoint edges with no other edges among them or to $F_0$.
  The two-Selmer spaces on $n_i(q)=Pq\prod I_i$ are $S_i$.
* Every tuple of histories through step $H$ occurs for a set
  of $q$ of positive upper density among primes, all with these
  same fixed vertices. More precisely, for any $\varepsilon>0$
  the vertices and $\mathcal Q$ can be chosen so that along a
  single unbounded sequence of cutoffs $X$ the distribution
  on $\mathcal Q\cap[1,X]$ has total variation distance less than
  $\varepsilon$ from $\mu$.

In particular take all nonedges in $F_0$. Independently assign
each nonedge $\{a,b\}$ a number $r_{ab}\in[1,H]$. With **one**
choice of $q$ for the whole assignment, (3) holds on all
$n=abPq$ with
\[
                  v_2(c(abPq))=H+1+r_{ab}.                         \tag{7}
\]
The target event has model mass $2^{-\sum r_{ab}}$. Old edges
always have valuation $H+1$ and trivial two-primary group. More
generally for each $S_i$ choose any list of $\dim(S_i)/2$ integers
$r$ in $[1,H]$. Decompose the space into planes, giving each
plane its first nonzero form at its assigned step and taking
cross terms zero. Equations (1)–(2) give rank zero, the direct
sum of the corresponding pairs of cyclic groups, and valuation
$|I_i|/2+H+\sum r$. Independent old vertices give arbitrary even
dimension. No claim is made here of a higher natural density
for a fixed pool.

### Why extra pairs are needed in this proof

[Volume IV, Theorem H](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex)
compares two twists by passing to a Weil restriction and lowering
the pairing index. Its varying primes are three-cycles with
vanishing local cohomology. The [existing common twist result](HECKE_RADO_COLOURS.md)
uses this freedom. [Volume V, the tower construction](../../results/hecke-algebras-and-arithmetic-at-2/volume-v/paths.tex)
uses transpositions for a different aim, keeping rational Selmer
groups zero while increasing the exponent over fields. Here the
local cohomology at every varying vertex has dimension two on $V$.
We need the old classes to survive without any new ones, including
on the restrictions used in comparisons. We arrange this by
selecting a pair of vertices for each step, preparing finitely
many alternatives for all steps but the last. The order of
selection is essential.

## 4. Preserving the marked spaces over comparison fields

Let $D$ be a product of some old vertices, all in $\mathcal P_1$.
Allow a totally real multiquadratic field $K$ generated by square
roots of products of disjoint pairs of old vertices, split at 2
and 431. Include $K=\mathbb Q$. Consider
\[
  B=\operatorname{Res}_{K/\mathbb Q}(E_D)_K,\qquad
  W=B[2]=V[\operatorname{Gal}(K/\mathbb Q)],\qquad \pi:W\to V
\]
where $\pi$ sums the coordinates. The residual action and translations
of the indices act together. The pairing is the orthogonal sum over
the coordinates. The product polarization has a rational theta
divisor given by the sum of the origin divisors. The augmentation
filtration of the group algebra has trivial graded action of the
two-group, so $W$ has a filtration with factors $V$, in particular
no rational invariants. These facts persist under quadratic twisting.
Write $T_B=\operatorname{Sel}_2(B)$.

**Lemma 3 (adjoining an edge).**
For any finite collection of these $B$ one can adjoin a new
$p\in\mathcal P_1$ and then arbitrarily many alternatives
$u\in\mathcal P_1$, or at the last step $u=q\in\mathcal P_3$.
For each alternative the new vertices meet each other and have
no edges to old vertices. They split in every $K$. Every $T_B$
localizes to zero at both, and twisting $B$ by $t=pu$ in the first
case or $t=-pq$ in the last keeps exactly $T_B$ with its marking.
The alternatives may be taken from a fixed positive density
Frobenius set after $p$ is fixed.

### Selection

For $p$ and ordinary $u$ require residue 1 modulo 8 and every old
vertex. For final $q$ take residue $-1$ at these moduli. Take
residue 13 modulo 431 throughout, a nonsquare. Thus all the
$K$ split at these primes by reciprocity. The product $t$ is
locally square at 2 and old vertices, and unramified at 431.
Fix a residue of $u$ modulo $p$ as well, say 1.

To see compatibility, take the joint field cut out by $V$, the
compositum $K_*$ of the old fields, all basis cocycles of the $T_B$
and all old $a_v$. Over $\mathbb Q(V)K_*$ its group embeds in a
sum of copies of $V$ as a module for $S_3$ acting trivially on
$K_*$. Indeed every $W$ restricts to such a sum under this action,
and conjugation on cocycle evaluations is the module action.
The real field $K_*$ is disjoint from $\mathbb Q(V)$ by the
imaginary sign field. There is no trivial quotient in this kernel,
so the maximal abelian subfield is precisely
$\mathbb Q(\sqrt{-431})K_*$. Complex conjugation has the required
image there. Its image in the joint field can therefore be combined
with the indicated cyclotomic labels. At this element every old
cocycle value lies in $(\sigma-1)W$ since complex conjugation
acts by a transposition on each copy and
$H^1(\langle\sigma\rangle,W)=0$ for this involution.
The old unramified classes then vanish locally. This supplies $p$.

For $u$ impose the same vanishing and require a nonzero localization
of $a_p$. Inertia at $p$ acts trivially on the old joint field
but has a nonzero value on $a_p$. Its commutator with a lift of a
residual three-cycle still has nonzero value there, since the
three-cycle minus one is invertible. This commutator fixes the
old field and all abelian labels. Its conjugates span $V$ on
$a_p$, so the localization can be prescribed in the quotient by
$\sigma-1$. Chebotarev now gives the assertion, taking the set
defined by the congruences, splitting and localization conditions
alone. In particular no pairing value is fixed in defining this set.

### Why no new classes enter

By [Morgan–Smith, Theorem 4.5 and Example 4.6](https://arxiv.org/pdf/2206.13403#page=13),
Shapiro respects the Kummer conditions. Work over $K$ on $E_D$.
Away from $p,u$ the local conditions agree after twisting. At
old vertices and at 2 use local squareness. At 431 use splitting
and the unchanged Kummer line for an unramified twist with
multiplicative reduction of discriminant valuation one, as in
§6 of the modular form paper. At real places $H^1(\mathbb R,V)=0$.
Every remaining finite place away from $p,u$ has good unramified
conditions. At $p,u$ all the old classes are locally zero.
Consequently $T_B$ embeds in the new space.

Project the new space to the ramification coordinates over $p,u$.
Its kernel is $T_B$ by transversality. Its image is stable under
$G=\operatorname{Gal}(K/\mathbb Q)$, since both curves descend.
A nonzero image contains a nonzero invariant vector, by the
fixed vector property of a two-group in characteristic two.
The two primes split completely, so such a vector has constant
entries $\lambda$ above $p$ and $\mu$ above $u$. Subtract
the restrictions of $\lambda a_p+\mu a_u$ from a preimage.
Away from $p,u$ these restrictions obey the old conditions.
At every old vertex they vanish by the prescribed nonedges and
reciprocity. This includes all possible ramification of $K$ or $D$.
At the other places use the base Kummer conditions and restriction.

The difference now has unramified localizations above $p,u$, hence
belongs to $T_B$ and is zero locally there. But the subtracted
combination has coordinates $(\mu,\lambda)$ over $p$ and
$(\lambda,\mu)$ over $u$, since the new pair is an edge. Membership
in both new ramified lines forces $\lambda=\mu=0$, a contradiction.
This proves Lemma 3. In particular we did not infer preservation
over $K$ from preservation over $\mathbb Q$.

### A finite array of choices

Fix an integer $L\ge2$ for the number of alternatives. Start with
$E_{\prod I_i}$ for all $i$. At step $k<H$ apply Lemma 3 to the
entire current list, treating every vertex chosen so far as old.
Take a common $p_k$ and $L$ distinct alternatives $u$ with
$t_k(u)=p_k u$. For the next step retain the old list and include,
for every current $B$, all its twists $B^{t_k(u)}$ and every
\[
  \operatorname{Res}_{\mathbb Q(\sqrt{uv})/\mathbb Q}
                    (B^{t_k(u)})_{\mathbb Q(\sqrt{uv})}
                          \quad(u\ne v\text{ in this step}).       \tag{8}
\]
The ratio of the two twist parameters has square class $uv$.
Each path through these operations uses at most one pair per
step. The pair fields on that path are independent by ramification.
They are real and split at 2 and 431 by the congruences. Transitivity
of restriction and disjointness put every entry in the form required
by Lemma 3. The list is finite however large $L$ is. The adjacencies
between alternatives of the same step are immaterial. At step $H$
take $p_H$ and the whole final set $\mathcal Q$ of Lemma 3 with
$t_H(q)=-p_H q$. For each earlier choice the marked two-Selmer
space is unchanged under every subsequent sequence of twists.
A new restriction (8) can have a larger space. It is included
before making any later choices precisely for that reason.

The dimensions on a single path have a bound independent of $L$.
Its module has at most $2^{H-1}$ factors $V$ and its bad places,
including 2 and infinity, lie in a set $\Sigma$ of size bounded
in terms of $F_0,H$ alone. The primes of unused alternatives
need not be in $\Sigma$. For $V$ the global $H^1$ unramified
outside $\Sigma$ injects into the sum over $\Sigma$ of local
$H^1$ modulo base Kummer conditions by base vanishing.
Local dimensions are bounded by the local Euler characteristic
formula and duality, with 2 and infinity fixed. The same bound
times the number of factors works for $W$ by the long exact
sequences on the Galois group unramified outside $\Sigma$.
This bounds every $T_B$ on a path, since Selmer classes are
unramified at the remaining places.

## 5. Lowering the pairing index

We prove the distribution claim on this finite array. The
comparison and commutator below are the ones in
[Volume IV, proof of Theorem H](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex).
We include the details to justify using the new primes, simultaneous
conditions at unused alternatives and a single final prime limit.

### A comparison identity

Take two choices $u,v$ at the same earlier step and write $B_u,B_v$
for the twists of $B$ there. Suppress any common subsequent twist.
Let $A'$ be (8) with that common twist too. The map
\[
 \phi:B_u\times B_v\longrightarrow A',\qquad
                   (P,Q)\longmapsto(P+Q,P-Q)
\]
in geometric coordinates descends because the other coset switches
the two target factors and negates the relative identification of
the source factors. For product polarizations $\phi^\dagger\phi=[2]$.
On two-torsion $\phi$ kills the diagonal and
$\phi^\dagger=(\rho,\rho)$ with $\rho$ the sum of the two blocks.
Write $\rho$ also for the induced cohomology map.

For $j\ge2$ take $x,y$ in both $j$-th spaces and put
$T=F_{A',j-1}$, $C=C_{A',j-1}$, $K_0=\ker(\rho|_T)$.
There are lifts $X,Y\in T$ of $x,y$ orthogonal to $K_0$, and
for any such choices
\[
                  C_{u,j}(x,y)+C_{v,j}(x,y)=C(X,Y).              \tag{9}
\]
Indeed lift $(x,x)$ to a pair $w$ in the $2^j$-Selmer groups.
Then $2^{j-1}\phi w=0$, so $X=2^{j-2}\phi w$ is in $T$.
Applying $\phi^\dagger$ gives $(x,x)$, and
$C(X,k)=\langle w,\phi^\dagger k\rangle_{\rm CT}=0$ for $k\in K_0$.
For the analogous lift $w'$ of $(y,y)$,
$C(X,Y)=2^{j-2}\langle\phi w,\phi w'\rangle_{\rm CT}
=2^{j-1}\langle w,w'\rangle_{\rm CT}$ by
[Morgan–Smith, Theorem 1.3(ii) and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5).
Two allowed lifts differ in $K_0\cap K_0^\perp$, proving
independence. Adding $\rho^*\beta$ to $C$ preserves the lift
tests and adds exactly $\beta(x,y)$ to the right of (9).

### The cancellation needed

At an intermediate stage take $d$ disjoint pairs of alternatives
from distinct earlier steps, one pair from each step already
compared. For $J\subseteq[d]$ write $K_J$ for the compositum of
their pair fields with indices in $J$ and $\pi_J$ for the sum on
$W_J=V[\operatorname{Gal}(K_J/\mathbb Q)]$. Take a list of entries
from the array at this stage, each over some $K_{J_i}$, and apply
the remaining $j-1$ ordinary choices and the final twist to each.
We allow any fixed bound on the length of the list, independent
of $L$. Keep the same markings throughout.

**Lemma 4 (cancellation on the array).**
Fix earlier forms through step $j-1$ on this list. This fixes
the $F_{i,j}$. For $t_i\in\bigwedge^2 F_{i,j}$ put
\[
 t_*=\sum_{J_i=[d]}(\bigwedge^2\pi_{J_i})t_i
                   \quad\text{in }\bigwedge^2 H^1(\mathbb Q,V).
\]
Use the function $f=(-1)^{\sum_i C_{i,j}(t_i)}$ on that event
and zero elsewhere. If $t_*\ne0$, then
\[
 \limsup_{X\to\infty}\ \sup_{|w|\le1}
 \left|\mathbb E_{\mathbf u}\mathbb E_{q\in\mathcal Q,\ q\le X}
                       w(\mathbf u) f(\mathbf u,q)\right|
                       \le \delta_j(L),\qquad \delta_j(L)\to0.      \tag{10}
\]
Here $\mathbf u$ ranges uniformly over the $j-1$ remaining
ordinary choices. The weight may depend on $X$ and these choices,
but is independent of $q$. The bound depends only on $F_0,H$ and
the length bound, in addition to $j,L$. No uniformity in the
prime cutoff before taking the limit is required.

For $j=1$ all classes of the list are locally zero at $q,q_0$
by Lemma 3. Apply (6) to every entry, including $p_H$ among
the old places. The relative character splits there by the fixed
congruence. Take $h,h'$ fixing $V$ and every old pair field,
with prescribed evaluations on the span of the projected classes
as in Section 2. At a member of pair $k$ choose inertia $g_k$
acting on that pair and trivially on the other $d-1$ pairs.
It fixes $V$. Put $b_0=h$ and $b_k=[g_k,b_{k-1}]$. Each $b_k$
fixes all the modules, including those outside the selected list,
since $b_0$ fixes them and their action kernels are normal. For
each selected cocycle $x$,
\[
                     x(b_k)=(g_k-1)x(b_{k-1}).
\]
Thus $x(b_d)=0$ if an index is missing. For the full set the
product of the differences is the group norm in characteristic
two, giving the constant vector with entry $(\pi_J x)(h)$.

The commutator $[b_d,h']$ now kills **every** cocycle used to
select $\mathcal Q$, including those on other paths and $a_{p_H}$,
because both elements act trivially on each such module. It also
fixes the congruences. Its effect on (5) for a full set is
\[
 e((\pi_J x)(h),(\pi_J y)(h'))+
 e((\pi_J x)(h'),(\pi_J y)(h)).
\]
Indeed pairing a constant vector with a vector of entries uses
the sum of those entries. On the other sets it gives zero.
As in Section 2 these operations yield every translation
\[
     C_i\longmapsto C_i+\pi_{J_i}^*\beta
            \quad(J_i=[d]),\qquad C_i\longmapsto C_i
            \quad(J_i\ne[d]),                                     \tag{11}
\]
where $\beta$ is alternating on the span of the projected
classes. Choose $\beta(t_*)=1$. Chebotarev gives cancellation
on $\mathcal Q$ by this sign change, proving (10) with
$\delta_1=0$. All choices of sections are harmless on the
subgroup fixing the modules.

For $j\ge2$ write $\mathbf u=(u,\mathbf v)$. Apply Cauchy–Schwarz
to the average over $(\mathbf v,q)$, leaving $u$ inside the
square. The square of the quantity inside (10) is bounded by
\[
 \frac1L+\frac1{L^2}\sum_{u\ne v}
 \left|\mathbb E_{\mathbf v,q}
 w(u,\mathbf v)\overline{w(v,\mathbf v)}
                 f(u,\mathbf v,q)f(v,\mathbf v,q)\right|.         \tag{12}
\]
For a distinct pair add its field as index $d+1$. For each old
entry put its two twists and (8) in a new list. The twists omit
the new index and the restriction adds it, with projection
$\pi_{J_i}\rho$.

Partition the product of the two $f$'s by all histories on the
new list through step $j-2$. In each part it is a bounded function
of the step $j-1$ forms. Indeed the two old indicators are now
tests on the twists, and on their common event (9) computes the
sign, expanding each $t_i$ into simple wedges. On formal tuples
of forms put this function equal to zero if either indicator
fails or a required orthogonal lift fails to exist. These rules
agree with the original product on actual tuples.

Use (11) on the new full sets. It fixes both indicators, and it
preserves the lift tests since the added forms factor through
$\rho$. On successful lifts it multiplies the sign by
$(-1)^{\beta(t_*)}$. If the tests can succeed, the projected
span contains all projected inputs needed for $t_*$ by the lift
equations. Choose $\beta(t_*)=1$ there. If the tests always
fail the function is zero. Thus Fourier expansion on the finite
space of step $j-1$ forms involves only characters nontrivial on
the new translations, since the function changes sign under one
of them. Each character has nonzero new projected sum and (10)
applies one step lower with the new earlier history and weight
$w(u,\mathbf v)\overline{w(v,\mathbf v)}$.

The number of parts and characters is bounded independently of
$L$ by Section 4, with list length at most tripled in each reduction.
Fourier coefficients have modulus at most one. For each fixed $L$
there are finitely many pairs in (12), so we may first take the
limsup in $X$. This gives
$\delta_j(L)^2\le L^{-1}+C\delta_{j-1}(L)$ as an available bound,
using the enlarged length bound on the right. It tends to zero.
This proves Lemma 4.

### Fixing every choice except the last prime

For step $j\le H$ fix the first $H-j$ choices arbitrarily, use the
last $j$ steps and take $d=0$. The initial spaces are unchanged.
By (4) each nontrivial character at step $j$ has $t_*\ne0$,
since the exterior squares of the surviving subspaces inject into
those of the original spaces. Average (10) over the fixed choices.
There are finitely many for fixed $L$, and weights on the entire
ordinary array are still allowed.

For clarity let $\nu_{\mathbf u,X}$ denote the empirical history
law for one complete ordinary choice $\mathbf u$ with $q$ uniform
in $\mathcal Q$ up to $X$. For each earlier event $A$ specifying
the entire past and each next tuple $c$ among $N_A$ formal
possibilities, Fourier inversion expresses
$\mathbf1_{A,c}-\mathbf1_A/N_A$ as an average of the nontrivial
characters times $\mathbf1_A$ with coefficients of modulus at
most one before division by $N_A$. Take the weight to be the
sign of the conditional average of this difference for each
$\mathbf u,X$, with sign zero at zero. Thus (10) bounds the
mean absolute difference. Starting with mass one and iterating
this estimate over the finite history tree gives
\[
 \lim_{L\to\infty}\limsup_{X\to\infty}
     \mathbb E_{\mathbf u}
     \|\nu_{\mathbf u,X}-\mu\|_{\rm TV}=0 .                         \tag{13}
\]
This use of weights is what allows one fixed set of primes to
work for all assignments.

Choose the tolerance smaller also than half the smallest model
atom. Take $L$ large enough in (13). At every sufficiently
large cutoff there is an ordinary choice within that tolerance.
There are only $L^{H-1}$ choices, so one recurs along an unbounded
sequence. Its fixed vertices, together with $p_H$, give $P$.
Every atom has positive relative frequency along those same
cutoffs, and $\mathcal Q$ has positive natural density among
primes. This proves Theorem 2. The argument gives neither a
bound for the first successful prime nor convergence of all the
higher frequencies along all cutoffs.

## 6. Direct coefficient checks

Here the prime 181 is matched to $q$ and the remaining nonedge
is $\{13,137\}$. Every example has the same labelled graph.
The last column uses (1)–(3), with $s=2$.

| $q$ | $n=13\cdot137\cdot181\cdot q$ | $c(n)$ | $r$ in $(\mathbb Z/2^r)^2$ |
|---:|---:|---:|---:|
| 367 | 118306487 | 8 | 1 |
| 487 | 156989807 | −208 | 2 |
| 47 | 15150967 | 32 | 3 |
| 6607 | 2129839127 | −320 | 4 |
| 6011 | 1937711971 | −128 | 5 |

A separate example has $13,317$ as nonedge and $89,7451$ as the
only edge. Here $c(2732795819)=512$ gives $r=7$. These examples do not establish a uniform bound on the number
of primes for all heights.

For simultaneous readings take the three nonedges from 13 to
$b=73,181,193$ in that order. Now 137 meets $q$ and is isolated
from the four old vertices. The three entries are
$c(13\cdot b\cdot137\cdot q)$. In each position a one in the
last column certifies rank zero and exactly $(\mathbb Z/2)^2$.

| $q$ | $b=73$ | $b=181$ | $b=193$ | bits after division by 8 |
|---:|---:|---:|---:|:---:|
| 2963 | 0 | 80 | 112 | 000 |
| 71 | −32 | 0 | −40 | 001 |
| 3779 | −80 | −40 | 0 | 010 |
| 19219 | −16 | 280 | 1512 | 011 |
| 2879 | −8 | 32 | −112 | 100 |
| 787 | 40 | 272 | −56 | 101 |
| 419 | −56 | −8 | 16 | 110 |
| 2039 | 8 | −8 | −24 | 111 |

One small pool even gives all **nine** ordered pairs of exponents
through three. Take $n_b=13\cdot137\cdot b\cdot q$ with $b=193,317$.
Again $q$ meets just 137. Each column has a two-dimensional kernel,
and $r_b=v_2(c(n_b))-2$. For both twists the rank is zero and the
two-primary group is $(\mathbb Z/2^{r_b})^2$.

| $(r_{193},r_{317})$ | $q$ | $c(n_{193})$ | $c(n_{317})$ |
|:---:|---:|---:|---:|
| (1,1) | 787 | −56 | −56 |
| (1,2) | 271 | −56 | 48 |
| (1,3) | 71 | −40 | −32 |
| (2,1) | 2843 | −80 | −8 |
| (2,2) | 2879 | −112 | −16 |
| (2,3) | 5419 | 368 | −32 |
| (3,1) | 8563 | 160 | −8 |
| (3,2) | 19927 | 32 | 48 |
| (3,3) | 1567 | 32 | −96 |

These are single witnesses at four prime factors. The general
construction at height three uses eight factors per nonedge and
gives infinitely many witnesses per prescription.

The [replay](hecke-slice-profiles/replay/check_sha_programming.py)
checks primality, residue classes, 96 edge tests and 45 distinct
four-prime coefficients. It reconstructs the [Brandt line](../../unpublished/universal-binary-codes/verify.py)
and uses the [counting interface](../combinatorics/replay/check_pfaffian_coefficients.py)
to enumerate [ternary lattice vectors](hecke-slice-profiles/replay/prime_spin_theta.cpp).
For fixed pairs it tests $c(3ab)/2\bmod 2$ and for pairs meeting
$q$ it tests $c(aq)/2\bmod 2$. The group identifications use the
proof. The replay performs no separate descent computation. A zero coefficient
is used only for a zero bit. Run from the repository root with
SageMath 10.9 and g++ 13.3 or compatible versions.

```
sage -python research/arithmetic/hecke-slice-profiles/replay/check_sha_programming.py
```

The direct checks are finite internal evidence. The unrestricted
results rest on the arguments above. The bare two-prime row,
a fixed number of vertices for all heights and a natural density
at every higher step remain outside these arguments.
