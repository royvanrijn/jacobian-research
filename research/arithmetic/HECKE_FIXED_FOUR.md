# The second pairing with four prime factors at 431

Fix the nonedge $13,137$ in the [prime graph](HECKE_RADO_VALUES.md).
One increasing sequence of third primes $p_i$ supports **every
finite binary word**. For infinitely many common $q$ the twists
$E_{-13\cdot137\cdot p_iq}$ at the selected positions stop at
the second pairing or survive it as prescribed. Section 7 proves
more. Two increasing prime sequences realize any countable binary
matrix, with one prime for each row and one for each column.

There is also an individual result with **at most two exceptions** in
the third prime. For all other choices of an isolated third vertex $p$,
infinitely many primes meeting just $p$ give rank zero and two-primary
Tate–Shafarevich group $(\mathbb Z/4)^2$. No additional prime occurs
in any of these twists. Among $73,181,193$ at least two work. The
individual case $181$ remains open. For $p,q$ varying together see
[the unconditional quarter law](HECKE_FOUR_QUARTER.md).

## 1. The question and the result

Use $E_D=[1,-1,1,-9,-8]^{(D)}$, $V=E_1[2]$, and
$\mathcal P_i=\{p\text{ prime}:p\equiv i\bmod4,\ (p/431)=-1\}$.
Write $A$ for the adjacency matrix and $a_v$ for the marked class
of vertex $v$. All vector spaces are binary. Use $B_D$ for the
first Cassels–Tate form on $\operatorname{Sel}_2(E_D)$ and $B_D^{(2)}$
for the second form on its radical. The [pairing and coefficient
comparison](HECKE_SHA_PROGRAMMING.md), equations (1)–(3), gives the
following exact interpretation.

Take **any** two distinct nonadjacent $a,b\in\mathcal P_1$.
Let $p\in\mathcal P_1$ be different from both and adjacent to
neither. Keep $p$ fixed and take
\[
  \mathcal R_p=\{q\in\mathcal P_3:A_{aq}=A_{bq}=0,\ A_{pq}=1\}.
\]
The two-Selmer space at $D=-abpq$ is
$S=\langle x,y\rangle$, $x=a_a,\ y=a_b$. Put
\[
  r_p(q)=v_2(c(abpq))-2,
\]
with value $\infty$ at zero, using the [level 1724 form](../../unpublished/universal-binary-codes/main.tex).
For finite $r\ge1$, the event $r_p(q)=r$ is equivalent to
$\operatorname{Sha}(E_D/\mathbb Q)[2^\infty]\simeq(\mathbb Z/2^r)^2$.
Indeed a group of this type already exhausts the two dimensions
modulo two, forcing rank zero. Conversely finite length determines
the two cyclic factors by the alternating lifting rule. In particular
$r_p(q)=2$ means $c(abpq)\equiv16\bmod32$, or equivalently
$B_D(x,y)=0$ and $B_D^{(2)}(x,y)=1$.

The target for $(a,b,p)=(13,137,181)$ is natural density $2^{-r}$
inside $\mathcal R_p$ for each $r\ge1$. The first step has density
$1/2$ by [the first row law](HECKE_SHA_PROGRAMMING.md). The next
infinitude question is open here. [Smith, Theorem 1.5](https://arxiv.org/pdf/2207.05674#page=4)
uses all nonzero integer twist parameters ordered by absolute
value. The curve has no rational two-torsion, as in case (1) of
Assumption 1.1. The theorem's limiting law for successive Selmer
ranks gives no error term on this zero-density subfamily.
The [prepared construction](HECKE_SHA_PROGRAMMING.md) uses six
prime factors at height two. The [comparison across base twists](HECKE_PRIME_PAIRING.md#what-the-difference-law-implies-for-one-moving-prime)
uses three-cycles, where the full local cohomology vanishes.
Here the varying prime contributes an extra class in the comparison.
We use two observable pairing entries to handle that class.

Partition the third primes by
\[
             \tau_p=B_{abp}(x,y)\in\mathbb F_2.
\]
Both types have positive natural density by [Lemma 8.2](../../unpublished/universal-binary-codes/main.tex)
with zero row on $a,b$ and moving prime in $\mathcal P_1$.
For primes in $\mathcal R_p$ write $P_p(X)$ for the proportion
through $X$ with $r_p(q)=2$, and $T_p(X)$ for the proportion with
$r_p(q)>2$, including zeros. All prime limits below use a common
upper bound on $q$ and each finite list of third primes stays fixed.

**Theorem 1 (an exceptional set for the third prime).**
For any two distinct $p,t$ of the same type, and for either choice
$U_p=P_p$ or $T_p$ and independently $U_t=P_t$ or $T_t$,
\[
                 \liminf_{X\to\infty}(U_p(X)+U_t(X))\ge 1/32.       \tag{1}
\]
Thus in each type at most one third prime fails to have both
events of relative upper density at least $1/64$. For any finite
list $J$ of one type,
\[
       \limsup_{X\to\infty}\ \sum_{p\in J}
                  \big(P_p(X)-1/4\big)^2\ \le\ 1/2 .               \tag{2}
\]
In particular along **any prescribed common sequence of cutoffs
on which the individual frequencies converge**, the limiting
deviations within each type are square summable, with total square
sum at most $1/2$. This gives no individual limit by itself.

## 2. First forms on overlapping rows

Work throughout on $q$ missing $a,b$. Define
\[
        \theta(q)=B_{-abq}(x,y)+B_{ab}(x,y).
\]
For every $p$ as above,
\[
                B_{-abpq}(x,y)=\tau_p+\theta(q).                  \tag{3}
\]
To see this, compare insertion of $p$ before and after twisting
by $-q$. Use the [sum and intersection comparison](https://arxiv.org/pdf/2206.13403#page=35)
and the cochains in [Section 8.2 of the coding paper](../../unpublished/universal-binary-codes/main.tex).
The two comparisons use the same character of $p$ and the same
inputs. At $p,q$ the inputs are locally zero and the same
coboundary lifts work. At every other place where the character
splits use the split lift. At the remaining places it is unramified
quadratic, and $-q$ is a local unit at the finite ones. At odd
places any such unit becomes square over the unramified quadratic
extension. At two, $-q\equiv1\bmod4$ is already square or defines
the unramified quadratic extension. Thus the induced Kummer
conditions agree by Shapiro. This proves equality of changes
without a residue restriction on $p$ or $q$ beyond the stated ones.

For one fixed type $\tau$ let $\mathcal Q$ be the primes missing
$a,b$ in $\mathcal P_3$ with $\theta(q)=\tau$. On the primes
missing $a,b$ this last bit is fair even after fixing the row at
all other listed vertices by the single-space part of Lemma 8.2.
Hence in $\mathcal Q$ the indicators $I_p=A_{pq}$ for $p\in J$
are independent fair bits in natural density. For $I_p=1$ the
plane $S$ survives to the second form by (3). Write
\[
         b_p=B_{-abpq}^{(2)}(x,y),\qquad f_p=(-1)^{b_p}.
\]
The signs are only used where $I_p=1$ in $\mathcal Q$. For this
conditional law $b_p=1$ is the desired stopping event.

## 3. Comparing two third primes

For distinct $p,t$ of this type set $K=\mathbb Q(\sqrt{pt})$ and
\[
  R=\operatorname{Res}_{K/\mathbb Q}(E_{abp})_K,\qquad
  W=R[2],\qquad 0\longrightarrow V\xrightarrow{\Delta}W
                         \xrightarrow{\pi}V\longrightarrow0 .
\]
The maps are diagonal and sum. The two geometric coordinates have
the orthogonal sum Weil pairing. The modules and maps persist under
the twist by $-q$. In particular diagonal is adjoint to sum.
Write $T=\operatorname{Sel}_2(R)$ and $T_q=\operatorname{Sel}_2(R^{(-q)})$.
The product polarization has a rational theta divisor and $W$
has no rational invariants, as in the
[proof over comparison fields](HECKE_SHA_PROGRAMMING.md#4-preserving-the-marked-spaces-over-comparison-fields).

**Lemma 2 (a comparison on fixed classes).**
On $q\in\mathcal Q$ with $I_p=I_t=1$ there are lifts
$X,Y\in T\cap T_q$ of $x,y$ through $\pi$, locally zero at $q$.
They can be chosen from a fixed finite list by Frobenius conditions.
Put $r=\Delta(a_p+a_t)$, $s=\Delta a_q$ and let $C$ be the
first pairing on $T_q$. Then
\[
  D_{pt}=(C(X,r),C(Y,r)),\qquad H_{pt}=C(X,Y)                      \tag{4}
\]
are determined by finite Frobenius tests in $q$, and
\[
            D_{pt}=0\quad\Longrightarrow\quad b_p+b_t=H_{pt}.     \tag{5}
\]

**Proof.**
The old two-Selmer spaces on $E_{abp},E_{abt}$ are
$S+\langle a_p\rangle,S+\langle a_t\rangle$. Their intersection
is $S$ and the sum of first forms vanishes there by the type
condition. By [Morgan–Smith, §8.2, (8.2)–(8.4) and Theorem 8.4](https://arxiv.org/pdf/2206.13403#page=35)
this radical is exactly $\pi T$. Choose old lifts $X_0,Y_0$ there.
The diagonal of any class satisfying the local sum conditions
belongs to $T$ by the same sequence, so $\Delta a_p,\Delta a_t$
belong to $T$.

At $q$ the old lifts are unramified and their projections vanish
locally. On unramified cohomology the sequence is right exact
by taking Frobenius coinvariants. Therefore each localization
is zero or the image of the nonzero unramified class on $V$,
represented by $a_p$ since $I_p=1$. Add $\Delta a_p$ when
necessary to kill it. The test uses only the action and the old
cocycles on Frobenius, also when $q$ is inert in $K$.

Away from $q$ the old local Kummer conditions on $R$ persist.
Work over $K$ by [Shapiro, Example 4.6](https://arxiv.org/pdf/2206.13403#page=13).
At $p,t$ the elliptic curve over $K$ has good reduction since
the valuations of the old twisting parameter are even there.
At $a,b$ either $K$ splits and the unique ramified twist line
applies, or the new unit becomes square. At two $K$ is unramified
or split and $-q$ is an unramified twist of a good curve, so use
[Mazur–Rubin, Lemma 2.10(v)](https://arxiv.org/pdf/0904.3709#page=7). At 431 the field splits
and $-q$ is a square. At infinity $H^1(\mathbb R,V)=0$.
Elsewhere use good unramified conditions. This proves the lift
assertion. Also $r$ is locally zero at $q$, as the two
unramified localizations cancel.

For the twists after $-q$, the kernel $K_0$ of $\pi$ on $T_q$ is
\[
                   K_0=\Delta S+\langle r,s\rangle.              \tag{6}
\]
Indeed the local sum conditions relax $p,t$ and impose the
ramified lines at $a,b,q$. The marked basis on these five
vertices spans the relaxed space by base vanishing. The sole
remaining equation is equality of the $p,t$ coordinates from
the row at $q$. The sum and intersection sequence identifies
the kernel with the diagonal of this space, injectively since
$V$ has no invariants. By adjunction $\Delta S$ pairs trivially
with $T_q$, since the first form on $E_{-abpq}$ vanishes and
$\pi T_q\subseteq S$.

Apply the [sum and difference isogeny, equation (9)](HECKE_SHA_PROGRAMMING.md#5-lowering-the-pairing-index)
at step two to the two twists. It gives lifts $X',Y'$ orthogonal
to $K_0$ with $C(X',Y')=b_p+b_t$. The isogeny applies to this
pair since their ratio has square class $pt$ and both planes
survive. If $D_{pt}=0$, the differences $X-X',Y-Y'$ belong to
$K_0\cap r^\perp$. This space is totally isotropic. Indeed modulo
$\Delta S$ it lies on the $r$ line if $C(r,s)=1$, and the entire
kernel is isotropic if $C(r,s)=0$. This proves (5) without having
to evaluate any pairing against the moving class $s$.

Finally partition by the old Frobenius tests for $X,Y$, all rows
and residues fixing $8,431$ and the old primes. For each nonempty
part, compare to one $q_0$ in that part. The three inputs $X,Y,r$
are fixed old classes locally zero at both new primes. Apply
[the local comparison (5)–(6)](HECKE_SHA_PROGRAMMING.md#the-local-comparison)
on $W$ with character $q q_0$. This proves the Frobenius assertion
for (4). The test does not determine $b_p$ by itself. $\square$

## 4. A random set of comparisons

For each $q\in\mathcal Q$ make a graph on the $p\in J$ with
$I_p=1$. Put in the edge $pt$ when $D_{pt}=0$. This graph uses
the tests in (4), separately for each pair with any fixed ordering.
On an edge the sign product $f_p f_t$ is known by (5).

**Lemma 3 (translations).**
Condition on the $I_p$ in $\mathcal Q$.

1. For a fixed present vertex $p$, the $D_{pt}$ for the other
   present vertices are independent uniform binary pairs.
2. On further fixing the comparison graph, the product $f_p f_t$
   of any two distinct vertices in the same component is a fair
   sign in natural prime density.

**Proof.**
Work first on the common finite refinement fixing the ordinary
rows, congruences, module actions and old cocycle tests for choosing
the lifts. Include the label $\theta$ as well. We use a single
finite normal quotient carrying these tests and the primitives
for (4). Tests of localization and the choices by zero versus
nonzero localization are conjugacy invariant. As in
[the commutator argument](HECKE_SHA_PROGRAMMING.md#relations-and-uniformity),
choose $h,h'$ trivial on $V$ and all the pair fields with arbitrary
prescribed evaluations on the independent classes
$x,y,(a_p)_{p\in J}$. The pair fields are abelian, so fixing them
does not reduce the image.

Multiplication of Frobenius by $[h,h']$ fixes all the old cocycles
used in choosing lifts, since $h,h'$ act trivially on every $W$.
For $Z=X$ or $Y$, the change in $C(Z,r)$ is
\[
 e((\pi Z)(h),(a_p+a_t)(h'))+
 e((\pi Z)(h'),(a_p+a_t)(h)).
\]
This follows from the coboundary equation for the primitive,
since pairing with a diagonal vector takes the sum of the other
coordinates. Take $h$ evaluating only on $x$ or only on $y$,
and $h'$ only on $a_t$, with values pairing to one. This fixes
$\theta$, whose change uses $x,y$ alone. It flips the chosen
entry on every pair incident with $t$. In a star around $p$
it flips exactly one chosen entry. This proves part 1 by
Chebotarev. We do not assume independence around cycles.

Next take $h,h'$ evaluating only on $x,y$ respectively with
values pairing to one. For a vertex $p$ take an
inertia element $g$ at $p$ with nontrivial tame quadratic
character. It fixes $V$ and swaps the two coordinates exactly on those
comparison modules whose pair contains $p$. Set $k=[g,h]$.
For any old cocycle $Z$ on any such module,
\[
                 Z(k)=(g-1)Z(h).
\]
Thus $Z(k)$ is the constant vector with entry $(\pi Z)(h)$
on incident pairs and zero elsewhere. The element $[k,h']$
again fixes the old evaluations, the abelian tests and $\theta$.
It adds zero to both entries of every $D$ because $\pi r=0$.
It adds one to $H$ exactly on pairs incident with $p$, by the
same commutator formula applied to $X,Y$. Indeed on an incident
pair $X(k)=\Delta x(h)$ and $Y(k)=0$, so the change is
$e(x(h),y(h'))=1$ for every choice of the diagonal adjustments.

On any fixed path from $p$ to a different vertex in its component
the sum of the $H$ changes by one. This sum is the sum of the endpoint
bits by (5), proving part 2 by Chebotarev. $\square$

**Lemma 3A (joint relative signs).**
Condition on the incidences and a comparison graph of positive
conditional density. Choose a root in each component. The products
of each nonroot sign with its root sign are jointly independent fair
signs in natural prime density, across all components.

**Proof.**
Choose simple paths from the roots to the other vertices.
The sum of the $H$ along each path equals the sum of its endpoint
bits by (5). For a nonroot $p$ the operation just constructed flips
only its own path sum. Any internal visit to $p$ contributes twice.
These are the coordinate translations of the entire vector of
path sums. Multiplication permutes elements of the common finite
quotient. The fibres of the tests and path sums are conjugacy
invariant, so their equal sizes give equal natural densities by
Chebotarev. This leaves the root signs undetermined. On cycles the edge
bits must sum to zero. $\square$

## 5. What follows for individual primes

**Proof of Theorem 1.**
For $p,t$ of the same type, condition initially only on $q$ missing
$a,b$ in $\mathcal P_3$. The type condition on $\theta$ has
probability $1/2$, the two adjacencies both hold with conditional
probability $1/4$, the comparison edge occurs with conditional
probability $1/4$, and each product sign occurs on it with
conditional probability $1/2$. Thus each sign on this event
accounts for $1/64$ of the initial primes. For either chosen
outcome at each vertex, one product sign rules out failure at
both vertices. Each individual row has relative size $1/2$ in
the initial primes. Dividing by this proportion gives (1).
If two distinct vertices each had an outcome with upper density
less than $1/64$, choosing those outcomes would contradict (1).

For (2) let $N=|J|>0$, and now average over $\mathcal Q$ through
$X$. Write $M(q)$ for the number of components on present vertices.
Given $I_p=1$, the degree of $p$ has limiting binomial law
with parameters $N-1,1/8$ by part 1 and the independent adjacencies.
Counting a component by the sum of reciprocal closed degrees gives
\[
 \limsup_X\mathbb E M \le
 \lim_X\mathbb E\sum_{I_p=1}\frac{1}{1+\deg p}
 =\frac{N}{2}\int_0^1(7/8+t/8)^{N-1}\,dt
 =4(1-(7/8)^N).
\]
For real weights $u_p$, set $Z_L=\sum_{p\in L}u_p f_p$ on each
component $L$. By part 2 all off-diagonal terms cancel in the limit,
so
\[
           \lim_X\mathbb E\sum_L Z_L^2=\tfrac12\sum_{p\in J}u_p^2 .
\]
This calculation uses only products of two signs within a component.
The signs themselves need have no limiting means. Applying Cauchy
first over components and then over primes gives
\[
 \limsup_X\left|\sum_p u_p\mathbb E(I_p f_p)\right|^2
       \le 2\sum_p u_p^2 ,
\]
where $I_p f_p$ is taken as zero at absent vertices. Passing to
a convergent subsequence of the finite vector of means proves
the same bound 2 for the limsup of its squared norm. Finally
\[
 \mathbb E_{\mathcal Q,\ q\le X}(I_p f_p)
                    =\tfrac12-2P_p(X)+o(1).
\]
Indeed $\mathcal Q$ and $\mathcal R_p$ have equal prime density,
their intersection has half that density, and every stop at two
is in the intersection. This gives (2). $\square$

The loss of the individual sign is explicit. In a component,
multiplying all signs by $-1$ preserves every edge observation.
The graph estimates do not prohibit choosing the remaining sign
so that a particular specified vertex always has $b_p=0$ when
present. Thus the comparisons alone do not prove infinitude at
$181$. No inference from square summability to a limit for this
named member is valid.

## 6. The triple 13, 137, 181

For $a=13,b=137$ the three choices of third prime $73,181,193$
are all isolated from $a,b$. At $q=367$ all three rows hold
and the respective signed coefficients are $88,8,152$. All
have valuation three, so (3) shows the third primes have the
same type. Inequality (1) therefore proves that **at least two
of these three explicit fixed families** have infinitely many
stops at two. In particular at least one of $73,181$ works.

Here are **all eight words** on these three fixed primes. Each row
uses one $q$ missing $13,137$ and meeting all three. The entries
are $c(13\cdot137\cdot p q)$, with $1$ for $16\bmod32$ and
$0$ for $0\bmod32$.

| Word | $q$ | $p=73$ | $p=181$ | $p=193$ |
|:---:|---:|---:|---:|---:|
| 000 | 74131 | 64 | 384 | 192 |
| 001 | 23599 | −64 | −128 | 1264 |
| 010 | 68683 | 288 | −560 | 320 |
| 011 | 12791 | −96 | 16 | −16 |
| 100 | 10771 | −48 | −256 | −96 |
| 101 | 7823 | −48 | 64 | 48 |
| 110 | 1867 | −48 | 16 | −64 |
| 111 | 51827 | 48 | 176 | −48 |

For example the exponents $r_p(68683)$ are $3,2,4$ respectively.
All 24 coefficients are nonzero, so every example has rank zero.
This table gives one witness per word. The infinite result below
does not identify these three primes as a universal set.

The complete count for $p=181$ follows. The last column counts
zero coefficients, with no assigned finite stopping height.

| $X$ | row size | $r=1$ | $2$ | $3$ | $4$ | $5$ | $6$ | zero |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10,000 | 47 | 27 | 10 | 6 | 2 | 1 | 0 | 1 |
| 50,000 | 155 | 76 | 44 | 13 | 12 | 4 | 1 | 5 |
| 100,000 | 289 | 142 | 84 | 25 | 20 | 8 | 1 | 9 |
| 200,000 | 567 | 279 | 160 | 67 | 29 | 14 | 2 | 16 |

At $q=10771$ and $102811$ the respective coefficients $-256,768$
give rank zero and group $(\mathbb Z/64)^2$. The [finite
replay](hecke-slice-profiles/replay/check_fixed_sha_row.py)
uses SageMath 10.9, the [Brandt line](../../unpublished/universal-binary-codes/verify.py)
and the [exact ternary count](hecke-slice-profiles/replay/prime_spin_theta.cpp)
compiled with g++ 13.3. Run from the repository root with

    sage -python research/arithmetic/hecke-slice-profiles/replay/check_fixed_sha_row.py

It checks the three fixed edges, all three new edges for all
4,500 eligible primes, every four-prime coefficient in the row
and the common witness at 367. It also checks the five adjacencies
at each of the eight displayed primes, the 24 signed coefficients
and the complete set of residues by word. The script pins
the ordered list of triples $(q,c,r)$ by its digest. It also checks
(5) after quotienting by $\Delta S$ on all 64 choices of the two
alternating blocks and shifts of the orthogonal lifts. Of these
40 pass the two-entry test and all give the correct comparison.
Without the test, 12 of the 64 give a wrong comparison. The group
claims apply the arithmetic comparison. There is no independent
descent calculation here.

### Open problem

Prove infinitely many $q\in\mathcal R_{181}$ with
$c(13\cdot137\cdot181\cdot q)\equiv16\bmod32$.
The [individual spin formula](HECKE_FOUR_SPIN.md) compares $q$ with
a fixed prime in its ray class. It gives the predicted $1/4$
under a short character sum conjecture and an unconditional
alternative in terms of large character sums at every long length.
The stronger individual distribution question asks for relative
natural density $2^{-r}$ for each $r\ge1$. Such a law would imply
unbounded two-primary exponent and density-one rank zero in this
row by summing the first finitely many disjoint events and taking
the limit. The finite counts establish none of these asymptotic
claims.

## 7. Every finite pattern with one varying prime

Retain any nonedge $a,b$ of Section 1. Fix $\tau\in\mathbb F_2$.
Use the two sets
\[
 \begin{aligned}
 P&=\{p\in\mathcal P_1\setminus\{a,b\}:A_{ap}=A_{bp}=0,\
                                                  \tau_p=\tau\},\\
 Q&=\{q\in\mathcal P_3:A_{aq}=A_{bq}=0,\ \theta(q)=\tau\}.
 \end{aligned}
\]
Each set has natural density $1/32$ among primes by the row law and
Lemma 8.2 of the [coding paper](../../unpublished/universal-binary-codes/main.tex).
Indeed the two residue tests modulo 4 and 431 together cost
a factor $1/4$, missing $a,b$ costs $1/4$, and the type costs $1/2$.
On $P\times Q$ write
\[
 Y(p,q)=
 \begin{cases}
 * & A_{pq}=0,\\
 1 & A_{pq}=1,\quad r_p(q)=2,\\
 0 & A_{pq}=1,\quad r_p(q)>2.
 \end{cases}
\]
Equation (3) makes the cases exhaustive. At $1$ the rank is zero
and the two-primary group is $(\mathbb Z/4)^2$. At $0$ both
marked classes lift to eight-Selmer. This includes $c(abpq)=0$
and does not prescribe a higher finite group. Opposite types
would force the first pairing to be nonzero on every incident pair.

**Theorem 4 (universality in both directions).**
After deleting finitely many primes from each of $P,Q$, every
word on any finite subset of either side occurs at infinitely many
single primes on the other side. This holds for the alphabet
$\{*,0,1\}$. In fact all these word frequencies, relative to the
varying side, have positive limits along one common sequence of
cutoffs tending to infinity.

In particular, enumerate the remaining $P$ in increasing order.
This **one sequence** works for every finite binary prescription
with one varying $q$. Moreover, given any matrix
$(w_{ij})_{i,j\ge1}$ over the three letters, there exist increasing
sequences $(p_i)$ in $P$ and $(q_j)$ in $Q$ with
$Y(p_i,q_j)=w_{ij}$ for every $i,j$.

### The star law

For a nonempty finite $J\subset P$ of size $n$, specify the
incidences with $q$ by a word $w$. Suppose $k\ge1$ positions
have binary letters. Fix a centre among them. Require every
comparison from that centre to the other $k-1$ present vertices
to succeed, allowing arbitrary comparisons between leaves.
Conditional on the incidences this costs $4^{-(k-1)}$ by Lemma 3(1).
Conditional on success the $k-1$ sums $b_p+b_{\rm centre}$ on
the star are jointly uniform. Indeed this holds on every possible
graph containing the star by Lemma 3A, with the same law on
each graph. No assertion of independence of the whole graph is
needed.

Write $\bar w$ for the word reversing every binary digit and
leaving $*$ unchanged. The event that the specified star
succeeds **and** the actual word is in $\{w,\bar w\}$ thus has
relative natural density in $Q$
\[
        2^{-n}\,4^{-(k-1)}\,2^{-(k-1)}
             =2^{-n-3(k-1)}.                                    \tag{7}
\]
This is a finite Frobenius test, since it reads only the row, the
two-entry tests and the sums in (5). For $k=1$ the relative word
is empty. For $k=0$ the all-absent word alone has density $2^{-n}$.
In particular for $n$ binary letters the density in (7) is
$2^{3-4n}$. The formula concerns the event **with** the successful
star. Outside it the same word may occur again.

### Why the roles can be reversed

Fix a list in $Q$ and vary $p$ in $P$. The row now consists of
the $A_{qp}$, independent fair bits even given $\tau_p=\tau$ by
the single-space law in Lemma 8.2 applied to $x,y$. The old
curves $E_{-abq}$ have spaces $S+\langle a_q\rangle$ and their
first forms on $S$ all have entry $\tau+B_{ab}(x,y)$. Equation
(3) still gives survival on the incident pairs.

For distinct old $q,t\in Q$ the comparison field is
$\mathbb Q(\sqrt{qt})$. It is real, unramified or split at two
and split at 431. Twist the old restriction of scalars by $p$.
Here are the local and Frobenius checks for Lemmas 2–3 in this
direction.

* At $q,t$ the old curve over the comparison field has good
  reduction by even twisting valuations. At $a,b$ use the same
  ramified line in the split case and local squareness of the
  new unit in the inert case. At two the good curve receives an
  unramified twist. At 431 the new unit $p$ is a nonsquare.
  At each split place the curve has multiplicative reduction
  of discriminant valuation one, so the Kummer conditions still
  agree by [Mazur–Rubin, Lemma 2.10(iii), (v)](https://arxiv.org/pdf/0904.3709#page=7).
  The real cohomology vanishes and the other unchanged places
  have good unramified conditions.
* At $p$ both old singleton classes represent the nonzero
  unramified class when both incidences hold. Thus $\Delta a_q$
  corrects the old lifts as before. In the relaxed space the
  sole remaining equation equates the $q,t$ coordinates.
  The kernel (6) is now $\Delta S+\langle\Delta(a_q+a_t),
  \Delta a_p\rangle$. The isogeny argument uses only the ratio
  $qt$ and first survival, giving (5) with these substitutions.
* For the Frobenius test compare $p$ to $p_0$ in the same refined
  row. The character of $pp_0$ splits at two, 431, infinity and
  all the old primes. The commutators use the same independent
  singleton classes and inertia at an old vertex still swaps
  precisely its incident pairs. They fix the type test on $x,y$.

This gives (7) in the reverse direction as well.

### From complementary words to absolute words

Choose a single sequence of cutoffs on which all finite word
frequencies in both directions converge. Include also each word
intersected with each specified successful spanning star on the
same list. There are only countably many events, so successive
subsequences and diagonal selection suffice. Write $\mu_J(w)$ for the resulting relative frequency
on one side with fixed coordinates $J$ on the other.

For disjoint nonempty finite sets $A,B$ of fixed vertices
on the same side and arbitrary words $u,v$, apply (7) to
$(u,\bar v)$ on their union. In one orientation we see $u$ on
$A$, in the other $v$ on $B$. Even allowing absent letters,
\[
           \mu_A(u)+\mu_B(v)\ \ge\ 2^{3-4(|A|+|B|)} .             \tag{8}
\]
The all-absent case follows directly from the row law. In particular
if **any** word has zero limiting frequency, delete all its
coordinates, including those prescribed absent. By (8) every word
on every finite subset of the remainder has positive limiting
frequency. If no word has zero limiting
frequency, delete nothing. Do this once on each side. Removing
finitely many varying primes does not affect the limits.

Finally choose $p_1,q_1,p_2,q_2,\ldots$ in order. Each new prime
need only match the specified entries against the finitely many
opposite primes already chosen. There are arbitrarily large
choices in the remaining set. This constructs the whole matrix
and proves Theorem 4. $\square$

For the finite problem one may split **any** $2m$ same-type
vertices in advance into two blocks of size $m\ge1$. Minimizing
the two blocks’ word frequencies separately in (8) shows that in
one block every word has limiting frequency at least $2^{2-8m}$
along the chosen cutoffs. For binary words one may even count
only witnesses with all $2m$ vertices present and the same
spanning star successful, using that star throughout (8).

For $13,137$ there is a terminating search for a block and one
witness per binary word. Enumerate $p\in\mathcal P_1\setminus\{13,137\}$ missing
$13,137$, meeting $367$ and giving $c(13\cdot137\cdot p\cdot367)
\equiv8\bmod16$. All have the type of $73$ by (3). There are
infinitely many by the row law and the first pairing law with
$p$ moving. Split the first $2m$ into two blocks. Scan $q$ in
increasing order in $\mathcal P_3$, requiring misses at $13,137$,
hits at all $2m$ primes and divisibility by 16 of all the
four-prime coefficients. Record their residues modulo 32 until one
block has seen all words. Use the [pair coefficients and exact
ternary forms](../../unpublished/universal-binary-codes/main.tex)
as in Section 6, with arbitrary-precision integers for unbounded
inputs. This finds actual witnesses without identifying
the finite deletion in Theorem 4.

This also explains the [Sauer–Shelah argument, Duchi, Lemma 2.1](https://web.stanford.edu/class/stats300b/Notes/vc-dimension.pdf).
On the successful spanning star on all $2m$ vertices, the binary
words of positive limiting frequency
include at least one of each complementary pair. Their number
is at least $2^{2m-1}$, whereas a family shattering no $m$-set
has size at most
\[
 \sum_{j=0}^{m-1}\binom{2m}{j}
       =2^{2m-1}-\tfrac12\binom{2m}{m}.
\]
The disjoint-block proof gives the chosen partition and handles
all finite sizes on one infinite set. Unbounded VC dimension alone
would not give the latter. With only complement information the
finite threshold is sharp. On $2m-1$ coordinates the words of
weight at most $m-1$ meet every complementary pair and no
$m$-set sees all ones.

## 8. Nearly uniform frequencies on one sequence

Use either direction of Theorem 4. Let $\nu$ denote the product
law with probabilities $1/2,1/4,1/4$ for $*,0,1$. Use any
common subsequential limits $\mu$ as in Section 7, before
deletions. These are consistent on finite lists by marginalization.

**Theorem 5 (simultaneous approximation).**
For any finite set of coordinates $J$ and any word event $E$ on it,
\[
                         \mu_J(E)\le16\nu_J(E).                   \tag{9}
\]
For every $0<\varepsilon<1$ there is an increasing sequence of
fixed primes such that **simultaneously on every finite subset**
$J$ of this sequence and for every word $w$,
\[
    (1-\varepsilon)\nu_J(w)\le\mu_J(w)\le(1+\varepsilon)\nu_J(w).
                                                                    \tag{10}
\]
Thus on the full common surviving row for any $m$ of these
primes, each binary word has limiting frequency within relative
error $\varepsilon$ of $2^{-m}$ along the same cutoffs. No
successful comparison tests are imposed in this conclusion.

**Proof.**
Enlarge the list to $N$ coordinates and first take the prime
limit for this fixed list. Conditional on the incidences, let
$K$ be the number present. Each present vertex has degree
distributed as $\mathrm{Bin}(K-1,1/4)$ by Lemma 3(1). For $K$
large the probability that its closed degree is at most $K/5$
is $O(K^{-2})$. Indeed the fourth moment of the centred degree
is $O(K^2)$, since in the expansion only indices appearing at
least twice contribute. Unless one of these small degrees occurs,
every component has more than $K/5$ vertices. By a union bound,
the probability of more than four components is $O(1/K)$ for
large $K$. It tends to zero as $N\to\infty$ since the incidence
count has law $\mathrm{Bin}(N,1/2)$.

Given a graph with $M$ components on the $K$ present vertices,
a particular absolute assignment forces one of the $2^{K-M}$
equally likely relative assignments of Lemma 3A. Its conditional
frequency has limsup at most $2^{M-K}$. Equivalently one can
count the union of the
corresponding relative assignments as a Frobenius upper bound.
For $M\le4$ this costs at most 16 times the fair-bit probability.
Sum over all assignments projecting into $E$ and average over
graphs and incidences. The incidence law is exactly that of $\nu$
in the limit, so
\[
       \mu_J(E)\le16\nu_J(E)+\Pr_N(M>4).
\]
Here $\Pr_N$ is the limiting graph law. Let $N$ grow, keeping
$J$ fixed, to obtain (9).

To choose the sequence, fix a word event $U$ on finitely many
old coordinates. For a letter $s$ and unused coordinate $p$ set
$Z_p=\mathbf1_{\{Y_p=s\}}-\nu(s)$, where $Y_p$ reads that
coordinate. For any finitely supported real weights on unused
coordinates, Cauchy and (9) give
\[
 \left|\sum_p u_p\,\mathbb E_\mu(\mathbf1_U Z_p)\right|^2
 \le 16\mu(U)\,\mathbb E_\nu\left(\sum_p u_p Z_p\right)^2
 \le 16\mu(U)\sum_p u_p^2 .
\]
Taking the expectations on the left as weights on any finite
list proves square summability. Thus as $p$ grows, each child
mass $\mu(U,Y_p=s)$ tends to $\mu(U)\nu(s)$.

Choose $\delta_j>0$ with $\sum_j\delta_j<\log(1+\varepsilon)$.
At step $j$ choose a larger prime so all three child masses of
each previous full word are within relative error $\delta_j$ of
these targets. There are finitely many tests and all parent
masses are positive by induction. Multiplying the bounds gives
(10) on prefixes, since $\prod(1-\delta_j)\ge1-\sum\delta_j$
and $\prod(1+\delta_j)\le\exp(\sum\delta_j)$. Summing over
unmentioned positions gives (10) on arbitrary finite subsets.
The all-present row has relative density $2^{-m}$, giving the
binary assertion. $\square$

The order of limits matters. Relative signs in one direction alone
cannot guarantee positive lower density for even one selected
vertex. In an abstract assignment use successive intervals of
varying primes, each so long that the preceding intervals have
negligible proportion at its endpoint. Designate each fixed vertex
infinitely often and complement all present bits as necessary to
make the designated bit zero whenever present. Every relative test
in this direction is unchanged, while each vertex has lower
frequency zero for a stop. This illustrates the information lost in the comparison,
without asserting such behaviour of the arithmetic bits.

**Corollary 6 (conditional absolute law on a star).**
For any prescribed $n\ge1$ primes in $P$, restrict $q\in Q$ to
the all-present row and a successful spanning star. Under the
short real character sum conjecture for all fixed exponents,
every absolute binary word has relative natural density $2^{-n}$
there. Indeed fixing the relative word gives a positive-density
Frobenius refinement of the centre's surviving row by (7).
[The individual spin law, Theorem 2 and Section 5](HECKE_FOUR_SPIN.md)
makes the centre bit fair on each such refinement. This uses the
full hypothesis for the extra tests. The single-row estimate
under $C_{1728}$ alone does not supply this argument.

## 9. A graph on one set of primes

Changing the base nonedge allows the two sets of varying vertices
to coincide. This gives another interpretation of universality,
separate from the rectangular array for $13,137$.

**Corollary 7 (one sequence for pair readings).**
For every countable simple graph on the positive integers there
is an increasing sequence $p_i\in\mathcal P_1$ such that all
$E_{-7\cdot13\cdot p_i p_j}$, $i<j$, have the marked Selmer plane
and zero first form. The second pairing stops precisely on the
edges of the prescribed graph.

**Proof.**
Both 7 and 13 are transpositions. For $d=-91$ a model of $E_d$ is
\[
 y^2-xy+91y=x^3+68x^2-70343x+5838105.
\]
Indeed with $Y=2y-x+91$ the equation becomes
$Y^2=4x^3-3dx^2-34d^2x-31d^3$, the twist of the completed
square. The point $(65,1339)$ reduces to the sole affine point
$(1,1)$ at two, where the model has odd discriminant $-431d^6$.
It cannot be twice a rational point since the reduction group
has order two. Its nonzero Kummer class forces $A_{7,13}=0$
by the [signed graph kernel](HECKE_RADO_VALUES.md#why-half-of-all-primes-work).
The first alternating form on the resulting plane has a nonzero
radical, so $B_d(x,y)=0$ for $x=a_7,y=a_{13}$.

Take the primes $u\in\mathcal P_1$ missing both 7 and 13 with
one fixed value of $B_{du}(x,y)$. Either value gives a positive
density set by the first pairing row law. For distinct $u,v$
in this set the insertion argument of Section 2 gives
\[
 B_{duv}(x,y)=B_{du}(x,y)+B_{dv}(x,y)+B_d(x,y)=0 .
\]
Here $u,v$ are both $1\bmod4$, the inputs vanish locally at
both, and the extra twist $v$ is a unit elsewhere, unramified
at two. These are exactly the local conditions used to compare
insertion of $u$ on $E_d$ and $E_{dv}$.

Use this same set on both sides, omitting the fixed primes from
the moving list. For two fixed vertices $u,t$ the field is again
$\mathbb Q(\sqrt{ut})$, real, split at 431 and unramified at two.
The local checks in Section 7 apply unchanged. At the two base
primes only the ramified lines are used, so 7 replacing a prime
$1\bmod4$ makes no change. At the moving prime $v$ the two
nonzero incidences give the same diagonal correction and kernel.
The translations and (7)–(8) therefore hold on this single set.
Delete a finite index set as before. Choose successive primes by
prescribing the binary letter against every earlier prime. This
requires $A_{p_i p_j}=1$ throughout, with the **second pairing**
carrying the graph. Every four-prime product has just one
$\mathcal P_3$ factor, so the coefficient and group readings of
Section 1 still apply. $\square$
