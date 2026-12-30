# The second pairing with four prime factors at 431

Fix the nonedge $13,137$ in the [prime graph](HECKE_RADO_VALUES.md).
There is an unconditional result with **at most two exceptions** in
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
values pairing to one. For a vertex $p$ take inertia $g$ at $p$.
It fixes $V$ and swaps the two coordinates exactly on those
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
same commutator formula applied to $X,Y$. This is a bijection
on the finite quotient fixing the comparison graph. On a
fixed simple path from $p$ to another vertex, the product of
the signs $(-1)^H$ along the path therefore changes sign.
By (5) that product equals the desired endpoint product.
Chebotarev proves part 2. $\square$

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
and the common witness for the two other choices. The script pins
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
