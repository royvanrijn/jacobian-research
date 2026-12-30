# A random graph of two-primary Tate–Shafarevich groups at 431

For a typical growing base the lifting colour $L$ of the
[three-colour graph](HECKE_TWO_RANDOM.md) splits in half. One half
has rank zero and group $(\mathbb Z/4)^2$. The other half lifts
again. This continues at every fixed depth, independently over the
pairs of a sample, including pairs sharing a prime.

Put $E=[1,-1,1,-9,-8]$, $G_d=E^{(d)}$, $V=E[2]$ and
\[
 Z=\{d>0:\ d\text{ squarefree},\ d\equiv1\bmod8,\ (d/431)=1,\
                      \operatorname{Sel}_2(G_d/\mathbb Q)=0\}.
\]
This set has [positive natural density](HECKE_TWO_DENSITY.md).
Take primes $p\in(Y,2Y]$ away from $2\cdot431d$ with $(p/431)=-1$.
These are transpositions on $V$. Use **any one cell**, fixing
$p\bmod8$ and $(p/\ell)$ for every prime $\ell\mid d$ acting trivially
on $V$. Sample $k$ distinct vertices uniformly in labelled order.
The curve on the unordered pair $p,q$ is $D_{pq}=G_d^{(pq)}$.

## The law

**Theorem 1 (Entire groups on the pairs).**
Fix $a>0$, $0<\lambda<1/2$ and $0<A<(1-2\lambda)/3$.
Outside $O(X/(\log X)^A)$ bases $d\in Z$, $d\le X$, the following
holds uniformly in the cell and simultaneously for
\[
                 X^a\le Y\le \exp\exp((\log X)^\lambda).             \tag{1}
\]
For every fixed $k$ the array
\[
   \left(\operatorname{rank}D_{pq}(\mathbb Q),\
          \operatorname{Sha}(D_{pq}/\mathbb Q)[2^\infty]\right)_{p<q}
\]
on the sampled vertices, indexed by their labels, converges in total
variation to independent copies of $(0,H_J)$, where
\[
        H_0=0,\qquad H_j=(\mathbb Z/2^j\mathbb Z)^2\quad(j\ge1),
        \qquad \Pr(J=j)=2^{-j-1}\quad(j\ge0).                    \tag{2}
\]
In particular the probability that **all** sampled pairs have rank
zero and finite two-primary group tends to one. The conclusion also
holds for $k\le k_0(X)$ for some $k_0(X)\to\infty$ without a specified
rate. For a single common $Y=Y(X)$ the upper bound in (1) may be
increased to $\exp\exp((\log X)^{2\lambda})$, with the exceptional
set then allowed to depend on this choice.

There is one subset of relative density one in $Z$ on which the
fixed-$k$ conclusion holds with $d$ in place of $X$ in (1) for
every fixed $a,\lambda$ in these ranges. In particular one may take
$Y=d$. The limiting array on countably many labels has almost surely
only finite groups and rank zero. This statement concerns sampling
limits. It leaves the [fixed-base problem](HECKE_TWO_RANDOM.md#the-order-of-limits)
open.

The first three splits give the following unconditional probabilities.

| Test on a pair | Outcome | Probability |
|---|---|---:|
| Zero two-Selmer | Rank zero, $H_0$ | $1/2$ |
| First pairing nonzero ($K$) | Rank zero, $H_1$ | $1/4$ |
| Second pairing nonzero on the surviving plane | Rank zero, $H_2$ | $1/8$ |
| Plane survives both pairings | Lifts to eight-Selmer | $1/8$ |

In particular, conditional on **any fixed** old three-colour pattern,
the new bits on its $L$ pairs are asymptotically independent fair
bits. On a four-cycle of $L$ pairs, all sixteen assignments occur
with conditional probability tending to $1/16$ each. Both diagonals
may be specified in the old colours as well.

## Why shared vertices can be separated

Use the [local switches](HECKE_TWO_RANDOM.md#local-switches-and-the-old-classes).
Switching just the unramified line at $p$ to the ramified line gives
a singleton class $x_p=x_{d,p}\in H^1(\mathbb Q,V)$. It is ramified
at $p$ and unramified at every other vertex. The original conditions
at the old places are held fixed in this definition. For vertices
of one cell the double twist preserves those conditions. The
two-Selmer space $S_{pq}$ is zero if the unramified localization
of $x_p$ at $q$ is nonzero and is $\langle x_p,x_q\rangle$ otherwise.
Call the latter pairs active. In particular all incidences of a
vertex use **the same class**.

For four distinct vertices $a_1,a_2,b_1,b_2$ with all four cross
pairs active, the four wedges $x_{a_i}\wedge x_{b_j}$ are independent.
Separate ramification makes the singleton classes independent.
More precisely, one can read the coefficient of $x_{a_1}\wedge x_{b_1}$
by evaluating at conjugates of inertia at $a_1$ and $b_1$ and using
the Weil pairing. This uses both endpoints. Evaluation at just one
would see two incident edges. We will realize this coefficient test
after every descent and keep its ramification at **both** vertices.

[Volume IV, Theorem H](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex)
gives the independent-wedge criterion in conductor order for a fixed
list of curves. Here the curves, the conditions on the common twist
and the vertex primes all vary. [Smith, Theorem 4.18 and Definition 4.19](https://arxiv.org/pdf/2207.05674#page=33)
require a ready grid with potential active coordinates of identity
Frobenius class. A three-cycle has zero coinvariants on $V$, unlike
the identity (see his Remark 3.7). We use the
[interval comparison](HECKE_DYADIC_GOLDFELD.md#higher-pairings-on-the-varying-kernel)
with one prime per position, on a list of curves. The new uniform
estimate uses vertex ramification in every contributing quotient.
The four-cycle average lets us mark these positions in ordinary
integer bases without having to prescribe their distribution in $Z$.

## The finite-depth problem

Write $D_i(B)=\operatorname{Sel}_{2^i}(B/\mathbb Q)$ and
$F_i(B)=2^{i-1}D_i(B)\subset D_1(B)$. Use the alternating lifting
forms $C_i$ with values in $\mathbb F_2$, identifying $1/2$ with one.
For lifts $x_i,y_i$ of $x,y\in F_i$ their definition and radical are
\[
 C_i(x,y)=2^{i-1}\langle x_i,y_i\rangle_{\rm CT}
         =\langle x_i,y\rangle_{\rm CT},\qquad
                   F_{i+1}=\operatorname{rad} C_i .                \tag{3}
\]
We use the [proof of (9) in the interval theorem](HECKE_DYADIC_GOLDFELD.md#higher-pairings-on-the-varying-kernel)
from [Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5).
For the restrictions of scalars below the product polarization gives
the same rule by [Theorem 4.5 and Example 4.6](https://arxiv.org/pdf/2206.13403#page=13).
Their two-torsion has no rational invariants, as checked below.

A plane survives unchanged until the first nonzero form, when it
drops to zero. Set $J_{pq}=0$ for an inactive pair, $J_{pq}=j$ for
a first nonzero form at $j$, and $J_{pq}=\infty$ for a plane that
never drops. By the [Kummer argument](HECKE_SHA_PROGRAMMING.md#1-from-a-graph-kernel-to-an-exact-group),
finite $J_{pq}=j$ implies rank zero and group $H_j$. Indeed rational
points modulo two survive at every level, and the absence of rational
two-torsion gives $D_i=D_n[2^i]$ for $n\ge i$. With rank zero these
are the corresponding torsion groups of Sha. A class of order
$2^{j+1}$ would survive in $F_{j+1}$, and the two factors surviving
through $j$ have order exactly $2^j$ when $j\ge1$.

**Theorem 2 (Fixed depth).**
In the ranges of Theorem 1, fix $h\ge1$. Use colours
$0,1,\ldots,h,>h$ for $J_{pq}$. Outside $O_h(X/(\log X)^A)$ bases,
uniformly as there, each labelled pattern on $k$ vertices with $k$
at most the cell size has frequency equal to its product probability
up to $O_h(k^2\exp(-(\log X)^\lambda))$.
The probabilities are (2) through $h$, with $2^{-h-1}$ for $>h$.
The total variation error is $o(1)$ for $k\le(\log X)^\lambda$.
Here and below constants may depend on $a,\lambda,A$.

For a dyadic $R$ with $R\le Y<2R$ let $\mathcal P_R$ be all primes
in $(R,4R]$, $M=|\mathcal P_R|$. Use a cell $C$ in this larger box.
For $1\le t\le h$ put
\[
 Q_{d,C,t}(p,q)=
   \mathbf1_{\{J_{pq}\ge t\}}\,(-1)^{C_t(x_p,x_q)}                 \tag{4}
\]
on distinct vertices of $C$, interpreting the value as zero when the
indicator vanishes. Extend it by zero to the rest of $\mathcal P_R^2$.
The four-cycle average, with independent uniform draws from $\mathcal P_R$, is
\[
 \mathcal B(Q)=\mathbb E_{a_1,a_2,b_1,b_2}\prod_{i,j=1}^2 Q(a_i,b_j)
       =\mathbb E_{a_1,a_2}
           \left(\mathbb E_b Q(a_1,b)Q(a_2,b)\right)^2\ge0.        \tag{5}
\]
Two Cauchy–Schwarz inequalities give
$\sup_{|f|,|g|\le1}|\mathbb E_{p,q}Q(p,q)f(p)g(q)|\le\mathcal B(Q)^{1/4}$.
We first estimate the signed product inside (5) with the vertices
fixed and the base varying.

## Simultaneous comparison over marked base primes

Choose $\lambda<\nu<(1-3A)/2$ and set
\[
 \mathcal L=\log X,\qquad W=\exp(\mathcal L^{2\nu}),\qquad B_0=(\log\mathcal L)^2 .
\]
In this section allow $X^a/2\le R\le\exp\exp(\mathcal L^{2\lambda})$.
Fix a simple graph with a bounded number of distinct vertices in
$\mathcal P_R$, all transpositions, and fix $t\ge1$. Write
\[
       d=mw_1\cdots w_t,\qquad w_i\in(U_i,2U_i]\text{ prime},
       \quad U_i\ge W,\qquad m\prod_i U_i\le X .                  \tag{6}
\]
Here $m$ is a positive squarefree integer coprime to $2\cdot431$ and
all vertices, with $\omega(m)\le B_0$. Each $w_i$ must be a
three-cycle prime, prime to $m$ and the vertices, and all must be
distinct. Denote by $\Sigma$ the places at infinity, two, 431, all
prime divisors of $m$ and all vertices. A label for $w_i$ specifies
its squareclasses at $\Sigma$, namely its residue modulo eight
and its Legendre signs at the odd primes there. We impose no mutual
signs between different $w_i$.

On fixing one label per position, membership in $Z$, membership of
the vertices in a given cell, the singleton classes and all first
spaces are constant wherever defined. In fact the split divisors of
$d$ are those of $m$. Replacing primes within labels preserves the
local twists at $\Sigma$. At any possible auxiliary prime the full
local $H^1$ of $V$ is zero by local duality and the Euler
characteristic, since a three-cycle has no fixed vector. Elsewhere
the good unramified conditions agree.

**Lemma 3 (A sign on a simple graph).**
There is a set of $O(R^{1/4})$ excluded primes in $\mathcal P_R$
depending only on $R$, $a$, $t$ and the graph size. Suppose the
vertices avoid this set. Fix labels in (6) giving $d\in Z$ and
one cell containing the vertices. Prescribe a history of forms
through $t-1$ on the active pairs of the graph. For a nonempty
subset $I$ of pairs still active at step $t$ on that history, take
\[
          \mathbf1_{\rm history}
                (-1)^{\sum_{\{p,q\}\in I} C_{t,D_{pq}}(x_p,x_q)}.    \tag{7}
\]
Its mean has absolute value $\ll\exp(-c\mathcal L^\nu)$ for some $c>0$,
uniformly in $m$, the boxes, labels and history. The mean is over
independent uniform primes in the full boxes, giving value zero to
all forbidden or wrongly labelled draws. In particular there is no
division by the size of a label class.

### Keeping one edge through all comparisons

Choose $\{p_*,q_*\}\in I$. On the span of the singleton classes
write $\beta=x_{p_*}^*\wedge x_{q_*}^*$ in their dual coordinates.
Its restriction to the plane of a different pair vanishes even
if the planes share a line. A formal history on a first space is
any succession of alternating forms on successive radicals, with
no realizability requirement. We use products of these sets for
lists of curves.

Compare two choices $u_i,v_i$ at each of the first $b$ positions,
with all $2b$ primes distinct and satisfying their labels. For
$J\subseteq[b]$ put
\[
 K_J=\mathbb Q(\sqrt{u_i v_i}:i\in J),\qquad
 W_J=V[\operatorname{Gal}(K_J/\mathbb Q)],\qquad
 \pi_J:W_J\longrightarrow V
\]
where $\pi_J$ is coordinate sum. Each list entry attached to a pair
$e$ is the restriction of scalars from $K_J$ of its edge curve,
with one alternative at each compared position and the remaining
variables common to all entries. Initially $b=0$ and there is one
entry per active pair. The roots are independent by separate
ramification. The marked two-torsion is $W_J$ with the orthogonal
sum $e_J$ of the binary Weil pairings. Its augmentation filtration
has graded pieces that are sums of $V$, so it has no global
invariants and has zero local $H^0,H^1$ at every three-cycle prime,
even one ramified in $K_J$.

The first spaces $S_{e,J}$ are fixed for this prefix and labels,
by the same local argument as in (6). At $\Sigma$ the pair fields
split. Away from $\Sigma$ and the auxiliary primes the inducing
extensions are unramified and the varieties have good reduction.
For $i\notin J$ among the compared positions, the diagonal and sum
sequence of [Morgan–Smith, (8.4)](https://arxiv.org/pdf/2206.13403#page=35)
gives exactness in the middle of
\[
 S_{e,J}\longrightarrow S_{e,J\cup\{i\}}\xrightarrow{\rho} S_{e,J}.
\]
Indeed the two alternative binary Kummer structures coincide locally,
so both their sum and intersection are that same structure. The
middle variety is obtained by transitivity of Weil restriction and
$\rho$ sums the two blocks. Hence
\[
       \dim S_{e,J}\le 2^{|J|+1},\qquad \pi_J S_{e,J}\subset S_e.  \tag{8}
\]
This bound is independent of the number of primes in $m$.

At depth $b$ put $i=t-b$. On formal histories through $i$ translate
only the last forms, adding
\[
       \pi_J^*\beta\big|_{F_i}\quad(J=[b]),\qquad 0\quad(J\ne[b]). \tag{9}
\]
We bound arbitrary functions of these histories of modulus at most
one that change sign under (9). They can depend on the fixed data
and prefix but may use the remaining primes only through the
histories. The initial function (7) is odd because precisely the
chosen edge changes. If a translation is zero on a particular
earlier history, an odd function vanishes there.

For $i\ge2$ split by histories through $i-1$, then expand in binary
Fourier characters on the product of last-form spaces. This costs
a bounded factor by (8) and the list length bound $3^b$ per original
entry. Each contributing character is odd under (9). For one term
use Cauchy–Schwarz in all variables after position $b+1$, squaring
the mean in that position. Equal alternatives cost at most $1/M_{b+1}$
where $M_j$ counts all primes in box $j$. For distinct admissible
alternatives $u,v$ add, per old entry, its two instances $B_u,B_v$
and the restriction $B'$ of $B_u$ from $\mathbb Q(\sqrt{uv})$.
Only the restriction adds $b+1$ to $J$. The two earlier history
indicators require the two instances to have identical prescribed
forms through $i-1$.

On that event every evaluation in the product of the two characters
is computed by the [orthogonal lift identity](HECKE_DYADIC_GOLDFELD.md#reducing-the-height)
\[
 C_{i,B_u}(x,y)+C_{i,B_v}(x,y)=C_{i-1,B'}(X',Y').                \tag{10}
\]
Here $X',Y'\in T=F_{i-1}(B')$ map to $x,y$ by the new block sum
$\rho$ and are orthogonal to $\ker(\rho|_T)$ for the form on $T$.
Indeed the sum and difference isogeny $\phi:B_u\times B_v\to B'$
satisfies $\phi^\dagger\phi=[2]$ and $\phi^\dagger=(\rho,\rho)$
on two-torsion. For a pair of level $i$ lifts $w$ of $(x,x)$,
$\phi w$ is killed by $2^{i-1}$ since $\phi$ kills the diagonal
on two-torsion. Thus $X'=2^{i-2}\phi w$ works by adjunction,
which gives $C_{i-1,B'}(X',l)=\langle w,\phi^\dagger l\rangle=0$
on the kernel. Applying the same adjunction to both lifts gives
(10). Differences of allowed lifts lie in the kernel and pair to
zero with any allowed lift of the other input.

Expand the character wedge into pairs and use (10) on each.
On formal histories assign value zero when either earlier indicator
fails or a required orthogonal lift does not exist. Translation (9)
at depth $b+1$ fixes both indicators, since the two instances omit
the new index. It preserves the lift tests since the added form
factors through $\rho$. As $\pi_{J\cup\{b+1\}}=\pi_J\rho$, it
changes the sign by exactly the previous character on (9), hence
by $-1$. This proves oddness on the entire formal product without
assuming independence of the histories.

Consequently, if $A_b$ bounds the absolute remaining means maximized
over valid prefixes and such odd functions, taking the least such
bound gives
\[
          A_b^2\ll_t M_{b+1}^{-1}+A_{b+1}\qquad (b<t-1).         \tag{11}
\]
The constant may also depend on the fixed graph size. In this inequality
inadmissible choices give zero. After squaring, a remaining prime
must avoid both alternatives and all previous ones, just the new
prefix exclusions. Thus the same full-box normalizations apply
at every step.

### The last prime and the two inertia groups

Now $b=t-1$. Exclude $\Sigma$ and the comparison primes, together
denoted $\Sigma^+$. If any last prime is allowed, take one such
reference $r$. For each entry take basis cocycles in $S_{e,J}$
and for each pair $x,y$ above the diagonal choose a binary cochain
$\gamma$ with
\[
            \partial\gamma(g,h)=e_J(x(g),g y(h)).
\]
Local Kummer isotropy and Brauer injectivity give the primitive.
Use the [normalization of (15)](HECKE_DYADIC_GOLDFELD.md#the-last-bundle-and-its-label).
The action and cocycles are unramified outside $\Sigma^+$, including
at $r$ since the local classes there vanish and the module is
unramified. At every extra odd ramified prime of $\gamma$ its
inertia restriction is a character. Cancel it with the quadratic
character of that prime. At each comparison prime $\ell$ write
$x=\partial P_\ell$ locally and normalize the local character
$\gamma+e_J(P_\ell,y)$ to be unramified in the same way. These
changes leave other odd inertia restrictions unchanged.

For three-cycle action on $V$ define
\[
    \psi_{xy}(g)=\gamma(g)+e_J((g-1)^{-1}x(g),y(g)).
\]
The inverse exists by the filtration. This is a class function by
[Morgan, Remark 3.2](https://arxiv.org/pdf/2309.02374#page=10).
For an allowed last prime $w$ the first form on these inputs is
\[
    C_{1,B(r)}(x,y)+\psi_{xy}(\operatorname{Fr}_r)
                         +\psi_{xy}(\operatorname{Fr}_w).         \tag{12}
\]
The splitting hypothesis of Morgan's Proposition 3.3 need not
hold at the bad primes of $B(r)$. To see why (12) still holds,
take $w\ne r$ and use [his calculation (3.5)–(3.6)](https://arxiv.org/pdf/2309.02374#page=11)
with the relative character $\xi$ of $\sqrt{rw}$. In the diagonal
and sum sequence the lift $(x,0)$ has differential the diagonal
of $\xi\cup x$, with correction $\xi\cup\gamma$. At $\Sigma$
the character splits. At good unramified places away from $r,w$
use unramified lifts, giving zero invariant. At $r,w$ and the
comparison primes use the local lift $\partial(P_\ell,0)$ with
$x=\partial P_\ell$. The local term is
\[
       \operatorname{inv}_\ell\big(\xi\cup(\gamma+e_J(P_\ell,y))\big).
\]
The inner character is unramified. The term vanishes at comparison
primes and reads its Frobenius value at $r,w$. This gives (12),
which also holds tautologically for $w=r$.

These formulae give a formal array of first forms on **every**
three-cycle element, by assigning the upper triangular entries and
extending by alternation. They require a Selmer interpretation only
on the prescribed label. The actions, pair fields, cocycles and
primitives factor through one Galois quotient of bounded order by
(8). In detail, on the kernel of the actions the cocycles are
homomorphisms. On their joint kernel the primitives are additive
and invariant under conjugation by their differential equation.
Their joint zero subgroup there is normal, of bounded index, and
all the recorded functions descend. The field is unramified
outside $\Sigma^+$, in particular with no extra prime from the
reference choice.

Let $\sigma,\tau$ be conjugates of inertia elements at $p_*,q_*$
respectively. They fix every $W_J$. On the singleton classes all
evaluations at $\sigma$ vanish except $x_{p_*}(\sigma)=v$, and
all at $\tau$ vanish except $x_{q_*}(\tau)=v'$. The two nonzero
values can be chosen with $e_V(v,v')=1$ because the $S_3$ action
is transitive on nonzero vectors. For each comparison choose
inertia $s_i$ at $u_i$ switching just the $i$-th pair root. Put
\[
    \sigma_0=\sigma,\quad \sigma_i=[s_i,\sigma_{i-1}]
       \ (1\le i\le b),\qquad z=[\sigma_b,\tau] .
\]
Each $\sigma_i$ fixes all the modules. For an input cocycle $x$
on $W_J$, the cocycle rule gives
$x(\sigma_i)=(s_i-1)x(\sigma_{i-1})$. Thus $x(\sigma_b)=0$ if
$J$ omits an index. For $J=[b]$ the product of differences is
the group norm in characteristic two. Its value is the constant
vector with entry $(\pi_J x)(\sigma)$, also for $b=0$.

The commutator $z$ fixes every action and quadratic character and
kills every input cocycle. Left multiplication by it changes
$\psi_{xy}$ by
\[
 \gamma(z)=e_J(x(\sigma_b),y(\tau))+e_J(x(\tau),y(\sigma_b)).
\]
This follows by comparing $\sigma_b\tau$ and $\tau\sigma_b$ in
the differential equation. Pairing a constant vector uses the
coordinate sum of the other vector. By (8) the change is precisely
(9), simultaneously on all entries. Evaluations of the projected
classes are independent of representatives since $\sigma,\tau$
fix $V$. Moreover $z$ belongs to the normal closure of inertia at
$p_*$ **and** to that at $q_*$. These assertions remain valid
after adjoining any quadratic label character.

For example, to split $L$ on the four-cycle, compare just one
pair $u,v$ and take $p_*=a_1$, $q_*=b_1$. Then
$z=[[s_1,\sigma],\tau]$. It fixes the eight first forms on the
two original lists, hence both tests that all four pairs lie in
$L$. On the four restrictions it adds the pullback of $\beta$.
In (10) the four evaluated changes in row and column order are
\[
  \big(\beta(x_{a_i},x_{b_j})\big)_{i,j}
                 =\begin{pmatrix}1&0\\0&0\end{pmatrix}.
\]
Thus the product changes sign on the common event with valid lifts.
This is the step that rules out a compulsory even sum around the
cycle.

### Faithful character sums

Apply the odd test to the formal array (12), extending by zero
outside three-cycles. Expand the last squareclass label by
quadratic characters, with absolute coefficient sum one.
Each term adds at most one quadratic field ramified only in
$\Sigma$, by quadratic reciprocity. Multiplication by $z$ reverses
each resulting class function, including off the label. Hence it
has zero sum on each coset of either inertia normal closure.
Every irreducible character with nonzero coefficient therefore
gives, on passing to the fixed field of its kernel, a faithful
character of a field ramified at both endpoints. Indeed a character
killing either normal closure is constant on its cosets.

The field degrees are at most a fixed $D$. Their absolute
discriminants are at most $R^B$ for a fixed $B$. The product of
possible finite ramified primes is at most
\[
        2\cdot431\,m(4R)^{n}\prod_{i\le b}(2U_i)^2
                  \ll_t (4R)^n X^2 ,
\]
where $n$ counts vertices. Use $R\ge X^a/2$ and the bounded-degree
[different bound](HECKE_TWO_RANDOM.md#cancellation-when-both-primes-move).
By [Lemke Oliver–Smith, Definition 1.8 and Theorem 1.9](https://arxiv.org/pdf/2405.08383#page=3)
with $0<\epsilon<1$ fixed and $2B\epsilon<1/4$, there are
$O(R^{1/4})$ bad Galois fields of degree at most $D$ and discriminant
at most $R^B$. Exclude from $\mathcal P_R$ all primes dividing any
of these discriminants. Each excludes at most $B$ such primes.
This single exclusion works before the base, labels or comparisons
are chosen.

Every contributing faithful character now has the prime sum
bound of Definition 1.8 at both endpoints of the last box. Indeed
\[
       (B\log R)^{2+D/(2\epsilon)}
                  \le \exp(O(\mathcal L^{2\lambda}))<W\le U_t .
\]
The normalized bound is $O(\exp(-c\sqrt{\log U_t}))$ by the prime
number theorem. Changes of ramification exclusions cost
$O((1+B_0)/M_t)$, and the number and coefficients of irreducibles
per term are bounded in terms of $D$. Thus $A_{t-1}\ll\exp(-c\mathcal L^\nu)$.
Iteration of (11) gives the same shape of estimate with a smaller
positive $c$ since $t$ is fixed and $M_i\gg U_i/\log U_i$.
This proves Lemma 3. $\square$

## Averaging the nonnegative four-cycle

Let $\mathcal D_h$ consist of $d\in Z$ up to $X$ with
$\omega(d)\le B_0$ and at least $h$ distinct three-cycle divisors
in $(2W,X]$. Its complement within $Z\cap[1,X]$ has size
$O_h(X/\mathcal L^A)$. For the first cutoff use
$\sum_{n\le X}2^{\omega(n)}\le X(1+\log X)$. For the second,
let $N(n)$ count the indicated prime divisors and put $f(n)=s^{N(n)}$
for fixed $0<s<1$. Since $f(p^j m)\le f(m)$, Chebyshev's bound gives
\[
 \sum_{n\le X}f(n)\log n
   =\sum_{p^j m\le X,\ j\ge1}(\log p) f(p^j m)
       \ll X\sum_{m\le X}\frac{f(m)}m
       \ll X\mathcal L\exp\left(-(1-s)\sum_{\substack{2W<p\le X\\
                                    p\ {\rm three\text{-}cycle}}}\frac1p\right).
\]
Indeed the Euler product bounding the harmonic sum has factor
$(1-1/p)^{-1}$ multiplied by $1-(1-s)/p$ at each indicated prime.
Apply [Arango-Piñeros–Keliher–Keyes, Theorem A (1.6)](https://arxiv.org/pdf/2103.14747v2#page=3)
to the fixed $S_3$ field $\mathbb Q(V)$. Multiplying all three
classes gives the $O(\mathcal L)$ bound for the unweighted product. Taking
logarithms for the class of size two at $X$ and $2W$ gives
$((1-2\nu)/3)\log\mathcal L+O(1)$ for the displayed reciprocal sum,
since $\sum_p p^{-2}$ converges. Choose $s$ so that
$(1-s)(1-2\nu)/3>A$. For $n>\sqrt X$ with $N(n)<h$ we have
$f(n)\ge s^{h-1}$, proving the bound with room in the exponent.
No independence from the condition $d\in Z$ is needed.

For $1\le t\le h$ we claim uniformly at every allowed $R$ that
\[
            \sum_{d\in\mathcal D_h}\ \sum_C \mathcal B(Q_{d,C,t})
                         \ll_h X\exp(-c_h\mathcal L^\nu).                \tag{13}
\]
To majorize this **nonnegative** sum mark any ordered $t$ of the
large three-cycle factors of $d$, counting all choices. Put each
in its dyadic box $(U_i,2U_i]$. Sum over all factorizations
$d=m\prod_i w_i\in Z$ in the size ranges (6) with $\omega(m)\le B_0$
and $w_i$ three-cycles. Squarefreeness gives distinct factors
coprime to $m$. Drop $d\le X$ and the requirement of $h$ large
three-cycle divisors. Every original base occurs at least once
and every added four-cycle average is nonnegative. At this stage
no vertices have been chosen. We still have $d\le 2^t X$.
There are $O_t(\mathcal L^t)$ box tuples, and per
tuple the number of unconditioned choices is bounded by
\[
                 \frac{X}{\prod U_i}\prod M_i\le X .
\]

Now expand (5). The zero extension in (4) enforces coprimality
of every contributing vertex with $d$. For fixed $m$ the split
prime divisors of $m$ and the residue modulo eight index the cells,
so there are at most $4\cdot 2^{B_0}$ choices.
Repeated vertices or any excluded vertex of Lemma 3 cost
$O((1+R^{1/4})/M)$ per normalized average. All other contributing
vertices are distinct transpositions, coprime to $m$ and necessarily
different from every three-cycle. Fix these vertices and partition
the marked primes by labels. There are at most $2^{O_t(1+B_0)}$
label vectors. On each, discard the entire part if base vanishing,
eligibility, cell membership or any of the four active planes fails.
Otherwise the signed product is (7) for the four cross pairs with
all earlier forms zero. Thus per label Lemma 3 bounds the sum by
$O(\prod M_i\exp(-c\mathcal L^\nu))$. The full-box denominator is essential
here, since a label may have very few representatives.
Summing costs only $\exp(O_h(1+B_0+\log\mathcal L))$, absorbed by the saving.
This proves (13).

There are $O(\exp(\mathcal L^\lambda))$ relevant dyadic $R$ for (1), and
only one in the single-scale assertion. By (13) and Markov's
inequality, after removing $O_h(X\exp(-c'_h \mathcal L^\nu))$ further
bases, all the averages (5) for $t\le h$ are at most $\exp(-c'_h \mathcal L^\nu)$
simultaneously, decreasing $c'_h>0$ if necessary.

## From the cuts to the groups

Apply the [cell size estimate](HECKE_TWO_RANDOM.md#how-many-primes-are-in-a-cell)
only now. Outside $O(X/\mathcal L^A)$ bases the cell in $(Y,2Y]$ has size
$N\asymp 2^{-3-s(d)}Y/\log Y$, where $s(d)$ counts the completely
split prime divisors of $d$. Restricting the weights in (5) by zero extension
and changing normalization costs $(M/N)^2\ll4^{B_0}$. Thus the
normalized cut norm of each $Q_t$ in the cell is
$O_h(\exp(-c''_h \mathcal L^\nu))$. The active-pair indicator $P_1$
differs from $1/2$ by at most this much in cut norm by
[Proposition 4 of the three-colour theorem](HECKE_TWO_RANDOM.md#cancellation-when-both-primes-move)
applied to the adjacency sign, allowing $O(1/N)$ on the diagonal.

Let $P_t$ indicate $J_{pq}\ge t$. On distinct vertices
\[
     P_{t+1}=(P_t+Q_t)/2,\qquad
     \mathbf1_{\{J_{pq}=t\}}=(P_t-Q_t)/2 .                         \tag{14}
\]
Induction gives cut error $O_h(\exp(-c\mathcal L^\nu))$ from $2^{-t}$
for $P_t$ through $h+1$ and from (2) for each stopping colour
through $h$. In particular $P_2$ is the old $L$ colour, and
$Q_2$ controls its split. Any assignment on the diagonal changes
cuts by at most $1/N$.

With replacement, telescope the pair indicators of a fixed pattern
against their constants. Fixing every other vertex leaves two
separate bounded weights and costs one cut error per replacement.
For an arbitrary event of the array, replace pairs successively
by independent model draws. Condition on the other vertices and
the draws already made. Partition by the other incident colours at
the two endpoints, at most $(h+2)^{2k-4}$ possibilities for $k\ge2$,
each imposing separate weights. Sum over the colour being replaced.
Including the collision cost to sample without replacement, this
bounds the total variation error by
\[
        O_h\left(k^2(h+2)^{2k}\exp(-c\mathcal L^\nu)+k^2/N\right).
\]
The cases $k\le1$ are immediate. Since $\lambda<\nu$, this proves
Theorem 2. Conditioning on any fixed old pattern is legitimate
since its limiting probability is positive.

Couple the truncated array to the model. Except for a mismatch or
a model pair above $h$, (3) and Kummer already give exactly the
claimed ranks and groups. Consequently the full total variation
distance is at most the truncated distance plus
$\binom{k}{2}2^{-h-1}$. This bound includes every possible
nonterminating path, without any finiteness conjecture.

For the exceptional-set quantifier in Theorem 1, first run
Theorem 2 with $A'>A$ still below $(1-2\lambda)/3$. For each
integer $j$ choose a fixed $h_j$ making the tail less than $1/j$
for $k\le j$. Choose increasing thresholds tending to infinity so
that beyond the $j$-th threshold the corresponding truncated error
is at most $1/j$ and the exceptional count is at most $X/\mathcal L^A$.
Use the last threshold reached to define $k_0(X)=j$. This proves
the asserted uniform convergence. For a single density-one set,
use dyadic blocks $X/2<d\le X$ with $a$ decreasing to zero and
$\lambda$ increasing to $1/2$ sufficiently slowly. At stage $j$
take $a=1/j$, $\lambda=1/2-1/j$ for $j\ge3$, and require both
exceptional proportion among integers and error through $k=j$ at
most $1/j$. Every fixed range in $d$ is eventually covered.
Summing blocks and using the positive density of $Z$ gives the
claim. This proves Theorem 1. $\square$

## Evidence and limits

This is an internal written proof. The geometric tail concerns
every fixed sample and gives no explicit growing size for the
untruncated law. The argument does not assert rank zero on every
pair of the entire prime box, a law across different cells in one
sample, or a fixed-base limit. It needs no rank converse or
Riemann hypothesis. Independent review remains due for the joint
translation through (10), the reference-prime and comparison-prime
terms of (12), ramification after character expansion, and the
order of enlargement, normalization and truncation in (13)–(14).
