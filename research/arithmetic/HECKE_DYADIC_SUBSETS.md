# Rank zero and two-primary Tate–Shafarevich groups in one prime interval

Take $E=[1,-1,1,-9,-8]$. From the primes $p\in[X,2X]$ keep those
with $p\nmid 2\cdot431$, $p\equiv1\bmod8$ and $z^3-z-8$ irreducible
modulo $p$. Write $U$ for this set, $N=|U|$, and put
\[
             D(I)=-\prod_{p\in I}p,\qquad I\subseteq U .
\]
The [plane at two](HECKE_DYADIC_FOUR.md#the-plane-and-the-edge)
gives the same two-Selmer plane for every $E^{(D(I))}$.
There are $N\sim X/(12\log X)$ eligible primes. The four-prime
law extends all the way to choosing half of these primes, or
leaving out a slowly growing number of them.

**Theorem (Uniform subsets of the interval).**
Choose $I$ uniformly among the $k$-subsets of $U$. For every fixed
$j\ge1$ there is $c_j>0$ such that, uniformly for $j\le k\le N-j$,
\[
 \Pr\!\left(\operatorname{Sha}(E^{(D(I))}/\mathbb Q)[2^\infty]
                 \simeq(\mathbb Z/2^j\mathbb Z)^2\right)
       =2^{-j}+O_j\!\left(\exp(-c_j\sqrt{\log X})\right).          \tag{1}
\]
Every displayed group forces Mordell–Weil rank zero.
If $\min(k,N-k)\to\infty$, the rank-zero proportion tends to one
and the joint law of rank and two-primary group converges in total
variation to $(0,(\mathbb Z/2^J\mathbb Z)^2)$ with $\Pr(J=j)=2^{-j}$.

The limits hold for **uniform random subsets of the entire interval**.
More generally, one may first draw the size $K$ by any law with
$\min(K,N-K)\to\infty$ in probability, then sample uniformly at
that size. In all these statements one may replace $I$ in the twist
by $T\mathbin{\triangle} I$ for any fixed $T\subseteq U$, uniformly
even when $T$ depends on $X$. Here $\triangle$ is symmetric difference.

The restriction at the upper end matters. At $k=N$ there is just
one twist, so the probability in (1) at $j=1$ cannot tend to $1/2$.
For a bounded positive number of omissions the assertion only covers
the indicated levels. There is no estimate uniform in growing $j$.

The proof works more generally with $E^{(D(I))}$ replaced by
$A_I=A^{(\prod_{p\in I}p)}$ for **any fixed elliptic curve**
$A/\mathbb Q$ with image $S_3$ on $V=A[2]$ and
$\dim S=2$ for $S=\operatorname{Sel}_2(A/\mathbb Q)$.
Take $\Sigma$ to consist of infinity, two and the bad primes of $A$.
Use as $U$ the primes in the interval outside $\Sigma$ acting by
a three-cycle on $V$ and individually square throughout $\Sigma$.
Constants may depend on $A$. For $A=E^{(-1)}$ this is exactly
the set above, since $(p/431)=(-431/p)=1$ on those three-cycles.
In general these conditions have positive fixed density. The
quadratic tests for squareness are abelian and the commutator
subgroup maps onto $A_3$ in the residual field.

[Smith, Theorem 1.5](https://arxiv.org/pdf/2207.05674#page=4)
applies to the base curve by Assumption 1.1(1). It gives the
alternating transition model over twist parameters ordered by
absolute value. Its denominator $2H$ gives no relative error here.
Already for the untranslated size-$k$ family, any height $H$
containing it satisfies
\[
  \binom Nk/H\le \binom Nk/X^k\le (eN/(kX))^k
              \le (C/(k\log X))^k\qquad (1\le k\le N).
\]
The potential active indices of
[Definition 4.19](https://arxiv.org/pdf/2207.05674#page=33)
require identity Frobenius, which no prime here has on $V$.
[Volume IV, Theorem H](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex)
uses three-cycles in product order. We use its comparison identity
and the [common twist argument](HECKE_GROWING_PAIRINGS.md#uniform-estimate-on-a-face)
in a single interval. The extra issue for a large subset is that
the primes still available after fixing most of it can be biased.
Comparing **two disjoint lists** of pairs removes this restriction
from the last prime sum at every height above one.

## The signed estimate

Let $F_i(B)=2^{i-1}\operatorname{Sel}_{2^i}(B)$ in
$\operatorname{Sel}_2(B)$, and let $C_i(B)$ be the alternating
lifting pairing on $F_i(B)$ with radical $F_{i+1}(B)$. We use the
[lifting rule](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex)
from [Morgan–Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5).
It applies throughout the proof. The restrictions of scalars below
have no rational two-torsion, and their product pairings identify
with the elliptic pairings over the extension fields by
[Morgan–Smith, Theorem 4.5 and Example 4.6](https://arxiv.org/pdf/2206.13403#page=13).

Fix a basis $x,y$ of $S$. Write $f_t(I)=(-1)^{C_t(A_I)(x,y)}$
when $F_t(A_I)=S$, and zero otherwise.

**Lemma (Cancellation on arbitrary subsets).**
For every fixed $t\ge2$, uniformly in $R,T\subseteq U$,
\[
 \left|\frac{1}{N^t}
   \sum_{\substack{w_1,\ldots,w_t\in R\\\text{distinct}}}
   f_t(T\mathbin{\triangle}\{w_1,\ldots,w_t\})\right|
             \ll_t \exp(-c_t\sqrt{\log X}).                       \tag{2}
\]
This uses the full denominator even for small $R$. At $t=1$
we have
\[
 f_1(T\mathbin{\triangle}I)=f_1(T)\prod_{w\in I}\eta_w,\qquad
 \eta_w\in\{1,-1\},\qquad
 \left|\frac1N\sum_{w\in U}\eta_w\right|
                      \ll\exp(-c\sqrt{\log X}).                    \tag{3}
\]
An arbitrary restriction $w\in R$ can select just one of these signs.

## Which primes enter a comparison

For $d\le t-1$ let $P=((u_i,v_i))_{1\le i\le d}$ consist of $2d$
distinct elements of $U$. For $J\subseteq[d]$ write
\[
 K_J=\mathbb Q(\sqrt{u_i v_i}:i\in J),\qquad
 B_J(L)=\operatorname{Res}_{K_J/\mathbb Q}(A_L)_{K_J},\qquad
 W_J=V[\operatorname{Gal}(K_J/\mathbb Q)] .
\]
The pair characters are independent by ramification. The last module
is the marked two-torsion of $B_J(L)$ for every $L\subseteq U$,
with orthogonal sum Weil pairing $e_J$. Write $\pi_J$ for coordinate
sum to $V$ and also for the induced cohomology map.

At any $p\in U$ the fixed space on $V$ is zero. Since $V$
is self-dual via the Weil pairing,
[local duality and the Euler characteristic](sources/milne-arithmetic-duality-2006.pdf)
(Milne, I.2.3 and I.2.8) give $H^1(\mathbb Q_p,V)=0$.
Filtering the regular module by augmentation powers gives factors
$V$ after refinement. Exactness therefore gives
\[
 H^0(\mathbb Q_p,W_J)=H^1(\mathbb Q_p,W_J)=0                     \tag{4}
\]
even at the pair primes. The same filtration gives no global
invariants. At $\Sigma$ all the twists split locally. Elsewhere
outside $U$ the conditions are unramified by good reduction.
Indeed multiplication by two is finite étale there and the
component groups are trivial, so apply
[Česnavičius, Proposition 2.5(d)](sources/cesnavicius-selmer-flat-1301.4724v4.pdf).
Thus the local two-Kummer conditions and the marked Selmer space
$S_J$ of $B_J(L)$ are independent of $L$, even when $L$ meets the
pairs. In particular $S_\varnothing=S$.

In one quadratic step, the diagonal and sum sequence of
[Morgan–Smith, (8.4) and the exact sequence following it](https://arxiv.org/pdf/2206.13403#page=35)
has identical local conditions on its two ends. Indeed the two
twists defining the sum and intersection differ by a pair product.
The new quadratic field is disjoint from $K_J$, so base change
and transitivity of Weil restriction identify the middle variety
with $B_{J\cup\{i\}}(L)$. Consequently the sequence
$S_J\longrightarrow S_{J\cup\{i\}}\xrightarrow{\rho}S_J$
is exact at the middle for $i\notin J$, with $\rho$ the two-block
sum. In particular
\[
                \dim S_J\le 2^{|J|+1},\qquad \pi_J S_J\subseteq S. \tag{5}
\]
Surjectivity of the sum is unnecessary.

### First forms with an arbitrary common twist

Choose cocycles for a basis of each $S_J$ and for each pair $a,b$
of basis elements choose a continuous $\mathbb F_2$-valued primitive
\[
             d\gamma(g,h)=e_J(a(g),g b(h)).
\]
Existence follows from local Kummer isotropy and injectivity of
[Brauer localization](sources/milne-cft403.pdf) (Milne, VIII.4.2).
The actions and cocycles are unramified outside $\Sigma$ and the
pair primes, using the untwisted $B_J(\varnothing)$ and good
reduction there. At any extra odd prime the restriction of $\gamma$
to inertia is a character. Remove nonzero restrictions by adding the
characters of $\sqrt p$ at the finitely many such $p$. There is only
one nontrivial quadratic inertia character at an odd prime. The
coboundary identity then makes the primitive unramified there.

At each pair prime $r$ write $a=dP_r$ locally by (4).
The cochain $\gamma+e_J(P_r,b)$ is a character, since the two
differentials agree. If it is ramified, add the character of
$\sqrt r$ to $\gamma$. This normalization works simultaneously
at every pair prime, as the adjustment is unramified at every other
odd prime. It removes the need even for quadratic residue partitions
at the pairs. The module itself can still ramify there.

For $w\in U$ outside the pairs, we claim that for every $L$,
\[
 \begin{split}
 C_1(B_J(L\triangle\{w\}))(a,b)+C_1(B_J(L))(a,b)
       &=\psi_{ab}(\operatorname{Fr}_w),\\
 \psi_{ab}(\sigma)&=\gamma(\sigma)+e_J((\sigma-1)^{-1}a(\sigma),b(\sigma)).
 \end{split}                                                       \tag{6}
\]
The inverse exists over a three-cycle by the filtration. The right
side is a class function by [Morgan, Remark 3.2](https://arxiv.org/pdf/2309.02374#page=10).
His Proposition 3.3 requires splitting at bad places. Here the
common twist can have arbitrarily many bad primes, including $w$,
so we check the local terms of its proof.

Use the relative character $\chi$ of $\sqrt w$. In the induced
module of (8.4) lift $a$ by $(a,0)$ and use $\chi\cup\gamma$ as
correction cochain, as in [Morgan, (3.5)–(3.6)](https://arxiv.org/pdf/2309.02374#page=11).
At $\Sigma$ the lift works locally since $\chi$ splits. At good
unramified places outside $\Sigma\cup U$ use an unramified lift
of the Frobenius value. The local two-cocycle factors through
the residue group and has zero invariant. At every $r\in U$
use $a=dP_r$ and the lift $d(P_r,0)$. Its class is zero, so it
satisfies the local condition even at bad reduction. Its difference
from $(a,0)$ is the diagonal of $\chi\cup P_r$, giving the term
\[
        \operatorname{inv}_r\big(\chi\cup(\gamma+e_J(P_r,b))\big).
\]
The inner character is unramified by normalization at the pairs
and by unramified inputs at all other $r\in U$. Thus the term is
zero for $r\ne w$, including every inactive prime of $L$.
At $w$ the ramified quadratic character reads the Frobenius bit of
the inner character. This proves (6) whether $w$ is inserted or
deleted. In particular (6) with no pairs gives the product
identity in (3) with $\eta_w=(-1)^{\psi_{xy}(\operatorname{Fr}_w)}$.

Only the first-form tests have this restricted ramification
support. The conductors of the twists and their higher division
fields need no such bound.

## Cancellation for disjoint lists of pairs

Write $\beta$ for the alternating form on $S$ with $\beta(x,y)=1$.
For a list of varieties $B_J(L)$ indexed by subsets of the pairs
in $P$, consider the simultaneous translation
\[
  C_i \longmapsto C_i+\pi_J^*\beta \quad\text{if }J=[d],
       \qquad C_i\longmapsto C_i\quad\text{otherwise}.             \tag{7}
\]
Apply it at the indicated height $i$ only, on the domain determined
by the earlier forms. A formal history through $i$ consists of
alternating forms on successive radicals beginning at $S_J$.
A function odd under (7) changes sign on translating these formal
histories. This convention does not assume every history occurs.

At height one use any bounded list (length at most $3^{t-1}$)
of $B_J(L\triangle\{w\})$ with $w$ outside the pairs, allowing
different fixed $L$ in different entries. Let $g_P(w)$ be any
function of modulus at most one of their first forms odd under
(7). By (6), the only dependence on $L$ in the inputs is through
constant forms. The entries above the diagonal determine each
alternating form. Thus we can evaluate $g_P$ on every group
element satisfying the eligibility conditions, whether or not
that element occurs in the interval.

The actions, cocycles, primitives, pair fields and eligibility
tests factor through a common Galois quotient of order $O_t(1)$,
unramified outside $\Sigma$ and the pairs. Indeed the action
quotient is bounded, and on its kernel the cocycles are additive
with a bounded number of coordinates by (5). On their joint
kernel the primitives are additive too. Their joint kernel there
is normal in the full group by the coboundary identities, which
also show descent to the quotient. Use the same bounds for the
compositum for two lists, increasing the constants.

The group mean of $g_P$ on the eligible elements vanishes.
Moreover, if $d\ge1$ and $Q$ is another such tuple of $d$ pairs
disjoint from $P$, the group mean of $g_P\overline{g_Q}$ vanishes.
Here is the [commutator argument](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex)
for both statements.

Take $h,h'$ fixing $V$ and all pair fields on both lists, with
evaluations on $S$ given by $x^*\otimes v,y^*\otimes v'$ for the
dual basis and $e(v,v')=1$. Indeed the image of the joint
evaluation on the subgroup fixing $V$ is all of $V^2$.
A proper submodule would give a nonzero linear combination
restricting to zero, since $V$ is simple with endomorphism ring
$\mathbb F_2$. Inflation-restriction rules this out as
$H^1(S_3,V)=0$ by the normal subgroup of order three with zero
invariants. Further fixing an abelian extension preserves the
image, since the loss would be a trivial quotient of $V^2$.

For each pair of $P$ take inertia $s_i$ at $u_i$ switching just
that square root and fixing $V$. Put $h_0=h$ and
$h_i=[s_i,h_{i-1}]$. Each $h_i$ fixes all the modules. For any
input cocycle $a$ on either list,
\[
                 a(h_i)=(s_i-1)a(h_{i-1}).
\]
Thus $a(h_d)$ vanishes on an entry missing any pair of $P$.
Otherwise the product of the differences is the group norm
in characteristic two, giving a constant vector with coordinate
$(\pi_J a)(h)$. This also works for $d=0$ on a single list.

Multiplication by $[h_d,h']$ fixes eligibility, actions and
cocycle values since $h_d,h'$ fix the modules and the cocycles
are additive on that kernel. Expanding $d\gamma=a\cup b$ on the
same kernel shows that the primitive changes by
\[
             e_J(a(h_d),b(h'))+e_J(a(h'),b(h_d)).
\]
Pairing a constant vector uses the coordinate sum of the other
one. Hence this is precisely (7) on $P$ at height one. For
$d\ge1$ every entry on the disjoint list $Q$ misses an index of
$P$, so the second function is unchanged. The asserted means
vanish by this permutation of group elements. For $d=0$, taking
the sign on the plane changes $\eta$ by a minus sign, proving
its balance in the group.

### Uniformity in the interval

For fixed $t$ there is $Z\subset U$ with $|Z|\ll_t X^{1/4}$ such
that for $1\le d\le t-1$ and disjoint $P,Q$ of $d$ pairs each
using primes outside $Z$,
\[
 \left|\mathbb E_{w\in U} g_P(w)\overline{g_Q(w)}\right|
                 \ll_t \epsilon_X,\qquad
          \epsilon_X=\exp(-c\sqrt{\log X}),\quad c=c(A,t)>0.       \tag{8}
\]
Set a function to zero at its pair primes. The same estimate for
the single sign $\eta$ proves the remaining part of (3).

We apply the [uniform prime estimate](HECKE_DYADIC_FOUR.md#uniform-prime-estimates)
with the fixed set $\Sigma$ and at most $4(t-1)$ additional
places. For our degree bound $b$ all discriminants are at most
$X^B$ with $B$ fixed, by the local different bound
$e-1+e v_p(e)$ at ramification index $e$. Choose fixed
$0<\varepsilon<1$ with $2B\varepsilon<1/4$.
[Lemke Oliver–Smith, Definition 1.8 and Theorem 1.9](https://arxiv.org/pdf/2405.08383#page=3)
give $O_t(X^{2B\varepsilon})$ bad Galois fields of degree at most
$b$ in this range. Put every eligible prime dividing any of their
discriminants in $Z$, at most $B$ per field. For the remaining
pair tuples all bad Galois subfields are supported on $\Sigma$,
hence have bounded discriminant. The hypotheses of
[their Theorem 6.7](https://arxiv.org/pdf/2405.08383#page=39)
now hold at both endpoints. These exceed the required fixed power
of $\log(X^B)$ and the finitely many possible exceptional quadratic
zeros stay a fixed distance below one. Subtract the endpoint
estimates for each conjugacy class, with at most two endpoint
corrections. Eligibility has positive fixed density, so dividing
by $N$ proves (8). No prime of the common twist has to be tested
against $Z$ unless it serves as a comparison prime.

## From higher pairings to the last prime

We prove (2) with $t\ge2$. All variable sums are normalized by
$N$ per position. Discard $Z$ from the moving positions at cost
$O_t(|Z|/N)$, writing $R'=R\setminus Z$. Keep $T$ unchanged.
After $d$ comparisons there are $i=t-d$ remaining positions.
Each entry has the form $B_J(L\triangle I')$ where $I'$ is the
set of remaining primes and $L$ is fixed once the pairs are
fixed. The list has at most $3^d$ entries. Its test is a function
of modulus at most one of histories through $i$, odd under (7).
Initially this is $f_t$, with a single entry and $L=T$.

For $i\ge2$ split by histories through $i-1$ before squaring.
This fixes all last domains. Expand each function of the last
forms in characters on the product of the spaces of alternating
forms. Only characters odd under (7) occur, by translating each
Fourier coefficient. The number of parts and characters is
$O_t(1)$ by (5), and the coefficients have modulus at most one.

For one character times its earlier-history indicator, use
Cauchy–Schwarz in the other $i-1$ variables, keeping the next
variable inside the square. The diagonal costs at most $1/N$.
Off it we compare distinct choices $u,v$ in $R'$ disjoint from
previous pairs. Each remaining variable must avoid both choices.
Replace each entry by the two twists $B_u,B_v$ at these choices
and their comparison variety
\[
 B'=\operatorname{Res}_{\mathbb Q(\sqrt{uv})/\mathbb Q}
                              (B_u)_{\mathbb Q(\sqrt{uv})}.
\]
It adds index $d+1$ to $J$. Their relative squareclass is $uv$
regardless of membership of $u,v$ in $L$.

Use the [orthogonal lift identity (9)](HECKE_SHA_PROGRAMMING.md#5-lowering-the-pairing-index).
On the common earlier history, for $a,b$ in the common $F_i$,
\[
 C_i(B_u)(a,b)+C_i(B_v)(a,b)=C_{i-1}(B')(a',b'),                \tag{9}
\]
where $a',b'$ in $F_{i-1}(B')$ lift $a,b$ under $\rho$ and
are orthogonal to its kernel there. Indeed the sum and difference
isogeny $\phi:B_u\times B_v\to B'$ has
$\phi^\dagger\phi=[2]$ and $\phi^\dagger=(\rho,\rho)$ on
two-torsion. For a pair of $2^i$-Selmer lifts $z$ of $(a,a)$,
$\phi z$ is killed by $2^{i-1}$ since $\phi$ kills the diagonal
on two-torsion. We can regard it as a $2^{i-1}$-Selmer class
by the lifting rule. For $a'=2^{i-2}\phi z$ we have
$\phi^\dagger a'=(a,a)$, hence $\rho a'=a$. For $k$ in the
indicated kernel, adjunction on the images in Sha gives
\[
 C_{i-1}(B')(a',k)=\langle \phi z,k\rangle_{\rm CT}
                 =\langle z,\phi^\dagger k\rangle_{\rm CT}=0.
\]
Use the analogous $z'$ over $(b,b)$. The right side of (9) is
$2^{i-2}\langle\phi z,\phi z'\rangle_{\rm CT}
=2^{i-1}\langle z,z'\rangle_{\rm CT}$, as required. Changing
either orthogonal lift adds a kernel element perpendicular to
the other lift.

The product of the same character at $u,v$ is determined by
(9), expanding its evaluations in basis wedges. Keep both
earlier-history indicators and set the product to zero on formal
histories where any required orthogonal lift fails. This gives
a test on histories through $i-1$ on the enlarged list. Translation
(7) for the enlarged tuple affects only the new restrictions of
previously full indices. Their sum maps are $\pi_J\rho$, so the
translation preserves every lift test and adds exactly the old
translation to (9). It fixes the two indicators. The new function
is therefore odd as required.

In particular, writing $A_0$ for the normalized sum after deleting
$Z$, iteration gives
\[
 |A_0|^{2^{t-1}}\ll_t N^{-1}+
    \mathbb E_{P\in U^{2(t-1)}}
       \left|\mathbb E_{w\in U}\mathbf{1}_{R'}(w)g_P(w)\right| .      \tag{10}
\]
Here invalid tuples, including those outside $R'$ or with a
collision, contribute zero. For precision, at each node one can
maximize the absolute normalized sum over all odd tests given
the pairs so far. The space of such bounded tests is compact.
Writing this maximum as $M(P)$, the bounded expansion and
Cauchy–Schwarz give
\[
 M(P)^2\ll_t N^{-1}+\mathbb E_{u,v\in U} M(P,(u,v)).
\]
Jensen's inequality iterates this bound with invalid children
set to zero. At each leaf choose a maximizing test $g_P$.
The list and function of its first forms can depend on $P,R,T$.
They are fixed before evaluation at $w$ and define the test
on all of $U$, with zero at the pair primes.

It would be invalid to invoke Chebotarev directly on $R'$ in
(10). Choose phases $\lambda_P$ of modulus one to remove the
absolute values in the outer average. Cauchy–Schwarz in $w$
bounds the square of that average by
\[
 \mathbb E_{w\in U}\left|\mathbb E_P\lambda_P g_P(w)\right|^2
 \ \le\ \mathbb E_{P,Q}
       \left|\mathbb E_{w\in U}g_P(w)\overline{g_Q(w)}\right|
 \ll_t N^{-1}+\epsilon_X .                                      \tag{11}
\]
Overlapping tuples have mass $O_t(1/N)$. All other nonzero
terms satisfy (8) since $t-1\ge1$. This last squaring is what
allows an arbitrary set $R$. Equations (10)–(11) and the deletion
cost give (2), decreasing $c_t$.

## Sampling without replacement

Write $s=\min(k,N-k)$. If $k>N/2$, replace $I$ by its complement
and $T$ by $T\triangle U$. Thus we can sample $s$ primes. For a
fixed $t\le s$ first draw a uniform $(s-t)$-subset $F$, and then
draw $t$ distinct primes uniformly from $R=U\setminus F$. The union
is uniform by symmetry. For $t\ge2$ apply (2) with common twist
$T\triangle F$. Since $|R|\ge N/2$, converting $N^t$ to the
falling factorial $(|R|)_t$ costs only $O_t(1)$.

For $t=1$ the conditional mean by (3) is a sign times the mean of
$\eta$ on $R$. Now $R$ is a uniform subset of size $m=N-s+1$.
If $\bar\eta$ is the overall mean, the variance of the sample mean is
\[
        \frac{N-m}{m(N-1)}(1-\bar\eta^2)\ll N^{-1},
\]
by expanding the square with inclusion probabilities $m/N$ and
$m(m-1)/(N(N-1))$. Hence its expected absolute value is at most
$|\bar\eta|+O(N^{-1/2})$. We have proved, uniformly for $s\ge t$,
\[
       |\mathbb E_I f_t(T\triangle I)|
                        \ll_t \exp(-c_t\sqrt{\log X}).             \tag{12}
\]

Let $p_t$ be the probability that $F_t=S$ on the sampled twist.
Then $p_1=1$ and $2p_{t+1}-p_t=\mathbb E f_t$ since the only
nonzero alternating form on a plane is nonsingular. Thus
$p_j-p_{j+1}=2^{-j}+O_j(\exp(-c_j\sqrt{\log X}))$ for $s\ge j$.

This difference counts exactly the group in (1). Indeed $F_{j+1}=0$
forces rank zero since point classes lift to every level and
there is no rational two-torsion. Kummer now identifies each
$2^i$-Selmer group with $\operatorname{Sha}[2^i]$. No element
of order $2^{j+1}$ can occur, as its multiple by $2^j$ would
survive. The whole two-primary group is therefore finite,
and $\dim F_i$ counts its cyclic factors of order at least $2^i$.
The value two through $j$ and zero thereafter gives precisely
the two claimed factors. Conversely those factors already account
for the whole two-Selmer dimension by Kummer, forcing rank zero
and these dimensions. This uses no finiteness hypothesis on the
full Tate–Shafarevich group.

For every fixed $h$ the mass outside the first $h$ groups is
$2^{-h}+O_h(\exp(-c_h\sqrt{\log X}))$ when $s\ge h$.
For random $K$ add at most $\Pr(\min(K,N-K)<h)$ to the error.
First let $X$ and then $h$ tend to infinity. The tail bound and
the finitely many atom estimates prove the total variation and
rank assertions. The mean rank also tends to zero since it is
bounded by twice the proportion of positive ranks. Independent
selections with common probability
$\theta_X$ qualify whenever $N\min(\theta_X,1-\theta_X)\to\infty$,
by the binomial variance. This includes $\theta_X=1/2$.

### Further thinning

Two consequences illustrate the uniformity.

* Independent inclusion probabilities may vary prime by prime in
  $[\delta_X,1-\delta_X]$ with $0<\delta_X<1/2$ and
  $N\delta_X\to\infty$. To obtain probability $p_w$, take the
  symmetric difference of independent samples with respective
  probabilities $\delta_X$ and $(p_w-\delta_X)/(1-2\delta_X)$.
  Condition on the second sample as $T$ and use the common
  probability result.
* Even inside a deterministic pool $U'\subseteq U$ of size $n$
  with $\log(N/n)=o(\sqrt{\log X})$, uniform $k$-subsets with
  $\min(k,n-k)\to\infty$ have rank zero with probability tending
  to one. Indeed for each fixed $t\ge2$ the same sampling proof
  loses only $O_t((N/n)^t)$ in (2), so $p_{h+1}=2^{1-h}p_2+o_h(1)$
  for $h\ge2$. The full geometric law follows if each sign $\eta$
  has proportion at least some fixed $\delta>0$ in $U'$. To see
  first-step balance, sample the smaller side using one independent
  fair choice from each of $\min(k,n-k)$ disjoint pairs drawn by
  a uniform permutation. A mixed pair cancels the conditional
  product mean. During the first $\min(k,n-k,\lfloor\delta n/4\rfloor)$
  pairs both signs still have at least $\delta n/2$ representatives
  before each draw, so the probability of no mixed pair tends to
  zero. Without a balance condition the first step really can be
  deterministic, for instance on the pool with $\eta=1$.
