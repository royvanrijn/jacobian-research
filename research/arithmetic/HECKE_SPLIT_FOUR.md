# An eighth law with one split prime and three three-cycles at 431

One completely split prime can supply **both** marked Selmer classes.
This leaves three varying primes with zero local cohomology. Comparing
two choices in each of two positions reduces the third pairing to
a first pairing at the remaining prime. We can also let the split
prime vary, even when it is the largest of the four.

This is a different family from the [quarter law](HECKE_FOUR_QUARTER.md).
There all four primes act by transpositions. The argument here gives
no third-pairing law for that configuration. See the separate
[conditional successive law](HECKE_FOUR_THIRD.md) for that case.

## The family and the law

Write $E=[1,-1,1,-9,-8]$, $E_D=E^{(D)}$ over $\mathbb Q$ and
$V=E[2]$. Among primes away from $2,431$ let $\mathcal S$ and
$\mathcal U$ be those acting trivially and by a three-cycle on $V$,
respectively. Equivalently $t^3-t-8$ splits completely or is
irreducible. Fix either sign $\epsilon\in\{1,-1\}$. Take
\[
 a\in\mathcal S,\qquad p<q<r\text{ in }\mathcal U,\qquad
 m=pqr,\qquad D=\epsilon am\equiv1\pmod4.
\]
Let $\mathcal A$ consist of these twists with
$\dim_{\mathbb F_2}\operatorname{Sel}_2(E_D)=2$.
There is an equivalent test using $a$ and one Legendre symbol, given
below. Write $C_j=\mathbb Z/2^j\mathbb Z$.

**Theorem (One marked split prime).**
Sample $\mathcal A$ uniformly, either with all four
primes in $[X,2X)$ or with $|D|\le X$. Let $M$ count the primes in
$[X,2X)$ and $L=\log\log X$. For the two orders respectively,
\[
 |\mathcal A|\sim\frac{M^4}{3888},\qquad
 |\mathcal A|\sim\frac{X L^3}{972\log X}.                         \tag{1}
\]
In each order and for $j=1,2,3$,
\[
 \Pr_{\mathcal A}\big(\operatorname{Sha}(E_D/\mathbb Q)[2^\infty]
                    \simeq C_j^2\big)
       =2^{-j}+
 \begin{cases}
  O(\exp(-c\sqrt{\log X}))&\text{in the box},\\
  O((\log L)/L)&\text{in product order}
 \end{cases}                                                     \tag{2}
\]
for some $c>0$. Each of these events implies rank zero. In particular
the lower relative density of rank zero is at least $7/8$.
The remaining eighth survives three pairings. Its further distribution
is open here.

For comparison, [Theorem H and its fixed-count proof](HECKE_PRIME_DEPTH.md#a-fixed-number-of-twisting-primes)
already apply to three additional primes with product locally square at
the old places for a **fixed** initial plane, for example on
[$E_{61}$](HECKE_FIXED_LAMBDA_SHA.md#two-explicit-planes).
The [fixed cyclotomic degree law](HECKE_FIXED_LAMBDA_SHA.md#higher-pairings-with-the-support-varying)
allows varying support with an unrestricted number of three-cycles.
Here the prime count stays four. We adapt the [box argument for
growing pairings](HECKE_GROWING_PAIRINGS.md#uniform-estimate-on-a-face)
to a moving split prime of arbitrary relative size.
[Smith, Theorem 1.5](https://arxiv.org/pdf/2207.05674#page=4) gives
the general distribution benchmark. His [Theorem 4.18 and
Definition 4.19](https://arxiv.org/pdf/2207.05674v2#page=32)
give the grid hypotheses.
In particular the three-cycles cannot serve as active indices in
that definition.

## Which twists have a plane?

The [base descent](HECKE_PRIME_PAIRING.md#the-plane-from-two-rational-points)
gives $\operatorname{Sel}_2(E)=0$, residual image $S_3$, sign field
$\mathbb Q(\sqrt{-431})$ and minimal discriminant $-431$.
Relax just the condition at $a$ and denote the global space by $S_a$.
Its localization is a plane complementary to the unramified plane.
Indeed the strict group is zero and
[Mazur and Rubin, Lemma 3.2](https://arxiv.org/pdf/0904.3709#page=8)
gives dimension two. Even the projection modulo the unramified
condition is injective by base vanishing.

This image is totally singular for the local quadratic refinement
by global reciprocity, since the base Kummer conditions are totally
singular at every other place. The two ramified square classes at
$a$ give exactly the two totally singular complements of the
unramified plane, by [Klagsbrun, Mazur and Rubin, Lemmas 5.2, 5.4 and
Proposition 5.8](https://annals.math.princeton.edu/wp-content/uploads/annals-v178-n1-p05-p.pdf#page=16).
The two complements meet in zero. In dual coordinates relative to
one of them they are graphs of zero and the nonzero alternating
binary $2\times2$ matrix, which is invertible.
Thus define $\sigma_a\in\{\pm1\}$ by requiring that the local twist
by $au$, for a unit $u$ with $(u/a)=\sigma_a$, have Kummer image
$\operatorname{loc}_a S_a$.

All other conditions for $E_D$ agree with the base conditions.
At two the twist is unramified, at 431 it is unramified on a curve
of multiplicative reduction with odd discriminant valuation and at
infinity the discriminant is negative. At a three-cycle even the full
local $H^1$ vanishes by local duality and the Euler characteristic.
Use [Mazur and Rubin, Lemma 2.10](https://arxiv.org/pdf/0904.3709#page=7)
and the unramified condition elsewhere. Consequently
\[
 \operatorname{Sel}_2(E_D)=
 \begin{cases}
    S_a & (\epsilon m/a)=\sigma_a,\\
    0   & (\epsilon m/a)=-\sigma_a .
 \end{cases}                                                     \tag{3}
\]
There is no assumption on the distribution of $\sigma_a$.

For a fixed $a$ partition each of $p,q,r$ by its label
$\lambda_a(v)=(v\bmod8,(v/a))$. These labels decide (3) and the
congruence on $D$. Two choices of a prime in the same position
and label have product locally square at $2,a,431,\infty$.
Indeed each three-cycle prime is square modulo 431 by reciprocity
and the sign field.

## Comparing the three pairings

Put $F_i=2^{i-1}\operatorname{Sel}_{2^i}$ and write $B_i$ for the
alternating lifting form on $F_i$ with radical $F_{i+1}$, using
[the lifting rule](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex)
from [Morgan and Smith, Theorem 1.3 and Example 1.4](https://arxiv.org/pdf/2103.08530v3#page=5).
There is no rational two-torsion. On $\mathcal A$ fix a basis
$x,y$ of $S_a$ and write $b_i=B_i(x,y)$ while the plane survives.
The first one at $j$ gives $F_1=\cdots=F_j=S_a$, $F_{j+1}=0$.
Rational points survive every step, so the rank is zero.
The dimensions count cyclic factors of length at least $i$ in
$\operatorname{Sel}_{2^{j+1}}$. Kummer therefore gives exactly
$C_j^2$ in (2), since any longer factor in $\operatorname{Sha}$
would already be detected at $j+1$. Conversely $C_j^2$ exhausts
the two dimensions in the Kummer sequence and forces this first
one. No finiteness hypothesis on $\operatorname{Sha}$ is needed.

For $t=1,2,3$ it suffices to bound the mean on $\mathcal A$ of
\[
 f_t=\mathbf1_{b_1=\cdots=b_{t-1}=0}(-1)^{b_t},                  \tag{4}
\]
extended by zero on failure. We give the height-three specialization
of the [comparison in Theorem H](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex).
Throughout a comparison hold $a$ and the three labels fixed.

### A difference

For two choices $u,v$ in one position use the restriction of scalars
$R$ of the first twist $B_u$ from $\mathbb Q(\sqrt{uv})$, where
$B_v$ is its twist by $uv$. The same notation applies after a
previous comparison. The residual module for a set $J$ of compared
pairs is $W_J=V[\operatorname{Gal}(K_J/\mathbb Q)]$ for the compositum
$K_J$ of their quadratic fields, with the orthogonal sum pairing.
The pair fields are independent since the primes are distinct.
The augmentation filtration refines to copies of $V$. Thus there
are no rational invariants and local $H^1$ vanishes at every
three-cycle prime, including the comparison primes. The product
polarization and sum of origin divisors descend. Each residual
Selmer space is fixed as the remaining primes vary with fixed labels,
by local squareness at $2,a,431,\infty$, the vanishing just proved
and good reduction elsewhere.

Suppose $B_u,B_v$ retain their common two-Selmer space $T$ in
$F_k$, $k=2$ or $3$. Then for $T'=\operatorname{Sel}_2(R)$
and the diagonal and sum maps,
\[
 0\longrightarrow T\xrightarrow{\Delta} T'
   \xrightarrow{\pi} T\longrightarrow0,\qquad F_{k-1}(R)=T',
 \qquad B_{k-1}^R=\pi^*(B_k^{B_u}+B_k^{B_v}).                    \tag{5}
\]
Here is the [full-survival argument](HECKE_PAIRING_CUBES.md#a-difference-lowers-the-height)
with these labels. The residual exact sequence and absence of
invariants give injectivity and identify the middle kernel on
cohomology. A diagonal preimage is Selmer since the pair field
splits at the old places $2,a,431,\infty$, local $H^1$ vanishes
at the other twist and comparison primes and restriction to inertia
detects the unramified condition elsewhere. The sum map is induced
by trace. For paired $2^k$-Selmer lifts $w$ of $(z,z)$ with $z\in T$,
the sum and difference isogeny $\phi:B_u\times B_v\to R$ kills the
residual diagonal and satisfies $\phi^\dagger\phi=[2]$. Thus
$2^{k-2}\phi w\in F_{k-1}(R)$ projects to $z$. The diagonal also
survives by functoriality, proving the space assertions. It pairs
to zero by adjunction since $B_{k-1}^{B_u}=0$. On the displayed
lifts naturality gives the sum of forms by $\phi^\dagger\phi=[2]$.
This proves (5) on every choice of lifts.

### Two differences for the third sign

Use independent prime intervals for $p,q,r$ and the full prime counts
in them as normalizers. Retain the ordering and any product bound
as indicators. Cauchy–Schwarz in $(q,r)$ duplicates $p$. For distinct
$p,p'$ write $R$ for their comparison and use superscripts $p,p'$
for the two elliptic curves, still depending on $q,r$. When both
first forms vanish, (5) at $k=2$ gives lifts $X,Y$ of $x,y$ in
$\operatorname{Sel}_2(R)$. Choose them once for the fixed labels,
since both the spaces and maps are fixed. If the event never occurs,
the contribution is zero.

By (5) at $k=3$ the product of the two $f_3$ is
\[
 \frac14\mathbf1_{B_1^p=B_1^{p'}=B_1^R=0}
 \sum_{i,j=0}^1
 (-1)^{B_2^R(X,Y)+i b_2^p+j b_2^{p'}}.                           \tag{6}
\]
Indeed the sum enforces both second bits zero, in which case $B_1^R$
vanishes on the whole space by (5). This extra first-form test
makes every term well defined before the two bits are enforced.

For each of the four terms use Cauchy–Schwarz in $r$ to duplicate
$q$. Off the diagonal, the first-form tests must hold at both
$q,q'$. For each of $p,p',R$ apply (5) at $k=2$ to its two twists
at $q,q'$. Again lifts can be chosen independently of $r$ if the
tests ever hold. This leaves only first forms. Exactly one signed
entry uses **both** pairs, that from $R$. Its inputs project by
the successive coordinate sums to $x,y$. The other entries and all
indicators use at most one pair. This reduction is pointwise and
never conditions an error estimate on a possibly rare event.

For $f_2$ freeze $q$ and duplicate only $p$. On both first-form
tests (5) gives one signed first-form entry on $R$ with projections
$x,y$, while the tests use no pair. For $f_1$ freeze $p,q$ and
use the original entry with no comparisons. In each case $r$ is
the final prime. After squaring, all remaining ordering and product
restrictions on it intersect in an interval.

## Uniformity at the last prime

Let $J_*$ be the set of all pairs used, of size $0,1$ or $2$.
Put $\Sigma=\{2,431,a\}$ together with the previously chosen
three-cycle primes, at most four. The final first-form tests factor
through one Galois extension of bounded degree unramified at finite
primes outside $\Sigma$, uniformly in **all** the primes.
Here and below the final prime is distinct from the chosen primes.

Indeed the spaces needed in (5) have dimensions at most eight.
Use the actions on $W_J$, the cocycles for bases and the primitives
$d\gamma_{zw}=z\smile_e w$ for first-form entries on a common space,
with $e$ the additive Weil pairing there. The cocycles are unramified
off $\Sigma$ even at a reference choice of the final prime, since
there $W_J$ is unramified and every class locally zero. Kummer
isotropy and Brauer injectivity give the primitives. At each extra
odd prime subtract the quadratic character of that prime if the
inertia character of the primitive is nontrivial. The cocycle law
bounds the combined image of the actions and cocycles, and on their
joint kernel each primitive is a conjugation-invariant homomorphism
to $\mathbb F_2$ by its differential equation. This proves the
degree and ramification assertions, also after adjoining the labels
modulo eight and the quadratic residue tests at odd primes of $\Sigma$.

Within each such label compare $r$ with any reference prime $r_0$
in the same class. Their product is square at every place of
$\Sigma$ and at infinity. The [local comparison (5)–(6)](HECKE_SHA_PROGRAMMING.md#the-local-comparison)
gives the first-form entry up to a constant on this class as
\[
 \psi_{zw}(\tau)=\gamma_{zw}(\tau)+e(P,w(\tau)),\qquad
       (\tau-1)P=z(\tau),\qquad \tau=\operatorname{Fr}_r .
\]
Both inputs vanish locally at the two new primes, so the coboundary
lifts there work also on the reference twist. This class function
needs no field ramified at $r_0$. The reference can be taken
outside the interval by Chebotarev for the label conditions.

The signed function has group average zero. To see the flip, use
[simultaneous evaluation](HECKE_SHA_PROGRAMMING.md#relations-and-uniformity)
to take $h,h'$ fixing $V$ and all pair fields with
$x(h),y(h')$ pairing to one and $x(h')=y(h)=0$.
Starting with $b=h$, replace $b$ successively by $[g_i,b]$,
where $g_i$ is inertia interchanging just the coordinates of the
$i$-th pair. For a cocycle $z$ each step replaces $z(b)$ by
$(g_i-1)z(b)$, since $b$ acts trivially on every module. Thus
$z(b)$ ends as zero if $J\ne J_*$ and as the constant vector of
value $(\pi_J z)(h)$ otherwise, with $\pi_J$ the full coordinate
sum. This uses the group norm identity in characteristic two,
including the empty product. Multiplication by $[b,h']$ fixes
actions, cocycles and abelian labels. By the primitive equation
the change of $\psi_{zw}$ is
\[
                   e(z(b),w(h'))+e(z(h'),w(b)).
\]
It is one on the unique signed entry using $J_*$, since pairing
a constant vector with another vector uses its coordinate sum.
It is zero on all other entries. This proves cancellation, including
the indicators, by a bijection of group elements.

### Exceptional fields at different prime sizes

Adapt the [uniform estimate for the quarter law](HECKE_FOUR_QUARTER.md#3-uniformity-for-up-to-three-vertices)
to dyadic intervals of unrelated sizes. Let $d$ bound all field
degrees above, including the fields for just the residue and
splitting tests. For any Galois subfield with largest ramified
prime other than $2,431$ in $[P,2P)$, its absolute discriminant
is at most $(2P)^B$ for a fixed $B$. Indeed there are at most five
moving primes, ramification above $d$ is tame, and at smaller
primes the local different exponent is bounded by
$e-1+e v_\ell(e)$ for ramification index $e$ at $\ell$.
With no moving ramification the discriminant is bounded.

Take $0<\rho<1$ with $2B\rho<1/4$. For each dyadic $P$ delete
from $[P,2P)$ every prime dividing the discriminant of a $\rho$-bad
field of degree at most $d$ and discriminant at most $(2P)^B$.
By [Lemke Oliver and Smith, Definition 1.8 and Theorem 1.9](https://arxiv.org/pdf/2405.08383#page=3)
there are $O(P^{1/4})$ such primes. If the primes in $\Sigma$
other than $2,431$ remain, every bad Galois subfield of the test
field has bounded discriminant. Otherwise use the dyadic interval
of the largest moving ramified prime of **that subfield**. It would
have been deleted, even if much smaller than the largest prime
of the ambient field.

In product order use only boxes whose lower endpoints are at least
$\exp(L^2)$ for now. Write $[R,2R)$ for the final interval.
The discriminant bound for the full field is $(2X)^{O(1)}$ in both
orders. Thus $R$ eventually exceeds every required fixed power
of the logarithm of this bound, even if $a$ is the largest prime.
The bad subfields supported at $2,431$ come from a fixed finite set.
For them the log-discriminant and exceptional-zero conditions of
[Lemke Oliver and Smith, Theorem 6.7](https://arxiv.org/pdf/2405.08383#page=39)
hold uniformly for large $R$, since any fixed exceptional zero is
strictly below one. Subtract the endpoint estimates on any subinterval
of $[R,2R)$. For class functions bounded by one we obtain their
group average times the prime count, with error
\[
          O\big((R/\log R)\exp(-c_0\sqrt{\log R})\big).           \tag{7}
\]
There are boundedly many conjugacy classes. Excluding the deleted
final primes and any endpoint or collision corrections also fits
this error.

### The box estimate

Write $P_0$ for the least lower endpoint of the four intervals.
Normalize by the product of their prime counts, without imposing
any conditions. Deleted primes in any position cost
$O(P_0^{-3/4}\log P_0)$ for large $P_0$. Fix a remaining $a$ and
labels satisfying (3) and the sign condition. For $f_3$ the final
sum after the two duplications in (6) has normalized size
$O(\exp(-c_0\sqrt{\log R}))$ by the flip and (7). Repeated choices
in either duplicated position cost at most $O((\log P_0)/P_0)$
before taking roots. Taking the two square roots, summing over the
boundedly many labels and averaging over $a$ gives
\[
    \left|\mathbb E_{\rm box}\mathbf1_{\mathcal A} f_t\right|
             \ll\exp(-c_1\sqrt{\log P_0}),\qquad t=1,2,3.         \tag{8}
\]
The shorter arguments for $t=1,2$ require at most one square root.
All cutoffs are retained inside the indicators. The estimate uses
complete intervals as denominators even when very few tuples qualify.

For unsigned counts, conditional on three-cycle Frobenius at $r$,
the eight labels $\lambda_a(r)$ are uniform in the finite Galois
group. Indeed $\mathbb Q(V)$ has only the sign field as a nontrivial
abelian subextension, ramified at 431, whereas the label field is
unramified there. For fixed $a,p,q$ the congruence on $D$ selects
half the labels and (3) selects half again. Thus by (7), in any
box with the same cutoffs, $\mathcal A$ counts one quarter of
the tuples of the indicated splitting types before these two tests,
up to the normalized error in (8).

## Counting and stopping

The densities of $\mathcal S,\mathcal U$ are $1/6,1/3$. In the
common box the number before the two tests is asymptotic to
$M^4/(6\cdot3^3\cdot3!)$ by fixed-field Chebotarev and ordering
$p,q,r$. This proves the first count in (1).

In product order the corresponding count before the tests is
\[
      \sim 4\cdot\frac16\left(\frac13\right)^3
                  \frac{X L^3}{3!\log X}.
\]
For details, order the four factors and fix the position of $a$.
Products below $\sqrt X$ are negligible, and for the others the
largest prime exceeds $X^{1/8}$ apart from endpoints. For a prefix
of product $d'$ the number of choices is $O(X/(d'\log X))$.
Put $Z=X^{1/L}$. Prefixes with any prime above $Z$ cost
$O(X L^2\log L/\log X)$ by Mertens' estimate. For smaller prefixes
the largest prime has the specified density times
$(1+o(1))X/(d'\log X)$ uniformly, since $d'\le Z^3=X^{o(1)}$.
The ordered reciprocal sum for the three smaller primes is
asymptotic to $L^3/3!$ times the product of their densities.
Indeed partial summation of the fixed-field prime theorem gives
$\delta\log\log z+O(1)$ for each type of density $\delta$.
Successive summation with weights $(\log\log z)^i$ then gives
the factors $1/(i+1)$ for $i=0,1,2$. Summing the four positions
gives the stated count.

Omitting boxes with any lower endpoint below $\exp(L^2)$ costs
$O(X L^2\log L/\log X)$ by the same prefix bound and the reciprocal
mass up to $2\exp(L^2)$. The sum of full box normalizers over
dyadic boxes meeting the product range is $O(X L^3/\log X)$.
Every tuple in them has product at most $16X$, and the largest-prime
bound applies also with repetitions and arbitrary order, by allowing
all primes and at most $4!$ orderings. Hence the error in (8) summed
over the retained boxes costs a relative $O(\exp(-c_1 L))$.
Applying the one-quarter factor proves (1) in product order.

Finally (8) divided by the counts in (1), with the omitted part
restored, bounds the mean in (4) by the respective error in (2).
That mean is the probability of surviving step $t$ minus the
probability of stopping there. Their sum is the probability of
surviving the previous step, initially one. Halving successively
proves (2). $\square$
