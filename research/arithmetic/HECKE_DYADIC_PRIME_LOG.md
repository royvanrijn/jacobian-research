# A Gaussian prime sum independent of the full Selmer tower

Take $E=[1,-1,1,-9,-8]$, fixed $\delta=\pm1$ and
$D=\delta\prod_{q\in J}q$ for a uniform $k$-subset of the primes
of $[X,2X]$, with $k\to\infty$ and $k=X^{o(1)}$. Use
[the tower proof](HECKE_DYADIC_GOLDFELD.md) in range (U) and
[the zero density note](HECKE_DYADIC_ZEROS.md), with equation
prefixes G and Z respectively. Use their fixed exceptional set
$\Sigma$ including the primes ramified in the profile field.
Write $\chi_D(p)=(D/p)$, $\lambda_p=a_p(E)/\sqrt p$ off $\Sigma$,
and set
\[
 L=2k\log X,\qquad V=\log L,\qquad W=(\log X)^{16},\qquad
 Y=\exp(L/V^2),\qquad
 G_D=\frac1{\sqrt V}\sum_{W<p\le Y,\ p\notin\Sigma}
                 \frac{\lambda_p\chi_D(p)}{\sqrt p}.
\]
The profile $\mathcal P$ specifies the residues and residual conjugacy
types of the primes in a uniform ordering as in G(5).
Write $\mathbf d=(d_j)_{j\ge1}$ for the dimensions of the subspaces
$2^{j-1}\operatorname{Sel}_{2^j}(E_D/\mathbb Q)$ of the two-Selmer
group. Let $N$ be standard normal,
$m_h=\mathbb E N^h$, and $\Phi$ its distribution function.

## Statements

**Theorem (Gaussian prime sum and full tower).**
Unconditionally, for every fixed integer $h\ge0$ and real $z$,
\[
 \begin{split}
  \mathbb E\, B(\mathcal P,\mathbf d)(G_D^h-m_h)&=o(1),\\
  \mathbb E\, B(\mathcal P,\mathbf d)
                 (1_{\{G_D\le z\}}-\Phi(z))&=o(1)
 \end{split}                                                     \tag{1}
\]
uniformly over all functions $|B|\le1$, which may vary with $X$.
This also holds conditionally on either root sign $w=(-1)^b$.
On that sign the limiting path starts at $r$ with probability
$2\pi_r$ for $r\equiv b$ modulo two and zero otherwise, with
the transition $T$ of G(3).
In particular one may specify an entire path of positive limiting
mass. The arithmetic data here describe the isomorphism types of the
Selmer groups at all two-power levels as in
[the rank interpretation](HECKE_DYADIC_GOLDFELD.md#the-rank-interpretation).

More generally $B$ in (1) may use all of the following data
simultaneously.

* The active primes $B'$ in their ordered positions (residual type
  identity or transposition) and the label $((P_{\rm aux}/p))_{p\in B'}$
  of the product $P_{\rm aux}$ of the remaining primes.
* The marked spaces $F_j=2^{j-1}\operatorname{Sel}_{2^j}(E_D/\mathbb Q)$
  inside $H^1(\mathbb Q,E[2])$, using the canonical identification
  on two-torsion, and the alternating lifting forms $C_j$ of
  [G(9)](HECKE_DYADIC_GOLDFELD.md#higher-pairings-on-the-varying-kernel)
  on them, for every $j\ge1$.

The factorization holds also uniformly conditional on profiles
with at least $c k$ auxiliary primes for any fixed $c>0$.
For these marked or conditional assertions (1) uses the **actual**
arithmetic probabilities. It requires no limiting distribution on
the ambient cohomology space.

**Proposition (Longer smooth weight and one zero statistic).**
Put $v=100/L$, $x=\exp(L/10)$. Unconditionally,
\[
 \mathbb E\left|
  \sum_{p\le x,\ p\notin\Sigma}
       \frac{\lambda_p\chi_D(p)}{\sqrt p}\,p^{-v}
                    \left(1-\frac{\log p}{\log x}\right)
             -\sqrt V G_D\right|^2\ll\log V.                    \tag{2}
\]
Assume [elliptic RH (E)](HECKE_DYADIC_ZEROS.md#inputs-and-comparison).
Use $Z_L(f)=\sum_\gamma f(L\gamma/(2\pi))$, with both signs of
the ordinates and all central zeros of the completion counted.
For every real even Schwartz function $f$ of Fourier support
in $[-\sigma,\sigma]$, $\sigma<1/2$, and each fixed $h\ge0$,
\[
 \mathbb E\,G_D^h Z_L(f)
       =m_h\big(\widehat f(0)+f(0)/2\big)+o(1).                  \tag{3}
\]
One may replace $G_D^h,m_h$ by $1_{\{G_D\in I\}},\Pr(N\in I)$
for any fixed interval $I$. Statements (2) and (3) hold uniformly
conditional on every feasible profile, hence also for either sign.
Equation (3) uses one zero statistic and makes no assertion about
conditioning it on the tower.

The [marked logarithm argument](HECKE_TWIST_LOGARITHMS.md#a-source-of-randomness-invisible-to-bounded-descent)
uses boxes of ordinary discriminants. Here all the factors of $D$
come from one interval. In the proof of Z(14) the pointwise
character estimate used after the Selmer comparisons assumes
Dedekind ERH. We remove that input for (1) by counting the
exceptional quadratic characters with their prime sum weights.
Large conductors are handled by averaging even with the pairing
and label functions present.

## Coefficients and character averages

Write $M$ for the interval prime count. All profile cells have
$\asymp M$ primes, with $M\sim X/\log X$. For $y\ge3$,
\[
                \sum_{p\le y,\ p\notin\Sigma}\lambda_p^2/p
                       =\log\log y+O(1).                        \tag{4}
\]
Indeed $E$ has multiplicative reduction at 431 by G(8).
[Taylor, Theorem B(2)](https://virtualmath1.stanford.edu/~rltaylor/twugkfin.pdf#page=3)
over $\mathbb Q$ for $m=2$ gives holomorphy and nonvanishing at
classical argument two. In the notation of Z(11) add
$\log\zeta(1+u)$ and $\log L_2(1+u)$ for real $u=1/\log y$.
Off $\Sigma$ the first prime coefficients add to $\lambda_p^2$
and higher powers cost $O(1)$ absolutely. Replacing $p^{-u}$ by
the sharp cutoff costs $O(1)$ by Hasse and Chebyshev, using
$u\sum_{p\le y}(\log p)/p\ll1$ and
$\int_y^\infty t^{-1-u}(\log t)^{-1}\,dt\ll1$.
This proves (4). Thus the coefficients of $G_D$
have squared sum $1+O(\log V/V)$ and maximum $o(1)$.

In any fixed product of prime sums with coefficients bounded by
$C/\sqrt p$ and bounded squared sums, group the tuples by the
squarefree kernel $d$ of their product $m$. The total absolute
weight for each $d$ is
\[
                            O(1/\sqrt d).                       \tag{5}
\]
Retain one factor for each $p\mid d$, pair all others, and apply
Cauchy–Schwarz to each pair. The constant may depend on the
fixed number of positions. On squares the total absolute weight
is bounded. If the maximum coefficients tend to zero, tuples
containing a prime four or more times have negligible square
weight by taking out two coefficients at their maxima. Thus
replacing the character by one on squares gives the sum of
products of pair covariances up to $o(1)$.

### A sieve bound with arbitrary single-prime signs

Draw $a$ primes without replacement in the prescribed cells, with
$c k\le a\le k$ for fixed $c>0$. Allow $O(k)$ additional deletions.
On primes $q$ of each remaining cell $C$ of size $M_C$ take any
fixed signs $e(q)$ and put
\[
 \mu_d=\max_C\left|M_C^{-1}\sum_{q\in C}e(q)(q/d)\right|.
\]
The signs may depend on the frozen data but must be fixed across
the $d$-sum. Let $m$ have a bounded number $n$ of prime factors
with multiplicity, and squarefree kernel $d$. For any fixed
$0<\alpha<1/2$ and $\kappa=(1-\eta)a$ with $0<\eta<1$, the
absolute value of the average of the product of $e(q)(q/m)$ is
\[
                     \ll \mu_d^\kappa+X^{-\alpha\kappa}.         \tag{6}
\]
Here $(q/m)$ differs from $(q/d)$ at most at $n$ extra zero
positions. Use the coefficient estimate in
[the proof of Z(12)–(13)](HECKE_DYADIC_ZEROS.md#a-large-sieve-alternative-for-growing-subsets).
With $U=\max(\mu_d,X^{-\alpha})$ the product average is bounded by
$U^a\exp(O(k^2/(MU^2)+kn/(MU)))$. Indeed pair opposite signs
in each generating polynomial, leaving at most $M_C U+n$
unpaired signs. For occupancy $j$ the absolute coefficient is
at most $(M_C U+n)^j\exp(j^2/(M_C U^2))/j!$. Divide by
$\binom{M_C}j$ and multiply over cells. The exponent is $o(1)$
as $k=X^{o(1)}$.

For dyadic $T$ sum over odd squarefree $T<d\le2T$.
For any small fixed $\xi>0$ we have
\[
 \sum_d\mu_d^\kappa\ll_\xi
 \begin{cases}
 \log X,& T\le X^{1/3},\\
 T^\xi(1+T X^{-\lfloor\kappa/2\rfloor}),& T>X^{1/3}.
 \end{cases}                                                     \tag{7}
\]
Indeed the characters $(\cdot/d)$ are primitive real of conductor
$d$. Sum over the fixed list of cells. For the first range use
the second power and the ordinary large sieve
[Heath-Brown, (3)](https://matwbn.icm.edu.pl/ksiazki/aa/aa72/aa7234.pdf#page=1)
to get $O((X+T^2)/M)$. For the second use
[Corollary 2 there](https://matwbn.icm.edu.pl/ksiazki/aa/aa72/aa7234.pdf#page=4)
on the $j$th power with
$j=\min(\lceil\log_X T\rceil,\lfloor\kappa/2\rfloor)$.
The signs do not increase the norm on pairs of products whose
product is square, bounded by $(2j)^j M_C^{-j}$ by pairing.
Thus with $N_0=\lceil(2X)^j\rceil$ the bound is
$O_\epsilon((TN_0)^\epsilon(T+N_0)(C'j/M)^j)$.
Here $X^j\le TX\le T^4$, $(C''j\log X)^j=T^{o(1)}$, and $X^j<T$
requires $j=\lfloor\kappa/2\rfloor$. This proves (7).

## Unweighted moments and proof of (2) and (3)

First take $a=k$, $e(q)=1$ on any feasible profile. Suppose the
product of the upper prime cutoffs is at most $\exp(\sigma' L)$
for some fixed $\sigma'<1/2$. For tuples as in (5) with $d>W$ the
nonsquare contribution is $o(1)$. Choose $\sigma'<\alpha<1/2$
and then $\eta$ small so that $\alpha(1-\eta)>\sigma'$.
Indeed the threshold in (6) beats the absolute coefficient sum
$O(\exp(\sigma' L/2))$. For the other term multiply (7) by
$O(T^{-1/2})$. The small blocks contribute $O((\log X)/\sqrt W)$.
The large blocks contribute
\[
 O_\xi\left(X^{(-1/2+\xi)/3}
          +X^{(1+2\xi)\sigma' k-\lfloor\kappa/2\rfloor}\right)
                =o(1)
\]
for $\xi$ sufficiently small. On squares the chance of hitting
a selected interval prime is $O_n(k/M)$, which can be charged
against the total square weight.

All nonsquares from $G_D^h$ have $d>W$. Thus by (4)–(5) its
moments converge to $m_h$ uniformly on profiles. In particular
we have every fixed moment bound, and convergence in law by
Gaussian moment determinacy.

For (2), first consider the sum over $p\le W$. On nonsquares
one needs a bound for distinct primes $p,l\le W$. For
$d=pl$ the quadratic character is independent of the fixed
profile field by ramification. In place of a uniform prime
number theorem, one can bound the exceptional moduli directly.
Apply [Lemke Oliver–Smith, Theorems 1.9 and 6.7](https://arxiv.org/pdf/2405.08383v1)
as in [G(4)](HECKE_DYADIC_GOLDFELD.md#a-uniform-prime-estimate-on-random-supports).
In the compositum with $\mathbb Q(\sqrt{(-1)^{(d-1)/2}d})$,
every Galois subfield outside the fixed field ramifies at both $p,l$,
since inertia at either one contains the full new factor of order
two. Its discriminant is at most $(C d)^A$ for a fixed $A$ by the
local different bound. For sufficiently small fixed $\epsilon$,
Theorem 1.9 bounds the number of $\epsilon$-bad Galois subfields
in a block $T<d\le2T$ by $O(T^{1/4})$, including bounded blocks
by enlarging the constant. Each determines $d$ from ramification
outside $\Sigma$. Their total weight in (5) is therefore $O(1)$.
In their absence the precise Chebotarev argument below gives
$O(\exp(-c_1 k\sqrt{\log X}))$ per tuple on the profile,
which beats any fixed power of $\log X$. The diagonal costs
$O(1+\log\log W)=O(\log V)$.

For $p>W$ subtract the two weights in (2). The squared sum of
the coefficient differences is
\[
 \ll L^{-2}\sum_{p\le Y}(\log p)^2/p+\sum_{Y<p\le x}1/p
 \ll \log V
\]
by Chebyshev and partial summation. The off-diagonal weights for
each $d=pl$ with $p\ne l$ are $O(1/\sqrt d)$ even before dividing
by $\sqrt V$ since there are no pairs left. Apply the estimate
above with $\sigma'=1/5$. The two ranges prove (2) by the triangle
inequality in $L^2$.

For (3) take $G_D^h$ times the polynomial
\[
 A_L(f)=-\frac2L\sum_{p\notin\Sigma}
     \frac{\lambda_p\log p}{\sqrt p}\widehat f(\log p/L)\chi_D(p).
\]
Its squared coefficient sum is bounded by Chebyshev and its maximum
is $O_f(1/L)$. Nonsquares with $d>W$ are negligible as before
since $\sigma+h/V^2<\sigma'<1/2$ eventually. If $1<d\le W$ then
only the $A_L$ position can be unpaired. Its coefficients carry
the additional factor $O_f((\log d)/L)$ in (5). By (6)–(7)
the $\mu_d^\kappa$ term thus costs
$O_f((\log X)/L)=O_f(1/k)$ by summing
$T^{-1/2}\log(2T)$ over dyadic blocks. On squares the $A_L$
position must pair with a $G_D$ position. Their covariance is
$O_f(\log Y/(L\sqrt V))=o(1)$. This proves the unconditional
vanishing of the mixed prime moment. Under (E), apply Z(9) with
(4)'s symmetric-square input to obtain (3).

For the interval version use the uniform second moment of
$Z_L(f)$ from Z(8) by the large sieve route. Approximate
$1_I$ in Gaussian $L^2$ by polynomials. To recall density, an
orthogonal complement would give a finite signed measure with
an entire Laplace transform by Cauchy–Schwarz, vanishing to all
orders at zero, hence zero by Fourier uniqueness. For each fixed
polynomial the squared approximation error at $G_D$ tends to
the Gaussian error by the moment bounds and continuity off the
endpoints. Cauchy–Schwarz proves the assertion. This argument
also converts the moment assertion in (1) to the interval version.

## Small conductors in the presence of the Selmer fields

We give the estimate needed when the cell signs $e(q)$ in (6)
encode pairings and prescribed quadratic symbols. There may be
$2^k$ possible label characters. This cost rules out using (7)
directly down to $W$. Write
\[
                  D_0=e^{10k} W.
\]
Fix a degree bound $B_0$ and tuple length bound $n$. As in G(4)
a support $S$ consists of at most $2k$ interval primes. Call it
good in the sense of G(4), choosing the degree bound to cover all
the fields below. Decrease the fixed $\epsilon$ of that proof if
necessary. For odd squarefree $W<d\le D_0$ with at most $n$
prime factors, prime to $S\cup\Sigma$, declare $d$ exceptional
for $S$ if some $\epsilon$-bad Galois field of degree at most
$B_0$ has, outside $\Sigma$, ramification precisely at the
primes of $d$ and a subset of $S$. Set
\[
               R(S)=\sum_{d\ {\rm exceptional\ for}\ S}d^{-1/2}.
\]

**Lemma (Weighted exceptional conductors).**
For a support drawn in the profile law of G(4),
$\mathbb E R(S)\ll W^{-1/4}$. The same bound holds with an
indicator of initial goodness for the enlarged supports in
[G(16)](HECKE_DYADIC_GOLDFELD.md#restoring-the-sampling-law),
uniformly over labels chosen as functions of the initial support.
In particular we may require goodness and $R(S)\le W^{-1/8}$
at a loss of probability $o(1)$ in these laws.

**Proof.**
If $s$ ramified primes come from $S$ and $T<d\le2T$, the local
different bound gives discriminant $\le (X^s T)^A$ with a fixed
$A$ for all large $X$. By
[Lemke Oliver–Smith, Theorem 1.9](https://arxiv.org/pdf/2405.08383v1#page=3)
there are $O((X^s T)^{1/4})$ possible bad fields on choosing
$2A\epsilon<1/4$, absorbing the logarithmic and vanishing
exponent losses as $T\ge W/2\to\infty$. A field permits at most
$2^{s+n}$ assignments of its ramified primes to the two parts.

For any specified $s$ primes the probability of their inclusion
in $S$ is $\ll (C k/M)^s X^{s/8}$ in either law, with the
indicator in the second. In detail the initial positions have
probability at most $(C/M)^j$ for $j$ specified values. Each
additional bundle has size $H$ of G(4a), is drawn conditionally
on its label at the initial primes, and is independent of the
other bundles given those data. For $s\le H/2$ use the
prescribed-position estimate following G(4b) in each of the
bounded number of bundles. For $s>H/2$ conditioning on all these
labels costs $\exp(O(k))\le X^{s/8}$ eventually since
$H\log X/k\to\infty$. Include at most $(2k)^s$ injections.
These estimates also allow coincidences between the bundles.
Multiplying by the weight and summing gives
\[
 \ll_n\sum_{T\ge W/2\ {\rm dyadic}} T^{-1/4}
             \sum_{s\ge0}(C' k X^{3/8}/M)^s
      \ll_n W^{-1/4}.
\]
Apply Markov's inequality and G(4), G(16). $\square$

Now let $K$ be a Galois field of bounded degree unramified outside
$\Sigma\cup S$, including the profile field. For $d$ as above
adjoin the quadratic field of $(\cdot/d)$. Take $B_0$ large enough
to include the compositum. The extension is a direct product,
since inertia at every prime of $d$ gives the new factor. Thus
every bad Galois subfield outside $K$ forces $d$ to be exceptional
for $S$. If $S$ is good and $d$ is nonexceptional, all bad
subfields have bounded discriminant. This last assertion holds
also for $d=1$, omitting the new factor.

For clarity, the discriminant of the whole field has logarithm
$O((k+1)\log X+\log D_0)=X^{o(1)}$. Thus both $X$ and $2X$
exceed every fixed power of this logarithm.
[Lemke Oliver–Smith, Theorem 6.7](https://arxiv.org/pdf/2405.08383v1#page=39)
applies over $\mathbb Q$ at both endpoints. The required lower
bound on the log height in terms of squared log discriminants
of bad subfields holds by their boundedness. The finitely many
possible exceptional real zeros have fixed positive gaps from
one, eventually exceeding the required $1/(40\sqrt{\log(2X)})$
and $1/(40\sqrt{\log X})$. As in G(4), subtract the two class
estimates and divide by the cell population. Every class
function of modulus one and mean zero on a cell has mean
$O(\exp(-c_2\sqrt{\log X}))$ there, even after deleting
$O(k+n)$ further primes or assigning zero at prime divisors of
$m$. For a product of $a\ge c k$ distinct draws this becomes
\[
               O(\exp(-c_3 k\sqrt{\log X}))                    \tag{8}
\]
by Z(5) applied within cells, since $\sqrt{k/M}=X^{-1/2+o(1)}$.
This also justifies the small-prime estimate in (2) with empty
support. There one uses $W^2$ in place of $D_0$ in the discriminant
bound and the exceptional set was counted separately.

## The last free product

Consider any profile with $a\ge c k$ auxiliary (three-cycle)
positions. For $c=1/4$ this excludes a set of probability $o(1)$
by G(4), binomial variance and $k^2/M=o(1)$.
Freeze the active primes $B'$. Each auxiliary bundle has a
prescribed product label of quadratic symbols at $B'$ as in G(10).
For a comparison at level $i$ we use $i-1$ initial bundles of
size $H=o(k)$ from G(4a) and a last bundle of size
$a'=a-(i-1)H\ge c k/2$ eventually. Fix $i$ throughout each comparison.

Condition on good $B'$ with $R(B')\le W^{-1/8}$. G(4b) gives
every last label probability $(1+o(1))2^{-|B'|}$, even after
$O(k)$ additional deletions and with distinct factors required.
Indeed the proof there works for every bundle size from $H$ to
$k$ with collision cost $O(k^2/M)$. Each specified prime at
one position has conditional probability $O(1/M)$.

Let the analytic weight be a product of at most $n$ copies of
$G_D$, evaluated at completions sharing this last bundle with
arbitrary frozen factors in the other positions, each completion
having $k$ distinct primes. Exclude all the frozen primes from the
draw. We use two estimates.

* Each individual $G_D$ has the Gaussian moments through order $n$
  up to $o(1)$ under the last label, uniformly in the frozen
  data. This includes using just one bundle of all auxiliaries.
* In the last step of G(14), let $S$ be $B'$ enlarged by the
  $2(i-1)H$ comparison primes. Suppose also that $S$ is good and
  $R(S)\le W^{-1/8}$. For any odd Fourier character of the first
  forms surviving G(12), the conditional expectation of that
  character times the analytic weight is $o(1)$ uniformly.

**Proof.** In the first estimate omit the frozen primes of the
individual twist from its polynomial, where they already give zero.
For the second omit all primes of $S$ from every polynomial. This
changes each sum by $O(k/\sqrt{XV})=o(1)$, harmless by the first
estimate and Hölder, with $n$ chosen even and sufficiently large.
In the first estimate use the support $S=B'$ for the field argument,
regardless of the extra primes excluded from the draw.

Expand into tuples with product $m$ and kernel $d$ as in (5).
On the last bundle each term carries $(q/m)$ per prime $q$.
The odd character in the second estimate factors by G(15)
as a fixed sign times the product of signs
$\theta(\Psi(\operatorname{Fr}_q))$ on the primes. Insert the
label by Fourier expansion. After division by its probability
this costs $O(2^k)$ in absolute coefficient sum. Each single-prime
sign $e(q)$ is the product of the label character and, in the
second case, the pairing sign. For each fixed label character
these signs come from one bounded-degree Galois field $K$
ramified only in $\Sigma\cup S$, independent of the tuple.
This is the bounded quotient in
[G(15)](HECKE_DYADIC_GOLDFELD.md#the-last-bundle-and-its-label)
with one more quadratic character.

For $d>D_0$ use (6)–(7) with $a'$ in place of $a$ and
$\alpha=1/4$, $\eta=1/2$. Here $m\le Y^n=\exp(o(L))$,
so the threshold in (6) beats the absolute coefficient sum
$\exp(o(L))$ even with label cost. For $\xi=1/8$ the second
line of (7) is $O(T^{1/8})$ throughout this range. Summing
against (5) costs at most
\[
       O\big(2^k((\log X)D_0^{-1/2}+D_0^{-3/8})\big)=o(1).
\]
For $W<d\le D_0$ exceptional for $S$, use the trivial bound one
on the tuple average **in the conditional law**, before Fourier
expansion of the label. This costs $O(R(S))=o(1)$. Otherwise
$e(q)(q/d)$ has zero group mean in each cell by independence
of the quadratic factor. Apply (8), paying at most
$O(2^k\sqrt{D_0})$ by (5), which still gives $o(1)$.

Only squares remain, because each prime in the polynomial exceeds
$W$. In the second estimate the commutator after G(15) preserves
the cell and every quadratic character and changes the pairing
sign. Thus $e(q)$ itself has zero group mean, and (8) applies
even here with $d=1$. In the first estimate the character on
squares is one except on a set of conditional probability
$O_n(k/M)$ per tuple by the one-position bound. The deleted
primes cost $O(k/(XV))$ in squared coefficient sum. Equations
(4)–(5) give the asserted Gaussian moments. $\square$

## Carrying the weight through the tower

We prove (1) first for the marked history through $C_t$, which
determines $F_{t+1}=\operatorname{rad} C_t$ by G(9). Take $h\ge1$,
truncate to $d_1\le R_0$, and fix a profile with $a\ge c k$.
Choose an even $n\ge4h\,2^t$ and a degree bound covering all
the above fields for this $R_0,t$, including the two quadratic
characters for the label and the tuple. We may discard bad
initial $B'$ and those with $R(B')>W^{-1/8}$. The probability
is $o(1)$ by the weighted lemma. Every such deletion of small
probability costs $o(1)$ also with weight $G_D^h$ by the
unweighted $2h$ moment. For the dimension cutoff use
[uniform tightness of the first dimension](HECKE_DYADIC_GOLDFELD.md#reading-a-whole-row-block)
since $a\ge H$, letting $R_0$ tend to infinity last.

On the retained data the first space $F_1$ is fixed by the
profile, $B'$ and the **total** auxiliary label at $B'$. Indeed
the local squareclass at the fixed places is prescribed and
the local two-torsion cohomology vanishes at all the auxiliary
primes, as in G(10). Fix the basis using only these data. In this
basis the radicals of the successive forms determine the marked
subspaces of the original cohomology space. The individual
moment estimate with one bundle already proves the assertion
for functions of the profile, active primes, total auxiliary
label and marked first space.

For $1\le i\le t$ fix a history through form $C_{i-1}$ in this
basis, and a nontrivial Fourier character on the next alternating
form $C_i$. We claim that its product with the history indicator
and $G_D^h$ has expectation $o(1)$ on the retained data, **after**
averaging over $B'$. We allow an arbitrary coefficient of modulus
at most one depending on $B'$, the profile and the total label.
Use the partition into $i$ bundles above,
and condition on their individual labels. Draw the bundles
independently, without replacement within each, given the labels
and avoiding $B'$. Insert the indicator of mutual disjointness.
Its conditional probability is $1-O_t(k^2/M)$ by the one-position
bound, so normalization costs a bounded factor. This is exactly
the original law after conditioning.

We detail why the weighted version of
[G(11)–(14)](HECKE_DYADIC_GOLDFELD.md#pair-comparisons-and-the-dimension-bound)
still works. In a comparison of two alternatives the relative
character splits at every active prime by the matched labels
and at the fixed places by the profile. At all auxiliary primes
the local cohomology remains zero for the induced modules with
successive factors $E[2]$. Thus the dimensions are bounded by
$2^t R_0$ as in G(11) and G(13) lowers the pairing index. These
arguments use one quadratic extension per compared pair and do
not require all bundle sizes equal.

After $l$ comparisons the analytic weight consists of $2^l$
copies of $G_D^h$, one per choice of an alternative at each pair.
For a fixed disjoint prefix let $A_l$ be the supremum of the
absolute values of the averages over the remaining bundles
with this weight, validity indicators
and a bounded history function of modulus at most one, odd under
G(12). The history function is chosen before the remaining bundles
are sampled. Set invalid prefixes to zero. Uniformly $A_l=O(1)$
even for enlarged supports failing the weighted lemma. Indeed
condition on everything except the last bundle. On avoiding
the prefix and all other fixed primes, the individual moment
estimate bounds the fourth moment of the product by Hölder.
Multiplication by the avoidance probability only reduces that
bound. It uses just the initial $B'$ for the field argument.

For $l<i-1$ split by earlier histories and Fourier-expand the
history function in its last forms. There are boundedly many
terms by G(11). For each term use Cauchy–Schwarz in the variables
other than the next bundle. Squaring introduces two independent
alternatives $u,v$ for that bundle, and two copies of the entire
analytic weight. Overlap between $u,v$ has probability $O(H^2/M)$
and contributes $o(1)$ by the fourth moment bound on each copy.
On disjoint alternatives G(13) and its orthogonal lift rule
leave an odd function under the enlarged translation G(12).
The weights are multiplied unchanged. Consequently
\[
                A_l^2\ll_{h,t,R_0} o(1)+\mathbb E_{u,v}A_{l+1}.
\]
At $l=i-1$ expand the odd first-form function using G(15).
The estimate with the pairing character gives $A_{i-1}=o(1)$ on
good enlarged supports with $R(S)\le W^{-1/8}$. On the rest
use $A_{i-1}=O(1)$ and the weighted lemma, averaging over
$B'$ and the paired draws. Iteration with Jensen gives
$\mathbb E_{B'} A_0=o(1)$ on the retained set. The bounds hold
for any assignment of labels to the initial data, so also for
labels maximizing $A_0$. This proves the claim without any
further label cost.

The constant Fourier coefficient of the indicator of a specified
next form on dimension $r$ is $2^{-\binom r2}$. The other
coefficients give $o(1)$ by the claim. Average the individual
labels before repeating at the preceding height. The basis uses
only the total label, so the partition can be chosen afresh at
each step. This reduces the weighted history probabilities to
the corresponding products of constant coefficients times the
weighted first-space probabilities. With weight one the same
calculation gives the unweighted probabilities. For each fixed
$R_0,t$ there are boundedly many formal histories in the chosen
coordinates. On each one the value of the marked test is an
allowed coefficient, so summing gives (1) for the prefix.

In particular, up to $o(1)$ on $d_1\le R_0$, the unweighted
dimension transitions are those of G(3), uniformly on the
indicated profiles. For a state $r\ge2$ the holding probability
is $2^{-\binom r2}<1$. Thus, uniformly from $r\le R_0$, the
chain reaches zero or one almost surely. By first truncating
$d_1$, then choosing a fixed large $t$, and then taking $X$
large, the probability of $d_{t+1}>1$ can be made arbitrarily
small. Once $d_{t+1}\le1$ every subsequent alternating form is
zero and the marked space stays fixed. Cauchy–Schwarz bounds the
contribution of the remaining paths to (1). This proves the
conditional assertion, and averaging at $c=1/4$ gives (1) by the
uniform unweighted moment bounds on all profiles.

For the sign assertion use
[Dokchitser–Dokchitser, Theorems 1.4 and 4.19](sources/dokchitser-dokchitser-2008-parity-v3.pdf#page=26),
who attribute $p=2$ to Monsky. The $2^\infty$-Selmer corank
of each rational elliptic twist has the parity of its analytic
rank, hence parity $b$. It is the eventual value of $d_j$,
and every drop is even by G(9). Thus $d_1\equiv b\bmod2$.
G(3) gives sign mass tending to $1/2$ and the stated conditional
path law. No rank converse is needed.

The argument establishes independence for the prime approximation.
The error of passing to the centre still requires control of
exceptionally small zeros. The exceptional fields above concern
bounded-degree extensions in the Selmer comparisons and give no
such spacing estimate.
