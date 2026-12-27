# From fixed cyclotomic degree to the universal two-primary law at 431

There are two different questions about the primes increasing the
degree. How many different sizes of contribution occur? How many
dimensions are available for the first Selmer calculation? The first
question has a sequence of thresholds. For the second, even primes
of the smallest size alone suffice, as soon as their number tends
to infinity.

Use \(E=[1,-1,1,-9,-8]\), and count positive odd fundamental
discriminants \(D\le X\) prime to 431, including 1. Write
\[
 L=\log\log X,\quad t=2L/3,\quad w_j=2^{j-1},\quad
 \delta_j=\frac{2}{3\cdot 2^j},\quad m_j=\delta_j L
 \qquad(j\ge1).
\]
By the [cyclotomic formula](HECKE_FIXED_LAMBDA_SHA.md#the-local-contributions)
we have \(\mu=0\) and
\[
 K_D=(\lambda(E_D)-2)/2=\sum_{j\ge1}w_j C_j.
\]
Here \(C_j\) counts the prime factors in \(\mathcal P_j\), the good
odd primes of even trace congruent to \(2^{j+1}\pm1\bmod 2^{j+2}\).
The other allowed primes, in \(\mathcal U\), act by three-cycles
on \(V=E[2]\). In particular \(C_2\) counts contributions of **four**
to \(\lambda\). Write \(C=(C_j)_{j\ge1}\).

## Results

Throughout take integers \(k\ge0\) with
\[
                     \log(2+k)=o(\sqrt L).                         \tag{1}
\]
All assertions apply along every such sequence. Write
\[
 W_k=[x^k]\exp\left(\sum_{j\ge1}m_j x^{w_j}\right),
 \qquad
 Q_k(c)=\frac{1_{\sum w_jc_j=k}}{W_k}
                      \prod_{j\ge1}\frac{m_j^{c_j}}{c_j!}.
\]
Thus \(Q_k\) is the independent Poisson law with means \(m_j\)
conditioned on its weighted sum. Let \(z\in[0,1)\) solve
\[
             k=\sum_j w_j m_j z^{w_j}=\frac t2\sum_j z^{w_j}.
                                                                    \tag{2}
\]
The right hand side is continuous, strictly increasing and unbounded.

**Theorem (Counts and the prime contributions).**
There is a
positive continuous function \(H\) on \([0,1]\), specified in (8),
with \(H(0)=1\), such that
\[
 \#\{D:K_D=k\}\sim\frac{C_{\mathcal U}X}{2(\log X)^{2/3}}H(z)W_k,
 \qquad
 d_{\rm TV}(\mathcal L_X(C\mid K_D=k),Q_k)\longrightarrow0.          \tag{3}
\]
Here \(C_{\mathcal U}=C(\mathcal U,1)\) is the
[fixed-degree constant](HECKE_FIXED_LAMBDA_SHA.md#the-law-at-fixed-lambda).
For \(k=o(t)\) one may replace \(H(z)\) by 1. In this range the
whole vector \((C_j)_{j\ge2}\) on the fibre has total variation
distance \(o(1)\) from independent Poisson counts with means
\(m_j z^{w_j}\). The remaining count is determined by the total.

For fixed \(j\ge2\), if \(k/t^{1-1/w_j}\to c\in[0,\infty)\), then
\[
 C_j\ \Longrightarrow\ {\rm Pois}(2^{w_j-j}c^{w_j}),\qquad
                 \Pr(\exists i>j:C_i>0)\to0                       \tag{4}
\]
on the fibre. Above that scale and still with \(k=o(t)\),
\(C_j/(m_j z^{w_j})\to1\) in probability. At \(k\sim c\sqrt t\)
with \(c>0\), \(W_k\sim e^{c^2}(t/2)^k/k!\). Thus even the
leading fixed-degree count needs a correction at the first threshold.

**Theorem (Selmer paths through the transition).**
Write
\(S_D=\operatorname{Sel}_{2^\infty}(E_D/\mathbb Q)\) and
\(\mathbf n=(\dim_{\mathbb F_2} 2^{i-1}(S_D[2^i]))_{i\ge1}\). Let
\(P_k\) start at \(k+\operatorname{Binomial}(k,1/4)\), apply
the [alternating nullity transition \(T\)](HECKE_FIXED_LAMBDA_SHA.md#the-law-at-fixed-lambda)
repeatedly and report the path **after** the starting state. Then
\[
 d_{\rm TV}\big(\mathcal L_X(C,\mathbf n\mid K_D=k),
                          Q_k\otimes P_k\big)\to0.                  \tag{5}
\]
If \(k\to\infty\), however slowly in (1), one may replace \(P_k\)
by the [fair-parity law \(\Pi\)](HECKE_ST_PETERSBURG.md#independence-before-rescaling).
This replacement is possible only if \(k\to\infty\).

**Corollary (Rank and the whole two-primary group).**
In (5) replace
the path by \((\operatorname{rank} E_D(\mathbb Q),\Sha(E_D)[2^\infty])\)
and use the image of \(P_k\) under the following rule. For a path
ending at \(b=0,1\), use rank \(b\) and \((n_i-n_{i+1})/2\) pairs
of cyclic factors of order \(2^i\). For \(k\to\infty\) in (1)
the resulting law tends to [\(\Pi_*\) in (10)](HECKE_ST_PETERSBURG.md#the-group-and-the-rank).
This uses the imported low-corank converse for paths reaching one.

For example, at \(k/\sqrt t\to c>0\), the chance of **no** contribution of four
tends to \(e^{-c^2}\), while the chance of rank zero and trivial
two-primary group tends to \(\frac12\prod_{i\ge1}(1-2^{1-2i})\).
The two events are asymptotically independent. The next two critical
means are \(2c^4\) and \(16c^8\) at the respective scales
\(t^{3/4}\) and \(t^{7/8}\).

Condition (1) includes the entire interval up to the center and
the translates in [the local theorem (12)](HECKE_ST_PETERSBURG_LOCAL.md#statements),
including the intervening lattice points. There is no assertion
of a sharp upper endpoint. With **no** restriction on growth the
universal assertion is false. For each integer \(k\) take \(X\)
to be the least positive discriminant in this family realizing
\(k\), which exists by the fixed-degree count. These cutoffs go to
infinity and each fibre is a singleton. Its rank and group law has
distance at least \(1/2\) from \(\Pi_*\) by rank alone.

### Comparison and proof strategy

[Hatley and Ray, v2, §4, Theorem 4.1](https://arxiv.org/pdf/2412.07308#page=16)
give a lower bound of order \(X/(\log X)^{2/3}\) in the full-image
case for a prescribed degree, for positive squarefree twists under
the squarefree conductor, good ordinary, no rational two-torsion and
vanishing \(\mu\) hypotheses. Their construction fixes the increasing
primes. Here we retain their entire random configuration. The
absolute remainder in [the rare-event estimate (13)](HECKE_ST_PETERSBURG_LOCAL.md#statements)
can exceed the mass in (3). We count directly inside each configuration
and give separate arguments for the higher pairings with few and
with many increasing primes.

For many primes we use [Smith I, v2](https://arxiv.org/pdf/2207.05674v2)
and [Smith II, v2](https://arxiv.org/pdf/2207.05143v2).
The Frobenius frequencies on these fibres can be very far from
the frequencies assumed for first-layer moments in II, §7.
At 431, base vanishing lets us use a partially random alternating
matrix instead. Even I, Definition 4.19 can lack the required
identity coordinates on sparse fibres. There we vary three-cycle
primes and bound the dimensions on the intermediate restrictions
of scalars by the **observed** first dimension.

## Counting a prescribed vector

Write \(a(c)=\sum j c_j,\ u(c)=\sum c_j\), and
\(M(c)=\prod m_j^{c_j}/c_j!\). All prime sets below omit \(2,431\).
Put
\[
 R_j=\sum_{p\le X,\ p\in\mathcal P_j}1/p=m_j+\beta_j(X),
 \quad Z=\prod_{p\le X,\ p\in\mathcal U}(1+1/p).
\]
By [the uniform prime estimate (4) and its proof](HECKE_ST_PETERSBURG.md#reciprocal-prime-sums-with-a-moving-modulus),
\(|\beta_j(X)|\ll(j+1)2^{-j}\) and for each fixed \(j\)
there is a limit \(\beta_j\), since the prime theorem error is
integrable after partial summation. Likewise \(Z\asymp e^{L/3}\).
For \(j\) in (1), meaning \(w_j\le k\), the same prime theorem
holds with density \(\delta_j/2\) in either odd class modulo four
for endpoints \(Y\ge X^{1/L^3}\), with relative error \(o(1)\)
also for log-weighted primes. Indeed the class choice halves the
two residues and \(\log Y\ge e^L/L^3\). Use density \(1/6\)
per class for \(\mathcal U\).

Consider the following reciprocal measure. Include each
\(\mathcal U\)-prime through \(X\) independently with probability
\(1/(p+1)\), and draw \(c_j\) labelled primes independently from
each \(\mathcal P_j\) through \(X\) with probabilities \(1/(pR_j)\).
Write \(T_X\) for the log product divided by \(\log X\), counting
repetitions. When \(a(c)\le AL\) for fixed \(A\), pass along any
subsequence with \(c_j/L\to b_j\) for each \(j\). Then
\(u/L\to\sum b_j\) by the tail bound \(A/J\) beyond \(J\). Put
\[
 \alpha=1/3+\sum b_j,\quad
 B(b)=\prod_{j\ge1}\prod_{p\in\mathcal P_j}
            (1+b_j/(\delta_jp))e^{-b_j/(\delta_jp)}.
\]
Let \(F(\alpha)\) be the probability that the sum of points of
a Poisson process of intensity \(\alpha\,dv/v\) on \(0<v\le1\)
is at most one. We claim
\[
 \Pr(T_X\le1,\ \text{all draws distinct})\to F(\alpha)B(b).         \tag{6}
\]

Indeed for fixed \(s>0\), put \(I_s=\int_0^1(1-e^{-sv})\,dv/v\).
The prime sum of \((1-p^{-s/\log X})/p\) over \(\mathcal P_j\)
is \(\delta_j(I_s+o(1))\) uniformly here. Above \(X^{1/L^3}\)
this follows by partial summation, and below it the cost is
\(O_s(L^{-3} R_j)\). The same holds for the zero primes with
density \(1/3\), also with \(1/(p+1)\). Taking Laplace transforms
gives \(\exp(-\alpha I_s)\), since each positive draw has deficit
\((I_s+o(1))/L\) and the largest individual Bernoulli deficit tends
to zero. This is the transform of the point sum by independent
increments. The sum has finite expectation, no atoms (condition on
a nonempty interval \([\epsilon,1]\) and then let \(\epsilon\downarrow0\))
and positive chance to be below one (exclude those points and use
the mean \(\alpha\epsilon\) below). In particular \(F\) is positive
and continuous by the transform.

At finitely many fixed positive primes the multiplicities tend to
independent Poissons of means \(b_j/(\delta_jp)\), independent of
the point sum. In the same transform insert generating variables
for those primes, adding the corresponding linear terms to the
logarithm of the limit. To check the tail, in either allowed residue
write \(p\asymp 2^j h\) with \(h\ge1\) and bounded multiplicity
per \(h\). For \(h>H_0\) the chance of any collision is
\(\ll\sum_j(c_j/L)^2/H_0\). For \(h\le H_0,\ j>J\) even one
draw there costs \(\ll A\log(2H_0)/J\). First choose \(H_0\)
large and then \(J\) large. This proves (6), also after deleting
any one positive draw. The product is positive since the sum of
squared means is \(O(\sum b_j^2)\).

### Distinguishing a prime by its logarithm

For \(a(c)\le AL\) on the same subsequence, the number \(N(c)\)
of discriminants with profile \(c\) satisfies
\[
 N(c)\sim \frac{XZ}{2\log X}\prod_j\frac{R_j^{c_j}}{c_j!}
                        \ \alpha F(\alpha) B(b).                   \tag{7}
\]
Here and below discard \(D<X^{1-1/L}\) or \(\omega(D)>L^2\)
at an aggregate cost \(O(Xe^{-c_0 L^2})\) for some \(c_0>0\),
using \(\sum_{n\le X}2^{\omega(n)}\le X(1+\log X)\).
To read (7) for a single profile, its scale exceeds
\(X\exp(-O_A(L\log L))\) by \(a(c)\le AL\) and Stirling.
On the remainder, \(\sum_{p\mid D,\ p\ge X^{1/L^3}}\log p
=(1+O(1/L))\log X\). The discarded integers can also be added
back in the weighted sum at the same aggregate cost after division.

Open this sum with \(D=np\). Distinguishing a zero prime leaves
the reciprocal measure above. Distinguishing a prime of type \(j\)
leaves the measure with one draw deleted and a factor \(c_j/R_j\)
relative to the full reciprocal normalization. In either case
keep distinct draws. With \(Y=X/n\ge X^{1/L^3}\), the upper
endpoint contributes the corresponding half-density times \(Y\)
by the prime estimate, since \(n\) specifies one odd class.
The lower endpoint is negligible after averaging. Outside
\(1-2/L^3\le T_X\le1\) on the contributing side it is smaller
by a factor at most \(X^{-1/L^3}\), and this boundary has mass
\(o(1)\) by continuity in (6). Excluding \(p\mid n\) costs at
most \(\log X\) per \(n\), negligible even relative to
\(2^{-j}Y\). The summed density factor before halving is
\(1/3+\sum\delta_j c_j/R_j\to\alpha\). This proves (7).
Uniformity over the deleted index follows by the same argument
for any sequence of deletions.

Two consequences will be useful. For \(a(c)\le AL\), profile
probabilities of exceptions are bounded by a constant depending
on \(A\) times their probabilities in the reciprocal draws with
zero or one positive draw deleted, allowing the insertion of one
arbitrary prime \(\ge X^{1/L^3}\), plus \(o(1)\). For this upper
bound drop distinctness and the size constraint on the remaining
product. The lower scale in (7) is uniform by subsequences, (6)
and the bounds on \(\alpha,B\). For arbitrary profiles with
\(w_j\le k\), the same upper endpoint bound, summed over any
collection, gives an upper bound of
\[
 \ll \frac{XZ}{\log X}\sum_c M(c)(1+u/L)\exp(O(a(c)/L))
                   +O(Xe^{-c_0L^2}).
\]
Indeed \(R_j/m_j=1+O((j+1)/L)\). This bound does not require
a lower estimate for exceptional profiles.

## Tilting and removing the conditioning on larger contributions

For \(k>0\) the Poisson law with means \(\nu_j=m_j z^{w_j}\)
also gives \(Q_k\) upon conditioning. Its probability of hitting
the total \(k\) is at least \(\exp(-o(L))\). Here are details
for the far upper range as well. Round down the means through
\(w_j\le L\), taking zero above, and fill the remaining integer
\(R\) by adding one to each count in its binary expansion.
Before filling, the log probability is \(-O(\log^2 L)\) or larger
by Stirling at the modes and \(\sum_{w_j>L}m_j=O(1)\).
For \(s=-\log z\) we have
\[
 sR \le \sum_{w_j\le L}\min(sw_j,(t/2)s e^{-sw_j})
                +\sum_{w_j>L}(t/2)s e^{-sw_j}=O(\log^2 L).
\]
In the first sum split at \(sw_j=2\log L\), and in the second
use \(v e^{-v}\le1\) and sum \(L/w_j\). Each increment costs a
factor \(\nu_j/(\lfloor\nu_j\rfloor+1)\) or \(\nu_j\) above the
cutoff. The log loss is at most \(sR+O(1+\log^2(2+k))\).
This proves the assertion and also \(W_k\ge\exp(-o(L))\).

Under \(Q_k\),
\[
                  \sum_j j|C_j-\nu_j|=o_{\Pr}(L).
\]
Indeed each fixed fractional deviation at a fixed index has an
exponential bound \(O(e^{-cL})\) before conditioning. The same
holds for the tail beyond a sufficiently large fixed index by
exponential Markov with parameter \(0<\tau<\log 2\), since
\(\sum_{j>J} m_j e^{\tau j}=o_J(1)L\).
The conditioning loss just proved is harmless. Moreover the
upper bound after (7) permits discarding \(a(c)>AL\) for large
fixed \(A\), even with its exponential weight. Use the same
moment on the entire sum and absorb \(1+u/L\) and the extra
exponential into half the parameter. For \(k=0\) the profile
is empty.

Define \(b_j(z)=\delta_j z^{w_j},\ \alpha(z)=1/3+\sum b_j(z)\).
Then the correction in (3) is
\[
 H(z)=\frac{\alpha(z)F(\alpha(z))}{(1/3)F(1/3)}\, B(b(z))\,
                 \exp\left(\sum_{j\ge1}\beta_j z^{w_j}\right).      \tag{8}
\]
All products and series here converge continuously up to 1 by
the bounds above. Along any subsequence with \(z\to z_0\),
profiles satisfying the displayed concentration with error \(o(L)\)
have \(\prod(R_j/m_j)^{c_j}\to\exp(\sum\beta_j z_0^{w_j})\).
Indeed the quadratic error in the logarithm is \(O(A\max_{c_j>0}j/L)\),
and the linear term follows by weighted concentration and summable
tails. Thus (7) divided by the empty-profile count times \(M(c)\)
converges in \(Q_k\)-probability to \(H(z_0)\), and also in mean
absolute error by the two upper bounds. The empty count has the
asymptotic in (3) for \(k=0\) by the fixed-degree theorem. Summation
and normalization prove (3).

If \(k=o(t)\), then \(z\sim2k/t\) for positive \(k\). For
\(k\to\infty\), the tilted sum over \(j\ge2\) has variance
\(O(t z^2)=o(k)\), and \(\nu_1\sim k\). Thus the required
first count is \(\nu_1+o_{\Pr}(\sqrt k)\). Its Poisson probability
divided by the modal probability tends to one in probability by
Stirling, setting the ratio to zero for negative counts. The
ratio is bounded by one, so normalizing this weight costs \(o(1)\)
in total variation. For bounded \(k\) the other counts vanish
with probability tending to one both before and after conditioning,
by direct comparison with the all-ones term in \(W_k\).
This proves the vector assertion. Now
\(\nu_j\sim 2^{w_j-j}k^{w_j}/t^{w_j-1}\) and
\(\sum_{i>j}\nu_i\ll t z^{2w_j}\), proving (4) and the
concentration assertion by the Poisson variance. At the first
threshold \(Q_k(C_1=k)\to e^{-c^2}\), giving the asserted
coefficient. The exact ratio of the single replacement term to
the all-ones term is \(k(k-1)m_2/m_1^2=k(k-1)/t\).
For instance \(W_0=1\), \(W_1=t/2\) and \(W_2=t^2/8+t/4\).
At \(k=2\) the one-prime profile therefore has relative weight
\(2/t\) against the two-prime profile in the model.

## Where the prime factors lie

For the proof of (5) take \(k\to\infty\). We may assume
\(a(c)\le AL\) and the following additional typical properties.

* For \(k\le L^{0.96}\) we have \(u\sim k\) in probability,
  by the larger-count assertion and \(\sum_{j\ge2}w_j\nu_j=O(tz^2)\).
* For \(k>L^{0.96}\) we have \(c_3\ge L^{0.82}\) with probability
  tending to one. Indeed (2) gives \(z\gg L^{-0.04}\), hence
  \(\nu_3\gg L^{0.84}\). When \(z\le1/2\), \(k=O(L)\) and
  the rounding argument loses only \(\exp(O(\log^2 L))\) in
  conditioning. When \(z>1/2\), \(\nu_3\gg L\). In both cases
  the Poisson lower tail suffices.

Use intervals of successive ratio \(1+\Delta,\ \Delta=e^{-L^2}\),
starting at \(R_{.55}^*= \exp(\exp(L^{0.55}))\), with the same
notation \(R_b^*\) for other exponents. Fix primes below it as
singletons (small). The remaining primes are moving. Call a moving
prime large if its left endpoint is at least \(R_{.60}^*\). Call
a prime positive if it contributes to \(K_D\), and zero otherwise.
Write \(D=am\) with \(a\) the product of the positive primes.

We record the position estimates under the actual conditional
measure. The total number of primes is \(O_A(L)\) with probability
tending to one. Below \(R_{.60}^*\) there are \(o_{\Pr}(u)\)
positive primes, and below \(R_{.55}^*\) at most \(L^{0.57}\)
prime factors with probability tending to one. There is a large
zero prime. In the case \(k>L^{0.96}\) there are at least
\(L^{0.40}\) primes of type 3 in each of
\[
                 [R_{.61}^*,R_{.64}^*],\qquad
                 [R_{.81}^*,R_{.84}^*].                            \tag{9}
\]
Also \(u-o_{\Pr}(u)\) positive primes exceed \(R_{.90}^*\).

To see this use the reciprocal upper bound after (7). The zero
count is a sum of independent indicators of mean \(L/3+O(1)\)
in total and \(L^b/3+O(1)\) below \(R_b^*\), by the fixed-field
prime theorem. Each positive draw has probability
\(O((L^b+j+1)/L)\) to lie below \(R_b^*\), by the estimate for
\(R_j\). The expected small positive count is \(O_A(L^{0.55})\),
and the expected fraction below \(R_{.90}^*\) is \(o(1)\) since
\(j=o(\sqrt L)\). For (9) the means are
\(\gg L^{0.82+0.64-1}\) and \(\gg L^{0.82+0.84-1}\).
Use Markov's inequality for upper tails and the variance bound
by the mean for concentration. All these estimates tolerate one
deletion and one insertion as above, and intervals can be shrunk
at either end by a factor two to count only contained intervals.

For \(k\le L^{0.96}\), put \(D_L=L^{0.02}\). With probability
tending to one all positive primes have
\(\log\log p\le L-4D_L\), and there are arbitrarily many zero
primes in each of the two bands
\[
    L-3D_L<\log\log p<L-2D_L,\qquad
    L-D_L<\log\log p<L-D_L/2.                                     \tag{10}
\]
Indeed the total upper bound from distinguishing a **positive**
prime is \(O_A(u/L)=o(1)\) relative to (7). For the other draws
the positive exception costs \(O(k(D_L+\log L)/L)=o(1)\) by
subtraction of the two reciprocal estimates. The zero means in
the bands grow proportionally to \(D_L\). Again we can leave
room for whole intervals by shifting endpoints inward by one
in log log coordinates.

Discard repeated moving intervals and boxes crossing the boundaries
\(\sqrt X,X\). The cost is negligible even before (7) on dividing
by (3). Indeed pairs cost \(O(X(L\Delta+1/R_{.55}^*))\) by
counting multiples, and the product varies by a factor
\(1+O_A(L\Delta)\). We obtain complete product boxes on which
we can fix each prime's type (including zero) and residue modulo
four. Every point in a box has the same profile and the measure
is the product of uniform prime measures.

### Prime estimates on the boxes

Set \(K=\mathbb Q(V)\), choose \(V_0\) and \(A_0=K(V_0)\)
as in [the local theorem](HECKE_ST_PETERSBURG_LOCAL.md#partition-into-products-of-prime-intervals),
and put \(q=2^{\max(3,\,2+\max_{c_j>0}j)}\).
Use [Smith II, Theorem 8.6 and Proposition 8.7](https://arxiv.org/pdf/2207.05143v2#page=45)
as in [the interval estimate](HECKE_ST_PETERSBURG_LOCAL.md#uniform-chebotarev-estimates).
On every moving interval the class counts for \(A_0(\zeta_q)\)
have relative error \(O(e^{-L^6})\). For large intervals the
same holds, with a negligible exclusion below, for
\(K(V_0\cup\{\text{small factors}\})(\zeta_q)\).
In fact the degree and log discriminant are at most
\(\exp(O(L^{0.50}))\) and \(\exp(O(L^{0.57}))\), respectively
for the two fields, by the Kummer dimension and different bounds
there. Use the exceptional-zero proposition at
\(x=R_{.53}^*,R_{.59}^*\), respectively. Thus \(\log H\)
at an interval endpoint exceeds ten times degree times squared
log discriminant, and both errors relative to \(H\) are
\(O(\exp(-\exp(cL^{0.55})))\) for some \(c>0\), even sufficient
after dividing by the interval length fraction, prime density
and class density.

In the first case ramification excludes the exceptional quadratic
field, whose squarefree radicand if present has magnitude
\(\gg\log x\). In the second exclude small-factor lists containing
all its prime divisors outside \(V_0\). The largest such prime
\(p\) must tend to infinity. Its inclusion among small factors
has probability \(o(1)\) by (7), since the inserted prime cannot
be small and the reciprocal bound costs \(O_A(1/p)\) for a zero
prime, \(O_A(c_j 2^j/(Lp))\) for a positive one. The latter tends
to zero by \(c_j/L\le A/j\) and \(p\gg2^j\), also for bounded
\(j\) since \(p\to\infty\).

Before refining modulo \(q\), the moving positive primes therefore
have independent split indicators of parameter \(1/4\) up to
\(o(1)\) in total variation, since \(K\) is disjoint from the
dyadic cyclotomic tower. Hence the parity of the number of
transpositions is fair up to \(o(1)\) even given the coarse box
(the absolute bias is at most \(2^{-\#\text{moving positive}}+o(1)\)).
For each type 3 interval in (9) the residue modulo four has
already been fixed. The identity in \(G=\operatorname{Gal}(A_0/\mathbb Q)\)
requires residue one modulo eight. To ensure enough eligible
intervals, first forget the individual mod-four choices, retaining
only their product. Each sign is independently fair up to the
relative prime errors before this product restriction, by the same
estimate. Conditioning costs a bounded factor. Thus a positive
fraction in each band have residue one modulo four. For type 3
this gives \(17\bmod32\), hence compatibility with the identity
since \(A_0\cap K(\zeta_q)=K(\zeta_8)\) by exponent two over \(K\).
The conditional identity probability is bounded below. By the
binomial variance bound at least \(L^{0.38}\) identity coordinates
occur in each band with probability tending to one.

## The first Selmer group on a box

Use [the relaxed-space matrix](HECKE_FIXED_LAMBDA_SHA.md#the-first-random-matrix)
at 431. Each positive prime supplies its inertia coordinates
\(V^g\) for the residual Frobenius \(g\), of dimension one for
a transposition and two for a split prime. A basis vector has
a unique global class satisfying the base conditions away from
that prime, by base vanishing and the strict-relaxed dimension
formula. Its entries at the other primes are the unramified
evaluations in \(V/(g'-1)V\), identified with the dual of the
other inertia space by the Weil pairing. The resulting matrix is
alternating by quadratic reciprocity for the local refinements.
Each split prime has one internal bit, a function of that prime
plus the quadratic symbol of the product of **all** other primes
at it, in additive notation. The radical in inertia coordinates is
the two-Selmer group. In particular its parity is the transposition
parity.

Separate the coordinates into old (small and other nonlarge
positive primes) and large positive ones, of dimensions \(d_o,d_l\).
Let \(R\) denote the large positive coordinates with left endpoints
above \(R_{.90}^*\). We have \(d_o=o(u)\) and \(\dim R\ge u-o(u)\)
on sets of probability tending to one. Write the matrix as
\[
                        \begin{pmatrix} A&B\\B^t&D'\end{pmatrix}.
\]
We need two estimates, with deliberately different conditioning.

1. With probability \(1-o(1)\), \(B\) restricted to columns in
   \(R\) has full row rank.
2. After refining by all moving Frobenius classes in \(G\) and
   residues modulo \(q\), one can replace \(D'\) by an independent
   uniform alternating matrix at total variation cost \(o(1)\),
   keeping \(A,B\) and the refinements.

All limits allow the other conditions already imposed on boxes.
For (1) we average over the further Frobenius refinements. We
do not assert full row rank on every refined box.

### Mixed entries and the large block

For moving primes use a uniform place above the rational prime
in \(A_0\), with one chosen further lift per place. Condition on
the actual Frobenius representative, whatever its projection to
\(K\), and use bases determined by the residual representative.
This gives product measures. Given a rational class, each
representative occurs equally often and each eligible rational
prime has the same number of lifts for it. A moving set cut by
a compatible representative and dyadic residue has cardinality
\(\ge H\exp(-O_A(L^2))\) for upper endpoint \(H\), by the prime
estimate. The same lower bound holds with only the residual
representative specified.

Here is the bilinear estimate used for both assertions. With all
other primes fixed, consider a nonzero binary linear functional
of the block between two moving positive primes \(p,l\).
Up to separate signs in \(p,l\), its sign is a nontrivial
character of the double-coset entries of Smith's symbol. Indeed
the single-prime class at \(l\) with prescribed inertia differs
from the ramification section by a class unramified outside
\(V_0\). Its cocycle factors through \(G\) by restriction to
\(G_K\), so its evaluation at \(p\) depends only on \(l\)
when the representatives in \(G\) are fixed. By
[Smith I, Propositions 3.16–17, Definition 3.21 and (3.4)](https://arxiv.org/pdf/2207.05674v2)
the section gives one independent binary symbol variable per
double coset in the uniform symbol model. Its coefficient map
takes \(v\in V^{g_l}\) to \(\tau^{-1}v\) modulo \((g_p-1)V\)
for a representative \(\tau\) of that coset. The maps span
the full Hom space. Indeed they run through the projections of
the group action, constant on the indicated double cosets. The
binary span of \({\rm GL}_2(\mathbb F_2)\) contains both off-diagonal
units by adding the identity to transvections, and then both
diagonal units by multiplication. Restriction and quotient
preserve surjectivity onto the stated Hom space. This proves
nontriviality. For the ordinary Legendre symbol between two moving
primes, including zero primes, use (3.4) for the trivial binary
module. Every coefficient is one and the rational prime character
differs from the section by a character supported on \(V_0\).

With arbitrary separate sign weights, split the two sets by sign.
[I, Theorem 5.2](https://arxiv.org/pdf/2207.05674v2#page=35)
applies on the four pairs of subsets, since no place of \(A_0\)
is used twice. The uniform terms cancel. The normalized bound
is \(O(e^{-L^5})\), since the cost \(\exp(O_A(L^2))\) is beaten
by a fixed negative power of the smaller endpoint. When initially
fixing only residual representatives, split first into the boundedly
many possibilities in \(G\), using the unnormalized bound.

To prove (1), fix the residual representatives and residues, and
test a nontrivial Fourier character of the whole old by \(R\)
rectangle. If any entry involving a moving old prime occurs,
use the preceding estimate on its block. All other terms are
separate weights. Otherwise vary one participating prime of \(R\).
The classes from the small positive primes give independent
uniform evaluations there up to \(O(e^{-L^6})\). In detail, their
restrictions to \(G_K\) span the full product of copies of \(V\)
as simultaneous evaluation image, by disjoint inertia coordinates,
\(H^1(S_3,V)=0\), simplicity and scalar endomorphisms, as in
[the fixed-degree proof](HECKE_FIXED_LAMBDA_SHA.md#the-first-random-matrix).
This remains true over \(K(\zeta_q)\) because the product has
no trivial quotient. The cocycles factor through the enlarged
small-factor field of the prime estimate. A uniform lift of the
residual representative and dyadic residue therefore gives all
values independently, also after passing to coinvariants. Using
a uniform further place in this field makes Frobenius uniform on
each conjugacy class. The evaluations modulo coinvariants have
the same law with our chosen further lifts because conjugation over
\(A_0\) changes the values only by \((g-1)V\) by the cocycle
identity. This argument includes small primes in \(V_0\) because
we have **not** conditioned on \(G\) here. Fourier inversion
over \(\exp(O_A(L^2))\) tests gives a uniform rectangle up to
\(o(1)\). A union bound over nonzero row combinations costs at
most \(2^{d_o-\dim R}\) in that model.

For (2), test any character of all entries involving at least one
bit of \(D'\), now on the fully refined box. If an internal bit
at a large split prime occurs, use its Legendre symbol against
one moving zero prime. No other term involves both variables,
including the internal bits at other split primes. If no such
bit occurs, use any participating large-large off-diagonal block.
All other terms again separate, including the internal bits at
old primes. The bilinear estimate and Fourier inversion prove
(2). This step keeps arbitrary dependence of the old block on
the other entries.

### Consequences of full row rank

In the replacement model fix \(A,B\) with the indicated rank.
Split off the nonsingular part of \(A\) by congruence, adding
a fixed alternating matrix to \(D'\). Write \(r=\dim\ker A\)
and \(B_0\) for the remaining \(r\) rows of \(B\) in the new
basis. The radical projects isomorphically to the radical of
the resulting large form restricted to \(U=\ker B_0\). Indeed
the remaining old variables are determined uniquely when the
large functional annihilates \(U\), since \(B_0^t\) identifies
their space with \(U^\perp\) in the dual. The restriction is
uniform alternating of size \(d_l-r\to\infty\), of the same
parity as \(d_l+d_o\). By [the alternating matrix count](HECKE_FIXED_LAMBDA_SHA.md#the-law-at-fixed-lambda),
its nullity tends in total variation to \(p_b\) of that parity
(pointwise convergence to a probability suffices). This gives
tightness and, with the parity estimate, the fair first law.

For later use the projection of \(U\) to **all** large coordinates
outside \(R\) is onto, since the columns in \(R\) solve any
remaining equations. Given bounded nullity \(h\), a random ordered
basis of the projected radical is distributed as \(h\) independent
uniform vectors of \(U\) conditioned to be independent, by linear
invariance. This conditioning costs \(o(1)\). Thus if (9) supplies
the stated identity positions, every linear map from the radical
to \(V\) occurs as inertia projection at least \(2\log L\) times
in each band with probability \(1-o(1)\). Indeed the lists of
\(h\) images are independent uniform on \(V^h\) before the
conditioning, and each required count has diverging mean
\(\gg_h L^{0.38}\). The property is basis independent. Remove
the fixed bound on \(h\) by tightness.

## Higher layers when \(k>L^{0.96}\)

Use the refined grids just described, with one lift for each
small singleton outside \(V_0\), omitting the fixed part at
\(V_0\). The [grid construction and module checks](HECKE_ST_PETERSBURG_LOCAL.md#passing-to-a-grid)
apply verbatim for I, Definitions 4.2–4.7. In particular the
character supported at \(V_0\) obtained from one point works for
the whole grid by the restrictions of the ramification section.
The sign and the factor at two are fixed. The Weil identification
gives alternating structure with zero Poonen–Stoll class by the
invariant quadratic refinement taking sign \(-1\) off zero.
There is no torsion correction and the coordinate maps in I,
(4.2)–(4.3) are precisely the inertia projections used above.

Check [I, Definition 4.19](https://arxiv.org/pdf/2207.05674v2#page=33)
with grid height \(H\), where \(\ell=\log\log H=L+O(1)\)
by the product bounds. There are \(O_A(L)\le\ell^2\) coordinates.
Nonsingletons have heights at least \(\exp(\exp(\ell^{1/3}))\)
and densities at least \(\exp(-\exp(\ell^{2/7}))\) by the
interval bounds. As grid classes use \(O_A(L^2)\) symbols of
bounded alphabet, those smaller in proportion than
\(\exp(-\exp(\ell^{1/4}))\) have total mass \(o(1)\). Tightness
gives the bound \((\log\ell)^{1/4}\) on first rank outside mass
\(o(1)\). By I, Proposition 4.8 the projection property just proved
is constant on each grid class. For each integer up to \(\log\ell\)
take that many early identity positions with zero projection,
also zero on the dual. They qualify as prefixes since \(0.64<2/3\).
Given a pair and complement in condition (5), take two late
projections killing the complement and opposite members of the
pair, with surviving images of Weil pairing one. They qualify
since \(0.81>3/4\). The test is vacuous for rank at most one.
These verifications concern all but \(o(1)\) of the measure on
the fibre, sufficient after summing the grid-class errors.

Thus [I, Theorem 4.18](https://arxiv.org/pdf/2207.05674v2#page=32)
gives the entire path from the observed first rank by alternating
transitions with total variation error \(o(1)\). All refinements
keep the profile fixed. The preceding first-rank result and this
one hold jointly with the profile, since the discarded masses
are \(o(1)\) on the fibre and every replacement or parity estimate
was made within boxes of constant profile.

## Higher layers when \(k\le L^{0.96}\)

Fix the desired height \(j\ge1\) of a pairing \(B_j\), whose
radical gives the next space. Use the complete boxes before the
Frobenius refinements. Choose \(j-1\) zero coordinates in the
first band in (10), and one in the second, by their positions
alone. Freeze all other primes. For each chosen coordinate \(p\)
fix a label
\[
                 (p\bmod 8,\,((p/l))_{l\mid a}).
\]
There are at most \(\exp(O_j(L))\) joint labels. They fix all
local square classes needed at \(2,431,\infty\) and the positive
support, since every zero prime is square at 431. They therefore
fix the first space. Restrict its dimension to \(h\le h_0\)
for a fixed bound. We prove that any nontrivial sign test on
\(B_j\) on a prescribed earlier history, multiplied by the
history and label indicators, has expectation \(O_{j,h_0}(e^{-L^3})\)
over the **original** \(j\) prime sets. There is no division by
the frequency of a label or a history.

### Why the intermediate dimensions stay bounded

Use the [orthogonal comparison and translation argument](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex).
Duplicating a coordinate gives primes \(p,p'\) of the same label,
so \(pp'\) is square at every original comparison place. At a
stage with \(d\) disjoint duplicated pairs, the varieties are
restrictions from subcomposita of the \(d\) quadratic fields
of the pair products, with one of each duplicated pair in the
twist and the remaining coordinates common. For \(J\subseteq[d]\)
their modules are \(W_J=V[\operatorname{Gal}(K_J/\mathbb Q)]\)
with coordinate sum \(\pi_J\), where \(K_J\) is the corresponding
compositum. The prime sets are disjoint, and the duplicated primes
within each pair are distinct off the diagonals.

Each such binary Selmer group has dimension at most \(2^{|J|}h\).
Here is the local justification of this bound. Add one quadratic
restriction at a time for a variety \(B\), with new variety \(A'\).
Use the diagonal and sum sequence
\[
                   0\to B[2]\to A'[2]\to B[2]\to0.
\]
At the original comparison places the new field is split, hence
the local Kummer conditions are products, with diagonal preimage
and sum image the old condition. At every zero prime all three
local \(H^1\)'s vanish by the filtration with factors \(V\).
Elsewhere the modules and varieties are unramified with good
reduction at odd primes. The unramified condition maps into the
unramified condition and its diagonal preimage is unramified
by injectivity on inertia cohomology with trivial action. Thus
the sum maps Selmer into Selmer and its kernel comes from the
old Selmer group by exactness. At the bottom all choices of
one prime per pair give the same first space by the labels.
The same local argument keeps the spaces fixed as the unduplicated
coordinates vary in their labels. This proves the bound, independent
of \(\omega(a)\). The modules have no rational invariants, and
the sum of origins on the geometric factors gives the alternating
lifting rule as in [the fixed-degree argument](HECKE_FIXED_LAMBDA_SHA.md#higher-pairings-with-the-support-varying).

### Differencing the first \(j-1\) positions

At each stage use characters on the tuple of current forms
whose test wedges \(t_i\) satisfy
\[
        \sum_{i:J_i=[d]}(\wedge^2\pi_{J_i})t_i\ne0
                          \quad\text{in }\wedge^2 H^1(\mathbb Q,V). \tag{11}
\]
At the outset this just means a nonzero wedge. For a test \(f\)
at height \(b\ge2\), Cauchy–Schwarz bounds the square of its
mean by the average over \(p,p'\) of the mean over the other
coordinates of \(f(p,\cdot)f(p',\cdot)\). The diagonal costs
at most the reciprocal of the original set size, \(O(e^{-L^6})\).
Off the diagonal only equal prescribed labels contribute.

For clarity, include the two separate twists and the new
restriction of the first over \(\mathbb Q(\sqrt{pp'})\) for each
old variety. On a common surviving pair the sum of the two
height-\(b\) pairings is the height-\((b-1)\) pairing of the
restriction on lifts orthogonal to the kernel of its coordinate
sum. To recall formula (\*) of the linked comparison, the
sum-and-difference isogeny \(\phi\) has \(\phi^\dagger\phi=2\),
and \(\phi^\dagger\) on two-torsion is the sum in both components.
For matched lifts \(v\) at level \(2^b\), \(2^{b-2}\phi v\)
gives the orthogonal lift by naturality. Two choices differ by
a kernel vector pairing trivially with the other lift.

Partition by all histories up to \(b-2\). The product is now a
function of the height-\((b-1)\) forms, extended by zero on
failed histories or missing orthogonal lifts. Translating all
full-index forms by the pullback of a common alternating form
on the projected span leaves the tests against the kernel fixed
and does not touch the two separate twists, which omit the new
index. It changes the exponent by evaluation on (11), by composition
of sums. Consequently its finite Fourier expansion uses only
characters satisfying (11) for the enlarged list. The dimension
bound gives \(O_{j,h_0}(1)\) terms and histories at every step.
This reduces the estimate, with \(j-1\) square roots, to signed
first forms at the last prime.

### The final prime and the discriminant

Write \(r\) for the last prime and \(D_0\) for the duplicated
primes. The inactive zero primes can be much larger than \(r\).
We explain why they have no cost in the discriminant, and why
the growing list of quadratic labels has no cost in the degree
of an individual Chebotarev application.

For each pair \(x,y\) of cocycles used on a single variety choose
a primitive \(\gamma\) of the polarized cup product unramified
outside \(2,431,a,D_0,\infty\). Indeed the cocycles are unramified
away from this set, even at inactive zero primes and \(r\) by
local vanishing and the unramified module. Local isotropy and
Brauer reciprocity give a primitive. Its extraneous odd inertia
characters can be removed by rational quadratic characters, as in
[Theorem G](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/pairings.tex).
Choose the cocycles and primitives once on the label.

Compare two last primes \(r,r'\) in that label, twisting by
\(\chi_{rr'}\). By [Morgan, proof of Proposition 3.3, (3.5)–(3.6)](https://arxiv.org/pdf/2309.02374#page=10)
the first-form difference is the sum of the prime evaluations at
\(r,r'\), with an extra quadratic correction at \(D_0\).
Indeed the character is trivial at the original comparison places.
At any zero prime \(v\), write \(x=dP_v\) locally. The allowed
local coboundary lift \(d(1\otimes P_v)\) gives the summand
\[
           \operatorname{inv}_v(\chi_{rr'}\cup(P_v\cup y+\gamma)).
\]
The second factor is a character. At inactive zero primes both
characters are unramified, so the summand is zero even when the
curve is twisted there. At \(D_0\) the first character is unramified
and the term is a quadratic symbol of \(rr'\). At \(r,r'\) the
second character is unramified and its value on Frobenius \(g\) is
\(\gamma(g)+e((g-1)^{-1}x(g),y(g))\), since \(g-1\) is invertible
by the filtration. Elsewhere good reduction gives the unramified
calculation. This uses the cochain formula at the bad zero primes,
where the triviality hypothesis of the proposition itself need
not hold. Thus on a nonempty label a first sign equals a constant
times a Frobenius sign, without adjoining a reference prime.

The action, bounded list of cocycles and primitives and the
corrections at \(D_0\) cut out a normal field of bounded degree
depending only on \(j,h_0\). On the common kernel of the actions
and cocycles the primitives are invariant binary characters by
their coboundary equation. Expand the last-prime label indicator
in quadratic characters. Each term adjoins at most **one**
additional quadratic field, ramified only at \(2,a,\infty\).
The sum of absolute Fourier coefficients is at most one. For
each resulting field \(H\), the different bound in bounded
degree gives
\[
 \log|\Delta_H|\ll_{j,h_0} 1+\log a+\sum_{p\in D_0}\log p
                      \ll_{j,h_0} L\exp(L-2D_L).
\]
In particular at either endpoint \(Y\) of the final interval
the ratio \(\log Y/(1+\log|\Delta_H|)\) exceeds every power of
\(L\), by (10).

For each term the [central commutator calculation](HECKE_FIXED_LAMBDA_SHA.md#the-first-form)
gives a sign reversal on the three-cycle set. Briefly, choose
\(b_0,h'\) fixing \(V\) and the pair fields, with arbitrary
evaluations on the independent projected classes. The evaluation
image is full as above, also over these abelian fields. Commute
\(b_0\) successively with one inertia swap per pair to form \(b_d\).
On cocycles this applies the swap minus one at each step. The result
vanishes on proper subsets, and on full sets is the constant vector
of the projected evaluation. Then \(z_*=[b_d,h']\) fixes all actions,
cocycles and quadratic labels and is central. On primitives it adds
the two cross pairings of evaluations. Choosing two vectors of Weil
pairing one and a dual wedge detecting (11) makes this change one
on the combined exponent.

Use [Thorner–Zaman, Theorems 1.4 and 3.1](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf#page=6)
on classes of \(g,z_*g\) with the same abelian subgroup
\(\langle g,z_*\rangle\). They have equal sizes. The log of the
discriminant-conductor parameter is \(O_{j,h_0}(1+\log|\Delta_H|)\)
by conductor-discriminant. A zero outside the simple-zero region
of width \(c/(1+\log|\Delta_H|)\) contributes
\(O(Y e^{-L^8})\), as do the theorem's errors by the ratio above.
For a closer zero, factor \(\zeta_H\) over the fixed field of
\(\langle b_d,z_*\rangle\). The unique vanishing character is
invariant under \(h'\), which conjugates \(b_d\) to \(b_d\)
times \(z_*^{\pm1}\), so it kills \(z_*\). The zero is already
in the zeta function of the fixed field of \(z_*\). Refactoring
over the fixed field of \(\langle g,z_*\rangle\) shows equality
of the exceptional coefficients. This proves cancellation, with
normalized error \(O(e^{-L^6})\) even after differencing endpoints
and dividing by the original zero-prime count in the interval.
The fixed mod-four restriction is just another quadratic label.

Taking the bounded number of square roots proves the claimed
\(O_{j,h_0}(e^{-L^3})\) estimate. Sum over labels and histories
and invert the finite characters to get the next uniform form,
in summed absolute error over the histories. This works at each
fixed height, since the frozen data and labels fix the first
space and every specified earlier history fixes the test domain.
Thus every fixed initial segment has the alternating transition
law up to \(o(1)\), jointly with the profile. Remove the bound
\(h_0\) by first-rank tightness.

## Completing the law

For diverging \(k\) the preceding two cases give the fair first
law and each fixed number of transitions. Each path of positive
limiting mass is specified by a finite prefix ending at zero or
one, by constant parity and monotonicity. A finite list of such
paths covers arbitrarily close to unit mass. Summing the joint
errors with the profile for these paths and bounding the complement
proves total variation convergence to \(Q_k\otimes\Pi\), by (3).
The same finite-prefix argument applies to fixed \(k\) using
[the fixed-degree theorem](HECKE_FIXED_LAMBDA_SHA.md#the-law-at-fixed-lambda),
since \(Q_k(C_1=k)\to1\).

The starting size for \(P_k\) has parity bias \((-1/2)^k\)
and is at least \(k\). Hence for \(k\to\infty\) its first
nullity converges to the fair mixture by the alternating matrix
count. The common transition kernel gives \(d_{\rm TV}(P_k,\Pi)\to0\)
on entire paths. This proves (5) by subsequences. For fixed
\(k\), the first dimension is at most \(2k\), whereas \(\Pi\)
gives positive mass above that bound. The same obstruction applies
to the group law by binary dimension.

Finally [the Kummer and pairing argument](HECKE_ST_PETERSBURG.md#the-group-and-the-rank)
identifies the path with the corank and the finite quotient by the
divisible part. Reaching zero gives the stated group at rank zero.
At corank one we use [the low-corank converse, Theorem 1.1 at two](sources/openai-selmer-converse-every-prime-2026-10-07.pdf#page=3)
for \(E_D/\mathbb Q\) with the full Kummer conditions, giving rank
one and finite Sha. The other paths have vanishing probability
by (5). This proves the corollary.

These are internal written proofs. There is no numerical or formal
verification of the limits and no independent review or priority
claim. The upper range in (1) comes from the cost of filling the
binary remainder in the tilted comparison. The first-layer argument
uses the vanishing base two-Selmer group at 431.
