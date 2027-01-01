# Separating codes by constant composition

Write $[q]=\{1,\ldots,q\}$, using $\{0,1\}$ for binary testing.
For a code in $[q]^N$, require every two disjoint nonempty groups of at
most $s$ and $\ell$ codewords to have disjoint symbol sets in some
coordinate. Write $R_q(s,\ell)$ for the **liminf** of $N^{-1}\log_q M$
for the largest size $M$. The case $\ell=1$ is the usual narrow-sense
frameproof condition. For $q=s=2$ this is exactly
[general position in the cube](HYPERCUBE.md). We also consider binary
cover-free families, where a witness specifically has all $s$ symbols
zero and all $\ell$ symbols one. For $\ell=1$ this means no column is
covered by the union of $s$ others, the disjunct matrix condition in
group testing. Throughout $q,s\ge2$ and $\ell\ge1$ are integers.

Two effects transfer from the cube.

* Different weights for the coalition and the outsider give
  $R_3(4,1)>0.05515468$. Even optimizing the symbol distribution in the
  ordinary independent-entry deletion bound gives less than $0.050078$.
  For fixed $q$ the leading lower-bound coefficient as $s$ grows
  improves by a factor $e(\ln 2)^2$ over that comparison.
* For **any** sequence of block lengths $1\le n=o(s)$, arbitrary
  dependence inside a block and all positive role weights give the
  same optimal leading coefficient as a single coordinate. This also
  holds for fixed $\ell>1$, with a different coefficient given below.
  These ceilings apply to the stated deletion bound. The unrestricted
  rates and the effect of blocks of order $s$ or larger remain open here.

The code length $N$ tends to infinity first for each choice of parameters.
Natural logarithms are used in the proofs. Divide a rate in nats by
$\ln q$ to get the rate in alphabet symbols.

## Role weights

**Lemma (Block deletion).** Fix a nonempty support $C\subseteq[q]^n$,
two positive probability laws $u,v$ on $C$, and write
$m=s+\ell$, $\alpha=\ell/m$. Put
$$
 H=\sum_{x\in C}u_x^{1-\alpha}v_x^\alpha,\qquad
 P=\Pr_{u^s v^\ell}(\text{no witness in the block}).
$$
Use independent draws, including repetitions, in $P$. The achievable
rate in nats is at least
$$
 B_n(u,v)=\frac{\ln(H^m/P)}{n(m-1)}. \tag{1}
$$
This holds for either witness condition above. Write $B_n^*$ for the
supremum over supports and laws for the condition in question.

**Proof.** Sample $b$ independent blocks with law
$r_x=u_x^{1-\alpha}v_x^\alpha/H$ and condition each word on the same
most likely vector of counts of the blocks in $C$. Its probability is
at least $(b+1)^{-|C|}$. In an ordered tuple of this type, the product
of the $r$ weights is exactly $H^{-mb}$ times the product of the $u$
weights on the first $s$ words and the $v$ weights on the last $\ell$.
This follows by collecting the exponents of each block. Hence the
conditional failure probability is at most
$p_b=(b+1)^{m|C|}(P/H^m)^b$.

For a positive bound take $K=\lfloor(2p_b)^{-1/(m-1)}\rfloor$ samples.
The expected number of failing ordered tuples of distinct indices is
at most $K^m p_b\le K/2$. In some sample deleting one index per
failure leaves at least $K/2$ indices. Once at least $m$ remain, equal
words would give a failure by placing them on opposite sides. Smaller
groups can be padded to full size, and appending fewer than $n$ symbols
to all words covers intervening lengths. A nonpositive bound is trivial.

Allowing a separate positive law for each slot cannot improve the
supremum in (1). Replace the laws on each side by their pointwise
geometric mean. The numerator before normalization stays fixed and the
denominator can only decrease by averaging over permutations on each
side and applying AM–GM. Normalizing the new laws cancels in the ratio.
The same reasoning for a failure relation transitive on all slots
eliminates every role tilt. This applies to perfect hashing and to
separation of two groups of equal size. It leaves the choice of a
correlated block law available.

## One outsider

**Proposition (Optimal outsider weight).** For fixed $u$, let $D(z)$
be the probability of failure for $s$ independent coalition draws
against the fixed outsider $z$. Then
$$
 \max_v B_n(u,v)=\frac1n\ln\sum_z u_zD(z)^{-1/s}. \tag{2}
$$
In particular at $n=1$, for ordinary separation put
$f_s(p)=p[1-(1-p)^s]^{-1/s}$, extended by $f_s(0)=0$. Then
$$
 R_q(s,1)\ \ge\ \frac{B_1^*}{\ln q}
 =\log_q\max_{0\le p\le1/q}
 \left[(q-1)f_s(p)+f_s(1-(q-1)p)\right]. \tag{3}
$$
For binary cover-free families the quantity inside the maximum is
instead $1-p+f_s(p)$, with $0\le p\le1$.

**Proof.** The event that the first draw equals $z$ gives $D(z)>0$.
Apply Hölder to
$H=\sum_z(u_zD(z)^{-1/s})^{s/(s+1)}(v_zD(z))^{1/(s+1)}$.
Equality holds at $v_z\propto u_zD(z)^{-1-1/s}$. At one coordinate
$D(z)=1-(1-u_z)^s$ for ordinary separation. Cover-free testing has
$D(0)=1$. For (3), a maximum on the simplex is interior since
$f_s'(0+)=+\infty$. With $y=1-p$,
$$
 f_s'(p)=\frac{1-y^{s-1}}{(1-y^s)^{1+1/s}},\qquad
 \operatorname{sign}f_s''(p)=
 \operatorname{sign}\big[(s-1)-(s+1)y+2y^s\big].
$$
The bracket is strictly convex in $y$, positive at zero and zero
with positive derivative at one. Thus $f_s'$ first decreases then
increases. Equal first derivatives at a maximum give at most two
probabilities. Two entries strictly on the convex branch would admit
a profitable opposite perturbation. Hence all but possibly one are
equal to the smaller probability.

**Example (Ternary four-member coalition).** Take $s=4$ and
$u=(82,82,461)/625$. The rate given by (3) at this trial lies in
$(0.05515468,0.05515469)$. The independent-entry
calculation $u=v$ maximizes $\sum_i g(u_i)$ with $g(x)=x(1-x)^4$.
An optimizer is interior since $g'(0)=1>g'(x)$ for $x>0$. As
$g''(x)=4(1-x)^2(5x-2)$ the same derivative argument reduces to
$(x,x,1-2x)$. Now
$$
 (2/3)^4-2g(x)-g(1-2x)
 =\tfrac{2}{81}(3x-1)^2(135x^3+54x^2-33x+8)\ge0
$$
since the quadratic part including the constant is positive. The best
such comparison is $\tfrac14\log_3(81/65)<0.050078$.

## How long must the blocks be?

**Lemma (Retaining witnesses).** For $s$ independent draws from a law
$u$, consider $n\le s$ sets of individual draws with probabilities
$p_1,\ldots,p_n$. Even when the sets overlap arbitrarily, the
probability of hitting each at least once is at least
$$
 \prod_{j=1}^n[1-(1-p_j)^{s-j+1}]. \tag{4}
$$

**Proof.** A zero probability gives a trivial bound. Let $E$ be the
event of hitting the first $j-1$ sets and $A$ the next set with
probability $p<1$. Generate draws conditional on all missing $A$.
Independently for each position, replace its draw with probability $p$
by a fresh one conditional on $A$. This restores the original product
law. In a sample satisfying $E$ select at most $j-1$ positions witnessing
it. They all survive with probability at least $(1-p)^{j-1}$. Thus
$\Pr(E)\ge(1-p)^{j-1}\Pr(E\mid\text{miss }A)$, so the conditional
chance of missing $A$ given $E$ is at most $(1-p)^{s-j+1}$. Multiply
the conditional hit probabilities, taking a sure hit when $p=1$.

**Theorem (Sharp coefficient for one outsider).** Fix $q$. As
$s\to\infty$ with $1\le n=o(s)$, for ordinary separation
$$
 s^2 B_n^*\longrightarrow (q-1)(\ln 2)^2. \tag{5}
$$
For binary cover-free families the limit is $(\ln 2)^2$. In particular
the lower bound for $R_q(s,1)$ has leading coefficient
$(q-1)(\ln 2)^2/\ln q$. The optimal independent-entry deletion
comparison has coefficient $(q-1)/(e\ln q)$.

**Proof.** For $z$ sampled from $u$, let $p_j(z)$ be the marginal
probability of matching $z_j$ at position $j$. For cover-free testing
use $p_j=1$ at $z_j=0$. Failure against $z$ means hitting all these
sets. With $k=s-n+1$ and $d(p)=1-(1-p)^k$, (4) and Hölder give
for any fixed $a>0$
$$
 \mathbb E_u D(z)^{-a/s}
 \le\prod_{j=1}^n
 \left(\mathbb E_u d(p_j(z))^{-an/s}\right)^{1/n}. \tag{6}
$$
Put $t=an/s$ and $L(x)=-\ln(1-e^{-x})$. A letter of probability
$p>0$ contributes an excess over its mass of at most
$$
 p(d(p)^{-t}-1)\ \le\ \frac{t}{k}\,\phi_t(kp),\qquad
 \phi_t(x)=x\frac{\exp(tL(x))-1}{t}.
$$
As $t\downarrow0$, $\phi_t$ converges uniformly on $x>0$ to
$g_0(x)=xL(x)$. Indeed convergence on compact subintervals is uniform,
and $xL(x)\exp(L(x)/2)$ bounds the functions for $t\le1/2$ and tends
to zero at both ends. The maximum is $(\ln2)^2$ at $x=\ln2$.
To see this put $y=e^{-x}$. The function $\ln y\ln(1-y)$ is symmetric
and increasing up to $1/2$, since $(1-y)\ln(1-y)-y\ln y$ is concave
on $(0,1/2)$ and vanishes at both ends of that interval.

In each marginal one letter has probability at least $1/q$ and
contributes $o(t/k)$, or for cover-free testing only the letter one
can contribute at all. Hence (6) is at most
$1+(q-1)(t/k)((\ln 2)^2+o(1))$ for ordinary separation. Use $a=1$
in (2) to get the upper bound. For the matching lower bound take
$q-1$ letters of mass $(\ln 2)/s$ and give the rest to the last letter.
For each rare letter $1-(1-p)^s\to1/2$, so its excess in (3) is
$((\ln 2)^2+o(1))/s^2$. For cover-free testing make the letter $1$ rare.
Product laws across the $n$ positions preserve the one-coordinate
bound exactly. Finally the independent-entry success probability
$\sum_i p_i(1-p_i)^s$ has maximum $(q-1+o(1))/(es)$ by bounding each
small term at $p_i=1/(s+1)$ and discarding the exponentially small
largest-letter term. The same choice for all $q-1$ small letters
attains that asymptotic. Apply $-\ln(1-\text{success probability})/s$.

**Corollary (Growing alphabet).** For ordinary separation with
$q/s\to\rho\in(0,\infty)$ and $n=o(s)$,
$$
 s B_n^*\longrightarrow \rho\,g_0(\min\{\ln2,1/\rho\}).
$$
Indeed $g_0$ up to its maximum, continued constantly afterwards, is
concave since $g_0''(x)=((x-2)e^x+2)/(e^x-1)^2<0$ up to $\ln2$.
In (6) use $a=1$ and average the uniform bound on $\phi_t(kp)$ over
all $q$ letters, including zero masses by continuity. Jensen gives
at most $g_0(\min\{\ln2,k/q\})+o(1)$ for this average. Multiplication
by $qt/k$, then division by $n$ and multiplication by $s$ give the
upper bound. Use the rare-letter construction for $\rho<1/\ln 2$
and uniform letters otherwise.

## Several outsiders

**Theorem (Sharp coefficient for two groups).** Fix $q$ and
$\ell\ge2$. For ordinary separation, along every $1\le n=o(s)$,
$$
 s^{\ell+1} B_n^*\longrightarrow C_{q,\ell}
 =\max_{c_1,\ldots,c_{q-1}\ge0}
 \sum_{i_1,\ldots,i_\ell\in[q-1]}
 \left(\prod_{j=1}^\ell c_{i_j}\right)
 \exp\left(-\sum_{i\in\{i_1,\ldots,i_\ell\}}c_i\right). \tag{7}
$$
In the exponent each different symbol counts **once**. For binary
cover-free families the limit is $(\ell/e)^\ell$. In these cases
independent entries already attain the leading coefficient.

**Proof of the independent-entry calculation.** At one coordinate
with symbol law $p$, the success probability is
$$
 \sum_{i_1,\ldots,i_\ell}
 \left(\prod_j p_{i_j}\right)
 \left(1-\sum_{i\in\{i_1,\ldots,i_\ell\}}p_i\right)^s.
$$
After multiplying by $s^\ell$, tuples using the most frequent symbol
have uniformly negligible contribution. For the others put $c_i=sp_i$
and use $1-x\le e^{-x}$ to obtain the upper bound in (7). Conversely
any fixed vector of $c_i$ is realized in the limit by taking these
probabilities $c_i/s$ and assigning the remaining mass to the last
symbol. The maximum exists since each term extends continuously to
$[0,\infty]^{q-1}$, vanishing if any used variable tends to infinity.
An infinite variable can thus be replaced by zero. For cover-free
testing the exact probability is $p^\ell(1-p)^s$ maximized at
$p=\ell/(s+\ell)$. In both cases take product laws and use (1).

**Proof that short blocks cannot raise this coefficient.** Fix the
support and $u$. Maximize $H^m/P$ over the closed simplex of $v$ on
this support. Failure is possible for every tuple of outsiders since
the coalition can match its first member, so $P>0$. The maximum is
interior since giving a missing entry mass $\epsilon$ gains order
$\epsilon^\alpha$ in $H$ and changes $P$ by at most order $\epsilon$.
Also $H^m\ge P$ at the maximum by comparison with $v=u$.

Write $U=u^{\otimes\ell}$, $V=v^{\otimes\ell}$. Let $D_\ell$ be the
failure probability conditional on the tuple of outsiders. It is at
least the single-outsider failure $D(z)$ for any one of its members
$z$. By (6) with $a=\ell$,
$$
 1\le Z=\mathbb E_U D_\ell^{-\ell/s}\le 1+O(n/s^2).
$$
The following normalization prevents a maximizing $v$ from
concentrating on exceptionally unlikely blocks. Define probability
laws $W=U D_\ell^{-\ell/s}/Z$ and $Q=V D_\ell/P$. Cancellation gives
$$
 \sum W^{1-\alpha}Q^\alpha
 =\frac{H^\ell}{Z^{1-\alpha}P^\alpha}\ge Z^{-(1-\alpha)}.
$$
For $\alpha\le1/2$ the summands are bounded above by
$(1-2\alpha)W+2\alpha\sqrt{WQ}$ by AM–GM. Hence
$\alpha\sum(\sqrt W-\sqrt Q)^2\le 1-Z^{-(1-\alpha)}=O(n/s^2)$.
By Cauchy–Schwarz $\sum|W-Q|=O(\sqrt{n/s})=o(1)$.
Also $\sum|W-U|\le 2(Z-1)$.

Take $T=\{z:D(z)\ge1/2\}$. A union bound over the $n$ coordinates
and the one-outsider independent-entry estimate give
$u(T^c)=O(n/s)$. Consequently $Q(T^\ell)=1-o(1)$. Now
$$
 \tfrac12 v(T)\le P,\qquad
 (1-o(1))P\le v(T)^\ell .
$$
The first inequality uses just the first outsider. Since $\ell\ge2$
and $v(T)>0$, these imply that $P$ is bounded below by a positive
constant. For a specified first outsider $z$ let $D_v(z)$ average
$D_\ell$ over the other $\ell-1$ draws from $v$. Then
$D_v(z)\ge\mathbb E_v D$ by looking at the second outsider, so this
too is bounded away from zero.

Differentiate $m\ln H-\ln P$ in $v$. The multiplier for the sum
constraint is zero by homogeneity, and symmetry among the outsiders
gives
$$
 \frac{v_z}{u_z}=\left(\frac{P}{H D_v(z)}\right)^{1/(1-\alpha)}.
$$
Since $H\ge P^{1/m}$ this ratio is uniformly bounded. Even with $z$
fixed, success requires separating the other $\ell-1$ outsiders.
Replacing each of their laws by $u$ thus costs at most a constant
factor in the probability upper bound. The independent-entry estimate
at each coordinate and a union bound give
$1-D_v(z)=O(n/s^{\ell-1})=o(1)$ uniformly. This forces $P,H\to1$
and then $v_z/u_z=1+o(1)$ uniformly. Applying the same union bound
to all $\ell$ outsiders gives $1-P\le (C_{q,\ell}+o(1))n/s^\ell$
with the indicated replacement for cover-free testing. Finally $H\le1$,
so (1) gives the desired upper bound. All estimates are uniform in
the support and its positive law.

**Corollary (A pair of outsiders).** For $\ell=2$, putting $h=q-1$,
$$
 C_{q,2}=h c^2\big(e^{-c}+(h-1)e^{-2c}\big),\qquad
 2-c=2(h-1)(c-1)e^{-c},\quad 1<c\le2.
$$
Indeed, the objective in (7) is
$\sum_i c_i^2e^{-c_i}+2\sum_{i<j}c_i c_j e^{-c_i-c_j}$.
Zero entries cannot maximize it since adding a small positive entry
strictly increases it. For $h=1$ the optimum is $2$ for the variable
$c$. Otherwise the partial derivative has the sign of
$c_i(2-c_i)+2(1-c_i)\sum_{j\ne i}c_j e^{-c_j}$, forcing $1<c_i<2$.
Then $c_i(2-c_i)/(2(c_i-1))+c_i e^{-c_i}$ is the same for every $i$.
This function is strictly decreasing there, so all entries agree.
The displayed equation has a unique solution since its left side
decreases and its right side is nondecreasing on $[1,2]$.

For $q=3$, even $c=7/4$ gives $C_{3,2}>1.2493$, over $2.30$ times
$4/e^2$. Both numbers are in nats before division by $\ln 3$.
For general fixed $q,\ell\ge2$, taking all $c_i=1$ already exceeds
$(q-1)^\ell e^{-\ell}$ because some tuples have repeated symbols.

## What the ceiling covers

**Proposition (Exact common-type exponent).** At fixed $q,n,s,\ell$,
the supremum $B_n^*$ equals the best exponent from sampling independent
uniform words of one common block composition and deleting on the full
ordered failure probability, including repeats. More precisely, for a
composition converging to a law $r$, let $F(r)$ be the maximum entropy
of a joint law on failing block tuples with every marginal $r$.
The negative log failure probability divided by $bn(m-1)$ tends to
$$
 \frac{m\mathcal H(r)-F(r)}{n(m-1)}, \tag{8}
$$
where $\mathcal H$ is entropy in nats. The supremum over limiting
compositions and supports is $B_n^*$.

**Proof.** Multinomial counts give the single-word log size
$b\mathcal H(r)+o(b)$. The joint counts have log size $bF(r)+o(b)$.
For the upper estimate use the polynomial number of joint types and
compactness of their limits. For the lower estimate approximate a
maximizing joint law on the support of $r$ by rational laws with all
marginals equal to one another. This is possible in the polytope cut
out by the rational equalities and nonnegativity, by writing a point
as a convex combination of rational vertices. For any $\epsilon>0$
choose the approximation so close that its marginal times
$1-\epsilon$ is strictly below $r$ on its support. Repeat the integer
table to fill at most $(1-\epsilon)b$ positions, leaving less than
one table length below that target. For sufficiently large $b$ the
unfilled counts are nonnegative and common to all slots. Fill them
with diagonal tuples, which always fail. Letting $\epsilon$ decrease
to zero proves the lower estimate, even if some limiting masses vanish.

Restrict to the positive support of $r$. There is a feasible law
positive on every failing tuple. Start with the diagonal law $r$ and
add a sufficiently small positive mixture of the uniform law on all
failing tuples. Correct each marginal error by moving diagonal mass
from $(x,\ldots,x)$ to a tuple changing only that slot to $y$. This
is a failure whenever another slot on that side remains at $x$. If
$\ell=1$, first correct the outsider by changing it together with one
coalition member to $y$, then correct all coalition slots individually.
All moves cost only a constant times the mixture mass since the
alphabet and number of slots are fixed, so the positive diagonal
reserve suffices.

The entropy maximizer is therefore positive by the infinite one-sided
entropy derivative at zero. Its log probabilities are sums of functions
of individual slots, since at a maximum the gradient is in the row
span of the marginal constraints. By symmetry one can average these
functions within each group. Exponentiating and normalizing shows the
maximizer is proportional to $u^s v^\ell$ on failing tuples for some
positive $u,v$. Consequently
$$
 F(r)=\ln P-s\sum r_x\ln u_x-\ell\sum r_x\ln v_x.
$$
The right side is an upper bound for $F(r)$ for arbitrary $u,v$ by
nonnegativity of relative entropy. Thus the numerator of (8) is the
supremum over $u,v$ of
$m\mathcal H(r)+\sum r_x\ln(u_x^s v_x^\ell)-\ln P$.
Maximizing also over $r$ gives $m\ln H-\ln P$ by the same entropy
inequality, attained for fixed weights by the sampling law in (1).

In particular, for fixed $\ell\ge2$ and binary cover-free testing
even the exact common-weight failure exponent with $n=1$ gives only
$((\ell/e)^\ell+o(1))/s^{\ell+1}$ in nats after deletion. A factor
$\ln s$ cannot come from that calculation. Stronger arguments that
use the structure of the failures after sampling are outside this result.

## Comparisons and scope

* [Shangguan, Wang, Ge and Miao, Theorem V.1 and Remark V.1](https://arxiv.org/pdf/1411.5782#page=5)
  give a biased independent-entry construction for $q\le s+1$ and
  the objective $\sum_i p_i(1-p_i)^s$. The finite ternary comparison
  optimizes that objective over the whole simplex.
* [Vorob'ev, Theorem 3, (13) and proof (20)–(22)](https://www.mathnet.ru/php/archive.phtml?jrnid=ppi&option_lang=eng&paperid=2225&wshow=paper)
  gives $(q-1)^\ell/(e^\ell\ln q)$ for fixed $q,\ell$ as the coefficient
  of $s^{-\ell-1}$ in a rate lower bound. The proof
  bounds the number of different rare symbols by $\ell$. Equation (7)
  keeps that number. For $\ell=1$ it is always one, and (5) instead
  gains through the outsider weight.
* [D'yachkov et al., (4)–(8) and Theorem 4](https://nikitapolyanskii.com/writings/2014-25-bounds-disjunctive/paper.pdf#page=2)
  discuss binary constant-weight sampling. Equations (4)–(8) cover
  one outsider. For several outsiders, the log-enhanced asymptotic
  in (26) is affected by the authors'
  [2016 erratum](https://www.mathnet.ru/php/archive.phtml?jrnid=ppi&option_lang=eng&paperid=2208&wshow=paper).
  It identifies a mistake at (69) and leaves Theorems 2, 4 and 5
  unproved. Equation (8) above explains the limitation of this
  particular counting argument. The unrestricted claim is separate.
  [D'yachkov et al., Theorem 3 and Table 1](https://arxiv.org/pdf/1410.8385#page=6)
  treat binary symmetric disjunctive list decoding. List parameter
  one is binary frameproof coding. The one-outsider binary coefficient
  $\ln2$ in bits is already present in these results. For larger list
  parameters, requiring some outsider to escape the coalition is a
  different condition from separating two whole groups.

The comparisons concern specific formulas. Priority and optimality
among all constructions are unresolved here. The proofs use the
constant-composition argument of the cube calculation and do not
require the length-63 enumeration.

## Internal checks

Run `python3 research/combinatorics/replay/check_separating.py` from
the repository root with Python 3.12 and the standard library.
The checker verifies the ternary trial, the polynomial identity and
the two ratios using rational enclosures. It also checks (4) on all
ordered triples of subsets of a three-point space of masses
$(1,2,3)/6$ for three draws, including zero and sure events. It
rejects an incorrect stronger product bound and a perturbed trial.
The limiting and optimization proofs above are analytic.
