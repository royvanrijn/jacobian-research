# Ordinary Collatz budgets on finite intervals

How much of a full period must be sampled? The answer depends on
the statistic. For the leading term we give an exact criterion
in terms of the fraction of time spent above the budget scale.
The whole curve of means even determines two limiting distributions
of heights, one for each parity. For fluctuations we give a
sufficient width for arbitrary translated windows. The
[halving example](COLLATZ_BUDGET_HALVING.md) separates the two
questions and gives a sharp Brownian threshold in that family.

## Normalization

Take any \(T\) distinct consecutive inputs \(x_i>2\) of the
shortcut map \(x_{i+1}=(3^{w_i}x_i+w_i)/2,\ w_i=x_i\bmod2\).
Use the [original multipliers and estimates](COLLATZ_BUDGET_BROWNIAN.md)
\[
 \begin{split}
 B_i&=30x_i+1,\quad F(b)=(b^3-31^3)/b^4,\quad
 q_i=1-e_i=3^{w_i}F(B_{i+1})/(2F(B_i)),\\
 Q_t&=\prod_{i<t}q_i,\quad a_i=Q_{i+1}^{-1},\quad
 S_t=\sum_{i<t}a_i,\qquad L_t=\sum_{i<t}a_i^2,\\
 I_0&=K,\quad I_{i+1}=\lfloor q_i I_i\rfloor,\quad
 E_t=Q_tK-I_t,\qquad m_t=Q_t S_t/2 .
 \end{split}
\]
Uniformly \(Q_t\ge c_*>0,\ \sum_{i<T} e_i^{49/50}\ll1\).
The [balance formulas](COLLATZ_BALANCE.md) give
\[
 e_i\asymp 1/x_i,\qquad e_i=c_{w_i}/x_i+O(x_i^{-2}),
 \qquad c_0=1/30,\quad c_1=29/90.                             \tag{1}
\]
We measure \(R_T=E_T/(Q_T S_T)\), between zero and one.
Over a full period \(R_T\) tends in probability to \(1/2\).
For the first-order problem take \(K=\lfloor Nu\rfloor\) with
\(u\) uniform on \((0,1)\), \(N\) an integer and \(N/T\to\infty\).
For bounded \(N/T\) the earlier [clipping formula (12)](COLLATZ_BUDGET_BROWNIAN.md)
already gives \(R_T=\min(K/S_T,1)+o(1)\) uniformly.

## The full range of first-order limits

**Theorem (finite interval law).** Set \(p_i=a_i/S_T\) and
\[
 z_i=N Q_i e_i,\qquad \mu_T=\sum_{i<T}p_i\delta_{z_i}.
\]
Along any subsequence with weak limit \(\mu_T\to\mu\) on the
compactified half-line \([0,\infty]\), write \(p_0^*=\mu\{0\}\),
\(p_\infty^*=\mu\{\infty\}\), and \(\nu=\mu|_{(0,\infty)}\).
Then \(\nu\) has no atoms and, in \(L^2(0,1)\),
\[
 R_T(\lfloor Nu\rfloor)\longrightarrow
      p_0^*+\tfrac12p_\infty^*+\int_{(0,\infty)}\{-zu\}\,d\nu(z).
                                                               \tag{2}
\]
In particular the limiting mean is \(\int g\,d\mu\), where
\[
 g(z)=\tfrac12+\frac{\{z\}(1-\{z\})}{2z}\quad(0<z<\infty),
 \qquad g(0)=1,\quad g(\infty)=\tfrac12.                       \tag{3}
\]
The following tests require no subsequence.
* \(R_T\to1/2\) in probability if and only if for every
  \(\epsilon>0\) only \(o(T)\) inputs satisfy \(x_i\ge\epsilon N\).
* \(R_T\to1\) in probability if and only if for every fixed
  \(C>0\) only \(o(T)\) inputs satisfy \(x_i\le CN\).
* \(\operatorname{Var}R_T\to0\) if and only if each fixed band
  \([cN,CN]\), \(0<c<C<\infty\), contains only \(o(T)\) inputs.

In the first two tests convergence of the mean alone suffices.
All conclusions are uniform in the sense of arbitrary sequences
of segments. The first test also gives the full path at linear
scale, \(\max_{t\le T}|E_t-m_t|=o_{\mathbb P}(T)\).

### Replacing the floors

Write \(\alpha_i=Q_i e_i\). Since \(0\le E_i\le i\),
\[
 \{q_i I_i\}=\{-z_i u+\Delta_i\},\qquad
 0\le\Delta_i=e_i(E_i+Q_i\{Nu\})\le (T+1)e_i.
\]
If the bound on the shift is \(d<1\), crossing an integer costs
at most \(d(1+1/z_i)\) in probability by counting integer
endpoints on \([0,z_i]\). For larger shifts use the trivial
bound one. Thus the mean absolute discrepancy from \(\{-z_i u\}\)
is \(O(\min(1,T e_i)+T/N)\). By (1) and the packing estimate,
\[
 \left\|R_T-\sum_i p_i\{-z_i u\}\right\|_1
                 \ll T^{-1/50}+T/N.                          \tag{4}
\]
Here \(E_t/Q_t=\sum_{i<t}a_i\{q_i I_i\}\). Summing absolute
errors also controls the maximum over all partial sums normalized
by \(S_T\). Boundedness gives \(L^2\) convergence of the error.

### No concentration in narrow relative bands

For context, [Lagarias and Soundararajan, Theorem 2.1](https://arxiv.org/pdf/math/0509175)
give a Benford discrepancy estimate for most seeds in a specified
range, for each fixed integer base. Here the special base 3
works on each distinct segment. Indeed
\[
 \log_3(Q_{i+1}/x_{i+1})-\log_3(Q_i/x_i)
                 =\log_3 2-w_i+O(1/x_i).
\]
The total absolute error is bounded by (1) and packing.
For each fixed nonzero integer harmonic, summation by parts
against the irrational rotation by \(\log_3 2\) now gives a
bounded exponential sum. The accumulated error contributes a
factor of bounded variation. Weyl's criterion gives vanishing
discrepancy on the circle, uniformly under translations.

By (1), \(\log_3 z_i\) differs from this rotation with accumulated
error by a common translation, one of two constant shifts and an
\(O(1/x_i)\) term. Only boundedly many inputs can have the last
term larger than a fixed positive tolerance. Bounding each parity
subset by the count on the whole segment and using \(p_i\ll1/T\)
gives
\[
 \lim_{\epsilon\downarrow0}\limsup_{T\to\infty}
       \sup_{v>0}\mu_T([v,(1+\epsilon)v])=0.                  \tag{5}
\]
In particular \(\nu\) has no atoms.

### Where the half comes from

For bounded \(z\), the map \(z\mapsto\{-zu\}\) is continuous
as an \(L^2(0,1)\)-valued function, using the constant 1 at
zero. This follows by dominated convergence off finitely many
discontinuities in \(u\). Integrate on \([0,M]\) using weak
convergence and approximation by finite sums of continuous
scalar functions times fixed vectors, since \(\mu\{M\}=0\)
for \(M>0\).

For \(z_i>M\ge1\) replace the centered sawtooth by a fixed
mean-zero trigonometric polynomial with arbitrarily small
periodic \(L^2\) error. The norm on \(0<u<1\) increases by at
most \(\sqrt2\) under these dilations, by counting periods.
For a fixed nonzero Fourier mode \(h\) the squared norm of the
weighted sum is bounded by
\[
 \sum_{z_i,z_j>M}p_i p_j
        \min(1,1/(|h||z_i-z_j|)),
\]
using one at equality. Pairs separated by at least \(\sqrt M\)
cost at most \(1/\sqrt M\). Closer pairs lie in relative bands
of width \(O(1/\sqrt M)\) and cost \(o(1)\) by (5), taking
\(T\to\infty\) before \(M\to\infty\). This proves (2). The
same bound applies to each partial sum. When all mass tends
to infinity, using a fixed fine time mesh and bounded increments
\(O(1/T)\) between adjacent dates gives the path assertion.

Integrating over \(u\) gives (3) by splitting into complete
unit intervals and one remainder. It equals \(1/2\) at positive
integers and infinity, and 1 only at zero. Atomlessness removes
the integer exceptions. If \(\nu\ne0\), the right side of (2)
has a limit as \(u\downarrow0\) strictly above its mean, by
dominated convergence and \(g(z)<1\) for \(z>0\). Thus it is
nonconstant even almost everywhere. Compactness, \(p_i\asymp1/T\)
and \(z_i\asymp N/x_i\) give the three tests.

## Reading the orbit from interval means

**Theorem (recovery of both parity distributions).** Suppose along
a sequence as above that the mean of \(R_T\) over initial budgets
of width \(\lfloor bN\rfloor\) converges for each fixed \(b>0\).
The resulting function of \(b\) determines the weak limit \(\mu\)
in (2). It also determines, separately for \(w=0,1\), the vague
limits on the real line of
\[
 \sigma_{w,T}=\sum_{i<T:\,w_i=w}p_i
                  \delta_{\log(x_i/(NQ_i))}.                  \tag{6}
\]
Here vague convergence tests continuous functions with compact
support. No parity split of the masses escaping to the two
ends is asserted. For prefixes of a fixed hypothetical escape,
\(Q_i\to Q_\infty>0\) and these are equivalently the ordinary
proportions of dates on the height scale \(NQ_\infty\).

Take any subsequential limits, using compactification. By (3)
the mean curve is \(G(b)=\int g(bz)\,d\mu(z)\). Its two endpoint
limits determine \(p_0^*,p_\infty^*\) since \(G(0+)=1-p_\infty^*/2\)
and \(G(+\infty)=(1+p_0^*)/2\).
For the interior use logarithmic coordinates, as in Mellin
analysis of fractional parts (compare
[Balazard and Saias, Introduction, (1)](https://www.esi.ac.at/preprints/esi623.pdf)).
Set \(h(v)=g(e^v)-g(e^{v+1})\). By (3), \(h=O(e^{-|v|})\)
at both ends and \(\int h=1/2\) by telescoping. Thus its Fourier
transform is analytic in a strip and nonzero on a dense subset
of the real axis. The function \(G(e^v)-G(e^{v+1})\) is the
convolution of \(h\) with the image \(\lambda\) of \(\nu\)
under \(-\log z\). Fourier division on that dense set followed
by continuity and uniqueness for finite measures determines
\(\lambda\), hence \(\nu\). This is an injectivity argument.
It supplies no stable numerical inversion bound.

Write \(f_w(t)=\int e^{\mathrm i t y}\,d\sigma_w(y)\) for any
subsequential limits of (6), and use the same sign for
\(\widehat\lambda\). By (1),
\[
 c_0^{-\mathrm i t}f_0(t)+c_1^{-\mathrm i t}f_1(t)
                   =\widehat\lambda(t).                       \tag{7}
\]
There is a second equation coming from the path itself.
Successive log heights in (6) differ by
\(\log(3^{w_i}/2)+O(1/x_i)\). Against a compactly supported
Lipschitz function the errors sum to \(O(1/T)\) with the weights.
The weights are nondecreasing with total variation \(O(1/T)\),
so shifting the full weighted list by one date also costs
\(O(1/T)\), including endpoints. Passing to the limit gives
equality of the sum of the two measures with the sum of their
respective translates. Taking transforms yields
\[
 (2^{-\mathrm i t}-1)f_0(t)
       +((3/2)^{\mathrm i t}-1)f_1(t)=0.                      \tag{8}
\]
The determinant of (7)–(8) has derivative \(\mathrm i\log3\)
at zero. It is analytic and hence nonzero on a dense set.
Continuity determines both transforms everywhere, including
their masses. Uniqueness for every subsequential limit proves
convergence. For an escape the last assertion follows by
discarding any fixed initial segment and then using convergence
of \(Q_i\) and Cesàro averaging.

## How to dispense with the full period at fluctuation scale

The first-order tests do not imply Brownian convergence. We
give a sufficient interval bound valid regardless of the parity
word or the location of the interval.

**Theorem (translated intervals).** Write \(X=\max_{i\le T}x_i\)
and
\[
 P=2^T B_0^3(30X+1)^8 .
\]
Choose \(K\) uniformly from **any** \(N\) consecutive nonnegative
integers. If \(N\ge P^5\), then uniformly
\[
 \mathbb E E_T=m_T+o(\sqrt T),\qquad
 \operatorname{Var} E_T=Q_T^2 L_T/12+o(T).
\]
If \(\log N/(T+\log X)\to\infty\), the whole
[Brownian limit (2)](COLLATZ_BUDGET_BROWNIAN.md) holds on these
intervals. Neither bound involves the least common multiple of
all \(T\) denominators.

We include the details since matching finitely many moments
alone would not prove the normal limit. Compare the obstruction
to using only fixed-order independence in
[Pruss, 1998](https://web.williams.edu/Mathematics/sjmiller/public_html/342/studentHW/surveys/Pruss_BoundedNTuplewiseIIDCounterCLT.pdf).

Take \(u\) uniform on the real interval of length \(N\) beginning
at the same integer, and \(K=\lfloor u\rfloor\). Define
\[
 r_i=\{-\alpha_i u+e_i m_i\},\qquad \xi_i=r_i-1/2 .
\]
Each has integer period at most \(P\) dividing the full period
\(D_T\). Indeed \(\alpha_i=Q_i-Q_{i+1}\) and
\(Q_j=3^{k_j}F(B_j)/(2^j F(B_0))\) for the odd count \(k_j\).
A common denominator for the pair is
\(2^T(B_0^3-31^3)B_i^4B_{i+1}^4\).
The product of \(k\) phases or centered phases, repetitions
allowed, therefore has a period dividing \(D_T\) of size at
most \(P^k\). Averaging it on the translated interval changes
its full-period mean by \(O(P^k/N)\), by complete periods.
For a sum over \(l\) dates with uniformly bounded deterministic
coefficients the \(k\)-th moment consequently changes by
\(O_k(l^k P^k/N)\).

For \(N\ge P^5\) this gives a fourth moment bound \(O(l^2)\)
on every such sum by [the maximal estimate (5)](COLLATZ_BUDGET_BROWNIAN.md).
It also bounds the fourth moment of the maximum of partial
sums by \(O(T^2)\). Indeed pad to a power of two and decompose
each prefix into at most one dyadic interval of each size.
For length \(l\) the fourth norm of the largest such interval
sum is \(O((T/l)^{1/4}\sqrt l)\). Sum over dyadic lengths.
The sign argument and the error comparison
[(8)–(9)](COLLATZ_BUDGET_BROWNIAN.md) now apply on this interval.
For clarity, the sign argument bounds
\(\max_t|Q_tu-I_t-m_t|\) by one plus twice the maximum of the
unweighted partial sums. With this maximum \(O(R\sqrt T)\),
the nonlinear shifts cost at most
\(\min(1,C R\sqrt T e_i)\) plus an indicator of \(r_i\) within
\(C R\sqrt T e_i\) of an integer. In the unconditional integral
of each indicator the departure from uniform costs \(O(P/N)\).
Summed over all dates this adds only \(O(TP/N)\) to the earlier
\(O_R(T^{49/100})\) estimate. Consequently
\[
 \max_{t\le T}\left|(E_t-m_t)/Q_t-\sum_{i<t}a_i\xi_i\right|
                           =o_{\mathbb P}(\sqrt T).            \tag{9}
\]
After normalization the two maxima have bounded fourth moments,
so this comparison also holds in second norm. Transferring
the first two moments of the linear sums from the full period
proves the mean and variance conclusions.

Under the stronger hypothesis \(N/P^k\) dominates every power of
\(T\) for each fixed \(k\). Thus every fixed moment of each
fixed linear combination of the normalized partial sums agrees
asymptotically with its full-period counterpart. There the
[proof of the Brownian theorem](COLLATZ_BUDGET_BROWNIAN.md)
gives the Gaussian finite dimensional limits for the linear
sums and bounded moments of every fixed order by integration
of the martingale tails in (5). Hence moments converge to the
Gaussian ones, which determine the law. This proves the same
finite dimensional limits on the translated interval. The
fourth moment bounds on increments give tightness on the clock
\(L_t/L_T\) by interpolation as in the full-period proof.
Use (9) to finish. The gap between this sufficient width and
the first-order height criterion remains open in general.
