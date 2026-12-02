# Averaged correlations and short-window moments of quadratic values

Fix a negative discriminant \(d\) of primitive positive definite binary
quadratic forms. Write \(E_R\) for the positive integers represented by
a genus \(R\), and \(E_C\subseteq E_R\) for those represented by a class
\(C\). Put \(b_R=1_{E_R}\), extended by zero to nonpositive integers,
\(\rho=N_R(x)/x\), \(s=1/\rho\), and \(N=\lfloor x\rfloor\).
Unless specified otherwise, \(n\) is uniform on \([1,N]\cap\mathbb Z\).
Bernays gives \(\rho\sim b(d)/\sqrt{\log x}\) with \(b(d)>0\).
For a bounded half-open real interval \(I\), write \(Y_E(I)\) for the
count of \(E\) in \(n+sI\). The same scale \(s\) is used for the class
and its genus. [Heimrath, §§2–8](HEIMRATH_POISSON_QUADRATIC_FORMS.md)

## Upper bounds at every fixed order

For any fixed \(k\ge1\), distinct integers \(a_1,\ldots,a_k\),
\(\Delta=\prod_{i<j}|a_i-a_j|\), and an interval \(J\) of integers
of length \(X\), we have
\[
 \sum_{n\in J}\prod_{i=1}^{k} b_R(n+a_i)
 \ll_{k,d} \frac{X}{(\log X)^{k/2}}J_k(\Delta)+X^{1/20},
 \qquad J_k(m)=\prod_{p\mid m}(1+2k/p).
 \tag{1}
\]
The empty product is one. This is the actual-indicator part of the
[Gaussian window sieve](AVERAGED_GAUSSIAN_NORM_TRIPLES.md#a-uniform-upper-sieve-for-the-window)
with any fixed quadratic inert prime set. To see the required uniformity,
omit \(p\mid 2d\Delta\) and \(p\le 2k\). At each retained inert prime
representation requires even valuation, by reducing a nondegenerate
anisotropic form modulo \(p\) and repeatedly dividing the two coordinates
by \(p\). Hence forbid valuation one in each slot. This removes exactly
\(k(p-1)\) disjoint classes modulo \(p^2\), since the \(a_i\) are distinct
modulo \(p\). For a squarefree product \(r\) of such primes, CRT counts
the corresponding classes modulo \(r^2\) with error at most
\(k^{\omega(r)}r\), uniformly in all the shifts and the interval.

Apply the upper sieve with level \(D=X^{1/100}\), and prime cutoff
\(z=D^{1/u}\) for sufficiently large fixed \(u=u(k)\). The local
removed proportions are at most \(k/p\), so the sieve dimension
condition with exponent \(k\) holds by Mertens' product bound, also after
omitting any primes. The weighted remainder is bounded by
\(\sum_{r\le D}(3k)^{\omega(r)}r\ll_k D^2(\log D)^{O_k(1)}\), using
\(\sum_{r\le D}(3k)^{\omega(r)}\le D\prod_{p\le D}(1+(3k-1)/p)\).
The sieve main product is bounded by a constant times
\(\prod_{p\le z,\,\chi_d(p)=-1}(1-1/p)^kJ_k(\Delta)\). Indeed, at
retained primes the ratio of the two single-prime factors is
\(1+O_k(p^{-2})\), and a missing prime \(p>2k\) dividing \(\Delta\)
costs at most \((1-k/p)^{-1}\le1+2k/p\). The fixed quadratic character
is nonprincipal and has equally many \(1\) and \(-1\) reduced residue
classes. Mertens in those fixed progressions gives the factor
\((\log z)^{-k/2}\). The proof uses the upper sieve and Mertens in fixed
progressions. [Richert, Theorem 11.7](sources/richert-sieve-methods-1976.pdf)
· [Williams, Mertens in arithmetic progressions](sources/williams-mertens-ap-1974.pdf)

The mean of \(J_k(\Delta)\) is bounded over distinct tuples in a box of
side \(H\). In fact with \(M=\binom{k}{2}>0\) and
\(j(m)=\prod_{p\mid m}(1+2k/p)\), write
\(j(m)^M=\sum_{r\mid m}g(r)\) with \(g\) nonnegative, squarefree
multiplicative and \(g(p)\ll_k p^{-1}\). Then
\(\sum_{m\le H}j(m)^M\le H\prod_p(1+g(p)/p)\ll_k H\).
Apply Hölder to \(J_k(\Delta)\le\prod_{i<j}j(|a_i-a_j|)\). For each
pair there are at most \(2H^{k-1}\) tuples for any given nonzero absolute
difference. This gives a total \(O_k(H^k)\). The argument also allows
one fixed coordinate and \(k-1\) free coordinates in a box of side
\(O(H)\) and within \(O(H)\) of the fixed one, giving \(O_k(H^{k-1})\):
a fixed-free pair has at most two choices for a given absolute difference
and a free-free pair is counted as before. The cases \(k=1\) or no free
slots follow directly.

It follows from (1) that, on each fixed bounded interval of rescaled
offsets, \(Y_{E_R}\) has bounded ordinary and factorial moments of every
fixed order. The same holds for \(Y_{E_C}\) by containment. The bound also
holds for counts to the right of a uniformly chosen member of \(E_R\cap
[1,x]\) or \(E_C\cap[1,x]\): include the anchor offset zero in (1), use
the fixed-coordinate mean above and divide by \(N_R(x)\) or \(N_C(x)\).
In both cases \(H=O(\sqrt{\log x})\), and the remainder from (1) tends
to zero after averaging. The argument for (1) also applies to the
quadratic integral-ideal norm indicator, or to any subset of the
integers with even valuations on the tested inert prime set. For
another prime set it gives the corresponding exponent whenever the
fixed-set Mertens product has a power of \(\log z\) with a bounded ratio.

## Class–genus moment transfer

Let \(I_1,\ldots,I_m\) be fixed bounded intervals and let \(F\) be any
fixed polynomial in their counts. For any admissible Bernays exponent
\(\theta>0\) and every fixed \(0<\varepsilon<\theta\),
\[
 \mathbb E F\big(Y_{E_R}(I_i):i\le m\big)
 -\mathbb E F\big(Y_{E_C}(I_i):i\le m\big)
 =O_{d,F,I,\varepsilon}\big((\log x)^{-\theta+\varepsilon}\big).
 \tag{2}
\]
By Bernays, the class-genus difference up to \(2x\) has size
\(O_d(x(\log x)^{-1/2-\theta})\). A point of the difference lies in a
window at only \(O_I(s+1)\) starting integers. The probability of any
count disagreement is therefore \(O_{d,I}((\log x)^{-\theta})\).
On that event the absolute polynomial difference is bounded by a
constant times \((1+Y_{E_R}(I))^{\deg F}\) for a containing interval
\(I\). Apply Hölder with any fixed exponent \(q>\theta/\varepsilon\)
and the upper bounds just proved. This proves (2) independently of
the existence of any limit. In particular every genus factorial-moment
limit transfers to each class. Conversely, for a fixed family of
intervals, any class limit of the moments gives the corresponding genus
limit. For both sets, a distributional limit also gives convergence of
every fixed mixed moment, by the higher moment bounds and uniform
integrability. The small disagreement probability by itself gives
the distribution comparison.

For nonnegative offsets, the estimate also holds under the law of a
uniformly chosen represented integer. Sample \(n\) uniformly on
\([1,N]\) and sum over integer offsets \(1\le j\le s\), evaluating
the anchored count only when \(n+j\) is represented. A mismatch
among anchors or in any attached interval then requires an exceptional
point in one containing window about \(n\). Each eligible anchor occurs
\(\lfloor s\rfloor\) times apart from \(O_I(s)\) endpoints, so the
conversion to represented-integer sampling costs the bounded ratio
\(N/(\lfloor s\rfloor N_R(x))\). The sum of absolute polynomial
differences is bounded by \(O_{F,I}((1+Y_{E_R}(I'))^{1+\deg F})\) on
the mismatch event for a fixed enlarged interval \(I'\). Endpoint
anchors contribute \(O_{F,I}(s^{1+\deg F}/N_R(x))\) after normalization,
using the deterministic window count bound. Changing the normalizing
denominator from \(N_R(x)\) to \(N_C(x)\) costs \(O((\log x)^{-\theta})\)
by Bernays and the bounded moments under the anchored law. This gives
the same estimate (2) for the anchored counts.

## Singular-series averages with fixed anchors

Use Heimrath's normalized singular series \(\mathfrak S_R(A)\) for a
set of distinct shifts, with \(\mathfrak S_R(\varnothing)=1\). Fix a finite
set \(A\) of integer anchors (possibly empty) and fixed bounded intervals
\(I_1,\ldots,I_m\) of positive length. As \(H\to\infty\),
\[
 \sum_{\substack{h_i\in H I_i\cap\mathbb Z\\ A,h_1,\ldots,h_m\;\mathrm{distinct}}}
 \mathfrak S_R(A\cup\{h_1,\ldots,h_m\})
 =\mathfrak S_R(A)H^m\prod_i |I_i|
 +O_{d,A,I}\!\left(\frac{H^m}{\log H\log\log H}\right).
 \tag{3}
\]
The statement for \(m=0\) is exact. The fixed-anchor marginal identity
is the following strengthening of the complete-period calculation in
Heimrath's Lemma 7.1. On a finite cyclic group with normalized counting
measure and allowed set \(T\) of positive measure \(\delta\), put
\(u=1_T/\delta\). Then averaging over the independent free shifts gives
\[
 \mathbb E_{h_1,\ldots,h_m}\mathbb E_v
 \prod_{a\in A}u(v+a)\prod_{i=1}^{m}u(v+h_i)
 = \mathbb E_v\prod_{a\in A}u(v+a).
 \tag{4}
\]
With at least one centered free slot \(u(v+h_i)-1\), the corresponding
average is exactly zero. The same statements hold after CRT over
several prime powers. They concern the local model averaged over complete
shift periods. They give no estimate for the actual indicator with free
shifts at the arithmetic window scale.

Here are the tail and boundary estimates for (3). Write \(k=|A|+m\),
\(Y=c\log H\) for fixed \(0<c<1/10\), and choose \(\alpha_p\) minimally
with \(p^{\alpha_p}\ge (\log H)^4\) for each \(p\le Y\). For large \(H\),
\(Y\) includes the exceptional primes dividing \(2d\). The period
\(Q=\prod_{p\le Y}p^{\alpha_p}\) satisfies \(\log Q\le
\pi(Y)\log((\log H)^4)+\sum_{p\le Y}\log p\), so \(Q\le H^{5c+o(1)}\).
Write \(\Phi\) for the normalized truncated product at these prime
powers, defined even on the diagonals. At odd inert primes the factors
are bounded by \((1+1/p)^{k-1}\), and exceptional prime factors are
bounded in terms of \(d,k\). Thus \(\|\Phi\|_\infty\ll_{d,k}
(\log\log H)^{k-1}\). The same bound holds for every hybrid product
with the exact local factors at some of these primes. Local truncation
changes each factor by \(O_{d,k}(p^{-\alpha_p})\), by the truncation
estimate of §§5–6 and the positive singleton densities. Telescoping gives
uniform error \(O_{d,k}((\log\log H)^{k-1}\pi(Y)/(\log H)^4)\) for
the entire product over \(p\le Y\). This is smaller than the relative
error in (3).

On distinct tuples let \(\Delta\) be the product of all absolute pair
differences, including the anchors. By the local estimates at good inert
primes, the difference between the tail product and one is bounded by a
constant times
\[
 \sum_{p>Y}p^{-2}+\sum_{\substack{p>Y\\p\mid\Delta}}p^{-1}.
 \tag{5}
\]
Indeed this sum is uniformly \(O_{k,I}(1/\log\log H)\), using the bound
\(\omega(\Delta)\ll_k \log H/\log\log H\) for \(\Delta\ll_{A,I}H^{\binom k2}\).
The tail is therefore bounded, so the replacement of the small-prime
product by \(\Phi\) also works after multiplication by the tail.

The first sum in (5) is \(O(1/(Y\log Y))\) by the prime number theorem
and partial summation. To average the second against \(\Phi\), fix the
entire residue vector mod \(Q\). For each pair with at least one free
coordinate and each \(p>Y\), the conditional collision proportion in
the full box is \(O_I(1/p+Q/H)\): fix the other coordinate, then count
the relevant residue modulo \(p\) in a progression of step \(Q\) and
length \(\asymp H/Q\), with \(p\nmid Q\). This is an upper bound after
restricting to distinct tuples too. Fixed-fixed pairs make no contribution
for sufficiently large \(H\). On distinct tuples only \(p\ll_{A,I}H\)
can divide a difference. The conditional mean of (5) is thus
\(O_{A,I,k}(1/(Y\log Y)+(Q/H)\log\log H)\). It is crucial here that
the nonnegative weight \(\Phi\) is constant on the residue vector, so
the mean incurs its average size and no supremum loss.

Each residue vector occurs in the full box with relative error
\(O_I(Q/H)\) from the common main count \(H^m\prod_i|I_i|/Q^m\).
The complete residue mean of \(\Phi\) is the truncated anchor product
by (4). This product is \(\mathfrak S_R(A)+O_{d,A}(1/(Y\log Y))\):
the truncation error is as above, and all tail primes avoid the fixed
anchor differences. Thus the sum of \(\Phi\) is \(O_{d,A,I}(H^m)\).
The diagonals and anchor coincidences cost \(O_{d,A,I}(H^{m-1}\|\Phi\|_\infty)\).
Combine these bounds with (5) to obtain (3), including when
\(\mathfrak S_R(A)=0\).

Taking equal intervals and no anchors improves the error in Heimrath's
Theorem 7.3. In the Gaussian case, Freiberg, Kurlberg and Rosenzweig's
Proposition 1.3 gives a stronger error for a bounded convex region with
no anchor or with the single anchor zero. Positivity and approximation by
finite disjoint boxes extend the limiting mean in (3) to any bounded
region with boundary of Lebesgue measure zero, with \(o(H^m)\) error.
[Freiberg–Kurlberg–Rosenzweig, Proposition 1.3 and §6](sources/freiberg-kurlberg-rosenzweig-1701.01157v1.pdf)

## The signed condition at a prescribed order

Fix pairwise disjoint bounded half-open intervals \(I_i\) and nonnegative
integers \(r_i\), with \(k=\sum_i r_i\). For \(B_i=sI_i\cap\mathbb Z\),
let \(\mathcal B\) be the ordered choices of \(r_i\) distinct shifts in
each \(B_i\). With \(\rho_k(\mathbf h;x)\) defined using \(1/x\) as in
Heimrath, the exact mixed factorial identity is
\[
 \mathbb E\prod_i (Y_{E_R}(I_i))_{r_i}
  = \frac{x}{N}\sum_{\mathbf h\in\mathcal B}\rho_k(\mathbf h;x).
 \tag{6}
\]
By (3) and \(s\rho=1\), the necessary and sufficient arithmetic
condition for this mixed factorial moment to tend to
\(\prod_i |I_i|^{r_i}\) is the single signed estimate
\[
 \sum_{\mathbf h\in\mathcal B}
 \big(\rho_k(\mathbf h;x)-\rho^k\mathfrak S_R(\mathbf h)\big)=o(1).
 \tag{7}
\]
For one interval \((0,\tau]\), this condition uses just that box.
For \(H=\lfloor\tau s\rfloor\), translation of the first shift to zero,
with total error \(O_k(H^{k+1}/x)\) from the starting-point endpoints,
replaces (7) by the single sum over \(0<u_2<\cdots<u_k<H\) weighted by
\(k!(H-u_k)\). Here \(u_1=0\), and the singular series is invariant under
translation of all shifts. A bounded target order requires only the
corresponding signed average. For the variance at scale \(\tau\), order
one holds by Bernays and endpoint translation, so (7) at order two is
equivalent to variance tending to \(\tau\).

If the variance conclusion holds for every fixed positive length, all
mixed factorial limits of total order two follow. For disjoint intervals
\((a,b]\) and \((c,d]\) with \(b\le c\), twice their count product equals
the difference of the second falling factorials of the counts in
\((a,d]\) and \((b,d]\), minus the corresponding difference for
\((a,c]\) and \((b,c]\). The one-interval second factorial limits give
the mixed limit \((b-a)(d-c)\). Translating an interval endpoint in the
scaled coordinate shifts the starting sample by \(O(s)\), with total
moment error \(O(s^3/x)\) at order two, and rounding at most a bounded
number of shifts contributes \(o(1)\) by (1) and the collision-product
mean with one slot fixed.

There is a constant-centered form of the same criterion, without a
local comparison model. Put \(\xi(m)=b_R(m)-\rho\). Write
\(F_{\mathbf q}=\mathbb E\prod_i (Y_{E_R}(I_i))_{q_i}\), and let
\(C_{\mathbf r}\) be the sum over \(\mathcal B\) of the expectation of
\(\prod_{h\in\mathbf h}\xi(n+h)\). Then
\[
 C_{\mathbf r}=\sum_{\mathbf q\le\mathbf r}
 \prod_i\left[\binom{r_i}{q_i}(-\rho)^{r_i-q_i}
                   (|B_i|-q_i)_{r_i-q_i}\right] F_{\mathbf q}.
 \tag{8}
\]
For a selected set of \(q_i\) actual slots, filling the remaining
constant slots counts exactly \((|B_i|-q_i)_{r_i-q_i}\) choices.
This proves (8). Its inverse is obtained by expanding \(b_R=\xi+\rho\).
Once the lower mixed factorial limits at the same intervals are known,
\(C_{\mathbf r}=o(1)\) is equivalent to the desired order-\(k\) limit,
by binomial cancellation and \(\rho|B_i|\to |I_i|\). In the Gaussian
case one can instead use the nonnegative Hankel comparison model, whose
mixed insertions are treated in the
[Gaussian centered reduction](AVERAGED_GAUSSIAN_NORM_TRIPLES.md).
At order three that reduction leaves the signed all-centered triangular sum
in its equation (1). The local identity (4) has no arithmetic error term
that could bound this sum.

For any one genus, the open arithmetic condition for fixed order \(k\)
and fixed box is (7), equivalently (8) once the lower orders are known.
The weakest single-window condition for the third moment at a specified
\(\tau\) is the signed span-weighted estimate at order three. Neither
the fixed-shift third asymptotic nor an absolute average is needed. The
same arithmetic conditions apply to class moment limits by (2).

## Joint Poisson laws, point processes and gaps

Even without signed correlation asymptotics, the genus and class point
processes at this scale are tight, have the same subsequential limits,
and each such limit is simple, stationary and of intensity one. To see
tightness, use the uniform first count bounds and Markov on a countable
compact exhaustion, with summable probability tolerances. The resulting
sets of point measures with bounded counts on each compact are relatively
compact in the vague topology by diagonal extraction. The class–genus
coupling on each compact gives the same subsequential limits. For a fixed
compact interval cover it by \(O(1/\eta)\) overlapping open intervals of
length \(O(\eta)\). The upper bound at order two gives limsup probability
\(O_d(\eta^2)\) of two sites in each interval. For the limiting measure the
event of having two points, counted with multiplicity, in one open interval
is open in the vague topology. By the union bound and Portmanteau the limit
has probability \(O_d(\eta)\) of any multiple point in the compact. Let
\(\eta\downarrow0\) and exhaust \(\mathbb R\). For stationarity, translate
the starting integer by the nearest integer to the desired translation
times \(s\). The sampling law changes by \(O(s/x)\) in total variation.
The remaining coordinate shift is \(O(1/s)\), with vanishing effect on
compactly supported continuous tests by uniform continuity and the bounded
expected compact counts. Finally the expectations against such tests tend
to their Lebesgue integrals by the first moment and approximation by step
functions. The second moment bound gives uniform integrability, so this
intensity passes to each limit.

If (7) holds in all orders for a fixed family of disjoint intervals,
the vector of counts tends to independent Poisson variables of means
\(|I_i|\). The upper bounds imply tightness and transfer all moments to
subsequential limits. For such a limit \(V\) and \(z_i\ge0\), the binomial
theorem and monotone convergence give
\(\mathbb E\prod_i(1+z_i)^{V_i}=\exp(\sum_i |I_i|z_i)\), which identifies
its law. Conversely the joint distributional limit gives (7) by uniform
integrability. Assertion (7) for all these boxes gives convergence of
\(\sum_{a\in E_R}\delta_{(a-n)/s}\) to the unit-rate Poisson point process
on \(\mathbb R\) in the vague topology. Indeed the count laws determine
the Laplace functional on disjoint-interval step functions. For continuous
nonnegative compactly supported test functions, uniform step approximation
extends the convergence since the expected count of a containing compact
interval is bounded by the first moment estimate. The class process has the
same limit by the local coupling, and its mixed moments agree in the sense
of (2). Heimrath's \(U(k)\) for all \(k\) suffices for (7): shift a fixed
box of offsets into the positive range, incurring \(O(s^{k+1}/x)\) summed
endpoint error. [Freiberg–Kurlberg–Rosenzweig, Theorem 1.2 and §4](sources/freiberg-kurlberg-rosenzweig-1701.01157v1.pdf)

For the law with a uniformly chosen represented integer \(a\le x\),
use the single anchor zero in (3). The analogue of (7) for mixed counts
in bounded intervals to its right is
\[
 \sum_{\mathbf h\in\mathcal B}
 \big(\rho_{k+1}(\{0\}\cup\mathbf h;x)
       -\rho^{k+1}\mathfrak S_R(\{0\}\cup\mathbf h)\big)=o(\rho).
 \tag{9}
\]
Take all free shifts positive. Division by \(\rho=N_R(x)/x\) gives the
anchored factorial identity. The upper bounds at anchored offsets again
give uniform integrability. This proves the equivalence between (9) in
all orders and independent Poisson counts on each fixed family, and
gives the Poisson process on \((0,\infty)\) for all such families. In
particular the first \(r\) consecutive gaps divided by \(s\), for a
uniformly chosen represented starting value \(a\le x\), converge to
independent unit exponentials for every fixed \(r\). For fixed \(T\),
the ordered first \(r\) points can be read from counts on subintervals
of \((0,T]\). The limit has no atoms at endpoints, and the probability of
fewer than \(r\) points up to \(T\) can then be made arbitrarily small
as \(T\to\infty\). All-orders \(U(k)\) also suffices for (9), by shifting
the tuple including the anchor by one and dividing its endpoint error
by \(\rho\). The anchored class-genus comparison proves the class
version on the same scale. In the Gaussian case, the gap implication
with an averaged anchored hypothesis is already in Freiberg, Kurlberg
and Rosenzweig's Theorem 1.2(a).

For the first gap alone, a weaker input suffices. If the probability
\(V_x(t)\) that \((n,n+ts]\) is empty tends to \(e^{-t}\) for each
\(t>0\), the normalized first-gap tail at a uniformly chosen represented
integer tends to \(e^{-t}\), with no separate anchored correlation
hypothesis. To verify this, let \(g_a\) be the gap immediately following a
represented value \(a\). For integers \(j\le h\), consider
\(V_x(j/s)-V_x(h/s)\). Each full gap of length \(g\) contributes
\((g-j)_+-(g-h)_+=\sum_{v=j}^{h-1}1_{g>v}\) to the numerator, because
an integer start in that gap has an empty interval of length \(v\) just
when its distance to the next value exceeds \(v\). The initial incomplete
gap and the truncation of the final gap contribute at most \(2(h-j)\)
in total error when using all gaps anchored at represented values up to
\(x\). Divide by \((h-j)N_R(x)/N\) with \(j=\lfloor ts\rfloor\),
\(h=\lfloor(t+\varepsilon)s\rfloor\), and use monotonicity of the
normalized gap tail. It bounds the limiting lower tail value at \(t\)
from below by \((e^{-t}-e^{-t-\varepsilon})/\varepsilon\). Using
\((t-\varepsilon,t)\) bounds the limiting upper value from above. Let
\(\varepsilon\downarrow0\). The class argument is identical with
\(N_C(x)/N_R(x)\to1\), and the void limit transfers by coupling.
