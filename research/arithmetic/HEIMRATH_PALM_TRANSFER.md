# From integer-start counts to represented-start gaps

Let \(E=\{e_1<e_2<\cdots\}\subset\mathbb N\) be the value set of a fixed
class or genus of primitive positive definite binary quadratic forms of
negative discriminant \(d\). Put \(N_E(x)=\#(E\cap[1,x])\), \(N=\lfloor x\rfloor\)
and \(s=s_x\), where \(sN_E(x)/N\to1\). Thus \(s\asymp_d\sqrt{\log x}\) by
Bernays, and one may use the common genus scale for its classes. Let
\(\mathbb E_x\) average over the integers \(1\le n\le N\) and \(\mathbb E_x^0\)
over the represented integers \(e_j\le N\). For integer \(H\ge0\), set
\(Y_u(H)=\#(E\cap(u,u+H])\). In probability terminology, sampling relative
to a represented value gives the empirical Palm law. The Bernays asymptotic
also gives \(e_{N_E(x)+1}/x\to1\), by comparing the counts up to \(x\) and
\((1+\epsilon)x\) for each \(\epsilon>0\).
[Bernays inputs](HEIMRATH_POISSON_QUADRATIC_FORMS.md#bernays-counting-and-the-classgenus-comparison)

## The finite difference in window length

For every function \(f:\mathbb Z_{\ge0}\to\mathbb R\) of at most polynomial
growth, write \(\Delta f(z)=f(z+1)-f(z)\) and let
\(M_f(H)=1+\max_{0\le z\le H+1}|f(z)|\). Then
\[
 \mathbb E_x f(Y_n(H+1))-\mathbb E_x f(Y_n(H))
  =\frac{N_E(x)}{N}\mathbb E_x^0\Delta f(Y_{e_j}(H))
    +O(M_f(H)/N).                                             \tag{P.1}
\]
Indeed \(Y_n(H+1)=Y_{n+1}(H)+1_E(n+1)\). Subtraction at start \(n+1\)
gives the derivative term. Shifting the averaging interval by one in
both sums changes only the initial and final terms. This proves (P.1)
without imposing any condition on the signs or coincidences of
correlations.

For each fixed nonnegative integer \(k\), the following limits for all
fixed \(\lambda>0\) are equivalent:
\[
 \mathbb E_x(Y_n(\lfloor\lambda s\rfloor))_{k+1}\longrightarrow\lambda^{k+1},
 \qquad
 \mathbb E_x^0(Y_{e_j}(\lfloor\lambda s\rfloor))_k\longrightarrow\lambda^k.
                                                               \tag{P.2}
\]
Here \((z)_k=z(z-1)\cdots(z-k+1)\) and \((z)_0=1\). Apply (P.1) to
\(f(z)=(z)_{k+1}\), for which \(\Delta f=(k+1)(z)_k\). Summing at most
\(O(s)\) consecutive steps with \(H=O(s)\) costs \(O_k(s^{k+2}/N)=o(1)\)
in total error. The represented-start expectations are nondecreasing
in \(H\). If the first limit in (P.2) holds, its finite differences over
\([\lambda-\epsilon,\lambda]\) and \([\lambda,\lambda+\epsilon]\) bound
the liminf and limsup of the second, after division by
\((k+1)\epsilon\) and use of \(sN_E(x)/N\to1\). Let
\(0<\epsilon<\lambda\) tend to zero to obtain \(\lambda^k\).
Conversely, sum (P.1) from \(H=0\) to \(\lfloor\lambda s\rfloor-1\).
The nondecreasing summands converge pointwise in \(H/s\) and are bounded
by their value at a fixed larger length, which converges by hypothesis.
The resulting limit is \((k+1)\int_0^\lambda t^k\,dt=\lambda^{k+1}\).

Consequently, a proof of the unanchored third factorial limit at every
fixed length would also give the anchored second factorial limit in a
single future window, with the converse available. Under the existing
pair inputs, the unanchored second factorial limit already gives
\(\mathbb E_x^0 Y_{e_j}(\lfloor\lambda s\rfloor)\to\lambda\) for every
fixed length and every fixed class or genus. With this first moment, the
represented-start second factorial limit is equivalent to variance
tending to \(\lambda\), by \({\rm Var}(Y)=\mathbb E(Y)_2+\mathbb E Y-
(\mathbb E Y)^2\). No pointwise estimate at a
new anchored tuple is required for either implication. For genera the
anchored CRT average identifies the local main term in (P.2), so the
unanchored one-box signed error at order \(k+1\) and the one-box anchored
signed error at that order are equivalent when imposed at every length.
[Pair results](HEIMRATH_CORRELATION_BRIDGES.md) · [Anchored correlation formula (9)](HEIMRATH_POISSON_MOMENTS.md#joint-poisson-laws-point-processes-and-gaps)

The integer-start one-window law \(Y_n(\lfloor\lambda s\rfloor)
\Rightarrow\operatorname{Pois}(\lambda)\) for every fixed \(\lambda>0\)
is equivalent to the corresponding represented-start one-window law.
To prove the forward implication without additional moment estimates,
take \(f(z)=(z-m)_+\) in (P.1). Its increment is \(1_{z\ge m}\).
Bernays gives convergence of the unanchored means to \(\lambda\), so
convergence in law to \(\operatorname{Pois}(\lambda)\) also gives uniform
integrability at first order. The limiting expectation of \(f\) is
\(v_m(\lambda)=\mathbb E(\operatorname{Pois}(\lambda)-m)_+\).
Differentiating its Poisson series gives
\(v_m'(\lambda)=\Pr(\operatorname{Pois}(\lambda)\ge m)\).
Use the same monotone difference quotients to obtain these tails for
the anchored count. For the reverse implication sum (P.1) at consecutive
lengths from zero. The tail indicators are bounded, so the unanchored
expectation tends to \(v_m(\lambda)\). Differences between the consecutive
values for \(m\) recover all unanchored tails.

For each fixed \(r\ge1\), the event
\((e_{j+r}-e_j)/s>\lambda\) is exactly the event
\(Y_{e_j}(\lfloor\lambda s\rfloor)<r\). The one-window laws therefore
give each \(r\)-th following-neighbor distance the limiting
\(\operatorname{Gamma}(r,1)\) distribution, with shape \(r\) and rate \(1\).
This derives the first-gap law in particular from the void law by the
same finite difference using \(m=1\) and the first moment.

## Gap bounds from positive occupancy and pair variance

For sums of two squares, fix \(r\ge1\) and \(\lambda>0\). The established
integer-start positive proportion of windows containing at least \(r+1\)
values implies a positive lower bound for the represented-start
probability of at least \(r\) following values within \(\lambda s\).
Indeed \(f(z)=(z-r)_+\) is at least \(1\) for \(z\ge r+1\), and its
increments in (P.1) are anchored indicators \(1_{Y_{e_j}(H)\ge r}\).
Sum (P.1) from zero to \(\lfloor\lambda s\rfloor-1\), and bound all
increments by the final anchored probability. The resulting bound is
\(\mathbb E_x f(Y_n(\lfloor\lambda s\rfloor))\le (\lambda+o(1))
\Pr_x^0(Y_{e_j}(\lfloor\lambda s\rfloor)\ge r)+o(1)\). This proves
positive liminf for the anchored probability and thus also for the
probability that the \(r\)-th following-neighbor distance is at most
\(\lambda s\).
[Gaussian positive occupancy](HEIMRATH_CORRELATION_BRIDGES.md#positive-occupancy-at-each-fixed-order-for-sums-of-two-squares)

Suppose the first two integer-start factorial moments have their
Poisson limits at all fixed lengths, as in the existing result under
the pair inputs. For any fixed \(r\ge1\) and \(t\ge4r\),
\[
 \limsup_{x\to\infty}\Pr_x^0\big((e_{j+r}-e_j)/s>t\big)
    \le \frac{16r}{t^2}.                                       \tag{P.5}
\]
For (P.1) take \(f(z)=(r-z)_+\), with \(\Delta f(z)=-1_{z<r}\).
Summing (P.1) from length \(\lfloor ts/2\rfloor\) to
\(\lfloor ts\rfloor\) and using monotonicity of the anchored tail gives
\[
 \limsup_x\Pr_x^0(Y_{e_j}(\lfloor ts\rfloor)<r)
   \le \frac{2r}{t}\limsup_x\Pr_x(Y_n(\lfloor ts/2\rfloor)<r).
\]
The two unanchored moments give mean and variance tending to \(t/2\).
Chebyshev bounds the last probability in limsup by
\((t/2)/(t/2-r+1)^2\le8/t\). The large fixed-length tail (P.5) gives
finite moments of every order less than two for any subsequential
limit of the normalized distance. This assertion concerns limits at
each fixed \(t\). Uniform integrability of the empirical powers at those
orders would require control of the tails as \(t\) grows with \(x\).
[Pair variance for genera and classes](HEIMRATH_CORRELATION_BRIDGES.md)

## Joint Palm convergence and its converse

Let \(\Xi_{x,u}=\sum_{a\in E}\delta_{(a-u)/s}\) and write
\(\theta_t\xi(A)=\xi(A+t)\). For every bounded measurable \(F\) of a
locally finite point measure,
\[
 \mathbb E_x \sum_{t\in\Xi_{x,n}\cap(0,1]}F(\theta_t\Xi_{x,n})
  =\frac{\lfloor s\rfloor N_E(x)}{N}\mathbb E_x^0 F(\Xi_{x,e_j})
    +O(\|F\|_\infty s^2/N).                                 \tag{P.3}
\]
Count the pairs \((n,a)\) with \(n<a\le n+\lfloor s\rfloor\). Each
anchor in the interior receives exactly \(\lfloor s\rfloor\) starts.
There are at most \(O(s)\) possible anchors among integers in the two
endpoint strips. When \(F\) is bounded continuous in the vague topology,
the sum on the left is continuous at simple configurations with no atom
at 0 or 1. The points in \((0,1]\) converge individually there and translation
is jointly continuous for the vague topology. If \(\Xi_{x,n}\Rightarrow\Pi\),
the unit-rate Poisson process on \(\mathbb R\), the boundedness of \(F\) and
the convergence of the first moments of \(\Xi_{x,n}(0,1]\) to 1 give
uniform integrability of the sum. By Mecke–Slivnyak its expectation for
\(\Pi\) is \(\mathbb E F(\Pi+\delta_0)\). Thus the empirical Palm process
converges to \(\Pi+\delta_0\). This gives jointly independent unit exponential
limits for any fixed finite vector of successive gaps around a uniformly
chosen represented value. With the unconditional upper moment bounds,
distributional convergence also gives all fixed mixed anchored factorial
moments and hence the anchored signed estimates in (9). Full unanchored
point-process convergence suffices for these conclusions.
[Last–Penrose, Theorems 4.1 and 9.4](https://stoch.math.kit.edu/img/Last/lastpenrose2017.pdf)
· [Upper moment bounds](HEIMRATH_POISSON_MOMENTS.md#upper-bounds-at-every-fixed-order)

For the converse, suppose that, for every fixed \(r\), the first \(r\)
successive forward gaps of a uniformly chosen represented value, divided
by \(s\), converge jointly to independent unit exponentials. Shifting
the represented starting index by a fixed number changes the empirical
law by \(O_r(1/N_E(x))\), so the same holds for any fixed finite consecutive
block including backward gaps. Simultaneous convergence for finitely
many signed cumulative gaps gives \(\Xi_{x,e_j}\Rightarrow\Pi+\delta_0\).
For example, to test on a fixed compact, restrict to the first \(r\)
points on each side and then let \(r\to\infty\). The probability that an
excluded point could lie in that compact tends to zero by the gamma laws
of the limiting \(r\)-th neighbor distances. The process converges jointly
with the next gap divided by \(s\).

Write \(g_j=e_{j+1}-e_j\). The intervals \([e_j,e_{j+1})\) partition all
sufficiently large integer starts, so
\[
 \mathbb E_x F(\Xi_{x,n})
  =\frac{sN_E(x)}{N}\mathbb E_x^0\left[
      \frac1s\sum_{v=0}^{g_j-1}F(\theta_{v/s}\Xi_{x,e_j})\right]+o(1)
                                                               \tag{P.4}
\]
for every bounded continuous \(F\). The boundary error is bounded by
\(O(\|F\|_\infty(e_1+e_{N_E(x)+1}-N)/N)=o(1)\) by Bernays. The mean of
\(g_j/s\) under \(\mathbb E_x^0\) tends to 1 by the same telescoping sum.
Since \(g_j/s\Rightarrow\operatorname{Exp}(1)\), this implies uniform
integrability of the gaps. The sum in (P.4) is the integral from 0 to
\(g_j/s\) with \(v=\lfloor su\rfloor\). Joint continuity of translation
and boundedness give convergence of these integrals for each converging
pair of configurations and gaps, and uniform integrability passes them
to expectations. The limit in (P.4) is the law of \(\Pi\): the
Mecke formula over the unique Poisson point at or immediately left of
zero yields the same integral from 0 to the next Palm gap of
\(\Pi+\delta_0\). Thus joint consecutive gap laws of all fixed orders
also suffice for full unanchored process convergence. The argument
works with Bernays and this assumed gap convergence, with no gap-power
estimate needed for uniform integrability at first order.

Fu–Sanchez, Lemma 11, gives the forward Palm implication for sequences
of exactly stationary simple point processes with converging intensities.
Equation (P.3) handles the finite integer sampling and its boundary
instead of assuming stationarity before the limit. The earlier Gaussian
argument in Freiberg–Kurlberg–Rosenzweig, Theorem 1.2 and §4, proves joint
gaps from averaged anchored correlations. These are comparison statements
for the finite-sample and finite-order formulas here.
[Fu–Sanchez v1, Lemma 11](https://arxiv.org/pdf/2610.17277v1)
· [Freiberg–Kurlberg–Rosenzweig v1, Theorem 1.2 and §4](https://arxiv.org/pdf/1701.01157v1)

## Why one-window laws leave the joint question

There is a stationary simple process on \(\mathbb R\) with Poisson counts
of mean \(|I|\) in every bounded interval \(I\), but with dependent
consecutive gaps under the represented-point law. The construction below
concerns point processes with these given marginals.

Let \(u,v\) be bounded linearly independent functions on \((0,\infty)\)
of mean zero in the exponential law. For example, take the centered
indicators of \((0,1)\) and \((1,2)\). For sufficiently small nonzero
\(\epsilon\), define an adjacent pair density
\[
 e^{-a-b}\big(1+\epsilon[u(a)v(b)-v(a)u(b)]\big),\qquad a,b>0.
\]
Both marginals are unit exponentials by the zero means. The sum is
\(\operatorname{Gamma}(2,1)\) because the perturbation cancels along
every positive line \(a+b=c\) by antisymmetry. The pair is dependent.
Use independent copies in disjoint consecutive pairs of a doubly
infinite gap sequence, and randomize the parity of the pairing uniformly.
The law of the gap sequence is invariant under index translations.
Every sum of \(r\) consecutive gaps has law \(\operatorname{Gamma}(r,1)\):
conditional on parity it is an independent sum of whole pairs and any
single gaps left over at the two ends. An adjacent pair, conditional on
having opposite pairing blocks, has product density, and conditional on
being one whole pair has the displayed density. Averaging the two
replaces \(\epsilon\) by \(\epsilon/2\), retaining dependence.

Let \(Q\) be the law of the resulting configuration \(\xi\) with its
index-zero point at the origin and positive neighbor at distance \(G_0\).
Its points tend to both infinities by the law of large numbers for the
independent pair sums. Set \(P(F)=\mathbb E_Q\int_0^{G_0}F(\theta_u\xi)du\),
a probability since \(\mathbb E_QG_0=1\). For \(t>0\), the change of
this integral under translation by \(t\) is the integral over
\([G_0,G_0+t]\) minus the integral over \([0,t]\). Their expectations
agree by index-stationarity, so \(P\) is stationary. Moreover \(Q\) is
its Palm law. To see the normalized Campbell identity, consider the
sum over points in \((0,T]\) under \(P\), and write its \(j\)-th summand
as an integral over the original gap cell \([0,G_0]\). Recenter the
configuration at its \(j\)-th point \(a_j\) and put \(w=u-a_j\).
By index-stationarity the recentered configuration has law \(Q\).
The integration ranges in the recentered configurations become the cells
\([a_{-j},a_{1-j}]\) and the condition on the point is \(-w\in(0,T]\).
The cells tile the real line up to their endpoints, so the result is
\(T\mathbb E_Q F\), as claimed.

For \(r\ge1\), write \(S_r=G_0+\cdots+G_{r-1}\). Under \(P\), the
probability of at least \(r\) points in \((0,t]\) is
\[
 \mathbb E_Q\!\int_0^{G_0}1_{S_r-u\le t}\,du
   =\mathbb E_Q[(t-(S_r-G_0))_+-(t-S_r)_+].
\]
The distributions on the right are the same as for the independent
unit exponential gaps, including the zero sum when \(r=1\).
Hence this probability is the \(\operatorname{Pois}(t)\) tail.
Stationarity gives the assertion for each interval. The dependent
Palm gaps prove that the process is not Poisson. Accordingly the
one-window count goals and the independent joint gap goals require
distinct assertions even for stationary simple processes of intensity one.

## A criterion using voids in finite unions

For a fixed genus or class, there is full unanchored Poisson process
convergence if and only if
\[
 \Pr\big(\Xi_{x,n}(U)=0\big)\longrightarrow e^{-|U|}
 \tag{P.6}
\]
for every finite union \(U\) of bounded half-open intervals with rational
endpoints. Necessity follows from process convergence and the absence of
Poisson points at fixed endpoints. For sufficiency, take any subsequential
limit of the unconditionally tight processes. It is simple and has
Lebesgue intensity, so the endpoint events have probability zero and
the void limits pass to it. On a given finite rational partition,
inclusion-exclusion gives the joint law of the cells' occupied indicators
from the void probabilities of their unions. It agrees with the Poisson
law at every partition mesh. Given finitely many disjoint rational
intervals, subdivide them into partitions of mesh tending to zero. On
each compact, every simple locally finite configuration has only
finitely many points with positive minimum distance between distinct
points. Its cell occupation sums on the subdivisions therefore equal
the corresponding interval counts eventually. This recovers the joint
count laws of the limit on all bounded rational intervals. These laws
determine its Laplace functional by approximation of compactly supported
continuous functions, hence the limit is Poisson. By (P.3)–(P.4), (P.6)
is also equivalent to the full family of consecutive gap laws.
[Tightness and simple subsequential limits](HEIMRATH_POISSON_MOMENTS.md#joint-poisson-laws-point-processes-and-gaps)
