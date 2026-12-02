# Pair and occupancy information does not force the third factorial moment

Fix a quadratic-form genus \(R\) of negative discriminant \(d\). The
[previous CRT model](HEIMRATH_CENTERED_CANCELLATION.md#4-a-crt-countermodel-for-the-third-factorial-moment)
can be made to have positive occupancy at every finite level and the
growing-window law of large numbers in every fixed moment. This still
leaves the critical third factorial moment undetermined. The arrays
below encode the finite congruence masks and the indicated statistical
conclusions. They do not impose the full multiplicative membership law
of represented integers.

Fix a real \(\varepsilon\ne0\) of sufficiently small absolute value.
There are deterministic triangular arrays \(A_X(n)\in\{0,1\}\) with
density \(\rho_X\sim b(d)/\sqrt{\log X}\) and model length
\(B_X\sim1/\rho_X\). They obey the finite congruence masks of the
previous model and satisfy its normalized U(2), uniformly in distinct
offsets of absolute value at most \(B_X^2\). For a uniform integer
start in \([1,X]\) or \((X,2X]\), let \(Z_X(t,h)=\sum_{j=1}^h A_X(t+j)\).
Then the following conclusions hold.

- For every fixed \(\tau>0\) and integer \(k\ge1\), the probability of
  \(Z_X(t,\lfloor\tau B_X\rfloor)\ge k\) has positive lower limit.
  Every fixed ordinary window moment is bounded at this scale.
- For every integer sequence \(1\le h\le X\) with \(h/B_X\to\infty\)
  and every fixed \(r\ge1\),
  \(\mathbb E|Z_X(t,h)/(h\rho_X)-1|^r\to0\). In particular all fixed
  factorial moments have the corresponding growing-window asymptotic.
- At \(h=B_X\), the third factorial moment tends to \(1+3\varepsilon\).
  The three classes of mixed third moments with at least one model slot
  all tend to one, so the signed all-centered limit is \(3\varepsilon\).

## Independent allocations with prescribed pair moments

Use the previous mask construction with period \(Q_X\) and allowed
set \(T_X\) of density \(\delta_X\). Take \(B_X\) to be its block
length, the greatest multiple of \(Q_X\) not exceeding
\(\lfloor\sqrt{\log X}/b(d)\rfloor\), and set \(M_X=B_X\delta_X\).
The earlier estimates give \(Q_X=o(B_X)\), \(M_X\to\infty\) with
\(M_X\gg_d B_X/(\log\log B_X)^{1/2}\), and the convergence of the
normalized pair factor of the mask to the full singular series in
absolute error uniformly through offsets \(B_X^2\). The normalized mask
pair factors are \(O_d((\log\log B_X)^{1/2})\).

Let \(N\) have the unit Poisson probability masses with
\(\varepsilon(-1,3,-3,1)\) added to the masses at \(0,1,2,3\),
respectively. The perturbation preserves total mass and the first two
factorial moments, and changes the third factorial moment from one to
\(1+6\varepsilon\). All masses are positive for sufficiently small
\(|\varepsilon|\). In each block independently choose a count with law
\(\min(N,M_X)\), then choose that many distinct eligible positions
uniformly. Write \(m_{X,j}=\mathbb E[(\min(N,M_X))_j]\).
For every fixed \(j\), truncating changes the factorial moment by
\(O_j(e^{-c M_X})\) for some \(c>0\), and all fixed ordinary moments
are bounded uniformly in \(X\), by domination by \(N\).

A single eligible site has selection probability \(m_{X,1}/M_X\).
Two distinct eligible sites in the same block have joint selection
probability \(m_{X,2}/(M_X)_2=M_X^{-2}(1+O(M_X^{-1}))\), and sites in
different blocks have joint probability \((m_{X,1}/M_X)^2\). Thus the
expected arithmetic density is asymptotic to \(1/B_X\), with relative
error \(O(e^{-c M_X}+Q_X/X)\) on either sampling range. For distinct
offsets, averaging the product of the mask indicators over the start
variable calculates its complete-period pair factor up to
\(O(Q_X/X)\) before division by \(M_X^2\). The same-block error in
the normalized pair value is bounded by the mask pair factor times
\(O(M_X^{-1})\), which tends uniformly to zero. This proves the claimed
pair asymptotic in expectation.

For each fixed \(\tau>0\), any window of length
\(\lfloor\tau B_X\rfloor\) contains a piece of one block of length at
least a fixed positive multiple of \(B_X\). The eligible fraction of
that piece among the \(M_X\) positions is bounded below uniformly in
the starting point. Indeed complete periods contribute exactly their
prescribed density, and two incomplete periods cost \(O(\delta_X Q_X)\)
eligible sites. Conditional on the positive-probability event \(N=k\)
in that block, the chance that all \(k\) allocated sites lie in the
piece is bounded below. This gives the occupancy statement in
expectation for every fixed \(k\). Bounded critical-window moments
follow because only boundedly many blocks intersect each window.

For a window of length \(B_X\), write \(u\) for the phase of its start
as a fraction of a block. Its two pieces have eligible fractions
\(1-u+O(Q_X/B_X)\) and \(u+O(Q_X/B_X)\). For triples of distinct
eligible sites in three slots, the only non-unit limiting normalized
coefficient comes from the sites belonging to one block, where the
coefficient tends to \(m_{X,3}\to1+6\varepsilon\). For a \(2+1\)
split it tends to \(m_{X,2}m_{X,1}\to1\). Hence the expected third
factorial moment at a given phase, uniformly in the start, is
\[
 1+6\varepsilon((1-u)^3+u^3)+o(1).
\]
Averaging over the asymptotically uniform block phase gives
\(1+3\varepsilon\).

## One deterministic array with all the stated regimes

Use blocks covering integer arguments from \(-2X\) through \(4X\),
and extend the array by zero beyond the retained blocks. Empirical averages of
one- and two-site functions of offsets at most \(B_X^2\) have variance
\(O(B_X^2/X)\) on either of the two sampling ranges. The dependence
distance is \(O(B_X^2)\) since otherwise the blocks are disjoint, and
the summands are bounded by one. Chebyshev and a union bound over
\(O(B_X^4)\) offset pairs allow the same realization to approximate
every pair expectation to within \(B_X^{-3}\), together with the
one-site expectations. After division by the square of the empirical
density this error is \(O(B_X^{-1})\) for the pair term and \(o(1)\)
for the normalization, by the mask factor bound.

For any fixed finite list of window parameters \(\tau\), integer
levels \(k\), and moment orders, the empirical probabilities and
moments also approach their expectations in probability. For these
window functions the dependence distance is \(O_\tau(B_X)\) and each
summand is bounded by a fixed power of \(B_X\). Markov's inequality
for the variance, with any fixed inverse power of \(B_X\) as tolerance,
suffices since \(B_X\asymp_d\sqrt{\log X}\).

For the growing-window assertion, first consider all integer lengths
\(B_X\le h\le B_X^2\) simultaneously. A window is a sum of independent
full block counts and at most two partial block counts. A sum of
\(\ell\) independent centered block counts has its fixed even moment
of order \(2m\) bounded by \(O_m((1+\ell)^m)\): expand the power, observe
that an index occurring once vanishes, and use the uniform moment
bounds for the remaining terms. The two partial block counts have
bounded moments, and the number of full blocks is \(h/B_X+O(1)\).
It follows for every fixed \(r\ge1\), uniformly in \(t,h\), that
\[
 \mathbb E|Z_X(t,h)/(h/B_X)-1|^r
 \ll_r (h/B_X)^{-r/2}+e^{-c_r M_X}.
\]
For the empirical version through \(h\le B_X^2\), the summands in this
display are bounded by \((B_X+1)^r\) and have dependence distance
\(O(B_X^2)\). The empirical variance on \([1,3X]\) is
\(O_r(B_X^{2r+2}/X)\). A union bound over all these lengths permits
an additive error \(B_X^{-1}\) simultaneously for every length and
every fixed finite set of integer orders \(r\). Restricting the
nonnegative deviation average to either sampling range costs only
a bounded factor.

For any longer length \(B_X^2<h\le X\), subdivide the window into
pieces of length \(h_0=\lfloor B_X^{3/2}\rfloor\) and a remainder. All
translated starts still lie in \([1,3X]\) when the starting point is
in one of the two sampling ranges. The relative \(L^r\) error for
each complete piece tends to zero uniformly in its translate, since
the average on its translated sampling range is bounded by three
times the average over \([1,3X]\), up to a bounded rounding factor.
By Minkowski's inequality the sum has the same relative error. The
remainder is bounded by a length-\(h_0\) window, with \(L^r\) norm
\(O_r(h_0/B_X)\); its relative contribution is \(O_r(h_0/h)=o(1)\).
These estimates establish the growing-window conclusion for every
sequence of lengths in its stated range. Since \(B_X\rho_X\to1\),
the empirical density gives the same normalization in that conclusion.

To select one deterministic array per \(X\), take a countable list of
positive rational critical-window parameters, all integer levels and
moment orders, and the moment and probability tests above. For each
finite initial segment, all the concentration statements hold together
with probability tending to one. Increase the segment length to
infinity slowly enough that the combined event still has positive
probability, and choose a realization in that event. Rational smaller
parameters imply the occupancy bound for arbitrary fixed \(\tau>0\)
by monotonicity. Rational larger parameters give the moment bounds
for arbitrary fixed \(\tau\) by the same argument. The inclusion of
all integer orders covers real \(r\ge1\) by Hölder's inequality.

Finally use the periodic model \(D_X(n)=M_X^{-1}1_{T_X}(n\bmod Q_X)\).
Its window sum at length \(B_X\) is one and \(\sup D_X=1/M_X\).
The first two actual factorial moments tend to one by the pair
asymptotic and the mean of the pair series. To insert model factors
in the third factorial sum, discard collisions with a model slot.
The total error in expectation is \(O(1/M_X)\) by the bounded
critical-window moments, and the sum of the model slots is one. The
mixed limits follow. Expanding the third distinct-shift product of
\(A_X-D_X\) leaves a signed limit of \(3\varepsilon\).

Thus the growing-window limit and positive critical occupancy, even
together with the finite congruence masks and the normalized pair
asymptotic, cannot by themselves identify the Gaussian critical
third factorial moment. The arithmetic question still calls for a
property of the actual indicator beyond those consequences.
