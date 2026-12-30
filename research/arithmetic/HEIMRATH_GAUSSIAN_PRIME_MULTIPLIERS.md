# Testing the Gaussian third factorial moment by prime multipliers

Let \(b\) indicate the positive sums of two integral squares and vanish
on nonpositive integers. Take \(X\) integral, \(L=\log X\),
\(s=\sqrt L/K\) with \(K\) the Landau–Ramanujan constant, and average
over \(1\le t\le X\). At \(H=\lfloor\tau s\rfloor\) write
\(Y(t)=\sum_{j=1}^H b(t+j)\) and \(M_k=\mathbb E(Y)_k\).
The question is whether \(M_3\to\tau^3\) for each fixed \(\tau>0\).

Consider a represented integer \(m\). Multiplication by two distinct
split primes preserves representation. Multiplication by two distinct
inert primes makes exactly those two inert valuations odd, while
preserving the condition on the odd part modulo four. We can evaluate
the average number of pairs of represented neighbours in windows
containing the latter integers. The estimate below holds in mean square
over the prime labels and bounds the total weight of exceptional
products. The missing step is to compare the two kinds of multipliers.

[Heimrath, Theorem 8.1](https://arxiv.org/pdf/2611.32160v1)
uses \(U(3)\) at this order. [Freiberg–Kurlberg–Rosenzweig, Theorem 1.2
and §4](sources/freiberg-kurlberg-rosenzweig-1701.01157v1.pdf)
use averages of actual tuple correlations. The argument here uses the
[logarithmic-shift pair method](CONNORS_KEATING_INDICATOR_CORRELATIONS.md)
with the [second prime pool](QUADRATIC_PAIR_SECOND_PRIME_POOL.md)
and the scoped [weighted-dilation input G](PRIMITIVE_NORM_BINARY_IMPORTED_INPUTS.md).
We retain G wherever the inert estimates or the actual second moment
are used. The split estimates and the probabilistic criterion at the
end are independent of G.

## Two families of multipliers

Fix \(0<a<b_0<c<e<1/8\) and take primes in
\[
 P=(\exp(L^a),\exp(L^{b_0})],\qquad
 Q=(\exp(L^c),\exp(L^e)].
\]
Write \(\mathcal D_+\) and \(\mathcal D_-\) for the products \(d=pq\),
\(p\in P,\ q\in Q\), with both primes \(1\bmod4\) and both
\(3\bmod4\), respectively. The bands are disjoint, so the labels
are unique. Let \(A_\pm=\sum_{\mathcal D_\pm}1/d\). By Mertens in
progressions both are asymptotic to
\((b_0-a)(e-c)(\log L)^2/4\). Write \(\mathbb E_\pm\) for probability
weights \(1/(dA_\pm)\).

Allow the window more generally to be a fixed finite union \(U\) of
bounded half-open intervals of total length \(\tau>0\), with
\(B=sU\cap\mathbb Z\), \(Y(t)=\sum_{j\in B}b(t+j)\). Take any real
function \(g\) on the nonnegative integers of at most polynomial growth.
Set
\[
 F_g(n)=\sum_{j\in B}g\left(\sum_{i\in B\setminus\{j\}}b(n+i-j)\right),
 \qquad
 T_d(g)=\frac dX\sum_{m\le X/d} b(m)F_g(dm).                       \tag{1}
\]
The inner count omits the distinguished site for both types of multiplier.
For instance, to illustrate the counting convention with small primes,
take \(m=5\), \(d=3\cdot7\), \(B=\{1,2,3\}\), \(g(z)=(z)_2\).
Then \(dm=105\) fails at \(3,7\), but \(104=10^2+2^2\) and
\(106=9^2+5^2\) are represented. Neither \(103\) nor \(107\) is
represented, so only \(j=2\) contributes and \(F_g(105)=2\).

For \(d=1\), translation of each start by \(j\) gives
\[
 T_1(g)=\mathbb E[Yg(Y-1)]+O(L^{O_g(1)}/X),                      \tag{2}
\]
where the summand at zero is zero. Indeed each translated sum changes
at most \(O_U(s)\) endpoints.

**Theorem (mean squares over prime products).**
\[
 \begin{split}
 \sum_{d\in\mathcal D_+}\frac{|T_d(g)-T_1(g)|^2}{d}
     &\ll_{g,U} \log L,\\
 \sum_{d\in\mathcal D_-}\frac{|T_d(g)-\tau\mathbb E g(Y)|^2}{d}
     &\le \tau\,\operatorname{Var}(g(Y))+o(1) \qquad\text{under G}.
 \end{split}                                                     \tag{3}
\]
Constants may also depend on the fixed bands. In particular for
\(g(z)=(z)_2\), the two centres are \(M_3+o(1)\) and \(\tau M_2\).
The second tends to \(\tau^3\) for one interval under G by
[(CK.18)](CONNORS_KEATING_INDICATOR_CORRELATIONS.md#73-the-mean-second-factorial-moment-and-variance).
For every fixed tolerance the exceptional inert products have bounded
total reciprocal mass, out of a mass of order \((\log L)^2\).

Consequently, under G the exact remaining condition for the single
interval at order three is
\[
 \mathbb E_+ T_d((\,\cdot\,)_2)-
 \mathbb E_- T_d((\,\cdot\,)_2)=o(1).                            \tag{4}
\]
The left side is a single sum over \(p,q,m\) by (1).
The coefficient on \(b(m)F_g(pqm)/X\) is
\(\mathbf1_{pq\in\mathcal D_+}/A_+
 -\mathbf1_{pq\in\mathcal D_-}/A_-\).
No asymptotic at an individual pair of primes is required. Below we
also give a version comparing nearly equal, congruent products.

With both represented neighbours retained, the
[truncated comparison (R7)](HEIMRATH_GAUSSIAN_MULTIPLIER_CANCELLATION.md#cancellation-at-the-original-normalization)
holds unconditionally at the original normalization. For the actual
cofactor the open term can be written either as (R9) there or as
[the large joint modulus error (D2)](HEIMRATH_GAUSSIAN_MULTIPLIER_CANCELLATION.md#a-signed-divisor-test-with-the-two-represented-neighbours).

## Uniform size and the split estimate

Write \(\rho=1/s\). We use
\[
 \frac1X\sum_{m\le X/r}b(m)
    =\frac{\rho}{r}(1+O(L^{-1/4}))
    \quad(1\le r\le\exp(4L^e)).                                  \tag{5}
\]
This follows from the [Bernays genus remainder](HEIMRATH_POISSON_QUADRATIC_FORMS.md#bernays-counting-and-the-classgenus-comparison)
at discriminant \(-4\), since \(\log(X/r)=L+O(L^e)\).

Uniformly for \(d=1\) and for all the prime products in (3),
\[
 \frac dX\sum_{m\le X/d} b(m)|F_g(dm)|^j\ll_{g,U,j}\rho s^j
 \qquad (j=1,2).                                                 \tag{6}
\]
To see this, bound each inner count by the count on
\(0<|h|\le C_U s\) about \(dm\). Expand polynomial majorants in
falling factorials. At distinct nonzero shifts \(h_1,\ldots,h_r\)
the forms to sieve are \(m,dm+h_1,\ldots,dm+h_r\).
Omit primes dividing \(d\), at cost \(O(1)\) in the sieve product
since there are at most two. At every remaining inert prime larger
than \(2(r+1)\) and coprime to
\(\prod_i h_i\prod_{i<j}(h_i-h_j)\), the \(r+1\) roots are distinct
and each valuation-one exclusion removes \(p-1\) classes modulo \(p^2\).
The [upper sieve and fixed-anchor average](HEIMRATH_POISSON_MOMENTS.md#upper-bounds-at-every-fixed-order)
therefore give total
\(O_r((X/d)s^r L^{-(r+1)/2}+s^r(X/d)^{1/20})\)
for that order. Here \(\log(X/d)\sim L\) and the CRT errors are
independent of the unit slopes. Multiplying by \(O(s^j)\) proves (6).
In particular all \(T_d(g)\) are bounded.

Take real weights \(|w_d|\le C\) on the split products, and put
\(D_w=\sum w_d^2/d\). Split invariance gives
\[
 \sum_d \frac{w_d}{d}(T_d-T_1)
   =\frac1X\sum_{n\le X}b(n)F_g(n)R(n),\qquad
 R(n)=\sum_d w_d(\mathbf1_{d\mid n}-1/d).
\]
In the second moment of \(R\) against \(b\), (5) and split invariance
replace a common divisibility condition by \(\rho/[d,d']\), where
brackets denote the least common multiple. For disjoint prime sets the
main covariance is zero. The diagonal costs at most \(\rho D_w\).
For a shared \(p\), the absolute main contribution is bounded by
\[
 \rho\sum_p\frac1p\left(\sum_q\frac{|w_{pq}|}{q}\right)^2
 \ll \rho(\log L)D_w
\]
by Cauchy–Schwarz, and likewise for a shared \(q\). These same estimates
with bounded weights give \(\sum_{d,d'}1/[d,d']\ll(\log L)^4\),
so the total error from (5) is \(o(\rho)\). Now (6) and Cauchy–Schwarz
bound the square of the weighted discrepancy by
\(O_{g,U}((\log L)D_w)+o(1)\). Taking \(w_d=T_d-T_1\) proves
the first part of (3).

## Odd valuations at two specified inert primes

Use weights \(|w_d|\le C\) on \(\mathcal D_-\), now with
\(S_w=\sum w_d/d,\ D_w=\sum w_d^2/d\), and define
\[
 c_w(n)=\sum_{d\mid n,\ d\in\mathcal D_-}w_d b(n/d).
\]
Set \(c_w(n)=0\) for \(n\le0\). There is at most one nonzero term.
Precisely the primes \(p,q\) of
that term have odd inert valuations, including the possibility of
valuation three or more. Thus \(c_w b=0,\ c_w^2=c_{w^2}\), and
\[
 \mathbb E c_w(t)=\rho\big(S_w+O_C(L^{-1/4}(\log L)^2)\big)         \tag{7}
\]
by (5). For another such array \(v\), the estimate needed under G is
\[
 \mathbb E c_w(t)c_v(t+h)
 =\frac{C(h)}{L}\left(S_w S_v+
                O_C\big(L^{-\eta}(\log L)^4\big)\right)
 \quad(1\le h\le C_U s),                                         \tag{8}
\]
for some absolute \(\eta>0\). Here \(C(h)\) is (CK.1).
Crucially the error is uniform over the two weight arrays. We give
the extension of the pair argument because an estimate for each fixed
choice of divisors would not justify (8).

### Checking the comparison on the weighted sequence

By separating positive and negative parts and rescaling, take both
arrays in \([0,1]\). First work on a dyad \((x,2x]\) with
\(x\ge X/L^{10}\), and freeze the original labels and weights.
Use \(y=\exp((\log x)^{2/5})\), \(E=\exp(\sqrt{\log x})\).
Every label prime is below the first bank range and exceeds all shifts
in (8). For \(n=ru\) with \(r\) its full \(y\)-smooth part, we have
\(c_w(n)=c_w(r)b(u)\). In [(CK.7)](CONNORS_KEATING_INDICATOR_CORRELATIONS.md#2-the-indicator-density-and-both-principal-branches)
replace \(b(r)\) by \(c_w(r)\) and call the result \(D_w^*(n)\).
The rough factor is unchanged. The following checks apply to either
weight array.

* The model is bounded by \(O(L^{-3/10})\) and actual and model
  are unchanged by every split prime up to \(y\), including powers.
  For a fixed record \(r\), the centered rough sum is the same
  rough comparison multiplied by a scalar in \([0,1]\).
  This verifies (C1)–(C3) of the
  [comparison argument](SPARSE_ARITHMETIC_MODEL_COMPARISON.md#1-independently-checkable-hypotheses).
* For (C4) first impose the two split bank records as in (CK.10).
  Discard records above \(E\) with the same Rankin bound by
  boundedness. For each endpoint choose its product \(d\) or \(d'\).
  They must be coprime since their primes exceed \(h\). The two
  divisibilities cut the bank progression by a factor \(1/(dd')\)
  by CRT. At the four label primes drop all remaining tests, at
  bounded cost. Elsewhere the valuation-one exclusions, including
  the correction at divisors of \(h\), are those of
  [CK §7.2](CONNORS_KEATING_INDICATOR_CORRELATIONS.md#72-the-sieve-scale-and-the-model-tails).
  Exact bank exclusions retain the same probabilities since the new
  modulus is coprime to the banks. This works for actual and model
  slots with their respective sieve cutoffs. The extra number of
  progressions is at most \(\exp(4L^e)=x^{o(1)}\), within the
  \(x^{1/2}\) endpoint budget with sieve level \(x^{1/100}\).
  Summing the main bounds costs at most \(A_-^2\). This verifies
  the envelope with scale \(x J(h)(1+A_-)^2/\log x\), where
  \(J(h)=\prod_{\ell\mid h,\ \ell\equiv3\ (4)}(\ell-1)/(\ell-2)
  \asymp C(h)\).
* For the [second-pool restriction and energy](QUADRATIC_PAIR_SECOND_PRIME_POOL.md#2-restricting-and-centering-the-endpoints),
  the factor \(c_w(r)\) stays outside the rough sums. It is
  independent of the extracted small split prime by invariance.
  Extracting a second-pool prime leaves \(r\) unchanged, so the
  factor is absorbed in the same bounded cofactor coefficients,
  without a sum of individual energy bounds over \(d\). The restricted
  density and its two branches are unchanged on the rough side.
  Omitting the second pool on one endpoint adds one excluded root
  per pool prime to the preceding envelope, giving exactly the
  same saving as in that proof. In particular these primes divide
  neither \(dd'\) nor \(h\).

Thus [the uniform comparison in §5](QUADRATIC_PAIR_SECOND_PRIME_POOL.md#5-logarithmic-shifts-for-fixed-genera)
runs with the same \(L_0=4\), graph displacement, major intervals
and full-height estimate. This uses the proof at each frozen scale,
since the weights may vary with \(X\). The only new factor in the
physical upper bound is \((1+A_-)^2\ll(\log L)^4\). Neither the
graph coefficients nor the root-moment exponent depend on the weights.
The error on replacing both slots by their models is
\(O(x C(h)L^{-1-1/16384}(\log L)^4)\).

### Evaluating the weighted local product

In (CK.14) the projection on the odd part is unchanged because
\(d\equiv1\bmod4\). In the inert mask impose odd valuations exactly
at the two label primes and even valuations at the remaining inert
primes through \(y\). To justify (CK.15) with this change, the inert
prefixes now have the form \(d f^2,d' g_0^2\), with \(f,g_0\)
supported on the small inert primes. Truncate \(f,g_0\) and the
dyadic powers at \(E\). Their tails are bounded by the same square
divisibility and geometric bounds, since each integer has at most
one label. The same disjointness holds for Haar probabilities.
For each prefix pair, divide the linear forms by the full prefixes
before enforcing residual units. Each prime still excludes at most
two roots unless the cell is empty. The
[fundamental lemma](sources/richert-sieve-methods-1976.pdf)
at level \(x^{1/100}\) has the same superlogarithmic relative
accuracy as in CK §7.2. The extra \(x^{o(1)}\) choices preserve
the power saving for the CRT remainders. The sum of the compatible
masses is at most one. More explicitly, Theorem 11.7 there has
\(\xi^2=x^{1/100}\), prime cutoff \(y\) and
\(\log(\xi^2)/\log y\asymp L^{3/5}\). The root fractions at odd
inert primes are at most \(2/\ell\), giving the upper dimension
bound by Mertens. In each nonempty progression the remainder at
a squarefree atom \(k\) is \(O(2^{\omega(k)})\), hence the sum with
the theorem's weights \(3^{\omega(k)}\) costs \(x^{1/100+o(1)}\)
even after summing over the \(x^{o(1)}\) prefixes.

At a label prime \(\ell\) on one side, odd valuation has mass
\(1/(\ell+1)\), and the other side is automatically a unit.
The former even-even mass is \((\ell-1)/(\ell+1)\).
Thus the factor relative to the ordinary model pair is
\(1/(\ell-1)\). A shared label is impossible. The multiplier on
\(C(h)/\log x\) is therefore
\[
 \sum_{(d,d')=1} w_d v_{d'}
       \prod_{\ell\mid dd'}\frac1{\ell-1}
      = S_w S_v+O_D(L^{-D})                                     \tag{9}
\]
for every fixed \(D>0\). Replacing \(\ell-1\) by \(\ell\)
costs \(O(A_-^2\exp(-L^a))\), and the omitted common labels cost
\(O((\log L)^2\sum_{\ell>\exp(L^a)}\ell^{-2})\).
The relative model approximation from (CK.14) costs
\(O(L^{-1/2} (1+A_-)^2)\) in this multiplier.
Summing the dyads, replacing \(\log x\) by \(L\) at relative cost
\(O((\log L)/L)\), and discarding the initial \(O(X/L^{10})\)
integers by boundedness proves (8), for instance with
\(\eta=1/32768\).

## The variance and duality

Set \(V_w(t)=\sum_{j\in B} c_w(t+j)\). Equations (7)–(8) give
\[
 \mathbb E V_w=\tau S_w+o((\log L)^{-2}),\qquad
 \operatorname{Var} V_w=\tau D_w+o(1)                             \tag{10}
\]
uniformly for \(|w_d|\le C\). Indeed translation costs
\(O_U(s^3/X)\) in the second moment. The diagonal is
\(\tau D_w+o(1)\). For the other pairs use the
[power-saving mean (3)](HEIMRATH_INVERSE_GAP_MOMENTS.md#a-power-saving-mean-for-the-normalized-local-series)
of \(C(h)/K^2\). For each \(i\in B\) the positive and negative
differences with the other sites range over boundedly many integer
intervals. Thus
\[
 L^{-1}\sum_{\substack{i,j\in B\\ i\ne j}}C(|i-j|)
    =\tau^2+O_U(s^{-1/2}\log(2s)).
\]
This error and \(O(L^{-\eta})\) absorb every fixed power of
\(\log L\). Hence the off-diagonal main term cancels the square of
the mean. In particular \(V_1/A_-\), with all weights one, has
mean tending to \(\tau\) and variance asymptotic to \(\tau/A_-\).

Since \(c_w(n)b(n)=0\), restoring the omitted site in (1)
on the support of \(c_w\) does not change the count. Changing
variables and translating endpoints as in (2) gives
\[
 \sum_d\frac{w_d}{d}\big(T_d(g)-\tau\mathbb E g(Y)\big)
      =\operatorname{Cov}(V_w,g(Y))+o(1).
\]
The [window upper bounds](HEIMRATH_POISSON_MOMENTS.md#upper-bounds-at-every-fixed-order)
bound \(\mathbb E g(Y)^2\) uniformly. Choose the bounded weights
\(w_d=T_d(g)-\tau\mathbb E g(Y)\), using (6).
Cauchy–Schwarz and (10) imply
\(D_w\le \sqrt{\tau D_w\operatorname{Var}(g(Y))}+o(1)\).
The inequality \(2\sqrt{ab}\le a+b\) proves (3).
In particular, Cauchy–Schwarz in the two probability laws gives
\[
 \mathbb E_+T_d(g)-\mathbb E_-T_d(g)
  = \mathbb E[Yg(Y-1)]-\tau\mathbb E g(Y)
       + O_{g,U}((\log L)^{-1/2}).                               \tag{11}
\]
Taking \(g(z)=(z)_2\) proves the equivalence in (4), leaving its
vanishing open.

## A window starting at the multiple

There is also a result with no averaging over the position of the
distinguished site in its window. For \(d\in\mathcal D_-\) set
\[
 P_d(\tau)=\frac{d}{\rho X}\sum_{m\le X/d} b(m)
      \left(\sum_{1\le h\le\lfloor\tau s\rfloor} b(dm+h)\right)_2 .
\]
Under G, for each fixed \(\tau,\epsilon>0\),
\[
 \sum_{\substack{d\in\mathcal D_-\\|P_d(\tau)-\tau^2|>\epsilon}}
             \frac1d\ll_{\tau,\epsilon}1.                       \tag{12}
\]
The use of \(\rho X/d\) in place of the exact count of possible \(m\)
is harmless by (5) and the uniform anchored sieve in (6). In particular
this gives the second factorial limit for a typical inert product
under reciprocal sampling. For the unmultiplied start \(d=1\) this is
the [open equivalent of the third moment](HEIMRATH_PALM_TRANSFER.md#the-finite-difference-in-window-length).

To prove (12), take any subset of these products, let \(w\) be its
indicator and write \(S=S_w=D_w\). Fix \(0<\delta<\tau\) and
\(h_0=\lfloor\delta s\rfloor\). Use \(V_w\) on \((0,\delta]\).
For \(1\le j\le h_0\) the forward interval of length \(H\) from
\(t+j\) contains \((t+h_0,t+H]\) and lies in \((t,t+H+h_0]\).
Call the counts on the smaller and larger intervals \(Z_-,Z_+\).
Translating starts and summing the sandwich with weights \(c_w(t+j)\)
bounds
\[
 h_0\rho\sum_d \frac{w_d}{d}P_d(\tau)
\]
below and above by \(\mathbb E[V_w(Z_\pm)_2]\), respectively,
up to \(O_\tau(s^4/X)\) at the endpoints. By (10), Cauchy–Schwarz
and the fourth moment bound these two expressions are
\[
 \delta S\big((\tau\pm\delta)^2+o(1)\big)
      +O_\tau(\sqrt{\delta S})+o(1)
\]
using (CK.18) at the two fixed lengths. Rounding or translating the
ends preserves the limits by monotone squeeze. Take the upper and
lower exceptional sets separately and choose \(\delta\) so the two
squares differ from \(\tau^2\) by less than \(\epsilon/2\).
Since \(h_0\rho\to\delta\), either exceptional set has
\(\delta\epsilon S\ll_\tau\sqrt{\delta S}+o(1)\), proving (12).

## Comparing congruent multipliers on the same cofactor

Fix \(D>0\) and a positive integer modulus \(R=R_X\le L^D\).
There is a coupling of the two reciprocal laws such that, except
on a set of probability \(O_{A,D}(L^{-A})\) for any fixed \(A\),
\[
 d_+\equiv d_-\pmod R,\qquad
 |\log(d_+/d_-)|\le 2 L^{-D}.                                    \tag{13}
\]
Indeed partition each prime band in log coordinates into intervals of
length at most \(L^{-D}\), with \(O(L^{e+D}+1)\) intervals. Put
\(R'=[R,4]\). In each interval match each reduced class \(u\equiv1\bmod4\)
to \(-u\bmod R'\). These are all the reduced classes \(3\bmod4\),
and all primes in the bands are units. By
[Green, Proposition 4.2, (4.4)](sources/green-roth-primes-2005.pdf)
and partial summation, the reciprocal masses of these two classes
in a cell differ by \(O_{A,D}(L^{-A})\) for arbitrary \(A\).
In fact at upper endpoint \(N\) one has \(R'\le(\log N)^{O_{a,D}(1)}\)
and the lower endpoint is at least \(N/3\), so weighting the
logarithmic prime sum by \(1/(p\log p)\) retains a saving
\(\exp(-c_D\sqrt{\log N})\). The polynomial number of cells and
residues is absorbed. Normalize each band and sign separately,
match the common probability in paired cells and couple leftovers
arbitrarily. Take these couplings independently in the two bands.
The two sign changes preserve the product residue.

For \(g(z)=(z)_2\), \(U=(0,\tau]\), choose \(D>3\).
Put \(M=\lfloor X/\max(d_+,d_-)\rfloor\) and
\[
 J_X(d_+,d_-)=\frac{d_+}{X}
   \sum_{m\le M} b(m)\big(F_g(d_+m)-F_g(d_-m)\big).
\]
Then (4) is equivalent to
\[
                       \mathbb E_{\rm coupling}|J_X|^2=o(1).      \tag{14}
\]
On (13), replacing \(T_{d_+}-T_{d_-}\) by \(J_X\) costs
\(O_\tau(s^3(L^{-D}+\max(d_+,d_-)/X))=o(1)\), by the trivial
bound on \(F_g\) and the length of the unmatched end. On the
exceptional set \(J_X=O_\tau(s^3)\) by the common truncation and
both \(T_d\) are bounded. By (3) the \(L^2\) distance of the
difference of the two \(T_d\)'s from its mean tends to zero
under **any** coupling of their two laws. This proves (14) as
a criterion. Even convergence of \(J_X\) to zero in probability
would suffice by this approximation to a bounded deterministic
sequence. Congruence and relative closeness do not make the
physical displacement small on the scale \(H\). Controlling the
pair of actual neighbours at the two displaced starts remains open.

## A bounded test for Poisson statistics and gaps

For any fixed genus or class as in Heimrath, use its own mean spacing.
Fix any cap \(\tau_0>0\). The following condition suffices for and is
implied by convergence to the unit Poisson process. For every finite
union \(U\) of bounded half-open intervals with rational endpoints and
\(0<|U|<\tau_0\), require
\[
 \Pr(Y(U)=1)-|U|\Pr(Y(U)=0)\longrightarrow0.                     \tag{15}
\]
There is no uniformity requirement on the number of components.

Indeed take a subsequential limit \(\Xi\), using
[tightness, simplicity and Lebesgue intensity](HEIMRATH_POISSON_MOMENTS.md#joint-poisson-laws-point-processes-and-gaps).
Fixed endpoints have no atoms, so (15) passes to an equality for \(\Xi\).
Fix a finite rational union \(W\) of arbitrary positive length and put
\(N=\Xi(W)\). Choose \(0<u<1\) with \(u|W|<\tau_0\).
Partition \(W\) into rational subintervals of mesh tending to zero.
Independently retain each cell with probability \(u\), independently
of \(\Xi\), forming \(U\). Its length converges in \(L^2\) to \(u|W|\)
since the sum of squared lengths goes to zero. Average the limiting
identity for each possible \(U\) at each finite mesh. The empty set
contributes zero and the error from sets reaching the cap tends to
zero by the length bound \(|W|\). Almost surely, once the mesh is
small enough each cell has at most one point. Thus the conditional
count has the binomial law with parameters \(N,u\) at sufficiently
fine mesh. Bounded convergence for the two probabilities gives
\[
 u G'(1-u)=u|W|G(1-u),\qquad G(z)=\mathbb E z^N.
\]
Analyticity on the open unit disk and \(G(1-)=1\) give
\(G(z)=\exp(|W|(z-1))\). In particular every finite rational union
has the Poisson void probability. The [finite-union criterion and
Palm equivalence](HEIMRATH_PALM_TRANSFER.md#a-criterion-using-voids-in-finite-unions)
now give convergence of the process and joint independent unit
exponential limits for every fixed block of consecutive gaps at
represented starts. The converse follows from the same equivalence
and the Poisson count probabilities.

For the Gaussian set under G, (11) with the single bounded test
\(g(z)=\mathbf1_{z=0}\) identifies (15) with vanishing of the prime
average difference for this \(g\) on the same small unions.
For a single interval, using \(g(z)=(z)_{k-1}\) in (11)
gives the recurrence \(M_k-\tau M_{k-1}=o(1)\) precisely when
the corresponding difference vanishes. At all orders this
characterizes the one-window Poisson law by the moment bounds.
The order-three reduction supplies no estimate for (15).

The same empty-site test detects exactly the third-moment error
after averaging over thinnings of one interval. Partition \((0,\tau]\)
into \(N\) equal cells and retain each independently with probability
\(u\in(0,1)\). Let \(D_{X,N}(u)\) be the expectation over the resulting
union \(U\) of the left side of (11) for \(g=\mathbf1_{\{0\}}\), assigning
zero to the empty union. Under G,
\[
 \lim_{u\downarrow0}u^{-3}
  \limsup_{N\to\infty}\limsup_{X\to\infty}|D_{X,N}(u)|
    =\tfrac12\limsup_{X\to\infty}|M_3-\tau^3|.                     \tag{16}
\]
Here \(M_k\) refers to the whole interval. For fixed \(N\), (11)
applies to finitely many sets. The probability of a cell containing
two points is \(O_\tau(1/N)\) in limsup after a union bound, by
the second factorial upper sieve. The random length has expected
absolute deviation \(O_\tau(N^{-1/2})\) from \(u\tau\). Thus the
difference between \(D_{X,N}(u)\) and
\[
 u\left(\mathbb E[Y(1-u)^{Y-1}]-\tau\mathbb E(1-u)^Y\right)
\]
has limsup in \(X\) at most \(O_\tau(N^{-1/2})\). Taylor expansion,
with the uniformly bounded fourth moment for the remainder, gives
\(u(M_1-\tau)-u^2(M_2-\tau M_1)+u^3(M_3-\tau M_2)/2+O_\tau(u^4)\).
The first two moment limits give (16) in the stated order of limits.

These estimates average the free shifts. For [Erdős #675](HEIMRATH_GAUSSIAN_FIXED_TRIPLES.md#the-fixed-correlation-route-to-erdos-675)
the positive offsets \(E\cap[1,N]\) are prescribed before counting
translations. Neither the reciprocal averages nor the process
criterion supplies a lower bound at that tuple.
