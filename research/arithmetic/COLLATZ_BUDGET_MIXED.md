# The square-height criterion for mixed Collatz steps

The [run of halvings](COLLATZ_BUDGET_HALVING.md) suggests that
a budget interval must resolve second-order terms in the step
multipliers before its rounding error has the full-period Brownian
law. This holds for arbitrary parity words in the range below.
There is a further possibility at the transition. A single uniform
budget can produce a **non-Gaussian mixture of normals** whose
variance depends on the limiting relative position of the budget.

## Main results

Take a shortcut segment \(x_{i+1}=(3^{w_i}x_i+w_i)/2\),
\(w_i=x_i\bmod2\), for \(0\le i<T\), with \(x_i>2\) at the inputs.
Use the [original budget](COLLATZ_BUDGET_BROWNIAN.md)
\[
 \begin{split}
 B_i&=30x_i+1,\quad F(b)=(b^3-31^3)/b^4,\quad
 q_i=3^{w_i}F(B_{i+1})/(2F(B_i)),\\
 Q_t&=\prod_{i<t}q_i,\qquad S_t=\sum_{i<t}Q_{i+1}^{-1},\\
 K&=\lfloor NU\rfloor,\quad I_0=K,\quad I_{i+1}=\lfloor q_i I_i\rfloor,
 \qquad E_t=Q_tK-I_t .
 \end{split}
\]
Here \(U\) is uniform on \((0,1)\) and \(N\) is a positive integer.
Let \(X=\max_{i<T}x_i\). All limits are along arbitrary sequences
with \(T\to\infty\).

**Theorem (square-height criterion).** Suppose for some fixed \(c>0\)
\[
      x_i\ge \exp(c(T-i))\quad(i<T),\qquad N\ge X\exp(cT).       \tag{1}
\]
Then the following are equivalent.

1. The process with values
   \[
        Z_T(t/T)=\frac{E_t/Q_t-S_t/2}{\sqrt{T/12}},             \tag{2}
   \]
   interpolated linearly, converges in law in \(C[0,1]\) to
   standard Brownian motion.
2. Its endpoint converges in law to a standard normal.
3. For each fixed \(\epsilon>0\),
   \[
        \#\{i<T:x_i\ge\epsilon\sqrt N\}=o(T).                  \tag{3}
   \]

In particular the criterion applies for **every** \(x_0>2^T\)
with \(N\ge X^{1+\delta}\) for any fixed \(\delta>0\).
Indeed \(x_i\ge x_0/2^i\), and integrality ensures the last
input exceeds 2. There is no distinctness or drift hypothesis
in addition to (1). The [balance bounds](COLLATZ_BALANCE.md)
give \(1/2<q_i<1,\ 1-q_i\ll1/x_i\). Hence \(Q_t\gg_c1\),
\(1-Q_t\ll_c e^{-c(T-t)}\), \(S_t=t+O_c(1)\) and
\(\sum_{i<t}Q_{i+1}^{-2}=t+O_c(1)\). Thus (2) uses the
full-period normalization up to a negligible clock and scale
change. Condition (1) leaves out paths with a long interval
of low heights. It also leaves out some widths treated by the
pure halving theorem.

## What happens at the transition

The following formula specifies all subsequential laws. For
each \(d\ge1\) and word \(w=(w_0,\ldots,w_d)\), use local indices
within that word and define
\[
 a_j=3^{w_j},\quad r_j=\begin{cases}1&w_j=0,\\29/3&w_j=1,\end{cases}
 \quad A_j=\prod_{\ell<j}(a_\ell/2),\quad
 D=\sum_{j<d}r_j/A_j,\quad R=\frac{r_d}{A_d r_0}=\frac pq
\]
with \(p,q\) coprime positive integers. Set
\[
 \kappa_w=\frac{q R r_0}{900}\left(2D+\frac{r_d}{A_d}-r_0\right)>0,
 \qquad H(v)=1-6\{v\}(1-\{v\}).
\]
Here \(p,q\) depend on the word. Since \(v_2(R)=d\),
\(1/(pq)\le2^{-d}\). Write \(z_i=N/x_i^2\) and form the measures
\[
 \mu_{w,T}=\frac1T\sum_{\substack{i+d<T\\
                        (w_i,\ldots,w_{i+d})=w}}
                  \delta_{(i/T,z_i)}
       \quad\text{on }[0,1]\times[0,\infty].
\]
The word in the summation condition uses the actual orbit bits.
Take a subsequence with all these measures converging weakly to
\(\mu_w\), possible by compactness and diagonal extraction. For
each length the sum of their time marginals is Lebesgue measure.

**Theorem (limiting clock).** Under (1), along this subsequence
\((U,Z_T)\) converges jointly to \((U,W(V_U(\cdot)))\) with \(W\)
standard Brownian motion independent of \(U\), where
\[
 V_u(s)=s+2\sum_{d\ge1}\sum_{|w|=d+1}\frac1{pq}
   \int_{[0,s]\times[0,\infty)} H(\kappa_w z u)\,d\mu_w(t,z).
                                                               \tag{4}
\]
The integral omits the point \(z=\infty\). The clock is continuous
in \(u\in[0,1]\) and nondecreasing and Lipschitz in \(s\).
Fixed-time second moments converge as well.

The criterion follows immediately once (4) is established.
Under (3) all mass is at infinity. If (3) fails, pass to a
subsequence with positive mass at finite \(z\) for \(d=1\).
Then \(V_0(1)>1\), so \(V_U(1)>1\) with positive probability.
A centered Gaussian variance mixture of bounded variance
parameters is standard normal only if the variance parameter is
one almost surely, by its second and fourth moments. More
generally any positive mass at \(0<z<\infty\) makes the endpoint
non-Gaussian. Every summand is maximal at \(u=0\) and such
interior mass gives strict decrease from that value for almost
every \(u\), by Fubini. Thus the clock at time one is nonconstant.

## The arithmetic of two nearby dates

Put \(\beta_i=N(Q_i-Q_{i+1})\) and \(f(v)=\{v\}-1/2\).
Ignoring the last \(O_c(\log T)\) dates so all retained
\(x_i\ge T^{12}\), the numerator in (2) differs from
\(\sum_{i<t} f(-\beta_i U)\) by \(o(\sqrt T)\) in second norm
of the maximum over dates. Indeed
\[
 \{q_i I_i\}=\{-\beta_i U+(1-q_i)(E_i+Q_i\{NU\})\}.
\]
The shift is \(O(T^{-11})\) and \(\beta_i\gg_c N/X\).
Crossing an integer costs probability \(O(T^{-11})\) per
retained date by counting periods. Use the triangle inequality,
\(E_t/Q_t=\sum_{i<t}Q_{i+1}^{-1}\{q_iI_i\}\), and
\(\sum_{i<T}|Q_{i+1}^{-1}-1|=O_c(1)\). Discarded terms in
either sum are bounded. This argument also bounds the maximum
error in fourth norm by \(o(\sqrt T)\).

Use \(a,r\) for the symbols of a single step.
Then \(B'=(a/2)(B+r)\), so
\[
 F(B)-(a/2)F(B')=r B^{-2}(1-r/B+O(B^{-2})).
\]
For a fixed word beginning at \(i\), \(B_{i+d}=A_d(B_i+D)\).
Since \(\beta_i\) is \(N\) times the preceding difference
multiplied by \(Q_i/F(B_i)\), division of the two differences gives
\[
 \frac{\beta_{i+d}}{\beta_i}
 = R\left[1-\frac{2D+r_d/A_d-r_0}{B_i}+O_d(B_i^{-2})\right].
\]
In particular on any prefix \(i\le(1-\eta)T\) with fixed \(\eta>0\),
\[
 q\beta_{i+d}-p\beta_i=-(\kappa_w+o(1))z_i.                  \tag{5}
\]
The error here is relative to \(z_i\), uniformly on this prefix.
The key sign follows from \(D\ge r_0\). No intervening word
can cancel the second-order correction.

We will use the following uniform absence of concentration:
\[
 \lim_{\epsilon\downarrow0}\limsup_T
   \sup_{v>0}T^{-1}\#\{i<T:v\le z_i\le(1+\epsilon)v\}=0.      \tag{6}
\]
Indeed \(\log_3 z_{i+1}-\log_3 z_i\) is \(2\log_3 2\) modulo
one up to \(O(1/x_i)\). These errors are absolutely summable
with a uniform bound by (1). For each nonzero integer harmonic
the partial sums of the irrational rotation are bounded, and
the extra phase has bounded total variation. Summation by parts
and Weyl's criterion prove (6), as in the
[finite interval law](COLLATZ_BUDGET_WINDOWS.md).

## Separating the leading frequencies

We give the transfer argument in detail. It is important that
the frequencies are real and their small differences in (5)
need not be negligible. For comparison,
[Aistleitner, Berkes and Tichy, Theorem 1](https://arxiv.org/pdf/1312.0665)
treat permutations of integer Hardy–Littlewood–Pólya sequences
under a lower variance bound. We use an auxiliary integer system
but have different real frequencies, row-dependent shifts and
no such variance assumption.

**External input.** Use [Evertse, On sums of S-units and linear
recurrences, Theorem 2, (13)–(14), p. 228](https://www.numdam.org/item/CM_1984__53_2_225_0.pdf)
with field \(\mathbb Q\), places \(S=\{\infty,2,3,29\}\) and
selected subset \(\{\infty\}\). For a fixed number of nonzero
integers \(y_j\) with no vanishing nonempty subsum this gives,
for every \(\epsilon>0\),
\[
 \left|\sum_j y_j\right|\prod_j |y_j|\,|y_j|_2|y_j|_3|y_j|_{29}
       \gg_\epsilon (\max_j|y_j|)^{1-\epsilon}.               \tag{7}
\]
Here \(|p|_p=1/p\), and the implicit constant also depends on
the number of terms. The norm in (2) of that paper is the
maximum ordinary absolute value over \(\mathbb Q\).
We use this theorem as an imported result.

Consider first a row of length \(n\), with local start \(B_0\),
in which every input exceeds \(\exp(\rho n)\), \(N/X\ge\exp(\rho n)\),
and
\[
             \max_i\log x_i-\min_i\log x_i\le \rho n/4        \tag{8}
\]
for a fixed \(\rho>0\). The same analysis works for a subset
of dates satisfying just the spread bound (8) if the first
two bounds hold throughout the row. When working on a segment
of a longer path, retain the original \(Q_{\rm start}\) as a
common prefactor. With \(k_i\) the local odd count put
\[
 n_i=3r_i\,2^i 3^{n-k_i},\quad
 C=\frac{N Q_{\rm start}}{3^{n+1}B_0},\quad
 \beta_i=C n_i+\gamma_i .
\]
Thus \(n_i\) are integers with \(v_2(n_i)=i\).
The affine formula for \(B_i\) gives
\(B_i/B_0=(3^{k_i}/2^i)(1+O(n e^{-\rho n}))\), by multiplying
the factors \(1+r_j/B_j\). The expansion preceding (5) now gives
\[
       |\gamma_i|\ll n e^{-\rho n} C n_i,\qquad
       C n_i\asymp_c N/x_i.                                  \tag{9}
\]
In particular the largest remainder on the chosen subset is
exponentially smaller than its smallest leading frequency.

For any fixed number \(k\) of terms, and harmonics
\(0<|h_j|\le n^A\) with \(A\) fixed, a nonzero combination
\(\sum_j h_j n_{i_j}\) has magnitude at least
\[
               e^{-\epsilon n}\min_i n_i                    \tag{10}
\]
for every fixed \(\epsilon>0\) and sufficiently large \(n\),
with the minimum over the chosen subset. Remove vanishing
subsums until none remain. Apply (7) to the remaining
\(y_j=h_j n_{i_j}\). Their factors outside \(S\) contribute
at most \(n^{Ak}\) in total, and \(\max|y_j|\le n^A 29\cdot6^n\).
Taking the exponent loss in (7) sufficiently small proves (10).

**Lemma (averaging over an extra variable).** On a subset as in
(8) let \(P\) be a mean-zero trigonometric polynomial, possibly
depending on \(n\), of degree at most \(n^A\) with bounded
coefficients. In moments of any fixed order of weighted sums with
bounded real weights we can replace
\[
 P(-\beta_i U)\quad\text{by}\quad
 P(-n_i v-\gamma_i U),                                      \tag{11}
\]
averaging also over an independent uniform \(v\in[0,1]\), with
an exponentially small absolute error. This remains true with
an extra factor \(e^{\mathrm i\theta U}\) and any fixed number
of other trigonometric terms of polynomial degree in frequencies
bounded by \(e^{-\delta n}\min_i C n_i\), for fixed
\(\delta>0,\theta\in\mathbb R\).

Indeed expand the products. If the combination of \(n_i\)'s is
zero the term is unchanged. Otherwise the new integral is zero.
In the original integral (10), with \(\epsilon\) much smaller
than \(\rho,\delta\), dominates all remainders in (9) and the
extra frequencies. The resulting frequency is exponentially
large, so direct integration gives the bound even after summing
polynomially many terms. If there are no extra frequencies,
no \(\delta\) is needed.

### Uniform moment bounds and approximation

For any sublist of \(l\) dates in (8) and scalar coefficients
of modulus at most one, the sum of the corresponding sawteeth
has fourth norm \(O(\sqrt l)\). For fixed Fejér polynomials
\(P_M\) of \(f\), replacement by \(P_M\) costs at most
\(\epsilon_M\sqrt l+o(1)\) in second norm, with
\(\epsilon_M\to0\). All statements are uniform in the sublist.
Weighted sums of \(P_M\) have \(L^p\) norm \(O(\sqrt{p l})+o(1)\)
for each fixed even \(p\ge2\), with the constant independent of
\(M,p\) in the leading term.

Here are proofs. For the auxiliary variable in (11), shifts are
arbitrary once \(U\) is fixed. The decomposition
\[
 f(z)=\sum_{j\ge0}2^{-j} g(2^j z),\qquad
 g(z)=f(z)-\tfrac12 f(2z),\qquad g(z+1/2)=-g(z)
\]
bounds the \(p\)-norm by \(O(\sqrt{p l})\). Indeed for each \(j\)
the terms in **decreasing** order of \(i\) are bounded martingale
differences under the filtration revealing \(2^{i+j}v\bmod1\),
because \(v_2(n_i)=i\). Use the conditional exponential bound
and sum over \(j\), as in [the full-period proof, (5)](COLLATZ_BUDGET_BROWNIAN.md).
A Fejér convolution preserves this bound by averaging the shifts.
The second norm of the error for \(f-P_M\) is \(o_M(1)\sqrt l\):
split its Fourier series by \(j=v_2(|h|)\). At fixed \(j\)
the supports for distinct \(i\) are disjoint. Sum the resulting
Parseval bounds in \(j\), using domination by \(O(2^{-j})\)
from the \(O(1/|h|)\) Fourier bound and coefficientwise convergence.

To apply (11) also to \(f\), first approximate by the Fejér
polynomial of degree \(\lceil n^{16}\rceil\). The periodic
second norm error is \(O(n^{-8})\) by Parseval and the fourth
norm error \(O(n^{-4})\) by boundedness. Dilation by any
\(\beta_i\ge1\) on \([0,1]\) costs at most a factor two in
these norms by counting periods. Thus the sum of the individual
errors is negligible. Apply (11) to the fourth powers of these
polynomial sums and to the squared differences of the two
polynomial approximations. This proves the claims.

## Summing the contributions of different height ranges

For fixed \(0<\eta<1\) first keep \(i\le(1-\eta)T\). The lower
height and frequency bounds hold with \(n=T\) and any sufficiently
small fixed \(\rho<c\eta\). The range of
\(T^{-1}\log(x_i/\min_j x_j)\) has bounded length because step
ratios lie between \(1/2\) and 2. Thus finitely many strips of
width at most \(\rho/4\) suffice for (8).

For later use the fourth norm of a sawtooth sum on **any**
interval of \(l\) dates in the original path is \(O_c(\sqrt l)\).
To see this, split the path by \(2^j\le T-i<2^{j+1}\) and
divide each piece into a bounded number of consecutive subblocks
of length at most \(\min(1,c/(8\log2))2^j\), rounding up.
On a subblock of length \(n\), (8) and the other hypotheses hold
with \(\rho=c\) for large \(n\), using local indices and the
original common prefactor as in (9). Bounded lengths cost only
a constant. Apply the sublist bound to intersections with the
interval. The sum of the square roots of their lengths is
\(O_c(\sqrt l)\) by geometric summation for complete pieces
and Cauchy–Schwarz for at most two partial pieces.
Thus terminal pieces of relative length \(\eta\) can be removed
at normalized second norm cost \(O_c(\sqrt\eta)\), even for
bounded coefficients. This fourth norm bound also gives tightness
of linearly interpolated normalized sums by the fourth moment
criterion, using linearity within a mesh cell.

To use (11) across the strips, pass to a further subsequence
with a limiting distribution of the bounded scaled log heights
on the retained dates. Choose strip boundaries that are not
atoms and trim a width \(\delta>0\) on both sides of each
internal boundary. Choose the new boundaries also off atoms.
The discarded fraction tends to zero as \(\delta\downarrow0\)
after \(T\to\infty\), and the normalized second norm cost tends
to zero by the finite number of sublist bounds. We may choose
a sequence of such trims and extract joint limits of the word
measures restricted to each strip. A fixed lag \(d\) can cross
these boundaries on only \(o(T)\) dates, since the scaled log
heights change by \(O(d/T)\). All arguments below apply for
a fixed trim. Strips of larger height have exponentially smaller
frequencies, as required in (11).

## The conditional law in one strip

Fix a real step function \(b\) on \([0,1]\) with finitely many
jumps and put \(b_i=b(i/T)\). Use \(P=P_M\) fixed. In one
trimmed strip \(J\), the auxiliary sum is
\[
           Y=\sqrt{12/T}\sum_{i\in J} b_i P(-n_i v-\gamma_i U).
\]
Its conditional expectation in \(v\) is zero. We show that its
conditional moments are asymptotically Gaussian, uniformly in
the shifts, with its own conditional variance \(C_{J,T}(U)\).

Group the summands in the Fourier expansion by
\(m=v_2(|h|n_i)=i+v_2(|h|)\), and let \(X_m\) be the real
sum in this group. In decreasing order of \(m\) these are
martingale differences by the two-lift argument above. Each is
\(O_{M,b}(T^{-1/2})\), since a group uses at most
\(1+\lfloor\log_2 M\rfloor\) dates. Moreover
\[
       \left\|\sum_m X_m^2-C_{J,T}(U)\right\|_{L^2(v)}
                                     \ll_{M,b} T^{-1/2}.     \tag{12}
\]
Indeed each nonconstant product frequency in the squares,
up to sign, is \(h n_i+h'n_{i+d}\) with \(d\le\log_2 M\).
It equals \(2^i 3^{T-k_i-d}\) times a nonzero integer from
a finite list depending only on \(M\), by the formula for
\(n_i\). Its valuation determines \(i\) up to boundedly many
choices. Thus each nonzero frequency occurs boundedly often,
and Parseval over \(O_M(T)\) terms of size \(O_{M,b}(1/T)\)
proves (12). Constant terms sum to the conditional variance by
orthogonality.

For fixed real \(\theta\), successive conditioning gives
\(\mathbb E_v\prod_m(1+\mathrm i\theta X_m)=1\).
The product has bounded modulus because the sum of squares is
uniformly bounded. Expansion of its logarithm, with total error
\(O_{M,b,\theta}(T^{-1/2})\), and (12) give
\[
 \mathbb E_v e^{\mathrm i\theta Y}
                 =e^{-\theta^2 C_{J,T}(U)/2}+o(1).
\]
This is the bounded martingale calculation used in
[the Brownian proof, (7)](COLLATZ_BUDGET_BROWNIAN.md).
Uniform moment bounds of every order give the same comparison
for every fixed moment. More explicitly, on any putative
exceptional sequence of shifts one could extract a convergent
variance subsequence and then use uniform integrability.

### Computing the variance

Write \(P(v)=\sum_h c_h e^{2\pi\mathrm i h v}\).
The diagonal term is \(12\|P\|_2^2 T^{-1}\sum_{i\in J} b_i^2\).
A pair \(i,i+d\) in the strip contributes twice
\[
 \frac{12 b_i b_{i+d}}{T}
 \sum_{\ell\ne0} c_{-p\ell}c_{q\ell}
  e^{-2\pi\mathrm i\ell(q\beta_{i+d}-p\beta_i)U},              \tag{13}
\]
since \(n_{i+d}/n_i=p/q\) and only opposite harmonics in that
ratio survive integration over \(v\). In particular only
\(d\le\log_2 M\) can occur. At fixed \(d\) one may replace
\(b_i b_{i+d}\) by \(b_i^2\) at negligible total cost.

For bounded \(z_i\) the exponentials in (13) converge in the
averages to the integrals of \(e^{2\pi\mathrm i\ell\kappa_w z U}\)
against the restricted word measures by (5), using cutoffs
off atoms. The portion \(z_i>L\) has vanishing second norm
in \(U\) as \(L\to\infty\) after \(T\to\infty\).
Indeed the absolute residual frequencies for each fixed word
and harmonic are \((|\ell|\kappa_w+o(1))z_i\).
In the squared integral, pairs separated in frequency by more
than \(\sqrt L\) cost \(O(L^{-1/2})\) in total. Closer pairs
lie in relative bands of width \(O_w(L^{-1/2})+o(1)\), and
(6) applies. Thus \(C_{J,T}\) converges in \(L^2(U)\) to a
bounded continuous function \(C_J(U)\) given by this finite
sum of integrals and the diagonal term. Conditional moments
converge in every finite \(L^p(U)\) to the moments of a centered
normal of variance \(C_J(U)\), by boundedness.

### Joining strips without assuming independence

Return to the actual polynomial sums in \(U\) in the different
strips. Take arbitrary fixed moments of them jointly, with a
continuous test function of \(U\). Begin with the highest
frequencies, hence the smallest heights. Approximate the test
uniformly by finite sums of exponentials with real frequencies.
The error costs at most a constant times the uniform error by
Hölder and the moment bounds. Apply (11) just to that strip,
expanding all lower frequency factors as extra terms. There
are only polynomially many products, so the error still vanishes.
After integration in \(v\), replace its conditional moment by
the continuous limiting Gaussian moment using Cauchy–Schwarz
and the bounded higher moments of the other sums. This gives
a new continuous test function. Iterate down the strips.
The limiting moments are therefore those of conditionally
independent centered Gaussians given \(U\), with variances
\(C_J(U)\). These moments determine the joint law, for example
by the exponential moments of the bounded-variance Gaussian
mixture and compact support of \(U\).

Summing the variances removes the strip labels, up to the
discarded dates. For fixed \(\eta,M\) send the trim to zero. The omitted strip
boundary terms cost at most a constant depending on \(M,b\)
times the discarded proportion in the variance. Then send
\(M\to\infty\) using the second norm approximation on the fixed
finite number of strips, and finally send \(\eta\downarrow0\)
using the uniform terminal bound.

For \(f\) the limiting coefficients satisfy
\(c_{-p\ell}c_{q\ell}=1/(4\pi^2pq\ell^2)\).
The same expression bounds the absolute products for the
Fejér polynomials. Thus the series is dominated after summing
lags by \(\sum_{d\ge1}2^{-d}\) times a constant. The elementary
Fourier series
\[
       12\sum_{\ell\ne0}
               \frac{e^{2\pi\mathrm i\ell v}}{4\pi^2\ell^2}
                      =1-6\{v\}(1-\{v\})
\]
follows by two integrations by parts. The resulting variance
for the step function \(b\) is \(\int b^2\,dV_U\) with (4).
The clock is continuous in \(u\) by dominated convergence,
and Lipschitz in \(s\) by the time marginals and summability.
Nonnegativity of the limiting variances for interval indicators
gives monotonicity, first almost everywhere in \(u\) on rational
intervals, then everywhere by continuity. The step functions
give the finite dimensional laws by linear combinations of
increments. Tightness and the fourth moment bounds proved
above finish the proof of (4), including convergence of second
moments. The further strip extraction does not affect the
answer, which uses only the original word measures.

## Two mixed examples

**Corollary (balanced words at the square scale).** Put
\(\alpha=\log_3 2\) and prescribe the first \(T\) bits by
\(w_i=\lfloor(i+1)\alpha\rfloor-\lfloor i\alpha\rfloor\).
Choose the unique start \(2^T<x_0\le2^{T+1}\) with that word
and use \(N=x_0^2\). The endpoint in (2) tends to a non-Gaussian
centered normal variance mixture. Its limiting fourth moment
exceeds three times the square of its limiting variance.

Indeed each shortcut parity word selects one residue modulo
\(2^T\), since changing the next free bit changes the current
value by an odd multiple of that bit after the prescribed
halvings. On this word \(A_i=3^{-\{i\alpha\}}\) lies in
\([1/3,1]\), and the affine formula gives
\(x_i=A_i x_0+O(T)\). Thus \(z_i=3^{2\{i\alpha\}}+o(1)\)
uniformly and (1) holds. Every fixed local word is a piecewise
constant function of \(\{i\alpha\}\) with finitely many
discontinuities. Equidistribution of the irrational rotation
on each macroscopic time interval gives convergence of all the
measures, with all mass in \(1\le z\le9\). The assertion about
the fourth moment of the **limiting law** follows from strict
variance mixing and the Gaussian fourth moment formula.
In fact the clock here is \(s V_u(1)\), because each limiting
measure factors with uniform time marginal up to its mass.

For a contrasting periodic word take \(10\) repeated, choosing
the start in the same interval. Then
\(x_i\asymp 2^T(3/4)^{i/2}\) by the affine formula, and (1)
holds at \(N=x_0^2\). Only boundedly many dates have
\(x_i\ge\epsilon\sqrt N\) for any fixed \(\epsilon>0\), so
the ordinary Brownian law holds. Both examples have balanced
budget means at this scale. Their fluctuations distinguish
persistent occupation of the square-height band from a brief
visit. The prescribed starts depend on \(T\), and neither
family asserts an infinite positive orbit of the given word.

## A different regime including low heights

When heights are small on the logarithmic scale of the budget
window, (7) can be used on the **exact** frequencies. This avoids
the lower height assumption and permits arbitrary translations.

**Theorem (subexponential heights).** Take any \(T\) distinct
consecutive inputs greater than 2. Suppose
\[
        \liminf \frac{\log N}{T}>0,\qquad
                  \log X=o(\log N).
\]
Then the [full-period Brownian limit](COLLATZ_BUDGET_BROWNIAN.md)
holds on every interval of \(N\) consecutive nonnegative integer
budgets, uniformly in its location. Here use the original clock
\(L_t/L_T\), \(L_t=\sum_{i<t}Q_{i+1}^{-2}\), and denominator
\(\sqrt{L_T/12}\) in place of \(\sqrt{T/12}\) in (2).
In particular if \(X=e^{o(T)}\), every fixed exponential width
\(N=\lceil e^{cT}\rceil\), \(c>0\), suffices.

To prove this, put \(\alpha_i=Q_i-Q_{i+1}\) and write
\[
 \alpha_i=\frac{3^{k_i}}{2^i F(B_0)}G_i,\qquad
 G_i=F(B_i)-(3^{w_i}/2)F(B_{i+1}).
\]
For every fixed number of terms with nonzero integer coefficients
\(|h_j|\le T^A\) for any fixed \(A\), we have
\[
       \sum_j h_j\alpha_{i_j}\ne0
       \quad\Longrightarrow\quad
       \left|\sum_j h_j\alpha_{i_j}\right|\ge N^{-o(1)}.       \tag{14}
\]
Indeed remove vanishing subsums and clear the denominators of the
remaining \(G_{i_j}\) by their product \(D\). Each numerator and
denominator has size \(X^{O(1)}\) by the displayed formulas,
since \(x_T\le2X\). Apply (7) to the integers
\(y_j=h_j2^{T-i_j}3^{k_{i_j}}D G_{i_j}\).
Their maximum is at most \(N^{O(1)}\) and their combined factor
outside \(S\) is at most \(T^{O(1)}X^{O(1)}=N^{o(1)}\).
Undoing the common scaling gives a lower bound
\(N^{-o(1)}\max_j |h_j\alpha_{i_j}|\) since the exponent in
(7) is arbitrary. Here \(Q_i\gg1\) by
[distinct-state packing](COLLATZ_BUDGET_BROWNIAN.md) and
\(\alpha_i\gg1/X\). This proves (14).

Let \(u\) be continuous uniform on the translated interval and
\(K=\lfloor u\rfloor\). For any fixed order \(k\) the joint
moments of \(k\) centered sawteeth
\(f(-\alpha_i u+\theta_i)\) differ from their full-period
counterparts by less than any prescribed negative power of \(T\)
eventually, uniformly over dates and shifts. First replace \(f\)
by a Fejér polynomial of degree \(T^A\) with \(A\) chosen large
enough. The individual first norm errors are \(O(T^{-A/2})\)
by the periodic second norm bound, since \(N\alpha_i\gg N/X\)
and a full period also contains complete turns. The products
are uniformly bounded. On expansion each zero frequency gives
the same term in both averages, and each other frequency gives
zero in the full period and \(O(N^{-1+o(1)})\) on the interval
by (14). Polynomially many terms are harmless.

This is the moment transfer required in the
[translated interval proof](COLLATZ_BUDGET_WINDOWS.md).
In detail, summing over at most \(T^k\) terms transfers every
fixed moment of each bounded-coefficient linear sum and the
fourth moment bounds on all increments. The sign and maximal
partial sum arguments there therefore still apply. In the
rounding feedback estimate each crossing indicator differs
in mean from the uniform phase estimate by \(O(X/N)\) by
counting periods, with \(TX/N=o(1)\). This gives the same
uniform \(o_{\mathbb P}(\sqrt T)\) path comparison. The Gaussian
moment limits and tightness then follow as in that proof.

The two regimes here do not cover every relation between
\(X,T,N\). In particular we have no general square-height
criterion for paths with repeated returns from very large to
very small heights. All probability statements vary the initial
budget. They do not prove a finite budget suffices for arrival
at 1.
