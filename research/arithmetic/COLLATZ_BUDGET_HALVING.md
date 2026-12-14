# Two budget thresholds on a run of halvings

Take \(x_0=2^{T+1}\) and the \(T\) shortcut steps ending at 2.
This family consists entirely of ordinary convergent paths.
It tests the transfer from averaging over an arithmetic period
to sampling bounded integers. For a budget uniform below the
starting height, the leading mean already agrees with the full
period prediction, yet the endpoint variance is asymptotically
**twice** the full period prediction.

Use the [finite interval notation](COLLATZ_BUDGET_WINDOWS.md).
In particular \(E_t=Q_tK-I_t,\ S_t=\sum_{i<t}Q_{i+1}^{-1}\),
\(m_t=Q_t S_t/2\), and \(L_t=\sum_{i<t}Q_{i+1}^{-2}\).
Take \(K\) uniform on \(0,\ldots,N-1\), \(N/T\to\infty\).

**Theorem (halving paths).** Suppose \(\log_2 N/T\to\lambda\)
in \([0,\infty]\). Put
\[
 A=(T-\log_2 N)_+,\quad
 a=(1-\lambda)_+,\quad b=(1-\lambda/2)_+ .
\]
When \(\lambda=\infty\) take \(a=b=0\). The process interpolated
linearly on \(s=t/T\) with values
\[
    \frac{E_t/Q_t-S_t/2-\min(t,A)/2}{\sqrt{T/12}}             \tag{1}
\]
converges in law in \(C[0,1]\) to \(W(V(s))\), where \(W\) is
standard Brownian motion and
\[
              V(s)=3(\min(s,b)-a)_++(s-b)_+.                \tag{2}
\]
If \(\lambda>0\), the first two moments at every fixed time
also converge.

In particular \(E_T/(Q_T S_T)\to(1+a)/2\) in probability.
The [full-period Brownian limit](COLLATZ_BUDGET_BROWNIAN.md)
with its original centering and clock holds for these initial
intervals if and only if \(\liminf \log_2 N/T\ge2\).
The corresponding condition for just the full-period leading
mean is \(\liminf \log_2 N/T\ge1\).

| Range of dates \(s\) | Mean loss per step in \(E_t/Q_t\) to first order | Variance rate in units of \(1/12\) |
|---|---:|---:|
| \(0<s<a\) | 1 | 0 |
| \(a<s<b\) | \(1/2\) | 3 |
| \(b<s<1\) | \(1/2\) | 1 |

The entries describe macroscopic increments within the indicated
ranges. Empty ranges are omitted. At \(N=2^{T+1}\) we have
\(a=0,b=1/2\), so \(V(1)=2\).

## The two scales in a single multiplier

Write \(x=x_i=2^{T+1-i}\) and \(g(x)=30xF(30x+1)\). Then
\[
 \begin{split}
 Q_i&=g(x_i)/g(x_0),\\
 g(x)&=1-\frac1{30x}+\frac1{900x^2}+O(x^{-3}),\\
 \beta_i:=N(Q_i-Q_{i+1})
   &=\frac{N}{g(x_0)}
      \left(\frac1{30x}-\frac3{900x^2}+O(x^{-3})\right).
                                                               \tag{3}
 \end{split}
\]
Thus \(S_t=t+O(1), L_t=t+O(1)\) uniformly by geometric summation.
The first term in \(\beta_i\) becomes visible at \(x\asymp N\).
It doubles at each step. The second term becomes visible at
\(x\asymp\sqrt N\) and breaks this doubling.

Let \(u\) be uniform on \((0,1)\) and \(K=\lfloor Nu\rfloor\).
Discard all dates with \(x_i<T^{12}\), or for which either
\(N/x_i\) or \(N/x_i^2\) lies in \([T^{-12},T^{12}]\).
This costs \(O(\log T)\) bounded terms uniformly in all partial
sums. Of the retained dates call the ones with \(N/x_i<T^{-12}\)
inactive. They number \(A+O(\log T)\) and precede the others.
On them \(\{q_i I_i\}=1+O(T^{-12})\) when \(K>C T\) for a
sufficiently large absolute \(C\). Indeed \(Q_iK-i>0\) then
and \(0<e_i I_i\ll N/x_i\). The excluded probability is
\(O(T/N)\), exponentially small if \(\lambda>0\).

All remaining dates are active. Call them early or late
according as \(N/x_i^2<T^{-12}\) or \(N/x_i^2>T^{12}\).
After dividing dates by \(T\) these two intervals tend to
\([a,b]\) and \([b,1]\) up to empty ranges. On both, (3) gives
\(\beta_i\gg T^{12}\) and \(\beta_{i+1}/\beta_i=2+O(T^{-12})\)
for consecutive retained dates. In particular along the active
list the ratio is at least \(3/2\) for large \(T\).
The replacement in [(4) of the finite interval proof](COLLATZ_BUDGET_WINDOWS.md)
here has phase shift \(O(T/x_i)=O(T^{-11})\). Crossing an integer
has probability \(O(T^{-11})\) per date since \(\beta_i>1\).
Even the sum of the second norms of the errors tends to zero.
Also \(\sum_i|Q_{i+1}^{-1}-1|=O(1)\). Consequently the numerator
of (1), uniformly in \(t\), is
\[
       \sum_{\substack{i<t\\i\ {\rm active}}} f(-\beta_i u)
           +o_{\mathbb P}(\sqrt T),\qquad f(v)=\{v\}-1/2.     \tag{4}
\]
The maximum error divided by \(\sqrt T\) tends to zero also in
second norm when \(\lambda>0\).

## Bounds for real frequencies

We give details because the \(\beta_i\) need not be integers.
The two-frequency criterion in
[Aistleitner and Berkes, Theorem 1.1](https://doi.org/10.1007/s00440-008-0190-6)
concerns integer sequences with Hadamard gaps. Here near
cancellations on a real interval matter too.

For any sublist of \(l\) active dates and bounded deterministic
coefficients \(|d_i|\le1\),
\[
 \left\|\sum_i d_i f(-\beta_i u)\right\|_4\ll\sqrt l .          \tag{5}
\]
Moreover \(f\) can be replaced by its mean-zero Fejér polynomials
\(p_M\) of degree \(M\), with second norm cost at most
\(\epsilon_M\sqrt l+O(T^{-10})\), where \(\epsilon_M\to0\)
uniformly as \(T\to\infty\).

To verify these statements let \(P_j\) be averaging on dyadic
cells of length \(2^{-j}\) in \([0,1]\), and set
\(D_j=P_j-P_{j-1}\) for \(j\ge1\). For any bounded, mean-zero,
periodic function \(h\) with bounded variation, put
\(H_i=h(-\beta_i u)\), \(k_i=\lfloor\log_2\beta_i\rfloor\).
The following bounds hold with constants uniform when the
supremum norms and variations are bounded:
\[
 \|P_j H_i\|_\infty\ll2^{j-k_i}\quad(j\le k_i),\qquad
 \|H_i-P_j H_i\|_p\ll_p 2^{(k_i-j)/p}\quad(j\ge k_i).
\]
For the first, integrate complete periods. For the second,
the integral of the oscillation on all cells is bounded by the
cell length times total variation \(O(\beta_i)\), and the
oscillation is bounded. The means \(P_0 H_i\) have total
absolute value \(O(T^{-12})\) by geometric growth.

At fixed \(j-k_i=r\) the differences \(D_j H_i\) can be grouped
into boundedly many lists of martingale differences in increasing
\(j\), since the \(k_i\) have bounded multiplicity. For \(p=2,4\)
their sum with coefficients has norm
\(O_p(\sqrt l\,2^{-|r|/p})\). For \(p=2\) use orthogonality.
For \(p=4\), if each difference has norm at most \(D\), expansion
of the fourth power after adding one difference to a partial sum
of fourth norm \(U\) gives at most
\(U^4+6U^2D^2+4UD^3+D^4\) by conditioning and Hölder.
Induction gives fourth norm at most \(4\sqrt l D\).
Summing over \(r\) proves (5). For \(h=f-p_M\) both variation
and supremum norm stay bounded by convolution with the positive
Fejér kernel. For each fixed \(r\) the individual second norms
also tend uniformly to zero since
\(\|H_i\|_2\le\sqrt2\|h\|_{L^2(\mathbb T)}\) and \(P_j\)
is a contraction. Dominated summation proves the approximation.

## The limit for a fixed trigonometric polynomial

Let \(p=p_M\) be fixed and \(d_i=d(i/T)\) for a fixed bounded
step function \(d\) with finitely many jumps. We compute the law
of \(T^{-1/2}\sum d_i p(-\beta_i u)\) on active dates. Work
separately in the early and late ranges when cutting blocks,
retaining their joint sum. Use blocks of length
\(l=\lceil(\log T)^2\rceil\) separated by discarded gaps of
\(\lceil100\log T\rceil\) dates, discarding a gap at range
boundaries too. End blocks may be shorter. The \(o(T)\)
discarded active terms have normalized second norm \(o(1)\)
by the argument of (5).

Write \(Y_j\) for the normalized sum in block \(j\). Choose
a dyadic level \(m_j=\lceil\log_2\max_{i\in j}\beta_i\rceil
+\lceil6\log_2 T\rceil\), and \(m_0=0\) before the first block.
Then
\[
 X_j=P_{m_j}Y_j-P_{m_{j-1}}Y_j,\qquad
 \|X_j-Y_j\|_\infty\ll_{p,d} l T^{-6}/\sqrt T .
\]
Indeed use the derivative of \(p\) on the fine cells and the
complete-period bound on the coarse cells. The gaps increase
frequency by at least \((3/2)^{100\log T}\) and the very first
frequency is \(\gg T^{12}\). These \(X_j\) are martingale
differences with maximum \(O_{p,d}(l/\sqrt T)\). Both the sums
and the sums of squares change by \(o(1)\) uniformly.

We show that the sum of squares tends in probability to
\[
 \sigma_p^2=
 \left(\|p\|_2^2+2\sum_{d'\ge1}\int_0^1 p(v)p(2^{d'}v)\,dv\right)
                    \int_a^b d(s)^2\,ds
       +\|p\|_2^2\int_b^1 d(s)^2\,ds.                        \tag{6}
\]
The series is finite for fixed \(p\). Expand \(\sum_jY_j^2\).
Each product has coefficient \(O_{p,d}(1/T)\) and, apart from
sign, frequency
\[
 \omega=h\beta_i+h'\beta_{i+d'},\qquad
        0<|h|,|h'|\le M,\quad 0\le d'<l .
\]
Only pairs within a block occur.

* Choose a fixed \(D\) with \((3/2)^D>2M\). For \(d'\ge D\)
  absolute frequencies are comparable to the later \(\beta\).
  The same holds for \(d'<D\) when \(h+2^{d'}h'\ne0\), by (3).
* When \(h+2^{d'}h'=0\), equal dates give the constant
  contribution \(\|p\|_2^2\) after summing opposite harmonics.
  For \(0<d'<D\), the first terms of (3) cancel. The second
  terms have nonzero coefficient proportional to
  \(h+4^{d'}h'\), so \(|\omega|\asymp_M N/x_i^2\).
  On early dates this is \(O_M(T^{-12})\), and the exponential
  may be replaced by 1. On late dates it is \(\gg_M T^{12}\).

All remaining large frequencies contribute \(o(1)\) in second
norm. Indeed there are \(O_M(Tl)\) terms and each dyadic band
of absolute frequencies contains \(O_M(l)\) terms. For the
first group this follows by geometric growth at the later date,
with at most \(l\) partners per date. For the last group use
growth by four of \(N/x_i^2\) and bounded \(d'\). In the
squared integral pair the terms in the same or adjacent bands
trivially, at total cost \(O_{p,d}(l^2/T)\). All other pairs
have frequency difference \(\gg_M T^{12}\), costing
\(O_{p,d}(l^2 T^{-12})\) by integrating exponentials.
The constants retained from the early pairs sum to the
correlations in (6), with a factor two for the two orders.
At each fixed lag, gaps, boundaries and jumps of \(d\) affect
only \(o(T)\) dates. Riemann summation proves (6).

For \(\sigma_p^2>0\), apply
[McLeish, Theorem 2.3](https://doi.org/10.1214/aop/1176996608)
to \(X_j/\sigma_p\). The maximum tends uniformly to zero
and the sum of squares tends to one in probability. Equivalently,
stop after the first time the sum of normalized squares exceeds
two. Stopping changes the array with probability \(o(1)\) and
bounds the stopped sum of squares by \(2+o(1)\). For the stopped
differences \(Z_j\), conditioning gives
\(\mathbb E\prod(1+\mathrm i t Z_j)=1\). Its modulus is bounded
by \(\exp(t^2\sum Z_j^2/2)\). Expanding the logarithm with
remainder \(O_t(\max|Z_j|\sum Z_j^2)\) gives the standard
normal characteristic function in the limit. For zero variance
use orthogonality and convergence in mean of the sum of squares.

Finally \(p_M\to f\) in second norm. The correlations at lag
\(d'\) are \(O(2^{-d'})\) uniformly in \(M\), by the
\(O(1/|h|)\) Fourier bound and the opposite harmonic relation.
Their limits are \(2^{-d'}/12\) by the
[Franel identity](COLLATZ_BUDGET_FLUCTUATIONS.md). Thus the
two variance rates in (6) tend to \(1/4\) and \(1/12\).
The approximation after (5) transfers the Gaussian limits to
\(f\). Using step functions for linear combinations of increments
gives the finite dimensional laws in (2). The bound (5) gives
tightness by the fourth moment criterion after interpolation,
as well as uniform integrability of squares for the linear sums.
Equation (4) finishes the proof of (1)–(2).

For the threshold assertions, \(L_t=t+O(1)\) makes the two
clocks asymptotically identical. If \(\lambda\ge2\) the extra
centering vanishes eventually and \(V(s)=s\). If \(\lambda<1\)
the first-order mean already differs. For \(1\le\lambda<2\)
the variance at time one has factor \(1+2b>1\), unaffected by
a deterministic change of centering. More explicitly, on any
subsequence the omitted shift at time one either has a bounded
subsequence with a finite limit, giving a translated normal of
the wrong variance, or diverges along a further subsequence,
violating tightness. Applying these conclusions to all limit
points of \(\log_2 N/T\) proves the stated equivalences.

These thresholds belong to the run of halvings. The proof uses
its precise second-order term. No general shortcut path is
assumed to have the same threshold.
