# A Brownian limit for rounding along a Collatz path

Run the integer budget with a single initial amount, with no
record changes and no restarts. On **every** long segment of
distinct inputs the accumulated rounding error, centered and
rescaled below, has a Brownian limit. The probability space is
the choice of the initial budget over an exact period. There is
no distribution on Collatz starts or parity words.

The key is arithmetic separation in the **2-adic** valuation of
the frequencies of the losses. They need no growth or separation
in real size. Large deviations from the expected valuation can
occur, but cannot cluster. After dealing with these exceptional
indices, only pairs at bounded time separation can contribute
to the same martingale difference at a fixed Fourier cutoff.
For such pairs the factors of the denominator away from 2 and 3
bound the number of occurrences of any given nonzero frequency.

## Statement

Let \(x_0,\ldots,x_T\) be a shortcut Collatz segment. Assume the
\(T\) inputs \(x_i,\ 0\le i<T\), are distinct and greater than 2.
Write \(w_i=x_i\bmod 2,\ k_i=\sum_{j<i}w_j\) and
\[
 x_{i+1}=(3^{w_i}x_i+w_i)/2,\quad B_i=30x_i+1,\quad
 F(B)=(B^3-31^3)/B^4.
\]
Use the [record-free rule](COLLATZ_BUDGET_FLUCTUATIONS.md)
\[
 q_i=\frac{3^{w_i}F(B_{i+1})}{2F(B_i)},\quad e_i=1-q_i,\quad
 Q_t=\prod_{i<t}q_i=\frac{3^{k_t}F(B_t)}{2^t F(B_0)}.
\]
We use the [balance and packing estimates](COLLATZ_BALANCE.md)
in the form [already proved in (5)](COLLATZ_BUDGET_FLUCTUATIONS.md)
\[
   0<e_i<1/2,\qquad Q_t\ge c_*>0,\qquad
   \sum_{i<T} e_i^{49/50}\ll 1.                               \tag{1}
\]
Take \(K\) uniform on \(0,\ldots,D_T-1\), where \(D_T\) is the
least common multiple of the reduced denominators of \(Q_0,\ldots,Q_T\).
Define
\[
 I_0=K,\quad I_{i+1}=\lfloor q_i I_i\rfloor,\quad
 E_t=Q_tK-I_t,\quad a_i=Q_{i+1}^{-1},\quad
 m_t=\frac{Q_t}2\sum_{i<t}a_i,\quad L_t=\sum_{i<t}a_i^2 .
\]
Keep a zero balance at zero. Each \(E_t\) is periodic in \(K\)
with period \(D_T\), by translating the floors successively.

**Theorem (one initial budget).** As \(T\to\infty\), along any
sequence of such segments, the continuous process interpolated
linearly between the points
\[
  \left(\frac{L_t}{L_T},\
        \frac{E_t-m_t}{Q_t\sqrt{L_T/12}}\right),
             \qquad 0\le t\le T,                             \tag{2}
\]
converges in distribution in \(C[0,1]\) to standard Brownian motion.
The fourth moments of its supremum norm are bounded absolutely.
In particular
\[
 \mathbb E E_T=m_T+o(\sqrt T),\qquad
 A_T:=\operatorname{Var} E_T
     =\frac{Q_T^2}{12}\sum_{i<T}Q_{i+1}^{-2}+o(T).             \tag{3}
\]
The errors are uniform in the segment. This gives
\(A_T\asymp T\) at every sufficiently large depth. The main term
is the variance obtained from independent uniform errors, even
though the exact finite laws can
[differ after two steps](COLLATZ_BUDGET_RESPONSE.md).

For comparison, [Aistleitner, Berkes and Seip, Lemma 4 and the
following discussion](https://arxiv.org/pdf/1210.0741) study
maximal inequalities for dilated functions and the Franel
covariance. [Aistleitner and Berkes, Theorem 1.1](https://doi.org/10.1007/s00440-008-0190-6)
use counts of solutions to two-frequency equations for a central
limit theorem under Hadamard gaps. Here we have a different
triangular array at each depth, in time order, without those
gaps. We prove the estimates directly. The characteristic function
argument is the bounded case of the method of
[McLeish, Theorems 2.1 and 2.3](https://doi.org/10.1214/aop/1176996608).

## Frequencies and their exceptional valuations

Put \(n_i=D_T(Q_i-Q_{i+1})\), positive integers. Write
\[
 b_i=v_2(G_i),\qquad
 G_i=F(B_i)-3^{w_i}F(B_{i+1})/2.
\]
Then
\[
 n_i=\frac{D_T}{F(B_0)}\frac{3^{k_i}}{2^i}G_i,\qquad
 v_2(n_i)=v_2(D_T/F(B_0))-i+b_i.                              \tag{4}
\]
The \(b_i\) are nonnegative since \(B_i,B_{i+1}\) are odd and
the numerator of \(F\) is even there.

**Lemma (sparse exceptional valuations).** In a block of at most
\(H\) consecutive dates at most an absolute constant have
\(b_i\ge H\), for each integer \(H\ge1\). In particular among
\(H\le b_i<2H\) each valuation \(v_2(n_i)\) has bounded multiplicity,
and there are \(O(1+T/H)\) such dates.

For \(a=3^{w_i}\) and \(c=1\) or \(29\) respectively, we have
\(2B_{i+1}=a B_i+c\) and
\[
 G_i=\frac{H_a(B_i)}{B_i^4(aB_i+c)^4},\quad
 H_a(B)=c B^3(aB+c)^3+31^3(8a B^4-(aB+c)^4).
\]
Neither degree-six polynomial has a rational root. Their leading
coefficients are nonzero modulo 13, and their values at
\(0,\ldots,12\) modulo 13 are, in order,
\[
 \begin{array}{c|rrrrrrrrrrrrr}
 a=1&5&9&7&2&1&4&11&8&10&5&7&10&12\\
 a=3&2&1&8&6&3&12&7&11&4&2&8&4&10 .
 \end{array}
\]

In a block of length \(l\) starting at \(s\), express every \(B_i\)
as an affine rational function of \(B_s\) by following the given
word. Clearing with \(2^{i-s}\) gives coefficients of size at most
\(\exp(O(l))\). For any seven dates of the same branch form the
integer polynomials \(2^{6(i-s)} H_a(B_i)\) in \(B_s\).
They have no common complex zero. Indeed seven images of a
common zero must repeat among six roots. Between the two equal
images the slope is \(3^k/2^d\ne1\) for some \(d>0\). Its affine
map has a rational fixed point, contradicting the root test.

Consequently an integer linear combination with integer polynomial
coefficients yields a nonzero constant of size \(\le\exp(C l)\)
for an absolute \(C\). To see the bound, use successive polynomial
Bézout identities over the rationals. At each of the six gcd steps
the two multipliers can have degree at most six, so degree 36
suffices for the final multipliers. Equating coefficients gives
a consistent system for the constant 1 of bounded dimension.
Solve on independent columns and clear a nonzero minor. Its
determinant has the asserted bound. On evaluation at the actual
\(B_s\), each of seven dates with \(b_i\ge H\) would make this
constant divisible by \(2^H\). Thus a block of length a sufficiently
small fixed fraction of \(H\) has at most six such dates per branch.
Partition into boundedly many blocks, treating bounded \(H\)
trivially. Finally, equal valuations in (4) within the stated band
force the indices into a block of length \(H\).

## A maximal estimate in chronological order

Let \(v\) be uniform on \([0,1)\) and \(f(z)=\{z\}-1/2\).
For arbitrary real shifts \(\theta_i\) and bounded real coefficients
\(|d_i|\le1\) we claim
\[
 \left\|\max_{t\le T}
      \left|\sum_{i<t}d_i f(\theta_i-n_i v)\right|\right\|_4
        \ll \sqrt T.                                         \tag{5}
\]
The same bound with \(\sqrt l\) holds on any interval of length \(l\).
On the whole segment the portion with \(b_i\ge B\), for a dyadic
integer \(1\le B\le T\), has bound \(O(\sqrt{T/B})\).

Here are details. Split \(b_i=0\) and the bands
\(H\le b_i<2H\) for dyadic \(H\le l\), leaving at most a constant
number of terms with \(b_i\ge 2^{1+\lfloor\log_2 l\rfloor}\).
In each band partition dates into a bounded number of lists in
which the valuations \(v_2(n_i)\) decrease strictly in chronological
order. Indeed the ordinal position among band dates in each
successive block of length \(H\), together with block parity,
suffices by the lemma and (4). The zero band already has this order.

On each list use the expansion
\[
 f(z)=\sum_{j\ge0} 2^{-j} g(2^j z),
 \qquad g(z)=f(z)-\tfrac12 f(2z).
\]
The identity telescopes, and \(g(z+1/2)=-g(z)\).
At fixed \(j\) the terms form bounded martingale differences.
A function of \(2^m v\bmod1\), \(m=v_2(n_i)+j\), of this form
has mean zero conditional on \(2^{m+1}v\bmod1\), by the two
equiprobable lifts. All preceding terms are measurable there.
For a list of length \(s\) the maximal partial sum at fixed \(j\)
has fourth norm \(O(2^{-j}\sqrt s)\). For instance, conditional
symmetry bounds the exponential moment at each step by
\(\exp(C\lambda^2 4^{-j})\). Stopping the resulting exponential
supermartingale at the first crossing of either signed threshold
gives a two-sided tail \(2\exp(-c u^2 4^j/s)\) at height \(u\).
Integrate and sum over \(j\). Summing the list bounds over bands
costs \(O(\sum_{H\le l,\ H\ {\rm dyadic}}\sqrt{l/H})=O(\sqrt l)\).
This proves all parts of (5).

## Why the quadratic variation concentrates

**Lemma (bounded separation in time).** Fix \(d\ge0\) and nonzero
integers \(h,h'\). Apart from the identity \(d=0,\ h+h'=0\),
each integer, including zero, occurs only \(O_{d,h,h'}(1)\)
times among
\[
                        h n_i+h'n_{i+d}.
\]

Fix the word of \(d+1\) branches. After removing the common
factor \(D_T/F(B_0)\) and the factor \(3^{k_i}/2^i\), the expression
is a rational function \(R(B_i)\), the sum of \(hG_i\) and
\(h'3^{k_{i+d}-k_i}2^{-d}G_{i+d}\). It has a pole at \(B_i=0\).
Every subsequent affine image of zero is positive, so the pole
from the first \(F(B_i)\) survives. For \(d=0\) use \(h+h'\ne0\).
This gives a bounded number of zeros by distinctness of the inputs.

Write \(R=P/S\) with coprime-over-\(\mathbb Q\) integer polynomials.
The nonconstant denominator \(S\) divides, up to a fixed integer
factor, a product of fourth powers of the cleared affine forms
\(2^j B_{i+j}\), \(0\le j\le d+1\). On actual inputs the 2 and 3
parts of \(S(B_i)\) are therefore bounded by constants depending
only on the fixed data, since \(B_{i+j}\equiv1\bmod 6\).
The gcd of \(P(B_i)\) and \(S(B_i)\) divides a fixed nonzero
integer by Bézout. Thus the reduced denominator of
\(3^{k_i}2^{-i}R(B_i)\) away from 2 and 3 determines
\(|S(B_i)|\) up to a bounded integer multiplier. For each
prescribed nonzero value there are only boundedly many possible
\(B_i\). Sum over the finitely many words. This proves the lemma.

We now show that, uniformly for the shifts and coefficients in (5),
\[
 \mathbb E\exp\left(\frac{\mathrm i}{\sqrt T}
            \sum_{i<T}d_i f(\theta_i-n_i v)\right)
       =\exp\left(-\frac1{24T}\sum_{i<T}d_i^2\right)+o(1).
                                                               \tag{6}
\]
Any fixed bound on the coefficients is allowed by the same proof.
First discard \(b_i\ge B\), costing \(O(B^{-1/2})\) in normalized
second norm by (5), and then truncate the Fourier series of \(f\)
at \(0<|h|\le M\) to a real polynomial \(p\). For fixed \(B\)
the normalized second norm of this truncation error tends to
zero uniformly as \(M\to\infty\). Indeed group the omitted
harmonics by \(j=v_2(|h|)\). Within each of the boundedly many
lists in a band, the frequency supports for different dates
at fixed \(j\) are disjoint by (4). By Parseval the error after
normalization is bounded by a constant depending on \(B\) times
\[
 \sum_{j\ge0}\left(\sum_{\substack{|h|>M\\v_2(|h|)=j}}
                              |h|^{-2}\right)^{1/2}=o(1),
\]
by domination by \(C2^{-j}\) in each summand.

With \(B,M\) fixed, group the retained normalized trigonometric
terms by \(m=v_2(|h|n_i)\), writing \(X_m\) for the real sum in
one group, including both signs. There are \(O_M(T)\) groups.
Each has size \(O_{B,M}(T^{-1/2})\) since all contributing dates
lie within \(B+\log_2 M\) of each other by (4). In decreasing
order of \(m\) these are martingale differences as in (5).
We claim
\[
 \sum_m X_m^2=
       \frac{\|p\|_2^2}{T}\sum_{i:b_i<B}d_i^2+o_{L^2}(1).      \tag{7}
\]
The same-date opposite harmonics give the displayed term.
All other products have frequencies from the bounded separation
lemma, for only finitely many triples \(d,h,h'\). Each frequency
occurs \(O_{B,M}(1)\) times, including any accidental zero.
There are \(O_{B,M}(T)\) terms of size \(O_{B,M}(1/T)\),
so Parseval gives \(O_{B,M}(T^{-1/2})\) in second norm.

For completeness, \(\mathbb E\prod_m(1+\mathrm i X_m)=1\) by
successive conditioning. This product is bounded in modulus by
\(\exp(\sum X_m^2/2)=O_{B,M}(1)\). Expanding the logarithm gives
\[
 e^{\mathrm i\sum X_m}
    =\prod_m(1+\mathrm i X_m)
       \exp\left(-\tfrac12\sum_m X_m^2+O_{B,M}(T^{-1/2})\right).
\]
Insert (7) and take expectations. Let \(T\to\infty\) first,
then \(M\to\infty\) and \(B\to\infty\), using
\(\|f\|_2^2=1/12\) and the sparse valuation lemma. This proves (6).

## Returning to the floors

The phases of the actual budget depend on the past. We control
this dependence before taking limits. Write \(u=D_T v\),
\(K=\lfloor u\rfloor\) and
\[
 P_t=Q_t u-I_t,\quad Z_t=P_t-m_t,\quad
 r_i=\{-n_i v+e_i m_i\},\quad \xi_i=r_i-1/2 .
\]
Since \(\{q_i I_i\}=\{r_i+e_i Z_i\}\)
and \(m_{i+1}=q_i m_i+1/2\), the two exact recurrences are
\[
 Z_{i+1}=Z_i+\xi_i-\lfloor r_i+e_i Z_i\rfloor
        =q_i Z_i+\xi_i+\eta_i,\qquad
 \eta_i=\{r_i+e_i Z_i\}-r_i .                                \tag{8}
\]
While \(Z_i\ge0\) the first floor is nonnegative, and while
\(Z_i<0\) it is nonpositive. At a sign change the new magnitude
is at most \(1/2\), from \(Z_{i+1}=q_iZ_i+\{q_i I_i\}-1/2\).
Consequently, by starting at the last change of sign or at zero,
\[
 \max_{t\le T}|Z_t|\le1+2\max_{t\le T}\left|\sum_{i<t}\xi_i\right|.
\]
Its fourth norm is \(O(\sqrt T)\) by (5).

We next prove \(\sum_{i<T}|\eta_i|=o_{\mathbb P}(\sqrt T)\).
On the event \(\max|Z_t|\le R\sqrt T\), for each fixed \(R>0\),
\[
 |\eta_i|\le \min(1,R\sqrt T\, e_i)
       +{\bf1}_{\{\operatorname{dist}(r_i,\mathbb Z)\le R\sqrt T\,e_i\}} .
\]
This follows by considering whether the shift crosses an integer.
Each \(r_i\) is uniform. Integrating the right side without
conditioning on that event gives a total
\[
 \ll\sum_i\min(1,R\sqrt T\,e_i)
 \le (R\sqrt T)^{49/50}\sum_i e_i^{49/50}\ll_R T^{49/100}.
\]
Apply Markov's inequality and then let \(R\to\infty\) using
the fourth moment bound. No independence at a crossing is needed.

Dividing (8) by \(Q_{i+1}\) and summing now gives
\[
 \max_{t\le T}\left|\frac{E_t-m_t}{Q_t}
                     -\sum_{i<t}a_i\xi_i\right|
                       =o_{\mathbb P}(\sqrt T),               \tag{9}
\]
since \(Z_0=\{u\}\) cancels the continuous initial fraction
exactly. In particular (9) holds simultaneously at all dates
for the same \(K\).

To finish, interpolate the sums in (9) on the clock \(L_t/L_T\)
with normalization \(\sqrt{L_T/12}\). Their finite dimensional
laws tend to Brownian ones by (6) applied to any fixed linear
combination of partial sums. The coefficients after extracting
\(1/\sqrt T\) are bounded by (1), and the quadratic forms give
covariances \(\min(s,t)\) in clock time, up to the vanishing
mesh error. By (5) the fourth moment of each normalized increment
between mesh points is \(O(|t-s|^2)\), since all mesh widths are
comparable to \(1/T\). Linear interpolation gives the same bound
inside a cell and hence across cells by splitting off the two end
pieces. This gives tightness by the fourth moment criterion.
Equation (9) transfers convergence to (2). The bound on
\(\max|Z_t|\) proves the stated fourth moment control, hence
uniform integrability through second moments and (3).

## A single choice across time

**Corollary (simultaneous deviations and fixed residues).** For
any fixed \(0<\delta<1\) and \(c>0\), a positive fraction of
initial budgets in spatial frequency satisfy
\[
           E_t\le m_t-c\sqrt T
         \quad\text{for all }\lceil\delta T\rceil\le t\le T.  \tag{10}
\]
Another positive fraction satisfy the reversed inequalities
with \(+c\sqrt T\). The lower bounds are uniform over sufficiently
long segments. They persist conditional on **any** prescribed
residue of \(K\) modulo \(b=o(\sqrt T)\). Conditional frequencies
use a common period of \(b\) and \(D_T\).

Indeed the times in (10) lie in clock time \([c_*^2\delta,1]\)
and \(Q_t\sqrt{L_T/12}\ge c_*\sqrt{T/12}\). Brownian motion
has positive probability to stay strictly below a fixed negative
level on this closed subinterval. This follows by starting
sufficiently low at its left endpoint and using independent
increments and the reflection principle. Apply (2) to this
open event and its reflection. To impose the residue, sample a
uniform budget modulo the common period and move it down to the
start of its aligned block of length \(b\), then to the desired
residue in that block. The result has the conditional law.
Each \(I_t\) is nondecreasing with increments zero or one, hence
\(|E_t(K')-E_t(K)|\le |K'-K|\). The normalized change is
uniformly negligible. In particular at least one such ordinary
integer exists for each sign, simultaneously over the stated
dates, and positive translates by the common period also work.

## The size of an ordinary budget

**Proposition (two dates force a large budget).** There are
absolute \(c_0,c_1>0\) such that, for every segment as above
with sufficiently large \(T\), every ordinary integer
\(0\le K\le c_0 T^{50/49}\) satisfies
\[
           \max_{t\in\{\lfloor T/2\rfloor,T\}} |E_t-m_t|
                          \ge c_1 T.                          \tag{11}
\]
In contrast, for any fixed \(C>0\), a positive spatial fraction
satisfy \(\max_{t\le T}|E_t-m_t|<C\sqrt T\), and the spatial
fraction satisfying (11) is exponentially small in \(T\).

Indeed write \(S_t=\sum_{i<t}a_i=2m_t/Q_t\). For any \(K\)
and simultaneously at every date,
\[
  0\le \min(K,S_t)-E_t/Q_t\ll K^{49/50}.                      \tag{12}
\]
The two upper bounds on \(E_t/Q_t\) follow from \(I_t\ge0\)
and the expansion \(\sum_{i<t}a_i\{q_i I_i\}\).
If \(I_t=0\) we have equality with \(K\). Otherwise every
earlier \(I_i\) is positive and
\(1-\{q_i I_i\}\le\min(1,e_i K)\), including integral products.
Sum the deficits using (1) to obtain (12).

For \(s=\lfloor T/2\rfloor\), both \(S_s\) and \(S_T-S_s\)
are at least \(\lfloor T/2\rfloor\). If
\(|\min(K,S_T)-S_T/2|<T/12\), then \(K>S_s/2+T/12\)
for sufficiently large \(T\), and \(S_s\) also exceeds that
threshold. Thus at one of the two dates the clipped value in
(12) differs from \(S_t/2\) by at least \(T/12\). Choose \(c_0\)
so the error in (12) is at most \(T/24\), and take \(c_1=c_*/24\).

For the positive fraction use (2), \(Q_t\le1\),
\(L_T\le T/c_*^2\) and the positive probability for Brownian
motion to stay in an open interval about zero through time one.
For the exponential estimate, integration of the same tail
in (5) gives a list bound \(O(2^{-j}\sqrt{p s})\) in every
\(L^p\), \(p\ge2\), for list length \(s\). The identical
summation and sign argument in (8) give
\(\|\max_{t\le T}|E_t-m_t|\|_p\ll\sqrt{pT}\).
Take \(p\) a sufficiently small fixed multiple of \(T\) and
use Markov's inequality.

Thus an entire initial interval of ordinary budgets is forced into
a set that is exponentially rare in spatial frequency. In
particular on an escape, for \(T\ll K\) with \(K/T\to\infty\)
and \(K=o(T^{50/49})\), (12) gives \(E_T/T\to1\), since
\(Q_T S_T/T\to1\). This differs even at first order from the
full-period mean \(m_T/T\to1/2\).

## The infinite limit

**Corollary (an infinite compatible choice).** On a hypothetical
escaping orbit take \(K\) Haar uniform in the profinite integers,
so the initial residues modulo all \(D_t\) are chosen compatibly.
Use the periodic functions \(E_t\), without assigning any real
size to this \(K\). Then almost surely
\[
 \frac{E_t}{t}\longrightarrow\frac12,\qquad
 \limsup_t\frac{E_t-m_t}{\sqrt t}=+\infty,\qquad
 \liminf_t\frac{E_t-m_t}{\sqrt t}=-\infty .
\]
Indeed \(Q_t\to Q_\infty>0\), so \(m_t/t\to1/2\) and
\(Q_t^2L_t/t\to1\). The fourth moment bound and Borel–Cantelli
give the first assertion. For each fixed positive level the
endpoint normal limit implies positive probability of exceeding
the level infinitely often, by taking the upper limit of the
events. The event that the limsup is at least that level is
invariant under \(K\mapsto K+1\) by the unit change bound above.
It therefore has probability one. In fact translation by one
is ergodic since the conditional mean of an invariant indicator
on every finite residue quotient is constant, and these quotients
generate the sigma algebra. Use integer levels and apply the same
argument to the negative process.

This last distinction matters for termination. Every **fixed**
ordinary positive \(K\) has \(I_t(K)=0\) by time \(K\) on an
escape, since each positive integer update loses at least one.
Thus \(E_t(K)=Q_tK\) eventually and \(E_t(K)/t\to0\) for every
such \(K\). The almost sure law misses all of them. Neither the
finite simultaneous choice nor the compatible infinite choice
supplies a finite budget valid at all depths. No cycle or escape
is excluded.
