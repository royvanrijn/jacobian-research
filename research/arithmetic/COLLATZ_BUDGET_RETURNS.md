# Returning to high states in the Collatz rounding problem

The [mixed-word argument](COLLATZ_BUDGET_MIXED.md) separates
the frequencies inside a high stretch of a path. A visit to small
states can change the relative phase of two such stretches. We
give a criterion allowing arbitrarily many returns. A failure is
visible just by **counting pairs**, even though the conclusion is
a functional limit theorem. The lag in the count may grow with the
path length.

## Results

Use \(T\) consecutive **distinct** shortcut inputs \(x_i>2\),
\(w_i=x_i\bmod 2\), \(x_{i+1}=(3^{w_i}x_i+w_i)/2\),
\(k_i=\sum_{h<i} w_h\), and \(X=\max_{i<T} x_i\). As in
[the full-period theorem](COLLATZ_BUDGET_BROWNIAN.md), set
\[
 B_i=30x_i+1,\quad F(b)=(b^3-31^3)/b^4,\quad
 q_i=\frac{3^{w_i} F(B_{i+1})}{2 F(B_i)},\quad
 Q_t=\prod_{i<t}q_i,\quad a_i=Q_{i+1}^{-1},\quad
 L_t=\sum_{i<t}a_i^2,\quad m_t=\frac{Q_t}2\sum_{i<t}a_i .
\]
Run the integer budget continuously without record changes,
\(I_0=K=\lfloor NU\rfloor,\ I_{i+1}=\lfloor q_i I_i\rfloor\),
with \(U\) uniform on \((0,1)\). This is the only randomness.
Write
\[
 E_t=Q_tK-I_t,\quad \alpha_i=Q_i-Q_{i+1},\quad \beta_i=N\alpha_i.
\]
Along a sequence with \(T\to\infty\), assume throughout that
\[
                    N\ge X e^{cT}                             \tag{1}
\]
for a fixed \(c>0\) and integral \(N\). There is no lower envelope
on the heights. All logarithms without subscripts are natural.

**Theorem (pair criterion).** The process linearly interpolated at
\[
           \left(L_t/L_T,\ (E_t-m_t)/(Q_t\sqrt{L_T/12})\right)
\]
converges in law in \(C[0,1]\) to standard Brownian motion if and
only if for all fixed positive integers \(p,q\) and fixed \(a,R>0\),
\[
 \max_{1\le D<T}\#\{i:0\le i<i+D<T,\ \min(x_i,x_{i+D})\ge e^{aT},
           \ |q\beta_{i+D}-p\beta_i|\le R\}=o(T).              \tag{2}
\]
In particular a single moving lag with linearly many such pairs
suffices for failure. We make no converse claim based on the
endpoint alone.

**Corollary (width and return depth).** A necessary condition is
\[
   \#\{i<T:x_i\ge\epsilon\sqrt N\}=o(T)
                           \quad\text{for every }\epsilon>0.  \tag{3}
\]
If (3) holds and the Brownian law fails, there are constants
\(a,C,\delta>0\) and, on a subsequence, a lag \(D=D_T\) with
at least \(\delta T\) pairs \(i,j=i+D\) satisfying simultaneously
\[
 \min(x_i,x_j)\ge e^{aT},\qquad
 N/x_i^2,\ N/x_j^2\in[1,T^C],\qquad
                 \min_{i<h<j} x_h\le T^C .                  \tag{4}
\]
The same pairs witness failure of (2) for common \(p,q,R\).

Consequently each of the following suffices for the Brownian law.

* For every fixed \(A>0\), only \(o(T)\) inputs satisfy
  \(x_i\ge\sqrt N/T^A\). In particular this holds if \(N/X^2\) grows
  faster than every power of \(T\), with no restriction on returns.
* Condition (3) holds and the minimum height between any two
  dates above \(e^{aT}\) exceeds every fixed power of \(T\)
  eventually, for each fixed \(a>0\). This allows arbitrarily
  low states before or after those dates.

In the opposite direction if \(X/\sqrt N\ge e^{\delta T}\)
infinitely often for some fixed \(\delta>0\), then (3) fails
since adjacent heights change by a factor at most two.
The powers in (4) may depend on the failing sequence. We do
not establish that such returns are realizable.

**Corollary (time needed for a dip).** If
\[
 \liminf_{T\to\infty}\frac{\log N}{T}\ \ge\
           \frac{2\log 2\,\log(3/2)}{\log 3},                \tag{4a}
\]
then (3) alone suffices for the Brownian law, even without
assuming (1) separately. Thus for \(N=2^T\) the sufficient
test simply counts inputs on the scale \(2^{T/2}\) and above.
Under (1) the test is also necessary.

Indeed (3) gives \(\log X\le\tfrac12\log N+o(T)\) by the
factor-two bound applied on the longer side of a maximum.
Together with (4a) this implies (1) for some fixed \(c>0\).
In a pair from (4) take the indicated low date \(h\) and put
\(m=\tfrac12\log N\). Since each step at most halves and
\(x_{t+1}+1\le(3/2)(x_t+1)\), we have
\[
 h-i\ge\frac{m-O(\log T)}{\log 2},\qquad
 j-h\ge\frac{m-O(\log T)}{\log(3/2)}.
\]
Adding shows \(D\ge T-o(T)\), leaving at most \(T-D=o(T)\)
starting indices. This contradicts the linear count even at
equality in (4a). No optimality of the constant is claimed.

## A consequence for hypothetical cycles

**Corollary (successive laps).** Take any sequence of nontrivial
positive shortcut cycles with least periods \(P\to\infty\), any
starting points on them and any fixed number \(l\) of laps.
Choose the initial budget only once, without restarting it, and
assume
\[
        \liminf \frac{\log N}{P}\ge
                   \frac{2\log 2\,\log(3/2)}{\log 3}.
\]
Then the same standard Brownian path limit holds through all
\(T=lP\) steps. In particular with \(\rho=Q_P\), the \(l\)
variables
\[
     \frac{\rho I_{sP}-I_{(s+1)P}-m_P}
                       {\rho\sqrt{L_P/12}},\quad 0\le s<l,
\]
converge jointly to independent standard normals. This includes
\(N=2^P\) even though each lap uses exactly the same multipliers.

Here are the changes needed to apply the proof. The pair criterion
and width and return depth corollary hold if the multiplicity
of each input is bounded by a fixed constant. Packing still
holds by splitting at the first repetition and into individual
periods thereafter, including a possible partial period. This
uses only boundedly many distinct pieces. In the full-period
argument used below, the sparse valuation bound is unchanged
since its proof uses only the local affine maps. The bounded
separation proof there counts possible values of \(B_i\) for
each word and prescribed frequency, so its count of indices
is multiplied by at most the multiplicity bound. This suffices
for the same full-period moment comparison. All other estimates
below use packing, the affine step formulas and the number of
dates, without requiring distinctness.

Write \(b\) for the cycle minimum. Since the cycle omits 1 and
2, \(0<\rho=3^{k_P}/2^P<1\). The fixed-base estimate below gives
\[
           P^{-C}\ll 1-\rho\le\sum_{i<P}e_i\ll P/b ,
\]
so \(b\) is at most polynomial in \(P\). To count heights,
measure \(j\) forward from this minimum in a lap. Climbing to
\(x_j\) and returning gives
\[
           x_j+1\le (b+1)(3/2)^j,\qquad x_j\le b\,2^{P-j}.
\]
Put \(h=\log 2\,\log(3/2)/\log 3\). Thus \(\log X\le hP+O(\log P)\),
giving (1) with \(T=lP\). For any fixed \(A>0\), an input at
least \(\sqrt N/T^A\) requires both
\[
        j\ge hP/\log(3/2)-o(P),\qquad
        P-j\ge hP/\log 2-o(P).
\]
The two main terms sum to \(P\), so only \(o(P)\) dates qualify
per lap. Apply the first sufficient condition after (4).

Finally the displayed lap variables are precisely the increments
of the normalized process divided by the square roots of their
clock lengths. Indeed \(Q_{sP+j}=\rho^s Q_j\) and
\(L_{(s+1)P}-L_{sP}=\rho^{-2s}L_P\). These deterministic clock
lengths after division by \(L_T\) are bounded below for fixed
\(l\) by packing. Extract converging clock endpoints and use
independence of disjoint Brownian increments. Every subsequence
gives the same joint limit. This conditional statement neither
asserts the existence of such cycles nor allows \(l\) to grow.

## Arithmetic of repeated pairs

By [balance](COLLATZ_BALANCE.md) and
[distinct-state packing, (1)](COLLATZ_BUDGET_BROWNIAN.md),
\[
 e_i=1-q_i\asymp 1/x_i,\quad \sum e_i^{49/50}\ll1,\quad
 Q_i\asymp1,\quad \beta_i\asymp N/x_i .
\]
Here the lower bound for \(e_i\) also follows from the expansion
below and strict positivity on the finitely many smaller states.
Use \(r_i=1\) for an even input and \(29/3\) for an odd one. Then
\[
 B_{i+1}=\tfrac{3^{w_i}}2(B_i+r_i),\quad
 G_i=F(B_i)-\tfrac{3^{w_i}}2F(B_{i+1})
    =r_iB_i^{-2}(1-r_i/B_i+O(B_i^{-2})),\quad
 \alpha_i=\frac{3^{k_i}G_i}{2^i F(B_0)} .
\]
For \(d>0\) fixed let \(A_\ell=3^{k_{i+\ell}-k_i}/2^\ell\),
\(0\le\ell\le d\). Substituting
\(B_{i+d}=A_d(B_i+\sum_{\ell<d}r_{i+\ell}/A_\ell)\) gives
\[
 \frac{\beta_{i+d}}{\beta_i}=
 \frac{r_{i+d}}{A_d r_i}
 \left(1-\frac{H_i}{B_i}+O_d(B_i^{-2})\right),\qquad
 H_i=2\sum_{\ell<d}r_{i+\ell}/A_\ell+r_{i+d}/A_d-r_i>0.        \tag{5}
\]
Positivity uses the first term of the sum.

Neither \(\beta_i\) nor \(\beta_i/B_i\) on \(x_i\ge e^{aT}\)
can put a positive fraction of all dates in a moving relative
band \([v_T,(1+o(1))v_T]\). Indeed they are asymptotic there
to \(N Q_i r_i/B_i^l\) with \(l=1,2\), respectively.
The successive differences of \(\log_3(Q_i/B_i^l)\) are
\(l\log_3 2\) modulo one up to errors of bounded total absolute
sum by packing. At each nonzero integer harmonic, summation by
parts against the bounded geometric sums gives a bounded sum.
Thus the fractional parts are equidistributed, uniformly for
moving arcs by approximation on a fixed grid. The two possible
values of \(r_i\) require only two arcs.

We use the following fixed-base estimate from
[Fel'dman's theorem as stated by Waldschmidt, §1.2, p. 10](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/dalag.pdf).
For fixed multiplicatively independent positive integers \(b_l>1\)
and integral exponents \(u_l\) not all zero,
\[
       \left|\prod b_l^{u_l}-1\right|
            \ge \max(2,\max |u_l|)^{-C(b_1,\ldots,b_m)} .
\]
In particular for fixed positive rational \(r\) a nonzero
\(r3^k2^{-D}-1\), \(0\le k,D\le T\), has absolute value
\(\gg_r T^{-C_r}\). Use the distinct primes dividing the numerator
or denominator of \(6r\), including 2 and 3 in any case.

**Lemma (centres and dips).** In (2) one may replace the bound
by \(|q\beta_{i+D}-p\beta_i-y|\le1\) and take a supremum also
over \(y\in\mathbb R\). In fact any such cluster of size
\(\gg T\) has bounded centres. Under (3) a positive proportion
of the cluster satisfies (4) after subselection.

To prove this take an alleged sequence of clusters, passing to
subsequences as necessary, in particular with \(|y|\to\infty\)
if the centres are unbounded. Fix both endpoint parities on a
positive proportion. Among consecutive selected indices at least
a positive proportion have a bounded gap, by summing gaps.
Fix this gap \(d\) and both words of length \(d+1\), still on
\(\gg T\) indices. Thus the cluster contains both \((i,j)\)
and \((i+d,j+d)\), \(j=i+D\), and each endpoint repeats its
parity after \(d\) steps.

In (5) let the leading ratios on the two words be \(s_i,s_j\).
These are fixed and different from one, since they are \(2^d\)
divided by powers of three. Subtract the cluster relations to get
\[
 q(s_j-1)\beta_j-p(s_i-1)\beta_i
       =O(1+e^{-aT}(\beta_i+\beta_j)).
\]
By (1) both frequencies are \(\gg e^{cT}\). They are comparable,
and \(q\beta_j/(p\beta_i)=(s_i-1)/(s_j-1)+O(e^{-bT})\)
for some \(b>0\). Unequal \(s_i,s_j\) would pin \(\beta_i\)
to a shrinking relative band via \(y\), which is impossible.
Thus \(s_i=s_j=s\) and \(q\beta_j/(p\beta_i)=1+O(e^{-bT})\).

For bounded \(D\), fix the intervening word too. The leading
ratio in (5) for this lag must be \(p/q\). Hence
\(y=-p H_i^{(D)}\beta_i/B_i\,(1+o(1))+O(1)\), using the
positive coefficient for lag \(D\). An unbounded centre contradicts
the relative band bound. A bounded centre is impossible under
(3), since \(\beta_i/B_i\asymp N/x_i^2\).

Now take \(D\to\infty\). Put \(A=3^{k_j-k_i}/2^D\).
By the exact formula \(\beta_j/\beta_i=A G_j/G_i\),
\[
 B_j/B_i=W(1+O(e^{-b'T})),\qquad
        W=\sqrt{Aq r_j/(p r_i)}\asymp1
\]
for some \(b'>0\), since \(x_j\asymp x_i\).
There are boundedly many choices of \(A\) for each row as the
odd count varies, so fix one on \(\gg T\) pairs. Apply (5)
at both ends with the original gap \(d\). This gives
\[
 (1-s)y=sp\,\frac{\beta_i}{B_i}
             (H_i-H_j/W+O(e^{-b'T}))+O(1),                   \tag{6}
\]
decreasing \(b'\) if necessary. The two \(H\)'s are fixed
positive rationals. The magnitude of their displayed difference
is \(\gg T^{-C}\) by the fixed-base estimate applied to
\(W^2 H_i^2/H_j^2-1\). Equality to zero is eventually impossible
by the valuation at two as \(D\to\infty\). Thus the error inside
the parentheses is relatively negligible. Once again unbounded
\(|y|\) contradicts the band bound for \(\beta_i/B_i\).
This proves the assertion about centres, and finitely many
unit intervals cover each fixed bounded interval.

For bounded centres (6) gives \(N/x_i^2\ll T^C\), also for \(j\)
by comparability. Finally
\[
 Q_j/Q_i=A F(B_j)/F(B_i)=A/W+O(e^{-b'T}).
\]
Since \((A/W)^2=Ap r_i/(q r_j)\), the same fixed-base estimate
gives \(1-Q_j/Q_i\gg T^{-C'}\) for some \(C'\).
But \(1-Q_j/Q_i\le\sum_{h=i}^{j-1}e_h\ll T/\min_{i\le h<j}x_h\).
This forces the interior dip. Under (3) discard the \(o(T)\)
pairs with either ratio \(N/x_h^2<1\). This completes the lemma.

Once the pair criterion is proved, necessity of (3) follows
from (5) with \(d=1\). If a positive fraction have
\(x_i\ge\epsilon\sqrt N\), discard the last input, fix the
two parities on a positive fraction and take \(p/q\) equal to
the leading ratio. Both heights are exponentially large and the
residual is bounded. The lemma then gives all the remaining
claims of the corollary.

## Reduction to sums of periodic functions

Put \(f(z)=\{z\}-1/2\), let \(P_M\) be its Fejér polynomial of
degree \(M\), and set \(\theta_i=e_i m_i,\ \xi_i=f(-\beta_i U+\theta_i)\).
We detail the uniform estimates needed when cutting the path.
For every fixed even \(l\ge2\), bounded real weights \(d_i\),
arbitrary deterministic shifts and every interval \(J\) of dates,
\[
 \left\|\sum_{i\in J}d_i\xi_i\right\|_l\ll_l\sqrt{|J|}.         \tag{7}
\]
The same holds for \(P_M\) for each fixed \(M\), uniformly in
\(M\) in the limit. On the whole segment replacing \(f\) by
\(P_M\) costs \(o_M(1)\) in normalized second norm, taking
\(T\to\infty\) first. Dates of upper limiting proportion at most
\(\epsilon\) cost \(o_{\epsilon\downarrow0}(1)\) in normalized
second norm, by setting other weights to zero. Here normalization
means division by \(\sqrt T\).

For the proof use [Evertse, Theorem 2](https://www.numdam.org/item/CM_1984__53_2_225_0.pdf)
in exactly [the rational form (7) of the mixed-word proof](COLLATZ_BUDGET_MIXED.md).
For a fixed number of nonzero integers \(y_j\) with no vanishing
nonempty subsum and any \(\epsilon>0\),
\[
 |\sum y_j|\prod |y_j|_{\rm out}\gg_\epsilon
                (\max |y_j|)^{1-\epsilon},                   \tag{8}
\]
where the outside part removes all factors 2, 3 and 29.

First take \(x_i\le e^{bT}\) for small fixed \(b>0\) depending
on \(l,c\). For any at most \(l\) such terms with integral
harmonics \(0<|h_j|\le T^A\) for fixed \(A\), a nonzero sum
of \(h_j\beta_{i_j}\) has magnitude at least \(e^{cT/2}\).
Indeed discard vanishing subsums, clear the denominators of
the remaining \(G_{i_j}\) by their product \(P\), and apply
(8) to
\[
          y_j=h_j 2^{T-i_j}3^{k_{i_j}}P G_{i_j}.
\]
Their maximum is at most \(\exp(O_l(T)+O_A(\log T))\) for
\(b\le1\). Their combined outside part is at most
\(\exp(O_l(bT)+O_{l,A}(\log T))\), since each numerator and
denominator in \(G_{i_j}\) is polynomially bounded in its own
input. The scaling is common, so relative to the largest
original term the loss is at most \(e^{cT/3}\) for small
enough \(b,\epsilon\). Use (1). When the largest selected
log height is \(o(T)\), the identical argument gives the
stronger lower bound \(N e^{-o(T)}\), since
\(\beta_i\gg N/x_i\).

Thus moments on the low dates agree up to any inverse power
of \(T\) with the full-period model replacing \(\beta_i U\)
by \(D_T\alpha_i v\), \(D_T\) the common denominator of all
\(Q_t\), \(v\) uniform on \([0,1]\). As in
[the mixed proof after (14)](COLLATZ_BUDGET_MIXED.md),
first use Fejér degree \(T^A\) with \(A\) sufficiently large.
The periodic first norm error is \(O(T^{-A/2})\) by Parseval,
also after dilation by any frequency at least one, up to a
constant by counting periods. Products are bounded. For the
polynomials, zero frequencies agree and integrating any other
term costs exponentially little even after expansion.

In the full-period model use [the lists in the proof of (5)
and (6)](COLLATZ_BUDGET_BROWNIAN.md). Within a list the
valuations at two are distinct. Its length \(s\) gives norm
\(O(\sqrt{ls})\) by the exponential martingale estimate there,
also for a Fejér convolution by averaging shifts. For the
difference \(f-P_M\), splitting harmonics by their valuation
\(j\) at two gives disjoint supports across the list for fixed
\(j\), with second norm \(O(2^{-j}\sqrt s)\) by Parseval and
\(o_M(\sqrt s)\) for fixed \(j\). Sum by domination.
There are boundedly many lists per dyadic band \(H\) of
exceptional valuations and \(O(|J|/H)\) entries per band up to
\(H\le |J|\), with boundedly many leftover dates and a separate
zero band. Summing proves (7) and the approximation. For a sparse
subset of the full row, bands \(H\ge B\) cost \(O(B^{-1/2})\)
after normalization for fixed dyadic \(B\) and large \(T\).
The remaining finitely many lists cost \(O_B(\sqrt\epsilon)\)
in the limit. This proves the sparse estimate on low dates.

For the other dates split time into boundedly many consecutive
blocks short enough that every block meeting \(x_i>e^{bT}\)
stays above \(e^{bT/2}\) and has log height spread below
\(\min(b,c)T/16\). This uses the factor-two step bound.
Apply [the mixed proof (8)–(11) and its uniform estimates](COLLATZ_BUDGET_MIXED.md)
on each block, with the original initial factor \(Q_{\rm start}\).
The same estimates hold with deterministic shifts since they
only modify Fourier coefficients by unit phases. For order \(l\)
use Fejér degree \(T^A\) large enough for that order, then
the same list bound in the extra variable. One can use \(T\)
instead of the block length in the integer exponents and the
separation estimates there, as also done below. Summing over
the bounded number of blocks proves the assertions.

It follows that
\[
 \max_{t\le T}\left|\frac{E_t-m_t}{Q_t}-\sum_{i<t}a_i\xi_i\right|
                            =o_{\mathbb P}(\sqrt T).          \tag{9}
\]
Indeed (7) for fourth moments gives a fourth norm \(O(\sqrt T)\)
for the maximum of the unweighted partial sums, by decomposing
prefixes into dyadic intervals. At length \(h\) the maximum
over aligned intervals costs \(O((T/h)^{1/4}\sqrt h)\) after
padding to a power of two. Use the sign argument of
[the full-period proof (8)–(9)](COLLATZ_BUDGET_BROWNIAN.md)
with continuous source \(NU\). It bounds
\(\max|Q_t NU-I_t-m_t|\) by one plus twice that maximum.
On restricting this deviation to \(R\sqrt T\) the total expected
bound for rounding feedback is
\[
 \ll\sum_i(\min(1,R\sqrt T e_i)+1/\beta_i)
                 \ll_R T^{49/100}+T e^{-cT},
\]
since the probability of crossing an integer costs at most the
uniform phase bound plus \(O(1/\beta_i)\). Markov's inequality
and then \(R\to\infty\) give (9). The fourth increment estimate
also gives tightness for the linear sums on the clock \(L_t/L_T\)
by linear interpolation and mesh sizes comparable to \(1/T\).
On \(x_i\ge e^{aT}\) the shifts \(\theta_i=O(T e^{-aT})\)
can be dropped at exponentially small cost in any fixed norm
by counting crossings.

## One phase for several separate stretches

Here is the step needed for returns. Take any selected dates
with \(x_i\ge e^{aT}\) for fixed \(a>0\). Split time into
\(B=O_a(1)\) blocks so short that a block meeting these dates
stays above \(e^{aT/2}\). For a block \(b\) starting at \(s\),
write
\[
 n_i=3r_i\,2^{i-s}3^{T-(k_i-k_s)},\qquad
 C_b=\frac{N Q_s}{3^{T+1}B_s}.
\]
These integers \(n_i\) have \(v_2(n_i)=i-s\), size \(e^{O(T)}\)
and prime factors among 2, 3 and 29. Multiplying the factors
\(1+r_h/B_h\) in the affine recurrence, or using
[the mixed expansion (9)](COLLATZ_BUDGET_MIXED.md), gives
\[
                 \beta_i=C_b n_i(1+O(e^{-aT/3})).            \tag{10}
\]

**Lemma (simultaneous phase).** Fix a moment order bound \(k\)
and a Fourier degree \(M\). On a nonempty selection put
\(F_*=\min\beta_i\) and suppose \(\max\beta_i\le F_* e^{\sigma T}\).
Choose positive constants with
\[
      2B\sigma<\tau<\min(a/6,c/2).
\]
There are positive integers \(m'_i\), proportional to \(n_i\)
within each block, and real \(\gamma_i\) such that in products
of at most \(k\) trigonometric terms of degree at most \(M\)
we may replace
\[
              \beta_i U\quad\longmapsto\quad
                    m'_i v+\gamma_i U                       \tag{11}
\]
with a single extra independent uniform \(v\). The error in
the integral is exponentially small for bounded coefficients,
also in the presence of a bounded number of extra terms of
bounded degree in frequencies \(\le F_*e^{-2\tau T}\).
Every combination of at most \(k\) frequencies with harmonics
of size at most \(M\) and original magnitude at most
\(F_*e^{-\tau T}\) has zero combined \(m'_i\) frequency.

For each nonempty block let \(P_b=\max n_i\) among its selected
dates. Form one rational row for each of the small combinations
in the last assertion, with entries \(\sum_{i\in b}h_i n_i/P_b\),
allowing repeated terms. These rows have bounded entries and
their products with \(z_b=C_b P_b/F_*\) have magnitude
\(O(e^{-\tau T})\) by (10), since \(\sigma+\tau<a/3\).
Every nonzero minor of order \(r\) has magnitude at least
\[
                        e^{-r\sigma T-o(T)}.                 \tag{12}
\]
Indeed multiply by the corresponding column denominators.
Expansion gives boundedly many integer terms of size \(e^{O(T)}\)
with bounded outside parts. Remove vanishing subsums and use
(8). Each remaining term divided by the column denominators
has magnitude \(\gg e^{-r\sigma T}\) since \(n_i/P_b\gg
e^{-\sigma T}\). This proves (12) uniformly.

Choose a maximal independent set of rows and invert a nonsingular
minor on pivot columns. Adjust only those coordinates of \(z\)
to make all equations exact. The adjustment is
\(O(e^{-(\tau-B\sigma)T+o(T)})\) by (12) and bounded cofactors.
The new vector \(z'\) is positive since \(z_b\gg1\), and rational
since all original data are rational. This includes rank zero.
Write \(F_* z'_b n_i/P_b=m'_i/H\) with a common positive integer
denominator \(H\), and put \(\gamma_i=\beta_i-m'_i/H\).
For a zero combined integer frequency the original phase is
unchanged after summation. Otherwise the new integral is zero
and the original total frequency is at least
\(F_*e^{-\tau T}/2\) in magnitude including the extra terms.
This grows exponentially by (1). Direct integration proves (11).
The remainders need no independence or equidistribution.

## Conditional moments

For a fixed \(M\), in the model (11) consider
\[
           Y=T^{-1/2}\sum_i d_i P_M(-m'_i v-\gamma_i U)
\]
with bounded real weights. Given \(U\), its moments agree up to
\(o(1)\) with those of a centered normal of variance
\(V(U)=\mathbb E_v Y^2\), uniformly in \(U\). To see this,
group signed harmonics by \(m=v_2(|h|m'_i)\). Each real group
\(X_m\) is \(O_{B,M}(T^{-1/2})\) since the valuations of \(m'_i\)
increase by date within each block. There are \(O_{B,M}(T)\)
nonempty groups and these are martingale differences in decreasing
order of \(m\), by the two equiprobable lifts of \(2^{m+1}v\)
modulo one to \(2^m v\).

We check the new issue in their squares. For fixed two blocks,
parities and signed harmonics, equality of the group index forces
\(j-i\) to be fixed in the row, possibly large. Each nonzero
frequency in the product has the form
\[
             2^i(A3^{-k_i}+B'3^{-k_j})=w\ne0                \tag{13}
\]
with nonzero rational coefficients fixed for these choices.
There are \(O(\log(2T))\) possibilities for \(i\) at given \(w\),
uniformly in the coefficients. If the two inner terms have equal
3-adic valuation, their count difference is fixed and then the
2-adic valuation of \(w\) fixes \(i\). Otherwise the smaller
valuation equals \(v_3(w)\), fixing one count. With this choice
the inner expression is \(a+b3^{-l}\) with \(0\le l\le T\)
and fixed nonzero \(a,b\). Its finite valuation at two is either
the smaller of the two valuations when unequal, or, when equal,
that common valuation plus at most \(2+\log_2 T\) except for
at most one \(l\). Indeed two exceptions contradict
\(v_2(3^u-1)\le2+\log_2 u\) for \(1\le u\le T\) by subtraction.
The last inequality follows by factoring off successive squares,
using \(3^2\equiv1\bmod8\). The exceptional \(l\) gives at most
one more finite valuation. Now \(v_2(w)\) gives the asserted count.

Thus Parseval on \(O_{B,M}(T)\) products of size \(O_{B,M}(1/T)\)
gives
\[
 \left\|\sum_m X_m^2-V(U)\right\|_{L^2(v)}
                     \ll_{B,M}\sqrt{\log(2T)/T}.
\]
The constant terms sum to \(V\) by orthogonality. As in
[the mixed proof after (12)](COLLATZ_BUDGET_MIXED.md),
\(\mathbb E_v\prod_m(1+\mathrm i t X_m)=1\) for fixed real \(t\).
The product has bounded modulus and expanding the logarithm
has total cubic error \(O_{B,M,t}(T^{-1/2})\).
It follows that \(\mathbb E_v\exp(\mathrm i t Y)=
\exp(-t^2 V(U)/2)+o(1)\). Uniform moment bounds of every order
follow by summing the list bounds over the \(B\) blocks, even
uniformly in \(M\) by Fejér convolution. In particular \(V\)
is bounded independently of \(M\). Extracting a converging
variance subsequence from any putative counterexample proves
the uniform moment assertion. Polarization gives mixed moments.

Writing \(c_h\) for the Fourier coefficients of \(P_M\), the
diagonal of \(V\) is \(V_0=\|P_M\|_2^2\sum d_i^2/T\). The rest is
\[
 V(U)-V_0=\frac4T\sum_{i<j}d_i d_j
  \sum_{\substack{1\le p,q\le M\\p m'_i=q m'_j}}
   c_{-p}c_q\cos(2\pi(q\beta_j-p\beta_i)U).                   \tag{14}
\]
Indeed the integer parts cancel on matched harmonics.
Here \(c_{-p}c_q=(1-p/(M+1))(1-q/(M+1))/(4\pi^2pq)>0\).
For fixed blocks and \(p,q\) the matching lag is fixed by the
valuation at two. If (2) holds, the centres lemma implies
\[
                         V-V_0=o_{L^2(U)}(1)                 \tag{15}
\]
for fixed \(M\). In each such list there are \(O(T)\) residuals,
and only \(o(T)\) in any interval of fixed length. In the squared
norm of the corresponding exponential sum, differences larger
than \(R\) cost \(O(1/R)\) after normalization by direct integration,
and smaller differences cost \(o(1)\) for fixed \(R\).
Take real parts and sum over the finitely many lists. Since \(V\)
is bounded, the conditional Gaussian moments can therefore be
replaced in second norm by the moments with deterministic
diagonal variance. In particular disjoint sublists then have
the mixed moments of independent normals, up to \(o(1)\).

## Sufficiency across all scales

Suppose (2) holds. We show for arbitrary uniformly bounded
weights that \(\sum d_i\xi_i/\sqrt T\) has characteristic
function at each fixed \(t\) equal to
\[
             \exp(-t^2\sum d_i^2/(24T))+o(1).                 \tag{16}
\]
It suffices to do so on further subsequences of every sequence.

First restrict to \(x_i\ge e^{aT}\) for fixed \(a>0\), dropping
the shifts, and use \(P_M\) fixed. We prove Gaussian moments
with the moving diagonal variance for this entire selection.
A single partition with tiny gaps between neighbouring ranges
would not justify (11), since the cost of inversion in (12)
depends on the width of the range. Instead use the bounded
number of occupied ranges in each **moment**.

Fix the order \(k\ge2\). Choose \(k+1\) radii
\(0<r_1<\cdots<r_{k+1}\) with ratio \(100(B+1)\), the largest
so small that \(10(B+1)r_{k+1}<\min(a/6,c/2)\).
Divide the values \(T^{-1}\log\beta_i\) into bins of width
at most \(r_1/10\). Only boundedly many bins are needed since
\(\beta_i\asymp N/x_i\) and the height ratio is at most \(2^T\).
Expand the moment of the sum by ordered **bin labels**, retaining
a whole normalized sum for each factor. In a product of at most
\(k\) factors measure distances of the occupied bin upper ends
below the highest occupied end. At most \(k-1\) distances are
positive. Some interval \([r_l,r_{l+1})\) contains no distance.
Take all occupied bins of distance below \(r_l\) together.
Their spread is at most \(\sigma=2r_l\), and every remaining
frequency is at most \(F_* e^{-2\tau T}\) with
\(\tau=6(B+1)r_l\). These constants satisfy the phase lemma.

Apply (11) to that upper group only. Expansion within the bins
costs polynomially many terms. Integrate first in \(v\) and
use (15) and polarization to replace the conditional product
moment by its deterministic Gaussian value. The error against
the remaining factors is \(o(1)\) by Cauchy–Schwarz and (7)
with higher orders. Repeat on the remaining occupied bins.
This gives the mixed moment for independent centered Gaussians
on the distinct bin labels, with their own diagonal variances,
including repeated labels. Summation gives the claimed moments
for the whole high selection. The partition may depend on the
order since the resulting total diagonal variance does not.

For the other heights pass to a subsequence with a limiting
empirical law of \(T^{-1}\log x_i\) on \([0,\infty]\).
Choose a cutoff \(b_T\downarrow0\) slowly enough that the
fraction at or below it tends to the mass at zero, by a
diagonal choice through continuity points. Keep those low dates
and the high dates above a fixed positive continuity point
\(a\). The discarded fraction becomes arbitrarily small as
\(a\downarrow0\) after taking the limit.

In products of fixed moments one can transfer the low factor
alone to an independent full-period variable. Indeed the
nonzero low sums have magnitude at least \(N e^{-o(T)}\)
by the argument following (8), whereas every high frequency
is \(O(N e^{-aT})\). Use polynomial approximation on the low
dates as there, leaving the high polynomial fixed. Every zero
low combination is unchanged and the others give exponentially
small integrals. The low sum has Gaussian moments with variance
\(\sum_{\rm low}d_i^2/(12T)\) by
[the full-period proof (6)](COLLATZ_BUDGET_BROWNIAN.md)
and uniform integrability from its list estimates. This applies
with arbitrary shifts and zero weights off the selection.
Thus the combined sum, with \(P_M\) on high dates, has Gaussian
moments with the sum of the two diagonal variances.
This implies characteristic function comparison by extracting
convergent variance subsequences and Gaussian moment determinacy.
Let \(M\to\infty\), using the approximation following (7) and
\(\|P_M\|_2^2\to1/12\), then let \(a\downarrow0\) using the
sparse estimate. This proves (16).

Apply (16) to linear combinations of increments with weights
\(a_i\sqrt{12T/L_T}\) times the chosen coefficients. The clock
gives precisely the Brownian covariance up to mesh error.
Tightness and (9) prove sufficiency.

## Why a cluster really prevents the path limit

Suppose (2) fails with fixed \(p,q,a,R\). We can use a union
of at most two short time intervals. Indeed the clustered
frequencies satisfy \(\beta_j/\beta_i=p/q+O(e^{-cT})\), so
their heights are comparable. Partition time into a sufficiently
large fixed number of equal intervals in \(i/T\) and keep two
labels, possibly the same, containing \(\gg T\) witness pairs.
On their union all heights exceed \(e^{aT/2}\), and the spread of
\(T^{-1}\log\beta_i\) can be made arbitrarily small by the
factor-two step bound. Choose the number of phase blocks first
for lower exponent \(a/2\), then the time partition fine enough
for (11) at that exponent. Use \(d_i=a_i\) on the union and
zero elsewhere. Pass to a subsequence where the clock endpoints
of these intervals converge and \(\sum d_i^2/(12T)\to v_0\).
If the path law were Brownian, (9) would imply a centered
normal limit of variance \(v_0\) for this linear sum divided
by \(\sqrt T\), by continuity of the limiting paths.

Apply (11) through order four on this union, with \(M\) fixed
but at least \(2\max(p,q)\). All witness pairs match exactly
in (14) since \(R<F_*e^{-\tau T}\) eventually. Every coefficient
in (14) is nonnegative, and the witness coefficients are
\(\gg_{p,q}1/T\), independently of \(M\). Hence for some
\(\delta>0\) independent of \(M\),
\[
                  \int_0^1 (V(u)-V_0)^2\,du\ge\delta .       \tag{17}
\]
Indeed at least a constant times \(T\) witness residuals lie in
one interval of length \(1/4\) by boundedness. Integrate the
even square over \([-1,1]\) against \((1-|u|)_+\), which costs
at most twice the left hand side. Its Fourier transform is
\((\sin(\pi z)/(\pi z))^2\), nonnegative everywhere and bounded
below for \(|z|\le1/4\). Expanding the cosine products therefore
keeps a positive lower bound from just the differences in this
interval.

By the phase lemma and conditional moment calculation the
second and fourth moments of the actual polynomial sum are
\(\mathbb E V+o(1)\) and \(3\mathbb E V^2+o(1)\), respectively.
The hypothesized normal limit gives moments \(v_0,3v_0^2\)
for the sawtooth sums by (7) through order six. The polynomial
sums approximate these moments as \(M\to\infty\) after the row
limit, by the second norm approximation and uniform sixth norms
using Cauchy–Schwarz on the difference of powers. The discarded
shifts cost exponentially little for fixed \(M\).
Since \(V_0\to v_0\) in the same iterated limit, this contradicts
(17). This proves necessity and completes the pair criterion.

The result concerns the distribution over initial budgets on
each given finite segment. The size requirement (1) grows with
the segment. No single finite budget valid at all depths and
no exclusion of a cycle or escape follows.
