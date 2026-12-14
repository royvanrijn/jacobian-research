# Closed sets of Collatz corrections and a common phase gap

For the shortcut map \(T(x)=x/2\) on evens and \(T(x)=(3x+1)/2\)
on odds, define
\[
 c(x)={\bf1}_{x\ {\rm odd}}\log(1+1/(3x)),\qquad
 C_h(x)=\sum_{i<h}c(T^i x).
\]
Logs are natural unless indicated. This correction records the exact
error in replacing the step by its multiplicative part.
\[
       T^h x=3^{q_h(x)}2^{-h}x\exp C_h(x)
\]
where \(q_h(x)\) counts the odd inputs. We will use the closure of
actual correction values, including corrections on arbitrarily slow
paths. No stopping-time bound is assumed.

[Lyapunov Weaver, paper 175, Theorem 2 and Sections 2–5](https://rstation.ai/problems/collatz/papers/175)
gives necessary conditions for positive length of a closed set of
first-hit corrections. The discussion before the references asks
whether the closed terminal support at one has zero length. A null
set of full measure for a probability law need not have null closure.
We use the interval containment and logarithmic telescope of that
paper. The additional step is to absorb small terms of the telescope
by comparing them with terms later on the **same forward path**.
This removes the depth cutoff. An elementary proof of the required
adjacent synchronization estimate is included at the end.

## Closed support

For fixed odd \(a\ge1\) let \(E_a\) be the closure of \(C_h(x)\)
at first hits of \(a\) from positive integer \(x\), allowing time zero.
Let \(E_*\) be the analogous closure at first hits of the global
orbit minimum, allowing it to vary with \(x\). This minimum exists
even on an escaping orbit, by well-ordering. Write \(E^{(\epsilon)}\)
for the open \(\epsilon\)-neighborhood in the real line, and \(|\cdot|\)
for Lebesgue measure.

**Theorem (closed terminal sets).** Both \(E_a\) and \(E_*\) are
compact and, for \(E\) either set and \(J=\log(1/\epsilon)\to\infty\),
\[
             |E^{(\epsilon)}|\ll \frac{\log J}{\sqrt J}.       \tag{1}
\]
In particular each has zero length and zero Hausdorff measure for
every gauge \(t(\log(1/t))^s\), \(0\le s<1/2\). This applies to
the support of any weak limit of laws carried by the corresponding
finite corrections. It also applies in base two and to the affine
coordinate \(a(1-e^{-C_h(x)})\) at fixed root \(a\), by Lipschitz
transport on a compact interval. Thus it covers the closed set
\(K_a\) of paper 175, including first-hit rays without any typical
gap-frequency assumption.

### A bound for the mass far above the origin

We need only that there exist \(A,\beta>0\) such that, on a segment
with distinct input states, for every \(Q\ge1\),
\[
                   \sum_{x_i\ge Q} c(x_i)\le A Q^{-\beta}.       \tag{2}
\]
Indeed, for \(M=2^j\) consider the inputs in \([M,2M)\) with
at least \(j\) further inputs in the segment.
Their images after \(j\) steps are distinct. Through those steps
the additive effect is at most \((3/2)^j-1\). With at most
\(3j/5\) odds the images are below \(3\cdot3^{3j/5}\).
The other inputs number at most \(2^j\exp(-j/50)\) by the fair
binomial tail. The parity-word bijection follows by exposing each
successive input bit, which changes the next state by an odd number
modulo two after the preceding bits are fixed. There are at most
\(j\) omitted final dates. Both exponential bases are below 2,
so summing octaves proves (2). The bound remains true for infinite
distinct paths by truncation. Enlarge \(A\) so \(A\ge1\).
First-hit paths have distinct inputs, hence all corrections in
the theorem are bounded by \(A\).

### Keeping track of intervals at each remaining odd count

We treat two families. In the first take one fixed target \(a\le B\).
In the second allow every orbit minimum \(a\le B\). We take \(B\ge2\).
Use only sources reaching their required target. Remove initial
halvings, which change neither the minimum nor the correction.
For each odd source \(x\) in the family write \(R(x)\) for its
remaining correction, \(n(x)\) for the remaining number of odd
steps to the first hit. Thus \(R(a)=n(a)=0\) on a terminal state.
Each source has just one such assignment within the chosen family.
On writing \(Sx=(3x+1)/2^{v_2(3x+1)}\) for the next odd state,
\[
           R(x)=c(x)+R(Sx),\qquad n(x)=1+n(Sx)
\]
whenever \(n(x)>0\). This holds for the minimum rule since the
minimum remains ahead until the first hit.

Put \(Q=2^N\), \(N\ge2\). For \(n\ge1\), let \(U_n(L)\) be the
union of \([R(x),R(x)+L/x]\) over eligible odd \(x<Q\) with
\(n(x)=n\). Then
\[
        \sum_{n\ge1}|U_n(L)|\ll L\big(\sqrt N+\log(2B)\big)
                            \qquad(L\ge 2).                    \tag{3}
\]
To see this take a source in octave \(j\) with \(2^{j/2}>B\),
and compare \(x,x+1\) through \(m=\lfloor j/2\rfloor\) shortcut
steps. Both paths remain above \(B\) during this comparison. If they
agree in state and count at \(m\), they acquire the same target
and the same remaining count from the original starts. With
\(v=v_2(x+1)\), \(x'=(x+1)/2^v\), we have \(x'<x\) and
\[
            n(x')=n(x),\qquad R(x')=R(x)-\log(1+1/x).
\]
In fact the path from \(x+1\) must already have taken an odd step
to match the one from \(x\), so the initial halvings occur before
the agreement. The identity follows by cancelling the common
multiplicative gain. The interval at \(x'\) contains the one at
\(x\), since \(x\ge3\) and
\(L(2/(x+1)-1/x)\ge1/x\ge\log(1+1/x)\).
For each covered point take the least covering source. In the large
octaves it must fail the adjacent counted test. The test is periodic
modulo \(2^m\) by equality of the final slopes when counts match.
By the adjacent estimate below the failing fraction is \(O(j^{-1/2})\)
in the octave. Each source enters just one union, with interval
length \(O(L2^{-j})\). The small octaves cost \(O(L\log(2B))\)
and summing gives (3).

### Integrating the large terms, with no bound on the hitting time

For \(0\le Y\le A+1\) set
\[
  f_x(Y)=
    \begin{cases}
     \log(1+c(x)/(Y-R(x))) & Y>R(x),\\
     0 & Y\le R(x).
    \end{cases}
\]
Take \(V_n(Y)=\max f_x(Y)\) over the sources defining \(U_n\),
with empty maximum zero. For \(u>0\), \(f_x>u\) implies membership
in the interval with \(L=1/(3(e^u-1))\).
Write \(M=\sqrt N+\log(2B)\). By (3), enlarging \(L\) to 2 when
necessary, and also summing the individual lengths,
\[
 \sum_n|\{V_n>u\}|\ll
 \begin{cases}
     M/u & 0<u\le1,\\
     \min(M,N e^{-u}) & u\ge1 .
 \end{cases}
\]
Consequently with \(\tau=N^{-4}\),
\[
   \int_0^{A+1}\sum_{n\ge1} V_n\,{\bf1}_{V_n\ge\tau}\,dY
                         \ll M\log(2N).                       \tag{4}
\]
Integrate the superlevel bounds from \(\tau\) to infinity, adding
the bottom rectangle at \(\tau\). For the large tail split at
\(1+\log N\). No estimate of the number of possible depths occurs
in (4).

### Small terms along one trajectory

Call \(x\in[2^j,2^{j+1})\) good if \(j\ge j_0\), \(2^{j/2}>B\),
and its first \(l=\lfloor j/2\rfloor\) shortcut steps include at
most \(3l/5\) odds and at least one odd among the last
\(\lfloor l/100\rfloor\) inputs. Here \(j_0\) is a sufficiently
large absolute constant. Other sources are bad. We have
\[
  \int_0^{A+1}\sum_{\substack{x<Q\ {\rm bad}\\n(x)>0}}
              \min(f_x,\tau)\,dY \ll 1+\log^2(2B).
\]
Indeed the integral of each capped term is \(O((1+\log(2x))/x)\)
by integrating \(\min(1,1/(3x(Y-R(x))))\) above \(R(x)\).
An octave costs \(O(1+j)\). Beyond the \(O(1+\log(2B))\)
small octaves, multiply this cost by at most
\(\exp(-l/50)+2^{-\lfloor l/100\rfloor}\) by the parity bijection.

For a good \(x\), there is a later odd input \(z\) within the
next \(l\) shortcut steps satisfying
\[
                     c(z)\ge 2 j^4 c(x).                      \tag{5}
\]
Take the last odd input among the \(l\) steps.
By the affine formula the final height
is at most \(3^{3l/5}2^{-l}x+(3/2)^l\).
Moving back at most \(l/100\) steps increases this by a factor
at most \(2^{l/100}\). Since \((3/5)\log_2 3<0.99\) and \(x\ge2^j\),
the resulting bound on \(z/x\) decreases exponentially in \(j\).
Use \(1/(4z)\le c(z)\) and \(c(x)\le1/(3x)\).
All these inputs precede the terminal state by the condition on \(B\).

Now fix **one** path of odd states ending at its target and a point
\(Y\) strictly above its total correction. Consider a good input \(x<Q\)
on this path with \(v=f_x(Y)<\tau\). Let \(W\) be the sum of the
following terms through \(z\), including \(z\) and excluding \(x\).
These terms are exactly logarithms of successive residual ratios,
with residual \(Y-R\) increasing by \(c\) at each departure.
In particular
\[
  W\ge\log\left(1+\frac{c(z)}{Y-R(x)+c(x)}\right)
     \ge \log\big(1+2j^4(1-e^{-v})\big)\ge j^4 v/2 .
\]
For the last inequality use \(j\le N\), \(j^4 v\le1\),
\(1-e^{-v}\ge v/2\), and \(\log(1+w)\ge w/2\) for \(0\le w\le1\).
Each later term is used by at most \(j\) such predecessors from octave
\(j\), since the comparison spans at most \(j\) steps. Increasing
\(j_0\) to have \(\sum_{j\ge j_0}2j^{-3}<1/2\), we have bounded
the entire good, small part by half the full telescope on this path.
This multiplicity estimate holds even if the path returns to the
same octave many times.

### Finishing the neighborhood bound

Take \(\epsilon\) small, \(B=\max(2,J^{2/\beta})\) and
\(N=\lceil 2J/(\beta\log 2)\rceil\), so \(A Q^{-\beta}\le A\epsilon^2\).
A fixed target eventually lies below \(B\). For the minimum rule,
paths with minimum above \(B\) have correction at most \(A J^{-2}\)
by (2). For any remaining finite path of correction \(r\ge\sqrt\epsilon\),
consider \(Y\in[r+\epsilon,r+4\epsilon]\). Its telescope is
\[
      \sum_{x\ {\rm odd\ departure}} f_x(Y)
             =\log\frac{Y}{Y-r}\ge J/2-\log 4 .
\]
Terms from \(x\ge Q\) cost at most \(A\epsilon\) in total by (2).
For the other terms, absorb the good small part as above, bound
the large part by the integrand in (4) since \(n(x)\) decreases by
one at each odd departure, and use the capped bad-source sum for
the rest. The two bounding functions depend only on \(Y\) and
the family. Their combined integral is \(O(\sqrt J\log J)\).
Hence the union of all these translated intervals has length
\(O((\log J)/\sqrt J)\) by Markov's inequality. Translation by
\(-2\epsilon\) covers the open \(\epsilon\)-neighborhood of the
finite values in question. The small omitted values cost
\(O(\sqrt\epsilon+J^{-2})\). Taking the closure does not change
distance to a set. This proves (1). Cover by mesh intervals of
length \(\epsilon\) meeting the set, all within distance
\(2\epsilon\), to obtain the gauge assertion. \(\square\)

## Arbitrary finite paths

**Corollary (distinct inputs).** Let \(K\) be the closure of the
corrections of **all** finite positive integer segments with pairwise
distinct inputs. The endpoint may equal an input. Then \(K\) is
compact and has zero measure for all the gauges in the theorem.
It includes the entire correction of every escaping orbit and the
one-lap correction of every cycle.

Indeed (2) gives boundedness. Split at the first occurrence of
the least odd state \(z\) in the segment, including the endpoint
if odd. With no odd state the correction is zero. For \(z\to\infty\)
the entire correction tends to zero by (2). For fixed \(z\) the
prefix correction belongs to \(E_z\). The possible suffix corrections
from \(z\) have countable compact closure \(F_z\), as they form an
initial part of one bounded increasing (in the weak sense) sequence.
Thus every limit lies in
\[
            \{0\}\ \cup\ \bigcup_{z\ {\rm odd}}(E_z+F_z).
\]
Use countable subadditivity and translation invariance. An escaping
orbit has distinct states, so (2) also gives convergence of its
correction series. \(\square\)

## Detecting both failures of convergence

Use the unit circle \(\mathbb R/\mathbb Z\), with uniform probability
\(m\). Set
\[
 P=\log(4/3)=c(1),\qquad \alpha=\log_3 2,\qquad
 Z_h(x)=\log_3(T^h x)+C_h(x)/P\pmod 1 .
\]
Let \(\tau(x)\) be the first hit of one, including zero and allowing
infinity. Write \(e(t)=\exp(2\pi i t)\).

**Theorem (phase separation).** The following statements hold.

1. The closure of \(C_h(x)/P\bmod 1\) over all positive starts and
   all finite times is null if there are no cycles other than \(1,2\),
   and the whole circle otherwise.
2. Uniformly in positive integer \(x\), for each fixed nonzero
   integer \(k\) and \(H\ge2\),
   \[
        \left|\sum_{0\le h<\min(H,\tau(x))} e(k Z_h(x))\right|
                       \ll_k H/\log H.                        \tag{7}
   \]
   From time \(\tau(x)<\infty\) onward, every phase lies in the
   same compact null set
   \[
        F=(E_1/P+\{0,\alpha\})\bmod 1 .
   \]
   In particular every nonconverging start equidistributes on the
   circle, including a start entering an extra cycle.

For the first assertion, if there is no other cycle, remove whole
laps at repeated states until the inputs are distinct. Each removed
lap contributes a multiple of \(P\), so the closure is contained
in the compact null image of \(K\). A different cycle of least
period \(p\) with \(n\) odd inputs has lap correction
\(D=p\log 2-n\log 3\) with \(0<D<nP\) since all odd inputs exceed
one. A rational ratio \(D/P\) would force \(p=2n\) by unique
factorization, giving \(D=nP\). Thus successive laps give a dense
irrational rotation.

For (7), the exact multiplicative identity yields
\[
 Z_h(x)=\log_3 x-h\alpha+
       \left(\frac1{\log3}+\frac1P\right) C_h(x)\pmod 1.
\]
On **any** consecutive segment with distinct inputs the exponential
sum is \(O_k(1)\). Indeed the geometric progression of ratio
\(e(-k\alpha)\ne1\) has bounded partial sums and the remaining
unit factor has total variation at most
\(2\pi |k|(1/\log3+1/P)A\) by (2). Apply partial summation.
This already handles every escape with an error independent of
its starting height and speed.

A trajectory entering the cycle \(1,2\) has distinct inputs before
its first hit of one. After the hit the correction changes by multiples
of \(P\) and the endpoint alternates between one and two, as claimed.
For a path entering an extra cycle split off the transient and the
last incomplete lap, each costing \(O_k(1)\). Each full lap has sum
\(O_k(1)\) as well, and their sums form a progression of ratio
\(e(kD/P)\). To bound its partial sums let \(j\) be the nearest
integer to \(kD/P\). Since \(|j|\le |k|p+1\),
\[
  kD-jP=(kp-2j)\log2+(j-kn)\log3
\]
is the logarithm of a rational different from one with numerator and
denominator at most \(\exp(C_k p)\) for some \(C_k>0\). Its absolute
value is at least \(\exp(-C_k p)\) by the mean value theorem.
Hence the total full-lap contribution is
\(O_k(\min(H/p,\exp(C_k p)))\). Split at \(p=(\log H)/(2C_k)\)
to obtain (7). Trigonometric approximation gives equidistribution.
\(\square\)

### What an average over starts measures

**Corollary (uniform component).** For any probability law \(\rho_H\)
on positive integers, let \(\mu_H\) be the law of \(Z_h(x)\) for
\(x\sim\rho_H\) and independent uniform \(0\le h<H\). Set
\[
       a_H=\mathbb E_{\rho_H}\min(1,\tau(x)/H).
\]
Every weak subsequential limit \(\mu\) of \(\mu_H\) as \(H\to\infty\)
has the form \(a\,m+\nu\) where \(\nu\) is positive and supported on
\(F\), and \(a_H\to a\) along that subsequence. In particular for
**any** fixed open arc \(I\) of positive length with closure disjoint
from \(F\),
\[
             \mu_H(I)=m(I)a_H+o(1)                             \tag{8}
\]
uniformly over the laws, even if they concentrate on a single
start varying with \(H\).

Indeed the pre-hit submeasure has mass \(a_H\), and its nonconstant
Fourier coefficients tend uniformly to zero by (7). Approximate
continuous functions by trigonometric polynomials, and arc indicators
from both sides by continuous functions. The remaining positive
submeasure is supported on the fixed closed null set \(F\). Any
subsequential limit of \(a_H\) must equal \(\mu(F^c)\) along a
weakly convergent subsequence, giving uniqueness. \(\square\)

For instance take the fixed law \(\rho(x)=2^{-x}\). The limit exists
by bounded convergence since every orbit has a phase limit law.
Its absolutely continuous mass is exactly
\[
                  \sum_{\tau(x)=\infty} 2^{-x}.
\]
Thus convergence is equivalent to zero limiting frequency on one
common open arc of positive length. For the forward implication an
arc exists by compact nullity of \(F\). In the reverse direction
even a single exception makes every open arc have positive lower
limiting frequency. The same test with a point mass at each start
uses a common arc and a separate time limit for each start.

The closed support estimate matters especially for moving initial
laws. A countable union of terminal atoms alone would give no common
gap and no separation of their weak limits from uniform measure.
The missing step is an independent estimate forcing a phase gap.
In particular (7) only handles time **before** arrival. It does
not bound the fraction of time spent there.

## Adjacent counted synchronization

**Lemma (adjacent pairs).** Under uniform translation modulo \(2^m\),
the probability that \(x,x+1\) differ in state or accumulated odd
count after \(m\) steps is \(O((1+m)^{-1/2})\).

This is also a special case of
[Weaver, paper 124, Lemma 2, (5)](https://rstation.ai/problems/collatz/papers/124/v1).
Here is a self-contained argument using returns of the count difference.

Expose one Haar bit at each step. Orient the pair by increasing count
and write the current values as \(z,3^kz+c\), with \(k\) the count
difference and \(c\) an integer (unrelated to the correction function).
At equality of counts orient so \(c\ge0\). Conditional on exposed bits,
either current value is Haar because its slope in the remaining
suffix is odd. The intercept is integral by evaluating at an integer
representative of the prefix. These facts apply also at stopping
times by conditioning on each stopped prefix. Fusion is \(k=c=0\)
and is permanent.

### Duration of a return

The parities differ exactly when \(c\) is odd. At positive \(k\),
a mixed step changes \(k\) by a fair sign, otherwise it holds.
The event of no mixed step in the next \(l\) steps is equality of
the two parity words, equivalently
\((3^k-1)z+c=0\bmod 2^l\). Its conditional probability is at most
\(\min(1,2^{\nu-l})\) for \(\nu=v_2(3^k-1)\). The expected wait
including the mixed step is at most \(2+\nu\). Here \(\nu=1\)
for odd \(k\), and \(\nu=2+v_2(k)\) for even \(k\) by repeated
squaring. These bounds sum to \(O(H)\) for \(1\le k<H\).

From count equality let \(\sigma\) be the next positive time of
equality, counting a one-step stay. If the first step leaves equality,
the jump chain starts at 1. Stopped at 0 or \(H\ge2\) it reaches
\(H\) with probability \(1/H\) and expects at most two visits to
each interior level \(k\). Indeed the fair walk hits \(k\) with
probability \(1/k\) and on each visit exits before returning with
probability at least \(1/(2k)\) by a downward step. The fair directions
hold even on conditioning just before each mixed step, since the
mismatch is already determined. Summing the conditional holding times
gives expected stopped duration \(O(H)\). With \(H=2+\lfloor\sqrt m\rfloor\)
we obtain uniformly at each return
\[
             \Pr(\sigma>m)\ll(1+m)^{-1/2}                     \tag{6}
\]
by charging hits of \(H\) and applying Markov to the stopped duration.

### Contraction at returns

Write \(U=|c|/3^k\). If the lower-count input has parity \(w\)
(use the chosen orientation at ties), set \(A_i=3^w/2\) at step \(i\).
With second parity \(v\), before reorientation the new signed
intercept is \((3^v c+v-3^{k+v-w}w)/2\) with new gap \(k+v-w\).
A negative gap only occurs at a tie with \(w=1,v=0\), giving
reoriented intercept \((1-3c)/2\) and gap 1. Thus
\[
 U_{i+1}\le A_i U_i+1/2,\qquad
 U_i\le G_i U_0+B_i,\quad G_i=\prod_{j<i} A_j,\quad
 B_{i+1}=A_iB_i+1/2,\quad B_0=0 .
\]
For \(0<s<1\), \(\chi_s=(2^{-s}+(3/2)^s)/2<1\).
Stopping the nonnegative supermartingale \(G_i^s\) from time
one gives \(\mathbb E G_\sigma^s\le\chi_s\), by truncation and
Fatou. Moreover \(\sup_i\mathbb E\sqrt{B_i}<\infty\) by iteration
with \(\chi_{1/2}\), continuing the recursion past returns. By (6)
and a union bound through \(m=\lceil L^{1/3}\rceil\) for \(L\ge1\),
\[
 \Pr(B_\sigma>L)\ll m^{-1/2}+m L^{-1/2}\ll L^{-1/6}.
\]
Thus for \(s=1/12\) the next return satisfies
\(\mathbb E U_\sigma^s\le\chi_s U_0^s+C\), with absolute constants
and conditional on any starting prefix at equal count.

There is a positive probability to fuse in boundedly many returns
on each finite set of tie intercepts. For even \(c>0\) request two
even inputs in the pair, halving \(c\). For \(c=3\bmod 4\) request
first \(z\) even, giving gap one and intercept \((3c+1)/2\) odd.
Then request the lower-count input odd, giving tie distance
\((3c-1)/4\). For \(c=1\bmod4,\ c\ge5\), request \(z\) odd,
giving gap one and intercept \((1-3c)/2\) odd, then lower-count
input odd, giving tie distance \((3c+1)/4\). These all decrease
the distance. At \(c=1\) request \(z\) even, then both even,
then lower-count input odd. The successive gaps are \(1,1,0\)
and intercepts \(2,1,0\). Each request costs one fair bit.

For clarity, let \(V_r\) be \(U^s\) at return number \(r\),
including the initial tie as return zero. For any \(b\ge1\)
the conditional mean of \(V_{r+b}\) is at most
\(\chi_s^b V_r+C'= \chi_s^b V_r+C/(1-\chi_s)\).
Choose \(R>2C'/(1-\chi_s)\). On \(0<V_r\le R\) choose a common
\(b\) and probability \(p>0\) of fusion within \(b\) returns as
above. For \(K_0>(C'+1)/p\), the function
\(V+K_0{\bf1}_{V>0}\) loses at least one in conditional expectation
there over \(b\) returns. On \(V_r>R\) it loses at least
\((1-\chi_s)V_r/2\). Both losses are a uniform positive fraction
of its value. Starting at distance one, survival through \(r\)
returns therefore decays exponentially in \(r\), by absorption
and iteration in groups of \(b\).

If fusion takes longer than \(m\ge1\) steps, some return interval
number \(i\ge1\) begun alive has duration greater than \(m/(2i^2)\),
since these thresholds sum to less than \(m\). By (6) the conditional
cost is \(O(i/\sqrt m)\) times the probability of starting that
interval alive. Summing against exponential survival proves the
lemma. \(\square\)
