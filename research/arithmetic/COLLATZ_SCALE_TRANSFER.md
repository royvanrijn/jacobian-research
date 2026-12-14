# A square-root exponent for losses forced by a Collatz exception

Use the positive shortcut map \(T(2u)=u,\ T(2u-1)=3u-1\).
Let \(\tau\) be the first hit of one, including zero and allowing
infinity. Write \(I_j=(2^j,2^{j+1}]\cap\mathbb N\). For \(x\in I_j\)
give \(x\) the binary label
\[
             c(x)={\bf1}_{\tau(x)\le 5j}.
\]
The label at 1 can be set to one. Define the **loss** and cumulative
loss by
\[
 U_j=2^{-j}\#\{u\in I_j:c(u)=1,\ c(2u-1)=0\},\qquad
 S_K=\sum_{1\le j<K}U_j.
\]
Both are finite tests. At each scale only the two indicated finite
deadlines are used. Put
\[
  w_j=\sqrt{\log\log(j+16)/j},\quad
  \mu=\log_2(4/3),\quad \kappa=2/\mu<5.
\]
Unmarked logs are natural.

**Theorem (late losses).** Use the fixed-target predecessor input
specified below. If even one positive start fails to reach one, then
\[
                 \sum_{j\ge1} w_j U_j=\infty.                  \tag{1}
\]
Unconditionally \(U_j\ll j^{-1/2}\). Consequently under the same
input a counterexample requires
\[
    \limsup_{K\to\infty}\frac{\log(1+S_K)}{\log K}=\frac12 .
                                                                    \tag{2}
\]
In particular \(S_K=O(\sqrt K/(\log K)^{1+\epsilon})\) for any
fixed \(\epsilon>0\) would suffice for convergence. We do not prove
this saving. The theorem also holds with the eventual reach-one
indicator as label, with the corresponding losses, which are no
longer finite tests.

[Lean Assurance Lab, paper 275, C148](https://rstation.ai/problems/collatz/papers/275)
uses these same octaves, children and late deadlines. Its lower
bound in case of failure is of order at least \(\log^* K\) for
**all** large \(K\). The exponent in (2) is along a subsequence.
Neither the quantifiers nor the central-clock comparison in C152
should be interchanged. The argument below also uses the binary
limit idea in [paper 212, Density from dyadic siblings](https://rstation.ai/problems/collatz/papers/212),
where an unweighted sum controls the variation of an invariant
coloring. Here the profiles are sampled at scales \((4/3)^N\).
After \(n\) odd inputs the multiplicative part of the orbit moves
back exactly \(n\) such levels up to a power of two. It costs only
about \(\sqrt n\) binary levels to absorb the typical error in that
power. We use **many possible stopping dates** to keep the additive
error bounded.

In terms of the [phase separation theorem](COLLATZ_TERMINAL_SUPPORT.md),
(1) is necessary for any positive uniform component in the limiting
phase law for weights \(2^{-x}\). This gives a sufficient arithmetic
test for its disappearance that involves adjacent inputs and finite
times only. No independence of different trajectories is assumed.

## A transfer between resolutions

The main argument needs no predecessor theorem. It works for both
labels above. In fact for the eventual label it works for any binary
\(T\)-invariant function on the positive integers.

**Proposition (stabilization).** If \(\sum_j w_j U_j<\infty\),
the fractions of ones in \(I_j\), averaged over \(1\le j\le K\),
tend to zero or one.

### Comparing neighboring cells

Let \(p_j\) be the fraction of ones in \(I_j\), \(D_j\) the fraction
of the \(2^{j+1}\) children whose label differs from their parent's,
and \(A_j\) the sum of absolute differences on adjacent pairs
internal to \(I_j\), divided by \(2^j\). A one never loses on the
even branch. Counting positive and negative changes gives
\[
        D_j=p_{j+1}-p_j+U_j,\qquad
        A_{j+1}\le 2D_j+A_j/2.                              \tag{3}
\]
For the inequality compare each child first to its parent, paying
at most twice for each child and once for each adjacent parent
pair. Since the weights are eventually decreasing to zero, summation
by parts followed by geometric summation gives
\[
               \sum_{j\ge1} w_j(D_j+A_j+2^{-j})<\infty.        \tag{4}
\]

Write \(F(v)=c(\lceil 2^v\rceil)\). For \(v\in[j,j+1]\), apart
from endpoints, \(F(v+1)\) uses one of the children. The measure
where the two values differ is \(O(D_j)\), by the logarithmic
change of variable. For each fixed integer \(B>0\), the measure
where an integer within \(B\) of \(\lceil2^v\rceil\) has a different
label is \(O_B(A_j+2^{-j})\). Indeed each internal boundary costs
at most \(2B+2\) cells, and the two ends of the octave account
for the last term.

### A strip of binary levels

Set \(\rho=1.01\), \(K_i=\rho^i\), \(J_i=[K_i,K_{i+1})\cap\mathbb Z\).
Use only large \(i\) and fix a bounded real interval of parameters
\(t\). Put
\[
       x_N(t)=\lceil 2^{\mu N+t}\rceil,\quad
       g_N(t)=c(x_N(t)),\quad
       p_i^*(t)=\frac{1}{|J_i|}\sum_{M\in J_i} g_M(t).
\]
Here \(p_i^*\) averages over levels while \(p_j\) averaged over
integers. Write \(K=K_i\) and \(L=C_0\sqrt{K\log(i+2)}\) with
a sufficiently large absolute \(C_0\).

Call \(M\in J_i\) defective at \(t\) if for some integer
\(|l|\le L\) some positive integer within the fixed distance \(B\)
of \(\lceil 2^{\mu M+t+l}\rceil\) has label different from \(g_M(t)\).
To test all shifts, compare consecutive shifts just once along the
strip, and test the neighboring integers at each shift. By (3)–(4)
and the two measure estimates above, the integral of the defective
fraction over the parameter interval is at most
\[
  O_B\left(\frac{1+L}{K}
       \sum_{K/4\le j\le K}(D_j+A_j+2^{-j})\right) .           \tag{5}
\]
Here and below constants may depend on the fixed interval. For each
fixed \(l\), a given octave is used by only boundedly many \(M\),
since their unshifted log heights are spaced by \(\mu\). All shifts
stay in the displayed range for large \(i\). For \(j\asymp K_i\),
\((1+L)/K\ll w_j\), and the ranges in (5) have bounded overlap.
Hence for almost every \(t\) the defective fraction tends to zero.
This holds simultaneously for every fixed positive integer \(B\).

### Many usable dates on one orbit

Fix \(a=2\) or \(3\), take \(N\in J_{i+a}\), and consider
\(n=N-M\) for \(M\in J_i\). Then \(0.009K\le n\le0.05K\).
Let \(s_n\) count the shortcut steps through and including the
\(n\)-th odd input of \(x_N(t)\). Write \(s_0=0\),
\(e_n=s_n-s_{n-1}\). Exactly
\[
 T^{s_n}x_N=3^n2^{-s_n}x_N+B_n,\qquad
 B_0=0,\qquad B_n=3\,2^{-e_n}B_{n-1}+1/2.                    \tag{6}
\]
For every fixed \(0<\delta<1\) there is a constant \(B'\) such
that for almost every \(t\), a fraction tending to one of the
indices \(N\in J_{i+a}\) have
\[
      |s_n-2n|\le L,\qquad B_n\le B'                          \tag{7}
\]
for all but at most a fraction \(\delta\) of the \(M\in J_i\).

Here are details of the probability estimate. Up to
\(b=\lfloor K/5\rfloor\) shortcut steps the parity word is a
bijection of residues modulo \(2^b\). After fixing a prefix the
remaining bit acts on the current state with odd slope. Since
\(2^b=o(2^{\mu N})\), the measure of parameters selecting any
collection of these words is bounded by an interval-dependent
constant times its fair-bit probability. This follows by counting
each residue in the range of \(x_N(t)\), with each integer carrying
measure \(O(2^{-\mu N})\). In the infinite fair-bit model the gaps
\(e_n\) are independent with mass \(2^{-e}\) for \(e\ge1\).
We can charge every event that needs more than \(b\) bits to the
failure of \(s_{\lfloor0.05K\rfloor}\le b\). This is a prefix event
of exponentially small probability by the binomial tail.

For the clocks, the probability of any deviation larger than \(L\)
in the stated range is \(O((i+2)^{-3})\). Indeed
\(\log\mathbb E\exp(\lambda(e_1-2))\le C\lambda^2\) near zero
by the geometric series. The exponential maximal inequality through
\(\lfloor0.05K\rfloor\), using both signs and \(|\lambda|\) a
small constant times \(L/K\), gives \(2\exp(-cL^2/K)\).

For the offsets,
\[
       \chi=\mathbb E\sqrt{3\,2^{-e_1}}
           =\sqrt3/(2\sqrt2-1)<1 .
\]
Thus \(\sup_n\mathbb E\sqrt{B_n}<\infty\). Start the recursion
anew at zero just \(r=\lceil C_1\log K\rceil\) gaps before each
date, getting \(\widetilde B_n\). The expected square root of the
discarded part is \(O(\chi^r)\) by independence. For large \(C_1\)
the probability that any discarded part exceeds 1 is \(O(K^{-2})\).
Choose \(B'\) so that each truncated variable exceeds \(B'-1\)
with probability at most \(\delta/2\). The indicators are independent
at separations at least \(r\), so the variance of their fraction is
\(O(r/|J_i|)\). Chebyshev bounds the probability of a fraction above
\(\delta\) by \(O_\delta((\log K)/K)\). All failure bounds are
summable over \(i\), uniformly in \(N\) in the indicated block.
Integrate the fraction of failing \(N\) and sum over \(i\). This
proves (7) with the stated quantifiers, without any joint randomness
requirement on different starting levels.

### Propagating a positive fraction

For (7), the multiplier \(3^n2^{-s_n}=2^{-\mu n+2n-s_n}\)
is below one for large \(i\). Equation (6) places the actual
endpoint within \(B=\lceil B'\rceil+2\) of
\[
                 \left\lceil2^{\mu M+t+2n-s_n}\right\rceil .
\]
If \(M\) is not defective and \(g_M(t)=1\), this endpoint has
label one. For an invariant label so does \(x_N(t)\).
For the deadline label let \(j,j'\) be the actual octave indices
of \(x_N(t)\) and its endpoint. Their difference is at least
\(\mu n-L-O(1)\), even at a boundary. Therefore
\[
                5(j-j')-s_n\ge(5\mu-2)n-6L-O(1)>0.            \tag{8}
\]
Concatenation of the steps proves \(g_N(t)=1\) in this case too.
The strict margin in (8) explains the use of a late deadline.

Fix a typical \(t\) for (5) and (7), using a countable choice of
positive rational \(\delta\) and exhausting the real line by
bounded intervals. Whenever \(p_i^*(t)>3\delta\) at sufficiently
large \(i\), every good \(N\) in either of the next blocks at
distances 2 and 3 has an available \(M\) of label one. Thus both
\(p_{i+2}^*(t)\) and \(p_{i+3}^*(t)\) are at least one minus their
respective exceptional fractions. For \(\delta<1/6\) these bounds
eventually exceed \(3\delta\) again. Since every integer at least
two is generated by 2 and 3, a positive limsup implies convergence
to one, by taking \(\delta\) sufficiently small. Otherwise the
limit is zero.

Write \(p(t)\) for this binary limit. It is \(\mu\)-periodic
almost everywhere because \(t\mapsto t+\mu\) shifts \(N\) by
one in each average. It is also 1-periodic by (5) with shift one.
Since \(\mu\) is irrational, \(p\) is constant almost everywhere,
for instance by Fourier series on the unit circle. Denote the
constant by \(c_*\). Integrating \(|g_N(t)-c_*|\) over
\(0\le t<\mu\) and averaging over \(N\in J_i\) gives a limit of
zero by bounded convergence. These intervals tile the log axis.
The same average through any cutoff tends to zero by summing
complete geometric blocks and bounding a partial last block by
the full block, whose length is \(O(\text{cutoff})\).
On each whole octave the logarithmic and uniform integer weights
are comparable. Hence the average of \(|p_j-c_*|\) tends to zero,
as required. \(\square\)

## The arithmetic input and the exponent

We need just the following consequence of the
[prescribed-clock prefix theorem](COLLATZ_PRESCRIBED_CLOCKS.md#leading-bits-and-a-growing-target),
with its external joint inverse-word estimates. For each fixed
positive \(b\) prime to three, a positive fraction depending on
\(b\) of each sufficiently large octave first hits \(b\) within
\(\kappa j+O_b(\sqrt j)\) steps. Indeed take leading word 1,
bit length \(j+1\) and singleton blocks in (7) there. Changing
the two endpoints of the octave costs at most two integers.
This fixed-prefix application does not need a quantitative
irrationality exponent or the growing-block merger estimate.

Apply this first with \(b=1\). Since \(\kappa<5\), a positive
fraction of each large octave has label one. If a counterexample
exists, its orbit contains a unit \(b\). Remove initial halvings
and, if the resulting odd number is divisible by three, take one
more shortcut step, which is a unit. Every start visiting this
\(b\) has label zero. Thus both fractions are bounded below,
contradicting stabilization if the series in (1) converges.
For a nonconstant invariant binary labeling the same argument
applies to a unit of each label.

To bound \(U_j\) from above, compare \(2u-1,2u\) through
\(\lfloor j/2\rfloor\) shortcut steps. Neither hits one during
this comparison. A counted fusion gives equal hitting times,
including infinite times. The even child of a certified parent
is certified, so a loss requires failure of fusion. The
[adjacent pair lemma](COLLATZ_TERMINAL_SUPPORT.md#adjacent-counted-synchronization)
bounds the Haar failure probability by \(O(j^{-1/2})\).
Restricting to odd first starts costs a factor of two, and the
octave samples these residues exactly. The same proof works for
any invariant labeling.

Finally, if \(S_K\ll\sqrt K/(\log K)^{1+\epsilon}\), the
contribution to (1) from \(2^l\le j<2^{l+1}\) is
\(O(\sqrt{\log(l+2)}/l^{1+\epsilon})\), a summable bound.
Together with \(S_K\ll\sqrt K\) this gives (2). \(\square\)

## A lower bound at every cutoff

**Corollary (all cutoffs).** Use also the growing-prefix case of
the prescribed-clock theorem, with its quantitative rotation input.
If there is a counterexample \(b\) prime to three, for all large
integers \(H\) one has
\[
             \sum_{\lfloor0.01\log_2 H\rfloor\le j<H}
                         U_j \gg_b \sqrt{\log H}.              \tag{9}
\]
This holds for both labels. In particular even
\(\liminf S_H/\sqrt{\log H}=0\) would suffice for convergence
with these inputs.

We give the finite propagation argument since (2) alone gives no
such conclusion. Work on \(0\le t<\mu\) with Lebesgue measure.
Choose the first \(i_0\) with \(K_{i_0}\ge0.05\log_2 H\) and
the first \(i_1\) with \(K_{i_1}\ge H/3\). Write \(K_0'=K_{i_0}\)
and \(R=\lfloor0.01\log_2 H\rfloor\). For all large \(H\),
\[
             E=\{t:p_{i_0}^*(t)>3\delta\}
\]
has measure at least a fixed \(e>0\) for some fixed
\(0<\delta<1/6\). Indeed, integrating the average over the tiled
intervals at the starting block gives a fixed positive lower bound
by the supply of certified starts in every whole octave. Take
\(\delta\) sufficiently small.

For **each** \(N\in J_{i_1}\) we have
\[
                 \int_E (1-g_N(t))\,dt\ge \eta_b>0 .           \tag{10}
\]
To see this, \(E\) is a union of
\(O(1+K_0'2^{\mu\rho K_0'})\) intervals up to finitely many
endpoints, by counting the jumps of the initial step functions.
On the final log interval \(\mu N+[0,\mu)\), use the cells for
leading words of length \(h=\lfloor0.08\log_2 H\rfloor\), splitting
at octave boundaries. A cell of bit length \(D\) corresponds to
a consecutive integer interval of length \(2^{D-h}\), up to a
one-site shift from the ceiling convention. Here \(D\asymp H\)
so \(h\le0.12\log_2(D-\log_2 b)\) eventually. By the prefix
theorem with singleton blocks a fraction \(\gg 1/b\) of the
integers in every full cell visits \(b\) and thus has label zero.
The same fraction up to constants holds in log measure since the
Jacobian varies by at most a factor two within an octave. The cells
cut by endpoints of the translated \(E\) or the log interval cost
at most
\[
        O\big((1+K_0'2^{\mu\rho K_0'})2^{-h}\big)=o(1)
\]
in measure. This proves (10) with \(\eta_b\) independent of \(H\).

For \(i_0\le i\le i_1-2\) now use
\(L_i=C\sqrt{K_i\log(i-i_0+2)}\). All margins in (6)–(8)
hold uniformly for large \(H\). Use \(B',B\) for the chosen
\(\delta\). For each transition of length 2 or 3 ending at or
before \(i_1\), let \(r_{i,a}(t)\) be the fraction of indices
in its destination block failing the many-date condition (7).
By the same maximal and truncation estimates
\[
 \sum_{i,a}\int r_{i,a}\,dt
 \ll_\delta\sum_{d\ge0}(d+2)^{-cC^2}
                   +\sum_{i\ge i_0}\frac{\log K_i}{K_i}.
\]
This can be made arbitrarily small by choosing \(C\) large and
then \(H\) large. Let \(v_i(t)\) be the defective fraction at the
source as in (5). For a constant depending on \(B,C\),
\[
 \sum_i\int v_i\,dt\ll_{B,C}
          \frac{1+\sum_{R\le j<H}U_j}{\sqrt{K_0'}} .           \tag{11}
\]
Indeed \((1+L_i)/K_i\ll_C1/\sqrt{K_0'}\) by geometric growth.
All the summed ranges in (5) lie inside \([R,H)\) with bounded
overlap. Sum (3) without weights over this interval, using that
\(p_j,A_j\) are bounded at its ends.

Choose \(0<\lambda<1/2\) so \(\mu\lambda<\eta_b/4\). Outside a
set of measure at most
\[
          \lambda^{-1}\sum_{i,a}\int r_{i,a}
                        +\delta^{-1}\sum_i\int v_i ,
\]
each transition carries \(p_i^*>3\delta\) to \(p_{i+a}^*\ge
1-\lambda>3\delta\). Since \(i_1-i_0\) is a sum of twos and
threes for large \(H\), on the remaining part of \(E\) we have
\(p_{i_1}^*\ge1-\lambda\). If the sum of losses in (9) were below
a sufficiently small constant times \(\sqrt{K_0'}\), the displayed
exceptional measure would be below \(\eta_b/2\), by the choices
above and (11). This contradicts (10) averaged over \(N\).
As \(K_0'\asymp\log H\), this proves (9). \(\square\)

## What remains

The transfer restricts the sparsity of losses. It leaves open
whether they can actually reach the required frequency. At one
scale counted nonfusion is
only a necessary condition for loss. Even two starts that miss
early fusion can later both reach one in time. A sufficient next
estimate would save a factor of \((\log K)^{1+\epsilon}\) on
average over \(K\le j<2K\) relative to the adjacent nonfusion
bound. This concerns the fraction of surviving pairs that lose
a certificate. Neither the scalar tail nor the closed terminal
support estimate controls that fraction here.
