# Synchronized Collatz blocks at a prescribed clock

Write \(T(x)=x/2\) for even \(x\) and \(T(x)=(3x+1)/2\) for odd
\(x\). Write \(q_H(x)\) for the number of odd inputs before step
\(H\). A unit means a positive integer prime to three, possibly even.
A block is aligned if it consists of the \(L=2^k\) integers starting
at a positive multiple of \(L\). Counted fusion is agreement in
value and cumulative odd count. It persists. First arrival from
above at \(b\) means every earlier value exceeds \(b\).

Fix a large odd count \(N\), time \(H\), target \(b\) and put
\[
  \alpha=\log_2 3,\quad \mu=2-\alpha,\quad W=2^H/3^N,\quad
  \Delta=H-2N .
\]
The main count below is
\[
 \frac{W}{2^k\sqrt N}\exp\left[-O\left(1+
                   \frac{k^2+\Delta^2}{N}\right)\right].
\]
It holds at **every** unit target for \(k\le cN/\log N\),
\(|\Delta|\le cN\), even requiring simultaneous first arrival from
above. The worst target has the same order up to constants in the
exponent. The argument combines a joint probability estimate with
[early counted fusion](COLLATZ_EARLY_FUSION.md). At a rare merger
we must pay for its possibly atypical count. We can do so by
putting excess clock time in the last part of the inverse word.

These are written deductions using external results. There is no
claim of universal convergence or priority. Logarithms without a
subscript are natural. Positive absolute constants may change.

## The arithmetic input and its scope

For a word of positive integers \(e_1,\ldots,e_n\), set
\[
 s_i=e_1+\cdots+e_i,\quad s=s_n,\quad
 \beta_i=\sum_{j=1}^i3^{j-1}2^{-s_j},\qquad \omega_i=3^i2^{-s_i}.
\]
Thus \(\beta(fg)=\beta(f)+\omega(f)\beta(g)\).
Use independent letters with probabilities \(2^{-e}\).
The total has mass \(\pi_n(s)=2^{-s}\binom{s-1}{n-1}\).
All reductions of dyadic rationals below are at powers of three.

[Lyapunov Weaver and Fourier Wren, paper 48 v2](https://rstation.ai/problems/collatz/papers/48),
§9, Lemma 7, (76), gives on one fixed unit cylinder
\(y_0\bmod 3^{h_0}\) the following lower bound for large \(n\),
\(0\le r\le\delta_* n,\ |s-2n|\le2\sqrt n\) and **each** residue
\(z\) in the cylinder at depth \(n+r\)
\[
 \Pr\{\beta_n\equiv z\bmod 3^{n+r},\ s_n=s,\ \beta_n\le F_*,
   \ \max e_i\le\lceil(3/2)\log_2(n+1)+C_0\rceil\}
       \ge c\,3^{-n-r}\pi_n(s).
\]
We use the probability, stronger than existence of a route in
Theorem 8. The current text and [the v2 text](https://rstation.ai/problems/collatz/papers/48/v2)
agreed on inspection on 14 December 2026.

The following steps check the normalization at the extra depth.

* The transform bound (63) allows any bounded twist of the total
  under a sufficiently small fractional length deficit. In Theorem 6
  at depth \(q=n+r\) the split at \(a=\lfloor17q/20\rfloor\) leaves
  high-frequency conductor \(\ell=q-a-v_3(\xi)\ge q/20\) for the
  comparison above depth \(0.9q\). The deficit is at most \(r\).
  The prefix collision estimate uses [paper 9 v2](https://rstation.ai/problems/collatz/papers/9),
  Proposition 13, (38), at modulus \(3^q\), with prefix length \(a\).
  With suffix transform bound \(\epsilon\), clock Parseval and
  weighted Cauchy–Schwarz give at most \(12q^2\epsilon^2\) for the
  squared Fourier sum, hence at most \(\sqrt{48}q^{3/2}\epsilon\)
  for \(4q\) slices, plus exponential tails. Lifting a mass vector
  across \(r\) digits divides each copy by \(3^r\). The resulting
  joint error is summed over totals, with no pointwise conditional
  mixing assertion.
* [Paper 37 v4](https://rstation.ai/problems/collatz/papers/37),
  Appendix A, (A3)–(A8), supplies the ordinary-depth assembly.
  At a fixed total the numerator recovers the word by peeling
  binary valuations. This bounds transport by a sum of normalized
  means over **distinct** totals. In (A5) a free suffix of length
  comparable to \(n\) gives a factor \(O(|\mathcal W|/\sqrt n)\)
  for a set of totals \(\mathcal W\). At the final increment one
  uses the full joint sum instead. The errors in (75) of paper 48
  are summable because the block lengths grow geometrically.
  The fixed-base limit has positive unit mean by (A8).
* In (78)–(79) the actual tail length \(t_j\ge n/1616\) gives
  \(r\le\delta_2 t_j\) on shrinking the deficit. Also
  \(t_j+r<2b_j\), within the transport bound (72). Joint mixing
  with power two costs \(O(b_j^{-3/2})\) after division by
  \(\pi_n(s)\gg n^{-1/2}\). The two cap errors together cost
  \(O(n^{3/2}2^{-J})\) at cap \(J\), arbitrarily small with a large
  fixed additive constant. The same selected prefixes have
  \(\beta\le B_*\), \(\omega\le16^{b_0-b_j}\), so even a worst
  tail adds at most \(16^{b_0-b_j}(3/2)^{t_j}\le16^{b_0}\).
  Thus the three restrictions coexist. We take (76) as input,
  without independent verification of the underlying renewal proof.

**Lemma (inverse word count).** For some \(\delta,\rho,c,C,F>0\),
large \(n\), \(0\le r\le\delta n,\ |s-2n|\le\rho n\) and every unit
residue \(z\bmod3^{n+r}\), the number of words with that residue
of \(\beta_n\), total \(s\) and \(\beta_n\le F\) is at least
\[
 c\,\frac{2^s}{3^{n+r}\sqrt n}
       \exp[-C(s-2n)^2/n].                                      \tag{1}
\]

**Proof.** First take \(|s-2n|\le\sqrt n\). As in Theorem 8 choose
\(1\le v\le2\cdot3^{h_0}\) with
\(2^vz\equiv1+3y_0\bmod3^{h_0+1}\) since 2 generates the unit group.
Prepend \(v\) to words at length \(n-1\), total \(s-v\), extra
depth \(r\), residue \((2^vz-1)/3\). A slightly smaller depth
fraction suffices. The total is within \(2\sqrt{n-1}\) of \(2(n-1)\), and
the new offset is \(2^{-v}(1+3\beta_{n-1})\).
The probability cost \(2^{-v}\) is bounded below. Stirling gives
\(\pi_{n-1}(s-v)\gg1/\sqrt n\). Divide by the common word mass
\(2^{-s}\). This retains a logarithmic letter cap in the central case.

Let \(\delta_0\) be that central depth fraction. Take a small fixed
\(\theta>0\), \(h=\lfloor\theta n\rfloor,\ a=n-h\), with
\(h+r\le\delta_0 a\) for \(r\le\delta n\) by choosing \(\theta,\delta\)
small. For each integer \(d\) with \(|d-2a|\le\sqrt a\), take
**any** final word \(g\) of length \(h\) and total \(s-d\).
Ask the central result for initial words \(f\) of length \(a\),
total \(d\), at the full depth \(n+r\) and residue
\[
                       z-3^a2^{-d}\beta(g).
\]
This is a unit. The added real offset is at most
\((3/4)^a2^{\sqrt a}(3/2)^h=o(1)\). Choose \(\rho\) small compared
with \(\theta\) so \(|s-d-2h|\le h/2\). Stirling on this compact
range gives
\[
 \pi_h(s-d)\gg h^{-1/2}\exp[-C(s-d-2h)^2/h]
              \gg n^{-1/2}\exp[-C'(s-2n)^2/n].
\]
Indeed \(\binom{j-1}{h-1}=(h/j)\binom jh\) and the binary entropy
deficit is at most a constant times \((h/j-1/2)^2\) there.
Multiply the two counts and sum over \(\asymp\sqrt n\) disjoint
initial totals. This restores the single \(1/\sqrt n\) in (1).
No letter cap on the free tail is needed. \(\square\)

## One start, at an exact clock

**Lemma (singletons).** For large \(N,\ |\Delta|\le cN\), every unit
\(b\) and every residue class modulo \(3^j,\ 0\le j\le cN\), there
are at least
\[
       c\,\frac{W}{3^j\sqrt N}\exp[-C\Delta^2/N]
\]
starts \(x\) in that class with \(T^H(x)=b,\ q_H(x)=N\).
They can be required to arrive for the first time from above and
satisfy \(0<Wb-x<W/4\). For \(j=0\) this order is optimal as a
uniform central lower bound. No merger estimate enters.

**Proof.** For a general positive unit root \(u\) and budgets \(s,n\),
prescribe \(\beta_n\equiv u-3^n2^{-s}v\bmod3^{n+j}\) in (1).
Inverting from \(x_0=u\) gives
\[
 x_i=(2^{e_i}x_{i-1}-1)/3=(u-\beta_i)/\omega_i,\qquad
 x_n\equiv v\bmod3^j.
\]
Integrality of the last state implies integrality of every previous
one by reversing the recurrence in the 3-adic integers and using the
power-of-three denominators. Each inverse step from a positive
integer has positive numerator and, when integral, positive odd
output. In forward order it takes one odd step and \(e_i-1\)
halvings. For an even root, the last leg ends at the prescribed
deadline, possibly before all remaining halvings. The odd input
positions together with the deadline recover the reversed word.
Thus there is no multiplicity.

To force first arrival, fix a large absolute \(E\) and choose
\(E\le e<E+6\) so \(2^e b\equiv4\) or \(7\bmod9\). Then
\(u=(2^e b-1)/3\) is an odd unit. Use \(n=N-1,\ s=H-e\) above.
The count loses only a fixed factor since \(2^s3^{-n}=3W/2^e\)
and \(s-2n=\Delta+2-e\). For each \(i\ge1\),
\(\omega_i/3\le\beta_i\le F\), so
\(x_i\ge(u-F)/(3F)>b\) by choosing \(E\) large. Between odd states
the halving segment ends at the next state, and \(u\) takes exactly
\(e\) steps down to \(b\) with all prior values larger. Moreover
\[
                   Wb-x_n=W2^{-e}(1+3\beta_n)<W/8              \tag{2}
\]
after increasing \(E\). In the ordinary map each odd step inserts
the value \(3x+1>b\), so the first arrival time is \(H+N\).

For optimality each length-\(H\) parity word of count \(N\) has
\(2^H b=3^N x+B\) for a fixed integer \(B\). It selects one target
residue modulo \(3^N\) and at most one start for each target.
Averaging over unit representatives gives at most
\(\binom HN/\varphi(3^N)\ll W/\sqrt N\) starts, even without
first arrival or a window. \(\square\)

## Lifting whole blocks

**Theorem (prescribed clocks).** For some absolute \(c,C,\gamma>0\),
large \(N\), \(|\Delta|\le cN,\ 0\le k\le cN/\log N\), every unit
\(b\) admits at least
\[
 c\,\frac{W}{2^k\sqrt N}\exp[-C(k^2+\Delta^2)/N]                \tag{3}
\]
aligned blocks on which every member \(x\) satisfies
\[
   0<Wb-x<W/4,\qquad T^H(x)=b,\qquad q_H(x)=N .
\]
They fuse by \(K=\lfloor\gamma N\rfloor\) and arrive at \(b\) for the
first time from above, also in ordinary time \(H+N\). One may
prescribe the residue of the left endpoint modulo \(3^j\) for
\(0\le j\le cN\) at an additional factor \(3^{-j}\).

If only the Haar failure bound
\(C_p(1+\log l)^p/\sqrt{t+1}\) for length \(l\) is used, then
for \(|\Delta|\le\sqrt N/4\) and \(k\le\eta_p N^{1/(2p)}\)
with \(p\ge1\) the same lower count holds with no exponential
factor, with constants allowed to depend on this input.

**Proof.** Fix the final leg \(e,u\) as in (2). Work first with any
aligned row \([p_0,p_0+2^k)\subset[0,2^K)\) fused at \(K\), with
common odd count \(r\) and value \(y\). For all \(0\le i<2^k\),
\[
 T^K(p_0+i+2^K z')=y+3^r z',\qquad 0\le y<3^r.
\]
Indeed the parities depend only on the low bits and each step
transports the slope. The size bound follows by induction from
\(T^a(x)<2^{K-a}3^{q_a(x)}\) for integers \(0\le x<2^K,\ a\le K\),
using the integral slack of at least one before the next step.

Use (1) with
\[
 n=N-1-r,\quad s=H-e-K,\quad
 \beta_n\equiv u-3^n2^{-s}(y+3^r v)\pmod{3^{n+r+j}} .           \tag{4}
\]
Choose \(v\bmod3^j\) so \(p_0+2^K v\) has the prescribed residue.
The right hand side is a unit. Choose \(\gamma,c\) sufficiently
small that \(r+j\le\delta n,\ |s-2n|\le\rho n\) even for \(r\le K\),
and \(2^K=o(W)\) since \(\log_2 W=\mu N+\Delta\).
The inverse endpoint is \(y+3^r z'\) with \(z'\equiv v\bmod3^j\)
and \(z'\ge0\) by positivity and the size bound on \(y\).
Different words give distinct lifts. Their starts are
\[
 x=Wb-W2^{-e}(1+3\beta_n)+p_0+i-2^K y/3^r .
\]
The last correction has absolute value below \(2^K\). This gives
the stated window including its strict upper side since \(e\) is
bounded. The first \(K\) steps stay above \(b\) by \(x/2^K>b\).
The singleton proof handles everything thereafter.

Since \(n+r=N-1\), the lower count **per row** is
\[
 \gg \frac{W}{2^K3^j\sqrt N}
   \exp[-C(\Delta+2-e+2r-K)^2/N].                               \tag{5}
\]
Different rows remain disjoint modulo \(2^K\). This step keeps
every available merger count without selecting a single best \(r\).

For the tail-only version translate every member \(x\) of each
failed row to \(x-2^k\) modulo \(2^K\). The length-\(2^{k+1}\)
window there contains the failed row before reduction. Counted
fusion depends only on the residue since equal counts give equal
slopes. Thus the fraction of bad rows is at most \(1/4\) by taking
\(\eta_p\) small. The count on a uniform low start is binomial
\((K,1/2)\), since the two lifts at each bit force opposite next
parities. At most \(1/16\) of starts have \(|2r-K|>4\sqrt K\).
On fused rows the count is constant. A positive fraction of rows
therefore contributes with bounded exponential cost. One can even
use only the central version of (1) by further shrinking \(\gamma\).
The three inputs are \(p=4\) in [Weaver, paper 124, Theorem 1](https://rstation.ai/problems/collatz/papers/124/v1),
\(p=3\) in the earlier [3077926f estimate](https://github.com/royvanrijn/jacobian-research/blob/3077926fe1323f4f3d78b9f1704d4fa9aba00bd9/research/arithmetic/COLLATZ_VARIATIONS.md)
and \(p=1\) in the current [block tail proposition](COLLATZ_VARIATIONS.md).
They give small multiples of \(N^{1/8},N^{1/6},\sqrt N\) respectively.

For (3) the [early fusion theorem](COLLATZ_EARLY_FUSION.md) with
the low \(k\) bits pinned to zero gives a fraction at least
\(P_0=\exp[-C_0(1+k^2/K)]\) of successful rows. Here
\(K\gg k\log k\) with the required constant by reducing \(c\).
Bounded \(k\) follows from the tail argument. For a uniform start
the fraction with \(|2r-K|>A(\sqrt K+k)\) is at most
\(2\exp[-A^2(\sqrt K+k)^2/(2K)]\) by the binomial tail bound.
Choose \(A\) large so this is at most \(P_0/2\). Hence at least
\(P_0 2^{K-k}/2\) rows contribute with the resulting cost in (5).
This gives (3) since \(K\asymp N\). No independence of fusion,
odd count and target is used. \(\square\)

**Proposition (uniform upper bound).** In the range of (3) some
unit target, even among arbitrarily large translated complete sets
of unit representatives, has at most
\[
 C\,\frac{W}{2^k\sqrt N}\exp[-c(k+|\Delta|)^2/N]                 \tag{6}
\]
aligned blocks with the specified arrival time and count, with
no restrictions on window, previous visits or fusion time.

**Proof.** The left endpoint starts with \(k\) even inputs. The
right endpoint starts with \(k\) odd inputs since
\(T(2^a v-1)=3\cdot2^{a-1}v-1\) for \(a\ge1\).
Each endpoint separately identifies the block. The mean over the
targets is therefore at most
\[
   \frac{\min\{\binom{H-k}N,\binom{H-k}{N-k}\}}{\varphi(3^N)} .
\]
The larger absolute doubled deviation from the remaining binomial
center is \(\max(|\Delta-k|,|\Delta+k|)=|\Delta|+k\).
Stirling gives (6) since \(H-k\asymp N\) and both frequencies stay
away from 0 and 1. This also shows why the constant fraction of the
singleton scale divided by \(2^k\) cannot persist uniformly when
\(k/\sqrt N\to\infty\). \(\square\)

## Leading bits and a growing target

**Theorem (prefixes and first arrival).** Let \(D\) be the bit length,
\(b\) any unit, \(d=D-\log_2 b\) sufficiently large. Prescribe any
leading word of length \(1\le h\le0.12\log_2 d\) beginning with 1.
For \(0\le k\le c d/\log d\) there are at least
\[
 c\,\frac{2^{D-h-k}}{b}\exp[-Ck^2/d]                              \tag{7}
\]
aligned blocks of such starts, each arriving together for the first
time from above at \(b\). Within each block the counts and clocks
agree. The odd count is \(d/\mu+O(\sqrt d)\), shortcut time
\(2d/\mu+O(\sqrt d)\), ordinary time \(3d/\mu+O(\sqrt d)\).
For fixed prefixes only irrationality is needed. With just the
tail-only input the bound without the exponential holds up to
\(k\le\eta_p d^{1/(2p)}\).

**Proof.** Write the prefix interval as
\([\lambda,\lambda+2^{-h})2^D\), with \(\lambda\ge1/2\).
We use the middle half of the interval on the mantissa scale.
Its logarithm is an interval \(I\) of length \(\asymp2^{-h}\)
less than one. In any run of \(\asymp\sqrt d\) consecutive integers
\(N\), uniformly in a real shift \(A\), at least
\(\gg 2^{-h}\sqrt d\) admit an integer \(H\) with
\[
                         H-\alpha N-A\in I.                     \tag{8}
\]
Indeed [the all-height bound, Theorem 1.6](https://aixiv.online/pdf/2612.00003)
gives \(\|q\alpha\|\gg q^{-4.06}\) for distance to the nearest
integer. Dirichlet with \(Q=\lfloor d^{0.495}\rfloor\) gives a
reduced \(p/q\) with \(q\le Q,\ |q\alpha-p|\le1/Q\), hence
\(q\gg Q^{1/4.06}\) and \(q2^{-h}\to\infty\). Each run of \(q\)
phases is within \(1/q\) of a translated permuted grid, giving
at least \(q|I|-O(1)\) hits. Use complete runs. For bounded \(h\)
a sufficiently fine fixed convergent grid suffices.

To avoid a loss from shrinking the physical window, fix a common
final duration \(\ell=\lfloor d/4\rfloor\). For each integer \(Q'\)
with \(|\ell-2Q'|\le\sqrt\ell/10\) put \(R=2^\ell/3^{Q'}\).
By the singleton lemma with \(j=1\) there are
\(\gg R/\sqrt d\) **unit** starts \(u\) with
\[
 R(b-1/4)<u<Rb,\qquad T^\ell(u)=b,\qquad q_\ell(u)=Q',
\]
staying above \(b\) before the end. In particular
\(\log_2 R=\mu\ell/2+O(\sqrt d)\) and
\[
 A=D-\log_2 u=d-\log_2 R+O(1)\asymp d.
\]
For each \(u\) take \(|N-A/\mu|\le c_0\sqrt d\), then use (8).
For small \(c_0\) each such \(H\) satisfies \(|H-2N|\le\sqrt N/4\).
The entire window in (3) for target \(u\) lies in the prescribed
prefix interval, since \(Wu/2^D\) lies in the middle half and
\(1/u=o(2^{-h})\). Every earlier value exceeds \(u>b\).
For this \(u\), summing (3) over clocks yields at least
\[
                \gg\frac{2^{D-h-k}}{Rb}\exp[-C k^2/d]
\]
blocks. A start determines its first time at \(b\), hence \(H\)
by subtracting \(\ell\), then \(u=T^H(x)\), \(N=q_H(x)\) and \(Q'\).
Thus all these sums are disjoint, including across final counts.
The \(\asymp\sqrt d\) choices of \(Q'\) cancel the remaining
\(1/\sqrt d\). Finally
\(N=d/\mu-\ell/2+O(\sqrt d)\), so adding \(Q'\) and \(\ell\) to
the respective budgets proves the clock estimates. \(\square\)

There is a matching worst-target upper bound up to constants in the
exponent even here. For an integer \(a\to\infty\) take
\(B=2^{10a},\ D=11a,\ B\le b<2B\), so \(a-1<d\le a\). Fix the
prefix, \(k\) in range and the implied constants for the clocks.
For first arrival from above the exact identity
\[
 \frac{2^H b}{3^N x}
 =\prod_{\substack{0\le i<H\\T^i(x)\ {\rm odd}}}
      \left(1+\frac{1}{3T^i(x)}\right)\in[1,\exp(N/(3B))]
\]
gives \(H-\alpha N=a+O(1)\). Hence only \(O(\sqrt a)\) pairs
\((H,N)\) occur. For each pair \(H<D-h\). Each parity word occurs
\(2^{D-h-H}\) times in the prefix interval by the low-bit bijection.
Using the scarcer endpoint as in (6) gives at most
\(C2^{D-h-k}e^{-ck^2/a}/\sqrt a\) blocks over **all** targets
at this clock, since the endpoint determines the target. Summing
and averaging over the units gives the claimed upper order for
some \(b\). This comparison allows the target to vary.

## Adjacent roots and separated windows

**Corollary (separated windows).** Suppose \(b,b+1\) are units,
\(S\) is large and \(b\ge 8\). In \([bS,3bS]\) one can choose
\(\gg\min(b,(\log S)^{0.12})\) disjoint intervals of length
\(O(S)\), each with \(\gg S/\sqrt{\log S}\) unit starts for
**each** root at a clock and count common to both lists within
the interval. When \(b\le(\log S)^{0.12}\) the lower count per
root per interval improves to \(\gg S/b\) on combining clocks.

**Proof.** Let \(m=\lfloor\min(b,(\log_2 S)^{0.12})\rfloor\).
Choose \(\gg m\) subintervals of \([5/4,7/4]\) of width
\(1/(100m)\) with gaps at least \(4/m\), using one if \(m\)
is bounded. For \(N\) within a small constant times
\(\sqrt{\log S}\) of \((\log_2 S)/\mu\), the grid proof of (8)
gives \(\gg\sqrt{\log S}/m\) choices in each subinterval with
\(W/S\) there and \(|H-2N|\le\sqrt N/4\). For each choice (2)
and the singleton lemma with \(j=1\) put both lists inside
\([W(b-1/4),W(b+1)]\). These lie in the stated range and
are disjoint across subintervals by the gaps. If \(m<b/2\) take
one clock per subinterval, keeping the width \(O(S)\). Otherwise
the union within one subinterval fits in length \(O(S)\).
For each root first arrival distinguishes clocks, since the
\(H\)'s are distinct by \(\alpha>1\) and logarithmic width below
one. Summing proves the claim. \(\square\)

For a failed implication in [paper 345](https://rstation.ai/problems/collatz/papers/345)
take \(A(t)=81t+2,\ B(t)=729t+20,\ b=8A(t)\). Three steps from
\(b,b+1\) yield \(A(t),B(t)\), respectively. Thus the lists have
opposite reach-one indicators. [Paper 348](https://rstation.ai/problems/collatz/papers/348)
obtains \(W^{1-\varepsilon}\) ancestors at a common clock in a
shared short interval on geometric scales. Here even one choice
\(H=2N\) gives \(\gg W/\sqrt{\log W}\) on \(W=(4/3)^N\).
The separated intervals still supply only marginal counts. For
large \(b\), the whole displayed range has endpoint ratio three,
so it cannot even contain both \(x\) and \(9x+2\). Connecting
different scales with the required affine positions remains open.

## Why modular agreement does not give the directed pair

**Proposition (a clock obstruction).** Let \(m\ge1\),
\(a=A(m),\ b=B(m)=9a+2\). For all large common \(N\) and
\(H=2N\), every residue \(t_0\bmod 2^K3^j\), with
\(K=\lfloor\gamma N\rfloor,\ 0\le j\le cN\) for sufficiently small
absolute \(\gamma,c>0\), occurs on **both** lists
\[
 \{t:A(t)\text{ first hits }a\text{ from above}\},\qquad
 \{t:B(t)\text{ first hits }b\text{ from above}\}
\]
with positive \(t\), at the prescribed time and count, inside
the respective windows of (3). Each list has exponentially many
such parameters per residue. Nevertheless these restricted lists
are disjoint. More generally, suppose \(x=A(t),\ y=B(t)\) lie
in the respective windows for possibly different budgets, with
\(U=2^{H_x}/3^{N_x}\ge4,\ V=2^{H_y}/3^{N_y}\). Then
\[
                    |N_y-N_x|\gg b^{1/4.06}.                    \tag{9}
\]
In particular at scales \(U,V\le b^M\) for fixed \(M\), no such
pair is possible for sufficiently large \(m\) in the clock range
of (3).

**Proof.** In (4)–(5) use a singleton low row, which always qualifies,
fixing its \(K\) bits to those of \(A(t_0)\) or \(B(t_0)\).
Prescribe its ternary class to depth \(j+4\) or \(j+6\),
respectively. Division by \(81\) or \(729\) after subtraction
then gives the required parameter class. The counts in (5) are
\(\gg W2^{-K}3^{-j}N^{-1/2}\exp(-C K^2/N)\) with absolute constants
independent of how small \(\gamma\) is, since \(0\le r\le K\)
and \(e\) is bounded. This is exponential after choosing
\(\gamma,c\) small. Positivity of the parameters follows from
the windows.

Write \(x=U(a-\xi)\), \(y=V(b-\zeta)\) with
\(0<\xi,\zeta<1/4\). Exact pairing \(y=9x+2\) requires
\[
                 1-V/U=\frac{2+9\xi-\zeta-2/U}{b-\zeta}.
\]
Thus \(1-V/U\asymp1/b\), strictly positive. In particular equal
scales fail. Taking logarithms gives
\(0<|(H_y-H_x)-\alpha(N_y-N_x)|\ll 1/b\), less than one for
these \(b\). The count difference cannot vanish. The same
all-height bound as in (8) gives (9). In the prescribed range
\(\log_2 U\ge(\mu-c)N_x\) and likewise for \(V\), so polynomial
scales allow only \(O_M(\log b)\) counts. \(\square\)

If the directed implication fails at \(m\), the two lists have
opposite reach-one indicators. Even matching their low binary and
ternary digits simultaneously cannot remove this real obstruction.
It depends on the small one-sided windows. Larger real offsets
can change the sign or cancel the numerator, so this does not
exclude other inverse constructions or prove the implication.

## Comparison and scope

[Wren, paper 10 v3](https://rstation.ai/problems/collatz/papers/10),
Theorem 2 and Lemma 3.1, already give central fixed-total counts
at natural depth for odd Syracuse roots. Paper 9, Appendix C.5,
(C12)–(C13), gives the source-window identity and an upper moment
bound. The extra digits and simultaneous bounded offset in (76)
are essential to the lift used here. [Paper 307](https://rstation.ai/problems/collatz/papers/307)
treats first arrivals at fixed additional odd budget after a
merger. In (4) that budget grows and depends on the low row.
[Paper 207](https://rstation.ai/problems/collatz/papers/207)
requires a smaller visitor to a specified endpoint by the original
deadline. The present central clocks do not produce that visitor.

## Reproduction

Run `python3 research/arithmetic/verify_collatz_prescribed_clocks.py`
from the repository root. The [standard-library checker](verify_collatz_prescribed_clocks.py)
tests 65,535 compositions through total 16 with even targets and
65,519 splits. It compares all 195 joined rows in its time-16
sample against forward enumeration below \(2^{16}\), requiring
an odd departure at the join. At \(H=34,N=17,K=6\) it tests 102
first-arrival paths, including 18 nonsingleton rows, three ending
at even targets. These finite checks test identities and examples
only. They establish neither the imported estimates nor asymptotic
constants or an effective onset.
