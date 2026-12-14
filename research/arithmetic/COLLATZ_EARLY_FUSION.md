# Early fusion and an observable time scale for growing Collatz blocks

Take the shortcut map \(T(n)=n/2\) for even \(n\), \((3n+1)/2\)
for odd \(n\). From \(x+a\), \(0\le a<L\), record the current value
and the number \(q_i(a)\) of odd inputs before time \(i\). A counted
class has both records equal. Write \(\tau\) for the first time there
is one class, and put \(m=\lceil\log_2 L\rceil\), \(L\ge2\).
Use either a Haar root \(x\in\mathbb Z_2\) or any prescribed residue
of \(x\bmod 2^m\) with a fresh Haar suffix. This includes the aligned
case \(L=2^m,\ x=2^m u\).

The [logarithmic tail bound](COLLATZ_VARIATIONS.md) controls late
fusion. Here we also estimate the probability of **early** fusion,
find a scale for the law from just the first \(O(m)\) source bits,
and apply the early estimate to [binary completions](COLLATZ_DANGLING_BITS.md).
All logarithms without subscripts are natural. Constants in the
probability estimates are independent of the prescribed residue.

## Two tools for sorted classes

On the prefix through time \(i\), write
\[
  T^i(x+a)=3^{q_i(a)}2^{-i}x+R_i(a).
\]
Use the original root in this formula throughout. All intercepts
are nonnegative rational numbers. For any retained subfamily write
\(N\) for its number of counted classes, \(S=\sum\sqrt{R}\) once
per class, and \(g=\max q-\min q\). Prefixes are revealed low bit
first. At any time after the prescribed bits, including a finite
stopping time, each prefix-selected representative has a Haar
current value conditional on the prefix, by its odd slope in the
unused bits. Here and below a stopping-time assertion follows by
partition into stopped cylinders. We use absolute times when
writing \(M,J\) and elapsed times after a specified restart.

We use the following inputs from [Leen, *Exact rates in Collatz
synchronization*, v1, §2](https://doi.org/10.5281/zenodo.23268751).
In a pair ordered by count, the current values are \(z,3^kz+c\)
with gap \(k\ge0\), \(c\in\mathbb Z\), Haar \(z\), and
\(U=|c|/3^k\). Indeed \(c=R_b-3^kR_a\) is integral by evaluation at
an integer representative, and \(\sqrt U\le\sqrt{R_a}+\sqrt{R_b}\).

* “Remaining absorption from a scalar state” bounds the tail of
  remaining fusion at \(s\) by \(C(1+k+\sqrt U)/\sqrt{s+1}\).
* Up to the first count tie \(H_0\), at mixed steps the gap is a
  simple symmetric walk. At positive level \(j\) each mixed move,
  including its preceding holds, costs at most \(e_j+2\) physical
  shortcut steps **in conditional expectation** at entry, where
  \(e_j=v_2(3^j-1)\le2+v_2(j)\) (“Holding and return”).
* At the first tie the raw difference \(\Delta\) satisfies
  \(\mathbb E\sqrt{|\Delta|}\le C+\sqrt U\) by “Raw and coasted
  return moments” with exponent \(1/2\). For \(k=0\) the tie is
  immediate. “Finite boundary rewards” bounds the expected number
  of subsequent departures from zero gap by \(C(1+\sqrt{|\Delta|})\)
  conditional on that state.

Sort representatives by count, breaking ties by offset. For the
signed gap \(d_i\) across any initially ordered edge, keep the same
two labels in that order. With \(A\) its remaining fusion time, for
every bounded stopping time \(V\) in the full prefix filtration,
\[
 \Pr(A-H_0>s)\ll (1+\sqrt U)/\sqrt{s+1},\qquad
 \mathbb E(-d_V)_+\ll 1+\sqrt U.                                 \tag{1}
\]
The first bound follows by restarting at the tie. For the second,
the signed gap is a martingale because each parity is marginally
fair. Its absolute value has zero conditional drift off zero and
expected increment at zero equal to the probability of departure.
Thus twice the expected negative part at \(V\) equals the expected
number of departures by \(V\), giving (1).

Summing the scalar tail across sorted edges bounds the expected
excess number of classes after \(s\) more steps by
\[
              \mathbb E(N_s-1)\ll (g+N+S)/\sqrt{s+1},              \tag{2}
\]
with unsubscripted quantities at entry. The count gaps telescope.
As in the [class contraction proof](COLLATZ_VARIATIONS.md),
\[
 N\le256(g+1)+S/16,\qquad
 \mathbb E(S_{i+1}\mid\mathcal F_i)\le\chi S_i+N_i/(2\sqrt2),
 \qquad \chi=(1+\sqrt3)/(2\sqrt2).
\]
At a given count intercepts have integer spacing. Combining the
bounds uses \(\rho=\chi+1/(32\sqrt2)<0.99\).
Since the range increases by at most one per step, at elapsed time
\(v\) we have
\[
             \mathbb E(N_v+S_v)\ll \rho^v S+g+v+1 .                \tag{3}
\]
All three bounds hold conditionally after any revealed prefix, for
any sublist selected there. An already merged pair stays merged.

Set \(M=256m\). At time \(m\), \(g\le m\) and
\(S\le L\sqrt{(3/2)^m(L+1)}\) by the intercept recursion.
Thus (3) gives \(\mathbb E(N_M+S_M)\ll m\), since
\(0.99^{255}2^{3/2}\sqrt{3/2}<1\). With \(J=3M\),
\[
                  \mathbb E(N_J+S_J)\ll\sqrt m .                 \tag{4}
\]
Indeed (2) from \(M\) to \(2M\) gives \(\mathbb E N_{2M}\ll\sqrt m\).
Apply the single-step \(S\) bound for the next \(M\) steps using
\(N_i\le N_{2M}\) and \(\mathbb E S_{2M}\ll m\).

## Reducing the whole block to the two extreme counts

**Theorem (extreme counts).** Let \(G=g_J\). At \(J\) sort the
surviving representatives and let \(H\) be the additional time
until the first and last representatives have equal counts.
Set \(H=0\) if their counts already agree, including a single class. Then
\[
 0\le(\tau-J)_+-H,\qquad
 \Pr((\tau-J)_+-H>s)\ll\sqrt{m/(s+1)}.                          \tag{5}
\]
Moreover \(G\le J\) and \(\Pr(G<m/2)\le C e^{-cm}\) for large \(m\).

**Proof.** At time \(J+H\) the signed gaps in the original sorted
list sum to zero. At any fixed further delay \(v\), their
sum still has conditional mean zero given the history at \(J+H\),
since each signed gap is a martingale with bounded increments.
At \(J+H+v\) the expected sum of their negative parts is
\(O(\sqrt m)\) by (1), (4) and Fatou applied to truncated stopping
times. Here \(H\) is finite almost surely by the scalar bound.
Therefore the expected **sum of absolute gaps** there is
\(O(\sqrt m)\) as well, and dominates the expected count range.
A tie alone would not imply fusion.

To control intercepts sampled at this random time let
\(v=\lfloor s/2\rfloor\), \(B=\lfloor\chi^{-v/2}\rfloor\).
The probability of \(H>B\) is \(O(m/\sqrt{B+1})\) by the scalar
tail and (4). It suffices to treat \(s\ge m\), when this is
\(O(\sqrt{m/(s+1)})\). At every deterministic \(j\ge0\),
\(\mathbb E S_{J+j}\ll\sqrt m\) by (4) and monotonicity of \(N\)
in the single-step recursion. Thus
\(\mathbb E[{\bf1}_{H\le B} S_{J+H}]\ll(B+1)\sqrt m\).
Restart the recursion there for \(v\) steps. The first term is now
multiplied by \(\chi^v\), and the class count never exceeds \(N_J\).
It follows that
\(\mathbb E[{\bf1}_{H\le B}(S_{J+H+v}+N_{J+H+v})]\ll\sqrt m\).
Apply (2) to the remaining \(s-v\) steps on this event, using the
range bound above. This proves (5).

For the last assertion take the members whose first
\(a=\lfloor\log_2 L\rfloor\) steps are all odd and all even,
respectively. They exist by the complete parity system. At \(m\)
their signed gap is at least \(a-(m-a)\ge m-2\). Its subsequent
increments are centered in \([-1,1]\), so Azuma's inequality gives
the stated estimate. \(\square\)

## Time law after observing the range

Write \(\operatorname{erf}(u)=2\pi^{-1/2}\int_0^u e^{-v^2}\,dv\).
We additionally use [Weaver, *Conditional clocks and source couplings*,
v1, Lemma 7, (25)](https://rstation.ai/problems/collatz/papers/13/v1).
For a pair starting at gap \(h+1\ge2\), kill on reaching gap one.
Let \(K\) be the number of mixed steps up to killing and \(S'_n\)
the physical time of the \(n\)-th mixed step. For each fixed
\(b,\epsilon>0\), uniformly over integer offsets and \(n\ge b h^2\),
\[
 \Pr(|S'_n/n-2|>\epsilon\mid K>n)\ll_{b,\epsilon}e^{-c\sqrt n}.
\]
This is a **surviving-prefix** estimate. We detail how to use it
on the upper side as well.

**Theorem (conditional time law).** For every \(u>0\),
\[
 \Pr\big(\tau>u\max(1,G)^2\mid\mathcal F_J\big)
        \longrightarrow \operatorname{erf}(1/\sqrt u)
 \quad\text{in }L^1,\quad L\to\infty .
\]
Equivalently the rescaled time has a limit with density
\(e^{-1/u}/(\sqrt\pi\,u^{3/2})\) on \(u>0\), even after testing
against bounded prefix observables. At deterministic times, for
each \(a>0\), uniformly for \(t\ge a m^2\),
\[
        \Pr(\tau>t)=\mathbb E\operatorname{erf}(G/\sqrt t)
                       +o_a(m/\sqrt t).                         \tag{6}
\]

**Proof.** First take a pair with gap \(h+1\), \(1\le h\le C m\),
and let \(V\) be the physical time to gap one. We show uniformly
for \(t\ge a m^2\) that
\(\Pr(V>t)=\operatorname{erf}(h/\sqrt t)+o_a(m/\sqrt t)\)
for fixed \(C\). In mixed time the gap minus one performs a simple
walk to zero. Reflection and the binomial normal approximation with
absolute error \(O(n^{-1/2})\) give
\(\Pr(K>n)=\operatorname{erf}(h/\sqrt{2n})+O(n^{-1/2})\).

Fix \(0<\epsilon<1/4\). For the lower bound use survival past
\(\lceil t/(2-\epsilon)\rceil\) mixed steps. Except for an
exponentially small error the corresponding physical time exceeds
\(t\) by the clock estimate with tolerance \(\epsilon/2\).

For the upper bound put \(n_-=\lfloor t/(2+\epsilon)\rfloor\).
For \(0<\delta<1/8\) fixed, consider
\(\delta t<K\le n_-\). At \(n=K-1\) the pair is still alive.
Sum the clock error over **deterministic** indices
\(\delta t/2\le n\le n_-\), valid since \(h\le Cm\).
Outside probability \(O_{\delta,\epsilon,a,C}(t e^{-c\sqrt t})\),
the time at \(K-1\) is at most \((2+\epsilon/2)n_-\).
The last move starts from gap two. The expected total physical time
spent there before killing is bounded absolutely, by the holding
bound and at most two expected visits to walk height one. So the
probability of a final delay exceeding the remaining margin is
\(O_\epsilon(1/t)\).

For \(K\le\delta t\), take \(B=\lceil\delta^{1/4}\sqrt t\rceil\).
If \(h<B\), the expected physical exit time of the walk from
\((0,B)\) is \(O(hB)\). Indeed the expected number of visits to
each interior site is at most \(2h\) by the gambler's ruin Green
function, and \(\sum_{j<B}(e_{j+1}+2)=O(B)\).
Not exiting by time \(t\) costs \(O(hB/t)\) in probability.
Reaching height \(B\) first has probability \(h/B\). After that,
hitting zero within \(\delta t\) mixed steps costs at most
\(2\exp(-B^2/(2\delta t))\) by reflection and the walk tail bound.
When \(h\ge B\), start with that last estimate, using \(h/B\ge1\).
Thus the omitted short mixed paths with \(V>t\) have probability
at most
\[
 O\left((\delta^{1/4}+\delta^{-1/4}e^{-1/(2\sqrt\delta)})
                 h/\sqrt t\right)
\]
for large \(t\) at fixed \(\delta\). This handles the range where
the surviving-prefix hypothesis need not hold. Bound the remaining
mass by \(\Pr(K>n_-)\). Send \(m\) to infinity, then \(\delta\)
and \(\epsilon\) to zero. The two normal approximations differ from
the desired expression by \(O(\epsilon h/\sqrt t+1/\sqrt t)\).

Going from gap one to zero adds tail \(O(1/\sqrt{s+1})\) at delay
\(s\), uniformly in the offset by Leen's “Uniform physical return
domination”. Allowing an arbitrarily small fixed fraction of \(t\)
for this step proves the same approximation for \(H\) with \(h+1\)
replacing \(h\). Initial gaps zero and one satisfy it directly.
This comparison holds conditionally at \(J\). For deterministic
\(t\) absorb \(J=O(m)\) and allow a further \(\epsilon t\) in
(5), costing \(O(\sqrt{m/(\epsilon t)})\). Since the error function
is Lipschitz and \(G=O(m)\), this proves (6).

For the random deadline, restrict to \(m/2\le G\le J\), whose
complement has vanishing probability. The pair approximation is
uniform over the corresponding states and times. The expected
conditional probability of an excess delay above \(\epsilon m^2\)
is \(o(1)\) by (5). Sandwiching with that slack and then taking
\(\epsilon\) to zero proves the conditional assertion, including
integer rounding. \(\square\)

For \(t/m^2\to\infty\), (6) gives
\(\Pr(\tau>t)\sim 2\mathbb E G/\sqrt{\pi t}\).
For the unconditioned Haar block the fixed-width coefficient
\(\kappa_L=\lim_{t\to\infty}\sqrt t\,\Pr(\tau>t)\) exists by
[Leen, *Late synchronization and the geometry of Collatz families*,
§5, exact fixed-family capacity](https://doi.org/10.5281/zenodo.23268753).
In fact
\[
                 \kappa_L=\frac2{\sqrt\pi}\mathbb E G+O(\sqrt m).
\]
To see this directly, condition at \(J\) and sandwich by the extreme
pair survival and the sum of consecutive pair survivals in sorted
order. For each fixed \(L\) the conditioning has finitely many
atoms. [Leen, *Exact rates*, §7, harmonic capacity](https://doi.org/10.5281/zenodo.23268751)
gives each pair coefficient as \(2/\sqrt\pi\) times its initial
gap plus the same factor times its expected future departures.
The extreme gap and the sum of sorted gaps both equal \(G\).
The expected total departure correction is \(O(\sqrt m)\) by the
return and reward bounds and (4). This argument does not require
the clock estimate.

The limit uses an observed range. We do not establish convergence
of \(G/m\) to a constant or identify a single law at deterministic
scale \(m^2\).

## Early mergers by repeated reductions of the range

The following argument is independent of the surviving-prefix
clock estimate. It needs the local estimates (1)–(3).

**Theorem (early fusion).** There are absolute \(c,C,C_0>0\) such
that for all sufficiently large \(m\) and \(t\ge C_0 m\log m\),
\[
 \exp[-C(1+m^2/t)]\ \le\ \Pr(\tau\le t)\
       \le\ \min(1,2\exp[-c m^2/t]).
\]
In particular the probability stays bounded away from zero at
every fixed positive multiple of \(m^2\), however small.

**Proof.** The two members with gap at least \(m-2\) at time \(m\)
must tie. Reflection over at most \(t\) mixed steps gives the
upper bound. For the lower bound start at time \(M\), when with
probability at least \(1/2\) we have
\(N\le C_1m,\ S\le m^6,\ g\le256m\), by (3) and Markov. Call this
state admissible, fixing \(C_1\) sufficiently large.

We prove a uniform step for integer \(K\) with
\(K_0\log m\le K\le m\). From any admissible state with \(g>3K\),
with probability bounded below by an absolute positive constant
we can reach an admissible state with range at most \(g-K/2\)
in at most \(C_2 K^2\) steps. For \(g\le3K\) the same time
allowance suffices for complete fusion with probability at least
\(1/2\). The choice of each new state will be a stopping rule.

First record a two-path estimate. From gap \(d>2K\), stop upon
first reaching \(d-K\) or \(d+K\). The lower exit has probability
\(1/2\). The embedded walk has at most \(2K\) expected visits
per site before exit. On this interval
\[
 \sum_{|j-d|<K}(e_j+2)\ll K+\log m\ll K
\]
when \(d\le 300m\): count multiples of each \(2^i\) in the interval,
using at most \(2K/2^i+1\) up to \(i\le\log_2(302m)\).
Hence expected physical exit time is \(O(K^2)\).
Fix an absolute \(B\) large enough so the probability of a lower
exit by \(BK^2\) is at least \(3/8\). This estimate uses \(K\ge\log m\)
only.

For one reduction let \(w=\lceil A\log m\rceil\).
Choose a large absolute \(b\) depending on \(B\). At the beginning
take as the bottom group all classes within
\(W=bK\sqrt{\log m}\) of the smallest count, and analogously
the top group. Overlap is allowed. During \(3w+BK^2\) steps the
minimum and maximum remain in their respective groups except on
an event of probability \(o(1)\). Indeed every starting label has
fair independent future parities marginally. With probability
\(1-o(1)\), for every label and every elapsed time \(j\) in this
range its count increment differs from \(j/2\) by less than \(W/3\).
Use Hoeffding and a union bound over at most \(C_1m\) labels and
\(O(m^2)\) times, taking \(3w\le K/8\) by choice of \(K_0\).
No label initially farther than \(W\) from a boundary can then
supply that boundary.

Expose \(3w\) bits before starting the exit test. For each of the
two groups, (3) after \(w\) gives
\[
        \mathbb E(N_w+S_w)\ll W+w+1
\]
since \(\rho^w m^6\le1\) for large \(A\). The group range is then
at most \(W+w\). By (2) over a further \(w\) steps,
\(\mathbb E N_{2w}\ll 1+(W+w+1)/\sqrt w\).
Applying (3) at \(2w\) and the one-step contraction for the last
\(w\) steps yields
\[
 \mathbb E(N_{3w}+S_{3w})
     \ll 1+(W+w+1)/\sqrt w
     \ll 1+bK/\sqrt A+\sqrt w.                                   \tag{7}
\]
All constants here are independent of \(A,K_0\), once \(A\)
is large enough. This local estimate is needed even when many
classes survive in the interior.

At \(3w\), sort each group by count. For the two current global
extremes use the exit test, truncated at \(BK^2\). Their gap \(d\)
differs from \(g\) by at most \(3w\). Use the same tie-breaking
by offset across groups so the extreme representatives agree with
the group extremes when those groups supply the boundaries.
At the stopping time, let \(V_-,V_+\) be the sums of negative
parts of the signed consecutive gaps in the two original group
orderings at \(3w\). By (1) conditionally there and then (7),
\[
                 \mathbb E(V_-+V_+)\ll 1+bK/\sqrt A+\sqrt w.
\]
Choose \(A\) large enough, then \(K_0\) large enough that
\(3w\le K/8\) for large \(m\). Markov gives
\(\Pr(V_-+V_+>K/4)\le1/16\) for large \(m\).
On a lower exit with the boundaries retained, telescoping along
each list places the actual minimum at most \(V_-\) below the
tracked lower member and the actual maximum at most \(V_+\)
above the tracked upper member. Thus except for the indicated losses
the final range is at most \(g+3w-K+K/4\le g-K/2\).

The number of classes never increases. At every deterministic
time from \(3w\) through \(3w+BK^2\) the expected global \(S\)
is \(O(m)\) by the one-step contraction and \(N\le C_1m\)
(take \(A\) also large enough for \(\chi^w m^6\le1\)).
A union bound costs \(O(m^{-3})\) for exceeding \(m^6\) at the
chosen time. Together the losses leave success probability at
least \(1/4\). Success can be tested from the range and the
admissibility inequalities at the truncated exit itself. The
auxiliary events controlling all times need not be inspected.

If \(g\le3K\), (3) at \(w\) gives expected \(N_w+S_w=O(K)\)
with range \(O(K)\). Apply (2) for a sufficiently large constant
times \(K^2\) to make the probability of two or more classes at
most \(1/2\). This proves the uniform step.

Restart on each success. There are at most \(512m/K+2\) stages
including the final one. Conditional multiplication gives fusion
within \(C_3 m K\) steps including initialization with probability
at least \(\exp(-C_4 m/K)\). Choose
\(K=\min(m,\lfloor t/(C_3m)\rfloor)\), increasing \(C_0\) as
necessary. This proves the lower bound. \(\square\)

## Simultaneously terminating binary continuations

**Corollary (large variable blocks).** At every sufficiently large
bit length \(D\), for each valid prescribed leading word of length
\(1\le h\le0.12\log_2 D\), and every \(1\le k\le cD/\log D\),
a fraction at least
\[
                       \exp[-C(1+k^2/D)]
\]
of the length-\((D-k)\) prefixes with those leading bits have
**all** \(2^k\) continuations reaching 1. They merge with equal
counts by time \(\lfloor D/2\rfloor\). Constants are positive,
independent of the words, and may be very small or large.

**Proof.** From the [uniform binary completions theorem, part 1](COLLATZ_DANGLING_BITS.md)
fix \(0<\epsilon<1/2\) such that **each** suffix of length
\(s=\lfloor\epsilon D\rfloor\) has a proportion at least
\(\delta>0\) of completions in the basin of 1 in the given
prefix interval. Decrease \(c\) so \(s\ge C_0 k\log k\) and
\(s\ge k\). For an aligned block of width \(2^k\), its counted
merger by \(s\) depends only on the \(s-k\) bits just above its
variable part. Every such pattern occurs equally often.
The early fusion bound with \(m=k\) applies to their uniform law.
For bounded \(k\) the [aligned tail bound](COLLATZ_VARIATIONS.md)
instead gives probability at least \(1/2\) for large \(D\).

For each successful pattern take the suffix obtained by assigning
zero to the \(k\) variable bits. At least \(\delta\) of its remaining
completions terminate, and their entire blocks then terminate by
fusion. Multiplication gives the claim without any independence
assumption between merger and termination. \(\square\)

Thus every fixed multiple of \(\sqrt D\) allows a positive fraction,
with a constant depending on the multiple. Taking \(k\) of order
\(D/\log D\) gives a fraction at least
\(\exp[-O(D/(\log D)^2)]\), not a uniform positive fraction.
The bound concerns whole blocks with a deadline. Neither universal
termination nor a maximal width for eventual termination follows.
The same reasoning applies separately to any fixed merging class
with its own constants.

## Scope and reproducible checks

The comparison here concerns shortcut time. Weaver's [Theorem 10
and the discussion after (35)](https://rstation.ai/problems/collatz/papers/13/v1)
give a lower comparison for growing families. Leen's fixed-family
capacity theorem takes the late-time limit at a fixed width.
The growing-width arguments here use the uniform scalar estimates
and, for the conditional time law, the surviving-prefix clock.
These external statements and their use were checked without
independent replay of the external proofs. No priority claim is made.

Run `python3 verify_collatz_early_fusion.py` in this directory.
It verifies the finite walk Green equations through barrier 44,
the dyadic holding sum up to center 300, and 65,536 finite sorted
lists with an adaptive stopping rule. In 38,171 trials the stopped
list has a negative gap. The script checks the exact averaged
negative-part identity and both boundary telescoping inequalities.

At deadline 22, enumerate all starts modulo \(2^{22}\) using two
11-step cylinder tables. Merge neighboring rows in pairs only when
both have identical endpoint and count. A failed row cannot be
part of a successful larger row at the same deadline. The results are

| Aligned width | Fused blocks | All blocks | First starting residue |
|---:|---:|---:|---:|
| 2 | 1,168,973 | 2,097,152 | 2 |
| 4 | 74,340 | 1,048,576 | 388 |
| 8 | 3,296 | 524,288 | 1,680 |
| 16 | 1 | 262,144 | 831,152 |

These tests concern the finite identities and enumerations only.
