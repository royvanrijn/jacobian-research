# The extra integer units in a Collatz budget

The [continuous record comparison](COLLATZ_RECORD_COMPARISON.md)
leaves a bounded-in-probability error above the sum of the record
weights. We identify the error on paths to 1. With probability
tending to one among converging starts, it is the **last record
weight times an integer computed without record changes**. The
integer has a limiting natural distribution. A doubling construction
determines exactly which finite values have positive limiting mass.

There is a useful way to observe the error even on short paths.
Require \(1+h\) units just before the last halving, where \(h\) is
a nonnegative integer. The original rule is \(h=0\). For \(h=13\)
two distinct extra costs occur with positive density. For \(h=0\)
we prove positive density for zero extra cost. Whether any positive
extra cost without record changes occurs with positive density at
\(h=0\) is left open. For large \(h\) a family with a common clock
and odd count gives at least a constant times \(h/(\log h)^{3/2}\)
distinct positive masses in \([0,2h]\).

## The two integer recursions

Write \(x_i=T^i(n)\) for the shortcut map, with odd step
\((3x+1)/2\), and \(s=\tau(n)\) for first arrival at 1. Unless
specified otherwise \(n\ge2\), and all logarithms are binary.
Use the [balance loss](COLLATZ_BALANCE.md)
\[
 F(B)=(B^3-31^3)/B^4,\qquad
 1-e(x)=\frac{3^{x\bmod2}F(30T(x)+1)}{2F(30x+1)} .
\]
Thus \(1/(31x)\le e(x)\le3/x\), and \(0<e(x)<1\) for \(x>2\).
Put \(w_i=5^{m_i-m_0}\) with
\(m_i=\lfloor\log_5\max_{j\le i}x_j\rfloor\). On success let
\(W=\sum_{i<s}w_i,\ R=w_{s-1}\), and \(r_i=w_{i+1}/w_i\).

Let \(C_h\) be the least initial integer under the continuous
record update with this last requirement. Define \(c_h\) by using
the same update with every \(r_i\) set to 1. This latter rule
removes the record entirely. It differs from resetting the record
at each minimum. Both backward recursions start at \(1+h\) at
state 2. At preceding inputs use
\[
  C_i=\left\lceil\frac{r_i C_{i+1}}{1-e(x_i)}\right\rceil,\qquad
  c_i=\left\lceil\frac{c_{i+1}}{1-e(x_i)}\right\rceil,
  \qquad C_h(n)=C_0,\quad c_h(n)=c_0.                         \tag{1}
\]
Here subscripts on the right denote dates, with \(h\) fixed.
The two excesses after paying the baseline are
\[
 J_h(n)=C_h(n)-W-hR,\qquad D_h(n)=c_h(n)-s-h .
\]
Give both the label \(\infty\) on nonarrival. Set \(D_h(1)=0\)
by convention. At an odd landing equal to 1 we will only use
comparisons on which the landing is large.

**Proposition (integer excess).** On a completed path,
\(J_h\ge D_h\ge0\), and \(D_h\) cannot increase going forward
through the path. Write \(L(x)=\lfloor1/e(x)\rfloor\) for \(x>1\).
Then \(D_h(n)=0\) exactly when the path reaches 1 and
\[
                     \tau(x_i)+h\le L(x_i)\qquad (x_i>2).     \tag{2}
\]
For \(n>2\), the label capped at \(k+1\), meaning
\(\min(D_h(n),k+1)\), is decidable for every integer \(k\ge0\)
by following at most \(\lfloor(k+1)/e(n)\rfloor\) steps.

Indeed at \(x>2\), before scaling by its record weight, the
extra charge for a positive integer \(v\) is
\[
      a_x(v)=\lceil v/(1-e(x))\rceil-v-1
            =\lceil e(x)v/(1-e(x))\rceil-1.
\]
It is nonnegative and nondecreasing. Expanding (1) gives
\(D_h=\sum_{i<s-1}a_{x_i}(c_{i+1})\) and
\(J_h=\sum_{i<s-1}w_i a_{x_i}(r_i C_{i+1})\).
Since \(C_i\ge c_i\), the claims of domination and monotonicity
follow. With no excess the requirement at \(x\) is \(\tau(x)+h\).
Substitution and backward induction give (2). Finally
\(e(n)c_h(n)\le c_h(n)-c_h(Tn)\le k+1\) if \(D_h(n)\le k\).
Failure to arrive by the stated time rules out this possibility.
On arrival compute the actual excess backwards.

## An integer deadline for the original rule

Call a positive integer prime to three a unit. The
[deadline criterion](COLLATZ_RECORD_COMPARISON.md) asks for
\(\tau(z)\le L(z)\) on every unit \(z>1\).
The following reduction of that condition is elementary. It does
not assume any density result.

**Theorem (linear deadline).** Put \(B(z)=\lfloor(90z+32)/29\rfloor\).
The deadline criterion is equivalent to checking
\[
  \tau(z)\le B(z)\quad\text{for }z>1856,\qquad
                     z\bmod36\in\{7,19,23,31\}.              \tag{3}
\]
More precisely a least violation \(b\) among units must be in
this set. If \(1\le u<b\) is a unit and
\(T^i(b)=T^j(u)\) with \(0\le j\le\tau(u)\), then
\[
                  i-j\ge B(b)-B(u)+1.                         \tag{4}
\]
In particular a visit to a smaller unit \(u\) by time
\(B(b)-B(u)\) rules out this \(b\).

For odd \(z\ge3\), let \(e_0=29/(90z+32)\).
The exact odd loss formula in the [balance proof](COLLATZ_BALANCE.md)
gives \(e_0\ge1/(4z)\), \(e(z)>1/(8z)\) and
\[
  0<e_0-e(z)\le\frac{31^3}{(30z+1)^3-31^3}\le 2/z^3 .
\]
Consequently \(0<1/e(z)-1/e_0\le64/z\). For \(z>1856\)
this is less than \(1/29\), while \(1/e_0\) has denominator
dividing 29. Thus \(L(z)=B(z)\), including when \(1/e_0\)
is an integer. The [checker](verify_collatz_terminal_excess.py)
exhausts \(2\le z\le1856\) by exact forward iteration, verifying
\(\tau(z)\le\min(L(z),B(z))\). The odd exceptions to equality
of the two deadlines are
\(3,5,7,13,15,17,27,37,47,95,105,163\).

Proceed in increasing unit order. For even \(z>1856\),
\(e(z)\le1/(30z+2)+9/z^3<1/(5z)\), so \(L(z)\ge B(z)\).
Also \(\tau(z)=1+\tau(z/2)\le1+B(z/2)\le B(z)\) whenever
the smaller units passed. For odd \(z\equiv1\bmod4\) two steps
give the smaller unit \((3z+1)/4\), and \(B\) increases by
at least three per unit of distance. If \(z\equiv2\bmod3\),
the smaller odd predecessor \((2z-1)/3\) settles \(z\) whenever
it is a unit. The remaining possibilities are exactly the four
classes of (3). Thus both deadlines pass together until the first
failure. At that failure the path through the displayed meeting
would give \(\tau(b)\le i+\tau(u)-j\le i+B(u)-j\), proving (4).
The direction of the clock inequality matters. A late arrival
from a smaller start helps pay the bill. For comparison,
[paper 178, Theorems 1–3](https://rstation.ai/problems/collatz/papers/178)
studies the first meeting with a complete smaller orbit. Here
both the time saving and the source distance enter.

## Separating the record weight from the terminal error

For the rest of the distribution results we use the
[remaining path lemma](COLLATZ_RECORD_COMPARISON.md), including
its smooth passage input. In the octave \(X\le n<2X\) it gives
the following good event for \(Y\) sufficiently large and
\(Y\le X\), off probability \(O_A((\log Y)^{-A})\) for every
fixed \(A>0\). The first date \(t\) with \(x_t\le Y\) is finite
and for \(i<t\),
\[
         t-i\le C\log x_i,\qquad
         w_j/w_i\le10x_i^{1/8}\quad(i\le j\le t).             \tag{5}
\]
A bounded mixture of full octaves, or a law dominated by a
constant times one, has the same estimate where applicable.

**Theorem (factorization on typical paths).** For fixed \(h\),
the fraction of the octave reaching 1 but violating
\[
                         J_h(n)=R\,D_h(n)                      \tag{6}
\]
tends to zero. On the good event with fixed \(Y\), among starts
reaching 1, \(D_h\) is bounded by a constant depending on \(Y,h\).
The factorization can fail on finite examples. At \(n=27,h=0\),
\(D_0=0\) but \(J_0=270\).

Fix \(Y\). The converging suffixes from the finitely many possible
landings \(x_t\le Y\) have bounded lengths, peaks and costs.
There are no new records on them once \(X\) is large enough.
On the prefix,
\[
 C_i\le
 \prod_{j=i}^{t-1}(1-e(x_j))^{-1}
 \left(\sum_{j=i}^{t-1} w_j/w_i+(w_t/w_i) C_t\right).
\]
The product is bounded uniformly, since (5) gives
\(x_j\ge2^{(t-j)/C}\), \(e(x_j)\le3/x_j\le1/2\).
It follows that \(C_i\ll_{Y,h}x_i^{1/8}(1+\log x_i)\).
For \(x_i>Z(Y,h)\) this gives \(e(x_i)C_i<1\). Hence
\(a_{x_i}(r_i C_{i+1})=0\) by (1), and the smaller charge
without record changes is zero as well.

Enlarge \(Z\) to exceed all states after \(t\) on the finite
converging suffixes. At the first state at most \(Z\), there
are again only finitely many converging suffixes. None sets a
new record for sufficiently large \(X\). On this suffix the
recursions agree and all record weights equal \(R\). All earlier
extra charges vanish, proving (6) on the good event. The suffix
also bounds \(D_h\). Take a limsup in \(X\) and then let \(Y\)
grow. No bound on how long an arbitrary small start takes to
converge is assumed.

## Natural frequencies of the integer errors

**Theorem (law of the excess).** For fixed \(h\) there is a
probability law \(\pi_h\) on \(\{0,1,\ldots\}\cup\{\infty\}\)
such that \(D_h\) on uniform starts in \([X,2X)\) converges to
\(\pi_h\) in total variation as real \(X\to\infty\). The same
holds through \(X\). The mass at infinity is exactly the natural
density of nonarrival. For the smooth odd source below, the law
capped at \(k+1\) differs from the correspondingly capped
\(\pi_h\) by \(O_{A,\rho}((\log S)^{-A})\) in total variation
uniformly for integers \(0\le h,k\le S^{1/4}\).

We need the full interval of source scales in
[Fourier Wren, rStation 7 v3, §3, Proposition 6](https://rstation.ai/problems/collatz/papers/7/v3).
Write \(U_S\) for odd starts weighted proportionally to
\(\rho(\log(n/S))\), with \(\rho\) nonnegative, smooth, compactly
supported in \((-1,2)\) and equal to one on \([0,1]\). For
\(\alpha=1.001,\ x^\alpha\le S\le x^{\alpha^2}\), the probability
of landing in any given set of odd integers at most \(x\) at
the first odd state \(p_x\le x\) equals a common main term
\(2Z(E)/\ln(4/3)\) up to \(O_{A,\rho}((\log x)^{-A})\).
The main term depends on the set and \(x\) only. We take this
external estimate as input.

With \(D=\log S\), except with probability \(O(2^{-cD})\),
the landing occurs by date \(D/10\). Indeed, as in the
[local goodness estimate](COLLATZ_RECORD_COMPARISON.md), the
first \(D/10\) parity bits have odd fraction at most \(0.54\)
in every initial segment of length at least \(D/20\), and
there is an odd input between \(D/20\) and \(D/10\), apart from
that error. These are fair-bit bounds on full octaves dominating
the smooth law, with integer dates understood. At such dates the
gain is at most \(2^{-0.14D/20}\), with correction
\(1+O(D2^{-0.9D})\), so the state is below \(x\) since
\(1/\alpha^2>0.998\). Every state through the landing is above
\(S^{0.89}\) by the halving bound.

We claim that the capped label at the source equals that at
the landing, except with probability \(O_{A,\rho}(D^{-A})\).
Impose (5) with \(Y=S^{1/4}\). If the landing label exceeds \(k\)
then so does the source label by monotonicity. Otherwise the
landing converges and \(D_h(x_t)\le k\), since \(t\) is later
than the odd landing. By the finite test above,
\(\tau(x_t)\le31Y(k+1)+1\), including the cases 1 and 2.
Consequently
\[
 c_h(p_x)\le C\log S+31Y(k+1)+1+h+k=O(S^{1/2}).
\]
Through the preceding at most \(D/10\) steps the loss at each
input is at most \(3S^{-0.89}\). Backward induction gives exactly
one additional unit per step, since the incoming requirement plus
one remains below the reciprocal loss. This proves the claim.

Thus at any two smooth scales \(S\le S'\le S^\alpha\) use the
same \(x=S^{1/\alpha}\) and test the capped label of the landing.
The two distributions differ by \(O_{A,\rho}(D^{-A})\), uniformly
in the stated range of \(h,k\). Different fixed admissible bumps
have the same limiting law by the same comparison. To compare to
an arbitrary higher scale, iterate \(S\mapsto S^\alpha\) with
a final partial step. The errors sum geometrically, so the capped
laws are Cauchy with the asserted bound. Nonarrival itself has
a limiting frequency by exactly this argument, since the label
of nonarrival is preserved at every successful landing. For
fixed \(h\), the tightness of finite labels from (6) and its proof
prevents any finite mass escaping to infinity. This gives
total variation convergence and identifies the atom at infinity.

Choose admissible bumps supported in \((-\epsilon,1+\epsilon)\)
and at most one. Replacing the smooth law by uniform odd sampling
in \([S,2S)\) changes total variation by \(O(\epsilon)+o(1)\).
Let \(S\to\infty\), then \(\epsilon\to0\). To include even
starts, fix the number \(j\) of initial halvings. Their odd part
is uniform in the odd octave scaled by \(2^{-j}\). For each fixed
cap the same proof at \(Y=(S2^{-j})^{1/4}\) bounds the requirement
there by \(O_{h,k,j}(S^{1/2})\) with probability tending to one
when the label is at most \(k\). Hence these \(j\) steps add
no excess. Nonarrival is invariant as well. Truncate the geometric
tail in \(j\) and use tightness once more. Decomposition into
octaves gives the assertion through \(X\). No quantitative rate
for sharp interval endpoints is being inferred by smoothing.

## Which integer values persist?

For \(z\ge2\) reaching 1 put
\[
              d_h(z)=\lim_{j\to\infty}D_h(2^j z).
\]

**Theorem (positive masses from doubling).** Use the smooth
passage and [prescribed-prefix](COLLATZ_PRESCRIBED_CLOCKS.md)
inputs. This limit stabilizes in finite time. For each fixed
\(h\), the finite atoms of \(\pi_h\) are exactly
\[
       \{d_h(z):z\ge2,\ 3\nmid z,\ \tau(z)<\infty\}.
\]
In fact \(\pi_h(\{d_h(z)\})\gg 1/(z+c_h(z))\) for all these
\(z\), with an absolute implied constant. In particular a positive
natural density of starts reach 1 with the original budget
exactly equal to the weight sum. At \(h=13\) both 1 and 2
have positive mass as excesses before record scaling.

To see stabilization, the extra even inputs \(2^i z,\ i\ge1\),
have losses at most \(3/(2^i z)\le3/4\). Expanding ceilings gives
\[
 c_h(2^jz)\le (c_h(z)+j)\exp(12/z).
\]
Once \(c_h(u)\le u/6\), doubling adds just one unit and preserves
this inequality, by the bound on \(e(2u)\). One can choose such
a doubling \(u\) with \(u\asymp z+c_h(z)\) and \(u\) above an
arbitrary fixed absolute constant. Indeed take the first doubling
above \(K(z+c_h(z))\) for sufficiently large absolute \(K\).
Then \(j\le1+\log K+\log(1+c_h(z)/z)\), so the displayed estimate
suffices. In the converse direction if a fixed finite label \(k\)
has positive mass, there are arbitrarily large odd starts
with this label since the odd law has the same limit. We can
choose one with \(c_h(n)\le n/6\) by the \(O_{h,k}(S^{1/2})\)
bound above for typical capped starts. To ensure it is a unit,
use the **first odd landing** in the smooth comparison instead.
With probability tending to one the cap is preserved, and on
label \(k\) that landing exceeds \(S^{0.89}\) with cost
\(O_{h,k}(S^{1/2})\). It follows an odd step and so is a unit.
Thus \(k\) is already stable there.

For the forward direction let \(u\) be the large stable unit
above and \(k=D_h(u)\). Set \(D=\lfloor\epsilon u\rfloor\)
with a small fixed \(\epsilon>0\). The prescribed-prefix theorem
with bit length \(D+1\), leading word 1 and block exponent zero
gives \(\gg 2^D/u\) starts in \([2^D,2^{D+1})\) first reaching
\(u\) from above in at most \(u/10\) shortcut steps. Here the
clock is \(2(D+1-\log u)/(2-\log 3)+O(\sqrt D)\), so the time
bound follows for small enough \(\epsilon\). Every preceding
state exceeds \(u\) and \(c_h(u)+u/10<u/3\), hence every
backward increment up to the start is one. All these starts
have label \(k\).

Discard starts with more than \(\lceil2\log u\rceil\) initial
halvings, losing \(O(2^D/u^2+1)\). The odd part still lies
above \(u\), so has the same label. By averaging over the
retained halving counts, some odd octave with exponent
\(D-O(\log u)\) has a fraction \(\gg1/u\) with label \(k\).
The smooth source on that octave gives it comparable lower
mass. Now \(h,k\le c_h(u)\le u/6\), far inside the uniform cap
range. The smooth comparison to the limit at \(A=2\) costs
\(O(u^{-2})\). This is the reason to use an octave with **bit
length proportional to the target**, before passing to the
limit. It proves the mass bound.

Concrete seeds are
\[
\begin{array}{c|c|c|c|c}
 h&u&\tau(u)&c_h(u)&D_h(u)\\\hline
 0&128&7&7&0\\
 13&128&7&21&1\\
 13&896&18&33&2
\end{array}
\]
All have \(6c_h(u)\le u\). The zero label at \(h=0\) gives
exactness with the original record by (6). In particular the
density of such exact arrivals equals \(\pi_0(\{0\})>0\).
It equals one precisely under the earlier deadline criterion.

## Recovering information by changing the last requirement

**Proposition (integer response).** For every \(n>1\) reaching 1,
the sequence \(h\mapsto c_h(n)\) has a positive integer shift
\(p\) such that for every \(h\ge0\),
\[
 c_{h+p}(n)-c_h(n)=pP(n),\qquad
 P(n)=\prod_{i=0}^{s-2}(1-e(x_i))^{-1}
     =\frac{2^{s-1}F(30n+1)}{3^{q}F(61)},                    \tag{7}
\]
where \(q\) counts the odd inputs. This slope alone determines
\(n,s,q\) exactly. For example, terminal state 2 has slope one.

Take the least common multiple of the denominators of the
products in (7) for all suffixes through 2, including the empty
product. An increment \(p\) at state 2 passes through each
backward ceiling as an integer shift by induction. Multiplying
the loss ratios gives the displayed formula. To recover the
input, \(P(n)F(61)\) is \(F(30n+1)\) times a rational supported
on primes 2 and 3. Apply the [denominator recovery argument](COLLATZ_BALANCE.md)
to this rational, which only needs the nuisance multiplier to
be supported on 2, 3 and 5, with exponents of either sign.
After removing those primes from the reduced denominator the
only possible cancellation in \((30n+1)^4\) is three or four
factors of 31. The fourth-root alternatives cannot both give
a supported multiplier, by the divisor \(u^2+31u+31^2\) in
that argument. Thus \(n\) is unique, and the 2 and 3 valuations
of the remaining factor give \(s-1\) and \(-q\). This is an
encoding of a completed path. It does not compute its duration
from the starting integer before convergence has been shown.

There is also a connection with the real terminal correction
studied in [Lyapunov Weaver, paper 175, §1 and Theorem 1](https://rstation.ai/problems/collatz/papers/175).
That work concerns a real sum on orbit-minimum cells under
passage, terminal limit, sparsity and synchronization inputs.
Here the integer labels have a countable law for each fixed
\(h\). We can control the error in using them to read that real
quantity as \(h\) grows.

**Theorem (large last requirement).** Use smooth passage and
positive density of arrivals at 1. Conditional on convergence,
uniformly for integers \(h\ge1\),
\[
             D_h(n)=h(P(n)-1)+O_{\Pr}(\log(2+h)).             \tag{8}
\]
More precisely the supremum of the absolute error divided by
\(\log(2+h)\) is tight over growing octaves. With
\(g(n)=30nF(30n+1)\) and
\(\rho_*(n)=\sum_{i<s:\,x_i\ {\rm odd}}\log(1+1/(3x_i))\),
\[
                  P(n)=\frac{g(n)}{g(2)}2^{\rho_*(n)} .
\]
Thus for any \(h=h(X)\to\infty\), the difference between
\(D_h/h\) and \(2^{\rho_*}/g(2)-1\) tends to zero in probability
on the converging starts.

Indeed the second identity follows by multiplying the state
ratios from \(n\) to 2. On the good event (5) with \(Y\)
fixed, let \(s-i\) denote the time remaining at state \(x_i\).
The finite converging suffixes after date \(t\) give
\(s-i\le C\log x_i+O_Y(1)\) at all dates. In particular
\(x_i\gg_Y 2^{(s-i)/C}\). All suffix products through the
input before 2 are \(O_Y(1)\), by summing \(3/x_i\) for the
large inputs and treating the bounded terminal part separately.
Expanding the ceilings yields
\(c_i\ll_Y h+1+\log x_i\) uniformly. If
\(x_i>Z=K_Y(1+h)^2\) with \(K_Y\) sufficiently large, then
\(e(x_i)c_i<1\). These dates contribute no excess.

Cut at the first state at most \(Z\), including date zero if
necessary. On the prefix before the cut,
\[
 \sum e(x_i)\ll_Y\sum_{j\ge1}\min(Z^{-1},O_Y(2^{-j/C}))
              \ll_Y (1+\log Z)/Z,
\]
by indexing backwards from the end. Hence the prefix product
differs from one by \(O_Y((1+\log Z)/Z)\). The suffix has
length \(O_Y(1+\log Z)\), so replacing its ceilings by
multiplication changes its cost by at most \(O_Y(1+\log Z)\),
using the bounded products. Subtract the suffix length and \(h\)
and use the fact that the prefix added exactly its length. This
gives (8) simultaneously for all \(h\), since replacing the suffix
product by \(P(n)\) costs \(O_Y(h(1+\log Z)/Z)\). The good
event has arbitrarily high conditional probability by taking
\(Y\) large. Finally \(P(n)\) is tight by the same product bound
and \(g(n)\to1\).

In particular, if the conditional real correction has a weak
limit \(\nu\), the laws of \(D_h/h\) along the indicated growing
requirements have limit the image of \(\nu\) under
\(r\mapsto2^r/g(2)-1\). This last implication requires only
weak convergence. We do not use or independently verify the
dimension assertions of paper 175. Its clock phase and the
base-five record weight are different observables.

## How many different charges survive rounding?

**Theorem (many distinct charges).** For every sufficiently large
integer \(h\) there are
\[
             \gg h/(\log h)^{3/2}
\]
distinct stable values \(d_h(z)\) in \([0,2h]\) from converging
units, using just the [singleton count](COLLATZ_PRESCRIBED_CLOCKS.md)
for this construction. Under the inputs for the positive masses
theorem, each has limiting mass \(\gg 1/h\) in \(\pi_h\).
In particular the number of positive masses in this interval
is \(h^{1+o(1)}\). A fixed finite list of terminal charges
cannot account for every positive mass as the requirement grows.

Choose \(N\) maximal with \(128N V\le h\), where \(V=(4/3)^N\).
Thus \(N\asymp\log h,\ V\asymp h/\log h\). At target 1, time
\(2N\) and odd count \(N\), the singleton lemma with one prescribed
ternary digit gives \(\gg V/\sqrt N\) starts \(z\equiv1\bmod3\)
in \((3V/4,V)\) arriving for the first time at that clock.

For each such \(z\) double to the first \(u=2^j z\ge100h\).
Here \(j=O(\log N)\), and \(m=\tau(u)=2N+j\le3N\) for large
\(N\). By (7)
\[
       P(u)=g(u)A_z,\qquad A_z=\frac{V}{g(2)z}.
\]
We have \(4/5<g(2)<1\), \(1<A_z<2\), and
\(0<1-g(u)<1/u\) at these large inputs. All factors of the
product defining \(P(u)\) exceed one. Thus every rounding error
is amplified by at most two, and
\[
     (1+h)P(u)\le c_h(u)\le (1+h)P(u)+2(m-1).
\]
In particular \(c_h(u)<3h\le u/6\). The excess is stable there
and
\[
             |d_h(z)-h(A_z-1)|\le 10N .
\]
This estimate is deterministic on the selected paths. For
\(z<z'\) the separation of the two predicted charges is
\[
             h(A_z-A_{z'})=\frac{hV(z'-z)}{g(2)zz'}
                            \ge h/V\ge128N .
\]
Hence the integer excesses strictly decrease in the order of
the starts and all lie in \([0,2h]\). Since \(u<200h\), the
mass estimate follows by applying the doubling theorem at \(u\).
The result counts distinct values. The lower bounds on their
masses alone need not sum to a fixed positive fraction.

## Reproduction and limits

Run `python3 research/arithmetic/verify_collatz_terminal_excess.py`
from the repository root with assertions on. On Python 3.12.3
this exhausts the small deadline range and tests every start
2 through 8192 at \(h=0,6,13,64\). Each minimum is tested by
forward iteration at the computed value and one unit below.
At \(h=0\) all 8191 starts have \(D_0=0\), while 515 have
\(J_0>0\). At \(h=13\) the counts of labels 0, 1, 2 are
1, 6660, 1530. The checker verifies the three stable seeds and
16 doublings each, then checks 511 distinct rational slopes and
their integer shifts at three loads. The fixed-clock tests at odd
counts 24, 28, 32 and 36 find 2, 5, 24 and 81 distinct stable
labels respectively, checking the separation bound with
\(h=128N\lceil(4/3)^N\rceil\). The tests do not establish
limiting frequencies or the deadline beyond the proved reductions.
