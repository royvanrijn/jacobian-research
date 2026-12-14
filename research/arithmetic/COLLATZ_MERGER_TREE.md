# Smaller Collatz visitors and infinite low-bit paths

Use \(T(n)=n/2\) for even \(n\), \(T(n)=(3n+1)/2\) for odd \(n\).
Two positive integers are in the same component if their forward orbits
intersect. A smaller visitor to \(b\) is a positive \(s<b\) with
\(T^d(s)=T^h(b)\) for some \(d,h\ge0\). The clocks and odd counts may
differ. The minimum of each component has no such visitor. This is stronger
than requiring that its own orbit never drops below it. For instance
\(T^6(15)=20=T(13)\), before 15 has descended.

There are two different minima to keep track of.

* A nontrivial cycle would have a least basin member \(b>1\), possibly
  below the cycle itself. This \(b\) must survive the actual integer test.
  It is odd, is \(3\bmod4\) by two-step descent, and cannot be \(2\bmod3\)
  since then \((2b-1)/3\) visits it. Each state of the cycle must be a
  unit modulo three since the cycle has an odd step and units stay units.
* An escaping component has a distinguished minimum for a modified
  size. It must survive a stronger comparison of affine slopes at every
  date. No eventually periodic start survives this comparison forever,
  including the integer 1, which never has a smaller visitor.

The distinction matters when extending low bits. Below we give an exact
test for survival on arbitrarily high lifts, a simultaneous bound over all
dates for the modified minimum, and an obstruction to proving boundedness
by eliminating infinite paths. The unresolved case is an infinite path
whose input digits are eventually zero. Nontrivial cycles are a separate
problem.

## Finite tests

A forward parity word \(w\) of length \(d\) with odd positions
\(0\le i_1<\cdots<i_j<d\) acts by
\[
   q=g_w(s+c_w),\qquad g_w=3^j/2^d,\qquad
   c_w=\sum_{\ell=1}^j 2^{i_\ell}/3^\ell<2^d/3.
\]
It specifies exactly one input modulo \(2^d\), by the odd slope on
the free higher bits at every step. The reversed word acts by
\(q/g_w-c_w\), using \(2q\) and \((2q-1)/3\), the latter only at
\(q\equiv2\bmod3\). It is legal on one ball modulo \(3^j\), since each
new odd inverse fixes the next digit. Every legal word at a positive
integer has positive integer intermediate states.

For actual visits one can enumerate the inverse tree at \(T^h(b)\) for
\(0\le h,d\le J\), increasing \(J\). This finds every finite witness
eventually. The test at \(h\) with only \(d\le h\) need not inspect every
possible visitor. Forward continuation adds the same time to both clocks.

Now read the low \(h\) bits \(0\le p<2^h\), with \(k\) odd steps and
\(z=T^h(p)\). We have \(0\le z<3^k\) by induction on the remaining
bits, and \(T^h(p+2^h u)=z+3^k u\). Call the original word native.
Keep \(p\) in \(B_h\) if every legal word at \(z\) with \(j\le k,d\le h\)
satisfies the lexicographic inequality
\[
             (2^d3^{k-j},\,z/g_w-c_w)\ \ge\ (2^h,p).           \tag{1}
\]
Include the empty word. At zero allow the even chain.

**Proposition (binary test).** Membership in \(B_h\) is equivalent to
absence of a smaller visitor to the lifted endpoint by clock \(h\) for
arbitrarily large positive \(u\). In fact membership protects every
\(u\ge1\) at that deadline. Failure supplies a single winning word for
all sufficiently large \(u\). These sets form a prefix tree, low bit first.

For \(j\le k\) the visitor has form \(D u+s\) with \(D=2^d3^{k-j}\)
and \(s=z/g_w-c_w\). Lexicographic failure wins eventually. If
\(D=2^h\) the constants decide for all \(u\). If \(D>2^h\) the excess
is at least \(2^d\). Writing \(c\) for the native offset, we have
\(s=(D/2^h)(p+c)-c_w>p-2^d/3\), enough for every \(u\ge1\).
A legal competitor with \(j>k,d\le h\) could be cut after the first
\(k\) odd inverses, at length strictly less than \(h\) (use length zero
if \(k=0\)). This already violates (1). Finally any earlier winning
visitor extends to the next date by appending the same forward step,
so rejection persists. This proves the proposition. The claim makes
no inference from eventual victory to victory on the unlifted source.

## Keeping the ternary digits too

Let \(\omega\in\mathbb Z_2\) prescribe the input bits, and independently
let \(v\in\mathbb Z_3\) specify the ternary source. Evaluate the native
affine expression at \(v\), obtaining \(Q_h=g_h(v+c_h)\) with
\(g_h=3^{k_h}/2^h\). At \(Q_h\) compare **all finite** legal inverses
by maximizing \((g_w,c_w)\) lexicographically. Write \(A_h\) for the
pairs for which the native word wins, including ties with itself.
Distinct words cannot have identical pairs since the gain fixes both
counts and the affine formula then fixes the input residue modulo \(2^h\).
A loss is open and persists by continuation, which preserves the gain
order and adds equal offsets to words of equal gain. Thus \(A_h\)
decrease, and \(A=\bigcap_{h\ge0}A_h\) is closed. Their binary prefixes
pass (1), since \(Q_h\equiv z\bmod3^{k_h}\).
Every surviving binary prefix has \(g_i\ge1\) at every earlier date
by comparison with the empty word.

For an escaping orbit put
\[
 \Phi(x)=x\prod_{i\ge0:\ T^i(x)\ {\rm odd}}
                (1+1/(3T^i(x))).
\]
We use the corrected size and minimum from
[Weaver, paper 207](https://rstation.ai/problems/collatz/papers/207),
in particular the original-deadline argument and its fixed allowances.
Here are the needed details. A nonrepeating orbit escapes and meets
\([1,X]\) in \(O(X^{1-\epsilon})\) points for some \(\epsilon>0\).
Indeed \(T^f\) with \(f=\lfloor\log_2 X\rfloor\) is injective on the
orbit. Inputs there with at most \(0.6f\) odd steps have images below
\(3\cdot3^{0.6 f}\) by the affine formula. The rest number at most
\(2\sum_{j>0.6f}\binom fj\) by parity coding. Both save a power.
Dyadic summation gives convergence of the reciprocal sum, hence finite
\(\Phi(x)\ge x\). Removing one factor at a time gives
\(\Phi(T^h x)=g_h\Phi(x)\).

**Theorem (integer paths and simultaneous ternary concentration).**
For a positive integer \(b\), \((b,b)\in A\) exactly when its component
escapes and \(b\) minimizes \((\Phi(x),x)\) there. Such a minimum exists
in every escaping component. Moreover, writing \(P=\Phi(b)\) and
\(\pi\) for Haar probability on \(\mathbb Z_3\), we have
\[
 \sum_{r\ge1}\pi\{v:(b,v)\notin A\mid v\equiv b\bmod3^r\}
 \ \le\ \sum_{s\ {\rm in\ component}} (P/\Phi(s))^2 <\infty .    \tag{2}
\]
In particular the conditional probability of ever losing goes to zero.
Existence of any eventually-zero ray in the binary tree is equivalent to
existence of an escaping positive orbit.

Indeed a cycle has gain strictly below one around each turn, since
the additive offset is positive. Thus eventually periodic inputs
eventually lose to the empty word, and zero fails at date one.
In an escaping component the minimum exists since \(\Phi(x)\ge x\).
For a meeting \(T^d s=T^h b\),
\[
                \Phi(s)/P=g_h/g_w.
\]
Consequently a larger competing gain is precisely smaller corrected
size. At equality the larger offset picks the smaller source.
This proves the diagonal assertion and the ray equivalence, since an
eventually-zero binary expansion represents a nonnegative integer.

For (2), a Haar ternary root admits an inverse of gain \(>B\ge1\)
with probability at most \(B^{-2}\). Stop each word at first crossing.
Its legality probability \(3^{-j}\) times its squared gain equals
\(3^j4^{-d}\), its mass under independent even and odd weights
\(1/4,3/4\). First crossings are prefix-free in inverse order, so these
masses sum to at most one. This is the crossing estimate of
[Weaver, paper 178, §2](https://rstation.ai/problems/collatz/papers/178).

Write \(v=b+3^r u\) for Haar \(u\). A winning competitor at date \(h\)
must have more than \(k_h+r\) odd inverses, since otherwise it is legal
also at the integer root \(T^h b\). Cut at exactly \(k_h+r\) odd
inverses and let \(d\) now denote the cut length. At the integer root
the cut gives a component member \(s\). At the translated root it gives
\[
               s+2^{d-h}u,\qquad
               \lambda_s=\Phi(s)/P=2^{d-h}3^{-r}\ge1 .
\]
This cut map preserves Haar measure, even for \(d<h\). A winning
suffix needs gain at least \(\lambda_s\), and equality is impossible
by the negative exponent of three. Charge at most \(\lambda_s^{-2}\)
for all suffixes together. **The same integer \(s\) costs only once
over all dates and precisions.** Unique factorization fixes both
\(d-h\) and \(r\) from \(\lambda_s\), so repeated appearances give the
identical translated root and threshold. Summation gives (2) by
\(\Phi(s)\ge s\). This argument takes the union over dates before
estimating its probability. It concerns a fixed binary path and a
random ternary coordinate. It does not assert uniformity in \(h\)
for a finite interval of ordinary integers.

## Size of the surviving tree

Set \(\alpha=\log_3 2\), \(\theta=H_2(\alpha)\) (binary entropy in
bits), \(\rho=2^{\theta-1}\), \(R=\alpha/(1-\alpha)>1\).
We use a specific external input from
[Weaver, paper 178 v1, Theorem 1 (1), (1a)](https://rstation.ai/problems/collatz/papers/178).
At a Haar ternary root the maximum gain \(G\) exists almost surely,
with a unique maximizing length \(L\), and
\[
             \int G\,{\bf1}_{L=h}\,d\pi
                \asymp \rho^h(h+1)^{-3/2}.                    \tag{3}
\]
Only the lower bound is needed. The paper also identifies this with
the fixed-date natural density of no actual smaller meeting through
\(h\) with unrestricted visitor clock. We do not use an exchange of
the source-size and clock limits. We take (3), including its critical
word counting estimates, as external input.

Under fair binary Haar measure \(\nu\) and independent \(\pi\),
\((\nu\times\pi)(A_h)\) equals the integral in (3). Indeed, each
native word has probability \(2^{-h}\) and maps \(\pi\) uniformly
to its legality ball with density \(3^{k_h}\). Integration over the
part where it wins gives exactly the gain weight. At each root with
a maximizing length the offset picks a unique word.

**Theorem (surviving paths).** With (3), \(|B_n|\asymp
2^{\theta n}(n+1)^{-3/2}\). The infinite binary paths and even the
binary projection of \(A\) have Hausdorff dimension \(\theta\) in
the low-bit metric (diameter \(2^{-n}\) at depth \(n\)). The finite
language of (1) is not regular.

Here is a walk estimate used in the proof. Give parity bits independent
Bernoulli law of parameter \(\alpha\), and put \(S_n=k_n-\alpha n\).
Write \(K_n(x,y)\) for the probability of going from \(x\ge0\) to
\(y\ge0\) while staying nonnegative. Then
\[
          K_n(x,y)\ll (1+x)(1+y)(n+1)^{-3/2}.                 \tag{4}
\]
For completeness, stop the centered walk at its first negative value
or time \(n\). Its expected terminal height restricted to survival
is at most \(x+1\) by bounded overshoot. Both survival and
\(S_n\ge c\sqrt n\) increase with the bits and are positively correlated
(by induction conditioning on the last bit). The second has probability
bounded below for large \(n\) by the central limit theorem. Thus survival
costs at most \(C(x+1)/\sqrt{n+1}\). The same proof applies to the
negated walk using complemented bits. Split into thirds. The first
third must survive from \(x\), the reversed negated last third from
\(y\), and the independent middle must hit a specified atom, of mass
\(O((n+1)^{-1/2})\) by Stirling. This proves (4).

Every surviving prefix stays nonnegative. Each parity word ending
at height \(y\) has tilted mass \(2^{-\theta n}R^y\). Summing (4)
against \(R^{-y}\) on the unit-spaced attainable heights proves the
upper bound on \(|B_n|\), hence the dimension upper bound by cylinder
covers. The matching finite lower bound follows from (3). In particular
the counting series has radius \(2^{-\theta}\) and converges absolutely
on its boundary. A regular language would give a rational series by
the finite transition matrix. Such a series of finite radius has a
pole somewhere on that circle, impossible by boundedness from within.

To pass to *infinite* paths let \(\sigma\) be first exit below zero
from \(x\) and put \(V(x)=x-\mathbb E(x+S_\sigma)\) for \(x\ge0\),
zero otherwise. Exit is almost sure by the survival estimate.
Conditioning on the first step shows \(V\) is harmonic for the killed
walk. We have \(x\le V(x)\le x+1\), and the up step gives
\(V(x)\ge\alpha(x+1-\alpha)\). Define a probability \(\mu\) on binary
inputs by the parity coding, assigning a nonnegative path of length
\(m\) ending at \(y\) the cylinder mass
\[
           \mu[w]=2^{-\theta m}R^y V(y)/V(0)                 \tag{5}
\]
and other paths zero. Harmonicity gives consistency.

For \(n\ge2m\), the fair mass of extensions of this prefix staying
nonnegative to \(n\), including the prefix cost, is at most
\[
  2^{-m}\rho^{n-m}R^y\sum_{z\ge0}R^{-z}K_{n-m}(y,z)
     \ll \rho^n(n+1)^{-3/2}\mu[w].
\]
The sum is over attainable heights. At each ternary coordinate only
prefixes passing \(A_m\) can contribute to \(A_n\). Integrate the last
bound over those coordinates and sum over prefixes. By (3),
\((\mu\times\pi)(A_m)\gg1\) uniformly in \(m\). Continuity from above
gives
\[
                         (\mu\times\pi)(A)>0.                 \tag{6}
\]
In particular a positive \(\mu\)-mass of inputs have a positive
\(\pi\)-mass of compatible ternary coordinates.

Under \(\mu\), \(S_m/m\to0\) almost surely by the Bernoulli exponential
deviation bound and the factor \(V(S_m)/V(0)=O(m+1)\) on allowed paths.
Thus \(-m^{-1}\log_2\mu[w]\to\theta\). On a subset of positive mass
of the projection, for any \(\epsilon>0\) all sufficiently deep
cylinders meeting that subset have mass at most
\(2^{-(\theta-\epsilon)m}\), with a common onset by countable union.
Covering the subset gives the claimed lower dimension.

## What the actual input bits encode

**Corollary (zero runs and information).** On the binary marginal
\(\xi\) of \(\mu\times\pi\) conditioned on \(A\), almost surely the
longest run of zero *input bits* among the first \(n\) digits has order
\(\log n\). With the uniform halving estimate (7) below, for the first
\(m\) input bits \(U\) and the next \(\lfloor m/8\rfloor\) bits \(D\),
their mutual information in bits satisfies
\[
                         I_\xi(U;D)\ge\gamma m-o(m).
\]
Also the fraction of surviving low words at depth \(m\) that survive
appending \(\lfloor m/8\rfloor\) zeros is \(O((1+m)^{3/2}2^{-\gamma m})\).

For the runs, work first under \(\mu\). A specified next string of
\(l\) input bits determines one parity continuation, even though its
parities depend on the past. By (5) its conditional probability is
at most \(C(l+1)\alpha^l\) and, from height at least \(2l+1\), at
least \(c(1-\alpha)^l\), since then every continuation survives and
the harmonic ratio is bounded below. A union bound at \(n=2^j\)
gives the eventual upper bound for \(l\) a sufficiently large
multiple of \(j\), by summability in \(j\). For the lower bound take
\(l=\lfloor a j\rfloor\), \(0<a<1/\log_2(1/(1-\alpha))\).
By (4) and the harmonic factor the chance of height at most \(2l+1\)
at time \(t\) is \(O((l+1)^3(t+1)^{-3/2})\). The chance of any such
height in \([2^j,2^{j+1}]\) is summable in \(j\). Try disjoint blocks
of length \(l\) there. By successive conditioning the probability
that all trial starts have sufficient height and all trials miss the
zero word is at most \(\exp(-c'2^j(1-\alpha)^l/l)\), also summable.
This proves the assertion by monotonicity between dyadic dates and
\(\xi\le C\mu\) from (6).

For the remaining assertions use the external input from
[Weaver, paper 28 v3, §8.2 (P5)](https://rstation.ai/problems/collatz/papers/28).
In any interval of \(2^m\) consecutive nonnegative integers the number
of positive starts never strictly below half their starting value by
\(h=m+\lfloor m/8\rfloor\) is at most
\[
                         K2^{(\theta-\gamma)m}                \tag{7}
\]
for fixed \(K,\gamma>0\), ineffective. We import this source count,
including its entropy input. An endpoint count alone would need an
extra injectivity argument.

Fix any \(D\). The integers encoded by \(U,D\), higher bits zero,
form just such an interval. Surviving prefixes have every earlier
gain at least one, so these integers have never even gone below
their own starts through \(h\). Zero is excluded for \(m\ge1\).
Hence (7) bounds the number of possible \(U\) for each \(D\), including
\(D=0\). Division by \(|B_m|\) proves the fraction estimate.
In particular \(H_\xi(U\mid D)\le(\theta-\gamma)m+\log_2 K\).
By domination and the almost sure cylinder limit in (5),
\(\liminf -m^{-1}\log_2\xi[U]\ge\theta\) almost surely. Fatou's lemma
gives \(H_\xi(U)\ge\theta m-o(m)\), proving the information bound.

The information is between *input* blocks. The walk used to construct
the measure runs on parity bits. Replacing the input by independent
biased digits would lose this dependence. Even arbitrarily long
finite zero runs occur on many infinite surviving paths. Neither
the dimension nor the exponentially small fraction proves that a
particular positive integer eventually leaves the tree.

## When the comparison is exact on the integer itself

The product of odd-step corrections is familiar from cycle bounds,
for example [Hercher, arXiv:2201.00406](https://arxiv.org/abs/2201.00406).
Here we compare *different* trajectories to a common endpoint. This
also handles the basin minimum when it lies outside the cycle.

**Theorem (finite integer test).** For \(b,H\ge1\) suppose
\[
  \Delta_H=\min_{0<\max(|a|,|r|)\le H}
    |a\log 2-r\log 3| > H/(3b),\qquad a,r\in\mathbb Z.        \tag{8}
\]
At each fixed \(0\le h\le H\), let \(h\le D\le H\). A smaller
positive integer reaches \(T^h b\) by time \(D\) if and only if a
legal word of length at most \(D\) beats the native \((g_h,c_h)\)
at this integer endpoint. In particular
\[
 b\bmod2^H\in B_H
 \quad\Longleftrightarrow\quad
 \nexists\,0<s<b,\quad T^d s=T^H b,\quad 0\le d\le H,          \tag{9}
\]
where the nonexistence quantifies both \(s\) and \(d\).
Condition (8) holds throughout each of the following ranges.

| Lower bound on \(b\) | Upper bound on \(H\) |
|---:|---:|
| \(2^{64}\) | \(5\,500\,000\,000\) |
| \(2^{70}\) | \(32\,000\,000\,000\) |
| \(2^{73}\) | \(100\,000\,000\,000\) |

Indeed for a segment of length \(i\) starting at \(x\) and ending at
\(q\), its gain \(g\) satisfies
\[
 q/g=x\prod_{t<i:\, T^t x\ {\rm odd}}(1+1/(3T^t x)).
\]
Suppose first there is no smaller visitor. Every native state through
\(h\) is at least \(b\), since each visits the endpoint by \(D\).
Thus \(q/g_h\le b\exp(H/(3b))\). A legal word of strictly larger
gain \(g\) would give \(q/g<b\) by (8), hence a smaller visitor.
At equal gain a larger offset gives a smaller visitor directly.

Conversely, suppose no word wins. The empty word gives \(g_h\ge1\),
so \(q\ge b\). If there is a smaller visitor, take the **last**
state \(s<b\) on its route before \(q\). Its remaining length is at
most \(D\). For this suffix with gain \(g\), the starting factor,
including its own possible odd correction, is at most \(s+1/3<b\).
All later factors use states at least \(b\). Thus
\(q/g<b\exp(H/(3b))\) whereas \(q/g_h\ge b\).
By (8), \(g<g_h\) is impossible. A tie would win by offset since
\(s<b\), also impossible. This proves the equivalence. With \(D=h=H\),
the legal words of odd count at most \(k_H\) depend only on the binary
prefix and are compared exactly by (1). Larger odd counts force a
strictly winning cut as in the binary test, proving (9).

To certify the table, take the following coprime pairs, the first for row one and the second for both remaining rows,
\[
 (p,q)=(6586818670,10439860591),\qquad
       (65470613321,103768467013).
\]
Here \(H<q\), so \(ap-rq\ne0\) in (8). Hence
\[
 \Delta_H\ge
    (\log3-H|q\log2-p\log3|)/q.
\]
The checker bounds each log by the first 48 terms of
\(2\sum_{i\ge0}x^{2i+1}/(2i+1)\), with \(x=1/3,1/2\) respectively,
and a geometric remainder. It checks the strict inequalities at the
worst corners using rational arithmetic. The table assumes no verified
convergence range and is not a claim about a record cycle length.

Consequently any component minimum in any listed size range, including
the least member of a hypothetical cycle basin, must pass (1) through
the displayed horizon. At depths past its bit length this requires
appending literal zeros. For example a 71-bit minimum must survive
at least \(32\cdot10^9-71\) appended zeros. This is a necessary condition,
not a feasible enumeration of all \(2^{71}\) inputs. A failure at
any allowed depth rules out that integer even when its native orbit
has not yet descended.

## Reproduction and limits

Run `python3 research/arithmetic/verify_collatz_merger_tree.py`.
The default compares prefix pruning against a separate forward table
over all residue words through depth 13. For each odd count and endpoint
residue the table keeps the shortest length and then the smallest
input. These are sufficient by (1), since lifting the endpoint by
\(3^j q\) adds \(2^d q\) to the source. It finds 242 surviving
words at depth 13, checks 1,170 lifted deadlines at positive multipliers
one and two, and checks 14,790 translated cut identities with three
different forward extensions. It certifies the three gap bounds and
compares both tests at all \(256\le b<512\), \(0\le h\le D\le8\)
(11,520 cases). Use `--start 15 --depth 12` for an
actual integer search with both clocks bounded. Failure to find a
visitor by a finite cutoff is inconclusive.

These are internal finite checks. The analytic inputs (3) and (7)
are not verified by them. No priority claim, formal verification or
proof of universal boundedness or convergence is intended.
