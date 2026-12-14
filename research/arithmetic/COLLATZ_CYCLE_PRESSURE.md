# A weighted parity bound for the minimum of an integer Collatz cycle

Use the shortcut map \(T_0(x)=(3^w x+w)/2\), with \(w=x\bmod2\).
Consider any sequence of positive integer cycles of growing **least**
shortcut period \(T\). Let \(b\) be the least state, \(n\) the odd
count, \(D=T\log 2-n\log 3\) and \(\alpha=\log 2/\log 3\). Logs are
natural unless marked. Let \(b_{\rm bal}\) be the minimum for the
balanced rational schedule at these same counts, specified below.

The weighted block argument in the supplied research note of 14 December
2026 gives the 400-step row below. We reproduce it and use a product of
small matrices to go to 30,000 steps. The argument works directly at
entropy \(1/2\) in bits. It does not extrapolate the range of the
[gap from the symbolic optimum](COLLATZ_BUDGET_ENTROPY.md).

**Theorem (cycle minimum).** Under the all-height logarithm estimate
the first row gives strict upper bounds on the indicated limsups.
It does not use the curve-period results.

**Corollary (exponent two).** If \(\alpha\) has irrationality
exponent two, the last two rows give strict bounds on the same
limsups, and \(b\le T^{2+o(1)}\).

| Input | Block length | \(\limsup bD/n\) | \(\limsup b/b_{\rm bal}\) |
|---|---:|---:|---:|
| All-height logarithm estimate | 30000 | 0.231420 | 0.96245 |
| Irrationality exponent two for \(\alpha\) | 400 | 0.20178 | 0.83909 |
| Irrationality exponent two for \(\alpha\) | 30000 | 0.200823 | 0.83520 |

These are asymptotic statements without a numerical onset. They do
not preclude cycles with smaller minima, or address escape. For earlier
bounds see [Weaver, paper 210, Theorems 1 and 2](https://rstation.ai/problems/collatz/papers/210/v1)
and the [integer minimum comparison](COLLATZ_BUDGET_MINIMUM.md).

## Arithmetic inputs and exact normalization

The least period ensures distinct states. Thus \(b\to\infty\), since
each bounded start can belong to at most one cycle. The product of
the step ratios gives
\[
  0<D=\sum_{i:w_i=1}\log(1+1/(3x_i))\le n/(3b),\qquad n/T\to\alpha .
\]
Write \(d\) for a lower bound on \(\liminf\log T/\log b\).

* [The all-height logarithm bound, Theorem 1.6](https://aixiv.online/pdf/2612.00003)
  gives \(D\ge\log(4/3)n^{-4.054323765}\), so we can take
  \(d=1/5.054323765\).
* With irrationality exponent two, for every \(\epsilon>0\) eventually
  \(D=(\log3)T|\alpha-n/T|\ge(\log3)T^{-1-\epsilon}\).
  Hence \(b\le T^{2+o(1)}\) and we can take \(d=1/2\).

For the second input we use OpenAI's Family 382, pinned at
`0a7d702ba75db81ba09de7600adeefcd637588c1`.
The relevant [solution declaration, lines 60–65](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/CurvePeriods/ApproximationAndSubspace.lean#L60-L65)
is the irrationality exponent statement, separately from Schanuel's
conjecture. For \(a=2,3\) take the smooth affine curve with coordinate
ring \(\overline{\mathbb Q}[u,u^{-1}]\) and the straight path from 1
to \(a\). The one-letter integral of \(u^{-1}du\) is \(\log a\).
The endpoints are algebraic, and every regular function on the curve
is smooth along this path. The field in the declaration therefore
contains the real quotient \(\alpha\), irrational by unique
factorization. The supremum over infinitely many denominators in that
statement suffices, including for fractions not in lowest terms.
We use the solution module, not a proof from a comparator challenge
file. These external theorems are imported. We have checked the
statements and specialization, without an independent Lean replay.

## Weighting a parity word

Write \(R_T=T^{-1}\sum_{i<T}b/x_i\). For any binary word of length
\(m\), let \(k_i\) count ones before \(i\), and use the multiplicative
path \(y_i=3^{k_i}2^{-i}y\). It is admissible if all \(y_i\ge1\)
including at \(i=m\). Define
\[
 A_m(w)=\max_{y\ \mathrm{admissible}}\sum_{i<m}1/y_i,\qquad
 Z_m(y)=\sum_{w\ \mathrm{admissible\ from}\ y}
                    \exp\left(t\sum_{i<m}1/y_i\right)
\]
for a fixed \(t>0\). The maximizing \(y\) is the smallest admissible
one, \(y_*=\max_{0\le i\le m}2^i/3^{k_i}\), one of at most
\((m+1)^2\) numbers. Between these thresholds \(Z_m\) decreases,
with entrants included at equality. Thus the supremum is attained
at a threshold. Cutting a word gives submultiplicativity of
\(\sup_{y\ge1} Z_m(y)\). If \(\sup Z_L\le e^{LP}\), grouping words
by \(y_*\) and using nonnegativity of relative entropy against the
normalized weights gives, for \(L\mid m\) and any word law \(W\),
\[
         H(W)+t\,\mathbb E A_m(W)\le mP+2\log(m+1).              \tag{1}
\]
Here entropy is in nats. From an actual starting height \(x/b\)
the omitted additive terms total at most \(E_m=((3/2)^m-1)/b\)
at any date through \(m\). Increasing the multiplicative initial
height by \(2^m E_m\) puts it above the actual path and within
\(O_m(1/b)\) of it. Reciprocals on \([1,\infty)\) are Lipschitz.
Consequently the actual block reward is at most \(A_m(w)+O_m(1/b)\).

## Excursions on every height scale

Choose a uniform cyclic start. Let \(H_m\) be its word entropy.
Fix \(m\) before taking the limit in \(T\), take \(K=m2^m\) and
let \(s\) be the fraction of starts at most \(Kb\). A word of length
\(\ell=\lceil\log_2(Kb+1)\rceil\) specifies one residue modulo
\(2^\ell\), since its numerator multiplier is odd. It distinguishes
all \(sT\) low starts. Conditioning on the low or high label, then
using stationarity and subadditivity, gives
\[
       s\log(sT)\le H_\ell\le (\ell/m)H_m +m\log2 .
\]
Since \(s\log s\) is bounded and \(\ell=\log_2 b+O_m(1)\),
\(H_m/m\ge s d\log2-o_T(1)\) uniformly in \(s\).

On low starts apply (1) to the conditional word law. On high starts
the entropy costs at most \(m\log2\), and each reward is at most
\(2^m/K=1/m\) by repeated halving. The label costs at most \(\log2\).
The cyclic expectation of the reward is exactly \(mR_T\). Combining,
\[
 t R_T\le s(P-d\log2)+(1-s)\log2+
        \frac{2\log(m+1)+\log2+t}{m}+o_T(1).
\]
In each application \(P>(1+d)\log2\), so use \(s\le1\), take the
limsup in \(T\), and then send \(m\) to infinity through multiples
of \(L\). This proves \(\limsup R_T\le(P-d\log2)/t\).

Over a lap the reciprocal \(b/x_i\) is multiplied by 2 on evens
and by \(2/3+O(1/b)\) on odds. Telescoping differences gives the
odd contribution \(3R_T/4+o(1)\) per date. Expanding \(D\) yields
\(bD/n=R_T/(4\alpha)+o(1)\).

For clarity the balanced rational lap is
\(2^{v_i}z_{i+1}=3z_i+1\), where
\(v_i=\lfloor(i+1)T/n\rfloor-\lfloor iT/n\rfloor\).
Its full return is a contraction with multiplier \(e^{-D}\) and
positive offset. In the backward expansion
\[
 (1-e^{-D})z_i=\sum_{j=1}^n3^{j-1}2^{-\sum_{h=1}^j v_{i-h}},
\]
each exponent varies by at most one and the last is constant.
Hence \(b_{\rm bal}\le z_i<2b_{\rm bal}\). The product identity for
this lap and \(D/n\to0\) force \(b_{\rm bal}\to\infty\). The phases
\(\log_2(z_i/b_{\rm bal})\) advance modulo one by \(\log_2 3+o(1)\)
uniformly. Every weak limit on the circle is invariant under that
irrational rotation, hence uniform. The endpoint discontinuity of
\(2^{-u}\) is null for this limit. Thus \(b_{\rm bal}D/n\to1/(6\log2)\).
The two upper bounds before decimal rounding are therefore
\[
      \frac{P-d\log2}{4t\alpha},\qquad
      \frac{3\log3}{2t}(P-d\log2).                              \tag{2}
\]

## Exact pressure certificate

The [integer checker](verify_collatz_cycle_pressure.py) runs with
`python3 research/arithmetic/verify_collatz_cycle_pressure.py`
from the repository root. No data files or floating point operations
are needed. It verifies the following bounds \(\sup Z_L\le e^{LP}\)
and the strict comparisons in (2).

| \(L\) | \(t\) | \(P\) | Index of largest computed bound |
|---:|---:|---:|---:|
| 400 | 1.80 | 1.26300 | 19 |
| 30000 | 1.86 | 1.28926 | 25699 |
| 30000 | 4.20 | 2.59010 | 25699 |

At each threshold the initial phase is \(u_j=\{j\alpha\}\) for
\(0\le j\le L\). Writing \(\log_3 y=k+u_j\), \(k\ge0\), set
\(r_j=3^{-u_j}=3^{\lfloor j\alpha\rfloor}2^{-j}\), a rational
computed by normalizing into \((1/3,1]\). Both children have phase
\(u_{j-1}\). If \(2r_j>1\), the next levels are \(k-1,k\), dropping
the child at \(-1\). Otherwise they are \(k,k+1\), including the
boundary \(2r_j=1\) in this case. Multiply their continuation sum
by \(e^{t r_j/3^k}\), starting with terminal values one.

For 400 steps we use the varying cap of the supplied note. With
\(m\) steps left, every level at least \(m\) permits every word
and is bounded by the value at \(m\) for the same phase. Thus the
last stored child can stand in for all higher ones. The original
script was not supplied with the note. The implementation here
reconstructs the argument, with upward rounding also inside the
exponential evaluation.

For the longer blocks fix a cap \(K_0=7\) and let the last coordinate
bound **all** levels at least \(K_0\). For the nonnegative matrix
\(M_j\) use the ordinary rule in each lower row. In the last row,
before multiplication by \(e^{t r_j/3^{K_0}}\), use
\[
  v_{K_0-1}+2v_{K_0}\quad(2r_j>1),\qquad 2v_{K_0}\quad(2r_j\le1).
\]
The first expression covers both a descent from the boundary and
two children remaining in the tail. No monotonicity of the actual
partition function near the boundary is required.

Normalize \(B_i=e^{-P}M_i\). For every possible starting phase,
the normalized product splits at the same index according to
\[
  B_j\cdots B_{j-L+1}
  =(B_j\cdots B_1)(B_0\cdots B_{1-(L-j)}).
\]
Empty products are identities, with norm one. The first factor's
maximum row sum is obtained by propagating the all-ones column
with \(B_1,B_2,\ldots\). For a nonempty second factor, bound its
maximum row sum by the sum of all entries, propagating an all-ones
row on the right with \(B_0,B_{-1},\ldots\). This computes the two
lists for **all** splits in linear many matrix applications. The
product of the two bounds dominates the normalized partition sum.
The largest products after directed rounding are below \(0.832\)
and \(0.800\), respectively. The checker also compares these bounds
at length 13 and cap 3 against direct propagation with levels up
to 26 at the terminal date, enough for every initial level up to 13.
The largest upper bound need not locate the true maximizing phase.

The grids have denominators \(10^{18}\) for the short block and
\(10^{17}\) for the long ones. For \(0\le x\le5\) and the chosen
degrees 25 and 36, the Taylor terms starting at degree \(d'\) sum
to at most twice that term, since subsequent ratios are below
one half. Horner evaluation and each propagation round up. A
degree-23 lower polynomial at \(P\) rounded down bounds the divisor
\(e^P\) from below. The checker brackets \(\log a\), \(a=2,3\),
by summing \(2\sum_{i\ge1,\ i\ {\rm odd}}z^i/i\) through degree 79
with \(z=(a-1)/(a+1)\), adding at most \(2z^{81}/(81(1-z^2))\).
This completes the proof of the table of cycle bounds. \(\square\)

## Fixed prime divisibility in the counts

**Proposition (fixed forms).** Assume the Family 382 integer
subspace theorem with curve-period coefficients at infinity.
Let \(g=\gcd(T,n),\ q=T/g,\ a=n/g\). For any fixed nonzero
squarefree homogeneous binary form \(F\) of positive degree over
\(\mathbb Z\) with distinct projective roots, and fixed finite
set of primes \(S\), write \([N]_S=\prod_{p\in S}p^{v_p(N)}\)
for nonzero \(N\). Then
\[
                 b\,g^2 [F(q,a)]_S\le T^{2+o(1)} .               \tag{3}
\]
In particular take \(F(X,Y)=XY(X-Y)\). For \(b=T^{2+o(1)}\)
both \(g\) and the entire fixed-prime part are subpolynomial.

**Proof.** Use the [integer vector theorem, lines 186–200](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/CurvePeriods/ApproximationAndSubspace.lean#L186-L200).
It gives finitely many proper rational subspaces for a product
of the archimedean and finite linear form norms at most
\(\|(q,a)\|_\infty^{-\epsilon}\). Take the two independent forms
\(X,\alpha X-Y\) at infinity. Here \(a/q\to\alpha\) irrational,
so \(q\to\infty\) and each fixed finite collection of rational lines
is eventually avoided. Also \(F(q,a)\ne0\) eventually, since the
rational projective roots form a finite set.

For \(XY(X-Y)\) at most one factor can be divisible by a given
prime, by coprimality. Use that factor and any other as the two
independent forms there. In general factor \(F\) over the algebraic
closure of \(\mathbb Q_p\) into fixed linear factors with coefficients
algebraic over \(\mathbb Q\), times a constant. For every pair of
factors their coefficient matrix is invertible. Applying its inverse
and using \(\max(|q|_p,|a|_p)=1\) shows the larger of the two
evaluations in norm is bounded below by a fixed positive number.
Thus all but a smallest factor have a uniform lower bound, and
the smallest has norm at most \(C_p |F(q,a)|_p\). Pair it with an
independent coordinate form, whose norm is at most one. Only
finitely many choices are needed at each place, so take the union
of the exceptional subspaces. For each fixed \(\epsilon>0\) eventually
\[
    q^{-\epsilon}< C_{F,S}\,q|q\alpha-a|/[F(q,a)]_S .
\]
As \(g\log(3)|q\alpha-a|=D\le n/(3b)\) and \(gq=T\), this proves
(3). The result is a product bound. It gives no lower bound for
the divisibility of the counts, and does not allow \(S\) or the
form to grow with the cycle. \(\square\)
