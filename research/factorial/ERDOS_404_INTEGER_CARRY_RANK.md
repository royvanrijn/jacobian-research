# Factorial divisibility and the shift rank of the actual carries

A short linear recurrence with constant coefficients, even one chosen **after** seeing the
boundary and the frequency, cannot describe the carries of a
factorial character. This holds for recurrences with unrestricted
rational or real coefficients. We allow a sparse set of errors
and even allow a new recurrence on each geometric range of indices.

Use \(p=257\) and put
\[
        \gamma=\frac{\log p}{p-1}=0.02167\ldots .
\]
On a block of carry indices \(a+1,\ldots,b\) of length
\(b-a\ge\theta b\), \(\theta>0\) fixed, in the range below, the
ordinary Hankel rank is at least
\[
             \left(\frac{1-a/b}{\gamma}-o(1)\right)\log b.      \tag{1}
\]
In particular the coefficient on a block starting at the first
carry is \(256/\log 257>46\). On that block, even a sequence
satisfying an arbitrary recurrence of order \(45\log b\) must
disagree with the carries on \(\gg\log b/\log\log b\) sites.
On disjoint dyadic blocks the local costs add. The conclusion
applies simultaneously at all \(p^r\)-divisible boundaries.

The [previous difference test](ERDOS_404_CARRY_DIFFERENCES.md#the-difference-test-at-the-actual-boundary)
excludes high powers of certain fixed filters of small degree
and height. We retain that test for its larger multiplicities.
The point here is to allow unrestricted coefficients, growing
orders, and errors at arbitrary sites. Our main tool is a matrix
of **weighted shifts** with almost full rank on the integer part
of the trajectory. On the other part an unweighted matrix suffices.

## Coordinates and the source of the divisibility

Write \(J(i)=v_p(i!)\). As in the
[prescribed products argument](ERDOS_404_PRESCRIBED_PRODUCTS.md),
take \(R=19,19^3,\ldots,\ R\le r<R^3\),
\(W=p^{\lceil9\log_p R\rceil},\ p^r\mid N>0,\ A=N-W\).
For \(R\le t\le r,\ p\nmid z\) define
\[
 Y_i=\left\langle\frac{z(N-1-i)!}{p^{J(W-1)+t}A!}\right\rangle
      \quad(0\le i<W),\qquad
 K_i=Y_{i-1}+iY_i\quad(1\le i<W).
\]
We read the centered phases in turns **backwards** from the
boundary. Thus \(K_i\) is the same real carry as in the difference
test, with the index reversed. We have
\[
 \operatorname{den}(Y_i)=p^{u_i},\quad u_i=t+J(i),\quad
 K_i\equiv N Y_i\bmod1,\quad
 \operatorname{den}(K_i)=p^{\max(0,u_i-v_p(N))}.               \tag{2}
\]
Indeed \(v_p(N-i)=v_p(i)\) since \(0<i<W<p^r\). In particular
\(|K_i|\le(i+1)/2\). The carries have an integer prefix, possibly
empty, and then a fractional suffix, also possibly empty.

Use \(t\log W\le b<W,\ 0\le a\le b-\theta b\), with natural
logs. In particular \(t=o(b)\). For \(L\ge0\), write
\(R_L(x)=\prod_{j=0}^{L-1}(x+j)\), including \(R_0=1\).
Iterating the real identity in the definition of \(K\) gives
\[
 Y_i=\sum_{\ell=0}^{m-1}(-1)^\ell R_\ell(i+1) K_{i+1+\ell}
                  +(-1)^m R_m(i+1)Y_{i+m}.                    \tag{3}
\]
The product \(R_m(i+1)=m!\binom{i+m}{m}\) has a common
factorial divisor **at every starting point**. This is a
finite version of an idea in Matala-aho and Zudilin,
[Euler's factorial series and global relations, Theorems 1 and 2](https://arxiv.org/abs/1703.02633).
They use Padé approximants with a gap in a hypergeometric series
and the product formula over a set of primes. Their conclusion
about simultaneous values of that fixed series does not apply
to the variable sequence \(K_i\). Here we construct cancellations
by counting integer vectors in a matrix kernel. One prime controls
nonvanishing and all other primes give the factorial divisor.

## A short combination cannot vanish on enough shifts

Fix \(0<\epsilon<1\). Take
\[
 m=\left\lceil(1+\epsilon)\gamma b/\log b\right\rceil,\qquad
 g=p^{\lceil\log_p(C m\log\log b)\rceil},\qquad h=m+g ,
                                                               \tag{4}
\]
where \(C>0\) is fixed. The following matrices have columns
\(i=a,\ldots,b-h\). For any sequence \(V\) on the carry indices
of the block let
\[
 \mathcal H(V)_{j,i}=V_{i+1+j},\qquad
 \mathcal B(V)_{(d,j),i}=\binom{i}{d}V_{i+1+j},
 \quad 0\le j<h,\quad 0\le d<m.                               \tag{5}
\]
All ranks are in characteristic zero. The first is a rectangular
Hankel matrix. If it has rank \(s\), the second has rank at most
\(ms\) by scaling its columns separately on each of \(m\) copies.

**Lemma (A shift detecting the highest denominator).**
Let \(x=(x_i)_{a\le i\le b-h}\) be any nonzero integer vector
with \(\|x\|_\infty<p^{J(g)}\).
For some \(0\le j<g\),
\[
                       \sum_i x_i Y_{i+j}\ne0 .                 \tag{6}
\]

**Proof.** Write \(s_p\) for the base-\(p\) digit sum. Among
nonzero entries choose the **least** \(i_0\) minimizing
\[
                       L_i=(p-1)v_p(x_i)-i .
\]
Choose \(0\le j<g\) so \(g\mid i_0+j\). By Legendre's formula,
\[
  (p-1)v_p(x_i Y_{i+j})=L_i+s_p(i+j)-(p-1)t-j .               \tag{7}
\]
If \(0<i-i_0<g\), the digit sum strictly increases. If
\(0<i_0-i<g\), subtracting this difference reduces the high
part by one and leaves a positive low part. The digit sum
therefore does not decrease, and \(L_i>L_{i_0}\).
If \(k=i_0-i\ge g\), the digit sum can fall by at most
\(\lceil k/g\rceil\), since the high part falls by this amount
and the low part was zero. In contrast
\[
        L_i-L_{i_0}\ge k-(p-1)(J(g)-1)=k-g+p
                                     >\lceil k/g\rceil .
\]
There is no nonzero entry at \(i\ge i_0+g\), since that would
strictly lower \(L_i\). Thus the minimum in (7) is unique.
A sum with a unique smallest valuation cannot be zero.
This argument works for every power \(g\ge p\) of \(p\),
even without (4). \(\square\)

**Proposition (Exclusion of small integral kernel vectors).**
For all sufficiently large \(R\), no vector as in the lemma
annihilates \(\mathcal B(K)\). The same holds for any restriction
to a subset of its columns. This assertion includes the entire
fractional part of the window.

**Proof.** Extend the vector by zeros for omitted columns.
Suppose \(\mathcal B(K)x=0\). For every \(0\le j<g\) sum
(3) at \(i+j\) against \(x_i\). All the terms involving carries
cancel. Indeed their row shifts are \(j+\ell<h\), and
\(R_\ell(i+j+1)\) is a polynomial of degree \(\ell<m\) in
\(i\), in the span of the binomial polynomials in (5).
Consequently
\[
 p^{t+J(b)}\sum_i x_iY_{i+j}
 =(-1)^m\sum_i x_i R_m(i+j+1)\,p^{t+J(b)}Y_{i+j+m}
                      \ \in\ m!\mathbb Z .                    \tag{8}
\]
Here the entire \(m!\) survives, since the *same* power of
\(p\) clears every remaining denominator on the right. On the
left the log of the absolute value, if nonzero, is at most
\[
        (t+J(b))\log p+\log(b+1)+O_p(g)
                  \le\gamma b+o(b).
\]
But \(\log(m!)=((1+\epsilon)\gamma+o(1))b\). Thus all the
sums in (6) vanish, impossible. \(\square\)

**Corollary (Injection into the joint carry residues).**
In (4) allow any \(p\)-power \(g\ge p\) with \(g=o(b)\).
From the carries alone form the integers
\[
 C_i=p^{t+J(b)}\sum_{\ell=0}^{m-1}(-1)^\ell R_\ell(i+1)K_{i+1+\ell},
                \qquad a\le i\le b-m .
\]
For \(x_i\in\{0,\ldots,p^{J(g)}-1\}\) the map
\[
            x\longmapsto
     \left(\sum_{i=a}^{b-h} x_i C_{i+j}\bmod m!\right)_{0\le j<g}
\]
is injective. For \(a=0\) the log cardinality of its image divided
by that of the ambient group is
\[
            \frac{1-1/g}{1+\epsilon}+o(1).
\]
In particular at \(g=p\) there are \(p\) choices per coefficient
and the ratio approaches \(256/257\) as \(\epsilon\) tends to zero
after \(b\) tends to infinity. The assertion concerns joint
residues. It gives no lower bound for a prescribed individual fibre.

**Proof.** By (2) the stated quantities are integers. By (3)
\(C_i\equiv p^{t+J(b)}Y_i\bmod m!\) since the last term is a
multiple of \(m!\) after scaling. Apply (6) to the difference
of two inputs. At the detecting shift the difference has a
nonzero representative of absolute value at most
\((b+1)p^{t+J(b)+J(g)}<m!\), by the same estimate as in (8).
For the ratio use \(J(g)=(g-1)/(p-1)\) and divide
\((b-h+1)J(g)\log p\) by \(g\log(m!)\).
The \(x_i\) are integer tests on a phase sequence. They do
not represent permission to reuse a binary factorial. \(\square\)

## The rank cost of changing actual carries

**Theorem (Weighted rank on every integer stretch).** Fix
\(0<\delta<1\). In (4) take
\[
                        C=\frac{8(p-1)}{\delta\log p}.
\]
Suppose \(I\) is any set of columns for which all the entries
\(K_{i+1+j}\) used in (5) are integers. Then
\[
                  \operatorname{rank}\mathcal B(K)_{*,I}
                                \ge |I|-\delta b .              \tag{9}
\]
The bound is uniform over \(I,N,t,z\) for large \(R\).
In particular when \(p^{t+J(b)}\mid N\) it applies to the
entire matrix.

**Proof.** Each entry is an integer of magnitude at most
\[
             M=(b+1)\binom{b}{m-1},\qquad
             \log M\le (1+o(1))m\log\log b.
\]
Use \(m=o(b)\) and \(\binom{b}{m-1}\le(eb/(m-1))^{m-1}\).
Let \(n=|I|\), \(k\) be the rank, and choose \(k\) independent
rows spanning the rest. On integer inputs from \([0,U]^n\)
where \(U=p^{J(g)}-1\), their outputs
take at most \((1+2nMU)^k\) values. If \(n-k>\delta b\),
then
\[
       (n-k)\log U > k\log(1+2nM)
\]
for large \(b\) since
\(\log U\ge(8/\delta-o(1))m\log\log b\) and \(k\le b\).
Two inputs agree on those rows. Subtracting gives an excluded
small vector on the columns \(I\), proving (9). \(\square\)

**Lemma (Rank in a fractional stretch).** If a consecutive
subinterval of the block of length at least \((p+2)l\) consists
of nonintegral carries, it contains an invertible Hankel matrix
of size \(l\) on consecutive indices. More precisely its entries
are \(K_{i_*+j-k}\) for \(0\le j,k<l\), with columns reversed.

**Proof.** Choose \(i_*\) divisible by the smallest power of
\(p\) at least \(l\), leaving at least \(l-1\) places on each
side. On these entries \(v_p(K_i)=v_p(N)-t-J(i)\) by (2).
Consider a determinant term with offsets \(d_j=j-\pi(j)\).
They sum to zero. For \(0<d<l\) the digit sum strictly increases
from \(i_*\) to \(i_*+d\), and for \(-l<d<0\) it cannot
decrease, by the same subtraction argument as in (7).
A nonidentity permutation has a positive offset. Hence
\[
            \sum_j J(i_*+d_j)<l J(i_*),
\]
and the diagonal term alone has smallest valuation.
This proves the assertion. \(\square\)

**Theorem (Arbitrary recurrence models with exceptional positions).**
For any fixed \(\epsilon,\delta\) as in (4) and (9), let
\(V\) be an arbitrary real sequence on \(a+1,\ldots,b\).
Put
\[
 s=\operatorname{rank}\mathcal H(V),\qquad
 e=\#\{i: a<i\le b,\ V_i\ne K_i\}.
\]
Uniformly for large \(R\),
\[
                 ms+he\ \ge\ b-a-2\delta b .                   \tag{10}
\]
In particular (1) holds for the actual carries on any Hankel
rectangle using the whole block with both side lengths a fixed
positive fraction of its length.

**Proof.** We may assume \(ms\le b\) and \(he\le b\). In
particular \(s=O(\log b)\) and \(e=O(\log b/\log\log b)\).
Let \(L\) count the nonintegral carries in the block. They
are a suffix by (2). Outside the error positions they form
at most \(e+1\) consecutive pieces. No such piece can have
length \((p+2)(s+1)\) or more. Otherwise apply the preceding
lemma with \(l=s+1\). Its matrix, after reversing columns, is
a submatrix of \(\mathcal H(V)\). Indeed \(l\le h\) and
\(l\le b-a+1-h\) for large \(b\), and a contiguous Hankel
square of width \(l\) can be placed at any admissible initial
index by splitting the offset between its row and column
starts. This contradicts rank \(s\). Thus
\[
                    L\le e+(e+1)(p+2)(s+1)=o(b).
\]

Discard any column that reaches the fractional suffix, costing
at most \(L\) columns, and any column that reaches an error
position, costing at most \(he\) more. On the surviving columns
\(\mathcal B(K)\) agrees with \(\mathcal B(V)\). By (9) and the
row scaling in (5),
\[
             ms\ge b-a-h+1-L-he-\delta b .
\]
This gives (10) since \(h+L=o(b)\). \(\square\)

Here are precise consequences for the choice of matrix and model.

* For \(V=K\) take \(e=0\). Since \(\epsilon,\delta\) are
  arbitrary, (10) proves (1) on the rectangles (5), in the
  sense that for every fixed loss in the coefficient one may
  fix \(\epsilon,\delta\) sufficiently small before taking
  \(b\) large. A recurrence of order \(s_0<h\), valid across
  the block and solving for its last term, puts every row
  after the first \(s_0\) in the span of earlier rows. Hence
  (1) is also a lower bound for recurrence order.
* More generally a Hankel matrix with side lengths \(l_1,l_2\)
  summing to \(b-a+1\), both at least \(h\), has rank at
  least that of \(\mathcal H(V)\) in (5). To verify this, for a sequence of length
  \(n\) let \(r_j\) be the rank of the matrix with \(j\) rows
  and \(n+1-j\) columns. It is symmetric in the two sizes. Let
  \(d\) be the first \(j\) such that \(r_j<j\), if any.
  The space of row relations, once nonzero, grows in
  dimension by at least one per step. Regard relations as
  polynomials, pad each by a zero, and adjoin the shift of a
  highest-degree element. Both the original and the shifted
  relations work on the shorter range of columns.
  Thus \(r_j\) is nonincreasing from \(d\) on. For \(d>1\)
  with \(d\le(n+1)/2\), symmetry gives
  \(r_{n+2-d}=r_{d-1}=d-1\). Hence \(r_j=d-1\) from \(d\)
  to the middle. If \(d=1\) the sequence vanishes, and if
  \(d\) is past the middle there is full rank through the
  middle. This proves monotonicity up to the middle and the
  stated comparison.
* Fix \(\xi>0\). On any such interval, a model of order at
  most \(((1-a/b)/\gamma-\xi)\log b\) requires
  \(\gg_{\xi,\theta} \log b/\log\log b\) errors. Choose
  \(\epsilon,\delta\) so that the right side of (10) exceeds
  \(ms\) by a positive constant times \(b\), then divide by
  \(h\). This holds also for sequences of that period and
  for sums of polynomial multiples of exponentials with total
  recurrence order in this range. In the latter case the
  shift minus the given exponential base lowers the polynomial
  degree by one after factoring out the exponential, so the
  orders add by multiplying the annihilators.
* On dyadic blocks \((\lfloor b/2\rfloor,b]\) starting at
  \(b=W-1\) and halving down to \(\sqrt W\), the order may be
  \(\lfloor22\log b\rfloor\) on each block, with a different model and
  different errors on each. There are \(\gg\log W\) disjoint
  blocks and \(t\log W\le\sqrt W\) since \(t\le r<W^{1/3}\).
  The total number of required errors is therefore at least
  \(\gg (\log W)^2/\log\log W\).

## Consequence for a prescribed target

When \(Q\mid N\), the
[modified path with sparse recurrence errors](ERDOS_404_CARRY_DIFFERENCES.md#choosing-the-modified-starts)
has its distinguished phases so small that rounding its carries
to the nearest integer gives zero throughout the window. Indeed
they have magnitude at most \((W+1)2\alpha/W<1/2\) by (5)
there and the bounds on the other blocks. For the genuine weights
the carries are already integers in this case. Their weighted
shifts satisfy (9). This gives a way to distinguish the two
systems even though both meet the earlier high-rank test on the
phases. One cannot apply (8) after rounding a fractional carry.
This is also why the two regimes in the proof of (10) are
kept separate.

The new rank bound constrains any path realizing the
[absolute distance condition at a missed target](ERDOS_404_RECIPROCAL_DEFICIT.md#moving-from-free-sites-to-all-sites).
It places no adequate lower bound on the magnitude of the
nonzero carries. Even a high-rank array can have small integer
entries. Exclusion of an unstructured trajectory with
\(\sum_i |Y_i|\le W^{0.63+o(1)}\), or a different contradiction
for the actual matched witnesses, remains open. This leaves the
all-depth step and its bridge from the
[base through eighteen](ERDOS_404_DEPTH18_UNIFORM.md) unproved.

## Arithmetic checks

Run the [integer checks](verify_erdos404_integer_carry_rank.py)
from the root.

    python3 research/factorial/verify_erdos404_integer_carry_rank.py

The checker tests the unique minimum in (7) for 28,116 short
vectors at three small primes and exhausts 17,496 inputs of the
joint residue map across four small cases. At 257 it takes \(b=73000\),
\(m=400\), \(t=4\), and four valuations of the boundary, including
the transition to an integer prefix. It verifies the weighted
expansion used in (8) for a nonzero combination, including
divisibility of its tail and nonvanishing of the residue, and
the determinant valuations on 140 fractional Hankel squares.
The toy inputs test the arithmetic directly, outside the need
for asymptotic size margins. The rank and error bounds are
analytical.
