# A cubic subcritical bound for one private unit

**Theorem.** Take two distinct nonnegative integer exponent columns
of any finite length. Up to interchanging columns suppose there is
just one private row \((1,0)\). Drop equal rows, and on the remaining
shared rows \((a,b)\) write \(d=|b-a|\) and \(Y=\sum d^2/b\).
At positive orders \(n,m=n+1\), the ordinary factorial moments
have no common projective zero over any characteristic-zero field if
\[
                  Y<1,\qquad n(1-Y)^3\ge2400Y .                  \tag{1}
\]
For unequal total degrees the conclusion already holds for every
\(n\) and \(Y\le1\) by [logarithmic moment paths](MULTIVARIATE_LOG_MOMENT_PATHS.md).
We prove (1) in the remaining case \(\sum(b-a)=1\).

The key is to sample a path from the logarithmic derivative with
its exact coefficient weight. A queue records the outstanding labels.
A draw that adds no label gives a mark. We will bound the expected
number of pairs of marks by the expected number of single marks.
This gives a signed coefficient inequality even when adjacent
logarithmic coefficients move in opposite directions.

For comparison, [Aldous, Corollary 2 and §1.3](https://doi.org/10.1214/aop/1024404421)
relates limiting component sizes and surpluses in the critical random
graph to marked excursions and uses breadth-first exploration.
Here the law has different slots for increasing and decreasing
exponents, and we need finite bounds with explicit constants.
We derive the law and estimates below.

## A sufficient coefficient inequality

Use the notation and formulas (4), (6), (10) of
[logarithmic moment paths](MULTIVARIATE_LOG_MOMENT_PATHS.md).
Extend \(P_n\) by one coefficient according to its recurrence,
writing \(A=P_n+c s^m\) where \(c=p_{n,n} G_n(n)/m>0\).
Indeed \(d/b\le1/2\) by \(Y<1\), so all denominators stay positive.
Write \(p_k=[s^k]A\), \(Q=P_m\), and for \(1\le i\le m\) put
\[
 K_i(n)=i[s^i]\log A,\qquad K_i(m)=i[s^i]\log Q.
\]
Only \(K_m(n)\) has changed from the unextended convention.
A sufficient condition is
\[
 \sum_{i=1}^k p_{k-i}
       \left(\frac{K_i(n)}n-|K_i(m)-K_i(n)|\right)>0
                     \quad(1\le k\le m).                         \tag{2}
\]
Indeed let \(Z=\exp\sum_{i=1}^m |K_i(m)-K_i(n)|s^i/i\).
Multiplying (2) by \(Z_{m-k}=[s^{m-k}]Z\) and summing gives
\([s^m]A(sZ'-Z)<0\) by the Euler identity (10) there.
That identity holds for any extension \(c\), by differentiating
\(AZ\). Hence \(\sum_{i=2}^m(i-1)p_{m-i}Z_i<c\).
At a common zero \(\xi\), put \(C=P_n/(1-s/\xi)\).
The coefficient of degree \(m\) in \(CQ/P_n\) vanishes, and
\(Q/P_n=Q/A+c s^m\) through degree \(m\). By log concavity
and the single-root bound (6) there, \(|[s^j]C|\le(n-j)p_j\).
The \(Z_i\) majorize the absolute coefficients of \(Q/A\) through
\(m\), giving the contradictory reverse weak inequality.
This suffices over \(\mathbb C\), hence in characteristic zero
by a rational Bézout identity.

In the path formula write
\[
             K_i(u)=\sum_{r\ge0} c_{ir} u^{1-r},\quad c_{ir}\ge0
                       \quad (u=n,m).
\]
The extra grid at \(i=m,\ u=n\) uses only heights up to \(n\),
so the same formula and geometric expansions hold there.
The exponent one comes from the net shared increase one and the
\(i-1\) downward moves. For \(r\ge1\),
\(0\le 1-(m/n)^{1-r}\le(r-1)/n\). The term \(r=0\) cancels
in the following triangle bound:
\[
 \frac{K_i(n)}n-|K_i(m)-K_i(n)|
          \ \ge\ \frac1n\sum_{r\ge1}(2-r)c_{ir} n^{1-r}.          \tag{3}
\]

## Sampling the paths

For each \(k\le m\) start with \(k\) labels, one in the queue.
Process the first label and remove it after the block.
At the start of a block write \(A_0=1+H\) for the queue size
and \(j\) for the number of unprocessed labels other than the
current one. Of these \(j\), precisely \(H\) are in the queue.
Stop at an empty queue. Thus \(j\) starts at \(k-1\) and decreases
by one per block.

For each linear factor of \(G_n\) use one slot. All slot choices
are independent given \(j\). A draw has \(j\) possible label
targets of weight \(d\) each and one dummy target of weight \(t\).
Put \(w=dj+t\).

* An increasing slot, \(1\le t\le d\), takes one draw with
  probability \(w/(na+w)\) and otherwise none.
* A decreasing slot, \(0\le t<d\), takes a geometric number of
  draws. Continue with probability \(w/(na)\) and stop with the
  complementary probability, starting at count zero.

Choose targets independently in proportion to their weights.
Zero \(w\) gives no draws. Each new label joins the queue immediately.
Each dummy or already queued target gives a mark. If \(I\) counts
blocks processed and \(J\) counts marks, then
\[
            \Pr(I=i,J=r)=\frac{c_{ir} n^{1-r}p_{k-i}}{k p_k}.
                                                                    \tag{4}
\]

To verify this read the matrix product (4) of the path proof from
left to right. Inside a block a new label raises the height by one.
At height \(h\) its weight is \(d\) times the number \(j-h\)
of available labels. Increasing stays split into weight \(na\)
and marked weight \(dh+t\). In a decreasing slot expand each
denominator \((na-dh-t)^{-1}\) into the geometric series of
marks before the next new label or the end of the slot.
Dividing by the slot value at \(j\) gives exactly the probabilities
above, including the geometric stopping factor. Each mark contributes
one inverse power of the order. The shift between blocks removes
one queued label and requires positive height. Return to height zero
at the end gives the stopping rule. The \(i-1\) new labels contribute
the additional multiplicity \((k-1)!/(k-i)!\), as a processed label
is never available again. Dividing this by
\(\prod_{j=k-i}^{k-1}G_n(j)\) gives \(p_{k-i}/(k p_k)\).
This proves (4).

By (3) and (4) it suffices to prove \(2\Pr(J>0)>\mathbb E J\)
at each \(k\). We will show the stronger inequality
\[
                    \mathbb E[J(J-1)]<\mathbb E J,                \tag{5}
\]
using \(2\mathbf1_{r>0}\ge 2r-r(r-1)\) for integers \(r\ge0\).

## Block bounds

For a slot let \(s_\ell=d/(na+w)\) in the increasing case and
\(s_\ell=d/(na-w)\) in the decreasing case. Set
\(C_j=\sum_\ell s_\ell\) and \(\varepsilon=0.995(1-Y)\).
Let \(N\) count draws in a block and \(X\le N\) count new labels.
Uniformly in the block and its initial state,
\[
 \frac{2Y}{3n}\le C_j\le\frac{2Y}n,\qquad
 \mathbb E N=\sum_\ell (j+t/d)s_\ell
     \le\frac{1+1/n}{1-1/(2n)}Y\le1-\varepsilon.                  \tag{6}
\]
Indeed all denominators are between \(nb/2\) and \(3nb/2\).
For the mean bound use \(t/d\le1\). On increasing rows
\((dj+t)/(na+dj+t)\) is increasing in \(j,t\), and on decreasing
rows the denominator is at least \(nb-d\). The fraction multiplying
\(Y\) is at most \(1+3/n\), so (1) suffices.

For every \(l\ge1\), \(\mathbb E\binom Nl\le(\mathbb E N)^l\le1\).
Multiply the generating functions in \(1+z\) for independent
Bernoulli and geometric slots and compare with the geometric series
of their summed means. In particular \(\mathbb E N^2\le3\),
\(\mathbb E N^3\le13\), and \(\mathbb E(X-1)^2\le3\).
All upper bounds hold for any remaining part of a block after a
draw, by geometric memorylessness.

Let \(S=\mathbb E J\). For \(p=1,2\) write \(M_p\) for the
expected sum over marks of the current queue size to power \(p\),
including the label being processed. For any function \(f\ge0\),
the expected contribution of one slot to this sum with weight \(f\)
in place of the power is
\[
          s_\ell\,\mathbb E[(H+U+t/d) f(1+H+U)].                 \tag{7}
\]
Here \(U\) counts new labels in the preceding slots of the block,
including also a fresh copy of the current slot for a geometric
slot only. For a Bernoulli slot this is immediate. For a geometric
slot sum over the possible \(r\) draws before the marked draw.
The probability of reaching that draw and marking is
\((w/(na))^r (d(H+U)+t)/(na)\) conditional on the earlier targets,
where \(U\) includes those \(r\) draws. Normalizing the geometric
weights gives (7).

With \(f=1\), the expected marks in a block lie between \(H C_j\)
and \((H+2) C_j\). Also \(S>0\) by the positive dummy weight of
an increasing slot. Write \(W=\mathbb E\sum H\), summing over
processed blocks. Thus \(S\ge 2Y W/(3n)\).

## Queue moments

Set \(V_l=\mathbb E\sum_{H\ge1}\binom{H-1}l\) over block starts.
Then \(W=V_0+V_1\) and
\[
             V_2\le3W/\varepsilon,\qquad
             V_3\le6W/\varepsilon^2.                             \tag{8}
\]
Indeed the next height is \(H'=(H+X-1)_+\), assigning height
zero at termination. For \(H\ge1\) and \(p\ge2\) the expected
change in \(\binom Hp\) is at most
\[
 -\varepsilon\binom{H-1}{p-1}
                 +\sum_{l=0}^{p-2}\binom{H-1}l
\]
by binomial expansion and (6). From \(H=0\) the expected change
is at most \(2\Pr(X\ge2)\). Stop the block at the second new
label if reached. Then \(H'\) is at most one plus the remaining
draw count, whose binomial moments are at most one.
The sum of these transition probabilities in expectation is at
most \(V_0\), since each gives a subsequent positive height.
Telescoping from zero back to zero for \(p=3,4\) proves (8).

For \(H\ge1\), (7) with \(f(x)=x^2\) is bounded by \(s_\ell\)
times
\[
 \mathbb E(1+H+U)^3\le H^3+6H^2+18H+26
       =51+43(H-1)+24\binom{H-1}2+6\binom{H-1}3 .
\]
For \(H=0\), (7) is at most 40 times the corresponding expected
mark count. Indeed \(\mathbb E(1+U)^2\le6\) and
\(\mathbb E[U(1+U)^2]\le40\,\mathbb E U\).
For the latter stop at the first new label. The remaining draw
count \(N'\) satisfies \(\mathbb E[(1+N')(2+N')^2]\le
4+8+15+13=40\).
Multiply by the probability of reaching that first label, which
is at most \(\mathbb E U\).
Summing and applying (6) and (8) gives
\[
 M_2\le40 S+\frac{2Y}n(51 W+24 V_2+6 V_3)
               \le517 S/\varepsilon^2,\qquad
 M_1\le23 S/\varepsilon                                           \tag{9}
\]
by Cauchy–Schwarz for the last bound.

## Counting later marks

After any mark at queue size \(a\), count the rest of the block
as the first of the remaining blocks. The queue size \(B\) at
each such start changes to \(B+X-1\), with \(X\) now counting
new labels from that start. Its expected change is at most
\(-\varepsilon\) and its square has expected change at most
\(-2\varepsilon B+3\). Summing up to termination shows that the
expected number of remaining blocks is at most \(a/\varepsilon\)
and their expected sum of starting sizes is at most
\((a^2+3a/\varepsilon)/(2\varepsilon)\).
These bounds are conditional on the history through the mark.
The expected mark count per remaining block is at most
\((B+1)2Y/n\le4BY/n\), by (7) also for the first partial block.

Count each pair at its earlier mark. By (9),
\[
 \mathbb E[J(J-1)]\le\frac{4Y}{n\varepsilon}
                    (M_2+3M_1/\varepsilon)
             \le\frac{2344Y}{n\varepsilon^3}S<S
\]
since \(2400(0.995)^3>2344\). All sums have finite moments by
the block bounds and the deterministic limit \(k\) on blocks.
This proves (5), hence (2) and the theorem.

The proof leaves the window \(n(1-Y)^3<2400Y\) for mixed
equal degrees below one, as well as the critical point itself.
The [supplementary checker](verify_multivariate_subcritical_exploration.py)
compares the path law to a separate queue calculation and checks
the numerical constants with rational arithmetic. Among 203 checks
through the second factorial moment of the mark count it includes
an obstruction outside (1). For shared rows \((15,18),(11,9)\),
\(n=3\) and \(k=4\), the strict reverse of (5) holds. Thus this
second moment estimate needs a range restriction. The theorem
does not depend on the sampled profiles.

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_subcritical_exploration.py
~~~
