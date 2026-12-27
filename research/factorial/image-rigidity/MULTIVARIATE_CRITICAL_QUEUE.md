# A uniform cutoff through directed curvature one

**Theorem.** For two distinct nonnegative integer exponent columns of
any finite length suppose the sole private row is \((1,0)\), up to
interchanging columns. Omit equal rows. On the shared rows let
\(d=|b-a|\) and \(Y=\sum d^2/b\). If \(Y\le1\) and \(n\ge10^{51}\),
the ordinary factorial moments at orders \(n,n+1\) have no common
projective zero over any characteristic-zero field.

The [logarithmic path theorem](MULTIVARIATE_LOG_MOMENT_PATHS.md)
covers unequal degrees without an order threshold. Assume henceforth
\(\sum(b-a)=1\). In particular \(d/b\le1/2\), including at \(Y=1\).
We use the exact finite queue law of
[the cubic bound](MULTIVARIATE_SUBCRITICAL_EXPLORATION.md).
The main difficulty is that at criticality a bound on pairs of marks
can lose too much. We compare the mean directly with the probability
of at least one mark. Two moment identities of the queue give an
upper bound on the mean. For the probability, paths without marks
can be counted by a branching process with a correction for the
finite supply of labels. We keep explicit errors. Only the final
one-variable comparison uses a finite certificate.

## Setup and scales

Write \(\eta=n^{-1/3}\le10^{-17}\).
Fix \(1\le k\le n+1\) and put \(x=(k-1)/n\). Let \(I\) be the
number processed, \(J\) the mark count and \(S=\mathbb E J\)
in (4) of the cubic bound. By (2)–(4) there it suffices to show
\[
                        S<2\Pr(J>0).                              \tag{1}
\]
The law and that reduction only require \(Y\le1\) and \(d/b\le1/2\).
Use
\[
 g(z)=\prod (a+(b-a)z)^{b-a},\quad
 \beta(z)=z g'(z)/g(z),\quad
 \delta=1-\beta(x).
\]
Thus \(\beta(1)=Y\). On \([0,1]\),
\[
 \beta'(z)=\sum\frac{d^2 a}{(a+(b-a)z)^2},\qquad
 Y/2\le\beta'\le2Y,\quad |\beta''|\le4Y,\quad
 0\le g'/g\le2Y .                                                 \tag{2}
\]
These follow termwise from \(d/b\le1/2\). The formula also shows
that on \([0,1+100\eta]\) the upper bounds can be relaxed to
\(3,6,3\) respectively.

Number blocks from \(r=0\). At block \(r\), given survival, the
draw count \(N\) is a sum of independent Bernoulli and geometric
counts as in the cubic bound. Its law lies stochastically between
the two laws with probability generating functions
\[
                   g(uz)/g(u),\qquad
              u=x-r/n,\quad x-r/n+1/n .                           \tag{3}
\]
Indeed replace each slot's \(t/d\) by zero or one.
The laws in (3) have mean \(\beta(u)\) and variance \(u\beta'(u)\).
In particular \(\mathbb E N\le1-\delta+3/n\).
If \(\delta\ge15\eta\), apply the block estimates (6)–(9) of
the cubic bound with \(\varepsilon=14\eta\). Those estimates need
only the mean bound \(1-\varepsilon\) and the displayed bounds
on \(C_j\), which still hold. The pair estimate gives
\(\mathbb E[J(J-1)]\le2344Y S/14^3<S\). This proves (1).

Suppose now \(\delta<15\eta\). Then \(Y\ge1-15\eta\),
\(x\ge1-40\eta\) by (2). Define
\[
 \sigma^2=x\beta'(x),\quad q=(\sigma^2)^{1/3},\quad
 h=q\eta^2,\quad D=q^2\eta,\quad v=\delta/D,\quad t_r=rh .
\]
We have \(0.49\le\sigma^2\le2,\ 0.78<q<1.27,\ 0\le v\le32\).
Useful identities are \(Dh=\sigma^2/n\), \(D^2=\sigma^2 h\)
and \(nh=q/\eta\).

## A branching process estimate

Let \(\tau_u\) be the time to empty a queue started with one label
when each label independently contributes offspring with the law in
(3). Allow infinite time. For \(i\ge1\),
\[
 \Pr(\tau_u=i)=\frac1i[z^{i-1}](g(uz)/g(u))^i .                    \tag{4}
\]
Indeed on total offspring \(i-1\), exactly one cyclic starting
position of the increments (offspring minus one) keeps all proper
partial sums nonnegative. It follows the first occurrence of the
minimum among the sums at times \(0,\ldots,i-1\).
This gives (4) by cyclic invariance.

Here are the bounds we need, with \(p_r=\Pr(I>r)\):
\[
 \begin{split}
 \Pr(\tau_x=i)&\le 5 i^{-3/2}\quad(i\ge1),\\
 p_r &\le 10/\sqrt r+10^5/n\quad(r\ge1),\\
 p_r &\le 0.81/(\sigma\sqrt r)+10^5/n\quad(r\ge10^{18}),\\
 \Pr(\tau_x=i)&\ge
 \frac{0.396}{\sigma i^{3/2}}\exp(-0.501v^2 hi)
                                      \quad(i\ge10^{18}).         \tag{5}
 \end{split}
\]

For details, couple \(I\le\tau_{x+1/n}\) by (3), since only draws of
new labels increase the queue. For \(x\le u\le x+50\eta\) let \(B\)
have the offspring law at \(u\). Its variance \(V\) differs from
\(\sigma^2\) by at most \(600\eta\), by (2). Its mean differs from
one by at most \(200\eta\). The binomial moment bound in the cubic
proof gives \(\mathbb E\binom Bl\le(\mathbb E B)^l\).
In particular \(\mathbb E B^4<76\),
\(\mathbb E|B-\mathbb EB|^3<27\), and
\(\Pr(B\ge2)>10^{-3}\) by Cauchy–Schwarz applied to \(B(B-1)\).
If the survival probability forever is \(s\), independence gives
\[
 1-s=\mathbb E(1-s)^B\ge1-s\mathbb E B+s^2\Pr(B\ge2).
\]
Thus \(\tau_x\) is finite almost surely, and the survival probability
at \(x+1/n\) is at most \(10^5/n\).

For \(|\theta|\le\pi\) the centered characteristic function
\(\phi\) of \(B\) satisfies \(|\phi(\theta)|\le e^{-0.01\theta^2}\).
Indeed for a slot of variance \(w\) the squared modulus is
\(1-2w(1-\cos\theta)\) or \((1+2w(1-\cos\theta))^{-1}\).
Geometric means are at most \(0.51\), so the latter denominator
is at most five. Use \(\log(1+y)\ge y/(1+y)\) and
\(1-\cos\theta\ge2\theta^2/\pi^2\), then sum over slots.
Integrating the modulus to power \(i\) gives a point probability
at most \(5/\sqrt i\) for the sum of \(i\) copies.
For \(i\ge10^{18}\) the stronger upper bound
\(0.404/(\sigma\sqrt i)\) holds, and at mean one the point \(i-1\)
has probability at least \(0.396/(\sigma\sqrt i)\).
To see this use Fourier inversion with \(z=\theta\sqrt i\).
The integral beyond \(|z|=50\) before division by \(2\pi\) is
bounded by \(2e^{-25}\) using the preceding Gaussian bound.
On the remaining interval Taylor expansion gives
\[
    |\log\phi(\theta)+V\theta^2/2|\le 10|\theta|^3 .
\]
Indeed the error before taking the logarithm is at most
\(27|\theta|^3/6\) and \(|\phi-1|\le2\theta^2\).
Thus the exponent error relative to \(-\sigma^2 z^2/2\) is below
\(0.0013\), including the phase \(e^{i\theta}\) at mean one for the
lower bound. The Gaussian integral divided by \(2\pi\) is
\(1/(\sigma\sqrt{2\pi})\). This proves both estimates.

Use (4) and \(\sum_{i>r} i^{-3/2}\le2/\sqrt r\) for the upper
bounds in (5). For the lower bound choose \(y\in[x,x+50\eta]\)
with \(\beta(y)=1\), possible by (2) and the bound on \(\delta\).
The point probability at \(x\) is that at \(y\) times
\[
 \frac yx\exp\left(-i\int_x^y\frac{1-\beta(z)}z\,dz\right).
\]
The integral is at most \(0.501\delta^2/\sigma^2\) by changing
variables to \(\beta(z)\) and using \(z\beta'(z)\ge\sigma^2-600\eta\).
This completes (5).

## Paths without a mark

At \(Y\le1\) and for the present \(x\), comparison with (4) gives
\[
 \Pr(I=i,J=0)=\Pr(\tau_x=i)\,W_i,\qquad
 W_i=\frac{\prod_{r=1}^{i-1}(1-(r-1)/(nx))}
             {\prod_{r=0}^{i-1}(G_n(k-1-r)/(n g(x)))}              \tag{6}
\]
for \(1\le i\le k\). Set \(W_i=0\) thereafter.
Here \(G_n\) is the factorial recurrence of the path theorem.
Indeed the leading coefficient of \(K_i(u)/u\) at infinity is
\([z^{i-1}]g(z)^i/i\). In the path formula discard all marks,
leaving \(i\) blocks with heights increasing by the chosen degrees
of \(g\) and \(i-1\) intervening unit drops. The same cyclic count
as in (4) applies. Substitute this coefficient in the queue law (4)
of the cubic bound and use the factorial recurrence to obtain (6).

We have \(G_n(k-1-r)/n\ge g(x-r/n)\) by the slot formulas.
Matching each numerator factor with the denominator at \(r-1\)
gives
\[
  \log W_i\le 3i/n-
    \sum_{r=1}^{i-1}\int_{x-(r-1)/n}^{x}\frac{1-\beta(z)}z\,dz .
                                                                    \tag{7}
\]
The single unmatched denominator costs at most \(3i/n\) by (2).
For \(10^{18}\le i\le10^4/h\), each integral with interval
length \(s\) is at least \(\delta s+0.9999\sigma^2 s^2/2\),
by (2) since \(s\le2\cdot10^4\eta\). Summing the first two
powers of \(0,\ldots,i-2\) shows
\[
 \log W_i\le 3i/n-0.998\big(v(hi)^2/2+(hi)^3/6\big).              \tag{8}
\]
For \(i>10^4/h\) the integrals already included at
\(\lfloor10^4/h\rfloor\) exceed \(10^9\), whereas \(3i/n\le4\)
whenever \(W_i>0\). Thus \(W_i\le1\) there.

Use the mesh \(z_l=10^{-4}(1.01)^l\), taking all intervals with
\(z_{l+1}\le100\). On a parameter cell \(L\le v\le R\) put
\[
 F(L,R)=0.79\sum_l e^{-0.501 R^2 z_{l+1}^2}
   \big(1-e^{-0.998(L z_l^4/2+z_l^6/6)}\big)
                   (1/z_l-1/z_{l+1}).
\]
It follows from (5)–(8) that
\[
                      nh\Pr(J>0)\ge F(L,R)-10^{-6}.               \tag{9}
\]
Indeed \(1-\mathbb E W_{\tau_x}=\Pr(J>0)\). For \(i\le10^4/h\)
the cost of dropping \(3i/n\) in (7) or (8) after multiplication
by \(nh\) is at most
\(4h\sum_{i\le10^4/h}5/\sqrt i\le4000\sqrt h\).
Use (8) on \(z_l^2\le hi<z_{l+1}^2\), where \(i\ge10^{18}\).
On such an interval the sum of \(i^{-3/2}\) is at least
\(1.999\sqrt h(1/z_l-1/z_{l+1})\) by integration, losing at
most the first unit of length since \(z_l^2/h>10^{24}\).
Finally \(nh\sqrt h=\sigma\).

## Two moment identities for the active queue

Let \(a_r\) be the expected queue size before block \(r\), set to
zero after stopping. Let \(R_r\) be the expected mark count in that
block, again including the probability of reaching it. Write
\(D_r=1-\mathbb E N\) using the draw law conditional on reaching it.
All sums below run from zero to \(k-1\), unless restricted.
Since each draw either adds a label or marks,
\[
 a_r-a_{r+1}=D_r p_r+R_r,\qquad
 \sum D_r p_r=1-S,\qquad
 D_r\ge r/(4n)-3/n.                                               \tag{10}
\]
The lower bound follows from (2) and (3). Thus \(a_r\le2\),
\(\sum r p_r\le5n\), \(\sum p_r\le10\sqrt n\) and \(S\le2\).
Indeed first use \(\sum p_r\le n+1\) to obtain
\(\sum r p_r\le17n\), split the sum of \(p_r\) at \(5\sqrt n\),
then use (10) again.

If \(X\) labels are added, the queue size \(B\) changes to
\(B+X-1\). Given the state, \(\mathbb E(X-1)\le-D_r\).
Since \(0\le X\le N\),
\((X-1)^2\le(N-1)^2+(N-X)\).
Consequently
\[
 2\sum D_r a_r\le1+\sum p_r \mathbb E(N-1)^2+S
                         \le \sigma^2\sum p_r+10^4 .              \tag{11}
\]
For the last estimate the variance of the slot sum is at most
\(\sigma^2+30(r+1)/n\). Indeed the slot means differ from their
values at \(x\) in summed absolute value by at most \(3(r+1)/n\)
by monotonicity and (2)–(3), and their variances are the mean
plus or minus its square. Also
\(D_r^2\le 2\delta^2+18((r+1)/n)^2\). Use (10) to sum these
errors. In particular \(\sum r a_r\le100 n^{3/2}\).

The bound on expected marks per block in (7) of the cubic proof
uses only the upper bound on the mean of draws in that block.
Here \(\mathbb E N\le1+3/n\), so
\(R_r\le C_{k-1-r}(a_r+(1+3/n)p_r)\).
The slot denominators give
\(n C_{k-1-r}\le1+100\eta+2r/n\) using \(d/b\le1/2\),
\(1-x\le40\eta\) and \(Y\le1\). Hence
\[
                  nS\le(1+100\eta)\sum a_r+250\sqrt n.            \tag{12}
\]

## Bounding the area

Take constants \(0.015\le A\le1,\ 0\le B\le1\), and define
\[
 U_r=(r+1)h-B-\frac{2Ah}D\sum_{j=0}^r D_j,\qquad
 U(t)=t-B-A(t^2+2vt),\qquad f(t)=A+(v+t)U(t).
\]
Subtract the left side of (11) times \(Ah/D\) from \(h\sum a_r\)
and telescope the remaining weighted sum by (10).
Since \(h\sigma^2/D=D\), we obtain
\[
 h\sum a_r\le B+10^4 h/D+
       \sum (AD+U_r D_r)p_r+\sum U_r R_r .                       \tag{13}
\]
For \(t_r\le100\), (2) and (3) give
\[
 |D_r-D(v+t_r)|\le 10^4\eta\,D t_r+3/n,\qquad
 |U_r-U(t_r)|\le10^9\eta.                                       \tag{14}
\]
Indeed \(Dt_r=\sigma^2 r/n\) and the difference between
\(\beta'(z)\) and \(\sigma^2\) for \(x-r/n\le z\le x\)
is at most \(6r/n+120\eta\). Sum the first estimate and use
\(h\sum_{j=0}^r t_j=t_r(t_r+h)/2\) for the second.
Beyond \(t_r=100\) the coefficient \(AD+U_rD_r\) is negative.
At the last index below 100, \(U_r<-40\) and \(D_r>99D\),
and thereafter \(D_r\) is nondecreasing and \(U_r\) decreasing.

By (10), \(\sum |D_r|p_r\le2\), and by (14),
\(\sum_{t_r\le100}D t_r p_r\le3\).
Since \(|U(t)|\le 2\cdot10^4\) there, replacing
\(AD+U_rD_r\) by \(D f(t_r)\) on that interval costs less than
\(10^{-6}\) in (13). Also \(\sum U_rR_r\le101 S\). Combining
(12) and (13) and absorbing this term gives, whenever the positive
part sum on the right is at most 10,
\[
              nh S\le B+D\sum f(t_r)_+p_r+10^{-5}.               \tag{15}
\]
In detail, substitute \(h\sum a_r\) from (13) into (12) times
\(h\). The multiplier of \(nh S\) to absorb is at most
\(102/(nh)\), and \(250h\sqrt n\le 1.1\cdot10^{-6}\).

Choose \(A,B\) as follows.
* For \(0.4\le v\le1\) take \(B=1/(v^2+2\sqrt v)\), \(A=v B\).
  The polynomial \(f(t)\) is \(t\) times a quadratic with negative
  leading coefficient and discriminant zero.
* For \(1\le v\le32\) take \(B=v/(1+2v^3)\), \(A=v B\).
  Now \(f(t)=t^2(1-3Av-At)\le0\).
* For \(0\le v\le0.4\) take \(A=0.3,\ B=1-v+0.3v^2\). Then
  \(f(t)=F_0(t+v)\) with
  \(F_0(w)=(1-w)(0.3(1+w^2)-0.7w)\).
  Its positive part vanishes for \(t\ge4\), is at most one
  and is Lipschitz with constant 40 on \([0,4]\).

In the last case (5) gives
\[
 D\sum f(t_r)_+p_r
       \le 1.62\int_0^2 F_0(y^2+v)_+\,dy+10^{-5}.                 \tag{16}
\]
The indices \(r<10^{18}\) cost at most
\(D(1+20\cdot10^9+10^{23}/n)<10^{-6}\).
The survival term \(10^5/n\) for the remaining indices costs
at most \(5\cdot10^5D/(nh)<10^{-6}\).
For the rest use \(D/\sigma=\sqrt h\) and integrate
\(f(t)_+/\sqrt t\) on each interval \([(r-1)h,rh]\).
Replacing \(f(rh)_+\) by \(f(t)_+\) costs at most \(40h\)
times the integral of \(t^{-1/2}\), and \(y=\sqrt t\) gives (16).
This also verifies the size condition in (15).

## Finite comparison

Partition \([0,0.4]\) at multiples of \(0.01\), \([0.4,1]\)
at multiples of \(0.02\), and cover \([1,32]\) by successive
intervals starting at one with ratio \(26/25\). In each cell
\([L,R]\) use its own formula above and set \(G(L,R)=B(L)\),
since \(B\) is decreasing. In the first range add to \(G\)
the rectangular upper sum for the integral including the factor
1.62 in (16), over 2000 equal intervals in \(y\), allowing all
\(v\in[L,R]\).

The [real-ball certificate](verify_multivariate_critical_queue.py)
checks on all 159 cells with 1388 mesh intervals in (9) that
\[
                        2 F(L,R)-G(L,R)>0.0002 .
\]
It uses rational endpoints and 96-bit Arb arithmetic. In the first
range it takes an upper endpoint for the polynomial on each
rectangle before taking its positive part. An inconclusive lower
bound fails the check. By (9), (15) and (16) the total error to
allow is at most \(2\cdot10^{-6}+2\cdot10^{-5}\).
This proves (1), including \(Y=1\), and completes the proof.

Run with CPython 3.12 and python-flint 0.9.0.

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_critical_queue.py
~~~

This argument leaves finite orders for mixed equal degrees through
curvature one. It uses log concavity at the final division step,
so the range \(Y>1\) needs further work.
