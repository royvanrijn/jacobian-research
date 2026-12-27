# All factorial windows from separation of balanced columns

Let \(a_1,\ldots,a_s\) be nonnegative integer exponent columns in
any finite dimension, \(s\ge2\). Assume each has the **same multiset
of positive entries** and their sets of positive coordinates are
pairwise distinct. Put
\[
 S_{ij}=\sum_{\nu:\max(a_{\nu i},a_{\nu j})>0}
    \frac{(a_{\nu i}-a_{\nu j})^2}{\max(a_{\nu i},a_{\nu j})},
 \qquad G=\min_{i\ne j} S_{ij}.
\]

**Theorem.** If
\[
                         G\ge8192 s^2\log(64s),                  \tag{1}
\]
then Strong Factorial holds at **every positive start** for these
columns. Precisely, over any characteristic-zero field let
\(F=\sum c_i X^{a_i}\ne0\) have \(r\) nonzero terms. Write
\(\Lambda(X^a)=\prod_\nu a_\nu!\). For every integer \(n\ge1\),
some \(\Lambda(F^m)\ne0\) for \(n\le m<n+r\).

The distance in (1) may be supplied entirely by differences on
rows positive at every column. For example, take \(s\ge3\),
use an \(s\)-row block of ones except for zeros on the diagonal,
and stack another \(s\)-row block of ones except for \(M\) on
the diagonal. There are no private rows. Each label has just
one unit outside any other label's support. Here
\(G=2+2(M-1)^2/M\), so
\(M\ge 1+4096s^2\log(64s)\) suffices. More generally one may
start with **any** balanced list with distinct positive sets and
append this second block with \(M\ge2+4096s^2\log(64s)\).

The [separating row theorem](SFC_SEPARATING_ROW_AMPLIFICATION.md)
uses separating layers or a lower bound on positive entries.
A single missing unit need not give any decay in the order after
the multinomial coefficient is included. We use its exact power
of the order on a complex disk. This preserves a small error
even in differences of high order. For fixed weights
[Montgomery and Vaughan, Theorem K.3](https://personal.science.psu.edu/rcv4/571s25/Vol3.pdf)
give a window bound using partial sums after ordering by modulus.
Here we use the [varying-weight bound](SFC_HOMOGENEOUS_DISTINCT_VARIABLE_SETS.md#an-estimate-for-varying-weights)
to absorb errors that depend on the moment order.

## Real suppression

Embed the finitely generated coefficient field in \(\mathbb C\),
keep only the active labels and assume \(r\ge2\). All hypotheses
persist with the original \(s\). Normalize \(\max|c_i|=1\).
Divide each moment by the common pure factorial
\(H_m=\prod_\nu(ma_{\nu i})!\). At counts \(k\) of sum \(m\),
let \(i\) maximize \(k_i\), and set \(h=m-k_i\). The term
after division is \(c^k C(k)R(k)\) with
\[
 C(k)=\frac{m!}{\prod_j k_j!},\qquad
 R(k)=\frac{\prod_\nu(\sum_j k_j a_{\nu j})!}
              {\prod_j H_m^{k_j/m}} .
\]
We use the row factors in \(R\) as in the
[mixed coefficient comparison](SFC_MIXED_COEFFICIENT_DECAY.md).
In particular its denominator in each row is the weighted
geometric mean of the pure factorials in that row.

In one row write \(a_j\) for its entries, \(p_j=k_j/m\),
and \(y=\sum p_j a_j\). Write \(J_m\) for minus the logarithm
of this row's ratio. This is the Jensen gap of
\(f(x)=\log\Gamma(1+mx)\). We claim
\[
 J_m\ge\frac{m}{16}\sum_{j<l}p_jp_l
                  \frac{(a_j-a_l)^2}{\max(a_j,a_l)} ,            \tag{2}
\]
omitting zero denominators. If \(y=0\) both sides vanish.
Otherwise \(my\ge1\). On the segment from \(y\) to \(a_j\)
the Gamma product gives
\(f''(x)\ge m^2/(1+m x)\ge m/(2\max(y,a_j))\)
by integral comparison as in (13) of the mixed proof.
Subtract the tangent at \(y\), sum and use
\[
 \frac{(a_j-y)^2}{\max(a_j,y)}\ge(\sqrt{a_j}-\sqrt y)^2 .
\]
The mean square on the right is at least the variance of
\(\sqrt{a_j}\). Its pair formula gives (2) since
\((\sqrt{a_j}+\sqrt{a_l})^2\le4\max(a_j,a_l)\).
Now \(\sum_{j<l}p_jp_l=(1-\sum p_j^2)/2\ge h/(2m)\). Hence
\[
                             R(k)\le e^{-Gh/32}.                 \tag{3}
\]

## A disk estimate retaining the missing unit

Fix \(1\le h\le n/16\) and fixed counts \(k_j,\ j\ne i\),
of sum \(h\). Set \(k_i=t-h\) for \(|t-n|\le n/100\).
Continue \(R(t)\) row by row with \(t\) in place of \(m\)
and logs real on the positive axis. Write \(J_t\) for the
continued loss in one row. We will prove
\[
                        |R(t)|\le e^{-Gh/64+2h}(h/n)^h .         \tag{4}
\]

On rows with \(a_i>0\), (4) of the mixed comparison gives
\(\Re J_t\ge(4/5)J_n\). In (2) at \(n\), keep the pairs
involving \(i\). As \(p_i\ge15/16\), these rows each give
\[
                 \Re J_t\ge\frac1{64}\sum_{j\ne i} k_j
                          \frac{(a_i-a_j)^2}{\max(a_i,a_j)}.
\]

For \(a_i=0\) set \(u=\sum_{j\ne i}k_j a_j\).
If \(u=0\) the row is trivial. Otherwise
\[
 J_t=\sum_{j\ne i}\frac{k_j}t\log\Gamma(1+t a_j)-\log u!,
 \qquad J_n\ge u(\log(n/h)-1).
\]
Indeed \(\log l!\ge l\log l-l\) on the pure terms,
\(\log u!\le u\log u\), and
\(\sum_{j\ne i}k_j a_j\log a_j\ge u\log(u/h)\)
by convexity with the usual zero convention.
For \(g(w)=\log\Gamma(1+w)\), \(\Re w>0\),
\[
 \left|\left(\frac{g(w)}w\right)'\right|
  =\left|\int_0^1 v g''(vw)\,dv\right|
  \le\int_0^1 v\sum_{l\ge1}(l+v\Re w)^{-2}dv
  \le\frac1{\Re w}.
\]
This follows from \(g(0)=0\), the
[Gamma product](https://dlmf.nist.gov/5.8.E2) and integral
comparison. It gives \(|J_t-J_n|\le u/99\) on the disk.
Therefore
\[
       \Re J_t\ge u/64+u(\log(n/h)-2).
\]
The first term is exactly the required row distance with
factor \(1/64\). The last parenthesis is positive. Across
these zero rows \(\sum u\ge h\), since distinct positive
sets of the same size are incomparable and entries are
integers. Summing the two row estimates proves (4).

## All orders

Set \(B=32 s^2\log(64s)\), so \(G\ge256B\). Use (1)–(2)
of the varying-weight bound with constant weights one,
\[
           A=((32s)^{-s}/4)^s,\qquad \epsilon=A/(2^{s+2}s).
\]
It gives a lower bound \(2^{-s} A n^{1-r}\) for the largest
modulus in the window of
\(\sum_i c_i^m(1+e_i(m))\) if
\(n^l|\Delta^l e_i(n)|\le\epsilon\) for \(0\le l<r\).
For later use,
\[
         2^{-s} A n^{1-r}\ge e^{-Bn/8},\qquad
                   (200s)^s e^{-2B}\le\epsilon .                \tag{5}
\]
Indeed \(-\log(2^{-s}A)=s^2\log(32s)+s\log8\le B/16\),
\((r-1)\log n\le sn\le Bn/16\), and
\(\log(4s)+s\log(200s)\le B/2\).

If \(n<200s\), use the varying-weight bound with no errors.
At each \(m\) the mixed terms have total modulus at most
\(s^{201s}e^{-8B}\) by (3), the multinomial theorem and
\(h\ge1\). This is at most \(e^{-4B}\) since
\(201s\log s\le4B\) for \(s\ge2\). For this range we use
the sharper comparison
\[
            -\log(2^{-s} A n^{1-r})
                    \le B/16+s\log(200s)< B .
\]
Thus a mixed sum cannot cancel the whole pure window.

Take \(n\ge200s\). Keep every pure term. For each label with
\(|c_i|\ge e^{-B}\) include as an error \(e_i(t)\) the sum,
over \(1\le h\le n/16\) centered at \(i\), of
\[
          \frac{t^{\underline h}}{\prod_{j\ne i} k_j!}\,
                R(t)\prod_{j\ne i}(c_j/c_i)^{k_j}.
\]
The underline denotes the falling factorial. Other labels have
\(e_i=0\). At the integer orders this is the exact relative
contribution by equality of the pure factorials. On the disk
in (4), \(|t^{\underline h}|\le(2n)^h\). Sum first over
counts of total \(h\) using
\(\sum(\prod_{j\ne i}k_j!)^{-1}=(r-1)^h/h!\).
By (4) and \(h!\ge(h/e)^h\) the resulting absolute bound is
\[
                  (2e^3s\,e^{B-G/64})^h .
\]
As \(4e^3s\le e^B\), summing over \(h\) gives
\(\sup|e_i(t)|\le e^{-2B}\). Each circle of radius \(n/200\)
about a point of the real window lies in the disk. Cauchy
estimates and integration of the derivatives over unit cubes
give
\[
          n^l|\Delta^l e_i(n)|\le l!\,200^l e^{-2B}
                                     \le\epsilon\quad(l<r)
\]
by (5). The varying-weight bound applies.

For \(h>n/16\), (3) bounds the mixed ratio by \(e^{-Bn/2}\).
For smaller positive \(h\) about an omitted label,
\(|c_i|^{m-h}\le e^{-15Bn/16}\), and \(R(k)\le1\).
Thus the omitted sum at each order has modulus at most
\[
                   s^{2n}e^{-Bn/2}<e^{-Bn/8}.
\]
By (5) some normalized moment is nonzero. This proves the theorem.

## Checks and limitations

The [supplementary checker](verify_sfc_balanced_column_separation.py)
tests exact factorial estimates for individual rows and mixed
coefficients, the two-block example and the combinatorial sums in
the proof. The all-order argument is independent of the samples.

~~~sh
python3 research/factorial/image-rigidity/verify_sfc_balanced_column_separation.py
~~~

There is no bound here on the number of rows or on the largest
entry. The numerical separation in (1) is sufficient. The
argument uses both the common positive list for equality of the
pure factorials and the different positive sets for the factor
\((h/n)^h\) in (4).
