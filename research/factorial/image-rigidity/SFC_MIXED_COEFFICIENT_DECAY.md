# Eventual support-size windows from decay of mixed coefficients

Let \(a_1,\ldots,a_s\) be distinct nonnegative integer exponent
columns in any finite dimension, \(s\ge2\). Write
\(\Lambda(X^a)=\prod_\nu a_\nu!\). For \(|k|=m\ge1\) set
\[
 C(k)=\frac{m!}{\prod k_i!},\quad
 H_i(m)=\prod_\nu(ma_{\nu i})!,\quad
 R(k)=\frac{\prod_\nu(\sum_i k_i a_{\nu i})!}
                     {\prod_i H_i(m)^{k_i/m}}.
\]
We use positive real powers here. The pure terms have \(R=1\).

**Theorem.** Suppose for some \(B\ge1,\ \epsilon>0\) that
\[
                    R(k)\le B\,C(k)^{-1-\epsilon}                \tag{1}
\]
at all compositions. For every sufficiently large \(n\), every
nonzero \(F=\sum c_i X^{a_i}\) has a nonzero ordinary factorial
moment in orders \(n,\ldots,n+r-1\), where \(r\) is the number
of nonzero coefficients. This holds in characteristic zero.
The threshold is independent of the coefficients. Total degrees
and the numbers of positive entries may differ.

In particular it suffices that each column has **private degree
at least two**, meaning that its entries on rows zero in all
other columns sum to at least two. There is no condition on
the remaining rows. Another sufficient condition is the strict
entropy inequality and the boundary condition (3) below, which
allow a matrix with no private rows.

There is also a uniform version. Put
\[
 d_i=\sum_\nu a_{\nu i},\quad t_i=\#\{\nu:a_{\nu i}>0\},\quad
 U_i=\prod_{a_{\nu i}>0}\sqrt{a_{\nu i}}.
\]
For each pair cancel common entries with multiplicity in their
two lists of positive entries. The threshold may be chosen
using only \(s,B,\epsilon\) and upper bounds on
\[
 |d_i-d_j|,\qquad |t_i-t_j|,\qquad U_i/U_j,\qquad
 \sum_{a\ {\rm left\ in\ either\ list}}1/a                     \tag{2}
\]
for all ordered pairs. In particular with identical multisets of
positive entries and private degrees at least two the threshold
depends **only on \(s\)**. In that case \(n\ge(64s)^{8s^2}\)
suffices. The general existence argument gives no numerical
threshold.

The [second theorem](#one-private-variable-per-term) treats a
single private variable in each term with distinct core monomials,
under a condition on repeated degrees and the overlap of their
cores. It includes all fixed homogeneous lists of up to four
distinct cores with those private variables.

### Why use differences of the mixed terms?

[Montgomery and Vaughan, Appendix K, Theorem K.3](https://personal.science.psu.edu/rcv4/571s25/Vol3.pdf)
give a lower bound for a window of fixed-weight power sums in
terms of partial sums of the weights after ordering the bases
by modulus. The [balanced amplification theorem](SFC_BALANCED_PRIVATE_AMPLIFICATION.md)
uses this to give **every** start at private exponent \(6s\)
or larger. With only two private units the first mixed terms
can be of order \(1/n\), larger than the guaranteed power sum.
Here we keep finitely many layers of terms next to each pure
power and control their order differences even as rows vary.
The remaining terms are negligible. This gives a late-window
theorem on the original support, without dilating the exponents.

We adapt the [varying-weight comparison](SFC_HOMOGENEOUS_DISTINCT_VARIABLE_SETS.md),
the [relative cluster argument](SFC_HOMOGENEOUS_MIXED_ACTIVE_SADDLE_WINDOWS.md)
and [group interpolation](SFC_MIXED_DEGREE_INCOMPARABLE_COORDINATES.md).
The role of the order-dependent weights will be played directly
by factorial coefficients. The new estimate is a positive integral
representation of their logarithmic loss on each layer.

## Checking the hypothesis

Each row contributes a factor at most one to \(R\) by log convexity
of factorials. On a private row with exponent \(a\) at \(i\), one has
\[
       (ak_i)!/(am)!^{k_i/m}\le (k_i!/m!^{k_i/m})^a .
\]
Indeed \((al)!/(l!)^a\) starts at one and has increasing consecutive
ratios \(\prod_{j=1}^a(a-(a-j)/(l+1))\). Also \(k_i!/(m!)^{k_i/m}\le1\) by log convexity. Taking two units per column proves (1) with
\(B=1,\epsilon=1\). More generally the counting argument (3)–(5)
of [separating layers](SFC_SEPARATING_ROW_AMPLIFICATION.md)
gives \(R\le C^{-W}\) at every fractional separating weight \(W\).
Only the layers themselves need common pure weights for that
argument. The arbitrary remaining rows contribute factors at
most one. Thus **any** \(W>1\) suffices here.

For a fixed matrix another criterion uses \(p_i\ge0,\ \sum p_i=1\).
Write \(\phi(x)=x\log x,\ \phi(0)=0,\ H(p)=-\sum_i\phi(p_i)\),
and
\[
 J(p)=\sum_\nu\left(\sum_i p_i\phi(a_{\nu i})
                           -\phi(\sum_i p_i a_{\nu i})\right).
\]
It suffices that
\[
 J(p)>H(p)\ \text{off the vertices},\qquad
 \sum_{\nu:a_{\nu i}=0}a_{\nu j}\ge2\quad(i\ne j).                \tag{3}
\]
Indeed if \(p_i=1-x\) with \(x\to0\), the zero rows of column
\(i\) contribute at least \(2x\log(1/x)-O(x)\), uniformly in
the distribution of the remaining mass. The other contributions
are nonnegative and \(H(p)=x\log(1/x)+O(x)\). By compactness
\(J\ge(1+2\epsilon)H\) for some \(\epsilon>0\).

Set \(p=k/m,\ h=m-\max k_i\) and choose a maximizing \(i\).
Stirling's formula gives
\[
              \log R(k)\le -mJ(p)+O(1+\log(1+h)).
\]
To see the uniformity in \(h\) use
\(\log l!=\phi(l)-l+\tfrac12\log(1+l)+O(1)\).
Where \(a_{\nu i}=0\) the mixed row argument is \(O(h)\).
Where it is positive the excess logarithm is at most
\(O(1)+(h/m)\log(1+m)\le O(1)+\log(1+h)\).
Since \(\log C(k)\le mH(p)\) by the multinomial theorem and
\(mH(p)\ge h\log(s/(s-1))\) for \(h>0\), the remaining
\(\epsilon mH(p)\) absorbs the error up to a constant. This
proves (1). For example take three columns, each having exponent
three on two of three rows and zero on the third, in cyclic order.
Here \(J=-3\sum_i\phi(1-p_i)\ge3H(p)/2\).
Indeed any two of the three indicator variables determine the
label, so their two binary entropies sum to at least \(H(p)\)
by subadditivity. Sum over pairs. The missing mass in (3) is
three. Additional arbitrary rows preserve (3), including rows
making the degrees unequal.

## A holomorphic estimate uniform in the rows

Choose one index \(i\), keep the other \(k_j\) fixed with sum
\(h\), and set \(k_i=t-h\). Use \(\Gamma(1+z)\) for factorials
and logarithms real on the positive ray to define \(R(t)\) on
this layer. Write \(J_t=-\log R(t)\). For \(n\ge2h,\ n\ge1\)
and \(0<\delta\le1/100\),
\[
 \left|J_t-J_n\right|\le 20\delta J_n
                  \qquad (|t-n|\le\delta n).                    \tag{4}
\]
In particular a large number of rows does not multiply the
relative error.

For a single row write \(a_j\) for its entries, \(w_j=k_j/t\),
\(u_j=l+ta_j,\ \bar u=l+\sum_j k_j a_j\). By the
[Gamma product, DLMF 5.8.2](https://dlmf.nist.gov/5.8.E2)
and the Gamma recurrence, the row contributes
\[
 \begin{split}
 \sum_{l\ge1}\left(\log\bar u-\sum_jw_j\log u_j\right)
 &=\sum_{l\ge1}\int_0^\infty
     \left(\sum_j\frac{w_j}{x+u_j}-\frac1{x+\bar u}\right)\,dx\\
 &=\sum_{l\ge1}\int_0^\infty
    \sum_{j<b}\frac{k_j k_b(a_j-a_b)^2}
      {(x+u_j)(x+u_b)(x+\bar u)}\,dx .                          \tag{5}
 \end{split}
\]
The linear terms cancel. The second equality follows by pairing
the two cross terms after multiplication by \(x+\bar u\).
At \(n\) all integrands are nonnegative. On the disk each
denominator factor changes by relative modulus at most
\(2\delta\), since \(n-h\ge n/2\), and the numerator involves at
most one varying \(k_i\), with the same bound. Identically zero
terms can be discarded. Thus each ratio of integrands differs
from one by at most
\((1+2\delta)/(1-2\delta)^3-1<20\delta\), by geometric
expansion. This proves normal convergence and (4).

Take \(0<\delta\le1/100\) so small that
\((1-20\delta)(1+\epsilon)\ge1+\epsilon/2\).
For any fixed \(h>0\), uniformly on this disk, (1) and (4) give
\[
 |C(t)R(t)|=O_h(n^{-h\epsilon/2}),\qquad
 C(t)=\frac{t(t-1)\cdots(t-h+1)}{\prod_{j\ne i} k_j!}.            \tag{6}
\]
Indeed \(C(n)\ge\binom nh\) and \(C(t)=O_h(n^h)\).
For \(h=0\) the product is one.

## The finite expansion across a window

Work over \(\mathbb C\), delete inactive columns and retain
\(r\ge2\). All hypotheses persist. Put
\[
 d_*=\min_i d_i,\quad t_*=\min_i t_i,\quad
 D_i=d_i-d_*,\quad \lambda_i=(t_i-t_*)/2,\quad
 L_i=\prod_{a_{\nu i}>0}a_{\nu i}^{a_{\nu i}} .
\]
Choose an anchor column \(b\) with \(t_b=t_*\), and divide the
order-\(m\) moment by the positive scalar
\[
             H_b(m)L_b^{-m}(m/e)^{-D_b m}.
\]
After this division the pure factorials are
\[
 L_i^m (m/e)^{m D_i} A_i^0(m),\qquad
 A_i^0(t)=K_i t^{\lambda_i}\exp(E_i(t)),\qquad
 K_i=(2\pi)^{\lambda_i}U_i/U_b .
\]
Here \(E_i(t)=O(1/n)\) on the disk of (4), uniformly by (2).
Indeed subtract the two log Stirling expansions after cancelling
matching entries. Each remaining error is \(O(1/(n a))\) for
an entry \(a>0\), by [DLMF 5.11.1](https://dlmf.nist.gov/5.11.E1)
on a fixed sector about the positive ray. In particular all \(K_i\)
are bounded above and away from zero.

Put \(q_i=c_i L_i(n/e)^{D_i}\), scaling the coefficients so that
\(\max|q_i|=1\). These bases may depend on the window. Write
\[
 v_i=e^{D_i}q_i,\qquad
 \sigma_D(\ell)=\exp\{D((n+\ell)\log(1+\ell/n)-\ell)\}.
\]
For \(0\le\ell<r\) we have \(\sigma_D(\ell)=1+O(1/n)\).
Keep labels \(i\) with \(|q_i|\ge9/10\). For any fixed \(M\)
the scaled moment at \(m=n+\ell\) equals
\[
 \sum_{i\ {\rm kept}} q_i^n v_i^\ell\,\sigma_{D_i}(\ell)\,
                         A_i(n+\ell)+O(n^{-M}),                 \tag{7}
\]
where the amplitudes satisfy on the disk of (4)
\[
 A_i(t)=K_i t^{\lambda_i}(1+O(n^{-\alpha})),\qquad
                       \alpha=\min(1,\epsilon/2)>0 .            \tag{8}
\]

Here are the details. Choose a fixed integer \(H\) with
\(\epsilon H>M+s+2+\max\lambda_i\). Split the expansion at
\(h=m-\max k_i=H\). For \(h\ge H\) and \(n\) sufficiently
large, \(H\le\max k_i\le m-H\), so \(C(k)\ge\binom mH\).
Each scaled term in modulus is at most \(B C(k)^{-\epsilon}\)
times the weighted geometric mean of the scaled pure term
moduli. The latter is \(O(n^{\max\lambda_i})\) by normalization.
There are at most \((m+1)^s\) terms, proving the stated tail
bound. When \(h<H\) there is a unique largest label \(i\).
If discarded, its terms have an exponentially small factor
\((9/10)^{m-h}\) by the same estimate, retaining the powers
of \(|q_i|\).

For a kept \(i\), the exact contribution relative to its pure
term on each such layer is
\[
 C(t)R(t)\prod_{j\ne i}
  \left(\frac{q_j}{q_i}(t/n)^{D_j-D_i}\right)^{k_j}
  \exp\left(\sum_{j\ne i}\frac{k_j}t
                 (\log A_j^0(t)-\log A_i^0(t))\right) .           \tag{9}
\]
At integer \(t=m\) this is obtained by dividing the mixed
term by the pure term and using the definition of \(R\).
The factors after \(C(t)R(t)\) are bounded on the disk, by
(2) and the bounded \(h\). Sum (9) including \(h=0\) and
multiply by \(A_i^0\). This proves (7)–(8) using (6).
In particular for \(0\le a<s\) the forward differences satisfy
\[
 n^{a-\lambda_i}\Delta^a A_i(n)
      =K_i\lambda_i^{\underline a}+o(1),                       \tag{10}
\]
where the underline denotes falling factorial. Apply Cauchy
estimates to the additive error in (8) on smaller disks and
integrate the \(a\)-th derivative over the \(a\)-dimensional
unit cube of translates. All constants are uniform under (2).

## Separating the degree groups

Suppose there were failures along a sequence \(n\to\infty\)
under the uniform bounds, taking \(M=2s\). Pass to subsequences
with fixed \(r\), kept labels, \(D_i,\lambda_i\), and with
\(K_i\to K_i^*>0\) and \(v_i\) convergent. Kept nodes \(v_i\)
have modulus in \([0.9e^{D_i},e^{D_i}]\). These compact annuli
are disjoint for distinct groups \(D_i\).

We need the following interpolation fact. Prescribe \(d<r\)
roots chosen from kept nodes with repetitions, each in its
own group. There are bounded coefficients \(p_0,\ldots,p_d\),
\(p_d=1\), such that
\[
 P_D(z)=\sum_{\ell=0}^d p_\ell \sigma_D(\ell)z^\ell
\]
has every root prescribed in group \(D\), including multiplicity.
Indeed impose zero remainders modulo the monic product \(B_D\)
of that group's prescribed factors. At the limit all
\(\sigma_D(\ell)\to1\), the limiting \(B_D\) from different
groups are relatively prime, and the remainder map in degrees
less than \(d\) is invertible by polynomial division. Its matrix
is continuous even with repeated nodes. This proves the fact
for large \(n\), with the empty case \(P_D=1\). Moreover
\[
                 P_D=B_D T_D,\qquad
       T_D\longrightarrow\prod_{D'\ne D}\lim B_{D'}
\]
coefficientwise, since the limiting monic solution is the full
product. Thus \(T_D\) at any node of the group is bounded away
from zero and all derivatives of fixed order there are bounded.

Over the kept indices put
\[
 d_{ij}=|v_i-v_j|+1/n,\qquad
 W_i=|q_i|^n n^{\lambda_i}\prod_{j\ne i}d_{ij}.
\]
Fix a maximizing index \(p\) on a subsequence. In particular
\(W_p\ge n^{1-s}\) by a label of unit base modulus. Let \(I\)
be the cluster where \(n(v_i/v_p-1)\) stays bounded. By further
subsequences take these values to limits \(w_i\), with all
other scaled distances going to infinity in modulus. The
cluster lies in the same degree group, so \(q_i/q_p=v_i/v_p\)
on it and \((q_i/q_p)^n\to e^{w_i}\). The products of padded
distances for indices in the cluster are comparable. It follows
that \(\lambda_i\le\lambda_p\) on \(I\).

For each \(0\le k<|I|\) prescribe all outside kept nodes and
\(k\) copies of \(v_p\). Apply the resulting coefficients to
(7). By Newton expansion, the contribution of \(i\) is exactly
\[
        q_i^n\sum_{a=0}^d
            \frac{v_i^a}{a!}P_{D_i}^{(a)}(v_i)\Delta^a A_i(n).
                                                                    \tag{11}
\]
Put \(C_{p,k}=(P_{D_p}(z)/(z-v_p)^k)|_{z=v_p}\).
Normalize by
\[
 Z_k=q_p^n n^{\lambda_p} C_{p,k}(v_p/n)^k,\qquad
              |Z_k|\asymp W_p n^{|I|-1-k}.
\]
Indeed \(C_{p,k}\) has magnitude comparable to the product
of the outside distances from \(p\), since cross-group
distances are bounded above and below. The error in (7) thus
vanishes after normalization.

For outside \(i\), a nonzero term of (11) has to differentiate
the factor \(z-v_i\). From (10) each differentiated factor
costs a multiplier \(1/n\), which is at most its padded
distance. Derivatives on \(T_{D_i}\) are bounded. Hence (11)
is bounded in modulus by a constant times
\[
              W_i\, n^{-1} d_{ip}^{k}/\prod_{j\in I}d_{ij}.
\]
Indeed the self factor supplies \(1/n\), the cluster factors
in \(W_i\) are removed, and the \(k\) added factors give
\(d_{ip}^k\). Cross-group factors can be inserted or removed
at bounded cost. Since \(d_{ij}\sim d_{ip}\) for \(j\in I\),
the normalized bound is \(O((n d_{ip})^{k-|I|})=o(1)\).

Inside \(I\), substitute \(z=v_p(1+w/n)\) in \(P_{D_p}\)
and divide by \(C_{p,k}(v_p/n)^k\). The polynomial tends
locally uniformly to \(w^k\), with its derivatives. This
follows by factoring out the \(k\) prescribed roots and
using \(n d_{pj}\to\infty\) for the other roots in the group,
together with the bounds on \(T_{D_p}\). Thus (10)–(11) and
the vanishing window give
\[
 \sum_{\substack{i\in I\\\lambda_i=\lambda_p}}
 K_i^* e^{w_i}
 \sum_{a=0}^k\binom ka w_i^{k-a}\lambda_p^{\underline a}
                              =0\qquad (0\le k<|I|).
\]
The inner polynomials are monic of successive degrees. Group
equal \(w_i\) and use the Vandermonde determinant on the
distinct values. Every grouped weight would have to vanish,
whereas it is \(e^{w_i}\) times a positive sum and the group
containing \(p\) occurs. This contradiction proves the uniform
existence assertion. Any finitely generated coefficient field
in characteristic zero embeds in \(\mathbb C\), proving the
field statement as well.

## An explicit balanced bound

Suppose the positive lists are identical as multisets and (1)
holds with \(B=\epsilon=1\). Normalize by the common pure
factorial and by \(\max|c_i|=1\). Put \(N=(64s)^{8s^2}\),
\(n\ge N,\ H=4s\). Here \(q_i=c_i\), all \(D_i=\lambda_i=0\),
and \(A_i^0=1\). We give details to make the dimension-free
bound explicit.

On the disk \(|t-n|\le n/100\), (4) gives
\[
 |R(t)|\le C(n)^{-8/5},\quad
 |C(t)|\le2^h C(n),\quad C(n)\ge(n/h)^h
 \qquad(1\le h<H).
\]
For a kept label (9) is bounded by
\((4(4s/n)^{3/5})^h\). There are at most \(s^h\) choices of
the other counts. The geometric sum yields
\[
              |A_i(t)-1|\le8s(4s/n)^{3/5}.
\]
For a discarded label use \(A_i=1\), keeping its pure power
in the sum. Cauchy estimates on circles of radius \(n/200\)
about the real window, then integration of derivatives, give
for \(0\le a<s\)
\[
 n^a|\Delta^a(A_i-1)(n)|\le
           (200s)^s 8s(4s/n)^{3/5}
        \le \frac{A}{2^{s+2}s},\qquad
          A=\big((32s)^{-s}/4\big)^s .
\]
For the last inequality bound the numerator before \(n^{-3/5}\)
by \((64s)^{2s+2}\), and \(2^{s+2}s/A\) by
\((64s)^{s^2+2s}\). Use \(s^2+4s+2<(24/5)s^2\).

Apply (1)–(2) of the [varying-weight comparison](SFC_HOMOGENEOUS_DISTINCT_VARIABLE_SETS.md#an-estimate-for-varying-weights)
with constants one and errors \(A_i-1\). Some retained sum
has modulus at least \(2^{-s} A n^{1-r}\). At any order in
the window, the omitted part has modulus at most
\[
       (2n)^s\big((4s/n)^{4s}+(9/10)^{n-4s}\big)
                                <2^{-s}A n^{1-s}.
\]
Indeed \(C(k)\ge\binom m{4s}\) on the tail, and omitted
near-pure terms have the displayed exponential factor. Use
\((9/10)^{n-4s}\le e^{-n/20}\le n^{-4s}\) since
\(\log n\le\sqrt n,\ \sqrt n\ge80s\). The remaining comparison
follows from
\(2^{2s+1}(4s)^{4s}/A\le (64s)^{s^2+6s}<n^{2s+1}\).
This proves the explicit bound.

## One private variable per term

Consider
\[
             F=\sum_{i=1}^s c_i X_i Y^{a_i},
\]
where the \(X_i\) are distinct fresh variables and the \(a_i\)
are distinct nonnegative integer **core** columns. All notation
in (2) now concerns the cores. Write \(S_i=\{\nu:a_{\nu i}>0\}\)
and put
\[
 S_{ij}=\sum_{\nu:\max(a_{\nu i},a_{\nu j})>0}
        \frac{(a_{\nu i}-a_{\nu j})^2}{\max(a_{\nu i},a_{\nu j})}.
\]

**Theorem.** The same eventual support-size conclusion holds
under the following conditions. Fix \(s_0>0\) with
\(S_{ij}\ge s_0\) for distinct indices. For each pair \((d_i,t_i)\)
occurring more than once, require at every label \(i\) of that type
\[
 S_j\not\subseteq S_i\quad\text{if }d_j\ne d_i,\qquad
                  (s-2)\arcsin(e^{-s_0/2})<\pi .                \tag{12}
\]
If all types occur once, there are no conditions in (12).
The threshold is uniform given \(s,s_0\) and bounds in (2).
In particular **every fixed homogeneous list of three or four
distinct cores** works, including fully shared cores. At these
sizes the angle condition is automatic. This still requires the
fresh variables \(X_i\).

Dividing by \(m!\) cancels the multinomial against the private
factorials, leaving the sum of the core factorials with coefficient
monomials \(c^k\). Thus in the previous proof \(C(k)R(k)\)
is replaced by \(R(k)\) on the cores. The mixed contributions
close to a pure power can now have nonzero limits.

### Decay and limits on a layer

For \(k_i=\max k_j,\ h=m-k_i\) the core ratio satisfies
\[
          -\log R(k)\ge \frac1{4s^2}\sum_{j\ne i} k_j S_{ij}
                       \ge c h,\qquad c=s_0/(4s^2).              \tag{13}
\]
In each row, for a given \(j\ne i\), first merge just \(i,j\)
in the Jensen gap for \(f(a)=\log\Gamma(1+ma)\) with weights
\(p_l=k_l/m\). The other gap is nonnegative. For
\(A=\max(a_i,a_j)>0\) the second derivative on \([0,A]\) is
\[
       m^2\sum_{l\ge1}(l+ma)^{-2}\ge m^2/(1+mA)\ge m/(2A)
\]
by the Gamma product and integral comparison. Subtract the
quadratic \(ma^2/(4A)\) before applying convexity to this pair.
The resulting lower bound for the gap is
\(mp_i p_j(a_i-a_j)^2/(4A(p_i+p_j))\). Sum rows, average
over \(j\ne i\) and use \(p_i\ge1/s\) to prove (13).

Define, with the usual zero conventions,
\[
 b_{ij}=\exp\left(-\sum_\nu
   (a_{\nu j}\log(a_{\nu j}/a_{\nu i})-a_{\nu j}+a_{\nu i})\right).
\]
Set \(b_{ij}=0\) if \(S_j\not\subseteq S_i\), and omit rows
where both vanish. The second derivative \(1/x\) of \(\phi\)
shows \(b_{ij}\le e^{-S_{ij}/2}\). For every fixed choice of
the other counts, uniformly on \(|t-n|\le n/100\),
\[
                    R(t)=\prod_{j:k_j>0,\ j\ne i} b_{ij}^{k_j}
                             +o(1).                              \tag{14}
\]
To prove this along varying matrices, take subsequences with
each contributing \(S_{ij}\) either bounded or tending to infinity.
In the latter case both sides tend to zero by (4) and (13).
Otherwise use a common bound \(K\ge1\) for these \(S_{ij}\).

In a row denote the central entry by \(a\), a contributing
entry by \(b\), and let \(f_t(u)=\log\Gamma(1+tu)\).
Write \(D_f(b,a)=f(b)-f(a)-(b-a)f'(a)\). Its row contribution
to \(J_t\) equals
\[
 \sum_{j\ne i}(k_j/t)D_{f_t}(a_j,a)
             -D_{f_t}\!\left(a+\sum_{j\ne i}k_j(a_j-a)/t,a\right).
\]
When \(a,b>0\), the larger is at most \(\max(2,4K)\) times
the smaller, since a gap at least half the larger forces that
larger entry to be at most \(4K\). On the real segment between
them \(f_t''(u)=t/u+O(u^{-2})\), by the differentiated Stirling
estimate or by comparing the Gamma-product sum to its integral.
For the latter, the error in replacing
\(\sum_{l\ge1}(l+tu)^{-2}\) by the integral from zero is at
most \(\int_0^\infty2|x+tu|^{-3}\,dx=O(|tu|^{-2})\).
Thus
\[
 D_{f_t}(b,a)=t D_\phi(b,a)+O_K((a-b)^2/\max(a,b)).
\]
For \(a>0,b=0\) we have \(a\le K\) and the same main term
\(ta\) with error \(O_K(\log n)\) by Stirling and its first
derivative (use Cauchy on a larger disk). There are at most
\(K\) such rows per contributing pair. For the last, mixed
remainder at \(a>0\), the displacement is \(O_{K,h}(a/n)\),
so the second derivative on its complex segment is
\(O(n/a)\) by the same series. Hence the sum of absolute
mixed remainders is \(O_{K,h,s}(1/n)\), using
\((\sum k_j(a_j-a))^2\le h\sum k_j(a_j-a)^2\) and the ratio
bound above. At \(a=0\) use the row directly. If
\(B'=\sum_{j\ne i}k_j a_j>0\), the gap is
\(B'\log n+O_{K,h,s}(1)\) by Stirling, since the nonzero
contributing entries are bounded. Otherwise the gap is zero.
These estimates prove (14), also when some \(b_{ij}=0\).

### The limiting weights

Use (7) with kept threshold \(\gamma<1\) sufficiently close to
one, in particular \(\gamma>0.9\) and \(\gamma^{-1}<e^{c/8}\).
Take layers \(h\le L\log n\), dropping the rest at cost
\(O(n^{-2s})\) by (13) for a sufficiently large fixed \(L\).
The estimate for discarded labels still applies. In (9) omit
\(C(t)\). On a sufficiently small fixed disk \(|t/n-1|\le\delta\)
the resulting expression has modulus at most \(e^{-ch/2}\)
for large \(n\). Indeed (4) and (13) give \(e^{-0.8ch}\),
the coefficient ratios cost at most \(e^{ch/8}\), and the
powers of \(t/n\) and the amplitude exponential each cost at
most \(e^{ch/16}\) by (2) and the choice of disk.

Pass to limits \(q_j^*,b_{ij}^*,K_i^*\) along a subsequence.
The number of choices at level \(h\) is at most \((h+1)^s\),
so by (14) the amplitudes converge uniformly on this disk in
the variable \(z=t/n\):
\[
 n^{-\lambda_i} A_i(nz)\longrightarrow
 K_i^* z^{\lambda_i}
 \prod_{j\ne i}\big(1-b_{ij}^*(q_j^*/q_i^*)z^{D_j-D_i}\big)^{-1}.
                                                                    \tag{15}
\]
This follows by summing the limiting geometric series in
each count. Absolute convergence follows from the same
bound. Consequently (10) holds with the right side replaced
by the corresponding derivative at one of (15), plus \(o(1)\).
This gives all bounds used for outside indices in (11).

In the selected cluster the maximizing weight implies
\(|q_p^*|=1\), since \(W_p\ge n^{1-s}\) and all factors besides
\(|q_p|^n\) have polynomial growth. The limit bases \(q_i^*\)
in the cluster coincide. If only \(p\) has \(\lambda_i=\lambda_p\)
there, the \(k=0\) equation already contradicts the nonzero
value of (15). Otherwise these labels have the same repeated
type. By (12) the product in (15) is independent of \(z\)
for each of them. The cluster equations following (11) thus
hold with \(K_i^*\) replaced by
\[
                    K_i^*\prod_{j\ne i}
                  (1-b_{ij}^* q_j^*/q_p^*)^{-1} .                \tag{16}
\]
The numbers (16) lie in a common open half-plane through zero.
Indeed use the sum of the individual arguments as a real lift.
For two labels \(i,l\) the mutual factors are positive real.
For any other \(j\), the two reciprocal factors have arguments
of the same weak sign, each of magnitude at most
\(\arcsin(e^{-s_0/2})\), by the disk about one of radius
\(e^{-s_0/2}\). Thus the two lifted sums differ by strictly
less than \(\pi\) by (12). This bounds the full spread of
the lifts. Every grouped sum at equal \(w_i\) is nonzero,
giving the same Vandermonde contradiction. This proves the
one-variable-per-term assertion.

## Checks and scope

The [supplementary checker](verify_sfc_mixed_coefficient_decay.py)
tests exact coefficient decompositions, the rational identity
in (5), the Newton expansion (11) and a consequence of (13). The proof is independent of the sampled inputs.

~~~sh
python3 research/factorial/image-rigidity/verify_sfc_mixed_coefficient_decay.py
~~~

The early windows below the thresholds remain to be addressed.
The first theorem needs actual decay. For instance for a
fully shared pair with different columns, at \(k=(m-1,1)\)
the ratio \(R\) tends to a positive constant by Stirling's
formula, and \(C=m\). A decay bound of the form (1) is then
impossible.
