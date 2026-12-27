# Higher order conditions when two factorial contributions dominate

Use \(r\ge3\) distinct nonnegative integer core columns \(a_i\)
of one total degree \(d\), with one private variable per term:
\[
                  F=\sum_{i=1}^r c_i X_i Y^{a_i}.
\]
Fix the columns, allow the nonzero complex coefficients to vary
with the start \(n\), and use
\[
  L_i=\prod_{a_{\nu i}>0}a_{\nu i}^{a_{\nu i}},\qquad
  q_i=c_i L_i,\qquad \max_i|q_i|=1 .
\]
This is the homogeneous normalization of the
[mixed coefficient comparison](SFC_MIXED_COEFFICIENT_DECAY.md#one-private-variable-per-term).
We impose no angle hypothesis (12) from that proof.

**Theorem.** Suppose a sequence of zero windows of length \(r\)
has \(n\to\infty\), \(q\to q^*\) and exactly two limiting
bases of modulus one, labeled \(1,2\). Write
\(t_i=\#\{\nu:a_{\nu i}>0\}\). Then \(q_1^*=q_2^*\),
\(t_1=t_2\), and
\[
 \begin{split}
           W_1(q^*)+W_2(q^*)&=0,\\
      B_{1,j}(q^*)&=B_{2,j}(q^*)\qquad(1\le j\le r-2).           \tag{1}
 \end{split}
\]
The weights \(W_i\) are the leading coefficients in (16) of
the mixed comparison up to a common scalar. The \(B_{i,j}\)
are explicit coefficients of a formal logarithm defined below.
The first equality can hold at five terms. For the concrete
five-term family at the end of this note the second line rules
out zero windows in a neighborhood of the cancellation for all
sufficiently large starts.

## The expansion near a pure power

For \(i=1,2\), take counts \(k_l\ge0\) for \(l\ne i\).
Use \(h=\sum_{l\ne i} k_l,\ k_i=m-h\) at order \(m\). Set
\[
 u_\nu=\sum_{l\ne i}k_l(a_{\nu l}-a_{\nu i}),\qquad
 T=\sum_{\nu:a_{\nu i}=0}u_\nu,\qquad
 K_i=(2\pi)^{t_i/2}\prod_{\nu:a_{\nu i}>0}\sqrt{a_{\nu i}} .
\]
Thus \(T\ge0\) and \(\sum_\nu u_\nu=0\). For \(a>0\) put
\[
 V_{a,u}(w)=
 \begin{cases}
  \prod_{l=1}^u(1+lw/a),&u\ge0,\\
  \prod_{l=0}^{-u-1}(1-lw/a)^{-1},&u<0 .
 \end{cases}
\]
Use the constants
\[
 b'_{il}=\frac{\prod_{\nu:a_{\nu i}>0}a_{\nu i}^{a_{\nu l}}}{L_l},
 \qquad
 b_{il}=\begin{cases} b'_{il},&S_l\subseteq S_i,\\
                         0,&\text{otherwise},\end{cases}
 \quad S_l=\{\nu:a_{\nu l}>0\}.
\]
The numbers \(b_{il}\) agree with those of the mixed comparison
since the degrees agree. In particular \(0\le b_{il}<1\) for
\(l\ne i\).

Dividing the factorial moment by \(m!\) cancels the private
factorials against the multinomial factor. Relative to the
core pure term \(c_i^m H_i(m)\), the exact summand is
\(P_{i,k}(1/m)\), where
\[
 P_{i,k}(w)=
  \prod_{l\ne i}(b'_{il}q_l/q_i)^{k_l}
  \ w^T\!\prod_{\nu:a_{\nu i}=0}u_\nu!
        \prod_{\nu:a_{\nu i}>0} V_{a_{\nu i},u_\nu}(w).           \tag{2}
\]
Indeed divide each shifted factorial by \((ma_{\nu i})!\)
and take out the power \((ma_{\nu i})^{u_\nu}\) on positive
rows. This leaves \(m^{-T}\) and the displayed ratios.

Define a formal series
\[
 A_i(w;q)=K_i
  \exp\left(\sum_{\nu:a_{\nu i}>0}\sum_{p\ge1}
       \frac{\mathcal B_{2p}(w/a_{\nu i})^{2p-1}}{2p(2p-1)}
      \right)\sum_{k_l\ge0,\ l\ne i} P_{i,k}(w),
                                                                    \tag{3}
\]
where \(\mathcal B_{2p}\) are Bernoulli numbers. The exponential
uses [Stirling's series, DLMF 5.11.1](https://dlmf.nist.gov/5.11.E1).
Put
\[
 W_i(q)=A_i(0;q)=K_i\prod_{l\ne i}(1-b_{il}q_l/q_i)^{-1},
 \qquad B_{i,j}(q)=[w^j]\log(A_i(w;q)/W_i(q)).
\]
Only \(T=0\) contributes to \(W_i\), giving the geometric
factors. All these coefficients exist and are continuous in
a neighborhood of \(q^*\).

Here are details on convergence and computation. Work on a
small closed neighborhood where \(|b_{il}q_l/q_i|\le\rho<1\)
for \(l\ne i,\ i=1,2\), and all ratios \(|b'_{il}q_l/q_i|\)
are at most \(C\ge1\). On \(|w|\le c/(1+h)^2\) the product of
the \(V\)'s is bounded by an absolute constant for the fixed
columns, by summing \(O(l|w|)\) in their logarithms. We use
\(c>0\) sufficiently small here and below. Counts with
\(S_l\not\subseteq S_i\) sum to at most \(T\), and
\[
           |w|^T\prod_{\nu:a_{\nu i}=0}u_\nu!
                  \le (|w|dh)^T
\]
with value one for \(T=0\). Take \(0<\rho<1\) and choose \(c\) so that
\(C|w|dh\le\rho\). This gives \(|P_{i,k}|\le C'\rho^h\).
Cauchy estimates prove absolute convergence at every fixed
coefficient, since there are at most \((1+h)^r\) choices.
For actual calculation through order \(j\), only \(T\le j\)
is needed. Each fixed coefficient of a \(V\) is a polynomial
in \(u\) on the integers. Indeed take its logarithm, whose
coefficients involve the polynomial power sums
\(\sum_{l=1}^u l^p\), continued to negative integers by
backward differences, then exponentiate. With the counts
outside \(S_i\) fixed, sum these polynomials against geometric
weights by applying powers of \(z\,d/dz\) to \(1/(1-z)\).
This gives a finite calculation of (1).

## Why a zero window forces equal higher coefficients

Use \(m=n,\ldots,n+r-1\). For each fixed \(J\), the moment
divided by \(m!(m/e)^{dm}\) equals
\[
 \sum_{i=1}^2 q_i^m m^{t_i/2}
       \left(\sum_{j=0}^J [w^j]A_i(w;q)\,m^{-j}
                            +O(n^{-J-1})\right)
                    +O(n^{-J-1}).                               \tag{4}
\]
In fact the tail with \(h=m-\max k_i>L\log n\) is smaller
than any prescribed power of \(1/n\) by (13) of the
mixed comparison, choosing \(L\) large for that power.
The polynomial factors from the normalized pure terms and
the number of compositions are harmless. For \(h\le L\log n\)
all other central labels have exponentially small contributions
as their limiting moduli are less than one. In (2), truncation
after order \(J\) costs at most
\(2C'\rho^h ((1+h)^2/(c m))^{J+1}\) for large \(n\),
summable with the counting factor. Extending the resulting
coefficient sums to infinity costs \(O(n^{-J-1})\) by increasing
\(L\). The expansion of each pure factorial gives the rest of (4).

Take \(J\ge 3r\) and write \(D_i(m)\) for \(m^{t_i/2}\) times
the truncated polynomial in (4). The last absolute error is
bounded by the relative error allowance for a unit-modulus
label. Because \(W_i\)
is nonzero, vanishing implies
\[
      (q_1/q_2)^m D_1(m)/D_2(m)=-1+O(n^{-J-1}).
\]
Indeed the two main magnitudes must be comparable by (4).
Choose continuous local logarithms of \(W_i\) and expand
\[
 \log D_i(m)=\log W_i(q)+(t_i/2)\log m+
               \sum_{j=1}^J B_{i,j}(q)m^{-j}+O(n^{-J-1}).
\]
All estimates are uniform near \(q^*\). In taking differences
the coefficient vector is fixed over the window. Dividing
consecutive relations first gives \(q_1/q_2\to1\), since the
logarithmic differences of the \(D_i\) tend to zero.
Use the logarithm near one in the divided relation. There is
no branch ambiguity since every difference now tends to zero.
For each \(2\le a\le r-1\) we obtain
\[
             \Delta^a(\log D_1-\log D_2)(n)=O(n^{-J-1}).         \tag{5}
\]
The case \(a=2\), multiplied by \(n^2\), gives \(t_1=t_2\).
Consequently the first difference gives
\(\log(q_1/q_2)=O(n^{-2})\), hence \((q_1/q_2)^n\to1\).
The original equation at \(m=n\) yields the first line of (1).

Multiply each equation (5) by \(n^a\). For columns
\(1\le j\le r-2\) the entries multiplying
\(n^{-j}(B_{1,j}-B_{2,j})\) are
\[
             n^{a+j}\Delta^a(n^{-j})
                     \longrightarrow(-1)^a j^{\overline a}.
\]
This follows by integrating the derivatives of the powers.
The bar denotes rising factorial. Terms with \(j\ge r-1\)
and the differentiated truncation error contribute
\(O(n^{1-r})\). The limiting matrix is invertible. Divide
column \(j\) by \(j(j+1)\), remove row signs and use the
Vandermonde determinant on the distinct \(j\)'s for monic
polynomials of degrees \(0,\ldots,r-3\).
Thus \(B_{1,j}(q)-B_{2,j}(q)=O(n^{j+1-r})\), proving (1).

## Five terms with zero leading sum

The limiting weights can already cancel at \(r=5\). Take the five distinct cores
\[
 a_1=(2000,1000),\quad a_2=(1000,2000),\quad
 a_3=(1999,1001),\quad a_4=(1998,1002),\quad a_5=(1001,1999).
\]
They have equal degrees and equal positive-entry counts. Take
\(q_1=q_2=1\) and put \(G=1+i\sqrt3,\ G_3=G_4=G,\ G_5=G/8\).
For \(j=3,4,5\) set
\[
                  q_j=\frac{1-G_j}{b_{2j}-G_j b_{1j}} .
\]
For \(j=3,4\) we have \(b_{1j}>0.99,\ b_{2j}<0.01\).
For \(j=5\) we have \(b_{25}>0.99,\ b_{15}<0.01\). Indeed for the closer core each entry is at least
1000 on the segment, so the sum of the two convexity errors
is at most \(8/2000\) using \(\phi''(x)=1/x\). For the farther
one use \(S_{ij}/2\ge998^2/4000\).
Thus the denominators have moduli at least \(1.97\) for the
first two and \(0.9875\) for the last, while the numerator
moduli are \(\sqrt3\) and \(\sqrt{13}/4\), respectively.
All three bases are strictly inside the unit disk.

The two unit bases belong to a single cluster with coincident
scaled displacements. In the leading weights we have \(K_1=K_2\) and
\(b_{12}=b_{21}\) by permutation. The ratio of their weights is
\[
             \prod_{j=3}^5\frac{1-b_{2j}q_j}{1-b_{1j}q_j}
                      =G^3/8=-1 .
\]
Thus keeping only the leading terms loses the entire grouped
coefficient here. The other three bases contribute exponentially
small pure powers.

For these positive cores the first correction has a simple
form. For \(i=1,2,\ l\ne i\) write
\[
  z_{il}=b_{il} q_l/q_i,\quad \mu_l=z_{il}/(1-z_{il}),\quad
  d_{\nu l}=a_{\nu l}-a_{\nu i},\quad
  M_\nu=\sum_{l\ne i}d_{\nu l}\mu_l .
\]
Then
\[
 B_{i,1}=\sum_\nu\frac1{a_{\nu i}}
 \left(\frac1{12}+\frac12
    \left(M_\nu^2+M_\nu+
           \sum_{l\ne i}d_{\nu l}^2\mu_l(1+\mu_l)\right)\right).
\]
Indeed the linear coefficient of \(V_{a,u}\) is \(u(u+1)/(2a)\).
In the normalized geometric sums the first moment of each count
is \(\mu_l\) and its centered second moment is
\(\mu_l(1+\mu_l)\), by differentiation, also for complex \(z_{il}\).

All \(b_{il}\) are rational. The [exact checker](verify_sfc_five_term_weight_cancellation.py)
works in \(\mathbb Q(\sqrt{-3})\). It checks the three strict
modulus bounds on the exterior labels and the exact cancellation,
then verifies
\[
        -17/1000<\Re(B_{1,1}-B_{2,1})<-15/1000 .
\]
Consequently a neighborhood of the displayed normalized bases
and a start threshold exist on which every length-five window
has a nonzero entry. Otherwise shrinking neighborhoods and
increasing starts give the forbidden sequence in (1). The
neighborhood can be chosen to keep all five coefficients
nonzero. This local conclusion leaves other five-term clusters
open.

Run with CPython 3.12 and python-flint 0.9.0.

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_sfc_five_term_weight_cancellation.py
~~~
