# Factorial windows from a linear entropy margin

Let \(a_1,\ldots,a_s\) be distinct nonnegative integer exponent
columns in any dimension, \(s\ge2\). Put \(F=\sum c_i X^{a_i}\)
and \(\Lambda(X^a)=\prod_\nu a_\nu!\). Use
\[
 d_i=\sum_\nu a_{\nu i},\quad S_i=\{\nu:a_{\nu i}>0\},\quad
 t_i=|S_i|,\quad L_i=\prod_{\nu\in S_i} a_{\nu i}^{a_{\nu i}} .
\]
On the probability simplex let \(\phi(x)=x\log x,\ \phi(0)=0\),
and write
\[
 J(p)=\sum_\nu\left(\sum_i p_i\phi(a_{\nu i})
                  -\phi\Big(\sum_i p_i a_{\nu i}\Big)\right),
 \qquad H(p)=-\sum_i\phi(p_i).
\]
Our main hypothesis is that for some \(c>0\),
\[
                  J(p)-H(p)\ \ge\ c(1-\max_i p_i).               \tag{1}
\]
It allows terms with no private variable and with just **one**
unit outside another column's support. In this case mixed
coefficients a fixed distance from a vertex need not tend to
zero. We sum their limits separately for each missing row.

## Theorems

For \(i\ne j\) put \(m_{ij}=\sum_{\nu\notin S_i}a_{\nu j}\).
Under (1) every \(m_{ij}\ge1\), as shown below. When
\(m_{ij}=1\), precisely one row \(\nu\notin S_i\) receives this
unit. Put \(j\) in \(N_{i\nu}\) for that row and define
\[
 B_{ij}=e^{d_j-d_i}\frac{\prod_{\rho\in S_i}
                     a_{\rho i}^{a_{\rho j}}}{L_j},\qquad
 b_{i\nu}=\sum_{j\in N_{i\nu}}B_{ij}<1 .                         \tag{2}
\]
The strict bound also follows from (1).

**Theorem 1.** Suppose (1) holds. Only for a type \((d_i,t_i)\)
occurring more than once impose both of the following conditions.

* At each label \(i\) of this type, \(m_{ij}=1\) implies
  \(d_j=d_i\).
* Either \(s\le4\), or at each label \(i\) of this type
  \(\sum_{\nu\notin S_i}\arcsin b_{i\nu}<\pi/2\).

Then for all sufficiently large \(n\), every nonzero \(F\) over
characteristic zero has some \(\Lambda(F^k)\ne0\) in
\(n\le k<n+r\), where \(r\) is the number of nonzero terms.
The threshold can depend on the columns and is independent
of the coefficients. In particular (1) alone suffices for
all lists with distinct types and for **every homogeneous
list of up to four terms**. For homogeneous lists of any size
it suffices under (1) that each column has at most one row
with \(N_{i\nu}\ne\varnothing\).

**Theorem 2.** For three terms satisfying (1), including unequal
degrees, the same conclusion holds except possibly when, after
relabeling,
\[
    d_1=d_2\ne d_3,\qquad t_1=t_2=t_3+4 .                        \tag{3}
\]
Even then the unit-circle equation (12) below is necessary for
failures at unbounded starts.

These are results on the support-size windows of
[Edo and van den Essen, Definition 2.7 and Conjecture 2.8](https://arxiv.org/pdf/1304.3956).
Their Theorem 2.25 relates a special family to inverse-series
rigidity. The [mixed coefficient theorem](SFC_MIXED_COEFFICIENT_DECAY.md)
treats a strict multiple of the entropy loss and derives limiting
weights for distinct cores with separate private variables.
Here the loss in (1) can be only linear at a vertex. In particular
there can be several other columns depositing their one unit on
the **same** missing row. Their factorials produce a multinomial
coefficient within that row. This changes the limiting weights.

## Checking (1)

There is an alternative test. Require pairwise incomparable
supports, all the inequalities \(b_{i\nu}<1\), and
\[
       P(x)=\sum_i e^{d_i-\sum_\nu x_\nu}x^{a_i}/L_i<1
       \quad\text{for }x\ge0,\quad x\notin\{a_1,\ldots,a_s\}.    \tag{4}
\]
At a column \(P=1\). These conditions together are equivalent
to (1). When all degrees are \(d\), (4) is just a polynomial
inequality on \(\sum x_\nu=d\) by radial maximization. One can
also restrict the test in (4) to the convex hull of the columns.

Here is the proof. Put \(p_i=1-y,\ p_j=y z_j\) for the other
labels with \(\sum_{j\ne i}z_j=1\). For \(y\downarrow0\) we have
\[
 \frac{J-H}{y}
  =\left(\sum_{j\ne i} z_j m_{ij}-1\right)\log(1/y)
                   +G_i(z)+O(y),                                \tag{5}
\]
uniformly with continuous \(G_i\). Indeed positive rows at \(i\)
give the weighted sum of the tangent remainders of \(\phi\)
to first order. On a zero row with \(l_\nu=\sum z_j a_{\nu j}\)
the exact contribution to \(J/y\) is
\(l_\nu\log(1/y)+\sum z_j\phi(a_{\nu j})-\phi(l_\nu)\).
Also \(H/y=\log(1/y)+1+H(z)+O(y)\).
Taking a single \(j\) proves \(m_{ij}\ge1\) under (1).
On the face supported by \(m_{ij}=1\), positive rows for label
\(j\) give tangent remainders summing to \(1-\log B_{ij}\),
so
\[
               G_i(z)=\sum_\nu\sum_{j\in N_{i\nu}}
                    z_j\log\frac{z_j}{l_\nu B_{ij}} .
\]
Omit zero summands. Within each occupied row relative entropy
gives a lower bound \(-l_\nu\log b_{i\nu}\), attained at proportions
\(B_{ij}/b_{i\nu}\). By concentrating in a single row,
(1) thus gives \(b_{i\nu}\le e^{-c}\).
Conversely all strict row bounds give a strictly positive
lower limit in (5) for incomparable supports. Indeed take any
convergent subsequence of \(z\). Either the coefficient of
\(\log(1/y)\) has positive limit or its limit is zero and
\(G_i\) is positive there.

Finally let \(P_i\) denote a summand of (4). The minimum over
\(x\ge0\) of \(\sum_i p_i\log(p_i/P_i(x))\) is \(J(p)-H(p)\),
attained uniquely at \(x=\sum p_i a_i\). This follows by minimizing
\(x_\nu-(\sum p_i a_{\nu i})\log x_\nu\) in each row, using
the usual infinite cost at a zero with positive weight.
At fixed \(x\) with \(P(x)>0\) the minimum over \(p\) is
\(-\log P(x)\), attained at \(p_i=P_i(x)/P(x)\).
Both entropy comparisons follow from \(\log u\le u-1\).
Thus (1) implies (4), with equality possible only at a column.
Conversely no nonvertex \(p\) can have mean equal to a column
by incomparability. Applying (4) at that mean gives \(J-H>0\).
Compactness away from the vertices and (5) now prove (1).

### An arbitrary-size example without private rows

Take \(s\ge3\) and stack two \(s\)-row matrices. The first
has zero diagonal and ones elsewhere. The second has diagonal
\(M\) and ones elsewhere. Choose the integer \(M>1\) so
\[
                      (M-1)^2/(2M)>1+\log(s-1).
\]
All columns have equal degree and \(m_{ij}=1\) for **every**
ordered pair. Each \(i\) has just one missing row.
If \(p_i=1-y=\max p\), the first matrix contributes
\(-\sum_j\phi(1-p_j)\) to \(J\). After subtracting \(H\)
this is at least \(-y(1+\log(s-1))\), since the \(i\)-th
term contributes \(-y\log y\) to \(J\),
\(\phi(1-y)\ge-y\) and
\(\sum_{j\ne i}\phi(p_j)\ge y\log(y/(s-1))\).
The second contributes at least
\((M-1)^2(1-\sum p_j^2)/(2M)\) by \(\phi''\ge1/M\)
on \([1,M]\), and \(1-\sum p_j^2\ge y\). This proves (1).
Theorem 1 applies. Extra rows preserve (1) by convexity,
so for example one can also append a positive row giving
all columns different degrees.

For another application let every column have a private
positive entry, possibly of exponent greater than one.
Subtract one in one such row per column. If the remaining
columns are distinct, (1) holds. Indeed the private rows
supply \(H\) plus the Jensen loss of their remaining entries,
by homogeneity of the Jensen gap under row scaling. The
remaining matrix contributes at least a positive multiple
of \(1-\sum p_i^2\) by the same quadratic estimate on its
bounded entries and the pairwise distinctness of the columns.
Thus Theorem 2 applies to such trinomials outside (3).
For a separate private linear variable per term, repetitions
among the remaining columns are treated instead by the
[repeated-core comparison](SFC_REPEATED_CORES.md).

## Summing the layers

Delete zero coefficients. Hypotheses (1) and the two type
conditions persist, and a single term is immediate. Work
over \(\mathbb C\) as in the mixed comparison. We recall
the normalization to specify the estimates used from that proof.
Put
\[
 D_i=d_i-\min d_j,\quad \lambda_i=(t_i-\min t_j)/2,\quad
 q_i=c_i L_i(n/e)^{D_i},\quad v_i=e^{D_i}q_i.
\]
Scale the coefficients to give \(\max|q_i|=1\).
Divide each moment by the positive scalar before (7) of the
mixed proof. Keeping \(|q_i|\ge\gamma\) for \(\gamma<1\)
sufficiently close to one, we claim that the scaled moment
of order \(m=n+\ell,\ 0\le\ell<r\), is
\[
 \sum_{i\ {\rm kept}} q_i^n v_i^\ell \sigma_{D_i}(\ell)
                         A_i(n+\ell)+O(n^{-M}),                 \tag{6}
\]
where \(M\) can be taken arbitrarily large and
\(\sigma_D(\ell)=\exp(D((n+\ell)\log(1+\ell/n)-\ell))\).
For \(z\) in a fixed complex disk about one,
\[
 \begin{split}
 n^{-\lambda_i} A_i(nz)&=F_i(z;q)+O(1/n),\\
 F_i(z;q)&=K_i z^{\lambda_i}
   \prod_{\nu\notin S_i}
    \left(1-\sum_{j\in N_{i\nu}}B_{ij}(q_j/q_i)
                                  z^{D_j-D_i}\right)^{-1}.       \tag{7}
 \end{split}
\]
Here \(K_i=(2\pi)^{\lambda_i}\prod_{\rho\in S_i}\sqrt{a_{\rho i}}\)
up to a common positive factor from the normalization.
The functions and errors are holomorphic, with all denominators
bounded away from zero. The disk and the keep threshold can be
chosen using only the columns, by (2).

To prove the expansion, take \(h=m-\max k_i\) at counts \(k\)
and write \(p=k/m\). The Stirling bound immediately after (3)
of the mixed proof gives for the multinomial times the factorial
ratio to the weighted geometric mean of the pure factorials
\[
    \log(C(k)R(k))\le -m(J(p)-H(p))+O(1+\log(1+h))
                      \le -ch+O(1+\log(1+h)).
\]
Scaled pure powers are bounded by a fixed polynomial in \(n\)
times \(|q_i|^m\). Hence \(h>L\log n\) can be omitted at cost
\(O(n^{-M})\) for fixed \(L\) sufficiently large, as can the
remaining layers about discarded labels by \(\gamma^{m-h}\).

For the layers about \(i\) use the off-center counts \(k_j\),
\(j\ne i\), of sum \(h\le L\log n\) and put
\[
 u_\rho=\sum_{j\ne i} k_j(a_{\rho j}-a_{\rho i}),\qquad
 T=\sum_{\rho\notin S_i}u_\rho=\sum_{j\ne i} k_j m_{ij}.
\]
Extend the formula in (2) to define \(B_{ij}\) also when
\(m_{ij}>1\). Relative to the pure term at \(i\), the exact
factor for this layer at \(t=nz=m\) is
\[
 \begin{split}
 &\prod_{l=0}^{h-1}(1-l/t)
  \prod_{\rho\in S_i} V_{a_{\rho i},u_\rho}(1/t)
  \ t^{h-T}\frac{\prod_{\rho\notin S_i}u_\rho!}
                       {\prod_{j\ne i} k_j!}\\
 &\hspace{35mm}\cdot
  \prod_{j\ne i}
       \big(B_{ij}(q_j/q_i)z^{D_j-D_i}\big)^{k_j}.               \tag{8}
 \end{split}
\]
Here \(V_{a,u}\) denotes the finite shift product of
[(2) in the higher order comparison](SFC_FIVE_TERM_WEIGHT_CANCELLATION.md).
Indeed \(t^{\underline h}\) comes from the multinomial,
each positive row contributes \((ta_{\rho i})^{u_\rho}V\),
and \(\sum_{\rho\in S_i}u_\rho=\sum k_j(D_j-D_i)-T\),
with this last sum over \(j\ne i\). Substituting \(c_j/c_i\)
gives (8). This formula defines the holomorphic continuation
on the disk. Its first two products together are
\(1+O((1+h)^2/n)\) by summing logarithms for the fixed columns.

When only \(m_{ij}=1\) neighbors occur, \(T=h\) and the
factorial quotient is the product over the rows of
\[
                      \frac{(\sum_{j\in N_{i\nu}} k_j)!}
                           {\prod_{j\in N_{i\nu}}k_j!}.
\]
Dropping the first two products in (8) and summing gives the
product of geometric series in (7). By shrinking the disk
and raising \(\gamma\), the sum of the absolute bases within
each row is bounded by a fixed \(\rho_0<1\). At total count
\(h\) the absolute sum is thus bounded by a polynomial in
\(1+h\) times \(\rho_0^h\). This absorbs the error from the
two products at cost \(O(1/n)\), as well as truncation of
the geometric series by increasing \(L\).

For the other terms let \(b\ge1\) count occurrences with
\(m_{ij}\ge2\), so \(T-h\ge b\). Compared to the factorial
quotient for the remaining counts of total \(h-b\), the
numerator gains at most \((C h)^{C b}\) for a fixed integer
\(C\), since each new occurrence adds a bounded number of
units. The extra denominator factorials can be dropped for
an upper bound. The extra bases, powers of \(t\), and number
of allocations of the \(b\) labels cost at most \((C'/n)^b\).
For \(h\le L\log n\), sum the resulting bound
\[
        O\left((1+h)^C \rho_0^{h-b}
                     (C''(1+h)^C/n)^b\right)
\]
with \(C,C''\) enlarged if needed. Factoring out
\(\rho_0^h\), the sum over \(b\ge1\) is bounded by the first
term times two for large \(n\). The total is \(O(1/n)\).
Multiplication by the pure amplitude \(A_i^0(t)\) of the
mixed proof, which is \(n^{\lambda_i}(K_i z^{\lambda_i}+O(1/n))\),
proves (6)–(7).

## The cluster equations

Suppose there were zero windows with \(n\to\infty\), taking
subsequences to fix the active and kept labels and the limits
\(q^*\). We use the interpolation argument of (10)–(11) of
the mixed comparison. Its analytic inputs hold because (7)
gives for fixed \(k\)
\[
 n^{k-\lambda_i}\Delta_t^k A_i(n)=F_i^{(k)}(1;q)+O(1/n)
\]
by Cauchy estimates on a smaller disk and integration of the
derivatives over \(k\) unit intervals. In particular all these
quantities are bounded. For clarity, over kept labels choose
\(p\) maximizing
\[
         |q_i|^n n^{\lambda_i}\prod_{j\ne i}(|v_i-v_j|+1/n).
\]
Then \(|q_p^*|=1\). Take the cluster \(I\) with bounded
\(n(v_i/v_p-1)\) and extract limits \(w_i\) there, sending all
other scaled distances to infinity. Its labels have equal
degree by disjointness of the annuli for different \(D_i\),
and \(\lambda_i\le\lambda_p\) there. For each \(k<|I|\)
prescribe all outside kept roots and \(k\) copies of \(v_p\)
in their degree groups. The bound following (11) there shows
each normalized outside term is
\(O((1+n|v_i-v_p|)^{k-|I|})=o(1)\). Inside the cluster the
normalized test polynomial tends to \(w^k\) in the scaled
variable. By the displayed difference formula the resulting
equations are precisely vanishing through derivative \(|I|-1\)
at \(z=1\) of
\[
                    \sum_{i\in I:\lambda_i=\lambda_p}
                             F_i(z;q^*)e^{w_i z}.                \tag{9}
\]
This test needs only (1).

A single summand is impossible. Otherwise all contributing
labels have the same repeated type. Under Theorem 1 the
factors \(F_i\) are constants times the same power of \(z\).
We check that the constants have arguments in a common open
interval of length \(\pi\). Use the sum of principal arguments
of the reciprocal row factors as a real lift. Each individual
bound is \(\arcsin b_{i\nu}\) by (2), proving the claim under
the sum condition.

When \(r\le4\), the labels of \(I\) have limiting ratios one,
and at most two labels remain. Each contributes to at most
one row per pivot. If their limiting ratios to \(q_p^*\) have
imaginary parts of the same weak sign, every nonreal factor
has argument of that sign and absolute value below \(\pi/2\).
There are at most two such factors, so the lifted sums have
spread strictly less than \(\pi\). With opposite signs, either
the two labels enter one row, or at most one row has each
sign. In either case every lifted sum is strictly between
\(-\pi/2\) and \(\pi/2\). This also covers a missing label.
Thus the constants cannot cancel within any group of equal
\(w_i\). Removing the common power from (9), the Vandermonde
matrix on the distinct displacements gives a contradiction.
This proves Theorem 1, with the characteristic-zero conclusion
by embedding finitely generated coefficient fields.

## Unequal degrees in a three-term window

It remains to consider a cluster of two contributing labels
\(1,2\), with \(d_1=d_2,\ t_1=t_2\) and \(D=d_3-d_1\ne0\).
Take the maximizing \(p=1\). Put
\[
           w_n=n\log(q_2/q_1)\to w,\qquad
           u_n=q_3/q_1\to u,\qquad |u|\le1 .
\]
Use the logarithm near one. At each pivot \(i=1,2\) replace
the other cluster label's ratio in (7) by one and the third
ratio by \(v\). The resulting function is
\[
      f_i(z;v)=\frac{A_i' z^{\lambda_1}}{1-\beta_i v z^D},
                       \qquad A_i'>0,\quad 0\le\beta_i<1 .
\]
Here \(A_i'\) denotes a constant. Set \(\beta_i=0\) if
\(m_{i3}>1\). Otherwise \(\beta_i=B_{i3}\), divided by
\(1-B_{ij}\) if the other cluster label \(j\) belongs to the
same \(N_{i\nu}\) as label 3. This remains strictly below one
by (2). Define
\[
 L(z;v)=\log(A_1'/A_2')+\log(1-\beta_2 v z^D)
                              -\log(1-\beta_1 v z^D)
\]
using principal logarithms locally at \(z=1,\ |v|\le1\).
By (9) the function \(f_1(z;u)+e^{wz} f_2(z;u)\) has a double
zero at one. Thus \(w=L_z(1;u)\) and
\(\exp(L(1;u)-L_z(1;u))=-1\). In particular \(u\) is nonreal
and \(\beta_1\ne\beta_2\). Put
\(\mu_i=\beta_i u/(1-\beta_i u)\). Then
\[
 L_{zz}(1;u)=D(\mu_1-\mu_2)
                         \big(D(1+\mu_1+\mu_2)-1\big)\ne0 .       \tag{10}
\]
Indeed the nonzero \(\mu_i\) have imaginary parts strictly
of the sign of \(\Im u\). Consequently the double zero has
order exactly two, by factoring out \(e^{wz}f_2(z;u)\).

### Matching the third amplitude

Divide (6) by \(q_1^n n^{\lambda_1} v_1^\ell
\sigma_{D_1}(\ell)\). The first two terms together are the
values at \(z=1+\ell/n\) of a holomorphic function
\[
              G_n(z)=f_1(z;u_n)+e^{w_n z}f_2(z;u_n)+O(1/n).
\]
Indeed use the actual first two amplitudes in (7), with
\(q_2/q_1=1+O(1/n)\), absorbing the resulting difference into
the holomorphic error. Shrinking the disk gives the same error
for each fixed derivative. The remaining error in (6) can be
made \(o(n^{-3})\) as \(|q_1|^{-n}\) is polynomially bounded
by maximality.

If the third term was discarded, the second forward difference
of the three equations is impossible, since
\(n^2\Delta^2G_n(1)\to G''(1)\ne0\) for step \(1/n\), with
\(G=\lim G_n\) as in (10). Otherwise the third term after
division is
\[
       u_n^n n^{\lambda_3-\lambda_1}(e^D u_n)^\ell
                                  (F_3(1;q)+O(1/n)).
\]
Here \(F_3(1;q)\) tends to a nonzero constant and \(e^D u\ne1\).
Its second difference therefore has modulus comparable to
\(|u_n|^n n^{\lambda_3-\lambda_1}\). The second difference
equation forces
\[
             |u_n|^n n^{\lambda_3-\lambda_1}\asymp n^{-2},
                        \qquad |u|=1 .                          \tag{11}
\]

In particular \(G_n(1)=O(n^{-2})\) and \(G_n'(1)=O(1/n)\)
by the value and first difference, using bounded second
derivatives. Divide by the nonvanishing factor
\(e^{w_n z}f_2(z;u_n)\) and apply these two estimates at one.
They give
\[
   w_n=L_z(1;u_n)+O(1/n),\qquad
      \exp(L(1;u_n)-L_z(1;u_n))=-1+O(1/n).
\]
The exponent as a function of \(v\) has derivative
\(-L_{zz}(1;u)/(D u)\) at \(v=u\), since
\(D v L_v=z L_z\). It is nonzero by (10), so the simple
zero estimate yields \(u_n=u+O(1/n)\). Hence
\(|u_n|^n\asymp1\). By (11) this forces
\(\lambda_3-\lambda_1=-2\), proving (3). We have also proved
the necessary test
\[
         |u|=1,\quad \Im u\ne0,\quad
              \exp(L(1;u)-L_z(1;u))=-1 .                        \tag{12}
\]
This completes Theorem 2.

### A degree bound when the rows are separate

Writing \(b=\max(\beta_1,\beta_2)\), (12) requires
\[
                 \arcsin b+|D|b/(1-b^2)\ \ge\ \pi .             \tag{13}
\]
Indeed the two logarithm arguments have the same weak sign,
each of magnitude at most \(\arcsin b\). Also
\(L_z(1;u)=D(\mu_1-\mu_2)\), with the imaginary parts of
the same weak sign and of magnitude at most \(b/(1-b^2)\).
The last bound follows by mapping the unit disk by
\(v\mapsto\beta_i v/(1-\beta_i v)\), whose image is a disk
of that radius with \(b\) replaced by \(\beta_i\), centered
on the real axis.

In (3), suppose at neither pivot does label 3 deposit its unit
on the same missing row as the other pivot. This includes the
case of a private positive entry at each label. Then
\(\beta_i\le e^{-4}\). In fact when \(m_{i3}=1\), exactly five
positive rows of \(i\) are absent at 3. Each contributes at
least one to the sum of tangent remainders \(1-\log B_{i3}\)
in (5). Thus (13) requires **\(|d_3-d_1|\ge171\)**.
For example \(e^4>54.55\) by the Taylor sum through order 12,
\(\arcsin b\le b/(1-b^2)\) by integration, and
\(171(54.55)/(54.55^2-1)<3.14<\pi\).

## Limits and checks

The [supplementary checker](verify_sfc_entropy_margin.py)
compares the finite layers with direct factorials, checks
the missing-row geometric summation and the derivatives used
in the three-term argument, and verifies the rational bounds
in (13). These checks do not establish the asymptotic estimates.

~~~sh
python3 research/factorial/image-rigidity/verify_sfc_entropy_margin.py
~~~

The starting threshold is unevaluated. This argument leaves
open the possible collisions passing (12), general repeated
types without the stated controls, and supports where (1)
fails. In particular it does not cover arbitrary fully shared
supports.
