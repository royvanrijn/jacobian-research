# Factorial windows for distinct total degrees

Use ordinary factorial moments \(\Lambda(X^a)=\prod_\nu a_\nu!\)
in \(r\) variables. Let \(F=\sum_{i=1}^s c_i X^{a_i}\)
have \(s\) nonzero terms with pairwise distinct total degrees
\(d_1<\cdots<d_s\). Coefficients are in characteristic zero.
Let \(S_{ij}=S(a_i,a_j)\) be the sum of squared row differences
divided by the larger entry in each row, omitting joint zeros.

**All-order theorem.** Suppose for every \(i<j\)
\[
 \begin{split}
 S_{ij}&\ge 16384 \log\big(100s(1+d_j-d_i)\big),\\
 d_j-d_i-\sum_{\nu:a_{\nu j}>a_{\nu i}}
             \log\frac{1+a_{\nu j}}{1+a_{\nu i}}
           &\ge399/200.
 \end{split}                                                     \tag{1}
\]
Then at most \(s-1\) positive integer moments of \(F\) vanish.
In particular the sharp Strong Factorial window holds at every
positive start. Both tests are independent of dimension and
coefficient sizes. The conclusion persists on deleting terms
with the remaining support size.

**Sparse orders theorem.** Without (1), put
\(Q=(10^{30}s)^8\,10^{8r}\). Among **any** \(2s-1\) positive
integer orders with successive ratios at least \(Q\), at least
one moment is nonzero. Thus from each start \(n\) one may use
the consecutive interval
\[
                            [n,nQ^{2s-2}].                        \tag{2}
\]
For a coordinatewise chain \(a_1\le\cdots\le a_s\), including
all univariate supports, \(s\) orders with successive ratios
at least \((10^{30}s)^8\) suffice. These are sparse order
statements. The consecutive interval in (2) can be much longer
than the sharp window.

The [dilation theorem](SFC_DILATED_SUPPORT_SADDLE_ENVELOPE.md)
also bounds the total number of zeros after sufficiently large
common dilation of any fixed list with distinct degrees. Here
(1) allows varying shapes, entries equal to one, and nearly
equal columns relative to their sizes. For example, take any
fixed \(s\) and for \(1\le i\le s\) use the columns
\[
                  (H^4+iH^3,\ H^4-iH^3+2i,\ 1),\qquad H>s .
\]
They have a common limiting direction, and the degree differences
are only \(2(j-i)\). The first row alone gives
\(S_{ij}\ge(j-i)^2H^2/2\), and its log ratio is at most
\((j-i)/H\), proving (1) for large \(H\). The last row may be
deleted. For fixed dimension and degree the
[unique top theorem](FACTORIAL_UNIQUE_TOP_MONOMIAL_TAIL.md)
gives a start-independent finite window in the distinct-degree
class. [Barez, Theorem 1.2](https://hexagonmath.org/pdf/2612.05689v1)
states a start-independent window for arbitrary polynomials
at fixed dimension and degree. The interval in (2) is
independent of every exponent. The proofs below use neither
fixed-degree result.

## 1. Pure term sizes

Embed the finitely generated coefficient field into \(\mathbb C\).
The case \(s=1\) is immediate. Write
\[
  N_i(t)=\prod_\nu\Gamma(1+ta_{\nu i})^{1/t},\qquad
  R_i(t)=|c_i|N_i(t),\qquad D=\frac{d}{d\log t},\qquad t\ge1 .
\]
For \(i<j\) set \(\Delta=d_j-d_i\). Then
\[
 \Delta-\sum_{b>a}\log\frac{1+b}{1+a}
      \le D\log(R_j/R_i)\le
             \Delta+\sum_{a>b}\log\frac{1+a}{1+b},              \tag{3}
\]
with sums over rows \(a=a_{\nu i}, b=a_{\nu j}\).
Indeed the derivative with respect to the exponent \(x\) of
\(D(t^{-1}\log\Gamma(1+tx))\) is \(tx\psi'(1+tx)\).
This lies between \(x/(1+x)\) and one by (4) of the
[dominance proof](SFC_UNIFORM_FACTORIAL_DOMINANCE.md).
Integrate over the row. Each log term is bounded by the
summand of \(S_{ij}\), since for \(b>a\),
\((b-a)/(1+a)\le (b-a)^2/b\) by integrality. Thus
\[
                       |D\log(R_j/R_i)|\le \Delta+S_{ij}.       \tag{4}
\]

For the chain case we use the following counting argument. Suppose scores
\(L_i(t)\) satisfy \(D(L_j-L_i)\ge H>0\) for \(i<j\)
almost everywhere and are locally absolutely continuous.
At each test order \(m\) let \(I_m\) consist of all labels
within \(w_m\) of the largest score. If for two test orders
\(m<l\) we have
\(H\log(l/m)> w_m+w_l\), then
\(\max I_m\le\min I_l\). Indeed a higher label within
\(w_m\) of the maximum at \(m\) then beats every lower label
by more than \(w_l\) at \(l\). If the condition holds for
all pairs, at most \(s-1\) sets have two or more elements,
by summing their disjoint index increments.

## 2. Sparse orders without a separation hypothesis

Take \(L=\log(10^{30}s)\).
The dominance theorem implies that at every zero order \(m\)
at least two \(\log R_i(m)\) are within \(L\) of the maximum.
Otherwise division by the largest pure term in the normalization
of that theorem gives a sum of ratio moduli at most
\((s-1)e^{-L}\). For a coordinatewise chain (3) gives slope
at least \((1-\log2)\Delta>1/4\) because
\(\log(1+b)-\log(1+a)\le (b-a)\log2\) at integer steps.
The counting argument gives the claimed \(s\) tests.

In the general case approximate these log scores on integer orders by
\[
        U_i(m)=A_i+d_i\log m+B_i/m,\qquad
        A_i=\log|c_i|+\sum_{a>0}a(\log a-1),\qquad
        B_i=\tfrac12\sum_{a>0}\log a
\]
where \(a\) ranges over the entries of column \(i\).
The error is at most \(2r\). For clarity, for every integer \(u\ge1\)
\[
             \log(u!)=u\log u-u+\tfrac12\log u+E(u),
                         \qquad 0\le E(u)\le1 .
\]
The trapezoidal sum for \(\int_1^u\log x\,dx\) is
\(\log(u!)-\frac12\log u\), with nonnegative integral minus
sum at most \(\sum_{k\ge1}1/(12k^2)<1\) by integrating
the linear interpolation error. Per positive row this costs
at most \((1+\frac12\log m)/m\le1\), so the error is in
fact in \([0,r]\). Thus at any zero order at least two
\(U_i(m)\) are within \(K=L+2r\) of their maximum.
Call those labels active at \(m\).

Consider three of the selected orders \(x<y<z\).
If \(i\) is active at \(x,z\), no label \(j>i\)
can be active at \(y\). Indeed the function
\(t(U_j(t)-U_i(t))\) is affine plus
\(\Delta t\log t\). The difference of its chord between
\(x,z\) and its value at \(y\), divided by \(\Delta y\),
is
\[
 \frac{(z-y)x}{(z-x)y}\log(x/y)
       +\frac{(y-x)z}{(z-x)y}\log(z/y)
           \ \ge\ -1/e+(1-1/Q)\log Q>2K .
\]
Use \(x/y\le1/Q\), \(z/y\ge Q\) and the minimum of
\(u\log u\). At the two endpoints the difference of the
scores is at most \(K\), so at the middle it is strictly
below \(-K\). This proves the assertion.

If all test orders were zeros, at each choose the smallest
active label \(i\). A higher active label exists at that
order. Hence no \(i\) can be chosen three times by the
preceding assertion, and \(s\) cannot be chosen at all.
This allows at most \(2s-2\) orders, proving the sparse
orders theorem.

## 3. Corrected scores for consecutive orders

Assume (1) and write \(K_0=100s\), \(R_*(t)=\max_i R_i(t)\).
For each \(i\) form the vector \(z^{(i)}(t)\) of ratios
\[
                   \frac{c_jN_j(t)}{c_iN_i(t)}\quad(j\ne i),
\]
clipping each modulus above \(K_0\) to \(K_0\) without
changing its argument. These paths are locally absolutely
continuous, with log derivatives of magnitude at most
\(|D\log(R_j/R_i)|\) where defined. By (1) and (4),
\[
 \sum_{j\ne i}|z^{(i)}_j|e^{-S_{ij}/64}
          (1+|D\log(R_j/R_i)|)\le10^{-30}.                    \tag{5}
\]
Indeed \(1+|d_j-d_i|+S_{ij}\le
2(1+|d_j-d_i|) e^{S_{ij}/128}\) on this range, and
\(e^{-S_{ij}/128}\le(K_0(1+|d_j-d_i|))^{-128}\).
Define
\[
    L_i(t)=\log R_i(t)+\Re\Phi_i(t,z^{(i)}(t)),
\]
using the vertex theorem at pivot \(a_i\). Both the correction
and its log-time derivative have modulus below \(10^{-10}\)
by (3) of that theorem. The scores are locally absolutely
continuous by the construction of \(\Phi\). Therefore
\(D(L_j-L_i)\ge199/100\) for \(i<j\).
Clipping is used only to define these scores globally.

At an integer order \(m\), set \(h=\lfloor m/16\rfloor\).
The vertex at label \(i\) consists of all terms of the
multinomial expansion with at least \(m-h\) slots occupied by
\(i\). These vertices are disjoint. Call \(i\) eligible if
\(R_i\ge R_*/K_0\). For an eligible vertex no ratios are
clipped and its contribution has modulus between
\((15/16)e^{mL_i}\) and \((17/16)e^{mL_i}\) by (2)
of the vertex theorem, after restoring the pure factor
\((c_iN_i)^m\). Every maximizing score is eligible.

We give error bounds for the omitted terms. At proportions
\(p_i=k_i/m\), the absolute normalized mixed coefficient
before the multinomial factor and after division by
\(\prod N_i(m)^{k_i}\) is
\[
       e^{-mJ},\qquad
 J=\sum_i p_i G(a_i)-G\Big(\sum_i p_i a_i\Big),\qquad
 G(a)=\frac1m\sum_\nu\log\Gamma(1+ma_\nu).
\]
Here \(G\) includes all coordinates, also zeros.
Write \(S_*=\min_{i<j} S_{ij}\). By convexity at the
mean of two independent draws and the pairwise second
derivative bound used in (5) of the dominance proof,
\[
 J\ge \sum_{i,j}p_i p_j
 \left(\frac{G(a_i)+G(a_j)}2-G((a_i+a_j)/2)\right)
           \ge\frac{S_*}{16}(1-\sum_i p_i^2).
\]
The second derivative bound holds on a row beginning at
zero as well, since \(m/(1+mx)\ge1/(2\max(a,b))\)
on any nonconstant integer segment. Off all vertices
\(1-\max_i p_i>1/16\). The total omitted there is bounded by
\(R_*^m(s e^{-S_*/256})^m\).

For an ineligible vertex fix its label \(i\) and use the
normalized random variables of Section 1 of the dominance
proof. For \(h\ge1\), each off-pivot factor has \(L^h\)
norm at most \(e^{-S_*/64}\) by (5)–(6) there, and at most
\(h\) such factors occur. By Hölder the total absolute
contribution at this vertex is at most
\[
             R_*^m(1/K_0+s e^{-S_*/64})^m
                        \le R_*^m(2/K_0)^m.
\]
At \(h=0\) only the pivot itself occurs, giving the same
bound. Since \(L_*=\max_i L_i\ge\log R_*-10^{-10}\),
both kinds of omissions together cost less than
\(e^{mL_*}/16\), even after summing the ineligible vertices.

## 4. Comparing all the competitors at once

Suppose \(m_1<\cdots<m_s\) were positive zero orders. For
\(k<s\) let \(u_k=m_k+1/2\) and \(D_k(t)=L_{k+1}(t)-L_k(t)\).
Take an index \(i\) maximizing the partial sum
\(\sum_{k<i}D_k(u_k)\), including the empty sum.
Write \(m=m_i\) and \(H=199/100\).
For \(j>i\), \(\sum_{k=i}^{j-1}D_k(u_k)\le0\), whereas
for \(j<i\), \(\sum_{k=j}^{i-1}D_k(u_k)\ge0\).
Integrating the slope bounds from the respective \(u_k\)
to \(m\), and using \(m_{k+1}-m_k\ge1\), gives
\[
 e^{m(L_j(m)-L_i(m))}\le
 \begin{cases}
  \displaystyle\prod_{p=1}^{j-i}(1+(p-1/2)/m)^{-mH},&j>i,\\[4pt]
  \displaystyle\prod_{p=1}^{i-j}(1-(p-1/2)/m)^{mH},&j<i .
 \end{cases}                                                     \tag{6}
\]
Indeed \(u_k\ge m+(k-i)+1/2\) on the right, and
\(u_k\le m-(i-k)+1/2\) on the left. The latter factors are
positive since \(i\le m\). This choice of row works for any
coefficient sizes.

We show that the sum of (6) over \(j\ne i\) is below \(0.82\).
The right sum is bounded by the geometric majorant
\[
         A(m)=\frac{(1+1/(2m))^{-mH}}{1-(1+3/(2m))^{-mH}}.
\]
It decreases with \(m\), since \(m\log(1+c/m)\) increases
for \(c>0\). The left sum is zero at \(m=1\). At \(m=2,3\)
it is at most \((5/6)^{3H}(1+(1/2)^{3H})<0.345\),
by monotonicity of \(m\log(1-c/m)\) for \(m>c>0\)
and the fact there are at most \(m-1\) terms.
For \(m\ge4\), the left side is at most
\[
          \sum_{l\ge1}e^{-Hl^2/2}
              <0.37+\frac{0.37^4}{1-0.37^5}<0.389,
\]
using \(\log(1-x)\le-x\) and \(e^{-H/2}<0.37\)
by the exponential series through degree six.
For the right side, the numerator and the subtracted power
in the denominator of \(A(m)\) are respectively bounded above by
\[
 \begin{array}{c|ccc}
       m&1&2&4\\ \hline
       (1+1/(2m))^{-mH}&0.447&0.412&0.393\\
       (1+3/(2m))^{-mH}&0.162&0.109&0.080
 \end{array}
\]
by raising to the hundredth power, and the same comparison
bounds \((5/6)^{3H},(1/2)^{3H}\) by \(0.337,0.016\). These give \(A(1)<0.54,\ A(2)<0.465,\ A(4)<0.43\),
proving the desired sum bound in all cases.

In particular \(L_i(m)=L_*(m)\), so \(i\) is eligible.
Its vertex contributes at least \((15/16)e^{mL_*}\) in
modulus. All other eligible vertices together and all omissions
cost less than
\((0.82\cdot17/16+1/16)e^{mL_*}<(15/16)e^{mL_*}\).
This contradicts the zero at \(m_i\), proving the all-order
theorem.

In particular the application uses the actual coefficients
at every order, including lower terms at a change of dominant
degree. There is no homogenization of the factorial weights.
Equal-degree blocks and the sharp consecutive window without
the two bounds in (1) remain outside this argument.
