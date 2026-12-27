# Finite bounds for factorial moments of nearby columns

Let \(\Lambda(X^\alpha)=\prod_\nu\alpha_\nu!\) and
\(F=\sum_{j=1}^s c_j X^{a+b_j}\ne0\) have distinct ordinary
exponent columns, \(s\ge2\). Take the minimum in each row for
\(a_\nu\), and suppress constant rows, which multiply the moment
at order \(m\) by nonzero factors \((ma_\nu)!\). Suppose
\(a_\nu\ge1\) on the remaining rows. Put
\[
 D_\nu=\max_j b_{\nu j},\qquad E=\sum_\nu D_\nu^2/a_\nu,\qquad
 d_j=|b_j|,\qquad C_j=c_j\prod_\nu a_\nu^{b_{\nu j}},
 \qquad p(x)=\sum_j C_j x^{d_j}.
\]
Work over \(\mathbb C\). Nonvanishing conclusions uniform in
coefficients extend to characteristic zero by embedding the
finitely generated coefficient field.

The [independent-height argument](SFC_INDEPENDENT_COMMON_HEIGHT_DECISION.md)
works for distinct degrees and fixed offsets and orders. Here the
dimension, offsets and orders may all vary. Section 1 gives a
one-order estimate without any degree hypothesis. The key is to
sum the labels of each copy of \(F\) **before** bounding the effect
of interactions between copies. Sections 2 and 3 use this in two
ways. The first uses only degree gaps. The second keeps the
cancellations in derivatives of \(p\). For example, in one
variable with degree span \(D\), at most \(s-1\) moments of
orders \(1,\ldots,T\) can vanish if
\[
                 a\ge2304s^2(D+2T H_{s-1})^2,                 \tag{1}
\]
where \(H_k=\sum_{j=1}^k 1/j\). This allows \(T\) of order
\(\sqrt a\) for any fixed support offsets. Every consecutive
window of length \(s\) ending by \(T\) is included.

## 1. Connected contributions

Write \((b)_{\underline r}=b(b-1)\cdots(b-r+1)\), with empty
product one. Fix an integer \(m\ge1\) with \(p(m)\ne0\), and put
\(w_j=C_j m^{d_j}/p(m)\).

**Theorem 1 (one-order bound).** Suppose \(W\ge1\) and integers
\(M_\nu\ge D_\nu\) satisfy
\[
 \left|\sum_j w_j\prod_\nu(b_{\nu j})_{\underline{r_\nu}}\right|
   \le W\prod_\nu (M_\nu)_{\underline{r_\nu}}
       \quad(0\le r_\nu\le D_\nu),\qquad
 U=\sum_\nu M_\nu^2/a_\nu,\qquad W^2 U\le1/64 .                 \tag{2}
\]
Then
\[
          |\Lambda(F^m)|\ge 2^{-m}|p(m)|^m\prod_\nu(ma_\nu)! .
                                                                    \tag{3}
\]
In particular at every moment zero,
\[
                 |p(m)|<8\sqrt E\sum_j|C_j|m^{d_j}.             \tag{4}
\]
Indeed use \(W=\sum|w_j|\) and \(M_\nu=D_\nu\) when \(p(m)\ne0\).
The right side of (4) is positive even when \(p(m)=0\).

**Proof.** Divide the moment by \(p(m)^m\prod_\nu(ma_\nu)!\).
For a choice of labels \(j_i\) at the \(m\) ordered positions the
summand becomes
\[
         \prod_{i=1}^m w_{j_i}\,
         \prod_\nu\prod_{\ell=1}^{N_\nu}
                      (1+\ell/(ma_\nu)),\qquad
         N_\nu=\sum_i b_{\nu j_i}.
\]
In row \(\nu\) give position \(i\) exactly \(b_{\nu j_i}\) ordered
slots, ordered first by position. Add an initial slot zero.
From the \(\ell\)-th ordinary slot take either no arrow, of weight
one, or one arrow to any earlier slot including zero, of weight
\(1/(ma_\nu)\). This gives exactly the displayed product.

Mark every position incident to an arrow. Join two positions
when there is an arrow between them in any row. An arrow to zero
marks only its source position, and zero never connects positions.
The marked positions split into connected components, including
singletons. For a nonempty set \(A\) let \(z_A\) sum the weights
of configurations on \(A\) in which every position is marked and
the graph is connected, including the sum over labels with their
weights. Arrow eligibility within \(A\) depends only on the
induced order, since it uses no slot outside \(A\) except zero.
Components on disjoint sets can therefore be superposed freely.
Unmarked positions sum to \(\sum w_j=1\). The normalized moment is
\(Z([m])\), where \(Z(B)\) sums products \(\prod_A z_A\) over all
unordered disjoint families of nonempty subsets of \(B\), including
the empty family.

To estimate \(z_A\), record the ordered slots actually used
as tails or ordinary heads, keeping only their ranks among the
used slots within each position and row. For each such pattern
there are \(\prod_\nu\binom{b_{\nu j}}{r_\nu}\) ways to place the
used slots at a position of label \(j\) with counts \(r_\nu\).
Unused slots carry no further restrictions. After summing labels,
(2) and division by the \(r_\nu!\) bound the absolute contribution
by \(W\) per position times the count with \(M_\nu\) slots instead.
Thus for \(k=|A|\) we can use \(W^k\) times the positive connected
sum with these enlarged slot counts.

The sum of all possible single-arrow weights there is at most
\(Uk(k+1)/(2m)\), by summing \(1+\cdots+kM_\nu\) in each row.
For \(k=1\) the empty configuration is excluded, giving
\(|z_A|\le W(e^{U/m}-1)\le2WU\).
For \(k\ge2\) select a spanning tree and an arrow for each edge.
There are at most \(k^{k-1}\) trees by listing parents toward
the least position. Each edge has total arrow weight \(U/m\).
Dropping conflicts and allowing all other choices gives
\[
                 |z_A|\le W^k k^{k-1}(U/m)^{k-1}e^{kU}
\]
since \(k\le m\). Using \(\binom{m-1}{k-1}\le m^{k-1}/(k-1)!\),
\(k^{k-1}/(k-1)!\le e^k\) and \(e^{1+U}<3\), we have at any position
\[
      \sum_{A\ni i} 2^{|A|-1}|z_A|
        \le 2WU+3\sum_{k\ge2}(6W^2U)^{k-1}<1/2 .                \tag{5}
\]
Here \(W^k\le W^{2k-2}\) for \(k\ge2\).

For \(i\in B\) separate the component containing \(i\), giving
\[
       Z(B)=Z(B\setminus\{i\})+
             \sum_{i\in A\subseteq B} z_A Z(B\setminus A).
\]
Inductively \(|Z(B)|\ge |Z(B\setminus\{i\})|/2\) for every such
deletion. Indeed \(Z(\varnothing)=1\) and the inequalities on
smaller sets bound each \(|Z(B\setminus A)|\) by
\(2^{|A|-1}|Z(B\setminus\{i\})|\). Apply (5), then delete all
positions to obtain (3).

This last step is the finite disjoint-set case of a standard
nonvanishing argument for polymer gases. Compare Bissacot,
Fernández and Procacci, [Theorem 2.4, (2.38)](https://arxiv.org/pdf/1002.3261)
with constant parameter \(\log 2\). The factorial expansion and
its bounds above supply the required weights.

## 2. Interpolation relative to absolute term size

Take \(d_1<\cdots<d_s\). Let \(x_1<\cdots<x_s\) be any positive
integer test orders and put
\[
  g=\min_j(d_{j+1}-d_j),\qquad
  K=\sum_{i=1}^s\prod_{h\ne i}
             \frac{x_i^g+x_h^g}{|x_i^g-x_h^g|}.
\]

**Theorem 2 (distinct degrees).** Some test order has nonzero
factorial moment if \(64K^2 E\le1\). In particular there are at
most \(s-1\) zeros up to \(T\) if
\[
             64s^2(1+2T/g)^{2s-2} E\le1 .                     \tag{6}
\]
The bound in (6) follows by Bernoulli's inequality on the ratio
of the larger order to the smaller. It also guarantees the sharp
window up to \(T\) for each smaller actual support by restriction.

We prove the relative interpolation estimate
\[
              \sum_j|C_j|x_i^{d_j}\le K|p(x_i)|
                        \quad\text{for some }i.                \tag{7}
\]
Together with (4) this proves the theorem.

Let \(V_{ij}=x_i^{d_j}\). All minors in increasing order are
positive, even for strictly increasing real exponents. Indeed an
exponential sum of \(r\) distinct real frequencies with real
coefficients, unless identically zero, has at most \(r-1\) real
zeros counting multiplicity. Divide by the first exponential,
differentiate and use Rolle's theorem inductively. Applying this
at the logarithms of the nodes gives nonsingularity of every
minor, and deforming its exponents to \(0,1,\ldots,r-1\) gives
the sign.

The matrix \(|V^{-1}|\), with entrywise absolute values, also
has positive minors. A minor of \(V^{-1}\) on \(I,J\) equals
the complementary minor of \(V\) on \(J^c,I^c\), divided by
\(\det V\) with sign \((-1)^{\sum I+\sum J}\). This follows by
moving the complementary block to the upper left and taking its
Schur complement, whose inverse is the selected block. The signs
cancel upon multiplying rows and columns by alternating signs,
which gives exactly \(|V^{-1}|\) by the one-entry formula.
Hence \(M=V|V^{-1}|\) has positive entries and positive two-row
minors by Cauchy–Binet.

Write \(b_i=\sum_j|C_j|V_{ij}>0,\ u_i=|p(x_i)|\). Then \(b\le M u\).
Choose \(t_1=1,\ t_{i+1}/t_i=M_{i+1,i}/M_{ii}\). The ratios
\(M_{i+1,j}/M_{ij}\) increase with \(j\), so each column
\(M_{ij}/t_i\) attains its maximum at \(i=j\). If \(b_i>K u_i\)
everywhere, at an index maximizing \(b_i/t_i\) we get
\[
     b_i/t_i < \sum_j M_{ij}b_j/(K t_i)
                 \le (\operatorname{tr}M/K)b_i/t_i.
\]
It remains to show \(\operatorname{tr}M\le K\).

Fix \(j\), holding \(d_j\) fixed. The function
\(L_j(v)=\sum_i(V^{-1})_{ji}x_i^v\) has value one at \(d_j\)
and zero at all the other \(d_k\). These zeros are simple and
exhaust its real zeros by the exponential sum bound. Differentiating
its interpolation equations in the node \(d_k\), \(k\ne j\), gives
\[
      \partial_{d_k} L_j(v)=-L_j'(d_k)L_k(v).
\]
For \(k>j\) the sign of \(L_j'(d_k)\) is \((-1)^{k-j}\), by the
successive crossings from \(d_j\). For \(k<j\) it is
\(-(-1)^{k-j}\). Comparing coefficients, the checkerboard signs
of the inverse show that **each** \(|(V^{-1})_{ji}|\) decreases
when \(d_k\) moves away from \(d_j\) with the other nodes fixed.
Interpolate linearly from \(d_j+(k-j)g\) to \(d_k\) simultaneously
for all \(k\). The nodes stay ordered and all motions are outward.
Thus the contribution \(\sum_i V_{ij}|(V^{-1})_{ji}|\) is bounded
by its value for the arithmetic progression. Translating all
exponents by the same amount leaves every product unchanged by
diagonal row scaling. Consequently the same progression
\(0,g,\ldots,(s-1)g\) bounds all contributions.

For this progression column \(i\) of the inverse gives the
coefficients of \(\prod_{h\ne i}(y-x_h^g)/(x_i^g-x_h^g)\).
Summing their absolute values weighted by the powers of \(x_i^g\)
gives the \(i\)-th product defining \(K\). This proves (7).

## 3. Keeping derivatives together

Continue with distinct degrees. Put \(e_j=d_j-d_1,\ D=e_s\) and
\[
       L=D+\max_i\sum_{h\ne i}
                   \frac{\max(x_i,x_h)}{|x_i-x_h|}.
\]
For each \(\nu\) take any polynomial \(P_\nu\) interpolating
\(P_\nu(e_j)=b_{\nu j}\). Write
\(\|P\|_L=\sum_k |[u^k]P|L^k\) and \(B_\nu=\|P_\nu\|_L\).

**Theorem 3 (polynomial dependence on degree).** Some test order
has nonzero moment if
\[
                   2304s^2 \sum_\nu B_\nu^2/a_\nu\le1 .        \tag{8}
\]
For orders through \(T\), use \(L\le D+2T H_{s-1}\), since
\(|x_i-x_h|\ge|i-h|\). In one variable \(P(u)=u\) works,
proving (1). For offsets affine in total degree, including
decreasing coordinates, the sufficient heights are again
quadratic in \(T\) for fixed offsets. More generally the
exponent of \(T\) in the sufficient heights is at most twice
the largest interpolation degree. The same count of zeros
holds for any actual support of size at least two with the
bound applied to that support.

**Proof.** Set \(q(x)=x^{-d_1}p(x)\), \(\theta=x\,d/dx\).
We claim that at some test order \(x_i\),
\[
         q(x_i)\ne0,\qquad
         |\theta^k q(x_i)|\le 2s L^k |q(x_i)|
                                 \quad\text{for every }k\ge1.  \tag{9}
\]
Write \(A=\det(x_i^{e_j})\), \(\theta_i=x_i\partial_{x_i}\).
The quotient of \(A\) by \(\prod_{i<h}(x_h-x_i)\) is a polynomial
with nonnegative coefficients and individual degrees at most
\(D\). This is the Schur factorization discussed after Theorem
3.46 of Demmel, Dumitriu, Holtz and Koev,
[Accurate and efficient expression evaluation and linear algebra](https://people.eecs.berkeley.edu/~demmel/Demmel_pubs_07_11_final/B15_ActaNumerica08.pdf).
For completeness, write \(y=x_s\), and for \(j=s-1,\ldots,1\)
subtract \(y^{e_{j+1}-e_j}\) times column \(j\) from column
\(j+1\). Expand along the last row and divide out
\(\prod_{i<s}(y-x_i)\). The signs cancel, leaving \(y^{e_1}\)
times a determinant with columns
\(\sum_{k=e_j}^{e_{j+1}-1} x_i^k y^{e_{j+1}-1-k}\).
Multilinearity and induction give the assertion since the
exponent intervals are disjoint and ordered. This induction
allows an arbitrary nonnegative first exponent. The degree
bound follows by multiplication by the Vandermonde.

We obtain
\[
      |(\prod_i\theta_i^{l_i}) A|\le A L^{\sum l_i}
                       \quad(l_i\ge0).                        \tag{10}
\]
Indeed distribute the individual differentiations by Leibniz's
rule. On the nonnegative quotient each differentiation costs at
most \(D\) termwise. Hitting a difference factor from both ends
gives zero. Hitting it one or more times from one end costs at
most \(\max(x_i,x_h)/|x_i-x_h|\) in total, so we may charge
that factor, which is at least one, for **each** hit. Summing
the charges over possible assignments gives (10).

If every row fails (9), select \(k_i\ge1\) with
\(|\theta^{k_i}q(x_i)|>2sL^{k_i}|q(x_i)|\), also possible at a
zero since \(q\ne0\) as a polynomial. Replace row \(V_i\) of
\((x_i^{e_j})\) by
\[
         V_i-\alpha_i\theta_i^{k_i}V_i,\qquad
         \alpha_i=q(x_i)/\theta^{k_i}q(x_i).
\]
The resulting matrix annihilates \(C\). But by row
multilinearity and (10), the relative change of determinant
is bounded by \((1+1/(2s))^s-1<1\). In this expansion the
\(\alpha_i\) are scalars and each differentiation acts on
one row only. This contradiction proves (9).

At this row \(|\sum_j w_j P(e_j)|\le 2s\|P\|_L\) for every
polynomial \(P\). The norm is submultiplicative and
\(B_\nu\ge D_\nu\). For \(0\le r_\nu\le D_\nu\), apply the
bound to the product of \((P_\nu)_{\underline{r_\nu}}\).
Its norm is at most \(\prod_\nu(2B_\nu)^{r_\nu}\).
Every factor in \((\lfloor3B_\nu\rfloor)_{\underline{r_\nu}}\)
is at least \(2B_\nu\). Thus (2) holds with
\(W=2s,\ M_\nu=\lfloor3B_\nu\rfloor\) by (8).

There is also a finite matrix version. With \(V\) as in Section 2,
choose any positive diagonal \(R\), and set
\[
    B'_\nu=\|R^{-1} V\,\operatorname{diag}(b_{\nu j}) V^{-1}R
                                      \|_{\infty\to\infty}.
\]
Then \(576\sum_\nu (B'_\nu)^2/a_\nu\le1\) suffices. Indeed
\(B'_\nu\ge D_\nu\) by the eigenvalues. Choose a largest absolute
coordinate of \(R^{-1}VC\). Applying products of the falling
factorials of the displayed matrices to this vector gives the
same label sums after division by that coordinate. The preceding
norm argument now works with \(W=1\).

## 4. Relation to distance

For columns \(\alpha_j=a+b_j\) put
\(S_{ij}=\sum_\nu(\alpha_{\nu i}-\alpha_{\nu j})^2/
\max(\alpha_{\nu i},\alpha_{\nu j})\), omitting joint zeros.
If \(\max_{i<j} S_{ij}<1/2\), the pair attaining the extremes
in each varying row forces \(a_\nu>D_\nu\), since \(D_\nu\ge1\).
Consequently
\[
       \max S_{ij}\le E\le
       2\sum_\nu D_\nu^2/(a_\nu+D_\nu)\le2\sum_{i<j} S_{ij}.    \tag{11}
\]
Thus (6) includes a neighborhood of coincident columns measured
only by pairwise distances, the term count and the order bound.
For repeated degrees \(p\) can be identically zero. A
[different normalization](SFC_UNIFORM_NEARBY_DEGREE_BLOCKS.md)
handles several such cancellations simultaneously.
