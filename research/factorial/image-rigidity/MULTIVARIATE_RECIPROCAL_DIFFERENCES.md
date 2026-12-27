# A single change of sign in the reciprocal differences

Consider distinct nonnegative integer exponent columns in any finite
dimension, up to column reversal and insertion of equal rows.

**Theorem.** For either list of rows
\[
 \begin{array}{ll}
 (1,0),\ (1,2),\ (H,H-2) & H\ge3,\\
 (1,0),\ (1,2),\ (K,K-1),\ (K,K-1) & K\ge2
 \end{array}
\]
with integer heights, the ordinary factorial moments at any two
consecutive positive orders have no common projective zero in
the two coefficients over a characteristic-zero field.

The first polynomial can be written \(x y^{H-2}(a u y^2+b x)\).
In the second list set \(H=2K\). The
[split-shift comparison](MULTIVARIATE_SPLIT_FACTORIAL_SHIFTS.md)
gives the cases through \(H=8\) in both lists. In the first list,
the linear coefficient in that proof becomes negative for large orders
already at \(H=9\). The [integer twist theorem](MULTIVARIATE_PRIVATE_ONE_SHARED_UNIT_TWISTS.md)
allows additional rows of sufficiently small combined curvature
but leaves the threshold unevaluated. Here the argument for the
whole interval \(H\ge9\) uses the signs of the differences of successive
normalized coefficients. It requires no Hankel determinants. The finite inequalities
at the end use the [exact checker](verify_multivariate_reciprocal_differences.py).

For context, [Edo and van den Essen, Theorem 3.2 and Proposition 3.5](https://arxiv.org/pdf/1304.3956#page=10)
give a bivariate coprimality reduction and special profiles.
The comparison here concerns three or four variables with
two opposing shared changes. We use the factorial recurrence matrix
of the [cyclic comparison](MULTIVARIATE_PRIVATE_CYCLIC_COMPARISON.md#the-common-matrix-and-its-factors)
and prove the needed sign properties directly.

## A test at the modulus of a root

Take any real polynomials \(P_n,P_m\) of degrees \(n,m=n+1\)
with positive coefficients and constant terms one. Put
\(U(x)=x^mP_m(1/x)\), \(V(x)=x^nP_n(1/x)\).
A necessary condition for a common nonreal root \(\xi\) of
\(U,V\), with \(r=|\xi|\), is that the list
\[
             v_j=r^{-j}[z^j]\left(P_n(z)/P_m(z)\right),\qquad 0\le j\le n      \tag{1}
\]
fails at least one of the following properties. In (1) the
coefficient is taken **after** division.

* Every entry is strictly positive.
* The list is nonincreasing up to some index, then nondecreasing.
  Either part may have length one.

To prove this, put \(Q(t)=U(t)/((t-\xi)(t-\bar\xi))\),
\(q_j=r^j[t^j]Q(t)\), \(s=\sum q_j=Q(r)>0\) and
\(C_i=\sum_{j\le i}q_j\), with \(C_{-1}=0\).
The \(q_j\) may have either sign. Nevertheless
\[
                     0\le C_i+C_{i-1}\le2s.                    \tag{2}
\]
Indeed take \(\xi=r e^{i\theta}\) and write
\(Y(t)=U(rt)/r^2=\sum y_j t^j\).
The generating series of the middle expression is
\[
        \frac{(1+t)Y(t)}{(1-t)(1-2t\cos\theta+t^2)} .
\]
By geometric summation the coefficient of degree \(l\) of the
multiplier of \(Y\) is
\((1-\cos((l+1)\theta))/(1-\cos\theta)\).
This proves nonnegativity. Extend the sum against \(y_j\) from
\(j\le i\) to all \(j\), using the same nonnegative cosine
expression even for \(l=i-j<0\). The cosine terms cancel since
\(Y(e^{i\theta})=0\). The result is \(Y(1)/(1-\cos\theta)=2s\).

Multiplication of \(Q\) by the Laurent series at infinity of
\((x+r)V/U\) gives a polynomial, because the conjugate pair
also divides \(V\). Its coefficient of \(x^{-1}\) is
\(r\sum_{j=0}^{n-1}(v_j+v_{j+1})q_j\), hence zero.
But summation by parts gives
\[
   \sum_{j=0}^{n-1}(v_j+v_{j+1})q_j
      =2s v_n+\sum_{j=0}^{n-1}(v_j-v_{j+1})(C_j+C_{j-1})
      \ \ge\ 2s\min_j v_j>0
\]
under the two properties, by (2). This proves the test.

## Normalization and radius

It remains to consider \(H\ge9,\ n\ge14\), using the
[connected graph theorem](MULTIVARIATE_PRIVATE_ONE_CONNECTED_GRAPHS.md)
for smaller orders. Write
\(l^*=l\) in the first case and \(l^*=2\lfloor l/2\rfloor\)
in the second. In particular \(1^*\) equals one or zero,
respectively. The private factorial cancels the falling factorial
of the binomial coefficient. With rising factorial in the numerator
the normalized polynomial is
\[
   P_j(z)=\sum_{k=0}^j \frac{(j+1)_k}
                   {k!\,\prod_{l=0}^{2k-1}(jH-l^*)}z^k .
\]
In the second case we have also replaced the coefficient
ratio by \(z/4\) at both orders, since each pair of equal
denominator factors contributes a factor four relative to
the original pair of falling factorials.
A common real root is impossible by integration
of the even power against the product of unit exponential densities.
The two projective endpoints have nonzero moments. It suffices to
argue over the complex numbers since a rational polynomial gcd of
one gives a Bézout identity in any characteristic-zero field.

Set
\[
 e=1/m,\quad g=1/(mH(mH-1^*)),\quad H_*=\max(H,10),\quad
 R=\frac2{(1-e-2(1-2e)/H_*)^2}.
\]
A common root of the reversals must satisfy
\[
                            r/g\ge R .                         \tag{3}
\]
Indeed \(r\) is at least the minimum ratio of successive
coefficients of \(P_n\), later over earlier. For this elementary
bound rescale \(P_n\) to nondecreasing coefficients and multiply
by \(1-z\), so the last term dominates beyond the unit disk.
At \(k\to k+1\) set \(t=(k+1)/n\). The ratio divided by \(g\) is
\[
 (1+1/t)\frac{mH(mH-1^*)}{(nH-2k)(nH-2k-1^*)}
 \ \ge\ \frac{1+1/t}{(1-e-2(1-e)(t-1/n)/H_*)^2}.
\]
The right side decreases through \(t=1\). Its logarithmic
derivative is at most \(-1/(t(t+1))+4/(H_*-2t)\le0\).
This gives (3).

## A matrix that preserves the order of the signs

Define
\[
 \begin{split}
  \alpha_l&=\frac{2}{H-l^*e}\quad(0\le l<H),&
  \beta_l&=\frac{2}{(1-e)H-l^*e}\quad(l=0,1),\\
  D(x)&=\prod_{l=0}^{H-1}(1-\alpha_l x)^{-1},&
  B(x)&=\prod_{l=0}^1(1-\beta_l x)^{-1},&
  A(x)&=\prod_{l=0}^1(1-\alpha_l x)^{-1},\\
  T(x)&=(D(x)-1)/x-1,&
  J(x)&=A(x)T(x+e).
 \end{split}
\]
Apparent singularities at zero are removable. These series and
the translates below converge on the grids used, since
\(\beta_1\le 2/((1-e)H-e)<1/3\), \(\max\alpha_l<\beta_0\)
and the arguments do not exceed \(1+e\).

Write \(p_k=[z^k]P_m\) and set
\[
 G(w)=g(m+1+w)A(ew),\qquad \Phi(w)=g A(ew)T(e(w+1)).
\]
Then \((k+1)p_{k+1}=G(k)p_k\). The ratio of lower to upper
coefficients through index \(n\) is \(mD(ek)/(m+k)\),
by moving the \(H\) factors in the denominator product. Therefore
\[
 \frac{P_n}{P_m}=1+z\,\frac{\sum_{k=0}^{n-1}p_k \Phi(k)z^k}{P_m}
                  \pmod {z^{n+1}}.                             \tag{4}
\]

Use matrices of size \(n\) with indices from zero. Let \(S\)
be the unit lower shift, \(W=\operatorname{diag}(0,\ldots,n-1)+S^t\),
\(b\) the first coordinate vector and \(M=SG(W)\).
For \(\mu_j=[z^{j+1}](P_n/P_m)\), (4) gives
\[
             \mu_j=b^t \Phi(W)M^j b,\qquad 0\le j<n .             \tag{5}
\]
Indeed the vector \(v(k)_i=k^{\underline i}\) satisfies
\(Wv(k)=kv(k)\) for \(0\le k<n\) and
\(v(k+1)=b+(k+1)S v(k)\). Hence
\((I-zM)\sum_{k<n} p_k v(k)z^k=bP_m\bmod z^n\).
Apply \(b^t\Phi(W)\) and divide by \(P_m\).
All \(\mu_j>0\). In fact \(T\) has strictly positive Taylor
coefficients, \(\Phi(W)\) has positive first row, and
\((M^j b)_j>0\).

Call an ordered list separated if, after deleting zeros, all
negative entries precede all positive ones. Right multiplication
by a totally nonnegative matrix preserves this property for
row vectors. Indeed write the output as the difference of the
nonnegative contributions from the later and earlier rows.
For two columns the product of the earlier contribution in the
first with the later in the second dominates the reverse product
by the two-row minors. This excludes a positive followed by a
negative. All the total nonnegativity claims here follow by
Cauchy–Binet from nonnegative bidiagonal matrices. In particular
a reciprocal of \(I-cW\) for \(c>0\) with positive diagonal
is totally nonnegative by upper bidiagonal elimination, as in
[the resolvent proof](MULTIVARIATE_PRIVATE_STIELTJES_DERIVATIVE.md#truncate-before-the-last-index).
Thus \(M\) is totally nonnegative, as is
\([b,Mb,\ldots,M^{n-2}b]\) by induction, multiplying the shorter
matrix by \(M\) and prepending \(b\).

We claim that the first \(n-1\) entries of the row
\[
                   b^t \Phi(W)(M-rI)                             \tag{6}
\]
are separated. Since \(M^j b\) vanishes after index \(j\), (5) makes the differences
\(\mu_{j+1}-r\mu_j\) separated too. The initial comparison
\(v_1<v_0\) in (1) follows from \(T(e)<R\), verified below.
This will prove both properties of (1).

For a function \(\Phi\) on the grid the first row of \(\Phi(W)\)
consists of the divided differences \(\Phi[0,\ldots,j]\).
This follows by Newton interpolation because the first row of
\(\prod_{i<j}(W-iI)\) is the coordinate row at \(j\).
Multiplying on the right by \(S\) drops the first entry.
Thus, **through column \(n-2\)**, (6) agrees with the first
row of the function of \(W\) given by
\[
 G(w)\frac{\Phi(w+1)-\Phi(0)}{w+1}-r\Phi(w)
  =g^2 A(ew)F(e(w+1)),\qquad
 F(x)=(1+x)\frac{J(x)-J(0)}x-(r/g)T(x).                       \tag{7}
\]
Here the divided differences of the quotient use the extra node
zero and the other nodes shifted up by one. Upper triangularity
keeps the last entry out of these columns. Only these columns
are needed since \(M^j b\) vanishes after index \(j\).

It suffices that \(F(e)\le0\) and the Taylor coefficients of
\(F\) **from degree one onward** are separated. To see this,
the first row of \(F(e(W+I))\) begins at \(F(e)\). For columns
\(j\ge1\) only positive degrees \(i\) contribute. The matrix of
the first rows of \((W+I)^i\), with rows indexed by \(i\ge0\),
is totally nonnegative by the same induction as for \(M\),
now transposed. Multiply the Taylor coefficients by \(e^i\)
and pass from finite sums to the limit. Finally right multiply
by the totally nonnegative \(A(eW)\), preserving the assertion
on the prefix.

## Comparing complete homogeneous coefficients

Write \(a_i,w_i,c_i,u_i\) for the Taylor coefficients of
\(D,D(e)DB,A,J\), respectively. The product identity
\(D(x+e)A(x)=D(e)D(x)B(x)\) follows by moving the indices by
two and cancelling. Thus
\[
        (x+e)J(x)=D(e)D(x)B(x)-(1+x+e)A(x).
\]
For \(i\ge2\) the coefficient of degree \(i-1\) of \(F\) is
\(a_i(f_i-r/g)\), where
\[
 f_i=\frac{u_{i-1}+u_i}{a_i}
     =L_i+(1-e)\frac{u_i}{a_i}-\delta_i,\quad
 L_i=\frac{w_i}{a_i},\quad
 \delta_i=\frac{c_{i-1}+(1+e)c_i}{a_i}.                         \tag{8}
\]
We will show at each such \(i\) that either \(f_i<R\) or
\(f_{i+1}\ge f_i\). Together with (3) this gives the required
order of signs.

Here are elementary ratio facts used below. For a finite nonempty
list of positive weights \(\gamma\), denote by \(p_i\) the
coefficient of \(z^i\) in \(\prod(1-\gamma_l z)^{-1}\).
Then \(p_{i+1}/p_i\) is nonincreasing, by the two-row minors
of the product of triangular geometric Toeplitz matrices. Each
factor is the inverse of a bidiagonal matrix as above. Also
\((i+1)p_{i+1}/p_i\) is nondecreasing. Indeed \(i!p_i\)
are the moments of a sum of independent exponential variables
of means \(\gamma_l\), so use Cauchy–Schwarz. Finally give
compositions \(k\) of size \(i\) probabilities \(\gamma^k/p_i\).
Then
\[
          (i+1)p_{i+1}/p_i
                 =\sum_l\gamma_l+\mathbb E\sum_l k_l\gamma_l  \tag{9}
\]
by adding one unit in each possible position.

Put \(s_i=a_{i+1}/a_i,\ t_i=w_{i+1}/w_i\).
Equation (9) gives
\[
 \frac{2(H+i)}{H(i+1)}\le s_i\le\frac{2(H+i)}{(1-e)H(i+1)},
 \qquad t_i\ge s_i+\frac{4}{H(i+1)}.                          \tag{10}
\]
For the last inequality, condition on the number \(l\) of units
assigned to the two \(\beta\)'s. The other units have the
\(\alpha\) law at size \(i-l\). For the \(\alpha\) law each
expected count is nondecreasing with size, since
\(\Pr(k_j\ge b)=\alpha_j^b a_{i-b}/a_i\) for \(0\le b\le i\)
and \(s_i\) is nonincreasing. Relative to size \(i\), the loss in
expected weighted counts is at most \(l\max\alpha_j\). The added
weights restore at least this much. Their two constant terms
in (9) add at least \(4/H\).

Also \(\delta_i\) is nonincreasing. Indeed the ratios of the
\(c_i\) are no larger than the corresponding ratios of the
\(a_i\), since multiplying by the remaining geometric series
averages earlier ratios with the current one (with a possible
extra nonnegative numerator term). For the shifted \(c_{i-1}\)
we need \(c_i/c_{i-1}\le s_i\). By (9) the former is at most
\((1+1/i)\alpha_1\), whereas the \(H-1\) weights of \(D\) other than \(\alpha_0\)
already give a ratio at least \((1+(H-2)/(i+1))\alpha_1\).
Adding \(\alpha_0\) can only increase it.

We also have
\[
           \frac{u_{i+1}}{u_i}\ge s_{i+1}
                   \ge\frac{i+1}{i+2}s_i .                      \tag{11}
\]
For \(T(x+e)\), compare the term
\(\binom{j+l}{l}e^l a_{j+l+1}\) in degree \(j\) with the
corresponding one in degree \(j+1\). Their ratio is
\((j+l+1)s_{j+l+1}/(j+1)\ge s_{j+1}\) by the factorial
moment inequality above. Subtracting one in degree zero only
improves the comparison and leaves a positive constant.
Multiplying by \(A\) preserves the lower bound \(s_{i+1}\) by
summing over \(0\le j\le i\) and using \(s_{j+1}\ge s_{i+1}\).

## Two ranges of the index

First suppose
\[
         14H(i+1)(i+2)\ge(H+i)(15(H+i)+28).                    \tag{12}
\]
By (10) and \(e\le1/15\),
\[
  1-\frac{L_i}{L_{i+1}}=1-\frac{s_i}{t_i}
     \ge \frac2{(H+i)/(1-e)+2}
     \ge \frac{(1-e)s_i}{i+2},
\]
where the last step uses (12). By (8) and (11) the possible
loss in the middle term of (8) is at most
\((1-e)u_i/(a_i(i+2))\). Since \(u_i\le w_{i+1}\) by the product
identity, this loss is at most \(L_{i+1}-L_i\).
This proves \(f_{i+1}\ge f_i\).

Otherwise we use an upper bound. We first sharpen the lower
estimate on \(s_i\) to
\[
  s_i\ge\frac{H+i}{i+1}\bar\alpha,\qquad
  \bar\alpha=\frac1H\sum_l\alpha_l
                 \ge\frac2H(1+7e/18).
\]
Indeed in (9) the expected counts are ordered in the same way
as the weights by the displayed tail probabilities. The sum of
the products is at least \(i\bar\alpha\), by summing pairwise
products of differences. The mean of \(l^*\) is at least
\((H-2)/2\), so use \((1-z)^{-1}\ge1+z\). Hence
\[
 \beta_1/\bar\alpha
    \le ((1-10e/9)(1+7e/18))^{-1}\le53/50.
\]
We also need the constant from shifting \(D\).
In the second list \(D(e)(1-e)^2=1\), and in the first
\[
  D(e)(1-e)^2=1+\frac{e^2}{(1-e)H-e}\le 1000/999 .
\]
Thus, using \((1-2e)/(1-e)\ge13/14\),
\[
            \frac R{D(e)}
                 \ge\frac{999/500}{(1-13/(7H_*))^2}.
\]
Let
\[
 P_i^*=\sum_{l=0}^i(l+1)(53/50)^l
             \prod_{j=0}^{l-1}\frac{i-j}{H+i-1-j}.
\]
By (10), convolution with \(B\), and \(\beta_1/\bar\alpha\le53/50\),
we have \(L_i\le D(e)P_i^*\). Therefore
\[
  f_i/D(e)\le P_i^*+\frac{2(H+i)}{H(i+1)}P_{i+1}^*.                 \tag{13}
\]
For \(i\ge8\), (12) holds on \(9\le H\le4i^2/5\). The difference
of its two sides is concave in \(H\), and at the endpoints has
positive coefficients in \(i-8\). Thus take \(H>4i^2/5\).
For \(j=i,i+1\), sum the geometric derivative to get
\(P_j^*\le(1-27j/(25H))^{-2}\) when \(27j<25H\).
Here \(j/H\le45/256,\ i/H\le5/32\), so the right side of
(13) is at most
\[
  \frac{1+(2/9)(1+5/32)}{(1-(27/25)(45/256))^2}<999/500.
\]
At \(2\le i\le7,\ H\ge128\), use instead
\((1+(2/3)(1+7/128))/(1-(27/25)(8/128))^2<999/500\).
In the remaining rectangle \(2\le i\le7,\ 9\le H<128\)
the checker skips (12) and checks in every other case that (13)
is strictly below \((999/500)/(1-13/(7H_*))^2\le R/D(e)\).
This proves the assertion about the coefficients of \(F\).

## The first column and reproduction

It remains to show \(T(e)<R\) and \(F(e)\le0\).
The latter follows by (3) if
\[
 R T(e)-\frac{1+e}{e}\big(A(e)T(2e)-T(e)\big)>0 .              \tag{14}
\]
For \(l=1,2\), cancellation gives
\[
    D(le)=\prod_{j=0}^{2l-1}
            \frac{H-j^*e}{(1-e)H-j^*e},\qquad
    T(le)=\frac{D(le)-1}{le}-1 .
\]
For each choice of starred indices the checker cancels the rational expressions in \(R-T(e)\)
and (14). It sets \(H=9\) (first case only) or \(H=10+x\), with the corresponding
choice of \(H_*\). For each numerator and denominator separately
it sets \(e=1/(15+y)\) and clears the positive power of \(15+y\).
The resulting polynomials have positive constant terms and no
negative coefficients. This verifies the inequalities on the
entire quadrant \(x,y\ge0\), hence completes the proof.

Run the checker from the repository root with CPython 3.12 and
SymPy 1.14.

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_reciprocal_differences.py
~~~

Only (13) on the stated rectangle outside (12) and the two
rational inequalities use computation. The additional sample
checks compare series, signs and gcds directly. The argument
does not assert the two properties in (1) for other supports.

The run checks 616 strict inequalities in the rectangle, 366
nonzero polynomial coefficients, and 30 supplementary cases.
