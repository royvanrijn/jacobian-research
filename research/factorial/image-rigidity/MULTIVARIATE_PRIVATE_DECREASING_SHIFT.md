# An extra factor for decreasing shared rows

Consider two distinct monomials with nonnegative integer exponent
columns \(a,b\) of any finite length. Remove equal rows and orient
the columns so that the only private row is \((1,0)\). Suppose that
all the remaining rows are decreasing and shared, and write
\(d_i=a_i-b_i>0\) on those rows.

**Theorem.** If
\[
             \sum_i b_i\le 2+\sum_i d_i ,                        \tag{1}
\]
the ordinary factorial moment polynomials of orders \(n,n+1\)
are coprime at every \(n\ge1\) over every characteristic-zero
field. The sums are over the unequal shared rows.

For example, (1) permits the three rows \((3,2),(3,2),(2,1)\),
and any number of further rows \((2h,h)\). The
[intermediate polynomial theorem](MULTIVARIATE_PRIVATE_INTERMEDIATE_POLYNOMIAL.md#decreasing-rows)
gives the bound \(1+\sum d_i\). To gain the last unit we shift
the lower comparison by one more reciprocal factor. The shift
costs one extra moment. We first show why only the factor being
shifted needs an extra value at the end of the grid.

## One additional moment

Fix \(m\ge2\) and a recurrence
\[
 (k+1)p_{k+1}=G(k)p_k,\quad 0\le k<m,\qquad
 p_0=1,\quad G(w)=C(w)D(w),\quad C(w)=\frac{1}{v-w},\quad v>m ,
\]
where \(D\) is a positive constant times a finite product of
\((u-w)^{-1}\) with \(u>m-1\). For any function \(H\) on the grid
write
\[
 V_H(z)=\frac{\sum_{k=0}^m p_k H(k)z^k}{\sum_{k=0}^m p_k z^k}
                           \pmod {z^{m+1}} .
\]
For a shorter grid truncate both series to the corresponding order.

We claim that \(V_C\) through index \(m\) represents moments of
a nonnegative measure of finite support on \([0,\infty)\).
Let \(W_r\) have diagonal \(0,\ldots,r-1\), ones immediately
above it, and all other entries zero. Let \(S_r\) have ones
immediately below the diagonal and zeros elsewhere. In size \(m+1\)
with first coordinate vector \(e\), take
\[
       B=C(W_{m+1})\,S_{m+1}\,
           \operatorname{diag}\big(D(W_m),1\big).
\]
Then
\[
       [z^j]V_C=C(0)e^TB^je,\qquad 0\le j\le m .                \tag{2}
\]
Indeed first suppose every \(u>m\). We can then extend the
recurrence by one step and use
[identity (3) of the cyclic comparison](MULTIVARIATE_PRIVATE_CYCLIC_COMPARISON.md#the-common-matrix-and-its-factors)
at size \(m+1\). Dividing by the extended series gives (2) with
\(D(W_{m+1})\) in place of the block diagonal. This substitution
affects only the last column. A product starting from \(e\)
advances by at most one coordinate per step because all the
other factors around \(S_{m+1}\) are upper triangular. The last
column is therefore unused up to and including power \(m\).
Both sides of (2) with the block diagonal are rational functions
of the pole parameters with no poles for \(u>m-1,\ v>m\).
The identity on the smaller open set proves it on the entire
stated domain, including repeated parameters.

The matrix \(B\) is totally nonnegative. Indeed each inverse
bidiagonal factor has positive diagonal and is totally nonnegative
by the [bidiagonal factorization](MULTIVARIATE_PRIVATE_STIELTJES_DERIVATIVE.md#truncate-before-the-last-index),
and the shift and block diagonal preserve total nonnegativity.
The [corner measure lemma](MULTIVARIATE_PRIVATE_STIELTJES_DERIVATIVE.md#the-scalar-spectral-measure)
applied to (2) proves the claim.

Now set \(H(w)=G(w)/(v-1-w)\) on \(0,\ldots,m-1\).
Since \(vC(k)-1=k/(v-k)\), the recurrence gives
\[
             V_H(z)=\frac{v V_C(z)-1}{z}\pmod {z^m}.             \tag{3}
\]
In fact the numerators after multiplying by the common series
agree because \(p_k H(k)=(k+1)p_{k+1}/(v-k-1)\) for \(k<m\).
If \(V_C\) has representing measure \(\gamma\) through index
\(m\), then \(V_H\) has representing measure \(v t\,d\gamma(t)\)
through index \(m-1\). No value of \(G(m)\) is needed.

## Placing the intermediate polynomial

By the previous bound it suffices to treat equality in (1). Choose
a row \(j\) with \(b_j>d_j\), which exists by equality. Set
\[
 m=n+1,\qquad \epsilon_i={\bf1}_{i=j},\qquad
 A_i=na_i+d_i+\epsilon_i,\qquad s_i=b_i-\epsilon_i .
\]
The intermediate coefficients and recurrence are
\[
 p_k=\frac1{k!}\prod_i\frac{(A_i-d_i k)!}{A_i!},\qquad
 G(w)=\prod_i\prod_{l=0}^{d_i-1}(A_i-l-d_i w)^{-1},
 \qquad f(x)=\sum_{k=0}^m p_k x^{m-k}.
\]
Here \(A_i-md_i=nb_i+\epsilon_i>0\), so all poles exceed \(m-1\).
The factor indexed by \(j,0\) supplies \(C\) up to a positive
constant, with \(v=A_j/d_j>m\).

Write \(P_r\) for the actual order \(r\) polynomial normalized to
constant term one. The private factorial cancels the falling
factorial from the binomial coefficient, so for \(0\le k\le r\)
\[
        [z^k]P_r=\frac1{k!}\prod_i\frac{(ra_i-d_i k)!}{(ra_i)!}.
\]
As usual put \(U(x)=x^m P_m(1/x)\) and \(L(x)=x^m P_n(1/x)\).

For \(0\le k\le n\), the lower coefficient divided by \(p_k\) is
\(H(k)/H(0)\) with \(H\) from (3). Indeed removing \(d_i\) factorial
factors in each row gives \(G(k)\) up to normalization, and the
additional factor removed in row \(j\) is \(A_j-d_j-d_j k\).
Thus (3) gives a probability measure \(\sigma\) representing
\(V_{H/H(0)}\) through index \(m-1\). By expanding the monomials
in the divided difference \(f[x,t]=(f(x)-f(t))/(x-t)\) we get
\[
 L(x)=x\int f[x,t]\,d\sigma(t)
     =f(x)-h+\int t f[x,t]\,d\sigma(t),\qquad
 h=\int f(t)\,d\sigma(t)>0 .                                    \tag{4}
\]
Positivity uses \(p_m>0\) and the nonnegative coefficients of \(f\).

For the upper coefficient the ratio to \(p_k\) is
\(T(k)=\prod_c(1-k/c)\), where the list has
\(c=(A_i+l)/d_i\) for \(1\le l\le s_i\) since \(ma_i=A_i+s_i\).
Its length is \(1+\sum_i d_i\). Order all entries with \(l\le d_i\)
first. Telescoping gives
\[
 K(k-1)=G(k-1)\frac{1-T(k)}{k}
       =\sum_c \frac{G(k-1)}{c}
           \prod_{c'\ {\rm before}\ c}(1-k/c'),\qquad
                              1\le k\le m .                      \tag{5}
\]
Each prefix has length at most \(\sum d_i\). The list entries
with \(l\le d_i\) cancel, up to positive constants, corresponding
reciprocal factors of \(G(k-1)\). Every remaining prefix entry
has \(b_i>d_i\) and \(l>d_i\), hence \(c'>2n+2\).
Every spare reciprocal at this stage comes from a row with
\(s_i<d_i\). Since \(s_j\ge d_j\), such a row has
\(\epsilon_i=0,\ b_i<d_i\). Its reciprocal has denominator
proportional to \(1-k/c''\) with \(c''\le2n+2\).
Match the remaining prefix entries injectively to spare reciprocals
and expand
\[
          1-k/c'=(c''/c')(1-k/c'')+1-c''/c' .
\]
Thus (5) is a nonnegative linear combination of subproducts of
\(G(k-1)\). The [subproduct representation (4)](MULTIVARIATE_PRIVATE_INTERMEDIATE_POLYNOMIAL.md#producing-the-measures)
at size \(m\) now gives a nonnegative measure \(\mu\) with
\[
             U=f-\int f[x,t]\,d\mu(t),
\]
since \(p_k(1-T(k))=p_{k-1}K(k-1)\). Together with (4)
this is the reversed sign case of the
[two-measure cancellation](MULTIVARIATE_PRIVATE_INTERMEDIATE_POLYNOMIAL.md#two-positive-measures).
Both \(U,L\) have nonnegative coefficients, so a common nonreal
zero is impossible. The even order has no real zero by integration
of a nonzero even power against the positive exponential density.
Nonzero endpoint coefficients and a rational Bézout identity give
the assertion over every characteristic-zero field.
