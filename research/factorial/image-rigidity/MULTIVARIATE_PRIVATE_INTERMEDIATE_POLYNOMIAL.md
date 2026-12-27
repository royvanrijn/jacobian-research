# Two divided differences at an intermediate factorial polynomial

Consider the ordinary factorial moments of two distinct monomials with
nonnegative integer exponent columns \(a,b\) of any finite length. Remove
equal rows and orient the columns so the only private row is \((1,0)\).
On the unequal shared rows put \(d_i=|b_i-a_i|\).

**Theorem.** Suppose one of the following holds on these rows.
\[
 \begin{array}{ll}
 \text{All increasing} & \sum_i (a_i-d_i)_+\le\sum_i d_i ,\\
 \text{All decreasing} & \sum_i b_i\le1+\sum_i d_i .
 \end{array}                                                    \tag{1}
\]
Then the moment polynomials of orders \(n,n+1\) are coprime in the
coefficient ratio at every \(n\ge1\) over every characteristic-zero
field.

In the increasing case \(2b_i\ge3a_i\) throughout suffices.
The first bound in (1) also permits compensation between rows. For example
\(x^4 y(a u+bxy^2)\), here with scalar coefficients \(a,b\), has
shared rows \((4,5),(1,3)\), so both sums are three. There is no
order cutoff or dimension bound. For decreasing rows it suffices that
\(\sum_i a_i\ge2\sum_i b_i-1\).

[The cyclic comparison, Theorem 1](MULTIVARIATE_PRIVATE_CYCLIC_COMPARISON.md)
already gives the increasing case with zero on the left. Its telescoping
identity uses factors of an upper moment recurrence. To accommodate
the extra changes in shape we place a polynomial between the two
moments. For increasing rows we extend this intermediate
polynomial by one term. This makes the unused factors available
again. The two comparisons produce positive measures which can
have different supports. The cancellation below needs no ordering
of their masses.

## Two positive measures

For a polynomial \(f\) and a positive measure \(\mu\) of finite
support on \([0,\infty)\), define
\[
   q_\mu(x)=\int f[x,t]\,d\mu(t),\qquad
   f[x,t]=\frac{f(x)-f(t)}{x-t}
\]
with polynomial continuation at coincidence. Zero measures are
allowed. Suppose
\[
       U=f+q_\mu,\qquad L=f-h-q_\nu,\qquad h>0,                 \tag{2}
\]
and both \(U,L\) are nonnegative on \([0,\infty)\). Then they
have no common nonreal zero.

Indeed, at such a zero \(x\), substitution gives
\[
 \begin{split}
 \int\frac{U(t)}{x-t}\,d\nu(t)+\int\frac{L(t)}{x-t}\,d\mu(t)
 &= -\int U[x,t]\,d\nu(t)-\int L[x,t]\,d\mu(t)\\
 &= -q_\nu(x)-q_\mu(x)=h .                                    \tag{3}
 \end{split}
\]
The two iterated divided differences cancel because
\((f[x,s]-f[t,s])/(x-t)\) is symmetric in \(s,t\). This follows
for a monomial of degree \(j\ge2\) by summing \(x^r s^l t^k\)
over \(r+l+k=j-2\), and the difference is zero for lower degrees.
The left side of (3) either vanishes or has imaginary part strictly
opposite in sign to \(\Im x\), a contradiction.

The same conclusion holds when \(U=f-q_\mu,\ L=f-h+q_\nu\).
Now the two iterated differences still cancel, and the final
constant in (3) is \(-h\).

## Producing the measures

Take a degree \(m\) polynomial \(P(z)=\sum_{k=0}^m p_k z^k\)
with \(p_0=1\) and \((k+1)p_{k+1}=G(k)p_k\) for \(0\le k<m\).
Here \(G(w)\) is a positive scalar times a product of factors
\(u+w\) with \(u>0\) or \((v-w)^{-1}\) with \(v>m-1\). Use \(f(x)=x^mP(1/x)\). For any nonnegative
linear combination \(C\) of subproducts, including empty and full
products, there is a positive measure of finite support with
\[
        \sum_{j=0}^{m-1}p_j C(j)x^{m-1-j}=q_\mu(x).              \tag{4}
\]
In fact take one subproduct and use
[identities (3) and (4) of the cyclic comparison](MULTIVARIATE_PRIVATE_CYCLIC_COMPARISON.md#the-common-matrix-and-its-factors).
There \(G=C D\), \(B_C=C(W)S D(W)\) and the first resolvent entry
has the [corner measure](MULTIVARIATE_PRIVATE_STIELTJES_DERIVATIVE.md#the-scalar-spectral-measure)
\(\sigma\) on finitely many nonnegative points. In (3) substitute
\(z=1/x\) and multiply by \(x^{m-1}\). The two terms become
\[
        C(0) f(x)\int\frac{d\sigma(t)}{x-t}
        \quad\text{and}\quad
        -C(0)\int\frac{f(t)\,d\sigma(t)}{x-t}.
\]
This proves (4) with \(\mu=C(0)\sigma\), first for nonreal \(x\)
and then as polynomials. Add the measures with the given weights.
Only positivity for individual subproducts is needed.

## Increasing rows

Set \(m=n+1,\ r_i=\min(a_i,d_i),\ A_i=na_i+r_i\).
Define the intermediate polynomial by
\[
      p_k=\frac1{k!}\prod_i\frac{(A_i+d_i k)!}{A_i!},
 \qquad G(w)=\prod_i\prod_{l=1}^{d_i}(A_i+l+d_iw).
\]
Its coefficients obey the recurrence for (4). Write \(H_j\)
for the actual order \(j\) polynomial normalized to constant term
one. The private factorial cancels the factorial of the first
monomial count, so its coefficient at \(k\le j\) is
\(\prod_i((ja_i+d_i k)!/(ja_i)!)/k!\).
Put \(U(x)=x^mH_m(1/x),\ L(x)=x^mH_n(1/x)\). Both have
nonnegative coefficients.

### Upper order

Put \(s_i=a_i-r_i\) and
\[
             D(w)=\prod_i\prod_{l=1}^{s_i}
                        ((A_i+l)/d_i+w).
\]
The ratio of the actual upper coefficient at \(k\) to \(p_k\)
is \(D(k)/D(0)\). We claim \(D\) is a nonnegative linear
combination of subproducts of \(G\). First match factors of
\(D\) with \(l\le d_i\) to the identical normalized factors
of \(G\) in the same row. The remaining factors of \(D\)
have \(l>d_i\) and \(a_i>2d_i\), hence constant term
\((A_i+l)/d_i>2n+2\). Every spare factor of \(G\) lies on
a row with \(s_i<d_i\), so \(a_i<2d_i\) and its normalized
constant term is at most \(2n+2\). By (1) there are enough
spare factors for an injection. For each match with constants
\(v\ge u\), expand \(w+v=(w+u)+(v-u)\). The resulting terms
are as claimed.

Extend the same recurrence one step to \(p_{m+1}\) and put
\(\widehat f(x)=x f(x)+p_{m+1}\). Apply (4) at size \(m+1\)
to \(D/D(0)\), with measure \(\sigma\) of total mass one
by comparison of leading coefficients. The left side now
includes the term at \(k=m\), giving exactly \(U\). Thus
\[
 U(x)=\int\widehat f[x,t]\,d\sigma(t)
     =f(x)+\int t f[x,t]\,d\sigma(t).
\]
This gives the first identity in (2) with \(d\mu=t\,d\sigma\).
The extension concerns the coefficient recurrence only. The
intermediate shapes \(A_i\) stay fixed, and the argument allows
\(\deg D>m\).

### Lower order

For the lower order list the numbers
\[
         c_j=(A_i-l)/d_i,\qquad 0\le l<r_i
\]
over all rows in any fixed order. The ratio at \(0\le k\le n\)
is \(T(k)=\prod_j c_j/(c_j+k)\). Since \(r_i\le d_i\), the
factors \(c_j+k\) occur, with multiplicity and up to positive
scalars, in \(G(k-1)\). Hence
\[
 K(k-1)=\frac{G(k-1)}k(1-T(k))
        =\sum_j \frac{G(k-1)}{c_j+k}\prod_{l<j}\frac{c_l}{c_l+k}
                                                                  \tag{5}
\]
is a nonnegative combination of subproducts at \(k-1\).
In particular \(p_k(1-T(k))=p_{k-1}K(k-1)\) for \(1\le k\le m\).
Using \(h=p_m T(m)>0\) for the term deleted at \(k=m\), we have
\(f-L=h+q_\nu\) from (4) with \(C=K\).
The argument includes an empty list, for which \(K=0\).

Now (2) excludes a common nonreal zero. For real ratios the even
moment is the integral of a nonzero even power against independent
unit exponential densities and is strictly positive. Both endpoints
of each original homogeneous coefficient polynomial are nonzero.
Thus there is no projective collision over the complex numbers.
The polynomials are rational, so a rational Bézout identity in
the affine ratio gives the conclusion in characteristic zero.

For a check take shared rows \((2,3),(2,4)\) at \(n=1\). We obtain
\[
 \begin{split}
 f&=x^2+120x+16800,\qquad U=x^2+150x+25200,\qquad L=x^2+36x,\\
 q_\mu&=30x+8400,\qquad q_\nu=84x+14640,\qquad h=2160 .
 \end{split}
\]
Here \(A=(3,4)\), \(D(w)/D(0)=1+w/4\) and the list in (5) is
\(3,2,3/2\), so \(T(2)=9/70\).

In the example \((4,5),(1,3)\) at \(n=1\), the three
normalized constants of \(D\) are \(6,7,8\), while those
of \(G\) are \(6,3/2,2\). Thus the extra two factors really
use the second row, even though \(m=2\). Above the first bound of (1) the
polynomial \(D\) has higher degree than every subproduct of
\(G\). The expansion used here then fails. A different
representation of the upper difference would be needed to
extend this argument.

## Decreasing rows

Keep \(m=n+1\) and use \(A_i=na_i+d_i\). Take
\[
  p_k=\frac1{k!}\prod_i\frac{(A_i-d_i k)!}{A_i!},\qquad
  G(w)=\prod_i\prod_{l=0}^{d_i-1}(A_i-l-d_i w)^{-1}.
\]
In each row \(A_i-md_i=nb_i>0\). Thus every pole of \(G\)
is larger than \(m-1\), as required in (4). Use the same
definitions of \(f,U,L\) as for increasing rows, with actual
shared factorial arguments \(j a_i-d_i k\) at order \(j\).

For the lower polynomial the actual coefficient divided by
\(p_k\) is exactly \(G(k)/G(0)\) for \(0\le k\le n\), by
removing \(d_i\) factorial factors per row. Apply (4) at size
\(m\) with \(C=G/G(0)\) to obtain a probability measure
\(\sigma\). Multiplying by \(x\) restores the missing power
of \(x\) in the reversed lower polynomial. Thus
\[
 L(x)=x\int f[x,t]\,d\sigma(t)
     =f(x)-h+\int t f[x,t]\,d\sigma(t),
 \qquad h=\int f(t)\,d\sigma(t)>0 .                             \tag{6}
\]
Here \(f\) has strictly positive constant term and positive
coefficients.

For the upper polynomial the ratio is
\(T(k)=\prod_j(1-k/c_j)\), where the list consists of
\(c_j=(A_i+l)/d_i\) for \(1\le l\le b_i\), since
\(ma_i-A_i=b_i\). List factors with \(l\le d_i\) first.
For \(1\le k\le m\),
\[
 K(k-1)=\frac{G(k-1)}k(1-T(k))
    =\sum_j \frac{G(k-1)}{c_j}\prod_{s<j}(1-k/c_s).             \tag{7}
\]
Each prefix has at most \(\sum_i d_i\) factors by (1).
Match the factors with \(l\le d_i\) to their corresponding
reciprocals in \(G(k-1)\), up to positive scalars. If the prefix
also contains factors with \(l>d_i\), all the factors with
\(l\le d_i\) from the list have already been matched. Every
remaining factor has \(b_i>d_i\), hence \(c_j>2n+2\).
Every spare reciprocal comes from a row with \(b_i<d_i\),
so its normalized denominator is \(1-k/c'\) with
\(c'\le2n+2\). Match each remaining factor to a different
spare reciprocal and expand
\[
           1-k/c_j=(c'/c_j)(1-k/c')+(1-c'/c_j).
\]
Both coefficients are nonnegative. Expanding the prefix and
canceling matched reciprocals gives a nonnegative combination
of subproducts of \(G(k-1)\). Equation (4) therefore gives
\(U=f-q_\mu\) with a positive measure.
Together with (6) this is precisely the reversed sign case of (3).
The same real-axis and field argument completes the proof.

For example with \((3,2),(2,1)\) and \(n=1\) we get
\(A=(4,3)\), \(f=x^2+x/12+1/144\),
\(U=x^2+x/24+1/720\), \(L=x^2+x/6\).
The list in (7) can be taken as \(5,4,6\).
