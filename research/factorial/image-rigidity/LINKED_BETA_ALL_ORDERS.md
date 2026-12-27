# Consecutive coprimality for linked beta moments

**Theorem.** For any nonnegative integers \(H,K\) and any
positive integer \(n\), the ordinary factorial moments at
orders \(n,n+1\) of
\[
                        X_1^H X_2^K (a X_1+b X_2)
\]
have no common projective zero in \((a,b)\) over any
characteristic-zero field. Equal exponent rows may be appended
in any number. Equivalently the [linked beta polynomials](canonical-density/moment_pair_obstructions.md#1-what-would-constitute-a-factorial-counterexample)
\(J_n,J_{n+1}\) are coprime. Indeed the projective substitution
\((a,b)=(z-1,z)\) gives the linked polynomials up to nonzero
scalars. At \(a=b\) the moments are nonzero for \(a\ne0\).

**Corollary.** In any finite dimension ordinary SFC(2) holds if
the sum of the absolute differences of the two exponent columns
is at most two. The comparable case follows from
[two increasing unit gaps and the single-row theorem](MULTIVARIATE_TWO_GAMMA_TRANSFER.md).
In the other case the changing rows must be \((H,H+1),(K+1,K)\).
This is the theorem. No assertion about a regular Euclidean chain,
independent dilations of the moments or extra unequal rows is needed.

## The method

The [earlier elimination](LINKED_BETA_FIXED_DEGREE_REMAINDER.md)
replaces the upper moment at a lower zero by a polynomial of
degree at most \(H+K\). The [limiting sector argument](LINKED_BETA_REMAINDER_LIMITING_SECTOR.md)
identifies a difficulty at the double stationary points. In
particular, uniform strict separation on a fixed closed limiting
region is too much to ask.

Here we change the two shapes by a product of two-by-two
matrices. The resulting comparison has a zero at one corner
of a rectangle at inverse order zero. We move the rectangle
with the inverse order, using both the real and imaginary parts
of the Jacobi matrix bound. After removing that exact corner
value we prove a positive lower bound linear in the distance
from it in the edge and order parameters. To include arbitrarily
large \(K\), a Newton expansion replaces the longer matrix
product by 65 terms and a tail bounded also in first derivatives.

The [axis theorem](LINKED_BETA_ONE_PRIVATE_BOUNDARY_ALL_ORDERS.md)
and [diagonal theorem](GAMMA_QUOTIENT_TRANSFER_AUDIT.md)
allow us to take \(1\le H<K\), by interchanging variables.
The [short orders](LINKED_BETA_LATER_PIVOTS.md#5-consequences-of-the-two-monomial-bounds)
allow \(n\ge14\). The [directed reciprocal comparison](MULTIVARIATE_SHARED_RECIPROCAL_MOTION.md#the-path-and-its-orientation)
applies when \(1/H+1/(K+1)\le1/9\), since the signed sum before
normalization is \(1/H^2-1/(K+1)^2>0\). Thus it remains to prove
\[
 1\le H\le17,\quad K>H,\quad 9(H+K+1)>H(K+1),\qquad n\ge14.   \tag{1}
\]
There are 928 pairs with \(K<90\). For \(K\ge90\) only
\(1\le H\le9\) remain. We use the same test for all orders
in (1).

## The lower root and its moving rectangle

Put \(N=n+1,\ e=1/n,\ w=14 e,\ t=1/K,\ s=1+Ht\).
Use the ratio \(z=a/b\) and let
\[
 P_m(z;\alpha,\beta)
   =\sum_{k=0}^m\binom mk(\alpha)_k(\beta)_{m-k}z^k
\]
with rising factorials. Up to nonzero scalars the two polynomials
are \(P_n(z;\alpha,\beta)\) and \(P_N(z;\alpha+H,\beta+K)\)
for \(\alpha=nH+1,\ \beta=nK+1\). Neither endpoint is a zero.
Work over \(\mathbb C\), which suffices by rational Bézout
identities. At a lower root \(z\) put \(X=K/(1-z)\). This is
finite by coefficient positivity. By conjugation take \(\Im X\ge0\).

Use [the Jacobi strip construction](MULTIVARIATE_OPPOSED_UNIT_JACOBI_STRIP.md#the-jacobi-strip),
which also proves simplicity. The Cayley variable there is
\(1-2tX\). The lower polynomial becomes the degree \(n\) Jacobi
polynomial at parameters \(-\alpha-n,-\beta-n\), with nonzero
normalizations. The [Jacobi recurrence](https://dlmf.nist.gov/18.9#E2)
is used at fixed parameters through index \(n\). It does not
compare the two different parameter pairs at consecutive orders.

Define
\[
 \begin{split}
 L&=((H-1)s+2Ht)/s^2,& R&=(H+1)/(s+2t),\\
 Y(e)&=\frac{2\sqrt{(1-e)(H+2e)(1+2et)(s+t+3et)}}
              {(s+4et)\sqrt{(s+4et)^2-(et)^2}},\\
 A(e)&=\frac{(1-Ht)((s+2t)(3s+4et)-s^2)}
                   {s^2(s+2et)(s+4et)} .
 \end{split}
\]
We have
\[
        L+eA(e)\le\Re X\le R,\qquad 0\le\Im X\le Y(e).         \tag{2}
\]
In fact the diagonal endpoints after transformation are
\[
 \frac K2\left(1-\frac{(1-Ht)(s+2t+2et)}{(s+2et)(s+4et)}\right)
           =L+eA(e),\qquad R .
\]
For the imaginary bound the two off-diagonals contribute at
most twice the largest off-diagonal modulus in the Cayley
variable. This modulus is largest at the last index \(k=n-1\).
Indeed put \(u=k/n,\ a_0=H+1+e,\ b_0=K+1+e,\ T=a_0+b_0\).
The squared modulus is
\[
  \frac{4u(a_0-u)(b_0-u)(T-u)}
              {(T-2u)^2((T-2u)^2-e^2)}.
\]
It increases on \(0<u\le1-e\). In the logarithmic derivative
\(1/u\ge1/(a_0-u)\), the other two negative terms cost at most
\(3/(T-2u)\) together, and differentiating the denominator
contributes at least \(8/(T-2u)\). Substituting \(1-e\) and
scaling by \(K\) gives (2).

Let \(\mathrm i^2=-1,\ C=L+\mathrm iY(0)\) and
\(D=R-L=2(1-Ht)(s+t)/(s^2(s+2t))\).
Choose \(q\) with real part a lower bound for \(A(e)/14\)
and imaginary part an upper bound for \(Y'(e)/14\) on
\(0\le e\le1/14\). Put \(B=Y(0)+\max(0,\Im q)\).
The checker takes these bounds by interval evaluation, rounding the two
components outwards after division by 14, with a single constant \(q\) for each \(H\) on \(0\le t\le1/90\) in
the large-height case. Then (2) is contained in the rectangle
\[
             C+qw+[0,D]-\mathrm i[0,B].                       \tag{3}
\]
Indeed \(0<\Re q,\ D>0\), the top covers \(Y(e)\) by integration,
and the bottom is at or below zero.

## A product with two coordinates

Use \(\mathcal D=z\partial_z,\ \theta=N-\mathcal D\).
At the lower zero we have
\[
 P_N(z;\alpha,\beta)=(z-1)\mathcal D P_n(z;\alpha,\beta)\ne0,
 \qquad
 \theta P_N(z;\alpha,\beta)=-N\mathcal D P_n(z;\alpha,\beta).
\]
Indeed \(P_N=(\beta+n-\mathcal D)P_n+z(\alpha+\mathcal D)P_n\),
and \(\theta P_N=N(\beta+n-\mathcal D)P_n\) by the binomial
coefficients.

At shapes \(\alpha',\beta'\) keep the column
\((P_N,\theta P_N/N)^t\) up to common scalar. Its starting
value may therefore be taken to be \((1,tX)^t\).
The coefficient identity
\(\mathcal D(\beta'+\theta)P_N
=z\theta(\alpha'+\mathcal D)P_N\) gives
\[
 \theta^2P_N=N\beta'tX P_N+
          \big(\alpha'+N-tX(\alpha'+\beta')\big)\theta P_N .
\]
Increasing the second shape acts by \(1+\theta/\beta'\).
Increasing the first acts, up to scale, by \(1-\theta/(\alpha'+N)\).
Both commute with \(\theta\).

First increase the second shape \(K\) times. With \(V_0=(1,tX)^t\)
the resulting recursion is
\[
 \begin{split}
 y_j&=1+e(j+1)t,\qquad
 G_j=\begin{pmatrix}
 0&1+e\\ X y_j&H+1+2e-X(y_j+(H+e)t)
 \end{pmatrix},\\
 V_{j+1}&=(I+tG_j/y_j)V_j\qquad (0\le j<K).                  \tag{4}
 \end{split}
\]
Now increase the first shape \(H\) times. With
\(a_i=H+(i+1)e,\ b=1+e+et\), use the matrices in order
\(i=0,\ldots,H-1\)
\[
       M_i=\frac1{H+1}
        \begin{pmatrix}
         a_i+1+e&-(1+e)\\
         -Xb&X(ta_i+b)
        \end{pmatrix}.                                        \tag{5}
\]
The changed scalar in (5) is positive. Write
\[
   F=\left(\prod_{\ell=1}^{m}(1+e\ell t)\right)
                (1,0) M_{H-1}\cdots M_0 V_K,\qquad
             m=64\quad(K\ge90),\quad m=K\quad(K<90).
                                                                    \tag{6}
\]
Thus a common zero requires \(F=0\). For \(K<90\) the checker
clears (4) and (5) directly. It starts with \(K V_0\), uses
\(K^2 y_j(I+tG_j/y_j)\) and \(K(H+1)M_i\), and divides the
answer by \(K^{2K+H+1}(H+1)^H\).

The exact corner identity is
\[
                             F(0,C)=0                         \tag{7}
\]
where the arguments are \(e,X\). At \(e=0\), \(G_j=G\)
is fixed and \(M_i=I-G/(H+1)\). At \(X=C\) the matrix \(G\)
has a repeated eigenvalue \(\rho=(H+1-sC)/2\), with
\(C=-\rho^2\) and \(s\rho^2-2\rho+H+1=0\). Put
\(p(u)=(1+tu)^K(1-u/(H+1))^H\).
By \((G-\rho I)^2=0\), the first coordinate equals
\[
 p(\rho)+(tC-\rho)p'(\rho)
       =p(\rho)\,\frac{H+1-2\rho+s\rho^2}{H+1-\rho}=0 .
\]
Here \(\rho\) is nonreal, so neither logarithmic derivative
denominator vanishes.

## Compressing an unbounded height

For \(K\ge90\), expand \(V_j=\sum_{\ell=0}^j
 t^\ell j^{\underline\ell} c_\ell\) in falling factorials.
Since \(G_j=G_0+jtJ\), where
\(J=eX\left(\begin{smallmatrix}0&0\\1&-1\end{smallmatrix}\right)\),
the forward difference in (4) gives
\[
 (\ell+1)(1+e(\ell+1)t)c_{\ell+1}
       =(G_\ell-e\ell I)c_\ell+J c_{\ell-1}.
\]
Indeed the forward difference lowers the falling factorial
index with multiplier \(\ell\), and multiplication by \(j\)
raises the index plus the diagonal term \(\ell\).
Use \(c_0=V_0,\ c_{-1}=0\). Hence \(V_K=\sum_{\ell=0}^K d_\ell\)
with \(d_\ell=\prod_{j=0}^{\ell-1}(1-jt)c_\ell\) and
\[
 d_{\ell+1}=
 \frac{1-\ell t}{(\ell+1)(1+e(\ell+1)t)}
 \left[(G_\ell-e\ell I)d_\ell+
                    (1-(\ell-1)t)J d_{\ell-1}\right].          \tag{8}
\]
Use \(d_{-1}=0\). The checker keeps through \(d_{64}\),
multiplying both the term and running sum at index \(\ell\)
by \(\ell!\prod_{i=1}^{\ell}(1+e i t)\) with \(i\) an index.
This gives a polynomial in \(e,X,t\) after (5) and division
by \(64!\), equal to (6) with the indicated truncation.

### The Newton tail and its derivatives

On (3) the checker bounds \(|X-H|<7,\ D,B<7\) and
\[
          |X|<\min(12,1.6(H+1)),\qquad |X-H-1|<6.9 .
\]
For the last two bounds it includes a complex perturbation
of \(X\) of radius \(0.001\). It uses 32 closed subintervals
of \(0\le t\le1/90\), enclosing all of (3) on each.

Allow the same perturbation in \(e\), so \(|e|<0.073\).
In \(\|(p,r)\|=\max(|p|,|r|/8)\), the norms of \(d_j\)
are bounded by \(b_j\) with \(b_{-1}=0,\ b_0=1\) and
\[
 b_{j+1}=\frac{(11+0.074j)b_j+1.1 b_{j-1}}{j+1}.
\]
Indeed \(|1/y_j|\le1/0.999\), and before division by \(y_j\)
the second row of \(G_j\) costs at most
\[
 12(1.073)/8+6.9+0.146+12(0.073+9.073/90).
\]
The first row costs at most \(8(1.073)\) and the norm of
\(J\) is at most \(12(0.073)(1+1/8)\). The term involving
\(J\) is absent at \(j=0\).

Rational iteration gives \(b_{63}<1.36\cdot10^{-13}\),
\(b_{64}<4.08\cdot10^{-14}\). For \(j\ge64\) we have
\(11+0.074j+3(1.1)\le(j+1)/3\), hence
\(b_{64+k}\le5\cdot10^{-14}3^{-k}\) for \(k\ge0\).
The norm of the product in (5) is at most
\[
 \max(1.073+8(1.073)/(H+1),\,1.6(1.18+1.074/8))^H<2000
                  \qquad(1\le H\le9).
\]
The scalar in (6) is at most \(\exp(0.073\cdot2080/90)<6\)
in modulus. Thus the Newton tail in (6) costs at most
\(3\cdot10^{-10}\). By the Cauchy estimate its two first
derivatives in \(X,e\) cost at most \(3\cdot10^{-7}\) each.

## Certifying the edges

Use the real linear functional \(\Phi(Z)=\Re Z+\Im Z/4\).
The four edges of (3) have the form \(X=a+bv+qw\) for
\(0\le v,w\le1\) and
\[
             (a,b)=(C,D),\ (C,-\mathrm i B),\
                      (C+D,-\mathrm iB),\ (C-\mathrm iB,D).
\]
Call the first two edges anchored since \(v=w=0\) gives (7).

Let \(l=\lfloor L\rfloor\) for \(K<90\) and \(l=H\) otherwise.
Use \(Z=X-l\). In (6) after the possible Newton truncation,
substitute \(e=w/14\). Retain terms \(w^i Z^j\) of total
degree at most \(p=\min(38,2(H+K))\). Denote this polynomial
by \(P\). The [checker](verify_linked_beta_all_orders.py)
establishes the following two bounds.

1. For the omitted terms with coefficients \(a_{ijk}\) on
   \(w^iZ^jt^k\), using \(k=0\) for fixed heights,
   \[
        \sum (1+i+2j)|a_{ijk}|\,r^j\,90^{-k}<1/50000 .        \tag{9}
   \]
   Here \(r=7\) for \(K\ge90\). For the smaller heights use
   an upper bound on
   \(\sqrt{(|L-l|+D+|\Re q|)^2+(B+|\Im q|)^2}\).
   In either case \(|Z|,|q|,|b|\le r\).
2. Express \(\Phi(P)\) on each edge in the tensor Bernstein
   basis of degrees \(p,p\) in \(w,v\). Every coefficient,
   except the constant corner coefficient on each anchored
   edge, is greater than \(1/10000-10^{-9}\).

For the second bound the conversion sends \(w^j\) to the
coefficient list \(\binom ij/\binom pj\) at \(0\le i\le p\),
and likewise for \(v\), by the binomial theorem.
The checker first translates \(Z\) by \(a-l\) and then
expands powers of \(qw+bv\) at each total degree.
For \(K<90\) all these tests use exact integer polynomials
and real or complex ball arithmetic directly. The uniform
calculation for \(K\ge90\) is described below.

On the last two edges (9) and the Newton tail bound give
\(\Phi(F)>0\) immediately since \(|\Phi|\le5/4\) in operator
norm and the Bernstein weights form a partition of unity.
On the first two edges, subtract the value at \(w=v=0\) from
each part of the expansion. By (7) the subtracted values
sum to zero. For \(\Phi(P)\) the corner coefficient before
subtraction need not vanish. Its modulus is at most
\((5/4)(1/50000+3\cdot10^{-10})\) by (7) and the omitted
bounds. After subtraction the corner coefficient is zero
and every other coefficient exceeds \(0.000074\). The weight
on these other coefficients is
\[
             1-(1-w)^p(1-v)^p\ge\max(w,v).
\]
For each monomial in (9) the sum of the two first derivative
bounds costs at most \((i+2j)r^j\) times the coefficient bound,
since \(|q|,|b|\le r\). The Newton tail costs at most
\(3\cdot10^{-7}(1/14+|q|+|b|)<3\cdot10^{-6}\)
in that derivative sum. Thus the loss after subtraction is
at most
\[
              (5/4)(1/50000+3\cdot10^{-6})\max(w,v).
\]
This proves \(\Phi(F)>0\) on the entire boundary for \(w>0\).
For each fixed positive order parameter the actual expression
(6) is polynomial in \(X\). The harmonic minimum principle
proves strict positivity throughout (3), excluding a common
root by (2) and (6).

### Interpolation for the nine infinite ranges

Here \(p=38\). The coefficient bound (9) is taken in the full
three-variable polynomial, without specialization of \(t\).
For the edge tests, put \(x=180t-1\). Each Bernstein coefficient
is an analytic function of \(x\) on and inside the ellipse
\(x=(u+u^{-1})/2,\ |u|=4\). To extend a real projection
analytically, conjugate the coefficients of its power series
at real arguments, equivalently using \(\overline{f(\bar x)}\)
for the conjugate term. The displacement \(q\) is fixed on
the entire interval. The nonconstant part of \(B\) uses the
analytic expression for \(Y(0)\).

In fact \(|t|<1/55,\ |s|\ge46/55,\ |s+2t|\ge44/55\),
and \(s+t\) stays in the right half-plane. Direct substitution
gives \(|C|<24,\ |D|<5,\ |B|<11\).
Thus the four vertex values of \(Z=a-l+bv+qw\) at
\(w,v\in\{0,1\}\) have modulus at most 48, using
\(|q|<1,\ l\le9\) and the sharper bound
\[
 |C|\le
 \frac{8(64/55)+18/55+2\sqrt{9(65/55)}}{(46/55)^2}
 <23.2 .
\]
For a vertex with both displacements \(D,-\mathrm iB\)
one can cancel the \(Y(0)\) terms in \(C-\mathrm iB\).
In particular all vertices satisfy the bound 48.
Multiplication in Bernstein form takes weighted averages
of products of coefficients, as follows by multiplying the
binomial basis functions. Degree elevation also takes convex
combinations. Therefore every Bernstein coefficient of
\(w^i Z^j\), \(i+j\le38\), has modulus at most \(48^j\).
The checker verifies
\[
              \sum_{i+j\le38}|a_{ijk}|48^j55^{-k}<10^{26},   \tag{10}
\]
summing over all \(k\) as well, now for the retained terms.
The projected coefficient functions have modulus at most
\(2\cdot10^{26}\) on this ellipse.

For each coefficient use the 64 angles
\(\theta_j=(2j+1)\pi/128,\ 0\le j<64\), evaluating at
\(x_j=\cos\theta_j\). With values \(f_j\), use the interpolant
\[
  \sum_{k=0}^{63} c_k\cos(k\theta),\qquad
  c_k=\frac{2-\mathbf1_{k=0}}{64}
                  \sum_{j=0}^{63}f_j\cos(k\theta_j),
       \qquad x=\cos\theta .
\]
This recovers degrees below 64 by cosine orthogonality.
Every higher cosine aliases to zero or to a signed lower
cosine, by reflection and the sign change under adding 128
to the index. The ellipse bound and Laurent coefficient
estimates in \(u\) bound the true cosine coefficients at
\(k\ge64\) by \(4\cdot10^{26}4^{-k}\).
The total interpolation error on the real interval is
at most twice the sum of these bounds, less than \(10^{-9}\).
The checker encloses the interpolant over 32 closed subintervals
covering \(0\le\theta\le\pi\), using the interval cosine in
each term. The strict lower test is \(1/10000\) before the
interpolation error. This proves the claimed second bound.

## Replay and scope

Run with CPython 3.12.3 and python-flint 0.9.0 from this directory.

    python3 verify_linked_beta_all_orders.py --jobs 6
    python3 verify_linked_beta_all_orders.py --jobs 5 --bits 176

The default precision is 128 bits. The internal checks use integer
polynomial arithmetic before conversion to Arb enclosures, including
the weights in (9) and (10). The final counts at both precisions were

    928 bounded pairs, 9 infinite ranges, 5483794 edge bounds

The count is of Bernstein coefficients, omitting the two handled
by (7) for each pair or range. The Newton tail, interpolation
error and anchored-corner argument are needed in addition to the
arithmetic checks. This proves consecutive coprimality for the
linked family. The [regular-chain question](LINKED_BETA_LATER_PIVOTS.md)
and [other two-monomial profiles](MULTIVARIATE_ALL_DEGREE_REDUCTION.md)
remain separate.
