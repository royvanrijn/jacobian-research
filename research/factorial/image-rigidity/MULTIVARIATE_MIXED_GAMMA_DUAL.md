# A dual comparison for mixed Gamma moments

**Theorem.** Let \(J\ge1\) be any integer. After deleting equal
rows and possibly interchanging the exponent columns, suppose
that the unequal rows consist of \((J+1,J)\) together with
one of the following lists.

* \((H,H+1),(K,K+1)\), where
  \((H,K)\in\{(0,1),(1,1),(1,2),(2,2),(2,3)\}\).
* \((h,h+2)\), where \(1\le h\le5\) is an integer.

Then the ordinary factorial moment polynomials of the two monomials
are coprime at every pair of consecutive positive orders, over
every field of characteristic zero.

The case \(H=0\) has one private unit. All other cases are fully
shared. For example, the theorem covers
\(x^2 y^3 u^J(a u+bxy)\) and \(x^5 u^J(a u+b x^2)\)
for every \(J\ge1\). There is no bound on the number of equal rows.

The method transfers a linear relation at a lower zero to the
higher order. The sign of a logarithmic derivative at the **upper**
zero then tests the relation. This gives a sufficient criterion
for general integer increases of three Gamma shapes. For the
families above a disk containing the candidate zeros suffices.
The estimates below certify the sign on that disk with both
the order and the number of changes of the third shape unbounded.

## The physical disk

Write \(N=n+1,\ e=1/n,\ L=N/n\). The
[short-order results](MULTIVARIATE_ALL_DEGREE_REDUCTION.md#the-residual-implication)
through [terminal fourteen](MULTIVARIATE_TERMINAL_FOURTEEN_ALL_PROFILES.md)
allow \(n\ge14\). For general positive shapes put
\[
 P_m(z)=\sum_{k=0}^m\binom mk(a)_k(b)_k(c)_{m-k}z^k
\]
using rising factorials. At order \(n\) take \(c=nJ+1\).
For two unit gaps take \(a=nH+1,b=nK+1\). At order \(N\)
the increments of \(a,b,c\) are \(H,K,J\).

For gap two set \(H=K=h/2,\ a=nH+1/2,\ b=nK+1\).
The increments are \(\lceil h/2\rceil,\lfloor h/2\rfloor,J\),
with the upper shapes interchanged for odd \(h\). This follows
by splitting \((nh+1)_{2k}=4^k(a)_k(b)_k\).
Thus \(z\) is the second coefficient divided by the first,
multiplied by four for gap two at **both** orders. All suppressed
factorials are nonzero. Neither endpoint can vanish. Coprimality
over the complex numbers suffices by the rational coefficients.

Set
\[
 w=1/(nz),\qquad t=1/J,\qquad
 M=(K+1)\max\{H,(H+1)/(1+t)\},\qquad w=tX=tM v .
\]
At every lower zero,
\[
                              |v|\le1.                         \tag{1}
\]
Indeed reverse the binomial-basis polynomial in \(1/z\) and
compose the factors \((a)_k(c)_{n-k}\) and \((b)_k\), indexed
before reversal. The [beta pencil, (2)](LINKED_BETA_VISHNYAKOVA_PENCIL.md#2-root-radius-and-a-pairwise-obstruction-certificate)
bounds the first reversed radius by
\(\max_{0\le d\le n-1}(a+d)/(c+d)\le
\max\{H/J,(H+1)/(J+1)\}\), since \(a\le nH+1\) and one may
enlarge \(1+d\) to the interval \([0,n]\).
The [single Gamma bound, (2)](MULTIVARIATE_SHARED_UNIT_GAP_GAMMA_NUMERICAL_RANGE.md#the-numerical-range-of-the-upper-moment)
gives \(b+n-1=n(K+1)\) for the other reversed radius.
The [closed disk composition lemma](GAP_TWO_GRACE_GLOBAL_LOCALIZATION.md#1-a-self-contained-closed-disc-convolution-lemma)
multiplies these bounds. Division by \(n\) gives (1).

## Transfer of a relation

This part works for arbitrary positive starting shapes and
arbitrary nonnegative integer increments, with \(n\ge2\).
A common zero is nonreal by even moment positivity. Set
\[
 D=z\partial_z,\quad r=(N-D)/n,\qquad
 A=(a+N)/n,\quad B=(b+N)/n,\quad C=c/n .
\]
Consider the column \(V=(P_N,rP_N,r^2P_N)^{\mathsf T}\), initially
with **unchanged** shapes. At a lower zero the row
\[
             \ell=(-wL,\ w-A-B-C+e,\ 1)                       \tag{2}
\]
annihilates \(V\). In fact with
\(g=(1+a+b+zP_n''/P_n')/n\), the identities in
[mixed Gamma interpolation](MULTIVARIATE_MIXED_GAMMA_INTERPOLATION.md#comparing-the-moments)
give \(wV/(DP_n)=(g-w,-wL,wL(g-A-B-C+e))^{\mathsf T}\).
The derivative is nonzero by that theorem.

The differential equation
\(r(A-r)(B-r)P_N=w(L-r)(C+r)P_N\) follows by comparing
coefficients. In the column replace \(r^3P_N\) using it, so
that applying \(r\) to the column acts at a point by
\[
 S=\begin{pmatrix}0&1&0\\0&0&1\\
 wLC&w(L-C)-AB&A+B-w\end{pmatrix}.
\]
Raising one shape by one multiplies the column up to nonzero
scale by \(dI-S\), where \(d=A,B,-C\), respectively.
The determinants are \(w(d-L)(d+C)\) for \(d=A,B\) and
\(-C(A+C)(B+C)\) for \(d=-C\), all nonzero.
Thus replace the row by \(\ell\operatorname{adj}(dI-S)\)
and increase the corresponding one of \(A,B,C\) by \(e\).
This only uses a pointwise matrix once per step, with the
equation updated before the next step.

Call the final row \((x,y,q)\), allowing any nonzero rescaling.
At an upper zero the first coordinate of the column vanishes,
the second is nonzero and the third divided by the second is
\(A+B-g_+\), with the final \(A,B\) and
\(g_+=(1+a_++b_++zP_N''/P_N')/n\) for the upper shapes.
By [interpolation, (1)](MULTIVARIATE_MIXED_GAMMA_INTERPOLATION.md)
we have \(\Im g_+/\Im w<0\). As
\(y=(g_+-A-B)q\), it suffices to prove
\[
                 \frac{\Im(y\overline q)}{\Im v}>0              \tag{3}
\]
for the nonreal candidates, where \(v\) is any positive multiple
of \(w\). This also rules out \(y=q=0\). The test requires no
division by a polynomial of unknown zero set.

## An unbounded string of shape changes

Return to (1). Work with polynomials in \(v\). Start at \(t\ell\).
To raise the shape at \(A\), put \(U=tC=1+et\), \(G=x+A(y+Aq)\).
The adjugate update is
\[
 (x,y,q)\gets
 \big(X[(t(A-L)+U)x+UL(y+Aq)],\
      (tX-B)G-X(tA+U)(A-L)q,\ G\big).                         \tag{4}
\]
For \(B\) exchange \(A,B\). Perform paired increases first,
alternating \(A,B\), then any excess. Each pair supplies a
factor \(v\) in all entries, since at \(v=0\) the first step
produces \((0,-BG,G)\) and the second kills it. Divide out
one \(v\) per pair. This is safe at all candidates.

Keep the resulting \(A,B\) fixed, put \(s=A+B\),
\(u_j=1+(j+1)et\) and let \(V_j\) now denote the **row
coefficients displayed as a column** after \(j\) increases
of \(c\). Dividing each adjugate by the current \(C^2\) gives
\[
 u_j^2(V_{j+1}-V_j)=t F(u_j)V_j,\qquad
 F(u)=\begin{pmatrix}
 su+tAB-t^2LX&utLX&-u^2LX\\
 -t(s-tX)-u&u(s-tX)&ABu+u^2X\\
 t&-u&0
 \end{pmatrix}.                                               \tag{5}
\]
Write \(F=F_0+uF_1+u^2F_2\). Expand \(V_j\) in
\(t^i j^{\underline i}\) with coefficients \(p_i\), and set
\(d_i=\prod_{l=0}^{i-1}(1-lt)p_i\). Then \(V_J=\sum_{i=0}^J d_i\).
Initialize \(d_0=V_0,\ d_{-1}=d_{-2}=0\). With
\(\alpha_j=e(1-(j-1)t),\ \beta_j=e(1-(j-2)t)\alpha_j\),
\[
\begin{split}
 d_{j+1}=\frac{1-jt}{(j+1)u_j^2}\big\{
 &[F(u_j)-je(u_j+u_{j-1})I]d_j\\
 &+\alpha_j[F_1+(u_j+u_{j-1})F_2-(j-1)e I]d_{j-1}
 +\beta_j F_2 d_{j-2}\big\}.                                 \tag{6}
\end{split}
\]
Indeed the forward difference divided by \(t\) replaces \(p_j\)
by \((j+1)p_{j+1}\), and multiplication by \(u\) replaces it by
\(u_jp_j+ep_{j-1}\). Apply these rules to (5) before incorporating
the product in \(d_j\). Negative indices contribute zero.

## Certifying the sign

The [checker](verify_multivariate_mixed_gamma_dual.py) uses the
exact sum through \(J\) for \(1\le J<64\). For all \(J\ge64\)
it uses the sum through 64 on \(0\le t\le1/64\).
In both parts \(0\le e\le1/14\). We give the error estimates
in detail since the discrete height \(J\) and the shape \(c\)
both vary.

Use \(\|p\|=\sum |p_i|\) for a polynomial in \(v\) and
\(\|(x,y,q)\|=\max(\|x\|,\|y\|,5\|q\|)\). Also use
\(\|p\|_*=\sum(1+i)|p_i|\). Degrees at initialization of
(6) are at most six and increase by at most one per index.

### Tail beyond 64

On the real long range, up to \(j=J-1\), we have
\(1\le u_j\le1+1/14,\ \|X\|\le13,\ |A|,|B|\le5,\ s\le9,\ AB\le20\).
The weighted row sums in (5) give
\(\|F(u_j)\|,\|F_1+(u_j+u_{j-1})F_2\|\le22,\ \|F_2\|\le3\).
Thus (6) bounds \((j+1)\|d_{j+1}\|\) by the dot product of
\[
             (22+.16j,\ 1.6+.006j,\ .016)
\]
with the norms at \(j,j-1,j-2\). At \(j\ge64\), weighting
these three coefficients by \(1,3/2,9/4\) gives at most
\(2(j+1)/3\), by the value at 64 and the slopes.
The checker bounds the last three norms at indices \(62,63,64\)
by a common \(b\) using (6) on a four-by-four subdivision of the
\(t,e\) rectangle. Hence \(\|d_{64+l}\|\le b(2/3)^l\).
For each component the omitted error in \(\|\cdot\|_*\) is
at most \(148b\), since
\(\sum_{l\ge1}(71+l)(2/3)^l=148\).

### Interpolating the finite sum

Use the 84 Chebyshev roots mapped to the \(e\) interval and,
in the long case, also to the \(t\) interval. For either variable
in its filled Bernstein ellipse of parameter four with the other
variable real in range, the finite sum is analytic with norm
at most \(10^{39}\). Here are bounds verifying this assertion.

* For an interval \([0,a_0]\) the ellipse has modulus at most
  \(25a_0/16\) and real part at least \(-9a_0/16\).
  In the long case extend \(M=(K+1)(H+1)/(1+t)\) analytically.
  For short heights \(M\) is fixed. Throughout,
  \(|e|<.112,\ |L|<1.12,\ |t|\le1,\ \|X\|\le13\).
  The shape bounds \(|A|,|B|\le5,\ |A+B|\le9,\ |AB|\le20\)
  follow from the ten starting pairs and their increments.
  The row \(t\ell\) has norm below 40. In (4) each step
  costs at most 300. For example the second entry costs at
  most \(18(1+5+25/5)+13(5+1.12)(5+1.12)/5<300\).
  Removing powers of \(v\) preserves the norm. Thus
  \(\|d_0\|\le40\cdot300^5<10^{14}\).
* For a short height, \(t=1/J\) and \(.95<|u_j|\le1.12\).
  In (5) the first two weighted row sums are at most
  \(14+37t+15t^2\) and \(19+24t+13t^2\), the third at most
  \(5(t+1.12)\). After division by \(|u_j|^2\) each is
  below \(23+60t\). Hence each step costs at most
  \(1+23t+60t^2\le\exp(23t)\). The full product costs
  at most \(\exp(23)\).
* For the long sum through 64 we have \(|t|<.025\),
  \(|1-jt|\le1.57\) for \(0\le j<64\) and
  \(.95<|u_j|\le1.18\). The lower bound uses the real-part
  estimate on the one complex variable. The matrix bounds
  \(22,22,3\) above still hold. For example the second row
  of \(F\) costs at most
  \[
    .025(9+.025\cdot13)+1.18+1.18(9+.025\cdot13)
          +(20\cdot1.18+13\cdot1.18^2)/5<22 .
  \]
  In (6) the multipliers \(|\alpha_j|,|\beta_j|\) when used
  are at most \(.176,.031\). Set \(b_{-2}=b_{-1}=0,b_0=1\)
  and use
  \[
    b_{j+1}=\frac{1.75}{j+1}\big[(22+.27j)b_j+
                  (4+.022j)b_{j-1}+.1 b_{j-2}\big].
  \]
  This majorizes \(\|d_{j+1}\|/10^{14}\) and rational
  iteration gives \(\sum_{j=0}^{64}b_j<10^{24}\).

For clarity, let \(m=84,\ \theta_j=(2j+1)\pi/(2m)\),
\(0\le j<m\). The cosine interpolation matrix has entries
\((2-\mathbf1_{k=0})\cos(k\theta_j)/m\) in row \(k\).
By discrete cosine orthogonality the evaluation weights at a
real point have squared sum at most \(2\), hence absolute sum
at most \(\sqrt{2m}<13\), or \(2m\) for the tensor product.
On one interval the Chebyshev coefficients in the polynomial
norm are bounded by \(2\cdot10^{39}4^{-k}\), by the Laurent
coefficient integral on the circle of radius four under
\(x=(z+1/z)/2\) in the standardized variable. Each higher
cosine aliases at the nodes to zero or a signed cosine of
degree below \(m\), by the formula for \(\theta_j\).
Thus the one-variable interpolation error is at most twice
the sum of the coefficient bounds from \(m\) on. Interpolate
one variable at a time and use the evaluation weight bound
on the first error. Even using \(2m\) in place of 13, the
error in \(\|\cdot\|_*\) per component is at most
\[
              71(1+2m)\frac{4\cdot10^{39}4^{-m}}{1-1/4}
                       <10^{-5}.                              \tag{7}
\]
The factor 71 converts the norms through degree 70.
At every interpolation node keep powers of \(v\) only through
12, measuring the discarded \(\|\cdot\|_*\) directly. Add the
maximum such error times 13 or \(2m\) to (7), and also the
Newton tail for long heights. Denote the resulting bound by
\(\delta\). It applies separately to \(y,q\).

### A real polynomial on the square

On each subinterval of the cosine angles of the interpolation
variables the checker encloses the interpolated coefficient
lists \(Y,Q\) by real balls. Write \(v=\rho\exp(i\theta)\).
The test (3) on these lists equals
\[
 \sum_{j>k}(Y_j Q_k-Y_k Q_j)\rho^{j+k-1}
                           U_{j-k-1}(\cos\theta),             \tag{8}
\]
where \(U_l(\cos\theta)=\sin((l+1)\theta)/\sin\theta\).
Since \(|U_l|\le l+1\), the bilinear form is bounded by the
product of the two starred norms. Allow
\(\delta(\|Y\|_*+\|Q\|_*+\delta)\) for the errors just derived
and an additional
\(\sum_{j>8,\ k<j}(j-k)|Y_j Q_k-Y_k Q_j|\) for the terms of
(8) above index eight.

Convert the rest to tensor Bernstein coefficients of degrees
\(24,7\) in \(\rho,(1+\cos\theta)/2\) on the unit square.
The conversion for \(x^j\) in degree \(d\) has coefficient
\(\binom ij/\binom dj\) at index \(i\), by the binomial
theorem. The checker uses the recurrence for \(U_l(2x-1)\)
and verifies that **every** coefficient exceeds the total
error. The Bernstein basis is nonnegative and sums to one.
This proves (3), completing the proof.

## Replay and scope

Run the following from this directory with python-flint 0.9.0.

```sh
python3 verify_multivariate_mixed_gamma_dual.py --jobs 4 --bits 128
```

The checker covers 630 fixed heights with a full order interval
and ten ranges \(J\ge64\). A zero in its second column encodes
gap two. The last two columns report the largest successful
subdivision size for short heights and the successful size for
the long range, per interpolation angle. The supplementary
160 exact rational tests reverse the original factorial sums
in \(v\), check the final relation modulo the lower polynomial,
and check their gcd. These finite tests are separate from
the uniform proof.

The disk criterion can fail away from the listed cases.
For instance at \((H,K,J,n)=(1,3,1,14)\), (4) and (5)
give \(y_1q_0-y_0q_1=-158462527599885960000/96889010407\)
after removing one factor of \(v\). Thus (3) fails near the
origin. The method would then need additional
localization or a different comparison. Unrestricted mixed
profiles of total absolute gap three remain open here.
