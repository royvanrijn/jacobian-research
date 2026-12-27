# Two Gamma factors at a zero of a factorial moment

For exponent columns in nonnegative integers let \(Q_m(z)\) be the
factorial moment of order \(m\) with coefficients \(1,z\). Thus a row
\((a_i,b_i)\) contributes the factor \(((m-k)a_i+kb_i)!\) to
\([z^k]Q_m\) in addition to the binomial coefficient. Equal rows
can be omitted.

**Theorem 1 (adjacent orders and shared tails).** Suppose the unequal
rows, up to simultaneous column reversal, are one of the following
cores.

* A single row \((H,H+d)\) with \(H\ge1\) and \(d=1,2\).
* Two rows \((H,H+1),(K,K+1)\) with \(H,K\ge1\) and \(H+K\le40\).

For every \(n\ge1,\ N=n+1,\ t\in\mathbb Z\), the polynomials
\[
                   Q_n(z),\qquad Q_N((N/n)^t z)                \tag{1}
\]
are coprime. A single computable \(\tau_*>0\) works for all these
cores so that ordinary SFC(2) still holds at every order upon
appending any finite list of positive shared rows with
\[
                  \sum_{\rm added}\frac{(b_i-a_i)^2}{\max(a_i,b_i)}
                         <\tau_* .
\]
The added rows can have either sign of the gap and unbounded total
signed gap. The conclusion for the augmented supports is untwisted.
All coprimality statements transfer to every characteristic-zero
field by rational Bézout identities.

The two increasing gaps require a comparison of different Gamma
shapes at consecutive orders. For instance, for two copies of
\((1,2)\) a common zero would force the logarithmic derivative ratio
in (2) to equal \(N/((2n+2)^2 z)\), which has the wrong imaginary
sign. For larger shifts the required value is rational in \(1/z\).
We locate the zeros before testing its sign. This avoids positivity
assumptions on the [symmetric resultant coefficients](MULTIVARIATE_TWO_UNIT_GAP_RESULTANT_SIGN_OBSTRUCTION.md).
For context, [Edo and van den Essen, Proposition 3.5](https://arxiv.org/pdf/1304.3956#page=11)
treat the column pairs \((a,0),(0,1)\) and \((a,0),(a,1)\).
Here both monomials can have a positive
exponent on each of the two changing rows.

## The derivative ratio for unrestricted shapes

With rising factorials put
\[
 P_j(z)=\sum_{k=0}^j\binom jk(a)_k(b)_k z^k,\quad s=a+b,\quad
 p=ab,\quad G(w)=(a+w)(b+w).
\]
Use the **same** \(a,b\) for all these polynomials.

**Theorem 2 (interpolation at one order).** For \(n\ge2,\ a,b\ge(n+1)/2\) real,
\(P_n\) is squarefree. There is a real rational \(h\) mapping the
upper half-plane strictly into the lower half-plane such that at
every zero \(\xi\) of \(P_n\),
\[
                  1+s+\xi P_n''(\xi)/P_n'(\xi)=h(1/\xi).      \tag{2}
\]
All its poles in the finite plane are simple and positive.
Under multiplication of coefficient \(k\) by \(\exp(-t k(n-k)/2)\),
the initial angular velocity of each upper zero is
\(-\Im h(1/\xi)/2<0\).

This covers two increasing unit gaps without a height bound, with
\(a=nH+1,\ b=nK+1\). It also covers a single increasing gap two,
with \(a=(nH+1)/2,\ b=(nH+2)/2\) and variable \(4z\), by pairing
the factors in \((nH+1)_{2k}\). The velocity assertion concerns
\(t=0\) only. At a root it follows by implicit differentiation,
since the derivative of the polynomial with respect to \(t\) at
zero is \((D^2-nD)P_n/2\), where \(D=z\partial_z\).

### Interlacing from a quadratic form

Write \(A_j=G(j),\ B_j=s+2j+1\). Set \(c_{-1}=c_0=0,\ c_1=1\)
and use the recurrence in \(\lambda\)
\[
 c_{j+2}=B_j c_{j+1}-(A_j+\lambda)c_j+\lambda j c_{j-1},
                          \qquad j\ge0.                       \tag{3}
\]
We claim \(h=c_{n+1}/c_n\) works. First,
\(c_j(0)=((a)_j-(b)_j)/(a-b)>0\) for \(j\ge1\), with the
derivative at equality, by substitution. The leading terms of
\(c_{2k+1},c_{2k+2}\) are respectively \((-\lambda)^k\) and
\(d_k(-\lambda)^k\), with \(d_0=B_0\) and
\(d_k=B_{2k}+d_{k-1}-2k>0\) for \(k\ge1\), by (3).

Let \(\lambda>0\) be a zero of \(c_{m+1}\) with \(1\le m\le n-1\).
Take \(u_j=c_j/j!\) for \(0\le j\le m\) and extend by zero on
both sides. Multiply (3) by \(u_j/j!\) and sum over \(0\le j\le m\).
Retaining the one discarded boundary value gives
\[
 -u_m c_{m+2}/m! =
 \sum_{j=0}^m \left(A_j u_j^2-(j+1)B_j u_j u_{j+1}
                   +(j+1)(j+2)u_j u_{j+2}\right)
 +\lambda\sum_{j=0}^m(u_j^2-u_j u_{j-1}).                     \tag{4}
\]
The last sum is strictly positive by the sum of squared differences
with zero endpoints and \(u_1=1\).

The first form is nonnegative. Put \(r=(n+1)/2\). At \(a=b=r\)
it equals
\[
 \tfrac12\sum_{j=0}^{m+1}
  (j u_{j-1}-(j+r)u_j+(j+1)u_{j+1})^2
 +\tfrac12\sum_{j=0}^m ((j+r)^2-j^2-(j+1)^2)u_j^2 .
\]
The last diagonal is concave in \(j\), with values \(r^2-1\)
and \((n^2+2n-3)/4\) at \(0,n-1\). Increasing the shapes adds
\((a-r)(b-r)\sum u_j^2\) and \(a+b-2r\) times
\(\sum ((j+r)u_j^2-(j+1)u_j u_{j+1})\), nonnegative by
\(2xy\le x^2+y^2\).

Thus \(c_m c_{m+2}<0\) at each such zero. Starting with \(c_1,c_2\)
constant positive, the zeros are simple, positive and strictly
interlacing through \(c_{n+1}\). Indeed the first zero of the newer
polynomial precedes that of the older one whenever both have zeros.
Given this ordering, \(c_m\) is positive at the first zero of
\(c_{m+1}\) and alternates sign at its subsequent zeros. Hence
\(c_{m+2}\) has a zero before the first and one in each intervening
interval. If its degree goes up there is also a last zero by the
leading sign. These exhaust its degree, including the initial
linear step. In \(c_{n+1}/c_n\) every pole therefore has positive
residue. The polynomial part is constant or linear with strictly
negative slope in the linear case. For \(n\ge2\) there is a pole
or a linear part, proving the strict mapping assertion.

### Transfer to the moment

Define a linear functional by
\(\mathcal L(y^k)=(-z)^k(a)_k(b)_k\).
Then \(P_j=\mathcal L(x^j)\) for \(x=1-y\), and on all polynomials
\[
                  \mathcal L[(y+zG(y\partial_y))F]=0.
\]
Indeed this holds on monomials. Since \(y\partial_y=(x-1)\partial_x\),
\(G(y\partial_y)x^j=A_jx^j-j B_{j-1}x^{j-1}+j(j-1)x^{j-2}\),
omitting zero terms. Use \(F=\sum_{j=0}^{n-1} c_j x^j/j!\) at
\(\lambda=1/z\). The coefficients below \(n-2\) vanish by (3).
At \(n-2,n-1\) they are \(-z c_n/(n-2)!\) and
\(z(B_{n-1}c_n-c_{n+1})/(n-1)!\). The degree \(n\) term
drops out at a zero \(z=\xi\), leaving
\[
      (n-1)c_n P_{n-2}=(B_{n-1}c_n-c_{n+1})P_{n-1}.
\]
Here \(c_n\ne0\) since \(P_n\) has no nonnegative real zero.
By the binomial coefficients,
\(P_{n-1}=-\xi P'_n/n\) and
\(P_{n-2}=-2\xi P'_n/n+\xi^2P''_n/(n(n-1))\) there.
If \(P_n'=0\) then \(P_n''=0\) as well. This is impossible by
the coefficient identity
\[
                        DP_n=z(n-D)G(D)P_n,                   \tag{5}
\]
whose third derivative coefficient does not vanish at \(\xi\).
A zero of multiplicity at least three would give unmatched lowest
Taylor powers. Division now gives (2).

## Comparing two changing shapes

For the two-row core put \(a=nH+1,\ b=nK+1\) and \(d=H+K\).
Work first at \(t=0\) in (1). A common zero is nonreal since
the even moment is the integral of an even power of a nonzero
real polynomial against independent exponential densities.
This also handles \(n=1\) for any positive rescaling and any
of the cores. Choose an upper common zero \(\xi\), put
\(\lambda=1/\xi\), and abbreviate \(h=h(\lambda)\).
Define
\[
 L(w)=(a+w)_H(b+w)_K,\qquad
 T(w)=\frac{L(N)-L(w)}{N-w}=\sum T_j w^j .
\]
Up to nonzero scalars \(Q_n=P_n\) and \(Q_N=L(D)P_N\), since
the shape increments are \(H,K\). The identities
\[
   P_N=P_n+zG(D)P_n,\qquad (N-D)P_N=N P_n
\]
imply \(P_N(\xi)/(DP_n)(\xi)=\xi h\) by (2). Thus upper vanishing
requires
\[
        L(N)h-N\lambda\sum_{j=1}^{d-1}T_j r_j
             = v(\lambda)h-u(\lambda)=0,                     \tag{6}
\]
where \(r_j=(D^j P_n)(\xi)/(DP_n)(\xi)\). Use \(r_0=0,\ r_1=1,\)
\(r_2=h-s\). Applying \(D^j\) to (5) after dividing by \(z\) gives
\[
 r_{j+3}=(n-s)r_{j+2}+(ns-p)r_{j+1}+np r_j
           -\lambda\sum_{i=0}^j\binom ji(-1)^{j-i}r_{i+1}.     \tag{7}
\]
This defines the polynomials \(u,v\) in (6) by affine dependence
on a formal \(h\). It suffices to prove
\[
             \frac{\Im(u(\lambda)\overline{v(\lambda)})}
                       {\Im\lambda}>0 .                       \tag{8}
\]
Indeed this ensures \(v\ne0\) and \(\Im(u/v)<0\), whereas
\(\Im h>0\). For \(H=K=1\), (6) has \(v=L(N),\ u=N\lambda\).

### Locating the reciprocal zero

Write \(C=(H+1)(K+1),\ M=\lceil C/(d-1)\rceil\). We claim
\[
 \Re\lambda/n^2\le R=d-HK+M,\qquad
 |\Im\lambda|/n^2\le Y=\lceil2\sqrt{C(d+2)}\rceil+M.          \tag{9}
\]
On indices \(0,\ldots,n-1\) let \(W\) have diagonal \(j\) and
superdiagonal one, and let \(F_{j,j-1}=n-j\) with all unlisted
entries zero. With \(p_k=[z^k]P_n\) take the nonzero vector
\(X_j=\sum_k p_k\xi^k k_{\underline{j+1}}\) in falling factorials.
Then
\[
                  X=-\xi G(W)(I-F)X.
\]
To see this, shift the coefficient sum by
\((k+1)p_{k+1}=(n-k)G(k)p_k\).
For \(0\le k<n\) the vector \((k_{\underline j})_j\) is a
\(W\)-eigenvector of eigenvalue \(k\). The factor \(n-k\) kills
\(k=n\), and \((n-k)k_{\underline j}=(n-j)k_{\underline j}
-k_{\underline{j+1}}\). At \(j=0\) use \(P_n(\xi)=0\).

The matrix \(G(W)(I-F)\) has diagonal \(A_j-(n-1-j)B_j\),
subdiagonal \(-(n-j)A_j\), first superdiagonal
\(E_j=B_j-(n-2-j)\), and second superdiagonal one.
Its diagonal is increasing by subtraction and starts at
\(ab-(n-1)B_0\ge n^2(HK-d)\).
For \(0\le j\le n-2\),
\(n(d-1)\le E_j\le n(d+2)\), and \(A_{j+1}\le n^2 C\).
Conjugate by a positive diagonal \(U\), taking \(U^{-1}G(W)(I-F)U\)
with successive ratios \(U_{j+1}/U_j=\sqrt{(n-1-j)A_{j+1}/E_j}\).
The first off-diagonals become skew-symmetric, of entry magnitude
at most \(n^2\sqrt{C(d+2)}\). The second superdiagonal has norm
at most \(n^2 C/(d-1)\) by the product of two successive ratios.
Taking the inner product on a unit eigenvector with eigenvalue
\(-\lambda\) proves (9).

### A finite positivity certificate in the order variable

For any given \(H,K\), set \(\lambda=n^2(R-X-iy)\),
\(X\ge0,\ 0<y\le Y,\ q=y^2\), and write
\(u=U_0+i y U_1,\ v=V_0+i y V_1\) with real polynomials
in \(X,q,n\). Then (8) is equivalent to
\(A=U_0V_1-U_1V_0>0\).

Give \(n,h\) weight one, \(\lambda\) weight two. For \(j\ge1\)
equation (7) gives weight at most \(j-1\) for \(r_j\).
Each \(T_j\) has degree at most \(d-1-j\) in \(n\), by the
divided difference of each power. Thus \(u,v\) have weights at
most \(d+1,d\), respectively. After substitution the degree of
\(A\) in \(n\) is at most \(2d+1\). Before taking the imaginary
part and removing \(y\), the total degree in \(X,y\) of each
product is at most \(\lfloor(d+1)/2\rfloor+\lfloor d/2\rfloor=d\).
So \(D_0=\lfloor d/2\rfloor\) suffices for the degree in \(q\).

The [integer polynomial checker](verify_multivariate_two_gamma_velocity.py)
verifies the following certificate for \(1\le H\le K,\ H+K\le40\).
In
\[
                  (1+w)^{D_0}
          A\left(X,\frac{Y^2 w}{1+w},n\right)                 \tag{10}
\]
all coefficients in the basis
\(X^i w^j\binom{n-1}{k}\) are nonnegative. At \(i=k=0\) both
\(j=0\) and \(j=D_0\) have strictly positive coefficients.
Here the second endpoint tests the value at \(q=Y^2\) by the
leading coefficient in \(w\). The first gives strict positivity
for every finite \(w\ge0\). This proves (8) throughout (9)
at every integer \(n\ge2\).

The checker constructs (6) at formal \(h=0,1\), splits by even
and odd powers of \(y\), and uses the same rectangular array
\(0\le i\le d,\ 0\le j\le D_0\) at each evaluation. The \(k\)-th
forward difference starting at \(n=1\) gives the coefficient
of \(\binom{n-1}{k}\). The \(2d+2\) evaluations are sufficient
by the degree bound, independently of any terminal cutoff.
This completes the untwisted two-row case. For the single row
the untwisted assertion is the [ordinary univariate theorem](ORDINARY_BINOMIAL_RESIDUAL_REGION.md).

## A height-free comparison when one row is (1,2)

**Theorem 3 (one height fixed at one).** The two rows
\((1,2),(K,K+1)\) satisfy ordinary SFC(2) at every order for
every positive integer \(K\), allowing equal rows and simultaneous
column reversal. For \(K\ge40\) the comparison even works if the
second shape increment in \(P_N\) is any integer from zero to \(K\),
keeping the first increment equal to one.

The last assertion is about Gamma shapes. The proof here compares
physical zeros, with no twist. Theorem 1 supplies \(K\le39\).
For \(K\ge40,\ n\ge2\) take \(a=N,\ b=nK+1\). We follow the
second shape one unit at a time, keeping two consecutive first
shapes. The ratio between their normalized values starts at one
and stays in an explicit disk. The case \(n=1\) follows as before
from positivity at real arguments, using independent positive
Gamma variables \(X,Y\) to write \(P_2(z)=\mathbb E(1+zXY)^2\).

### Two bounds at the lower zero

At any lower zero and with the notation of (2) we have
\[
             |\lambda|\le2n^2(K+4),\qquad |h|\ge0.8 nK.       \tag{12}
\]
To sharpen (9), write \(x_j=(j+1)/n,\ e=1/n\). In the conjugated
matrix used there, divide by \(n^2\). The diagonal becomes
\(2Kx_j+3x_j^2-1-e(1-x_j)\), between \(-2\) and \(2(K+1)x_j\).
The squared magnitude at the first superdiagonal is
\[
 (1-x_j)(1+x_j+e)(K+x_j+e)(K+3x_j+2e).
\]
On a unit eigenvector with entries \(v_j\) let
\(\mu=\sum x_j |v_j|^2\). The first two off-diagonals of
distance one contribute a purely imaginary number of modulus
at most \(2\sqrt{(K+1)(K+3)(1-\mu)(1+\mu)}\), by Cauchy–Schwarz
on \(\sqrt{1-x_j}|v_j|\) and \(\sqrt{1+x_{j+1}}|v_{j+1}|\).
Together with the diagonal the modulus is at most \(2(K+2)\),
using either real endpoint. The remaining second superdiagonal
costs at most \(2(K+1)/K\) by (9). This proves the first bound.
For the second, induct on \(c_{j+2}/c_{j+1}\) in (3), starting
at \(B_0\). For \(1\le j\le n-1\) the lower bound is
\[
 nK-\frac{(2(K+1)+2(K+4))n^2}{0.8 nK}
       -\frac{2n^3(K+4)}{(0.8 nK)^2}>0.8 nK .
\]
The term involving \(c_0\) is zero at the first step.

### Tracking the two shapes

Put \(\theta=N-D,\ A=a+N=2N,\ B_j=b+N+j\), using \(B_j\)
locally for the second shifted shape. Define polynomials
\[
 W_0=P_N,\qquad W_{j+1}=(1-\theta/B_j)W_j,\qquad
 Z_j=(1-\theta/A)W_j.
\]
These are scalar multiples of the upper moments with shapes
\((a,b+j)\) and \((a+1,b+j)\), respectively. In the rest of the
proof take their values at the lower zero \(\xi\).
We have \(W_0=Z_0=\xi h(DP_n)(\xi)\ne0\) and
\[
 \begin{split}
 W_{j+1}&=(1-\alpha_j)W_j+\alpha_j Z_j,\quad \alpha_j=A/B_j,\\
 Z_1/Z_0&=1-\lambda/(2B_0 h),\\
 Z_{j+1}&= Z_j+\gamma_j(2Z_{j-1}-W_{j-1}),\qquad
       \gamma_j=-\lambda/(2B_j B_{j-1}),\quad j\ge1.          \tag{13}
 \end{split}
\]
Indeed \(\theta P_N=N P_n\) gives the initial step by applying
\(1-\theta/A\). For \(j\ge1\) compute
\(Z_{j+1}-Z_j=-\theta(A-\theta)(B_{j-1}-\theta)W_{j-1}/
(A B_j B_{j-1})\). By (5) at order \(N\) with the shifted
shapes the numerator before the minus sign equals
\(\lambda(N-\theta)W_{j-1}\), which gives (13).
The identity \(A=2N\) makes the coefficients in this recurrence
particularly simple.

### A disk for the ratio

Until the first vanishing denominator put
\[
      \rho_j=1-W_j/Z_j,\quad r_j=|\rho_j|,\qquad
      \delta_j=Z_{j+1}/Z_j-1.
\]
These are local variables. We will maintain \(r_j<1\) and
\(|\delta_j|\le2.3/K\) up to the last needed step.
We start with \(r_0=0\). By (12),
\(|\delta_0|\le(K+4)/(0.8 K(K+1))<1.35/K\) and
\(r_1\le1.4/K\). For \(1\le j<K\) we have
\[
   \frac{2}{K+1}\le\alpha_j\le\frac3K,\qquad
   |\gamma_j|\le\frac{K+4}{(K+1)^2}\le\frac{1.05}K.
\]
The same bounds on \(\alpha_j\) apply at zero. From (13)
\[
 \delta_j=\gamma_j M_j,\qquad
 M_j=\frac{1+\rho_{j-1}}{1+\delta_{j-1}},\qquad
 \rho_{j+1}=\frac{(1-\alpha_j)\rho_j+\delta_j}{1+\delta_j}.
\]
Thus if the bounds hold through \(r_j,\delta_{j-1}\),
\(|\delta_j|\le2.1/(K-2.3)<2.3/K\), so \(Z_{j+1}\ne0\).
Moreover
\[
  |M_j-(1+\rho_j)|
       =\left|\frac{\alpha_{j-1}\rho_{j-1}-2\delta_{j-1}}
                         {1+\delta_{j-1}}\right|
       \le \frac{7.6}{K-2.3}<0.202 .
\]
Subtract \((1-\alpha_j)\rho_j\) from \(\rho_{j+1}\) and use the
cancellation in \((1+\rho_j)(1-(1-\alpha_j)\rho_j)\). We obtain
\[
 \begin{split}
 K(r_{j+1}-r_j)
 &\le -1.95r_j+1.12(1+0.075r_j+r_j^2+0.202(1+r_j))\\
 &\le f(r_j),\qquad f(r)=1.35-1.63r+1.12r^2 .                \tag{14}
 \end{split}
\]
Here \(1.05/(1-2.3/40)<1.12\).

For clarity, let \(F(r)=\int_0^r dt/f(t)\), which increases since
\(f>0\). Then \(F(r_1)\le1.09/K\). On any increasing step
in (14) the integrand is at most
\(1/((1-1.63/K)f(r_j))\) since \(f'\ge-1.63\) for \(r\ge0\).
Thus the increment in \(F\) is at most \(1/(K-1.63)\), also
valid for decreasing steps. Even at a first crossing of one,
\[
  F(r_j)\le1.09/K+(K-1)/(K-1.63)<1.05<F(1).
\]
For the last inequality bound \(f\) above by its maximum at
the endpoints on each of five equal subintervals of \([0,1]\).
The lower sum for \(1/f\) is
\(1857611821/1753514028>1.05\). This excludes a crossing and
completes the induction. In particular \(Z_K\ne0\) at every
lower zero.

## Nonzero twists

For single rows with \(H+d\ge41\) use the
[reciprocal series theorem](MULTIVARIATE_SHARED_RECIPROCAL_MOTION.md)
since \(d^2/(H+d)\le4/41<1/10\). For all remaining cores let
\(b_i\) be the larger entries and \(d_i\) their positive gaps.
Thus \(b_i\le40,\ \sum d_i\le2\). For two rows also
\(b_1+b_2\le42\). Write the monic reversals as
\[
  Y_m(w)=\sum_{j=0}^m e_{m,j}w^j,\qquad
  e_{m,j}=\binom mj\prod_i
                 \frac{(b_i m-d_i j)!}{((b_i-d_i)m)!}.
\]
A common zero in (1) would give nonreal algebraic integer roots
\(\alpha_m\) of \(Y_m\) with \(\alpha_N/\alpha_n=(n/N)^t\).
As in the [private unit twist argument](MULTIVARIATE_PRIVATE_ONE_SHARED_UNIT_TWISTS.md#two-monic-polynomials),
take \(q=p^s\) with \(p^s\Vert nN\). At every extension of
\(v_p\), normalized by \(v_p(p)=1\), one fixed member of the
pair has valuation at least \(k=s|t|\). For \(t>0\) this is the
order coprime to \(p\), and for \(t<0\) the divisible order.

For this \(m\), set
\[
 C_j=v_p(e_{m,0}/e_{m,j})-k j
    =\sum_i v_p((b_i m)_{\underline{d_i j}})
                  -v_p\binom mj-kj .
\]
It suffices that
\[
                  C_j<\max(0,C_1)\qquad(2\le j\le m).        \tag{11}
\]
Indeed \(Y_m(p^k x)\), divided by the common coefficient power
of \(p\), then has nonzero reduction of degree at most one.
If the linear coefficient is a unit the difference quotient
at two distinct integral roots would be a unit. Otherwise the
constant is a unit and there are no integral roots. Both cases
contradict the two distinct conjugates of the nonreal \(\alpha_m\),
each integral after division by \(p^k\). Condition (11) persists
as \(k\) increases since both \(C_j\) and \(C_j-C_1\) decrease.

### Large prime powers

Choose the largest prime power dividing \(nN\) and suppose
\(q\ge64\), so \(s(p-1)\ge6\). It suffices to take \(k=s\).
Put \(m=m_0+\delta\), where \(p^s\Vert m_0\) and
\(\delta\in\{0,1,-1\}\).

First suppose every \(r_i=d_i j\) is at most \(q-40\).
In a block of length \(r=r_i\) the offsets from \(b_i m_0\)
are \(b_i\delta-\ell,\ 0\le\ell<r\), all of absolute value
less than \(q\). Nonzero offsets therefore give their own
valuations.

* When \(\delta=0\), compare with the linear coefficient.
  The first factor in each block cancels, as do any further
  factors in the length \(d_i\) block. Since
  \(\binom mj/m=\binom{m-1}{j-1}/j\),
  \[
  C_j-C_1\le\sum_i v_p((r_i-1)!)+v_p(j)-s(j-1)
           \le (3/(p-1)-s)(j-1)<0.
  \]
  Here \(v_p(l!)\le(l-1)/(p-1)\) for \(l\ge1\) by the
  factorial floor formula.
* For \(\delta\ne0\), if no offset vanishes in a block its
  cost is at most \(s-1+v_p((r-1)!)\). Remove a term of
  maximal valuation. Each remaining valuation is bounded by
  that of its distance from the removed term, and the product
  of the distances divides \((r-1)!\). If a zero offset
  occurs, then \(b_i\le r-1\) and the cost is at most
  \(s+v_p(b_i)+v_p((r-1)!)\le s+2(r-2)/(p-1)\).
  This last bound works in either case. For a single block
  it is at most \(s+4(j-1)/(p-1)<sj\). For two blocks and
  \(j\ge3\) their sum is at most \(2s+4(j-2)/(p-1)<sj\).
  At \(j=2\) neither length-two block has a zero offset since
  \(b_i\ge2\), giving at most \(2(s-1)\).

Otherwise let \(M_q=\operatorname{lcm}(1,\ldots,q)\).
Since \(nN\mid M_q\), we have \(m^2\le2M_q\). Writing each
block as \(r_i!\binom{b_i m}{r_i}\), the binomial valuation
costs at most \(\lfloor\log_p(b_i m)\rfloor\) by the factorial
floor formula. Using \(p\le2^{p-1}\), we have \(C_j<0\) if
\((q/4)^j>\prod_i b_i m\), with a factor \(m\) per row.
For one block \(j\ge l=\lfloor(q-40)/2\rfloor+1\), and for
two blocks \(j\ge q-39\). Thus it suffices to check
\[
        (q/4)^{2l}>3200 M_q,\qquad (q/4)^{q-39}>882 M_q.
\]
The [twist checker](verify_multivariate_two_gamma_twists.py)
uses the exact lcm for \(64\le q<84\). For \(q\ge84\) use
the [elementary bound](MULTIVARIATE_PRIVATE_UNIT_MATCHED_TANH_GEOMETRIC_AND_INTEGER_TWISTS.md#the-elementary-bound-for-the-largest-prime-power)
\(M_q\le q4^q\). Then \((q/4)^{q-40}>3200 q4^q\) follows
from \(21^{44}>3200\cdot84\cdot4^{84}\) and increase of the
ratio, since its successive multiplier is at least
\((q+1)q/(16(q+1))>1\).

### Remaining orders

If \(q<64\), the checker enumerates all divisors \(n\ge2\)
of \(M_{63}\) up to its square root whose successor also divides
\(M_{63}\). Coprimality of consecutive integers makes this exact.
For every bounded core and each sign of \(t\), it tests (11)
at the exact prime powers of \(nN\) starting at \(|t|=1\).
For a given power it can omit all \(j\) with
\[
          (k-2/(p-1))j>\sum_i\lfloor\log_p(b_i m)\rfloor
\]
by the same block bound. The first successful power proves the
entire remaining ray of twists. For each skipped magnitude it
checks directly that \(Y_n(w),Y_N((n/N)^t w)\) have gcd one
modulo the prime 1009, retaining both degrees. All these cases
have \(n\le35\), so the argument scaling is a unit. This proves
coprimality over the rationals. Reversal of both original
columns changes the sign of \(t\) and preserves the conclusion.

## Stability and replay

For the bounded cores every exceptional set in (1) of the
[ordinary core stability theorem](MULTIVARIATE_ARBITRARY_CORE_TWISTED_TAIL_STABILITY.md#the-finite-set-and-the-stability-constant)
is empty. Take the minimum of its finitely many computable
tolerances and \(1/410\) as \(\tau_*\). For the remaining single
rows the augmented curvature is then below
\(4/41+1/410=1/10\), so the reciprocal series theorem applies.
The tolerance is unevaluated. This finishes Theorem 1.

Run from this directory with CPython 3.12.3 and python-flint 0.9.0.

    python3 verify_multivariate_two_gamma_velocity.py --jobs 4
    python3 verify_multivariate_two_gamma_twists.py

The internal runs checked 400 height pairs, 11,944,576 Newton
coefficients and 800 strict endpoint coefficients in (10).
The twist run covered 947 starts through 561,712,095 and 477
cores, using 481 modular gcds. These are exact integer calculations
with the inputs specified in the checkers. Neither the order nor
the number of appended rows is truncated in Theorem 1.

For two increasing unit gaps with \(H\le K\) the single-row
tolerance also covers \(1/(K+1)<\tau_*\). Together with Theorem 3 this reduces
the untwisted two-row check to \(2\le H\le K,\ 40<H+K,\ K+1\le1/\tau_*\).
The [three-coordinate transfer](MULTIVARIATE_TWO_GAMMA_TRANSFER.md)
settles the untwisted pair at all heights. Equation (2) alone gives no sign for the right side \(u/v\) of (6)
at arbitrary shifts, or a comparison for a general product of
Gamma factors.
