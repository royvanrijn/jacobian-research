# A holomorphic amplitude for each factorial vertex

The [one-order estimate](SFC_UNIFORM_FACTORIAL_DOMINANCE.md)
controls the relative error of an exponential approximation.
When two frequencies nearly agree, even a small fixed error
in each row can hide cancellation. We construct a **single
holomorphic error function of the order** on a disk of radius
proportional to the start, up to an exponentially small remainder.
This gives simultaneous control of all fixed forward differences.
The estimates are independent of dimension. They are used for
[sharp windows with repeated degrees](SFC_SEPARATED_REPEATED_DEGREES.md).

Write \(g(x)=x\log x-x\), with \(g(0)=0\), and sum \(g\) over
coordinates for vectors. Fix a pivot \(a\) and other ordinary
exponent columns \(b_j\), at most \(s\) columns in total,
\(s\ge2\). Put
\[
 S_j=\sum_\nu\frac{(b_{\nu j}-a_\nu)^2}{\max(a_\nu,b_{\nu j})},
 \qquad G=\min_j S_j\ge 2^{20}s^2\log(100s),
\]
omitting joint zeros. For positive integral \(m\), let
\(\mathbb E_A\) denote product Gamma expectation with shapes
\(1+ma_\nu\) and rate one. Put
\[
 Y_j=e^{g(a)-g(b_j)}(X/m)^{b_j-a},\qquad
 Z_m^{[h]}(z)=\left[\mathbb E_A(1+\sum_j z_jY_j)^m\right]_{\le h}
\]
where truncation is by total degree in \(z\). In the factorial
moment of \((c X^a+\sum c_j X^{b_j})^m\), this part of the
multinomial expansion, divided by \(c^m\prod_\nu(ma_\nu)!\),
is \(Z_m^{[h]}\) at
\[
 z_j=\frac{c_j}{c}\,m^{|b_j|-|a|}e^{g(b_j)-g(a)}.
\]

**Amplitude theorem.** For \(n\ge 2^{16}\), \(h=\lfloor n/128\rfloor\),
there are functions \(\Psi(z)\) and \(A_n(t,z)\), holomorphic for
\[
              |z_j|\le e^{S_j/32},\qquad |t-n|\le n/4 ,
\]
such that
\[
            |\Psi|+|A_n-1|\le e^{-G/32}.                         \tag{1}
\]
Here \(\Psi\) is independent of \(n\) and uses only the \(z_j\)
with \(\operatorname{supp} b_j\subseteq\operatorname{supp}a\).
For integers \(n\le m\le 5n/4\) and
\(|z_j|\le e^{S_j/128}\),
\[
         |e^{-m\Psi(z)}Z_m^{[h]}(z)-A_n(m,z)|
                                     \le e^{-nG/16384}.          \tag{2}
\]
No condition on degree differences is involved in this statement.
One may use a smaller common \(G\) satisfying the displayed lower
bound throughout.

## 1. The fixed change of shape

Use active coordinates \(I=\operatorname{supp} a\) and set
\(d_j=(b_j-a)|_I,\ P_j=\sum_{\nu\notin I} b_{\nu j}\),
\(\sigma_j=S_j-P_j\). Restrict \(a\) to \(I\) in active formulas.
Use bilinear pairings and put
\[
 \|w\|^2=\sum_I |w_\nu|^2/a_\nu,\quad
 |w|_*=\sum_I |w_\nu|/a_\nu,\quad
 K_j=g(a+d_j)-g(a)-d_j\cdot\log a .
\]
Then
\[
 K_j\ge\sigma_j/2,\quad \|d_j\|\le \sigma_j+2,\quad
                        |d_j|_*\le2\sigma_j .                    \tag{3}
\]
Indeed \(g''(x)=1/x\) gives the first bound by integration,
also at a zero endpoint by continuity. In an increasing row
\(b/a\le2+(b-a)^2/b\) and \(b\le2a(b-a)\) by integrality.
These give the other bounds by summing, using
\(\|d_j\|^2\le(2+\sigma_j)\sigma_j\).

Let \(J=\{j:P_j=0\}\). Define
\[
 \begin{aligned}
 \beta_j&=z_j\exp(-K_j+d_j\cdot\log(1+v/a)),\\
 B&=1+\sum_{j\in J}\beta_j,\qquad p_j=\beta_j/B\quad\text{for all }j,\\
 v&=\sum_{j\in J}p_jd_j,\qquad
 \Psi=g(a+v)-g(a)-v\cdot\log(a+v)+\log B .
 \end{aligned}                                                     \tag{4}
\]
Use the logarithms continued from positive real arguments.
The fixed point for \(v\) exists and is holomorphic on the stated
polydisk. In fact on \(\|v\|\le10^{-4}\) the log perturbation
of each exponent is bounded by \(2\|v\|\|d_j\|\). For \(j\in J\)
this gives \(|\beta_j|\le e^{-S_j/3}\). Hence \(|B-1|\le s e^{-G/3}\),
and \(\sum_J |p_j|(2+2\sigma_j)^2\le e^{-G/4}\).
The right side of the equation for \(v\) maps the ball into
itself and has derivative norm at most
\(2\sum_J|p_j|\|d_j\|^2+2(\sum_J|p_j|\|d_j\|)^2<1/2\),
by differentiating the quotient. Uniform iteration proves the claim,
with
\[
         \|v\|,\ |v|_*\le\delta=e^{-G/4},\qquad |\Psi|\le 4\delta
\]
by Taylor expansion at \(a+v\). Empty sums and products keep
their usual values, including for the constant pivot.

For complex \(t\) in the disk, put \(b=t(a+v)\) on \(I\).
Use the Gamma functional of shapes \(1+b\) on \(I\), still
with shape one elsewhere, denoted by \(\mathbb E_T\). For complex
shapes use the normalized Gamma integral on the positive ray.
Put
\[
 \begin{aligned}
 \xi(w)&=w\cdot(\log X_I-\log b),\qquad U=\xi(v),\\
 H_j&=\prod_{\nu\notin I:\,b_{\nu j}>0}
            (e X_\nu/(t b_{\nu j}))^{b_{\nu j}},\\
 1+W&=e^{-U}\left(1+\sum_{j\in J}p_j(e^{\xi(d_j)}-1)
                     +\sum_{j\notin J}p_j e^{\xi(d_j)} H_j\right).
 \end{aligned}
\]
Thus at \(t=m\) this last expression is
\(e^{-U}(1+\sum_jz_jY_j)/B\).
Define
\[
 D_t=\left(\prod_I
 \frac{\Gamma(1+b_\nu)t^{-tv_\nu}}{\Gamma(1+ta_\nu)}\right)
                    e^{-t(g(a+v)-g(a))},\qquad
 A_n(t,z)=D_t\sum_{k=0}^h\binom tk\mathbb E_T W^k .             \tag{5}
\]
At \(t=m\), changing shapes back by multiplying by \(e^{-mU}\)
gives the exact identity
\[
 e^{-m\Psi}\mathbb E_A(1+\sum z_jY_j)^m
                     =D_m\mathbb E_T(1+W)^m.                    \tag{6}
\]
In each term the final Gamma arguments have positive real part.
With \(l\) factors from \(1+W\), their real parts on \(I\) are
at least \(1+(m-l)(a_\nu+\Re v_\nu)\).

## 2. A bound for the complex Gamma functional

The [reciprocal Gamma product](https://dlmf.nist.gov/5.8.E2)
gives for \(\Re x>0\)
\[
                     |\psi(1+x)-\log x|\le1/\Re x .              \tag{7}
\]
Indeed in \(\psi(1+x)=\lim_{N\to\infty}
(\log N-\sum_{j=1}^N (x+j)^{-1})\), replace the sum by the
integral from zero to \(N\). The error is at most the integral
of \((\Re x+u)^{-2}\) on the positive ray.
Integrating (7) along each segment from \(ta_\nu\) to
\(t(a_\nu+v_\nu)\) gives \(|\log D_t|\le 2|v|_*\).

We bound products of centered logarithms by differentiating
a Gamma ratio. This avoids taking the absolute mass of a product
of complex measures over an unbounded number of coordinates.
Let \(1\le k\le h\), take a list of at most \(k\) indices,
allowing repetitions, and put
\[
 w=\sum_j\theta_j d_j,\quad 0\le\theta_j\le1,\quad
 \Sigma=\sum_j\sigma_j ,
\]
with sums over that list. For \(\|u\|,|u|_*\le 10^{-2}\sqrt{nk}\)
we claim
\[
 \left|M(w+u)\right|
 =\left|\mathbb E_T e^{\xi(w+u)}\right|
 \le\exp\left(k+\sum_j K_j-\Sigma/3\right).                    \tag{8}
\]
The expectation equals the product of
\(\Gamma(1+b_\nu+w_\nu+u_\nu)/
(\Gamma(1+b_\nu)b_\nu^{w_\nu+u_\nu})\). All segments used
below have \(\Re(b_\nu+w_\nu+u_\nu)>na_\nu/2\), since
\(\Re b_\nu\ge0.74na_\nu,\ w_\nu\ge-ka_\nu\).

First take \(u=0\). Integrating (7) shows that the log modulus
is at most \(2|w|_*/n+\sum_\nu f_\nu(w_\nu)\), with
\[
            f_\nu(x)=\int_0^x\log(1+2y/(na_\nu))\,dy .
\]
For \(y\ge0\) use \(|1+y/b_\nu|\le1+2y/(na_\nu)\).
For \(y<0\) use the reverse bound and reverse the integration.
Convexity, padding the list with zeros, bounds the sum of the \(f_\nu\) by
\(\sum_{j,\nu}f_\nu(k d_{\nu j})/k\).
For each \(j\) the sum over \(\nu\) is
\[
 \frac{g(a+\rho d_j)-g(a)}{\rho}-d_j\cdot\log a
                   \le K_j-(1-\rho)\sigma_j/2,\quad \rho=2k/n,
\]
by the second derivative lower bound in (3).
Also \(2|w|_*/n\le4\Sigma/n\).

For the shift \(u\) the additional log modulus is bounded by
\[
  2|u|_*/n+4\|u\|^2/n+
       \sum_\nu |u_\nu|\,|\log(b_\nu+w_\nu)-\log b_\nu| .
\]
Use (7) and the derivative of the logarithm along the shift.
Writing \(x=|w_\nu|/(na_\nu)\), the last log difference has
modulus at most \(4\min(x,\sqrt x)\), by integrating
\(1/|b_\nu+y|\) along the real increment (a negative one has
\(x\le1/128\)). Consequently the sum of the squared log
differences with weights \(a_\nu\) is at most
\[
 \frac{32}{n}\sum_\nu\frac{w_\nu^2}{na_\nu+|w_\nu|}
 \le\frac{32}{n}\sum_{j,\nu}
            \frac{d_{\nu j}^2}{a_\nu+|d_{\nu j}|}
 \le32\Sigma/n.
\]
Use \(n\ge k\) and Jensen for \(x^2/(a+|x|)\), convex and
increasing in \(|x|\). Cauchy–Schwarz bounds the last sum
in the log modulus estimate by \(0.06\sqrt{k\Sigma}\).
These inequalities prove (8).

## 3. Two logarithms per active perturbation

We show
\[
           |\mathbb E_T W^k|\le ((k/n)e^{-G/16})^k
                                \qquad(1\le k\le h).             \tag{9}
\]
Split \(W\) into the following summands, using
\(\sum_J p_j \xi(d_j)=U\):
\[
 \begin{aligned}
 &-U^2\int_0^1 x e^{-xU}\,dx,\\
 &p_j e^{-U}\xi(d_j)^2\int_0^1(1-x)e^{x\xi(d_j)}dx
                                                   &&(j\in J),\\
 &p_j e^{-U}e^{\xi(d_j)} H_j                       &&(j\notin J).
 \end{aligned}
\]
This is the integral Taylor formula for the exponential, including
\(e^{-U}(1+U)-1\) in the first line. In a product of \(k\)
summands the active exponent is \(\xi(w-\tau v)\) for a list
as in (8) and \(0\le\tau\le k\). For the expectation, insert each logarithm
factor \(\xi(d_j)\) or \(\xi(v)\) by differentiating \(M\)
once at zero in a new parameter, adding that parameter times
the given direction to the argument. Use a separate parameter even for a repeated
factor. For a factor with direction \(l\) choose radius
\[
   \frac{10^{-3}\sqrt{n/k}}{L(l)},\qquad
       L(d_j)=4+2\sigma_j,\quad L(v)=\delta .
\]
These denominators bound both norms by (3)–(4).
The shift from at most \(2k\) circles together with \(-\tau v\)
has both norms at most \(10^{-2}\sqrt{nk}\).
Thus (8) applies. All integrals and derivatives are justified by
the positive real shape margins on these compact parameter sets,
including any fixed log powers at zero. Each pair of logarithms
costs \(10^6(k/n)L(l)^2\) by Cauchy's formula.

On inactive rows the expectation of the product of the
\(H_j\)'s has modulus bounded by the product of
\((2e k/n)^{P_j}\) over its factors. Indeed apply Hölder with
exponent \(k\) and \((k b)!\le(k b)^{kb}\). For \(P_j\ge1\)
this is at most \(20(k/n)e^{-P_j}\) per factor.
By (3)–(4) we have
\[
 |p_j|e^{K_j-\sigma_j/3}\le
                      3|z_j|e^{-\sigma_j/4}.
\]
Hence after extracting \(k/n\) per summand, the sum of the
bounds per slot, including the factor \(e\) from (8), is at most
\[
  e\left(10^6\delta^2+
       10^8\sum_j (4+2S_j)^2 e^{-S_j/4+S_j/32}\right)
                \le e^{-G/16}.
\]
Here \(G\ge10^6\) and \(s\le e^{G/100}\). Expanding the product
and integrating the Taylor parameters now proves (9).
Since \(|\binom tk|\le(5n/k)^k\), (5), (7) and the geometric
sum prove (1). The finite Gamma evaluations, or the same
compact bounds on the defining integrals, give holomorphy.

## 4. Correcting the integer order

For the ratio of pure factorial sizes to their leading exponentials
put
\[
   L_m(x)=\log\Gamma(1+mx)-m(x\log m+g(x)).
\]
For positive integers \(a,b\), (7) gives
\(|L_m(b)-L_m(a)|\le|\log(b/a)|\le 2(b-a)^2/\max(a,b)\)
by integrality. At zero use \(L_m(0)=0\) and
\(0\le L_m(b)\le1+\log(mb)\) by integral comparison for
\(\log((mb)!)\). Thus for \(m\ge2^{16}\),
\[
 \frac1m\left|\sum_\nu(L_m(b_{\nu j})-L_m(a_\nu))\right|
                                  \le S_j/1024 .                \tag{10}
\]

Here is the normalized mixed coefficient bound that we use.
For columns \(a_i\), count proportions \(x_i=k_i/m\), divide
the mixed factorial by the geometric mean of the pure factorials
with weights \(x_i\). Its log is at most
\[
                -\frac m{16}\sum_{i,j} x_i x_j S_{ij},           \tag{11}
\]
where \(S_{ij}\) is the same distance expression for that pair.
This holds for all positive \(m\). Indeed
\(m^{-1}\log\Gamma(1+mx)\) has second derivative
\(m\psi'(1+mx)\ge m/(1+mx)\) by integral comparison in the
differentiated Gamma product. Along a segment between two
columns the summed second derivative is at least \(S_{ij}/2\)
by integrality of the larger entry in each nonconstant row.
The midpoint gap is at least \(S_{ij}/16\). Average over two
independent draws with probabilities \(x_i\), then use convexity
at the mean of their midpoint.

For (2) insert \(\lambda z\), with \(|\lambda|\le e^{G/64}\).
This stays in the polydisk of (1). On the retained part the
pivot proportion is at least \(1-1/128\). By (10)–(11) each
off-pivot slot of type \(j\) costs at most
\[
   \exp(S_j/128+G/64+S_j/1024-(1-1/128)S_j/8)
                     \le e^{-S_j/16}
\]
before the multinomial factor. Hence
\(|Z_m^{[h]}(\lambda z)|\le (1+s e^{-G/16})^m\).

By (6) the two sides compared in (2) agree through degree
\(h\) in \(\lambda\). Indeed \(W=0\) pointwise at \(\lambda=0\),
so each term \(\mathbb E_T W^k\) starts in degree at least
\(k\), also for \(h<k\le m\). This follows by differentiation
under the integral near zero using the shape margins after
(6). Truncation on the left preserves the same coefficients.
The difference has modulus at most \(3e^{0.001m}\) on the disk
by (1) and the slot estimate. At \(\lambda=1\) it is at most
\(3e^{0.001m-G(h+1)/64}\le e^{-nG/16384}\) by the maximum
principle, proving (2).
