# One private unit at small shared curvature by motion of the roots

Delete equal rows, orient the unique private row as \((1,0)\), and let
the other rows be arbitrary pairs \(a_i,b_i>0\) of integers. Write
\(d_i=b_i-a_i\) and
\[
 S=\sum_{\rm shared}d_i^2/\max(a_i,b_i),\qquad
 Q_m(z)=m!\sum_{k=0}^m\prod_{\rm shared}(ma_i+kd_i)!\,\frac{z^k}{k!}.
\]

**Theorem.** If \(S\le 1/50\), all the \(Q_m\) have simple zeros and
\(Q_n,Q_{n+1}\) have disjoint root arguments for every \(n\ge1\).
In particular no two consecutive moments vanish on this support,
over any characteristic-zero field. Indeed independent positive
rescalings preserve separation, and ordinary coprimality over
\(\mathbb C\) yields a rational Bézout identity.

The support cases in [Edo and van den Essen, Proposition 3.5](https://arxiv.org/pdf/1304.3956)
and [Rocks, §3.4 and Theorem 3.24](https://people.math.sc.edu/rocks/BradyRocksSFC2015.pdf)
do not require the following comparison of successive orders with
arbitrary mixed shared rows. The [integer-twist bound](MULTIVARIATE_ONE_PRIVATE_UNIT_ALL_INTEGER_TWISTS.md)
uses an unevaluated absolute cutoff. Here the small-curvature bound
is numerical and applies to angular separation.

We first prove a quantitative inequality for the starting polynomials.
We then turn on the shared factorials continuously. The key to a
uniform perturbation bound is to estimate the **difference** of the
two logarithmic velocities. The order enters that estimate through
the difference of the reciprocal orders.

## A gap for consecutive exponential sections

Put \(E_m(z)=\sum_{k=0}^m z^k/k!\). For two nonzero complex numbers
let \(\delta\) denote their smaller angular distance in radians.

**Lemma.** For \(N=n+1,\ n\ge1,\ E_n(nu)=E_N(Nv)=0\), we have
\[
                 \delta(u,v)>.03\left(|u-v|+n^{-2}\right).       \tag{1}
\]
The expansions in [Kriecherbauer, Kuijlaars, McLaughlin and Miller,
Theorems 4.1 and 4.2](https://arxiv.org/pdf/0709.1213)
describe locations at a single order in two index ranges. We use
the exponential remainder directly to get a comparison at adjacent
orders, including the first roots near the positive ray.

For \(1\le n<256\) the [interval checker](verify_multivariate_private_one_root_flow.py)
isolates all the roots of both polynomials and proves the stronger
inequality
\(4|u/|u|-v/|v||>|u-v|+n^{-2}\) for each pair. The chord on the
unit circle is at most \(\delta\). The coefficients are enclosed
by successive multiplication by \(m/j\) starting from one, and
the polynomial is squarefree by \(E'_m=E_{m-1}\).
We give the analytic argument for \(n\ge256\).

### The remainder and its radial derivative

For \(m\ge256\) set
\[
 \begin{split}
 J_m(z)&=1-e^{-mz}E_m(mz)
        =(z e^{1-z})^m z C_m T_m(z),\qquad C_m=m^m e^{-m}/m!,\\
 T_m(z)&=\sum_{j\ge0} t_{m,j} z^j
        =\int_0^m (1-t/m)^m e^{zt}\,dt,\qquad
 t_{m,j}=\prod_{\ell=1}^{j+1}(1+\ell/m)^{-1},\\
 A_m(z)&=(1-z)T_m(z)=1-\sum_{j\ge0} p_{m,j}z^j,\qquad
 p_{m,j}=(j+1)t_{m,j}/m .
 \end{split}                                                     \tag{2}
\]
These follow by expansion and integration. In particular
\[
 \frac{zJ'_m(z)}{J_m(z)}=\frac m{T_m(z)},\qquad
 C_m\sqrt m>1/2.6,\qquad
 0\le\log(C_m/C_{m+1})\le1/(2m).
\]
For the last bounds use \(C_{m+1}/C_m=e^{-1}(1+1/m)^m\),
\(\log(1+t)\ge2t/(2+t)\) to see that \(C_m\sqrt m\) increases,
and the value at four.

Write \(r=|z|\le1\), \(x=\sqrt m(1-r)\), \(Z=\sqrt m|1-z|\).
The \(p_{m,j}\) sum to one. They are unimodal since for
\(\ell=j+1\) the next term is at least the current one precisely
when \(\ell(\ell+1)\le m\). At the maximum
\(\ell\le1.04\sqrt m\) and
\[
 p_{m,j}\le(\ell/m)\exp[-\ell^2/(2(m+\ell))].
\]
Maximizing the resulting Gaussian bound gives
\(2\max_j p_{m,j}<1.26/\sqrt m\).
Multiplying the series by \(1-z\) and summing absolute differences gives
\[
                       |1-A_m(z)|\le 1.26/Z.                     \tag{3}
\]
For \(x\ge1.35\) there is a second bound
\[
                  |1-A_m(z)|\le1-(1-r)T_m(r)<.29 .               \tag{4}
\]
Indeed \(T'_m(r)\le T_m(r)^2\) by integrating the product of two
copies of the integrand in (2) along lines of constant sum. The
product is at least the integrand at the sum when that sum is
at most \(m\). Integration by parts gives
\(m=(m(1-r)+1)T_m(r)+rT'_m(r)\).
Thus \(c=(1-r)T_m(r)\) satisfies
\(1\le c+c^2/x^2+c(1-c)/(x\sqrt m)\).
The right side is increasing on \([0,1]\) and is less than one
at \(c=.71\).

### Localization at a zero

For every zero of \(E_m(mz)\) we claim
\[
             r>.27,\qquad x>1.36,\qquad Z<2.3x.                 \tag{5}
\]
First \(r\le1\) by the increasing positive coefficients. In general
a polynomial with positive coefficients has root moduli bounded by
the largest ratio of a coefficient to the next one. Scale that
ratio to one and multiply by \(1-z\) to prove this by the triangle
inequality. As \(C_m T_m(1)=J_m(1)<1\), we have
\(r e^{1-\Re z}>1\). This gives \(r>.27\), and also
\(1-r\le\theta\) for \(\theta=|\arg z|\in[0,\pi]\) by
\(-\log r-(1-r)\ge(1-r)^2/2\).

Conjugate into the closed upper half-plane and set
\(y=\sqrt m\,\theta\). The imaginary part of \(T_m(z)\) is
nonnegative, by pairing consecutive half-periods of the sine
against the decreasing nonnegative amplitude in (2), extended by
zero. When \(x\ge1\) its real part is also nonnegative. Indeed the
amplitude is convex since
\(1-(1-t/m)\Re z\ge 1/\sqrt m\), and integration by parts
reduces the cosine integral to the same sine test.
At a zero the phase
\[
               m(\theta-r\sin\theta)+\theta+\arg T_m(z)
\]
is a positive multiple of \(2\pi\), using \(\arg T_m\in[0,\pi]\).

If \(x\le1.36\), then \(r\ge.915\). The first two terms of this
phase are at most \(xy+y^3/96+y/16\). Hence \(y>2\).
In fact \(y>3\). For \(2<y\le3\) and \(x\ge1\) use the bound
\(\pi/2\) for the last term. For \(x<1\), use \(Z>1.90\) and
(3) to bound that term by \(\pi/2+\arcsin(1.26/1.90)\).
Both give phase less than \(2\pi\).
Here and below use \(Z^2=x^2+4mr\sin^2(\theta/2)\).

Consequently \(Z>2.86,\ |A_m(z)|>.55\), and
\[
 \log|J_m(z)|\ge mr(1-\cos\theta)
   -x^2/2-x^3/(3\sqrt m\,r)-\log(2.6 Z/(.55r)).
\]
For fixed \(m,r\) the right side increases in \(Z>1\) since
the first term is \((Z^2-x^2)/2\). At \(y=3\) use
\(Z\le3.30\) and
\(mr(1-\cos\theta)\ge .915(4.5-81/(24\cdot256))\).
The resulting lower bound exceeds .28, contradicting \(J_m=1\).

Finally (4) and \(|J_m|=1\) imply
\[
       Z^2\le 2x^2+2x^3/(3\sqrt m\,r)+2\log(2.6Z/(.71r)).
\]
The log estimates here use
\(-\log r-(1-r)\le(1-r)^2/2+(1-r)^3/(3r)\).
The inequality fails at \(Z=2.3x\) and hence above it. For
\(1.36\le x\le2.5\) use \(r\ge.84\), and for \(x\ge2.5\)
use \(r\ge.27\). In each range substitute the lower bound on
\(r\) in \((1-r)/r\) and in the logarithm, then bound the log
divided by \(x^2\) at the left endpoint. This proves (5).

### Comparing the orders

At either root \(z\) of order \(m\in\{n,N\}\), with \(x\) taken
at that order, we have
\[
           \left|\log |J_N(z)/J_n(z)|\right|\le3.2 x/n.           \tag{6}
\]
For the \(T\) ratio use
\[
 |T_N(z)-T_n(z)|\le 2/(en|1-z|).
\]
Indeed \(t_{N,j}-t_{n,j}\) is nonnegative, unimodal and at most
\(1/(en)\). Unimodality follows by differencing in \(j\), since
\(p_{N,j}/p_{n,j}\) increases. For the bound differentiate at
real \(m\), using
\(m\partial_m t_{m,j}\le -t_{m,j}\log t_{m,j}\le1/e\).
Sum the absolute differences as in (3). Since at either order
\(\sqrt n(1-r)>1.35\), (4) bounds the absolute log modulus
change of \(T\) by \(1.09/n\). The \(C\) change costs at most
\(.5/n\). The remaining term in (6) is
\(\log |z e^{1-z}|\), positive and at most
\(\log(2.6\cdot2.3 x/(.71r))/m\) by (2), (4), (5).
Use the same two ranges of \(x\) as in (5) to obtain (6).

Suppose (1) fails. Write \(l=|\log(|u|/|v|)|\). Then
\[
 \delta\le .03(l+\delta+n^{-2}).
\]
We show that \(D=N-nu/v\) satisfies \(|D-1|\le14/\sqrt n\).
This follows directly if \(l<10/n^2\). Otherwise
\(\delta\le.035l\). Join the outer root \(z_0\) to the inner
one by \(z=z_0\exp((-1+i\lambda)t)\), \(0\le t\le l\),
\(|\lambda|\le.035\). On this path
\[
   |1-z|\le 2.35(1-|z|).
\]
Indeed (5) applies at \(z_0\), and the path length to \(z\)
is at most \(1.001(|z_0|-|z|)\). At the order \(k\) of the
inner root, (4) holds everywhere on the path. By (2),
\[
 -\frac{d}{dt}\log|J_k(z)|
 = k\Re\frac{(1-i\lambda)(1-z)}{A_k(z)}
 \ge .235 k(1-|z|).
\]
In fact if \(|1-A|\le q=.29\) then \(1/A\) lies in the disk
of center \(1/(1-q^2)\) and radius \(q/(1-q^2)\).
The displayed lower bound follows from
\(1-.035\cdot2.35-.29\cdot2.35\cdot1.001>.235\).
Integrate and use (6) at \(z_0\), of order \(m\), to get
\[
 .235 k l(1-|z_0|)\le3.2\sqrt m(1-|z_0|)/n.
\]
Thus \(1.001l<.001\) and
\(|D-1|\le n\cdot1.001l e^{1.001l}\le14/\sqrt n\), using
\(\sqrt{N/n}\le\sqrt{257/256}\).

### The short integral between the roots

Integrate the derivative of \(1-e^{-w}E_n(w)\) from \(nu\) to
\(Nv\). The increment is exactly \(e^{-Nv}(Nv)^N/N!\).
The substitution \(w=Nv-vt\) gives
\[
                  1=\int_0^D (1-t/N)^n e^{vt}\,dt.              \tag{7}
\]
Write \(D=X+iY\), \(r=|v|\), \(\theta=|\arg v|\). Since
\(n|u-v|=r|D-1|\), our contrary assumption gives
\[
 |Y|\le (n+.875)\delta\le .031(14r/\sqrt n+1/n)
                       <.45r/\sqrt n < .04 .
\]
We have \(.125\le X\le1.875\). On \([0,X]\) the modulus
\(F(t)=(1-t/N)^n e^{t\Re v}\) decreases from one, since
\(r<n/N\) by (5). On the vertical segment from \(X\) to \(D\)
the modulus is at most \(1.05 F(X)\). The ratio is at most
\(\exp(|Y|+nY^2/(2(N-X)^2))\). Hence \(X>.95\) by (7).
Also \(\Re v>0\), since otherwise the integral is bounded by
\(\int_0^{1.88} e^{-nt/N}dt+1.05\cdot.04<1\).

Put \(b=|\Im v|\). On the real segment the imaginary part has
constant sign and \(\sin(bt)\ge .50 bt\) because \(bt\le1.88\).
For (7) to be real forces
\(1.05|Y|F(X)\ge .50 b X^2 F(X)/2\), so \(|Y|>.21 b\).
Here \(b>0\) since the positive ray is zero-free.
Consequently \(\sin\theta<.45/(.21\sqrt n)\), so
\(\theta<.14\). Now \(\sin(bt)\ge.98bt\) gives
\(|Y|>.41 b\). This contradicts \(|Y|<.45r/\sqrt n\), since
\(\sin\theta\ge.99\theta\) and
\(\theta\ge1-r>1.36/\sqrt N\). This proves (1).

## Turning on the factorial weights

We give all estimates for \(m\ge1\). Put \(h=1/m\).
After a positive change of variable and a scalar normalization, the
polynomial at time \(t\in[0,1]\) has the form
\[
 H_m(u)=\sum_{k=0}^m p_k u^k,\qquad
 p_m=1,\qquad (k+1)p_{k+1}=mG(kh)p_k,\qquad
 G(w)=\exp(t B(w)),\quad B(1)=0 .                              \tag{8}
\]
To specify \(B\), take the following terms from each shared row and
subtract their values at one.
\[
 \begin{array}{c|c|c}
 &\text{term}&\beta\\ \hline
 d>0&\log(1+\beta w),\quad 1\le j\le d
      &d/(a+jh)\\
 d<0&-\log(1-\beta w),\quad 0\le j<|d|
      &|d|/(a-jh)
 \end{array}
\]
Indeed these give the successive ratios of the factorial products
up to a common positive multiplier. Thus \(t=0\) gives the roots of
\(E_m(mu)\), and \(t=1\) gives those of \(Q_m\) after rescaling.

Write \(B(w)=c+A w+\sum_{j\ge2}B_j w^j\).
Throughout \(0\le h\le1\) the sum of all \(\beta\)'s is at most
\(b=S_{\max}/(1-2S_{\max})=1/48\), where \(S_{\max}=1/50\).
In fact \(|d|/\max(a_i,b_i)\le S_{\max}\) and each denominator
is at least \(\max(a_i,b_i)-2|d|\).
Also \(|\partial_h\beta|\le\beta^2\). Consequently
\[
 \begin{array}{lll}
 |c|\le b/(1-b),& A\le b,& |B_j|\le b^j/j,\\
 |c_h|\le b^2/(1-b),& |A_h|\le b^2,& |(B_j)_h|\le b^{j+1}.
 \end{array}                                                     \tag{9}
\]
Subscripts denoting derivatives here also bound divided differences.
On \([0,1]\), \(0\le B'\le b/(1-b)\). The ratios
\((k+1)h/G(kh)\) therefore increase and all roots satisfy
\(|u|\le e^{h b/(1-b)}\). Hence \(|u|\le U=1.022\).

### A closed recurrence at a root

For a zero \(u\) put \(P_j(w)=\prod_{\ell=0}^{j-1}(w-\ell h)\)
and set
\[
 L(f)=\sum_{k=0}^m p_k u^{k-m}f(kh),\qquad X_j=-L(P_j)/u .
\]
Thus \(X_0=0\) and \(X_j=0\) for \(j>m\). On sequences define
\[
 (W_h X)_j=X_{j+1}+\min(jh,1)X_j,\qquad
 D_j(h)=\prod_{\ell=0}^{j-1}(1-\min(\ell h,1)).
\]
Multiplication by \(w\) on the \(P_j\)'s gives \(W_h\) on the
values of the functional. The cap only changes indices at which
the values vanish. Applying (8) with
\(P_{j+1}(w)=wP_j(w-h)\) gives the exact recurrence
\[
                X_{j+1}=D_j(h)+u(G(W_h)X)_j,\quad j\ge0.         \tag{10}
\]
The term \(D_j\) comes from removing the \(k=m\) term of weight
one, since \(G(1)=1\). In particular (10) holds also at \(j=m\)
where the left side is zero.

Use the norm \(\|X\|_R=\sup_j |X_j|/R^j\), with \(R=2,3\).
For arbitrary \(h\in[0,1]\) and \(|u|\le U\) solve (10) with
\(X_0=0\). This extends the sequence off the root set.
In the following bounds a subscript \(u\) denotes a Lipschitz bound
in \(u\) on the disk, and \(h\) a Lipschitz bound in \(h\) at fixed
\(u\). We keep \(t\) fixed. As \(\|W_h\|_R\le R+1\), put
\[
 g_R=\frac{1}{(1-b)(1-(R+1)b)}-1,\qquad
 d_*=(1+g_3)\left(\frac b{1-4b}
              +b^2\left(\frac4{1-4b}+\frac1{1-b}\right)\right).
\]
Then \(\|G(W_h)-I\|_R\le g_R\) by (9) and the exponential
series. The divided difference of \(G(W_h)\) from norm 2 to norm
3 is bounded by \(d_*\). Indeed that of \(W_h\) has norm at most
\(\sup_j j(2/3)^j\le1\). Telescope each power in \(B(W_h)\)
and use (9) for the coefficient changes, then telescope the
exponential series. All series converge absolutely.

Since \(U(1+g_R)<R\), (10) is a contraction. In norm 2 the
sequence and its \(u\) differences are bounded respectively by
\[
 x=\frac1{2-U(1+g_2)},\qquad
 x_u=\frac{x(1+g_2)}{2-U(1+g_2)} .
\]
The solutions in the two norms agree by uniqueness. For the
\(h\) difference in norm 3 use
\[
 x_h=\frac{1/9+U d_* x}{3-U(1+g_3)} ,
\]
since \(\sup_j\binom j2/3^j=1/9\) bounds the difference of \(D\).
These estimates follow by subtracting (10) and absorbing the term
in the unknown difference on the left.

For \(Y=u(G(W_h)-I)X\) the corresponding three bounds are
\[
 w=Ug_2x,\qquad w_u=g_2(x+U x_u),\qquad
 w_h=U(d_* x+g_3 x_h).
\]
Thus \(|X_1|=|1+Y_0|\ge l=1-w>0\), proving simplicity because
\(L(P_1)=h u^{1-m}H'_m(u)\).
As \(D_1=1\), we have \(X_2/X_1=u+(1+Y_1)/X_1\). Bounds for this ratio and its
two differences are
\[
 q=U+(1+2w)/l,\quad q_u=1+2w_u/l+(1+2w)w_u/l^2,\quad
 q_h=(1+3w_h)/l+(1+2w)w_h/l^2 .
\]
The numerator's constant term has zero divided difference in \(h\).
The extra \(1/l\) in \(q_h\) is harmless slack.

### The logarithmic velocity

At the mesh points let \(f(kh)=h\sum_{\ell<k}B(\ell h)\), summing
from zero. The logarithmic derivative of \(p_k\) in \(t\) equals
\(m f(kh)\) up to an additive constant independent of \(k\).
Hence at a moving root
\[
 V_h(u)=\frac{\dot u}{u}=-\frac{L(f)}{L(P_1)}
       =-c-\frac A2\frac{X_2}{X_1}
        -\frac{(B_{\ge2}(W_h)Z)_0}{X_1},\qquad
 Z_0=0,\quad Z_j=X_{j+1}/(j+1)\quad(j\ge1),                      \tag{11}
\]
where \(B_{\ge2}(w)=B(w)-c-Aw\).
Indeed \(P_{j+1}(w+h)-P_{j+1}(w)=h(j+1)P_j(w)\).
So summation sends \(P_j\) to \(P_{j+1}/(j+1)\).
Expanding each power of \(w\) by multiplication in this basis
gives (11), since every positive power has zero constant term.
Terms of index greater than \(m\) vanish on the mesh. Absolute
convergence permits passage from polynomials to the series.

For clarity, put \(T(R)=(Rb)^2/(2(1-Rb))\). The bounds for the
last quotient in (11) and its two divided differences are
\[
 \begin{split}
 e&=T(3)x/l,\\
 e_u&=T(3)(x_u/l+x w_u/l^2),\\
 e_h&=\tfrac32\left(T(4)x_h/l+T(3)x w_h/l^2+
             \frac{4b^2+16b^3}{1-4b}\frac{x}{l}\right).
 \end{split}
\]
Here \(\|Z\|_R\le(R/2)\|X\|_R\) and similarly for differences.
The last term in \(e_h\) uses the telescoping bound
\(\sum_{j\ge2}(4^{j-1}b^j+4^j b^{j+1})\) from (9).
We have \(l>.89\), and direct substitution gives
\[
 \begin{split}
 |V_h| &\le b/(1-b)+bq/2+e<.049,\\
 |V_h(u)-V_{h'}(v)| &\le .024|u-v|+.020|h-h'|.
 \end{split}                                                     \tag{12}
\]
The two constants bound \(b q_u/2+e_u\) and
\(b^2/(1-b)+b^2 q/2+b q_h/2+e_h\), respectively.
The extension defined by the right side of (11) allows us to
change \(h\) and \(u\) separately, even though the original
linear functional was defined only at a root.

### Separation throughout the motion

All roots continue over \(0\le t\le1\) by simplicity, the uniform
disk bound and the nonzero constant and leading coefficients.
For a pair of roots at reciprocal orders \(1/n,1/N\), write
\(d(t)=|u(t)-v(t)|+n^{-2}\).
By (12) the difference of the logarithmic velocities is bounded
by \(.024 d(t)\). Since \(\dot u=uV_h(u)\), the upper derivative
of \(d\) is at most \((.049+.024 U)d\). Integrating, the total
change in the lifted difference of arguments is at most
\[
            .024\exp(.049+.024 U)d(0)<.026 d(0).
\]
This is strictly below the initial distance from every multiple
of \(2\pi\) by (1). Thus no pair can reach a common ray, proving
the theorem.

## Replay and scope

Run from the repository root with python-flint 0.9.0.

```sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_private_one_root_flow.py
```

The checker tests 5,592,320 ordered root pairs in (1), selected
numerical inequalities in the analytic proof, and the bounds in
(12). It uses \(2m+128\) bits at order \(m\) and 128 bits for the
scalar checks. The option `--extra-bits 128` raises both precisions.
The finite computation involves only exponential sections. Uniformity
in the integer rows and the unbounded orders comes from the proof.
The argument uses the one private unit in (8) and gives no conclusion
for fully shared profiles or for the intermediate one-unit range
in the [residual implication](MULTIVARIATE_ALL_DEGREE_REDUCTION.md#the-residual-implication).
