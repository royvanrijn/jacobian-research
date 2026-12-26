# Fully shared binomials by motion from scaled Hermite roots

Delete equal rows from two distinct integer exponent columns and
suppose all remaining entries are positive. Write
\[
 d_i=b_i-a_i,\quad S=\sum_i d_i^2/\max(a_i,b_i),\quad
 Q_m(z)=\sum_{k=0}^m\binom mk\prod_i(ma_i+kd_i)!\,z^k.
\]

**Theorem.** For \(S\le1/2000\) the roots of \(Q_n,Q_{n+1}\) have
disjoint arguments for all \(n\ge1\). This allows independent
positive rescaling. A rational Bézout identity thus gives
coprimality over any characteristic-zero field.

The [uniform weak-curvature theorem](MULTIVARIATE_UNIFORM_WEAK_CURVATURE_ANGLE_SEPARATION.md)
gives an unevaluated cap by saddle analysis. Here we give a numerical
cap directly. The [scaled Hermite comparison](MULTIVARIATE_SCALED_HERMITE_INTERLACING.md)
identifies a useful limiting pair. The fixed-degree circle result
of [Kabluchko, Lemma 2.1](https://arxiv.org/pdf/2203.05533)
concerns the quadratic Gaussian family. The present deformation
includes the exact nonsymmetric factorial weights. The idea is to
rescale the root functional in the [one-unit recurrence](MULTIVARIATE_PRIVATE_ONE_ROOT_FLOW.md#a-closed-recurrence-at-a-root)
so that the first nonzero operator is quadratic. This permits
control of the motion even though all starting roots coincide
in the original variable.

Use the [short orders](MULTIVARIATE_ONE_PRIVATE_ENTROPY_THIRTEEN.md#matching-the-long-phase-hypotheses)
and [terminal fourteen](MULTIVARIATE_TERMINAL_FOURTEEN_ALL_PROFILES.md)
for \(n<14\). Henceforth \(N=n+1,\ n\ge14\).

## The path from a multiple zero

Put \(X=\sum_i d_i^2/a_i\). Then \(0<X\le S/(1-S)\le1/1999\).
For a shared row take \(\sigma=\operatorname{sign}d\) and
\[
 c=|d|/(aX),\qquad \nu=\ell/(aX),\qquad
 \begin{cases}
 1\le\ell\le d & (d>0),\\
 0\le\ell<|d| & (d<0).
 \end{cases}
\]
Across this list \(\sum c=1,\ 0\le\nu\le c\le1\).
Let \(h=1/m,\ m=n,N\). For \(0\le\lambda\le\sqrt X\) use
\[
 G(x)=\prod\left(1+\frac{\sigma\lambda c x}
                             {1+\sigma\lambda^2\nu h}\right)^\sigma,
 \quad p_0=1,\quad
 (k+1)p_{k+1}=(m-k)G(\lambda kh)p_k .                           \tag{1}
\]
At the endpoint \(H_m(u)=\sum p_k u^k\) is \(Q_m\) after positive
rescaling and normalization, by the factorial ratio. At zero
\(H_m=(1+u)^m\). Set
\[
                 u=-1/(1-\lambda z),\qquad x=\lambda kh.
\]
The polynomial \(\lambda^{-m}(1-\lambda z)^m H_m(u)\) extends
analytically to zero and there equals
\[
 (-1)^m m!\sum_{j=0}^{\lfloor m/2\rfloor}
         \frac{(h/2)^j z^{m-2j}}{j!(m-2j)!}
             =(-i\sqrt h)^m\mathrm{He}_m(z/(i\sqrt h)).
                                                                  \tag{2}
\]
Here \(\mathrm{He}_m\) is the monic probabilists' Hermite polynomial.
Indeed the \(\lambda^{2q}\) coefficient of the logarithm of
\(p_k/\binom mk\) is a polynomial in \(k\) of degree at most
\(q+1\), by summing the log ratios in (1). At \(q=1\) its leading
term is \(hk^2/2\). The log of \((1-\lambda z)^{m-k}\) contributes
\(kz\) in top degree at order one. Only these two leading terms
can contribute at degree in \(k\) equal to the order in \(\lambda\).
The alternating binomial sum kills all degrees below \(m\) and
takes \(k^m\) to \((-1)^m m!\). This proves (2), as in the
[fixed-terminal expansion](MULTIVARIATE_FIXED_TERMINAL_HERMITE_SEPARATION.md#exact-cancellation-in-the-cayley-transform).

### A reciprocal-order gap at zero

Every starting root is purely imaginary, simple and of modulus
less than two by the Hermite path matrix with edges \(\sqrt j\).
For roots \(z_n,z_N\) in (2) we claim
\[
                     |z_n-z_N|\ge(1/n-1/N)/2.                  \tag{3}
\]
Take \(x\) a zero of \(\mathrm{He}_n(\sqrt N\,x)\).
The maximum row sum of its path matrix after scaling gives
\[
 |x|\le(\sqrt{n-1}+\sqrt{n-2})/\sqrt N.
\]
It is a critical point of \(f(x)=\mathrm{He}_N(\sqrt N\,x)\).
The identities \(f''=N(xf'-f)\) and
\(\mathrm{He}'_N=N\mathrm{He}_n\) follow by differentiating
the Hermite generating function \(e^{xt-t^2/2}\).
By simplicity \(f(x)\ne0\). For \(g(t)=f(x+t/N)/f(x)\) we have
\(g''=(x+t/N)g'-g\), \(g(0)=1,\ g'(0)=0\).
Until the first positive zero \(g'<0\), since a stationary point
with positive value has negative second derivative. On \(0\le t\le1\)
we have \(x+t/N\le2\). Thus \((e^{-t}g)''\ge0\) until that zero,
so \(g(t)\ge(1-t)e^t\) there. Reflection gives the same distance
bound on the left. All zeros of \(f\) are at least \(1/N\) away.
Changing \(x\) to \(\sqrt{N/n}\,x\) moves it by at most
\[
 \frac1N\frac{\sqrt{1-1/n}+\sqrt{1-2/n}}{1+\sqrt{n/N}}
 \le\frac1N\left(1-\frac1{2n}\right).
\]
Use the tangent upper bounds in the numerator and
\(\sqrt{n/N}\ge1-1/(2n)\) in the denominator. This proves (3).

## A recurrence without a boundary term

For \(\lambda>0\) at a root let
\[
 L(f)=\sum_{k=0}^m p_k u^k f(\lambda kh),\qquad
 P_j(x)=\prod_{\ell=0}^{j-1}(x-\ell\lambda h),\qquad
 a_j=\min(jh,1).
\]
Use \(a_{-1}=0\). Multiplication by \(x\) acts on the sequence
\(Y_j=L(P_j)\) by \((WY)_j=Y_{j+1}+\lambda a_jY_j\). As
\(Y_j=0\) beyond \(m\), capping \(jh\) is exact. Put
\[
 D=(G-1)/\lambda,\qquad M=(G-1-\lambda x)/\lambda^2 .
\]
By (1),
\(L(x f(x))=u L((\lambda-x)G(x)f(x+\lambda h))\).
The factor \(\lambda-x\) kills the last term. Using
\(P_j(x+\lambda h)=P_j(x)+j\lambda h P_{j-1}(x)\) gives
\[
 L\big((G-xD-zx)P_j+a_j(\lambda-x)G P_{j-1}\big)=0 .
\]
Omit the second term for \(j=0\). The cap is valid even for
\(j=m+1\) since \((\lambda-x)P_m\) vanishes on the mesh.
Expanding yields
\[
 \begin{split}
 Y_{j+2}&=(1-a_j)Y_j-zY_{j+1}+\lambda E_j(Y),\\
 E_j(Y)&=[(D-WM)Y]_j+a_j[(I+(\lambda-W)D)Y]_{j-1}\\
       &\quad -(a_j+a_{j+1})Y_{j+1}
                   -(\lambda a_j^2+za_j)Y_j-a_j a_{j-1}Y_{j-1} ,
 \end{split}                                                     \tag{4}
\]
where series in the operators are evaluated at \(W\).
Terms with index \(-1\) are omitted. In particular
\(-a_j xP_{j-1}=-a_jP_j-\lambda a_j a_{j-1}P_{j-1}\)
on the mesh for \(j\ge1\).

Below we show that (4) is a contraction on fixing \(Y_0=0,\ Y_1=1\)
for \(|z|\le Z=2.4,\ 0\le\lambda\le l=9/400,\ 0\le h\le H=1/14\).
Here \(l^2>1/1999\). The unnormalized sequence cannot have \(Y_1=0\),
as uniqueness for zero initial data would contradict \(L(P_m)\ne0\).
In particular \(H'_m(u)\ne0\). From now on divide the sequence by
\(L(P_1)\). This also extends the normalized sequence to all
parameters in this box, independently of whether \(z\) is a root.

### The velocity and its leading terms

At fixed \(k\), write \(\partial_\lambda\log G(\lambda kh)=2x+\lambda B(x)\).
Explicitly
\[
 B(x)=\frac{2x}{\lambda}
 \left(\sum\frac{c}{(1+\sigma\lambda^2\nu h)
                        (1+\sigma\lambda^2\nu h+\sigma\lambda c x)}
                     -1\right).
\]
Define \(T_0=0,\ T_j=Y_{j+1}/(j+1)\) for \(j\ge1\).
With \(P_{j+1}(x+\lambda h)-P_{j+1}(x)=(j+1)\lambda h P_j(x)\),
summation over the mesh with factor \(\lambda h\) sends \(P_j\)
to \(P_{j+1}/(j+1)\). Thus differentiating \(H_m(u)=0\) gives
\[
 \frac{z+\lambda\dot z}{1-\lambda z}
       =-Y_2-\lambda[B(W)T]_0,\qquad
 \dot z=-z^2-(1-\lambda z)C(Y),\quad
 C(Y)=[(D-WM)Y]_0-h+[B(W)T]_0 .                                 \tag{5}
\]
Indeed the derivative of \(u^k\) contributes \(x\dot u/u\)
after multiplication by \(\lambda h\). The coefficient derivative
gives the mesh sum of \(2x+\lambda B(x)\). Every positive power of
\(x\) has zero coefficient of \(P_0\), so assigning \(T_0=0\) is
valid. The last equality uses (4) at \(j=0\).

We combine some terms in (5) before bounding it. Write
\(d=-\sum\sigma c^2,\ g_2=(1+d)/2\). At \(\lambda=0\)
we have \(D=x,\ M=g_2 x^2,\ B=2d x^2\). Substituting these
three leading series while retaining \(W\) gives in \(C(Y)\)
\[
 1-h-(g_2-2d/3)Y_3+(-3g_2+d)\lambda h Y_2
                                      -g_2\lambda^2 h^2 .        \tag{6}
\]
Here \(0\le g_2\le1,\ |g_2-2d/3|\le2/3\).
This cancellation reduces the sensitivity to motion of \(Y_3\).

## Uniform bounds for the recurrence

For \(R=r=3.25\) or \(R=s=4.5\), use
\(\|Y\|_R=\sup_{j\ge0}|Y_j|/R^{j-1}\), including index zero.
The norm of \(W\) is at most \(w=R+l\). Use weights \(R^j\)
for \(T\), so its norm is at most \(\|Y\|_R/2\).
Set \(a=1-l^2 H,\ c_*=a-lw\) and define scalar bounds
\[
 D_*=\frac w{c_*},\qquad M_*=\frac{w^2+lHw}{c_*},\qquad
 B_*=\frac{2w}{l}\left(\frac1{a c_*}-1\right).
\]
These majorize the absolute series in (5) coefficientwise in
\(\lambda,h,x\) evaluated at \(l,H,w\). In fact positive linear
factors and inverse factors in (1) are all majorized by
\((1-\lambda c x/(1-\lambda^2 h))^{-1}\).
Their product is majorized by the single inverse with \(c=1\)
since \(\sum c=1\). Subtract the known constant and linear terms
to obtain \(D_*,M_*\), and use the explicit formula for \(B_*\).
For the remainders after the three leading series in (6) the
bounds become \(D_*-w,\ M_*-w^2,\ B_*-2w^2\), removing the entire
constant coefficient in \(\lambda\) from each positive majorant.

Define
\[
 \begin{split}
 U_R&=D_*+wM_*,\qquad V_R=1+(w+l)D_*,\\
 E_R&=U_R+V_R/R+2R+l+Z+1,\qquad
 p_R=R^2-1-ZR-lE_R,\\
 Q_R&=(U_R-w-w^3)/R+(B_*-2w^2)/2
                        +2R^2/3+4lHR+l^2H^2 .
 \end{split}
\]
The [scalar checker](verify_multivariate_shared_hermite_motion.py)
gives \(p_r>.52,\ p_s>5.61\).
The right side of (4), divided by \(R^{j+1}\), has norm at most
\((1-p_R/R^2)\|Y\|_R\), since the index \(j-1\) costs \(1/R\)
and the forward index costs \(R\) before shifting by two.
This proves contraction. The fixed initial values give
\(\|Y\|_r\le1\), and uniqueness in the larger space identifies
the two solutions. By (6), \(|C(Y)|\le 1+Q_r\), with Lipschitz
cost \(Q_s\) in changes of \(Y\) measured at \(s\) with the same
initial values.

### Sensitivity to the mesh

We give details since allowing the two orders to vary independently
would lose the gap in (3). Write \(J=8/5\). Then
\(\sup_{j\ge1}j(r/s)^{j-1}\le J\), by checking through index
three and using the decreasing ratio thereafter. The divided
difference of \(W\) in \(h\) costs at most \(lJ\) from norm \(r\)
to norm \(s\), also for the weights used on \(T\).

For each scalar majorant at \(R=s\) denote by a prime the
operation \(\partial_H+lJ\partial_w\), treating \(l,w,H\) as
independent before evaluation. This bounds differences per unit
\(h\) of the corresponding operator from the smaller to the
larger norm. Indeed difference a monomial in \(h\) directly and
telescope each power of \(W\), using its larger norm on either
side of the changed factor. The same rule applies to the positive
remainder series. Absolute convergence follows from \(c_*>0\).

With \(Y\) fixed in its smaller unit ball the \(h\) cost for
\(E_j(Y)\), in weights \(s^{j-1}\), is at most
\[
 E'= U_s'+V_s'/s+J V_r/r+(2J+1)r+J(2l+Z+2).
\]
The third term accounts for the change of \(a_j\) on the
backward index. For the forward index use \(2j+1\) times
\(r^j/s^{j-1}\) for \(j\ge1\) and \(s\le(2J+1)r\) at zero.
The last term covers the last two products in (4). In particular
the coefficient of \(Y_{j-1}\) costs at most \(2J/r\le2J\)
in the indicated weights for \(j\ge2\) and vanishes at \(j=1\).
Taking differences in (4) and absorbing the linear term now gives
the two Lipschitz bounds for the sequence in the larger norm
\[
                   y_z=(s+l)/p_s,\qquad y_h=(J+l E')/p_s .
\]
For \(C\) at fixed sequence use
\[
 C'=1+\frac{U_s'-(1+3w^2)lJ}{s}
               +\frac{B_*'-4wlJ}{2}+4lr+2l^2 H .
\]
This follows from the remainders and (6). In particular no mesh
derivative is charged to \(Y_3\) at fixed sequence.

## The angular comparison

The bounds on the speed and its Lipschitz costs in \(z,h\)
respectively from (5) are
\[
 \begin{split}
 V&=Z^2+(1+lZ)(1+Q_r),\\
 L&=2Z+l(1+Q_r)+(1+lZ)Q_s y_z,\\
 F&=(1+lZ)(C'+Q_s y_h).
 \end{split}
\]
Direct substitution gives \(lV<.364,\ L<21,\ F<10\).
Consequently the roots starting in (2) continue throughout the
path. They are simple at zero and wherever \(|z|\le Z\) at
positive time. The speed bound prevents exit by \(2+lV<Z\).

For a pair of moving roots write \(d=z_n-z_N\) and
\(\epsilon=1/n-1/N\). Then \(|\dot d|\le21|d|+10\epsilon\).
Starting with (3), the lower comparison gives
\[
 \frac{|d(\lambda)|}{|d(0)|}\ \ge\
                q(\lambda)=\frac{41e^{-21\lambda}-20}{21}>1/4 .
\]
Thus the change of argument of \(d\) is bounded by the integral of
\(21+20/q=-q'/q\), less than \(\log 4\). To return to the
physical angles use
\[
 \frac{-\log(1-\lambda z_n)+\log(1-\lambda z_N)}{\lambda}
    =d\int_0^1\frac{dt}{1-\lambda(z_N+td)} .
\]
The integral lies in the sector of half-angle \(\arcsin(lZ)\).
Since \(\log 4+\arcsin(lZ)<\pi/2\) and \(d(0)\) is purely
imaginary, the right side has nonzero imaginary part.
The individual logarithmic angles have magnitude at most
\(\arcsin(lZ)\), so no multiple of \(2\pi\) intervenes.
Taking \(\lambda=\sqrt X\) proves the theorem.

## Replay and limitation

Run from the repository root with python-flint 0.9.0.

```sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_shared_hermite_motion.py
```

The checker first tests the expansion of (4), the summation
boundary and the differentiated quotient in exact rational
arithmetic on mixed rows with gaps two and minus one. It
then evaluates the two contraction margins, differentiated
majorants and angle comparison at 128 bits. The option
`--extra-bits 128` repeats them at 256 bits. No iteration over
orders or exponent lists enters this check. The argument requires
both a positive margin in (4) and enough angular room in the last
comparison. It leaves the [intermediate fully shared range](MULTIVARIATE_ALL_DEGREE_REDUCTION.md#the-residual-implication)
open in general.
