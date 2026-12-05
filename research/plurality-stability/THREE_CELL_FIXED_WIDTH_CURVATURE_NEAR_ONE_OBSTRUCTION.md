# Near-one obstruction to freezing the negative width curvature

A quadratic comparison that bounds the negative angular Taylor
curvature using a fixed nonzero width cap cannot reach correlation
one. This holds even with the whole negative Taylor integral and a
bounded angular compatibility correction. The obstruction is a
family of exactly balanced widths arbitrarily close to \(1/3\).
For this same family the exact independently aligned-arc comparison
is strictly suboptimal near one.

The logarithmic radial trial has a predecessor in the
[fixed clipping obstruction for common pose](THREE_CELL_NEAR_ONE_COMMON_POLAR_HARDY.md#a-no-go-for-the-fixed-clipping-envelope).
Here it measures a different loss: the width envelope itself has
positive gain despite the global balance constraint. The result
concerns the frozen-curvature width envelope, with the angular
bound specified below.

## Scope of the comparison

Use \(d=1-r^2\), \(d\nu(t)=e^{-t}dt\), \(t=|X|^2/2\),
\(W=d^{-1}e^{-r^2(t+s)/d}\), and \(a=2r\sqrt{ts}/d\).
Let \(b=(1/3,1/3,1/3)\), \(z=p-b\), and fix \(0<v\le1\).
The exact Taylor lower bound at a frozen difference cap \(v\) is
\[
 M_v(a)=\int_0^1 2(1-u)e^{a\cos(\pi vu)}\,du.
\]
For \(P(a)\ge e^{-a}\), consider an upper envelope of the form
\[
 \mathcal B_r(z)
 =\iint W\left[
     \frac{P(a)}4|z(t)+z(s)|^2
       -\left(\frac{M_v(a)}4+\Xi_r(t,s)\right)
                     |z(t)-z(s)|^2\right]\,d\nu(t)d\nu(s).
                                                               \tag{FW1}
\]
Assume the angular correction obeys \(\Xi_r(t,s)\le C_{\rm ang}I_0(a)\)
with a constant independent of \(r,t,s\).
This includes a fixed finite sum of polynomial-exponential
corrections in \(a\) whose exponential coefficients are strictly
less than one, with uniformly bounded coefficients.
It also includes replacing \(M_v\) by any smaller lower bound,
such as the single Jensen exponential or finite lower Taylor mixture
used in previous width certificates. The reflected Taylor factors
in these comparisons have \(P\ge e^{-a}\).
The same obstruction works when the positive Taylor curvature is
retained exactly, because every exponential in it is at least \(e^{-a}\).

The multiplier of the radial Markov kernel in the negative term
is uniformly bounded at fixed \(v\). Indeed
\(1-\cos x\ge2x^2/\pi^2\) for \(0\le x\le\pi\), so
\[
 M_v(a)\le e^a\min\left(1,\frac{\sqrt{\pi/(2a)}}{v}\right).
\]
Also \(I_0(a)=\pi^{-1}\int_0^\pi e^{a\cos\theta}\,d\theta
\ge e^{-1/2}e^a/(\pi\sqrt{1+a})\), by restricting its integral
to \(0\le\theta\le1/\sqrt{1+a}\).
Consequently
\[
           M_v(a)\le \frac{\pi^{3/2}e^{1/2}}{v}\,I_0(a).
                                                               \tag{FW2}
\]
For \(a\ge1\) this follows directly from the Gaussian integral
above. For \(a\le1\) use \(M_v(a)\le e^a\) and \(v\le1\).

## A balanced logarithmic witness

Let \(L=\log(1/d)\) and define
\[
 f_d(t)=
 \begin{cases}
 1,&0\le t\le d,\\
 \log(1/t)/L,&d<t<1,\\
 0,&t\ge1.
 \end{cases}
 \quad
 h_d=f_d-\int f_d\,d\nu,\qquad
 z_d(t)=\epsilon\,\xi\,h_d(t),
\]
where \(\xi\in\mathbf1^\perp\) is a unit vector and
\(0<\epsilon\le\min(1/100,v/4)\).
The ordinary mean vanishes exactly. The profile \(b+z_d\) has all
widths above \(1/3-v/3\) and satisfies the difference-cap hypothesis
coordinatewise, since \(\|h_d\|_\infty\le1\) and its oscillation is one.
In particular \(\epsilon\) can be taken below any fixed positive tube
radius about \(b\).

The mean of \(f_d\) is at most \(d+1/L\) by
\(\int_0^1-\log t\,dt=1\). For \(d\le1/100\) this is below \(1/2\).
On \(t,s\le d\), the width sums have squared norm at least
\(\epsilon^2\). Also \(W\ge d^{-1}e^{-2}\), \(P(a)\ge e^{-2}\),
and \(\nu([0,d])\ge d/2\).
Thus the positive term in (FW1) is at least
\(e^{-4}\epsilon^2 d/16\).

The negative term is bounded using the exact radial Mehler kernel
\(W I_0(a)\). For the radial function \(F(x)=h_d(|x|^2/2)\),
\(\|\nabla F\|_2^2=2\int t|h_d'(t)|^2\,d\nu(t)\).
Its odd Hermite degrees vanish, and
\(1-r^{2j}\le j(1-r^2)=jd\) gives
\[
 \iint W I_0(a)(h_d(t)-h_d(s))^2\,d\nu(t)d\nu(s)
 \le 2d\int t|h_d'(t)|^2\,d\nu(t)
 \le\frac{2d}{L}.
\]
The last step integrates \(1/(tL^2)\) on \([d,1]\).
The piecewise smooth radial function is in Gaussian \(H^1\),
so the derivative and Hermite calculation applies.
Combining these estimates gives the explicit obstruction
\[
 \boxed{
 \mathcal B_r(z_d)\ \ge\ \epsilon^2 d\left[
      \frac{e^{-4}}{16}-
      \frac{\pi^{3/2}e^{1/2}/(2v)+2C_{\rm ang}}{\log(1/d)}
                                       \right].}             \tag{FW3}
\]
At fixed \(v>0\) and \(C_{\rm ang}\), the envelope is strictly
positive for sufficiently high \(r\). In a family of such certificates
with \(C_{\rm ang}\) uniformly bounded, a necessary condition for
the envelope to be nonpositive on all eligible widths near one is
\(v=O(1/\log(1/d))\). In particular the obstruction persists for
shrinking caps with \(v\log(1/d)\to\infty\).
The hypotheses require a uniform radial bound on the angular
correction and a frozen negative Taylor factor.

## The exact aligned comparison for the same widths

Let \(X_r^{\rm arc}\) be the actual independently aligned-arc excess.
In the exact Taylor identity, the negative factor for label \(i\) is
\(M_{|p_i(t)-p_i(s)|}(a)\). The positive Taylor curvature
factor is at most one because \(p_i(t)+p_i(s)\) and \(2/3\) lie in
\([1/2,3/2]\), where \(\cos(\pi \,\cdot)\le0\).
The linear contributions vanish by the centered label sum.
Since \(\iint W\,d\nu(t)d\nu(s)=d\), the positive term is at most
\(\epsilon^2 d\).

For radial coordinates \(x=\sqrt t,y=\sqrt s>0\), the logarithmic
profile satisfies
\[
 \sqrt a\,|p_i(t)-p_i(s)|
 \le \frac{2\sqrt2\,\epsilon}{\sqrt d\,L}|x-y| .
\]
Indeed clipping does not increase the difference of the logarithms,
and \(\sqrt{xy}\,|\log(x/y)|\le|x-y|\) follows from
\(2\sinh(u/2)\ge u\) for \(u\ge0\).
Hence on \(|x-y|\le\sqrt d\), the exact negative Taylor factor is
at least \(\tfrac12e^a\), by
\(\cos u\ge1-u^2/2\) and \(d\le1/100,\epsilon\le1/100\).

Restrict its integral to \(1/4\le x\le1/2\) and
\(\sqrt d/2\le y-x\le\sqrt d\). All squared radii lie within
the logarithmic portion of \(f_d\).
There \(|h_d(x^2)-h_d(y^2)|\ge\sqrt d/L\), using
\(y\le3/5\) and \(\log(y/x)\ge(y-x)/y\).
The radial joint density with the unnormalized leading angular
value is
\[
 W e^a\,d\nu(t)d\nu(s)
 = \frac{4xy}{d}e^{-(x-y)^2/d-2xy/(1+r)}\,dx\,dy.
\]
On the selected rectangle in \((x,y-x)\), \(xy\ge1/16\) and the
exponent is at least \(-2\). Its mass under this density is at
least \(e^{-2}/(32\sqrt d)\).
With the exact Taylor coefficient \(1/4\), the resulting debit
is at least \(e^{-2}\epsilon^2\sqrt d/(256L^2)\).
Thus
\[
 \boxed{
 X_r^{\rm arc}(p)
 \le\epsilon^2\left[d-
             \frac{e^{-2}\sqrt d}{256\log(1/d)^2}\right]<0
                         \quad\text{for all sufficiently small }d .}
                                                               \tag{FW4}
\]
By rearrangement, every actual partition with these widths is
also strictly suboptimal.

The scale discrepancy is thus already visible without improving
angular compatibility for this family. A fixed cap sacrifices a
factor comparable to the square root of the angular concentration.
At neighboring radii the actual differences satisfy
\(a|p_i(t)-p_i(s)|^2=O(\epsilon^2/L^2)\),
so the unfrozen factor keeps the entire leading angular exponential.

[Exact paired-arc width Taylor identity](THREE_CELL_EXACT_ALIGNED_HESSIAN.md)
· [Shifted Gaussian width comparison](THREE_CELL_SHIFTED_GAUSSIAN_WIDTH_BAND.md)
· [Different counterexample to the full independently optimized pair envelope](THREE_CELL_FULL_ANGULAR_PAIR_LIMIT.md)
