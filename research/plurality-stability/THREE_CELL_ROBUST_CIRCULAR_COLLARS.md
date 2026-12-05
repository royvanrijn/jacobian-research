# A quantitative exclusion of nearly pure circular collars

Let \(r\in[9/10,97/100]\), \(t=|x|^2/2\),
\(u=1-e^{-t}\), and \(s(u)=\sqrt{-2\log(1-u)}\) be the physical
radius. Fix \(t_0\in[1/4,2]\), set \(u_0=1-e^{-t_0}\),
and take \(0<h\le1/10\) such that
\([s(u_0-h),s(u_0+h)]\subset[.68,2.1]\).
The hypothesis includes \(u_0\pm h\in[0,1)\).

For two different labels \(i,j\), compare the width profile to
a pure cut at \(u_0\), with label \(i\) below and \(j\) above.
Let \(D_{\mathrm{in}}\) be the Gaussian label disagreement with
this cut on \(|u-u_0|\le h/2\), and \(D_{\mathrm{out}}\) that on
\(h/2<|u-u_0|\le h\). These are integrated width deficits:
the integrands are \(1-p_i(u)\) below and \(1-p_j(u)\) above.

Any balanced partition satisfying
\[
           D_{\mathrm{in}}+\frac{5D_{\mathrm{out}}}{h^2}
                   \le\frac1{14000}                         \tag{RC1}
\]
admits a balanced ordinary competitor with strictly larger
noise stability. The widths and the angular assignment outside
the collar are unrestricted. In particular (RC1) is impossible
at a global maximizer. The tolerance on the inner discrepancy is
independent of the collar width, while guard discrepancy is
charged more for shorter collars.

## Balanced deformation of the actual partition

Define \(\chi(u)=1\) on \(|u-u_0|\le h/2\), zero outside
\(|u-u_0|\le h\), and interpolate on either guard by
\(1-10v^3+15v^4-6v^5\) for \(v=2|u-u_0|/h-1\).
Thus \(0\le\chi\le1\), \(|\chi'|\le4/h\),
and \(|\chi''|\le24/h^2\). For \(\psi=\cos\theta\) or
\(\sin\theta\) use the vector field
\[
             L_\psi=\chi\psi\,\partial_u+
                          \chi'\psi'\,\partial_\theta.
\]
It is supported in the collar and divergence-free for
\(du\,d\sigma(\theta)\). Its flow preserves Gaussian measure
and therefore every label volume. Its first two derivatives
are enough for the following stability comparison.

Let \(A\) be the actual partition and \(B\) its pure-cut
replacement on the collar with no change outside. No balance
assumption is needed for \(B\). For either mode and
\(|\epsilon|<h/2\), the flow moves the cut of \(B\) to the graph
\(u=u_0+\epsilon\psi(\theta)\); at the cut \(\chi=1,\chi'=0\),
so this graph is exact. Each transported \(A\) has all of \(A\)'s
original volumes, even if \(B\)'s are different.

Let \(Q^\psi_A\) and \(Q^\psi_B\) be the coefficients of
\(\epsilon^2\) in the average of the two stability
gains for the two signs. The pure-cut calculation in
[the circular instability argument](THREE_CELL_MIDDLE_ANNULUS_MIXING.md)
gives
\[
 Q_B^{\cos}+Q_B^{\sin}
   \ge 2 b_1(R,R)\bigl(1-r e^{E(r,t_0)}\bigr),\quad
 E(r,t)=\frac{t}{1-r^2}
       \left(r\frac{I_0(2rt/(1-r^2))}{I_1(2rt/(1-r^2))}-1\right)^2,
 \tag{RC2}
\]
where \(R=s(u_0)\), \(b_m(X,R)=W(X,R)I_m(rXR/(1-r^2))\),
and \(W(X,R)=(1-r^2)^{-1}
e^{-r^2(X^2+R^2)/(2(1-r^2))}\).
The directed check lower-bounds (RC2) by \(1/10\) over the
specified correlation and radius ranges.

## Comparing the two second coefficients

Write \(F_A,F_B\) for the label indicator vectors and \(e=F_A-F_B\).
Let \(D\) denote the mismatch set in space, and use
\(D_m=\gamma(D)=D_{\mathrm{in}}+D_{\mathrm{out}}\) for its mass.
Transport both sources by the same flow.
Differentiating
\[
 S_r(A_\epsilon)-S_r(B_\epsilon)=
 2\langle e_\epsilon,T_rF_{B_\epsilon}\rangle+
   \langle e_\epsilon,T_r e_\epsilon\rangle
\]
gives the following coefficients for one mode:
\[
\begin{split}
 Q^\psi_A-Q^\psi_B={}&
 \int e\cdot L_\psi^2 T_rF_B\,d\gamma
 +2\int e\cdot L_\psi T_r F'_{B}\,d\gamma
 +\int e\cdot T_r F''_{B}\,d\gamma\\
 &+\frac12\iint e(x)\cdot e(y)(L_{\psi,x}+L_{\psi,y})^2
                      M_r(x,y)\,d\gamma(x)d\gamma(y).
\end{split}                                                     \tag{RC3}
\]
Here primes refer to cut transport at zero. The first derivative
of the pure reference is the circle measure with density
\(({\bf e}_i-{\bf e}_j)\psi\) in \(du\,d\sigma\) coordinates.
The second derivative acts on a test function by integrating its
\(u\) derivative against \(({\bf e}_i-{\bf e}_j)\psi^2\)
at the cut. For derivatives of \(e_\epsilon\), pulling back
against an arbitrary smooth test removes derivatives of the
indicator and differentiates the test by \(L_\psi\).
These operations are valid also for measurable \(A\): \(e\)
is compactly supported, the transferred reference strips stay
in a compact annulus, and Gaussian convolution and its
derivatives of the required orders are locally bounded.

The two modes share their radial and angular derivatives:
\[
 L_{\cos}^2+L_{\sin}^2
 =\chi^2\partial_{uu}+2\chi\chi'\partial_u
                           +(\chi')^2\partial_{\theta\theta}.
\]
Also \(T_r F'_B=({\bf e}_i-{\bf e}_j)b_1(X,R)\psi(\arg x)\);
the sum of \(L_\psi T_rF'_B\) therefore equals
\(({\bf e}_i-{\bf e}_j)(\chi\partial_u b_1+\chi'b_1)\).
Finally the sum of the \(T_r F''_B\) equals
\(({\bf e}_i-{\bf e}_j)s'(u_0)\partial_R b_0(X,R)\).
The sums remove the angular oscillations of the quadratics
\(\cos^2+\sin^2\), and of the two directional differentiations.

Put \(\lambda=r/\sqrt{1-r^2}<4\).
The gradient and Hessian operator norm of every smoothed
source contrast with values in \([-1,1]\) are at most \(4\)
and \(23\), by the first- and second-order Gaussian score
formulas. On the compact collar the Gaussian circle length
\(\ell(X)=Xe^{-X^2/2}\) has minimum at an endpoint, and it
exceeds \(.231\) at both endpoints. Also
\(|\ell'(X)|=|1-X^2| e^{-X^2/2}<.447\) there, using the
left endpoint for \(X<1\) and the maximum at \(\sqrt3\)
for \(X\ge1\). Hence \(s'\le4.33\) and
\(|s''|=|\ell'(s)|/\ell(s)^3<37\).
The absolute derivatives in \(u,uu,\theta\theta\) are
bounded by \(17.32,580,110\), respectively.
The directed circle estimates additionally give, for
\(X\in[.68,2.1]\), \(R\in[\sqrt{1/2},2]\),
\[
             |\partial_X b_1|<27,\qquad
             |\partial_R b_0|/\ell(R)<94,\qquad
             |b_1|<20.                                    \tag{RC4}
\]
Using \(|e\cdot({\bf e}_i-{\bf e}_j)|\le2\) yields
a bound for the sum of the first three errors in (RC3):
\[
                    1250D_{\mathrm{in}}
                          +1850\,D_{\mathrm{out}}/h^2.
\]
For example, pointwise the bound is at most
\(1236+459/h+1760/h^2\) on the guards and \(1236\)
on the inner plateau, where \(\chi'=0\).

For completeness, write \(v(x)\), \(a(x)\) for uniform bounds
on the speed and acceleration of either physical flow.
They satisfy
\[
\begin{split}
 v&\le4.33\chi+2.1|\chi'|,\\
 a&\le37\chi^2+8.66\chi|\chi'|
                  +3.15(\chi')^2+1.05\chi|\chi''|.
\end{split}
\]
These follow by differentiating \(s(u)(\cos\theta,\sin\theta)\)
twice, using \(u''=\chi\chi'\) and
\(\theta''=(\chi\chi''-(\chi')^2)\psi\psi'\).
In particular \(v\le4.33,\ a\le37\) on the plateau and
\(v\le9/h,\ a\le80/h^2\) on the guards.

Complete the square in the planar relative Mehler density:
\[
 M_r(x,y)=(1-r^2)^{-1}e^{|x|^2/2}
                     e^{-|ry-x|^2/(2(1-r^2))}.
\]
For \(x,y\) in the compact collar, each Cartesian gradient of
\(M_r\) has norm less than \(720\). Its two-endpoint Hessian
on velocity vectors \(v_x,v_y\) is bounded by
\(7000(|v_x|+|v_y|)^2\). Indeed if \(z=(ry-x)/\sqrt d\),
the two logarithmic gradients are \(x+z/\sqrt d\) and
\(-rz/\sqrt d\); use \(\sup_{z}|z|e^{-|z|^2/2}=e^{-1/2}\),
\(\sup_{z}|z|^2 e^{-|z|^2/2}=2/e\), and
\(|D^2\log M_r[(v_x,v_y)]|\le (r/d)(|v_x|+|v_y|)^2<17(|v_x|+|v_y|)^2\).
Use \(d\ge.0591\), \(e^{2.1^2/2}/d<154\) and
\(1/\sqrt{ed}<2.5\) in those bounds.

The last term in (RC3), summed over the two modes, thus has
absolute value at most
\[
 56000D_m\int_D v^2\,d\gamma
       +2880D_m\int_D a\,d\gamma
 \le 1.16\cdot10^6 D_m D_{\mathrm{in}}
                  +4.8\cdot10^6 D_m D_{\mathrm{out}}/h^2 ,
\]
using \(|e(x)\cdot e(y)|\le2\) and
\((v_x+v_y)^2\le2(v_x^2+v_y^2)\).
Set \(\Delta=D_{\mathrm{in}}+5D_{\mathrm{out}}/h^2\).
The combined error is at most \(1250\Delta+1.16\cdot10^6\Delta^2\),
strictly less than \(1/10\) under (RC1).
The sum \(Q_A^{\cos}+Q_A^{\sin}\) is positive, so one of the
flows, with a choice of sign and sufficiently small nonzero
time, increases the actual partition's stability.

## Directed circle constants

For the additional derivative bounds in (RC4), set
\(a=rXR/d\) and
\(E=\exp(r(X^2+R^2)/(2(1+r))-r(X-R)^2/(2d))/d\).
Then \(b_m=E J_m(a)\), \(J_m(a)=e^{-a}I_m(a)\).
The functions \(J_0\) and \(J_0-J_1\) decrease, since their
integral representations have respective nonnegative densities
\(1,1-\cos\theta\) against \(e^{-a(1-\cos\theta)}\).
Also \(|J_m|\le J_0\) and \(|J'_m|\le J_0-J_1\).
Hence on a rectangle, using the lower endpoint \(a_-\),
\[
 |\partial_X b_1|+|b_1|/X
 \le E\left[\frac rd\left(
       |R-rX|J_0(a_-)+R(J_0-J_1)(a_-)\right)+J_0(a_-)/X\right],
\]
and the derivative in \(R\) satisfies the corresponding bound
with \(X,R\) exchanged and the denominator \(\ell(R)\) for
(RC4). This gives directed upper endpoints less than
\(26.484\), \(93.023\), and \(6.854\) for the three estimates.
The circle-coefficient lower endpoint exceeds \(.1093\).
[Directed replay](check_three_cell_robust_circular_collars.py)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_robust_circular_collars.py
