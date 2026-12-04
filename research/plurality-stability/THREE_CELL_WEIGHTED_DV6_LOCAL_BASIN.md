# A weighted neighborhood for the diagonal–variance comparison

For \(197/250\le r\le4/5\) and a measurable balanced width profile
\(p:[0,\infty)\to\Delta_3\), write \(z=p-(1,1,1)/3\) and
\(w(t)=\min(\sqrt t,1)\). If
\[
 E=\int w|z|^2\,d\nu\le 2\cdot10^{-12},
\]
then the right side of (DV6) with \(J=12,N=8\) is at most
\(-3E/4000\). The profile can have large individual deviations on sets
of small radial measure.
[Diagonal–variance comparison](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md)

## Pointwise cost

Write the bound as \(-\int A+|\int F|^2\), with \(A=-H_r\) and
\(F=F_r\) as in (DV8). Integrals without a measure below use \(d\nu=e^{-t}dt\).
Put \(x=r^2t/(1-r^2)\), \(a_n=b_n\,d\mu_n/d\nu\), and
\(\epsilon=\epsilon_{12}(r)<23/2000\).
The exact quadratic coefficient of \(A\) at the equal widths is
\[
  D=1-\epsilon w-K_x(-1/2)+\sum_{n=1}^8 a_n Q_n,\qquad
  Q_n=\sum_{m\ne0}q_{n,m}\cos^2(m\pi/3).                         \tag{LB1}
\]
The odd degrees \(n=1,3,5,7\) give the global bound
\[
 A(t,p)\ge
  (0.62a_1+0.46a_3+0.33a_5+0.23a_7-\epsilon w)|z|^2.            \tag{LB2}
\]
Indeed (DV7) allows all other angular degrees to be discarded from the
cost. For a retained degree, the sum of its diagonal loss and its local
squared difference simplifies to
\(2a_n\sum_{m\ne0}q_{n,m}a_m(b)\sum_i(a_m(b)-a_m(p_i))\), where
\(a_m(u)=\sin(m\pi u)/(m\pi)\) and \(b=1/3\).
The first-harmonic pair contributes at least its binomial weight times
\((27-12\sqrt3)/\pi^2\) by the sharp summed sine loss. A non-first
harmonic contributes at least \(-q_{n,m}|\sin(m\pi/3)||z|^2\) by Taylor
expansion after cancellation of the linear terms. When \(3\mid m\),
its contribution is zero. Evaluating the four binomial weights gives
(LB2). For \(x\le1\) use the first term alone. For \(1\le x\le6\), take
termwise minima at the endpoints of \([1,3]\) and \([3,6]\), since
\(a_n=e^{-x}(2\sqrt{x})^n\Gamma(1+n/2)/n!\) is unimodal.
This gives \(A/|z|^2\ge0.15w\) for \(x\le6\) and
\(A/|z|^2\ge1.3w\) for \(t\le1/1000\).
[Sharp summed sine loss](THREE_CELL_EARLY_DIRECTIONAL_788.md#sharp-summed-sine-loss-for-every-number-of-labels)

For \(x\ge6\), the short-shift and long-shift bound in (HD3) gives
\[
 \frac{g_x(p)}{|z|^2}\le
 \frac{3(1+1/x)}{\pi\sqrt{\pi x}}+\frac{e^{-x/4}}{\sqrt{\pi x}}
                         +e^{-x}+\sqrt{\pi x}e^{-3x/4}.             \tag{LB3}
\]
The right side decreases on \(x\ge6\).
The checker evaluates it at \(x=6\) and \(x=16\), giving
\(A/|z|^2\ge0.62\) on \(x\ge6\) and at least \(0.83\) on
\(t\ge10\), where \(x\ge16\). Together the pointwise bounds give
\(A/|z|^2\ge0.15w\) on the full radial domain.
[Radial endpoint estimate, HD3](THREE_CELL_HOMOGENEOUS_DILATION.md#explicit-radial-endpoint-bounds-for-amplitude-sensitive-tests)

## Directed linearized comparison

In the variable \(u=\sqrt t\), choose a lower step weight \(D_0/w\)
for (LB1), separately on each correlation slab of width \(1/2000\).
On a cell \([u_l,u_h]\) use
\[
  1-K_x(-1/2)=1-e^{-x}+
   \tfrac12\sqrt{\pi x}e^{-3x/4}\operatorname{erfc}(\sqrt{x}/2).
\]
Enclose each product by monotonicity of its factors. For \(u\le1\) use
\((1-e^{-x})/w\ge(r^2/(1-r^2))u e^{-x}\). The tail cell \(u\ge8\)
uses \(D\ge1-\epsilon-e^{-x}\). All cells satisfy \(D_0\ge0.9w\).

For one label the derivative probes combine the harmonic coordinates
of each angular degree into one scalar component:
\[
 U_r(t)=\left( r^jL_j(t)\ :1\le j\le12;\quad
 b_n^{1/2}\frac{d\mu_n}{d\nu}\sqrt{Q_n}\ :1\le n\le8\right).
\]
For the directed bound, use radial coefficients at the slab upper
endpoint and angular coefficients at the slab midpoint. For this
frozen \(U_*(t)\), let \(\beta_*=(\int U_*/D_0)/(\int1/D_0)\), and let
\(M_*=\int(U_*-\beta_*)(U_*-\beta_*)^{\mathsf T}/D_0\).
Integration of monomials uses the Gaussian moment recurrence in \(u\).
The directed spectral bound takes \((\operatorname{tr} B^{16})^{1/16}\)
for a dyadic midpoint matrix \(B\) and adds the Frobenius norm of the
entry radii. Scale each frozen radial shift by the ratio of the actual
to the enlarged radial coefficient. This preserves the bound for those
rows. The angular derivative of the \(n\)-th probe is the same probe times
\[
             \frac n{2r}+\frac{(n+1)r}{1-r^2}-\frac{2rt}{(1-r^2)^2}.
\]
Its weighted Hilbert–Schmidt integral is bounded using
\(1/w\le1+t^{-1/2}\) and endpoint bounds, with the minus sign replaced
by a plus. The square root of the frozen norm increases by at most
this derivative norm times half the slab width. The resulting shift
\(\beta\) satisfies \(\|\beta\|\le0.85\) and
\[
 \left\|\int \frac{(U_r-\beta)(U_r-\beta)^{\mathsf T}}{D_0}\right\|<0.85.
                                                                    \tag{LB4}
\]
The largest directed upper bound over the 24 slabs is below \(0.843358\).

Let \(\delta=1/250\). For \(\max_i|z_i|\le\delta\) we also have
\(A\ge0.97D_0|z|^2\). Indeed on the corresponding width paths the
cosine in (DV1) is negative, so \(\partial_cK_x(c)\le\sqrt{\pi x}e^{-x}\).
The change of the diagonal coefficient at width \(1/3\) is bounded by
\((2\pi/3)\sqrt{\pi x}e^{-x}\delta\) after integrating Taylor remainder.
For a nonzero angular harmonic with \(3\nmid m\), lower-bound its square
of differences by its linearized square minus
\((|m|\pi/2)\delta |z_i|^2\), using \(|\cos(m\pi/3)|=1/2\).
For \(3\mid m\), the second derivative vanishes at the equal width,
so the loss is at most \((m\pi)^2\delta^2|z_i|^2/3\).
The checker sums these losses and bounds them by \(0.03D_0\) on all
radial cells using separate endpoint bounds for Gaussian factors and
monomials. Both kinds of products decrease on \(u\ge8\).

## Combining the nonlinear and exceptional parts

Set \(A(t,p)=S(t,p)|z|^2\) wherever \(z\ne0\). On the zero set extend
\(S\) by \(D_0\). The inverse weight \(1/S\) on the good set
\(\max_i|z_i|\le\delta\) is at most \(1/(0.97D_0)\). For arbitrary widths
the bounds (LB2)–(LB3) give a positive lower bound for \(S\).
To bound the excess contribution to (LB4), split the bad set into
\(0\le t<10^{-5}\), \(10^{-5}\le t<10\), and \(t\ge10\).

- Near the origin, \(S\ge1.3w\) and \(\|U_r\|^2\le1.8\). The latter
  follows from \(|L_j(t)|\le e^{t/2}\) in (DV5), the geometric degree
  weights and the angular exponential series. The integral of
  \(\|U_r-\beta\|^2/S\) on this part is at most
  \(2\sqrt{10^{-5}}(\sqrt{1.8}+0.85)^2/1.3\).
- In the middle, \(\|U_r\|^2\le4.8e^t\) by the same series. Using
  the bound \(1.8\) up to \(t=1/1000\), and dividing the rest at \(1,4\),
  the pointwise bounds on \(S\) give \(\|U_r-\beta\|^2/(w S)\le400000\).
  On the bad set \(|z|^2\ge\delta^2\), so the entire contribution is
  at most \(400000E/\delta^2\).
- For \(t\ge10\) we have \(S\ge0.83\) and \(0.97D_0\le1\) by (LB1).
  The excess inverse denominator is at most \(1/0.83-1\). On this tail
  the unshifted radial Gram norm is below \(0.196850\), evaluated by
  the same directed Gaussian moment recurrence with all radial
  coefficients at \(r=0.8\). The unshifted angular trace is below
  \(2.60\cdot10^{-11}\) by separate endpoint bounds. Their sum bounds
  the full unshifted Gram norm. The centered norm is at most
  \((\sqrt{0.196850+2.60\cdot10^{-11}}+0.85e^{-5})^2<0.205\).
  The excess centered Gram norm therefore contributes at most
  \(0.205(1/0.83-1)\).

The full feature moment is unchanged after subtracting the constant
price \(\beta z\), with each angular component lifted in its linearized
direction. Write the remaining angular Taylor error as \(e(t,p)\).
The radial probes are exactly linear. The scalar sine Taylor estimate
and \(\sum_m q_{n,m}m^2=n\) by the binomial variance give
\[
 \|e(t,p)\|^2\le P(t)|z|^4,\qquad
 P(t)=\frac{\pi^2}{4}\sum_{n=1}^8 n b_n\big(d\mu_n/d\nu\big)^2.
\]
The checker bounds \(P/(wS)\le10^6\). For \(t\le1\) it sums the full
exponential series after using \(wS\ge0.15t\). Above \(1\), one uses
\(wS\ge0.15\) and maximizes each \(t^ne^{-2r^2t/(1-r^2)}\) term.
Weighted Cauchy–Schwarz bounds the full feature moment by
\(\sqrt{\int A}\) times the sum of the linear inverse-cost Gram square
root and \(\sqrt{\int\|e\|^2/A}\). Our bounds give its squared ratio to
\(\int A\) at most
\[
 \left(\sqrt{\frac{0.85}{0.97}
          +\frac{2\sqrt{10^{-5}}(\sqrt{1.8}+0.85)^2}{1.3}
          +\frac{400000E}{\delta^2}+0.205(1/0.83-1)}
         +\sqrt{10^6E}\right)^2<0.995,\qquad
                          0\le E\le2\cdot10^{-12}.                \tag{LB5}
\]
Use \(\int A\ge0.15E\) to conclude.

The directed checker verifies the constants, the lower step denominators
and the whole correlation band. The strongest bound in (LB5) enclosed
at the cutoff is below \(0.994464\). The comparison leaves open the sign
for profiles outside this neighborhood. Equivalently, a nonconstant
profile with nonnegative DV6 upper bound must have
\(\bigl|\int F\bigr|^2>3\cdot10^{-13}\). Indeed its squared moment
dominates \(\int A\), which is at least \(0.15E\).

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_weighted_dv6_local_basin.py

[Directed checker](check_three_cell_weighted_dv6_local_basin.py)
