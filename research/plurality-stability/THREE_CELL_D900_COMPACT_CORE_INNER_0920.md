# A compact-core relative D900 comparison through .920

For \(t=|x|^2/2\) let \(d\nu(t)=e^{-t}dt\), and
write \(z(t)=p(t)-(1,1,1)/3\) for the displacement of an ordinary
balanced width law. For the lower step row \(w_r\) of (AP7) with
refinement one, put \(E_r=\int w_r|z|^2d\nu\).
The aligned gain \(X_r\) satisfies
\[
  |\beta_1|\le10^{-12}\quad\Longrightarrow\quad
  X_r(p)\le-E_r/500
       \qquad(.892\le r\le.920).
                                                               \tag{CI1}
\]
The bound permits arbitrary pointwise widths. The first head is
the original fixed physical D900 head. In particular
\(x_1\le4\cdot10^{-13}\) is inside the comparison because
the label order gives \(|\beta_1|^2\le6x_1^2\).
Ordinary angular arrangements inherit the aligned bound.
[Sharp paired comparison (AP1–AP7)](THREE_CELL_SHARP_ALIGNED_PAIR.md)
· [Fixed probe bound (FB1)](THREE_CELL_FIXED_D900_WIDTH_BASIN.md).

## Use the sharper width comparison only on the compact core

Let \(d_r=1-r^2\), \(\kappa_r=r^2/d_r\),
\(W_r(t,s)=d_r^{-1}e^{-\kappa_r(t+s)}\), and
\(a_r(t,s)=2r\sqrt{ts}/d_r\). In the unnormalized angular convention
write the pairing row in (AP4) as \(K_r=W_r B(a_r)\) and its
diagonal as \(\int W_r A(a_r)\,d\nu(s)\). Here
\[
 B(a)=\int_0^1 b(v)e^{a\cos\pi v}\,dv,\qquad
 A(a)=\int_0^1 h(v)e^{a\cos\pi v}\,dv,
\]
where the two pieces, split at \(2/3\), are
\[
 b(v)=\begin{cases}1+v/2,&v<2/3,\4-4v,&v\ge2/3,\end{cases}
 \quad
 h(v)=\begin{cases}1-5v/2,&v<2/3,\-2+2v,&v\ge2/3.\end{cases}
\]
These densities follow from the overlap formulas for \(d_a\)
and \(\xi_a\) in (AP1): \(B=I_0(1+\xi_a)\) and
\(A=I_0(1+\xi_a-d_a)\). The row \(w_r\) is a lower bound for
the intervening diagonal.

Where both widths are within \(\delta=1/100\) of \(1/3\),
Taylor's integral formula in the sum and difference variables
gives the angular gain upper
\[
 \frac14\sum_i
 [e^{a c_m}(z_i(t)+z_i(s))^2-e^{a c_d}(z_i(t)-z_i(s))^2],
 \quad
 c_m=\cos(2\pi/3-2\pi\delta),\quad c_d=\cos(2\pi\delta).
\]
The linear terms sum to zero. This uses the upper curvature
of the positive Taylor term and the lower curvature of the
negative term on their full segments.
[Signed Taylor comparison](THREE_CELL_HIGH_ALIGNED_HERMITE.md#signed-hermite-comparison-near-equal-widths).

The change from the AP4 quadratic to this sharper quadratic
has pairing correction \(Q_r=W_r[(e^{a c_d}+e^{a c_m})/2-B(a)]\)
and diagonal correction obtained by integrating
\(D_r=W_r[(e^{a c_d}-e^{a c_m})/2-A(a)]\).
On each rate slab \([\ell,u]\) of width \(1/2000\) choose
the physical core \(I_r=[0,4\kappa_\ell/\kappa_r]\).
For a scalar displacement \(f\), let
\[
 P_r(f)=\int_{I_r} |f(t)|^2\int_{I_r}D_r(t,s)\,d\nu(s)d\nu(t)
               -\langle 1_{I_r}f,Q_r1_{I_r}f\rangle .
\]
Thus \(P_r\) is the amount saved by changing the quadratic only
on pairs in the core. The verified estimate is
\[
 \langle f,K_r f\rangle-\int w_r f^2d\nu-P_r(f)
 \le -.011\int w_r f^2d\nu+65\left|\int f\,d\nu\right|^2 .
                                                               \tag{CI2}
\]
It holds also for unbalanced \(f\). The penalty on its mean is
used for the clipped core below.

## Transport the signed operator over a correlation slab

Set \(b_0=\kappa_r/\kappa_\ell\), \(\alpha_r=1-1/b_0\),
and \(t'=b_0t\). Apply the change to both variables, and use
\(g(t')=e^{\alpha_r t'}f(t'/b_0)\). The damped pair factor is
then exactly \(W_\ell(t',s')\) with external factor
\(C=d_\ell/(d_r b_0^2)\). The angular argument becomes
\(a_\ell(t',s')(\ell/r)\). The physical core becomes \([0,4]\)
and \(\int g\,d\nu=b_0\int f\,d\nu\).

The powers of \(a\) in \(B(a)\) have nonnegative coefficients.
For even powers this follows from \(b(v)\ge0\). For odd powers
fold \(b(v)-b(1-v)\) on \([0,1/2]\). It changes sign once from
positive to negative, at \(2/7\). The first cosine moment is
positive, as follows also from \(8-27/4=5/4\) for the first
angular mode of (AP4). Multiplying by the decreasing
\(\cos^{n-1}\pi v\) preserves the sign for every odd \(n\ge1\).
Every term of the pairing is a nonnegative multiple of a
square. Therefore the transformed base pairing is at most
\(C\langle g,K_\ell g\rangle\).

The checker expands both compact corrections into powers of
\(a_\ell\) through degree 154. The coefficients in each are
positive after the zero constant term. For the additional
pairing use their upper rate factor \(1\), and for the
additional diagonal retain their lower factor \((\ell/u)^n\).
The lower row transforms exactly as \(w_r(t'/b_0)=w_\ell(t')\).
After division by \(C\), its coefficient in the integral is
\((r/\ell)^2 e^{-\alpha_r t'} w_\ell(t')\).
For the additional diagonal the outside factor is one because
the integral in the second variable contributes \(b_0^{-1}
d_\ell/d_r\). Inside that integral its density has the factor
\(e^{\alpha_r s'}\ge1\). Use \(e^{-\alpha_u t'}\) for both lower
diagonal weights. The compact omitted tails are bounded by the
Taylor remainder using \(a_\ell\le2\ell\,4/d_\ell\) and
\(W_\ell e^{a_\ell}\le d_\ell^{-1}e^{8\ell/(1+\ell)}\).
Each remainder contains \(\min(1,\sqrt{t'})\min(1,\sqrt{s'})\)
from the high power. The same estimate applies when restricting
to a compact row, with the factor \(e^{\alpha_r s'}\le e^{4\alpha_u}\).

The lower polynomial diagonal is evaluated against the actual
Gaussian radial weights. For \(x=\sqrt{t'}\) it has the form
\(e^{-\kappa_\ell x^2}P(x)\) with nonnegative polynomial
coefficients. On the first row factor out \(x\).
On each other subinterval, use the tangent to
\(\log P(e^v)\) at the logarithm of the positive midpoint.
This function is convex by the log-sum-exp identity. Its
tangent gives a lower bound \(P(x)\ge P(c)(x/c)^m\),
\(m=cP'(c)/P(c)\). The exponential times this power has
concave logarithm in \(x\), so use its smaller endpoint
value. The directed slope interval determines the correct
endpoint enclosure. This keeps the cancellation between
the size of the polynomial and its Gaussian factor.

## Directed spectral verification

The base angular Fourier form is (AP4), retaining the
ordinary radial constant and Laguerre degrees through 100.
Its odd harmonics of degree at most 200, with frequency
through 92, make positive squares. The even harmonics in
the same range contribute negative squares. The ordinary
mean penalty \(64|\int g\,d\nu|^2\) is one additional negative
square. The compact correction adds 154 positive squares
on the functions \(1_{[0,4]}(t')e^{-\kappa_\ell t'}t'^{\,n/2}\).
The reciprocal-row Gram integrals use their signed joint
products with the same Laguerre functions. Each step
integral is a Gaussian moment with exponent \(1-\alpha_u\)
plus the damping of the selected compact factors.

For the base omitted positive modes use the ordinary OU
form at \(h=.975\). Put \(q=\ell/h\). The radial contribution
above degree 200 is bounded by \(q^{202}\) times its
\(h\)-form, and the same odd positive angular tail above
degree 200 by \(2q^{201}\) times the radial \(h\)-form.
An individual angular radial pairing is dominated by
the radial \(h\)-kernel because \(0\le I_m\le I_0\).
The remaining omitted odd frequencies contribute a multiplier
at most \(16q^{93}/(\pi^2\,93^2(1-q^2))\).
For the radial \(h\)-kernel in \(L^2(w_\ell e^{-\alpha_u t'}d\nu)\),
use \(w_\ell\ge (69/100)\min(1,\sqrt t)\) and the symmetric Schur
function \(e^{t/2}/\sqrt{w_\ell(t)e^{-\alpha_u t}}\)
for the conjugated operator. Set
\(M=1-(1/2+\alpha_u)(1-h^2)\).
The tilted conditional Gaussian has covariance
\((1-h^2)I_2/M\). Its expectation of \(s^{-1/2}\) is
maximized at zero by radial decrease. Thus the Schur norm is
at most \((1+\sqrt{\pi M/(1-h^2)})/((69/100)M)\), since the
directed test gives \((1/2+\alpha_u)h^2/M\le1/2\).
These three tail multipliers and the compact remainder
together cost less than .001 of the original lower row.

With the exact row reduced to \(.987w_\ell\) before the
compact correction, the checker proves the finite signed
pairing is below that row, times \(e^{-\alpha_u t'}\).
Writing the positive and negative feature maps as \(U_+\)
and \(U_-\), the test is
\[
 I-U_+U_+^*+
 U_+U_-^*(I+U_-U_-^*)^{-1}U_-U_+^*\succ0 .
\]
The Woodbury identity gives the claimed upper bound on
\(U_+^*U_+-U_-^*U_-\) after weighting by the row.
Every slab passes the directed check. The smallest certified
positive-block pivot exceeds .498. Restoring the tail and undoing
the scaling gives (CI2).
The mean penalty becomes \(64d_\ell/d_r<65\).

## The exceptional-set cost is relative

Let \(E=E_r\le10^{-22}\). Let \(B_0\) be the bad
set inside \(I_r\) where some width leaves the \(\delta\) box.
Use \(b=z1_{B_0}\) and \(g=z-b\). Only pairs inside \(I_r\)
with both endpoints off \(B_0\) were guaranteed the sharper
Taylor comparison. The extra charge in applying \(P_r(g)\)
is at most \(120000\,E\,E_r(g)/\delta^2\).
Indeed \(|D_r(t,s)|\le 120000w_r(t)w_r(s)\) on the core.
The zeroth coefficient cancels, so apply the mean value
bound \(|D_r|\le 3 W_r a_r e^{a_r}\) and
\(\sqrt t\le(200/69)w_r(t)\) on \(t\le4\).
The resulting bound on the fake diagonal follows from
\(\int_{B_0}w_r\,d\nu\le E/\delta^2\).

Let \(J_B=\int_{B_0}(1+\sqrt t)\omega(t)^{-1}dt\), where
\(\omega=\min(1,\sqrt t)\). The squared norm of the
pairing with one input in \(B_0\) is at most \(290J_B\).
For this, use \(K_r\le(4/3)W_r e^{a_r}\) and
\(w_r\ge(69/100)\omega\). Its squared conjugated Gaussian
exponent is \(-a(t+s)+b_1\sqrt{ts}\) with
\(a=(1+r^2)/d_r>7,\ b_1=4r/d_r\).
Complete the square in \(\sqrt s\), obtaining the upper
row integral \(2[(1+\sqrt t)\sqrt{\pi/a}+1/a]\) before the
prefactor, and drop its remaining exponential decay.
For \(\varepsilon=2\cdot10^{-6}\),
\[
 J_B\le 2\varepsilon+\varepsilon^2+
 \frac{2e E}{(69/100)\delta^2\varepsilon^2}+
 \frac{3e^4 E}{(69/100)\delta^2}.
\]
The three terms come from the radial intervals
\([0,\varepsilon^2]\), \([\varepsilon^2,1]\), and \([1,4]\).
The separate mean penalty is bounded by
\(65|\int b\,d\nu|^2\le (6500/69)J_B E_r(b)\).

Combining the two profiles in (AP4) and applying (CI2)
to \(g\) gives the negative terms \(-.011 E_r(g)-E_r(b)\).
The remaining pairing costs are at most
\(\sqrt{290J_B}[2\sqrt{E_r(g)E_r(b)}+E_r(b)]\).
Absorb the mixed term by
\(.005 E_r(g)+(290J_B/.005) E_r(b)\).
The directed constants leave \(X_r(p)\le-E/200\).
Finally, for \(E>10^{-22}\), the two lower
step rows obey \(w_r\le(13/10)\omega\) and
\(w_{\ell,\mathrm{FB1}}\ge(3/4)\omega\).
Then \(X_r\le2|\beta_1|^2-(.039)(15/26)E\le-E/500\)
for \(|\beta_1|\le10^{-12}\). This proves (CI1).

[Directed compact-core checker](check_three_cell_d900_compact_core_inner_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_compact_core_inner_0920.py --band --jobs 8
~~~
