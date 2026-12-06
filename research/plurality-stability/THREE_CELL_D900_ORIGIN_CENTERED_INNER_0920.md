# Origin-centering enlarges the relative D900 inner basin

Let \(p(t)\) be an arbitrary balanced width law, \(z=p-(1,1,1)/3\),
and \(E=\int w_r|z|^2\,d\nu\), using the lower row \(w_r\) of (AP7)
with refinement one. On the full band \(.892\le r\le.920\),
\[
             |\beta_1|\le10^{-8}\quad\Longrightarrow\quad
             X_r(p)\le-E/500.                                    \tag{OC1}
\]
Here \(X_r\) is the aligned gain and \(\beta_1\) is the original
fixed physical D900 head. In the ordered frame \(x_1\le4\cdot10^{-9}\)
suffices, since \(|\beta_1|^2\le6x_1^2\). The proof permits every
pointwise width excursion and hence every ordinary angular arrangement.
[Compact-core comparison and notation](THREE_CELL_D900_COMPACT_CORE_INNER_0920.md)
· [Fixed probe bound (FB1)](THREE_CELL_FIXED_D900_WIDTH_BASIN.md).

## Center the pairing using ordinary balance

Use \(d_r=1-r^2\), \(\kappa_r=r^2/d_r\),
\(W_r=d_r^{-1}e^{-\kappa_r(t+s)}\) and \(a_r=2r\sqrt{ts}/d_r\)
from (CI2). For the nonnegative angular density \(b\) of total mass
one, \(K_r=W_rB(a_r)\) and \(B(0)=1\). Replace the pairing by
\[
 K_r^c(t,s)=K_r(t,s)-K_r(t,0)-K_r(0,s)+K_r(0,0)
 =d_r^{-1}(e^{-\kappa_r t}-1)(e^{-\kappa_r s}-1)
                   +W_r[B(a_r)-1].                              \tag{OC2}
\]
For \(z\) it gives exactly the same quadratic form by ordinary balance.
Centering at the origin leaves the compact Taylor correction
unchanged. Set its box width to \(\delta=1/125\), and use the same
compact intervals \(I_r\) and \(P_r\) as in (CI2). The directed estimate
for an arbitrary scalar displacement \(f\) is
\[
 \langle f,K^c_r f\rangle-\int w_rf^2\,d\nu-P_r(f)
 \le -.005\int w_rf^2\,d\nu +324\left|\int f\,d\nu\right|^2.       \tag{OC3}
\]

Apply the change of scale of (CI2). The radial exponent in each of
the three origin evaluations in (OC2) transforms exactly, with
the same outside factor \(C=d_\ell/(d_r b_0^2)\). The positive powers
of \(a\) are ordered as in (CI2) after the change. Thus the new signed
form at the left endpoint uses one additional feature
\(v=\int e^{-\kappa_\ell t'}g(t')\,d\nu(t')\).
For \(m=\int g\,d\nu\) the correction and mean price are
\(-2mv/d_\ell+(1/d_\ell-320)m^2\).
Use the old signed Fourier–Laguerre matrix with one unit of the
mean price and add the two squares
\[
 \frac{v^2}{(d_\ell c)^2}
       -\left(cm+\frac{v}{d_\ell c}\right)^2,\qquad
                  c=\sqrt{319-1/d_\ell}.
\]
The cross Gram integrals use the original moments with one or two
extra factors \(e^{-\kappa_\ell t'}\). The checker reduces the original
row by \(.006w_\ell\) and applies the same directed signed-matrix
criterion as in (CI2), with both omitted remainders below
\(.001 w_\ell\) in total. Restoring those remainders gives \(.005\).
On undoing the scaling the mean price is \(320d_\ell/d_r<324\).
All 56 closed slabs of width \(.0005\) are checked. The smallest certified positive-block pivot exceeds \(.3612\).

## Bound the bad-set pairing by the same weighted energy

Write \(\omega(t)=\min(1,\sqrt t)\) and \(w_r\ge.69\omega\)
as in (CI2). For \(E\le10^{-14}\), let \(B_0\subset I_r\) be the
set where some displacement exceeds \(\delta\) in absolute value.
Let \(N\) be the norm of the pairing \(K^c_r\) with one input
restricted to \(B_0\), on \(L^2(w_r\,d\nu)\). Then
\[
                       N^2\le 80000\,E/\delta^2 .                \tag{OC4}
\]
Indeed, use the squared Hilbert–Schmidt integral of (OC2) and
\((u+v)^2\le2u^2+2v^2\). For the first term,
\(\int d\nu/w_r\le(1+\sqrt\pi)/.69\) and
\((1-e^{-\kappa_r t})^2/w_r(t)^2\le6/.69^2\) by \(\kappa_r<6\).
Since \(\int_{B_0} w_r\,d\nu\le E/\delta^2\), the first
contribution to the coefficient in (OC4) is bounded by
\(2d_r^{-2}(1+\sqrt\pi)6/.69^3\).

For the second term,
\(\lvert B(a)-1\rvert\le e^a\min(a,1)\) since \(b\) is a
probability density. The squared kernel, with the two factors
of radial density included, has exponential factor
\[
 \exp\left(-A(t+s)+\frac{4r}{d_r}\sqrt{ts}\right),
 \qquad A=\frac{1+r^2}{d_r}>7.
\]
Complete the square in \(\sqrt s\). Its center is at most \(\sqrt t\)
and the remaining exponent is nonpositive. Dividing by the
\(t\)-density and \(w_r(t)^2\) when charging \(\int_{B_0}w_r\,d\nu\)
leaves \(e^t/w_r(t)^2\).
For \(1/16\le t\le4\) this is at most \(e^4/.69^2\).
The remaining \(s\)-integral after inserting \(1/\omega(s)\)
is at most \(2(3\sqrt{\pi/7}+1/7)\). To see this, integrate
\(2(1+\sqrt s)\) in \(\sqrt s\), extend the shifted integration
to the whole real axis, and bound its center by two.
For \(t\le1/16\), use \(a_r^2=(2r/d_r)^2ts\).
Then \(te^t/w_r(t)^2\le e^{1/16}/.69^2\). The remaining integral
is bounded by the integral of
\(2[(1/4+|x|)^2+(1/4+|x|)^3]e^{-7x^2}\), which is less
than \(3/5\). Taking the larger of the two bounds and adding the
first contribution proves (OC4) with directed constants.

For \(b=z1_{B_0}\) and \(g=z-b\), balance gives
\(\int g\,d\nu=-\int b\,d\nu\). For \(\eta=6\cdot10^{-4}\),
\[
 \int_{B_0}w_r^{-1}\,d\nu
 \le J=\frac1{.69}\left(2\eta+\frac{E}{.69\,\delta^2\eta^2}\right).
\]
Use \([0,\eta^2]\) for the first term and
\(w_r^2\ge .69^2\eta^2\) on the rest. The fake diagonal cost
from applying the Taylor improvement to \(g\) on the entire
core is at most \(120000E\,E_r(g)/\delta^2\), as in (CI1).
The mixed pairing costs at most
\(.002 E_r(g)+(N^2/.002)E_r(b)\), and the pairing of \(b\)
with itself at most \(NE_r(b)\). The directed scalar check gives
\[
 \begin{split}
 .005-.002-120000E/\delta^2 &> .002,\
 1-N-324 J-N^2/.002 &> .002 .
 \end{split}
\]
Together with (OC3) this gives \(X_r(p)\le-E/500\).
For \(E>10^{-14}\), (FB1) and the row comparison in (CI1)
give \(X_r(p)\le2|\beta_1|^2-.0225E\le-E/500\) under the
head guard in (OC1).

[Directed compact-core checker](check_three_cell_d900_compact_core_inner_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_compact_core_inner_0920.py --origin-centered --band --jobs 10
~~~
