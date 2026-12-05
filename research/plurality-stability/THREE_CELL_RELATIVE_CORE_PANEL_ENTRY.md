# Relative entry by finite core means at correlation \(0.95\)

Let \(x=|X|/\sqrt2\), \(d\mu(x)=2x e^{-x^2}\,dx\), and
\(w(x)=\min(x,1)\). Partition \([1/40000,2]\) into finitely
many intervals, including the breakpoints \(1/50,3/20,1/4\).
An interval \([l,u]\) inside one of the four successive bands
may have length at most \(k\min(l,1)/600000\), with multipliers
\(k=18,6,2,1\), respectively.
At \(r=19/20\), let \(p(x)\) be a balanced three-width profile.
Assume that the three mean widths on each interval lie in
\([1/3-1/50,1/3+1/50]\). No restriction is imposed on the
individual widths inside an interval or outside the core.
Then the aligned-arc gain is strictly negative unless \(p=b\)
almost everywhere. The conclusion also holds for actual circle
partitions by circular rearrangement.

The proof avoids a mesh error independent of the width profile.
It uses weighted stability and pays kernel oscillation with the
Jensen variance discarded by the averaging. The uniform mesh
guarantee is conservative. A geometric mesh up to \(x=1\)
and constant steps afterward use fewer than \(2.02\) million
intervals. The relative criterion below also
allows direct sharper interval checks for a specified family of
panels.

## Exact decomposition at the panel means

Let \(P\) average with respect to \(\mu\) on each core interval,
and leave the other radii unchanged. Put \(u=Pp\), \(e=p-u\),
\(z=u-b\) and
\[
 E_u=\int w|z|^2\,d\mu,\qquad V=\int w|e|^2\,d\mu.
\]
The profile \(u\) is balanced. Its only possible violations of
the pointwise cube below \(x^2=4\) are in \(x<1/40000\),
of measure less than \(10^{-9}\).
The [directed sparse-core comparison](THREE_CELL_SPARSE_CORE_WIDTH_BASIN.md) therefore gives
\[
 X_r(u)\le -E_u/3000 .
\]
Indeed its relative upper coefficient is less than \(0.999556\)
and the comparison row is uniformly greater than \(4w/5\)
for those masks. This last row constant is also checked in the
panel replay.

Write \(d=1-r^2,\ \kappa=r^2/d,\ q=2r/d\),
\[
 K(x,y,\theta)=W e^{qxy\cos\theta},\quad
 W=d^{-1}f(x)f(y),\quad f(x)=e^{-\kappa x^2},\qquad
 K^\circ=K-W .
\]
Write \(K_P=P_xP_yK\) and use subscripts on the other kernels in
the same way. The positive averaged kernel \(K_P\) still
decreases with angular distance. Since its coefficients and
\(u\) are constant within each averaged panel,
\(S_{K_P}(u)=S_K(u)\), and successive Jensen inequalities give
\[
 S_{K_P}(p)-S_{K_P}(u)\le -J V
\]
whenever their lower variance charge is \(Jw(x)\) on the core.
Radii left unaveraged introduce no variance.

For the constant angular part, \(S_W\) is the square of the
three \(f\)-weighted width integrals, divided by \(d\).
The \(W_P\) difference between \(p\) and \(u\) vanishes exactly.
Balance among the three labels cancels the baseline terms
in the remaining \(W\) comparison. Define
\[
 C_f^2=\int f^2/w\,d\mu,\qquad
 \delta_f^2=\int |f-Pf|^2/w\,d\mu .
\]
The remaining upper is at most
\(d^{-1}(2C_f\delta_f\sqrt{E_u V}+\delta_f^2 V)\).

Let \(\Delta=K^\circ-(K^\circ)_P\) and let
\[
 \varepsilon=\sup_{x>0}\frac1{w(x)}
            \int\|\Delta(x,y,\cdot)\|_\infty\,d\mu(y).
\]
A signed angular kernel \(k\) has all three width Hessian
entries bounded in absolute value by \(\|k\|_\infty\), by the
paired-arc primitive. The linear score at \(b\) cancels
pointwise by the centered label sum. Taylor expansion from
\((u(x),u(y))\) to \((p(x),p(y))\) therefore bounds the remaining
difference by the integral of
\[
 \|\Delta\|_\infty\left[
 (|z(x)|+|z(y)|)(|e(x)|+|e(y)|)
          +\tfrac12(|e(x)|+|e(y)|)^2\right].
\]
The symmetric Schur bound with weight \(w\) pays this with
\(4\varepsilon\sqrt{E_uV}+2\varepsilon V\).
Together the three comparisons give
\[
 X_r(p)\le-\frac{E_u}{3000}
   -\left(J-2\varepsilon-\frac{\delta_f^2}{d}\right)V
   +\left(4\varepsilon+\frac{2C_f\delta_f}{d}\right)
                                      \sqrt{E_uV}.            \tag{RPI1}
\]
Thus any certified \(J,\varepsilon,\delta_f\) for which the
two-by-two quadratic is negative gives a finite entry test.
There is no uniform additive error to pay near \(p=b\).

## The variance charge

For two paired node means in the \(1/50\) cube, use the first
\(1/20\) of each Taylor path in the first width, then average the
two Jensen orders. If \(v\) is the other fixed node mean and
\(\xi\) is on that portion of the path, then
\(2\sin(\pi \xi)\sin(\pi v)>1\) and
\(\cos(\pi(\xi-v))>97/100\).
All later Taylor curvature has the favorable sign.
The lower row per unit variance is therefore the first-argument
panel average of
\[
  \frac{39}{1600}\int_{1/40000}^2
       W\big(e^{(97/100)qxy}-e^{-(3/100)qxy}\big)\,d\mu(y).
\]
The factor accounts for both ordered Jensen steps.
The replay bounds this row below by \(0.04136\,w(x)\).
It retains the first \(128\) positive polar powers and uses
incomplete Gaussian moments on the integration interval.
On the input radial panels, use the secant lower bound with
a directed curvature error, as in the sparse-core row.
For each averaging cell \(\min w\ge (\max w)/(1+h_{\max})\),
where \(h_{\max}\) is the largest relative length multiplier
times \(h\). Thus \(J=1/25\) holds for \(h_{\max}\le 1/1000\).

## The relative kernel oscillation

Every moved coordinate differs by at most its local permitted
relative length times \(w\), and lies in the core.
The following bounds assume the largest relative length is
at most \(1/1000\). For row parameters \(x,y\), denote
any such moved values by \(x',y'\) and set
\(U=W(x',y')e^{q x'y'}\), \(a'=q x'y'\). Completing the square
against \(d\mu(y)\) gives the bound
\[
 U\,d\mu(y)\le21y\exp[-(y-rx)^2/\sigma^2]\,dy,\qquad
 \sigma^2=d/(99/100)<1/10.
\]
Indeed \(|y'^2-y^2|\le4h+h^2\) and
\(|(y'-rx')-(y-rx)|\le2h\).
The sum of these two exponent errors, with a \(1/100\)
quadratic widening, is less than \(\log(1.02)\).
For \(W\) alone one can use the same bound centered at zero
with the extra prefactor \(e^{-\kappa x'^2}\).

For the first coordinate, differentiating \(K^\circ\)
and retaining angular-distance decay gives
\[
 \sup_\theta|\partial_{x'}K^\circ|
 \le U\left[q|y'-r x'|+\min(2q y',1/(e x'))\right]
                      +2\kappa x'W.                         \tag{RPI2}
\]
Here \(e\) inside the denominator is the base of natural
logarithms. This follows by writing the differentiated
full exponential with \(c=\cos\theta\) and using
\(\max_{s\ge0} s e^{-s}=1/e\) on the term \(q y'(1-c)\).
There is the symmetric bound for the second coordinate.
A bound preserving the zero at the other radial origin is
\[
 |\partial_{y'}K^\circ|\le q x' (1+2\kappa y'^2)\,U,          \tag{RPI3}
\]
from \(|e^{a'c}-1|\le a'e^{a'}\).

Write \(M_k(x)\) for the integral
\(\int_0^\infty y^k e^{-(y-rx)^2/\sigma^2}\,dy\), and
write \(N_1(x)\) for the same first moment with an additional
factor \(|y-rx|\). By Gaussian moments and
\(y\le x+|y-rx|\), the bounds needed are
\[
\begin{aligned}
 M_1(x)&\le .57x+.1,& N_1(x)&\le .1x+.029,\\
 M_2(x)&\le .57x^2+.2x+.029,&
 M_4(x)&\le .57x^4+.4x^3+.174x^2+.04x+.009 .
\end{aligned}
\]
Use these polynomial upper bounds in the following formulas.

For moves in \(x\), the row divided by \(h w(x)\) is zero
off the core. On the core it is at most
\[
 \begin{split}
 C_x={}&420[N_1(2)+.002M_1(2)]\\
 &+\max\left(31.5M_1(2),\
             840[M_2(1/4)+.001M_1(1/4)]\right)+6.3 .
 \end{split}
\]
In (RPI2), use \(1/(e x')\le1.5\) for \(x\ge1/4\) and
\(2q(y+.001)\) otherwise. The last term uses
\(2\kappa x'e^{-\kappa x'^2}<3\).

For moves in \(y\), split by the unchanged row variable \(x\).
On \(x\le1/4\), (RPI3), \(x'/x\le1.001\) and \(w(y)\le y\)
give the row divided by \(h w(x)\) at most
\[
 C_{\rm small}=420(1.001)
                       [1.00004 M_2(1/4)+40M_4(1/4)] .
\]
For \(1/4\le x\le3\), use the symmetric (RPI2),
\(|x'-r y'|\le d x+r|y-rx|+.002\),
\(x/w(x)\le3\), and \(1/w(x)\le4\).
The three terms of that bound give the upper
\[
 C_{\rm mid}=
 420[.3M_1(3)+.008M_1(3)+.3+.116]
 +21(.37)(.57\cdot3+.1\cdot4)
 +21(20)(4)(.01+.001\cdot.029).
\]
In the middle term use \(w(y)/(e y')\le.37\);
in the last use the centered zero-mean Gaussian envelope for
\(W\) and \(y'w(y)\le(y+.001)y\).
Finally, for \(x>3\), only \(y\) moves. Since \(y\le2\), the
cruder row upper \(42(40+20x)e^{-10(rx-2)^2}\) suffices.
It decreases past \(3\) and is less than \(5\) there.

To allow the larger intervals at small radii, for any cutoff
\(a_0\le1/4\) use the local first-coordinate bound
\[
 C_x(a_0)=420[N_1(a_0)+.002M_1(a_0)]
       +840[M_2(a_0)+.001M_1(a_0)]+2.1\min(3,20a_0).
\]
It follows from the same estimates with \(x,x'\le a_0\).
Use \(C_{\rm small}\) with \(1/4\) replaced by \(a_0\)
for the corresponding local second-coordinate bound.
For the added contribution from \(y\le a_0\), use (RPI3),
\(w(y)\le y\), and the integral of \(y^2\) up to \(a_0\).
The resulting row constant, uniformly over \(x\), is at most
\[
 R(a_0)=420(3.001)(1+20a_0^2)a_0^3/3 .
\]
For \(x\le3\), use \(x'/w(x)\le3.001\).
For \(x>3\), use the decreasing bound
\(x e^{-10(rx-a_0)^2}\).
If the relative length bound is \(k h\) on a band ending at
\(a_0\), multiply its local first-coordinate bound by \(k\).
For the second coordinate, charge the original bound plus
\(\sum (k-1)R(a_0)\), using the three enlarged bands.
The checker certifies that every resulting row is bounded
by \(969.597h\). Thus \(\varepsilon\le1000h\).

For \(f=e^{-\kappa x^2}\), the maximum \(|f'|\) is less than
three, and it is at most \(2/5\) in the first band.
Integrate the squared interval oscillation against
\(d\mu/w\), using \(\int_0^a w\,d\mu\le2a^3/3\) for \(a\le1\).
The checker gives \(\delta_f\le(16/5)h\), while \(C_f<5/3\).
Thus the last coefficient in (RPI1) is at most \(4110h\)
and the residual coefficient is at least
\(1/25-2000h-106h^2\).
They satisfy
\[
 (4110h)^2<\frac4{3000}(1/25-2000h-106h^2)
             \qquad (h\le 1/600000).
\]
This proves the stated finite entry test. All bounds have strict
reserve at \(19/20\): the lower Jensen row is a finite
continuous enclosure, the derivative bounds stay valid
on a sufficiently small rate neighborhood, and the sparse-core
coercivity persists there. Consequently the same panel and width
conditions also work on an open rate interval containing \(19/20\).
This final interval has no numerical endpoints.

[Directed entry checker](check_three_cell_relative_core_panel_entry.py)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_relative_core_panel_entry.py
