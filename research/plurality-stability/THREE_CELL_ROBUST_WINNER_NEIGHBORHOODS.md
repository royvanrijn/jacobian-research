# Gaussian winner exclusions using clipped polar probes

Fix one of the rate bands \([0.89998,0.90002]\) or
\([0.94998,0.95002]\). A balanced partition differing from a
nonsimplex two-annulus six-angle coloring by Gaussian label
distance at most \(1/10{,}000\) or \(1/50{,}000\), respectively,
cannot be a global maximizer. The comparison includes every
coloring up to the retained angular and label symmetries.
It strengthens the radius \(1/(3\cdot10^9)\) in (BW14).

## Robust two-point winner comparison

Let \(A\) be the grid coloring, \(B\) any balanced competitor,
and \(D=\gamma(A\ne B)\). Fix probes \(x,y\) of colors \(i,j\)
in their original panels. Write
\[
  \phi_{A,r}(z)=T_r(1_{A_j}-1_{A_i})(z).
\]
Choose measurable probe sets \(E_x,E_y\) inside the original
panels with slightly more than \(D\) Gaussian mass each.
If the sets are contained in Euclidean balls of radii \(h_x,h_y\)
about their probes, then points \(x',y'\) of the original labels
persist under \(B\) inside \(E_x,E_y\), on sets of positive
measure. At such points the stationarity condition for \(B\)
would require
\(\phi_{B,r}(x')-\phi_{B,r}(y')\le0\).

For \(r\in[r_0-\eta,r_0+\eta]\), put \(b=r_0+\eta\),
\(d=1-b^2\), \(R=\max(|x|,|y|)\). From the exact Gaussian
conditional density,
\[
 \|\nabla \phi_{B,r}\|_\infty\le L_b=b\sqrt{2/\pi}/\sqrt d,
\quad
 |\partial_r\phi_{A,r}(z)|\le \frac{|z|\sqrt{2/\pi}}{\sqrt d}
                                      +\frac{4b}{d\,\mathrm e}.
\]
These are the fixed-score derivative charges used in (BW14).
For the mismatch charge, retain the difference of the two kernels
instead of bounding two separate score changes:
\[
\begin{split}
|\phi_{B,r}(x)-\phi_{B,r}(y)-\phi_{A,r}(x)+\phi_{A,r}(y)|
&\le 2D\,\|M_r(x,\cdot)-M_r(y,\cdot)\|_\infty\\
&\le
\frac{2D e^{R^2/2}}{d}
       \min\bigl(1,(R+1/\sqrt{\mathrm e d})|x-y|\bigr).
\end{split}
\tag{RN1}
\]
The transfer is bounded by two and supported on its mismatch set,
proving the first inequality. For the second, complete the square
in the centered Mehler density:
\[
 M_r(z,w)=\frac{e^{|z|^2/2}}{1-r^2}
                   \exp[-r^2|w-z/r|^2/(2(1-r^2))].
\]
The difference of two nonnegative values is bounded by the maximum.
The mean-value bound follows because
\(\nabla_z M_r=M_r\,r(w-rz)/(1-r^2)\).
Set \(u=w-z/r\). The derivative has the two factors
\(z\) and \(ru/(1-r^2)\); maximizing the norm of the second times
its Gaussian envelope gives \(1/\sqrt{\mathrm e(1-r^2)}\).
The segment from \(x\) to \(y\) has norm at most \(R\).
The constants then move in the required direction at \(r\le b\).

A certified lower bound \(m\) for the original gap
\(\phi_{A,r_0}(x)-\phi_{A,r_0}(y)\) comes from (BW9).
The witness remains positive whenever
\[
 m>L_b(h_x+h_y)
   +\eta\left[(|x|+|y|)\sqrt{2/\pi}/\sqrt d+8b/(d\,\mathrm e)\right]
   +\frac{2D e^{R^2/2}}d
           \min\bigl(1,(R+1/\sqrt{\mathrm e d})|x-y|\bigr).
\tag{RN2}
\]
Every charge is uniform in the unknown candidate and uses the
exact original score or exact Gaussian kernel, with no price estimates.

## Clipped polar probes

Write a probe as \((s,\theta)\) in polar coordinates and pick
a rational radius \(h>0\). Intersect its original panel with
the polar rectangle
\[
 |s'-s|\le 3h/5,\qquad
 |\theta'-\theta|\le\frac{4h}{5(s+3h/5)} .
\]
This stays within distance \(h\) of the probe, because
\[
 |s'e^{i\theta'}-s e^{i\theta}|^2
  =(s'-s)^2+2s's(1-\cos(\theta'-\theta))
  \le (3h/5)^2+(4h/5)^2 .
\]
Clipping on a radial or angular boundary leaves a genuine
polar rectangle. Its Gaussian mass is exactly
\[
 \frac{\theta_+-\theta_-}{2\pi}
          (e^{-s_-^2/2}-e^{-s_+^2/2}).
\]
Clipping permits witnesses near the sides of their original panels. Numeric proposals maximize (RN2)'s margin among the
previous 302 probes, using a directed verification of the
angular and radial interval endpoints in the final replay.
The charges depend on the assigned masses and the same exact
Gaussian scores.

## Conical grid controls

Five representatives repeat the inner labels on the outer
annulus. One is a simplex. For each of the four others,
at least one label occupies two nonadjacent \(60^\circ\)
sectors. For a fixed pair of physical radii, compare that
label's self-interaction with a single \(120^\circ\) sector.
The contributions within its two \(60^\circ\) subarcs are
unchanged. For the two cross interactions, place the
subarc centers at angular separation \(\pi/3\) for the simplex
and \(2\pi/3\) or \(\pi\) for the grid color. For each relative
offset in \([-\pi/3,\pi/3]\), the circular distance in the
adjacent pair is at most that in the dispersed pair, including
where the latter folds across \(\pi\). Thus the change is
pointwise favorable for every radial pair. The angular measure
in a single cross interaction whose offset is
\(-\pi/3+[0,\varepsilon]\) is exactly \(\varepsilon^2/(8\pi^2)\),
from the triangular density for the offset of two subarcs.
There the adjacent circular distance is at most \(\varepsilon\)
and the dispersed one at least \(\pi/3\).

For both radii \(s,t\in[1/2,1]\), use
\[
 M_r(s,t,\theta)
 =\frac{1}{1-r^2}\exp\left[
 \frac{rst(\cos\theta-r)}{1-r^2}
 -\frac{r^2(s-t)^2}{2(1-r^2)}\right].
\]
If \(r\in[a,b]\) and \(\cos\varepsilon>b\), the first
term of the exponent at the adjacent angles is nonnegative.
The ratio of the dispersed to adjacent density on this
region is at most
\(\exp[-a(\cos\varepsilon-1/2)/(4(1-a^2))]\).
The joint stability gap is thus at least
\[
 G=\frac{\varepsilon^2}{4\pi^2}
 \bigl(e^{-1/8}-e^{-1/2}\bigr)^2
 \frac{\exp[-b^2/(8(1-b^2))]}{1-a^2}
 \left[1-\exp\left(-\frac{a(\cos\varepsilon-1/2)}
                              {4(1-a^2)}\right)\right].
\tag{RN3}
\]
Take \(\varepsilon=2/5\) in the .90 band and \(1/4\) in
the .95 band. No other label contributes negatively.
The directed lower bounds on \(G\) are \(0.0003741680\)
and \(0.0002644370\), respectively. Any mismatch of mass
\(D\) changes stability by at most \(2D\), by coupling
the two endpoints. This handles all four controls on
the entire indicated balls.

## Replay

The directed checker verifies the orbit completeness, exact
clipped-box masses and strict signs in (RN2) and (RN3).
The 538 nonconical orbits in each band have least certified
robust gap \(0.02630765\) and \(0.01013396\), respectively.
The nonconical balls exclude stationary winners. The remaining
nonsimplex balls exclude global maximizers by score comparison.

The result concerns continuous neighborhoods of the finite
set of reference colorings. A complete B17 cover of distant
candidates remains open.

[Directed checker](check_three_cell_robust_winner_neighborhoods.py) · [Exact witnesses](three_cell_robust_winner_neighborhoods_verification.json.xz)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_robust_winner_neighborhoods.py
~~~
