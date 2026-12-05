# Equal-pair splitting in the aligned arc problem

At every positive correlation a monotone radial profile for the
first label can improve when the other two widths are split away
from equality. A separate directed estimate excludes an open
neighborhood of the nearly equal-pair
[shifted-midpoint example](THREE_CELL_SHIFTED_MIDPOINT.md) near \(0.95\).

## Exact split identity and a monotone obstruction

Consider balanced widths
\[
 p=(1-2b,b+h,b-h),\qquad 0\le b\le1/2,\quad |h|\le b,\quad
 \int b\,d\nu=1/3,\quad\int h\,d\nu=0.
\]
Write \(p^0=(1-2b,b,b)\).
With \(F_a\) as in the
[sharp pair comparison](THREE_CELL_SHARP_ALIGNED_PAIR.md), the
aligned gain over \(p^0\) is the integral of
\(D_a(b_t+b_s,h_t+h_s)-D_a(b_t-b_s,h_t-h_s)\) against
\(W I_0(a)\,d\nu(t)d\nu(s)\), where
\[
 D_a(x,y)=\frac{F_a(x+y)+F_a(x-y)-2F_a(x)}2
    =\frac{y^2}{2}\int_{-1}^1(1-|v|)F_a''(x+vy)\,dv,\qquad
 F_a''(x)=e^{a\cos(\pi x)}/I_0(a).
 \tag{AS1}
\]
Apply the arc pairing identity to the second and third widths.
The first width is fixed.

Let \(D\) be the inner radial disk of mass \(1/3\).
Set \(b_\epsilon=\epsilon\) there and \(b_\epsilon=(1-\epsilon)/2\)
outside. This keeps \(\int b_\epsilon=1/3\) and \(p_1\) decreasing
for \(0<\epsilon<1/3\). Take \(h=\epsilon\psi\), where
\(\psi\) is \(+1\) on the inner half of \(D\) by radial mass,
\(-1\) on the other half, and zero outside.
The split is balanced and feasible.

Divide its gain by \(\epsilon^2\) and send \(\epsilon\downarrow0\).
On \(D^2\) the two base arguments of \(F_a''\) tend to zero.
The limiting integrated summand is \(2W e^a\psi(t)\psi(s)\).
On mixed pairs the two base arguments tend to values whose
moduli are \(1/2\), and the squared variations agree, so their
difference vanishes by evenness. Outside \(D\) in both radii,
both variations are zero. Dominated convergence follows from
\(W e^a\,d\nu(t)d\nu(s)\le(1-r^2)^{-1}e^{-(t+s)/(1+r)}dt\,ds\).
Expanding \(e^a\) gives a sum of nonnegative squares for the
limiting integral. The zeroth square is positive because
\(e^{-r^2t/(1-r^2)}\) strictly decreases and the two halves of
\(D\) have equal radial mass. Thus all sufficiently small
positive splits of this form strictly increase aligned stability
at each fixed interior \(r\).

## Directed neighborhoods at \(0.95\)

Let \(D=[0,T]\) now be any initial radial interval. Fix a reference
\(b_*=0\) in \(D\), \(b_*\ge b_0>0\) outside. Assume
\(|b-b_*|\le\epsilon\) and \(|h|\le H\) outside \(D\).
The width constraint gives \(|h|\le\epsilon\) inside \(D\).
For \(c\in[0,1]\), put
\[
 J_r(c)=\iint W e^{ac}\,d\nu(t)d\nu(s)
       =\frac{1-r^2}{1-r^2c^2}
          \left(1+\frac{rc\,\arccos(-rc)}{\sqrt{1-r^2c^2}}\right).
\]
For the formula, change variables to \(t=(1-r^2)x^2\),
\(s=(1-r^2)y^2\), then differentiate the Gaussian quadrant
integral \(\arccos(-z)/(2\sqrt{1-z^2})\) at \(z=rc\).

Let \(c_m=\cos(\pi(b_0-H-2\epsilon))\) and
\(c_o=\cos(2\pi(b_0-H-\epsilon))\).
Assume \(0<b_0-H-2\epsilon\) and \(b_0-H-\epsilon<1/4\),
so both parameters are positive. Discard the nonnegative
\(D_a\) in the negative term of (AS1). Inside \(D^2\) the positive
term is at most \(2\epsilon^2 e^a/I_0(a)\). On mixed pairs the
curvature argument is at distance at least \(b_0-H-2\epsilon\)
from \(2\mathbb Z\), and on exterior pairs it is at distance
at least \(2(b_0-H-\epsilon)\). Indeed the base \(b_t+b_s\)
belongs to \([0,1]\), and a base \(x\in[0,1]\) displaced by
at most \(y\le x\) remains at least \(x-y\) from \(2\mathbb Z\).
Finally, \(\int_D\int W e^{ac}\,d\nu(s)d\nu(t)\le T/(1-rc)\)
by \(2rc\sqrt{ts}\le rc(t+s)\) and explicit integration. The
split gain is at most
\[
 2\epsilon^2 J_r(1)+(H+\epsilon)^2\frac{T}{1-rc_m}
                      +2H^2J_r(c_o).                         \tag{AS2}
\]
The axis profile \(p^0\) differs from its fixed reference
\((1-2b_*,b_*,b_*)\) by at most \(4\epsilon\) in integrated
arc-indicator \(L^1\), so the stability increase is at most
\(8\epsilon\) by the bound one on the smoothed indicators.

Take \(b_*=(1-p_1)/2\) from the balanced 48-annulus
shifted-midpoint input. It has \(T=\log(48/47)\) and
\(b_0=(1-18963439/30000000)/2\).
A directed positive polar expansion through degree 240
bounds the reference axis excess at \(r=.95\) by \(-.00133534\).
For each profile the polar tail is at most \((1+r)r^{241}\)
by Parseval, Jensen, and the factorial coefficient bound.
The same bound applies to the difference of the tails.
The two exact stabilities have nonnegative Hermite series
of mass \(2/3\) above their fixed constant. Their derivatives
both belong to \([0,2/(3(1-u))]\) for \(r\le u\) since
\(n u^{n-1}\le\sum_{j=0}^{n-1}u^j\).
Consequently transport to the whole band \([.949999,.950001]\)
with (AS2) and the \(8\epsilon\) bound gives these strict reserves.

| \(L^\infty\) deviation of \(b\) from \(b_*\) | Maximum outer split \(H\) | Stability deficit greater than |
| ---: | ---: | ---: |
| 0 | .038 | .0000396 |
| .000025 | .035 | .0000838 |

[Directed checker](check_three_cell_fixed_axis_split.py)
· [Balanced input](three_cell_shifted_midpoint_trial.json)

    .venv/bin/python -B research/plurality-stability/check_three_cell_fixed_axis_split.py
