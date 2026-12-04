# Coupling the radial and first two angular modes

Let \(p(t)\) be the circular width vector, \(b=(1/3,1/3,1/3)\),
\(z=p-b\) and \(d\nu(t)=e^{-t}\,dt\). Assume ordinary balance
\(\int z\,d\nu=0\). Use \(F_m(p)=\sin(m\pi p)/(m\pi)\) componentwise.
The aligned gain is the radial energy minus the exact diagonal and
the sum of the positive angular variances.

For \(0\le u,v\le M<1\), put \(d_0=|u-v|\), \(s=u+v\), and
\(x=\cos^2(\pi s/2)\). The ratio of the squared first two responses
to \((u-v)^2\) equals
\[
 a(d_0)x+b(d_0)(2x-1)^2,\quad
 a(d)=\left(\frac{2\sin(\pi d/2)}{\pi d}\right)^2,\quad
 b(d)=\left(\frac{\sin(\pi d)}{\pi d}\right)^2.
\]
At \(d_0=0\) the desired inequality follows by continuity. Both
coefficients decrease on \([0,M]\). On a cell of allowed
differences \([l,u]\), one has \(x\ge0\), and if \(2M-l<1\)
one has \(x\ge\cos^2(\pi(2M-l)/2)\) because \(s\le2M-l\).
Use directed lower endpoints for both coefficients and this bound
on \(x\). The minimum of the resulting quadratic is evaluated at
its vertex projected onto the interval of possible \(x\). The
checker verifies \(B=.213\) at \(M=2/3\), \(B=.181\) at \(M=.70\),
\(B=.134\) at \(M=.75\), and \(B=.107\) at \(M=.78\).

Write the positive mixed radial kernel at angular degree \(m\)
as \(K_m(t,s)=2d^{-1}e^{-r^2(t+s)/d}I_m(2r\sqrt{ts}/d)\), with
\(d=1-r^2\). The variance at \(m\) equals one half its product
integral against \(|F_m(p(t))-F_m(p(s))|^2\). This is the
paired Fourier representation including both signs of \(m\).
For \(a>0\), the integral representation of \(I_m(a)\) is
proportional to
\[
 (a/2)^m\Gamma(m+1/2)^{-1}
 \int_{-1}^1 e^{av}(1-v^2)^{m-1/2}\,dv.
\]
After integration by parts,
\(I_{m+1}(a)/I_m(a)\) is the mean of \(v\) against the probability
measure proportional to \(e^{av}(1-v^2)^{m-1/2}\,dv\). It lies
in \((0,1)\). Hence \(K_1\ge K_2\). On any interval \(I\) where
the width cap applies, the first two angular variances together
pay \(B\) times the radial Dirichlet form of \(K_2\) with both
radii in \(I\).

For full \(I\), the row integral of \(K_2\) is
\(R_2(t)=2[1-(1-e^{-x})/x]\), \(x=r^2t/d\). This follows by
integrating the absolutely convergent polar series for \(I_2\):
putting \(n=2j\), the coefficient after integrating the second
radius equals \(2e^{-x} x^j j/(j+1)!\). Its sum gives the formula.
The row is increasing in \(x\). For \(I=[S,T]\), the same
positive series multiplies term \(n\) by \(\mu_n(I)\).
On a correlation slab \([\ell,u]\), a directed lower bound for
this mass is
\[
 \left[P_{1+n/2}(T/(1-\ell^2))-
       P_{1+n/2}(S/(1-u^2))\right]_+ .
\]
Here \(P_\alpha\) is the unit-scale Gamma distribution function.
Every polar density term \(e^{-x}x^{n/2}\) has its minimum
on a compact \(x\)-interval at one of its endpoints. This gives
the lower step row \(W\le D_*+B1_I R_{2,I}\), with the original
origin rule for \(D_*\).

The angular \(m=2\) pairing is \(2\) times the OU block of degree
\(2j\) in the normalized radial functions
\[
 Z_j(t)=t L_{j-1}^{(2)}(t)/\sqrt{j(j+1)},\qquad j\ge1 .
\]
In all cases its positive contribution after extracting the
Dirichlet form is \(2B\sum_j r^{2j}|\langle Z_j1_I,z\rangle|^2\).
For full \(I\), the identity
\(tL_{j-1}^{(2)}=\sum_{q=0}^{j-1}L_q-jL_j\) and balance put this
energy in the ordinary Laguerre coordinates. The finite energy
matrix is \(H=I+A^{\mathsf T}\Lambda A\), with
\(A_{jq}=u^{j-q}\) for \(q<j\), \(A_{jj}=-j\), and
\(\Lambda_{jj}=2B/[j(j+1)]\). For proper \(I\), keep the ordinary
basis and the \(1_I Z_j\) basis jointly, including the full
cross Gram of the two sets of functions. The finite energy
matrix in that basis is the identity.

The off-diagonal Hermite generating function gives
\[
 e^{-t/2}|Z_j(t)|=
 \left|
 \mathbb{E}\frac{H_{j-1}(G)H_{j+1}(G)}
 {\sqrt{(j-1)!(j+1)!}} e^{i\sqrt t\,G}
 \right|\le1 .
\]
The usual radial tail argument applies to the \(Z_j\) terms
with the same origin factor \(w(t)=\min(\sqrt t,1)\); restricting
their input to \(I\) can only decrease the resulting input
norm. With \(J\) terms in both heads, the total relative tail
is at most
\((1+2B)u^{2J+2}(1+1/(1-u^2))\sup_t [w(t)/W(t)]\).
On \(L^2(W\,d\nu)\), center all probes in \(d\nu/W\) by ordinary
balance, and form their joint Gram \(G\). A positive pivot
check for
\(P=H-\tau yy^{\mathsf T}\) and \(kP^{-1}-G\), plus the tail,
proves
\[
  X_r(p)\le\tau|\beta(p)|^2-(1-c)\int W(t)|z(t)|^2\,d\nu(t)
\]
on the width-capped class, where \(c=k+\mathrm{tail}<1\) and
\(\beta=\int\varphi z\,d\nu\) is the remaining single scalar
probe with two centered label coordinates. In a rate slab, all
positive spectral factors are bounded at \(u\); all lower
row factors are controlled across the slab. The angled
remainder beyond the allocated Dirichlet form is still
available to a comparison for nonzero \(\beta\).

## Exact soft cap

Define
\[
 Z_B(w)=\max_{0\le v\le w}
 \left[B(w-v)^2-\sum_{m=1}^2|F_m(w)-F_m(v)|^2\right]_+.
\]
For each coordinate pair charge its deficit to the larger
width. This extends the preceding bound to all profiles by
adding the local cost
\[
 \int_I R_{2,I}(t)\sum_i Z_B(p_i(t))\,d\nu(t).
\]
Since \(Z_B\) vanishes on the certified cap and is at most \(B\),
the charge is at most \(2B\,\nu\{t\in I:\max_i p_i(t)>M\}\)
when \(M>1/2\). Alternatively, retain \(\mathscr D_r-D_*|z|^2\)
and use the net excess in this formula. At \(r=.95\), \(t=3\),
\(I=[.2,4]\), and a pure width, the independent directed check
encloses unused diagonal reserve by \(0.017145574\) and the
\(B=.134\) soft charge below by \(0.242412454\).
Thus the blanket self-payment inequality fails. A weighted cap
overshoot bound can still suffice, with the exact charge
retained in a priced comparison.

## A quadratic charge for exceptional radii

A one-sided version strengthens the soft comparison. It is enough
that one width vector satisfy \(\max p_i\le21/50\) to have
\[
 \sum_{m=1}^2 |F_m(p)-F_m(q)|^2\ge .213|p-q|^2
 \qquad(q\in\Delta_3).                                      \tag{HC1}
\]
If \(\max q_i\le2/3\), the scalar \(2/3\) cap proves (HC1).
For the rest, simultaneously permute labels so \(q_1\ge2/3\)
and \(q_2\ge q_3\). Use \(p_1,p_2,q_2,q_3\) as independent
coordinates of the two simplices. The directed checker subdivides
their four-dimensional rectangle. Each retained box satisfies
the inequality by interval substitution or by the value at its
center and a directed bound for the gradient across the box.
Linear width bounds discard the remaining boxes. All 482 binary
splits cover the initial domain including its faces.

The directed replay also gives a bound for unrestricted width
pairs. Write \(z_p=p-b\) and \(z_q=q-b\). Then
\[
 .213|p-q|^2-\sum_{m=1}^2 |F_m(p)-F_m(q)|^2
             \le \frac32 |z_p|^2 |z_q|^2 .                   \tag{HC2}
\]
It suffices to check this when both largest widths exceed
\(21/50\) by (HC1) and when the larger of those two maxima
exceeds \(2/3\) by the scalar cap result. Swap the profiles if
necessary so the latter maximum is in \(p\). The replay covers
the cases where the dominant labels agree and differ. In each
case use the two other coordinates of \(p\) and of \(q\),
restricting the dominant labels by the width ordering. A
four-dimensional directed cover tests the displayed
polynomial and trigonometric expression and its gradient.
The quadratic-in-each-profile bound pays much less than
charging all exceptional widths their maximum cost.

For \(I=[1/5,4]\), define the exceptional set
\(D=\{t\in I:\max p_i(t)>21/50\}\). Apply (HC1) to every pair
outside \(D\times D\) and (HC2) on \(D\times D\).
In the central-window comparison with \(B=.213\) and
\(.949\le r\le .95\), the added cost is at most
\[
 \frac34\iint_{D\times D}
          K_2(t,s)|z(t)|^2|z(s)|^2\,d\nu(t)d\nu(s).
\]
To bound the coefficient relative to the radial row, first use
\(I_2(a)\le I_0(a)\le e^a\sqrt{\pi/(8a)}\) by integrating
\(e^{-2a\theta^2/\pi^2}\) on \(0\le\theta\le\pi\).
For a fixed \(s+t=v\), the numerator bound has the factor
\(e^{2r\sqrt{ts}/d}/(ts)^{1/4}\). It increases with
\(\sqrt{ts}\ge1/5\) since \(2r/d>5/2\), so set
\(\sqrt{ts}=v/2\). The resulting kernel majorant is
\(\sqrt{\pi}\exp(rv/(1+r))/(2\sqrt{dr}\sqrt{v/2})\).
Its logarithm is convex in \(v\). In the denominator, both
radii are at least \(\max(1/5,v-4)\) and one is at least \(v/2\).
Use the product of the increasing sharp lower step row at
these two locations to bound \(W(t)W(s)\) from below.
Splitting \(v\) at the resulting step boundaries verifies
\((3/4)\sup_{I^2} K_2/(W(t)W(s))<66\). Hence
\[
 X_r(p)\le \tau|\beta|^2-(1-c)\int W|z|^2\,d\nu
                 +66\left(\int_D W|z|^2\,d\nu\right)^2 .
 \tag{HC3}
\]
Here \(c,\tau,W,\beta\) are the same as in the retained
\([.949,.95]\) central-window comparison. Thus (HC3) does
not impose a pointwise width hypothesis. Its usefulness away
from equal widths depends on controlling the weighted mass of
the flagged region \(D\).

## Replays

The shared full-axis probe at cap \(M=.75\) is proved on
\([.915,.95]\). At \(r=.95\), \(M=.78\) on the full axis gives
\(c=.999148583\). Requiring \(M=2/3\) only on \([.2,3]\)
gives \(c=.992636272\), and requiring \(M=.70\) only on \([.2,4]\)
gives \(c=.992264528\). On \([.949,.95]\), \(M=2/3\)
on \([.2,4]\) gives \(c=.997534027\).
There is no cap on the complementary radii in these window
statements. The proof reduces the zero-moment slice and
provides a one-probe energy bound elsewhere.

[Directed checker](check_three_cell_two_harmonic_radial_coupling.py)
· [Probe and interval data](three_cell_two_harmonic_radial_coupling.json)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_two_harmonic_radial_coupling.py
