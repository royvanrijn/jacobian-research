# Arbitrary balanced changes in a noise-scale vertex disk

Let \(9/10\le r<1\), \(d=1-r^2\), and let \(T\) be a
centered regular three-cell simplex in the plane. Suppose an
ordinary balanced partition \(A\) agrees with \(T\) outside
\(B_{(11/20)\sqrt d}\). If \(m=\gamma_2(A\ne T)\), then
\[
                            S_r(T)-S_r(A)\ge\frac{m^2}{100d}.
\tag{VB1}
\]
The entire vertex assignment may be arbitrary. The proof does
not use a graph, slope bound, or stationary winner equation.

There is also a version that charges the mass change.
Suppose \(B\) agrees with \(T\) outside \(B_{\sqrt d/2}\).
Write \(m=\gamma_2(B\ne T)\) and
\(v=\int(1_B-1_T)\,d\gamma_2\) in the centered label plane.
Then
\[
 d\,[S_r(T)-S_r(B)]\ \ge\
                .15m^2-.17m\|v\|-\|v\|^2
             \ \ge\ .10m^2-1.145\|v\|^2 .
\tag{VB2}
\]
Thus a core with \(\|v\|\le m/4\) has deficit at least
\(.045m^2/d\) by the first inequality.

## Reference regret in the whole vertex disk

Write \(\lambda\sqrt d\) for the defect radius and let
\(e=1_B-1_T\). For a transfer \(i\to j\) at inward
distance \(t\ge0\), use the reference score contrast
lower bound
\[
 g_r(t)=\tfrac12\big[\Phi(2rt/\sqrt d)-1/2\big]
  \ \ge\ \frac{t}{2\lambda\sqrt d}
              [\,\Phi(2r\lambda)-1/2\,].
\]
The first bound is the reflected-cone estimate following
(BW2), and the second is concavity on the depth
interval \([0,\lambda\sqrt d]\).
In the pair frame \((z,t)\) the source sector has
\(z\ge-t/\sqrt3\). On a fixed depth fiber in the disk,
the length of its allowed \(z\)-interval is at most
\(\sqrt{\lambda^2d-t^2}+t/\sqrt3\le2\lambda\sqrt d/\sqrt3\).
Thus the mass of all six ordered transfers of depth
at most \(u\) is at most \(2\sqrt3\,\lambda\sqrt d\,u/\pi\).
Layer cake gives, for the total score regret \(L\),
\[
         2dL\ \ge\
        \frac{\pi[\Phi(2r\lambda)-1/2]}
                   {4\sqrt3\,\lambda^2}m^2 .
\tag{VB3}
\]
In particular this retains the half-ray restriction on
shallow transfers of the arbitrary core.

## Exact positive Mehler expansion

Write \(z=x/\sqrt d\) in the core and put
\(a(z)=\exp(-r^2|z|^2/2)\). The relative Mehler kernel
with both arguments in these coordinates is
\[
             d^{-1}a(z)a(w)e^{r z\cdot w}.
\]
Consequently the quadratic transfer energy is exactly
\[
 d\langle e,T_r e\rangle
   = \sum_{n\ge0}\frac{r^n}{n!}
       \left\|\int a(z)e(x)\otimes z^{\otimes n}
                                  \,d\gamma_2(x)\right\|^2 .
\]
This follows by expanding the exponential and using the
Euclidean tensor norm; termwise integration is justified
by absolute convergence on the compact core.

For \(n\ge1\) and \(\lambda\le11/20\),
\(s\mapsto e^{-r^2s^2/2}s^n\) is increasing on
\([0,\lambda]\), by differentiating its logarithm.
Using \(|e(x)|=\sqrt2\) on the defect,
\[
 \sum_{n\ge1}\frac{r^n}{n!}
       \left\|\int a(z)e(x)\otimes z^{\otimes n}
                                    \,d\gamma_2(x)\right\|^2
      \le 2m^2 e^{-r^2\lambda^2}(e^{r\lambda^2}-1).
\tag{VB4}
\]
Put \(a_\lambda=e^{-r^2\lambda^2/2}\) and
\(c_\lambda=(1+a_\lambda)/2\).
The weighted zeroth mode satisfies
\[
 \left\|\int a(z)e(x)\,d\gamma_2(x)-c_\lambda v\right\|
             \le (1-a_\lambda)m/\sqrt2 .
\tag{VB5}
\]
This is the pointwise range bound
\(|a-c_\lambda|\le(1-a_\lambda)/2\).

Subtract (VB4) and the squared (VB5) bound from (VB3)
in the exact deficit identity \(S_r(T)-S_r(B)=2L-\langle
e,T_re\rangle\). At \(\lambda=11/20\), \(v=0\),
the directed margin is greater than \(.01149\) over
the full interval of \(r\), which proves (VB1).
At \(\lambda=1/2\) the directed margin for \(v=0\)
exceeds \(.1562\).
For \(v\ne0\), expanding the squared (VB5) bound and using
\(c_\lambda\le1\) gives the first comparison in (VB2),
because \(\sqrt2(1-e^{-1/8})<.17\).
Young's inequality gives the second comparison.
One can retain the entirely explicit squared bound in
(VB5) if a centered exterior transfer is being coupled
to this vertex term.

For the directed check, use one thousand rate intervals
of width \(1/10000\) with lower endpoint starting
at \(.90\). In (VB3) evaluate the Gaussian CDF at the
lower endpoint. In (VB4) evaluate the decaying
factor at the lower endpoint and the increasing
factor at the upper endpoint. In (VB5) the range
\((1-a_\lambda)\) increases with \(r\), so use the
upper endpoint. All the quantities compared are
continuous at the endpoint \(r=1\) in this normalized
ledger. The theorem itself assumes \(r<1\).

## The signed interaction with an exterior transfer

For an exterior defect \(q\), the same exact expansion
shows how the vertex can be coupled to an annular estimate.
Put \(V=\int a(x/\sqrt d)e(x)\,d\gamma_2(x)\)
and \(B_q=\int a(y/\sqrt d)q(y)\,d\gamma_2(y)\).
The zeroth part of the mixed interaction is exactly
\(2 V\cdot B_q/d\).
When the full partition is balanced, \(v=-\int q\,d\gamma_2\).
Thus this is a signed coupling with its exterior mass,
up to the explicit (VB5) error in replacing \(V\)
by \(c_\lambda v\). The combined zeroth contribution
to the deficit is
\[
                      \frac{\|B_q\|^2-\|V+B_q\|^2}{d}.
\]
For \(n\ge1\) the exact mixed contribution uses the
same tensors as (VB4) and the corresponding exterior
tensors, with coefficients \(2r^n/(dn!)\).
This identifies the signed term that remains when the
outer comparison allows nonzero vertex mass. The
compact-defect theorem by itself does not control that
mixed interaction for arbitrary outer profiles.

[Reference score contrast following (BW2)](THREE_CELL_BALANCED_WINNER_DEPTH.md)
· [Half-ray central comparison (WP2)](THREE_CELL_WIDE_POLAR_COMPARISON.md)
· [Directed scalar ledger](check_three_cell_vertex_balance.py)

## A pinned tripod at a larger microscopic radius

Let \(T\) be a centered three-cell regular simplex in
the plane, \(0<r<1\), \(d=1-r^2\), and \(\epsilon=(1-r)/r\).
Use coordinates obtained by multiplying each physical
point by \(\sqrt r/\sqrt d\).
Suppose an ordinary planar partition \(A\) agrees with
\(T\) outside \(B_R\) in these coordinates, where \(R\ge1\).
Let \(m\) be the Lebesgue area of the mismatch in these
coordinates. There is no volume or slope hypothesis.

With
\[
 b=(1+\epsilon)^{-3}
     \exp\left[-\frac{\epsilon R^2}{2}
                    \left(1+\frac1{1+\epsilon}\right)\right],
 \qquad
 \kappa_R=\frac{1}{8\cdot10^6R^3},
\]
one has
\[
 \frac{2\pi r^2}{d}\,[S_r(T)-S_r(A)]
 \ \ge\
    \left[b\kappa_R-\frac{1-b+1-e^{-\epsilon R^2}}{\pi}\right]m^2 .
\tag{RP1}
\]
In particular, when \(0<\epsilon\le1/(3\cdot10^7R^5)\),
the left side is at least \(m^2/(16\cdot10^6R^3)\).
This is a fixed-radius microscopic comparison. It
requires the stated exterior agreement.

### The exact weight and the reference regret

Write \(K\) for convolution by the standard planar
Gaussian \(G\), \(t=1_T\), \(f=1_A\), \(e=f-t\), and
\(W(x)=e^{-\epsilon|x|^2/2}\).
The pair density in these coordinates is
\((d/(2\pi r^2))G(x-y)W(x)W(y)\).
Thus the normalized deficit on the left of (RP1) is
\[
             D_W=2L_W-Q_W,\qquad
 L_W=-\langle We,K(Wt)\rangle,\quad
 Q_W=\langle We,K(We)\rangle .
\]
Use \(L_E=-\langle e,Kt\rangle\) and \(Q_E=\langle e,Ke\rangle\)
for the unweighted Euclidean relative comparison.
Both are finite because \(e\) is compactly supported.

For any ordered pair of distinct labels \(i,j\), let
\(\sigma_{ij}\) reflect their reference sectors into one
another and let \(n\) be the inward unit normal into
\(T_i\). Put \(F(x)=K(t_i-t_j)(x)\) for \(x\in T_i\).
For \(0<c\le1\) homogeneity of \(T_i\) gives
\[
 F(cx)=c^2\int_{T_i}
     [G(c(x-y))-G(c(x-\sigma_{ij}y))]\,dy .
\]
If \(x,y\in T_i\), both \(n\cdot x,n\cdot y\) are
nonnegative, and the integrand is
\[
 G(c(x-y))\bigl(1-e^{-2c^2(n\cdot x)(n\cdot y)}\bigr).
\]
Here \(G(c(x-y))\ge G(x-y)\).
Concavity of \(s\mapsto1-e^{-s}\) on \(s\ge0\)
gives \(1-e^{-c^2s}\ge c^2(1-e^{-s})\).
It follows that \(F(cx)\ge c^4 F(x)\) for all
\(x\in T_i\), including points beyond the outgoing
half-ray.

Completing the square in the weighted Gaussian source gives
\[
 K(Wt_i)(x)
   =\frac{e^{-\epsilon|x|^2/[2(1+\epsilon)]}}{1+\epsilon}\,
           Kt_i\left(\frac{x}{\sqrt{1+\epsilon}}\right).
\]
For example, after completing the square inside the
integral, the source has covariance \((1+\epsilon)^{-1}I\)
and mean \(x/(1+\epsilon)\). Dilate it about the origin
and use that \(T_i\) is a cone.
Apply the inequality for \(F\) with
\(c=(1+\epsilon)^{-1/2}\) and multiply by the weight
\(W(x)\) from the observation endpoint.
At a transfer inside \(B_R\) this gives the pointwise
lower bound \(b\) times the unweighted score regret.
Integrating proves \(L_W\ge bL_E\).

### Interaction error and the relative coefficient

The Gaussian kernel is bounded by \(1/(2\pi)\), and a
nonzero label transfer vector has squared norm two.
Since both endpoints of \(Q_W-Q_E\) lie in \(B_R\),
the product \(W(x)W(y)\) is between
\(e^{-\epsilon R^2}\) and one.
Consequently
\[
      Q_E\le m^2/\pi,\qquad
        |Q_W-Q_E|\le (1-e^{-\epsilon R^2})m^2/\pi.
\]
Keep the Euclidean regret and energy together:
\[
 \begin{aligned}
 D_W
 &\ge 2bL_E-Q_E-(1-e^{-\epsilon R^2})m^2/\pi\\
 &= b(2L_E-Q_E)-(1-b)Q_E
                        -(1-e^{-\epsilon R^2})m^2/\pi\\
 &\ge b\kappa_Rm^2-
                       (1-b+1-e^{-\epsilon R^2})m^2/\pi.
 \end{aligned}
\]
The last step uses \(2L_E-Q_E\ge\kappa_Rm^2\)
from (QJ6). In the negative term, \(1-b\ge0\),
so an upper bound on \(Q_E\) gives the displayed
lower bound. This proves (RP1).

For the explicit sufficient noise bound use
\[
 1-b\le-\log b\le\epsilon(3+R^2),
       \qquad 1-e^{-\epsilon R^2}\le\epsilon R^2.
\]
When \(\epsilon\le(3\cdot10^7R^5)^{-1}\) and \(R\ge1\),
the loss in the coefficient relative to \(\kappa_R\)
is at most
\[
 \frac{4}{3\cdot10^7}
 +\frac{\epsilon(3+2R^2)}{\pi\kappa_R}
 \ \le\ \frac{4}{3\cdot10^7}+\frac49 <\frac12.
\]
Here \(\log(1+\epsilon)\le\epsilon\) and \(\pi>3\).
Thus the resulting comparison has the stated positive
fraction of the Euclidean coercivity.

[Polynomial pinned tripod coercivity (QJ6)](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md)
