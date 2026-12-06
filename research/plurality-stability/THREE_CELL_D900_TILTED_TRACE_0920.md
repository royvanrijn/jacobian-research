# A tilted radial trace comparison at .920

For the fixed physical D900 probes of (JM), write
\(h(p)=(x_1,y_1,x_2,y_2)\) in one common label frame. Define
\[
 {\cal R}(p)=\int\sum_{i=1}^3(p_i(t)-1/3)^2\,d\nu(t),
 \qquad d\nu(t)=e^{-t}dt.
\]
This is the ordinary centered radial \(L^2(\nu)\) trace in width
units. It has no additional weight, correlation factor or
angular normalization. Put
\[
 h_0=(.2135,.1212,.0768,.1033),\quad
 \eta=(-7.0019,.9021,1.7323,-2.3757),\quad
 \lambda=5.1807,\qquad
 G(p)=\lambda({\cal R}(p)-.13825)+\eta\cdot(h(p)-h_0).
\]
For every measurable balanced width law \(p\),
\[
 U_{.920}(p)-S_{.920}(T)<-.00362+G(p).
 \tag{TT1}
\]
In particular the entire trace sublevel \(G(p)\le0\) is excluded
at \(.920\), for every ordinary angular realization and without
a stationarity assumption.

On \([.892,.920]\) the same gate gives a strict aligned and
ordinary comparison. For \(r>.892\) its deficit exceeds
\(.00034(r-.892)/.028\) by the unrestricted aligned comparison
at the left endpoint. The constant balanced law gives
\(G=.781708525>0\), so any admitted law has strict comparison
at \(.892\) as well. On the ordered first physical rectangle
\([.208,.229]\times[.106,.125]\) the deficit instead exceeds
\(.000126\) uniformly on the closed interval, by the clipped
left reserve. It exceeds \(.00362\) at the right endpoint.

Six exact balanced width laws in the low positive ray satisfy
the gate with negative slack of magnitude greater than \(.002\).
Their measured physical heads span a four-dimensional affine
space, with a directed simplex determinant greater than
\(2.68\cdot10^{-8}\). The convex hull of these width laws
remains inside the gate. Each of the six laws has ordinary
\(L^1\) width separation greater than \(.04\) from *every*
earlier WH1 hull, as checked by exact bounded signed tests.
They are therefore outside the ordinary and conditional winner
tubes of the hulls, and outside the original AL17 tube.
The evidence does not require that their physical heads escape
all earlier augmented price exclusions.

## An upper Taylor row for an arbitrary width segment

Use the exactly balanced step law \(q\) in the rational input
and let \(e=p-q\). Fix \(r=.920\), \(d=1-r^2\).
At radius \(t\), let
\[
 \psi_i(t)=2T_r g_{q,i}\big(\sqrt{2t}\,e^{\,\mathrm{i}\pi q_i(t)}\big),
\]
where \(g_{q,i}\) is the individually centered reference arc
indicator for label \(i\). Thus \(\psi_i\) is the first
width derivative of \(U_r\). Write \(b_i(t)=\min(q_i(t),1-q_i(t))\).
At the width \(q+v e\), the sum of two widths for label \(i\),
and also two minus that sum, is at least
\((1-v)b_i(t)\) when one endpoint is \(t\).
Consequently the positive term in (TA2) uses the angular
cosine at most \(\cos(\pi(1-v)b_i(t))\) for the term charged
to \(e_i(t)^2\). Apply
\((e_i(t)+e_i(s))^2\le2e_i(t)^2+2e_i(s)^2\) by symmetry
and discard the negative part of (TA2). This yields
\[
 U_r(p)-U_r(q)\le
 \int\sum_i \bigl(\psi_i(t)e_i(t)+C_i(t)e_i(t)^2\bigr)\,d\nu(t),
 \qquad
 C_i(t)=2\int_0^1 u\,J_{\cos(\pi u b_i(t))}(t)\,du.
\]
Here the one-end row is
\[
 \begin{split}
 J_c(t)
  &=\frac{e^{-r^2t/d}}d\int_0^\infty
        e^{-s/d+2rc\sqrt{ts}/d}\,ds\\
  &=e^{-a}+
       c\sqrt{\pi a}\,e^{-(1-c^2)a}\bigl(1+\operatorname{erf}(c\sqrt a)\bigr),
       \qquad a=\frac{r^2t}{d}.
 \end{split}
\]
The coefficient \(2u\) comes from Taylor's integral remainder
after substituting \(u=1-v\). On each reference interval
\(b_i(t)\) is constant. Since \(J_c\) is increasing in \(c\)
and \(c=\cos(\pi u b_i(t))\) decreases in \(u\), a left sum
with exact panel weights \(u_{\rm right}^2-u_{\rm left}^2\)
bounds the integral. The replay uses 48 panels. On a radial
subinterval use the lower endpoint in the exponential factors
and the upper endpoint in the square-root and error-function
factors. This comparison uses the whole width triangle for
\(p\), including cells of zero width.

## Exact support over the width triangle

Let \(\phi_1,\phi_2\) be the two physical probe functions, and
\(\gamma=(.0207,.1465,0)\). Put
\[
 B(t)=\gamma+
 \phi_1(t)(\eta_1+\eta_2,\eta_2,0)
 +\phi_2(t)(\eta_3+\eta_4,\eta_4,0).
\]
Ordinary balance removes \(\gamma\). The definition of the
physical coordinates then gives
\(\int B(t)\cdot(p-q)\,d\nu=\eta\cdot(h(p)-h(q))\).
For each radius form the pointwise upper support
\[
 M(t)=\max_{w\in\Delta_3}
  \left[
    \sum_i C_i(t)(w_i-q_i(t))^2+
       (\psi(t)-B(t))\cdot(w-q(t))-
       \lambda\sum_i(w_i-1/3)^2
  \right].
\]
The same candidate \(p\) enters its trace and both head
probes. Integrating gives
\[
 U_r(p)-S_r(T)\le G(p)+
 \left[U_r(q)-S_r(T)+\lambda\,.13825+
      \eta\cdot(h_0-h(q))+\int M\,d\nu\right].
\]
For \(t\le12\), the checker bounds all data on directed radial
intervals. Split the triangle by the signs of \(w_i-q_i\)
and choose the directionally correct endpoint of each linear
coefficient. On every resulting polygon the maximum of the
diagonal quadratic is bounded by the edge endpoints, its
admissible edge stationary values, and any interior maximum.
A negative definite two-dimensional Hessian has only its
single stationary point to test. If the Hessian is indefinite
or has a nonnegative direction then a maximum is on the
boundary, or extends to the boundary along a flat direction.

The pointwise prices use the finite polar derivative through
degree 340, with all retained harmonics. In the conditional
price the radial factor for degree \(n\), after removing the
constant angular coefficient, is
\(e^{-r^2t/d}r^n(t/d)^{n/2}/\Gamma(1+n/2)\).
The omitted angular sum in that degree is bounded by \(n+1\).
For \(n>340\) its resulting radial majorant is increasing
up to \(t=12\), and the ratio per step of two past 340
is less than \(2/5\). This gives uniform pointwise price error
below \(10^{-12}\). Within a radial interval evaluate at the
physical midpoint and use radial Lipschitz bound
\(2r/\sqrt{2\pi d}\) for \(\psi_i\) at the fixed reference
angle. The finite polynomial physical probes are translated
to interval midpoints before evaluation.

Beyond \(t=12\), use \(C_i\le1+2r\sqrt{\pi t/d}\),
\(\sum_i(w_i-q_i)^2\le2\), and the range two of \(\psi\).
The price tails use Cauchy–Schwarz and the exact Laguerre
polynomial squared integrals on this tail. The negative trace
charge may be dropped there. The replay encloses the final
bracket in (TT1) above by \(-.0036240531\).

## Correlation join and physically attained exterior data

For a fixed balanced law the aligned energy \(U_r\) is convex
in \(r\) by its nonnegative Hermite series. On the rate
interval the simplex second derivative is bounded by
\[
 C=\frac{3}{2\pi^2}\left[
 \frac1{1-u^2}+
 \frac{\pi u}{(1-u^2)^{3/2}}+
 \frac{\pi u}{8(1-u^2/4)^{3/2}}\right],\qquad u=.920 .
\]
This follows by differentiating its two arccosine-square
terms and using their ranges. The directed join has right
reserve minus \(C(.028)^2/2\) greater than \(.0003450\).
The chord inequality with the left comparison therefore gives
the stated full-interval margins. The profile, balance, and
physical probe functions are the same at every rate.

For the attained width laws the input supplies exact balanced
piecewise constant widths and bounded rational separation
tests. For each WH1 hull a step test \(\theta\), with
\(|\theta_i|\le1\), has \(\int\theta\cdot p\,d\nu\) larger
than the largest of its integrals against the hull vertices
by more than \(.04\). These integrals are exact survival
polynomial integrals. Thus the same separation holds from
every convex mixture and from every ordinary WH1 width tube.
Cauchy–Schwarz also gives
\[
 \int\sqrt{2t}|p-q'|^2\,d\nu
 \ \ge\ \frac{(.04)^2}{3\sqrt{\pi/2}}>.00033
\]
for every old hull law \(q'\), since
\(\int (2t)^{-1/2}\,d\nu=\sqrt{\pi/2}\).
This excludes membership in the earlier weighted WT1 tubes.
The unweighted Cauchy–Schwarz estimate excludes AL17.
All actual width and physical head claims are checked
independently of the numerical optimizer that proposed them.

## A high-trace width region beyond the tilted gate

The exact law \(q_{\rm h}\) in the same input was selected by
testing a variation with adverse linear width score for the fixed
labelled dual. A numerical solve at the proposed variation gave
a signed-head margin about \(.355\) after reoptimizing the labelled
angular relaxation. The ordinary aligned-arc gain was about
\(-.146\). These floating-point values guide the choice of law.
The proof of its neighborhood uses directed aligned-arc integrals.

The rational law is balanced. Its tilted gate exceeds \(.794\), and
its physical head lies inside the ordered first rectangle on the
low positive ray. The directed simplex deficits of its aligned
arcs exceed \(.13578\) at \(.892\) and \(.14491\) at \(.920\).
For any balanced law \(p\), define
\(D(p,q)=\int\sum_i|p_i-q_i|\,d\nu\). For the centered arcs,
put \(d_i=g_{p,i}-g_{q,i}\). Then \(\int d_i\,d\gamma=0\),
\(\sum_i\|d_i\|_1=D(p,q)\), and
\[
 |U_r(p)-U_r(q)|
  =\left|\sum_i\langle d_i,T_r(g_{p,i}+g_{q,i})-1\rangle\right|
  \le D(p,q)
\]
because the shifted smoothed indicators lie in \([-1,1]\).
The simplex curvature bound \(8.4\) gives a maximum chord debit
\(8.4(.028)^2/8\). The replay thus certifies
\[
 S_r(T)-U_r(p)>.0049
 \quad\text{for }r\in[.892,.920]\text{ and }D(p,q_{\rm h})\le.13.
 \tag{TT2}
\]
Every ordinary angular realization is included. Each exact WH1
hull has \(D(q_{\rm h},q')>.4\) for every member \(q'\), by the
same signed tests as above. The whole region in TT2 therefore
has width separation greater than \(.27\) from those hulls.

The part of TT2 with
\(\eta\cdot(h(p)-h(q_{\rm h}))\ge-.12\) lies entirely above
the tilted trace gate. Indeed
\(|\mathcal R(p)-\mathcal R(q_{\rm h})|\le D(p,q_{\rm h})\)
by subtracting \(1\) from the sum of the two widths in the
difference of squares, since their summed difference is zero.
Thus \(G(p)>.794-5.1807(.13)-.12>0\) on this part.
In particular TT2 opens a full width neighborhood on the side
of the comparison that TT1 leaves untreated.

The complementary first-rectangle test now requires
\(G(p)>0\) and \(D(p,q_{\rm h})>.13\), in addition to the
other [continuation restrictions](THREE_CELL_D900_ANGULAR_RADIAL_LOCALIZATION_0920.md#scope-of-the-920-continuation-comparison).

[Exact trace gate input](three_cell_d900_tilted_trace_0920.json)
· [Directed checker](check_three_cell_d900_tilted_trace_0920.py)
· [Fixed D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md)
· [Unrestricted aligned left comparison](THREE_CELL_D900_RIGHT_CONTINUATION.md)
· [Clipped left reserve](THREE_CELL_D900_RECENTER_0920.md#clipped-left-reserves-for-the-full-first-rectangles)
· [Width curvature (TA2)](THREE_CELL_ASYMMETRIC_995_FAMILY.md#the-quadratic-cost-of-breaking-the-spectator-symmetry)
· [Existing width hulls and their tubes](THREE_CELL_D900_WIDTH_HULLS_0920.md).
