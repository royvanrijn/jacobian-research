# From a Steiner boundary trace to a tripod fit inside a disk

Let \(A\) be an ordinary finite-perimeter three-phase partition in
the disk \(B_s(c)\) in the plane. Write \(P_A\) for its relative
perimeter with each interface counted once. Let \(Y\) be a regular
tripod with apex \(p\) and fixed labels, with perimeter \(P_Y\) in
the same disk. For an interface of labels \(i,j\), let
\(n_{ij}\) denote the constant unit normal from \(Y_i\) to \(Y_j\)
on the corresponding ray. These normals have the form
\(n_{ij}=q_i-q_j\), where the \(q_i\) are the vertices of a unit
equilateral triangle. Orient the actual interface normal
\(\nu_{ij}\) from \(A_i\) to \(A_j\), even on components away
from the reference ray. Define the paired calibration loss and
the mismatched trace length by
\[
 K=\sum_{i<j}\int_{\Sigma_{ij}\cap B_s(c)}
             (1-\nu_{ij}\cdot n_{ij})\,d\mathscr H^1,\qquad
 b=\mathscr H^1\{x\in\partial B_s(c):\operatorname{Tr}A(x)
                                      \ne\operatorname{Tr}Y(x)\}.
\]
The usual paired calibration identity gives
\[
 0\le K=P_A-P_Y+
       \int_{\partial B_s(c)}
       (q_{\operatorname{Tr}A}-q_{\operatorname{Tr}Y})\cdot\nu_{B_s}
                          \,d\mathscr H^1
 \le P_A-P_Y+b .                                                   \tag{ST1}
\]
For every observation disk \(B_m(z)\subseteq B_s(c)\), including the
whole disk, the mismatch obeys
\[
 |(A\ne Y)\cap B_m(z)|
     \le 2m\left[b+2\sqrt{2P_A K}\right].                          \tag{ST2}
\]
In particular, when the trace consists of exactly three consecutive
arcs with all widths positive and less than \(2/3\), take \(Y\) to be
the tripod from the three trace endpoints' Steiner point. The traces
then match, \(P_Y=sG(p(s^-))\), and
\[
 |(A\ne Y)\cap B_m(z)|
   \le4m\sqrt{2P_A\,\big[P_A-sG(p(s^-))\big]} .                     \tag{ST3}
\]
This comparison does not fix the reference apex at the disk center.
There is no additive error proportional to the imbalance of the three
trace widths.

## Proof by paired calibration and one-sided slicing

For (ST1), integrate each constant vector \(q_i\) on the boundary of
its cell. The sum of the three divergence identities gives the
calibrating normal integral as the negative of the flux through the
trace. The calibrating integral for \(Y\) is exactly its perimeter.
The trace contribution is bounded above by \(b\) since
\(|q_i-q_j|=1\). This is the constant-vector paired calibration of
[Lawlor and Morgan, Theorem 2.1](https://msp.org/pjm/1994/166-1/pjm-v166-n1-p04-p.pdf).

For each label \(i\) and each \(j\ne i\), let \(v_{ij}\) be the unit
vector directed outward from the apex along the ray separating
\(Y_i\) from \(Y_j\). Write
\[
      H_{ij}=\{x:n_{ij}\cdot(x-p)>0\}.
\]
The sets \(H_{ij}\), \(j\ne i\), cover the complement of the sector
\(Y_i\), up to a null set. Every line parallel to \(v_{ij}\) that
meets \(H_{ij}\) lies entirely in \(H_{ij}\). For almost every such
line, slice the actual label indicator on its interval in
\(B_s(c)\), with the coordinate increasing in direction \(v_{ij}\).
If the slice contains any positive measure of \(A_i\) inside the
observation disk, then the indicator has a downward jump before
the right endpoint, or its interior trace at that endpoint is one.
In the latter case the exit trace is mismatched because \(Y_i\) is
absent on the whole line. A slice of the observation disk has
length at most \(2m\). Integrate in the transverse coordinate by
the planar finite-perimeter slicing and boundary trace formulas
to obtain
\[
 \begin{split}
 \frac{|A_i\cap H_{ij}\cap B_m(z)|}{2m}
 &\le \int_{\partial^* A_i\cap B_s(c)\cap H_{ij}}
                         (\nu_i\cdot v_{ij})_+\,d\mathscr H^1\\
 &\quad+\int_{\partial B_s(c)\cap H_{ij}}
                1_{\{\operatorname{Tr}A=i\}}
                           (\nu_{B_s}\cdot v_{ij})_+\,d\mathscr H^1 .
 \end{split}
\]
Here \(\nu_i\) is the outward normal of \(A_i\), and a
downward jump is precisely the positive directional normal flux
counted by the first integral. Requiring positive slice measure
avoids any dependence on representatives at exceptional points.

For fixed \(i\), its two ray vectors \(v_1,v_2\) make angle
\(120^\circ\). Therefore \(|v_1+v_2|=1\) and
\((u\cdot v_1)_++(u\cdot v_2)_+\le |u|\), by taking the maximum
over sums of subsets of the two vectors. Both reference outward
normals of \(Y_i\) have nonpositive dot product with both rays.
Thus at each actual boundary of \(A_i\), with adjacent label \(k\),
the sum of its two positive directional fluxes is at most
\(|\nu_i-n_{ik}|\). In the trace terms an endpoint belongs to only
one actual label and each contribution requires a mismatch. The
sum of the two directional weights is at most one. Sum in \(i,j\)
and use the bound for the union of the two forbidden halfplanes.
The perimeter contributions count each actual interface twice.
Finally
\[
  \sum_{i<j}\int_{\Sigma_{ij}\cap B_s(c)}|\nu_{ij}-n_{ij}|
  \le \sqrt{2P_A K}
\]
by Cauchy–Schwarz and the unit normals. This proves (ST2).
The trace construction in the strict three-leg branch of
[(RS5)](THREE_CELL_RADIAL_STEINER_CALIBRATION.md#explicit-calibration-and-a-quadratic-trace-allowance)
gives (ST3).

## Selecting the trace and retaining a signed trace charge

Under [(SA1)](THREE_CELL_STEINER_ANNULAR_ENTRY.md) with
\(e<(18/25)(1-\alpha)\), some radius \(s\in(\alpha B,B)\)
has a three-arc trace and all widths within \(1/25\) of balanced.
At almost every such radius the inside trace agrees with the
angular slice, with no atom of the perimeter measure. Use that
trace in (ST3). The positive radial Steiner excess satisfies
\[
 P(A;B_s)-sG(p(s^-))
 \le {\cal E}((0,B))=P(A;B_{B}(c))-B G(p(B^-)).
\]
This gives a single fitted pose throughout the selected disk,
without needing a slope hypothesis in it. The excess used for
selecting the trace in (SA1) can be only annular, whereas the
excess used in the interior fit is the full disk excess.

The boundary term in (ST1) can also be evaluated with sign.
At a point on the disk trace with actual label \(i\) and
reference label \(j\), put
\(h(x)=n_{ij}\cdot(x-p)\ge0\), taking \(h=0\) on a matching trace.
The trace contribution is exactly
\[
 \frac1s\int_{\partial B_s(c)}h(x)\,d\mathscr H^1
   +\frac{p-c}{s}\cdot
      \int_{\partial B_s(c)}(q_{\operatorname{Tr}A}
                          -q_{\operatorname{Tr}Y})\,d\mathscr H^1. \tag{ST4}
\]
The second term cancels under matched trace widths even for
different angular assignments. The first is a depth-weighted
trace cost and can be quadratic for small shifts of the trace
endpoints. Formula (ST2) still charges the mismatched trace
length in its slicing term.

These are Euclidean perimeter comparisons. Applying them to
Gaussian noise-stability maximizers requires a bound on the
actual mesoscopic excess and an outer-width or trace estimate
at the same scale. The statement alone supplies neither input.
