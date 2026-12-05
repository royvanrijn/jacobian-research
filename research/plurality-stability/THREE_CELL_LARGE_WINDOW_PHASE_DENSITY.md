# Stronger phase density at a Gaussian winner in a large window

Let \(A\) be an actual ordinary balanced planar three-cell Gaussian
maximizer at \(r=1-e^2/2\), with Gaussian label mismatch at most
\(10^{-8}\) from a centered regular simplex. Work in noise coordinates
at a physical point \(x_0\in B_M\) and assume
\(e(M+2)\le10^{-33}\). Let \(i\) be any winning label at the point,
including at a tie. Use ordinary area in noise coordinates and write
\(V(R)=|A_i^{(e)}\cap B_R|\). Throughout the physical range
\(4e\le eR\le10^{-14}/(M+2)\) one has
\[
                               V(R)\ge R^2/400 .
                                                               \tag{WD1}
\]
For \(R\ge16000\) in the same range, the following stronger bounds
hold:
\[
 V(R)\ge R^2/20,\qquad
 V(R)\ge R^2/8
 \quad\text{if at most two labels occur in }B_{2R}.
                                                               \tag{WD2}
\]
In the binary hypothesis \(B_{2R}\) is also in noise coordinates.
Only the occurrence of labels, up to null sets, is used there.
The physical radius guard applies to \(R\), the largest radius
on which a replacement is made.

Use the midpoint-weighted kernel
\(K(x,y)=G(y-x)W((x+y)/2)\) of (JD1), where \(G\) is the
standard planar Gaussian density. For \(z=y-x\) and \(x\in B_R\),
the exact midpoint exponent gives
\[
                        W(x+z/2)\le1.01 e^{|z|/100}.
                                                               \tag{WD3}
\]
Indeed drop the nonpositive quadratic part of the exponent.
The remaining exponent is at most \(2 e M R+eM|z|\),
using the midpoint variance \(a^2=1-e^2/4\ge .99\).
The stated physical radius and center guards then give (WD3).
The lower bound \(W(x+z/2)\ge.99\) for \(|z|\le5\) follows
from the same expansion, as in (DP1).
[Normalized kernel, volume repair and phase test](THREE_CELL_NEAR_ONE_BOUNDED_JUNCTION.md#effective-phase-density-and-bounded-triple-uniqueness)
· [Disk comparison, DP1–DP2](THREE_CELL_NEAR_ONE_DENSITY_PACKING.md)

Put \(E_s=A_i^{(e)}\cap B_s\),
\(L(s)=\int_{E_s\times(A_i^{(e)}\setminus B_s)}K\), and
\(P_K(E)=\int_{E\times E^c}K\).
The replacement estimates in (DP2) give
\[
 P_K(E_s)\le3L(s)+2\cdot10^{10}e V(s).
\]
The last term costs at most
\(\min(V(s),\sqrt{V(s)})/3600\) under the inherited physical
guards. By (DP1),
\(P_K(E_s)\ge.83\min(V(s),\sqrt{V(s)})\).
A crossing pair contributes to the integral of \(L(s)\) on
\([R/2,R]\) for a set of radii of length at most \(|z|\).
Its inside endpoint belongs to \(A_i^{(e)}\cap B_R\).
For \(Z\) standard planar Gaussian, the inequality
\(|Z|/100\le(|Z|^2+1)/200\) gives
\[
 1.01\mathbb E[|Z|e^{|Z|/100}]
 \le \frac{1.01e^{1/200}}{(.99)^{3/2}}\sqrt{\pi/2}<1.3.
\]
Thus \(\int_{R/2}^R L(s)\,ds\le1.3V(R)\), which gives
\[
                V(R)\ge \frac R{10}
                         \min(V(R/2),\sqrt{V(R/2)})\qquad (R\ge8).
\]
At the center the winning label has conditional probability greater
than \(1/4\), as in (JD1). Its conditional Gaussian in noise
coordinates has mean of norm less than \(1/10\) and covariance
\(a^2 I\), \(.99\le a^2\le1\). Its mass outside \(B_4\) is
at most \(e^{-9/2}\), and its density is at most \(1/(2\pi\cdot.99)\).
It follows that \(V(4)\ge(1/4-e^{-9/2})2\pi\cdot.99>1\).
Consequently \(V(R)\ge1\) for \(R\ge4\), and the last
recurrence in \(q(R)=V(R)/R^2\) is
\(q(R)\ge\sqrt{q(R/2)}/20\) for \(R\ge8\). The initial
interval \([4,8]\) has \(q\ge1/64\), so the fixed point
\(1/400\) is a uniform lower bound. This proves (WD1).

## Positive radial increments

For \(R\ge1000\) there is a stronger integration estimate
\[
                         \int_{R/2}^R L(s)\,ds\le .42 V(R).
                                                               \tag{WD3a}
\]
For fixed \(x\) and \(z\), the crossing length is at most
\((|x+z|-|x|)_+\). If \(|x|\ge R/4\), concavity of the
square root gives the upper bound
\((\widehat x\cdot z)_+ + 2|z|^2/R\) for this length.
With (WD3), its Gaussian integral is less than \(.42\):
\[
 1.01\left(
  \mathbb E[(Z_1)_+e^{|Z|/100}]
       +\frac2R\mathbb E[|Z|^2e^{|Z|/100}]
 \right)<.42 .
\]
This follows from the same weighted Gaussian inequality used
above, by evaluating the positive first marginal moment and
the planar second moment. If \(|x|<R/4\), a crossing requires
\(|z|>R/4\), so the bound \(|z|\) for the crossing length
costs at most \(4\cdot1.01\mathbb E[|Z|^2e^{|Z|/100}]/R<.42\).
Integrate over the inside endpoints to get (WD3a).

For all \(s\in[R/2,R]\), \(R\ge1000\), (WD1) gives
\(V(s)\ge625>\pi14^2\). The disk \(D\) with area \(V(s)\)
therefore has radius at least \(14\).
The exact chord formula in (DP1) gives, for \(|z|\le5\),
\[
 V(s)-|D\cap(D+z)|\ge
             \frac{2\sqrt{V(s)}}{\sqrt\pi}|z|
                                 \sqrt{1-\frac{25}{4\cdot14^2}} .
\]
The first Rayleigh moment beyond \(5\) is at most
\((5+1/5)e^{-25/2}\). The same disk rearrangement as in (DP1)
and the lower weight \(.99\) show \(P_K(E_s)>1.37\sqrt{V(s)}\).
Subtracting the repair contribution gives
\(L(s)>.455\sqrt{V(s)}\) without restriction on the other
two labels.

If only labels \(i,j\) occur on \(B_{2R}\), recolor
\(E_s\) into \(j\) in the local comparison. This bounds
\(\int_{E_s\times A_j^{(e)}}K\) by
\(L(s)+2\cdot10^{10}eV(s)\), by the same individual comparison
as in (JD1). The third label is outside \(B_{2R}\), so
any such remaining cut interaction has displacement at least
\(R\). With (WD3) its magnitude is bounded by
\[
 \frac{2.1}{R^2}V(s)
       \le \frac{2.1\sqrt\pi}{R}\sqrt{V(s)}
       < .004\sqrt{V(s)} .
\]
Here \(1.01\mathbb E(|Z|^2e^{|Z|/100})<2.1\), and
\(V(s)\le \pi R^2\). Thus in the binary case
\[
  P_K(E_s)\le 2L(s)+2\cdot10^{10}eV(s)+.004\sqrt{V(s)},
       \qquad L(s)>.681\sqrt{V(s)} .
\]
The coefficient \(2\) uses the single alternative label
in the window.

Combining these lower bounds for \(L\) with (WD3a) gives
\(q(R)\ge .27\sqrt{q(R/2)}\) in general and
\(q(R)\ge .405\sqrt{q(R/2)}\) on a binary window.
Starting with \(q(R/16)\ge1/400\), four iterations
give the respective bounds in (WD2). The binary
hypothesis is inherited by every smaller comparison.
This proof uses actual global replacement optimality
and allows fragmented phase sets.

    .venv/bin/python -B research/plurality-stability/check_three_cell_large_window_phase_density.py

[Directed numerical constants](check_three_cell_large_window_phase_density.py)
