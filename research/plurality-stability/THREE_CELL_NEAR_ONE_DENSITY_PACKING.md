# Phase density from a disk comparison

For an actual balanced planar maximizer \(A\), keep the coarse
entrance \(d(A,\operatorname{Orb}T)\le10^{-8}\) and the physical
scale assumptions of (JD1). The same propagation with a disk
comparison gives phase density \(1/16384\), where the earlier
bound was \(9\cdot10^{-13}\). The improved density relaxes the
accuracy and the radius needed in the weighted three-score packing.
For \(10^{-688}<e\le10^{-580}\), conditional on the same
coarse entrance, it gives
\[
 d(A,\operatorname{Orb}T)
       \le 2\cdot10^{101}\sqrt e+10^{359}e .
\]
The microscopic chart and strict comparison require separate estimates.

## DP1. A weighted cut lower bound at every volume

Use noise coordinates at a winning point \(x_0\in B_M\) and
the normalized pair kernel \(K(x,y)=G(y-x)W((x+y)/2)\) of
(JD1). For \(x\in B_r\) and \(|z|\le5\), its exact midpoint
weight satisfies \(W(x+z/2)\ge .99\). Indeed
\(er\le10^{-14}/(M+2)\) and \(e(M+2)\le10^{-33}\).
For \(a^2=1-e^2/4\) and \(w=e(x+z/2)\), the absolute exponent
is bounded by \((M|w|+|w|^2/2)/a^2<10^{-12}\).

Write \(V=|E|\) for an arbitrary measurable \(E\subset B_r\).
For \(V=0\) the cut bound is automatic. The truncated radial
kernel \(G(z)1_{\{|z|\le5\}}\) is nonnegative, radially decreasing
and integrable. The Riesz rearrangement inequality bounds the
self-interaction of \(E\) with this kernel from above by
the corresponding centered disk \(D_R\) of radius \(R=\sqrt{V/\pi}\).
Subtract both self-interactions from
\(V\int_{|z|\le5}G(z)\,dz\). This gives
\[
 \int_{E\times E^c}K
 \ \ge\ .99\int_{|z|\le5} G(z)\,
                 [V-|D_R\cap(D_R+z)|]\,dz .
\]
[Brascamp, Lieb and Luttinger, Theorem 3.4](https://doi.org/10.1016/0022-1236(74)90013-5)

For displacement \(s=|z|\) the disk overlap deficit is
\[
 V-|D_R\cap(D_R+z)|
     =\int_0^{\min(s,2R)}2\sqrt{R^2-l^2/4}\,dl .
\]
This follows from slicing perpendicular to the displacement.
For \(V\le1\) the deficit divided by \(V\) is nonincreasing
in \(V\), by dilation. For \(V\ge1\) its ratio to \(\sqrt V\)
is nondecreasing. Dividing the integrand by \(\sqrt V\)
gives \(2\sqrt{1-l^2/(4R^2)}/\sqrt\pi\), and both the integrand
and the endpoint increase in \(R\).
Thus the deficit divided by \(\min(V,\sqrt V)\) is
bounded below by the deficit for the disk of unit area,
pointwise in \(s\). For that disk the integral of overlap
against the truncated kernel is at most \(1/(2\pi)\), by
the Gaussian maximum times the squared disk area.
The retained kernel mass is \(1-e^{-25/2}\). Consequently
\[
    \int_{E\times E^c}K
    \ge .99(1-e^{-25/2}-1/(2\pi))\min(V,\sqrt V)
    > .83\min(V,\sqrt V).
\]

## DP2. Density propagation at every radius

Maintain the price and replacement estimates in (JD1).
For \(E=A_i^{(e)}\cap B_r\) the same inequality
\[
  \int_{E\times E^c}K\le 3L(r)+2\cdot10^{10}e V(r)
\]
holds. The last term is at most
\(\min(V(r),\sqrt{V(r)})/3600\) by the old radius guards.
Thus \(L(r)\ge\min(V(r),\sqrt{V(r)})/4\).
The old integral estimate \(\int_{R/2}^{R} L(r)\,dr\le4V(R)\)
now gives
\[
             V(R)\ge \frac R{32}
                    \min(V(R/2),\sqrt{V(R/2)})
\]
whenever \(R\ge8\) is in the allowed range.
The winner's score still gives \(V(4)\ge1/8\).

For \(4\le R\le32\) the seed implies \(V(R)\ge R^2/16384\).
For \(32\le R\le64\), propagation with the seed gives
\(V(R)\ge R/256\ge R^2/16384\).
For \(64\le R\le128\), use \(V(R/2)\ge R/512\)
and \(R/512\le1\), which again gives \(V(R)\ge R^2/16384\).
For larger \(R\), monotonicity gives \(V(R/2)\ge V(64)\ge1/4\),
so \(\min(V,\sqrt V)\ge\sqrt V/2\) there. With
\(q(R)=V(R)/R^2\) this yields \(q(R)\ge\sqrt{q(R/2)}/128\).
The fixed point is \(1/16384\). Induction over the successive
doublings of \([64,128]\) proves the bound at every allowed radius.
All estimates use the same maximizing partition, and include
individual winners at ties as in (JD1).

## DP3. Shorter scales in weighted blend packing

Write \(10^{-(n+1)}<e\le10^{-n}\), \(580\le n\le687\),
and keep \(M=10(n+1)\), \(L=4(n+1)\), and \(\alpha=1/100\)
from (PSR2). Use the new parameters
\[
     \xi=10^{-9},\qquad S_0=10^{95},\qquad
                   \ell_0=10^{-70}/(M+4).
\]
Since \(\xi<\alpha^2/16384\), the same three-label proximity
argument applies to every model with area error \(\xi t^2\)
on \(B_{16t}\).

In the sharp smoothing argument preceding (ST0), keep
\(\epsilon=\xi/256\), \(\lambda=\epsilon^2/(2\cdot10^{20})\),
the seam width \(w=\lambda^2/10^8\) and trace width
\(t_0=\lambda/10^{11}\).
Use \(\delta\le (16S_0)^{-1}\), which gives
\(\delta\le t_0/100\), and use the exact same tail inequality
\[
 4\pi K_0^2\delta^{-1}\exp[-w^2/(2\delta^2)]<\lambda,
                   \qquad K_0=2053.
\]
It follows from \(e^{-x}\le100!/x^{100}\) at \((16 S_0)^{-1}\),
with the resultant bound increasing as \(\delta^{199}\).
The other seam and trace estimates of (MF1) use only upper
bounds on \(\lambda\), which this choice satisfies. The transfer
(MF8) at physical length \(16t\le16\ell_0\), center bound
\(M+2\), gives \(\eta<\lambda\) without the final small-price
bound. The allowed range \(eS_0\le t\le\ell_0\) therefore
gives the requisite fitted models. The same geometry as in
(PSR2) excludes separations in \([eS_0,\ell_0]\) between
center points whose three smoothed scores exceed \(e^4\).
It uses \(L/\alpha<S_0\).

For weighted counting, use the maximal \(\ell_0\)-separated
centers of (ST0), and note that
\(\ell_0>10^{-74}\).
At most one chosen center lies in \(B_{\ell_0/4}\).
For the others, (DP2) replaces (JD1) on the disjoint
\(\ell_0/32\) phase-density disks. The proof of (ST0) gives
\(\sum \phi_1^{(2)}(c_j)\le2\cdot 32^2\cdot16384\,d/\ell_0^2\)
over those centers. With \(a=eS_0\), their \(a\)-disks and the
possible central one have total Gaussian mass at most
\[
 4a^2(1+10^9 d/\ell_0^2)
      \le4\cdot10^{190} e^2(1+10^{157}d).
\]
The sum \(a+eL\) is below \(\ell_0/100\), so the density and
separation estimates in (ST0) retain their bounds.
The tail outside \(B_M\) has mass at most \(e^3\).

Run the same clipped clock rounding and weighted radius estimate
in (PSR4)–(PSR5). For \(R=4\sqrt{n+1}\) one has
\(R/16\le(n+1)/96\le(23/10)n/200\).
Since \(R+1/16\le5\sqrt{n+1}\) and
\((25(n+1))^{100}<10^n\), each factor in
\(W(R)=(R+1/16)\exp(R/16)\) is at most \(10^{n/200}\).
The polynomial bound starts at \(n=580\) and propagates by the
ratio test. The expected perimeter excess, even after adding
\(200\mathbb E\Delta\) for the nonnegative Markov variable,
is at most \(10^{193}e(1+10^{157}d)\) by the three-score term
with density \(40/e\), the binary cost and the exterior tail.
It is less than \(1/2\) already from the coarse entrance.
The common clock outcome has unbalanced excess at most eight
times this bound. The exact mass repair costs at most
\(2400\cdot10^{n/100}e\), so the resulting ordinary balanced
partition \(B\) has
\[
 P_\gamma(B)-P_\gamma(T)\le10^{194}e(1+10^{157}d),\qquad
 d(A,B)\le10^5e^{99/100}.
\]
As in (ST1), the quadratic three-bubble bound (PSR3) and
the triangle inequality give
\(d\le10^{101}\sqrt e\sqrt{1+10^{157}d}\).
Separate the square root by subadditivity and use
\(b\sqrt d\le(d+b^2)/2\) with
\(b=10^{101+157/2}\sqrt e\). This gives the two-term bound
above.

[Earlier phase-density propagation, JD1](THREE_CELL_NEAR_ONE_BOUNDED_JUNCTION.md)
· [Direct fitting, MF1 and MF8](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md)
· [Sharp smoothing and weighted packing, ST0–ST1](THREE_CELL_NEAR_ONE_SHARP_WEIGHTED_BLEND_PACKING.md)
· [Clipped clocks and quadratic perimeter stability, PSR2–PSR5](THREE_CELL_NEAR_ONE_PACKED_SCORE_ROUNDING.md)
· [Scalar checker](check_three_cell_near_one_density_packing.py)
