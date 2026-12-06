# Angular compatibility at a quarter width floor

Let \(p,q\in\Delta_3\) have every coordinate at least \(1/4\).
The following lower bound on the loss from independently aligning
each pair of arcs holds for every ordinary circular realization of
the two slices and every positive angular concentration \(a\).
In the normalization of (SF2), the loss is at least
\[
             \frac{23}{2000 I_0(a)}\, a e^{-19a/40}|p-q|^2 .
                                                               \tag{QF1}
\]
It uses the fact that the three first moments close on each actual
circle. Individual arc shape or orientation need not be prescribed.

## A uniform first-mode loss

Use \(A_i=\sin(\pi p_i)/\pi\), \(B_i=\sin(\pi q_i)/\pi\),
\(r_i=B_i/A_i\) and \(l_i=\log r_i\). Let \(C_A,C_B\) be the
Gram matrices of the closing triples that saturate the three
caps, which are realized by consecutive arcs. On the centered
label plane \(H\), their quadratic forms have Laplacian weights
\[
        w_{ij}(p)= A_i A_j\cos(\pi p_k),\qquad \{i,j,k\}=\{1,2,3\}.
\]
Indeed the angle between the two cap vectors is \(\pi(1-p_k)\)
and the three vectors sum to zero. Equation (WE2) and its swapped
version give
\[
 \Delta_1\ge
   \frac{r^{\mathsf T}C_A r+
         (r^{-1})^{\mathsf T}C_B r^{-1}}{12\sqrt{3/2}} .         \tag{QF2}
\]
Here \(r^{-1}\) is coordinatewise. To check the denominators,
\(\sum_i r_i\le3\sqrt{3/2}\) since \(A_i\ge1/(\sqrt2\pi)\)
and \(\sum_i B_i\le3\sqrt3/(2\pi)\) by concavity of sine.
The ratios lie in \([1/\sqrt2,\sqrt2]\), so the second
quantity \(c_i/r_i\) in (WE2) is at most \(\sqrt2/2\).
The same estimates apply after swapping. Finally the numerator
of (WE2) is exactly the Gram quadratic, by closure.

Write \(\delta=q-p\), \(m=(p+q)/2\) and \(t=\max_i m_i\).
Then \(l_i=d_i\delta_i\) with \(d_i\ge\pi\cot(\pi m_i)\)
by convexity of cotangent on the relevant interval. For
\(p_i=q_i\) use the limiting derivative. In particular
\(d_i\ge0\). Denote by \(P_H\) the centering projection.
Each cap Gram is at least \(I_H/(2\pi^2)\).
For a width maximum \(u\le3/8\), all the weights are at
least \(\cos(3\pi/8)/(2\pi^2)\), sufficient on \(H\).
For \(3/8\le u\le1/2\), write \(c=\cos(\pi u)\) and
\(s=\sin(\pi u)\). The two weights involving the largest
coordinate are at least \(s(s-c)/(2\pi^2)\), and the
remaining weight at least \(c/(2\pi^2)\).
The first two are at least \(1/(4\pi^2)\), and their
common lower bound plus twice the third lower bound is
at least \(1/(2\pi^2)\), since
\(\tfrac12s(s-c)+c=\tfrac12+c(1-(c+s)/2)\).
The two eigenvalues of these three comparison weights
give the claim.

The mean of the two quadratics in the numerator of (QF2)
is therefore at least \(\|P_H l\|^2/(2\pi^2)\). Indeed for
any two ratio coordinates the arithmetic mean of the two
squared differences, one reciprocal, is at least their
product in absolute value, which is \(4\sinh^2((l_i-l_j)/2)\).
If \(t\le3/8\), the log secant bound gives
\(\langle l,\delta\rangle\ge\pi(\sqrt2-1)|\delta|^2\).
Thus the mean quadratic is at least
\((\sqrt2-1)^2|\delta|^2/2>17|\delta|^2/200\).

When \(3/8\le t\le1/2\), label the largest midpoint coordinate
first. Put
\[
 \begin{split}
 v&=\tfrac12\cos(\pi t),\qquad
 u=\tfrac{\sin(\pi(2t-1/2))}{\sqrt2}\cos(\pi(3/4-t)),\
 A&=\pi\cot(\pi t),\qquad D=\pi\cot(\pi(3/4-t)).
 \end{split}
\]
The mean cap quadratic is at least
\[
 \frac{\cos(\pi/8)}{\pi^2}
       \bigl[3v\|P_Hl\|^2+(u-v)((l_1-l_2)^2+(l_1-l_3)^2)\bigr].
                                                               \tag{QF3}
\]
For each edge combine the two cap quadratics before bounding:
the weight on \((l_i-l_j)^2\) is at least
\([B_i B_j\cos(\pi p_k)+A_i A_j\cos(\pi q_k)]/2\),
by \((r_i-r_j)^2/(r_i r_j)\ge(l_i-l_j)^2\).
Use \(p_1,q_1\ge2t-1/2\) and \(m_2,m_3\le3/4-t\)
for the first two weights, and the general lower cap for
the last weight. In both cases
\(\cos(\pi p_k)+\cos(\pi q_k)\ge2\cos(\pi m_k)\cos(\pi/8)\).
Also \(u\ge v\), since they agree at \(t=3/8\) and vary
monotonically in opposite directions.

The first factor \(\|P_Hl\|^2\) in (QF3) is at least
\(((2A+D)/3)^2|\delta|^2\), by testing against \(\delta\),
using \(0\le A\le D\) and
\(\delta_1^2\le2|\delta|^2/3\).
For the two-edge term a valid factor is the minimum of
\[
 \frac{(2A+D)^2}3,\quad D^2,\quad
 \frac{A^2+(A+D)^2}2,\quad\frac{(A+D)^2}2,\quad
 \frac{(2A+D)^2}{2(1+A/D+(A/D)^2)} .
\]
If both other coordinates have sign opposite to \(\delta_1\),
use \(d_1\ge A,d_2,d_3\ge D\) separately in the two differences.
Writing \(\delta_2,\delta_3=-\delta_1/2\pm z\) then gives the
first two factors. Otherwise change all signs if necessary
and write the three deviations as \(x,y,-x-y\), with \(x,y\ge0\).
For a given nonnegative \(l_1\) the lower expression is
\((Dy-l_1)_+^2+(l_1+D(x+y))^2\), increasing in \(l_1\ge0\).
Set \(l_1=Ax\). If \(Dy\ge Ax\), expansion gives the second
and third factors. If \(0\le Dy<Ax\), the ratio as a function
of \(z=y/x\) is \((A+D+Dz)^2/[2(1+z+z^2)]\).
Its derivative has the sign of \((D-A)-(D+2A)z\), so use
the endpoints \(0,A/D\), giving the last two factors.

The scalar inequality using these factors in (QF3) is enclosed
on 500 intervals of length \(1/4000\) in \([3/8,1/2]\).
The lower bound exceeds \(.0863|\delta|^2\), in particular
\(17|\delta|^2/200\). In (QF2) this gives
\(\Delta_1\ge(23/2000)|p-q|^2\).

## Extract the full angular loss

In (GAC29) both cosine parameters \(C,D\) lie in
\([0,1/\sqrt2]\). Its first two terms are at most
\(8/(3\sqrt2)<19/10\). For the third term the same-side
comparison of (GAC20) gives the alternative upper bound
\((D/C)(1-C^2)\) when \(0<C\le D\).
The checker covers \(0\le C\le D\le177/250\) by rational
rectangles. On each rectangle it either bounds the third
term of (GAC29) by \(19/10\) using monotone endpoint
bounds, or bounds the full coefficient of (GAC20) by
\(19/10\). For the former, the minimum of \(s_C\) on
a closed interval occurs at an endpoint or at \(1/3\).
For the latter, use the lower endpoint of \(C\) and
the upper endpoint of \(D\). Symmetry gives the same
estimate on the other half of the width square.

Use the tangent extraction of (WE1) with this common
coefficient and the lower bound (QF2)–(QF3) on \(\Delta_1\).
Dividing by \(I_0(a)\) gives (QF1) with exponent \(19/40\).

## A common radial comparison

Let \(d=1-r^2\), \(a=2r\sqrt{ts}/d\), \(z=p-(1/3,1/3,1/3)\)
and \(d\nu(t)=e^{-t}dt\). For a real rate interval
\([\ell,u]\), define
\[
 b_u=\frac{u^2+(19/40)u}{1-u^2},\qquad h(t)=\sqrt t\,e^{-b_u t},
 \qquad
 \tau= \frac{4(23/2000)\ell}{(1-\ell^2)^2}.
\]
Multiplying (QF1) by the radial pairing kernel, and using
\(2\sqrt{ts}\le t+s\), bounds the pointwise loss from
below by \((\tau/2)h(t)h(s)|z(t)-z(s)|^2\).
Consequently add \(\tau h\int h\,d\nu\) to the lower row
in (SF2) and add the rank-one term
\(\tau|\int h z\,d\nu|^2\) to its positive quadratic operator.
Both additions come from the same angular loss.

The quadrature for (SF2) uses thirty-two positive integration steps
in each branch, as in the \(.28\) comparison. Use the same
piecewise reciprocal row, increasing each piece by the minimum
of the new positive term on that piece. At the origin, the
lower bound on the coefficient of \(\sqrt t\) is achieved at
the right endpoint. Other finite pieces use the smaller
endpoint value of \(h\) by its unimodality. Use zero addition
on the final infinite piece. Exact Gaussian moments against
\(h\) and \(h^2\) append a single centered coordinate to the
Gram matrix. The high-degree tail is bounded exactly as for
(SF2), using the new reciprocal row in the same tail bound.

The directed comparison covers the entire band \([.892,.920]\).
On \([.900,.9199]\) retain the signed head at both endpoints of
each listed slab. In the fixed upper-rate basis, write its exact
scalar comparison as \(F(r)=\sum_j c_j r^{d_j}|b_j|^2\), where
the \(b_j\) are the same projections at every rate. Then
\[
 F''(r)\ge -\sum_{c_j<0}(-c_j)d_j(d_j-1)u^{d_j-2}|b_j|^2
             =-B_u
 \qquad (\ell\le r\le u).
\]
The upper chord adds at most \((u-\ell)^2B_u/8\).
Evaluate the two endpoint heads plus that same positive correction
against the same lower row and the single angular tilt.
The positive tail is bounded at the upper rate. The checker uses
\(N=94\), row refinement sixteen and finite cap \(.9998\) on these
slabs and on \([.9199,.920]\). The positive tail is below \(.000072\).
If all widths are at least \(1/4\) almost everywhere,
every ordinary balanced planar partition with nonconstant
widths therefore loses at least
\[
            .00012\int W_{\rm lo}(t)|z(t)|^2\,d\nu(t)           \tag{QF4}
\]
to the simplex throughout the band. Here \(W_{\rm lo}\) is
the corrected lower row. The same coefficient and the
twelve-step quadrature cover \([.892,.900]\) with \(N=93\)
and refinement twelve, using exponent \(32/63\).
For this earlier band, \(128/63\) alone bounds the
coefficient of (GAC29): for \(C,D\le1/3\) the last term
increases in each parameter, and decreasing larger parameters
to \(1/3\) increases it. Constant widths are covered by
the strict equal-width angular comparison on the full band.
The calculation applies to every physical head.

This comparison also permits width excursions. For any balanced
width law write \(B=\{t:\min_i p_i(t)<1/4\}\). On pairs in
\(\mathscr E=(B\times\mathbb R_+)\cup(\mathbb R_+\times B)\),
replace the two floor coefficients by (AP1). The previously
defined two-end debit \({\cal C}_r\) using the new midpoint
quadrature must then also include
\((\tau/2)\iint_\mathscr E h(t)h(s)|z(t)-z(s)|^2\,d\nu(t)d\nu(s)\).
The extended debit applies to the actual ordinary partition.
It charges the lost angular comparison only on the indicated
pairs and remains quadratic in the transfers.

[Signed midpoint comparison (SF2)](THREE_CELL_SIGNED_WIDTH_FLOOR.md)
· [Label-dependent loss (WE1–WE2)](THREE_CELL_WEIGHTED_ANGULAR_EXTRACTION.md)
· [Same-side second moment comparison (GAC29)](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md).

[Directed quarter-floor replay](check_three_cell_quarter_width_compatibility.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_quarter_width_compatibility.py --workers 4
~~~
