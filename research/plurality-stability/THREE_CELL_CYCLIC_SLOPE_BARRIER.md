# A common rotation for the three Gaussian interfaces

Let \(A\) be an ordinary balanced planar **global maximizer** at
\(.93\le r<1\), and set \(\sigma=\sqrt{1-r^2}\). Write \(e_i\) for the
three successive unit rays of a regular reference tripod, \(n_i=Je_i\)
for counterclockwise quarter-turns, and tag each interface by the
reference ray of its label pair. Orient the normal \(N_i\) toward the
counterclockwise label. This orientation makes the three label
differences cyclic.

**Cyclic slope criterion (CSB1–CSB3).** Suppose in some frame
\[
             |N_i\cdot e_i|\le .04 N_i\cdot n_i                     \tag{1}
\]
almost everywhere on the regular interfaces. Then \(A\) is the
centered regular tripod up to symmetries and null sets.

**Finite position criterion (CSB4–CSB5).** In coordinates
\(X=(y-q)/\sigma\) with \(|(1-r)q/\sigma|\le .001\), compare labels to
the regular tripod centered at \(X=0\). Two sufficient conditions,
used together, are

* In \(|X|\le10\) the Euclidean area of the disagreement is at most .01.
* For \(5\le |X|\le10/(1-r)\), the assigned label satisfies both
  defining half-plane inequalities of its reference sector to tolerance
  \(.07|X|\) in signed distance, almost everywhere.

Then (1) holds. The second test can instead require only that each
regular interface outside \(|X|=5\) lie within 12 degrees of its tagged
ray, without a radial cutoff. No hypotheses on the number, location
or incidence of junctions, reflection or affine separation enter either
criterion. The finite test allows arbitrary assignments beyond its cutoff.
At .98 the two radii are 10 and 500 in these noise units. Establishing
entry for arbitrary maximizers remains open.

We use the adjusted-score winner rule and the translation identities
[(G1)–(G4)](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#translation-equations-on-an-unconstrained-space-of-speeds)
with their regularity and integrability conclusions. In particular a
regular interface has normal given by the gradient of the score of the
entering label minus that of the leaving label. The winner rule also
follows by maximizing the first variation over assignments with the
same masses, using positivity of the OU quadratic form and the three
mass multipliers. The analysis is for actual maximizers, so dimension
reduction applies before testing the conditions.

## CSB1. Recovering three graphs and removing one rotation

In the plane of the first two posterior probabilities, the derivative
matrix at any observation is a sum of three outer products. The left
vectors are the first two coordinates of the cyclic label jumps
(entering minus leaving). The right vectors are the oriented normals
integrated on the respective tags against the positive conditional
Gaussian times \(r\). This follows by distributional differentiation.
Under (1) even the length in any disk of radius \(R\) is bounded by
\(2\pi R\sqrt{1+.04^2}/\sqrt3\). Indeed choose three label vectors of
length \(1/\sqrt3\) with successive jumps \(n_i\) and integrate the
divergence of the resulting piecewise constant field. Use almost every
radius and then enlarge the disk to take a limit. Thus the Gaussian
integrals converge at every observation.

Each nonempty tag gives a vector in its sector (1), and at least two
tags have positive length by connectivity of the label adjacency graph.
In the determinant expansion each pair of left vectors in cyclic order
has the same nonzero determinant, and each corresponding pair of right
vectors has positive determinant when both tags occur. This remains true
for the **average derivative on any segment**. Consequently the
posterior map is injective with invertible derivative everywhere.
Subtracting the mass prices does not change this argument. There is
at most one adjusted triple tie.

The two independent adjusted differences now give local coordinates.
An actual arc away from a triple tie continues as a regular analytic
curve until infinity or a triple tie. Each connected such arc is a
graph in its tagged direction with slope bounded by .04, since that
projection has nonvanishing derivative. Finite ends have limits by
the slope bound. Without a triple tie, two different tags would give
two complete graphs, which must intersect by their transverse cones
(project one onto the signed height above the other at its two ends).
At a triple tie the local coordinates give exactly three half-arcs.
Their outward directions are the positive tagged directions up to the
slope tolerance. Indeed the three oriented boundary crossings on a
small counterclockwise circle have consistent cyclic sense, and the
reverse choice for all three reverses the order of the required tags
while negating the rays preserves their order. More explicitly, the
positive crossings in tag order are \(1\to2,2\to3,3\to1\) after cyclic
indexing, whereas the three reversed jumps cannot concatenate in that
order. A further complete graph would intersect one of the outgoing
arcs or pass through the tie. For this last assertion take the signed
height above the complete graph at the tie and follow the two other
tags, whose heights go to opposite infinities. This proves the claimed
three-graph structure.

Write the graphs from their common point \(p\) as
\(p+\sigma(xe_i+f_i(x)n_i)\), \(x\ge0\), \(f_i(0)=0\), \(m_i=f_i'\).
Rotate the entire reference frame through an angle between
\(-\arctan .04\) and \(\arctan .04\) so that
\[
 \sum_i\int_0^\infty \mu(s)m_i(s)\,ds=0,\qquad
 \mu(s)=1_{[0,2]}(s)\exp(-s^2/2-.35s).                              \tag{2}
\]
At either extreme the regraphed slopes all have the same weak sign,
opposite at the two extremes. All projections remain strictly
increasing, so continuity and dominated convergence suffice.
In this frame \(|m_i|\le .08013\). Put
\[
 w(x)=1-.30e^{-.75x},\quad F(x)=\int_0^x w=x-.4(1-e^{-.75x}),\quad
 M=\sup_{i,x}|m_i(x)|/w(x)\le .12,\quad t=(1-r)p/\sigma .
\]

Balance gives \(|p|\le1.45M\), hence \(|t|\le .28M\). To see this,
one sector bisector has absolute projection at least \(\sqrt3/2\)
on the translation direction. The sector is sandwiched between
translated wedges with that bisector and half-angles
\(\pi/3\pm\arctan M\). For positive projection the larger wedge
loses mass monotonically with translation, and for negative projection
the smaller gains mass monotonically, by cone inclusion. The magnitude
of the initial derivative is at least
\(.866\sin(\pi/3-\arctan .12)/\sqrt{2\pi}\) by boundary integration.
The absolute second derivative is at most \(2\phi(1)<.484\) by the
positive part of the one-dimensional second Hermite polynomial against
the standard density \(\phi\). At distance \(1.45M\) the change already
exceeds \(M/\pi\) for \(0<M\le.12\), impossible by balance. For \(M=0\)
strict change near zero already excludes every nonzero translation.
Assume henceforth \(M>0\).

## CSB2. The signed central comparison

Fix tag \(i\) and write \(z=rx,\ \zeta_j=n_i\cdot e_j=\pm k\)
for \(j\ne i\), \(k=\sqrt3/2\). Use unnormalized kernels
\[
 A_{ij}=\exp(-|se_j-ze_i+t+f_j(s)n_j-r f_i(x)n_i|^2/2).
\]
Unless indicated otherwise all integrals are over \(0\le s<\infty\)
with measure \(ds\). Rotate the vector translation equation (G2) by
\(-\pi/2\) and use the graph Jacobians. The same tag has coefficient
2 and each other tag has coefficient \(-1\). Resolving the two components gives
\[
 \begin{split}
 D_i&=2\int A_{ii}+\sum_{j\ne i}\int A_{ij}(.5+\zeta_j m_j(s)),\\
 D_i m_i(x)&=2\int A_{ii}m_i(s)+
          \sum_{j\ne i}\int A_{ij}(.5m_j(s)-\zeta_j).                \tag{3}
 \end{split}
\]
Here \(D_i>0\) is uniformly bounded above. Define
\[
 \begin{aligned}
 V^2&=s^2+sz+z^2,\quad A=e^{-V^2/2},\quad g=rF(x),\\
 H&=.28+\sqrt{F(s)^2+g^2+F(s)g},\\
 B&=.28V+k(zF(s)+sg),\qquad m_*=.12,\\
 A_-&=A e^{-m_* B-m_*^2H^2/2},\qquad A_+=A e^{m_* B}.
 \end{aligned}
\]
The cross exponent increment has linear part
\(L_j=-(se_j-ze_i)\cdot t-z\zeta_j f_j(s)+r s\zeta_j f_i(x)\)
of magnitude at most \(MB\), and remainder in \([-M^2 H^2/2,0]\).
Thus \(A_-\le A_{ij}\le A_+\) and
\[
 |A_{ij}-A-AL_j|\le M^2(AH^2+A_+B^2)/2.
\]
Use the tangent inequality for the lower bound and Taylor's formula
for \(\exp L_j\) for the upper bound.

Put \(V_1=\int sA,\ b=1.5rV_1,\ C(s)=.75z\int_s^\infty A(u)\,du\).
Summing \(-\zeta_j A L_j\) and integrating gives exactly
\[
 1.5V_1\,t\cdot n_i-b f_i(x)+\sum_{j\ne i}\int C(s)m_j(s).
\]
The middle term subtracts \(b1_{s<x}\) from the self kernel. Subtract
the same \(q_0\mu\) from all three slope kernels using (2). For any
\(q_0\ge0\), writing \(u=q_0\mu(s)\), a lower bound for
\(D_i(w(x)-|m_i(x)|/M)\) is
\[
\begin{aligned}
 &bF(x)-1.5z\int AF(s)-1.5(.28)V_1\\
 &+\int\Big[(2A_{ii}+.5\sum_{j\ne i}A_{ij})(w(x)-w(s))\\
 &\qquad-2k m_*\{A_+w(x)w(s)+(AH^2+A_+B^2)/2\}\\
 &\qquad+w(s)\{3u-2(u+b1_{s<x}-2A_{ii})_+
                      -4(u-C(s)-.5A_-)_+\}\Big].                 \tag{4}
\end{aligned}
\]
Indeed \(|v|=v+2(-v)_+\) on the modified kernels and
\(\int Cw=.75z\int AF\). The shared subtraction is important at zero,
where the common infinitesimal rotation otherwise saturates the row.

The [directed integral check](check_three_cell_cyclic_slope_barrier.cpp)
gives (4) greater than \(6\cdot10^{-5}\) for \(0\le x\le6\),
\(.93\le r\le1\). It chooses \(q_0=.70e^{-z^2/2}\) or \(e^{-z^2/2}\)
per box. For \(A_{ii}\) it uses lower and upper bounds
\[
 e^{-(\sqrt{(s-z)^2+m_*^2(|F(s)-F(x)|+(1-r)F(x))^2}+.28m_*)^2/2},
 \qquad e^{-(|s-z|-.28m_*)_+^2/2}.
\]
It includes every panel possibly meeting \(s<x\) for the negative
cost, and uses just the subsequent panels for a lower bound on \(C\).
Beyond 14 the \(V_1\) tail is below \(10^{-10}\). The possible
negative integral tail is below \(10^{-9}\), by integrating
\(2e^{-(s-6.04)^2/2}+100s^2e^{-.4s^2}\), since \(B\le11s,\ H\le2s\)
there. Initial widths in \(x,r,s\) are .02, .01, .02. One simultaneous
bisection suffices on the unresolved boxes, with 2009 and 364 accepted
boxes at the two depths.

## CSB3. The comparison at infinity

For \(x\ge6\) let \(a=(1-r)x+t\cdot e_i\),
\(d=(1-r)f_i(x)+t\cdot n_i\) and \(P=e^{-(a^2+d^2)/2}\).
Then \(a-.12|d|\ge-.04\) and the self kernel at \(x-v,x+v\)
satisfies respectively
\[
 A_{ii}(x,x-v)/P\ge e^{-.04v-.508v^2},\qquad
 A_{ii}(x,x+v)/P\le e^{.04v-v^2/2}
\]
by the slope bound, with \(0\le v\le x\) for the first bound.
For \(v\le4\) the paired integrand of
\(\int A_{ii}(w(x)-w(s))\), divided by \(.30e^{-.75x}P\), is at least
\[
 e^{-.04v-.508v^2}(e^{.75v}-1)(1-e^{-(.67-.008v)v}).
\]
Use just \([1,2]\) for a positive lower bound and subtract at most
\(e^{-7.84}/3.96\) for the forward tail beyond 4 in these units.
Consequently
\[
 \int A_{ii}(w(x)-w(s))>.01e^{-.75x}P .
\]
In (3) the two constant terms against \(A\) cancel. The absolute
cross contribution to the second line divided by \(M\) is at most
\[
 \int A_+[1+2k(B+.06H^2)]\le 2x^2e^{-.48(.93x)^2}
                         < .01e^{-.75x}P .                        \tag{5}
\]
Indeed \(B\le .28V+2kzs\), so
\(A_+\le1.02e^{-.48(s^2+z^2)}\) by absorbing
\(.0336V\le.02V^2+.015\) and using the \(sz\) term.
Use \(H\le.28+s+x,\ V\le s+x\) and integrate the resulting quadratic.
After division by \(x^2\) its coefficients give the largest bound at 6.
The last inequality holds at 6 with \(|a|\le.07x+.034\),
\(|d|\le.0084x+.034\), and the ratio decreases by logarithmic
differentiation.

By (4) and boundedness of \(D_i\) there is a common \(0<\eta<1/2\)
with \(|m_i|\le(1-\eta)Mw\) up to 6. Put
\(h_i=|m_i|/M-(1-\eta)w\). On the tail (3) and (5) imply
\[
 D_i h_i(x)<2\int A_{ii}(x,s) h_i(s)\,ds .
\]
Here only the self kernel needs to be iterated. The measure
\(\exp(-|p+\sigma(xe_i+f_i(x)n_i)|^2/2)\,dx\) is finite and makes
this kernel symmetric by Gaussian detailed balance. Integrate on
\(\{h_i>0\}\) against that measure, replace the right integrand by
its positive part, and use symmetry and \(D_i\ge2\int A_{ii}\).
A positive-measure set would give a strict contradiction. Continuity
now contradicts the definition of \(M\). This finishes (1).

## CSB4. A central area test

Return to the frame of the position criterion. Write
\(b_0=(1-r)q/\sigma,\ Y=rX-b_0\). Source points in these coordinates
have conditional distribution \(N(Y,I_2)\). For \(|X|\le5\), every
pair posterior contrast differs from its ideal tripod value at \(Y\)
by less than .0032 and its gradient in \(Y\) differs by less than .002.
Indeed the area error costs at most \(2(.01)/(2\pi)\) in value and
\(e^{-1/2}\) times this in gradient. Outside the ten-disk use twice
the standard planar Gaussian tail at 4.999 and twice its radial first
moment there, at most \(2(5.2)e^{-4.999^2/2}\), since \(|Y|\le5.001\).

On the two sides of each tagged ray the strips
\(.2<X\cdot e_i<4.8,\ 0<\pm X\cdot n_i<.0026\) each have area
above .01. Each contains points assigned the reference label.
The ideal contrast vanishes on the whole axial line by reflection,
and has Lipschitz bound \(2\phi(0)\) by differentiating the Gaussian.
Thus every pair of mass prices differs by less than
\(.0032+2\phi(0)(.0026+.001)<.0061\). In the five-disk every
adjusted winner is within .0094 of the **ideal** top probability.

In coordinates \((a,b)=(Y\cdot e_i,Y\cdot n_i)\), the ideal contrast
of the upper minus lower incident labels is
\[
 \Delta(a,b)=\int_0^\infty[\phi(u-b)-\phi(u+b)]\Phi(a+u/\sqrt3)\,du.
\]
It has the sign of \(b\), increases in \(a\) for \(b>0\), and
\[
 \partial_b\Delta\ge2\phi(b)\Phi(a),\qquad
 |\partial_a\Delta|\le 2\phi(0)^2|b|.
\]
These follow by integration by parts and the half-line integral of
the density difference. In particular ideal winners are exactly the
reference sectors. If the upper label is ideal top then \(a\ge-b/\sqrt3\).
For \(b\ge.026\) the gap to the lower label is at least
\(\Delta(-.026/\sqrt3,.026)>.0094\). Indeed on \(a=-b/\sqrt3\)
the top two tie and the probability of the lower sector decreases
as the observation moves out along the opposite bisector, by inclusion.
The same reasoning applies after reflection.

At an adjusted winning tie of tag \(i\), if either incident label is
ideal top, this proves \(|b|<.026,\ a\ge-.026/\sqrt3\). If the spectator
is ideal top then both other normal projections of \(Y\) have magnitude
below .026, so \(|Y|\le.052\). The derivative bound on \(a\ge-.052\)
up to \(|b|=.026\), and monotonicity thereafter, again give
\(|b|<.026\). Thus in every case \(a\ge-.052\) and the actual normal
satisfies
\[
 \frac{|N_i\cdot e_i|}{N_i\cdot n_i}
 \le \frac{2\phi(0)^2(.026)+.002}{2\phi(.026)\Phi(-.052)-.002}
 <.028,\qquad N_i\cdot n_i>0.                                      \tag{6}
\]
Every such point in \(X\) coordinates has axial coordinate above
\(-.06\) and transverse magnitude below .03.

For each \(3.3\le s\le4.7\) the segment \(se_i+[-.05,.05]n_i\)
has opposite strict incident winners at its endpoints. The ideal
incident gap there exceeds .0094 by the same derivative estimate.
The spectator cannot win anywhere on the segment, since its normal
separation from the ideal winner, on their reference pair, exceeds
.026. Hence there is a regular crossing. These crossings project
onto a full interval of length 1.4 and satisfy (6).

## CSB5. Signed flux in the exterior

Assume first the 12 degree exterior condition. Fix a tag \(i\) and
one of \(v=(.04n_i\pm e_i)/\sqrt{1+.04^2}\). In (G4) take the cut of
all negative \(v\cdot N_i\) on this tag. By (6) only exterior points
can belong. At such a point put \(A_0=|Y|\ge4.648\). The direction of
\(Y\) is within 13 degrees of \(e_i\). Compute the inner cut integral
with density \(e^{-|Z-Y|^2/2}\) against source arclength in the
\(X\) frame, dropping the same positive constant on every tag.
Factor out \(e^{-A_0^2/2}\).

The same-tag term has coefficient 2. On the central crossing patch
above, \(v\cdot N_i>.01\) by (6). In the factored units the same-tag
contribution is therefore at least
\[
 .028\min_{s=3.3,4.7}
 \exp\{(.97s-.05)A_0-(s^2+.0025)/2\}.                              \tag{7}
\]
Concavity of the exponent gives the endpoint minimum. For the other
two tags inside the five-disk the total absolute contribution is at
most \(19e^{.1A_0}\). Indeed (6) gives length below 19 by the CSB1
divergence bound and each other tag projects onto \(Y/|Y|\) by at
most \(.06+.03\), since its ray has negative projection.

For either other tag take the wedge of half-angle 16 degrees about
its ray outside radius 5. This contains all its exterior interface and
no other tag there. The wedge is in \(Z\cdot Y\le0\). Its **signed**
projected integral is a flux of the indicator of one incident label.
Divergence bounds its absolute value in factored units by
\[
                  2\pi(A_0+1)+2\sqrt{2\pi}+3 .
\]
For the volume integral use \(\int_{|Z-Y|\ge A_0}|Z-Y|e^{-|Z-Y|^2/2}dZ\)
and a Gaussian tail bound. Each radial side costs at most
\(\sqrt{2\pi}\) and the inner arc has length below 3. Apply the
identity first on truncated wedges, with the far arc vanishing in
the limit. The regular boundary integrals converge for almost every
observation on the cut by (G1)–(G3). No interface mass on the circle
of radius 5 is lost, since (6) there forces transversality. The
wedge estimate uses cancellation even if a line meets many components.

The lower bound (7) exceeds the central cost plus twice the wedge
cost at \(A_0=4.648\) and thereafter by the logarithmic derivatives.
Thus the inner integral is strictly positive on the negative cut.
This contradicts (G4) unless the cut is null. Using both signs and
all tags proves (1).

Finally the finite test implies the 12 degree condition. At a winning
interface both incident sector inequalities pass to the limit from
their sides. If each label violates neither of its sector inequalities
by more than \(.2|X|\), the shared normal projection has magnitude
at most \(.2|X|\) and the axial coordinate must be positive by the
two spectator inequalities. Thus the angle is below 12 degrees.

To propagate this bound put \(R_0=10/(1-r),\ D_0=.07R_0\), and
\[
 R_{j+1}=(R_j-2.8)/r,\qquad D_{j+1}=(D_j+.6)/r .
\]
Inside \(R_0\) the assigned label violates neither inequality by
more than \(D_0\), even on the untested inner disk. If the same holds
at step \(j\), a violation above \(D_{j+1}\) inside \(R_{j+1}\)
would give that label conditional probability at most
\(\Phi(-.599)+e^{-2.799^2/2}<.30\). Indeed the source is either outside
\(R_j\) or crosses the offending linear threshold, using
\(|Y|\le rR_{j+1}+.001\) and the normal mean shift at most .001.
This is impossible for an adjusted winner by the price bound.
On the new annulus one needs \(D_{j+1}/R_j\le .2\).
This follows since \(r^j(1-r)R_j\ge7.2\) and
\(r^{j+1}(1-r)D_{j+1}\le1.3\), with \(1.3/(.93\cdot7.2)<.2\).
The radii tend to infinity. This finishes the finite position test.

## Verification

Run the [scalar checks](check_three_cell_cyclic_slope_barrier.py)
with python-flint and the integral check with a binary64 C++17
compiler, round-to-nearest and correctly rounded square root.

    python3 check_three_cell_cyclic_slope_barrier.py
    g++ -O3 -std=c++17 -ffp-contract=off -fno-fast-math check_three_cell_cyclic_slope_barrier.cpp -o /tmp/pis-cyclic
    /tmp/pis-cyclic

The scalar checks use balls. The interval calculation for (4) uses
the [SB4 arithmetic](THREE_CELL_REFLECTED_SLOPE_BARRIER.md#reproduction-and-scope-of-the-calculation)
with the same degree-16 Taylor series, eight squarings and absolute
exponential error allowance \(10^{-10}\). Exponents for \(A_+\)
are shifted by .1, using \(e^{.1}\) rounded within \(10^{-14}\).
The shift suffices by the estimate in (5). All exponential arguments
after shifting lie in \([0,256]\) for the actual inputs. Square roots
and exponentials on nonnegative arguments clip any spurious negative
endpoint to zero. The endpoint padding \(4\cdot10^{-12}\) exceeds a
binary64 spacing up to \(10^4\), and covers decimal conversion of
the constants including \(k\). For these ranges \(B<160,H<21\).
The checker asserts the endpoint range after each operation and forms
the product of the upper kernel and the two linear factors in that order.
The numerical checks are internal and address the implications only.
