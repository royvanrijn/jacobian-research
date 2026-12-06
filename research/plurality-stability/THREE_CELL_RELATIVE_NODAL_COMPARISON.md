# Relative radial interpolation with a within-panel variance penalty

For all \(r\in[.88,.95]\), a finite nodal width comparison can
retain ordinary balance and give a relative bound at the equal-width
profile. The bound also controls profiles whose widths oscillate
inside the panels. The information retained at a node is a single
three-label mean. The interpolation and tail charges below can be
used in a finite upper certificate for the [aligned-arc objective](THREE_CELL_ALIGNED_ARC_MAXIMIZERS.md).
The global sign of the finite comparison is a separate obligation.

Use \(x=|X|/\sqrt2\), \(d\mu(x)=2x e^{-x^2}dx\), \(b=(1/3,1/3,1/3)\)
and \(w(x)=\min(1,x)\). Write \(d=1-r^2\), \(\kappa=r^2/d\) and
\[
 K(x,y,\theta)=d^{-1}
       \exp\big(-\kappa(x^2+y^2)+2rxy\cos\theta/d\big).
\]
For an even angular kernel \(k\), let \(L_k\) be the pairing of two
centered arcs, and put \(G_k(p,q)=\sum_i L_k(p_i,q_i)-3L_k(1/3,1/3)\).
For a width law \(p\) let \(X_r(p)\) be its exact aligned gain relative
to the simplex.

## A relative tail comparison

Set \(\tau=10^{-18}\), use either outer cutoff in the table
below, and let \(J=[\tau,T]\). Write
\(E_J=\int_J w|p-b|^2\,d\mu\) and
\(E_{\rm out}=\int_{J^c}w|p-b|^2d\mu\).
Then
\[
 X_r(p)\le\iint_{J^2}G_{K(x,y,\cdot)}(p(x),p(y))\,d\mu(x)d\mu(y)
               +\eta_T E_J-\gamma_T E_{\rm out}.                \tag{NJ1}
\]

| Correlation band | \(T\) | \(\eta_T\) | \(\gamma_T\) |
| --- | ---: | ---: | ---: |
| \([.892,.920]\) | 28 | \(11/10^7\) | \(193/10^6\) |
| \([.88,.95]\) | 40 | \(6/10^9\) | \(199/10^6\) |

To prove this, use the exact simplex score regret of the centered
arc differences and its lower bound (FB4). It is at least
\(\int w|p-b|^2d\mu/2500\) and is summed pointwise in \(x\).
On the first band the weighted Hilbert–Schmidt integral of the
angle-maximum quadratic kernel with one argument restricted to
\(J^c\) has squared integrand in \(t=x^2,s=y^2\) bounded by
\[
  \frac{43e^{-(t+s)/24}}{\min(1,\sqrt t)\min(1,\sqrt s)}.
\]
Use \(1/d^2<43\) and \(4r\sqrt{ts}\le2r(t+s)\); the remaining coefficient
in the exponent is \((1-r)/(1+r)\ge1/24\). Integration in the unrestricted
variable costs at most \(26\); the tail integration costs
\(24e^{-T^2/24}\) and the origin integration at most \(2\tau\).
Taking norms and adding gives
\(k_T\le164 e^{-T^2/48}+48\sqrt\tau<14/10^6\).
On the second band the same calculation uses
\((1-r)/(1+r)\ge1/39\), \(1/d^2<121\), and
\(\int_0^\infty e^{-t/39}/\min(1,\sqrt t)\,dt\le41\).
It gives \(k_T\le440 e^{-T^2/78}+100\sqrt\tau<10^{-6}\).
The angular \(L^1\) difference of two nested arcs equals the difference
of their widths, so these scalar bounds also bound the summed
quadratic tail and cross terms of the labels.

Replace the widths by \(b\) on \(J^c\). The discarded contribution is
at most \(k_T E_{\rm out}+2k_T\sqrt{E_J E_{\rm out}}-E_{\rm out}/2500\).
Young's inequality costs \(2k_T^2/(1/2500-k_T)\) on \(E_J\) and
leaves a loss of \((1/2500-k_T)/2\) on \(E_{\rm out}\), giving the table.
For the profile after replacement, the pair gains between \(J\)
and \(J^c\) are nonpositive. This follows by the tangent bound
from separate concavity of \(L_K(\cdot,1/3)\) and the sum of the three
width displacements being zero. The pairs inside \(J^c\) have gain
zero. Combining both comparisons proves (NJ1) for the original
profile. Ordinary balance is imposed using the origin and tail
means below.
[Score regret estimate (FB4)](THREE_CELL_FIXED_D900_WIDTH_BASIN.md#local-comparison-with-arbitrary-width-excursions).

## Interpolation error in the width energy

Use a positive affine interpolation mesh on \(J\) including \(1\) as
a knot, with weights \(\psi_a\) as in (JI1). Endpoint copies can remain
separate. Write \(x_a\) for the node of \(\psi_a\),
\(k_{ab}(\theta)=K(x_a,x_b,\theta)\) and
\(\widehat K=\sum_{ab}\psi_a(x)\psi_b(y)k_{ab}(\theta)\).
Put \(h=K-\widehat K\), \(h_0(x,y)=h(x,y,0)\), and let
\[
  \begin{split}
  \eta_0&=\left(\iint_{J^2}\frac{|h_0(x,y)|^2}{w(x)w(y)}
                                  \,d\mu(x)d\mu(y)\right)^{1/2},\
  \eta_1&=\sup_{0<x\le T}\frac1{w(x)}
            \int_J\sup_\theta|h(x,y,\theta)-h_0(x,y)|\,d\mu(y).
  \end{split}
\]
The gain difference when replacing \(K\) by \(\widehat K\) on \(J^2\)
is at most \((\eta_0+\eta_1)E_J\).

For a signed kernel \(k\), the Hessian of its scalar arc pairing in
the two widths has eigenvalues \(k(\pi(p+q))\) and \(-k(\pi(p-q))\).
The linear term around the equal widths sums to zero over the labels.
The constant part of the angular error therefore contributes exactly
\(h_0(x,y)(p(x)-b)\cdot(p(y)-b)\). The remaining contribution is
bounded above by
\(\tfrac12\sup_\theta|h-h_0|(|p(x)-b|^2+|p(y)-b|^2)\).
Cauchy–Schwarz and symmetry give the two error terms.

These quantities can be bounded locally by differentiating \(K\)
in the radial variables. For example, for maximum mesh length
\(\ell\le1\), let \(M_2\) bound the pure second radial derivatives of
\(K\) on \([0,T]^2\) and \(M_3\) bound \(|\partial_x\partial_y^2K|\)
there, over the whole angular range. Then
\[
  \eta_0\le 3M_2\ell^2/4,\qquad
  \eta_1\le M_2\ell+\max(M_2,M_3)\ell^2/4.
\]
For \(\eta_0\), use the two separate interpolation errors of size at
most \(M_2\ell^2/8\) and \(\int_J w^{-1}d\mu\le3\).
For \(\eta_1\), interpolate \(K(x,y,\theta)-K(x,y,0)\).
The first-coordinate error on its interval \([l,u]\) is bounded by
\(M_2(x-l)(u-x)\), which is at most \(M_2\ell w(x)\).
The second-coordinate second derivative of that difference vanishes
at \(x=0\) and is bounded by \(2M_3x\) on \(x\le1\).
Its bound on \(x\ge1\) is \(2M_2\). Positive interpolation of these
bounds in \(x\) uses the exact identity
\(w(x)=\sum_a\psi_a(x)w(x_a)\).
[Positive interpolation (JI1)](THREE_CELL_RADIAL_JENSEN_INTERPOLATION.md#positive-interpolation-and-separate-concavity).

## Retain the variance in Jensen's inequality

Let \(m_a=\int_J\psi_a\,d\mu\), \(u_a=m_a^{-1}\int_J\psi_a p\,d\mu\)
and \(V_{ai}=\int_J\psi_a(p_i-u_{ai})^2d\mu\).
Let \(m_0^*,m_\infty\) and \(u_0^*,u_\infty\) be the masses and
means on \([0,\tau)\) and \((T,\infty)\), respectively.
Then balance is exactly \(\sum_a m_a u_a + m_0^*u_0^*+m_\infty u_\infty=b\).
Weighted Cauchy–Schwarz at the origin and ordinary Jensen at infinity
give
\[
 E_{\rm out}\ge
     \frac{(m_0^*)^2}{2\tau}|u_0^*-b|^2+m_\infty|u_\infty-b|^2.
\]
The inverse weight has integral \(\int_0^\tau w^{-1}d\mu\le2\tau\).

For each pair \(a,b'\) of compact nodes, choose any nonnegative
\(c_{ab'}(m,n)\) such that, for \(s\in[0,1]\),
\[
 L_{k_{ab'}}(s,n)\le L_{k_{ab'}}(m,n)
             +\partial_1 L_{k_{ab'}}(m,n)(s-m)-c_{ab'}(m,n)(s-m)^2 .
\]
Thus \(c\) penalizes averaging the first width around \(m\) against
a fixed second width \(n\). Write \(A=2rx_a x_{b'}/d\) and
\(K_0=k_{ab'}(0)\). For arbitrary \(m,n\) the choice
\(c=K_0 A e^{-2A}\sin(\pi m)\sin(\pi n)/3\) is valid.
Indeed the curvature magnitude at \(s,n\) is at least
\(K_0 A e^{-2A}\sin(\pi s)\sin(\pi n)\), by the mean-value theorem
for the exponential between the two angle cosines. On the segment
from \(m\) to \(s\), use the concavity of sine and integrate the
factor \((1-\lambda)^2\).

When \(m,n\in[1/4,5/12]\), one can instead use the local angle bound
\[
  c_{ab'}(m,n)=\frac{7s_A}{16}K_0(1-e^{-A/2})
                      \exp\!\left[-\frac{\pi^2 A}2(|m-n|+s_A)^2\right],
  \qquad s_A=\frac1{8\max(1,\sqrt A)} .                          \tag{NJ2}
\]
In the Taylor integral retain only parameters \(0\le\lambda\le s_A\).
There \(|m+\lambda(s-m)-n|\le|m-n|+s_A\) and the product of the
two width sines is at least \(1/4\), since the minimum product
is bounded below by \(\sin(\pi/8)\sin(\pi/4)>1/4\). The curvature is the near-angle
kernel divided by two times \(1-\exp[-2A\sin(\pi(m+\lambda(s-m)))\sin(\pi n)]\).
Use \(\cos v\ge1-v^2/2\) for the near angle and \(1-\lambda\ge7/8\).

Apply separate concavity first to one endpoint of each pair. The
averaging of the other endpoint then sees a fixed nodal width,
so the above inequality keeps the variance loss. After summing
the ordered node pairs, its coefficient on \(V_{ai}\) is
\[
 C_{ai}(u)=\sum_{b'}m_{b'}c_{ab'}(u_{ai},u_{b'i}).
\]
Because the mesh includes \(1\), the energy splits exactly as
\[
 E_J=\sum_{a,i}w(x_a)\big(m_a|u_{ai}-1/3|^2+V_{ai}\big).
\]
The nodal weights are positive throughout the retained compact interval.

Let \(\Lambda=\eta_0+\eta_1+\eta_T\). The full upper comparison is
\[
\begin{split}
 X_r(p)\le{}&
  \sum_{a,b'}m_a m_{b'}G_{k_{ab'}}(u_a,u_{b'})
   +\Lambda\sum_a w(x_a)m_a|u_a-b|^2-\gamma_T E_{\rm out}\
 &+\sum_{a,i}\big(\Lambda w(x_a)-C_{ai}(u)\big)V_{ai}.             \tag{NJ3}
\end{split}
\]
For a comparison on only the nodal means, use the bound above on
\(E_{\rm out}\) and bound the last terms by
\((\Lambda w(x_a)-C_{ai}(u))_+ m_a u_{ai}(1-u_{ai})\).
The inequality covers arbitrary widths between the nodes.

## The variance charge near equal nodal widths

Suppose every compact nodal entry lies within \(1/(130T)\) of \(1/3\).
For a compact node pair \(A<20T^2\), so
\(\sqrt A (|m-n|+s_A)\le 7/100+1/8=39/200\).
The near-angle exponential in (NJ2) therefore exceeds \(4/5\).
For any \(x\in J\) the resulting lower kernel in (NJ2) has
continuum integral at least \(w(x)/1000\), uniformly in \(r\).
To see this retain \(y\in[rx+\sqrt d/2,rx+\sqrt d]\), contained in
\(J\). On this interval
\(K(x,y,0)d\mu(y)=2y d^{-1}e^{-(y-rx)^2/d}\,dy\).
Here \(d<.23\), \(\sqrt d>.31\) and \(y\ge rx\), which give
\(y/\max(1,\sqrt A)\ge.155\) and \(A\ge(11/10)x\).
Thus \(1-e^{-A/2}\ge 2w(x)/5\).
The integral is consequently greater than
\[
 \frac7{128}\frac{31}{23}\frac13\frac{31}{200}
                   \frac25\frac45\,w(x)>\frac{w(x)}{1000}
\]
for \(x>0\). At \(x=0\) the lower bound is zero.

The lower kernel just used no longer depends on the nodal widths.
Its ratio to \(w(x)\) is continuous on \(J\).
Nodal integration converges
uniformly by compactness, including uniformly in \(r\). The convergence
uses exactly the masses \(m_{b'}\), which integrate the positive
affine interpolants. Consequently for sufficiently fine meshes,
\(C_{ai}(u)\ge w(x_a)/2000\) throughout the stated width neighborhood.
Also \(\Lambda<1/2000\) for sufficiently fine meshes.
The last term of (NJ3) is then nonpositive. It gives a strict loss
if the compact widths vary and all the nodal means equal \(b\).
The discarded intervals have their own strict loss. The finite upper comparison can
therefore include the equal widths without an absolute error at
that point. ## Strict comparison near equal nodal widths

For sufficiently fine meshes, the finite upper comparison in
(NJ3), with the variances eliminated as specified there, is
strictly negative for every balanced nodal law with compact
nodal entries satisfying \(|u_{ai}-1/3|\le10^{-12}\), except
at the equal means. The two discarded means can be arbitrary
in the label simplex. At equal means, (NJ3) gives strict
loss unless the original widths equal \(b\) almost everywhere.
This uses the existing signed Hermite comparison for small
pointwise widths and is uniform in \(r\) on either band.

Write \(H(v)=\langle v,Qv\rangle-\int D|v|^2\,d\mu\) for the exact
quadratic coefficient about \(b\). Its pairing and diagonal row are
\[
  Q=\tfrac12(K(\cdot,\cdot,0)+K(\cdot,\cdot,2\pi/3)),
  \qquad D=\tfrac12\int (K(\cdot,y,0)-K(\cdot,y,2\pi/3))\,d\mu(y).
\]
Here and below the pairing is summed over the three labels.
For balanced bounded \(v\) supported in \(x\le40\), the signed
Hermite bound, applied to \(b+\epsilon v\) and divided by
\(\epsilon^2\) as \(\epsilon\downarrow0\), gives
\(H(v)\le-\|v\|_w^2/1000\). Its modified row on this compact
range is at least \(w\). Indeed the row lower bound used in
(FB3) has prefactor \(\sqrt\pi\,rc/(2\sqrt d)\) and exponential
\(e^{-\kappa(1-c^2)x^2}\), where \(c=.999995\). The prefactor is
greater than \(3/2\), the exponent loss is below .16, and
\(x\ge w(x)\).
[Signed Hermite width bound](THREE_CELL_HIGH_ALIGNED_HERMITE.md#signed-hermite-comparison-near-equal-widths).

For \(v\) supported in \(J\), the norm of the quadratic operator
in \(\|\cdot\|_w\) is below 800. The weighted Hilbert–Schmidt
bound for \(Q\) is at most \(11\cdot41=451\).
For \(x\le1\), the row divided by \(w(x)\) is at most
\(15\int yK(x,y,0)d\mu(y)<225\).
Use \(1-e^{-3A/2}\le3A/2\) and the angle-zero identity above.
For the integral, extending the \(y^2\) integral to the
whole line gives \(2\sqrt\pi((rx)^2+d/2)/\sqrt d<15\).
For \(1\le x\le T\), the row is at most
\(\tfrac12\int K(x,y,0)d\mu(y)\le rx\sqrt{\pi/d}+1<260\).
The last estimate follows by writing \(y=rx+(y-rx)\)
and integrating the absolute value of the second term.

The part of \(D/w\) integrated over \(y\in J^c\) is below \(10^{-6}\)
uniformly for \(x\in J\). At the origin, the bound is at most
\(15T\int_{0}^{\tau}y K(x,y,0)d\mu(y)\le4400\tau^3\).
For \(x\ge1\) the upper tail bound is
\([1/2+rx/(2(T-rx))]e^{-(T-rx)^2/d}\le10 e^{-T^2/39}\).
For \(x\le1\), bound it by
\(15\int_T^\infty yK(x,y,0)d\mu(y)\).
When \(y\ge T\), \(y\le2(y-rx)\), and
\(v^2e^{-v^2/(2d)}\le2d\) for \(v\ge0\). The Gaussian tail bound
therefore gives
\[
      \frac{240d}{T-1}\exp\left(-\frac{(T-1)^2}{2d}\right)
                      \le 3e^{-T^2/39}.
\]

Now let \(v\) be a balanced step displacement with its two
discarded values constant on their intervals. Put
\(A_J=\int_J w|v|^2d\mu\), \(A_{\rm out}=\int_{J^c}w|v|^2d\mu\).
Correct \(v1_J\) to balance with
\(\chi\int_{J^c}v\,d\mu\), where
\(\chi=1_{[1,\sqrt2]}/\mu([1,\sqrt2])\).
Its \(w\)-norm is at most \(6\cdot10^{-9}\sqrt{A_{\rm out}}\),
since \(\|\chi\|_w<3\) and
\(\int_{J^c}w^{-1}d\mu<4\cdot10^{-18}\).
By the signed Hermite bound and the operator estimate,
\[
  H(v1_J)\le -.0005 A_J
     +9.6\cdot10^{-6}\sqrt{A_J A_{\rm out}}
     +(800.001)(6\cdot10^{-9})^2 A_{\rm out}.
\]
Here the corrected squared norm is at least \(A_J/2\) minus the
squared norm of the correction. Absorb the mixed term by
\(5\cdot10^{-5}A_J+4.608\cdot10^{-7}A_{\rm out}\).
Restoring the discarded part of the diagonal row to compare with
the quadratic coefficient over \(J^2\) then gives
\[
          H_J(v1_J)\le -.000449 A_J+5\cdot10^{-7} A_{\rm out}.
\]
If \(A_{\rm out}^{\,0}\) denotes the lower bound on the outside
energy from its two means in (NJ3), then
\(A_{\rm out}\le6 A_{\rm out}^{\,0}\) for the step displacement.
At the origin \(\int_0^\tau w\,d\mu\le2\tau^3/3\), while
\((m_0^*)^2/(2\tau)\ge\tau^3/8\). The tail has equality.

For a given nodal direction assign its values to actual step
subintervals as follows. In each original mesh interval split
its Gaussian mass into the exact masses of its two affine basis
functions. Put the corresponding endpoint value on each piece.
The step displacement preserves the nodal balance and each value
is assigned within one mesh length of its node. Since \(w\ge\tau\)
on \(J\), its compact energy tends relatively to
\(A_{\rm nod}=\sum_a w(x_a)m_a|v_a|^2\), uniformly in the
nodal directions. Uniform continuity of the two compact kernels
gives relative convergence of the quadratic pairing and the
diagonal form as well. In detail the kernel errors are bounded by
their common modulus of continuity at twice the mesh length.
Their quadratic integral costs at most this modulus times a
constant times \(\int_J |v|^2d\mu\le A_J/\tau\).
Therefore the quadratic coefficient of the centered nodal gain
is at most \(-.00044 A_{\rm nod}+3\cdot10^{-6}A_{\rm out}^{\,0}\)
on sufficiently fine meshes.

Choose the mesh fine enough also to have \(\Lambda<.00005\) and
the local sign of the variance coefficient already proved above.
Adding the charges from (NJ3) leaves a strictly negative
quadratic coefficient on nonzero balanced nodal directions.
The linear coefficient is zero by the label sum at each node.

For a uniform nonlinear remainder, let \(\delta\) bound the
compact componentwise displacement from equal widths.
The two eigenvalues of the scalar angular Hessian change along
that displacement by at most \(2\pi A K_0\delta\). This follows
by differentiating the angle kernel in the sum and difference
width variables. Taylor's inequality and symmetry therefore bound
the nodal error beyond the exact quadratic by
\[
  2\pi\delta A_{\rm nod}\,
      \max_a\frac{1}{w(x_a)}\sum_{b'}m_{b'}A_{ab'}k_{ab'}(0).
\]
The continuum version of that normalized row is bounded above by
\(20\cdot40\cdot21000=16800000\).
Use \(A\le20xy\), \(x/w(x)\le40\) and the angle-zero identity,
which gives \(\int yK(x,y,0)d\mu(y)\le
2\sqrt{\pi/d}((rx)^2+d/2)<21000\).
On sufficiently fine meshes the nodal row is below \(2\cdot10^7\)
by uniform continuity on the compact square. For
\(\delta=10^{-12}\), the remainder is at most \(.00013 A_{\rm nod}\).
This fits within the remaining compact margin
\(.00044-.00005\). The discarded means retain their own strict
quadratic loss. This proves the claimed finite local sign.
Only the complement of the stated compact nodal width box
requires a global finite energy comparison.

## Why the origin is a discarded interval

Suppose instead the compact mesh starts at zero and takes the
literal kernel node \(x_0=0\). Let \(m_0\) be its positive interpolation
mass, and \(M\) the sum of the other compact masses. Consider balanced
nodal perturbations in a fixed unit centered label direction with
scalar amplitudes \(1\) at node zero and \(-m_0/M\) at all other
compact nodes. The outer mean remains \(b\). Multiply all the
amplitudes by a small common parameter to remain in the label simplex.

Write \(\mathbb E'\) for the normalized nodal average over the other
compact nodes. At the equal widths, the quadratic coefficient of the
centered nodal gain, divided by \(m_0^2\), is
\[
     \frac1d-2\mathbb E'K(0,y,0)
                       +\mathbb E'_{x,y}K(x,y,2\pi/3).
\]
Indeed the pure width curvature is zero in pairs incident to node
zero. For the other pairs both amplitudes are equal, so the exact
two-width Hessian contributes the kernel at angle \(2\pi/3\).
The positive nodal weights imply
\[
 \mathbb E'K(0,y,0)\longrightarrow
       \frac{1-e^{-T^2/d}}{1-e^{-T^2}} .
\]
This limit is less than \(1.01\), whereas \(1/d>4\) on the stated
rate bands. The quadratic coefficient is strictly positive on all
sufficiently fine meshes. A bound on the resulting finite nodal
gain alone would therefore have the wrong local sign. Retaining
the origin mean with its signed loss in (NJ1) avoids this particular
artificial mode.

[Exact replay of the scalar constants](check_three_cell_relative_nodal_comparison.py).
