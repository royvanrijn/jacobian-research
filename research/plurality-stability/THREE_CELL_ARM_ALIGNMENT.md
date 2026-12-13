# Locating a Gaussian junction from the directions of its arms

Write \(r=\cos\theta>0,\ h=\sin\theta,\ e=2\sin(\theta/2)\)
for \(0<\theta<\pi/2\). Let \(A\) be a balanced planar maximizer
of three-cell Gaussian noise stability and \(T\) the regular simplex.
Assume the fixed-partition derivative and two-step comparisons
\[
 S'_r(A)\le S'_r(T),\qquad W_A\le W_T,\qquad
 W_A=2N_A(\theta)-N_A(2\theta),\quad N_A(t)=1-S_{\cos t}(A).
\]
Use the linear regret \(L_1\) of [SE1–SE3](THREE_CELL_SECTOR_ESCAPE.md)
in a regular simplex frame. Its three label vectors \(c_i\) are
the unit bisectors divided by \(\sqrt3\).

**AA1.** If \(e\le10^{-10}\) and \(L_1\le4.21\cdot10^{-8}\)
in some frame, \(A\) is the simplex up to the usual symmetries
and null sets. In particular this holds for
\(\theta\le10^{-13}\) without a separate regret hypothesis,
by [RR7](THREE_CELL_RANK_ROUNDING.md#linear-regret-at-the-original-maximizer).
Every nonsimplex [minimum-ratio witness RR8](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests)
therefore satisfies
\[
                    10^{-13}<\theta<\arccos(.90264).
\]
The two comparisons are essential to this deduction. There is
no new unrestricted interval here.

By SE2 there is one regular junction \(p\) inside \(B_{.14}\),
with three proper fixed-tag arms, and possibly other binary
components. The area estimate SE1 alone localizes \(p\) on a
cube-root scale in regret. Instead we will control how far the
arms can bend and use the cost of the offset along a whole interval
of each arm. This gives a square-root bound, enough to apply the
signed balance argument of SE3.

## A local bound on orientation error

Use \(\phi,\phi_2\) for standard normal densities, \(d\nu=\phi_2
\,d\mathcal H^1\), and \(P_*=3\phi(0)/2\). Across a jump from
\(i\) to \(j\) let \(n\) be the actual normal toward \(j\) and
\(n_*=c_j-c_i\), of length one. Reversing both orientations
makes no difference. Let \(D\) consist of all three arms, all
proper binary curves and all binary loops of length at least
\(20h\). Put \(\chi(x)=\min(1,(11-|x|)_+)\). We claim
\[
 \int_D\chi(1-n\cdot n_*)\,d\nu < 5.2\cdot10^{-8}=:B .        \tag{1}
\]
The argument compares Gaussian perimeter with the positive
surface interaction of [OA2](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md#an-unoriented-surface-bound-from-stability).
In units \(h/(2\phi(0))\) this interaction is at most
\(P_*+h\) by [D1–D2](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex).
Indeed \(6I_1\le 3/(2\pi h)\) and
\(3I_{-1/2}\le3/(8\pi\sqrt{.75})\).

At each first point \(x\) on \(D\) in the support of \(\chi\)
keep the next and preceding \(10h\) along the same curve.
Omit as first points the first \(10h\) on each arm. All the
retained pairs have equal tag, of coefficient two before
rescaling. For arclength displacement \(hz\) the normalized
row against \(d\nu(x)\) is at least
\[
 \frac1{\sqrt{2\pi}}\exp[-(|z|+11h)^2/2]\,dz
\]
by conditioning at \(x\), using \((1-r)/h\le h\).
Its integral over \([-10,10]\) exceeds \(1-112h\) **up to
a fixed tail** \(2\phi(10)/10\). To keep the estimate uniform
even as \(h\) tends to zero use the constant
\(a=1-112\cdot10^{-10}\), a lower bound obtained at the
largest allowed width. The omitted starts cost at most \(5h\)
in Gaussian length.

For a short loop of length \(\ell<20h\) meeting the cutoff,
keep displacements up to \(\min(h,\ell/2)\) in both directions
at every point. The normalized interaction is at least
\(.2\min(2,\ell/h)\nu(\text{loop})\). Its signed flux
\(\int\chi n\cdot n_*\,d\nu\) has absolute value at most
\(14\ell\,\nu(\text{loop})\). In fact \(n_*\) is constant
in the fixed inside-to-outside orientation and the integral
of \(n\) against unweighted length vanishes. Subtract the
value of \(\chi\phi_2\) at one point. The density ratio on
the loop is at most \(e^{12\ell}\) and the cutoff is
1-Lipschitz. Thus the loop pays at least \(a\) times its
signed flux. All comparisons use disjoint ordered pairs.
Only finitely many loops meet the compact cutoff by the
[local graph description](THREE_CELL_CONNECTED_NETWORK_TOPOLOGY.md#the-local-graph-and-its-three-faces).

Gaussian divergence with constant vectors \(c_i\) on the
cells gives
\[
 \int_{\rm jumps}\chi n\cdot n_*\,d\nu
   =\int(\chi x-\nabla\chi)\cdot c_{A(x)}\,d\gamma_2
   \ge P_*-L_1-10^{-19}.
\]
Indeed the full linear score is \(P_*-L_1\) and the removed
tail costs at most \((10+1/10+1)e^{-50}\).
The perimeter and flux bounds now give (1) since
\((P_*+h)/a+5h-P_*+L_1+10^{-19}<B\).

## Transverse slices determine the offset

Every adjusted winner in \(B_{.6}\) has linear depth below
.024. Otherwise integrate SE1 with coefficient .22 on radii
from \(10^{-5}\) to .01, including the base depth
\(.024-.01\) on the largest ball. The resulting regret is at
least
\[
 \frac{.22e^{-.61^2/2}}{2\pi}
 \left[.014(.01)^2+\frac{(.01)^3-10^{-15}}3\right]
 >4.21\cdot10^{-8}.
\]
In particular \(P=|p|<.028\) by the least label at the tie.

Index the arms by the corresponding reference rays \(\omega_i\),
write \(p+u_i(s)\) for their physical unit-speed positions,
and let \(m_i\) be a unit perpendicular to \(\omega_i\).
On each arm \(1-n\cdot n_*=\frac12|u'_i-\epsilon_i\omega_i|^2\)
for a fixed sign, since the incident sides are constant.
The first .58 of each arm lies in \(B_{.61}\), where
\(\phi_2>.12\). By (1) and Cauchy–Schwarz,
\[
 \sum_i\sup_{s\le .58}|u_i(s)-\epsilon_i s\omega_i|^2
       \le 2(.58)B/.12=:\delta^2,\qquad \delta<.00072 .       \tag{2}
\]
All signs are positive. At \(s=.5\) a negative sign would
put the two winning labels within \(.028+\delta\) of the
opposite ray point where both have depth \(\sqrt3/4\).
It follows also that each \(v_i=u_i(.5)/|u_i(.5)|\)
is within .0015 radians of \(\omega_i\).

In the rectangle \(x=t\omega_i+z m_i\),
\(.10\le t\le .54,\ |z|\le .04\), only the two incident
labels can win. The third has depth at least
\(.10\sqrt3/2-.04>.024\). The extreme points \(z=\pm.04\)
have the two correct strict winners. By (2) every vertical
slice meets the indicated arm by length .58, and this whole
initial stretch stays within the transverse bounds.
No omitted short loop meets the rectangle, since it would
be contained in \(B_{\sqrt2}\), contrary to
[KC6](THREE_CELL_CURVATURE_SHORT_INTERFACE_EXCLUSION.md#binary-loops-at-arbitrary-length-inside-a-fixed-physical-disk).

For almost every \(t\), the crossings are finite and transverse.
If there is more than one, at least one crosses against the
correct order. There \(n\cdot n_*<0\), orienting toward the
label on the positive side in the reference. By coarea and
(1) the exceptional set of \(t\)'s has length at most \(B/.12\)
per rectangle. Thus on a set of length at least .439 in
each rectangle the only crossing is at some height \(z_i(t)\)
on the initial stretch, with
\[
 |z_i(t)-m_i\cdot p|
 \le\delta_i=\sup_{s\le .58}|u_i(s)-s\omega_i| .
\]
The slices between zero and \(z_i(t)\) contribute at least
\(.12 z_i(t)^2/2\) per unit \(t\) to the regret, because the
loss is \(|z|\). The rectangles are disjoint by their angles.
It follows that
\[
 \sum_i (|m_i\cdot p|-\delta_i)_+^2\le\frac{2L_1}{.12(.439)}.
\]
Use \(\sum_i m_i m_i^{\mathsf T}=3I_2/2\) and (2) to get
\[
       P\le\frac{\sqrt{2L_1/(.12(.439))}+\delta}{\sqrt{3/2}}
           <.00162 .                                         \tag{3}
\]

## Closing the signed comparison

Apply [SE3 from the proper-arm estimate onwards](THREE_CELL_SECTOR_ESCAPE.md#absorbing-the-larger-displacement).
We have established the same \(P<.002\) bound together with
a stronger direction estimate. The smaller displacements
\(P\le2\cdot10^{-13}\) are already covered by UA1. For the
rest we record the substitutions to avoid applying SE3
outside its original angle hypothesis.

* The initial bound on \(G\), SE (4), the returns and the
  angular strips use only \(P<.002\), the direction estimate,
  SE (3), the pure directions and \(h\le10^{-8}\).
  The rotation of the reference is now at most .0015 and
  each \(|b_i|\le .004\).
* In SE (5) the original centroid error is at most
  \(24\sqrt{L_1}+(6+1/6)e^{-18}<.005\). Thus replace
  \(.013P\) by \(.020P\), since
  \[
   (.005+.002)/\phi(0)+.0015\sqrt3/2+
     8e^{-50}/(2\cdot10^{-13})<.020 .
  \]
  The coefficient of \(P\) after rotating the transverse terms
  is at most \(1.004(.020)+.004(.87)<.028\). All other
  coefficients in the bound on \(|I+3p/4|\) remain valid.
* The marginal correction obeys
  \(.32(.028+h^2/P)<.009\), so SE (6) holds unchanged.
  Its positive-reserve argument gives \(G<P^2\) and then
  \(.91H>.014P^2\), a contradiction.

This proves AA1. The [Arb checker](check_three_cell_arm_alignment.py)
verifies the new scalar bounds. Use it with assertions enabled
and replay [the SE checker](check_three_cell_sector_escape.py)
for the unchanged estimates.
