# Balanced winner pressures and depth bounds near the simplex

Let \(A\) be an ordinary balanced planar partition that wins for
its own adjusted scores \(T_r1_{A_i}-\beta_i\). Center the prices,
let \(T\) be a reference simplex in any fixed alignment, and put
\(D=\gamma_2(A\ne T)\). For \(0<D\le1/1000\) the directed bounds
below apply to every pair of labels. The depth column uses
\(D\le3/200000\). Depth is the inward distance from the reference
transfer plane of the source and assigned labels.

| Correlation | Price difference | Transfer depth in \(B_2\) |
|---|---:|---:|
| \(9/10\) | \(<15D\) | \(<68D\) |
| \([9/10,91/100]\) | \(<16D\) | \(<75D\) |
| \([9/10,19/20]\) | \(<26D\) | \(<128D\) |

These improve the core restriction in
[(SQ2)](THREE_CELL_SQ1_COMMON_PRICE_MASKS.md#geometric-restriction-in-the-uncovered-inner-annulus).
A separate two-set estimate contracts a far-depth incoming mass.
The final section gives a limitation for a mass-only test at
intermediate depths.

## BW1. Exact balance halves both strip charges

For each label, the incoming and outgoing mismatch masses agree.
Their supports are disjoint subsets of the total mismatch, so each
mass is at most \(D/2\). Put \(e_i=1_{A_i}-1_{T_i}\). It follows that
\(\int |e_i|\,d\gamma_2\le D\), and the positive and negative masses
of \(e_i-e_j\) agree and are each at most \(D\). Positivity of the
Mehler kernel therefore gives
\[
 |T_r(e_i-e_j)(x)|\le \frac{D}{1-r^2}\exp(|x|^2/2).
 \tag{BW1}
\]
Indeed the kernel relative to \(\gamma_2\) is at most
\((1-r^2)^{-1}\exp(|x|^2/2)\), by completing the square in the
source coordinate. Bound the positive and negative terms separately.

On a forward reference interface ray take tangential
coordinate \(0<z<9/10\), and normal depth \(0<t<4D\)
on each side. Each strip lies in the corresponding reference cell,
and its mass exceeds \(D/2\). The lower bound on this mass is
\[
 4D[\Phi(9/10)-1/2]\,\phi(4/1000)>D/2.
\]
Thus in each strip the original label persists on a set of
positive measure. The exact reference pair score vanishes on the
reference pair plane by reflection. Its normal Lipschitz constant is
at most \(k_r=\sqrt{2/\pi}\,r/\sqrt{1-r^2}\), by the Gaussian
derivative formula for the convolution of a function bounded in
absolute value by one. Test the actual winner rule on the
persistent label on each side and apply (BW1). For \(r\le b\)
this gives
\[
 |\beta_i-\beta_j| \le
 D\left[4k_b+
 \frac{\exp(((9/10)^2+(4/1000)^2)/2)}{1-b^2}\right].
 \tag{BW2}
\]
The three directed pressure constants in the table are strict
upper bounds for this bracket.

For \(x=(z,t)\in T_i\), the two scores of the reflected
reference pair admit the exact contrast
\[
 U_i^T(z,t)-U_j^T(z,t)=
 \int_0^\infty [p_{\sigma}(u-rt)-p_{\sigma}(u+rt)]
                     \Phi((rz+u/\sqrt3)/\sigma)\,du ,
 \qquad \sigma=\sqrt{1-r^2}.
\]
Here \(p_\sigma\) is the centered normal density of variance
\(\sigma^2\). The source sector is \(u\ge0,\ z\ge-u/\sqrt3\),
and reflection negates its normal coordinate. For \(u\ge rt\)
the factor \(\Phi\) is at least \(1/2\), since \(z\ge-t/\sqrt3\).
The density difference is nonnegative, so the resulting lower
bound is \(g_r(t)=[\Phi(2rt/\sigma)-1/2]/2\).
When \(z\ge0\), keep the full integral and instead use
the factor lower bound \(\Phi(rz/\sigma)\). This gives
\(\Phi(rz/\sigma)[2\Phi(rt/\sigma)-1]\).

For a misassigned point \(x\in T_i\cap A_j\) with \(r\ge9/10\),
concavity and monotonicity of \(g_{9/10}\) give the depth
bound \(10g_{9/10}(1/10)\min(t,1/10)\).
On \(B_2\), the actual winner rule bounds the gap
from above by \([P+\exp(2)/(1-b^2)]D\), where \(P\) is the corresponding
pressure coefficient in the table. At \(D\le3/200000\), this
quantity is below the lower gap at \(t=1/10\). Dividing by
\(10g_{9/10}(1/10)\) yields the listed depths. For example, on
\([9/10,91/100]\) and \(D\le7/75000000\), every transfer in
\(B_2\) lies in the shallow strip of depth \(7/10^6\) used by
the layered comparison. The bound gives additional assignment masks
for the [compact core in (B17)](POSITIVE_CORRELATION_CONTINUATION.md#a-finite-test-for-distant-competitors-on-a-correlation-band).
It leaves the stability comparison and the unclassified exterior
of that ball open.

## BW3. Recursion for far incoming transfers

For a target label \(j\), let \(E_j(h)\) consist of points assigned
to \(j\) that have a different reference label and transfer depth
greater than \(h\) toward \(j\). Put \(m_j(h)=\gamma_2(E_j(h))\).
Use \(n_{ij}\cdot x=(w_i-w_j)\cdot x/|w_i-w_j|\), with \(w_i\)
the simplex centers. If \(x\in T_i\cap E_j(H)\) then
\(n_{ij}\cdot x>H\). Every source point \(y\in A_j\setminus E_j(h)\)
has \(n_{ij}\cdot y\le h\). This is immediate for \(y\in T_j\).
Otherwise its reference winner \(k\) satisfies \(w_k\cdot y\ge
w_i\cdot y\), so the gap from \(i\) to \(j\) is at most the gap
from \(k\) to \(j\), whose depth is at most \(h\).

A winning label has \(T_r1_{A_j}(x)\ge1/3+\beta_j\), by summing
the three centered scores. By (BW2), \(\beta_j\ge-2PD/3\).
For \(a\le r\le b\), \(H>h\), and \(D\le D_0=3/200000\),
\[
  T_r1_{E_j(h)}(x)\ge
  \eta_{a,P}(H,h):=
  \frac13-\frac{2PD_0}{3}
       -\overline\Phi\!\left(\frac{aH-h}{\sqrt{1-a^2}}\right)
   \qquad (x\in E_j(H)).
 \tag{BW3}
\]
Here \((rH-h)/\sqrt{1-r^2}\) is increasing in \(r\).
By the two-set Gaussian noise stability inequality and monotonicity
of its halfspace integral in the correlation,
\[
 \eta_{a,P}(H,h)m_j(H)
        \le J_b(m_j(H),m_j(h)).
\]
Monotonicity in \(r\) follows by integrating
\(\partial_r f_r=\partial_x\partial_y f_r\) over the bivariate
Gaussian upper quadrant. The integral of the derivative is the
positive boundary density.
[Borell's two-set inequality, Theorem 1.1 in Mossel–Neeman](https://arxiv.org/pdf/1210.4126)

Let \(M=D_0/2\) and \(0<\lambda<1\). If
\[
 \frac{J_b(\lambda M,M)}{\lambda M}<\eta_{a,P}(H,h),
 \tag{BW4}
\]
then \(m_j(H)\le\lambda m_j(h)\). To check this implication, first
fix the second mass \(m=m_j(h)>0\). The ratio \(J_b(s,m)/s\)
is an upper-tail conditional average of an increasing function of
the first coordinate. It decreases with \(s\). Next write
\(u=\overline\Phi^{-1}(m)\), \(v=\overline\Phi^{-1}(\lambda m)\).
As \(m\) decreases, \(v\ge u>0\) increases no faster than \(u\)
on the log-mass scale. Their derivatives with respect to
\(-\log m\) are the respective decreasing Mills ratios.
Also \(X-v\) given \(X\ge v\) decreases stochastically with \(v\),
by the increasing Gaussian hazard. Thus the conditional average
\[
 \frac{J_b(\lambda m,m)}{\lambda m}
 =\mathbb E\left[\left.
       \Phi\!\left(\frac{b v-u+b(X-v)}{\sqrt{1-b^2}}\right)
              \ \right|\ X\ge v\right]
\]
increases with \(m\). Since \(m\le M\) by balance, any
\(m_j(H)>\lambda m\) violates (BW4). When \(m=0\) the conclusion
follows by inclusion.

| Correlation | Initial depth \(h\) | Next depth \(H\) | Contraction \(\lambda\) |
|---|---:|---:|---:|
| \(9/10\) | \(7/10^6\) | \(7/5\) | \(4/5\) |
| \([9/10,91/100]\) | \(7/10^6\) | \(17/10\) | \(19/20\) |

For a further step replace \(h\) by the previous \(H\)
and keep \(aH-h\) fixed. The same proof and directed bound apply.
The resulting depths grow under the recurrence
\(H_{\ell+1}=(H_\ell+c)/a\), where \(c=aH-h>0\).
The replay encloses the two halfspace quantiles by directed
bisection and bounds the remaining one-dimensional integral by
midpoint quadrature with an explicit second-derivative bound.
It charges the remaining Gaussian tail starting at eight.

## BW5. Limitation of mass-only tests at intermediate depths

At \(r=9/10\), the first recursion jump lies beyond the intermediate
depth \(19/100\) in the short-band layered comparison. The
halfspace own-score test loses information there. On a
far-forward reference binary arm at fixed depth \(t\), the
spectator score tends to zero and the targeted reference score
tends to \(q=\overline\Phi(rt/\sqrt{1-r^2})\). For \(t\le19/100\),
this limit exceeds the upper bound \(1/3+2PD_0/3\) for the
required own score. Thus the exact reference scores on this
part of the plane still allow (BW3) to give no positive threshold.

A scalar contrast test with remaining correction bounded by
twice the posterior transferred mass also cannot force contraction
at this depth using only the two-set inequality. Reflection of
the pair scores and omission of the spectator condition bound their
reference contrast by \(2\Phi(rt/\sqrt{1-r^2})-1\).
Even allowing the most adverse price in (BW2), the required
posterior mass at \(t=19/100\) is at most \(0.152695\).
The diagonal input \(m(H)=m(h)=D_0/2=M\) has
\[
 \frac{J_{9/10}(M,M)}{M}
 \ge \overline\Phi\!\left(\frac{(1-9/10)u}{\sqrt{1-(9/10)^2}}\right)
 >0.156384,\qquad
 u=\overline\Phi^{-1}(M)<22/5.
\]
The lower bound uses the conditional tail at the lower end
\(X=u\) of the upper-halfspace average. Thus this diagonal
satisfies the scalar mass-only test.

Keeping both pointwise winner contrasts does not remove this
particular witness. In the far-forward binary limit take zero prices.
Moving conditional mass \(77/500\) from the reference source label
to the assigned label makes the assigned score strictly largest
and leaves all three scores nonnegative. This uses less than the
available diagonal mass ratio. The strict inequalities persist
on sufficiently far forward positions at the same depth.
This is a witness for the relaxation that retains the pointwise
score inequalities and the scalar mass budget. It supplies no
partition with those simultaneous posterior scores. Using spatial
consistency of the transfers across probes remains an open route
to excluding this portion of the annulus.

[Directed scalar replay](check_three_cell_balanced_winner_depth.py)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_balanced_winner_depth.py
~~~
