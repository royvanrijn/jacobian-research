# Uniform volume repair before simplex localization

A small Gaussian noise cut supplies two uniformly independent volume
directions. The directions are obtained from the two Gaussian-smoothed
label contrasts and can be supported away from a prescribed local
comparison ball. They give a mesoscopic model fit for balanced
maximizers before using convergence to the simplex.

## Volume directions from the smoothed labels

Let \(f_i=1_{A_i}\) be any balanced planar partition with disagreement
\(N_\rho(A)\le N_\rho(T)\), where \(T\) is the three-cell simplex,
\(\rho=1-e^2/2\), and \(0<e\le10^{-8}\).
Take two orthonormal vectors \(c^1,c^2\) in the centered label plane
\(\mathbf1^\perp\). Set \(g_i=\sum_k c_k^i f_k\) for \(i=1,2\).
Then \(|g_i|\le1\), \(\int g_i\,d\gamma=0\), and
\(\langle g_i,g_j\rangle=\delta_{ij}/3\).

Put \(q=\sqrt{1-10^{-4}}\). The Gaussian rotation chain gives
\[
 N_q(A)\le\frac3{2\pi}(\arccos q+\arccos\rho)<0.0049 .
\]
Indeed, divide \(\arccos q\) into at most
\(\lceil\arccos q/\arccos\rho\rceil\) equal steps on a circle in a
two-copy Gaussian space. The disagreement in each step is bounded by
\(N_\rho(A)\), by monotonicity of the Hermite expansion, and
\(N_\rho(T)\le3\arccos\rho/(2\pi)\). A differing-label pair
crosses at least one of the three tripod rays. For each ray,
simultaneous negation of the endpoints splits the supporting-line
crossing probability \(\arccos\rho/\pi\) equally between its two
rays. Summing the three positive-ray probabilities gives the bound.
The maximum jump of a normalized label contrast is \(\sqrt2\).
In particular \(\|T_q g_i-g_i\|_1<0.007\).

For each contrast define the vector field
\[
 V_j^*=-\int_0^\infty \nabla T_{qe^{-s}}g_j\,ds,\qquad
                   \operatorname{div}_\gamma V_j^*=T_qg_j .
\]
Here \(\operatorname{div}_\gamma V=\operatorname{div} V-x\cdot V\).
The identity follows by integrating
\(\partial_s T_{qe^{-s}}=(\Delta-x\cdot\nabla)T_{qe^{-s}}\);
the limiting mean is zero. Differentiated Gaussian convolution
bounds the gradient, second derivative and third derivative of
\(T_u g_j\) in any unit directions by \(u/\sqrt{1-u^2}\),
\(2u^2/(1-u^2)\), and \(6u^3/(1-u^2)^{3/2}\).
These follow by integrating the absolute first three multivariate
Gaussian differentiation polynomials, whose \(L^2\) norms in unit
directions are bounded by \(1,\sqrt2,\sqrt6\).
Change variables \(u=qe^{-s}\) to get
\[
 \|V_j^*\|_\infty<2,\qquad
 \|DV_j^*\|_\infty<10,\qquad
 \|D^2V_j^*\|_\infty<600 .
\]

Fix any \(x_0\in\mathbb R^2\), and put \(d=10^{-3}\). Multiply \(V_j^*\)
by a common outer cutoff equal to one on \(B_7\) and zero off \(B_8\),
and by a cutoff zero in \(B_d(x_0)\) and equal to one off
\(B_{2d}(x_0)\), to obtain \(V_j\). The cutoffs use
\(10v^3-15v^4+6v^5\) between their constant regions, with \(v\) the
linear relative radius. For a transition of width \(a=1\) or \(a=d\)
their derivative norms are at most \(2/a\) and \(100/a^2\).
Let \(D_{ij}=\langle g_i,\operatorname{div}_\gamma V_j\rangle\).
The product rule shows that each entry of \(D-I_2/3\) has magnitude
at most
\[
 0.007+5e^{-49/2}+(1+4/d)\,2d^2<0.016 .
\]
The two cutoff contributions use the Gaussian tail of \(B_7\) and
the upper bound \(2d^2\) on the Gaussian mass of \(B_{2d}(x_0)\).
Thus \(s_{\min}(D)>1/4\). For any \(\theta\in\mathbb R^2\), the
combined field \(V_\theta=\theta_1 V_1+\theta_2 V_2\) has norm and
first two derivative norms bounded by \(B|\theta|\) with \(B=10^{10}\).

## Repair after a compact replacement

Suppose an ordinary partition \(w\) differs from \(A\) only in
\(B_b(x_0)\), with \(b\le10^{-17}\), and let \(m_\gamma\) be its
Gaussian changed mass. Assume in addition \(e(1+|x_0|)\le10^{-6}\).
There is a balanced deformation \(\Phi_\theta w\), for
\(\Phi_\theta(x)=x+V_\theta(x)\), with
\[
 |\theta|\le8\sqrt2\,m_\gamma,\qquad
 N_\rho(\Phi_\theta w)-N_\rho(w)\le10^{19} e m_\gamma .       \tag{UR1}
\]
In this assertion \(\Phi_\theta w\) has labels \(w\circ\Phi_\theta^{-1}\).

For \(|\theta|\le10^{-30}\), the Lipschitz bound on \(V_\theta\)
gives a global inverse by contraction and positive Jacobian.
Use the Gaussian area formula for the contrast volume map. The
volume increment under the map is identical at \(A\) and \(w\),
because the map is identically the identity near the whole changed
ball. The differential at zero is \(D\). The second derivative
of the volume map has operator norm at most \(10^4 B^2\) on the
given parameter ball. In detail the density ratio is
\(\exp(-x\cdot V_\theta-|V_\theta|^2/2)\), with \(|x|\le8\)
where a parameter derivative is nonzero. Its first two parameter
derivatives have norms at most \(20B\) and \(200B^2\) there.
For the determinant of \(I+DV_\theta\), bounds of \(2,4B,4B^2\)
suffice for order zero, one and two. Multiplying and taking the
Euclidean norm of the two centered volume contrasts gives the
stated Hessian bound. For a requested volume correction \(\Delta\)
the inverse \(D^{-1}\) and this Hessian bound give a contraction
with Lipschitz constant below \(1/2\) on the ball of radius
\(8|\Delta|\), using the map
\(\theta\mapsto D^{-1}(\Delta-[F(\theta)-D\theta])\)
for volume increment \(F\).
Here \(|\Delta|\le\sqrt2\,m_\gamma\) and \(m_\gamma\le b^2/2\), so
this parameter ball is contained in the one just used.

To bound the cost, let \(p_e(x,y)\) be the Gaussian pair density.
In midpoint and difference coordinates \(u=(x+y)/2\),
\(z=(y-x)/e\), it has factors with variances \(1-e^2/4\) and \(1\).
Write \(p_e^\theta\) for its pullback by \(\Phi_\theta\) on both
endpoints, including the two determinants. Uniformly on the
parameter segment,
\[
 \left|\frac{d}{dt}p_e^{t\theta}(x,y)\right|
 \le10^6 B|\theta|\,p_{2e}(x,y)
       1_{\{x\in E\ \mathrm{or}\ y\in E\}},
 \qquad E=B_8\setminus B_d(x_0),\quad 0\le t\le1.            \tag{UR2}
\]
Both fields and their derivatives vanish off \(E\).
On the indicated support \(|u|\le8+e|z|/2\).
The changes of \(u,z\) have sizes at most \(B|\theta|\) and
\(B|\theta||z|\), and the derivatives along the segment have
those same upper bounds. Set \(a^2=1-e^2/4\) and \(a_2^2=1-e^2\).
In the pair density ratio the normalizing constant without
the determinants is \(4a_2^2/a^2\le4\).
The exponent of the ratio is at most
\[
 2e^2|u|^2+2|u|B|\theta|
  -\bigl((1-B|\theta|)^2/2-1/8\bigr)|z|^2 .
\]
For \(e\le10^{-8}\) and \(B|\theta|\le10^{-20}\) this is at most
\(\log 2-|z|^2/4\), by the stated bound on \(|u|\).
The determinants are each at most 2. Thus the density ratio is
at most \(32\exp(-|z|^2/4)\). The logarithmic derivative, including
the derivatives of the determinants, is bounded by
\(B|\theta|(40+4|z|^2)\) using the same coordinate bounds.
These estimates imply (UR2).

On the part of (UR2) where the pair disagreement differs between
\(w\) and \(A\), one endpoint belongs to the changed set and
the other belongs to the support of \(V_\theta\).
Their separation is at least \(d-b\). Under \(p_{2e}\) the
conditional drift relative to the changed endpoint is at most
\(2e^2(|x_0|+b)\le2e\cdot10^{-6}\).
The centered conditional second moment in dimension two is at most
\(8e^2\). Hence the conditional probability of separation at least
\(d-b\) is bounded by \(8e^2/(d/2)^2\le e\).
The integral of disagreement of \(w\) against the right side of
(UR2), omitting its constant factor, is therefore bounded by
\(N_{1-2e^2}(A)+2e m_\gamma\). The rotation chain with three steps
bounds \(N_{1-2e^2}(A)\) by \(3 N_\rho(A)\le3e\).
Use \(|\theta|\le8\sqrt2 m_\gamma\), integrate (UR2) along the
segment, and obtain (UR1).

## Mesoscopic consequence for actual maximizers

Suppose now \(A\) is an actual balanced maximizer. In coordinates
\(X=(x-x_0)/\ell\), use \(u(X)=f(x_0+\ell X)\), \(K=2053\) and
\(\delta=e/\ell\). Assume \(e\le10^{-8}\),
\(e(1+|x_0|)\le10^{-6}\), \(0<\delta\le1\), and
\[
       K\ell(1+|x_0|)\le10^{-17},\qquad K\ell\le10^{-22}.
\]
Then \(u\) is \(\eta\)-minimal on \(B_K\) for the normalized
unweighted Euclidean cut, with
\[
       \eta=(7\cdot10^{19}+67(1+|x_0|))K^2\ell .            \tag{UR3}
\]
Indeed, maximality and (UR1) bound the possible gain from an
ordinary replacement by \(10^{19}e m_\gamma\).
Normalize by \(e\ell\phi_a^{(2)}(x_0)\) with \(a^2=1-e^2/4\).
On \(B_K\) the marginal ratio
\(\phi_1^{(2)}(x_0+\ell X)/\phi_a^{(2)}(x_0)\) is at most 2
under the stated bounds on \(e\) and \(\ell\).
Thus the weighted minimality error is bounded by
\(2\cdot10^{19}\pi K^2\ell\). To remove the midpoint weight use
the bounds \(\chi=2\ell K(1+|x_0|)\) and
\(E_0=8\pi K^2\ell(1+|x_0|)\) from the proof of (MF8).
Comparing to the constant-label fill first
shows the unweighted touched cut is at most \(4K\),
since the weighted tolerance divided by \(K\) is at most
\(2\pi\cdot10^{-3}\).
Both the candidate and any improving competitor then have
unweighted cut at most \(4K\), and their combined flattening
cost is at most \(67K^2\ell(1+|x_0|)\).

In particular, on each bounded physical ball the direct
mesoscopic theorem (MF1) now has explicit inputs for a
balanced three-cell maximizer without assuming coarse
simplex proximity. The same volume fields give bounded
centered score prices for the variational argument by
differentiating along the two directions.
[Direct quantitative mesoscopic fitting](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md)

## Sharp coarse localization by patching local models

The uniform volume repair makes it possible to round a near-optimal
noise partition with the sharp perimeter coefficient. Use a constant,
halfplane or tripod model on each tile. Only tiles with an actual
interface in their model need a perimeter error budget. The smoothed
cut bounds their number at the perimeter scale, even when the mesh
needed for the volume repair is much finer than the fit tolerance.

Fix \(M\ge4\), \(0<\xi\le10^{-6}\), and a square grid of mesh
\(s=2M/n\) on \([-M,M]^2\), where \(n\) is an integer and
\(s(M+1)\le1/100\).
Suppose that at each tile center \(c\) the partition \(A\) is
within area \(\xi s^2\) of one of the three Euclidean models on
\(B_{16s}(c)\). Define \(h=\sqrt{\xi}\,s\), and assume \(e\le h\)
and \(100(M+1)h\le1\). Put
\[
 b=4M^2\xi+e^{-(M-1)^2/2},\qquad
 \omega=100(M+1)h+6000e^2/h^3.
\]
If \(\omega\le1\) and \(b\le1/12\), there is an ordinary balanced
partition \(B\) such that
\[
 \begin{split}
 \gamma_2\{A\ne B\}&\le2b,\\
 \mathcal P_\gamma(B)-\mathcal P_\gamma(T)
    &\le \omega+10^6(M+1)\sqrt{\xi}
           +10M\exp(-(M-1)^2/2)+34\sqrt b .
 \end{split}                                               \tag{UR4}
\]

Let \(v=\zeta_h*f\) for the mollifier of (MF3), and set
\(P_v=\tfrac12\sum_i\int_{B_{2M}}|\nabla v_i|\,d\gamma_2\).
A weighted form of the midpoint argument in (MF3) gives
\[
 \sqrt{2/\pi}\, P_v\le
 [1+30(M+1)h]\,N_\rho(A)/e+4000e^2/h^3 .
\]
For \(|z|\le2h/e\), Jensen moves the midpoint by at most \(h\) in
the smoothing integration. For original midpoint \(x\in B_{2M}\)
and shift \(|u|\le h\), the Gaussian weight ratio
\(\phi_1^{(2)}(x)/\phi_a^{(2)}(x-u)\), \(a^2=1-e^2/4\), is at most
\(1+30(M+1)h\), by its exponent and \(100(M+1)h\le1\).
Extend the shifted midpoint integral over the full plane with
weight \(\phi_a^{(2)}\). The discarded \(z\) tail and the Taylor
remainder have the same pointwise bounds as in (MF3), now
integrated against Gaussian mass at most one.
The ray-crossing bound gives \(N_\rho(T)/e\le3\arcsin(e/2)/(\pi e)\).
Together with \(\arcsin(t)\le t+t^3\) for \(0\le t\le1/2\)
and \(\sqrt{2/\pi}\,\mathcal P_\gamma(T)=3/(2\pi)\), this yields
\(P_v\le\mathcal P_\gamma(T)+\omega<2\).

Call a nominal tile active when the boundary of its reference model
meets \(B_{2s}(c)\). If its model is active, it has a segment of
length \(s\) in \(B_{(7/2)s}(c)\) on one of its lines or rays, at
distance at least \(s/2\) from its apex and its other rays in the
tripod case. To obtain it from a point on a ray in \(B_{2s}(c)\),
move along the ray outwards by distances between \(s/2\) and
\(3s/2\). The \(h\)-strip across this segment lies in \(B_{4s}(c)\),
and locally the smoothed model is a smoothed halfplane. Integration
of its normal derivative across the strip gives \(s\).
The half-sum of the unweighted gradient errors of \(v\) against
the smoothed model in \(B_{4s}(c)\) is at most
\(\|\nabla\zeta\|_1 \xi s^2/h\le40\sqrt{\xi}s\).
This follows by convolution and the area fit on \(B_{16s}(c)\).
Let \(w_c=\phi_1^{(2)}(c)\). Throughout \(B_{4s}(c)\) the
Gaussian density is between \(w_c/2\) and \(2w_c\), by
\(s(M+1)\le1/100\). Thus \(P_v\) restricted to that disk is
at least \(w_c s/4\). The disks are in \(B_{2M}\) and
their overlap multiplicity is at most 81, by the grid spacing.
Consequently \(\sum_{\mathrm{active}\ c} w_c s\le648\).
Here and below constants on the gradient of the mollifier follow
directly from its polynomial definition in (MF3).

Independently displace every vertical and horizontal grid line,
including the outer lines, uniformly in \([-s/8,s/8]\).
The perturbed tile with center \(c\) lies in \(B_s(c)\).
In each perturbed tile use its own reference model, and outside
the resulting rectangle use label one. Two neighboring inactive
tiles have the same model label: the two disks \(B_{2s}(c)\)
overlap on area more than \(s^2\), whereas their total fit errors
there are at most \(2\xi s^2\).
Across an edge between neighboring tiles with at least one active
model, the expected seam length with differing labels is at most
\(8\xi s\). In fact the rectangle swept by the edge lies in both
fit windows, and integration over the transverse displacement
with density \(4/s\) charges only points at which the two models
disagree. The latter set has area at most \(2\xi s^2\).
This gives at most \(64 w_c \xi s\) in expected Gaussian seam
length per active tile. The outer rectangle has perimeter at most \(10M\),
with Gaussian weight at most \(e^{-(M-1)^2/2}\).

For the model perimeter inside a perturbed active tile, discard
points of its rays within \(4h\) of the apex or within \(2h\) of
the tile boundary. The first loss costs at most \(12h\).
For a point in the model boundary in \(B_s(c)\), the probability
of the second event is at most \(64h/s\) by the four jittered
sides. There are at most \(6s\) units of model boundary in \(B_s(c)\),
so the expected second loss is bounded by \(384h\).
For the remaining perimeter the normal strips of width \(h\)
on each side are disjoint, contained in the perturbed tile, and
see a binary boundary within smoothing distance \(h\). Integrate
the smoothed normal derivative exactly as for the active count.
The weight across a strip differs from the weight on the line
by a relative amount at most \(5(M+1)h\) in the lower direction.
The total resulting perimeter loss is at most \(60w_c(M+1)hs\).
The gradient error between the smoothed model and \(v\) is at
most \(80w_c\sqrt{\xi}s\) in each tile. Charge the expected
discarded length \(396h\) at density at most \(2w_c\).
Including the seam cost, the total per active tile is at most
\(1000(M+1)w_c \sqrt{\xi}s\).
It follows that the expected total perimeter of the patched
partition \(B_0\) is at most
\[
 P_v+10^6(M+1)\sqrt{\xi}+10M e^{-(M-1)^2/2}.
\]
The term \(P_v\) is counted once, since the tiles are disjoint,
and all error terms inside the rectangle were charged only to
active tiles. The patch perimeter identity follows by summing
the straight interfaces and the differing traces at the seams.
The area fit and the Gaussian mass off the rectangle give
\(\gamma_2\{A\ne B_0\}\le b\) for every choice of shifts.

Choose shifts attaining the expected upper bound or better.
Since \(A\) has exact balance, \(B_0\)'s total positive quota excess
is at most \(b\). Correct it by the square recolorings in (EL4).
They change at most \(b\) more Gaussian mass and add perimeter
at most \(34\sqrt b\). This yields (UR4).
[Balance correction and perimeter normalization](THREE_CELL_NEAR_ONE_EFFECTIVE_LOCALIZATION.md#a-conditional-sharp-rounding-estimate)

### Explicit input and example for Gaussian maximizers

For every balanced planar maximizer the model hypotheses of (UR4)
follow from (UR3) and (MF1) at scale \(\ell=16s\).
They apply simultaneously at all tile centers with \(|c|\le2M\), if
\[
 \lambda=\frac{(\xi/256)^2}{2\cdot10^{20}},\qquad
 (7\cdot10^{19}+67(1+2M))K^2(16s)\le\lambda,\qquad
 \frac e{16s}\le\frac{\lambda^{5/2}}{10^{22}},
\]
and the smallness conditions of (UR3) hold. Rescaling the unit disk
multiplies area by \((16s)^2\). Combining (UR4) with Heilman's
quantitative perimeter stability in the normalization of (EL4)
gives the explicit coarse bound
\[
 \frac12 d_3(A,T)
 \le 2b+\frac12
    \bigl[10^{11}(\omega+10^6(M+1)\sqrt{\xi}
                 +10M e^{-(M-1)^2/2}+34\sqrt b)\bigr]^{1/4}.
                                                               \tag{UR5}
\]
Here \(d_3\) is the infimum of the cellwise Gaussian symmetric
difference sum over the simplex orbit. By fixing \(M\) sufficiently
large, then \(\xi\), then the mesh \(s\), and then \(e\), (UR5) gives
a closed numerical condition for any prescribed coarse tolerance.

One simple uniform choice, for any integer \(p\ge1\), is
\[
 M=20(p+1),\qquad \xi=10^{-10p-60},\qquad s=10^{-21p-180}.
\]
It gives
\[
       0<e\le10^{-71p-570}\quad\Longrightarrow\quad
                    \tfrac12 d_3(A,T)<10^{-p}.              \tag{UR6}
\]
Indeed \(\lambda\ge10^{-20p-146}\), and the coefficient
\((7\cdot10^{19}+67(1+2M))K^2\,16\) is at most \(10^{29}(p+1)\).
Use \(p+1\le10^p\) for the weighted tolerance and \(e/(16s)\)
for the kernel length. Since the exponential base to the
fourth power is larger than 10 and
\((M-1)^2/8\ge10p+81\), the Gaussian tail in \(b\) is below
\(10^{-10p-80}\). In particular
\(b\le2\cdot10^{-8p-56}\).
The perimeter deficit on the right of (UR4) is less than
\(10^{-4p-21}\), by the formulas for \(h,\omega,b\) and
\(M+1\le21\cdot10^p\).
Substituting in (UR5) proves the stated distance.
The resulting power of the noise length is \(1/71\), with a
constant obtained by rounding the exponent \(p\).

Two more economical choices are checked below.
The noise length may take any value up to the listed upper bound.

| Target Gaussian label mismatch | \(M\) | \(\xi\) | \(s\) | Maximum noise length |
| --- | ---: | ---: | ---: | ---: |
| \(10^{-8}\) | \(24\) | \(10^{-110}\) | \(10^{-280}\) | \(10^{-940}\) |
| \(10^{-119}\) | \(80\) | \(10^{-1020}\) | \(10^{-2100}\) | \(10^{-7350}\) |

The small noise lengths arise from the tolerances of the local
model fitting and the fourth power in perimeter stability.
Both examples concern coarse localization. The subsequent chart
and final comparison use more geometric inputs.

[Heilman, Theorem 1.6 and Example 1.7](https://arxiv.org/abs/1901.03934)
[Exact scalar checks](check_three_cell_uniform_volume_repair.py)
