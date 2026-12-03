# Local rigidity of Gaussian score winners

For \(k\ge3\) work first in dimension \(n=k-1\). An adjusted-score
winner at correlation \(\rho\) is a balanced partition that chooses
a largest score \(T_\rho1_{A_i}-\beta_i\) almost everywhere for
some constant prices \(\beta_i\). Suppose at \(r\in(0,1)\) the
simplex interface form has a positive gap in the moment gauge
of (B12). Then any adjusted-score winner sufficiently close
to the simplex orbit at \(\rho\) sufficiently close to \(r\) is
the simplex. This also holds at \(r=0\) for small positive
\(\rho\), with the endpoint interface form. In particular it
holds locally at every positive correlation for three cells.

The argument uses the facet limit for arbitrary balanced
partitions, with an additional equality from the winner equation.
It assumes neither second variation nor an energy comparison
for the nearby competitor.
[Uniform weighted exterior bounds and facet compactness, B3–B14](POSITIVE_CORRELATION_CONTINUATION.md)
[Endpoint moment-gauge gap, L2](SMALL_POSITIVE_CORRELATION_INTERVAL.md#an-interface-estimate-in-the-moment-gauge)
[All-correlation three-cell gap, S37](SIMPLEX_INTERFACE_SYMMETRY.md#reflected-kernels-close-the-three-cell-spectral-problem)

## The winner equation identifies the limiting facet speed

Suppose otherwise, with balanced nonsimplex winners \(A^{(j)}\)
approaching the simplex orbit and \(\rho_j\to r\).
Align all references to \(T\) by the exact moment gauge of
(B12). Put \(L_j=L_{\rho_j}(A^{(j)};T)>0\),
\(s_j^2=L_j/\rho_j\), \(e_{j,i}=1_{A_i^{(j)}}-1_{T_i}\)
and \(\mu_{j,i}=e_{j,i}\gamma_n/s_j\). Then \(s_j\to0\).
For \(\rho_j\) bounded away from zero this follows from bounded
scores and the vanishing changed measure. Near zero use the
normalized kernel bound (B4) and Gaussian integrability of the
weight in the fixed active plane. The constant contribution
to the normalized simplex score differences is zero by balance.

The compactness proof of (B13)–(B14) uses the transfer estimates,
balance and the moment gauge up to its final contradiction.
It gives, along a subsequence, \(\mu_{j,i}\rightharpoonup
\lambda_i^f\) for a facet speed \(f\) in the balanced
moment-gauge space \(\mathcal G\), and
\[
 Q_{\rho_j}(e_j)/L_j\longrightarrow B_r(f).
\]
At \(r=0\) the same limit uses the continuous extension of
\((M_\rho-1)/\rho\) to \(K_0(x,y)=x\cdot y\) in (B4).
Here \(Q_\rho(e)=\sum_i\langle e_i,T_\rho e_i\rangle\);
the means of each \(e_i\) vanish. The same product-kernel
argument, with one argument in a compact set, gives locally
uniform convergence
\[
 w_{j,i}(x)=\frac{T_{\rho_j}e_{j,i}(x)}{\rho_j s_j}
            \longrightarrow
 w_i(x)=\int K_r(x,y)\,d\lambda_i^f(y),\qquad
 K_r=(M_r-1)/r \text{ for }r>0 .
\]
To obtain uniformity, truncate the \(y\) tails by (B3)–(B4)
and use uniform continuity and weak convergence on each compact
product. The same bound makes all \(w_{j,i}\) uniformly bounded
on the compact observation set.

Write \(\lambda_{j,i}=\beta_{j,i}/\rho_j\) in the zero-sum
gauge. The normalized price differences are bounded: every label
wins somewhere in one fixed compact ball, by positive masses
and convergence in label measure, and differences of normalized
scores are bounded there. Any limit prices leave \(T\) an
adjusted-score winner for its limiting normalized scores.
Indeed the scores converge uniformly on compacts and the labels
converge in measure. Continuity approaching a relative interior
of any reference facet forces the limiting price difference
there to vanish, since the reference pair scores tie on the
facet. Thus \(\lambda_j\to0\).

More precisely \(|\lambda_{j,i}-\lambda_{j,l}|=O(s_j)\).
On a fixed compact interior patch of the \(i,l\) facet, take
signed normal distance \(t>0\) into cell \(T_i\). The normalized
reference gap there is bounded above by \(C t\), and all
other reference labels have a fixed positive gap on a small
patch neighborhood. The perturbation of normalized pair scores
is bounded by \(C's_j\). If \(d=\lambda_{j,i}-\lambda_{j,l}\)
is positive and exceeds \(4C's_j\), then \(A_i^{(j)}\) loses
throughout \(0<t<c d\) on that patch for a sufficiently small
fixed \(c>0\). Every such relabeling costs at least \(c't\)
in normalized reference regret, by the positive reference
normal derivative and the gaps to other labels. The strip
therefore contributes at least \(c''d^2\) to \(L_j/\rho_j=s_j^2\).
For \(d<0\) use the other side. This proves the bound for
each pair, and after a subsequence \(\lambda_{j,i}/s_j\to b_i\).

On a compact interior pair patch use \(t=s_j\tau\).
Only the two labels can win in a fixed sufficiently small
tube around that patch. Dividing their adjusted contrast by
\(\rho_j s_j\) gives, uniformly for bounded \(\tau\), the limit
\[
 \alpha_r(z)\tau+w_i(z)-w_l(z)-b_i+b_l ,
 \qquad \alpha_r=a_{r,il}/r ,
\]
with \(\alpha_0=|m_i(T)-m_l(T)|\). The reference normal
derivative is uniformly positive on the patch. The uniform
\(O(s_j)\) score and price perturbations also confine all
relabeling in the tube to \(|\tau|\le C\). The limiting winner
indicator is thus given almost everywhere by an affine threshold
in \(\tau\). Gaussian integration in the normal coordinate
identifies the signed flux from \(l\) to \(i\) as
\[
 \alpha_r(z)f_{il}(z)=w_i(z)-w_l(z)-b_i+b_l.                 \tag{LW1}
\]
The plane weak limit gives this same flux: normalized transfers
away from the fixed tube vanish by the reference regret bound.
Exhausting facet interiors gives (LW1) surface-almost everywhere.
There is no junction mass in the limit by the plane \(L^2\)
bound in (B13).

Multiply (LW1) by \(f_{il}\) and integrate over facets.
The price terms cancel by balance. The remaining equality is
\(A_r(f)=B_r(f)\), so the gap on \(\mathcal G\) forces \(f=0\).
On the other hand \(A^{(j)}\) wins the linear assignment with
its own scores against the balanced reference \(T\). Therefore
\[
 0\le\sum_i\langle e_{j,i},T_{\rho_j}1_{A_i^{(j)}}\rangle
       =-L_j+Q_{\rho_j}(e_j),
\]
and \(B_r(f)\ge1\), a contradiction. The sequential proof also
gives uniformity on compact ranges of correlations where the
gap holds, and near the endpoint \(r=0\) by the endpoint gap.

## A lower bound on the balanced reassignment gain

Under the same gap hypothesis and in the same active dimension,
there is \(c>0\) such that every balanced partition \(A\) in a
sufficiently small neighborhood of the simplex orbit satisfies
\[
 R_\rho(A)=\max_{B\ {\rm balanced}}
     \sum_i\langle 1_{B_i}-1_{A_i},\,T_\rho1_{A_i}\rangle
       \ \ge\ c L_\rho(A;T_A).                              \tag{LW2}
\]
Here \(T_A\) is the closest-moment orientation. The bound is
uniform as \(\rho\to r\), including the endpoint \(r=0\) as
above. In particular the inequality applies to approximate score
winners without any interface assumptions on their cells.

Suppose a sequence violates the conclusion with
\(R_{\rho_j}(A^{(j)})/L_j\to0\). Use the orientation,
\(s_j^2=L_j/\rho_j\), and compactness of the previous section
for the \(A^{(j)}\). Let \(B^{(j)}\) be a balanced linear maximizer
for its scores. A minimizer of the finite-dimensional price dual
exists by the coercive lower bound in the gauge of minimum price
zero. The score differences are real analytic and nonconstant
by injectivity, so differentiating the objective in prices gives
the prescribed volumes. Thus the ordinary winner for the adjusted
scores realizes the maximum.

Write \(e^B=1_{B^{(j)}}-1_T\), \(e^A=1_{A^{(j)}}-1_T\) and
\(L_j^B=L_{\rho_j}(B^{(j)};T)\), with the same reference \(T\).
Comparison of the linear objective at \(B^{(j)}\) and \(T\)
gives \(L_j^B\le \sum_i\langle e^B_i,T_{\rho_j}e^A_i\rangle\).
The global weighted mass bound of (B5) and the normalized
kernel bound (B4) bound this last expression by
\(C\sqrt{L_j^B L_j}\). Hence \(L_j^B=O(L_j)\).
The saturated margin and (B5) give convergence of \(B^{(j)}\)
to \(T\) in label distance, and bound its weighted discrepancy
by \(O(s_j)\). The facet compactness for \(B^{(j)}\) now
applies with the same normalization \(s_j\). Its limiting
flux \(f^B\) is balanced. Its orientation need not satisfy the
moment gauge for \(B^{(j)}\).

The price-strip argument above applied to \(B^{(j)}\) and driven
by the score perturbation \(w_{j,i}\) of \(A^{(j)}\) makes its
normalized prices \(O(s_j)\), because \(L_j^B/\rho_j=O(s_j^2)\).
It gives the equation (LW1) for \(f^B\) with the field \(w_i\)
from the \(A^{(j)}\) flux \(f^A\). To see \(f^A=f^B\), note
that \(R_{\rho_j}(A^{(j)})\) is exactly the integral of the
nonnegative pointwise adjusted gap between the label of
\(B^{(j)}\) and the label of \(A^{(j)}\). Their masses agree,
so the price terms do not affect the integral. In the rescaled
normal coordinate \(t=s_j\tau\) on a compact interior facet
patch, outside the set where the absolute limiting two-label
contrast is smaller than \(\varepsilon\), any disagreement
costs at least \(c_\varepsilon \rho_j s_j\) for \(|\tau|\le M\).
This follows from the compact score convergence and the fixed
separation to the other labels. Thus the normalized mass of
such disagreements tends to zero. The limiting small-contrast
slab has normalized mass \(O(\varepsilon)\) since
\(\alpha_r\) has a positive lower bound there. The mass of
disagreements in the fixed tube with \(|\tau|>M\), after
normalization, is \(O(1/M)\): either partition must change
the reference label, and its normalized reference loss there
is at least a constant times \(|t|\). Use \(L_j^B=O(L_j)\)
and \(L_j=\rho_j s_j^2\). Sending \(\varepsilon\downarrow0\)
and \(M\to\infty\) proves equality of the two local normal
fluxes. Exhausting compact facet interiors proves equality
in the flux space.

The equation for \(f^B=f^A\) now implies \(A_r(f^A)=B_r(f^A)\),
so \(f^A=0\) by the gap and the gauge on \(A^{(j)}\). On the
other hand using \(T\) as a competitor in the reassignment
definition gives \(R_{\rho_j}(A^{(j)})\ge L_j-Q_{\rho_j}(e^A)\).
Hence \(B_r(f^A)\ge1\) in the limit, a contradiction.

For fixed positive \(\rho\) with the gap, balanced score
reassignment therefore converges geometrically in label
distance to a simplex if initialized sufficiently near its
orbit. Indeed the local comparison gives
\(c_0 L_\rho(A;T_A)\le S_\rho(T)-S_\rho(A)\le2L_\rho(A;T_A)\).
With \(B\) a best response the exact stability increment is
\(2R_\rho(A)+Q_\rho(1_B-1_A)\). The estimate
\(L_\rho(B;T_A)\le C L_\rho(A;T_A)\) and the saturated
margin bound both the distance from \(B\) to \(T_A\) and
the successive label displacement by
\(C'\sqrt{L_\rho(A;T_A)}\) at this fixed correlation.
Choose the initial loss so that \(C'\sqrt{\Delta/c_0}\)
is less than the local comparison radius whenever
\(0\le\Delta\le S_\rho(T)-S_\rho(A_0)\). Then \(B\) lies
in the neighborhood by its distance to \(T_A\). The
local comparison and the increment bound show that its
loss decreases by a fixed factor less than one. This
keeps each iterate within the comparison neighborhood.
The square roots of their losses are summable, and the
iterates converge in label measure. Their distance to the
simplex orbit tends to zero by local coercivity. These
bounds are uniform over compact positive correlation bands
where the simplex gap holds.

## An explicit planar winner basin on \([0.9,0.95]\)

A balanced comparison against shortened, normal transfer strips
gives a numerical version of (LW2) without estimating the
candidate's score prices. For \(9/10\le\rho\le19/20\), let
\(T\) be the regular simplex in the exact moment alignment of
(B12). If \(A\) is balanced, ordinary and planar, and
\(\gamma_2(A\ne T)\le10^{-1157}\), then
\[
             R_\rho(A)\ \ge\ L_\rho(A;T)/20000.                 \tag{LW3}
\]
In particular a balanced adjusted-score winner in this basin
is a regular simplex. This quantitative radius uses
the closest-moment alignment, the same gauge as in (B17).

### Project the transfers with an explicit error

Suppose \(L=L_\rho(A;T)>0\) and put \(s^2=L/\rho\),
\(R=71\), and \(h=10^{-29}\). The assumption gives
\(s\le10^{-578}\) since \(L\le\gamma_2(A\ne T)\).
Use weights \(w(x)=e^{\alpha|x|^2}\), with \(\alpha=19/78+10^{-4}\), \(\beta=1/4-\alpha\),
and let \(K_\rho=(M_\rho-1)/\rho\) be the exact centered
Mehler kernel. Directly from its quadratic exponent,
\[
 |K_\rho(x,y)|\le13\,w(x)w(y),\qquad
 |\nabla_x K_\rho|,|\nabla_y K_\rho|
                      \le10^4\,w(x)w(y).
\]
In the value bound use \(b=19/20\) and
\(\alpha_0=b/(2(1+b))=76/312\), so
\(M_\rho(x,y)\le (400/39)e^{\alpha_0(|x|^2+|y|^2)}\).
For a derivative, \(\nabla_x K_\rho=M_\rho(y-\rho x)/(1-\rho^2)\).
Absorb each linear factor using
\(\sup_{r\ge0} r e^{-r^2/10000}<43\).
Also \(r\le e^{\alpha r^2}\) for \(r\ge0\), so \(w\)
dominates both the volume and moment tests.

For each ordered transfer \(i\to j\), use inward normal \(t\)
into \(T_i\) and tangential coordinate \(z\) along the positive
reference ray of the pair. Let
\(C_{ij}=\int\min(t,1)h_{ij}\,d\gamma_2\). The saturated
bound in (B5) gives \(\sum C_{ij}\le 10s^2\), using
\(\ell=3/(2\sqrt{2\pi})\) and
\(\ell^2/(\ell+2)>1/10\).
Keep only \(|x|\le R,\ 0\le t\le h,\ z\ge4h\), and
project each kept transfer to the ray, dividing its mass by
\(s\). Let \(f\) be the resulting signed difference density
on each ray for positive gain of the first label, in cyclic
order \((12,23,31)\). Its label measure is \(\lambda^f\).
Write \(\mu=(1_A-1_T)\gamma_2/s\) and use the weighted
variation norm \(\|\eta\|_w=\sum_i\int w\,d|\eta_i|\).
With
\[
 W_R=e^{\alpha R^2},\qquad
 E=1000\left(e^{-\beta(R^2-1)}+\sqrt h+W_R s/h\right),             \tag{LW4}
\]
one has \(\|\mu\|_w,\|\lambda^f\|_w\le250\), and
\[
 \left|\sum_i\int u_i\,d(\mu_i-\lambda_i^f)\right|\le E
 \quad\text{if}\quad |u_i|,\ |\nabla u_i|\le w.
\]
To see this, on \(t\ge1\) use the weighted square integral
of the slab, which is at most \(78\), or
\(78e^{-2\beta R^2}\) outside \(B_R\).
For \(t<1\) the one-sided estimate
\((\int h_{ij}\phi_1(t)\,dt)^2\le2\phi_1(0)\int t h_{ij}\phi_1(t)\,dt\)
reduces the weighted square bound to the tangential Gaussian.
Its total integral with weight \(w^2\) is \((1-4\alpha)^{-1/2}<\sqrt{78}\).
Outside \(|x|\le R\) it is at most
\(18e^{-2\beta(R^2-1)}\), by the normal Chernoff bound.
The multiplier \(e^{2\alpha}\) is less than 2.
Cauchy–Schwarz gives a weighted squared bound of
\(250 C_{ij}\), and at most
\(250e^{-2\beta(R^2-1)}C_{ij}\) for its exterior part.
In converting errors for one transfer to label variation,
count both labels. The resulting exterior loss is at most
\(250e^{-\beta(R^2-1)}\).
Inside \(B_R\), discarded normal depths \(t>h\)
cost at most \(20 W_R s/h\).
At shallow depths a point of \(T_i\) has \(z\ge-t/\sqrt3\);
the discarded tangential interval therefore has length at
most \(5h\), with weight \(w\le2\) there. The same one-sided
square estimate on this interval bounds this loss by
\(120\sqrt h\). Moving a retained point vertically to the
ray costs at most \(h w(x)\) for any test as above, giving
the asserted bound.

The normalized normal derivative \(a_{\rho,ij}/\rho\) is
between \(1/2\) and 3 by (B7), and the second normal
derivative of \(U_{\rho,ij}/\rho\) has magnitude at most 20.
For the latter, differentiate the conditional Gaussian
and use \(\rho\sqrt2/(1-\rho^2)<20\).
Thus the first normal moment of each retained transfer
gives its quadratic density bound with relative factor
\(1-20h\). Summing the two directions of each ray and
using \((u-v)^2\le u^2+v^2\) for nonnegative densities gives
\(A_\rho(f)\le2/(1-20h)\), as in (B16).
Also \(|s f|\le h\) pointwise.

### A balanced competitor with a smaller strip displacement

The signed approximation has volume and rotational moment
errors of magnitude at most \(E\). In the plane the moment
gauge on cyclic speeds is
\(\sum_{ij}\int z f_{ij}\,d\nu=0\): the exact aligned
moment test pairs each label moment with the quarter-turn
of the corresponding simplex moment, divided by \(\ell\).
On a facet pair their difference is the ray tangent, up
to a common orientation sign. The compact approximation
error for this test follows from (LW4).

Set \(b(z)=1_{[1,2]}(z)/\nu([1,2])\).
Its \(L^2(\nu)\) norm is below 8 and its maximum is below
60, since \(\phi_1(0)\phi_1(2)>1/60\).
If the volume errors are the three coordinates \(m_i\),
add \(-m_1 b\) on edge 12 and \(m_3 b\) on edge 23.
This cancels the volumes and changes the rotational
moment by at most \(4E\). Cancel the remaining rotation
moment by adding the same multiple of \(b\) on all
three cyclic edges, with magnitude at most \(5E/3\).
Let \(g\) be the resulting balanced, moment-gauged speed.
The total absolute coefficients added are less than \(7E\).
Consequently
\[
 \|g-f\|_{L^2(\nu)}\le60E,\qquad
 \|g-f\|_\infty\le500E,\qquad
 \|\lambda^g-\lambda^f\|_w\le42E .
\]
The last bound uses \(w(z)<3\) on the support of \(b\).
For \(E\le10^{-6}\), (B7) now gives
\(A_\rho(g)\le2+1000E\).

Take \(\eta=97/5000\) and \(u=1-\eta\).
In each oriented ray fiber place a single transfer
from the second to the first label for positive \(g\),
and the opposite transfer for negative \(g\).
Use normal width \(a\) specified by
\[
                 \int_0^a e^{-v^2/2}\,dv=su|g(z)|.
\]
Under \(500sE\le h/20\), this width is at most \(2h\).
Because \(g\) is supported on \(z\ge 4h\), the three
transfer regions lie in their corresponding reference
sectors on their chosen sides and are disjoint.
Indeed their angles from their respective rays are at
most \(\arctan(1/2)\). The resulting ordinary partition
\(B\) is exactly balanced since its normalized projected
speed is \(ug\). The normal derivative and Hessian
bounds above imply
\[
           \frac{L_\rho(B;T)}{L}\le
                 (1+50h)\,\frac{u^2}{2}\,A_\rho(g).
\]
Here \(U_{\rho,ij}/\rho\le(1+40h)(a_{\rho,ij}/\rho)t\)
on \(0\le t\le2h\), and \(t\le(1+4h^2)\int_0^t
e^{-v^2/2}\,dv\). Integrate this last inequality against
\(e^{-t^2/2}\,dt\).

For label measures let \(\mathcal K\) be the bilinear pairing
with \(K_\rho\), summed over the three labels. The projection bounds,
the change from \(f\) to \(g\), and the kernel derivative estimates give
\[
 \begin{split}
 |\mathcal K(\mu,\mu)-B_\rho(g)|&\le5.3\cdot10^6 E,\\
 \left|\mathcal K((1_B-1_T)\gamma_2/s,\mu)-u B_\rho(g)\right|
                           &\le5.7\cdot10^6 E.
 \end{split}
\]
For the first line the projection costs at most
\(10^4(250+250)E\), and the correction costs at most
\(13(250+251)42E\).
In the second line the correction and projection of \(\mu\)
cost at most \((10^4+13\cdot42)251E\).
The transfer widths of \(B\) are at most \(2h\), and its
normalized weighted variation is at most \(2\cdot251\).
Projecting these widths costs at most
\(10^4\cdot250\cdot2\cdot251\cdot2h\), which is at
most \(3\cdot10^6 E\) since \(1000h\le E\).

In the planar moment gauge the distance to the rotation space
in (S37) is precisely \(\|g\|_{L^2(\nu)}\), since a rotation
has speed a common signed multiple of \(z\) on the cyclic rays.
By the formula for the gap in (S37) and the upper bound
\(A_\rho(g)\le \|g\|_{L^2(\nu)}^2/\sqrt{1-\rho^2}\) in (B7),
\[
             B_\rho(g)\le(1-\eta)A_\rho(g).
\]
The function \((1-\rho)(3\rho-1)/(3\rho)\) decreases on this
band, and multiplying its right endpoint by \(\ell\) gives
a value above \(97/5000\). The linear assignment gain achieved
by \(B\) has normalized lower bound
\[
 \frac{R_\rho(A)}{L}\ \ge\
 1-(1-u)B_\rho(g)-(1+50h)\frac{u^2}{2}A_\rho(g)-11\cdot10^6 E
 \ \ge\ \eta^2-12\cdot10^6 E .
\]
For the first inequality expand the objective of \(B\)
against \(T_\rho1_A\); the constant kernel cancels by balance.
For the second, use
\((1-u)(1-\eta)+u^2/2=(1-\eta^2)/2\) and
\(A_\rho(g)\le 2+1000E\).
At the stated \(R,h,s\), one has \(W_R<10^{534}\)
and \(E<2\cdot10^{-11}\), so all strip-width and error bounds hold.
It follows that \(\eta^2-12\cdot10^6 E>1/20000\).
If \(L=0\), the saturated score margin directly identifies
\(A=T\) up to null sets. This proves (LW3).
[Directed scalar checks](check_three_cell_score_winner_basin.py)

### A relative core test just outside this basin

On the same correlation band a concrete version of (B17) uses
core radius \(R_c=76\) and degrees through \(N=1000\):
\[
 S_\rho(T)-S_\rho(A)
 \ge \left(2-\frac1{5000}\right)L_c-P_{1000}(\rho,e^c)
                              +\frac{199}{100}L_t.                \tag{LW5}
\]
The cost \(L_c\) uses the exact Gaussian scores, and the moment
body uses the joint three-label assignments of (B17).

For the exterior apply the weighted estimate in (LW4) to the
exterior transfers alone. In its proof the total reference cost
is \(L_t\), and the weight-tail factor is
\(e^{-\beta(R_c^2-1)}\). Thus the exterior quadratic interaction
is at most \(c_t L_t\), where
\(c_t=13\cdot250^2 e^{-2\beta(R_c^2-1)}<10^{-24}\).
The same full weighted estimate gives \(\widetilde Q_\rho(e^c)
\le 10^6 L_c\) since \(13\cdot250^2<10^6\).
For the mixed term, use positivity of \(T_\rho-\Pi_0\) and
\[
 2\sqrt{10^6c_t L_cL_t}
        \le 10^{-4}L_c+10^{10}c_t L_t .
\]

To bound only the interaction above degree \(1000\),
use \(r_1=39/40\) and the larger weight \(w_1(x)=
e^{\alpha_1|x|^2}\), where
\(\alpha_1=(1+3r_1)/(8(1+r_1))\).
The weighted square Gaussian integral in dimension two is
\((1-4\alpha_1)^{-1}=158\). The same one-sided
calculation as in (LW4) gives squared weight bound \(500C_{ij}\)
per transfer. After normalizing by \(\sqrt{L_c/\rho}\) the
total label variation is at most \(350\). Also
\(|M_{r_1}-1|\le22w_1\otimes w_1\). Consequently
\(\widetilde Q_{r_1}(e^c)\le3\cdot10^6L_c\), and comparison
of the Hermite multipliers gives
\[
 \widetilde Q_\rho(e^c)-P_{1000}(\rho,e^c)
   \le 3\cdot10^6(38/39)^{1000}L_c<10^{-4}L_c .
\]
This proves (LW5) with the stated constants.

If \(\gamma_2(A\ne T)\ge10^{-1157}\), the mass
\(\exp(-R_c^2/2)\) outside the core is less than half that
threshold. Every distant aligned competitor therefore
has a core mismatch at least \(10^{-1157}/2\).
A strict **relative** bound
\(P_{1000}<(2-1/5000)L_c\) on the compatible constrained
core body would now suffice to exclude every distant
competitor before using (LW3) on the local basin.
These explicit analytic budgets fix the tail and degree
errors in this test. The core sign remains unproved.
[Exact-kernel numerical core pilot](THREE_CELL_EXACT_KERNEL_CORE_PILOT.md)

## Stable planar winners at sufficiently small correlation

There is \(\varepsilon>0\) such that a balanced planar
three-cell adjusted-score winner at \(0<\rho<\varepsilon\)
is the simplex if it satisfies the ordinary constrained second
variation on its compact regular interface speeds and the
regular-interface hypotheses of the global interface bounds.
The full active-plane case uses (IB2), which is available for
stationary stable partitions. In the one-dimensional case,
the unused planar coordinate gives the nonnegative first
extra-coordinate form (G1) directly by testing odd tensor
speeds, with compact cutoffs. The one-transition argument (G8)
then excludes one active dimension. It uses only the analytic
winner rule, positivity of the third mass, and that form.

The Gaussian multi-bubble theorem gives \(P_\gamma(A)\ge
P_\gamma(T)\), with \(P_\gamma(T)^2=F_3=W_1(T)\).
Consequently (IB2) gives \(S'_\rho(A)\ge F_3\). The Hermite
expansion gives uniformly \(S'_\rho(A)=W_1(A)+O(\rho)\), since
for \(0<\rho\le1/2\) the multipliers of degree \(j\ge2\)
are bounded by \(C\rho\). The sharp first-moment bound and
its quantitative alignment therefore force convergence
to the simplex orbit in Gaussian label distance along any
such sequence with \(\rho\downarrow0\). The endpoint local
winner theorem just proved excludes any sequence of
nonsimplex winners with these hypotheses.
[Interface and perimeter bound for stable stationary partitions, IB2](THREE_CELL_GLOBAL_INTERFACE_BOUNDS.md#the-same-bounds-for-ordinary-stable-stationary-partitions)
[Quantitative first-moment alignment](QUANTITATIVE_SIMPLEX_FIRST_MOMENT_STABILITY.md)

This also classifies every measurable balanced three-cell
local maximum in Gaussian label distance in any finite
dimension \(d\ge2\) for the same small correlations.
Such a local maximum wins its own linear assignment. Indeed
if a balanced competitor gave strict positive linear gain,
select the same small fraction of each directed transfer
from the upper quantiles of its linear gain. This preserves
masses and has strictly positive linear gain at arbitrarily
small distance. The quadratic Mehler term is nonnegative.
The price minimization for the bounded scores attains its
minimum in the gauge \(\min_i\beta_i=0\), since its objective
is bounded below by \(\max_i\beta_i/3\). The analytic pair
contrasts are nonconstant by Mehler injectivity. Thus the
price derivatives give the required masses and equality in
the pointwise score bound gives the winner rule almost
everywhere.

The bulk dimension reduction proof (SD1)–(SD3) then applies
to this local maximum: its exact-mass repaired translations
converge in label distance to the original partition, so
local maximality suffices in (SD1). The partition is
cylindrical off its centroid span. Project to a plane
containing that span. Planar competitors lift isometrically
in label distance, so the projected partition is a planar
local maximum. The analytic adjusted scores give locally
finite perimeter and regular two-label pieces covering the
surface measure. For this consequence use the stratification
of the finitely many analytic score inequalities as in the
proof of (G20). The codimension-one strata have two sides
with fixed winners, and the lower-dimensional strata have
zero surface measure. The polynomial length estimate in the
interface bounds gives local finiteness of the perimeter.
Exact mass-preserving variations on the regular pieces
give the ordinary stability hypothesis. The planar
classification now applies.
[Bulk repair and translation identity](GAUSSIAN_SPECTRAL_DIMENSION_REDUCTION.md)
[Analytic interface stratification](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#regular-interface-arcs-and-isolated-triple-junctions)

For positive correlations bounded away from zero, local winner
rigidity rules out stationary branches approaching \(T\)
through a positive spectral gap. It places no upper bound
on the stability of a distant stationary branch.


## Energy comparison with normal projection at all radii

For balanced ordinary planar partitions, use the same moment alignment as in
(B12), and write \(D=\gamma_2(A\ne T)\), \(L=L_\rho(A;T)\).
The following comparison applies to arbitrary balanced partitions:
\[
 \begin{array}{c|c}
  \rho & \text{sufficient bound on }D\\ \hline
  [9/10,91/100] &10^{-135}\\
  [9/10,19/20] &10^{-260}
 \end{array}
 \quad\Longrightarrow\quad
 S_\rho(T)-S_\rho(A)\ \ge\ L/200.                                \tag{LW6}
\]
It suffices for excluding local competing maximizers. It uses the stability
deficit directly. For local stationarity alone, (LW3) gives its own conclusion.

To prove (LW6), assume \(L>0\), put \(s^2=L/\rho\), and use the exact
Mehler feature in \(L^2(\gamma_2)\)
\[
 \Psi_\rho(x)=\rho^{-1/2}\bigl(M_{\sqrt\rho}(x,\cdot)-1\bigr).
\]
Its inner product is \(K_\rho(x,y)=(M_\rho(x,y)-1)/\rho\).
For a label measure, integrate this feature componentwise. On a facet,
the squared norm of the resulting vector is \(B_\rho\). For the
normalized balanced transfer \((1_A-1_T)\gamma_2/s\), it is \(Q_\rho(e)/L\).

For each ordered transfer use normal coordinate \(t\ge0\) and ray
coordinate \(z\), with \(z\ge-t/\sqrt3\) in the source sector. At depth
\(h\le10^{-4}\), retain \(t\le h,\ z\ge0\) and project to \((z,0)\).
The other regions are deep transfers \(t>h\) and junction transfers
\(t\le h,\ z<0\). Denote their respective contributions to \(L\) by
\(L_s,L_d,L_j\). The normal gap is bounded below by
\[
             U_{\rho,ij}(z,t)\ge\tfrac45\min(t,h) .
\]
For the reflected normal integral at the source point, retain the
part with normal integration variable at least \(\rho t\). On that
part the tangential Gaussian probability is at least \(1/2\), because
\(z\ge-t/\sqrt3\). The retained integral is
\(\tfrac12[\Phi(2\rho t/\sqrt{1-\rho^2})-\tfrac12]\).
At \(t\le h\), its lower bound divided by \(t\) is at least
\((\rho/\sqrt{1-\rho^2})\phi_1(2\rho h/\sqrt{1-\rho^2})>4/5\)
by the endpoint bounds. At greater \(t\) use the monotonicity of the
same displayed lower bound.

Write \(f\) for the signed projected ray density, normalized by \(s\)
and relative to Gaussian surface measure. The one-sided density estimate
and (B7), with the normal Taylor error as in (LW4), give
\[
              A_\rho(f)\le \frac{2}{1-20h}\frac{L_s}{L}.
\]
In fact the reference score divided by \(\rho\) is bounded below on the
retained strips by \((1-20h)(a_{\rho,ij}/\rho)t\), since the minimum
normalized normal derivative is \(1/2\) and the Hessian bound is 20.
Each one-sided density squared costs at most twice its first normal
moment, with the density relative to the ray measure. The square of
the difference of the two one-sided densities is at most the sum of
their squares.

Set \(\alpha=\rho/[2(1+\rho)]\). For \(0\le t\le h\),
the diagonal Mehler formula and its mixed normal derivative imply
\[
 \|\Psi_\rho(z,t)\|\le4 e^{\alpha z^2},
 \qquad
 \|\partial_t\Psi_\rho(z,t)\|\le11 e^{\alpha z^2}.
\]
For the second bound the exact squared derivative is
\(\rho^{-1}M_\rho(x,x)
 [\rho/(1-\rho^2)+(\rho t/(1+\rho))^2]\).
If \(m_{ij}(z)\) is the retained mass on a normal fiber relative
to the one-dimensional Gaussian measure, then
\(m_{ij}(z)^2\le2\phi_1(0)\int t h_{ij}(z,t)\,d\gamma_1(t)\).
Cauchy–Schwarz across the six ordered transfers and the tangential
Gaussian gives
\[
 \frac1s\sum_{ij}\int m_{ij}(z)e^{\alpha z^2}\,d\gamma_1(z)
 \le
 \sqrt{6\,2\phi_1(0)\sqrt{39}\,\tfrac54}\sqrt{L_s/L}.
\]
Here \(\int e^{2\alpha z^2}\,d\gamma_1(z)\le\sqrt{39}\).
The normal derivative and the transfer label norm \(\sqrt2\) bound the
feature error of the whole normal projection by
\(100h\sqrt{L_s/L}\). No tangential cutoff is needed.

The total junction mismatch is at most \(3s^{4/3}\). Indeed
all the junction regions with \(t\le u\) have joint Gaussian mass at most
\(u^2\), by their six triangular area bounds and the maximum Gaussian
density. The regions with \(u<t\le h\) have mass at most
\(5s^2/(4u)\). Choose \(u=s^{2/3}\). The junction feature contribution
to the normalized norm is at most \(18s^{1/3}\), since
\(|x|^2\le4h^2/3\).
For the deep transfers the mismatch mass \(D_d\) is at most \(5L_d/(4h)\).
Gaussian hypercontractivity in the form
\(\|T_{\sqrt\rho}F\|_2\le\|F\|_{1+\rho}\) yields
\[
 \frac{\|\Pi_{\ge1}T_{\sqrt\rho}e_d\|}{\sqrt L}
 \le (5/(2h))^{1/(1+b)} D^{1/(1+b)-1/2}\sqrt{L_d/L},
 \qquad b\ge \rho .
\]
Indeed each component is signed with magnitude an indicator and their
support masses sum to \(2D_d\). For the power \(p=2/(1+b)>1\), the sum
of their powers is at most \((2D_d)^p\). Use \(L\le D\) and
\((L_d/L)^{p/2}\le\sqrt{L_d/L}\). In this argument one can first
replace each \(L^{1+\rho}\) norm by its \(L^{1+b}\) bound.
[Gross, Theorem 1.1 (Nelson)](https://doi.org/10.1007/BF02392573)

The projection errors in the volume and rotation constraints are
each at most
\[
 E=(2/h+3)s+4(2/h)^{3/4}s^{1/2}+(3+12h)s^{1/3}.
\]
The volume estimate drops at most \(D_d+D_j\) on each label.
The rotation moment of the deep part is bounded by
\(2\int_{D_d}|x|d\gamma_2/s\), and
\((\mathbb E|X|^4)^{1/4}<2\) gives the middle term.
The junction has \(|x|\le2h\). The motion of retained transfers
costs at most \(2\sum\int t h_{ij}\,d\gamma_2/s\le3s\)
in the rotation moment. Each rotation test on a label has linear
coefficient of norm at most one by the moment normalization in (LW4).

Correct the volumes and rotation with the same unit-mass bumps on
\([1,2]\) as in (LW4). The total absolute bump coefficients are below
\(7E\) and their \(L^2\) change is below \(60E\). Their feature norm
cost is below \(120E\), by \(\sqrt2\,7\sup_{1\le z\le2}\|\Psi_\rho(z,0)\|<120\).
Also \(\sqrt{A_\rho(g)}\le\sqrt{A_\rho(f)}+110E\) for the corrected
speed \(g\), by \(a_{\rho,ij}/\rho\le3\). The gap (S37) gives
\(B_\rho(g)\le(1-\eta)A_\rho(g)\), with
\(\eta=17/500\) through \(b=91/100\) and \(\eta=97/5000\)
through \(b=19/20\). Thus, with
\[
 a=\sqrt{\frac{2(1-\eta)}{1-20h}}+100h,\qquad
 c=(5/(2h))^{1/(1+b)}D^{1/(1+b)-1/2},
\]
the normalized transfer norm is at most
\[
 a\sqrt{L_s/L}+c\sqrt{L_d/L}+230E+18s^{1/3}
 \ \le\ \sqrt{a^2+c^2}+230E+18s^{1/3}.
\]
This allocation uses \(L_s+L_d\le L\).
The directed scalar check uses \(h=1/12500\) for the shorter band
and \(h=1/20000\) for the longer band. The squared bounds are less
than \(2-1/200\) at the indicated entrances for \(D\).
The exact deficit is \(2L-Q_\rho(e)\), giving (LW6). If \(L=0\),
strict reference scores identify the partition.

### A smaller compact core

There is a companion to (LW5) with the same coefficients and smaller
core and degree parameters:
\[
 S_\rho(T)-S_\rho(A)
 \ \ge\ (2-\tfrac1{5000})L_c-P_N(\rho,e^c)+\tfrac{199}{100}L_t,
 \quad
 (R_c,N)=
 \begin{cases}(36,260)& b=91/100,\\(50,520)& b=19/20.
 \end{cases}                                                     \tag{LW7}
\]
For this estimate the cut at depth 1 replaces the thin cutoff \(h\).
It is applied to any subset of the transfers, with its own loss
\(L'\) measured at the target \(\rho\), using \(U_{\rho,ij}\ge\min(t,1)/10\) from the general
score margin of (PH6). This last margin holds for every
\(\rho\in[9/10,99/100]\), by the same reflected normal integral.
For a smoothing rate \(b'\) in that range define
\[
 \alpha_{b'}=\frac{b'}{2(1+b')},\qquad \beta_{b'}=\frac12-2\alpha_{b'},
 \qquad
 K_{b'}=\frac{2e^{2\alpha_{b'}}}{1-(b')^2}\,
         \frac{120\phi_1(0)}{\sqrt{1-4\alpha_{b'}}}.
\]
For any such subset with signed transfer \(e'\), its centered interaction
satisfies \(\widetilde Q_{b'}(e')\le (K_{b'}+20)L'\).
To see this, for \(t\le1\) use the diagonal norm of the centered feature
\(M_{\sqrt{b'}}(x,\cdot)-1\), the factor \(e^{\alpha_{b'}}\)
from the normal coordinate, and the same squared density estimate
and weighted Cauchy–Schwarz across six transfers. This costs \(K_{b'}\)
times their own loss. For \(t>1\), each label support mass \(m_i\)
is at most one, so \(\sum_i m_i^{2/(1+b')}\le\sum_i m_i\),
which is at most 20 times the loss of the deep part.
Combine the two feature norms by Cauchy–Schwarz with the two
loss shares, as in (LW6).

For the portion exterior to \(B_R\), the shallow transfers have
\(|z|>\sqrt{R^2-1}\), which multiplies the weighted tangent mass
by \(\operatorname{erfc}(\sqrt{\beta_b(R^2-1)})\).
The deep transfers have \(m_i\le e^{-R^2/2}\), improving their
hypercontractive bound by \(e^{-\beta_b R^2}\).
Thus for \(\rho\le b\) the exterior interaction is at most \(k_b L_t\),
where
\[
 k_b=K_b\operatorname{erfc}(\sqrt{\beta_b(R^2-1)})
                 +20e^{-\beta_bR^2}.
\]
Positivity of the centered kernel bounds the mixed contribution
by \(10^{-4}L_c+10^4(K_b+20)k_bL_t\).
The tail above \(N\) costs at most
\((K_{99/100}+20)(b/(99/100))^{N+1}L_c\), by comparison of
the Hermite multipliers at the two rates. For each stated pair
\((R_c,N)\) the directed check bounds the last coefficient by
\(10^{-4}\) and \((1+10^4(K_b+20))k_b\) by \(1/100\).
This proves (LW7). At each corresponding entrance in (LW6), the
Gaussian mass outside the core is less than half the entrance
threshold, so a distant partition has core mismatch at least that
half. The score loss and the joint assignments retain their (B17)
definitions. A strict comparison on that remaining moment body
is still needed.

[Exact-kernel scalar checks for (LW6)–(LW7)](check_three_cell_projection_energy_basin.py)


## A smaller feature space for the compact core

The core error in (LW7) can be retained using fewer Gaussian features.
All low Hermite degrees are used, while the additional high-degree
features are concentrated along the three supporting lines of the
reference simplex. The construction is an orthogonal projection of
the original Mehler feature, so the resulting quadratic test uses
the same assignment for all three labels.

At correlation \(r\), write \(F_r(x)=M_{\sqrt r}(x,\cdot)\) as an
\(L^2(\gamma_2)\) vector. Its univariate version is \(F_r^1\).
Let \(h_j\) be the probabilists' Hermite polynomials divided by
\(\sqrt{j!}\). Put \(\sigma_r^2=(1-r)/(1+r)\) and
\[
 v_{\ell,r}(y)=(1-r^2)^{1/4}F_r^1(0)(y)h_\ell(y/\sigma_r).
\]
The square of \(F_r^1(0)\) times standard Gaussian measure is
\((1-r^2)^{-1/2}\gamma_{\sigma_r}\), proving orthonormality of
these vectors. Completing the square in the Mehler density and
using the Hermite generating function gives
\[
 F_r^1(t)
 = (1-r^2)^{-1/4}e^{-r^2t^2/[2(1-r^2)]}
       \sum_{\ell\ge0}\frac{(\sqrt{r/(1-r^2)}\,t)^\ell}
                           {\sqrt{\ell!}}v_{\ell,r}.
 \tag{LW8}
\]
Thus near any one ray the normal feature lies close to a space of
small dimension. The Gaussian Hermite and Taylor expansions used
here also underlie the fast Gauss transform. The relative loss
estimate below comes from the simplex score margin.
[Greengard–Strain, §2](https://doi.org/10.1137/0912004)

Include all planar Hermites of total degree at most \(N_0\) in
a space \(V_r\). In the tangent and normal coordinates of every
reference supporting line, also include
\[
             h_j(y_{\rm tan})v_{\ell,r}(y_{\rm nor}),
                    \qquad 0\le j\le J,\quad 0\le\ell\le K .
\]
The resulting scalar space has dimension
\((N_0+1)(N_0+2)/2+3(J+1)(K+1)\).
For independence, a linear relation has a polynomial term and three
polynomial terms multiplied by different nonconstant Gaussian factors
in the three normal coordinates. Restrict to a generic ray along
which the three squared normal projections are positive and distinct.
Exponential decay then separates all four polynomial terms along
that ray, starting with the term of slowest decay. Their restrictions
vanish along every such ray, and hence each polynomial is identically
zero. Within each family the polynomials are independent by their
degrees in the two coordinates.

Let \(P\) denote the orthogonal projection onto \(V_r\).
For \(e^c_i=(1_{A_i}-1_{T_i})1_{B_{R_c}}\), set
\[
     \mathcal Q_{V_r}(e^c)=\sum_i
             \left\|P\int e_i^c(x)[F_r(x)-1]\,d\gamma_2(x)\right\|^2.
\]
The constant belongs to \(V_r\), and the complete unprojected feature
norm equals the centered quadratic interaction
\(\widetilde Q_r(e^c)\). The remainder is the squared feature norm
in \(V_r^\perp\).

To control that remainder relatively, let \(h>0\) and partition the
transfer points by their distance \(t\) from the interface line of
their ordered label pair. At a point of the source sector with inward
normal distance \(t\ge0\), the reflected gap estimate in (LW6) gives
\[
    U_{r,ij}(x)\ge c_h\min(t/h,1),\qquad
    c_h=\tfrac12\big[\Phi(2(9/10)h/\sqrt{1-(9/10)^2})-\tfrac12\big]
\]
for \(r\ge9/10\). This follows by concavity of \(\Phi\) on the positive
half-line and monotonicity of \(r/\sqrt{1-r^2}\).
Let \(L_s,L_d\) denote the core score losses where \(t\le h\) and
\(t>h\). On the latter set the squared \(L^2\) norm of the transfer is
at most \(2L_d/c_h\), so the missed interaction of that part is at
most \(2r^{N_0+1}L_d/c_h\). This uses the ordinary Hermites already
included in \(V_r\).

On \(t\le h\) use the additional features in the same pair frame.
The planar Mehler feature factors into the two univariate features.
With \(r\le b\), define
\[
 \begin{split}
 \lambda_b&=\frac{bh^2}{1-b^2},\\
 U_b&=\frac{\exp\!\left(bh^2/(1+b)\right)}{\sqrt{1-b^2}},\\
 E_b&=\frac{\lambda_b^{K+1}}
    {(K+1)!\sqrt{1-b^2}\left(1-\lambda_b/(K+2)\right)},\qquad
 I_b=\frac{U_b b^{J+1}+E_b}{1-b},
 \end{split}
\]
where \(\lambda_b<K+2\).
The full squared normal feature norm is at most \(U_b\);
(LW8) bounds the normal residual by \(E_b\), using the ratio
of consecutive squared coefficients. A pointwise bound on the
squared missing product feature is thus
\[
       U_b\sum_{j>J}r^j h_j(z)^2
                  + E_b\sum_{j\ge0}r^j h_j(z)^2
\]
in the tangent coordinate \(z\). Its Gaussian tangent integral
is at most \(I_b\). It bounds the squared \(V_r^\perp\) projection
because the pair's rectangular feature span is contained in \(V_r\).

As in (LW6), the square of the mass in a normal fiber costs
at most \(2\phi(0)\) times its first moment. The latter is
bounded by \(h/c_h\) times the score loss of that fiber.
Cauchy–Schwarz in the tangent integral and over the six ordered
transfers, with squared label norm two, gives a shallow feature
error at most \((24\phi(0)h I_b/c_h)L_s\) in squared norm.
Combining shallow and deep errors by Cauchy–Schwarz with the two
loss shares yields
\[
    \widetilde Q_r(e^c)-\mathcal Q_{V_r}(e^c)
     \le \frac{24\phi(0)h I_b+2b^{N_0+1}}{c_h}\,L_c .
 \tag{LW9}
\]
This bound applies even when the core has nonzero label mass error.

The directed parameters below give a coefficient less than \(10^{-4}\)
in (LW9). With the same core radii and exterior control as (LW7) one has
\[
 S_r(T)-S_r(A)
 \ge (2-1/5000)L_c-\mathcal Q_{V_r}(e^c)+\tfrac{199}{100}L_t .
 \tag{LW10}
\]

| Upper rate \(b\) | \(h\) | \(N_0\) | \(J\) | \(K\) | Scalar feature count |
|---:|---:|---:|---:|---:|---:|
| \(91/100\) | \(3/25\) | 133 | 185 | 4 | 11,835 |
| \(19/20\) | \(3/20\) | 240 | 358 | 6 | 36,700 |

For example, the longer band formerly used total degree 520,
which requires 135,981 scalar features including the constant.
The new quadratic objective is defined by a positive definite Gram
matrix of the listed basis. Each Gram entry is a polynomial moment
under a tilted centered Gaussian with explicit covariance. The core
linear feature scores themselves are the coefficients in (LW8)
times the tangent Hermite scores, or the ordinary Mehler eigenfunction
scores for the first part of the basis. Thus one can keep the
same joint core assignments and the same exact score loss in the
finite test. The sign of this compressed distant comparison remains
an open step.

### Separate the costs of deep and shallow transfers

The same feature construction can charge two different error budgets
to the two losses. Write \(k_s=24\phi(0)h I_b/c_h\) and
\(k_d=2b^{N_0+1}/c_h\). The proof gives the missed feature
norm bound \(\sqrt{k_s L_s}+\sqrt{k_d L_d}\).
For any \(\epsilon_s,\epsilon_d>0\) such that
\(k_s/\epsilon_s+k_d/\epsilon_d\le1\), weighted Cauchy–Schwarz
bounds its square by \(\epsilon_s L_s+\epsilon_d L_d\).
Taking \(\epsilon_s=10^{-4}\), \(\epsilon_d=1/10\) gives
\[
  S_r(T)-S_r(A)
  \ge (2-1/5000)L_s+(19/10-10^{-4})L_d
              -\mathcal Q_{V_r}(e^c)+\tfrac{199}{100}L_t .
 \tag{LW11}
\]
The following parameters use \(h=3/25\) on both bands.

| Upper rate \(b\) | \(N_0\) | \(J\) | \(K\) | Scalar feature count |
|---:|---:|---:|---:|---:|
| \(91/100\) | 60 | 180 | 4 | 4,606 |
| \(19/20\) | 110 | 355 | 5 | 12,624 |

Both residual arguments also hold over the full plane with the
untruncated transfer \(e\), using its total shallow and deep losses.
Then no exterior or mixed charge is needed. This gives
\(S_r(T)-S_r(A)\ge (2-\epsilon_s)L_s+(2-\epsilon_d)L_d-
\mathcal Q_{V_r}(e)\) under the two loss budgets. In particular
the loss in the ratio test is a single explicit linear functional
of the joint transfers.

[Directed feature counts and omitted interaction](check_three_cell_tensor_core.py)

## A finite joint assignment test with a logarithmic price grid

Let \(T\) be the fixed planar three-sector simplex and \(B_*\) its
centroid matrix, with rows indexed by labels. For a balanced partition
\(f\), let \(B(f)\) be its centroid matrix. We work in the exact polar
gauge
\[
B_*^{\mathsf T}B(f)=B(f)^{\mathsf T}B_*\succeq0.
\tag{NS1}
\]
Every balanced partition has such an alignment (use an orthogonal
polar decomposition of the cross-centroid matrix). Conversely the gauge
is sufficient for \(B_*\) to be a closest centroid orbit point, by
maximizing the trace against orthogonal matrices. Closest alignment need
not be unique. A vanishing skew component alone would retain rotations
by \(\pi\) and invalidate a strict global comparison relative to \(T\).

For an interval \([a,b]\subset[9/10,19/20]\), use the full-plane
projected Mehler space \(V_b\) of (LW11), at the upper endpoint \(b\).
Use the short-band basis when \(b\le91/100\). Denote by \(v(f)\) the
joint label feature of \(f-1_T\) after orthogonal projection,
so \(P(f)=\|v(f)\|^2=\mathcal Q_{V_b}(f-1_T)\). All features, including
the centered score loss, are computed from the same assignment.
Use the adjusted loss
\[
J(f)=(1-1/20000)L_{a,s}(f)+(19/20)L_{a,d}(f),
\tag{NS2}
\]
with \(s,d\) the split at the corresponding depth in (LW11).
The (LW9) proof bounds the shallow and deep residuals at feature rate
\(b\) using only the uniform lower bound
\(U_{a,ij}\ge c_h\min(t/h,1)\) on the loss rates. Thus it applies
unchanged with target-loss rates measured at \(a\), even though the
feature rate is \(b\). In particular, for \(a\le r\le b\),
\[
Q_r(f-1_T)\le Q_b(f-1_T)
 \le P(f)+10^{-4}L_{a,s}(f)+(1/10)L_{a,d}(f).
\]
Since \(L_r\ge L_a\) by (CT3), this proves
\[
S_r(T)-S_r(f)\ge 2J(f)-P(f).
\tag{NS3}
\]

For unit \(z\) in the joint feature Hilbert space and \(\lambda>0\),
define the support
\[
F_z(\lambda)=\sup_{f\text{ balanced and satisfying (NS1)}}
    [\langle z,v(f)\rangle-\lambda J(f)].
\tag{NS4}
\]
This is a linear assignment optimization. It is unchanged by allowing
fractional assignments \(f(x)\in\Delta_3\). To see this, fix the values
of the finitely many linear features involved in \(P,J\), balance, and
the entire cross-centroid matrix. The resulting weakly compact convex
subset of \(L^2(\gamma_2)^3\) has an extreme point. Any nonordinary
extreme point would admit a positive measure set on which two selected
label coordinates are bounded below by the same positive constant.
Choose more disjoint positive-measure subsets of that set than
constraints. The finite homogeneous linear system for the features of
a signed transfer between those two labels admits a nonzero solution
constant on each subset. Multiply this solution by a sufficiently
small factor. The resulting perturbation is feasible with either
sign, preserves every fixed feature and contradicts extremality.
Thus an ordinary partition reproduces the fractional feature values.
In particular, no convex relaxation of (NS1) is required.
For example, upper bounds on (NS4) may use mass multipliers and a
matrix multiplier for the skew equality and PSD constraint in (NS1),
followed by integration of a pointwise maximum of three prices.
Any such valid upper bound suffices without dual attainment.

For \(f\ne 1_T\) the loss \(J>0\), by the strict simplex score gap in
each open sector. The assignment \(1_T\) contributes zero to (NS4).
Then
\[
\sup_{f\ne1_T}\frac{P(f)}{J(f)}
  =4\sup_{\|z\|=1,\ \lambda>0}\lambda F_z(\lambda).
\tag{NS5}
\]
For a fixed \(f\) with \(v\ne0\), use \(z=v/\|v\|\). The parabola
\(\lambda\langle z,v\rangle-\lambda^2J\) has maximum
\(P/(4J)\) at \(\lambda_*=\|v\|/(2J)\). For arbitrary \(z\), this
parabola is bounded above by \(P/(4J)\) by Cauchy–Schwarz. This
proves (NS5), including \(v=0\).

### The local part removes the far end of the price grid

The six normal strips of depth \(u\le1\) have joint mass at most
\(6\phi(0)u\), so use \(u=D/(12\phi(0))\le1\) for the Gaussian
mismatch \(D\le1\). At least \(D/2\) must then have depth
\(\ge u\), with score loss at least \(u/10\) per unit mass by (LW7).
Consequently \(L_a\ge D^2/(240\phi(0))\) and \(J>D^2/102\) if
\(D>0\). For any slab \(b-a\le10^{-5}\),
\((L_b/L_a)\le C=\exp(15\cdot10^{-5})\), by integrating (CT3).
The same bound compares the two losses separately for any fixed
depth split and thus holds for the weighted loss in (NS2).
The global centered interaction estimate used in (LW7) gives
\(P\le (K_b+20)L_b\le C(K_b+20)J/(19/20)\).

For \(\lambda\le1/10\) one has \(4\lambda F_z(\lambda)
 \le4\lambda\sqrt 2<1.996\), since \(v\) has norm at most
\(\|f-1_T\|_2\le\sqrt2\). For large \(\lambda\), any positive support
contribution requires
\(J<C(K_b+20)/[(19/20)\lambda^2]\). This forces
\(D<d_0\) for \(\lambda\ge\lambda_{\rm hi}\) according to
\[
 \begin{array}{c|c|c}
  b&d_0&\lambda_{\rm hi}\\\hline
  b\le91/100&10^{-135}&10^{138}\\
  b\le19/20&10^{-260}&10^{264}
 \end{array}.
\]
For this step use the corresponding upper endpoint rate in \(K_b\).
The \(D\)-entrance can therefore be used without explicitly removing
the local neighborhood from the support optimization.

At these entrances the same LW6 proof bounds the projected quadratic
ratio relative to the weighted loss. In (LW6), let \(h_0\) be its
normal depth, and use its \(a_{\rm LW},c_{\rm LW},E,s_0\) on the
given compact band. Since \(h_0\) is smaller than the shallow cutoff
in (LW11), the weighted loss at rate \(b\) is at least
\((1-1/20000)L_{b,s}^{\rm LW6}+(19/20)L_{b,d}^{\rm LW6}\). The
junction part contributes at least \(19/20\) of its unweighted cost
as well. Weighted Cauchy–Schwarz in the final LW6 norm estimate gives
\[
\frac{\sqrt{Q_b}}{\sqrt{J_b}}
\le
\sqrt{\frac{a_{\rm LW}^2}{1-1/20000}+
      \frac{c_{\rm LW}^2}{19/20}}
 +\frac{230E+18s_0^{1/3}}{\sqrt{19/20}},
\tag{NS6}
\]
where \(J_b\) denotes the weighted loss (NS2) at rate \(b\).
The squared scalar bounds at \(D=d_0\) are less than \(1.980833\)
and \(1.992263\) on the short and long bands. Multiply by \(C\)
to bound \(P/J\) when the score and feature rates use opposite endpoints.
These bounds remain less than \(1.996\). Equation (NS5) applied
pointwise therefore handles \(4\lambda F_z(\lambda)<1.996\) for
\(\lambda\ge\lambda_{\rm hi}\).

### Sampling the middle price range

Use the positive prices
\(\lambda_j=(1/10)(53/50)^j\), terminating at the first one
\(\ge\lambda_{\rm hi}\). There are at most \(5500\) or \(10480\)
intervals for the respective bands. This count grows only logarithmically
in the inverse entrance. For any parabola above, normalize its
peak value to one. Its value sampled at \(\lambda\) is
\[
1-(\lambda/\lambda_*-1)^2 .
\]
When \(\lambda_*\) lies between two adjacent prices, at least one of
the endpoints loses at most \((3/103)^2\); the worst peak is the
arithmetic midpoint of the two prices. For peaks outside the listed
prices we use the automatic estimates above.

Use in addition any unit-sphere net with Euclidean chord radius
\(3/100\) in the joint projected feature space. The nearest point
to \(z_*=v/\|v\|\) satisfies
\(\langle z,v\rangle\ge(1-(3/100)^2/2)\|v\|\).
For this new direction use its own optimum price rather than
reusing the price for \(z_*\), so the squared angular loss and the
price loss apply multiplicatively. The combination proves the
following fully finite sufficient test: if the assignment support
in (NS4) satisfies \(4\lambda_j F_z(\lambda_j)\le1.996\) for
every listed price and every net direction, then
\[
 P/J\le \frac{1.996}
  {(1-(3/103)^2)(1-(3/100)^2/2)^2}<1.999494.
\tag{NS7}
\]
By (NS3) this would give global strict comparison for every
\(r\in[a,b]\) and uniqueness up to the simplex orbit.

[Directed scalar bounds for the support test](check_three_cell_normalized_assignment_support.py)

The support test itself has not been certified. The dimension of the directional cover is the main obstruction.
A complete practical proof needs a way to bound many directions
together. The loss and interaction are computed from the same three-label assignment.

### Exact price dual

For a fixed direction and price in (NS4), write \(\ell(f)\) for its
affine payoff, \(h(f)=0\) for the two balance equations and the
skew-centroid equation, and \(M(f)\) for the symmetric cross-centroid
matrix. Then
\[
F_z(\lambda)=\inf_{\xi,\ \Gamma\succeq0}
 \sup_{f(x)\in\Delta_3}
       [\ell(f)+\xi\cdot h(f)+\langle\Gamma,M(f)\rangle].
\tag{NS8}
\]
The inner supremum is the pointwise maximum of three prices
integrated against the Gaussian measure, plus the fixed offset
in the affine payoff. The sign of the PSD term is positive for
an upper bound on the constrained maximization.

For completeness, finite-dimensional supporting hyperplanes give
duality here. Define \(V(u,W)\) as the maximum of \(\ell(f)\) under
\(h(f)=u,\ M(f)\succeq W\), taking minus infinity if infeasible.
This finite-dimensional value is concave, is finite near \((0,0)\),
and admits a supergradient there. To see the interior claim,
\((1-\tau)(1/3,1/3,1/3)+\tau1_T\) for \(0<\tau<1\) has all three
coordinates uniformly bounded away from zero and a positive
definite cross-centroid matrix. The image of bounded zero-sum
perturbations spans all equality coordinates (or restrict to the
linear equality image). Finitely many such perturbations therefore
give all small \(u\) while retaining strict positive definiteness.
All sufficiently small \(W\) are feasible. The function \(V\)
decreases in \(W\) in the PSD order and remains feasible at every
negative semidefinite \(W\), starting from \(u=0\). This forces the
matrix component \(G\) of any supergradient at \((0,0)\) to satisfy
\(G\preceq0\) (use \(V(0,-W)\ge V(0,0)\) for \(W\succeq0\)).
For any fractional \(f\), compare its payoff to
\(V(h(f),M(f))\) and use the supergradient inequality.
Its negative components give the \(\xi,\Gamma\) in (NS8), attaining
the dual upper bound. The same dual applies to ordinary competitors
by the finite-feature purification above.

### Small floating-point support-ascent pilot

A two-annulus, six-angle polar discretization gives 34,650
ordinary balanced panel colorings and 727 nonreference colorings
in the polar gauge (tested at \(10^{-13}\) tolerance). The pilot uses integrated panel-kernel quadrature and unweighted loss \(L\) on ordinary panel colorings. The largest
enumerated \(Q/L\) is \(1.7681490561\) at \(r=0.90\) and
\(1.8399719858\) at \(r=0.95\). The optimizing prices are
\(0.8478382769\) and \(0.7995462783\). These are grid values
only.

The coordinate-ascent scheme alternates (NS4) over the
enumerated colorings with \(z=v/\|v\|\) and
\(\lambda=\|v\|/(2L)\), each chosen exactly from the current
coloring. It reached the grid optimum in only one of 64
seeded starts at either rate, with 55 and 56 distinct
terminal objective values. Even this grid presents many fixed points for support ascent. Reproduce in
canonical WSL with the following command.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python research/plurality-stability/three_cell_normalized_assignment_pilot.py

The enumeration does not prove a continuous kernel inequality.


### An explicit anisotropic support norm

The directional net need not be measured in the ambient Euclidean
norm. A direct operator bound gives a valid anisotropic metric.
Let \(Z=(Z_i)_{i=1}^3\) be a centered joint feature direction
(\(\sum_i Z_i=0,\ \langle Z_i,1\rangle=0\)); put
\(Z_{ij}=Z_j-Z_i\). Take the same depth \(h\) as in the
feature construction, set \(\mu=b h^2/(1-b^2)\), and let
\(H_{j\ell}^{ij}\) denote the LW8 product feature in the
\((i,j)\) pair frame with rate \(b\). For any \(\zeta\in(0,1)\)
define the positive quadratic form
\[
\begin{aligned}
W_s(Z)
&=\frac{2\phi(0)h}{c_h}
 \frac{\exp(\mu/\zeta)}{\sqrt{1-b^2}}
 \sum_{i\ne j}\sum_{j'\ge0,\ \ell\ge0}
 b^{j'}\zeta^\ell
   |\langle Z_{ij},H^{ij}_{j'\ell}\rangle|^2,\\
W_d(Z)&=\frac{2}{c_h}\sum_i\|T_{\sqrt b} Z_i\|_2^2,\qquad
W(Z)=\frac{W_s(Z)}{1-1/20000}+\frac{W_d(Z)}{19/20}.
\end{aligned}
\tag{NS9}
\]
These can be restricted to the feature space in (NS4); all entries
of a finite truncation are Gaussian polynomial moments.

To verify this bound, split the transfer support at depth \(h\).
For a shallow ordered transfer in ray coordinate \(z\), with normal
fiber mass \(m(z)\), the absolute directional payoff is at most
\(m(z)\sup_{0\le t\le h}|\langle Z_{ij},F_b(z,t)\rangle|\).
The fiber estimate in (LW9) gives
\(m(z)^2\le2\phi(0)h/c_h\) times the loss of that fiber.
In the series of (LW8), apply Cauchy–Schwarz with weights
\(\zeta^\ell\) to the normal components. The numerical factor
\(\sum_\ell (\mu/\zeta)^\ell/\ell!=\exp(\mu/\zeta)\) is uniform
over the strip and the prefactor \(e^{-b^2t^2/[2(1-b^2)]}\le1\).
Integrating in \(z\) uses orthogonality of tangential Hermites.
Cauchy–Schwarz over the six ordered transfers proves
\(|\langle Z,v_s\rangle|^2\le W_s(Z)L_{a,s}\).
For the deep transfers,
\(\|e_d\|_2^2\le2L_{a,d}/c_h\), and move the Mehler convolution
onto \(Z\) by self-adjointness, giving
\(|\langle Z,v_d\rangle|^2\le W_d(Z)L_{a,d}\).
The two loss weights then give
\[
 |\langle Z,v(f)\rangle|^2\le W(Z)J(f).
\tag{NS10}
\]
This holds for the full smoothed transfer paired with \(Z\), and hence
for the projected transfer when \(Z\) is in the projection space.
The normalized feature support
\(h(Z)=\sup_{f:J(f)>0}\langle Z,v(f)\rangle/\sqrt{J(f)}\)
therefore satisfies
\(|h(Z)-h(Z')|\le\sqrt{W(Z-Z')}\). For a finite certificate,
one can use a direction net in this metric, or project a direction
onto a coarse set and charge its complement with the corresponding
eigenvalue of \(W\). This estimate alone does not produce a practical
direction count; a useful application would need much sharper
directional information on the surviving score assignments.

### An explicit anisotropic support norm

The directional net need not be measured in the ambient Euclidean
norm. A direct operator bound gives a valid anisotropic metric.
Let \(Z=(Z_i)_{i=1}^3\) be a centered joint feature direction
(\(\sum_i Z_i=0,\ \langle Z_i,1\rangle=0\)); put
\(Z_{ij}=Z_j-Z_i\). Take the same depth \(h\) as in the
feature construction, set \(\mu=b h^2/(1-b^2)\), and let
\(H_{j\ell}^{ij}\) denote the LW8 product feature in the
\((i,j)\) pair frame with rate \(b\). For any \(\zeta\in(0,1)\)
define the positive quadratic form
\[
\begin{aligned}
W_s(Z)
&=\frac{2\phi(0)h}{c_h}
 \frac{\exp(\mu/\zeta)}{\sqrt{1-b^2}}
 \sum_{i\ne j}\sum_{j'\ge0,\ \ell\ge0}
 b^{j'}\zeta^\ell
   |\langle Z_{ij},H^{ij}_{j'\ell}\rangle|^2,\\
W_d(Z)&=\frac{2}{c_h}\sum_i\|T_{\sqrt b} Z_i\|_2^2,\qquad
W(Z)=\frac{W_s(Z)}{1-1/20000}+\frac{W_d(Z)}{19/20}.
\end{aligned}
\tag{NS9}
\]
These can be restricted to the feature space in (NS4); all entries
of a finite truncation are Gaussian polynomial moments.

To verify this bound, split the transfer support at depth \(h\).
For a shallow ordered transfer in ray coordinate \(z\), with normal
fiber mass \(m(z)\), the absolute directional payoff is at most
\(m(z)\sup_{0\le t\le h}|\langle Z_{ij},F_b(z,t)\rangle|\).
The fiber estimate in (LW9) gives
\(m(z)^2\le2\phi(0)h/c_h\) times the loss of that fiber.
In the series of (LW8), apply Cauchy–Schwarz with weights
\(\zeta^\ell\) to the normal components. The numerical factor
\(\sum_\ell (\mu/\zeta)^\ell/\ell!=\exp(\mu/\zeta)\) is uniform
over the strip and the prefactor \(e^{-b^2t^2/[2(1-b^2)]}\le1\).
Integrating in \(z\) uses orthogonality of tangential Hermites.
Cauchy–Schwarz over the six ordered transfers proves
\(|\langle Z,v_s\rangle|^2\le W_s(Z)L_{a,s}\).
For the deep transfers,
\(\|e_d\|_2^2\le2L_{a,d}/c_h\), and move the Mehler convolution
onto \(Z\) by self-adjointness, giving
\(|\langle Z,v_d\rangle|^2\le W_d(Z)L_{a,d}\).
The two loss weights then give
\[
 |\langle Z,v(f)\rangle|^2\le W(Z)J(f).
\tag{NS10}
\]
This holds for the full smoothed transfer paired with \(Z\), and hence
for the projected transfer when \(Z\) is in the projection space.
The normalized feature support
\(h(Z)=\sup_{f:J(f)>0}\langle Z,v(f)\rangle/\sqrt{J(f)}\)
therefore satisfies
\(|h(Z)-h(Z')|\le\sqrt{W(Z-Z')}\). For a finite certificate,
one can use a direction net in this metric, or project a direction
onto a coarse set and charge its complement with the corresponding
eigenvalue of \(W\). A practical count still requires tighter directional bounds on the surviving score assignments.


The double series per frame in (NS9) also has a closed-form kernel.
Its tangential factor is \(M_b(y_{\mathrm{tan}},y'_{\mathrm{tan}})\).
The normal factor is
\[
  v_{0,b}(y_{\mathrm{nor}})v_{0,b}(y'_{\mathrm{nor}})
  M_\zeta(y_{\mathrm{nor}}/\sigma_b,y'_{\mathrm{nor}}/\sigma_b).
\]
This follows by summing the products of orthonormal Hermites with
geometric weights. Pairing this kernel with basis elements gives
polynomial moments of a centered tilted Gaussian, so no truncation
of the series is needed to form the finite matrix of \(W_s\).

### Ordinary and unique score assignments at each support price

Each support in (NS4) with \(\lambda>0\) has a unique balanced
polar-gauged maximizing partition, up to null sets. In particular
the directional and price derivatives of the support exist,
including when its value is zero.

To prove this claim, use a minimizing price in (NS8). On each region
with fixed reference sector \(k\) and fixed shallow/deep choices for
both alternatives, the three assignment prices are real analytic in
\(x\). The region boundaries, being portions of finitely many
straight lines, have measure zero. A difference of two prices
\(i,j\) within this region extends to a real analytic function on
the whole plane. Its feature term, including all centroid and
balance prices, is a polynomial plus polynomials tapered by
strictly decaying Gaussians in the three reference normal
coordinates. To check this for the nonpolynomial LW features,
\(T_{\sqrt b}v_{\ell,b}(t)\) is the corresponding coefficient in
(LW8). The other terms use ordinary Hermites. Its loss term is a
linear combination \(-\lambda\sum_l d_l T_a1_{T_l}\) with
nonzero label coefficient vector \(d\) summing to zero.
Indeed the costs of assigning the two labels differ by
\(\omega_i(T_a1_{T_k}-T_a1_{T_i})
 -\omega_j(T_a1_{T_k}-T_a1_{T_j})\), where each
\(\omega_l\) is \(1-1/20000\) or \(19/20\)
and the cost of the source label is zero.
If the price difference were identically zero, use generic
rays avoiding the three supports. Each tapered term decays.
The boundedness of the simplex scores forces the polynomial part
to be constant, since a nonconstant polynomial grows on an open
set of generic directions. Along generic rays in sector \(T_l\)
the loss combination has limit \(-\lambda d_l\), which is not the
same for all \(l\). This contradicts the constant term.
Thus the analytic difference is nonzero and its zero set has
zero planar measure. This applies to every piece and pair.
By (NS8), every maximizing assignment must attain the price-wise
upper bound almost everywhere, and consequently equals its unique
winning label almost everywhere.

Finite-dimensional compactness of the joint feasible moments now
gives
\(\partial_z F_z(\lambda)=v(f_{z,\lambda})\) and
\(\partial_\lambda F_z(\lambda)=-J(f_{z,\lambda})\).
For a direct proof use the upper and lower first differences
from their respective optimizing assignments; compactness and
uniqueness imply that the optimizing moment vector is continuous.
At any positive maximum of \(\lambda F_z(\lambda)\) over
the unit sphere and the open price range, its optimizer must
satisfy
\[
  z=\frac{v(f_{z,\lambda})}{\|v(f_{z,\lambda})\|},
  \qquad
  \lambda=\frac{\|v(f_{z,\lambda})\|}{2J(f_{z,\lambda})}.
\tag{NS11}
\]
Equivalently, maximizing ratios above the automatic end-range
bounds must be ordinary moment fixed points of unique weighted
score winner assignments. This is a necessary stationarity
reduction, with no numerical search claim. The grid experiment
above illustrates why solving a few of these equations by
iteration cannot replace a complete certificate.

## A joint smoothed-score penalty for actual winners

Use a slab \([a,b]\), the segmented projection in (LW11), and the
same transfers and loss terms as in (NS2). Let \(f=1_A\),
\(e=f-1_T\), and set \(v=P_{V_b}T_{\sqrt b}e\) componentwise.
The constant component of \(e\) vanishes by balance. At rate
\(r\in[a,b]\), write the exact scores as \(U_i+R_i\), where
\[
 U_i=T_r1_{T_i}+T_{r/\sqrt b}v_i,\qquad
 R_i=T_{r/\sqrt b}(I-P_{V_b})T_{\sqrt b}e_i.
\]
The two rates multiply to \(r\). The missed feature is orthogonal
to every Hermite through \(N_0\). Smoothing once more therefore gives
\[
 \sum_i\|R_i\|_2^2\le
 (r^2/b)^{N_0+1}\left(10^{-4}L_{a,s}+\tfrac1{10}L_{a,d}\right).
 \tag{NS12}
\]
This bound uses the rate-\(a\) loss through the uniform normal score
floor, as in (NS3). The factor \((r^2/b)^{N_0+1}\) is less than
\(0.0034\) on both stated bands.

In the centered label plane let \(K_i=\{y:y_i\ge y_j\ \forall j\}\).
If \(f\) is an actual adjusted-score winner at rate \(r\), there
are centered prices \(\beta\) with \(|\beta_i-\beta_j|\le1\).
The price bound follows from the positive mass of every label
and the fact that the unadjusted scores lie in \([0,1]\).
At every point of \(A_i\), the exact centered adjusted score
is in \(K_i\). Hence for some such \(\beta\),
\[
 \sum_i\int_{A_i}\operatorname{dist}^2\left(
       U(x)-\tfrac13\mathbf 1-\beta,\ K_i\right)d\gamma_2(x)
 \le (r^2/b)^{N_0+1}\left(10^{-4}L_{a,s}+\tfrac1{10}L_{a,d}\right).
 \tag{NS13}
\]
This uses a single residual vector for all score comparisons. For a
centered vector \(y\) order the other two labels so that \(y_j\ge y_k\).
The squared distance is zero when \(y_i\ge y_j\). If \(y_i<y_j\)
and \((y_i+y_j)/2\ge y_k\), it is \((y_i-y_j)^2/2\), by averaging the
first two coordinates. In the remaining case the projection pools
all three coordinates and the squared distance is \(|y|^2\).
Indeed the first case satisfies the inequalities already, and after
a violation, average the offending pair at the orthogonal projection
onto its face. Pooling \(i,k\) alone would still leave the larger \(j\)
above \(i\). If the third inequality fails after pooling \(i,j\), the
projection is on the intersection of both active faces.

For fixed \(v,\beta\), the integrand in (NS13) is one more linear
assignment probe with one value for each possible label. The
square root of its integral changes by at most
\(\big(\sum_i\|\Delta v_i\|_2^2+|\Delta\beta|^2\big)^{1/2}\)
when \(v,\beta\) change and \(f,r\) are fixed. The distance function
is 1-Lipschitz. Apply the triangle inequality in \(L^2\), then use
the contraction of \(T_{r/\sqrt b}\) and the orthogonality of the
centered feature differences to constant prices. This provides a
direct correction for an approximate head and price when applying
(NS13) in a joint assignment test.

The coarse grid in the support pilot permits an additional control
using integrated exact scores. For each oriented label pair, retain
a panel of source label \(i\) with the largest mean excess of
the score of \(j\) over that of \(i\). For any directed cycle of
length \(c\), let \(C\) be the sum of those excesses. The sum is
independent of the price because the price differences cancel.
The chosen panels have distinct source labels and their common
mass is \(p=1/12\). The penalty is at least \(p(C_+)^2/(2c)\).
On each panel use the distance to the single halfspace for
that pair, then Jensen and Cauchy–Schwarz. This is a joint
price restriction on all assignments, even when testing only
a few panel mean scores. At \(r=0.90\) the numerical test detects
positive cycle bounds in 51 of the 727 aligned colorings. At \(r=0.95\)
it detects none. The highest-ratio coloring at each rate survives
this panel-mean screen.

A second numerical check uses 25 interior score probes per panel,
including points near both radial and angular edges. It uses the
same cycle cancellation with Gaussian conditional probabilities
at the probe coordinates. At each rate it detects 721 of the 727
aligned colorings. The six remaining colorings assign the labels in
repeated cyclic order around six equal sectors in both annuli.
Their centroid matrices vanish. Their constant circular masses
allow strict comparison with the simplex by angular rearrangement.
The probes were evaluated by floating-point quadrature. This screen
concerns only the enumerated panel colorings.

[Exact-kernel scalar bounds](check_three_cell_normalized_assignment_support.py) · [Floating-point panel pilot](three_cell_normalized_assignment_pilot.py)

## A larger basin from rare-set interactions

Borell's two-set Gaussian noise stability inequality also bounds the
deep-transfer contribution in (LW6). Write \(\mathcal{H}_b(m)\) for its
halfspace bound at mass \(m=\overline\Phi(u)\). For \(u>0\), translate
both coordinates in the two-dimensional upper-tail integral by \(u\)
and discard its remaining negative quadratic exponent. This gives
\[
 \mathcal{H}_b(m)\le
 \frac{(1+b)^2}{2\pi u^2\sqrt{1-b^2}}e^{-u^2/(1+b)} .
\]
Gaussian integration by parts gives
\(\overline\Phi(u)\ge u\phi(u)/(1+u^2)\).
With \(p=2/(1+b)\) it follows that, for \(u\ge u_0>0\),
\[
 \mathcal{H}_b(m)\le C_b(u_0)m^p,\qquad
 C_b(u_0)=
 \frac{(1+b)^2 (2\pi)^{-b/(1+b)}}{\sqrt{1-b^2}}\,
       u_0^{-bp}(1+u_0^{-2})^p .
 \tag{NS14}
\]
Both inverse powers are decreasing on this range.
[Two-set comparison for the signed transfers](THREE_CELL_TRANSFER_ROTATION_RECURRENCE.md)

For a deep transfer write \(m_i=\gamma_2\{|e_{d,i}|>0\}\).
When \(D\le\overline\Phi(u_0)\), all \(m_i\le D\).
Kernel positivity, the two-set bound and monotonicity of the Hermite
multipliers in the correlation give a squared feature norm at most
\(\sum_i J_b(m_i,m_i)\). The support masses have sum
\(2D_d\le5L_d/(2h_0)\), with \(h_0\) the depth in (LW6).
Thus the squared coefficient of the deep loss in (LW6) can be replaced
by
\[
                   C_b(u_0)\frac5{2h_0}D^{p-1}.                 \tag{NS15}
\]
The remaining terms of the norm proof and the weighted comparison
in (NS6) are unchanged.

| Band upper rate \(b\) | Depth \(h_0\) | \(u_0\) | Mismatch entrance | Weighted ratio upper bound | Price intervals |
|---:|---:|---:|---:|---:|---:|
| \(91/100\) | \(97/10^6\) | 22 | \(10^{-111}\) | \(1.993771\) | 4,550 |
| \(19/20\) | \(52/10^6\) | 31 | \(10^{-223}\) | \(1.994935\) | 9,020 |

Each band starts at \(9/10\). The squared bounds in the table
apply to the full interaction \(Q_b/J_b\), using \(J_b\) in
the sense of (NS6). In particular the original local deficit lower
bound \(L/200\) holds at each larger mismatch entrance. For the
opposite-endpoint support test on slabs of width \(10^{-5}\), the
drift factor \(\exp(15\cdot10^{-5})\) still gives a ratio below
1.996. The upper price cutoffs can be reduced to \(10^{114}\)
and \(10^{227}\), respectively, preserving (NS7).

[Directed scalar verification](check_three_cell_normalized_assignment_support.py)
