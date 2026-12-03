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
