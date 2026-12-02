# Volume-neutral microscopic tripod fitting

A translated tripod can match the three Gaussian masses in a local
disk exactly. For a maximizing partition this eliminates remote
repairs in the comparison with the fitted tripod. The comparison
charges only the actual changed set. The mass fit must be compatible
with the exterior fit. Even for a balanced partition, this
compatibility does not follow from a good exterior fit alone.

## The changed-area Gaussian error

Let \(A\) be an ordinary planar maximizer at correlation
\(\rho=1-e^2/2\), with prescribed masses. Rescale at \(x_0\in B_M\)
by \(e\), and write \(u\) for the resulting ordinary profile.
A replacement \(v\) has support of change \(E\subset B_R\),
\(R\ge1\), and \(m=|E|\). Write \(\delta=e(1+M)\),
\(a^2=1-e^2/4\), and suppose \(\delta R\le1/100\).
Its normalized Gaussian gain is the actual gain divided by
\(e^2\phi_a(x_0)\), with \(\phi_a\) the planar centered density
of standard deviation \(a\). The Euclidean gain \(\mathcal G(u,v-u)\)
differs from it by at most
\[
  \mathcal E\,m,\qquad
  \mathcal E=8Re|x_0|+14R^2e^2\le 9R^2\delta.                \tag{VN1}
\]
Indeed the midpoint weight ratio for a pair of noise-coordinate
points with midpoint \(q\) is
\(\exp(-e\,x_0\cdot q/a^2-e^2|q|^2/(2a^2))\).
Use \(|e^{u-v}-1|\le(|u|+v)e^{|u|}\) for \(v\ge0\).
On a changed pair at least one endpoint belongs to \(E\), where
\(|q|\le R+t/2\) for displacement length \(t\). Bound \(a^{-2}\)
by two and integrate over the two orders. The multiplier of
\(4mRe|x_0|\) is at most \(\mathbb E[(1+t/2)e^{.02+.01t}]<2\).
The multiplier of \(4mR^2e^2\) is at most
\(\mathbb E[(1+t/2)^2 e^{.02+.01t}]<7/2\).
These follow from \(e^{.02+.01t}\le e^{.025+.005t^2}\),
Cauchy–Schwarz and the zero and second moments of the resulting
planar Gaussian. In the last bound in (VN1), use \(R\ge1\) and
\(e\le1/100\). The \(e|x_0|\) term vanishes at the Gaussian center.

If the replacement preserves all three Gaussian masses exactly,
its normalized Gaussian gain is nonpositive, so its Euclidean gain
is at most \(\mathcal E m\).

More generally assume balance, the coarse distance and the smallness condition
\(\delta R^2\le10^{-12}\) from (QJ16). The mass error \(\Delta\)
in the label plane has norm at most
\(2\sqrt2\,e^2\phi_a(x_0)m\le3e^2\phi_a(x_0)m\).
The remote correcting parameter therefore has norm at most
\(1.2\cdot10^6 e^2\phi_a(x_0)m\). The widened noise of the modified
partition is at most \(4e+R^2e^2\), giving the same derivative bound
\(10^6 e\) in each flow direction as in (QJ16). Hence
\[
             \mathcal G(u,v-u)\le (2\cdot10^{12}e+\mathcal E)m .
                                                               \tag{VN2}
\]
This implies the estimate with \(6\cdot10^{12}e+140R^2\delta\)
and removes the comparison-ball area charge.
[The original ball-size estimate and remote volume inverse](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md#gaussian-compact-replacements-with-polynomial-radius-cost)

## The tripod mass map

Fix an orientation, let \(u_1,u_2,u_3\) be the unit sector
bisectors, and let \(U\) have rows \(u_i^{\mathsf T}\).
The cell \(Y_{p,i}\) is the region where \(u_i\cdot(x-p)\)
is largest. Let \(w>0\) be continuous on \(\overline B_R\),
\(F_i(p)=\int_{Y_{p,i}\cap B_R}w(x)\,dx\), and
\(w_*=\min_{\overline B_R}w\). In the unweighted case,
\[
           DF(0)=-\sqrt3 R U,\qquad
           \sigma_{\min}(DF(0))=3R/\sqrt2.
\]
For \(|p|<R\) write \(c_{ij}(p)=\int_{F_{ij}(p)\cap B_R} w\,ds\),
where \(F_{ij}(p)\) is the outward common ray. The volume flux
through the two incident rays gives
\[
 \begin{split}
 DF_i(p)[v]&=\sum_{j\ne i}c_{ij}(p)(u_j-u_i)\cdot v/\sqrt3,\\
 -U^{\mathsf T}DF(p)&=\frac1{\sqrt3}\sum_{i<j}
    c_{ij}(p)(u_i-u_j)(u_i-u_j)^{\mathsf T}
    \succeq \frac{3\sqrt3}{2} w_*(R-|p|)I.                  \tag{VN3}
 \end{split}
\]
For the flux, the boundary of the disk stays fixed and the moving
ray has constant normal velocity. The ray crosses the disk
transversely for \(|p|<R\), and the vertices contribute zero
first-order area. The last inequality uses \(B_{R-|p|}(p)\subset B_R\)
and \(\sum_{i<j}(u_i-u_j)(u_i-u_j)^{\mathsf T}=(9/2)I\).

For \(0<r<R\), integration on segments in \(\overline B_r\) gives
\[
 \|F(p)-F(q)\|\ge \frac3{\sqrt2}w_*(R-r)|p-q|.
\]
For any target mass vector \(t\) of sum \(\int_{B_R}w\) satisfying
\[
             \|t-F(0)\|\le \frac3{\sqrt2} w_*(R-r/2)r,
\]
there is a unique \(p\in\overline B_r\) with \(F(p)=t\).
Moreover
\[
                |p|\le\frac{\sqrt2\|t-F(0)\|}{3w_*(R-r/2)}.
                                                               \tag{VN4}
\]
To see existence minimize the convex \(C^1\) function
\(\int_{B_R}\max_i[u_i\cdot(x-p)]w(x)\,dx+(U^{\mathsf T}t)\cdot p\)
on the ball. Its gradient is \(-U^{\mathsf T}(F(p)-t)\).
Integrating the derivative along a radial segment in (VN3)
shows positive outward derivative on the boundary for a strict
target inequality. The minimum is interior and the gradient
vanishes, giving \(F(p)=t\) since the mass difference is centered.
The nonstrict case follows by continuity from strict targets.
The same radial argument bounds the magnitude of the fitted apex.
The flux formulas are the planar equal-site case of the
Laguerre-cell mass derivative.
[Kitagawa–Mérigot–Thibert, Theorem 1.1 and the mass derivative](https://arxiv.org/abs/1603.05579)

For completeness, every positive target mass vector of this sum
has a unique fit even without proximity. In centered price
coordinates \(\lambda=-Up\) minimize
\(\int\max_i(u_i\cdot x+\lambda_i)w-\sum_i t_i\lambda_i\).
This is coercive since it is at least
\((\min_i t_i)(\max\lambda-\min\lambda)-R\int w\).
Differentiation gives the target masses. If two prices give these
masses, monotonicity of the gradient forces the winners to agree
almost everywhere because at a point where the winners differ the
pairing with the price difference is strictly positive.
The common open cells are nonempty. Their adjacency graph in the
open disk is connected by generic paths transverse to the rays
and avoiding the vertex. Equality of each active pair line
forces equality of the price differences along that graph.
The centered prices coincide. If all cells are nonempty, every
pair price difference has magnitude at most \(\sqrt3 R\), by
testing points in both cells. The three pair normal directions
give \(|p|\le 2R/\sqrt3\).

In the Gaussian window take
\(w(x)=\phi_1(x_0+ex)/\phi_1(x_0)\). For \(\delta R\le1/100\)
one has \(w_*\ge.98\) and \(\sup w\le1.02\). For \(r=R/5\)
the sufficient target radius in (VN4) is at least \(9R^2/25\)
and the apex bound is \(|p|\le5\|t-F(0)\|/(9R)\).
For \(R=5\) this gives \(|p|\le1\) whenever the mass error
in the normalized disk is at most nine.

For a numerical fit with \(|p|\le R/5\), use polar coordinates
about \(p\). In unit direction \(\omega\), the radial endpoint
is \(-p\cdot\omega+\sqrt{R^2-|p|^2+(p\cdot\omega)^2}\).
Integrating \(w(p+s\omega)s\,ds\) from zero to that endpoint
and then over each sector gives the mass map. If the true fit
and a trial apex both belong to \(B_{R/5}\), a mass-vector
residual of norm at most \(\epsilon_F\) certifies apex error
at most \(5\epsilon_F/(8R)\) by the two-point inverse estimate.

## Exact volume preservation and the exterior fit

Take \(t_i=\int_{A_i^{(e)}\cap B_R}w\) for the actual profile
in these coordinates. Substituting \(Y_p\) inside \(B_R\)
leaves the global Gaussian masses unchanged.
Use \(b_p=\sup_{|x|\le R}\int_{B_R^c}G(x-y)1_{\{u\ne Y_p\}}(y)\,dy\).
After pinning the exterior to \(Y_p\), the relative cut deficit of
the original interior is bounded above by \(\mathcal E m+4b_p m\).
This is the support-sensitive interaction in (QJ14).
The pinned change is in \(B_{R+|p|}(p)\), so (QJ6) gives
\[
                  m\le 8\cdot10^6(R+|p|)^3(\mathcal E+4b_p).
                                                               \tag{VN5}
\]
The bound is automatic when \(m=0\). For \(R=5,\ |p|\le1\),
\(\delta\le10^{-15}\), and \(b_p\le6\cdot10^{-14}\), (VN5)
gives \(m<1/2000\). At \(x_0=0\) the same conclusion
holds for \(e\le10^{-8}\) with the same exterior bound.
The calculation only requires the actual chosen exterior fit.
[Polynomial coercivity and relative pinning](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md#polynomial-coercivity-by-neighboring-fibers)

For the same orientation, translation through \(p\) changes
labels inside the union of three strips of widths
\(|p\cdot n_k|\) along the pair lines. Their sum is at most
\(2|p|\) because \(n_1+n_2+n_3=0\). Thus
\[
                         b_p\le b_0+\sqrt{2/\pi}\,|p|.     \tag{VN6}
\]
A further rotation of angle \(|\theta|\le1/10\) about the disk
center before translation changes the bound by at most
\((5/4)(R+1)|\theta|\). Indeed, for each centered pair line
condition on its tangential coordinate. Its rotated sign can
differ on a normal interval of length \(\tan|\theta|\) times
the absolute tangential coordinate. The expected absolute
tangential coordinate for \(x+Z\) is at most \(R+1\).

The apex fitting the masses is continuous in the orientation.
For positive masses this follows from uniqueness, continuity of
the mass integrals, and the uniform bound \(2R/\sqrt3\) just proved.
One can therefore minimize \(b_p\) over the compact circle of fitted
poses, or restrict to the closed subset with \(|p|\le R/5\).
For a quantitative local comparison, write the fitted apex
at orientation \(\theta\) as \(p_\theta=\mathcal R_\theta z_\theta\),
where \(\mathcal R_\theta\) is rotation through \(\theta\).
For fits in \(B_{R/5}\) one has
\[
                 |z_\theta-z_{\theta'}|
                        \le 2 e|x_0|R^2|\theta-\theta'|.
\]
Changing the weight on the rotated disk changes the mass vector
by at most \((\sup w)(2\pi/3)e|x_0|R^3|\theta-\theta'|\),
by integrating the angular derivative of \(w\). The two-point
inverse bound from (VN3) is at least \(8R/5\).
In particular when \(x_0=0\), \(z_\theta\) is independent of
orientation. Optimizing the angle cannot reduce the required
translation magnitude in that case.

### A compatibility obstruction for balanced partitions

For a radial weight, take the profile to equal \(Y_p\) in \(B_R\),
\(0<|p|\le1/10\), and \(Y_0\) on the exterior, with \(R\ge2\).
Then any mass-matched pose has apex \(\mathcal R_\theta p\).
Every such pose has exterior interaction discrepancy at least
\(|p|/120\). For \(|\theta|\le\pi/12\), write the shifted, rotated
pair line near the open ray \(k\) as
\(t=\tan\theta\,s+c_k\), with
\(c_k=p_\theta\cdot(n_k-\tan\theta\,\tau_k)\).
The \(c_k\) sum to zero and their squared sum is
\((3/2)(1+\tan^2\theta)|p|^2\). Choose \(c_k\) with the same
sign as \(\tan\theta\) and magnitude at least \(|p|/(2\sqrt2)\).
The strip from \(t=0\) to \(t=\operatorname{sgn}(c_k)|p|/(2\sqrt2)\)
on \(R\le s\le R+1\) has different labels. Its points and their
translated coordinates both stay in the incident-label
neighborhood of the ray. The Gaussian from \(R\tau_k\) is
greater than \(0.09\) there. For \(\theta=0\) use the sign of
any \(c_k\) of maximal magnitude.

For \(\pi/12\le|\theta|\le\pi\), the centered labeled tripods
disagree on an angular set of length at least \(\pi/4\).
Remove angular \(1/16\)-neighborhoods of their six rays.
The discordant remainder has a component of length at least
\((\pi/4-3/4)/6>1/200\).
Translation through \(p_\theta\) changes the argument at
radius at least \(R\) by less than \(1/16\), so disagreement
persists. Use an angular subinterval of length
\(\min(1/200,.02/(R+1))\) and radii \([R,R+1]\).
This patch has area at least .01 and Gaussian density
greater than .09 from its midpoint direction on \(\partial B_R\).
This proves the stated lower bound for all angles.

The same patch proof covers a reversed labeled orientation.
For centered tripods then the three labeled sector-center differences
are equally spaced. The sum of the three angular overlap lengths
is \(2\pi/3\), so the disagreement exceeds the needed \(\pi/4\).
The translation bound is unchanged. The geometric lower bound
also gives \(|p|\le120(b_0+b_p)\) whenever both the centered
and translated exterior fits are available and \(|p|\le1/10\).

The example can have exactly balanced physical Gaussian masses
when \(x_0=0\) and \(eR\le1/10\). Correct the global mass errors
by changing labels in the physical annulus \(1\le |x|\le2\).
Each reference label there has more than \(1/10\) Gaussian
mass, and the total transfer needed is at most the mass of
the physical comparison disk. This preserves the local masses
and the near-exterior test strips. The interaction discrepancy
of the original centered exterior fit is then at most
\(\exp(-((1/e)-R)^2/2)\). The discrepancy of every exact local mass
fit still has a linear lower bound. This is an obstruction for
ordinary balanced profiles. Using actual maximizing structure
to synchronize both fits remains a separate problem.

## Price-adjusted second-order repair of a microscopic replacement

Let \(A\) be an actual balanced planar Gaussian maximizer with
coarse label distance at most \(10^{-8}\) from a central simplex.
Rescale at \(x_0\in B_M\) by \(e\), where \(a^2=1-e^2/4\), and set
\(\delta=e(1+M)\). Suppose \(R\ge1\), \(\delta R^2\le10^{-12}\).
For an ordinary replacement \(B\) supported in the physical
\(B_{eR}(x_0)\), write \(m\) for the changed area in noise
coordinates and \(\Delta m=\boldsymbol{\gamma}(B)-\boldsymbol{\gamma}(A)\).
With the stationary convention \(DS=2\beta\cdot D\boldsymbol{\gamma}\),
its Euclidean agreement gain obeys
\[
  \mathcal G(u,d)\le \mathcal E m+
     \frac{2\beta\cdot\Delta m}{e^2\phi_a(x_0)}
     +1.5\cdot10^{23}e^3\phi_a(x_0)m^2 .                   \tag{VN7}
\]
The price term is at most \(4\sqrt2|\beta|m\) and vanishes
when \(\beta\cdot\Delta m=0\). Its exact sign can be used.

Use the two correcting fields in the quantitative transversality
note. On each of the two ray types, at least one of the radial
centers at distance 1 and 3 from the origin is at distance
at least 1 from \(x_0\). The corresponding support has
distance greater than \(0.8\) from the physical change. Write
\(F_s\) for the time-\(s\) flow of \(W=t_1 V_1+t_2 V_2\), for the
repair parameters \(t\), and \(\ell=\|t\|_2\). The flows commute
because their supports are disjoint. The same quantitative
volume inverse gives
\[
 \|\Delta m\|_2\le2\sqrt2 e^2\phi_a(x_0)m,\qquad
 \ell\le1.2\cdot10^6 e^2\phi_a(x_0)m .
\]
Each flow maps its support onto itself. The mass changes between
\(F_1(B)\) and \(B\), and between \(F_1(A)\) and \(A\), are
therefore identical, both equal to \(-\Delta m\). The parameter
is inside the inverse box since \(m\le\pi R^2\) and
\(\delta R^2\le10^{-12}\).

Write \(z=(y-x)/e\) and \(w=(x+y)/2\) at the original endpoints.
The log of the pulled-back pair density, including both
Jacobian factors, is \(L(s)\). Where the derivatives can be
nonzero, \(|w|\le4+e|z|/2\) and
\[
  |L'|\le 200\ell(1+|z|^2),\qquad
  |L''|\le 12500\ell^2(1+|z|^2).
\]
Indeed \(\|W\|_\infty\le\ell\), \(\|DW\|_\infty\le60\ell\)
and \(\|D^2W\|_\infty\le3000\ell\). The acceleration
\(DW\,W\) has norm at most \(60\ell^2\) and Lipschitz bound
\(6600\ell^2\). Composing with \(F_s\) makes the latter at most
\(6700\ell^2\). The difference-coordinate term in \(L''\)
is thus bounded by \(10500\ell^2|z|^2\), using
\(|\partial_s z_s|\le61\ell|z|\) and
\(|z_s|\le(1+10^{-9})|z|\). The midpoint term costs at most
\((250+4|z|)\ell^2\). The two log-Jacobian second terms cost at
most \(6000\ell^2\), since the divergence on each support
is the derivative of the bump along its fixed normal.
These prove the bound on \(L''\), and the bound on \(L'\)
is the one from the same existing pair-density comparison.
That comparison bounds the pulled-back density relative
to the undeformed density at noise length \(2e\) by
\(16\exp(-|z|^2/4)\). With \(\sup_{q\ge0}(1+q)^2
e^{-q/4}<12\), the second derivative of the density is
dominated by \(1.1\cdot10^7\ell^2\) times the widened
density on all pairs. Differentiating the original
fixed disagreement indicator thus gives
\(|\partial_s^2 S(F_s A)|\le4.4\cdot10^7 e\ell^2\)
using \(N_{2e}(A)\le4N_e(A)\le4e\). No interface
differentiability is needed for this pullback calculation.

The corresponding mass acceleration has Euclidean norm
at most \(40\ell^2\). On the support of \(V_j\) the density
multiplier \((\operatorname{div}_\gamma W)^2+
\nabla(\operatorname{div}_\gamma W)\cdot W\) is bounded by
\(7300|t_j|^2\), and its integral costs at most
\(7300|t_j|^2\gamma(K_j)\) because \(F_s\) preserves the
support \(K_j\). Here \(\gamma(K_j)\le0.005\).
The price-adjusted stability has zero first derivative on
\(A\) by stationarity. Its repair remainder is at most
\((2.2\cdot10^7e+40|\beta|)\ell^2\).
Also the joint directional first derivative estimate
\(6400\ell N_{2e}(A)\le25600e\ell\), the volume inverse
norm \(2\cdot10^5\), and stationarity give
\(|\beta|\le2.56\cdot10^9e\).

To transfer the repair estimate from \(A\) to \(B\), the
difference of the two fixed disagreement indicators is
supported on pairs meeting the changed set. The repair
derivative is supported on pairs meeting one of the
remote supports. Their product therefore only sees pairs
joining these two sets. The widened conditional point
satisfies \(Y=(1-2e^2)X+2e\sqrt{1-e^2}\,Z\). When \(X\)
is changed and \(Y\) is in a repair support,
\(|Y-X|>0.8\) and the conditional drift is at most
\(2e\delta\). Thus \(|Z|\ge0.39/e\) and the conditional
probability is at most \(\exp(-1/(20e^2))\). The
repair interaction is bounded by \(12800\ell\) times
this probability times the physical changed Gaussian
mass, by the first derivative comparison in both pair
orders. The changed mass is at most \(2e^2\phi_a(x_0)m\).
After normalizing by \(e^2\phi_a(x_0)\) and using
\(\exp(-1/(20e^2))\le e\) for \(0<e\le0.1\), the
cross cost is at most \(3.072\cdot10^{10}e^3\phi_a(x_0)m^2\).

Since the corrected partition is balanced, its Gaussian
agreement does not exceed \(A\)'s. The signed linear
price term for the uncorrected gain is therefore
\(2\beta\cdot\Delta m\). Add the quadratic repair and
cross costs and use the midpoint flattening on the changed set in (VN1).
The logarithmic price bound (EL12) gives
\(|\beta|=o(e)\) as \(e\) and the coarse label distance
go to zero. A scalar matching condition
\(\beta\cdot\Delta m=0\) alone suffices to remove the
linear correction charge. The zero-price case needs
no scalar condition.

For an exterior-aligned centered tripod fit, compare to
(QJ6) and use (QJ14). With \(b\) from (QJ14) the resulting
bound is
\[
 \left(\frac1{8\cdot10^6 R^3}
       -1.5\cdot10^{23}\phi_a(x_0)e^3\right)m
 \le \mathcal E+4b+\frac{2\beta\cdot\Delta m}{e^2\phi_a(x_0)m}
 \qquad(m>0).
\]
The coefficient lost to the quadratic repair is at most
\(2\cdot10^{-7}/R^3\) times the remaining uncorrected
coercivity coefficient, using \(\delta R^2\le10^{-12}\)
and \(\phi_a(x_0)\le 0.16\). In particular the
radius-five comparison gives \(m<1/2000\) for
\(\delta\le3\cdot10^{-23}\) and \(b\le10^{-14}\), with
no fitting of the masses and even using
\(|\beta|\le2.56\cdot10^9e\).

A scalar matching step can restrict the apex motion to one direction.
If \(\beta\ne0\) is centered, set
\(v=-U^{\mathsf T}\beta/|U^{\mathsf T}\beta|\).
On the segment \(\{sv:|s|\le r\}\), the derivative of
\(\beta\cdot F(sv)/|\beta|\) is at least
\((3/\sqrt2)w_*(R-r)\) because the weighted label Laplacian
in (VN3) is bounded below on centered vectors, and
\(UU^{\mathsf T}\beta=(3/2)\beta\).
Thus the price projection can be matched exactly with displacement
at most \(\sqrt2|\beta\cdot(t-F(0))|/(3|\beta| w_*(R-r))\)
whenever that bound is at most \(r\).
The remaining volume errors enter the quadratic repair term.
This allows the initial tripod to stay exterior-aligned when
its price projection already matches.
[The price estimate (EL12)](THREE_CELL_NEAR_ONE_EFFECTIVE_LOCALIZATION.md#quantitative-directional-cut-convergence-and-prices)

[Distributed microscopic repairs](THREE_CELL_NEAR_ONE_DISTRIBUTED_REPAIR.md)
give a quadratic correction cost while keeping the central pose fixed,
under actual graph hypotheses on two longer arm patches.

## A unique nondegenerate tie from a volume-neutral fit

Suppose \(A\) is an actual Gaussian maximizer, \(\delta\le10^{-6}\),
and its rescaled profile differs from some \(Y_p\), \(|p|\le1\),
inside \(B_5\) on area at most \(1/2000\).
There is a unique adjusted triple tie in \(B_{1/4}(p)\).
It lies within \(1/20\) of \(p\), and its two-row contrast
Jacobian has least singular value greater than \(3/8\) in noise
coordinates. This consequence has no prior small-price or
triple-tie assumption.

To prove it, let \(P^Y=G*1_{Y_p}\). Write \(c_k(x)\) for the
integral of \(G(x-\cdot)\) over the common ray \(k\) from \(p\).
Differentiating by the boundary flux gives
\[
 DP^Y(x)=\frac{2}{\sqrt3}U H(x),\qquad
 H(x)=\sum_k c_k(x)n_kn_k^{\mathsf T},\qquad
 c_k(x)=\phi((x-p)\cdot n_k)\Phi((x-p)\cdot\tau_k).
\]
Here the transfer incidence column for pair \(i,j\) equals
\((2/\sqrt3)U n_k\), since \(n_k=(u_i-u_j)/\sqrt3\).
For \(|x-p|\le b\), \(c_k(x)\ge\phi(0)\Phi(-b)\).
Indeed its lower bound for tangential coordinate \(t\) is
\(\phi(\sqrt{b^2-t^2})\Phi(t)\), which increases on
\([-b,b]\) by \(\phi(t)>-t\Phi(t)\) for \(t<0\).

Write \(P\) for the candidate's actual Gaussian scores
in noise coordinates and \(\beta\) for the stationary prices.
Throughout \(B_{1/4}(p)\), each row-gradient error from \(P^Y\)
is below \(0.0037\). The inner mismatch contributes
\(m/(2\pi)\), the outer tail at evaluation distance at
least \(15/4\) contributes at most
\((15/4+4/15)e^{-(15/4)^2/2}\), and the noise-coordinate
law correction at most \(2\delta\).
The law correction follows by translating the conditional
mean by \(-ex_0/2+(r-1)x\) with \(r=\rho\), replacing its
standard deviation \(a\) by one, and correcting the factor
\(r\) on gradient, as in the fitted halfplane estimate.

Thus \(x\mapsto U^{\mathsf T}(P(x)-\beta)\) is strongly
monotone there with constant \(2/5\), by
\(U^{\mathsf T}DP^Y=\sqrt3 H\) and the uniform row errors.
Each actual label occurs on positive area in \(B_{1/40}(p)\),
since its tripod area there is \(\pi/(3\cdot40^2)>1/2000\).
There is a winning point of each label in this ball.
Every actual pair score difference is \(4/5\)-Lipschitz in
noise coordinates, from the directional Gaussian derivative
against an indicator difference in \([-1,1]\).
Therefore the range of \(P(p)-\beta\) is at most \(1/50\).
For any three-vector of range at most \(d\), its image
under \(U^{\mathsf T}\) has norm at most \(d\), by
\(UU^{\mathsf T}=(3/2)P_{\mathbf1^\perp}\).
The strongly monotone field points strictly outward on the
boundary of \(B_{1/4}(p)\). Brouwer's theorem gives a zero
inside, and monotonicity gives uniqueness and the displacement
bound. At the zero, the least singular value of the two-row
contrast derivative for the tripod is at least
\((3/\sqrt2)\phi(0)\Phi(-1/16)\). The row errors cost
at most \(2\sqrt2\cdot0.0037\), giving the stated bound.
The local winner interfaces follow from the inverse score chart.
[Direct Gaussian fit transfer](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md#direct-transversality-at-a-fitted-halfplane)

[Directed scalar checks](check_three_cell_volume_neutral_junction.py) verify
the stated mass-map, replacement, obstruction, and fitted-junction
constants.
