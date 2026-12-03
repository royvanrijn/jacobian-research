# Effective localization near correlation one

Let \(A\) be an ordinary balanced planar three-cell partition,
\(T\) the regular simplex, \(N_r(A)=1-S_r(A)\), and
\(e=\sqrt{2(1-r)}\). Suppose \(N_r(A)\le N_r(T)\).
For \(e\le h\le1/2\), the Gaussian smoothing
\(u_i=T_{\sqrt{1-h^2}}1_{A_i}\) satisfies
\[
 \sum_i\|u_i-1_{A_i}\|_{L^1(\gamma_2)}\le \frac32(h+e),
 \qquad
 \sqrt{2/\pi}\,\frac12\sum_i\int|\nabla u_i|\,d\gamma_2
 \le \frac{N_r(A)}e+500\,\frac{e^2}{h^2}.                 \tag{EL1}
\]
Thus \(h=e^{2/3}\) gives errors of order \((1-r)^{1/3}\)
as \(r\uparrow1\). These estimates are uniform over the stated
class, which includes all balanced planar maximizers. Dimension
reduction transfers the localization of maximizers to any
ambient dimension \(d\ge2\).

An exhaustive finite test also computes a threshold for any
prescribed fixed label distance to the simplex orbit. The
noise-scale interface chart needed by the exact comparison
requires stronger control.

## The rotation chain

For the simplex, disagreement at correlation \(\cos\theta\)
requires the segment between the two observations to cross at
least one of the three interface rays. The probability of
crossing the full line through each ray is \(\theta/\pi\), by
the rotational symmetry of the two independent normal
coordinates that generate the correlated pair. Exactly half
of these crossings are on the ray, by simultaneous negation.
It follows that \(N_{\cos\theta}(T)\le 3\theta/(2\pi)\).
For any partition \(N_{\cos\theta}(A)\) is nondecreasing on
\(0\le\theta\le\pi/2\), by the nonnegative Hermite weights.
Write \(\theta_r=\arccos r\). Divide the path
\(X\cos t+Y\sin t\), with independent standard Gaussians
\(X,Y\), into \(\lceil\theta/\theta_r\rceil\) equal steps.
The union bound on their disagreements gives
\[
 N_{\cos\theta}(A)\le \frac{3}{2\pi}(\theta+\theta_r),
 \qquad 0\le\theta\le\pi/2.                              \tag{EL2}
\]
Put \(s=\sqrt{1-h^2}\). For indicators the first left side of
(EL1) equals \(2N_s(A)\). Use \(\arccos s=\arcsin h\),
\(\theta_r=2\arcsin(e/2)\), and
\(\arcsin a\le\pi a/2\) for \(0\le a\le1\).

## Third derivatives weighted by disagreement

Write \(f_i=1_{A_i}\) and \(G(t)=t^3+3t\).
Differentiating the smoothing kernel and subtracting \(f_i(x)\)
gives the bound \(|D_v^3u_i(x)|\le M_i(x)\) for every unit \(v\), where
\[
 M_i(x)=h^{-3}\mathbb E[G(|Z|)|f_i(sx+hZ)-f_i(x)|],
 \qquad Z\sim\gamma_2.
\]
Indeed the derivative multiplier is \(s^3h^{-3}\) times the
third Hermite polynomial of \(v\cdot Z\), whose mean is zero
and whose absolute value is at most \(G(|Z|)\).
The sum \(M=\sum_i M_i\) is at most \(16h^{-3}\), since
\(\mathbb E G(|Z|)<8\) and at most two labels change.

The sharper integrated bound is
\[
                       \int M\,d\gamma_2\le 1000h^{-2}.   \tag{EL3}
\]
To see this, write \(p=\sqrt{2(1-s)}\), \(a_s^2=1-p^2/4\),
and \(\widetilde s=1-2p^2\). For the pair \((X,sX+hZ)\)
let \(w\) be the midpoint and \(V\) the difference divided by
\(p\). Then \(w,V\) are independent with covariances \(a_s^2I,I\),
and \(Z=pw/(2a_s)+a_sV\). On \(|w|\le 1/p\),
\(|Z|\le 1+|V|\). Comparing the pair density to the density at
\(\widetilde s\) in the same \((w,V)\) coordinates gives the ratio
\[
 4\,\frac{1-p^2}{a_s^2}\,
  \exp\left(\frac{3p^2|w|^2}{8a_s^2(1-p^2)}-\frac{3|V|^2}{8}\right)
 \le 12 e^{-3|V|^2/8}
\]
there. Here \(h=pa_s\), \(a_s^2>9/10\), and \(1-p^2>7/10\)
for \(h\le1/2\). Since \(G(1+t)e^{-3t^2/8}\le15\) for
\(t\ge0\), the core contributes at most \(180\cdot 2N_{\widetilde s}(A)\)
to \(h^3\int M\). By (EL2) this is at most
\(180(3p+3e/2)\). On the complementary set use
\(\mathbf1_{\{|w|>1/p\}}\le p|w|\). Cauchy--Schwarz,
\(\mathbb E G(|Z|)^2=114\), and \(\mathbb E|w|^2\le2\)
bound the contribution by \(32p\). With \(p\le 10h/9\)
and \(e\le h\) the sum is below \(1000h\).

## The sharp coefficient after smoothing

For a simplex-valued map \(u\) put
\(J_r(u)=\frac12\sum_i\mathbb E|u_i(X_r)-u_i(Y_r)|\)
for an \(r\)-correlated pair of standard Gaussians.
Adding an independent \(r\)-correlated pair to implement the
two OU smoothings proves \(J_r(u)\le N_r(A)\) by Jensen.
In midpoint coordinates the observations are \(w\pm ez/2\),
where \(w\sim N(0,a^2I)\), \(a^2=1-e^2/4\), and \(z\sim\gamma_2\)
are independent. For \(g(t)=u_i(w+tez/2)\), use
\[
 g(1)-g(-1)-2g'(0)
   =\frac12\int_0^1(1-t)^2\{g'''(t)+g'''(-t)\}\,dt .
\]
For \(|t|\le1\), put \(x=w+tez/2\). Its covariance lies between
\(a^2I\) and \(I\). Its density is bounded by
\((4/3)d\gamma_2/dx\). The conditional Gaussian law of \(z\) given
\(x\) has covariance at most \(I\) and mean of magnitude at most
\(e|x|\). Thus
\(\mathbb E[|z|^3\mid x]\le16+4e^3|x|^3\).
By (EL3), \(M\le16h^{-3}\), and \(\mathbb E_{\gamma_2}|x|^3<4\),
\[
 \mathbb E[|z|^3 M(w+tez/2)]\le 22000h^{-2}.
\]
In \(J_r(u)/e\) the resulting Taylor error is at most
\((22000/48)e^2/h^2\). The leading term is
\(\sqrt{2/\pi}\,\frac12\sum_i\int|\nabla u_i|\,dN(0,a^2I)\).
Replacing the midpoint law with \(\gamma_2\) costs at most
\(3e^2/(2h)\). In fact each gradient is bounded by \(1/h\),
and the \(L^1\) difference between the two densities is at most
\(e^2\), by integrating the variance derivative of the Gaussian
density, whose \(L^1\) norm is at most twice the reciprocal variance.
These errors give the second inequality of (EL1).

## A conditional sharp rounding estimate

Let \(\mathcal V(u)=\frac12\sum_i\int|\nabla u_i|d\gamma_2\).
For \(0<\epsilon<1/3\), define
\(v_i=(u_i-\epsilon)_+/\sum_j(u_j-\epsilon)_+\), and write
\[
 \Theta_\epsilon=
 \frac12\sum_i\int_{\{\min_j u_j>\epsilon\}}|\nabla u_i|\,d\gamma_2 .
\]
For \(0<\kappa<1/2\), put
\[
 b=\frac{\sum_i\|u_i-f_i\|_1}{2\kappa(1-3\epsilon)}.
\]
If \(b\le1/12\), there is an ordinary balanced partition \(B\)
such that \(\gamma_2\{B\ne A\}\le2b\) and
\[
 \mathcal P_\gamma(B)\le
 \frac{\mathcal V(u)+\Theta_\epsilon/3}
      {(1-3\epsilon)(1-2\kappa)}+34\sqrt b .                 \tag{EL4}
\]
Here \(\mathcal P_\gamma\) counts each interface once.

To round \(v\), choose the order of the three labels uniformly and
choose a common threshold uniformly in \([\kappa,1-\kappa]\).
Assign the point to the label whose cumulative-mass interval
contains that threshold. For a fixed order \(i,j,k\), the two
nested level sets come from \(v_i\) and \(v_i+v_j=1-v_k\).
On the fully mixed region the average over the orders of the
two coarea integrands is \(\frac23\sum_i|\nabla v_i|\).
On the binary region it is \(\frac12\sum_i|\nabla v_i|\).
If the middle label is zero the two nested boundaries coincide
and are counted once. More precisely, for almost every level
both coarea measures give zero mass to the points where their
defining Lipschitz functions fail to be differentiable or have
zero gradient. At a point with zero middle label and a nonzero
gradient, the two cumulative functions have equal values and
gradients. Differentiability gives the same half-space blow-up.
The essential and reduced boundaries differ by an
\(\mathcal H^1\)-null set for each finite-perimeter level, so
these boundary counts agree. When the zero label is first or
last, one coarea integrand vanishes. The pure region contributes
zero. Restricting the threshold range costs the factor
\((1-2\kappa)^{-1}\). At differentiability points
\(\sum_i|\nabla v_i|\le(1-3\epsilon)^{-1}\sum_i|\nabla u_i|\):
the derivative of the denominator is the sum of the active
gradients, which is minus the sum of the inactive gradients.
This proves the perimeter bound before balance correction.

For each allowed threshold, a mismatch requires
\(1-v_{A(x)}\ge\kappa\), so its mass is at most \(b\).
Choose an order and threshold with the perimeter bounded by
the average. To correct quotas, transfer each mass packet
\(\Delta\) by recoloring a portion of the donor inside a square.
Each donor has mass at least \(1/4\), and at least \(3/16\) of
Gaussian mass from it lies in \([-4,4]^2\) by the fourth moment
bound on the two coordinate tails. Divide this square into
\(n^2\) equal squares with \(n=\lfloor\sqrt{3/(16\Delta)}\rfloor\).
Some square contains donor mass at least \(\Delta\). Shrink it
about its center until the donor mass equals \(\Delta\).
A recoloring inside can only add interfaces along the square
boundary, whose Gaussian perimeter is at most
\(16/(\pi n)<24\sqrt{\Delta}\). This assertion also follows
from the BV product rule for the three cell indicators. At most
two packets are needed, of total mass at most \(b\). The added
perimeter is at most \(24\sqrt{2b}<34\sqrt b\).

Heilman's Theorem 1.6 and Example 1.7 give, for a balanced
ordinary three-cell partition \(B\),
\(\mathcal P_\gamma(B)-\mathcal P_\gamma(T)\ge10^{-11}d_3(B,T)^4\),
with \(d_3\) the sum of the cell symmetric differences
minimized over the simplex orbit. The constant here allows
for counting each interface once and for the Gaussian surface
normalization. Inserting (EL4) bounds \(d_3(A,T)\) by \(4b\)
plus \(10^{11/4}\) times the fourth root of the displayed
perimeter upper bound minus \(\mathcal P_\gamma(T)\).
[Heilman, Theorem 1.6 and Example 1.7](https://arxiv.org/html/1901.03934)

This gives a quantitative route when \(\Theta_\epsilon\) is
controlled. Small mass of the mixed region alone does not bound
its integrated gradient at a vanishing smoothing scale. A
sharp pointwise coupling that keeps the rounding marginals is
also impossible for three labels. Take the three different
edge midpoints of the probability triangle. Each pairwise
total variation distance equals \(1/2\), while at most one pair
of jointly rounded labels can agree in a single outcome.
The sum of the three disagreement probabilities is therefore
at least \(2\). The binary-region argument in (EL4) uses
coincident thresholds to preserve the sharp coefficient there.

## A terminating finite test for coarse localization

For actual balanced maximizers, the [sharp patch rounding bound
(UR5)](THREE_CELL_NEAR_ONE_UNIFORM_VOLUME_REPAIR.md#sharp-coarse-localization-by-patching-local-models)
gives explicit noise lengths at any prescribed coarse label tolerance.
It constructs local volume directions from the candidate itself, then
patches mesoscopic fits and uses quantitative perimeter stability.
The finite test below applies also to arbitrary balanced partitions
at least as stable as the simplex.

Write \(d(A)=d_3(A,T)/2\) and fix a rational target \(\delta>0\).
The following test computes some \(r_\delta<1\) such that
every balanced ordinary planar partition with \(r>r_\delta\)
and \(N_r(A)\le N_r(T)\) has \(d(A)<\delta\). It avoids a
triple-mixing estimate by using multiple angular-disagreement
tests on ordinary grid partitions.

At stage \(n\), set \(\tau=2^{-n}\), \(h=\tau/128\),
and \(q_j=1-2^{-2j-1}\), \(1\le j\le n\).
Tile the square \([-16/\tau,16/\tau]^2\) by equal squares of
side at most \(\tau h/128\), with rational endpoints.
Enumerate its ordinary three-label assignments and give the
exterior label one. Test whether any such partition \(B\) has
\[
 \left|\gamma(B_i)-\tfrac13\right|\le \tau,\quad
 d(B)\ge\delta-\tau,\quad
 N_{q_j}(B)\le \frac3{2\pi}\arccos q_j+\tau\quad(1\le j\le n).
                                                               \tag{EL5}
\]
Enclose each quantity to absolute error at most \(\tau/10\),
keeping each assignment whose enclosures do not certify a
failed test. At a stage with no assignments left, return
\(r_\delta=1-h^2/2\).

The masses and noises of a grid assignment are finite sums of
Gaussian rectangle probabilities, with exterior terms obtained by
subtraction. They can be enclosed by integration of the explicit
Gaussian densities on bounded boxes and bounding discarded tails.
For \(d(B)\), evaluate the sector intersections at a finite angular
net and use the exact bound \(3|\theta|/(2\pi)\) on simplex label
changes under rotation by an angle \(|\theta|\le 2\pi/3\).
Include all label permutations. A sector intersection with
a grid cell is polygonal and its Gaussian probability is
computable to the required precision.

If \(e\le h\), then every input \(A\) has a grid approximation
that changes at most \(\tau/10\) Gaussian mass. Assign each small
square the largest smoothed score \(u_i\) at its center.
Each \(u_i\) is \(1/h\)-Lipschitz. The first bound of (EL1),
the gradient bound, and the Gaussian mass outside the large
square, at most \(2(\tau/16)^2\), give a total indicator
mismatch in label mass at most
\[
 3h+\frac{3\sqrt2\,\tau}{128}+4(\tau/16)^2<\tau/10 .
\]
Here on a mismatch the central probability vector differs from
the indicator by at least one in \(\ell^1\).
Altering a partition on mass \(m\) alters each noise disagreement
by at most \(2m\), since the two marginals are standard Gaussian.
Thus a competitor with \(d(A)\ge\delta\) would give a surviving
assignment in (EL5), by (EL2).

To prove termination, suppose assignments \(B_n\) survive at
arbitrarily large stages. For each fixed \(j\), their
\(L^1(\gamma_2)\) distance from their \(T_{q_j}\) smoothings
is at most \(2N_{q_j}(B_n)\), summed over the three cells.
These smoothings form a precompact family in \(L^1\) at
fixed \(j\), by their uniform Lipschitz bounds, bounded values
and Gaussian tails. As \(j\to\infty\), the limsup of the
approximation errors tends to zero by (EL5). Total boundedness
and completeness give a subsequence converging in \(L^1\) to
an ordinary balanced partition \(B\) with \(d(B)\ge\delta\).
The fixed-rate disagreement inequalities pass to the limit
for every \(j\). Since \(3/(2\pi)=\sqrt{2/\pi}\mathcal P_\gamma(T)\),
the sharp perimeter liminf along \(q_j\uparrow1\) gives
\(\mathcal P_\gamma(B)\le\mathcal P_\gamma(T)\).
Milman--Neeman rigidity gives \(d(B)=0\), a contradiction.
[Sharp liminf (P2)--(P3)](THREE_CELL_NEAR_ONE.md#compactness-and-the-sharp-perimeter-lower-bound)
[Milman--Neeman, Theorems 1.1 and 1.2](https://arxiv.org/html/1805.10961v3)

The test gives a computable threshold for each fixed distance,
without an assigned runtime bound or a power-law modulus.
It has not been run at a distance for use in the interface proof.

## Effective score bounds and the remaining noise-scale condition

Put \(\sigma=\sqrt{1-r^2}\), and fix an aligned simplex \(T\).
For an actual balanced planar maximizer write
\(d=\gamma_2\{A\ne T\}\) and use centered score prices \(\beta\).
For sufficiently small fixed \(d\) and sufficiently small \(e\),
\[
                         |\beta|\le C\min(d,e).                 \tag{EL6}
\]
To prove this choose two fixed compact smooth flow directions
with independent volume columns on separate open reference
rays. Each mass derivative is a bulk integral of the indicator
against a bounded Gaussian divergence, so the two columns at
\(A\) differ by \(O(d)\) from those at \(T\) and remain
uniformly invertible. Let \(D_e(V)\) be the pulled-back
first-variation multiplier in (P4), and \(p_e\) the joint
density at noise length \(e\). If at least one endpoint lies
in the fixed support of \(V\), then \(|D_e(V)|\le C_V(1+|z|^2)\),
with \(z=(y-x)/e\). The density comparison in (P4) yields
\(|D_e(V)|p_e\le C'_V p_{2e}\) for small \(e\).
Off these pairs the integrand vanishes. The variation at \(A\)
is thus bounded by \(C'_V N_{1-2e^2}(A)\le4C'_V N_r(A)=O(e)\),
using the nonnegative Hermite series. Its difference from
the variation at \(T\) is at most \(2C'_V d\) by the two
standard Gaussian marginals. The simplex variation is zero
by stationarity and its equal prices. Invert the two volume
columns in the stationary first-variation equations to get (EL6).
[First-variation density bound (P4)](THREE_CELL_NEAR_ONE.md#score-prices-are-smaller-than-the-noise-length)

With a fixed bound \(|\beta|\le B e\), the exterior argument
(P17)--(P18) works from the same bounded strict-winner seeds.
Take the fixed rolling-ball radius \(b>1\) sufficiently large
that \(\phi(0)(b-b^{-1})/2\) exceeds the required price margin
in units of \(\sigma\), using \(\sigma/e\to1\).
The remainder in (P17) is \(O_b(\sigma^2)\): on
\(|Z_2|\le b/(2\sigma)\) the bracket in the conditional
threshold differs from \((b-Z_2^2/b)/2\) by
\(O_b(\sigma^2(1+Z_2^4))\). Taylor's bound for the normal
cdf and the Gaussian moments control the integrated error.
The tails outside that condition are exponentially small.
The resulting comparison propagates strict winners to the
entire exterior sector used in (P18).
[Exterior rolling-ball propagation](THREE_CELL_NEAR_ONE.md#exterior-confinement-of-actual-maximizers)

The local Gaussian conditional density relative to \(\gamma_2\) is
\[
 K_r(x,y)=\sigma^{-2}
     \exp\left(\frac{|y|^2}{2}-\frac{|y-rx|^2}{2\sigma^2}\right).
\]
Fix a physical ball \(B_M\) containing the core and its transition
annuli. For \(x\in B_M\) each noise-scaled derivative \(e^{|\nu|}
\partial_x^\nu K_r(x,y)\) of bounded order is at most \(C_{M,\nu}e^{-2}\)
in absolute value. Indeed, setting \(z=(y-rx)/\sigma\) gives a
Gaussian factor in \(z\) times a polynomial of bounded coefficients
and a bounded factor from \(x\). The same derivatives integrated
over \(|y-x|>Le\) are \(O_{M,\nu}(e^{-cL^2})\) for large
fixed \(L\) and small \(e\), by the conditional Gaussian law.
Thus the local occupancy condition
\[
 \sup_{x\in B_M}\gamma_2((A\ne T)\cap B_{Le}(x))\le\alpha e^2       \tag{EL7}
\]
makes the smoothed simplex and candidate scores uniformly close
on \(B_M\) in each fixed noise-scaled derivative, to within
\(C_{M,\nu}\alpha+O_{M,\nu}(e^{-cL^2})\). Equation (EL6)
controls the additional adjustment by the prices.

In noise coordinates \(x=e u\), the reference map is
\((G*1_{T_i})(r u/a)\), with \(G\) the standard planar Gaussian
density and \(a=\sigma/e\). At the origin, the derivative of
two independent score differences is invertible by the
noncollinear reference centroids. On a sufficiently small fixed
noise ball the Jacobian varies by less than one quarter of
its smallest singular value. A small \(C^1\) error then gives
one triple tie there by the fixed-Jacobian contraction, and
its displacement is bounded by the score error times \(e\).
Along each outward ray the reference pair has a uniformly
positive inward normal derivative. Before the rescaling \(r/a\),
reflection gives this derivative as
\[
  2\int_{T_i} (n\cdot y)G(y-t\tau)\,dy,\qquad t\ge0,
\]
with \(n\) the inward pair normal to \(T_i\).
A fixed ball strictly inside \(T_i\) with \(n\cdot y\) bounded
below can be translated by \(t\tau\) within the cone.
The derivative stays positive on a fixed-width strip by the
bounded second derivatives. Away from the central noise ball,
the reference margins allow a winning tie only in such a
strip about an outward ray, where the spectator has a strict
gap. The pair difference has opposite signs on the two
strip edges, so strict normal monotonicity gives one graph.
Its tangential score derivative is small by the identically
zero reference contrast on the ray and the bounded reference
Hessian. The normal derivative gives a slope proportional to
the score tolerance. Near the triple, the third-score order
on each of the pair graphs follows from the reference transverse
derivatives and the same \(C^1\) control. This yields the bounded
core and annular chart from (EL7) when \(L\) is large and then
\(\alpha,e\) are small. A sufficient global bound for (EL7) is
\(d\le\alpha e^2\).
[Reference score margins and chart](THREE_CELL_NEAR_ONE.md#tangent-alignment-across-bounded-physical-regions)
[Core and exterior comparison (R14)](THREE_CELL_NEAR_ONE_EXACT.md#exact-comparison-and-equality)

There is an obstruction to supplying this chart from
macroscopic convergence data alone. Swap labels two and three
inside \(B_{c e}\) and keep all other labels unchanged. Circular
masses remain \(1/3\), and the change in Gaussian label mass
and in \(N_r\) is \(O(e^2)\). The total variation change in
the rescaled cut measures (P2) is \(O(e)\), by the same
two-marginal estimate divided by \(e\). Yet the microscopic
score zero at the origin has opposite orientation from the
reference. Orient the first cell symmetrically about the
horizontal axis. The first centroid and all horizontal
centroid components are unchanged by the swap. The two
opposite vertical components for the Gaussian of variance
\(\sigma^2\) are multiplied by a factor with sign
\[
 \operatorname{sgn}\left(
   \int_{c e}^\infty t^2 e^{-t^2/(2\sigma^2)}\,dt
   -\int_0^{c e} t^2 e^{-t^2/(2\sigma^2)}\,dt\right).
\]
Take \(c\) above the median for the density proportional to
\(t^2 e^{-t^2/2}\) on \(t>0\). The sign is negative since
\(\sigma\le e\). The unpriced scores are all \(1/3\) at zero,
and their derivatives there are proportional to these Gaussian
centroids. Hence the Jacobian is transverse with reversed
orientation. This is a balanced splice, with no stationarity
or maximizing claim. It isolates the need for a quantitative
stationary rigidity argument to control the noise scale. The multiscale finite tests use locally translated
and rotated reference models to obtain the bounded chart directly.
[Multiscale rigidity](THREE_CELL_NEAR_ONE_MULTISCALE_RIGIDITY.md)

## Quantitative directional cut convergence and prices

For an aligned simplex \(T\), let \(d=\gamma_2\{A\ne T\}\).
Assume \(N_r(A)\le N_r(T)\). Write \(\nu^A_{e,i}\) for the
signed measure in (P2), with the signed numerator
\(1_{A_i}(w+ez/2)-1_{A_i}(w-ez/2)\), and let
\(\mu^A_{e,i}=|\nu^A_{e,i}|\). Write \(\mu^T_{0,i}\) for
the limiting reference measure from (P3). There is an
absolute \(C\) such that, for \(0<e\le1/4\) and bounded
tests \(F_i(w,z)\) of common absolute bound \(M\) and
spatial Lipschitz constant \(K\), uniformly in \(z\),
\[
 \left|\sum_i\int F_i\,d(\mu^A_{e,i}-\mu^T_{0,i})\right|
 \le C\big[M(\sqrt d+e)+K(d+e\sqrt d+e)\big].
                                                               \tag{EL8}
\]
The tests need no regularity as functions of \(z\). In
particular this controls both spatial cut localization
and Gaussian displacement directions. Related first-variation
limits for periodic convolution energies are proved by
Laux--Otto under convergence of the energies. The proof
here uses an explicit reference-ray sign test and the
simplex disagreement bound.
[Laux--Otto, Propositions 3.2 and 3.5](https://arxiv.org/pdf/1602.05857)

First consider any bounded test \(H(w,z)\) of size at most
\(M\) and with spatial Lipschitz constant at most \(B\).
Shift the two endpoints in the integral of
\(H\,d(\nu^A_{e,i}-\nu^T_{e,i})\). The function
\(1_{A_i}-1_{T_i}\) then multiplies the difference
quotient of \(H(\cdot,z)\phi_a\). The absolute value of
that quotient is bounded by the integral, over
\(-1/2\le t\le1/2\), of
\[
 |z|\big(B+M|u+tez|/a^2\big)\phi_a(u+tez).
\]
In this expression \(a^2=1-e^2/4\) and \(u\) is the
shifted integration point. With the additional factor
\(d\gamma_2(z)\), the marginal density of \(u\) is the
Gaussian of variance \(a^2+t^2e^2\le1\) and is bounded by
\(C\phi_1(u)\). The conditional Gaussian of \(z\) given
\(u\) has covariance at most \(I\) and mean of magnitude
at most \(Ce|u|\). Thus the first moment in \(|z|\) is
bounded by \(C(1+e|u|)\), and the conditional moment of
\(|z|\,|u+tez|\) by \(C(1+|u|^2)\).
Using \(\sum_i|1_{A_i}-1_{T_i}|=2\mathbf1_{\{A\ne T\}}\)
and Cauchy--Schwarz in the Gaussian moments gives
\[
 \sum_i\left|\int H_i\,d(\nu^A_{e,i}-\nu^T_{e,i})\right|
 \le C\big[B(d+e\sqrt d)+M\sqrt d\big].                    \tag{EL9}
\]
The signed-measure calculation uses only label distance.

Put \(\lambda=\sqrt d+e\). Around each outward ray choose
a Lipschitz angular cutoff, supported in a fixed narrow cone
and equal to one on a narrower cone around the ray. The
supports of the three cutoffs are disjoint. Multiply them
by a radial cutoff that is zero for \(|w|\le\lambda\) and
one for \(|w|\ge2\lambda\). For each \(T_i\), weight the
two incident ray cutoffs by \(\operatorname{sgn}(z\cdot n)\),
with \(n\) the inward normal on the corresponding ray.
Call the resulting function \(\psi_i(w,z)\). Then
\(|\psi_i|\le1\) and its spatial Lipschitz constant is
at most \(C/\lambda\).

For the reference, use the signed difference as an average
of translated directional derivatives:
\[
 \int H\,d\nu^T_{e,i}
 =
 \int_{\mathbb R^2}\int_{\partial T_i}\int_{-1/2}^{1/2}
 H(x+tez,z)\phi_a(x+tez)(z\cdot n_i(x))\,dt\,
 d\mathcal H^1(x)\,d\gamma_2(z).
                                                               \tag{EL10}
\]
This follows first by testing the distributional derivative
in \(x\) and then by extension to Lipschitz tests. In the
interior of an incident ray, \(\psi_i(x+tez,z)\) is its
directional sign whenever \(|x|\ge C(\lambda+e|z|)\).
The contribution of the part within this radius is at
most \(CM(\lambda+e)\) after integration in \(z\),
using the density bound and the first two moments of \(|z|\).
For the rest replace \(F_i(x+tez,z)\) by \(F_i(x,z)\)
and the density by \(\phi_1(x)\). The spatial displacement
cost is at most \(CKe\) after integration in \(z\), since
\(\phi_a\) has uniformly bounded mass on any shifted ray.
The density cost is at most \(CMe\): the integrals of
\(|\nabla\phi_a|\) on shifted rays are uniformly bounded
by separating the coordinates along and perpendicular to
the ray. The variance change at zero shift is \(O(e^2)\)
in the same ray integral. Consequently
\[
 \left|\sum_i\int F_i\psi_i\,d\nu^T_{e,i}
          -\sum_i\int F_i\,d\mu^T_{0,i}\right|
 \le C(M\lambda+Ke).                                     \tag{EL11}
\]

The measures \(\mu^A_{e,i}-\psi_i\nu^A_{e,i}\) are
nonnegative. Their total mass summed over the three
labels is at most \(C\lambda\): apply (EL9) and (EL11)
with \(F_i=1\), and use
\[
 \sum_i\mu^A_{e,i}(\mathbb R^4)
 \le\frac{3}{\pi}\frac{\theta_r}{e}
 \le\frac3\pi+Ce^2
 =\sum_i\mu^T_{0,i}(\mathbb R^4)+Ce^2 .
\]
Here the first inequality uses the ray-crossing estimate
for the simplex and \(N_r(A)\le N_r(T)\). For arbitrary
\(F_i\), the nonnegative measures cost at most \(CM\lambda\),
(EL9) applies to \(H_i=F_i\psi_i\) with
\(B\le K+CM/\lambda\), and (EL11) finishes (EL8).
If \(d=0\) the estimate gives an \(O(e)\) comparison.

For an actual balanced planar maximizer with sufficiently
small \(d,e\), the same estimate gives the price bound
\[
 |\beta|\le C\min\left\{d,\,
      e(\sqrt d+e)\big(1+|\log(\sqrt d+e)|\big)\right\}.       \tag{EL12}
\]
Use the two fixed flows in (EL6). For either such flow \(V\)
the limiting pullback multiplier is
\(D_0(V)=2\operatorname{div}V(w)-w\cdot V(w)-z^TDV(w)z\).
The integral against \(\frac12\sum_i\mu^T_{0,i}\) is
zero by the first variation of the simplex perimeter,
as in (P4). On \(|z|\le L\), the function \(D_0(V)\)
has spatial Lipschitz and supremum bounds \(C_V(1+L^2)\).
The actual pulled-back multiplier differs from it there
by at most \(C_Ve(1+L^3)\), using the midpoint Taylor
expansion of the two flow values. For \(|z|>L\),
the density comparison used in (EL6) bounds the
\(\mu^A_{e,i}\)-integral of \(|D_e(V)|\) by
\(C_Ve^{-cL^2}N_{1-2e^2}(A)/e\le C'_Ve^{-cL^2}\).
The reference integral has the same type of tail bound
by Gaussian moments. Choose \(L=C_0\sqrt{1+|\log\lambda|}\)
so the tails are \(O(\lambda)\). Equation (EL8) now
bounds the normalized noise variation by
\(C_V\lambda(1+|\log\lambda|)\).
Invert the volume matrix and combine with (EL6).
This quantifies the first-variation step once \(d\) is
small. The estimate concerns bounded physical flow directions.
A test resolving a disk of radius \(e\) has a spatial
Lipschitz constant of order \(1/e\), so (EL8) alone
does not control the noise-length chart.

## Purification on a finite noise-scale window

Let \(u:\mathbb R^2\to\Delta_3\) have agreement gain at
most \(\varepsilon\) for every compact replacement in a
bounded window \(B\), with the standard Euclidean
Gaussian kernel \(G\). For any finite partition of \(B\)
into sets \(C\) of diameter at most \(D\), put
\(g_D=(2\pi)^{-1}e^{-D^2/2}\). For each pair \(i,j\),
\[
 2g_D\sum_C\left(\int_C\min(u_i,u_j)\right)^2
 \le \varepsilon.                                           \tag{EL13}
\]
Indeed, put \(w_C=1_C\min(u_i,u_j)\) and take the
admissible perturbations of both signs given by
\(a=\sum_C s_C w_C(\mathbf e_i-\mathbf e_j)\),
where \(s_C\) are independent random signs. Adding the
two gain bounds cancels the linear terms. Averaging the
remaining quadratic pairing in the signs removes the
cross-cell terms. The kernel lower bound on each \(C^2\)
gives (EL13). With \(J\) sets in the cover, its
consequence for deterministic largest-label rounding is
\[
  \int_B\big|u-\mathbf e_{\arg\max u}\big|_1
  \le 6\sqrt{J\varepsilon/(2g_D)} .
\]
This follows from \(1-\max_i u_i\le\sum_{i<j}\min(u_i,u_j)\)
and Cauchy--Schwarz in the cells. A disjoint tiling with
fixed \(D\) gives a polynomial dependence on window size.

For a profile constant on the panels, \(u|_C=\pi_C\),
there is also a linear impurity bound:
\[
 \sum_C \big(1-\|\pi_C\|_2^2\big)
                 \iint_{C\times C}G(x-y)\,dx\,dy
 \le\varepsilon .                                          \tag{EL14}
\]
Choose one random label on each panel, with law \(\pi_C\),
independently across panels, and leave the exterior fixed.
The resulting vector perturbation has pointwise mean zero.
In the expected gain the linear terms and the between-panel
interactions vanish, whereas the within-panel covariance
is \(1-\|\pi_C\|_2^2\). The maximal gain bounds this average.
This test also works for a finite set of replacement
inequalities containing all deterministic panel recolorings.

For example, on the \(4\times4\) tiling of \([-1,1]^2\)
with uniform soft labels, (EL14) forces
\(\varepsilon>0.1018\), independently of the exterior
labels. A square of side \(b\) has within-panel integral
\[
 \left[2b(\Phi(b)-\tfrac12)+2(\phi(b)-\phi(0))\right]^2,
\]
and the claim follows by taking \(b=1/2\) and multiplying
by \(16\cdot2/3\). On a fine mesh the within-panel
weight scales as the square of the panel area. Thus an
error estimate that merely tends to zero with mesh size
does not by itself make (EL14) a purity bound at that
mesh. Inequality (EL13) can instead use fixed diameter
sets, including unions of fine panels.
