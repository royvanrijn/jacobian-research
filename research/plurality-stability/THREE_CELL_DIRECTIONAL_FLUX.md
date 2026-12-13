# Directional flux and translated rounding for three Gaussian cells

Let \(A\) be a balanced planar Gaussian noise-stability maximizer at
\(r=\cos\theta>0\), \(0<\theta<\pi/2\), and \(T\) the regular simplex.
Use the notation of [NI1–NI3](THREE_CELL_NETWORK_INTERACTIONS.md),
including \(h=\sin\theta,\ e=2\sin(\theta/2),\ f=\phi(0)\),
\(P_*=3f/2,\ \rho(t)=e^{-t^2/2}/(2\pi)\). Write
\(N_A(u)=1-S_{\cos u}(A)\), \(W_A=2N_A(\theta)-N_A(2\theta)\).
Assume
\[
           W_A\le W_T,\qquad S'_r(A)\le S'_r(T)                  \tag{C}
\]
with each partition held fixed in the derivative.

* **DF1.** For \(10^{-8}\le\theta\le10^{-7}\) the adjusted winner
  prices have span below \(.012h\). In the polar frame the first
  Hermite deficit is below \(2100h\) and linear regret below \(2562h\).
* **DF2.** On this band there is exactly one adjusted triple tie,
  regular in \(B_{.14}\), with three proper arms of distinct pair
  tags and at most additional binary components.
* **DF3.** For \(0<\theta\le10^{-7}\), (C) forces the simplex up to
  symmetries and null sets. There is no initial junction assumption.
  In particular every nonsimplex [minimum-ratio witness RR8](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests)
  has
  \[
                   10^{-7}<\theta<\arccos(.90264).
  \]
  For \(0<t\le10^{-7}\), failure of optimality or uniqueness at
  any \(0<u\le t\) forces strict failure of the value inequality
  at some \(t<u\le2t\).

The two geometric problems occur at different radii. Close to the
origin a ball around a misplaced label captures too little regret.
We use the orientation of its interfaces to follow it in a strip
along a simplex ray. Farther out, price control shrinks the balls
needed to propagate the three pure directions. We obtain this
control from the first moment of the disagreement measure by
translating the random rounding of the scores.

## Perimeter and the polar frame

Work on the band of DF1. Write \(u_*=10^{-7}\), so
\(9.99\cdot10^{-9}<h\le e\le u_*\). With the graph, loops and
comparison partition \(B\) of NI1–NI2 we still have
\[
 Z<25.35,\quad P(B)<P_*+3.39h,\quad
 D=\gamma_2(A\ne B)<4h,\quad D_1=\int_{A\ne B}|x|\,d\gamma_2<37h.
\]
Here and below we use the proofs at enlarged parameters. In
[MR5](THREE_CELL_RATIO_REGRET.md#bounding-the-junction-sum-without-separation)
use \((a,b)=(.333332,.417)\). The price allowance is
\(1/3-.4u_*>a\) and the upper bound including the exponential
in (6) and the endpoint density change is still below 25.35.
In NI (1) use \(z=.431,c=.046,k=.71\), since the extra shift
is at most \(11fu_* /(2-u_*^2)\). The relative loss before
solving for \(P_0\) is at most \(1900h^2+10^{-20}\).
MR (2) and \(3f^3k<.136\) give \(P_0<P_*+3.38h\).
On short loops the density ratio is below \(\exp(240u_*)<1.01\)
and the row coefficient remains above .2. This gives the
displayed bounds by the same fills and exterior cutoff.

By [MR (1)](THREE_CELL_RATIO_REGRET.md#a-perimeter-comparison-without-mass-repair),
\(\delta=P_*^2-W_1(A)<2100h\). The external perimeter input
there is Heilman's [Theorem 1.5](https://link.springer.com/article/10.1007/s00526-026-03408-z)
for the penalized problem at three prescribed masses, applied
to the comparison partition. We give an intermediate step needed
to use the balanced support Hessian at this larger deficit.

In the notation of [MR1](THREE_CELL_RATIO_REGRET.md#a-balanced-estimate-for-the-polar-factor),
\(L=L(A)\le14\delta,\ y^2=2P_*L-L^2-\delta\), so \(y<.06\).
NI2 bounds \(Q''<.16\) on \([0,.076]\) independently of \(\delta\).
Testing at .076 gives
\[
 \delta\ge1.19L-y^2\ge1.19(.076y-.08(.076)^2)-y^2.
\]
The last concave quadratic exceeds \(2100u_*\) at both .019
and .06. Thus \(y<.019\). Testing at \(4y\) now gives
\(L\ge2.72y^2\) and \(L\le1.22\delta<2562h\).
The centroid map on centered label vectors has least singular
value \((P_*-L-y)/\sqrt2>.4\). By NI2 in this fixed frame,
\[
 L(B),\ \mathcal E(B)=P(B)-P_*+L(B)<\epsilon=.00027,          \tag{1}
\]
where the two bounds use \(L(B)\le L(A)+D_1\).
We write \(c_i\) for the vertices of this frame with pairwise
distance one, and \(d_i(x)=\max_j(c_j-c_i)\cdot x\).

## A first moment bound from translated rounding

Put \(k_0=1/(2f)\), \(d(x)=\Pr(A(rx+hZ)\ne A(x))\)
and let \(w(x)\) be the conditional two-step slack of
[RT1](THREE_CELL_RECEIVER_TRANSFER.md). Its mean is \(W_A\).
For a unit vector \(v\), put \(X=v\cdot x\) and
\[
                M=\frac{k_0r}{h}\int Xd(x)\,d\gamma_2(x).
\]
We prove \(|M|<.0082\). Use a fresh random rounding \(C\)
of [RR1–RR3](THREE_CELL_RANK_ROUNDING.md#the-threshold-law).
The coarea proof is pointwise as a bound on the expected perimeter
measure. The shortfall from a majority is at most \(w(x)\) by the
triangle slack formula. Thus for \(\tau=.00015\),
\[
 \mathbb E P(C-\tau v)
 \le\frac{k_0r}{h}\int e^{\tau X-\tau^2/2}(d+72w)\,d\gamma_2 .
                                                               \tag{2}
\]
In fact translating the realized interfaces multiplies their
Gaussian length by this density ratio.

For the lower bound discard levels below \(10^{-24}f\).
On retained levels \(D_C=\gamma_2(C\ne A)\le1101\theta\)
by the radius-\(12h\) argument in [MR1](THREE_CELL_RATIO_REGRET.md#applying-the-two-step-inequality),
whose density factor is at most \(\exp(301u_*)\).
Also \(\mathbb E D_C\le.64\theta\).
The new mass vector is within total variation
\(q=D_C+.4\tau\) of balance by the Gaussian shift bound.
By [ER6](THREE_CELL_EDGE_EXACT_ROUNDING.md#a-lower-perimeter-bound-for-the-selection)
and MR (1)'s translated perimeter argument, the translated
simplex at these masses has offset at most \(3\sqrt2 q\),
so \(P(C-\tau v)\ge P_*-6q^2\). Hence the left side in (2)
is at least \(P_*-\eta\) where
\[
 \eta=6(1101u_*+.4\tau)(.64u_*+.4\tau)+10^{-24}.
\]

On \(|x|\le9\), use \(e^{\tau X-\tau^2/2}\le1+\tau X+41\tau^2\)
for \(d\), and \(e^{9\tau}\) for \(w\).
The normalized unweighted integrals are at most \(P_*\) for
\(d\) and \(5.51\theta\) for \(72w\) by MR1.
Outside this disk use \(d+72w\le145\). In particular the
tail allowance, including completion of the linear moment, is
\[
 T_9=\frac{k_0}{9.99\cdot10^{-9}}
   \left(145e^{-(9-\tau)^2/2}+\tau(9+1/9)e^{-81/2}\right).
\]
Apply (2) to both signs of \(v\) to obtain
\[
 |M|\le(\eta+41\tau^2P_*+5.51u_* e^{9\tau}+T_9)/\tau <.0082 .
\]
By the [stationary translation identity](THREE_CELL_NEAR_ONE_TRANSLATED_PRESSURE.md#centered-prices-from-translation),
the absolute derivative of disagreement under translation by \(v\)
is twice the absolute pairing of prices with the volume derivative.
Differentiating the joint Gaussian density gives that same absolute
derivative as \(2|\int Xd\,d\gamma_2|/(1+r)\) by exchangeability.
The singular value bound and centering give
\(\operatorname{osc}\beta/h\le\sqrt2(.0082)/(.4(1+r)k_0r)<.012\).
This proves DF1.

## Directional flux along an interface ray

Suppose \(k\) is an adjusted winner of \(A\) at \(x_0\),
including a tie. For \(R\ge|x_0|\) we first need a seed of
ordinary area for label \(k\) of **\(B\)** in \(B_b(x_0)\).
Use the [NI3 seed](THREE_CELL_NETWORK_INTERACTIONS.md#a-positive-starting-area)
with
\[
 q=1.5(R+b/2)b,\qquad
 M_b=\frac{1.36b(1-e^{-q})/q-.00069-.3\sqrt\pi b^2 e^{q/3}}
             {6(.411)},\qquad
 V_b=(M_b^2-4u_*/\rho(R))e^{-Rb}.
\]
This gives area at least \(V_b\) in all rows below. Indeed
the density bounds in the last two rows of
[SE1](THREE_CELL_SECTOR_ESCAPE.md#a-density-estimate-from-radial-cuts)
hold at \(e\le u_*\), so the initialization at \(5000e\) uses
\(10^5e\le.01\). The conditional density comparison in MR2
uses \(2\cdot10^{-6}\) in place of \(10^{-6}\) in both
exponents, retaining .411 for the integrated displacement.
The deletion and exponent loss cost at most
\(1.36(5000u_*+2\cdot10^{-6}b)<.00069\).
All tests have \(b\le.2,\ (R+b/2)b<.68,\ M_b,V_b>0\).

Choose one competitor \(i\) of \(k\). Use coordinates \((t,z)\)
in the orthonormal basis consisting of the outgoing simplex ray
of \(ik\) and \(c_i-c_k\). Suppose
\[
 z_0\ge d>b,\quad |t_0|\le.52R,\quad V_b>2b\epsilon/\rho(R+b).
                                                               \tag{3}
\]
Write \(D_0=d-b\). We claim there is a regular slice \(t=t_*\)
with \(|t_*-t_0|\le b\) on which \(B_k\) fills \(0<z<D_0\)
up to length zero.

Indeed the projection onto \(t\) of the seed has length at least
\(V_b/(2b)\), taking only slices with positive seed length. If
such a slice misses positive length of \(B_k\) in the stated
interval, some crossing directed out of \(B_k\) has unit normal
\(m\) with \(m_z<0\) between zero and a seed point. The reference
outward normals from \(k\) are
\[
                      n=(0,1),\quad(-\sqrt3/2,1/2).
\]
Since \(|n-(0,1)|\le1\), its error \(1-m\cdot n\ge-m_z\).
This part of the slice stays in \(B_{R+b}\). Coarea and (1)
bound the measure of bad slices by \(\epsilon/\rho(R+b)\).
Thus (3) gives the claim, with a positive measure of choices
for \(t_*\). The slice can be chosen to have the indicated
one-sided trace as well.

### An integrated lower bound

Let \(s=t-t_*\) and take the strip \(0<s<1.5,\ 0<z<D_0\).
Let \(w(s)\) now denote its length occupied by \(B_k\) on
the slice at \(s\). On the \(j\)-th panel of width \(1/100\),
\(j=1,\ldots,150\), put
\[
 Q(s)=\rho(.52R+b+j/100)\exp(-D_0^2/2).
\]
This is a lower bound for the planar density. Put \(y=.09\),
\(a(s)=y\int_s^{1.5}Q(v)\,dv\), and
\[
 g(s)=Q(s)-\sqrt{Q(s)^2-a(s)^2}.
\]
We have \(a<Q\) on every panel, checked at its left end.
For either reference normal out of \(k\),
\[
 \left|n+(a,-g)/Q\right|\le1.
\]
For \(n=(0,1)\) there is equality. For the other normal the
squared norm differs from the first by \((g-\sqrt3 a)/Q\le0\).
Consequently the weighted orientation error on the boundary of
\(B_k\) dominates the outward flux of \(F=(a,-g)\) in the strip.
The field has divergence \(-yQ\), with no jump in the component
normal to a panel boundary. Apply ordinary divergence on \(B_k\)
inside each panel and sum. The left end contributes \(a(0)D_0\)
to the internal flux, the right end contributes zero, and the
two horizontal sides together cost at most \(\int g\). Thus
\[
 \epsilon\ge a(0)D_0-y\int Qw-\int g .
\]
This uses the orientation budget only once over the whole strip.
The loss at a point of \(B_k\) is at least \(z\), so the cheapest
slice of length \(w\) starts at zero. Cauchy–Schwarz gives
\[
 L(B)\ge \tfrac12\int Qw^2\ge
 \frac{(a(0)D_0-\epsilon-\int g)_+^2}{2y a(0)} .                \tag{4}
\]
The divergence and coarea arguments hold for the filled partition
of finite perimeter. Equivalently one can take regular transverse
slices and use interior traces on the horizontal sides.

### The geometric tests

In the wedge between two successive sector bisectors, enlarged
by .01 radians on each side, take \(k\) opposite and \(i\)
the better of the other two labels. Then
\(z_0\ge(\sqrt3/2-.01)|x_0|\) and \(|t_0|\le.52|x_0|\)
by projection. Starting at radius .139, use the following
successive shells, specified by upper radius \(R\), depth \(d\)
and seed radius \(b\). All entries in this and the next two
tables are in thousandths.
\[
 \begin{array}{rrr}
 180&118&16\\250&153&18\\400&213&20
 \end{array}
\]
At the preceding radius the depth already exceeds the threshold.
Each row satisfies (3). Bounding \(g\) on each panel by its
left value in (4) gives more than .00032 in every row.
This contradicts (1).

For the rest of the wedge through radius 2.2 use the one-label
[NI3 ball inequality](THREE_CELL_NETWORK_INTERACTIONS.md#local-growth-from-the-flux-through-a-circle).
Use \(v(b)\ge\sqrt{V_b}\), the budget (1), and 80 equal panels
in the nested-ball test there. The final column is the stopping
radius.
\[
 \begin{array}{rrrr}
 600&340&20&330\\1000&510&20&490\\1500&850&40&700\\
 1900&1270&50&850\\2200&1600&70&900
 \end{array}
\]
For the pure directions use balls of radius 1.03 centered on
directions within .01 radians of a bisector, at distances
\(1.56\le t\le1.56/r\). Enlarge to radius 1.031 with center
distance 1.56. Use the same ball test with both rival labels
selected whenever either wins.
\[
 \begin{array}{rrrr}
 1200&300&15&295\\1500&365&15&360\\1800&510&20&500\\
 2100&740&30&730\\2400&1060&50&950\\2600&1550&70&1000
 \end{array}
\]
The depth bounds for the rivals follow by projection in the
first row and the increasing wall distance in MR2 thereafter,
substituting 1.56 and 1.031 for the center distance and radius.
The polar aperture decreases from radius 1.2 onward. The disk
tests all exceed .00039, again impossible.

The [ball propagation estimate AS (2)](THREE_CELL_AXIS_SEPARATION.md#pure-balls-on-three-directions)
applies with \(b=1.03\). In its slice proof the cubic moment
is below 30 and \(96/b^4<100\), so the lower probability is
at least \(1/2+fh(b-1/b)/2-4h^3-100h^4\).
The resulting margin beats the price span of DF1. Thus the
balls propagate to infinity. As in [NI3](THREE_CELL_NETWORK_INTERACTIONS.md#excluding-all-extra-junctions),
apply ILC1 to the opposite label in the wedge past radius two.
The contracted center is at distance at least .19 from the rest,
since its radius exceeds \(2.2r\) and the axial balls start
already at 1.56. This gives zero mass. The common omissions
for both receiver widths on the .14 circle, on the annulus
and on the distant shell now follow exactly as in NI3.
[RT2](THREE_CELL_RECEIVER_TRANSFER.md#results) proves DF2.

## The signed comparison at small displacements

With DF2 we can restart from the actual partition in the
[single-junction cancellation of MR4](THREE_CELL_RATIO_REGRET.md#cancellation-at-a-single-junction).
We specify the bounds that change. For the start and cross
weights \(\exp(120h)<1+121h\), and the lower translation
factor relative to \(\exp(-|p|^2/2)\) is at least \(1-121h\)
by the same estimate using \(120+144u_*<121\).
With \(\lambda=4000h^2+2\phi(10)/10\), the excess of
\(P_0+J_s\) over \(P_*\) is at most
\[
 \frac{\lambda P_*+121(3f^3+.116)h^2+10^{-21}h}{1-\lambda}
 <.00025h .
\]
The short fills give \(P(B)-P_*<.000251h-J_s\),
\(D<4h\), \(D_1\le60hJ_s+.001h\).
MR (1) absorbs the \(J_s\) terms and gives \(\delta<.19h\).
The original MR1 polar estimate gives \(L(A)<.23h\) in
the aligned frame. As in MR3, the short loops pay their
signed flux since \(14(20h)<.2\). The error on the retained
curves of [AA (1)](THREE_CELL_ARM_ALIGNMENT.md#a-local-bound-on-orientation-error)
is below \((.23+.000251)h+10^{-19}<5.2\cdot10^{-8}\).

Use SE1 again in this frame. For the .024 depth exclusion in
\(B_{.6}\) the single radius .01 suffices, since
\(.22\rho(.61)(.024-.01)(.01)^2>.23u_*\).
The other depths of SE (3) and pure directions follow with
the .08 coefficient as before. Thus [AA (2)–(3)](THREE_CELL_ARM_ALIGNMENT.md#transverse-slices-determine-the-offset)
give \(P=|p|<.00162\) and direction errors below .0015 radians
at arclength .5. For \(P\le2\cdot10^{-13}\) apply
[UA1](THREE_CELL_UNIFORM_ARM_COMPARISON.md).
For the rest the [SE3 return estimates](THREE_CELL_SECTOR_ESCAPE.md#returns-and-signed-widths)
hold with \(h\le u_*\), checked below. In particular with the
notation of SE3 we have \(G<.0004\), \(H+E<.000042\).
Use the AA1 rotation bounds \(|b_i|\le.004\), centroid error
below .005, and coefficient .020 on \(P\) in SE (5), which
require only \(L(A)<4.21\cdot10^{-8}\) and the slice bounds.
The estimate before the marginal correction becomes
\[
 |I+3p/4|\le56G+135H+685E+.024P+.004(5.3)\sqrt G .
\]

For the width correction in [AS (11)](THREE_CELL_AXIS_SEPARATION.md#cancellation-and-the-strict-remainder)
we need cancellation even at very small \(P\).
For \(s\le.5\), AS (4) and the two rotated directions give
\(|S(s)|\le .008s+\sqrt{18sG}\). For larger \(s\) use \(3s\).
The [exact UA marginal](THREE_CELL_UNIFORM_ARM_COMPARISON.md#exact-marginal-and-its-two-moments)
has \(\phi(s)q(rs/h)\le (f/4)\exp(-s^2/(2h^2))\).
Consequently
\[
 \int_0^\infty \phi(s)q(rs/h)|S(s)|\,ds
                 \le .001 h^2+2h^{3/2}\sqrt G .
\]
Indeed the linear tail costs \(3fh^2\exp(-1/(8h^2))/4\),
and after scaling \(s=hx\) use \(\sqrt x\le1+x\).
The coefficient on \(\sqrt G\) stays below .085 and
\(.32(.024+.001h^2/P)<.009\). This restores SE (6)
with the same constants. Its diagonal remainder gives the
same contradiction. For smaller angles apply NI3, proving DF3.

Finally RR8 supplies both comparisons at any nonsimplex
minimum-ratio witness. As in NI3, maximize \(N_T-N_A\) through
angle \(t\), choosing a nonsimplex maximizer at an equality-only
failure. The left derivative supplies the derivative sign, so
the two-step comparison must fail. The gain more than doubles
at twice that angle, necessarily in \((t,2t]\).

The [unrestricted intervals](THREE_CELL_COVERAGE.md#unrestricted-intervals)
are unchanged. A comparison on \((10^{-7},2\cdot10^{-7}]\)
remains open. For larger widths the available global regret and
orientation bounds eventually exceed the strip and disk costs.
In particular the argument does not give rigidity throughout
the \(h\le.008\) range of NI1.

Run the [scalar checker](check_three_cell_directional_flux.py)
with assertions enabled and python-flint 0.9.0. It uses 176-bit
Arb arithmetic and calls the NI and SE routines for shared
estimates. The linked proofs supply the analytic inputs.

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_directional_flux.py
~~~
