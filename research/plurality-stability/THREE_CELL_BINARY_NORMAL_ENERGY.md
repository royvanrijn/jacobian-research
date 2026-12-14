# Boundary shifts and the normal energy of a binary interface

Let \(r=1-e^2/2,\ h=\sqrt{1-r^2},\ F_i=T_r1_{A_i}\), and
let \(T\) denote the regular three-sector partition.
Write \(L\) for the linear regret with equilateral scores of pair
distance one, and \(\beta\) for the centered winner prices.
We prove the following results for ordinary balanced maximizers.

* **BNE1.** The binary interface estimate (6) below controls
  the squared variation of the oriented normal in a window by
  the reciprocal of its radius in noise units. The test allows
  any number of tracks in the window.
* **BNE2.** In the plane for \(0<e\le10^{-53}\) there is one
  regular adjusted triple tie \(p\) in \(B_5\), and
  \(\{\min_i F_i>1/3000\}\cap B_5\subset B_{10e}(p)\).
  In some simplex frame \(L(A)\le10^6 e\).
* **BNE3.** In every dimension at least two the balanced Gaussian
  three-cell maximizer is uniquely the simplex cylinder up to
  the usual symmetries and null sets for
  \[
                   1-\tfrac12\,10^{-106}\le r<1 .
  \]

There is no second-angle hypothesis. We work on
\(10^{-65}<e\le10^{-53}\), using
[JL3](THREE_CELL_JUNCTION_LOCALIZATION.md) below this range.
The assertions about the simplex itself follow from the
posterior symmetry and the distance estimate in JL1.
The notation and unchanged steps are those of JL1–JL3.

The challenge is to work in a window large enough to force
three nearly straight crossings and small enough that the
Gaussian density and the volume constraint allow a comparison
to the Euclidean tripod inside. Two changes bring these scales
closer together. We use the shifts of the sorted thresholds to
test a disputed disk, paying separately for the unsorted part.
For the binary tracks we subtract the translation identity from
a stability inequality before estimating the localization error.

## A pointwise test for a disputed disk

Use the local Euclidean ordered cut of
[MF1](THREE_CELL_NEAR_ONE_DIRECT_MESOSCOPIC_FIT.md) at physical
scale \(\ell\), with kernel length \(\delta=e/\ell\), and
\(K=305\). Put \(R=10^{19}\), \(a=3\cdot10^{17}e\),
\(b=5\cdot10^{-23}\), and \(G=\{\min_i F_i>1/3000\}\).
At each center in \(G\cap B_{100}\) use the two rows

| Use | \(\ell\) | \(\delta_0\ge\delta\) | \(\lambda\) | \(m\) |
|---|---:|---:|---:|---:|
| Separation, \(a\le s\le b\) | \(2s\) | \(1/(6\cdot10^{17})\) | \(1.1\cdot10^{-13}\) | .2 |
| Junction | \(2Re\) | \(1/(2R)\) | \(3\cdot10^{-15}\) | .02 |

In either row every actual winner on \(B_{.95}\) in these
coordinates is within distance \(m\) of its own sector of
one common Euclidean tripod.

First, in physical disks of radius \(16000e\le t\le10^{-7}\)
at any winner through radius 101, its label occupies ordinary
area at least \(.26t^2\). Use [SE (1)–(2)](THREE_CELL_SECTOR_ESCAPE.md)
with density factors .999 and 1.001, tilt exponent at most
.0001, and mean outward cost .411 from radius 200 in noise
units. The density ratios follow by inserting \(101,t,e\)
in the midpoint formula there. The seed area at radius four
exceeds one since the winning score exceeds .331 by the
[MT1](THREE_CELL_NEAR_ONE_MULTISCALE_TILT.md) price bound
\(|\beta|\le100e\). Start with \(D=.84\) through radius 300,
where \(100k>20\) in SE (2), and restart with \(D=1.36\).
Then \([k(1-300/16000)/2]^2>.26\).
This use of SE1 needs only maximality and the initial price
bound. The [MT1 disk cut and mismatch bounds](THREE_CELL_NEAR_ONE_MULTISCALE_TILT.md#local-tests-at-every-center)
hold by the same fill argument.

Repeat the two-circle proof of JL1 up to the pinned comparison,
with \(w=t=20\delta_0\) in that proof. The
[FA1](THREE_CELL_WORST_RATIO_ARMS.md) volume correction and
MF8 flattening cost at most
\((101\pi+67\cdot101)K^2\ell<\lambda\).
The tail costs less than \(\lambda\), since
\(4\pi K^2\exp(-200)/\delta_0<\lambda\) and the tail
bound with fixed \(w\) increases through \(\delta_0\).
The extra average in the trace criterion is bounded by
\(1.16(2005\delta_0+10w)1.0001/\lambda<.045\).
Thus the first trace has at most four jumps, the filling
costs at most \(3.65q\), and the second criterion is below
3.92. The same incidence cutoff .01 works since
\(6(1+w)w/.01<\lambda\). This gives a pinned comparison
of gain at most \(j=200\lambda\) as in JL1. In the halfspace
and default alternatives apply [MQ3](THREE_CELL_NEAR_ONE_LOCAL_MESOSCOPIC_DEFECT.md)
on the radius-\(m\) disk of a witness for an absent label
within \(6\delta\) of the origin. Both halfspace errors
together are at most \(2m\sqrt{30800Kj}<.26m^2\), impossible.
The grazing alternatives have the same default halfspace
containing \(B_{.3}\).

### The last step of the fiber chain

In the tripod case the compact modification agrees with the
actual partition through the second circle, of radius at least
two. Its support about the apex has radius at most 610 and
its Euclidean relative cut is at most \(j\). Work temporarily
in unit-kernel coordinates. The support radius becomes
\(D=610/\delta\) and the energy is at most \(J=j/\delta\).
Use [QJ7–QJ12](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md#the-interval-chain).
After sorting each normal fiber the two thresholds are
\(c_s\pm q_s\), with reference \(\pm q_Y(s)\). Put
\(u=|c|,\ v=|q-q_Y|/\sqrt3\). On the ordered mesh edges from
the preceding cell to the next, the positive increments have
\(\Psi\)-integrals bounded respectively by \(90J,11J\),
where \(\Psi(z)=\min(z^2,|z|)\).

For a function with increment cost \(E\) the mean on **any**
mesh cell is at most \(12\sqrt{DE}+16E\). Average the chain
from the exterior zero cell, using \(z\le\sqrt{\Psi(z)}+\Psi(z)\)
for positive increments. Each edge of energy \(E_k\) costs
\(4\sqrt{E_k}+16E_k\) and there are at most \(9D\) edges.
In the original scale every cell mean of \(\delta(u+\sqrt3v)\)
is therefore at most
\[
  12(\sqrt{90}+\sqrt{33})\sqrt{610j}+16(90+20)j<m/3.       \tag{1}
\]
To test one fiber keep its last endpoint fixed. Write
\(H_s=\int_{I_{\rm prev}}(C+W)(s,t)\,dt\) for the two
QJ10 threshold slacks. By the same calculation averaging
over just the previous cell, the additional shift in
original coordinates is at most
\[
       \delta\big[2\sqrt{246 H_s}+4(90+20)H_s\big].
\]
Here \((\sqrt{90}+\sqrt{33})^2\le246\). When
\(\delta H_s\le .00002m^2\) this is below \(m/6\).
Since \(\int H_s ds\le J\), the total exceptional tangential
length in original coordinates is at most
\[
                            j/(.00002m^2).                    \tag{2}
\]

Suppose a winner is farther than \(m\) from its sector.
Choose the sorting axis so that this label is an **outer**
label. The tripod admits all three choices, each with the
same cut budget. Only one choice is needed for any proposed
violation. Its reference half-line on every normal fiber
is nonempty, even where the middle interval collapses.
Thus on its disk of radius \(m/2\) the disputed label
cannot occur after sorting outside (2). Moving the threshold
by at most \(m/2\) can add only points that far from the
reference half-line.

By the [absolute sorting estimate](THREE_CELL_NEAR_ONE_POSE_RELATIVE_RIGIDITY.md#an-absolute-sorting-estimate)
on the same-cell half-squares the integral in unit coordinates
of each squared fiber mismatch truncated at one is at most
\(90000J\). On fibers of mismatch below one use Cauchy–Schwarz
on the projected interval of length \(m/\delta\), and on the
others charge the full disk diameter. After scaling back the
total disputed area is therefore at most
\[
 m\,j/(.00002m^2)
       +2\left[\sqrt{90000mj\delta}+m(90000j)\right]
                  <.26(m/2)^2 .                              \tag{3}
\]
This contradicts the winner density estimate. Using an
outer label avoids making a distance inference from an
empty middle sector on a fiber. Equations (1)–(3) prove
the asserted fit, independently of any initial alignment.

## Obtaining one cluster

From the first row, no two points of \(G\cap B_{100}\)
have separation \(s\in[a,b]\). Each has witnesses of all
three labels within \(6e\), so both are within
\(2(.4s+6e)/\sqrt3\) of the same model apex. Twice this
radius is below \(s\).

Take the random rounding \(B\) of [RR1](THREE_CELL_RANK_ROUNDING.md)
and let \(D,D_1\) now denote its mass and first absolute
moment of mismatch. Use
\(Y=P(B)-P_*+300D+D_1,\ y=\mathbb E Y\). In the polar
frame of \(B\) we have
\[
 L(B),L(A),\mathcal T_\gamma(B)\le257Y,\qquad
                  y\le700e+400aW,                             \tag{4}
\]
where \(W\) is the sum of Gaussian densities over a maximal
\(a\)-separated set in \(G\cap B_{100}\). Indeed squared
quota distance is at most \(2D^2\), so
[CN1](THREE_CELL_CONDITIONAL_NORMALS.md) and RR7 give
\(L(B)\le14(200/11)(P(B)-P_*+24D^2)\).
Add \(D_1\) for \(A\) or \(P(B)-P_*\) for tilt.
The expectation bound is MT (3), using \(e>10^{-65}\)
for the exterior tail.

Run the MT1 spacing argument starting at \(b\) and stopping
at spacing at least \(10^{-6}\). At a deletion at scale \(d\)
use six disks of radius \(.36d\) at the witnesses of the two
centers. Here we need the density and mismatch estimates
through radius \(3\cdot10^{-6}\). The proofs above hold on
these larger disks with the same .26 coefficient on the
witness disks and the same mismatch bound \(6et\) at radius
\(t\). Indeed for witness disks of radius at most
\(.36\cdot10^{-6}\) the midpoint density exponents have
modulus below .00005 on the lower test, and the same upper
factor 1.001 works with tilt .0001. Use this larger radius
in the subtraction in SE (2). For the mismatch use the MT1
constant fill with midpoint ratio at most
\(1.01\exp(|z|/100)\) and mass below .003.

With probability at least half the mismatch on \(B_{3d}\)
is at most \(36ed\), so each witness retains area at least
\(.03d^2\) in \(B\). Since \(.72d+12e<\sqrt3 d/2\), the
same two reversed groups as in MT1 give tilt at least
\(.03^2d/27\) by [TI2](THREE_CELL_TILT_INVERSION_COMPARISON.md).
With overlap 49 and the density factor two, the sum of
deleted weights is at most
\(2(4\cdot49\cdot257\cdot27/.03^2)y/b\).
At most one final survivor has radius below \(4\cdot10^{-7}\).
For the others, disjoint disks of radius \(10^{-8}\) at
witnesses of the least linear label have depth above
\(10^{-7}\) for that label. They charge at most \(2\cdot10^{26}y\)
in total weight by (4) and the winner area bound for \(A\).
Thus all except possibly one survivor have total weight
\[
 W_{\rm bad}\le 3.11\cdot10^9 y/b,\qquad
               400a(3.11\cdot10^9)/b\le.07464 .                \tag{5}
\]
As \(W\le.16+W_{\rm bad}\), this gives \(y<90a\) and
\(W_{\rm bad}<.061\). Choose \(Y\le100a\). Then
\(L(A)\le25700a\), so \(d(A,T)\le4\sqrt{L(A)}<10^{-8}\)
in this frame. The radius-\(10^{-7}\) witness test through
radius 6.2 costs at least \(.0009\cdot10^{-10}10^{-14}/20\)
at depth .001, which excludes that depth. As in JL1,
\(G\cap B_5\subset B_{.01}\) and the .01 circle has absolute
degree one for the adjusted scores. Starting the separated
set with any adjusted triple \(p\) there and another proposed
mixing point at distance at least \(a\) contradicts (5), since
each has density above .15. Hence \(G\cap B_5\subset B_a(p)\).

## The binary normal estimate

Use noise coordinates at a physical center of norm at most
one, in the range of \(e\) above. Suppose the ball \(B_{2U}\)
contains only two labels almost everywhere, where
\(U=.08R=8\cdot10^{17}\). Orient all jumps there into the
same label. Let \(N\) be that normal, \(ds\) noise arclength,
and \(K(x,y)\) the standard planar Gaussian density at \(x-y\)
times the relative midpoint density as in SE1. Then
\[
 \iint_{\Sigma\cap B_{.02U}\ \times\ \Sigma\cap B_{.02U}}
 K(x,y)|N_x-N_y|^2\,ds_xds_y
          \le 2(1.03)^2(45)(2.5)/U+10^{-50}<3.3\cdot10^{-16}.
                                                                  \tag{6}
\]
Here \(\Sigma\) is the jump set. All length bounds below use
noise units. The estimate does not need any global closeness
assumption.

For comparison, [Cinti, Serra and Valdinoci, Theorem 1.19](https://arxiv.org/abs/1602.00540)
and the [binary sliding argument](THREE_CELL_NEAR_ONE_BINARY_SLIDING.md)
control opposite changes of a binary phase. Here the exact
translation equation and the stability test in the extra
coordinate give a direct square on the normals. We use
[Heilman–Tarter, Theorem 1.9 and Lemma 5.4](https://arxiv.org/abs/2011.05583)
through [G1–G2](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#translation-equations-on-an-unconstrained-space-of-speeds)
for global maximizers.

### Cost of the cutoff

On the binary portion of \(B_{2U}\), the one-tag case of
[GP (1)](THREE_CELL_GAUSSIAN_PATH_POTENTIAL.md) gives, for
every \(z\),
\[
 \int e^{-.999|x-z|^2}\,ds_x\le 2.52 .
\]
Indeed the constant term on one tag is \(2\mu^2\), so the
mass is at most \(1/2\). Use \(a_x\le2r\phi(0)/h\) in
the physical measure of GP1. To specify the exponent precisely,
that calculation first gives the bound
\(2\pi\phi(0)(h/e)\exp(36h^2)\) with exponent
\(re^2/h^2\le1\). Averaging the bound for exponent one
over a centered Gaussian of coordinate variance
\((1/.999-1)/2\) costs \(1/.999\), still within 2.52.
In particular a unit disk has length at most seven.
On the unit disk about any jump, \(d_A=1-F_{A(x)}\)
is at least \(.49-.401|x-z|\) by the price bound and the
Gaussian gradient estimate, taking \(z\) at the jump.
Its integral exceeds .69. By Fubini, length inside \(B_U\)
is at most \(7(4.1)U/.69<45U\), since MT (2) bounds the
unweighted integral of \(d_A\) on \(B_{U+1}\) by \(4.1U\).
A second Gaussian average, to exponent \(1/4\), and
\(\sup_t t^2 e^{-t^2/4}=4/\exp(1)\) give
\[
       \int_{B_{1.5U}} |x-y|^2 K(x,y)\,ds_y\le2.5
                           \qquad(x\in B_U).
\]
The midpoint ratio in this estimate is below 1.01.

Let \(\chi\) be one on \(B_{.02U}\), zero off \(B_U\),
linear in radius in between. Apply G1 with speed \(\chi\)
on the single tag. In its diagonal use G2 dotted with the
normal at the first point. Inside \(D=B_{1.5U}\) the kernel
has common pair coefficient two. After canceling common
positive factors and symmetrizing we obtain
\[
 \iint_{D^2} K\chi_x\chi_y |N_x-N_y|^2
 \le \iint_{D^2} K(\chi_x-\chi_y)^2 (N_x\cdot N_y)+10^{-50}
\]
with both integrations against arclength. Indeed the
diagonal after symmetrization uses
\((\chi_x^2+\chi_y^2)N_x\cdot N_y\), and the other term
uses \(2\chi_x\chi_y\). The signed translation integral
outside \(D\) may be omitted at the displayed cost. To
see this, in G2 slice at a generic radius in
\([1.5U,1.51U]\) instead, using that disk throughout.
Integrate the gradient of the difference of the two
indicators by parts on the exterior. After division by
the pair coefficient its absolute value per first point
is bounded by the kernel integral on the cutting circle
plus the integral of \(|\nabla_y K|\) outside. The midpoint
factor is bounded globally by two and its derivative by
\(2e\). Thus a bound is
\(100(U+1)^2\exp(-U^2/16)\), negligible even multiplied
by \(2(45U)\). Gaussian cutoffs justify the outer limit as
in G2. All local bounds hold through \(1.51U\).
Using \(\operatorname{Lip}\chi<1.03/U\) and allowing either
point in the support proves (6).

### Consequences on short tracks

Write \(E=3.3\cdot10^{-16}\). For each unit vector \(v\)
the ordered integral with integrand
\((v\cdot N_x)_+(-v\cdot N_y)_+\) is at most \(E/4\).
The monotone-slice proof in JL1 on \(B_{3.25}\) thus
has projection product at most \(\pi E\exp(21.125)<.0015^2\).
Use the direction of the integrated normal, so the negative
variation along it is below .0015 and total transverse
variation below .003. In the square of side 4.5 a monotone
slice extended across the square has mismatch below .014,
by \(4.5^2(.003)<.014(4.5-.0015)\). Its conditional
mismatch including tails is below .054. As in JL1 the
halfplane offset is below .2 and the gradient in noise
units exceeds \(2(.999)\phi(.2)-2\sqrt{.054}>.3\).
The two scores at the zero exceed .49 by the binary depth.
For applying this argument all ties are regular by the
[quantitative pair test](THREE_CELL_NEAR_ONE_QUANTITATIVE_TRANSVERSALITY.md#explicit-transfer-to-bounded-gaussian-noise-windows)
using (4)–(5). The third score is negligible in these disks.
The pair Hessian has norm below one, hence the oriented
normal is 4-Lipschitz in arclength.

For a centered unit interval on a track, let \(n\) be its
mean normal. The kernel there exceeds \(1/12\). If the
central normal differs from \(n\) by \(d\le2\), integration
of \((d-4|s|)_+^2\) gives \(d^3/6\le12E\) by Jensen.
Thus \(d<.00003\). The full interval exists since a loop
of length at most one is excluded by total turning and
curvature at most four. For two centers within five,
the product of the intervals has kernel above
\(1/(5\cdot10^8)\). Even overlapping intervals therefore
give difference of the two normals below
\(.00006+\sqrt{5\cdot10^8 E}<.04\).

On an injective track the adjacent full unit interval
products are disjoint, with kernel above \(1/50\).
Consequently the sum of squared mean differences is at
most \(50E\). On length \(l\) the total normal change
between endpoints is at most
\[
                  .00006+\sqrt{(l+1)50E}+\sqrt{50E}.
\]
Start and end with centered intervals and allow the last
overlapping product separately. Before a possible first
return one may extend a closed track periodically, counting
only a disjoint run of full intervals and one last product
through the seam. Equivalently stop at the first .01 change
in normal, before which positive tangent projection prevents
a return. A simple loop reaching that first change has more than
one unit of length left before closure since the remaining
signed turn has magnitude at least \(2\pi-.01\).
Thus the bounds .008 through length 41000 and .000076
through length 14 follow. We use these tests only within
\(10^5\) of the center where the entire observation stays
inside \(B_{.02U}\).

## Resolving the cluster

Apply the junction row at \(p\). Now all coordinates are in
noise units. In \(B_{1.9R}\) the model center \(o\) is
within \(.047R\) of \(p\), and every winner is within
\(.04R\) of its sector. In the annulus from \(.35R\)
to \(1.60R\) about \(o\) the \(3U\)-ball at each tie
is binary by the strip test of JL1. Thus (6) and its
short-track consequences apply, allowing recentering.
In particular the [short collar](THREE_CELL_NEAR_ONE_SHORT_COLLAR.md)
argument with \(T=40100\) in JL1 gives one graph in
the square of half-width 400. The tracks have slope below
.009 in their own frames. Two separated strips would
each cost more than \(1.27T\) against the \(2.52T\)
binary fill bound.

We detail the rescaling of the force and interpolation
step of [RJ1](THREE_CELL_ONE_REGULAR_JUNCTION.md).
Use \(H=128\), with slope below .000077 on \([-13,13]\)
as in JL1, so that the initial normal-cut calibration
costs below .00161. Between any two tested cuts along the
track of length at most \(.36R\), the
[RF1](THREE_CELL_NEAR_ONE_BOUNDED_JUNCTION.md) cost is at most
\[
  10^6[2(eR+100(eR)^2)+100eR+R\exp(-256)]<2\cdot10^{-26}.
\]
The relative endpoint density difference is below \(10^{-32}\).
The same translated sides have depth \(H/2\) up to the
first normal change .0043, excluded by
\(.0043\sqrt{2/\pi}>.00323\). Thus the launch-normal
projection is below \(.08/.36+.0043<.23\).
The three-track exclusion on the \(.3R\) disk of JL1
applies since each strip costs more than .9 times its
radius. Hence one graph with slope below .26 in the
launch frame crosses each launch coordinate in
\([.8R,1.2R]\).

For the tangent improvements apply
[AF5, AF17, AF23–AF24](THREE_CELL_NEAR_ONE_AFFINE_TORQUE.md)
on the nested intervals below. The first column is in
units of \(R\), and the second specifies the half-length
parameter \(L\) of the collar in the tangent frame.
The last column is the normal change bound for transport
within that row.

| Launch interval | \(L/R\) | Slope on \([-2L,2L]\) | AF23 bound \(A\) | Change |
|---|---:|---:|---:|---:|
| [.9,1.1] | .02 | .009 | \(5\cdot10^{-20}\) | \(10^{-8}\) |
| [.94,1.06] | .005 | \(2\cdot10^{-8}\) | \(5\cdot10^{-25}\) | \(10^{-13}\) |
| [.96,1.04] | .002 | \(2\cdot10^{-13}\) | \(2\cdot10^{-29}\) | \(4\cdot10^{-18}\) |
| [.98,1.02] | .001 | \(8\cdot10^{-18}\) | \(10^{-33}\) | \(2\cdot10^{-22}\) |
| [.99,1.01] | .001 | \(4\cdot10^{-22}\) | \(5\cdot10^{-38}\) | |

Each extension by constants has binary depth at least
\(.001R\) on the required inner collar by the preceding
range and the unique crossing. AF5 and AF24 give forcing
bounds below \(10^{-51}\). On \(|s|\le3H\) use
\(\Lambda/(1+L-3H)+3\cdot10^{-51}/.39\) for the stated
slope \(\Lambda\). For the first four rows the short
slope is at most \(46A(1+|s|/2)\) since it vanishes at
zero. Thus RF2 costs at most
\(100\cdot230AH^3+10^{-40}\) including pressure and tail.
Twice this plus the transport and density errors is below
\(\sqrt{2/\pi}\) times the last column, giving the next
slope bound. In the last row the tangent strip half-width
is below \(10^{-31}\) by \(46A(3H+(3H)^2/4)\).

### Matching the three crossings

On the common circle about \(o\) of radius
\(\rho\in[R,1.001R]\), the crossings \(X_i\) relative to
\(o\) are in the last row. Use the same length-400 arcs,
depth 100 on the complement, outgoing tangents \(\tau_i\),
and unnormalized forces and corrected torques \(F_i,M_i\)
as in RJ1. Here \(J_0\) denotes quarter turn and
\(A_0=\sqrt{2/\pi}W(o)>.1\) uses the midpoint density.
By AF8–AF12,
\[
 |F_i-A_0\tau_i|<3\cdot10^{-30},\qquad
 |M_i-J_0X_i\cdot F_i|<10^{-29},\qquad
 |\textstyle\sum_i F_i|+|\textstyle\sum_i M_i|/R<2\cdot10^{-30}.
\]
Indeed AF12 uses \(d=128,D=150,\nu=.8\), strip \(10^{-31}\),
\(\sup|\nabla W|\le e\) and \(|W(X_i)-W(o)|\le2eR\).
The sum costs \(10^4 eR+10^8 R\exp(-5000)\).
The tangent sum and the tangent moment sum divided by
\(R\) each have norm below \(1.2\cdot10^{-28}\).
Regularize the three directions within \(4\cdot10^{-28}\)
by the unit-vector estimate after AF11. Rotate by less
than \(7\cdot10^{-28}\) to zero moment since the derivative
exceeds \(2R\) as in RJ1. This gives one regular tripod
through the crossings with direction errors below
\(1.5\cdot10^{-27}\), vertex within \(.56R\) of \(o\).

In the shell of width 100 on each side, the mismatch length
on each circle is below \(10^{-24}\) by the distance 120
and transverse derivative .8 of RJ1. Hence the mixed integral
in [AG1](THREE_CELL_NEAR_ONE_ANNULAR_GLUING.md) is at most
\[
 I\le(3\cdot10^{-22})^2+\pi\rho^2\exp(-5000)<10^{-42}.
\]
Apply [WP2](THREE_CELL_NEAR_ONE_WEIGHTED_TRIPOD_PINNING.md)
to the profile equal to the partition inside and the
interpolating tripod outside, with \(Q=2R\).
The physical vertex has norm below .02. The guards hold
since \((.03e+e^2Q)Q^2<10^{-13}\) and \(.03eQ+e^2Q^2<1/4\).
Exactly as in RJ1, FA1 and AG1 bound the relative cut by
\(420e\) times changed area plus \(32I\), after removing
the weight. Thus QJ6 and MQ2 bound the mismatch area on
every radius-five disk inside the circle by
\[
            20000(420\cdot3000 eQ^2+\sqrt{32IQ})<1/2000 .
\]
This covers all points of the cluster since \(a/e=.03R\).
The two-row score test of RJ1 gives score errors below
\(10^{-4}\), contrast gradient errors below .01 and
singular value above \(1/3\) in noise units at every
adjusted triple. They are all within .05 of the same
model apex and have the same orientation. The degree
already obtained now gives exactly one. Every point in the
cluster is within ten of this tie by the three sector
tails of JL1.

Repeat (4) with the covering started at \(p\). This center
must survive by (5). For its contribution to the integral
over \(G\) replace \(a\) by \(10e\). No other covering
radius changes. Hence \(y\le1340e+.08y\), and some outcome
has \(Y\le3000e\), giving \(L(A)\le10^6e\) by (4).
This proves BNE2.

## From the maximizer to the value comparison

In this frame \(L(A)\le10^{-47}\). The radius-\(10^{-7}\)
area test with coefficient .26 excludes depth one through
radius 12 using density above \(8\cdot10^{-33}\) and
depth .01 through 7.11 using density above \(10^{-13}\).
At \(p\) first exclude depth at least \(10^{-7}\) using
radius \(10^{-8}\). Then any depth \(d\ge10^{-13}\)
would cost at least \(.9(.1)d^3/2000\) by the disk of
radius \(d/10\). Hence \(|p|<2\cdot10^{-13}\).

The [UA2](THREE_CELL_UNIFORM_ARM_COMPARISON.md#a-translation-price-estimate)
clipped midpoint bound with \(\sqrt{d(A,T)}+e<4\cdot10^{-12}\)
and \(e>10^{-65}\) bounds the normalized first moment of
disagreement by \(8\cdot10^{-8}\). Thus the price span is
below \(10^{-6}h\). The same pure seeds, binary tubes and
remote repair of UA3 apply with these two depth tests.
There are three proper arms of distinct pair tags and
at most additional binary components.

If the claimed interval failed, JL3 and
[AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md) would supply
a rightmost failure with a nonsimplex maximizer and fixed
partition derivative \(S'_r(A)\le S'_r(T)\). Dimension
reduction by Heilman–Tarter puts it in the plane.
The preceding arms and location meet all hypotheses of
UA1, which together with OA2 contradicts the derivative
comparison. This proves BNE3.

The argument still requires an intermediate window. At
\(e\) of order \(10^{-4}\) even \(eR\) is too large for
flattening, and the term \(eQ^2\) in the final pinning
estimate is uncontrolled. The value comparison on the band
from \(\arcsin(.0001)\) to twice this angle remains open.

## Replay

Run the following with python-flint and assertions enabled.

    python3 research/plurality-stability/check_three_cell_binary_normal_energy.py

This checks directed numerical margins. The geometric,
variational and continuation arguments require the proofs
above and the linked inputs.
