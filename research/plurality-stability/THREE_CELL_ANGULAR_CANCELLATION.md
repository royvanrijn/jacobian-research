# Angular cancellation in a Gaussian tripod comparison

Let \(r\) be the correlation, \(e=\sqrt{2(1-r)}\),
\(h=\sqrt{1-r^2}\), \(f=\phi(0)\) for the standard normal density
\(\phi\), and \(\rho\) the standard planar Gaussian density. Set
\[
            g=5\cdot10^{-9},\qquad a=38000,\qquad b=56000 .
\]
For an ordinary balanced planar three-cell maximizer and
\(0<e\le g\) the following estimates hold.

* **ACA1.** A three-jump disk replacement has a choice of vertex
  for which the density correction on the interior spokes is
  quadratic in the physical radius, uniformly over the jump angles.
* **ACA2.** At every adjusted triple tie in \(B_{6.3}\) there
  is a tripod fit with \(H\in[a,b]\) in noise units and positive
  signed mixed integral \(I_+<.163\).
* **ACA3.** All such ties are regular and separated by more
  than \(36000e\).
* **ACA4.** For
  \[
                          1-1.25\cdot10^{-17}\le r<1
  \]
  the regular three-cell simplex cylinder uniquely maximizes
  balanced Gaussian noise stability in each dimension \(d\ge2\),
  up to orthogonal maps, permutations and null sets. The
  balanced low-influence voting bound follows at each fixed rate.

The local theorem needs a smaller disk than the final perimeter
comparison. At a derivative contact a first clipping gives
enough control of the actual maximizer to exclude distant ties.
A second clipping then has a much smaller boundary cost. This
separates the radius needed for the local estimates from the
radius needed for precise localization of the surviving junction.

## ACA1. Moving the vertex absorbs the first angular moment

Use [TSA2](THREE_CELL_TWO_SIDED_ANCHORS.md#tsa2-keeping-the-radial-weight-in-the-search)
in coordinates \(p+ex\), \(|p|\le6.3\). Normalize the midpoint
density at \(p\). Write \(\sigma^2=1-e^2/4,\ P=p/\sigma^2\),
so \(|P|<6.31\). Let \(a\le q\le R=22b+1000\) and put
\(A=6.31eq\). Consider straight segments from \(qz\) to \(qy_i\)
in the closed radius-\(q\) disk, with unit jump directions \(y_i\).
Put
\[
 l_i=|y_i-z|,\qquad k=\sum l_i,\qquad
 M=\tfrac12\sum l_i(z+y_i).
\]
For \(k\le3\) their contribution to the ordered crossing bound is
at most
\[
              2fq\big(k-eqP\cdot M+1.61A^2\big).              \tag{1}
\]

Indeed, for displacement \(d\) a segment of unit normal \(n_i\)
sweeps midpoints
\(q((1-t)z+ty_i)+\alpha d\) with Jacobian \(ql_i|n_i\cdot d|\),
\(0\le t\le1,\ |\alpha|\le1/2\). Count crossings with multiplicity
and extend this nonnegative integral to every displacement.
Drop the nonpositive quadratic part of the midpoint exponent.
For standard planar Gaussian \(d\), translation gives
\[
 \mathbb E |n_i\cdot d|\exp(-\alpha eP\cdot d)
 \le 2f\exp(A_0^2/2)(1+A_0^2/2)\le2f(1+20e^2),
 \qquad A_0=6.31e/2 .
\]
Here \(\mathbb E|N+v|\le2f+fv^2\) by the second derivative
for standard normal \(N\). For the remaining exponential the
argument has magnitude at most \(A<.041\). Its upper Taylor
error is at most \(\exp(.041)A^2/2\). Integration of the
linear term gives \(M\), and
\(3(\exp(.041)/2+20(1.05)/(6.31a)^2)<1.61\).
The exponential estimate at \(g\) suffices by convexity in \(e^2\).

For three distinct jumps let \(W=\sum y_i\) and use \(z=W/3\).
This is an interior point. The tangent at one to the square root
and \(|l_i-1|\le |z|\) give
\[
 k\le 3-|W|^2/6,\qquad
 |M|\le (|W|+3|z|+k|z|)/2\le1.5|W|.
\]
Maximizing \(-|W|^2/6+1.5A|W|\) costs \(3.375 A^2\).
Consequently the interior bound is at most
\[
                              2fq(3+5A^2).                    \tag{2}
\]
For fewer jumps use at most two centered radii. For an exterior
error at most \(T\) in [TRF (3)](THREE_CELL_TRANSVERSE_REFITTING.md#a-first-fit-in-a-prescribed-range)
add \((1+6.6eq)(2T+2f\,80)+10^{-40}\) as in TSA2.
Indeed through displacement 20 continue the trace radially
and count mismatched exterior endpoints in both orders. At
most four rays add length 80, reduced to 60 for three.
The omitted displacements through 32 have the same weight
bound, and those beyond 32 cost at most
\(8\pi R^2\exp(130-512)\).

## ACA2. Selecting the comparison circle

Use [PSC2](THREE_CELL_PAIRED_SECTOR_CHANGES.md#psc2-a-second-choice-of-the-cuts-on-the-circle)
and [SAH2](THREE_CELL_SECTOR_ANCHORS.md#sah2-selecting-the-comparison-disk)
for the unweighted ordered unit cut \(K(q)\) touching \(B_q\)
and circular energy. The [PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md)
prices still give posterior above .331 at winners. Here
\(g(R+40)<.0062\). Through 3000 use the SAH2 lower cut proof
unchanged. Above 3000 use factors .96 and 1.041 by the log
bound \(6.4(.0062)+.0001\), with the usual upper allowance
\(.0001|d|\) in [SE (1)–(2)](THREE_CELL_SECTOR_ESCAPE.md#a-density-estimate-from-radial-cuts).
The slope from 200 gives area above \(.20q^2\) and same-label
flux above \(.19q\). Through displacement 20 use 1.042, with
\[
         .001+1.042(3(.04)+2\pi(1+20/3000)(.009))<.19 .
\]
Thus the radial mean lengths exceed \(.04q\), the pointwise
circular bounds of SAH2 (5) persist, and \(K(q)\ge6fq-660\)
through \(R\).

For \(2900\le q\le R\) the midpoint error through displacement
32 is at most \(6.6eq<.041\), by the exponent
\(6.31eq(1+20/2900)\). The mass cost is at most \(.63e\)
per changed area. For original pairs let \(s\) be the smaller
endpoint radius. The weight is at least \(1-6.4e(s+16)\)
through displacement 32. Integrating \(q-s\) as in TSA2 (5),
the weighted cut \(K'_{\rm wt}\) after replacement satisfies
\[
 (1-6.4e(q+16))K(q)+6.4e(3fq^2-660q)
       \le K'_{\rm wt}+.63\pi e q^2+10^{-99}.                 \tag{3}
\]
The three constant fills average to disagreement \(2/3\)
across the boundary. Reflection gives multiplier at most
\(\cosh(.041)<1.001\). Inserting in (3) gives
\[
 K(q)/q\le
 \frac{1.001(2f)(4\pi/3)+.63\pi gR-6.4g(3fR-660)+10^{-99}}
      {1-6.4g(R+16)}<3.45 .
\]
In the numerator the net coefficient of \(eq\) is positive.
Thus the clock mismatch and variation integrals through
radius \(q\ge b\) in the search are bounded by \(8.34q,4.34q\),
respectively, allowing 40 extra units as in SAH2 (4).

Write \(B_C(q,T)=80+(2T+1+Cgq^2)/(2f)\).
For \(q\ge5.24b\) the PSC2 four-jump filling with \(T=8500\)
costs at most \(2f(3.465q+80)+17001<2.85q\) before weighting.
Use multiplier \(1+6.6eq\) in (3). This gives
\(K(q)/(2f)\le3.465q+B_{34}(q,8500)\).
For at most three jumps and \(T\le2000\), (2)–(3) give
\(K(q)/(2f)\le3q+B_{13}(q,T)\). Indeed with \(V=4000+2f\,80\)
the extra coefficient required is at most
\[
 \frac{6.4(1+16/a)(6f+(V+1)/a)-6.4(3f-660/a)
       +.63\pi+6.6V/a+10f(6.31)^2gR}
      {1-6.4g(R+16)}<13 .
\]

Use the four PSC2 searches with the same confidences and
integrated exterior costs \(365,74,29\). In the first search
take the lower endpoint \(l=5.24b\) and allowance 8500.
For the second use \(w=1.44b\). The changed tests are
\[
 \begin{split}
 1.34(22b)+2000&<1.89(22b-l-365(22b)/8500),\\
 .465q+B_{34}(q,8500)+1600+300\log(q/w)
      &<.90(q-w-200-74q/2000)\qquad(l\le q\le22b).
 \end{split}
\]
The second difference is convex since \(68g/(2f)>300/l^2\).
Use \(B_{13}\) throughout the remaining tests of PSC2,
including the three successive upper cutoffs \(8b,3b,2b\)
and final allowance 210. Thus PSC2 gives sorting excess
\(D<.218\) and mismatch below 1.41 on the two shells.

For the variable vertex test at \(q=H\), use \(K(H)\ge6fH-660\)
directly in (3), with (1), exterior cost \(T\le1.26(1.41)\)
and extension 60. For every trial with \(k\le3\) this gives
\[
 \begin{split}
 3-k&\le D_0+6.31gb|M|,\\
 D_0&=\frac{660+2f\,60+8}{2fa}+1.61(6.31gb)^2\\
 &\quad+\frac{gb}{2f}\left(6.4(1+16/a)6f-6.4(3f-660/a)
                +.63\pi+6.6(2f\,60+7)/a\right).
 \end{split}
\]
At \(z=W/3\) this forces \(|W|<.45\) by the quadratic test
at .45. Hence every pair sum has norm below \(1.45<2\cos(.75)\).
As in PSC2 every gap lies between 1.5 and \(\pi\), giving
an interior minimizing vertex with regular directions \(d_i\).
There \(y_i=z+l_i d_i\) and \(\sum d_i=0\), so
\(|W|\le6|z|\) and \(|M|\le6|z|\).
By [SRB3](THREE_CELL_SHARED_RADIAL_BUDGET.md),
\(3-k\ge.75|z|^2\), forcing \(|z|<.205\) by the test at .205.
Both tests apply before and after the second choice of marks.
The unchanged transfer estimate PSC2 (5) gives \(I_+<.163\).

## ACA3. Refitting on the smaller disk

Let \(J\) be the ordered relative cut of the splice from
[TSA3](THREE_CELL_TWO_SIDED_ANCHORS.md#tsa3-motion-and-binary-sections),
\(m\) its changed area, \(Q=qH\) its support radius about
the fitted vertex, and \(E=\sqrt{J/H}\). Throughout \(Q\ge3000\).
The TSA1 estimate used here is
\[
             m\le3.1Q^{3/2}\sqrt J+BQJ
\]
with \(B=160\) always and \(B=115\) for \(J\le.0004Q\).
For the latter use the same increasing upper bound in TSA1
through \(z=.02\), comparing each right endpoint of mesh
.0001 against \(3.1+115z\) at the left endpoint.

By [SRB2 (4)](THREE_CELL_SHARED_RADIAL_BUDGET.md#srb2-the-weighted-cost-of-a-comparison)
and TSA3 the comparison is
\[
                   .99J\le5.75em+4.04I_++10^{-14}.            \tag{4}
\]
Indeed the vertex lies within \(2b\) noise units of \(p\),
so its physical norm divided by \(\sigma^2\) is below 6.31.
On the projected disk of radius \(4b\) the weight lies between
.99 and 1.008. The gradient coefficients along the vertex
direction and for the residual are \(6.4,.0013\) in units
of \(e\). With the Hessian bound \(300e^2\) and local mass
cost \(.61e\), use \(6.4(2f)+.006\sqrt{\pi/2}+.61<5.75\).
Keep the TSA3 tails at 11 and 32.

### A second use of the first fit

Initially take \(q=1.21\) by ACA2. After locating the vertex
within \(.111H\) of \(p\), apply (4) and the area estimate
again with \(q=1.111\) to exactly the same splice. No further
mixed term is needed. Thereafter use \(q=.87/.45\).

At each step first obtain \(J<.0004Q,\ E<.011\) as detailed
below, so \(\ell<.511\) in TSA1. Use the negative projection
argument of [PSC3](THREE_CELL_PAIRED_SECTOR_CHANGES.md#psc3-sector-exclusion-from-a-single-negative-projection)
with a winner disk of radius \(tH\), \(t=.0294\) for the
initial fit and first refit and \(t=.04\) for the rest.
Use \(D_s\le.00008H\) in TSA1 (4). The height and area tests
are now
\[
 \begin{split}
 \frac{145E}{\sqrt q H}+\frac{1500E^2}{qH}
 +4.68\sqrt{.511q}\,E+17.3E^2+2.5\sqrt{.00008/H}+.0008
 &<.096\sqrt3/2-t,\\
 2t(12500/H+20)E^2+\sqrt{40t}\,E/H&<\alpha t^2 .
 \end{split}
\]
Indeed the new exceptional sections cost length at most
\(12500J/H\), and the outer errors use RSO3 (7a) as before.
Both radii are below \(.096H/2\), so the entire disk has
negative projection. Use the same winner fractions
\(\alpha=.008,.06,.15\) starting at radii 55, 130, 300.
Thus the sector exclusion .096 on \(B_{.96H}(p)\), vertex
offset .111 and tie localization .222 hold in units of \(H\).

Keep all four TSA3 cuts, at sections between \(.57H,.78H\)
and cap radius \(.81H\), with \(H'=.45H\). The right pins
of TSA3 still give center bounds \(4.3EH,3.3EH\) and slope
bounds \(8E,6E\) on the first and later cuts. The simultaneous
intercept estimate gives motion below \(.06H\). In the
geometry tests replace .009 by .011, in particular
\[
 .56(.45)-.06-8(.011)>.096,\qquad .06+8(.011)<.20 .
\]
Thus the spectator remains absent on the required later
sections and circular crossings pay nothing.

### Costs of selecting a section

On the first cut keep the TSA3 exclusions, with available
fraction \(D=.209-630E^2\). For lags through .5 the estimate
TSA1 (3) gives \(m_0\le1+5.25Z\), using
\(\sqrt{Z/k}\le1+Z/(4k)\) and the endpoint bounds on \(k,c\).
The [SRB4 difference estimate](THREE_CELL_SHARED_RADIAL_BUDGET.md#large-deviations-of-a-full-fiber)
therefore becomes \(3S_i+21Z+8\).
For the [STX2 center chain](THREE_CELL_SIGNED_TRANSFERS.md#combining-all-the-lags-before-cauchyschwarz)
the linear coefficient from TSA1 (3) is at most
\(7.5\pi/(2c(1))<27\), by the STX2 bound on
\(A(l)\exp(2l^2)\). The square root term is unchanged.
The total linear coefficient is below
\(20+2(11)+8(7)+4(42)+27+1=294\).

For binary sections use TSA3's original-density inversion
bound. At a single error \(\delta_s\ge4\), [RSO1 (1)](THREE_CELL_RADIAL_SORTING.md)
gives \(E_\phi(s)\ge4\int_0^2 t\phi(t)dt=4(f-\phi(2))\).
Both lag directions through three are available on every
half-unit cell meeting the 11-neighborhood of a candidate
section, since \(.01H>23\). Thus the length with error at
least four there is at most \(.74J\), using
\((1-2\phi(3)/3)4(f-\phi(2))>1/.74\).
Discarding the 11-neighborhoods of cells with more than
half such points costs at most \(90(.74)J<70J\).
The capped square at one costs \(3J\) as in TSA3, excess
up to eight costs \(7(3)J\), and the STX2 binary difference
estimate against the good subset costs \(48J\) above eight.

For the binary center use TSA1 (3) at zero width difference,
with zero tangent shift, \(k_0(l)=2f\phi(l)\) and
\(c_0=1/(2f)\). Indeed the center slack is exactly
\(2\phi(l)(\mathbb E|N+u|-\mathbb E|N|)\) in this case.
In the STX2 averaging argument use the whole lag in one step,
so the weight is \(2\phi(l)\) on \([0,11]\).
Then \(\int (2\phi)^2/k_0\le1/f<2.51\) and
\(\sup 2\phi/(2c_0k_0)=1\). This gives linear coefficient
\(21+48+1=70\) including the sorting costs.

Thus in the first and subsequent choices, respectively, use
\[
 \begin{array}{ll}
 D=.209-630E^2,&c=\sqrt{40/D}+\sqrt{21/D}+6.4+294E/D,\\
 D=.209-70E^2,&c=\sqrt{3/D}+\sqrt{2.51/D}+4.8+70E/D .
 \end{array}
\]
The three independent choices give \(4.04I'_+\le3.03c^2 E^2\)
as in [TRF (8)–(10)](THREE_CELL_TRANSVERSE_REFITTING.md).

### Verification of the recursion

Partition \([a,b]\) into intervals \([l,u]\) of length 100.
Take \(P_0=4.04(.163)\) for both tests of the first fit.
At each stage check \(ql>3000\) and put
\[
 R_B(x)=(.99-5.75Bguq)x^2-5.75(3.1)guq^{3/2}x,\qquad
 C=(P_0+10^{-14})/l .
\]
By (4), \(R_{160}(E)\le C\).
The test \(R_{160}(\sqrt{.0004q})>C\) gives \(J<.0004Q\).
Use the positive root of \(R_{115}(x)=C\) as upper bound on
\(E\) in all tests. At each recut set \(P_0=3.03c^2 E^2\)
with this bound and scale both endpoints by .45.

After four recuts \(E\sqrt u<.070\), so the inversion estimate
of [MO3](THREE_CELL_MOMENT_ORIENTATION.md#the-final-disk)
is at most \(2f\sqrt{14}(.070)^2/(1-g^2/4)^{3/2}<.015\).
The radius-five observations fit since all terminal ties in
the observation disk are within \(.222H\) of \(p\).
The orientation and degree argument of TSA3 gives uniqueness
at the last stage, hence throughout by \(.222<.96(.45)\).
Now \(.96a>36000\), proving ACA3.

## ACA4. Two clipping radii at a contact

Use [TSA4](THREE_CELL_TWO_SIDED_ANCHORS.md#tsa4-the-added-contact-band)
through \(e=2.5\cdot10^{-9}\). In the added band suppose a
balanced planar maximizer satisfies \(S'_r(A)\le S'_r(T)\)
at fixed partitions. With the notation of
[STX3](THREE_CELL_SIGNED_TRANSFERS.md#stx3-interactions-at-every-separated-junction)
clip to one exterior label at a generic radius in \((s,s+.01)\).
Write \(P\) for clipped perimeter, \(m\) for mass error,
\(P_*=3f/2\), \(W\) for the sum of junction densities through
the clipping radius plus \(16h\), and \(Y\) for the larger of
linear regret and tilt of the clipping. Put \(d_0=36000e\).
We use the rows in order.

| \(s\) | Rim allowance \(z\) | Base error \(b_0\) | Slack | Upper bound on \(Y\) |
| ---: | ---: | ---: | ---: | ---: |
| 6.2 | \(3\cdot10^{-9}\) | \(3\cdot10^{-8}\) | \(10^{-9}\) | \(3\cdot10^{-6}\) |
| 8.9 | 0 | \(1.6\cdot10^{-13}\) | \(5\cdot10^{-15}\) | \(1.4\cdot10^{-11}\) |

In the first row continue paths to a generic radius between
6.25 and 6.3. In the second use the STX3 continuation between
8.95 and 9 **after** showing all ties are in \(B_{.14}\).
Thus ACA3 supplies spacing and regularity for both uses.

### The common estimates

We claim
\[
 \begin{split}
 W&\le f^2+z/h+2150Y/d_0,\\
 P-P_*+12m^2&\le\epsilon
       =b_0+\kappa h(W-f^2)+1000h^2W,\qquad 0<\kappa<.49 .
 \end{split}                                                    \tag{5}
\]
In row one the disjoint radius-\(d_0/2\) disks at norms above
6.15 lie outside 6.14, giving the rim bound by
\[
 \frac{4(1.001)\exp(-6.14^2/2)}{\pi(36000)^2(2.5\cdot10^{-9})}
          <3\cdot10^{-9}.
\]
In row two there are no such centers. For the remaining centers
use [SAH4 (9)](THREE_CELL_SECTOR_ANCHORS.md#packing-across-different-scales)
with \(\tau=.45\sqrt{d_0}<.00605\).
Take the nearest partner in the counted set at distance \(d\)
if \(d\le2\tau\) or if the center is in \(B_{.1}\) and \(d\le.2\).
Use the SAH4 winner table formula with the following rows.

| Radius at most | Minimum radius in noise units | Log coefficient | Factors | Area fraction |
| ---: | ---: | ---: | ---: | ---: |
| .00146 | 4300 | 6.4 | .99, 1.01 | .25 |
| .024 | 4300 | .4 | .99, 1.01 | .25 |
| .00605 | 38000 | 6.4 | .96, 1.041 | .20 |

The first two rows cover the two radius-\(.12d\) disks in
the respective cases. The midpoint disk in
[CSX1](THREE_CELL_CROSSING_STRIPS.md#csx1-exits-on-crossing-lines)
is inside the clip with density at least .89 times the
center density, since \(6.15+1.18(2\tau)<6.20\) and
\(.1+1.18(.2)<.34\). Thus the paired contribution is below
\(1820Y/d_0\). There is at most one unpaired center within
.1. The rest have disjoint radius-\(\tau\) disks, covered
by row three. Their coefficient is at most
\[
      1/((\sqrt3/20-.00605)(.20)(.95)(.45)^2)<330 .
\]
This proves the first inequality of (5).

For the second use the TSA4 packing at radius 17900,
\(hW<.48/41500\), by ACA2's lower cut and spacing.
Keep the same six cross terms on squares of side \(16h\)
and use the STX3 multiplier \(1-10000h^2-10^{-55}\).
All counted centers have norm below nine. The interior
perimeter is below .61 as before. With \(u_s=\exp(-s^2/2)\)
the seam, mass and multiplier loss are at most
\[
        (s+.01)u_s+24u_s^2+.61(10000g^2+10^{-55}),
\]
below \(b_0\) by the indicated slack. The coefficient
\(\kappa=(3f^3-C_*/h)/f^2\) and quadratic remainder are
as in STX3, using \(h>2.49\cdot10^{-9}\).

Let \(D,L,y\) be the clipped first Hermite deficit, regret
and traceless norm. By [CN1](THREE_CELL_CONDITIONAL_NORMALS.md)
and SAH4, \(0\le D\le200\epsilon/11,\ L\le14D\),
\(D=(2P_*-L)L-y^2\), and \(\epsilon\) exceeds the slack.
For \(ty<.08\) the translated support bound is
\(L\ge(t-.09t^2)y^2-.08(2f)u_s\).
Dividing the error by \(t-.09t^2\) costs below
\(.01\epsilon\) at both tested values of \(t\). In the first
row use \(\epsilon\ge b_0-.49gf^2\) for this step.
Use \(\epsilon\le b_0+(.49+1000g)(.48)/41500\) and
\(y^2\le2P_* L\) for the domain checks. First \(t=1.8\)
gives \(D+.01\epsilon\ge.52L\), hence \(Y\le36\epsilon\).
Then \(t=4.5\) gives \(D+.01\epsilon\ge.82L\), hence
\(Y\le24\epsilon\). Substituting (5) gives
\[
 (1-24(.49+1000g)2150/36000)Y
          \le24(b_0+1000g^2 f^2+(.49+1000g)z).
\]
The coefficient returned to the right is below .71. This
proves the displayed bounds for each row when available.

### Passing from the first row to the second

The original maximizer in the first clipped frame has regret
below \(3.03\cdot10^{-6}\). Indeed each changed point costs
at most its radius since pairwise score differences have unit
gradient. The tail integral is bounded by
\((6.2+1/6.2)\exp(-6.2^2/2)<3\cdot10^{-8}\).

Use the [MR2 winner-depth proof](THREE_CELL_RATIO_REGRET.md#from-the-first-regret-bound-to-three-proper-arms)
only through its omission of a label on each radius-\(3h\)
ball about \(rx\) for \(|x|\ge.14\). The ten depth tests
use \(e\le10^{-8}\), regret at most \(4.2\cdot10^{-6}\)
and maximality. The pure-ball propagation uses the unconditional
PRJ2 price span below \(.285h\), and the wedge deletion uses
the one-label comparison ILC1. These steps precede the
two-step hypothesis in the receiver count. At a triple tie
every posterior exceeds .331, whereas the omitted label has
posterior at most \(\exp(-9/2)\). Hence **all** adjusted triple
ties lie in \(B_{.14}\). This justifies row two without
invoking RT2 or assuming two-step disagreement control.

### Finishing the contact

Use the second row in its own frame. The junction weight
aside from the possible survivor is at most
\(2150Y/(36000h)<\rho((.1,0))\). The SAH4 radius-.03
and .04 tests still give winner gaps below .08 on \(B_1\)
and .136 on \(B_{4.51}\). The [STT2](THREE_CELL_SEPARATED_TRIPLE_TIES.md)
covering gives existence in \(B_{.1}\), and the latter gap
excludes other ties through 4.51. At radius \(10^{-6}\ge200e\)
the SAH2 slope .51 from 62 gives area fraction above .10.
Thus the projection length exceeds \(.035\cdot10^{-6}>2Y/.14\)
and \(\sqrt{2Y}(\sqrt{8.01}+\sqrt{2.33})<.000059\).
As in TSA4 the [SRB5 strip](THREE_CELL_SHARED_RADIAL_BUDGET.md#using-the-distribution-of-gaps-on-a-strip)
puts the junction within .00007. Since all ties were already
confined to \(B_{.14}\), [FR2](THREE_CELL_FINITE_ARM_RIGIDITY.md)
applies directly.

By [AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md) and
[Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583)
this excludes strict and equality failures outside the orbit
in every admissible dimension. Here \(g^2/2=1.25\cdot10^{-17}\).
The [fixed-rate voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md)
and [compact real-power openness](REAL_POWER_TRIPOD_PHASES.md)
apply with no uniform power width claimed up to one.

## Checks and limitations

Run with assertions enabled and python-flint installed

    python3 check_three_cell_angular_cancellation.py
    python3 check_three_cell_two_sided_anchors.py
    python3 check_three_cell_paired_sector_changes.py
    python3 check_three_cell_ratio_regret.py

The [directed arithmetic](check_three_cell_angular_cancellation.py)
checks the scalar margins including both support tests, every
recut and both clipping radii. See [TSA1–TSA4](THREE_CELL_TWO_SIDED_ANCHORS.md)
for the supporting estimates. These are internal checks. The
geometric arguments and transfers require mathematical review.

The [remaining unrestricted interval](THREE_CELL_COVERAGE.md)
is \((.9335,1-1.25\cdot10^{-17})\). The cancellation in (2)
controls the replacement. The original cut still pays a linear
density error in (3) and the localized comparison (4) still
charges the full changed area. Both losses matter at larger noise.
