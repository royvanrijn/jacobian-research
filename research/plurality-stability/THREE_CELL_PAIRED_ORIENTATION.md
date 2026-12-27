# Paired inversions and the orientation of a Gaussian triple tie

Write \(\phi,\Phi\) for the standard normal density and cdf,
\(f=\phi(0)\), and \(\eta(t)=\exp(-t^2)/\sqrt\pi\).
The orientation argument below applies to arbitrary measurable
partitions. At a putative reversal two labels compete for the
same allowance on their common normal. Keeping this constraint
and both of their other projections improves the sufficient
relative-cut threshold in [MO1](THREE_CELL_MOMENT_ORIENTATION.md)
from .005 to .026.

* **POI1.** On a binary line the inversion energy \(E\) of MO1
  controls the first moment by \(d\ge1.59m(1-m)-.82E\).
* **POI2.** At any planar Gaussian observation with all probabilities
  at least .33, the three paired bounds \(D_{ij}+D_{ji}\le.0779\)
  in MO1 notation imply positive orientation. For a compact
  modification of the tripod in unit noise coordinates, \(J\le.026\)
  suffices, and at most \(116J\) disjoint radius-five observation
  disks with these probabilities can have nonpositive orientation.
* **POI3.** For \(0<e=\sqrt{2(1-r)}\le g=2.7\cdot10^{-8}\),
  adjusted triple ties in \(B_{6.3}\) of every ordinary balanced
  planar three-cell maximizer are regular and separated by more
  than \(17300e\). No contact or topology hypothesis is needed.
* **POI4.** For all ordinary measurable balanced Gaussian
  three-cell partitions in \(d\ge2\) and
  \[
                          1-3.645\cdot10^{-16}\le r<1
  \]
  the regular simplex cylinder is uniquely optimal up to
  orthogonal transformations, label permutations and null sets.

## POI1. Retaining part of the one-sided inversions

Let \(U\) be a binary indicator on the line equal to an increasing
step outside a compact set. Put
\[
 m=\int U\phi,\qquad d=\int xU(x)\phi(x)dx,\qquad
 E=4\iint_{x<y} U(x)(1-U(y))\eta(y-x)dx\,dy.
\]
Write \(z\) for the threshold of the Lebesgue mass-matching step.
Let \(X(v),Y(v)\), \(0<v<u\), be the increasing distance quantiles
from \(z\) of the excess on the left and holes on the right,
both of mass \(u\). They are at least \(v\), and their image
measures have density bounded by one.

Put \(I(u)=\int_0^u\int_0^u\eta(v+w)dv\,dw\),
\(R_u(t)=\eta(u+\max(t,.708))\). We claim
\[
 E/4\ \ge\ I(u)+\int_0^u\left(\int_v^{X(v)}R_u(t)dt+
                              \int_v^{Y(v)}R_u(t)dt\right)dv.       \tag{1}
\]
As in [RSO1](THREE_CELL_RADIAL_SORTING.md#sorting-one-transition),
the same-side inversions alone pay the two inner integrals
with density \(\eta(t)\). For example, between the left excess
point and \(z\) at most \(v\) of the length is excess. The
cross integral has density \(\eta(X(v)+Y(w))\). Replace first
\(X(v)\) by \(v\) and then \(Y(w)\) by \(w\). In either
replacement the cost per unit distance, evaluated at \(t\),
is at most
\[
        \sup_{a\ge t}\int_a^{a+u}2s\eta(s)\,ds
                         \le\eta(t)-R_u(t).
\]
Indeed \(2s\eta(s)\) is unimodal for \(s\ge0\), so its largest
integral against any density at most one with total mass \(u\)
on \([t,\infty)\) is achieved on an interval, by taking a
superlevel set there. The maximizing left endpoint can be
taken at most \(\max(t,.708)\), since the mode is \(1/\sqrt2\).
This gives (1) even when the image of the other quantile has
gaps.

### A scalar envelope

Set \(c=1.59,\ B=3.28,\ H=.76/.55\). For the mass \(m_0\)
of the matching Gaussian step, put
\(G(x)=(c(1-2m_0)-x)\phi(x)\). The step obeys
\(d_0\ge c m_0(1-m_0)\) by
[MO1 (2)](THREE_CELL_MOMENT_ORIENTATION.md#a-one-dimensional-estimate-linear-in-the-inversion-cost).
Concavity bounds \(cm(1-m)-d\) above by
\[
 \int_0^u [G(z-X(v))-G(z+Y(v))]\,dv
       \le\int_0^u\min(.55(X(v)+Y(v)),.76)\,dv .
\]
Indeed \(-G'(x)\le(1+c|x|-x^2)\phi(x)<.55\), checked on
mesh .001 up to three, beyond which the polynomial is negative.
Oscillation is convex in the constant coefficient in \(G\),
so use the two endpoints \(\pm c\), equal by reflection. The
two roots of \(x^2-cx-1\) give oscillation below .76.

Subtract \(B\) times the two inner integrals in (1). For
a given sum \(X+Y\), the smallest subtraction occurs with one
distance equal to \(v\), by concavity of the integral of a
decreasing function. Up to the cap the remaining expression
is convex in the sum; beyond the cap it decreases. Thus it
is bounded above by
\[
 F_u(v)=
 \begin{cases}
 \max\{1.10v,\ .76-B\int_v^{H-v}R_u(t)dt\},&2v\le H,\\
 .76,&2v>H.
 \end{cases}
\]
For \(u\le1.08\) we have
\[
                     \int_0^u F_u(v)dv\le B I(u).                 \tag{2}
\]
For \(u\le.1\), the integral of \(R_u\) from \(v\) to \(H-v\)
is at least \(.608\eta(.808)+\int_{.808}^{H}\eta\), paying
even \(.55H/B\). Thus the first branch gives \(1.10v\),
and \(B\eta(.4)>.55\) suffices for (2).
For the rest, \(F_u(v)\) increases in both variables. Use
mesh .001, evaluating the upper integral at the right \(u\)
endpoint by right rectangles, and \(I\) at the left endpoint.
In the subtraction shorten \(H\) to 1.381 for \(v\le.690\).
The exact formula is
\[
 I(u)=\frac{1-2e^{-u^2}+e^{-4u^2}}{2\sqrt\pi}
         +u(\operatorname{erf}(2u)-\operatorname{erf}(u)).
\]
For \(u\ge1.08\), \(f+c/4<BI(1.08)\) suffices directly.
These tests, including the zero case, give \(cm(1-m)-d\le BE/4\).

## POI2. The paired test

Let \(c_i\) be the unit bisectors of the reference tripod divided
by \(\sqrt3\), \(p_i,b_i\) the probabilities and first moments
at a standard planar observation, and \(D_{ij}\) the radius-five
inversions of [MO1 (1)](THREE_CELL_MOMENT_ORIENTATION.md#mo1-a-local-orientation-test)
for label \(i\) increasing in direction \(c_i-c_j\). Write
\[
        \epsilon_{ij}=.82D_{ij}+.00003,\qquad
        \epsilon_{ij}+\epsilon_{ji}\le .064 .
\]
The second inequality follows from the paired hypothesis.
As \(.33\le p_i\le.34\), projection onto the direction of
\(b_i\) and the upper tail of the same mass give
\(|b_i|\le\phi(.41)<.367\).
For \(x=b_i\cdot(c_i-c_j),\ y=b_i\cdot(c_i-c_k)\) POI1 and
the two-direction variance estimate MO1 (3) give
\[
 x\ge-\epsilon_{ij},\quad y\ge-\epsilon_{ik},\qquad
 x+y-cxy\ge .263-\epsilon_{ij}-\epsilon_{ik}\ge.135 .              \tag{3}
\]
Indeed extend chords by the increasing step as in MO1. The
error in restoring the original indicator is bounded by
\((c+5+1/5)e^{-12.5}<.00003\) in each direction. The constant
uses \(3c(.33)(.67)/4>.263\).

Now \(x+y\ge.135-c(.064)(.367)>0\), so every \(b_i\) lies
within a strict right angle of \(c_i\). If the linear map
\(c_i\mapsto b_i\) has nonpositive determinant, two successive
directions cross or coincide as in MO1. Use the normal
\(c_i-c_j\) and the outward tangent as axes, writing
\(b_i=(-X,u),\ b_j=(-Z,v)\), with \(u,v>0\),
\(u+v\le.367\), and \(Zu\le Xv\). By exchanging the two
labels and reversing the normal if necessary take
\(0\le X\le.064\). Set \(k=\sqrt3/2\) and
\[
        L(x,u)=ku+(1.5-cku)x-cx^2/2 .
\]
These two rows of (3) have left sides \(L(-X,u)\) and
\(L(Z,v)\). In particular \(ku\ge.135\), so \(u>.155\).
On \(Z\le Xv/u\) the second expression increases in \(Z\).
Adding, we obtain
\[
  2(.263)-3(.064)
 \le L(-X,u)+L(Z,v)
 \le k(u+v)+X(v/u-1)(1.5-ck(u+v)).
\]
Here the common pair uses just one allowance, and the two
other terms use one each. If \(v\le u\) this is impossible.
Otherwise \(u\le.1835\), and the first row yields
\(X\le(ku-.135)/(1.5-cku)<.020\). The right side is at most
\(k(.367)+1.5(.020)(.367/.155-2)\), still too small.

For a compact modification, [RSO3 (7a)](THREE_CELL_RADIAL_SORTING.md#sorting-all-fibers-with-one-width-correction)
controls **both** orders on each normal by \(2f\sqrt{14}J\),
below .0779 at \(J=.026\). For disjoint observation disks
sum the six costs as in MO1. Every failure consumes more
than .0779 out of \(6f\sqrt{14}J\), proving the count.

## POI3. Reusing the cost of a failed search

Use [FWI3](THREE_CELL_FORWARD_WIDTH.md#fwi3-the-fit-and-four-recuts)
and [RCS1–RCS2](THREE_CELL_REPEATED_CIRCLE_SEARCH.md) with
\(a=18100,\ b=32800\). For clarity the search bounds are
\[
  w=1.26b,\quad l=4.55b,\quad m=6b,\quad u=12.4b,\quad R=u+1000 .
\]
Keep the FWI3 inner calculation through \(m+1000\) and outer
calculation from \(m\) through \(R\). In fact
\(g(m+1100)<.0062,\ 6.6g(m+1000)<.041,\ 6.6gR<.074\).
The density factors .931 and 1.074 still give the outer
square-root area and flux bounds \(.46q,.185q\). The cut
bounds \(K(q)/q<3.45\) in the inner range and \(<3.545\)
throughout for \(q\ge2900\), the lower cut, and the integrated
exterior error \(\int_b^q N\le5.3q\) hold as before.
Use these rows of the RCS1 variation test, with
\(\delta=M-3+300/q\).

| Jump limit | Confidence loss | Maximum \(N\) | Maximum exterior error | Require \(\delta\) below |
| ---: | ---: | ---: | ---: | ---: |
| 4 | .0025 | 960 | 1750 | 1.974 |
| 3 | .017 | 530 | 650 | .966 |
| 3 | .12 | 89 | 106 | .76 |

Suppose no second-row circle occurs in \([w,m]\). Then
\[
               \int_w^l\delta\ge A_0=.966(l-w-5.3l/530).
\]
Since \(\int_w^u\delta\le1.46u+2000\) by [SAH2 (4)](THREE_CELL_SECTOR_ANCHORS.md#a-pointwise-bound-on-circular-energy),
the test
\[
             1.46u+2000-A_0<1.974(u-l-5.3u/960)
\]
gives a first-row circle \(q\in[l,u]\). This subtracts the
cost already incurred closer to the center.

The four-jump comparison of RCS1 gives
\[
 \int_w^{q-40}\delta\le C(q,w)=.465q+80+
          (3501+35gq^2)/(2f)+1600+300\log(q/w).
\]
Use the two inequalities
\[
 \begin{array}{ll}
 C(q,w)-A_0<1.974(q-l-200-5.3q/960),& m\le q\le u,\\
 C(q,w)<.966(q-w-200-5.3q/530),&l\le q\le m .
 \end{array}
\]
Both differences are convex, so the four endpoint evaluations
suffice. In the first range we may subtract \(A_0\) since
\(q-50>l\). This gives a new first-row circle in \([l,q-50]\).
Repeat until \(q\le m\). The second range then contradicts
the assumed absence. Thus we obtain the second row in
\([w,m]\) without extending the outer density estimates.

For \(B(q,T)\) from [SCM2 (8)](THREE_CELL_SIGNED_CUT_MOMENT.md#integrate-before-bounding-the-jump-angles)
minus 830 use \(g\) in the formula as in RCS1. The FWI3
selection on \([w,2b]\) passes with the new \(m\). On the
last selection use
\[
 B(2b+50,650)+1600+300\log((2b+50)/b)
                   <.76(w-b-200-5.3w/89).
\]
This gives a last-row circle below \(w\) with \(B(w,106)<660\).

### The vertex and the splice

The sorting excess is below .239 as in FWI3. The first
[ACA2 vertex test](THREE_CELL_ANGULAR_CANCELLATION.md#aca2-selecting-the-comparison-circle)
at .64 passes with the new \(g\). At the interior minimizing
vertex \(z\) use the unit jump vectors \(y_i=z+l_i d_i\).
Here \(\sum d_i=0,\ \sum l_i\le3\). The exact midpoint
moment satisfies
\[
 M=\Big(\sum l_i\Big)z+\frac12\sum l_i^2d_i
   =\sum l_i(I-d_i d_i^\top)z .
\]
Indeed \(l_i^2=1-|z|^2-2l_i d_i\cdot z\). Thus \(|M|\le3|z|\).
The improved test \(D_0+3(6.31)gb(.30)<.75(.30)^2\)
applies on both choices of marks, where \(D_0\) uses the
RCS1 allowances. We obtain the same vertex offset below
\(.30H\) and \(I_+<.215\) for \(H\in[a,b]\).

Use [FWI2 (3)](THREE_CELL_FORWARD_WIDTH.md#fwi2-an-unconditional-relative-cut-comparison)
on its splices with \(e\le g,\ e(Q+32)\le.00130\), keeping
the other hypotheses. The midpoint upper bound 1.01, Hessian
bound \(43e^2\), marginal coefficient 6.4 and mixed coefficient
4.04 persist. The retained left coefficient is now .987 by
\(1-1.5(6.32)(.00130)-22(.00130)^2>.987\).
Replace .061 by .079 in both signed envelopes, since
\(60(.00130)<.079\). The same directed mesh gives
\[
 .987J\le eQ(C\sqrt{QJ}+BJ)+4.04I_++10^{-14},                  \tag{4}
\]
where \(C=12.4\), reduced to 11.6 at \(Q\ge20000\).
Use \(B=355\) for all changes, 210 for \(J/Q\le.0009\),
and 195 for \(J/Q\le.0004\).

### Recursion and degree

Keep the RCS2 tables with just these changes.

* In row 1 allow motion .107.
* In row 2 use \(q=.884/.45,\ w=.133,\ v=.154,\ l=.606\),
  now in the notation of the tables.

For the winner disks one can improve the area fraction at
radii \(s>72\) in noise units to
\(((4+.51(s-62))/s)^2\). Indeed \(V\ge100\) from 62 and
[SE (2)](THREE_CELL_SECTOR_ESCAPE.md#a-density-estimate-from-radial-cuts)
gives \(V(s)\ge F(s)=2(.51)\int_{62}^s\sqrt V\).
Thus \(\sqrt{F(72)}\ge\sqrt{2(.51)(10)(10)}>4+10(.51)\),
and \((\sqrt F)'\ge.51\) thereafter. The new fraction
increases in \(s\). Use the old bound at smaller radii.

On each of the 147 original radius intervals compute the
positive root in FWI3 with .987 on the left. First \(B=355\)
gives \(E^2<.0009q\), then 210 gives \(E^2<.0004q\).
Use 195 for the projection, section, motion and nesting tests.
The first binary window and the inherited binary sections
meet the same containment conditions. The unchanged product
updates through four recuts give
\[
                         \sqrt J<.08804 .
\]
Although this bound alone does not meet the old .070 test,
its square is below .026. At any remaining tie use the exact
conditional observation as in [MO3](THREE_CELL_MOMENT_ORIENTATION.md#the-final-disk).
The radius-five disk lies in the retained actual part and
the probabilities exceed .33. The sum for each pair is at most
\(2f\sqrt{14}(.026)/(1-g^2/4)^{3/2}<.0779\), including the
Jacobian from the conditional scale. Hence POI2 gives regularity
and common orientation. The degree and nesting argument of
RCS2 gives exactly one tie in the first observation disk,
proving POI3 since \(.96a>17300\).

## POI4. Charging both directions of the exit test

Let \(2.2\cdot10^{-8}<e\le g\). Take a balanced planar maximizer
with fixed-shape stability derivative at most that of the tripod.
In [DPC3](THREE_CELL_DOUBLE_PROJECTION.md#choosing-directions-independently)
keep the same two choices of direction at each end. Choose
the larger product of projection length and its own exit
coefficient \(c\). In the first family these coefficients
are \(\cos52^\circ,\cos66^\circ\); in the second both are
at least \(\cos38^\circ\). Therefore the two projection products
from DPC3 give, for either family at distance \(d\),
\[
 \max_u 2c(u)\,|\operatorname{proj}_{u^\perp}|
 \ge 2(.18d)\sqrt{.23\sin14^\circ\cos52^\circ\cos66^\circ}
 >.042d .
\]
The projection is of the corresponding label in its radius-
\(.18d\) disk. The intersection estimates hold for every
combination of directions. If the ordinary tilt in either
larger disk were below .042 times the distance, both selected
families would retain positive measure after exit lines were
removed, the same contradiction as in DPC3.

Apply [RCS3](THREE_CELL_REPEATED_CIRCLE_SEARCH.md#rcs3-integrating-the-arclength-loss)
with \(d_0=17300e,\ \tau=.48\sqrt{d_0}\). Now
\(12000e<\tau<.0105\). The three area rows still apply with
12000 in the last row, and the FWI4 rim cost holds. With
the new local tilt bound the paired coefficient is at most
\(15(1.22^2+1/8)/(.84(.042))<690\). The unpaired coefficient
is below \(1/((\sqrt3/20-.0105)(.20)(.93)(.48)^2)<310\).
Thus
\[
                   W\le f^2+z_{\rm rim}/h+1000Y/d_0 .
\]
The integrated surface factor, preliminary packing and loop
exclusion pass at \(g\). In the [STX3 cross terms](THREE_CELL_SIGNED_TRANSFERS.md#stx3-interactions-at-every-separated-junction)
use \(3f(256)\exp(256g)+300(C_*/h)/f^2<569\) and allow one
further unit for the reference tail. Hence in the two clippings
\[
 P-P_*+12m^2\le b_0+\kappa h(W-f^2)+570h^2W .
\]
Keep the FWI4 parameters except for the second base
\(1.6\cdot10^{-14}\). The same four regret iterations give
feedback \(24(.49+570g)1000/17300<.68\), and bounds
\(4\cdot10^{-6}\) and \(9\cdot10^{-12}\) on \(Y\) respectively
when each clipping is available.

After the first clipping the true regret is below
\(4.1\cdot10^{-6}\). The ten depth tests work with .00020
for the initial loss since \(1.36(5000g+.0000015(.2))<.00020\).
The pure directions and wedge argument again exclude all
adjusted triple ties outside \(B_{.14}\), allowing the second
clipping. The two gap tests and the weight aside from the
possible survivor prove existence and uniqueness as in RCS3.
Use radius \(2.7\cdot10^{-6}\ge100e\) for the final
[SRB5 strip](THREE_CELL_SHARED_RADIAL_BUDGET.md#using-the-distribution-of-gaps-on-a-strip).
The projection length suffices and
\[
 \sqrt{2Y}(\sqrt{8.01}+\sqrt{2.33})<.000057,\qquad
                    .000057+.0000027<.0000605 .
\]
Thus the unique regular tie lies within .00007 of zero,
and [FR2](THREE_CELL_FINITE_ARM_RIGIDITY.md) forces the centered
simplex.

Start [AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md) from
[FWI4](THREE_CELL_FORWARD_WIDTH.md#fwi4-contact-and-unrestricted-range).
The contact conclusion excludes both strict and equality failures
outside the orbit on the added band. For three cells and
\(d\ge2,\ 0<r<1\), [Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583)
reduces every maximizer to a planar one. Since
\(g^2/2=3.645\cdot10^{-16}\), POI4 follows.
The [balanced low-influence voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md)
applies at each fixed rate. The [real-power result](REAL_POWER_TRIPOD_PHASES.md)
gives open neighborhoods at power two on compact subsets.

## Checks and limitations

Run with python-flint and assertions enabled.

    python3 check_three_cell_paired_orientation.py
    python3 check_three_cell_forward_width.py
    python3 check_three_cell_repeated_circle_search.py
    python3 check_three_cell_moment_orientation.py
    python3 check_three_cell_double_projection.py

The [directed arithmetic](check_three_cell_paired_orientation.py)
checks (2), the paired moment inequalities, fit, signed cost
envelopes, all 147 radius intervals, ten depth tests and both
clippings. The analytic arguments require mathematical review.
The [remaining unrestricted interval](THREE_CELL_COVERAGE.md)
is \((.9335,1-3.645\cdot10^{-16})\).
The orientation estimate shares the common normal of two
labels. Equation (4) still bounds signed transfers independently
between radii, and the test for the first fit still pays a
separate cost for each exterior comparison.
