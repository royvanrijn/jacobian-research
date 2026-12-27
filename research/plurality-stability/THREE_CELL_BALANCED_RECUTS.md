# Balancing the two directions of transfer across moving tripod cuts

Write \(e=\sqrt{2(1-r)},\ h=\sqrt{1-r^2}\), and \(f=\phi(0)\)
for the standard normal density \(\phi\). Put
\[
            g=3.6\cdot10^{-8},\qquad a=18100,\qquad b=26000 .
\]
We use the ordered Euclidean relative cut \(J\) at unit
Gaussian displacement and the adjusted winner scores of
[WTP1–WTP4](THREE_CELL_WIDTH_POTENTIAL.md).

* **BRC1.** On a binary strip, matching mass after a symmetric
  Gaussian average gives a flat cut with equal transfer masses
  in both directions. The equality survives the common tilt
  of three independently chosen lines. Equations (1)–(4)
  give a selection estimate for arbitrary measurable sections.
* **BRC2.** For any finite nested sequence of tripod splices,
  the signed area and the relative cut decompose as in (5).
  The estimate (6) charges the shell costs to the first cut
  and crossing errors. On the three recuts below, including
  changes of frame, the total is bounded by
  \(1.067(J_1+3\cdot10^{-14})\). The same budget controls
  the squared motions in (8).
* **BRC3.** For \(0<e\le g\), all adjusted triple ties in
  \(B_{6.3}\) of every ordinary balanced planar three-cell
  maximizer are regular and separated by more than \(17300e\).
  No derivative or network hypothesis is needed.
* **BRC4.** For every ordinary measurable balanced Gaussian
  three-cell partition in \(d\ge2\) and
  \[
                          1-6.48\cdot10^{-16}\le r<1
  \]
  the regular simplex cylinder is uniquely optimal up to
  orthogonal transformations, label permutations and null sets.

## BRC1. Choose a height using both sides of the cut

Let \(A_s\) be measurable binary indicators on the normal line,
equal to \(1_{x<0}\) outside a common bounded interval. On an
interval \(I\) of possible tangential cuts \(T\), use the strips
\(S_j=I+[-j,j]\). Define
\[
 D(A,B)=\iint \phi(y-x)(A(x)+B(y)-2A(x)B(y))\,dx\,dy,\qquad
 W(s,t)=2(D(A_s,A_t)-2f).
\]
Assume
\[
           \int_{s>t,\ s,t\in S_{22}}\phi(s-t) W(s,t)\,ds\,dt
                 \le E^2H .                                     \tag{1}
\]
As in [DPC2](THREE_CELL_DOUBLE_PROJECTION.md#a-threshold-from-a-single-section)
the integrand is nonnegative. Put \(m=\int_{-11}^{11}\phi\),
\(P_T=m^{-1}\int_{-11}^{11}\phi(u)A_{T+u}\,du\). We claim
\[
                    \int_I(D(P_T,P_T)-2f)\,dT\le2.001 E^2H .      \tag{2}
\]
Indeed the excess on the left is the average of \(W/2\) on
two independent sections, since the disagreement is affine
separately. After integrating in \(T\), the pair density is
at most \(m^{-2}\phi_{\sqrt2}(s-t)\) on \(S_{11}^2\), where
the subscript denotes standard deviation. Insert an intermediate
coordinate \(z\) via \(\phi(s-z)\phi(t-z)\). Conditional on
\(s,t\) its law is normal with mean \((s+t)/2\) and variance
\(1/2\). Restricting to \(S_{22}\) keeps at least \(1-10^{-20}\)
of this density.

For fixed \(z\) draw \(s,t\) independently on \(S_{11}\) with
density proportional to \(\phi(s-z)\). Then
\[
 \mathbb E W(s,t)
 =2\mathbb E W(s,z)-W(z,z)
             -4\langle P-A_z,\phi*(P-A_z)\rangle
 \le 2\mathbb E W(s,z),\qquad P=\mathbb E A_s .
\]
The inner product is nonnegative by the Gaussian convolution
square. The identity follows by expanding the disagreement
differences, all finite since the sections have a common step
at infinity. Restore the two normalizing factors, discard one
factor at most one, and integrate in \(z\). Both orders in
(1) are available at cost \(2E^2H\). Thus the coefficient
in (2) is at most \(2/(m^2(1-10^{-20}))<2.001\).
This is a localized two-step argument related to
[SRB1](THREE_CELL_SHARED_RADIAL_BUDGET.md#srb1-two-radial-steps-in-one-angular-form).

Let a measurable set of eligible cuts in \(I\) have length
at least \(DH\), with \(D>.1199,\ 0<E<.025\). There is an
eligible \(T\) for which \(D(P_T,P_T)-2f\le2.001E^2/D\).
Take the threshold
\[
 B_T=\int(P_T-1_{x<0}),\qquad
 M=\int|P_T-1_{x<B_T}|\le 2.27 E/\sqrt D .                    \tag{3}
\]
For the bound apply [RSO1 (1)](THREE_CELL_RADIAL_SORTING.md#sorting-one-transition)
to this fractional profile. Its inversion square has side
\(M/2\). Through \(M=.25\) the excess is at least
\(f M^2(1-7M^2/48)\), using \(\exp(-x)\ge1-x\).
The proposed bound is below .25, and at that bound the lower
estimate exceeds \(2.001E^2/D\). The square integral is
increasing for all larger sides.

Replace the threshold by \(B_T+ku\) on section \(T+u\).
The total mismatch with weight \(\phi(u)\) on \([-11,11]\)
is at most \(M+2f|k|\), since the original mismatch equals
\(mM\). Its signed integral is still zero by oddness of \(u\phi(u)\).
For \(|k|\le k_0E\) put \(c=2.27/\sqrt D+2fk_0\) or any
larger value. The two directed mismatches each have mass at
most \(cE/2\), summed over the two sides. In the positive
mixed integral of [STX1](THREE_CELL_SIGNED_TRANSFERS.md#charging-by-source-and-target)
only equal directions contribute on a binary crossing.
For opposite offsets \(u,v\) the pair density is at most
\(\phi(u)\phi(v)\) including the normal factor. The product
of the inner and outer masses of either direction is at
most \((cE/2)^2/4\). Thus one cut costs at most \(c^2 E^2/8\).
For three flat cuts with zero interior mismatch at circular
crossings, through displacement 11,
\[
                     4.04 I'_+\le1.515 c^2 E^2 .               \tag{4}
\]
The argument allows the actual crossings to be subsets of
the extended binary sections. Balance is imposed on the
extensions before the positive masses are restricted.

## BRC2. A budget independent of the choices of frame

Use one common Euclidean coordinate system in noise units.
Let \(\Omega_i\) be bounded nested domains, \(Y_i\) any
labelled regular tripods, \(U_i=A\) on \(\Omega_i\) and
\(Y_i\) elsewhere. Let \(V_i\) be \(U_i\) with the interior
of \(\Omega_{i+1}\) replaced by \(Y_{i+1}\). Write
\(J_i=J(U_i;Y_i),\ S_i=J(V_i;Y_i)\) and
\(\Delta(U;Y)=\int(U-Y)\) in indicator coordinates. Then
\[
 \begin{split}
 \Delta(U_i;Y_i)&=\Delta(V_i;Y_i)+\Delta(U_{i+1};Y_{i+1}),\\
 J_{i+1}+S_i&=J_i+
  2\langle U_{i+1}-Y_{i+1},G*(V_i-Y_{i+1})\rangle ,             \tag{5}
 \end{split}
\]
where \(G\) is the planar standard Gaussian. The first
difference in the pairing is supported inside the new cut
and the second outside. Indeed the change from \(V_i\) to
\(U_i\) adds exactly \(U_{i+1}-Y_{i+1}\). Expand ordered
disagreement as one minus the indicator dot product as in
[AG1](THREE_CELL_NEAR_ONE_ANNULAR_GLUING.md). There is no
subtraction of two infinite tripod costs. All \(S_i,J_i\)
are nonnegative by [Euclidean tripod minimality](EUCLIDEAN_THREE_CELL_JUNCTION.md).
The first identity works also with any single common weight
in the area integral.

Suppose the new domain with its 11-neighborhood lies in
the preceding actual region and is contained in a disk of
radius 50000. The last term of (5) is bounded above by
\(4 I'_++10^{-14}\), since beyond 11 it costs at most
\(4\pi(50000)^2 e^{-60.5}\). In a sequence of \(n\) recuts
suppose \(4I'_+\le K_i(J_i+10^{-25})/H_i\). Put
\(R_i=J_i+(n+1-i)10^{-14}\),
\(F_i=\prod_{j=1}^i(1+K_j/H_j)\), \(F_0=1\). Then
\[
 \frac{J_{n+1}}{F_n}+\sum_{i=1}^n\frac{S_i}{F_i}\le R_1,\qquad
              J_{n+1}+\sum_{i=1}^n S_i\le F_n R_1 .             \tag{6}
\]
Indeed \(R_{i+1}+S_i\le (1+K_i/H_i)R_i\).
In particular if \(H_{i+1}\le\sigma H_i,\ \sigma<1,\ K_i\le K\),
then \(F_n\le\exp(K/((1-\sigma)H_n))\), regardless of the
number of intermediate fits. Below we also show how to use
\(S_i\) to pay for the change of pose itself. The fixed-frame
width potentials need never be equated on nonparallel lines.

## BRC3. Initial fit and three recuts

### The circle search

For an adjusted triple tie \(p\) in \(B_{6.3}\), use the
coordinates \(p+ex\) and [WTP2](THREE_CELL_WIDTH_POTENTIAL.md#wtp2-the-first-moment-of-a-four-jump-filling)
with
\[
  w=1.30b,\quad l=4.2b,\quad m=5.6b,\quad u=11.7b,\quad R=u+1000 .
\]
Keep all three rows of its trace table. The inner and outer
tests \(g(m+1100)<.0062,\ 6.6g(m+1000)<.041,\ 6.6gR<.074\)
and the density, lower cut, upper cut and exterior estimates
pass. In the four-jump calculation use 28.2 in place of 29.
The WTP2 quotient with these radii is below 28.2. The same
three tests on \(C(q)\) pass by convexity and the endpoint
checks, with \(56g/(2f)>300/l^2\). Both subsequent searches
with \(v=1.95b\) pass, and \(B(w,92)<660\) in WTP2 notation.

The shorter fitting interval requires a larger sorting error.
With the two half-variance inputs of SRB1 and the deficient
slice estimates in [RCS1](THREE_CELL_REPEATED_CIRCLE_SEARCH.md#the-fitted-disk)
use
\[
 \begin{split}
 K_0&=1.011(2f(660)+661+450\log((b+20)/(a-20))),\\
 M_0&=(1+40/a)^2(6f+K_0/(b-a)),\\
 D_0'&=(1+106/(a-20))(2.003M_0-1.003(6f-2\cdot10^{-12}))
                  +10^{-27}-6f<.39 .
 \end{split}
\]
To extend [RSO1](THREE_CELL_RADIAL_SORTING.md#sorting-on-a-circle),
on a mark arc write \(m_i\) for the third mass and \(u_i\)
for the smaller matching half-error. Its third cost is at
least the increasing interval bound of RSO1, which at .6
exceeds .39 by \(.6-f(.6)^2>.39\). Thus \(m_i<.6\) and
the third cost is at least \(.76m_i\). Also \(u_i<.6\) by
the inversion square at .6. Since \(4f(1-7(.6)^2/12)>1.25\),
the arc excess is at least \(1.25u_i^2+.76m_i\).
The mismatch \(2u_i+m_i\) is at most twice the square root
of the arc excess divided by \(\sqrt{1.25}\), by maximizing
over \(m_i\) using \(\sqrt{.39(1.25)}<.76\).
Thus the two-shell mismatch is below
\(3.2\sqrt{.39}+4\pi b e^{-400}<2.01\).

Use both vertex tests of WTP2 at .64 and .30 with this
mismatch since \(2(1.26)(2.01)+1<8\). Both pass as do
the second marks of [PSC2](THREE_CELL_PAIRED_SECTOR_CHANGES.md#putting-marks-far-from-jumps)
with local mismatch below \(48(2.01)/21400<.0046\).
The mark neighborhood charge fits the original allowance.
For \(B=\sum m_i,\ U(B)=\sqrt{(.39-.76B)/1.25}\)
and \(d=1.005f\sqrt{3/2}(.30)/\sqrt{1-.30^2}\),
[PSC2 (5)](THREE_CELL_PAIRED_SECTOR_CHANGES.md#the-two-shells)
now gives
\[
 I_+\le U(B)^2/2+2dU(B)+B(U(B)+d)/2+B^2/4+.0046^2+10^{-27}<.35 .
\]
Use mesh .001 to .514 with left values for \(U\) and right
values for \(B\). Thus we have \(H\in[a,b]\), vertex offset
below \(.30H\), and the starting mixed bound for both rows
of the initial splice.

### Selecting the three lines

Use the following rows in [WTP3](THREE_CELL_WIDTH_POTENTIAL.md#wtp3-a-short-binary-window-and-the-full-center),
with \(q=Q/H\), sector error \(w\), offset \(v\), test
radius \(t\), and observation radii .96 through row 2,
then .95 and .91. The last column is the cutoff for the next
binary sections in units of the next \(H\).

| Row | \(q\) | \(w\) | \(v\) | \(t\) | \(l_0\) | \(u\) | Cap | Scale | Motion | Cutoff |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 1.30 | .177 | .205 | .040 | | | | | | |
| 1 | 1.205 | .145 | .168 | .033 | .62 | .757 | .779 | .45 | .052 | .56 |
| 2 | .831/.45 | .15 | .174 | .034 | .57 | .696 | .719 | .395 | .055 | .53 |
| 3 | .774/.395 | .11 | .128 | .032 | .545 | .665 | .688 | .415 | .022 | .53 |
| 4 | .710/.415 | .19 | .22 | .09 | | | | | | |

In rows \(i=1,2,3\) set \(H=H_i\) and
\(E^2=(J_i+10^{-25})/H\). We verify \(E<.025\) below.
In each ray frame take \(I=[l_0 H,uH]\).
For row 1 use the WTP3 binary extensions on \(S_{22}\).
The window through \(1.25wH\) is observed even with these
larger buffers. Its truncation error is below \(10^{-50}\)
as \(wH/4>600\), so (1) holds by the [binary window estimate](THREE_CELL_BINARY_WINDOWS.md).
For rows 2 and 3 all full sections from \(l_0H-22\) onward
are binary by the preceding cutoff. The binary budget there
is at most \(J_i\) by WTP1 (2), with zero starting width.

In row 1 keep the restrictions on both full errors
\(\delta_j\le42E<1\) and the [WTP1](THREE_CELL_WIDTH_POTENTIAL.md#from-one-nearly-binary-section-to-a-pin)
starting integral \(D_T^+\le800E^2\). Also require
\[
              \int_{-11}^{11}\phi(z)W(T,T+z)\,dz\le2000 E^2
\]
on the binary extensions. The excluded length is at most
\((20/42^2+1/800+1/1000)H<.014H\) by RSO3 (7a), WTP1 and
(1) with both orders. Apply (3) with \(D=u-l_0-.014\).

The window margins give \(q_T\le21E\) and
\(|\widehat c_T-c_T|\le21E\) for the extended and full centers
as in WTP3. By the binary absolute signed difference inequality
and Jensen on the mass-matching shifts, the last integral
dominates \(2m F(\widehat c_T-B_T)\), where
\(F(x)=\mathbb E|x+N|-2f\) for standard normal \(N\).
Here \(m\) is the truncated Gaussian mass of BRC1.
Thus \(F(\widehat c_T-B_T)\le1000 E^2/m\).
The binary form of [TSA1 (3)](THREE_CELL_TWO_SIDED_ANCHORS.md#the-averaging-weight)
gives \(|x|\le\sqrt{F(x)/f}+F(x)\). Hence
\[
                     |B_T-c_T|\le75E+1100 E^2 .
\]
Use WTP1 (3) for the remaining center correction.

In rows 2 and 3 use all of \(I\) with \(D=u-l_0\). Denote
the right center average in WTP1 by \(\bar c_T\).
Its density is at most \(2f\phi/.38\) on \([0,3]\).
Consequently \(|B_T-\bar c_T|\le2f M/.38\le15E\),
by integrating the absolute mismatch from the matching step
on this subset of the averaging window.

### Simultaneous checks and the moving-frame estimate

We obtain \(|B_T|\le C_i EH\) with
\[
 \begin{split}
 C_1&=\sqrt{(q-l_0)(1+2500/H)/.38}
       +3.2E(1+2500/H)+(\sqrt{6250}+11100E+75)/H,\\
 C_i&=\sqrt{(q-l_0)/.38}+3.2E+15/H\qquad (i=2,3).
 \end{split}
\]
The three independently selected heights give a single slope
\(k=\sum B_T/\sum T\) by [RCS2](THREE_CELL_REPEATED_CIRCLE_SEARCH.md#the-pin-and-the-cost-of-choosing-a-section).
Use \(k_0=2.6\) in row 1 and 3.75 thereafter, since
\(C_i/l_0<k_0\). The flat crossing portions agree with the
extensions as in WTP3. Thus (4) applies with
\[
          K_i=1.515 c_i^2,\qquad
          c_i=2.27/\sqrt D+
             \begin{cases}2.1&i=1,\\3&i=2,3.\end{cases}
\]
Here \(4.04 I'_+\le K_i E^2\).

Use the 79 intervals of length 100 in \([a,b]\), writing
\([L,U]\) for the current scaled interval. With \(P=4.04(.35)\)
in rows 0 and 1 use the positive root \(E_*\) of
\[
 (.987-BgUq)E_*^2-CgUq^{3/2}E_*=(P+2\cdot10^{-14})/L .
\]
This is the WTP3 quadratic with an extra \(10^{-14}/L\).
It also bounds \(E\) with the added \(10^{-25}\) in the
numerator of its square, by increasing the square-root term
on the right of the original comparison. All midpoint,
Hessian, marginal, signed envelope, tail and support checks
of [POI3 (4)](THREE_CELL_PAIRED_ORIENTATION.md#the-vertex-and-the-splice)
hold at \(g\) with \(g(qU+32)<.00130\). As in WTP3 take
\(C=11.6\) at \(qL\ge20000\), otherwise 12.4. Use first
\(B=355\) to reach \(E_*^2<.0009q\), then 210 to reach
\(.000625q\), and finally 205. In the recuts update
\(P'=K_i E_*^2\). The negative projection tests with .513,
winner fractions, section margins, rotation, motion, containment
and nesting checks of WTP3 all pass. In particular the 11-neighborhood
of each new domain is observed. At the end
\[
                       \sqrt{J_4}<.141,\qquad .141^2<.026.
\]
At every remaining adjusted tie the actual observation disk
is available. The conditional correction satisfies
\(2f\sqrt{14}(.026)/(1-g^2/4)^{3/2}<.0779\), so
[POI2](THREE_CELL_PAIRED_ORIENTATION.md#poi2-the-paired-test)
gives regularity and a common orientation. Degree in the last
disk and nesting as in RCS2 yield uniqueness through the first
observation radius. Since \(.96a>17300\), this proves BRC3.

There is also a simultaneous bound for the motion. Apply (6)
with the unscaled \(K_i\) above, using the actual \(J_i\).
The product \(F_3\) is below 1.067 throughout. Hence
\[
                 J_4+\sum_{i=1}^3 S_i\le1.067R_1,\qquad
                 R_i\le1.067R_1 .                               \tag{7}
\]
For \(b_i=\max |B_T|/H_i\) at the three lines of recut \(i\),
we claim
\[
                        \sum_{i=1}^3 H_i b_i^2\le7.01 R_1.      \tag{8}
\]
In each selected frame \(V_i\) and \(U_i\) agree on the
entire forward half-strip starting at \(T\), because the
replaced domain lies in the preceding half-plane. Use the
exterior trace on the boundary line. This preserves the right
average, the starting width and \(D_T^+\). Only the integral
in the right-average derivative estimate needs a global cut
budget. Apply WTP1 there to \(V_i\), relative to the old
tripod, so that \(S_i\) replaces \(J_i\). The two-sided
estimates for \(B_T\) from the parent remain valid for the
already chosen lines. In particular no reselection in the
new frame is used.

Writing \(H=H_i\), this gives
\[
 \sqrt H b_i\le
 \big(\sqrt{(q-l_0)/.38}+3.2\sqrt{1.067}E_*\big)\sqrt{S_i}
                   +\beta_i\sqrt{R_i},
\]
where the first coefficient is below 2.06,
\(\beta_2,\beta_3\le15/H_i<.005\), and
\[
 \beta_1\le\sqrt{2500(q-l_0)/(.38H)}
             +3.2(2500/H)E_*+(\sqrt{6250}+11100E_*+75)/H<.5 .
\]
Indeed \(S_i/H\le1.067R_i/H\) by the one-step estimate.
For the linear term \(3.2S_i/\sqrt H\) we use
\(S_i/H\le1.067 E_*^2\), which follows directly by applying
(5) and (4) with the tail and the extra allowance in the
quadratic. The boundary correction uses \(HE^2\le R_i\).
The triangle inequality in three coordinates and (7) prove
(8) since \(1.067(2.06+\sqrt{.5^2+2(.005)^2})^2<7.01\).
By the RCS2 intercept equations the vertex displacement in
units of the old radius is at most \(1.46 b_i\) and the
absolute rotation angle at most \(b_i/l_0\). Thus (8) bounds
both motions even though the old and new width functions
are taken on different lines.

## BRC4. The last clipping

For \(3\cdot10^{-8}<e\le g\) take a planar maximizer with
fixed-shape stability derivative at most that of the tripod.
Apply [WTP4](THREE_CELL_WIDTH_POTENTIAL.md#wtp4-unrestricted-optimality)
and [RCS3](THREE_CELL_REPEATED_CIRCLE_SEARCH.md#packing-and-regret)
with \(d_0=17300e,\ \tau=.42\sqrt{d_0}\).
Now \(9100e<\tau<.0105\). The three area rows pass with 9100
in the last. The .042 projection bound gives paired coefficient
690, and the unpaired one is below
\(1/((\sqrt3/20-.0105)(.20)(.93)(.42)^2)<405\).
Use \(W\le f^2+z/h+1095Y/d_0\). In the first clip use
\(z=1.4\cdot10^{-9}\) by the rim bound with \(e>3\cdot10^{-8}\).
Keep the same preliminary packing, loop exclusion and
integrated surface factor in both clippings.

In the notation of RCS3 take
\[
          \epsilon=b_0+\kappa h(W-f^2)+C h^2W .
\]

| Start | \(b_0\) | Slack | \(C\) | Upper bound on \(Y\) |
| ---: | ---: | ---: | ---: | ---: |
| 6.2 | \(3.1\cdot10^{-8}\) | \(10^{-9}\) | 570 | \(4\cdot10^{-6}\) |
| 8.9 | \(2.1\cdot10^{-14}\) | \(2\cdot10^{-15}\) | 10 | \(3\cdot10^{-12}\) |

The first row uses the original coefficient. In the second
row all counted junctions already have norm at most .14.
For the [RTR4 end term](THREE_CELL_RADIAL_TRACE.md#rtr4-charging-actual-ends-at-a-right-contact)
use \(\rho(p)\exp(3h)\), since \(16(.14+16g)<3\).
For the [STX3 different-tag term](THREE_CELL_SIGNED_TRANSFERS.md#stx3-interactions-at-every-separated-junction)
the factor after taking out \(\rho(p)/f^2\) is at least
\(1-5h\) by \(.14^2g+32(.14)<5\). Thus
\(3f(3)\exp(3g)+5(C_*/h)/f^2+1<10\), including the same
reference tail. The second row has zero rim charge.

The seam, mass and multiplier loss fits each base with its
slack. The four RCS3 regret steps use feedback at most
\(24(.49+570g)1095/17300<.75\), retaining the actual \(C\)
in the additive term \(24 Cg^2f^2\). This gives the tabulated
bounds in order. After the first row the original regret is
below \(4.1\cdot10^{-6}\). The ten depth tests pass with
loss .00026 by \(1.36(5000g+.0000015(.2))<.00026\).
The pure directions and wedge argument exclude all ties
outside \(B_{.14}\), justifying the second row. The same
gap tests and the weight aside from the possible survivor
give exactly one tie. Use radius \(3.6\cdot10^{-6}\ge100e\)
in the [SRB5 strip](THREE_CELL_SHARED_RADIAL_BUDGET.md#using-the-distribution-of-gaps-on-a-strip).
The projection length suffices, and
\[
 \sqrt{2Y}(\sqrt{8.01}+\sqrt{2.33})<.00004,\qquad
                        .00004+.0000036<.0000605 .
\]
The unique regular tie lies within .00007 of zero. Thus
[FR2](THREE_CELL_FINITE_ARM_RIGIDITY.md) forces the centered tripod.

Start [AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md) at
WTP4 to exclude both strict and equality failures outside
the orbit. [Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583)
reduces every three-cell maximizer to a planar one. As
\(g^2/2=6.48\cdot10^{-16}\), BRC4 follows. The
[balanced low-influence voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md)
applies at each fixed rate. [Real-power openness](REAL_POWER_TRIPOD_PHASES.md)
holds on compact subsets at power two.

## Checks and limitations

Run with python-flint and assertions enabled.

    python3 check_three_cell_balanced_recuts.py
    python3 check_three_cell_width_potential.py
    python3 check_three_cell_paired_orientation.py
    python3 check_three_cell_radial_sorting.py
    python3 check_three_cell_repeated_circle_search.py

The [directed arithmetic](check_three_cell_balanced_recuts.py)
checks the strip and variance constants, search, enlarged
sorting range, signed envelopes, 79 radius intervals, total
shell factor, motion bound, depth and both clippings. The
analytic arguments require mathematical review. The
[remaining unrestricted interval](THREE_CELL_COVERAGE.md)
is \((.9335,1-6.48\cdot10^{-16})\).
The signed area identity in (5) holds through every change
of frame. The root estimates still take absolute values of
the drift at each radius. A sharper argument could use a
common physical density gradient in the shell comparisons.
