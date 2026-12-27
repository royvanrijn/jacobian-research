# The first midpoint moment of an arbitrary compact tripod change

In unit noise coordinates let \(Y\) be the regular tripod,
\(U=Y\) outside \(B_Q\), \(Q\ge1300\), with no assumptions about
the topology, balance or stationarity of \(U\). Write \(c_i\)
for the unit bisectors divided by \(\sqrt3\), \(f=\phi(0)\)
for the standard normal density at zero, and set
\[
  \Delta_i=\int(1_{U_i}-1_{Y_i}),\qquad
  M=\tfrac12\sum|\Delta_i|=\max_i|\Delta_i|,\qquad
  m=|\{U\ne Y\}|.
\]
All these areas use Lebesgue measure. Let \(d\mathcal D\) be
the signed measure on ordered pairs
\[
 [1_{\{U(x)\ne U(y)\}}-1_{\{Y(x)\ne Y(y)\}}]\phi_2(y-x)\,dx\,dy .
\]
Use \(J=\int d\mathcal D\ge0,\ X=\sqrt{QJ}\), and
\(\mathcal M=\int (x+y)/2\,d\mathcal D\).

**SSP1.** The vector bound
\[
          \left|\mathcal M+2f\sum_i c_i\Delta_i\right|
                     \le1.5QJ+19X                                  \tag{1}
\]
holds for every such change. In particular there is no
logarithmic loss at large \(Q\). This is a signed version
of the drift estimate in [MP3](THREE_CELL_NEAR_ONE_PRICED_MOVING_POSE_PINNING.md#extract-and-price-the-linear-drift).

**SSP2.** On the [DPC2](THREE_CELL_DOUBLE_PROJECTION.md#the-comparison-and-sector-tests)
splices, the full area \(m\) enters only at second order in
the noise scale \(e\), as given by (4) below. The first-order
terms retain the direction of the vertex and the net transfers.

**SSP3.** For \(J\le .0004Q\), the resulting comparison on
these splices is
\[
    .99J\le eQ(CX+490J)+4.04I_++10^{-14},\qquad
    C=\begin{cases}12.3&Q\ge1300,\\11.5&Q\ge20000.\end{cases}       \tag{2}
\]
Use the smaller constant where both apply. In DPC2 the old
coefficients for \(Q\ge20000\) were \(5.75(2.98)=17.135\)
and \(5.75(110)=632.5\). No new correlation range follows
without all the other checks.

## SSP1. Integrate the width against a decreasing tail

Fix any one of the three ray frames, with tangent \(\tau_i=-\sqrt3 c_i\)
opposite the spectator label \(i\). Use \(q_s\) for the half-width
of that label on section \(s\) and \(q_Y(s)=\sqrt3(-s)_+\).
Write \(F(s)\) for the maximum of the absolute sorted center and
\(|q_s-q_Y(s)|\). Use [TSA1 (2)–(4)](THREE_CELL_TWO_SIDED_ANCHORS.md#the-averaging-weight),
including its \(Z(s,t)\), \(D_s\) and left average. Since the
average vanishes at \(-Q\), for \(-Q\le s\le1\)
\[
 F(s)\le4.68\sqrt{(Q+s)J}+17.3J+R_s,\qquad
 R_s=2.5\sqrt{D_s}+10D_s,\quad\int D_s ds\le J.
\]
We will use
\[
 \int_0^\infty \min(1,q_t)\,dt
                 \le(4.69+.07+7.5)X+(17.3+10+62)J .                \tag{3}
\]
For \(l\in[.58,1]\) put \(w=|q_{t+l}-(q_t-\sqrt3l)_+|\).
Since \(\sqrt3 l\ge1\),
\(\min(1,q_t)\le q_t-q_{t+l}+w\).
On \(t\ge0\) the first difference integrates to the width on
\([0,l]\), bounded by \(4.69X+17.3J+.07X+10J\) by the
preceding estimate. For \(w\) only \(0\le t\le Q\) is needed.
Average over the lags and use TSA1 (3) and Cauchy–Schwarz.
With \(k(l)=\exp(-2l^2)/\pi,\ c(l)=\Phi(-\sqrt3l)/\phi(\sqrt3l)\)
the coefficients of \(X,J\) are at most
\((.42 k(1))^{-1/2}<7.5\) and
\((.42\cdot2c(1)k(1))^{-1}<62\). This proves (3).

Use the bracket function \(K(x)\) of
[EP3](THREE_CELL_NEAR_ONE_EXACT_GAUSSIAN_PINNING.md#exact-calibration-for-three-common-monotone-tangent-weights).
Its decreasing tail \(B(x)=\sqrt3 f-K(x)\), \(x\ge0\), satisfies
\[
                0\le B\le\sqrt3 f/2<.35,\qquad
                \int B\le3f/4<.30 .
\]
Indeed the cdf in the expression for \(K\) is at least half,
and \(K'(x)\le\phi(2x/\sqrt3)\). The integral bound follows
by integrating \(xK'(x)\).

On negative sections put \(H=4.68X+17.3J\).
The interval between \(q_s\) and \(q_Y(s)\) lies in the
\(H\)-neighborhood of \(q_Y(s)\) except for length at most
\(R_s\). Integrate \(B\) over that interval, then over
\(-Q\le s<0\). For any fixed \(x\) the neighborhood counts
length at most \(2H/\sqrt3\) in \(s\). Thus the cost is at most
\[
                  .60 H/\sqrt3+.35(2.5X+10J).
\]
On positive sections the integral costs at most .35 times
(3). Together these give, in each frame,
\[
              \int\left|\int_{q_Y(s)}^{q_s}B(x)\,dx\right|ds
                              \le7X+42J .
\]
The integration over the moving interval avoids a separate
bound on each dyadic scale.

### Recovering the vector

For a unit vector \(v\), put \(a_i=(2/3)v\cdot\tau_i\).
Then \(\sum a_i\tau_i=v,\ \sum|a_i|\le4/3\), the latter
by taking the two possible sign groups and using
\(\sum\tau_i=0\). In the \(i\)-th frame use the ridge
\(a_i s\) clipped at arguments \(\pm1.02Q\). Add the constant
\(1.02Q|a_i|\) to make it nonnegative.
By [TD2](THREE_CELL_NEAR_ONE_TANGENTIAL_WEIGHT.md#a-single-tangential-weight)
the weighted relative cut is bounded below by the integrated
bracket, with the added constant contributing zero to the
bracket. On removing that constant we lose \(1.02Q|a_i|J\).
Before clipping, the bracket in the TD2 formula is \(a_iK(x)\)
by EP3. Its constant part contributes
\[
  2a_i\sqrt3 f\int(q_s-q_Y(s))ds
       =-2f(v\cdot c_i)\Delta_i.
\]
Thus the total error from replacing brackets by their constant
parts is at most \((8/3)(7X+42J)\).

For both the original pair integral and the calibration, clipping
can change the argument only at displacement \(|z|>.04Q\),
and by at most \(|z|/2\), since one endpoint has tangent
coordinate in \([-Q,Q]\). For the former count pairs touching the changed set
by the sum of the two endpoint indicators. For the latter use
\(2\int |q_s-q_Y(s)|ds\le m\) and the factor two in the
contrast. Using \(\mathbb E[|Z|\exp(|Z|^2/4)]<4\) for a
standard planar Gaussian, the total is at most
\(32\exp(-(.04Q)^2/4)m\).
By the [DPC2 area bound](THREE_CELL_DOUBLE_PROJECTION.md#the-comparison-and-sector-tests),
\(m\le3.2QX+165QJ\). This costs below \(.01(X+QJ)\) already
at 1300 and the coefficients decrease. Summing and taking
both signs of \(v\) proves (1).

## SSP2. Separate the signed drift before comparing cuts

Suppose \(1300\le Q\le50000,\ 0<e\le2\cdot10^{-8}\).
Take the physical fitted vertex \(p\) of norm at most 6.31,
\(a^2=1-e^2/4,\ \nu=ep/a^2,\ L=Q+32\).
For the comparison assume the same maximizing partition,
splice and positive mixed integral \(I_+\) through displacement
11 as in DPC2. We need only the upper comparison from
maximality. There is no assumption here that a DPC1 fit has
been found at the larger noise scales. Then
\[
 .99J+2f\nu\cdot\sum_i c_i\Delta_i
 \le .60 e M+19|\nu|X+60e^2L m+4.04I_++10^{-14}.                  \tag{4}
\]

In the midpoint weight normalized at \(p\) subtract its
affine part, writing
\[
 W(z)=\exp(-\nu\cdot z-e^2|z|^2/(2a^2))
       =1-\nu\cdot z+R(z).
\]
On \(B_L\) we have \(W<1.01,\ \|\nabla^2 R\|\le43e^2\)
by differentiation. Extend \(R\) by projecting onto \(B_L\).
Its magnitude is at most \(22e^2L^2\) and its Lipschitz
constant at most \(43e^2L\). The layer argument of
[SRB2](THREE_CELL_SHARED_RADIAL_BUDGET.md#the-two-endpoint-changes)
applied after adding \(22e^2L^2\) gives the lower bound
\[
          -22e^2L^2 J-43e^2(L\sqrt{\pi/2}+1/2)m
\]
for the residual up to the tail below. Indeed the endpoint
difference costs at most \(43e^2 L|z|\) at displacement \(z\).
The midpoint differs from the endpoint mean by at most
\(43e^2|z|^2/8\) through displacement 32. Both endpoints
lie inside the projection disk on relevant pairs there.
For the layer integral use the full kernel, retaining its
nonnegativity. Beyond 32 the endpoint error still has the
Lipschitz bound, and the true midpoint remainder minus the
extended endpoint mean is bounded by \(\exp(21)+3+|z|\),
using \(\sup W<\exp(21)\). Its
integral there is at most \(4m\exp(130-512)\) by the planar
Gaussian tail and integration by parts.
Using (1), the retained coefficient of \(J\) is at least
\(1-1.5|\nu|Q-22e^2L^2>.99\).

For the upper comparison use the net transfer argument of SRB2.
The normalized marginal density ratio differs from one by
at most \(6.4eL\) on the support. Indeed its logarithm is
\(\log(a^2)+|p|^2(1/a^2-1)/2-ep\cdot x-e^2|x|^2/2\).
Consequently the normalized total variation of the changed
mass is at most \(M+6.4eLm\), and the volume cost is at most
\(.60e\) times this. The physical transfer is below \(1/3\)
by the area bound on the physical disk. The two error terms
in \(e^2Lm\) sum to less than 60 in coefficient. The signed
mixed comparison through 11 costs at most \(4.04 I_+\).
The combined tail is below \(10^{-14}\), using
\(8\pi Q^2(\exp(-60.5)+\exp(130-512))\).
This gives (4).

## SSP3. Count losses and gains separately

For \(J=0\) use exact rigidity. Otherwise put \(z=\sqrt{J/Q}\le.02\).
Use the moving anchor of
[TSA1](THREE_CELL_TWO_SIDED_ANCHORS.md#moving-the-anchor-with-the-cut)
with the DPC2 threshold four and margin two. Write
\[
 \ell=.508+7z^2,\quad d=\ell+1.6/Q,\quad b=(145+1500z)/Q,\quad
 H_*=b+4.68\sqrt\ell+17.3z,
\]
\[
 U_*=db+4.68\sqrt{d^3/3}+17.3dz,\quad
 V_*=(\sqrt3/2)H_*^2 z+(2.5\sqrt\ell+10z)/Q,\quad
 T=14z+(\sqrt{40}/2+30z)/Q .
\]
In each losing frame use units \(QX\). On negative sections
from the anchor to zero, \(\int F\) costs at most \(U_*\)
and \(\int(F-|s|/\sqrt3)_+\) at most \(V_*\).
On all negative sections with either outer error at least
four charge the diameter \(2Q\) on length at most \(7J\).
The remaining sum of outer half-errors costs at most
\(\sqrt{40QJ}/2+30J\), by capping at one and charging the
extra three on summed length at most \(20J\).
These last two costs are covered by \(T\).

For each label the net loss is bounded by
\(N=2U_*+T\) in these units. Indeed positive sections give
only gains, the signed width on negative sections after the
anchor costs at most \(2F\), and before the anchor every
loss on a retained section is paid by the outer half-errors.
For a net gain use \(2U_*\) on negative sections, since before
the anchor the support is in the reference middle sector.
Each gain on a positive section is a loss counted by
[PSC1's missing count](THREE_CELL_PAIRED_SECTOR_CHANGES.md#psc1-how-often-a-change-is-counted)
in one of the other two frames. Each costs at most
\(2V_*+T\), by the inward shift and outer half-error argument
there. Thus every gain is bounded by
\(P=2U_*+4V_*+2T\). In particular \(M\le P QX\).

In fact \(|\sum c_i\Delta_i|\le(.74P+.26N)QX\).
If \(M\le NQX\), use pair distances one. Otherwise one label
gains \(M\) and the other two lose amounts at most \(NQX\).
At fixed total the norm is maximized at an endpoint by
convexity. In the same units, for total \(y\in[N,2N]\)
the endpoint norm is \(\sqrt{y^2-yN+N^2}\), below the chord
from \(N\) to \(\sqrt3N\) with slope \(\sqrt3-1<.74\).

Thus in units of \(eQX\) the unmixed right side of (4)
after moving the signed term costs at most
\[
        5.05(.74P+.26N)+.60P+121/Q+.061(A+Bz),
\]
where \(A,B\) are the DPC2 small-cut area coefficients.
This increases with \(z\) and decreases with \(Q\) on each
row. Compare the right endpoints of mesh .0001 in \(z\)
against \(C+490z\) at the left endpoints. This proves (2).

## Recursive check and scope

Run with assertions enabled and python-flint installed

    python3 check_three_cell_signed_splice.py
    python3 check_three_cell_binary_windows.py
    python3 check_three_cell_double_projection.py

The [directed checks](check_three_cell_signed_splice.py)
apply (2) to all 132 original DPC2 intervals. First use the
existing DPC2 induction to know \(J\le.0004Q\) on each splice,
using the [BCW2 first cut](THREE_CELL_BINARY_WINDOWS.md)
which meets its original requirements. At later cuts use
DPC2 (5) with the improved upper bound to choose the section.
All the original tests remain valid since the new allowances
are smaller. In the positive-root test for \(E\) replace the
two products \(5.75A,5.75B\) by \(C,490\), and put \(422E^2\)
in the first mixed update. The final upper bound on
\(\sqrt J\) is below .03402 instead of .058.

The signed estimate applies to the flat recuts and the first
disk. It still charges a first-order term for net transfer.
The local fit, sector exclusion, winner-depth argument and
contact estimates have not been established here throughout
the larger noise range allowed in (4).
