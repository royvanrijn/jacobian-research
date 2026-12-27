# Charging a net gain by the length of wide sections

Write \(e=\sqrt{2(1-r)},\ h=\sqrt{1-r^2},\ f=\phi(0)\), and put
\[
                        g=2.2\cdot10^{-8}.
\]

* **FWI1** bounds the net area gained by a label in an arbitrary
  compact change of a Euclidean tripod. In (1) the backward and
  forward sections share one budget, even if the set of wide
  sections has arbitrarily many components.
* **FWI2** gives the signed comparison (3) on the splices of
  [SSP2](THREE_CELL_SIGNED_SPLICE.md#ssp2-separate-the-signed-drift-before-comparing-cuts).
  The coefficient of \(eQJ\) is 350 with no smallness condition
  on the relative cut and 190 when \(J\le .0004Q\).
* **FWI3** gives regularity and mutual separation greater than
  \(17300e\) for the adjusted triple ties in \(B_{6.3}\) of
  every ordinary balanced planar three-cell maximizer for
  \(0<e\le g\). There is no contact or network hypothesis here.
* **FWI4** gives unique regular simplex optimality for all
  ordinary measurable balanced Gaussian three-cell partitions
  in every \(d\ge2\), modulo orthogonal transformations, label
  permutations and null sets, for
  \[
                          1-2.42\cdot10^{-16}\le r<1 .
  \]

## FWI1. One label in its own frame

In unit noise coordinates use the tripod and the quantities
\(J,X=\sqrt{QJ},\Delta_i,M,m\) of
[SSP1](THREE_CELL_SIGNED_SPLICE.md). The support lies in the disk
of radius \(Q\ge1300\) about the vertex. For \(J=0\) use exact
rigidity. Suppose \(0<z=\sqrt{J/Q}\le .18\).

In the ray frame opposite label \(i\), let \(q_s\) be half
its section length at coordinate \(s\) along the ray. The
reference is \(q_Y(s)=\sqrt3(-s)_+\). Write
\[
 \ell=.508+7z^2,\quad L=1.6,\quad d=\ell+L/Q,\quad
 b_*=(145+1500z)/Q,\quad \alpha=\sqrt3 L .
\]
Let \(n\) be the length of \(S=\{s>0:q_s>\alpha\}\), and
\(t=n/Q\). With \(U(v)=vb_*+4.68\sqrt{v^3/3}+17.3vz\),
we claim
\[
 \frac{\Delta_i}{2QX}
 \le U(d+t)-\frac{\sqrt3\,t^2}{2z}
       +\frac{3.3+10z+L(9.6+56z)}{Q}.                         \tag{1}
\]
The negative term measures the decrease of width in the
forward direction. This avoids charging gains beyond the
reference sector to independent losses in both other frames.

### The two averaged derivatives

Use [TSA1 (2)–(4)](THREE_CELL_TWO_SIDED_ANCHORS.md#the-averaging-weight)
with its nonnegative kernel \(A(l)\), probability density
\(p(v)=\int_v^L A(l)dl\), left averages denoted by bars, and
section budget \(D_s\) with \(\int D_s ds\le J\).
For \(0<l<L\), put
\[
 w_l(s)=|q_s-(q_{s-l}-\sqrt3 l)_+|,\quad
 B_s=4.68\sqrt{D_s}+17.3D_s,\quad R_s=2.5\sqrt{D_s}+10D_s .
\]
TSA1 gives \(\int A(l)w_l(s)dl\le B_s\),
\(\int p(l)w_l(s)dl\le R_s\), and \(\int lA(l)dl=1\).
For \(F\) the maximum of the absolute sorted center and the
absolute discrepancy of half-widths,
\(\bar F'\le B_s,\ F\le\bar F+R_s\).

Use the moving anchor \(s_0\in[-\ell Q,-.501Q]\) with
\(\bar F(s_0)\le b_*X\). The proof in
[DPC2](THREE_CELL_DOUBLE_PROJECTION.md#the-comparison-and-sector-tests)
applies throughout this range of \(z\). Indeed \(\ell<1\);
discarding length at most \(7J\) still leaves \(.007Q\), with
margin above two, the threshold four and the same reverse
increment factor 1.01. The old stopping point \(z^2=.02\)
only served to allow a disk-area bound. For \(s<s_0\) the
reference middle label fills the support chord, so its net
gain is nonpositive.

Set \(r_s=(q_s-\alpha)_+\). If \(s>0\) lies in \(S\), then
\[
                 r_s-r_{s-l}\le w_l(s)-\sqrt3l .
\]
For \(q_{s-l}\ge\sqrt3l\) use \(r_s-r_{s-l}\le q_s-q_{s-l}\).
Otherwise \(w_l(s)=q_s\) and \(\alpha\ge\sqrt3l\).
Outside \(S\) on the positive half-line the increment is
nonpositive. Therefore
\[
 \bar r'(s)\le1_S(s)(B_s-\sqrt3),\qquad
 r_s\le\bar r(s)+R_s\quad(s>0),\qquad \bar r(0)\le\bar F(0).
\]
The initial comparison holds since \(q_Y(-v)\le\alpha\) on
the averaging interval. All derivative statements are almost
everywhere identities or inequalities for absolutely continuous
averages, obtained by integrating the lag increments.

### Integrating on the occupied sections

Write \(a=-s_0\), \(N(s)=|S\cap(0,s)|\) on \(s>0\). Integrate
the two bounds first on \([s_0,0]\) and then on \(S\).
With \(T(s)=n-s\) on \([s_0,0]\) and \(T(s)=n-N(s)\) on \(S\),
\[
 \int_{s_0}^0 F+\int_S r_s ds
 \le (a+n)b_*X-\sqrt3 n^2/2+
               \int_{[s_0,0]\cup S}(T(s)B_s+R_s)ds .
\]
Indeed \(N'=1_S\), giving \(\int_S N=n^2/2\) and
\(\int T^2=(a+n)^3/3\), irrespective of gaps in \(S\).
Cauchy–Schwarz on the union bounds the right side by
\(QX U(d+t)-\sqrt3 n^2/2+3.3X+10J\), using
\(2.5\sqrt{\ell+1}<3.3\).

For the remaining widths, for each lag use
\[
 \frac{\sqrt3 l}{\alpha}\min(q_s,\alpha)
 \le\min(q_s,\sqrt3 l)\le q_s-q_{s+l}+w_l(s+l).
\]
Integrate on \(s>0\) and against \(A(l)\). The right side
costs at most \(\int_0^L p(v)q_v dv +4.68X+17.3J\).
The left average of \(F\) vanishes at \(-Q\); thus for
\(0<v<L\), \(q_v\le4.68\sqrt{(Q+L)J}+17.3J+R_v\).
Since \(p\le1/(4\pi(.04))<2\), the integrated right side
is below \(9.6X+56J\). Multiply by \(\alpha/\sqrt3=L\).
Adding this to the occupied-section bound proves (1), since
\(\Delta_i/2=\int(q_s-q_Y(s))ds\).

## FWI2. An unconditional relative-cut comparison

For the net loss use the [SSP3](THREE_CELL_SIGNED_SPLICE.md#ssp3-count-losses-and-gains-separately)
bound \(N_*=2U(d)+14z+(\sqrt{40}/2+30z)/Q\) in units \(QX\),
using the same anchor just justified. For a gain put
\[
 \begin{split}
 D_* &=2\sqrt3-\frac{4.68\sqrt3\,z}{2\sqrt\ell},\\
 P_* &=2\left[U(d)+\frac{z(b_*+4.68\sqrt{3d}/2+17.3z)^2}{D_*}
            +\frac{3.3+10z+L(9.6+56z)}{Q}\right].
 \end{split}
\]
Indeed \(U''(d+t)\le4.68\sqrt3/(4\sqrt\ell)\). Taylor's
upper quadratic in (1) has coefficient \(-D_*/(4z)<0\);
maximizing it gives \(\Delta_i\le P_* QX\). Set
\(M_*=\max(P_*,N_*)\). The SSP3 two-loss chord gives
\[
 M\le M_* QX,\qquad
 \left|\sum_i c_i\Delta_i\right|\le(.74M_*+.26N_*)QX .          \tag{2}
\]
Here \(c_i\) are the unit bisectors divided by \(\sqrt3\).

Use a maximizing partition and a splice as in SSP2 with
physical vertex of norm at most 6.31, \(1300\le Q\le50000\),
\(0<e\le g,\ e(Q+32)\le.00101\). Write \(I_+\) for its
positive signed mixed integral through displacement 11. Then
\[
 .99J\le eQ(CX+BJ)+4.04I_++10^{-14},\qquad
 C=\begin{cases}12.3&Q<20000,\\11.5&Q\ge20000,\end{cases}
 \quad B=\begin{cases}190&J\le.0004Q,\\350&\text{always}.\end{cases}       \tag{3}
\]
In extending SSP2 (4), its midpoint weight remains below
1.01 on the projection disk, the Hessian bound is \(43e^2\),
and \(1-1.5(6.32)(.00101)-22(.00101)^2>.99\). The marginal
density error remains bounded by \(6.4e(Q+32)\); the physical
transfer is below a third. The volume coefficient .60 follows
as in [SRB2](THREE_CELL_SHARED_RADIAL_BUDGET.md#the-two-endpoint-changes)
from the binary endpoint test (twice the price bound .285
in units of \(h\)). The residual area coefficient satisfies
\(60e(Q+32)<.061\). The tails use unchanged \(Q\) limits.

In units \(eQX\) apply (2) and the all-size DPC2 area bound
to get cost at most
\[
         5.05(.74M_*+.26N_*)+.60M_*+121/Q+.061(3.2+165z).
\]
Alternatively use the whole disk. The three reference areas
there are equal, so \(M\le2\pi Q^2/3\) and
\(|\sum c_i\Delta_i|\le\pi Q^2/\sqrt3\) by the triangle
inequality on the new areas. This gives
\((5.05/\sqrt3+.4+.061)\pi/z+121/Q\).
Check the smaller available cost against \(C+Bz\) on mesh
.0001 through .18 at the two minimum radii. Use right
endpoints for increasing quantities and the left endpoint
for \(\sqrt\ell\) in the denominator of the subtracted term
in \(D_*\). The disk bound decreases thereafter. This proves
(3), with no preliminary cut exclusion needed.

## FWI3. The fit and four recuts

We give the changes to [RCS1–RCS2](THREE_CELL_REPEATED_CIRCLE_SEARCH.md).
Retain \(a=18100,\ b=32800\), and all radii in noise units.
Use \(l=3.84b,\ m=7b,\ u=15.4b,\ w=1.26b,\ R=u+1000\).

### The outer circles

The inner estimates through \(m+1000\) still use physical
radius below .0062 and the .041 Taylor allowance. From \(m\)
through \(R\) take density factors .931 and 1.074 by
\(6.4g(R+40)+.0001\). The area square root exceeds \(.46q\)
and the flux exceeds \(.185q\). Thus the mean length exceeds
\(.038q\), since
\[
  .001+1.074(3(.038)+2\pi(1+20/m)(.009))<.185 .
\]
This suffices for the same lower cut \(6fq-660\) by
[SAH2](THREE_CELL_SECTOR_ANCHORS.md#lower-cut-at-smaller-radii):
the length here is already above 8000, so the deficient-slice
comparison with lags through eight still applies. The smoothed
length exceeds \(.037q\), with \(2(1.2)(2f)5/.037<300\).
Thus the same \(\delta\) bounds hold.

For the averaged fills use \(6.6eq<.074\), \(\cosh(.074)<1.003\)
and mass coefficient .65. The outer bound on \(K(q)/q\)
in RCS1 is now 3.545, giving disk mismatch and variation
coefficients 8.52 and 4.46. Hence the integrated error
coefficient 5.3 is still valid. Keep rows one and three of the
exterior error table, replacing row two by
\(\gamma=.017,\ N\le530,\ T\le650\).
The initial test is
\[
     1.46u+2000<1.974(u-l-5.3u/960).
\]
The four-jump coefficient 35 still works. In RCS1 (1) keep
the first test and replace the second by
\[
        C(q,w)<.966(q-w-200-5.3q/530)\qquad(l\le q\le m).
\]
Both hold by the same convexity and endpoint tests. Thus
repeating the search reaches three jumps. In the subsequent
test on \([w,2b]\) retain the stricter .96 with denominator
530. The final row is unchanged. With \(g\) as here,
[SCM2 (8)](THREE_CELL_SIGNED_CUT_MOMENT.md#integrate-before-bounding-the-jump-angles)
minus 830 gives \(B(w,132)<660\). In the fitted disk of RCS1
replace 635 by 660 and .238 by .239. The two-shell mismatch
is below 1.47, both vertex tests at .64 and .30 pass, and
the mixed integral is below .213. We keep .215 for the recuts.

### Replacing the large-cut test

Use both tables in RCS2 without changing any entries. In
each of the 147 original radius intervals of length 100
write \([L_0,U_0]\) for its current scaled interval. With
\(Q=qH\) the support radius, \(g(qU_0+32)<.00101\).
Take \(C\) in (3) at \(qL_0\) and put \(P=4.04(.215)\)
initially. For \(E=\sqrt{J/H}\), (3) gives
\[
 (.99-BgqU_0)E^2-CgU_0q^{3/2}E\le(P+10^{-14})/L_0 .
\]
The positive root for \(B=350\) has square below \(.0004q\)
at every step. Thus take the smaller root bound with
\(B=190\) for the actual tests. The two negative projection
tests, binary window, section choices, joint motion and nesting
all pass with the same \(P\) update as in RCS2. At the end
\(E\sqrt{U_0}<.06856\).
The [MO3 inversion](THREE_CELL_MOMENT_ORIENTATION.md#the-final-disk)
still passes at .070. The orientation and degree argument
gives regularity and uniqueness in the initial observation
disk, proving FWI3 since \(.96a>17300\).

## FWI4. Contact and unrestricted range

For \(2\cdot10^{-8}<e\le g\) take a planar maximizer with
fixed-shape stability derivative at most that of the tripod.
Apply [RCS3](THREE_CELL_REPEATED_CIRCLE_SEARCH.md#rcs3-integrating-the-arclength-loss)
in the same order, retaining the two clipping radii, bases,
slacks and rims. Use the same integrated surface factor
\(1-22h^2-10^{-55}\). The preliminary packing at radius 8600,
the loop exclusion and the six incident cross terms retain
their margins. The seam, mass and multiplier loss
\((s+.01)u_s+24u_s^2+.61(22g^2+10^{-55})\) still fits each base
with its stated slack.

Take \(\tau=.535\sqrt{d_0}\), \(d_0=17300e\), so
\(16000e<\tau<.0105\). Use 1.003 for the rim density ratio,
still giving \(4\cdot10^{-9}\) in the first clipping.
The same three area rows and paired charge below 850 work.
For unpaired centers use
\[
       1/((\sqrt3/20-.0105)(.20)(.93)(.535)^2)<250 .
\]
Thus \(W\le f^2+z_{\rm rim}/h+1100Y/d_0\).
The four regret iterations give \(Y\le24\epsilon\) as before,
with feedback \(24(.49+1000g)1100/17300<.748\).
This gives \(Y<4\cdot10^{-6}\) in the first clipping and
\(Y<10^{-11}\) in the second when available.

The original regret in the first frame is below
\(4.1\cdot10^{-6}\) after adding the same tail. In the ten
depth tests replace .00014 by .00016, since
\(1.36(5000g+.0000015(.2))<.00016\). The ten lower bounds
still exceed this regret. The pure-ball and wedge tests
therefore exclude all adjusted triple ties outside \(B_{.14}\),
justifying the second clipping. As in RCS3, the weight apart
from a possible survivor is below \(\rho((.1,0))\); the gap
tests .08 and .136 give existence and exclude any further tie.
For the strip test take radius \(2.2\cdot10^{-6}\ge100e\).
The projection length only increases in the lower bound, and
\(.000058+.0000022<.0000605\). The sole tie is regular and
within .00007 of zero. Thus [FR2](THREE_CELL_FINITE_ARM_RIGIDITY.md)
gives the centered simplex.

Start [AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md) from
RCS4 at \(e=2\cdot10^{-8}\). The contact conclusion excludes
strict and equality failures outside the orbit throughout the
additional band. [Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583)
reduces every balanced maximizer to the plane up to rotation
and null sets. This proves FWI4 since \(g^2/2=2.42\cdot10^{-16}\).
The [balanced low-influence voting bound](THREE_CELL_COMPLETE_POLAR_BAND_080.md)
follows at every fixed rate, and the [real-power result](REAL_POWER_TRIPOD_PHASES.md)
on open neighborhoods of compact subsets applies at power two.

## Checks and limitations

Run with python-flint and assertions enabled.

    python3 check_three_cell_forward_width.py
    python3 check_three_cell_repeated_circle_search.py
    python3 check_three_cell_signed_splice.py
    python3 check_three_cell_two_sided_anchors.py

The [directed checks](check_three_cell_forward_width.py) cover
the scalar inequalities, the two signed cost envelopes, the
search, the recursive tests and both clippings. The integral
argument and its analytic inputs require mathematical review.
The [unrestricted interval still to prove](THREE_CELL_COVERAGE.md)
is \((.9335,1-2.42\cdot10^{-16})\). Equation (1) shares the
cut budget within one frame. It still allows the same budget
in each other frame and separate worst net transfers at
successive radii.
