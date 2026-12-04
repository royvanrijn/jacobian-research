# Quadratic pressure and cubic pivot in the near-one comparison

The balanced regular three-cell simplex uniquely maximizes Gaussian
noise stability in every admissible dimension for
\[
                        1-\tfrac12\,10^{-460}\le r<1 .
\]
This covers \(10^{-368}<e\le10^{-230}\), with
\(e=\sqrt{2(1-r)}\). The main changes from the tilt-clock theorem
are a pressure bound of order \(e^2\), a cubic inversion bound
on the physical pivot, and an intrinsic bound on the packed weights.
The geometry of the final chart and quadratic comparison stays as
in the tilt-clock theorem.

## Unpriced local-gradient entrance

The first clock construction gives \(d(A,\operatorname{Orb}T)<10^{-8}\)
for \(e\le10^{-191}\). Here it suffices to use this estimate in
the decade range \(191\le n\le368\), where
\(10^{-(n+1)}<e\le10^{-n}\); the previously established entrance
covers smaller \(e\).

Use the original unpriced integrated-seam fit at
\(\xi=6\cdot10^{-7}\), \(\alpha=1/10\),
\(S_0=9\cdot10^{45}\), and \(\ell_{0,u}=5\cdot10^{-59}\).
The direct transfer (UR3), seam and density requirements,
and the blend-witness separations hold at the enlarged input.
To apply the gradient-clock estimate without prior proximity,
use an ordinary one-label fill in the physical ball
\(B_b(c_j)\) about a selected center, with \(b=eS_0\).
The unpriced repair (UR1) and global maximality give a weighted
cut increase bound \(10^{19}e\,m_\gamma\) for the comparison.
In noise coordinates divide by \(e^2\phi_a^{(2)}(c_j)\), where the
midpoint density has variance \(a^2=1-e^2/4\). The Gaussian
volume ratio on the ball is at most two, so this normalized
repair cost divided by \(S_0\) is at most \(2\pi10^{19}b<1\).
The one-label fill cut is at most \(16S_0\) in these same
weighted coordinates. On pairs of displacement at most \(S_0\)
in noise units, with one endpoint in \(B_{S_0}\), the
midpoint ratio is at least \(1/2\). The remaining unweighted
tail is at most \(2S_0\). As in the one-endpoint bound,
\(\Xi_{S_0}\le40S_0\) follows. No priced repair or prior
simplex proximity enters this estimate.

On each of the packed blend disks the local-gradient clock
therefore charges at most \(12500\,b\,\phi^{(2)}(c_j)\).
Disjoint disks of radius \(\ell_{0,u}/2\) about the packed
centers have density at least half the center density. Thus
\(\sum_j\phi^{(2)}(c_j)\le8/(\pi\ell_{0,u}^2)<1.1\cdot10^{117}\).
The expected perimeter excess before balance is below
\(1.25\cdot10^{167}e\). The mismatch expectation is still at most
\(5e\). After conditioning on mismatch at most \(1/12\) and
using the unpriced square repair, the expected upper bound on
the repaired perimeter excess is at most
\(2.6\cdot10^{167}e+108\sqrt e\). The same truncation argument
uses \(-P_\gamma(T)>-1\) on the discarded event.
Consequently (PSR3) gives
\[
 d(A,\operatorname{Orb}T)
       \le20e+
        \sqrt{10^7(2.6\cdot10^{167}e+108\sqrt e)}
       <10^{-8}\qquad(e\le10^{-191}).
\]

## Close the packed-weight inequality intrinsically

After the first entrance use the second-packing length
\(\ell=8\cdot10^{-50}\), with the original second-packing
separation and local-gradient clock. Let
\(W=\sum_j\phi^{(2)}(c_j)\) be the total weight of the actual
blend centers selected by packing. It is defined before any
clock realization is chosen. The old width-model count is
\[
                    W\le1+1.25\cdot10^{101}d .
\]
The usual clocks and balancing translation give a balanced
rounding \(B\) with
\[
  \Delta=d(A,B)\le5\cdot10^{13}e,\qquad
  E_B=P_\gamma(B)-P_\gamma(T)
     \le 1.25\cdot10^{50}e\,\max(1,W).
                                                               \tag{QP1}
\]
For unbalanced clock samples the ordered expected perimeter
excess is at most the blend contribution
\(12500 e S_0 W=1.125\cdot10^{50}e W\), plus the binary,
tail and clipping terms bounded by \(58e\). The contribution
of \(200\Delta\) in the excess variable is at most \(1000e\).
The excess allocation \(11/10\) and the translation cost at
most \(1.5\cdot10^{12}e\) give (QP1).
The ordinary weighted-clock condition still holds at
\(230\le n\le367\): \(W_{\rm per}(4\sqrt{n+1})\le10^{n/64}<10^6\).
At \(n=230\), \(4\sqrt{231}<64\), \(W_{\rm per}(64)<3600\),
and \(3600^{64}<10^{230}\); the usual logarithmic derivative
test then applies. The remaining selection probabilities and
exact translation repair are unchanged.

First apply the previous ordinary mismatch calculation with
the old count, giving the rough bound \(d<2\cdot10^{-72}\).
For this, the pre-Young inequality is
\[
 d\le 5\cdot10^{13}e+
           \sqrt{1.25\cdot10^{57}e(1+1.25\cdot10^{101}d)}.
\]
At \(e=10^{-230}\) the right side is below \(2\cdot10^{-72}\)
there, and the same quotient monotonicity applies.
Hence the rounded \(B\) selected with (QP1) also has
\(E_B\le1.25\cdot10^{50}e(1+1.25\cdot10^{101}\,2\cdot10^{-72})\).
In its centroid frame \(T_B\) this ensures
\[
 d(B,T_B)\le100\sqrt{600E_B}<\ell/2000 .
\]
It also gives its Gaussian tilt bound
\(\mathcal T_\gamma(B;T_B)\le8401 E_B\).

For every far selected center \(|c_j|\ge\ell/4\), take
the labels \(k,i\) of least and greatest reference linear
score at \(c_j\). With \(u=c_i^{\rm ref}-c_k^{\rm ref}\)
the unit reference pair normal, \(u\cdot c_j\ge.86|c_j|\).
In \(B_t(c_j)\), \(t=\ell/16\), this gives \(u\cdot x>\ell/16\).
The second-packing tripod fit there supplies at least
\((.65/2)t^2\phi^{(2)}(c_j)\) of the actual label \(k\)
in Gaussian mass, by the already fitted sector area and density
bounds. Let \(\Delta_j\) be the mismatch of \(A\) and \(B\)
on this disk. Its rounded label \(k\) has at least that
mass minus \(\Delta_j\), allowing a negative lower bound.

Use a central reference prism for label \(i\) along the
outgoing \(ik\) ray, of tangential coordinates
\([1/4,1/2]\) and \(u\)-projection in \([0,\ell/32]\).
Its density is at least .13 and its mass exceeds \(\ell/1000\).
After subtracting \(d(B,T_B)\), it has at least \(\ell/2000\)
of rounded label \(i\). Pairing it with the local rounded
label \(k\) gives inverted pairs in the orientation of \(T_B\).
The local disks are disjoint, so the pairs with first endpoint
in them can be added without duplication. In particular
\(\sum_j\Delta_j\le\Delta\).
Gaussian inversion (TI2), even with its coefficient relaxed
to one, gives
\[
 W_{\rm far}\le
     \frac{2000\,\mathcal T_\gamma(B;T_B)/\ell+\Delta}
          {(.65/2)t^2}.
\]
There is at most one other center and its weight is below
\(1/4\). Substitute (QP1) and the tilt bound into the last
display. It gives \(W\le1/4+\lambda(1+W)+b\),
where the checker bounds \(\lambda<10^{-22}\), \(b<10^{-115}\).
Thus \(W<1\). This substitution uses the same intrinsic \(W\)
on both sides, rather than a rough tilt bound in the final
right side.

Select the refined clock anew. It has \(E_B\le1.25\cdot10^{50}e\)
and the same \(\Delta\). The perimeter stability calculation
without the count feedback gives
\[
 d(A,\operatorname{Orb}T)\le5\cdot10^{13}e+\sqrt{1.25\cdot10^{57}e},
 \qquad d<3.6\cdot10^{-87},\quad \sqrt d<6.1\cdot10^{-44}.
\]
These bounds apply with the centroid-aligned fixed rounded
reference used in the tilt-clock comparison, by the same
(PSR3) centroid alignment argument. Retain the two optional local
clock shares of 32 when a local fit is needed. Their addition to
\(1/100+1/100+10/11\) stays below one.

## The exact midpoint–score identity and pressure bound

Let \(s=\sqrt r\), \(h_0=e/\sqrt2\), and
\[
   u_i(x)=T_s1_{A_i}(x),\qquad n(x)=1-\sum_i u_i(x)^2,\qquad
   n^\sharp(x)=\frac{s\sqrt\pi}{2h_0}n(x).
\]
Use independent standard \(Z_1,Z_2\) conditional on the common
Gaussian \(x\), so the two endpoints are
\(X=sx+h_0 Z_1\) and \(Y=sx+h_0 Z_2\).
They have correlation \(r\). Write \(q_A=1_{\{A(X)\ne A(Y)\}}\)
and \(w=(X+Y)/2\). If \(m_i=\mathbb E[Z\,1_{A_i}(sx+h_0Z)]\),
then the conditional contribution of
\((Z_1+Z_2)/2\) times \(q_A\) is \(-\sum_i u_i m_i\).
Also \(m_i=(h_0/s)\nabla u_i\), and
\(\int \nabla(\sum_i u_i^2)\,d\gamma=-\int x n(x)\,d\gamma\)
by Gaussian integration by parts. It follows that
\[
        \mathbb E[w q_A]
          =\left(s+\frac{h_0^2}{2s}\right)\int x n\,d\gamma
          =\frac{1+r}{2s}\int x n\,d\gamma .                  \tag{QP2}
\]
In a physical translation by \(tv\), the Gaussian midpoint
density is evaluated at \(w+tv\). Its variance is
\(a^2=(1+r)/2\), so the cut derivative has the sign and factor
\[
          \partial_v N_r(A)
                    =-a^{-2}\mathbb E[(w\cdot v)q_A]
                    =-s^{-1}\int (x\cdot v)n(x)\,d\gamma .
\]
For adjusted scores \(U_i-\beta_i\), translation changes the
ordinary volumes by \(-C v\), with \(C\) the centroid map.
Thus stationarity gives \(2\beta\cdot Cv=\partial_v N_r(A)\).
The existing translation argument justifies this step by
cutoff and integrable Gaussian derivative. The centroid map
has least singular value greater than \(2/5\) by the coarse
centroid proximity to the simplex.
Since \(e\,s\sqrt{\pi}/(2h_0)>1\), it suffices to bound the
first moment of \(n^\sharp\) by \(1.3\cdot10^{56}e\):
the factor converting this moment to the price is less than
\(1.3e\).

Let \(p_0\) be the expected perimeter density of the common
unbalanced clock. Its pointwise upper bound has the form
\(p_0\le n^\sharp+J\) with \(J\ge0\), \(\int J\le1.13\cdot10^{50}e\).
Off the blend region this follows from the sharp (CSP1)
gradient density, its clipping error, and the binary bound.
On the blend region use the local-gradient bound and the
just proved \(W<1\). Also \(\int n^\sharp\le P_\gamma(T)\);
this uses the simplex rotation-chain bound, as in the
original clock argument. The mass-profile lower bound
(PSR5) gives \(\int p_0\ge P_\gamma(T)-1000e\).
It follows by integrating the nonnegative
\(n^\sharp+J-p_0\) that
\[
                    \|n^\sharp-p_0\|_1<2.27\cdot10^{50}e .
\]

Fix a balanced refined clock \(B_*\) with (QP1) and its
centroid-aligned simplex \(T\). The calibration constants
\(c_i\) are the reference bisectors divided by \(\sqrt3\).
Write \(\ell(C)=\sum_i\int c_i\cdot x\,1_{C_i}\,d\gamma\).
The centroid calibration gives
\[
 P_\gamma(T)-\ell(B_*)\le8400 E_{B_*}\le1.05\cdot10^{54}e .
\]
For every ordinary clock sample \(B_0\), balanced or not,
the calibration tilt is nonnegative and equals
\(P_\gamma(B_0)-\ell(B_0)\).
Also \(\mathbb E d(B_0,B_*)<6\cdot10^{13}e\).

Take a unit \(v\) and
\(\psi(x)=\operatorname{clip}_{[-60,60]}(x\cdot v)\).
Gaussian divergence for each label gives
\[
 \int\psi\,p_0\,d\gamma
  =\mathbb E\sum_i\int
      (\psi c_i\cdot x-c_i\cdot\nabla\psi)1_{B_{0,i}}\,d\gamma
        +\mathbb E\int\psi\,d\mathcal T_\gamma(B_0).
\]
The same formula for \(T\) has zero tilt. Compare \(B_0\)
with \(B_*\) in the volume term, charging at most
\(3601\cdot6\cdot10^{13}e\) on \(B_{60}\) because the
pair-vector differences have length one. In comparing
\(B_*\) with \(T\), the \(\psi c_i\cdot x\) term has
absolute value at most \(60[P_\gamma(T)-\ell(B_*)]\).
This uses the fixed sign of the pointwise reference score
regret, instead of an absolute label discrepancy.
The gradient term for \(B_*-T\) integrates to zero with
\(\nabla\psi\) replaced by \(v\), by exact balance.
The replacement only costs a Gaussian tail.
Finally,
\[
 \mathbb E\mathcal T_\gamma(B_0)
    \le 8400E_{B_*}+1.13\cdot10^{50}e+
                       60\cdot6\cdot10^{13}e+\text{tail}.
\]
To obtain this, subtract \(\ell(B_*)\), and bound the
remaining linear calibration difference of \(B_0,B_*\)
on \(B_{60}\) by \(60d(B_0,B_*)\).

All tail uses here are uniform down to \(e>10^{-368}\).
For the volume tests the tails are bounded by Gaussian
mass or first radial moments times \(60\) and numerical
constants. In comparing the clipped \(n^\sharp\) moment
with its full moment use \(n^\sharp\le2/e\) and
\(\int_{|x|>60}|x|d\gamma\le61e^{-1800}\).
This error is \(<e\) throughout the added range, using
\(\exp(7/3)>10\). The full reference perimeter moment
vanishes by \(120^\circ\) symmetry and its clipped
tail is bounded by the three ray Gaussian tails.
These estimates, the bound
\(60\|n^\sharp-p_0\|_1\), and the preceding calibration
costs give the asserted \(1.3\cdot10^{56}e\) bound.
Consequently
\[
                              \|\beta\|_2<2\cdot10^{56}e^2 .
                                                               \tag{QP3}
\]

## The pivot costs cubic inversion mass

Use the selected physical triple \(p\) of the bounded chart.
Its coarse central localization puts it within twice the
near coarse depth of the origin, so the phase-density
radius \(|p|/4\) meets its physical guard.
The cases \(|p|<16e\) are already below the bound below.
At \(p\), take the least-scoring reference label \(k\)
and greatest-scoring reference label \(i\), using the
\(T\) aligned with the fixed \(B_*\).
Then \(u=c_i-c_k\) has \(u\cdot p\ge.86|p|\).
On \(B_{|p|/4}(p)\), all these projections are
greater than \(|p|/2\).
Since \(p\) is an actual triple, the phase-density lemma
gives actual label \(k\) Gaussian mass at least
\(c_1|p|^2\) there, where
\(c_1=1/(10\cdot16\cdot16384)\).
The density floor \(1/10\) holds throughout this ball.
Subtracting \(\Delta_*\) leaves at least \(c_1|p|^2/2\)
of rounded \(B_*\)-label \(k\) if
\(\Delta_*<c_1|p|^2/2\).

Take a reference \(i\)-prism tangent to the outgoing
\(ik\) ray, with tangent coordinate in \([1/4,1/2]\)
and \(u\)-coordinate in \([0,|p|/8]\).
It lies inside \(T_i\) and has Gaussian mass
at least \(.13 |p|/32>|p|/250\).
If \(d(B_*,T)<|p|/500\), its rounded label \(i\)
mass is at least \(|p|/500\).
These two rounded pieces form inverted pairs, so
\(\mathcal T_\gamma(B_*)\ge c_1|p|^3/1000\).
Thus the pivot bound is obtained by excluding the
four thresholds
\[
 16e,\quad (2\Delta_*/c_1)^{1/2},\quad
 500\,d(B_*,T),\quad (1000\,\mathcal T_\gamma(B_*)/c_1)^{1/3}.
\]
At \(e\le10^{-230}\) all four are below \(3.1\cdot10^{-56}\),
using \(d(B_*,T)\le100\sqrt{600E_{B_*}}\) and
\(\mathcal T_\gamma(B_*)\le8401E_{B_*}\).
This estimate replaces the former \(\sqrt d\) pivot in the
midpoint and pinning budgets.

## Complete the comparison

Use the near physical patch \(\ell_c=6\cdot10^{-36}\),
far patch \(\ell_f=3.1\cdot10^{-26}\), near coarse depth
\(4\cdot10^{-6}\ell_c\), and loose far depth \(10^{-19}\).
Both coarse phase density tests pass with \(d<3.6\cdot10^{-87}\).
The far tight-depth inversion and the two local tilt orientation
tests retain their existing chart margins, using the refined
\(B_*\) perimeter and mismatch. The direct coarea fits use
their old tolerances and the old scales \(S_c=10^{137}\),
\(R_{\rm launch}=9\cdot10^{152}\).
The relative tilt and local mismatch inputs of these fits do
not increase with \(e\), since their observation radius is
\(16e\) times the model scale and each numerator is bounded
linearly in \(e\). The larger central physical width still fits
within the necessary phase-density and compact buffers.

Retain arm radius \(2\cdot10^{151}\), observation radius
\(2\cdot10^{152}\), and binary chart support \(2.1\cdot10^{149}\).
Use (QP3) and the cubic pivot in the signed force,
local midpoint, and pinning inputs. The checker uses
the existing three-ridge quadratic Taylor bound rather than
the older squared weight remainder. It verifies the
one-fourth quadratic repair budget, the linear pinning term
below half the stated fit target, and annular error below
\(10^{-75}\) times its squared target. The linear ratio at
the top endpoint is about \(0.253\).
The final core and exterior coefficients still exceed \(0.0019\).
Together with exterior confinement this excludes nonsimplex
maximizers throughout the stated added range. Dimension
reduction and the balanced voting consequence retain their
established scope.

[Previous tilt clock and chart](THREE_CELL_NEAR_ONE_TILT_CLOCK.md)
· [Gaussian weighted inversion](THREE_CELL_TILT_INVERSION_COMPARISON.md)
· [Exact translation formula and centroid map](THREE_CELL_NEAR_ONE_TRANSLATED_PRESSURE.md)
· [Unpriced entrance replay](check_three_cell_unpriced_gradient_clock_191.py)
· [Composed directed replay](check_three_cell_near_one_quadratic_pressure_230.py)
