# Signed phase-depth localization and a shorter near-one launch

The centered regular three-cell simplex uniquely maximizes Gaussian
noise stability among ordinary balanced partitions in every
dimension \(d\ge2\) for
\[
                        1-\tfrac12\,10^{-354}\le r<1 .
\]
The sharp asymptotic balanced low-influence voting bound follows on
the same interval. Put \(e=\sqrt{2(1-r)}\). The composition below
covers \(10^{-368}<e\le10^{-177}\). The preceding near-one theorem
already covers the smaller noise lengths.
[Previous composed comparison](THREE_CELL_NEAR_ONE_SHORT_LAUNCH_185.md)

## A first-derivative unpriced repair estimate

Keep the two cutoff volume fields \(V_1,V_2\) from (UR1),
including the hole \(B_{10^{-3}}(x_0)\), and let
\(V_\theta=\theta_1 V_1+\theta_2 V_2\).
The volume inverse still uses the original bound \(10^{10}\)
on the fields and their first two derivatives. The pair-density
first derivative in (UR2) only uses the fields and their first
spatial derivatives. Before the cutoffs, each field and its first
derivative have norms at most \(2\) and \(10\). The outer cutoff
gradient has norm at most \(2\), and the hole cutoff gradient has
norm at most \(2\cdot10^3\). Consequently
\[
   \max(\|V_\theta\|_\infty,\|D V_\theta\|_\infty)
          \le 2(14+4\cdot10^3)|\theta|<10^4|\theta| .
\]
All the size and inversion hypotheses of (UR1) are retained.
In (UR2) use this bound in the midpoint and difference changes,
the lower singular value of the pullback, and the two
determinant derivatives. On the same support the pair-density
ratio is at most \(32\exp(-|z|^2/4)\) and its logarithmic
derivative is bounded by \(10^4|\theta|(40+4|z|^2)\).
The maximum of \(32\exp(-u/4)(40+4u)\) for \(u\ge0\) is
\(1280\). Thus the first derivative is bounded by
\(2000\cdot10^4|\theta|\,p_{2e}(x,y)\) on that support.
The unchanged separation and rotation-chain parts of (UR1)
bound the integrated disagreement on its support by
\((3+2m_\gamma)e\). Since \(|\theta|\le8\sqrt2\,m_\gamma\),
the repair cost is less than \(10^9 e m_\gamma\).

It follows that the mesoscopic tolerance in (UR3) can be taken
to be \([7\cdot10^9+67(1+|x_0|)]K^2\ell\).
Indeed the weighted cost before flattening is at most
\(2\pi\cdot10^9 K^2\ell\) and the flattening is unchanged.
The weighted constant-fill test stays in its small-error range
at the lengths below. This argument supplies the entrance
before any localization to a centered simplex.
[Uniform volume fields and repair, UR1–UR3](THREE_CELL_NEAR_ONE_UNIFORM_VOLUME_REPAIR.md)

## Two enlarged packing lengths

Use the preceding gradient-clock estimate (QCG1) and keep
\(\xi=9.4\cdot10^{-7}\), \(\alpha=.1245\) and
\(S_0=2.4\cdot10^{45}\).
In the unpriced packed disks take length \(10^{-48}\).
The model-transfer test uses the new unpriced coefficient and
the existing integrated angular seam. The total packed weight
is below \(1.3\cdot10^{96}\), and the expected perimeter excess
before conditioning is below \(1.13\cdot10^{144}e\).
The unpriced one-label fill has the smaller cost just proved.
The square-repaired orbit-distance estimate is
\[
  d(A,\operatorname{Orb}T)\le
    20e+\sqrt{80640\bigl(2.27\cdot10^{144}e+108\sqrt e\bigr)}
      <10^{-8}.
\]
It holds at \(e=10^{-177}\) and throughout the added range.

In the priced comparison enlarge the packing length to
\(2\cdot10^{-44}\), using the same two independent volume
directions in that stage and the pressure bound (QCG2).
The linear and cubic replacement cost before midpoint
flattening remains below \(6000K^2\ell\) in the model fit.
Its cubic contribution divided by \(K^2\ell\) stays below
\(.01\) there. The volume and scale bounds required by the
model-transfer test hold at the enlarged length.
The rough count is \(W_{\rm pack}\le1+900d/\ell^2\).
The first (priced) selected realization still gives
\(d<6\cdot10^{-33}\), and the two-center fit at radius \(9s/8\)
retains its tolerance at separation \(s=\ell\).
The central split radius is unchanged at \(1.3\cdot10^{-29}\).
The peripheral correct-label prism and the intrinsic packing
bound again give \(W_{\rm pack}<1\).

The refined balanced partition \(B\) therefore obeys
\[
 \Delta=\gamma_2(A\ne B)\le5\cdot10^{13}e,\quad
 E_B\le10^{48}e,\quad
 L_{\rm lin}(B)\le8400 E_B,\quad
 {\cal T}_\gamma(B)\le8401 E_B .
\]
These quantities concern the same fixed centroid orientation
of the rounded partition. The distance bound for the actual
partition is \(d<10^{-62}\), \(\sqrt d<1.1\cdot10^{-31}\).
The signed dyadic pivot estimate is unchanged and yields
\(|p_{\rm phys}|\le8.3\cdot10^{28}\sqrt e\le2.62529\cdot10^{-60}\).
The sharper working pressure remains \(2\cdot10^{56}e^2\).

## Phase-depth tests using linear score regret

The coarse physical phase-depth tests can use the signed
regret of this \(B\). Let \(c_i\) be the fixed centered simplex
vectors of side length one. If label \(i\) wins at \(x\) and its
distance from the closed sector \(T_i\) is at least \(d_*\), then
\((c_j-c_i)\cdot x\ge d_*/2\) for some \(j\).
Indeed if the nearest point of \(T_i\) lies on a ray away from
zero then the corresponding violated supporting inequality gives
the distance. If the nearest point is the vertex then \(x\)
lies in the cone of the two outer supporting normals, separated
by \(60^\circ\), and at least one of their projections is
at least \(|x|\cos(\pi/6)\). The same score-gap bound holds
directly for a violation of one supporting inequality by \(d_*\).
Choose the physical test radius \(s=\min(d_*/4,10^{-17})\).
Every point of \(B_s(x)\) has
\((c_j-c_i)\cdot y\ge d_*/4\).
Under the physical radius guards of (DP2), the area of \(A_i\)
in that ball is at least \(s^2/16384\). If its Gaussian
density floor is \(\phi_{\min}\), the portion retained in
\(B_i\) has Gaussian mass at least
\(\phi_{\min}s^2/16384-\Delta\). Therefore the winner incurs
\[
              L_{\rm lin}(B)\ \ge\
                \frac{d_*}{4}
                    \left(\frac{\phi_{\min}s^2}{16384}
                          -\Delta\right).                   \tag{QCG3}
\]
The argument applies to each label at a multiple tie by (DP2).
This covers the reference-plane and sector-distance depths
used in spectator exclusion and coarse triple localization. The radius \(s\) is capped independently of
the depth so that the (DP2) small-radius condition also holds
for the far loose-depth test.

Use \(d_*=4\cdot10^{-6}\ell_c\) in the near patch and
\(d_*=8\cdot10^{-10}\) in the far loose-depth test.
Keep \(\ell_c=9\cdot10^{-26}\), \(\ell_f=3.18\cdot10^{-26}\)
and density floors \(.13\) and \(2.9\cdot10^{-44}\).
In each case the right side of (QCG3) is strictly larger than
\(8400E_B\). Thus the same two-sided phase inclusion holds
with the new clock estimate.
[Actual winner phase density, DP2](THREE_CELL_NEAR_ONE_DENSITY_PACKING.md#dp2-density-propagation-at-every-radius)
· [Linear score and tilt calibration](THREE_CELL_TILT_INVERSION_COMPARISON.md)

For the tight far-depth test retain \(d_f=1.51\cdot10^{-30}\)
and enlarge the fixed-orientation inversion disk to
\(b=10^{-19}\). The disk and its binary neighborhood are
within the old buffers, since \(20b+4(8\cdot10^{-10})<10^{-3}/4\)
and \(14.027+b<14.028\).
The coarea fit on the disk still has error at most
\(2b^{3/2}\sqrt{8401E_B/\phi_{\min}}+\Delta/\phi_{\min}\).
It is less than the two-phase witness area
\((d_f/100)^2/16384\). If a tie were beyond depth \(d_f\),
its wrong-label fitted strip would have area greater than
\(.96bd_f\) after the fit error. The same correct-label
companion prism now gives a reversed-pair product larger than
\(8401E_B\) on the added noise interval. The fixed-orientation
far patch bounds and exterior seed construction therefore
continue to hold.
[Far inversion geometry](THREE_CELL_NEAR_ONE_SHORT_LAUNCH_188.md#fit-the-far-inversion-disk-in-the-fixed-centroid-orientation)

## Quantitative launch and final comparison

For the auxiliary annular launch take
\[
 R=3\cdot10^{120},\quad
 R_{\rm arm}=5.5\cdot10^{118},\quad R_{\rm obs}=5\cdot10^{119},
 \qquad
 \Lambda=8\cdot10^{-11},\quad
 \alpha_{\rm launch}=1.6\cdot10^{-13},\quad
 \xi_{\rm launch}=1.28\cdot10^{-30}.
\]
The calibration applies with the modified \(\Lambda\) in its
force test and in the subsequent good-shell energy. The
normalization gives directional error at most \(\Lambda/50\).
The descending-crossing geometry still has
\(\alpha_{\rm launch}<\Lambda/400\) and
\(\xi_{\rm launch}<\alpha_{\rm launch}^2/16384\).
The fixed-orientation tilt fit at radius \(16eR\), the two
binary joins, and the chart and observation support bounds
all pass at these scales. The resulting auxiliary slopes
are bounded by \(\Lambda\) in the same binary collars.
They are subsequently used in the actual shell ledger,
which retains the original final bounded-chart precision.
[Parameterized annular calibration](THREE_CELL_NEAR_ONE_LAUNCH_FORCE_MARGIN.md)
· [Good-shell construction and taper](THREE_CELL_NEAR_ONE_TAPERED_SHELL.md)

For the shorter anchored chart use wide binary fit radius
\(b_{\rm wide}=7\cdot10^{38}\) in noise coordinates, with
slope \(2\cdot10^{-6}\). The quadratic-support parameter is
\(p_{\rm sup}=100(4b_{\rm wide}+1)\). The support bound in
(QS2)–(QS4) is
\(\max(10^{93},10^{34}p_{\rm sup}^2)<8\cdot10^{116}\).
Use \(8.1\cdot10^{116}\) for the chart scale.
With the (AF5) forcing cap \(2\cdot10^{-175}\),
the squared slope estimate at this smaller radius still
has square root less than \(7\cdot10^{-26}\).
The same half-cut length \(65\) therefore gives the unchanged
short-cut area bound, and the final chart precision is kept.
The good-shell direction estimate stays below \(10^{-10}\).
The square root of its local slope budget is bounded by
\(3\cdot10^{-107}\).
[Quadratic binary support](THREE_CELL_NEAR_ONE_QUADRATIC_BINARY_SUPPORT.md)
In (RC1), with \(Q=21R/80\), the mass prefactor is below
\(2.03\cdot10^{183}\), since
\(8\cdot10^6Q^3<(2.03\cdot10^{183})^2\).
The directed replay bounds the pinning linear coefficient
divided by the target by \(.43\), the shell height by
\(10^{-89}\), and the annular error by \(10^{-75}\) times
the squared target. The two final comparison coefficients
are greater than \(0.0019\).
Together with exterior confinement these bounds give exact
simplex optimality and equality rigidity throughout the
added interval. Dimension reduction and the voting transfer
have their previous scope.
[Relative midpoint comparison](THREE_CELL_NEAR_ONE_RELATIVE_CURVATURE.md)

    PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -B research/plurality-stability/check_three_cell_near_one_short_launch_177.py

[Unpriced clock coefficient replay](check_three_cell_unpriced_gradient_clock_177.py)
· [Composed directed replay](check_three_cell_near_one_short_launch_177.py)

This extends the explicit optimality interval adjacent to one.
The intermediate correlation gap remains open.
