# Locating the junction with nested disks around a winning point

Let \(A\) be a balanced planar maximizer of Gaussian three-cell
noise stability at \(r=\cos\theta>0\), \(h=\sin\theta\),
\(e=2\sin(\theta/2)\), and let \(T\) be the simplex. As in
[GP3](THREE_CELL_GAUSSIAN_PATH_POTENTIAL.md) assume
\[
 W_A\le W_T,\qquad S'_r(A)\le S'_r(T),\qquad
 W_A=2N_A(\theta)-N_A(2\theta),\qquad N_A(t)=1-S_{\cos t}(A).
 \tag{C}
\]
Differentiate at fixed partitions. Put \(u=2.35\cdot10^{-5}\).

* **WD1.** In the band \(1.75\cdot10^{-5}\le\theta\le u\),
  (C) gives exactly one adjusted triple tie in the plane.
  It is regular in \(B_{.33}\), with three proper arms of
  distinct tags and only possible additional binary components.
  The proof first locates the tie by degree. It then gives
  displacement below .00162 before the final rigidity test.
* **WD2.** Under (C) for \(0<\theta\le u\), \(A\) is the
  simplex up to symmetries and null sets. In particular every
  nonsimplex [RR8 minimum-ratio witness](THREE_CELL_RANK_ROUNDING.md)
  satisfies
  \[
                   2.35\cdot10^{-5}<\theta<\arccos(.90264).
  \]
  For \(0<t\le u\) a failure of optimality or uniqueness in
  \((0,t]\) forces a strict value failure in \((t,2t]\).

The obstruction [PF4](THREE_CELL_PRINCIPAL_FACES.md) allows
a displaced junction under a small perimeter excess. We use the
adjusted winner equations on disks centered at **every** proposed
misplaced winner, together with the finite changes allowed by
maximality. This supplies input for a degree argument at a much
larger radius than the .00002 required by PF3. The final signed
comparison uses the three arms directly.

## Initial estimates

Write \(\phi,\Phi\) for the scalar normal density and cdf,
\(f=\phi(0)\), \(\rho(t)=f\phi(t)\), \(P_*=3f/2\).
Use the polar frame of [MR1](THREE_CELL_RATIO_REGRET.md)
with label vectors \(c_i\) at pair distance one and depths
\(d_k(x)=\max_i(c_i-c_k)\cdot x\). Let \(B\) agree with \(A\)
inside a generic radius in \((10.99,11)\) and be constant
outside. Put \(L(B)=\int d_{B(x)}(x)\,d\gamma_2\) in that
frame. We use
\[
 \begin{split}
 P(B)&<P_*+1.731h,\qquad P_*^2-W_1(A)<58h,\\
 L(B),\quad \mathcal E(B)&=P(B)-P_*+L(B)<\epsilon=.00172,\\
 \operatorname{osc}\beta&<.051h ,
 \end{split}                                                     \tag{1}
\]
where \(W_1\) is first Hermite weight, \(\beta\) is the price
vector and \(A\) selects a maximizer of \(T_r1_{A_i}-\beta_i\)
almost everywhere. Below, a winner at a point can be tied.
By [NI2](THREE_CELL_NETWORK_INTERACTIONS.md) the orientation
error \(\mathcal E\) integrates \(1-m\cdot(c_j-c_i)\)
against Gaussian length on interfaces oriented from \(i\) to
\(j\) with unit normal \(m\).

Here are details on enlarging the parameters in the earlier proofs.
Throughout this band \(h>.0000174\).

1. The short constant-tag cycles are excluded by PF1. For the
   full perimeter in \(B_{11}\) use the proof of GP3 through
   its path integral and the short-path alternative (7). With
   \(U=u\) the second row in GP (6) still works. The checker
   re-evaluates those integrals, including the predictor shift
   and the trivalent price allowance. Multiply the resulting
   path coefficient 37 by \(1.003/1.002\) to cover the density
   tilt through ten noise units, giving less than 37.04. With
   \(z=.431,c=.045\) in NI1 the excess coefficient is at most
   \[
    \frac{P_*\ell-.075+2f(.0601)(37.04)e^{36u^2}/(1-u^2)^2}
         {1-u\ell}<1.73,\quad
          \ell=1900u+10^{-20}/.0000174 .
   \]
   Clipping costs at most \(11e^{-60}\), changes mass at most
   \(e^{-60}\) and first absolute moment at most \(12e^{-60}\).
   Apply [CPV (13)](THREE_CELL_CENTROID_PENALTY.md).
2. In the MR1 polar calculation with \(D=P_*^2-W_1(A)\)
   and traceless coefficient \(y\), the RR7 bound as in
   [SPK1](THREE_CELL_SLACK_PACKING.md) gives \(y<.065\) and
   \(D\ge1.177L(A)-y^2\), using \(L(A)\le14D\).
   The increasing Hessian majorant at parameter \(t\) is
   \[
    H(t)=\frac{P_*}{k}
    \left[\frac{1-2/\pi}{2k^2}+2v^2+
             vf(v/k+2f+v)^2\right],\qquad k=1-t,\quad v=2ft/k .
   \]
   Integrate it twice before taking a uniform constant.
   For \(0<T_0\le.11\) the normalized integral
   \(2\int_0^1(1-s)H(sT_0)\,ds\) is below .14 by ten
   right endpoint bounds with exact linear weights.
   Hence \(L(A)\ge T_0y-.07T_0^2\). At \(T_0=.11\)
   this excludes \(y\in[.0275,.065]\) by concavity of
   \(1.177(T_0y-.07T_0^2)-y^2\) and the two endpoint tests.
   At \(T_0=4y\) it gives \(L(A)\ge2.88y^2\), hence
   \(L(A)\le1.21D\). The least centroid singular value
   \((P_*-L(A)-y)/\sqrt2\) exceeds .39. This proves the
   orientation and regret bounds in (1).
3. SPK1's weighted divergence estimate gives directional and
   radial second moments of \(dP(B)\) below 2.04 and 3.05,
   using \(121\epsilon\) plus \(\sqrt{10/3}\) and \(\sqrt8\).
   Thus SPK (4) holds with 2.05 by the clipping error.
   In [DF1](THREE_CELL_DIRECTIONAL_FLUX.md) use the PF2
   retained-level argument with threshold \(10^{-7}f\),
   search radius \(6.5h\), \(D_C\le350\theta\) and
   \(\tau=.008\). The error in the translated lower bound is
   \[
    \eta=6[(350u+.8\tau)(.64u)+.16\tau^2]+10^{-7}.
   \]
   With \(k_0=1/(2f)\), the price span divided by \(h\) is
   at most
   \[
    \frac{\sqrt2[\eta+T_9+.54(2.05)\tau^2+5.51u e^{9\tau}]}
         {.39(1+r)k_0r\tau}<.051 .
   \]
   Use .0000174 in the denominator of the DF1 tail \(T_9\).

## Gaussian mass at an actual winner

Suppose \(k\) wins at \(x_0\), \(|x_0|\le R<3\). For
\(260u<b\le.2,\ (R+b/2)b<.68\), put
\[
 w=(R+b/2)b,\qquad q=1.5w,\qquad
 M_b=\left(\frac{1.36b(1-e^{-q})/q-.0084-
                .3\sqrt\pi b^2e^{w/2}}{6(.411)}\right)^2 .
\]
Use this formula only with positive numerator. In the disk of
radius \(b\) about \(x_0\), label \(k\) has Gaussian mass at
least \(\rho(|x_0|)M_b\) and ordinary area at least
\(M_b e^{-Rb}\). Indeed the posterior mass at the winning
point exceeds .331 by the price bound. Apply the radial cuts
[SE1](THREE_CELL_SECTOR_ESCAPE.md) with the .055 row to get
ordinary area above 100 in noise units at radius \(260e\).
Then use the Gaussian mass integration in MR2. The conditional
exponent allowances there can be .0003 with .00015 multiplying
the displacement norm in the upper bound. These keep .411 for
the mean outward displacement and the subtraction .0084 covers
\(1.36(260u+.0003b)\). The bracket in the MR2 integration
is positive on the range since
\(1.36e^{-1.5(.68)-.0003}>.6(.2)\sqrt\pi e^{.34}\).
The ordinary area assertion follows by comparing densities to
the density at the center. All these disks are inside the cut.

## First full slice among nested disks

Use the wedge between two successive simplex bisectors, enlarged
by .001 radians each side. Let \(k\) be the opposite label and
\(i\) the better of the other two at \(x_0\). As in DF2 use the
outgoing \(ik\) ray and \(c_i-c_k\) as coordinates \((t,z)\).
For radii in \([R_0,R]\) we have
\(z_0\ge d=.865R_0,\ |t_0|\le.502R\).
Assume \(k\) wins. For \(b<d\) call the disk successful if a
positive measure of vertical slices meet its \(k\)-part in
positive length and are filled by \(k\) from zero to \(D=d-b\)
up to null sets. We may choose a regular one-sided trace.

If a disk of radius \(b'\) fails, almost every slice meeting
its \(k\)-part in positive length has a downward crossing
\(m_z<0\) out of \(k\) between zero and a point of that part.
The weighted projection of those crossings costs at least
\[
                  C_{b'}=\frac{\rho(R) M_{b'}}{2b'}.            \tag{2}
\]
Indeed on a fixed slice choose the first such crossing from
zero. It is below almost every point of the seed on that
slice, since the seed lies above the entire required interval.
Its density dominates theirs by monotonicity for \(z\ge0\).
Integrate the seed mass using length at most \(2b'\) and use
coarea for \(\int |m_z|\,dP\). The two reference normals
out of \(k\) are \((0,1),(-\sqrt3/2,1/2)\), so this is paid
by orientation error.

Stop at the first successful disk of radius \(b\). Let \(C\)
be (2) for the immediately preceding disk, zero for the first
test. No costs from different failed disks are added.
Use the strip to the right of a successful slice as in DF2,
with \(s\) distance to its right, \(0<z<D,\ 0<s<3\).
On the \(j\)-th hundredth panel set
\[
 Q=\rho(.502R+b+j/100)e^{-D^2/2},\qquad Y=y e^{-j/100},\qquad
 a(s)=\int_s^3YQ,\quad g=Q-\sqrt{Q^2-a^2}.
\]
Put \(\lambda=\sup a/Q<.5\).
After paying the flux of \((a,-g)\) on the internal boundary
as in SPK2, the residual at a downward crossing is at least
\(\sqrt{1-\lambda^2}|m_z|\) in units of actual density.
Indeed for density \(\rho_x\ge Q\), the modified normal
\(n+(a,-g)/\rho_x\) has horizontal absolute value at most
\(\lambda\) for the first normal and \(\sqrt3/2\) for the
second. Its vertical component is at least \(1-g/Q\)
and \(1/2-g/Q\), respectively. Apply Cauchy–Schwarz to
the horizontal term using the complementary vertical
coefficient. Outside the strip the full credit remains.

The entire successful seed is above the strip. Its regret
can therefore be charged separately even when some of the
downward crossings in (2) lie inside. The flux and slice
calculation of DF (4) now gives the necessary bound
\[
 a(0)D-\int g+\sqrt{1-\lambda^2}\,C
 \le \epsilon+\sqrt{2\int Y^2Q\,(\epsilon-D\rho(R)M_b)} .      \tag{3}
\]
Indeed a slice of occupied length \(w_s\) in the strip costs
at least \(Qw_s^2/2\) in regret and contributes \(YQw_s\)
to the divergence debit. Integrate and apply Cauchy–Schwarz.

Use shell endpoints in thousandths
\(329,332,340,360,400,460,520,600\). On each shell try radii
\(j/1000\) starting at \(j=10\) in unit steps until (2) exceeds
\(\epsilon\), forcing success by then. For each possible first
success use \(y=\max(.085,\min(.56,2D-.04-160C))\).
The checker bounds \(g\) and \(a/Q\) at the left of each panel.
Every case violates (3). Thus there is no opposite winner in
these wedges through radius .6.

## A joint bound on depth and density

For a selected label suppose some unit score difference \(n\)
has \(n\cdot x_0\ge d>0\), with \(|x_0|\le R\).
For \(0<t<d,\ |v|\le t\), let \(c=\operatorname{arctanh}(t/d)\).
The chord of the logarithm on \([d-t,d+t]\) gives
\[
 \begin{split}
 (d+n\cdot v)\rho(|x_0+v|)
 &\ge\sqrt{d^2-t^2}\,\rho(R)
           \exp[(cn/t-x_0)\cdot v-t^2/2]\\
 &\ge\sqrt{d^2-t^2}\,\rho(R)
    \exp[-t^2/2-\sqrt{(c-dt)^2+(R^2-d^2)t^2}]=:F(t).
 \end{split}                                                    \tag{4}
\]
This keeps the displacement common to the score and density.
Each selected label may use its own \(n\).

Start the one- or two-label differential bound NI (3) at
\(b\) with \(v(b)\ge\sqrt{M_b e^{-Rb}}\) for the square
root of occupied area. As in NI3 take 200 equal panels up
to \(\min(d,1.3)\), taking the area at the left and the density
at the right to bound growth below. For the resulting area
lower bounds \(V_j\) use the nonincreasing weights
\(F_j=\max_{k\ge j} F(t_k)\), setting the last weight to zero.
Each is a lower bound throughout the corresponding disk by
nesting. Thus regret is at least
\(\sum_{j=0}^{199}V_j(F_j-F_{j+1})\).
Try \(b=.065,.08,.10,.12,.15,.18,.05\) until this exceeds
\(\epsilon\). This excludes the opposite label on shells
of width .02 through radius 1.2 starting at .6.

## From the wedges to a single junction

For each axial label construct the moving cap of SPK2 starting
at \((1.05,.72)\), with 120 equal normal-angle steps from zero
to \(\pi/2\) and curvature \(k=p\cdot n-.155\) taken at the
start of each arc. The final upper point is in
\((2,2.01)\times(.044,.045)\). Use (4) for the two rivals
on every covering rectangle \([x,a]\times[-y,y]\) from an
arc starting at \((x,y)\) and ending at horizontal coordinate
\(a\), and also on the starting rectangle from 1.04 to 1.05.
Take \(R=\sqrt{a^2+y^2},\ d=.866x-y/2\).
All tests give strict exclusion.

On the cap boundary the curvature is below support minus
.153 by the SPK2 endpoint test. In the tangent graph argument
there take .003 arclength each way, turn at most .006 and
\(K_p=p\cdot n-.138\). The support variation and the graph
denominator cost less than .015 since
\(2.2(.006+1-\cos^3(.006))<.015\).
The interior collar of radius .0006 contains the test through
\(|Z|\le10\). The SPK2 normal bracket has mean at least
\(.068-10h^2\), so twice the surplus over one half exceeds
\(.135fh-10000h^3-2e^{-50}>.051h\).
This beats the actual prices in (1). The successive translates
of SPK2 give pure strips of half-width .72 to infinity.

Apply the SPK2 exterior removal by [ILC1](THREE_CELL_INTERNAL_CUT.md)
to the opposite label beyond 1.1 in each original wedge.
Its mass is at most \(\epsilon/(.865(1.1))<1/6\) and its
contracted points have separation at least .09 from the
remaining part almost everywhere. Consequently the opposite
label is absent there up to null sets. The \(3h\) disks about
\(rx\) for \(|x|\ge.33\) start beyond .329 and change angle
by less than .001. The same label is omitted on each such
disk by the wedges and pure strips. Hence no exterior tie is
possible and the common omission gives absolute degree one
at width \(\sqrt{8/5}h\) as in SPK2.

For the transfer use the SPK2 count on \(B_{.33}\). The checker
replays its bounds on the two local charges, the predictor
shift for [PM12](THREE_CELL_PREDICTOR_MASSES.md) and the
[BC](THREE_CELL_BALANCED_CENTERS.md) packing inequalities.
The count of at most two regular preimages and absolute degree
one give a single preimage. Boundary omission and rank along
the width and price paths preserve this count. Thus there is
one actual trivalent tie in the plane. Its different tags
cannot rejoin without another vertex. The arms are proper.

## A second perimeter estimate and signed balance

Restart SPK3 with these arms. The same-curve loss uses
\(R_x^2=(|x|+10h)^2\le |x|^2+.006\) in \(B_{11}\).
The radial moment in (1)'s proof gives loss below
\(.252(3.05+.006(.6))h^2<.77h^2\), apart from
\(2\phi(10)/10\). There are no short cycles by PF1.
For the missing starts at the tie \(p\), write \(a=e^{-|p|^2/2}\).
At arclength \(hs\) the density relative to the starting density
is at most \(e^{.33hs}\le1+.331hs\) for \(0\le s\le10\).
Instead of taking the endpoint tilt throughout, integrate it
against the missing tail. Since
\[
 \int_0^\infty(1+.331hs)\bar\Phi(s)\,ds=f+.331h/4
                 <f(1+.21h),
\]
the three starts cost at most \(3f^3ha(1+.21h)\).
Keep the MR4 distinct-arm terms with factor \(a(1-1.66h)\)
as in SPK3. The first-order terms cancel as in MR4. Including
the tails gives excess below \(1.005h^2\) before clipping,
using \(.77+.21(3f^3)+1.66(.116)\) for the main coefficient.
Thus CPV (13) gives first Hermite deficit below \(34h^2\),
and MR1 gives \(L(A)<41h^2<4.21\cdot10^{-8}\).
The [AA1](THREE_CELL_ARM_ALIGNMENT.md) orientation integral
is below \(43h^2+10^{-19}<5.2\cdot10^{-8}\) by Gaussian
divergence on the original curves with its cutoff.

For radius .014 in \(B_{.6}\) the SE1 density coefficient
is above .09, starting the improved integral at \(245e\).
Thus depth .024 costs at least
\(.09\rho(.614)(.010)(.014)^2>41u^2\).
At radius .055 in \(B_{3.61}\) use .066 starting at \(260e\),
giving SE (3) and its pure directions. The AA transverse slices
now give \(|p|<.00162\) and direction errors below .0015.
This completes WD1.

Apply [UA1](THREE_CELL_UNIFORM_ARM_COMPARISON.md) through
displacement \(2\cdot10^{-13}\). Otherwise use the GP3 signed
comparison with the centered marginal correction of CPV3.
For the return estimates take displacement bound .0019, so
\(\exp(12(.0019)+30u)<1.025\). The subsequent signed test
can still use .002. The checker verifies the SE3 bounds and
the CPV3 correction to the coefficients \(56,135,685,.025,.085\).
The strict diagonal contradiction of SE (6) applies.
GP3 handles the lower angles. This proves WD2.

Finally RR8 supplies (C) at a minimum-ratio witness. For the
doubling statement maximize the gain through \(t\), choosing a
nonsimplex maximizer at an equality-only failure. The left
derivative gives the derivative comparison, so the two-step
comparison fails. The gain more than doubles at twice the
chosen angle, necessarily beyond \(t\). No unrestricted value
comparison on \((u,2u]\) is proved here.

## Replay

Run [check_three_cell_nested_winner_disks.py](check_three_cell_nested_winner_disks.py)
in the repository Python environment with assertions enabled.
It imports the GP, SPK, BC and SE scalar routines. The directed
calculations cover the inequalities and finite subdivisions.
The area, flux, degree and signed balance arguments require
analytic review.
