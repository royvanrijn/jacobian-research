# Three-cell simplex optimality through \(1561/2000\)

At every \(\rho\in[39/50,1561/2000]=[0.78,0.7805]\), the regular
simplex uniquely maximizes Gaussian noise stability among balanced
three-cell partitions in every dimension \(d\ge2\), up to rotations,
relabelling and null sets. The sharp asymptotic balanced low-influence
voting bound holds on the same interval. Combined with the
[lower interval](THREE_CELL_PROFILE_REFLECTED_JOIN_775.md), this advances the
upper endpoint of the certified lower interval to \(1561/2000\).

## The right endpoint

Use the [relative-reserve profile comparison](THREE_CELL_PROFILE_SINE_COMPARISON.md#fixed-comparison)
at the exact singleton rate \(\rho=1561/2000\) with reserve
\(\epsilon=10^{-5}\). With \(p_*= (1/3,1/3,1/3)\) and
\(d_\rho=1-\rho^2\), its starting hypothesis for an adverse nonconstant
width profile is
\[
 X_\rho(p)\ge -\epsilon d_\rho \|p-p_*\|_{H_{0,\rho}}^2,
\]
where \(X_\rho\) is the aligned-arc gain relative to the simplex.
Since the lower rows increase at every update, this hypothesis gives
the threshold \(2-\tau-\epsilon\) for the retained modal form at every
stage, with \(\tau\) its omitted-mode bound. The replay uses the same
reserve in the moment budgets and low-amplitude estimates. It retains
each activated lower bound on the first sine gain for subsequent
stages.

| Stage, zero-based | Sine gain | Low-amplitude cutoff | Resolvent price | Priced boxes | Analytic boxes | Directed support upper, rounded up |
|---:|---:|---:|---:|---:|---:|---:|
| 6 | \(7/4\) | \(37/200\) | \(5\) | 277 | 25 | 2.243188712 |
| 12 | \(11/5\) | \(37/200\) | \(217/50\) | 783 | 46 | 2.244013049 |
| 19 | \(119/50\) | \(201/1000\) | \(17/4\) | 241 | 24 | 2.249359474 |
| 26 | \(53/20\) | \(197/1000\) | \(17/4\) | 580 | 25 | 2.246101598 |
| 32 | \(14/5\) | \(47/250\) | \(41/10\) | 555 | 30 | 2.249701099 |
| 42 | \(149/50\) | \(87/500\) | \(4\) | 791 | 35 | 2.249970684 |
| 55 | \(63/20\) | \(77/500\) | \(14/5\) | 102 | 0 | 2.249283249 |
| 87 | \(33/10\) | \(109/1000\) | \(393/100\) | 140 | 0 | 2.249992293 |

The low-amplitude branches use the
[balanced tilted resolvent](THREE_CELL_BALANCED_TILTED_RESOLVENT.md),
with the [full tilted residual metric](THREE_CELL_FULL_TILTED_RESIDUAL_METRIC.md)
at stage 55 using 1400 radial panels and 128 raw-moment bins. For each
activation the checker reconstructs the live modal ellipsoid, verifies
the matching stage fields and the exact rational cover of the
complementary high-amplitude domain, and checks its priced and analytic
leaves. Stages 55 and 87 use the
[twelve-feature joint signed metric](THREE_CELL_JOINT_SIGNED_SINE_PRICING.md).
Their spectra and all eight complete covers are included in this
endpoint receipt. Every priced support upper bound is below \(9/4\).

The terminal comparison of the 97-stage replay gives a centered norm
plus omitted tail below \(1.991867025<2-10^{-5}\). This contradicts the
adverse threshold for \(p\ne p_*\). Thus
\[
 X_\rho(p)<-\epsilon B_\rho(p),\qquad
 B_s(p)=\int W_{0,s}\!\left(\sqrt{t/(1-s^2)}\right)
                    |p(t)-p_*|^2\,d\nu(t),
 \qquad \rho=1561/2000,
\]
where \(W_{0,s}\) is the initial flat lower row at the singleton \(s\)
and \(d\nu(t)=e^{-t}\,dt\) is the physical radial measure.
The normalization is \(B_s=(1-s^2)\|p-p_*\|_{H_{0,s}}^2\) by this
change of variables. At the left endpoint the checker checks the
source pins and ordinary relative reserve of the
[corrected \(39/50\) comparison](THREE_CELL_PROFILE_SINE_78.md).
Its centered norm plus tail is below \(1.995401\).

## The correlation join

For the same physical width profile at each correlation, write
\(u(r)=r/\sqrt{1-r^2}\), \(u_\pm=u(r_\pm)\) and
\(r_-=39/50,\ r_+=1561/2000\). Apply the
[signed reflected curvature estimate](THREE_CELL_SHARP_REFLECTED_CURVATURE.md)
with the initial singleton row at each endpoint separately.
The checker verifies \(3u_+^2<5\), which makes all degree-\(m\) kernel
curvatures nonnegative for \(m\ge6\). For the lower degrees the radial
operator bounds \((1.78,1.42,1.29,1.07,0.75,0.33)\) bound the joint
angular quadratic expression by \(6.1|p-p_*|^2\). The signed score
curvature uses the factor \(9/32\) and eight equal \(u\)-subintervals.
Combining the two contributions gives
\[
 \partial_u^2 X_{r(u)}(p)\ge -C B_s(p)
 \quad(s=r_-,r_+),\qquad
 C<8.991630707,\qquad
 \frac C2(u_+-u_-)^2<0.000018772385<4\epsilon .
\]

Set \(B_*=\min(B_{r_-},B_{r_+})\) and
\(\lambda=(u-u_-)/(u_+-u_-)\). By convexity after adding
\(CB_*u^2/2\),
\[
 X_{r(u)}\le -\epsilon[(1-\lambda)B_{r_-}+\lambda B_{r_+}]
             +\frac C2(u_+-u_-)^2B_*\lambda(1-\lambda)<0
\]
for every nonconstant profile, because \(B_*>0\) and
\(\lambda(1-\lambda)\le1/4\). The constant-width angular equality case
and planar dimension reduction give the unrestricted Gaussian claim.
[Gaussian-to-discrete transfer](GAUSSIAN_DISCRETE_STABILITY_TRANSFER.md)
then gives the voting consequence.

[Directed checker](check_three_cell_profile_reflected_join_7805.py) ·
[Exact endpoint receipt](three_cell_profile_reflected_join_7805_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_profile_reflected_join_7805.py --workers 3
~~~
