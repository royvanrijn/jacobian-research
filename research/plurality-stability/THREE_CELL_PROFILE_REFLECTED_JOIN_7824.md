# Three-cell simplex optimality through \(489/625\)

At every \(\rho\in[781/1000,489/625]=[0.781,0.7824]\), the
regular simplex uniquely maximizes Gaussian noise stability among
balanced three-cell partitions in every dimension \(d\ge2\), up to
rotations, relabelling and null sets. The sharp asymptotic balanced
low-influence voting bound holds on the same interval. Together with
the [certified lower interval](THREE_CELL_PROFILE_REFLECTED_JOIN_781.md),
this gives the conclusion for all \(0<\rho\le489/625\).

## The right endpoint

Use the [relative-reserve profile comparison](THREE_CELL_PROFILE_SINE_COMPARISON.md#fixed-comparison)
at the exact singleton rate \(\rho=489/625\) with reserve
\(\epsilon_+=1/8000\). Write \(p_*=(1/3,1/3,1/3)\),
\(d_s=1-s^2\), and \(X_s(p)\) for the gain of the aligned-arc upper
bound over the simplex. The starting adverse hypothesis for a
nonconstant balanced profile is
\[
 X_\rho(p)\ge-\epsilon_+d_\rho\|p-p_*\|_{H_{0,\rho}}^2 .
\]
The lower rows increase at each update. This gives the threshold
\(2-\tau-\epsilon_+\) for the retained modal form at every stage,
where \(\tau\) denotes the omitted-mode bound. The verifier
uses this threshold to reconstruct the live modal ellipsoid
and retains each activated sine gain in the following updates.

| Stage, zero-based | Sine gain | Low-amplitude cutoff | Resolvent price | Priced boxes | Analytic boxes | Directed support upper, rounded up |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | \(33/20\) | \(37/200\) | \(123/25\) | 301 | 39 | 2.240020339 |
| 9 | \(11/5\) | \(37/200\) | \(217/50\) | 783 | 46 | 2.241832063 |
| 16 | \(119/50\) | \(201/1000\) | \(17/4\) | 241 | 24 | 2.245570683 |
| 23 | \(53/20\) | \(197/1000\) | \(17/4\) | 580 | 25 | 2.244167732 |
| 29 | \(14/5\) | \(47/250\) | \(41/10\) | 555 | 30 | 2.246275768 |
| 40 | \(31/10\) | \(3/20\) | \(3\) | 130 | 0 | 2.249972528 |
| 52 | \(33/10\) | \(13/125\) | \(3\) | 154 | 0 | 2.249979977 |

The first five low-amplitude branches use the
[balanced tilted resolvent](THREE_CELL_BALANCED_TILTED_RESOLVENT.md).
Stages 40 and 52 use the
[full tilted residual metric](THREE_CELL_FULL_TILTED_RESIDUAL_METRIC.md)
with 1400 radial panels and 128 raw-moment bins. Their high-amplitude
branches use the
[twelve-feature joint signed metric](THREE_CELL_JOINT_SIGNED_SINE_PRICING.md).
Both metrics use the live reserve \(1/8000\). For every activation the
checker verifies the exact rational cover of the high-amplitude
domain and checks every priced and analytic leaf.

After 101 gain updates the centered norm plus the omitted tail is
below \(1.994680203<2-\epsilon_+\), a contradiction for \(p\ne p_*\).
It follows that \(X_{r_+}(p)<-\epsilon_+B_{r_+}(p)\), where
\(r_+=489/625\) and
\[
 B_s(p)=\int W_{0,s}\!\left(\sqrt{t/(1-s^2)}\right)
                    |p(t)-p_*|^2\,d\nu(t).
\]
Here \(W_{0,s}\) is the initial flat lower row at the singleton \(s\)
and \(d\nu(t)=e^{-t}\,dt\) is the physical radial measure.
The normalization is \(B_s=(1-s^2)\|p-p_*\|_{H_{0,s}}^2\)
by the physical change of variables. At \(r_-=781/1000\) the
[checked endpoint comparison](THREE_CELL_PROFILE_REFLECTED_JOIN_781.md)
gives \(X_{r_-}(p)<-\epsilon_-B_{r_-}(p)\), with
\(\epsilon_-=1/500000\). The checker pins the predecessor's source
and receipt and checks this endpoint scope.

## The correlation join

For the same physical profile at both correlations put
\(u(r)=r/\sqrt{1-r^2}\), \(u_\pm=u(r_\pm)\), and let
\(B_*=\min(B_{r_-},B_{r_+})\). The
[signed reflected curvature estimate](THREE_CELL_SHARP_REFLECTED_CURVATURE.md)
uses the initial singleton row at each endpoint separately.
The checker verifies \(3u_+^2<5\), which makes all degree-\(m\) kernel
curvatures nonnegative for \(m\ge6\). The radial operator bounds for
the remaining degrees are \((1.78,1.42,1.29,1.07,0.75,0.33)\).
Their joint angular bound is \(6.1|p-p_*|^2\). The signed score
curvature uses the factor \(9/32\) and eight equal \(u\)-subintervals.
Combining the two contributions gives
\[
 \partial_u^2 X_{r(u)}(p)\ge-C B_*,
 \qquad
 C<8.973176963,\qquad
 \frac C2(u_+-u_-)^2<0.000149455605 .
\]

With \(\lambda=(u-u_-)/(u_+-u_-)\), convexity after adding
\(CB_*u^2/2\) gives
\[
 X_{r(u)}(p)\le -B_*\big[(1-\lambda)\epsilon_-+\lambda\epsilon_+\big]
       +\frac C2(u_+-u_-)^2B_*\lambda(1-\lambda).
\]
The coefficient \((1-\lambda)\epsilon_-+\lambda\epsilon_+\)
is at least
\((\sqrt{\epsilon_-}+\sqrt{\epsilon_+})^2\lambda(1-\lambda)\)
by completing a square. The directed gap between this curvature
allowance and the chord charge exceeds \(0.0000091671718\).
Since \(B_*>0\) for nonconstant balanced profiles, the deficit is
strict throughout the interval. The constant-width angular equality
case and planar dimension reduction give the Gaussian uniqueness
claim. [Gaussian-to-discrete transfer](GAUSSIAN_DISCRETE_STABILITY_TRANSFER.md)
gives the voting consequence.

[Directed checker](check_three_cell_profile_reflected_join_7824.py) ·
[Exact endpoint receipt](three_cell_profile_reflected_join_7824_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_profile_reflected_join_7824.py --workers 3
~~~
