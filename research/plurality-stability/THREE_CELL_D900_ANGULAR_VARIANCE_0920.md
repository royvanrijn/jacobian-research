# D900 prices with retained angular radial variance

Use fixed physical D900 and second Laguerre probes at rate \(.920\).
Write their label vectors as \((x_a,y_a-x_a,-y_a)\) for \(a=1,2\).
The comparison applies to arbitrary balanced measurable circular widths.
The same circular profile and the same probes are used throughout
\([.892,.920]\).

## Finite angular variance with a full-kernel tangent

Let \(p(t)\in\Delta_3\) be the width profile at squared radius \(2t\).
Set \(d\nu(t)=e^{-t}dt\) and
\[
 h_i(t)=\sin(m\pi p_i(t))-\sin(m\pi/3)
\]
for a fixed harmonic \(m\ge1\). Normalize its kernel by \(2/(m\pi)^2\),
accounting for the two Fourier signs. Let \(D_m\) be the full row and
\(A_m\) its Dirichlet form. Let \(w_m\) be the row contributed by
polar degrees \(n\le D\), using the same harmonic. Each term in
the positive polar expansion has a nonnegative row, so \(w_m\le D_m\).
Write
\[
 M_m=\int w_m\,d\nu,\qquad
 B_m(h)=\int w_m|h|^2\,d\nu-M_m|\zeta_m|^2,\qquad
 \zeta_m=\frac1{M_m}\int w_m h\,d\nu .
\]
This form equals \(\inf_c\int w_m|h-c|^2d\nu\) and is increasing
in its row. By the [angular radial spectral gap](THREE_CELL_ANGULAR_RADIAL_SPECTRAL_GAP.md),
\(A_m-\alpha B_m\succeq0\) for \(0\le\alpha\le1-r^2\).
The assertion uses the full angular kernel.

At any bounded step template \(\psi_m\), apply the quadratic tangent
to \(A_m-\alpha B_m\) and keep \(-\alpha B_m(h)\) explicitly.
For a vector price \(\gamma_m\), also split the weighted sine mean
into its outside price and an inside linear correction. In addition
to the old \(A_m\) tangent, the resulting contribution is
\[
 -\alpha B_m(\psi_m)
 +M_m\big(\alpha|\zeta_m|^2+\gamma_m\cdot\zeta_m\big)
 +\int w_m\left[-\alpha|h|^2+
       \big(2\alpha(\psi_m-\overline\psi_m)-\gamma_m\big)
                   \cdot h\right]\,d\nu .                         \tag{AV1}
\]
Here \(\overline\psi_m=M_m^{-1}\int w_m\psi_m\,d\nu\).
The positive outside quadratic and the local negative curvature refer
to the same profile. The width triangle and exact ordinary balance
remain those of the [signed two-probe comparison](THREE_CELL_D900_JOINT_MOMENT_0920.md).

The unmodified angular tangents can be taken to finite degree
in their positive forms. For the tangents in (AV1) the PSD
assertion uses the full kernel, so the discarded tangent tail
must be charged. With polar truncation \(K\), the PSD positive-series
tail satisfies \(0\preceq A_{m,>K}\preceq D_{m,>K}\) as forms.
Its row mass is at most \(2(1+r)r^{K+1}/(m\pi)^2\), by the
polar coefficients \(b_{n,m}\le1\). The absolute tail cost is at most
this mass times \(\sum_i(\|\psi_{mi}\|_\infty^2+
4\|\psi_{mi}\|_\infty)\), by \(|h_i|\le2\) and
Cauchy–Schwarz. This retains the full PSD argument with finite
directed integration.

## Directed support and interval join

In the width support calculation use \(s=\sin(m\pi/3)\) and
\(h_i^2=(\sin^2(m\pi p_i)-s^2)-2s h_i\).
This scales the finite angular diagonal by \(1-\alpha\) and
adds \(2\alpha s\,w_m\) to its linear sine coefficient. Before
expanding the square, its contribution is nonpositive. The
existing full-diagonal width guard therefore applies with the
unexpanded linear coefficient. For \(t>16\) use the old sharp
radial bound and pay the additional linear support with
\(|h_i|\le2\) and the incomplete Gamma mass of \(w_m\).
The finite local support and its curvature are enclosed with
radial secants, width interpolation and directed Arb arithmetic.

In each product of radial and angular moment regions, the outside
price is convex and can be evaluated at the vertices. A small
number of harmonics is enough to improve the comparison on
complete conditional regions. The following reserves are rounded
down and hold at \(r=.920\).
\[
\begin{array}{c|c|c}
\text{region} & \text{retained harmonics} & \text{deficit reserve}\\
\hline
\text{top region in the balanced first box, specified sine means}
 &1,2& .004\\
\text{joint neighborhood of the directed width law} &1,2,3,4& .00368
\end{array}
\]
The exact moment bounds are in the [receipt](three_cell_d900_angular_variance_0920.json).
For the top region the first box is
\([.172,.201]\times[.166,.196]\), with \(x_2\ge0\), \(y_2\ge.255\).
The replay uses the 16 directed support cuts from the recentered
comparison and the designated six-component box for \(\zeta\).
For the second row, the replay verifies inclusion of the recorded law's
four physical moments and twelve weighted sine means strictly inside
the respective boxes, using exact balance and finite Gamma moments.

Both conditional regions join to the [.892 exterior comparison](THREE_CELL_D900_EXTERIOR_0892.md)
because the norm of the physical D900 moment exceeds \(.0259\).
If \(v=(r-.892)/(.920-.892)\), the [same-profile chord](THREE_CELL_D900_JOINT_MOMENT_0920.md#the-same-profile-interval-join)
gives deficit at least \(A(p)(1-v)+Bv-.00294v(1-v)\).
Here \(A(p)>0\) is the left deficit and \(B\) is the right reserve.
Both reserves exceed \(.00294\), giving strictness over the
full closed band on the specified joint regions.

## Complete west region

In the same first head rectangle, the entire halfspace \(x_2\le0\)
can be treated without prescribing any angular moments. Use two
retained harmonics, giving a ten-dimensional head
\((x_1,y_1,x_2,y_2,\zeta_1,\zeta_2)\).
The outer proof retains these ten moments of the same width vector.
It uses exact rational positive diagonal coordinates for the radial
quadratic and upper enclosures for the angular row masses.
The linear coefficient from these masses is enclosed using
\(|\zeta_{mi}|\le2\).

Prove the initial coordinate bounds by pricing all ten head
variables in both directions. Each leaf in a complete bisection
uses the exact secant \(s^2\le(l+u)s-lu\) on a coordinate interval
\([l,u]\). The directed checker bounds the resulting linear
functional over the same balanced profiles using nonnegative
multipliers for the leaf's inequalities. The local support
searches the whole width triangle. Width and radial secants
and the exact integrated tails account for its finite resolution.
The leaf bounds are independent of the finite LPs used to propose
the directions and multipliers.

The certified .920 deficit exceeds \(.00227\). Use the
[squared-rate chord with the second Hermite weight cap](THREE_CELL_SCALED_HERMITE_CHORD.md)
with curvature \(9/5\) and its 1024-panel enclosure on this band.
The right reserve required with a strict left endpoint and no
uniform numerical left margin is below \(.002132\).
This gives strict comparison throughout \([.892,.920]\) in the
whole west region, without either a phase-box restriction or a
contact slope assumption.

[Joint head checker](check_three_cell_d900_two_phase_west_head_0920.py)
· [Complete directed tree](three_cell_d900_two_phase_west_head_0920.json)
· [West price](three_cell_d900_two_phase_west_price_0920.json)

## Complete top region

The same first box now also closes on the entire region
\(x_2\ge0,\ y_2\ge.255\). The two-harmonic price and its directed
161-leaf joint head tree give a \(.920\) deficit greater than
\(.000538\) for all jointly feasible sine means. At \(.892\),
intersect the established exterior tree with the first box.
This gives 11 intersecting leaves and uses five raw prices.
On each clipped polygon, the convex quadratic price attains
its maximum at a vertex. The largest upper bound over the
polygons is below \(-.000699\).

In the squared-rate comparison the endpoint payments satisfy
\[
 \left(\sqrt{.000699/.892}+\sqrt{.000538/.920}\right)^2
    > \frac{9/5}{2}(.920^2-.892^2)^2.
\]
Both endpoints therefore join across \([.892,.920]\) for
every profile in the full top region. The same procedure on
the smaller upper cap \(x_2\ge0,\ y_2\ge.28\) gives the
stronger \(.920\) deficit \(.00420\) using 61 leaves. Either
proof allows arbitrary measurable width profiles there.

[Top head tree](three_cell_d900_two_phase_top_head_0920.json)
· [Top price](three_cell_d900_two_phase_top_price_0920.json)
· [Upper-cap head tree](three_cell_d900_two_phase_apex_head_0920.json)
· [Upper-cap price](three_cell_d900_two_phase_apex_price_0920.json)
· [.892 exterior certificate](THREE_CELL_D900_EXTERIOR_0892.md)

The original fixed-head law makes the independent tangents positive.
The improvement here is the retained negative angular variance and
shared nonlinear moments. The original upper slice and width-law neighborhood use specified
sine means. The larger west and top regions cover all their jointly
feasible means. The positive-\(x_2\) region below \(y_2=.255\) and
other surviving first heads remain to be covered for unrestricted .920.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_angular_variance_0920.py

[Directed regional checker](check_three_cell_d900_angular_variance_0920.py)
· [Finite charged price](check_three_cell_radial_angular_price_secants.py)
· [Original width-law obstruction](THREE_CELL_D900_WIDTH_GRAPH_OBSTRUCTION_0920.md)
