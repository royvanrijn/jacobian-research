# Directed contraction of one three-dimensional DV6 moment projection

Use \(J=14,\ N=12\) in (DV6). Let \(F_r(t,p)\) be its moment
integrand, with three label coordinates per slot. The radial slots
are \(r^jL_j(t)(p-b)\). The angular slots are ordered by increasing
degree \(n\), then by increasing positive harmonic \(m\le n\) of
the same parity. Each angular slot has label coordinates
\(\sqrt{2b_n q_{n,m}}(d\mu_n/d\nu)(a_m(p_i)-a_m(b_i))\).
Write \(C=-H_r\), \(m=\int F_r\,d\nu\), and \(C_{\rm tot}=\int C\,d\nu\).
[Exact polar comparison](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md)

The [retained input](three_cell_dv6_projected_net_inputs.json) gives
two exact dyadic scalar rows \(T_0,T_1\) over the moment slots.
On each slot map \((y_0,y_1,y_2)\) to
\[
  T_0 y_0(1,1,1)/\sqrt3
  +T_1\bigl(y_1(1,-1,0)/\sqrt2+y_2(1,1,-2)/\sqrt6\bigr).
\]
This describes an exact real matrix \(P\) from \(\mathbb R^3\)
to the moment space.

For \(r\in[3199/4000,3201/4000]\), \(a\in[27/100,33/100]\), and every
balanced profile with \(C_{\rm tot}\le a^2\), the directed bound is
\[
                      \frac{\|P^{\mathsf T}m\|}{a}<0.995703547514.
                                                                  \tag{PN1}
\]
Taking \(a=\|m\|>0\) gives a restriction on a three-dimensional
projection of every adverse moment of that norm. A matching matrix
bound as in (HD8) is needed to rule out the full amplitude range.
[Projected comparison criterion](THREE_CELL_HOMOGENEOUS_DILATION.md#bounds-that-retain-the-amplitude)

## Proof of support enclosure

For each unit direction \(v\) of the net, an exact dyadic price
\(\lambda\ge0\) and label price \(\xi\) give the support upper
bound \(\lambda+I\) at \(a_0=3/10\), where
\[
 I=\int\max_{p\in\Delta_3}
      \{v^{\mathsf T}P^{\mathsf T}F_r/a_0-\lambda C/a_0^2
                                    -\xi\cdot(p-b)\}\,d\nu .
\]
Balance removes the label price. Keeping the same physical prices
gives support at any \(a>0\) with \(C_{\rm tot}\le a^2\) bounded by
\(\lambda a/a_0+Ia_0/a\). Because the equal widths give \(I\ge0\),
this expression is convex in \(a\). The interval check therefore
uses its two endpoints.

In the radius integrand set t=s², so dnu=2s exp(-s²) ds. Replace the
diagonal angular kernel by its first 48 polar degrees for a support
upper bound. The discarded diagonal gains are nonpositive degreewise
by DV7, and all retained variances are still present. For any width u
and m, a_m(u)=sin(pi*m*u)/(pi*m). At n≤12 the combined diagonal and
variance term is 2β a_m(b)(a_m(u)-a_m(b)), with
β=2b_n q_nm. At later diagonal degrees it is β(a_m(u)^2-a_m(b)^2).
The bound is separable in the three widths. For any width triple p,
dependent rounding to adjacent mesh widths preserves both the
coordinate means and their sum. For example, the fractional parts of
the three scaled widths sum to an integer, and lie in the convex hull
of the 0/1 triples of that sum. Each coordinate has variance at most
1/(4*mesh²). A lower bound -L_i on the local width second derivative
gives an upper by a rounded-grid average plus L_i/(8*mesh²). At each
radius node use the exact integer maximum over grid triples; scalars
are rounded upward via the exact dyadic upper endpoints of Arb balls.
The width second derivative estimates use
|a_m''|≤pi*m and |(a_m²)''|≤2.

For each fixed p bound the radial second derivative over each panel
and interpolate endpoints. This bounds the radius integral by
the trapezoid on the nodal width envelopes plus L h³/12 for each
panel of length h and absolute second derivative bound L. The
positive width maximization error is already included at nodal
values. Radius basis terms are of type s^{n+1}exp(-s²/d) and
2s exp(-s²)L_j(s²); the direct derivatives are in the checker.
For Laguerre use |e^-t/2 L_j(t)|≤1 and its derivative bounds
j e^{t/2}, (j choose 2)e^{t/2}, following L_j'=-sum_{k<j} L_k.
Panel endpoints include s=1, the sole corner of w(t)=min(s,1).
Outside s=6, use C≥-epsilon_J w |z|² (DV7 and positive variances)
and bound the absolute score and prices with incomplete gamma
tails and |L_j(t)|≤e^{t/2}.

## Direction net and evidence

The exact P is equivariant under label permutations, acting trivially
on the common coordinate and by its standard two-dimensional
representation on the other two. Thus the usual spherical azimuth
need only range from 30 to 90 degrees in the displayed standard basis.
The retained directions are polar latitudes 18,36,…,162 degrees,
azimuths 30,45,60,75,90 degrees, and the two poles. The nearest angle
is at most 18/2+15/2=16.5 degrees=11π/120, by a meridional/circular path.
Any transformed moment vector has dot product with one retained
direction at least cos(11π/120) times its norm. The maximum enclosure
over all 47 directions throughout the box is
0.954700211433792, yielding the cap asserted above.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_dv6_projected_net.py --workers 6

[Directed checker](check_three_cell_dv6_projected_net.py)

The pinned inputs are dyadic integers, exact rational slab endpoints,
width mesh 144, radius panels 1200, diagonal degree 48, and cutoff
s=6. The checker treats the retained prices as exact for the specified box.
