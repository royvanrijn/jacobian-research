# Signed phase prices in the .920 central head region

Use the ten normalized head coordinates \(h=(x_1,y_1,x_2,y_2,a)\)
and the diagonalizing map \(T\) of the
[central recentered comparison](THREE_CELL_D900_CENTRAL_RECENTERED_PRICE_0920.md).
Let \(a_{m,i}\) be the mean of
\(\sin(m\pi p_i)-\sin(m\pi/3)\) against the finite angular row of
degree 186, divided by its mass. Consider every balanced measurable
width profile with
\[
  (x_1,y_1)\in[.172,.201]\times[.166,.196],\qquad
  (x_2,y_2)\in[.105,.28]\times[.08,.23].
\]
The following faces give strict aligned-arc comparison throughout
\([.892,.920]\).

| Additional head condition | Directed gain upper at .920 |
| --- | ---: |
| \(a_{1,3}\le-.53\) | \(-.00034793\) |
| \(a_{1,3}\le-.55\) | \(-.00109722\) |
| \(a_{1,3}\le-.72\) | \(-.00782085\) |

Each price allows the full range of the remaining angular coordinates.
The broad face covers the low-third-label sine obstruction in both
the middle-centre and middle-east sampled boxes. The last two rows give
stronger reserves deeper in that face. The positive-width
constraints and ordinary Gaussian balance refer to one common
three-label width law.

## Pricing the complete face

Write \(z=Th\), \(Q(z)=\sum_j d_jz_j^2\), and \(Ah\le b\)
for the physical rectangle and the signed phase facet. The
positive coefficients \(d_j\) are the checked radial and first
two angular coefficients from the
[weighted angular variance comparison](THREE_CELL_D900_ANGULAR_VARIANCE_0920.md).
A single directed price gives
\[
 X_{.920}(p)\le C+\ell\cdot h+Q(Th).
\]
The price uses a new balanced radial step direction and eighteen
angular trial fields. The pointwise integral in \(C\) retains the
width diagonal and the signed shape terms before maximizing over
the width triangle.

The checker bounds the four radial coordinates jointly. It also
bounds the first and second normalized sine means of each label
jointly in a two-dimensional polygon. For each block \(J\), the
support inequalities use the same signed facet \(Ah\le b\) and
the usual balance prices. The exact vertex walk gives
\[
 Q(z)\le b_{\rm roof}+g\cdot z,\qquad
 b_{\rm roof}=\sum_J\max_{v\in{\rm Vert}(P_J)}
                     \left(\sum_{j\in J}d_jv_j^2-g_J\cdot v\right).
\]
Here \(P_J\) is the corresponding outer polytope. Convexity of
each vertex expression proves the bound throughout the block.
The four-dimensional walks have 88 vertices and each
two-dimensional walk has eight.

The price is fitted with \(\ell=\lambda^{\mathsf T}A-gT\), up
to directed coefficient rounding, with \(\lambda\ge0\). Since
each head coordinate has absolute value at most two, the
rounding charge is at most
\(2\|\ell+gT-\lambda^{\mathsf T}A\|_1\).
Thus the single common price bounds the gain on the complete face
by
\[
 C+b_{\rm roof}+\lambda^{\mathsf T}b+
       2\|\ell+gT-\lambda^{\mathsf T}A\|_1.
\]
The directed intercepts for the two prices are below
\(.062489467060\) and \(.075743605208\), respectively. The
\(-.53\) face uses the first price with the same support multipliers
and roof slopes. Increasing the phase cap increases each support
bound by its nonnegative phase multiplier times the change in
the cap. Replaying the vertex walks gives the transported reserve.
The .892 reserve \(.0006994055\) for the first rectangle and the
.920 reserve \(.00023\) give the
[same-profile chord](THREE_CELL_SCALED_HERMITE_CHORD.md) with surplus
greater than \(4.84\cdot10^{-7}\).

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_central_phase_price_0920.py

The checker accepts upper and lower phase facets and physical
subrectangles in the common first rectangle. The optional
\(--record\) selects one price. The optional \(--cached-price\)
uses its stored directed intercept and replays the outer proof.

[Exact phase price and support inputs](three_cell_d900_central_phase_price_0920.json.xz)
