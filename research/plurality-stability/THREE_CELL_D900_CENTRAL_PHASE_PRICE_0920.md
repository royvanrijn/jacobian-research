# Complete central D900 first-moment rectangle through .920

Every balanced measurable width profile with first physical head
\((x_1,y_1)\in[.172,.201]\times[.166,.196]\) has strict aligned-arc
comparison throughout \([.892,.920]\). All second moments, all
angular moments and all ordinary realizations are included.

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
Every width profile in the displayed physical rectangle has strict
aligned-arc comparison throughout \([.892,.920]\), with its angular
coordinates unrestricted. The higher-sine proof below joins the
following low-sine estimates with reserve \(.00023\) at \(.920\).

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

## The complete higher-sine face

Suppose \(a_{1,3}\ge-.53\). Use two closed ranges for \(x_2\),
\([.105,.14]\) and \([.14,.28]\), and keep \(y_2\in[.08,.23]\).
There is a full width-law comparison on each resulting box.
The [new certificate](three_cell_d900_central_head_cover_0920.json.xz)
closes 321 and 221 head nodes, respectively. All branches use the
same exact normalized angular and radial head \(h\) of the
actual width profile.

Write \(z=Th\), \(Q(z)=\sum_j d_j z_j^2\), and \(\varepsilon=.00023\).
If \(X_{.920}(p)\ge-\varepsilon\), then each inherited oriented
price gives \(C_i+\ell_i\cdot z+Q(z)\ge-\varepsilon\).
Use the prior support planes of the normalized head and, on any
dyadic head box \([l,u]\), the rational secant
\[
 q_{[l,u]}(z)=\sum_jd_j\big((l_j+u_j)z_j-l_ju_j\big)
           \ \ge\ Q(z).
\]
Each price and this secant therefore impose an affine inequality
on any admissible \(z\) in the box. All the sides are necessary
for the same profile. A nonnegative rational combination of the
current inequalities, bounded over the closed box, either
contracts a coordinate or rules out the entire box when it gives
a strictly negative upper for zero. Contractions are rounded
outward to dyadic endpoints. Before splitting, only contractions
necessary under \(X_{.920}(p)\ge-\varepsilon\) are used.

On some branches a fresh support inequality is more effective
than a split. Let \(a_i\cdot z+c_i\) be the affine secants of the
price uppers on the current box and \(g_j\cdot z\le b_j\) its
physical, phase and coordinate bounds. If \(w_i\ge0\), \(\sum_iw_i=1\)
and \(\mu_j\ge0\), put
\[
 v=\sum_iw_i a_i-\sum_j\mu_jg_j,\qquad
 b=\sum_iw_i c_i+\sum_j\mu_jb_j .
\]
Then \(X_{.920}(p)\le v\cdot z+b\). The directed support
integral of \(v\cdot Th\) uses the complete width triangle at
each radius and one ordinary balance price. Its resulting cap
\(v\cdot z\le S(v)\) is valid before restricting to the current
box. The current box closes whenever \(S(v)+b<-\varepsilon\).
When the same support inequality is reused on another box,
the latter conclusion is checked anew against that box's
own inequalities. For a feasibility-only support, omit the
price mixture and require \(S(v)+b<0\).

The two trees use 180 and 120 additional support integrals.
They keep the earlier oriented prices, including the low-sine
prices as affine comparisons before taking their region-specific
head roofs. The same positive radial and angular residual in
all prices justifies the inherited template-separation credits.
The [checker](check_three_cell_d900_central_head_cover_0920.py)
replays all additional support integrals and rational inequalities,
covers both children at each split and verifies an empty frontier.
It also verifies the same-profile chord, using the left reserve
\(.0006994055\). The stored low-sine comparison covers
\(a_{1,3}\le-.53\). The union proves the stated full physical
rectangle for every correlation in the band.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_central_head_cover_0920.py

The replay can select either physical box with \(\texttt{--case}\).
The optional \(\texttt{--audit-bank}\) re-integrates the inherited
unconditioned support bank and the common residual separation
terms. The optional \(\texttt{--audit-intercepts}\) replays all
inherited single-price intercepts.

## Completion of the first physical rectangle

The remaining head branches have the same first physical rectangle,
\(x_2\ge0\), \(y_2\le.255\), and \(x_2-.65y_2\le .196\).
The directed certificate gives the same terminal reserve
\(.00023\) on each row below. No angular restrictions are used
in these four branches.

| Additional bounds on \((x_2,y_2)\) | Tree nodes | Additional directed supports |
| --- | ---: | ---: |
| \(x_2\ge .019,\ y_2\le .08,\ x_2+.64y_2\ge .078\) | 295 | 157 |
| \(x_2\ge .019,\ .23\le y_2\le .254,\ x_2-1.2(y_2-.23)\ge .065\) | 41 | 18 |
| \(.019\le x_2\le .105,\ .08\le y_2\le .23\) | 349 | 189 |
| \(x_2\ge .28,\ .08\le y_2\le .23\) | 1 | 0 |

For the third row the tree also uses the half blends of fourteen
pairs of old prices. A pair with templates \(G_i,G_j\) has a common
residual, so the half blend subtracts at least
\(\|G_i-G_j\|_{\mathcal R}^2/4\) from the mean intercept.
The checker can re-evaluate all the directed separation bounds
with \(\texttt{--audit-bank}\).
One such blend, between the west and middle-spine prices, has
separation greater than \(.00656255947\). The unblended search
persisted near a head that met the single-price constraints at
nearly equal values. This separation gives a substantial further
bound there. No new pointwise intercept is required.

For coverage, first apply the
[vertical strip and side comparisons](THREE_CELL_D900_CENTRAL_SHARED_CAPS_0920.md)
when \(x_2\le.019\), and the
[upper transport](THREE_CELL_D900_CENTRAL_TRANSPORT_0920.md)
when \(x_2\ge0,\ y_2\ge.254\). The
[far central halfspace](THREE_CELL_D900_RECENTER_0920.md)
covers \(x_2-.65y_2\ge.196\).
For \(y_2\le.08\), the first row and the inherited low cap split at
\(x_2+.64y_2=.078\). For \(y_2\ge.23\), the second row and the
inherited high cap split at \(x_2-1.2(y_2-.23)=.065\).
For \(.08\le y_2\le.23\), use the third row, the full central
and east boxes proved above, and the fourth row. This exhausts
all remaining second heads, including the splitting boundaries.
The six new trees contain \(1228\) nodes altogether. The same
profile is used at both correlation endpoints throughout.
