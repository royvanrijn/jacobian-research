# Stage-74 frontier at the .788 endpoint

At \(\rho=197/250\), coupling the live residual norm to the
first tilted raw moment excludes the worst box of the scalar
comparison. A separate centered-label calculation reduces the
first-tilt quadratic remainder from \(24R^2\) to \(16R^2\).
With the original carried angular correction, the new coefficient
closes the first box that stalled in the numerical pass.
These are fixed-state comparisons. The subsequent
[complete endpoint cover](THREE_CELL_PROFILE_REFLECTED_JOIN_788.md)
uses signed features to avoid the scalar raw-square loss.

[Stage-74 state and carried angular penalty](THREE_CELL_STAGE74_WIDE_ANGULAR_TERMINAL.md)
· [Previously certified amplitude strip through \(21/250\)](THREE_CELL_STAGE74_WIDE_ANGULAR_EXTENSION.md)

## One pass over the remaining amplitudes

Set \(r=197/250\), \(d=1-r^2\), \(A=A_{74}\),
\(z=p-(1/3)\mathbf1\), \(f=z/A\), and \(\theta=R/A^2\).
The pinned state supplies \(A\le2552619/10000000\).
The pass covers \([21/250,2552619/10000000]\) with 13 closed
amplitude strips and 246 raw boxes. Each raw cover ends at
\(\min(71/40,R_{\max}/A_{\rm lo}^2)\), with
\(R_{\max}=0.10524023178826293\) from the state.
The raw grid is the existing 16-bin cover with the interval
\([0.94,1.0575]\) split at \(0.97,1,1.03\).
Prices use the pointwise clipped quartic minimum and 768
midpoint panels on \([0,6]\). The angular diagnostics use
80 midpoint panels on \([1/2,11/5]\).

Use the sign convention that a **positive upper bound** on
\((X_r-D)/(d A^2)\) is an unresolved comparison. The table
gives the largest upper bound among the boxes in each strip
for the old carried penalty, a stronger trial pair penalty
using the centered-plane vertex coefficient and a local
tradeoff \(K\), and the fixed-price update described below.
All entries in this table are numerical.

| \(A\) strip | Old carried penalty | Trial pair penalty | Fixed-price update |
| --- | ---: | ---: | ---: |
| \([.084,.085]\) | \(-.00175\) | \(-.00360\) | \(-.01056\) |
| \([.085,.087]\) | \(+.00028\) | \(-.00148\) | \(-.00883\) |
| \([.087,.090]\) | \(+.00318\) | \(+.00159\) | \(-.00645\) |
| \([.090,.095]\) | \(+.00812\) | \(+.00673\) | \(-.00232\) |
| \([.095,.100]\) | \(+.01261\) | \(+.01139\) | \(+.00135\) |
| \([.100,.110]\) | \(+.03512\) | \(+.03421\) | \(+.00942\) |
| \([.110,.125]\) | \(+.07234\) | \(+.07169\) | \(+.02230\) |
| \([.125,.145]\) | \(+.12675\) | \(+.12636\) | \(+.05990\) |
| \([.145,.170]\) | \(+.20344\) | \(+.20321\) | \(+.11186\) |
| \([.170,.200]\) | \(+.30903\) | \(+.30890\) | \(+.17793\) |
| \([.200,.225]\) | \(+.40643\) | \(+.40634\) | \(+.22116\) |
| \([.225,.245]\) | \(+.49178\) | \(+.49172\) | \(+.25440\) |
| \([.245,.2552619]\) | \(+.52300\) | \(+.52295\) | \(+.26503\) |

The old comparison's worst rectangle is
\([.245,.2552619]\times[1.645,1.75327334]\).
In its upper bound, the modal growth and price cost add
\(0.165712\). The pointwise charge and raw price credit subtract
\(0.094127\) and \(0.151281\), respectively. The raw-square term
\((r/(2\pi))24 A_{\rm hi}^2\theta^2\) adds \(0.602877\) at the
active raw endpoint. The old angular term subtracts only
\(0.0001773\), and the trial improvement subtracts \(0.0002335\)
in total. Thus the raw square accounts for the positive sign.
This locates the worst scalar relaxation row, with no inference
that its minimizing field satisfies the live constraints.

The trial pair penalty first leaves a positive comparison at
\([.087,.090]\times[1,1.03]\), with upper bound \(0.001587\).
At its right amplitude endpoint, a separate signed-shape pilot
before any angular correction gave a margin of \(+0.02237\) when the pointwise search
used the exact signed trigonometric shape on the mass triangle.
The scalar clipped approximation gave \(-0.00742\). The pilot
used 13 angles of the common modal direction, a 200-division
mass triangle and 500 radial midpoints. Its signs are numerical.
The norm and remainder refinements below yield the last column
by postprocessing the retained prices and charges, without
repricing or repeating the sweep. The corrected worst box is
the top amplitude strip at \(\theta\in[1.5275,1.591]\).

## Three rings at the two bottlenecks

The fixed-profile controls use 59 annuli with widths in the
simplex, ordinary balance, and the prescribed modal projection
and raw ratio, to numerical precision. The first-stall fit has
\(A=.0885\), \(\theta=1.015\), two equal width coordinates,
and squared normalized norm about \(1.0514\).
The two high fits have \(A=.247,\theta=1.695\), with modal
directions \(30^\circ,60^\circ\) from a centered label vertex.
Their squared norms are \(1.35957,1.20855\), exceeding the
live bound \(1.163787\). They probe the angular strength on
the width and moment data of the old worst rectangle.
Their aligned gains are already negative.

The test uses the finite normalized von Mises kernels at the
selected radii. In the first harmonic, it compares the independent
pair cap-Gram optima to a common triple of moments. A feasible
triple of consecutive arcs gives a lower value for the shared
optimum. A shared cap-Gram dual gives a numerical upper check.
In the full angular kernel, the search permits consecutive arcs
and one split label per ring. Each shared optimization uses the
same coloring of a ring for its two incident edges, with the
same pair weights in the independent and shared solves.
Assign the edges disjoint radial pair panels and use their
Gaussian capacities. Any joint correction uses the same
angular extraction as the corresponding independent control,
so its increment is measured relative to that control.

On the first-stall equal-pair fit the shared first harmonic gains
exactly zero by (EP4). The full-kernel restricted search also gives
zero to roundoff on the selected triple. On the high \(30^\circ\)
fit the first-mode increment is \(1.17\cdot10^{-8}\) and the
full-kernel one-split increment is \(8.33\cdot10^{-7}\),
against \(2.4591\cdot10^{-4}\) already charged on the same panels.
The \(60^\circ\) fit gives zero to roundoff in both comparisons.
These are in \(d A^2\) units. The restricted full-kernel result
does not bound what arbitrary shared shapes can achieve.
Numerically, valid independent pair upper bounds minus a
feasible shared triple give ceilings of \(0.001373\) and
\(0.000237\) on the unrestricted shared increments on these
two triples alone.

A whole-profile check avoids assuming consecutive arcs are optimal.
A feasible common consecutive assignment gives a lower bound
on the best compatible stability. Subtracting it from the
independently aligned value gives an upper bound on the total
available angular correction. The two high fits give about
\(0.44187\) and \(0.29498\) in \(d A^2\) units, each below
the original \(0.523\) scalar shortfall. This calculation uses
the positive polar expansion with a uniform analytic tail and
floating-point kernel integrals. These two profile-specific
ceilings do not control the full high branch.
[Shared-radius comparison, SA4](THREE_CELL_SHARED_ANGULAR_RADII.md#applying-a-three-radius-correction-at-finite-correlation)
· [First-harmonic equal-pair criterion, EP4](THREE_CELL_EQUAL_PAIR_ANGULAR_MOMENTS.md#when-the-pair-bounds-can-be-attained-simultaneously)

## A directed joint cap on the raw ratio

The stage state uses \(d\omega=W\,dn\),
\(dn=2y e^{-d y^2}\,dy\). Write \(w_1\,dn\) for the first
tilted probability measure, \(F=W\varphi\) for the normalized
modal score, and \(e\) for the unit modal label direction.
For an adverse profile, ordinary balance and the modal equation
give \(\int f\,dn=0\) and \(\int F f\,dn=e\).
The same state supplies \(\int W|f|^2\,dn\le N=1+H^2\),
where \(H^2\) is the recorded complementary squared norm ratio.
The simplex gives \(|f|\le M=\sqrt{2/3}/A_{\rm lo}\).
For \(\eta\ge0\) and real prices \(\lambda,\beta\), these
conditions give the shape-independent bound
\[
  \theta
 \le \eta N-2\lambda+\int
   \max_{0\le x\le M}
    \bigl[(w_1-\eta W)x^2+2|\lambda F+\beta|x\bigr]\,dn.
 \tag{JRT1}
\]
Indeed the raw quadratic plus the prices integrates to
\(\theta-\eta\|f\|_{L^2(\omega)}^2+2\lambda\).
The pointwise angular relaxation is \( |e\cdot f|\le |f|\).
This bound uses the modal equation, balance, and the live norm
on the same \(f\).

Use \((\eta,\lambda,\beta)=(83/25,251/100,1/5)\).
For \(y\le10\) write \(W=yP(y)e^{-r^2y^2}/4\). The row
polynomial \(P\) has strictly positive coefficients, so
\(w_1/W\le 8/(\sqrt\pi P(0))<\eta\). For \(y\ge10\), the
row is the constant \(11/25\), and the first tilt satisfies
\(w_1\le 20e^{-100r^2}/\sqrt\pi\). Thus the support is a
concave capped quadratic in every panel. The checker uses
8000 panels on \([0,6]\), exact \(dn\) panel masses and
directed bounds on its linear and quadratic coefficients.
On the tail discard the nonpositive quadratic part, and
integrate the absolute polynomial and constant in
\(F(y)=P_\varphi(y)e^{-r^2y^2}-c_\varphi\) using incomplete
gamma integrals. The certified bounds are

| \(A\) at least | \(\theta\) strictly below |
| --- | ---: |
| \(17/100\) | \(1.752\) |
| \(1/5\) | \(1.680\) |
| \(9/40\) | \(1.628\) |
| \(49/200\) | \(1.591\) |

In particular the worst original raw rectangle is empty on
the pinned state, regardless of its angular shapes.

## Centering the signed remainder square

Use the four signed trigonometric features \(g_j\), weights
\(c_j\), derivatives \(d_j=g_j'(1/3)\), and mean slack
\(\Delta=P_M-\sum_j c_jd_j^2>0\) of the shaped completion.
Write \(b_j(x)=g_j(1/3+x)-g_j(1/3)-d_jx\),
\(B_{ij}=\mathbb E_{\mu_1}b_j(z_i)\), and
\(h_i=\sum_j c_jd_jB_{ij}\).
The exact remainder after keeping the linear signed shape is
\[
  \sum_{ij} c_j B_{ij}^2
       +2\mu\cdot h-\Delta|\mu|^2,\qquad
  \mu=\mathbb E_{\mu_1} z .
\]
Since \(\mu\) is centered, completing the square gives an upper
bound \(\sum_{ij}c_j B_{ij}^2+|P_H h|^2/\Delta\), with \(P_H\)
the projection off the constant label direction.

For a point of the centered mass triangle put
\(u=z/|z|\) and \(V_{ij}=u_i^2 b_j(z_i)/z_i^2\), using the
continuous divided values at zero.
When \(R>0\), \(B/R\) is the mean of \(V\) for the probability
measure tilted by \(|z|^2/R\). Replacing \(c_j\) by its positive
part makes the resulting quadratic convex in \(V\).
Jensen therefore bounds the remainder by \(R^2\) times
\[
  \sup_{z\in\Delta_3-p_*}
  \left[\sum_{ij}(c_j)_+ V_{ij}^2+
   \frac1{3\Delta}\sum_{a<b}
       \left(\sum_jc_jd_j(V_{aj}-V_{bj})\right)^2\right].
  \tag{JRT2}
\]
The case \(R=0\) has zero remainder. The supremum includes the
directional limits at \(z=0\). The checker covers one
permutation chamber of centered unit vectors in angle
\([0,\pi/3]\). Along each ray the radius ranges from zero to
\(-1/(3\min_i u_i)\). Taylor interval polynomials enclose the
divided sine and cosine remainders without dividing by \(z_i^2\).
The 958 directed cells give an upper enclosure less than
\(15.999912\). Thus \(C=16\) is valid in place of \(24\).
The targeted replay on
\([.087,.090]\times[1,1.03]\) with the original wide-cube
angular correction and rounded prices gives directed margin
greater than \(0.00352186\).
[Signed shape and its original coefficient](THREE_CELL_786_SHAPED_TERMINAL_BRANCH.md#the-shaped-completion)

## Proof priority

Apply joint feasibility before investing in three-ring angular
optimization. The ordinary balance, modal projection and live
norm together already remove the worst high raw box. The next
large loss comes from discarding the signed tilted feature
vector and then bounding its quadratic cost by a scalar
multiple of \(R^2\). For the two high numerical fits,
\(24(r/(2\pi))R^2/A^2\) is \(0.52758\). The exact signed
completion with their measured tilted mean charges \(0.11700\)
and \(0.08007\), respectively. A joint support test should
retain these means and signed remainders with the same live
norm and mass triangle. It should keep the negative curvature
of the mean term and the negative trigonometric square.
For the smaller amplitude branch, the directed test above
supports extending the priced comparison with the centered
coefficient and the original angular correction first.

## Reproduction

The directed checker verifies the fixture pins and the four
caps, the uniform remainder coefficient, and one first-stall
rectangle. It imports the previously established live
stage-74 state. No new cold reconstruction was run.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage74_joint_raw.py

The numeric driver reproduces the single sweep. Its output
directory defaults to ignored scratch storage. The receipt
retains every tested box, fixed width fits and angular results.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/scan_three_cell_stage74_frontier.py

[Directed checker](check_three_cell_stage74_joint_raw.py)
· [Sweep driver](scan_three_cell_stage74_frontier.py)
· [Sweep and three-ring receipt](three_cell_stage74_frontier_sweep.json.xz)
