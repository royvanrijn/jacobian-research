# Numerical map of balanced three-cell critical partitions at high correlation

**Status: numerical exploration.** Nothing here is a proof, a certified
bound or a directed error enclosure. The map records which balanced
planar three-cell critical partitions a discretized ascent method finds
at \(\rho=.90,.95,.98,.99,.995\), and how far below the simplex they
lie. It is meant to guide certificates, not to replace them.

## Method

The explorer
[explore_three_cell_threshold_dynamics.py](explore_three_cell_threshold_dynamics.py)
works on the box \([-5,5]^2\). The grid spacing is
\(h=\min(\sigma/6,\,.025)\) in every run below, with
\(\sigma=\sqrt{(1-\rho^2)/\rho}\) the kernel width. (The explorer's default
is \(\sigma/8\).) So \(h=.025\) for \(\rho\le.98\), \(h=.0236\) at
\(\rho=.99\) and \(h=.0167\) at \(\rho=.995\). The kernel is truncated at
\(7.5\sigma\).
The joint Gaussian density factors as
\(c\,a(x)a(y)e^{-\rho|x-y|^2/(2(1-\rho^2))}\) with
\(a(x)=e^{-|x|^2/(2(1+\rho))}\). The discrete stability
\(E(F)=\sum_i\langle aF_i,G*(aF_i)\rangle\) is therefore a positive
semidefinite quadratic form in the label fractions \(F_i\), and the
sampled Gaussian convolution \(G\) is applied by FFT.

*Hard steps.* Esedoğlu–Otto threshold steps reassign each point to
\(\arg\max_i(T_\rho F_i+c_i)\), with the multipliers fitted and boundary
cells split so the three masses are exactly equal. Near \(\rho=1\) an
interface moves by roughly \((1-\rho)\) times its driving force per
step. That is far below one grid cell, so hard fixed points include
grid-pinned artifacts. In a first attempt at \(\rho=.995\) with
hard steps only, ten inspected stopped states were connected
near-simplex partitions. Their simplex agreement was \(.93\)–\(.98\) and
their deficits ranged from \(6\cdot10^{-5}\) to \(8\cdot10^{-4}\). One of
them, at deficit \(7.5\cdot10^{-4}\), was rerun with the smooth
relaxation below. It reached the simplex to within \(2\cdot10^{-7}\) in
107 steps. A single hard step per update was also often too slow: one
random start was still moving after 300 steps.
(The [Gaussian threshold-limit note](GAUSSIAN_OUTWARD_THRESHOLD_LIMIT.md)
gives the Esedoğlu–Otto reference.)

*Smooth steps.* The search replaces the argmax by
\(F_i=\exp((s_i+c_i)/\tau)/\sum_j\exp((s_j+c_j)/\tau)\), where
\(s_i=T_\rho F_i\) and \(c\) is fitted to equal masses. This is the exact
mirror-ascent step for
\(\Phi(F)=E(F)+2\tau\sum_x m(x)H(F(x))\), where \(m(x)\) is the cell mass
and \(H\) is the label entropy. So \(\Phi\) never decreases, and \(\tau\)
is chosen to give interfaces about half a grid cell wide. The
fixed-point equation \(s=T_\rho\,\mathrm{softmax}((s+c)/\tau)\) is solved
by Anderson acceleration (history 8) on the score fields. An accelerated
step is kept only if \(\Phi\) does not decrease; otherwise the plain
step is taken and the history is cleared. The run stops when the
mass-weighted residual is below \(10^{-6}\). The relaxed state is then
hardened by argmax and polished by at most 400 hard steps, and the
sharp energy is reported. On these grids the fractional balancing is
only an approximate linear maximizer, so the polish keeps the best
state seen.

*Reference and noise floor.* Each worker relaxes and polishes the
simplex by the same procedure and reports deficits against it. The
reference agrees with the closed formula to within the values in the
table. Grid placement of a rotated simplex shifts the sharp energy by
up to the "simplex-class spread" in the table, which is the resolution
of this map.

*Classes.* A final state is in the simplex class when some rotated and
relabelled \(2\pi/3\) sector partition agrees with it on at least \(99\%\)
of the Gaussian mass. Other states are grouped by their numbers of
connected components and by their deficit rounded to \(10^{-3}\).

*Symmetric class.* Ascent from generic starts finds local maximizers,
not saddles. To locate the nearest nonsimplex critical points, a second
search restricts every iterate to partitions invariant under
\(x\mapsto-x\) combined with the label swap \(1\leftrightarrow2\). The
simplex is not invariant under this action. The functional is
invariant, so by the principle of symmetric criticality a critical
point within the invariant class is a critical point of the full
problem. Starts are symmetric strips, a central disk split by a
diameter, and symmetrized random fields.

## Results

The retained summary is
[three_cell_threshold_dynamics_map.json](three_cell_threshold_dynamics_map.json).
It records the commands, software versions, explorer hash and every class
below. All values are sharp grid energies \(S_\rho\). A *deficit* is the
energy minus the closed simplex value \(S_\rho(T)\), so a negative deficit
lies below the simplex.

### Full search

The starts were split equally among six kinds:
- Voronoi partitions of 3–12 random points;
- argmax labellings of three smooth random fields;
- three random sectors about a random centre;
- two random parallel lines;
- a disk with its outside split by a line;
- simplex sectors with smooth random label flips.

| \(\rho\) | starts | ended in simplex class | other endpoints | simplex-class spread | reference − exact | largest value over reference |
|---|---:|---:|---:|---|---:|---:|
| .90 | 1008 | 923 | 85 | \(-2.7\cdot10^{-6}\) to \(+1.1\cdot10^{-5}\) | \(-1.7\cdot10^{-6}\) | \(+1.1\cdot10^{-5}\) |
| .95 | 1008 | 916 | 92 | \(-9.0\cdot10^{-7}\) to \(+2.0\cdot10^{-5}\) | \(-1.3\cdot10^{-6}\) | \(+2.0\cdot10^{-5}\) |
| .98 | 504 | 409 | 95 | \(-1.4\cdot10^{-6}\) to \(+3.6\cdot10^{-5}\) | \(+7.1\cdot10^{-8}\) | \(+3.6\cdot10^{-5}\) |
| .99 | 252 | 201 | 51 | \(-4.4\cdot10^{-6}\) to \(+4.2\cdot10^{-5}\) | \(+4.0\cdot10^{-6}\) | \(+4.2\cdot10^{-5}\) |
| .995 | 168 | 128 | 40 | \(-2.5\cdot10^{-6}\) to \(+3.1\cdot10^{-5}\) | \(+1.9\cdot10^{-6}\) | \(+3.1\cdot10^{-5}\) |

At every \(\rho\) the largest value over the reference is attained in the
simplex class. It reflects how a rotated simplex sits on the grid, not a
competing partition. No start ended more than \(4.7\cdot10^{-5}\) above
the closed simplex value (the largest excess, at \(\rho=.99\)). Every
start that ended within \(10^{-2}\) of the simplex was in the simplex
class.

Every other endpoint lies at least \(.0105\) below the simplex and falls
into one of two shapes, described further under the symmetric class:
- the *lens*: a lens-shaped central cell between two half-planes,
  \(14\) endpoints in all;
- *strips*: three parallel bands, \(349\) endpoints in all.

No noisy-simplex start left the simplex class. At \(\rho\ge.98\), 151 of
the 154 parallel-line starts ended at strips. Four runs at \(\rho=.98\)
stopped at the 3000-step cap with residuals \(3.5\cdot10^{-6}\) to
\(1.5\cdot10^{-5}\). All four were near the strip state (deficit
\(-.0218\)). The smooth ascent stops when the residual is below
\(10^{-6}\), so an endpoint can be a slow saddle rather than a local
maximizer. The instability tests below show that this happens.

### Symmetric class: the competing critical partitions

Restricted to the symmetric class, the 48 starts per \(\rho\) end in
three shapes:
- the lens;
- a *two-junction* partition: two triple junctions joined by a short
  segment, with one label in two opposite components;
- the strips.

The table gives the best deficit in each class and its ratio to
\(\sqrt{1-\rho}\). The last column is the closed value for strips at
\(\pm\Phi^{-1}(2/3)\), computed from the one-dimensional correlated pair by
quadrature.

| \(\rho\) | lens | two-junction | strips | strips, closed value |
|---|---|---|---|---|
| .90 | \(-.0381\) (\(.121\)) | \(-.0394\) (\(.125\)) | \(-.0482\) (\(.152\)) | \(-.048337\) (\(.153\)) |
| .95 | \(-.0277\) (\(.124\)) | \(-.0289\) (\(.129\)) | \(-.0353\) (\(.158\)) | \(-.035280\) (\(.158\)) |
| .98 | \(-.0177\) (\(.125\)) | \(-.0188\) (\(.133\)) | \(-.0218\) (\(.154\)) | \(-.021757\) (\(.154\)) |
| .99 | \(-.0125\) (\(.125\)) | \(-.0134\) (\(.134\)) | \(-.0151\) (\(.151\)) | \(-.015134\) (\(.151\)) |
| .995 | \(-.0088\) (\(.125\)) | \(-.0096\) (\(.136\)) | \(-.0106\) (\(.150\)) | \(-.010576\) (\(.150\)) |

The lens ratio settles near \(.125\). The two-junction ratio is still
rising at \(\rho=.995\). The strip ratio falls toward its perimeter-limit
value. In that limit a deficit is \(2\sqrt{1-\rho}/\sqrt\pi\) times the
excess Gaussian interface length. For strips this gives
\(2(2\varphi(a)-3/(2\sqrt{2\pi}))/\sqrt\pi=.1453\) with
\(a=\Phi^{-1}(2/3)\). Limiting values for the lens and the two-junction
partition were not computed.

### Instability of the competing partitions

Each test took one saved state per class and \(\rho\) (15 states). It
relabelled a disk of radius \(.25\) at a random interface point within
distance \(1.5\) of the origin, using three seeds per state, and relaxed
without symmetry.
- **Lens and two-junction.** All 30 runs ended in the simplex class and
  gained the full deficit. These are saddles at every tested \(\rho\).
- **Strips.** At \(\rho=.90\) and \(.95\) all six runs reached the
  simplex. At \(\rho=.98\), \(.99\) and \(.995\) all nine returned to the
  strip state, with energy changes below \(1.1\cdot10^{-5}\).

To probe the strips further, two lines at distance \(a\) were tilted
toward each other with slopes \(\pm t\), so that they cross at
\(x=-a/t\). The runs relaxed to residual \(10^{-9}\), except the
\(t=.3\) run at \(\rho=.995\). That run stopped at the 8000-step cap with
residual \(1.5\cdot10^{-8}\), already in the simplex class.

| \(\rho\) | \(t=0\) | \(t=.05\) (crossing \(x=-8.6\)) | \(t=.15\) (\(-2.9\)) | \(t=.3\) (\(-1.4\)) |
|---|---|---|---|---|
| .90 | strips, \(-.04831\) | simplex, \(-5\cdot10^{-6}\) | | |
| .95 | strips, \(-.03524\) | simplex, \(-8\cdot10^{-7}\) | | |
| .98 | strips, \(-.02167\) | simplex, \(+1.3\cdot10^{-5}\) | | |
| .99 | strips, \(-.01500\) | simplex, \(+2.6\cdot10^{-5}\) | | |
| .995 | strips, \(-.01051\) | strips, \(-.01057\) | simplex, \(+3.2\cdot10^{-5}\) | simplex, \(+2.1\cdot10^{-5}\) |

The tilt runs need many more iterations as \(\rho\to1\): 34 at \(.90\),
2194 at \(.99\) and 7742 at \(.995\) for \(t=.05\). Up to \(\rho=.99\)
the tilt reaches the simplex even though the crossing lies outside the
box. At \(\rho=.995\) it needs a crossing inside the box.

*Heuristic explanation.* The weakness has a simple source in the
perimeter limit. Rotating one line about the origin keeps its distance \(a\), its Gaussian length and
the Gaussian mass on each side. Rotating the two strip lines in opposite
directions changes nothing away from their crossing. The crossing lies
at distance about \(a/\theta\) for a rotation by \(\theta\). Near it, the
middle band must close off at a junction. Any energy change there carries
Gaussian weight of order \(e^{-a^2/(2\theta^2)}\). The second variation
\(\int(f'^2-f^2)\,d\gamma_1\) on a line vanishes on \(f(x)=x\), by the
equality case of the Gaussian Poincaré inequality. So the opposite
rotation is a zero mode of the strips in the limit. Their instability
should then be beyond all orders in the rotation angle. This argument was
not made rigorous here. At \(\rho=.995\) with \(t=.05\), the crossing lies outside the box, and the truncated problem
keeps the strips.

## What the map says

*No counterexample.* None of the 2940 generic starts or the 240 symmetric
starts produced a balanced planar three-cell partition above the simplex
by more than \(4.7\cdot10^{-5}\), the resolution of this map. The search
covers only:
- partitions of the plane, so partitions depending on more than two
  Gaussian coordinates are not sampled;
- the box \([-5,5]^2\);
- the grids above;
- five values of \(\rho\).

*Margin.* Every nonsimplex critical partition found lies at least
\(.12\sqrt{1-\rho}\) below the simplex: \(.038\) at \(\rho=.90\) and
\(.0088\) at \(\rho=.995\). The closest is the lens. This gap is
\(10^2\)–\(10^3\) times the grid resolution. It separates the simplex from
other *critical* partitions only. Small perturbations of the simplex
come arbitrarily close to it in energy.

*Competitors.* Apart from rotations and relabellings of the simplex, the
search found only these critical partitions. A finite search cannot show
that the list is complete.
- the lens;
- the two-junction partition;
- the strips.

Each of the three moved to the simplex under some perturbation in the
tests above. The strips are the slowest to leave as \(\rho\to1\).

## Bearing on certificates

- *Coefficientwise certificates.* These are valid for all \(\rho\) at
  once, through \(g(\rho)D_A(\rho)\ge0\) coefficient by coefficient, or
  through division by \((1-\rho)^J\). They fail at every order, already
  for two cells; see the
  [coefficientwise certificate obstruction](GAUSSIAN_COEFFICIENTWISE_CERTIFICATE_OBSTRUCTION.md).
  The 22 open D900 roots and the \(.9613\) witness were not tested
  separately against a fixed \(J\).
- *Fixed-point enumeration.* The saddles found here sit \(10^{-2}\) below
  the simplex, so excluding them by energy needs only modest accuracy.
  The hard part of a validated enumeration is local: critical partitions
  near the simplex orbit, where the energy gap goes to zero. The natural
  target is an isolation radius for the simplex fixed point modulo
  rotation, from a Newton–Kantorovich or Krawczyk test, matched to an
  existing local uniqueness radius. No such engine is built here.
- *Effective near-one theorem.* At \(1-\rho=10^{-2}\) to \(10^{-3}\), the
  lens gap is about \(1.2\cdot10^{-2}\) to \(4\cdot10^{-3}\). This
  extrapolates the \(.125\) ratio beyond the last sampled \(\rho\). An
  effective near-one argument would have to control its error terms below that gap
  at that \(\rho\). This is not attempted here.

## Reproduction

The runs used the following commands, with output paths shortened. Their
rows were compressed into the summary file. The final explorer reproduced
the stored rows of search seed \(900000\) and of symmetric seed \(900000\)
at \(\rho=.90\) bit for bit. No other rows were replayed with the final
explorer.

```
OPENBLAS_NUM_THREADS=1 python research/plurality-stability/explore_three_cell_threshold_dynamics.py --rhos .995,.99,.98,.95,.90 --starts 168,252,504,1008,1008 --chunk 6 --jobs 12 --per-sigma 6 --tau-cells .5 --output search.json
OPENBLAS_NUM_THREADS=1 python research/plurality-stability/explore_three_cell_threshold_dynamics.py --rhos .995,.99,.98,.95,.90 --starts 48 --chunk 6 --jobs 12 --per-sigma 6 --tau-cells .5 --symmetric --output symmetric.json --save-dir states
OPENBLAS_NUM_THREADS=1 python research/plurality-stability/explore_three_cell_threshold_dynamics.py --tau-cells .5 --jobs 12 --output instability.json --instability states/<15 saved states listed in the summary>
OPENBLAS_NUM_THREADS=1 python research/plurality-stability/explore_three_cell_threshold_dynamics.py --per-sigma 6 --tau-cells .5 --jobs 12 --output strip_tilt.json --strip-tilt .90:0,.90:.05,.95:0,.95:.05,.98:0,.98:.05,.99:0,.99:.05,.995:0,.995:.05,.995:.15,.995:.3
```

In the full search, a start at \(\rho=.995\) took a median of 77
seconds on one core.
