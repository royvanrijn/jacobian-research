# Gaussian simplex optimality through \(\rho=197/250\)

For every \(d\ge2\) and \(0<\rho\le197/250\), the regular
three-cell Gaussian simplex maximizes noise stability among balanced
measurable partitions. Equality holds only for the simplex up to
orthogonal transformations, label permutations and null sets. The
corresponding asymptotic balanced low-influence voting bound follows
on the same interval.
[Gaussian-to-discrete transfer](GAUSSIAN_DISCRETE_STABILITY_TRANSFER.md)

## Complete Stage 74 endpoint comparison

Write \(r_1=197/250\), \(d_1=1-r_1^2\), and let \(X_\rho(p)\)
be the independent centered-arc gain relative to the simplex for
the balanced circular mass profile \(p\). Let \(D_{66}\) and
\(D_{74}\) be the two nonnegative angular losses valid on the entire
band \([393/500,r_1]\), evaluated at fixed physical widths. Put
\(D_*=\max(D_{66},D_{74})\). Every planar realization of \(p\)
has stability gain at most \(X_\rho(p)-D_*(p)\) on that band.
[Common angular charge and coordinate transfer](THREE_CELL_STAGE74_MODAL_TRANSFER.md#a-common-angular-charge)

Suppose a nonconstant profile satisfies \(X_{r_1}(p)-D_*(p)\ge0\).
Then \(X_{r_1}(p)\ge0\), so the verified live gain recurrence with
reserve \(1/200000\) applies. It supplies the pinned Stage 74
metric and modal estimates. The complementary estimate excludes
a nonzero defect with \(A_{74}=0\). The raw ratio is in \([0,71/40]\)
and \(A_{74}\le2552619/10000000\).
[Live Stage 74 comparison](THREE_CELL_STAGE74_WIDE_ANGULAR_TERMINAL.md)

For \(0<A_{74}\le12/125\), the established low-amplitude estimates
contradict \(X_{r_1}(p)-D_*(p)\ge0\). Their union uses the
stage-66 bound after modal transfer on \(A_{74}\le3/40\)
and the wide-cube bound on the remaining low-amplitude strips.
[Modal transfer](THREE_CELL_STAGE74_MODAL_TRANSFER.md)
· [Last low-amplitude strips](THREE_CELL_STAGE74_SIGNED_FEATURES.md#contiguous-low-amplitudes)

For \(12/125\le A_{74}\le2552619/10000000\) use the signed
tilted-feature support with the carried angular penalty set
to zero. Every signed feature, price and residual refers to the same
balanced profile. In the label basis \((2,-1,-1)/\sqrt6\) and
\((0,1,-1)/\sqrt2\), permuting the labels puts every nonzero
modal vector in the chamber \(0\le \arg a\le\pi/3\).
The 59 directed polar rectangles cover that whole chamber, the
entire remaining amplitude range and the full raw-ratio interval.
The largest direct upper bound on \(X_{r_1}/d_1\) is below
\(-1.39\cdot10^{-5}\), on \([.113,.136]\) and \([20^\circ,30^\circ]\).
This contradicts \(X_{r_1}\ge0\).
[Signed feature support](THREE_CELL_STAGE74_SIGNED_FEATURES.md#direct-support-of-the-signed-feature-means)

### Directed quadrature and cover

For fixed \(z\) in the centered mass triangle, the radial
pointwise support integrands on \([0,6]\) are linear combinations
of five polynomial Gaussian densities. For a summand
\(P(y)e^{-\eta y^2}\), its second derivative is
\[
 e^{-\eta y^2}\{P''-4\eta y P'+(4\eta^2y^2-2\eta)P\}.
\]
Suppose the second derivative of the whole integrand is
bounded below by \(-L\) on a radial panel \([l,h]\),
uniformly in \(z\). Convexity after adding \(Ly^2/2\) bounds
the integrand by the affine endpoint interpolant plus
\(L(y-l)(h-y)/2\). Taking the supremum in \(z\) preserves the
upper bound if each endpoint uses its own supremum. Its
integral is bounded by the endpoint trapezoid plus
\(L(h-l)^3/12\). This step uses no smoothness of the maximizing
width as a function of radius.

At each endpoint the 120-division triangle mesh bounds the
width supremum by nodal values plus the centered-plane lower
Hessian allowance. Arb encloses the radial density derivatives
on each of the 600 panels. The score products at mesh nodes use
outward dyadic rounding, checked signed integer products and
exact accumulation. The Gaussian tail above \(6\) is charged
by incomplete gamma integrals. Each polar rectangle uses all
five vertices of its convex outer enclosure. The final signs
are verified after every interpolation and tail allowance.
[Triangle interpolation, tail, and polar enclosure](THREE_CELL_STAGE74_SIGNED_FEATURES.md#direct-support-of-the-signed-feature-means)

The verifier takes the sorted endpoints from the receipt in
amplitude, angle divided by \(\pi\), and raw ratio. Every open cell
of this rational arrangement is contained in an accepted
closed rectangle, so the closed union covers the boundary
as well. The stage inputs and upstream proof files are
checked against the existing pinned fixture. The new execution
replays the terminal support and coverage, using the existing
live-state authentication as a premise.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage74_feature_cover.py

[Directed verifier](check_three_cell_stage74_feature_cover.py)
· [Exact price receipt](three_cell_stage74_feature_cover.json.xz)

## Reflected chord and equality

Put \(r_0=393/500\) and \(u=\rho/\sqrt{1-\rho^2}\).
The left endpoint satisfies \(X_{r_0}(p)\le-B(p)/4000\)
for every nonconstant balanced profile, with \(B\) the
positive flat-row quadratic. The second derivative of
\(X_\rho(p)-D_*(p)\) in \(u\) is bounded below by
\(-6.86 B(p)\). The angular loss \(D_*(p)\) is fixed on the
physical profile, so it leaves the derivative unchanged.
If \(\lambda=(u-u_0)/(u_1-u_0)\), the chord error is at most
\(c\lambda(1-\lambda)B(p)\), where the verified
\(c<0.000248800969190<1/4000\).
The left reserve pays this error for \(r_0<\rho<r_1\).
The complete Stage 74 comparison gives strictness at \(r_1\).
[Left reserve](THREE_CELL_PROFILE_REFLECTED_JOIN_786.md)
· [Directed chord](THREE_CELL_FIXED_ANCHOR_CONTINUATION_786.md#conditional-chord-to-197250)

The remaining planar equality case has constant circular
widths \(1/3\). For any pair of positive radii, extract
\(\kappa e^{-\kappa}\cos\theta\) from \(e^{\kappa\cos\theta}\).
The remainder is nondecreasing in \(\cos\theta\), since its
derivative in \(\cos\theta\) is nonnegative. Circular
rearrangement thus bounds each pair contribution by the
aligned arc value for the remainder. For the extracted
first harmonic, an angular set of measure \(1/3\) has Fourier
modulus at most \(\sin(\pi/3)/\pi\), with equality only on an
arc by the strict ordering of \(\cos\theta\) around its maximum.
The pair contribution reaches its upper value only when
both arcs attain that modulus and their centers agree.
All radial pairs have positive density and all angular
deficits are nonnegative. Equality forces a common center
for each label almost everywhere in radius. Three disjoint
one-third arcs form a regular tripod.

Existence and dimension reduction apply to every maximizer.
They reduce the unrestricted comparison and equality to
the planar result. Together with the left interval this
proves the stated range.
[Dimension reduction and planar comparison](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md)

## Bottleneck and matched controls

The [scalar sweep](THREE_CELL_STAGE74_FRONTIER_SWEEP.md#one-pass-over-the-remaining-amplitudes)
located the original worst bound \(+0.52300\) in \(d_1A^2\)
units at \(A\in[.245,.2552619]\) and raw ratio
\(\theta\in[1.645,1.75327334]\). Its positive raw-square
charge was \(0.602877\). The original carried angular
term removed \(0.0001773\). The joint norm and ordinary
balance cap excludes that raw rectangle. With the cap
and \(C=16\), the scalar bound still reaches \(+0.26503\)
in the top strip. The signed vector comparison removes
the need for a profile-independent quadratic coefficient
on \(R^2\).

In the first directed signed-feature pass, the largest
positive bound on \(X_{r_1}/d_1\) was \(+4.9563\cdot10^{-5}\)
on \([.096,.113]\) and \([40^\circ,50^\circ]\). At its
active vertex, the radial trapezoid allowance for the terminal
test is \(8.8465\cdot10^{-5}\) and the terminal angular mesh
allowance is \(6.4525\cdot10^{-5}\). Omitting the radial
curvature allowances in both the support and terminal
tests makes this diagnostic comparison negative. The proof
retains these allowances and replaces the three failing
parents by seven narrower priced rectangles.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage74_feature_cover.py --coarse-controls

### Three rings with one coloring per ring

For a fixed balanced numerical profile in the first
signed-feature bottleneck, the three-ring test holds the widths,
shell weights and center-sampled Mehler kernels fixed. It compares
the sum of independently optimized edge scores with the optimum
when each ring uses the same coloring for both incident edges.
Each ring has three fixed arc cores and six equal-length
collar pieces. Assigning two collar pieces to each label preserves
the widths and gives 90 ordinary colorings per pose. The finite
test enumerates those assignments with the same sampled poses in
both optimizations, and retains 28 angular harmonics. The
half-collar widths tested are \(0.02,0.07,0.18\) radians.

| Profile \((A,\arg a,\theta)\) | Existing pair loss on the same shells | Additional loss from sharing |
| --- | ---: | ---: |
| \((.1045,45^\circ,.96319)\) | \(2.8074\cdot10^{-4}\) | \(5.1660\cdot10^{-7}\) |
| \((.247,60^\circ,1.55)\) | \(1.1275\cdot10^{-4}\) | Zero to floating-point precision |

Values are numerical in \(d_1 A^2\) units. The second profile
satisfies the live modal norm cap numerically and is inside the
scalar sweep's updated worst raw box. Its measured signed
remainder contributes \(0.05173\) in these units, compared with
the scalar \(C=16\) charge \(0.29412\). The finite coloring test
allows fragmented collars. It does not bound the best shared
coloring over arbitrary sets or radial triples. The small
increment supports using shared signed radial features for
the next comparison near \(197/250\). Angular compatibility
remains necessary at correlations where the independent-pair
envelope itself exceeds the simplex.
[Independent-pair obstruction](THREE_CELL_FULL_ANGULAR_PAIR_LIMIT.md)
· [Three-ring pilot and shell inputs](scan_three_cell_stage74_shared_coloring.py)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/scan_three_cell_stage74_shared_coloring.py

Further extension needs a positive relative endpoint reserve
on all amplitudes or a band-wide repetition of the joint
priced comparison. The present chord uses its right endpoint
with zero relative reserve.
