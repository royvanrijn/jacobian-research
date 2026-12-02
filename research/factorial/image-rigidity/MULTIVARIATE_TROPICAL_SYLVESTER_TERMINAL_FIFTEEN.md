# Tropical Sylvester minors at terminal fifteen

For ordinary exponent rows \((a_i,b_i)\), write
\[
 Q_j(z)=\sum_{k=0}^j\binom jk\prod_i((j-k)a_i+kb_i)!\,z^k,\qquad
 F_j=Q_j/Q_j(0).
\]
Assume the two exponent columns differ, and put \(n=N-1\).
The even moment is strictly positive on the real axis. Indeed, the
independent exponential integral representing the factorial functional
integrates the even power of a nonzero polynomial. Its integrand is
nonnegative and nonzero on an open subset. Thus a common root of
\(F_n,F_N\) gives a conjugate pair and forces their gcd to have degree
at least two. The Sylvester matrix of size \(m=n+N\) then has
rank at most \(m-2\).

At a prime \(p\), replace each entry of the Sylvester matrix by its
\(p\)-valuation and give structural zeros weight \(+\infty\).
A unique finite minimum-weight permutation in any size-\((m-1)\)
minor makes the corresponding rational determinant nonzero. Its
unique lowest-valuation term cannot cancel. For \(N=15\) these
are the 841 one-row, one-column deletions of the \(29\times29\)
Sylvester matrix. Row and column shifts of the weights preserve
this certificate. In particular common variable rescalings and
independent polynomial scalars preserve it.

This is the unique-permutation criterion of [Develin, Santos and
Sturmfels, Definition 1.3](https://arxiv.org/abs/math/0312114).
[Hong and Sendra, arXiv version, §4(2)](https://arxiv.org/pdf/1608.02394)
discussed tropical Sylvester rank deficiency and exhibited a mismatch
with the number of common tropical roots when slopes have multiplicity.
Their simple-root discussion concerns the arrangement in which each
polynomial has only singleton lower Newton edges. The following
valuation comparison allows long edges and tests the actual supported
positions on them.

## Two obstructions to a unique minimum

For two arrays of finite rational weights, the following conditions
each make every size-\((m-1)\) Sylvester minor tropically singular.

1. Their lower Newton polygons share two distinct root valuations.
2. At one shared root valuation, each face has at least three indices
   attaining the minimum.

To prove this, construct ordinary polynomial lifts of the two arrays
over a Puiseux field with residue field \(\mathbb C\), with two common
roots. Their coefficient valuations are exactly the given weights.
All size-\((m-1)\) minors then vanish, so none can have a unique
finite minimum in its determinant expansion. This use of an auxiliary
valued field is sufficient because the weights, including the
structural zeros, prescribe the same permutation costs at the tested
prime.

For condition 1 let \(s_1>s_2\) be the two shared root valuations,
and prescribe common roots \(t^{s_1},t^{s_2}\). For each Newton polygon
let \(a\) be the left endpoint of the face of slope \(-s_1\) and
let \(b\) be the right endpoint of the face of slope \(-s_2\).
Set every coefficient except these two to its prescribed power of
\(t\). Write the unknown coefficients as \(t^{w_a}A,t^{w_b}B\),
where \(w\) denotes the given weight list. Divide each evaluation
equation by the corresponding minimum power of \(t\). The coefficient
matrix for \(A,B\) has diagonal equal to one and off-diagonal entries
of positive valuation. Each right-hand side is a unit. Its residue is
minus the number of already prescribed coefficients on the
corresponding face, including that face's other endpoint. Reduction
of the solution gives two nonzero residues, as required.

For condition 2 prescribe common roots \(t^s,2t^s\), where \(s\)
is the shared root valuation. After normalizing each evaluation
equation by its minimum power of \(t\), the face columns reduce to
\((1,2^k)\) for the corresponding index \(k\). Any two columns are
independent. Each coordinate of the kernel can be nonzero because
the other columns still span \(\mathbb C^2\). A finite union of
proper hyperplanes cannot cover this kernel, so there is a residual
coefficient vector with full face support. Fix all except two face
coefficients at their prescribed powers of \(t\) times these residues,
and give the off-face coefficients leading residue one. Solving both
evaluation equations for the last two coefficients preserves their
prescribed nonzero residues.

In particular, any gain over the sum of common Newton widths occurs
at a single common slope with a binomial face. With only one common slope, the width test itself
excludes the case where either face has width one. At a prime where both arrays are zero, both polygons
have a horizontal face with at least three positions, provided
\(n\ge2\). For any fixed finite list of primes, the
[real and local approximation theorem](MULTIVARIATE_REAL_LOCAL_COEFFICIENT_APPROXIMATION.md)
can also prescribe the exact binomial coefficient valuations by
appending rows of arbitrarily small total curvature and zero signed
gap to any starting profile. The corresponding Sylvester valuations
then have the lift \((1+z)^n,(1+z)^N\) at each prescribed prime.
This rules out a fixed finite prime list even when the real profile
is kept arbitrarily close to a given profile.

## Exact selection of candidate primes and comparison tests

The sieve factors only the short intervals between successive
factorial arguments and the small binomial coefficients. For an
increasing row the \(k\)-th interval contributes
\(\prod_{\ell=(j-k+1)a+(k-1)b+1}^{(j-k)a+kb}\ell\). For a decreasing
row use the reciprocal of the reverse interval. Signed integer
weights record the row multiplicities. This gives both valuation arrays
and first unit residues at every prime in the union of the supports
of the constant-normalized coefficients. Outside this finite set
the arrays have zero weights and the preceding obstruction applies
to the tropical test. A residue test at those outside primes is
still possible and is outside the comparison below.

For the Newton test, bound each local contribution to the
common-factor degree by the smaller edge width at that slope. At each shared slope,
the residual test also bounds the width by the degree of the gcd
of the two corresponding first unit face polynomials over
\(\mathbb F_p\). Remove the initial monomial from each face and include
every index on the face. The lower Newton polygon of a product is
the sum of the lower polygons, and the face residual of a product
is the product of the face residuals after that normalization.
Consequently every shared factor's width there is bounded by the
residual gcd degree. It is also a multiple of the denominator of
the shared slope in lowest terms, so the checker rounds down to the
nearest such multiple. Both tests try all degree allocations allowed by their per-slope
widths and denominators. A prime certifies coprimality if no allocation
has a positive even total. This is the first
[Newton and residual degree screen](MULTIVARIATE_GCD_FREE_NEWTON_RESIDUAL_SIEVE.md)
on the stated prime support.

The tropical check uses one exact minimum assignment on the full
matrix to start the minor tests. Subtract the dual row and column
potentials and index each column by its matched row. Regard a
finite reduced cost \(c_{ij}\) as a directed edge \(i\to j\).
If row \(r\) and the column indexed by \(s\) are deleted, a
shortest path from \(s\) to \(r\) gives a feasible assignment by
moving each row along the path into the next column. With
\(d_i=\operatorname{dist}(i,r)\), the feasible cost shift is
\(c_{ij}+d_j-d_i\ge0\), and every assigned edge has cost zero.
An unreachable vertex can be assigned a common finite distance
greater than or equal to all the finite distances, since it has
no edge to a reachable vertex. The unused diagonal matches and
the path assignments give a zero-cost minor matching. Any other
minimizer differs by an alternating cycle of zero-cost edges.
Contracting the chosen matching and checking for a directed cycle
thus decides whether the minimum is unique. If \(s\) is unreachable,
no minor matching exists, since any minor matching would give an
alternating path from \(s\) to \(r\).

## Gaussian near-miss experiment

The numerical selection ranks terminal-fifteen Gaussian references
built from small ordinary cores. On four prescribed strength intervals
it keeps the six smallest numerical root distances in the sampled
core pool. The pool includes one-row and reflected two-row controls
with heights at most 12 and a seeded sample of up to four rows.
Retained cores have a relative gap at least \(1/8\), and their
strength plus reference Gaussian strength is at most 12 in this
selection. Three additional references use the fixed opposite
core \((2,5),(7,3)\) of the
[two-height specialization experiment](MULTIVARIATE_OPPOSITE_HEIGHT_FACTOR_SPECIALIZATION.md#ordinary-coefficients-at-unbounded-heights).
The search clips the bias to \(|\lambda|\le0.9\tau\), leaving both
tail groups nonempty. It uses the smallest complex log-root distance
after the physical relative scaling of the
[Gaussian reference pair](MULTIVARIATE_DIFFUSE_PHYSICAL_EXCEPTION_POINTS.md#the-finite-set-of-physical-reference-contacts).
The closest probe in this search has core \((7,8)\), strength
\(\tau=1/32\), bias \(\lambda=9/320\), and signed tail gap \(h=-1\).
Its approximate log-root distance is \(0.00654\).
The selected targets are near misses in a bounded numerical search.
There is no certified reference contact in the selection.

At each of the 27 frozen targets, take \(m_\pm=t+\max(\pm h,0)\)
unit-gap rows of the two orientations, for each
\(t\in\{16,64,256,1024\}\). Round the larger endpoints
\(2m_\pm/(\tau\pm\lambda)\) and apply one of the offsets
\((0,0),(-1,1),(1,-1)\). This yields 324 exact ordinary profiles
with signed added gap \(h\). For each target, increasing \(t\)
makes the actual discrete curvature and bias tend to the two target
values, with maximum relative gap tending to zero. This uses the
same tail statistics as the Gaussian reference theorem. The signed
height perturbations test additional ordinary prime patterns at
nearly the same real parameters.

The approximate log-root distances of the ordinary profiles range
from \(0.00647\) to \(0.02015\). The tests at the smallest tails
include coarse cases. For the diffuse subset in the table, require
both tail heights to be at least 32 and both absolute errors in
\(\tau,\lambda\) to be at most the target \(\tau/32\).

| Profile set | Profiles | Prime/profile tests | Newton successes | First residue successes | Tropical successes |
| --- | ---: | ---: | ---: | ---: | ---: |
| All | 324 | 20,662 | 4,723 | 20,395 | 4,718 |
| Diffuse subset | 289 | 19,418 | 4,304 | 19,167 | 4,298 |

All profiles have a certificate from each test at some prime.
At the same prime, the tropical test adds 25 certificates where
Newton widths leave a positive even degree, including four where
the first residual gcd also leaves such a degree. All four are at
2 and belong to the diffuse subset. The Newton test adds 30
certificates at primes where the tropical test fails. Of these
differing comparisons, 17 tropical gains and 23 Newton gains
are in the diffuse subset. The earliest successful tropical primes
in this sample range from 2 to 19. The earliest Newton successes
include a profile whose least successful prime is 1279.
The counts compare prime/profile tests on the same profile-dependent support.
They give no statistical estimate for unrestricted profiles.

For a separate sparse-face control use rows
\((5,9),(9,5),(2,3),(2,9),(9,1)\) at \(p=19\).
The two Newton polygons share only slope zero, with edge endpoints
\(4,9\) and \(1,6\), respectively. The supported indices are
\(\{4,9\}\) and \(\{1,3,6\}\). Widths alone leave degree five.
The tropical test gives a unique permutation of weight \(-21\)
after deleting row 0 and column 7, with zero-based numbering.
Here the first residual test already succeeds. In fact the lower
residual is a binomial of width five, so its roots are simple
and any quotient of distinct roots is a nontrivial fifth root
of unity in \(\overline{\mathbb F}_{19}\). The upper trinomial
has two positions congruent modulo five and one isolated
position. If a pair of lower roots also annulled it, subtracting
the two evaluations after removing the common residue-class phase
would isolate its nonzero middle term, a contradiction.

## An infinite progression where the minor beats the first residues

Take the core \((6,7)\). Let \(t=1024+76u\), \(u\ge0\), and add
\(t\) rows \((L-1,L)\) and \(t+1\) rows \((R,R-1)\), where
\[
 L=\operatorname{round}(640t/19)-1,\qquad
 R=640(t+1)+1.
\]
There are no half-integer ties. These tails tend to the probe
\((\tau,\lambda,h)=(1/32,9/320,-1)\) with vanishing maximum
relative gap.

**Claim.** At \(p=2\), throughout this progression the Newton and
first residual degree tests cannot rule out degree two, and a single
choice of \(28\times28\) minor certifies coprimality.

At \(t=1024\), the larger heights are \(34492,656001\).
The full unit-gap ramps at orders \(14,15\) have largest 2-valuation
eight. For one step of the progression, \(L\) increases by \(2560\)
and \(R\) increases by \(48640\). Both increments are divisible
by \(2^9\). The ramp valuations therefore stay fixed, and each
coefficient valuation is affine in \(t\), from the row
multiplicities \(t,t+1\) and fixed core. This holds for every
coefficient before any step of the matching algorithm.

The checker computes the lower and upper affine valuations from
Legendre's formula. At slope \(1/2\) it verifies equality of the
supporting-line margins at the endpoint pairs \((3,5)\) and
\((8,10)\), respectively. At every other index the margin is
strictly positive at \(t=1024\) and has a nonnegative derivative
with respect to \(t\). Hence these binomial faces persist. Both
have width two and first residue \(1+x^2\) after stripping the
initial monomial, since both units reduce to one. The allocation
with width two at this slope survives.

Delete row 0 and column 8. The retained matching in the
[certificate](multivariate_tropical_sylvester_verification.json)
has weight \(10t+48\) and is uniquely minimizing at \(t=1024\).
The minimum assignment weight on the matrix of \(t\)-coefficients
of the same minor is 10. Consequently every competitor has
larger weight at the start and a nonnegative slope difference
as \(t\) increases. The minimum stays unique, establishing the
claim even though the residual polynomial is inseparable at 2.

## Reproduction and scope

The [checker](verify_multivariate_tropical_sylvester.py) and
[frozen targets and evidence](multivariate_tropical_sylvester_verification.json)
replay the comparison with Python 3.12.3 and the standard library.
The optional numerical target ranking used NumPy 1.26.4.
Commands run from the repository root.

~~~sh
python3 research/factorial/image-rigidity/verify_multivariate_tropical_sylvester.py
OPENBLAS_NUM_THREADS=1 .venv/bin/python research/factorial/image-rigidity/verify_multivariate_tropical_sylvester.py --discover
~~~

The checker recomputes the short-ramp valuation inputs with
Legendre's formula. It compares the
all-deletions assignment method with brute force on small matrices
having forbidden positions and negative weights. It checks every
tropical gain and the sparse-face control by banning each chosen
matching edge in turn and restarting the assignment problem on
that minor. The exact assertions concern the frozen ordinary profiles
and tested coefficient supports, with the separate progression
argument extending to all \(u\ge0\). The general outstanding question is
whether every surviving ordinary profile supplies a moving prime at
which the full minor criterion succeeds.
