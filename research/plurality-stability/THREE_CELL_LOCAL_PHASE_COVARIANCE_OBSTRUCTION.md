# Local phase covariance can pass the individual stability floors

At \(r=.95\), exact local joint width and angular covariance,
a positive semidefinite completion across radii, and the
individual stability floors admit a spectator probe greater
than \(.15165\). The example uses a common three-label width
distribution on each radial panel. Its completion cannot be
realized with those panel distributions. The completed total
energy is below the simplex value, so the example concerns
the individual-floor relaxation.

## A common three-label mixture and its exact block

Take 48 panels of equal ordinary radial measure. On each
panel use the supplied rational numbers \(q,w\) with
\(0<q<1\), \(w^2\le q(1-q)\), and let
\(\theta=w^2/[q(1-q)]\). Choose a random number \(X\) equal
to \(q\) with probability \(1-\theta\). With the remaining
probability \(\theta\), draw a Bernoulli variable of mean
\(q\). The common width vector is
\[
              \big((1-X)/2,(1-X)/2,X\big).
\]
Its mean is balanced over the panels.

For each label retain the width itself and all the centered
arc coefficients \(\sin(m\pi p_i)/(m\pi)\), \(m\ge1\).
Write \(F(X)\) for any such coordinate, and
\(\overline F=(1-q)F(0)+qF(1)\). Its local mean and its
two covariance coordinates are
\[
 \begin{split}
 \mu_F&=(1-\theta)F(q)+\theta\overline F,\\
 u_F&=w(F(1)-F(0)),\\
 v_F&=\sqrt{\theta(1-\theta)}(\overline F-F(q)).
 \end{split}
\]
Indeed conditional covariance in the Bernoulli branch
is \(\theta q(1-q)\) times the product of endpoint
differences. The covariance of the conditional means
gives the second product. Hence the local Gram entries
of every pair of coordinates are exactly those of
\((\mu_F,u_F,v_F)\), including entries across labels and
harmonics.

For the nonlocal completion assign these same three
coordinate axes to every panel. It is positive semidefinite
and retains both the local cross-label and local cross-harmonic
blocks. The mass fluctuation has zero integral in both
covariance coordinates since \(\int w\,d\nu=0\) and
\(\overline F=F(q)\) for the widths.
Thus exact ordinary balance does not reject the completion.
Two panels in the input have strict \(0<\theta<1\) and
different \(q\) with \(w\) of the same sign. The cross-panel
radial covariance saturates Cauchy–Schwarz at these panels.
For random variables with the stated local laws, that
would make the two \(X\)'s positively affine copies of
one another almost surely. Both have support endpoints
0 and 1, so the affine map must be the identity, which
is incompatible with their different means.

## Consequence for local quadratic upper bounds

Let \(\mathcal K\) be the radial operator acting separately on
each harmonic of the centered-arc features, with the
angular coefficients normalized in \(L^2\).
Use \(K_\lambda=\bigoplus_i\lambda_i\mathcal K\) for any
\(\lambda_i\ge0\). Suppose the remainder in a tangent at
a reference feature field \(F_0\) with the required ordinary label
means is bounded by a multiplication
quadratic \(D(t)\) with \(D-K_\lambda\succeq0\) on fields with
mean-zero radial coordinates. The same argument applies when
this positivity is assumed only on fields whose radial
coordinates also sum pointwise to zero, provided \(F_0\)
has radial coordinates summing to one. The bound being priced is
\[
 \langle F_0,K_\lambda F_0\rangle
 +2\langle K_\lambda F_0,F-F_0\rangle
 +\int \langle F-F_0,D(t)(F-F_0)\rangle\,d\nu(t).
\]
Its pointwise supremum over the joint width triangle
dominates its expectation under the stated local mixture.
The expected quadratic splits into its value on the mean
difference and its values on the two covariance fields.
Both covariance fields and the mean difference satisfy
the radial constraints on the domain of positivity.
Apply \(D-K_\lambda\succeq0\) to these three fields.
Completing the square on the mean yields a lower bound
\(\sum_i\lambda_i\widetilde S_i\) by the completed energies
\(\widetilde S_i\), for every reference. Adding arbitrary
balance and probe prices evaluates those linear terms
exactly at this mixture's mean widths and projection.
Because all three completed floors hold, no such upper
bound can exclude the indicated projection using those
floors alone.

Permuting the three labels supplies all three vertices
obtained from \((-b/2,-b/2,b)\), \(b>.15165\).
Every affine projection inequality valid for this
relaxation contains the triangle spanned by the three
vertices.

## Directed energies

For every polar degree \(n\), integrate its angular
coordinates against the gamma law of shape \(1+n/2\) and
scale \(1-r^2\). The completed pairing is obtained by
squaring the norm of the resulting three-component vector
for each harmonic. This is the same positive polar
expansion as in
[the exact individual-label phase comparison](THREE_CELL_INDIVIDUAL_PHASE_BOUNDS.md),
with a vector norm in place of each scalar square.
At each radius the sum of the squared norms of the local
coordinates over all harmonics is the expected angular
Parseval norm of the arc indicators. Its sum over labels
is one, since the width vector sums to one.
The positive tail beyond polar degree \(N\) is therefore
at most \((1+r)r^{N+1}\) for the total, by Jensen.

The directed head through degree 300 gives completed
stability excesses over \(1/9\) above \(.17310,.17310,.16582\).
The shared individual threshold is below \(.16572\) and
the third completed excess exceeds its tighter enclosed
upper bound. The AP7 spectator probe exceeds \(.15165\).
The completed total is lower than the simplex by more
than \(.00603\). The spectator's exact aligned
excess at the mean width is below \(.13217\).
Thus local positive covariance and the individual floors
cannot impose the exact nonlocal phase coherence needed
for a stronger per-label projection bound.

[Directed checker](check_three_cell_local_phase_covariance_obstruction.py)
· [Rational mixture input](three_cell_local_phase_covariance_obstruction.json)

    .venv/bin/python -B research/plurality-stability/check_three_cell_local_phase_covariance_obstruction.py
