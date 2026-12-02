# Two-wall strip limits of zero-price Gaussian maximizers

Fix \(339/500\le r<1\). A zero-price stationary profile with
exactly two parallel walls has strictly lower Gaussian noise
stability than the regular balanced three-cell simplex. The
middle interval may separate either two different half-line
labels or two parts of the same label.

Together with the translated-energy floor this excludes such
stationary profiles in escaping physical windows of balanced
planar maximizers with zero prices. It also excludes an entire
inward chain of ordinary two-wall strip profiles of a label
with bounded Euclidean inradius. This latter test allows the
walls to move between successive charts.

## Stationary widths and their derivatives

Use a transverse standard Gaussian coordinate \(x\). Put
\(\sigma=\sqrt{1-r^2}\), and write \(\Phi,\phi\) for the
standard Gaussian distribution and density. Let \((a,b)\)
be the middle interval. If the outer label is the same on
both half-lines, stationarity says that the conditional
probability of \((a,b)\) is \(1/2\) at both \(a\) and \(b\).
As a function of observation center \(rx\), that probability
is a strictly decreasing function of distance from
\((a+b)/2\). It follows that \(a=-b\).

If the outer labels are distinct, the zero pair-score
differences at \(a,b\) give
\[
 \Phi((b-ra)/\sigma)=2\Phi((1-r)a/\sigma),\qquad
 \Phi((a-rb)/\sigma)=2\Phi((1-r)b/\sigma)-1 .
\]
Therefore \(a<0<b\). Put \(A=-a\), \(B=b\).
If \(A>B\), subtraction of the two wall equations gives
\[
 2\bigl[\Phi((1-r)A/\sigma)-\Phi((1-r)B/\sigma)\bigr]
     =\Phi((A+rB)/\sigma)-\Phi((B+rA)/\sigma).
\]
The two CDF differences use intervals of equal positive
length, and the interval on the right is farther to the
right on the positive real axis. Its difference is smaller
than the single CDF difference on the left, a contradiction.
The case \(B>A\) is identical after reflection, so here too
the walls are at \(\pm b\).

At these centered walls put
\(u=b\sqrt{(1-r)/(1+r)}\) and \(v=b\sqrt{(1+r)/(1-r)}\).
The common equation is
\[
                 h\bigl(\Phi(u)-1/2\bigr)=1-\Phi(v),
                                                               \tag{ZWS1}
\]
where \(h=1\) for equal outer labels and \(h=2\) for distinct
ones. For either \(h\) the two sides are strictly ordered in
opposite directions as \(b\) increases, giving a unique
positive solution, differentiable in \(r\). At fixed \(r\),
the stability of the centered strip as a function of width
has its minimum at that solution. Indeed moving the two
switches outward has derivative \(4\phi(b)\) times the
common inner-minus-outer score difference. That difference
is \(2[\Phi(u)+\Phi(v)-3/2]\) for equal outer labels and
\(2\Phi(u)+\Phi(v)-2\) for distinct ones, hence is strictly
increasing in \(b\) and crosses zero exactly once.

Let \(S_h(r)\) be the stability at the stationary width.
On this branch the width derivative is zero, so only the
fixed-shape correlation derivative contributes. For the
joint scalar Gaussian density \(p_r(x,y)\) one has
\(\partial_r p_r=\partial_x\partial_y p_r\). Integrating by
parts against the two step indicators gives a sum over
pairs of endpoints, with the dot product of the two
label jumps multiplying the density. Each self-dot product
is two. The cross-dot product is minus two for equal
outer labels and minus one for distinct ones. It follows
that
\[
 S_h'(r)=\frac{2e^{-b^2/(1+r)}-c_h e^{-b^2/(1-r)}}
                      {\pi\sqrt{1-r^2}},
 \qquad c_1=2,\quad c_2=1.                                  \tag{ZWS2}
\]

The first squared exponent \(b^2/(1+r)\) decreases with
\(r\) on the stated band. To see this hold
\(w=b/\sqrt{1+r}\) fixed when differentiating the
left side minus the right side of (ZWS1). The sign is
the sign of
\[
             -h\phi(u)+\frac{3-r}{1-r}\phi(v).
\]
For \(v\ge1\), (ZWS1) and the elementary upper Mills bound
give \(h u\phi(u)\le1-\Phi(v)<\phi(v)/v\).
Hence the second term strictly exceeds the first in
absolute value, using \(u/v=(1-r)/(1+r)\) and
\((3-r)/(1+r)>1\). When \(v<1\), the ratio
\(\phi(v)/\phi(u)\) exceeds \(1/2\), which suffices since
\((3-r)/(1-r)>4\) on the band. At fixed \(r\) the equation
is strictly increasing in \(w\). Thus its root \(w\)
decreases. For the other exponent hold \(b/\sqrt{1-r}\)
fixed instead. The sign of the \(r\)-derivative is now
the sign of \(\phi(v)-h(3+r)\phi(u)/(1+r)\), which is
negative since \(v\ge u\). The corresponding root
\(b/\sqrt{1-r}\) increases. As a result, the numerator of
(ZWS2) increases with \(r\) for each branch.

As \(r\uparrow1\), the stationary width tends to zero.
If \(b\) were bounded below on a sequence, the right side
of (ZWS1) would be exponentially small in \(1/(1-r)\)
while the left side would be bounded below by a constant
times \(\sqrt{1-r}\). The centered strip indicators thus
converge in Gaussian label distance to a pure label or
to a binary partition by two half-lines, according to the
outer labels. In both cases \(S_h(r)\to1\), by the Gaussian
marginal bound on the stability error and the half-line
agreement formula.

## Comparison with the simplex

Let \(L(r)=1-3\arccos(r)/(2\pi)\). Conditional on the
smaller angle \(\delta\) between two correlated standard
planar Gaussian observations, their common absolute
orientation is uniform. Disagreement of their simplex
labels requires one of the three reference rays to meet
the smaller connecting arc on the circle. Its conditional
probability is consequently at most \(3\delta/(2\pi)\).
The expected value of \(\delta\) is \(\arccos r\): the
conditional sign-disagreement probability for one fixed
linear projection is \(\delta/\pi\), and its unconditional
value is \(\arccos(r)/\pi\) by writing the two projected
coordinates as linear forms of an isotropic Gaussian pair.
This proves \(S_r(T)\ge L(r)\).

By (ZWS2), the sign of \(L'(r)-S_h'(r)\) can change
at most once, from positive to negative. Also
\(L(r)-S_h(r)\) tends to zero at \(r=1\). It therefore
suffices to show \(S_h(r_0)<L(r_0)\) at \(r_0=339/500\).

Here is an exact endpoint bound using only finite
polynomials and rational arithmetic. Test width
\(b_0=9/16\) on the equal-outer-label strip. Its energy
is \(1-2m+2J\), where
\[
 m=\mathbb P(|X|\le b_0),\qquad
 J=\mathbb P(|X|\le b_0,\ |Y|\le b_0)
\]
for correlated standard scalar Gaussians. At \(r_0\)
the following bounds hold:
\[
          m>\frac{42622}{100000},\qquad
          J<\frac{22884}{100000},\qquad
          L(r_0)>\frac{60570}{100000}.                       \tag{ZWS3}
\]
For their exact checks put \(I_p=0\) for odd \(p\), and
\(I_p=2b_0^{p+1}/(p+1)\) for even \(p\). Using the cubic
Taylor lower polynomial for the exponential gives
\[
 m\ge
   \frac{100000}{250663}
                    \sum_{j=0}^{3}\frac{(-1)^j I_{2j}}{2^j j!}
       >\frac{42622}{100000}.
\]
Write \(D=2(1-r_0^2)\). The degree-eight exponential
upper polynomial for the nonnegative joint exponent
\((x^2+y^2-2r_0xy)/D\) gives
\[
 J\le \frac{1}{2 (314159/100000)(73506/100000)}
       \sum_{j=0}^{8}\frac{(-1)^j}{j!D^j}
       \sum_{p+q+\ell=j}
           \frac{j!}{p!q!\ell!}(-2r_0)^\ell
                          I_{2p+\ell} I_{2q+\ell}
       <\frac{22884}{100000}.
\]
Here \(250663/100000>\sqrt{2\pi}\) and
\(73506/100000<\sqrt{1-r_0^2}\), by squaring.
The elementary bounds \(314159/100000<\pi<3141593/1000000\)
follow, for example, from the alternating arctangent
series in Machin's formula. Finally the degree-eight
Taylor upper polynomial for \(\cos(4129/5000)\) is
strictly below \(r_0\). Thus \(\arccos r_0<4129/5000\),
giving the last bound of (ZWS3).

By the minimizing-width property, \(S_1(r_0)\) is at
most the energy of the test strip, which is strictly
below \(60524/100000\). Splitting the outer label into
two different labels at the same test width reduces
energy, since fewer pairs are counted as agreements.
The minimizing-width property for \(h=2\) therefore
gives the same upper bound for \(S_2(r_0)\). This proves
\[
                         S_h(r)<L(r)\le S_r(T)
                   \qquad(r_0\le r<1,\ h=1,2).              \tag{ZWS4}
\]

## Consequences for inward contraction chains

Let \(A\) be an actual balanced planar maximizer with
zero prices. Every chart in a simultaneous escaping
contraction chain has energy at least \(S_r(A)+c_0\)
with \(c_0>0\), by the translated energy floor.
In particular a chart that is itself stationary and
has exactly two parallel walls is excluded by (ZWS4).
[Translated energy floor, TD8](THREE_CELL_TRANSLATION_DEGREE_AND_UNBOUNDEDNESS.md#the-energy-floor-for-limiting-exterior-chains)

Suppose the strict winner \(O_k\) has uniformly bounded
Euclidean inradius \(C\). Consider a chain obtained by
centering at points \(p_m\in O_k\) escaping to infinity
and passing to simultaneous local limits at
\(r^j p_m\), \(j\ge0\). Assume every chart \(F_j\) is an
ordinary two-wall strip with middle label \(k\). The
two outer labels may agree. The normals of all these
strips agree up to orientation: the winner rule in
chart \(j-1\) smooths \(F_j\) and therefore depends
only on its transverse coordinate. Since the profile
is nonconstant, this is also the transverse coordinate
for \(F_{j-1}\). Each outer label is inherited on
its half-line from the source chart, by Gaussian
concentration at its corresponding infinity.

For \(j\ge1\), the two endpoints in the common transverse
coordinate are uniformly bounded. First the contraction
recurrence for occupied labels gives uniform positive
area of \(k\) in a fixed ball in each of these charts.
This bounds the width below and makes each interval
intersect a fixed bounded transverse interval. To bound
the width above, choose \(D\) so that a centered scalar
Gaussian of variance \(1-r^2\) has probability greater
than \(3/4\) on \([-D,D]\). If the width in \(F_j\)
exceeded \(2(D+r(C+1))\), then in chart \(j-1\) its
smoothed score would exceed \(3/4\) throughout a ball
of radius \(C+1\) centered on the transverse midpoint
divided by \(r\). Uniform convergence of the smoothed
scores on that fixed physical ball would put it inside
\(O_k\) for large \(m\), a contradiction.
[Contracting occupied labels, PP2](THREE_CELL_PRESSURE_CONTRACTION_PROPAGATION.md#contractive-recentering-and-isolated-ends)
[Score convergence in fixed physical charts, EI5–EI6](THREE_CELL_EXTERIOR_INDEX_AND_DILATION_CHAIN.md#the-dilation-chain-at-infinity)

The chart energies decrease in the inward index and
the sum of the squared Mehler norms of successive
differences is finite, by the same completion of the
square as in translated-window monotonicity. Extract
convergent wall positions for two consecutive charts
along a subsequence as \(j\to\infty\). The two limiting
profiles have zero Mehler difference and hence coincide,
by strict positivity of the Gaussian kernel. Their
winner rule makes that common profile stationary. Its
middle interval is nonempty by the uniform lower width
bound. The energy floor passes to the limiting pair of
charts, so the stationary profile contradicts (ZWS4).
This excludes the hypothesized inward chain without
requiring convergence rates or a priori alignment of
its two-wall charts.
[Exact translated-window monotonicity, TG1](GAUSSIAN_TRANSLATED_ORBIT_ENERGY.md#monotonicity-on-physical-size-gaussian-windows)
