# Fractional physical charts force a single equal-price pair

Let \(A\) be an actual balanced planar three-cell Gaussian
noise-stability maximizer at \(0<r<1\), with centered
stationary prices \(\beta_i\). Consider any simultaneous
local weak-* limit of the physical windows at \(r^j q_n\)
for an escaping sequence \(q_n\), with \(j\) the inward
index. This includes exceptional sequences for which the
almost-everywhere outward limit theorem gives no information.

If the three prices are pairwise distinct, every such chart
is ordinary. In general, if a chart is fractional on a set
of positive measure, the fractional coordinates there use
one pair \(i,j\), and their prices must agree. Every later
inward chart then has the form
\[
        \tfrac12(e_i+e_j)1_{E_\ell}+ e_k 1_{E_\ell^c},
                         \qquad k\notin\{i,j\}.              \tag{FC1}
\]
The sets \(E_\ell\) are nontrivial and follow an exact
binary Gaussian winner rule. There is a uniform positive
amount of \(E_\ell^c\) in every standard translated Gaussian
window. Along a further subsequence the inward grouped
charts converge locally to a nontrivial stationary binary
profile after the two equal-price labels have been grouped.

## The restrictions from the successor scores

Write \(B_\ell\) for a chart in the chain, and let
\[
    \mathcal F(B)=\langle B,T_rB\rangle-2\beta\cdot\int B\,d\gamma_2,
     \qquad s=S_r(A).
\]
By the translated-energy floor there is \(\eta>0\) such
that \(\mathcal F(B_\ell)\ge s+\eta\) for every chart.
The same lower bound holds for any physical translate of
a chart: it is still the local weak-* limit at an escaping
sequence of centers, and the original estimate is uniform
in such centers.
[Energy floor, TD8](THREE_CELL_TRANSLATION_DEGREE_AND_UNBOUNDEDNESS.md#the-energy-floor-for-limiting-exterior-chains)

If two distinct labels \(i,j\) both have positive coordinates
in \(B_\ell\) on a set of positive area, their adjusted
scores in that chart must agree there. The scores are
real analytic, so they agree everywhere. Injectivity of
Gaussian convolution, including the invertible rescaling
of the observation coordinate, gives
\[
              B_{\ell+1,i}-B_{\ell+1,j}
                             =\beta_i-\beta_j
                                      \quad\text{a.e.}       \tag{FC2}
\]
[Limiting winner rule, EI5–EI6](THREE_CELL_EXTERIOR_INDEX_AND_DILATION_CHAIN.md#the-dilation-chain-at-infinity)

Two different pairs cannot both co-occur with positive
coordinates in one chart on sets of positive area. If
they did, the two equations (FC2), together with the
coordinate sum, would force
\(B_{\ell+1}=(1/3,1/3,1/3)+\beta\) almost everywhere.
Its priced energy is \(1/3-|\beta|^2\), below \(s+\eta\)
since \(s\ge1/3\). In particular no chart has all three
coordinates positive on a set of positive area.

Suppose the pair in (FC2) has unequal prices. By
interchanging \(i,j\), assume \(d=\beta_i-\beta_j>0\).
The positive masses and the winner rule imply \(d<1\).
On the set where \(B_{\ell+1,j}>0\), both \(i,j\) are
positive, so the absence of a triple overlap forces
\[
               B_{\ell+1}=\tfrac12(1+d)e_i
                                 +\tfrac12(1-d)e_j .
\]
On its complement (FC2) gives \(B_{\ell+1}=d e_i+(1-d)e_k\).
Both regions cannot have positive area, since the two
different fractional pairs would occur in the same chart.
Thus \(B_{\ell+1}\) is constant. In the first possibility
it is a two-active equilibrium, because the two labels
co-occurring in the preceding chart have tied maximal
adjusted scores. Its priced energy is at most \(s\) by
the quota endpoint estimate and the simplex lower bound.
In the second possibility, maximality of the tied
\(i,j\) scores in the preceding chart requires
\[
                         1-d-\beta_k\le-\beta_j .
\]
Centering the prices turns this into \(1+3\beta_j\le0\).
This contradicts the strict positivity of \(1/3+\beta_j\).
Both possibilities are impossible.
[Two-label equilibrium energy comparison, PE4–PE6](THREE_CELL_ORDINARY_OUTWARD_LIMIT.md#exclusion-of-fractional-exterior-phases)
[Positive winning scores and strict price spread, PP1](THREE_CELL_PRESSURE_CONTRACTION_PROPAGATION.md#a-positive-own-label-score-on-its-winning-set)

If \(\beta_i=\beta_j\), the successor's \(i,j\) coordinates
agree almost everywhere. The absence of any triple overlap
makes that successor exactly the expression in (FC1).
Its mixing set cannot be null, since the pure-\(k\)
profile has a strict winning \(k\) score everywhere
by the strict price spread. The mixing set cannot be
conull either: the constant \(\tfrac12(e_i+e_j)\)
has tied maximal adjusted \(i,j\) scores, as
\(1/2+\beta_k-\beta_i=(3/2)(1/3+\beta_k)>0\).
Its energy is at most \(s\) by the two-label equilibrium
estimate. Iterating gives (FC1) at all later inward
indices with this same pair. These arguments apply on
the unproved correlation band \(r\ge339/500\), where
(PE4)–(PE6) give the energy comparison. Below that band the
maximizer is already the simplex, whose escaping physical
limits are ordinary.

## Geometry and inward limits of the grouped region

Put \(a=\beta_i=\beta_j\), so that \(\beta_k=-2a\), and
write \(\tau=2/3+2a\). The strict positivity of all three
\(1/3+\beta_i\) gives \(0<\tau<1\). Comparing the scores
of the merged region and its complement in the next
source chart gives
\[
                E_\ell=\{T_r1_{E_{\ell+1}}>\tau\}
                                 \quad\text{up to null sets}. \tag{FC3}
\]
The comparison score is analytic and nonconstant, since
\(E_{\ell+1}\) and its complement have positive measure.
Thus no arbitrary assignments on a positive-area
threshold set are needed in (FC3).

There is a uniform lower bound
\[
               \gamma_2(E_\ell^c-u)\ge c>0
                    \qquad(u\in\mathbb R^2) .               \tag{FC4}
\]
Indeed the translate \(B_\ell(u+\cdot)\) is at label
\(L^1(\gamma_2)\) distance \(2\gamma_2(E_\ell^c-u)\)
from the constant pair vector \((e_i+e_j)/2\).
On the simplex-valued profiles the priced energy is
\((2+2\|\beta\|_\infty)\)-Lipschitz in that distance,
by the Markov property of the Gaussian kernel. The
translated profile has energy at least \(s+\eta\),
while the constant pair has energy at most \(s\).
This proves (FC4), and excludes a ball of arbitrarily
large radius filled by the merged pair.

The first grouped chart has all three labels in a fixed
ball with positive weak-* amounts. Choose points of the
corresponding actual strict winners in that ball in the
approximating windows at a sufficiently late subsequence.
The contractive recurrence (PP2) for each of the three
labels puts a uniform positive amount of each label
into a larger fixed ball at every later inward scale.
The radius and the lower bound are independent of the
inward index: the position error is a bounded geometric
sum. Passing to the chart limits therefore gives a
positive lower bound for both \(E_\ell\) and its complement
in this fixed ball.
[Contractive recentering, PP2](THREE_CELL_PRESSURE_CONTRACTION_PROPAGATION.md#contractive-recentering-and-isolated-ends)

The completion of the square in translated energy
monotonicity applies to the limiting charts, also when
fractional. It makes \(\mathcal F(B_\ell)\) nonincreasing
in the inward index and bounds the sum of the squared
Mehler differences of successive charts. Extract local
weak-* limits of \(1_{E_{\ell_n}}\) and \(1_{E_{\ell_n+1}}\)
on an inward subsequence. The two limits coincide,
by compactness of the Gaussian smoothing and the zero
limiting Mehler difference. Write their common limit as
\(g\in[0,1]\). The rule (FC3) passes to the relaxed winner
condition for \(g\) at level \(\tau\). If \(0<g<1\) on a
set of positive area then \(T_r g\equiv\tau\), first by
analyticity and then \(g\equiv\tau\) by injectivity.
But the resulting constant three-coordinate chart is
\((1/3,1/3,1/3)+\beta\), with priced energy below the
exterior floor. Hence \(g\) is an indicator. The
uniform positive amounts in a fixed ball ensure it and
its complement both have positive measure. Its stationary
binary winner rule follows, and the indicator limit
upgrades weak-* convergence to local label distance.
[Translated energy monotonicity, TG1](GAUSSIAN_TRANSLATED_ORBIT_ENERGY.md#monotonicity-on-physical-size-gaussian-windows)

This reduction leaves the possibility of an equal-price
fractional pair supported on a nontrivial stationary
binary region. It does not require convergence of
interfaces or a smooth outward limiting network.
