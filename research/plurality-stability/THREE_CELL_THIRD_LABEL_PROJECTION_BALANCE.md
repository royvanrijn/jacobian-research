# Third-label balance across the three reference rays

Fix \(0<r<1\). Let \(T\) be the centered regular three-cell simplex
with rays \(\tau_j\) at angles \(2\pi j/3\), indexed modulo three.
The reference cell \(T_j\) lies counterclockwise from ray \(j\).
Let \(W_j\) be the wedge of angles at most \(\pi/3\) from
\(\tau_j\). Write \(p_j(x)=x\cdot\tau_j\), \(d_j=\mathbf e_{j-1}-\mathbf e_j\),
\(d=1-r^2\), and \(\nu=\gamma_{d I_2}\).

Let \(A\) be an ordinary or fractional three-label assignment and
\(f=A-1_T\). Define the nonnegative tilted third-label gains and signed
binary moments by
\[
  \delta_j=\int_{W_j} f_{j+1}\,d\nu,\qquad
  b_j=\frac12\int_{W_j}d_j\cdot f\,d\nu .
\]
The third label \(j+1\) is absent from \(W_j\) in the reference.
The off-wedge inward charges are
\[
  C_{\ell j}=\int_{W_\ell\cap\{p_j>0\}} |d_j\cdot f|\,d\nu
  \qquad(\ell\ne j).
\]
The charged region lies on the half of wedge \(\ell\) facing \(j\),
at angular distance greater than \(\pi/6\) from \(\tau_\ell\).
Each charge depends on the transfer of the labels in the same assignment.

**If all three unadjusted pair traces \(d_j\cdot T_rf(s\tau_j)\)
vanish for \(s\in\mathbb R\), then**
\[
 \delta_{j+1}+\delta_{j+2}-2\delta_j+C_{j,j+1}+C_{j,j+2}
   = C_{j+1,j+2}+C_{j+2,j+1}.                                  \tag{SPB1}
\]
In particular, suppose \(\delta_j=0\) in one wedge and the transfers
in the other two wedges do not enter each other's positive projected
halfspaces. Then a nonzero discrepancy has strictly lower stability
than \(T\). The binary transfers in \(W_j\) can be arbitrary, and the
restriction on each of the other wedges affects only its half facing
the other wedge.

The zero-trace hypothesis holds for any compact simplex defect of an
actual adjusted score winner. It also holds with unbounded transfers if
each forward ray has an open clean interval and the Gaussian
conditional mass of the discrepancy tends to zero along each reverse
ray. In particular the latter tail condition holds if the defects are
confined to the three narrower wedges of angles at most \(\pi/6\)
from the forward rays.

## Signed halfspace projection identity

Introduce the full tilted mean and the tilted positive halfspace rows
\[
 m=T_rf(0)=\int f\,d\nu,\qquad
 P_j=\int_{\{p_j>0\}}d_j\cdot f\,d\nu .
\]
These definitions apply to arbitrary assignments. On
\(W_{j-1}\cap\{p_j>0\}\) the reference phase is \(j-1\).
Consequently \(d_j\cdot f\le0\) there. On
\(W_{j+1}\cap\{p_j>0\}\) the reference phase is \(j\), so
\(d_j\cdot f\ge0\). Since \(p_j>0\) almost everywhere in \(W_j\),
\[
                 2b_j=P_j+C_{j-1,j}-C_{j+1,j}.
\]
Each integrated wedge vector is
\(\delta_\ell(\mathbf e_{\ell+1}-
(\mathbf e_{\ell-1}+\mathbf e_\ell)/2)+b_\ell d_\ell\).
Putting \(\bar\delta=(\delta_0+\delta_1+\delta_2)/3\) and summing
its \(j+1\) coordinates gives
\[
             m_{j+1}=\tfrac32(\delta_j-\bar\delta)+b_{j+2}-b_{j+1}.
\]
Subtract the two halfspace formulas for \(2b_{j+2}\) and \(2b_{j+1}\)
to get the general identity
\[
\begin{split}
 \delta_{j+1}+\delta_{j+2}-2\delta_j+C_{j,j+1}+C_{j,j+2}
    ={}& C_{j+1,j+2}+C_{j+2,j+1}\\
       &+P_{j+2}-P_{j+1}-2m_{j+1}.                         \tag{SPB2}
\end{split}
\]

When the line traces vanish, \(m=0\) since all three components
sum to zero and their differences vanish at the origin. Also the
transverse \(\nu\)-weighted signed projections vanish, by Gaussian
Laplace uniqueness as in the
[clean-ray projection argument](THREE_CELL_NONCOMPACT_PROJECTION_SEPARATION.md#exact-clean-ray-constraints).
In particular \(P_j=0\). This proves (SPB1).
A clean open interval means that there is an open neighborhood of
such a ray interval where the assignments agree, up to null sets.
For an adjusted winner, continuity gives pair ties on this
interval. Subtract the reference contrast and extend analytically
along the full line. The unadjusted transfer trace is constant on
this line. Decay of the probability of discrepancy in the reverse
direction forces the constant to vanish. For compact defects there
is a clean interval on each forward ray and decay in both
directions. For the narrower wedges, every reverse line endpoint
at radius \(s\) has distance at least \(s/2\) from their union, so
the conditional Gaussian displacement supplies the required decay.

If \(\delta_j=0\) and the two mutual inward charges vanish, every
summand on the left of (SPB1) is nonnegative, so \(\delta_\ell=0\)
for all \(\ell\). Since \(\nu\) and \(\gamma_2\) are equivalent,
only nearest-ray binary exchanges remain. The exact score-trace
term in the [ray-centered energy test (RC3)](THREE_CELL_RAY_CENTERED_TRANSFER_ENERGY.md#actual-winners-and-the-remaining-third-label-terms)
is zero, and its strict reserve excludes every nonzero transfer.
The same reasoning applies to unbounded support, since (RC2) and
(RC3) apply to bounded assignment densities on the entire
Gaussian plane.

For a quantitative use of (SPB1), if the traces vanish and
\(\delta_j\le\eta\), then
\[
 \sum_\ell\delta_\ell+C_{j,j+1}+C_{j,j+2}
       \le 3\eta+C_{j+1,j+2}+C_{j+2,j+1}.
\]
When all off-wedge charges vanish the three tilted third-label
gains are equal. Thus under exact line traces, an unbalanced
allocation of third-label transfers needs a compensating signed
normal transfer in the indicated flanks.

## Finite probes without exact clean rays

In (SPB2) all the geometric terms and \(P_j\) are linear features of
the same assignment. Their absolute-value signs have known sign on
the indicated reference sectors. One can retain \(P_j\) directly or
account for it from the actual unadjusted score \(H_j(s)=
d_j\cdot T_rf(s\tau_j)\). Let \(\mathrm{He}_n\) be the probabilists'
Hermite polynomials. Write
\[
 c_0=\tfrac12,\qquad c_n=\frac{\phi(0)\mathrm{He}_{n-1}(0)}{\sqrt{n!}}
 \quad(n\ge1),\qquad
 E_N^2=\tfrac12-\sum_{n=0}^N c_n^2.
\]
These are the orthonormal coefficients and the squared projection
error of \(1_{\{z>0\}}\) in standard one-dimensional Gaussian
measure. The coefficient formula uses integration by parts.
The Gaussian line representation and the Hermite generating series
give the finite error bound
\[
 \left|P_j-\sum_{n=0}^N
     c_n\frac{d^{n/2}}{r^n\sqrt{n!}}H_j^{(n)}(0)\right|
 \le E_N\,\|d_j\cdot f\|_{L^2(\nu)} .                    \tag{SPB3}
\]
Indeed \(p_j/\sqrt d\) is standard normal under \(\nu\), and
\(\exp(rsp_j/d-r^2s^2/(2d))\) is the corresponding generating
function. Thus the score derivatives in this bound use the same
source transfer data as the exact Mehler energy. One may bound
\(\|d_j\cdot f\|_2\) by twice the square root of the tilted transfer
mass or retain its exact label-pair moments for ordinary
assignments. Either treatment has a relative error that vanishes
when this mass vanishes. The signed charge and score row together
can be used with a core representation on a positive correlation
band. The unrestricted case still needs control of the mutual
inward flanks and the score rows when there are no exact line ties.

## A fixed angular template on an arbitrary radial set

Suppose an ordinary balanced maximizer with compact simplex exterior
uses a single angular assignment on a bounded measurable set of
changed radii and equals \(T\) on the other radii. Then it equals
\(T\) almost everywhere. The changed radial set need not contain an
interval, and the angular assignment may use all three types of
third-label transfers.

In fact the line projection condition for one pair gives, for each
integer \(n\ge0\), the vanishing moment
\[
  0=\left(\int_E a^n\,d\nu_{\rm rad}(a)\right)
     \int_{-\pi}^{\pi} q_j(\theta)\,
                \cos^n(\theta-\arg\tau_j)\,\frac{d\theta}{2\pi}.
                                                               \tag{SPB4}
\]
Here \(E\) is the set of changed radii, \(\nu_{\rm rad}\) is the
radial law of \(\nu\), and \(q_j\) is the angular contrast of the
difference between the template and \(T\). If the radial set has
positive measure, the radial moments are strictly positive. By
polynomial density on \([-1,1]\), the angular contrast has zero
signed cosine pushforward. Pairing angles on either side of the
ray then gives \(q_j(\arg\tau_j+\theta)=-q_j(\arg\tau_j-\theta)\)
almost everywhere. The template's full pair contrast has the same
reflection rule since the reference already has it. For ordinary
labels this negates the pair labels and fixes the third label under
reflection. All three exact reflected label transpositions follow.
A global maximizer with those transpositions is a regular simplex,
and its compact agreement fixes the alignment.
[Reflection classification](REFLECTION_SYMMETRY_OF_MAXIMIZERS.md#sorting-a-reflected-pair)

## Spectator-only transfers with nested normal fibers

Suppose an ordinary balanced maximizer with compact simplex exterior
uses only third-label transfers. Let \(E\) be its change set.
For two distinct reference pair lines, assume that for almost every
tangential position \(s\) the two half-fibers
\[
   E_s^+=\{t>0:(s,t)\in E\},\qquad
   E_s^-=\{t>0:(s,-t)\in E\}
\]
are nested up to null sets. The order can depend on \(s\).
Then \(E\) is null. The nesting holds in particular when almost
every normal fiber in these two directions is an interval.

The third label on a nearest wedge is \(T(-x)\), so on \(E\) the
defect is \(1_{-T}(x)-1_T(x)\), in label-vector notation. In
coordinates \((s,t)\) on any reference ray and its normal, its
pair contrast before restriction to \(E\) is odd in \(t\), and
has strict constant sign on \(t>0\). To see strictness, the
reference pair contrast has its fixed sign there or is zero in
the spectator cell. At \(-x\) the pair contrast has the opposite
sign or is zero. Both cannot be zero away from the boundary
because the spectator sector has opening \(2\pi/3<\pi\).
The zero tilted projection requires equal integrals of the positive
even absolute contrast on the two halves of each normal slice
of \(E\), with the even transverse Gaussian weight. The nested
folded half-fibers must therefore be equal almost everywhere.
Thus \(E\) is invariant under the two reflections, and both
\(T\) and its antipode are equivariant with the same label
transpositions. The two transpositions already connect all three
labels. The reflection classification identifies the maximizer
with \(T\).

## An adverse orbital block for spectator transfers

Consider the same regular simplex and tilted-kernel convention as
in the ray-centered transfer comparison. Reference rays \(\tau_j\)
have angles \(2\pi j/3\), and \(T_j\) is the region counterclockwise
from \(\tau_j\) to \(\tau_{j+1}\). The label indices are modulo three.

An orbit of the dihedral reflection group consists of six points
at fixed radius \(a>0\) and angles
\[
            \arg \tau_j \pm \theta,\qquad
            j=0,1,2,\qquad 0<\theta<\pi/3.
\]
At the signed positions \(j+\) and \(j-\) the reference labels
are \(j\) and \(j-1\), respectively. Assign the third label \(j+1\)
to both of these positions. This orbit assignment is the antipodal
simplex, restricted to the orbit.

Take a second orbit at radius \(b>0\) and angular parameter
\(0<\phi<\pi/3\), with the same spectator assignment. Put
\(p=(r/(1-r^2))ab>0\). The exact difference of reference and
competing same-label energies between these two orbits, with the
positive common tilted Gaussian factors omitted, is
\[
 \mathscr D(\theta,\phi;p)
   =6\left[\exp\!\left(p\cos(2\pi/3-\theta-\phi)\right)
             -\exp\!\left(p\cos(\theta+\phi)\right)\right].
                                                               \tag{SO1}
\]
Indeed same-sign pairs with the same ray index agree under both
assignments. The six remaining original agreements are the
\(j+\), \((j+1)-\) pairs and their reversed index order, at
angular separation \(2\pi/3-\theta-\phi\). The six new agreements
are \(j+\), \(j-\) and the opposite sign order at the same ray
index, at separation \(\theta+\phi\). The two lists have no other
overlap. This enumeration is for one ordered pair of geometric
orbits and includes all 36 site pairings.

In particular for \(\theta=\phi=\pi/12\) the block is
\[
                  6(1-\exp(p\sqrt3/2))<0.                        \tag{SO2}
\]
More generally (SO1) is negative whenever \(\theta+\phi<\pi/3\).
The sign is strict on open sets of both angular and radial
parameters.

### Exact line projections in the adverse block

Write \(\mu_x\) for the signed label discrepancy measure of the
first six-point orbit. The reference and spectator assignments
are both equivariant under each dihedral reflection and its
corresponding label transposition. For every reference pair line
\(e\), its reflection fixes the tangential coordinate and
negates the incident label contrast of \(\mu_x\). Thus the signed
projection of that contrast on the line is zero. In particular
\[
        \mathcal B(\mu_x,m)=0
\]
for any virtual ray measure \(m\) supported on the three full
reference lines in the corresponding label-contrast directions,
whenever the pairings exist. This also follows by testing the
zero projections against the exponential defining the tilted
kernel. The same property holds for the second orbit.

For the literal centering of each true transfer on its own
pair line, its virtual ray mass cancels within each orbit by
reflection. Hence the centered quadratic yields precisely
(SO1). More generally when the two orbits coincide, an arbitrary
virtual ray measure as above gives
\[
     \mathcal Q(\mu_x-m)=\mathcal Q(\mu_x)+\mathcal Q(m)
                         \ge\mathcal Q(\mu_x).
\]
Thus changing the center within the allowable zero-trace
directions cannot repair the adverse diagonal block.

These orbits represent actual compact partitions. Choose an open
radial annulus and a small angular interval about \(\pi/12\) in
the positive model half wedge, take its full dihedral orbit, and
switch each included point to its antipodal label. Keep the
reference simplex at all other points. The resulting partition
is ordinary, balanced, and has exact pair-score equalities on
all three full reference lines by reflection. Its two switched
orbits exhibit the strict negative blocks above. The integrated stability
deficit is positive. Each circle has balanced angular masses by
rotational equivariance, and the changed circles have non-arc label
sets, so the strict circular rearrangement applies.
[Strict circular comparison](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#circular-balance-and-compatibility-of-first-angular-moments)

The example obstructs any proof that charges every two-orbit
spectator interaction using a pointwise nonnegative
centered stability-deficit block, even with orbitwise exact
balance, true assignments, and all closed-line projections.
A comparison can still use the interactions between switched
and unchanged orbital regions, or actual stationarity beyond
the pair score equalities.
